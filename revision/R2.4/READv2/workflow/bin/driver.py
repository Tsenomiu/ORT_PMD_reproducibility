#!/usr/bin/env python3
"""R2.4: restore numeric order of the original TEST pileup and rebuild both panels."""
import csv
import gzip
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import time

from panelcheck import check, _IDS
from normalize import assess
from windows import require

AUTO = list(range(1, 23))
PANELS = ("allsites", "transversions")
HERE = Path(__file__).resolve().parent
DATA = Path("corrected").absolute()
OUT = Path("review").absolute()


def log(s):
    print(time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), s, flush=True)


def sha(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as f:
        for block in iter(lambda: f.read(1048576), b""):
            h.update(block)
    return h.hexdigest()


def table(name, rows):
    with (OUT/name).open("x", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def targets(paths, auto):
    # BED intervals are zero-based, half-open. SNP and pileup positions are 1-based.
    keys = {c: set() for c in AUTO}
    with paths["targets"].open() as f:
        for line in f:
            chrom, start, end = line.split()[:3]
            c, bp = int(chrom[3:] if chrom.startswith("chr") else chrom), int(end)
            require(c in keys and int(start)+1 == bp and bp not in keys[c], "BED coordinates")
            keys[c].add(bp)
    prev = (0,0)
    n = 0
    with paths["snp"].open("rb") as src, auto.open("xb") as dst:
        for raw in src:
            tok = raw.split()
            if not tok[1].isdigit() or int(tok[1]) not in keys:
                continue
            c, bp = int(tok[1]), int(tok[3])
            require((c,bp)>prev and bp in keys[c], "SNP identity or order")
            dst.write(raw)
            prev = (c,bp)
            n += 1
    require(n == sum(map(len, keys.values())) == 1150639, "autosome target count")
    return keys


def sort_validate(pileup, keys, expected):
    # Each input chromosome is one strictly increasing block. Sort those blocks
    # numerically and verify exact unmodified row bytes by chromosome.
    blocks = {c: [] for c in AUTO}
    depth = dict.fromkeys(AUTO, 0)
    order, last = [], {}
    with gzip.open(pileup, "rb") as src:
        for raw in src:
            f = raw.rstrip(b"\n").split(b"\t")
            require(len(f)==69 and raw.endswith(b"\n"), "22-sample pileup format")
            c,bp = int(f[0]),int(f[1])
            require(c in keys and bp in keys[c] and bp>last.get(c,0), "unexpected site/order")
            if not order or order[-1]!=c:
                require(c not in order, "disconnected chromosome blocks")
                order.append(c)
            last[c]=bp
            blocks[c].append(raw)
            depth[c]+=int(int(f[30])>0 and int(f[33])>0)
    require(sorted(order)==AUTO and depth==expected, "joint pileup depth profile")
    require(sum(map(len,blocks.values()))==1142776, "row count")
    sorted_gz = DATA/"cemetery.numeric.pileup.gz"
    with gzip.GzipFile(filename=str(sorted_gz), mode="xb", compresslevel=3, mtime=0) as dst:
        for c in AUTO:
            dst.writelines(blocks[c])
    by_chrom = {}
    with gzip.open(sorted_gz, "rb") as src:
        for c in AUTO:
            for original in blocks[c]:
                require(src.readline()==original,"sort changed pileup")
            by_chrom[c]=len(blocks[c])
        require(src.read(1)==b"", "unexpected tail")
    return sorted_gz, depth, order, by_chrom


def run(cmd, folder, filename, stdin=None):
    with (folder/filename).open("xb") as diag:
        proc = subprocess.run([str(x) for x in cmd], cwd=str(folder), stdin=stdin,
                              stdout=diag, stderr=subprocess.STDOUT, timeout=2400)
    msg = (folder/filename).read_text(errors="replace")
    require(proc.returncode==0 and "WrongInputOrderException" not in msg and "Traceback (" not in msg,
            "failed: "+filename+" exit "+str(proc.returncode)+"; see private task log")
    return msg


def rebuild(paths, manifest, auto, depth, panel):
    log("Calling "+panel)
    folder=DATA/panel
    folder.mkdir(mode=0o700)
    prefix=folder/"calls"
    args=[paths["caller"], "--randomHaploid", "--seed", str(manifest["seeds"][panel])]
    if panel=="transversions":
        args.append("--skipTransitions")
    args.extend(["--sampleNames",",".join(manifest["ids"]), "--samplePopName","ORT",
                 "-f",auto,"-p",prefix])
    # Explicit checked decompression, not a shell pipeline. Separate caller stdin.
    with (DATA/"numeric.pileup").open("rb") as src:
        run(args,folder,"caller.log",src)
    original=check(prefix,panel,auto,depth)
    log("All 22 pre-PLINK chromosomes passed "+panel)
    run([paths["plink"],"--bfile","calls","--chr","1-22","--make-bed","--allow-no-sex",
         "--threads","2","--memory","3000","--out","cemetery"],folder,"plink.stdout")
    final=check(folder/"cemetery",panel,auto,depth)
    require(original==final, "PLINK count changes")
    log("All 22 post-PLINK chromosomes passed "+panel)
    return final


def analyze(paths, panel, checks):
    folder=DATA/panel
    log("Native READv2 "+panel)
    # READ2 creates and cleans cemetery_test.* only under this new private folder.
    msg=run([paths["python"],"-B",paths["read"],"-i","cemetery"],folder,"read2.log")
    require("READ analysis finished" in msg, "READv2 incomplete")
    qc, rows, slices=assess(folder,panel)
    require(sum(x["mismatch"] for x in checks)==qc["mismatch"] and
            all(qc["joint_by_chromosome"][x["chrom"]]==x["joint"] for x in checks),
            "independent BED/window counts")
    require(all(qc["markers_by_chromosome"][x["chrom"]]==x["markers"] for x in checks),
            "marker totals")
    qc["native_outputs"]={name:sha(folder/name) for name in
                           ["cemetery.bed","cemetery.bim","cemetery.fam",
                            "Read_Results.tsv","meansP0_AncientDNA_normalized_READv2"]}
    return qc,rows,slices


def main(path):
    os.umask(0o077)
    require(shutil.disk_usage(".").free>8*1024**3, "less than 8 GiB free")
    cfg=json.loads(path.read_text())
    paths={k:Path(v) for k,v in cfg["paths"].items()}
    require(cfg["ids"]==_IDS, "sample order")
    require(cfg["seeds"] == {"allsites":241501, "transversions":241602}, "panel seeds")
    require(set(paths.values())=={Path(f) for f in cfg["sha256"]}, "input manifest")
    for f in paths.values():
        require(f.is_file() and sha(f)==cfg["sha256"][str(f)], "file identity "+f.name)
    DATA.mkdir(mode=0o700)
    cache=Path("local_cache").absolute()
    cache.mkdir(mode=0o700)
    os.environ.update(MPLCONFIGDIR=str(cache),MPLBACKEND="Agg",XDG_CACHE_HOME=str(cache),
                      TMPDIR=str(cache),PYTHONNOUSERSITE="1",GOMAXPROCS="1")
    # This is also the software used for the original archive.
    versions=run([paths["python"],"-B","-c",
                  "import sys, importlib.metadata as m; print(sys.version.split()[0]); "
                  "print(*(m.version(x) for x in ('numpy','pandas','matplotlib','plinkio')))"],
                 DATA,"versions.log").strip().split()
    require(versions==["3.8.10","1.24.4","2.0.3","3.7.5","0.9.8"],"archive runtime differs")
    auto=DATA/"targets.autosomes.snp"
    keys=targets(paths,auto)
    expected={int(c):v for c,v in cfg["pileup_joint"].items()}
    gz,depth,order,counts=sort_validate(paths["pileup"],keys,expected)
    del keys
    log("Verified numeric sort, exact row equality and 22 joint depth totals")
    with gzip.open(gz,"rb") as inp, (DATA/"numeric.pileup").open("xb") as tmp:
        shutil.copyfileobj(inp,tmp)
    panels={panel:rebuild(paths,cfg,auto,depth,panel) for panel in PANELS}
    (DATA/"numeric.pileup").unlink()  # only the uncompressed scratch we made
    qc_all,rows,slices,chroms={},[],[],[]
    for panel in PANELS:
        qc,states,windows=analyze(paths,panel,panels[panel])
        qc_all[panel]=qc
        rows.extend(states)
        slices.extend(windows)
        for x in panels[panel]:
            c=x["chrom"]
            chroms.append(dict(panel=panel, pileup_positions=counts[c],
                               pileup_joint_depth=depth[c], **x))
    require(len(rows)==10 and len(chroms)==44, "incomplete sensitivity or chromosomes")
    OUT.mkdir(mode=0o700)
    table("chromosomes.tsv",chroms)
    table("sensitivity.tsv",rows)
    table("windows.tsv",slices)
    report=dict(status="PASS",panel_qc=qc_all, input_order=order, output_order=AUTO,
                sorted_rows=sum(counts.values()),row_equality=True,sorted_sha256=sha(gz),
                target_sha256=sha(auto),input_manifest_sha256=sha(path),
                seeds=cfg["seeds"],cpus=sorted(os.sched_getaffinity(0) if hasattr(os,"sched_getaffinity") else range(os.cpu_count() or 1)),versions=versions,
                inputs=cfg["sha256"],scripts={p.name:sha(p) for p in HERE.glob("*.py")})
    (OUT/"QC.json").write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
    log("PASS: both native results, pre/post marker tests and ten scenarios")


if __name__=="__main__":
    main(Path(sys.argv[1]))
