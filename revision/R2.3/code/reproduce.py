#!/usr/bin/env python3
"""Rebuild the ORT ΔALT supplement from aggregate inputs alone; no network or raw reads."""
import argparse
import csv
import hashlib
import math
import sys
import tempfile
from pathlib import Path

sys.dont_write_bytecode = True
import centre
import estimate
import freq
import verify_tables

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "data"
AGG = DATA / "aggregates"
LIBS = [p + "_" + l for p in estimate.PEOPLE for l in ("nu", "fu")]
C = "R2_3_AF_interval_centring"
OUTPUTS = {
    "states.tsv":"R2_3_corrected_states.tsv",
    "contrasts.tsv":"R2_3_corrected_contrasts.tsv",
    "af_states.tsv":"R2_3_af_states.tsv",
    "af_contrasts.tsv":"R2_3_af_contrasts.tsv",
    "matched_deletions.tsv":C + "/matched_deletions.tsv",
    "matched_intervals.tsv":C + "/matched_intervals.tsv",
    "bq_checks.tsv":"R2_3_bq_checks.tsv",
    "bq_crossings.tsv":"R2_3_bq_crossings.tsv",
    "bq_effective_net.tsv":"R2_3_bq_effective_net.tsv",
    "S3A.tsv":"S3A.tsv", "S3B.tsv":"S3B.tsv",
}

def check(ok, message):
    if not ok:
        raise ValueError(message)

def read(path):
    with path.open(encoding="utf-8",newline="") as f:
        return list(csv.DictReader(f,delimiter="\t"))

def write(path, rows):
    with path.open("x",encoding="utf-8",newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter="\t",lineterminator="\n")
        w.writeheader()
        w.writerows(rows)

def sha(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for b in iter(lambda:f.read(1<<20), b""):
            h.update(b)
    return h.hexdigest()

def audit():
    entries = (ROOT/"SHA256SUMS").read_text(encoding="utf-8").splitlines()
    seen = set()
    for entry in entries:
        digest, rel = entry.split("  ",1)
        p = (ROOT/rel).resolve(strict=True)
        check(ROOT in p.parents and p not in seen and sha(p)==digest, "Checksum mismatch: "+rel)
        seen.add(p)
    check(all(p.resolve() in seen for p in DATA.rglob("*.tsv")), "Unlisted table")
    print(f"Verified {len(seen)} file checksums.")

def validation():
    by_id = read(AGG/"bam_validation.tsv")
    ledger = read(AGG/"af_ledger.tsv")
    for rows in (by_id, ledger):
        check(len(rows)==30 and {r["id"] for r in rows}==set(estimate.STATES), "Missing/duplicate states")
    for r in by_id:
        counts = [int(r[f"chr{c}"]) for c in range(1,23)]
        check(int(r["mismatches"])==0 and int(r["autosomes"])==22 and min(counts)>0
              and sum(counts)==int(r["observed_positions"]), ("BAM validation", r["id"]))
    check(sum(int(r["observed_positions"]) for r in by_id)==1027123, "Targeted check totals")
    unique = {r["id"]: r for r in read(DATA/"R2_3_corrected_states.tsv")
              if r["scheme"]=="loco" and r["scope"]=="unique"}
    for r in ledger:
        for k in ("D","T","covered","Dsum","Tsum"):
            check(abs(float(r[k])-float(unique[r["id"]][k]))<1e-5, ("ledger",r["id"],k))
        check(int(r["D_excluded"])==int(r["T_excluded"])==0,"AF exclusions")
    check(sum(int(r["duplicates"]) for r in ledger)==25, "Unexpected repeated key count")
    original = read(AGG/"totals.tsv")
    check(len(original)==30 and {r["id"] for r in original}==set(estimate.STATES), "Audit IDs")
    current = {r["id"]:r for r in read(DATA/"R2_3_corrected_states.tsv")
               if r["scheme"]=="loco" and r["scope"]=="primary"}
    for r in original:
        check(int(r["unknown"])==int(r["gained3"])==int(r["gained1"])==0, r["id"])
        check(int(r["archive_covered"])-int(r["exact_covered"])==int(r["lost1"]), r["id"])
        for name, lookup in (("exact",current),("unique",unique)):
            newer=lookup[r["id"]]
            for k in ("D","T","covered","Dsum","Tsum","retention_pct","pp"):
                check(abs(float(r[name+"_"+k])-float(newer["delta_pp" if k=="pp" else k]))<1e-5,
                      (r["id"],name,k))
    for key, count in (("rows",662083109),("changed",1227930),("wrong_positive",1233659),
                       ("eligible_changed",162370),("lost3",103002),("lost1",845556)):
        check(sum(int(row[key]) for row in original)==count, ("before/after audit",key))
    print("Audit: 30 states, 22 autosomes, 1,027,123 targeted observations, zero mismatches.")

def bq_tables(out):
    checks, totals, net = [], [], []
    def effective(sid):
        data = read(AGG/(sid+".effective.tsv"))
        check([int(r["chr"]) for r in data]==list(range(1,23)) and
              all(r["id"]==sid for r in data), sid)
        return [sum(int(r[k]) for r in data) for k in ("ref_alt_depth","covered")]
    for lib in LIBS:
        checks.extend(read(AGG/(lib+".qc.tsv")))
        rows = read(AGG/(lib+".tsv"))
        raw, covered = effective(lib+"_raw")
        for tag in ["rescale5","rescale12"]+(["rescale10"] if lib.endswith("nu") else []):
            sid=lib+"_"+tag
            for scope in ("all","panel"):
                parts=[r for r in rows if r["id"]==sid and r["scope"]==scope and r["chr"]!="ALL"]
                check([int(r["chr"]) for r in parts]==list(range(1,23)), (sid,scope))
                row=dict(id=sid,chr="ALL",scope=scope)
                for k in list(parts[0])[3:]:
                    if k=="down_pct":
                        row[k]=format(100*row["down"]/row["pre_pass"],".16g")
                    else:
                        row[k]=sum(int(r[k]) for r in parts)
                totals.append(row)
            post, postcov=effective(sid)
            net.append(dict(id=sid,raw_effective_depth=raw,post_effective_depth=post,
                net_depth_decrease=raw-post,net_depth_decrease_pct=100*(raw-post)/raw,
                uncorrected_covered_positions=covered,post_covered_positions=postcov,
                stored_pre=row["pre_pass"],stored_post=row["post_pass"],direct_down=row["down"],
                direct_up=row["up"],stored_down_pct=row["down_pct"]))
    write(out/"bq_checks.tsv", sorted(checks,key=lambda r:r["library"]))
    write(out/"bq_crossings.tsv",totals)
    write(out/"bq_effective_net.tsv",net)

def s3(out):
    states = {r["id"]:r for r in read(out/"states.tsv")
              if r["scheme"]=="loco" and r["scope"]=="primary"}
    labels={"raw":"No correction","trim5":"Trim-5","trim10":"Trim-10",
        "trim3p5":"3′-only-5","trim3p10":"3′-only-10","bamrefine5":"bamRefine-5",
        "bamrefine10":"bamRefine-10","rescale5":"Rescale-5","rescale10":"Rescale-10",
        "rescale12":"Rescale-12"}
    rows, pairs = [], []
    for lib in ("fu","nu"):
        for person in estimate.PEOPLE:
            base = person+"_"+lib+"_"
            for tr in ("raw","trim5","trim3p5","trim10","trim3p10","rescale5",
                       "rescale10","rescale12","bamrefine5","bamrefine10"):
                if tr not in estimate.LIBS[lib]:
                    continue
                r=states[base+tr]
                rows.append(dict(individual=person,library="full-UDG" if lib=="fu" else "non-UDG",
                    treatment=labels[tr],raw_covered=states[base+"raw"]["covered"],
                    **{k:r[k] for k in ("id","D","T","D_pct","T_pct","delta_pp","delta_bias_corrected",
                       "delta_se","delta_lo","delta_hi","covered","retention_pct",
                       "retention_bias_corrected","retention_se","retention_lo","retention_hi")}))
    for r in read(out/"contrasts.tsv"):
        if r["scheme"]!="loco" or r["scope"]!="primary" or r["contrast_id"] not in (
                "trim3p5_minus_trim5","trim3p10_minus_trim5"):
            continue
        per=r["individual"]
        tr=r["contrast_id"].split("_")[0]
        a,b=(states[per+"_nu_"+x] for x in (tr,"trim5"))
        diff=100*(int(a["covered"])-int(b["covered"]))/int(states[per+"_nu_raw"]["covered"])
        pairs.append(dict(individual=per,library="non-UDG",comparison=labels[tr]+" minus Trim-5",
                          covered_difference=int(a["covered"])-int(b["covered"]),
                          retention_difference_pp=diff,**{k:r[k] for k in
                          ("delta_pp","delta_bias_corrected","delta_se","delta_lo","delta_hi","terms")}))
    check(len(rows)==30 and len(pairs)==4,"S3 completeness")
    write(out/"S3A.tsv",rows)
    write(out/"S3B.tsv",pairs)

def compare(file, expected):
    if sha(file)==sha(expected):
        print("Identical:",expected.name)
        return
    # Permit only numerical differences within 1e-10 absolute on other Python builds.
    a,b=read(file),read(expected)
    check(len(a)==len(b) and len(a)>0,file)
    for i,(r,q) in enumerate(zip(a,b),2):
        check(list(r)==list(q),file)
        for k in r:
            if r[k]!=q[k]:
                check(math.isclose(float(r[k]),float(q[k]),rel_tol=0,abs_tol=1e-10),(file,i,k))
    print("Numerically equivalent (not byte-identical):",expected.name)

def rebuild(out, figure):
    estimate.run(AGG,out)
    freq.run(AGG,out)
    centre.build(out)
    bq_tables(out)
    s3(out)
    for filename,rel in OUTPUTS.items():
        compare(out/filename,DATA/rel)
    if figure:
        import subprocess
        subprocess.run([sys.executable,"-B",str(ROOT/"code"/"plot_figure_2.py"),
                        "--out",str(out/"figure")], check=True)
        compare(out/"figure"/"Figure_2_source_data.tsv",DATA/"Figure_2_corrected_v1"/"Figure_2_source_data.tsv")
    print("PASS: full aggregate replay. No read-level processing performed.")

if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--out", type=Path, help="retain regenerated results in a NEW directory")
    cli.add_argument("--figure",action="store_true",help="also regenerate Fig. 2 (see README)")
    cli.add_argument("--check-only",action="store_true",help="verify checksums and reported tables without replay")
    args=cli.parse_args()
    if args.check_only and (args.figure or args.out):
        cli.error("--check-only cannot accompany --out or --figure")
    audit()
    validation()
    verify_tables.main(DATA)
    if not args.check_only:
        if args.out:
            args.out.mkdir(parents=True,exist_ok=False)
            rebuild(args.out,args.figure)
        else:
            with tempfile.TemporaryDirectory() as path:
                rebuild(Path(path),args.figure)
