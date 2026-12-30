#!/usr/bin/env python3
"""Run inside a new private Nextflow task directory: driver.py inputs.json."""
import concurrent.futures
import csv
import datetime
import hashlib
import itertools
import json
import math
import os
from pathlib import Path
import re
import subprocess
import sys


BIN = Path(__file__).resolve().parent
OUT = Path("review")
GROUPS = {"nu_nu": ("ORT15_nu_", "ORT16_nu_"),
          "fu_fu": ("ORT15_fu_", "ORT16_fu_"),
          "15nu_16fu": ("ORT15_nu_", "ORT16_fu_"),
          "16nu_15fu": ("ORT16_nu_", "ORT15_fu_")}
STATES = ("raw", "trim5", "bamrefine5", "rescale5")
PANELS = ("native", "shared", "shared_tv")


def check(ok, detail):
    if not ok:
        raise ValueError(str(detail))


def log(message):
    now = datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds")
    line = now + " " + message
    print(line, flush=True)
    with (OUT / "events.log").open("a") as out:
        print(line, file=out)


def save(name, obj):
    with (OUT / name).open("x", encoding="utf-8") as fp:
        json.dump(obj, fp, indent=2, sort_keys=True, allow_nan=False)
        fp.write("\n")


def sha(path):
    h = hashlib.sha256()
    with path.open("rb") as src:
        for chunk in iter(lambda: src.read(4 * 1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def verify_inputs(cfg):
    root, freq = Path(cfg["peds"]), Path(cfg["frequency"])
    check(root.is_absolute() and freq.is_absolute() and root.is_dir(), "input paths")
    paths = {x + s + ext: root / (x + s + ext)
             for pair in GROUPS.values() for x in pair
             for s in STATES for ext in (".ped", ".map")}
    paths[freq.name] = freq
    files = cfg["files"]
    check(len(files) == 33 and {f["file"] for f in files} == set(paths), "manifest")

    def verify(item):
        path = paths[item["file"]]
        check(path.is_file() and path.stat().st_size == int(item["bytes"]), path)
        digest = sha(path)
        check(digest == item["sha256"], ("SHA-256 mismatch", path))
        return dict(path=str(path), bytes=path.stat().st_size, sha256=digest)

    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
        records = list(pool.map(verify, files))
    save("verified_inputs.json", records)
    return str(root), str(freq)


def read_full(name):
    data = {}
    with (OUT / name).open(newline="") as stream:
        for row in csv.DictReader(stream, delimiter="\t"):
            if int(row.get("omit", 0)):
                continue
            key = row["group"], row["state"], row["panel"]
            check(key not in data and int(row["n"]) > 0, (name, key))
            data[key] = row
    check(set(data) == set(itertools.product(GROUPS, STATES, PANELS)), name)
    return data


def degree(x):
    if x < 0.0625:
        return "unrelated"
    if x < 0.1875:
        return "second_degree"
    return "first_degree" if x < 0.3126 else "same_or_twins"


def verify_results(expected):
    rows = read_full("estimates.tsv")
    panels = read_full("panels.tsv")
    for k, panel in panels.items():
        check(re.fullmatch(r"[0-9a-fA-F]{64}", panel["sha256"]), ("panel digest", k))
        for col in ("n", "counts0", "counts4"):
            if col in panel:
                check(int(rows[k][col]) == int(panel[col]), ("panel", col, k))
    for g, p in itertools.product(GROUPS, PANELS[1:]):
        ids = {(int(panels[g, s, p]["n"]), panels[g, s, p]["sha256"]) for s in STATES}
        check(len(ids) == 1, ("mismatched post-QC sites", g, p))
    refs = {(x["sample1"], x["sample2"]): x for x in expected}
    check(len(expected) == len(refs) == 16, "expected dyads")
    with (OUT / "reproduction.tsv").open("x", newline="") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(("group", "state", "sample1", "sample2", "n", "counts0",
                         "counts4", "expected_hrc", "hrc", "degree", "status"))
        for g, s in itertools.product(GROUPS, STATES):
            a, b = (x + s for x in GROUPS[g])
            ref, row = refs[a, b], rows[g, s, "native"]
            h = float(row["hrc"])
            check(math.isfinite(h), (a, b, "nonfinite HRC"))
            counts = [int(row[c]) for c in ("n", "counts0", "counts4")]
            ok = (counts == [int(ref[c]) for c in ("used_snps", "counts0", "counts4")]
                  and counts[0] == counts[1] + counts[2]
                  and format(h, ".4f") == format(float(ref["HRC"]), ".4f")
                  and degree(h) == ref["classification"])
            writer.writerow((g, s, a, b, *counts, ref["HRC"], h, degree(h),
                             "PASS" if ok else "FAIL"))
            check(ok, ("native reproduction failure", a, b, ref, row))


def main(manifest):
    os.umask(0o077)
    OUT.mkdir(mode=0o700, exist_ok=False)
    affinity = sorted(os.sched_getaffinity(0) if hasattr(os,"sched_getaffinity") else range(os.cpu_count() or 1))
    check(not os.path.lexists("score"), "existing executable")
    cfg = json.loads(manifest.read_text(encoding="utf-8"))
    compiler = os.environ.get("CXX", "g++")
    version = subprocess.check_output([compiler, "--version"], text=True).splitlines()[0]
    log("Python " + sys.version.split()[0] + "; " + version + "")
    save("provenance.json", dict(python=sys.version, compiler=version, cpus=affinity,
         manifest_sha256=sha(manifest), sources={f: sha(BIN / f) for f in
         ("driver.py", "score.cpp", "intervals.py")}))
    log("Verifying 33 input checkums using four workers")
    peds, freq = verify_inputs(cfg)
    log("Inputs verified; compiling scorer")
    subprocess.run([compiler, "-std=c++14", "-O3", "-pthread", "-o", "./score",
                    str(BIN / "score.cpp"), "-lcrypto"], check=True)
    log("Scoring archived genotypes")
    subprocess.run(["./score", peds, freq], check=True)
    verify_results(cfg["expected"])
    log("16 native reproductions and eight shared panel comparisons passed")
    subprocess.run([sys.executable, "-B", str(BIN / "intervals.py"), str(OUT)], check=True)
    qc = json.loads((OUT / "interval_qc.json").read_text())
    check(qc["status"] == "PASS" and qc["states"] == 48 and qc["contrasts"] == 60,
          "interval QC")
    save("QC.json", dict(status="PASS", inputs_verified=33, native_reproduced=16,
         shared_panel_groups_verified=8, affinity=affinity, intervals=qc))
    log("Analysis and checks complete; recording output SHA-256")
    with (OUT / "checksums.sha256").open("x") as f:
        for path in sorted(OUT.rglob("*")):
            if path.is_file() and path != OUT / "checksums.sha256":
                print(sha(path), " ", path.relative_to(OUT), sep="", file=f)


if __name__ == "__main__":
    main(Path(sys.argv[1]))
