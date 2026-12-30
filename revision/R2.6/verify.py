"""Aggregate checks for the paired ORT revision. Requires only Python 3.10+."""
import csv
import itertools
import math
from pathlib import Path
import sys
import tempfile

HERE = Path(__file__).resolve().parent

def check(ok, note):
    if not ok:
        raise ValueError(note)

def read(path):
    with path.open(encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f, delimiter="," if path.suffix==".csv" else "\t"))

def compare(value, expected, note, tol=1e-10):
    if str(value)==str(expected):
        return
    check(math.isclose(float(value), float(expected), rel_tol=0, abs_tol=tol), (note, value, expected))

def equal_rows(table, expected):
    check(len(table)==len(expected) and table, "missing rows")
    for i,(a,b) in enumerate(zip(table,expected)):
        check(a.keys()==b.keys(), ("columns", i))
        for col in b:
            compare(a[col],b[col],(i,col))

rows=read(HERE/"mt_joint.tsv")
check([int(r["min_DP4"]) for r in rows]==[1,3,5,10],"depth thresholds")
for r in rows:
    n=int(r["joint"])
    check(int(r["denominator"])==16568,"non-spacer denominator")
    check(int(r["same"])==n and int(r["discordant"])==0,"concordance")
    check(int(r["ORT15"])==n+int(r["only_15"]) and int(r["ORT16"])==n+int(r["only_16"]),"counts by individual")
    check(n+sum(int(r[k]) for k in ("only_15","only_16","neither"))==16568,"partition")
    compare(round(100*n/16568,8),r["joint_pct"],"callability")
check(int(rows[1]["joint"])==13663 and int(rows[1]["shared_SNV"])==36,"depth 3")
check([r["haplogroup"] for r in read(HERE/"haplogrep_classification.tsv")]==["D4o1","D4o1"],"haplogroups")
support=read(HERE/"mtdna_target_site_support.tsv")
check([(r["sample"],r["position"],int(r["qualifying_alt_reads"])) for r in support]==
      [("ORT15","4215",0),("ORT15","7028",0),("ORT16","4215",0),("ORT16","7028",1)],"target sites")
print("PASS: four mitochondrial depth rows; 13,663 jointly callable of 16,568 at DP4 sum >=3")
