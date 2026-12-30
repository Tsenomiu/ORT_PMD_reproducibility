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

D=HERE/"data"
raw=read(D/"control_counts.tsv")
summ=read(D/"control_counts_summary.tsv")
check(len(raw)==len(summ)==4,"control count")
for x,y in zip(raw,summ):
    check(all(x[k]==y[k] for k in y),"mismatch from mapping table")
    t={k:int(v) for k,v in x.items() if k not in ("control","sample")}
    check(t["pre_mapped"]-t["removed"]==t["post_mapped"]==t["post_human"]+t["post_decoy"]+t["post_ebv"] and
          t["pre_human_q30"]-t["removed_human_q30"]==t["post_human_q30"] and
          t["collapsed"]-t["removed"]==t["post_total"],"mapping balance")
check([int(r["post_human_q30"]) for r in raw]==[10,1,25,21],"deduplicated human alignments")
check(sum(int(r["post_human_q30"])-int(r["new_post_vs_archive"]) for r in raw)==55,"earlier exact-match coverage")
records=read(D/"exact_match_by_file.tsv")
check(len(records)==len({x["filename"] for x in records})==40,"file list")
for dataset,size,target in (("ENA",32,428818142),("MiSeq",8,215939)):
    subset=[x for x in records if x["dataset"]==dataset]
    check(len(subset)==size and sum(int(r["records"]) for r in subset)==target,dataset)
    check(all(r["ENA_MD5"]==r["manifest_SHA256"]=="PASS" for r in subset if dataset=="ENA"),"ENA checks")
    check(all(int(r[col])==0 for r in subset for col in r if "bp_" in col),"two-read follow-up")
check(sum(int(r["new_post_vs_archive"]) for r in raw)==2,"follow-up coverage")
print("PASS: 10, 1, 25 and 21 filtered human alignments; 55 earlier records + 2 follow-up reads; 40 target files")
