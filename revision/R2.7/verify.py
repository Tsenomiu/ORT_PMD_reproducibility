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

from collections import defaultdict,Counter
from statistics import median,mean

def xy(r):
    return float(r["pc1"]),float(r["pc2"])

def spread():
    groups=defaultdict(list)
    for r in read(HERE/"query_coordinates.tsv"):
        rep,s=r["iid"].split("__")
        person,lib,state=s.split("_")
        check(rep==r["representation"],"representation mismatch")
        groups[person,lib,{"PHAP":"pseudohaploid","IMP":"imputed"}[rep]].append(xy(r))
    rows=[r for r in read(HERE/"pca_metrics_matched48.csv") if r["space"]=="PC1-2"]
    refs={(r["individual"],r["library"],r["representation"]):float(r["value"])
          for r in rows if r["metric"]=="within_group_spread"}
    check(len(groups)==8 and groups.keys()==refs.keys(),"missing group")
    for key,arr in groups.items():
        check(len(arr)==(4 if key[1]=="fu" else 8),"state count")
        compare(max(math.dist(a,b) for a,b in itertools.combinations(arr,2)),refs[key],key)
    for rep in ("imputed","pseudohaploid"):
        x=median(v for k,v in refs.items() if k[2]==rep)
        ref,=[r for r in rows if r["metric"]=="within_group_spread_median" and r["representation"]==rep]
        compare(x,ref["value"],rep)
        print(rep,"median maximum distance",format(x,".5f"))

def titrate():
    groups=defaultdict(dict)
    for r in read(HERE/"titration.tsv"):
        tag,depth,rep=r["iid"].split("__")
        person,lib,state=tag.split("_")
        key=(person,lib,state,depth)
        check(rep not in groups[key],"duplicate replicate")
        groups[key][rep]=xy(r)
    def centre(key):
        vals=groups[key]
        check(len(vals)==(1 if key[-1]=="cfull" else 10),key)
        return tuple(map(mean,zip(*vals.values())))
    out=[]
    for person in ("ORT15","ORT16"):
        ref=centre((person,"fu","raw","cfull"))
        states={"bamrefine5","bamrefine10","trim5","trim10","rescale5","rescale10","rescaled"}
        depths=("c0.01","c0.02","c0.04","c0.06","c0.08","c0.1","c0.2")
        for depth in depths:
            raw=math.dist(ref,centre((person,"nu","raw",depth)))
            for state in sorted(states):
                key=(person,"nu",state,depth)
                if key==("ORT15","nu","trim10","c0.2"):
                    check(key not in groups, "unexpected 0.20-fold ORT15 Trim-10")
                    continue
                d=math.dist(ref,centre(key))
                out.append(dict(individual=person,target=depth[1:],state=state,
                                raw_distance=raw,corrected_distance=d,closer=int(d<raw)))
    summary=[(sum(x["closer"] for x in out if x["individual"]==p),sum(x["individual"]==p for x in out)) for p in ("ORT15","ORT16")]
    check(summary==[(43,48),(44,49)],summary)
    print("PASS: distance to full-UDG anchor, ORT15 and ORT16",summary)
    return out

if __name__=="__main__":
    spread()
    out=titrate()
    if len(sys.argv)>1:
        with Path(sys.argv[1]).open("x",newline="") as f:
            writer=csv.DictWriter(f,fieldnames=list(out[0]),delimiter="\t",lineterminator="\n")
            writer.writeheader()
            writer.writerows(out)
    else:
        equal_rows(out, read(HERE/"contrasts.tsv"))
