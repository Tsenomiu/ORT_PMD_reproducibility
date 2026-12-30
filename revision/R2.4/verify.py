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

import shutil
D = HERE/"TKGWV2"
R = HERE/"READv2"
sys.path.insert(0,str(D/"workflow/bin"))
import intervals
import driver
sys.path.insert(0,str(R/"workflow/bin"))
import normalize

def tkg(out):
    shutil.copyfile(D/"estimates.tsv",out/"estimates.tsv")
    shutil.copyfile(D/"R2_4_TKGWV2_panels.tsv",out/"panels.tsv")
    driver.OUT=out
    driver.verify_results(read(D/"tkgwv2_pair_results.tsv"))
    intervals.main(out)
    for name,n in [("states",48),("contrasts",60),("reproduction",16)]:
        tested=read(out/(name+".tsv"))
        check(len(tested)==n,name)
        equal_rows(tested,read(D/("R2_4_TKGWV2_"+name+".tsv")))
    states=read(out/"states.tsv")
    panels=read(out/"panels.tsv")
    for r in panels:
        if r["panel"]=="shared_tv":
            check(int(r["n_transversions"])==int(r["n"]), "non-TV retained")
    f=read(HERE/"Figure_6/hrc_native.tsv")
    native={(x["state"],x["group"]):x for x in states if x["panel"]=="native"}
    check(len(f)==len(native)==len({(r["state"],r["group"]) for r in f})==16,"figure rows")
    for r in f:
        for field in r:
            compare(r[field],native[r["state"],r["group"]][field],field)
    king,=read(HERE/"Figure_6/king_ibs0.tsv")
    compare(round(int(king["IBS0"])/int(king["sites"]),5),king["observed_IBS0_per_site"],"IBS0")
    print("PASS: 16 original HRCs; shared panel digests; 48 state and 60 paired intervals; Figure 6 inputs")

def focal():
    primary,=read(R/"primary_focal.tsv")
    check(primary["analysis"]=="primary_chr1_22_X_Y" and int(primary["OverlapNSNPs"])==169172,
          "primary panel")
    check(normalize.label(*[float(primary[k]) for k in ("P0_mean","NSNPsXNorm","Perc_Win_1stdeg_P0")])
          ==primary["First_Degree_Subtype"]=="Parent-offspring","primary subtype")
    check(intervals.degree(0.1875)=="first_degree" and intervals.degree(0.187499)=="second_degree", "HRC boundary")
    check(normalize.label(0.76,9999,0.10)=="N/A" and normalize.label(0.76,10000,0.30)=="Parent-offspring"
          and normalize.label(0.76,10000,0.35)=="Siblings","subtype rules")
    chrom=read(R/"R2_4_READv2_corrected22_chromosomes.tsv")
    windows=read(R/"windows.tsv")
    states=read(R/"R2_4_READv2_corrected22_sensitivity.tsv")
    check(len(chrom)==44 and len(windows)==306 and len(states)==10, "panel totals")
    for panel, target, n in (("allsites",1150639,165350),("transversions",228560,32557)):
        c=[x for x in chrom if x["panel"]==panel]
        w=[x for x in windows if x["panel"]==panel]
        u=[x for x in states if x["panel"]==panel]
        check([int(x["chrom"]) for x in c]==list(range(1,23)),"missing chromosome")
        check(all(0<int(x["joint"])<=int(x["pileup_joint_depth"]) for x in c),"missing joint calls")
        check(sum(int(x["pileup_positions"]) for x in c)==1142776,"pileup positions")
        check(sum(int(x["markers"]) for x in c)==target,"target SNPs")
        check(sum(int(x["joint"]) for x in c)==n,"joint SNPs")
        check([int(x["window"]) for x in w]==list(range(1,154)),"missing window")
        p=sum(int(x["mismatch"]) for x in c)/n
        raw=[]
        for x in w:
            if int(x["overlap"])>0:
                value=float(x["mismatch"])/int(x["overlap"])
                compare(value,x["raw_p0"],"window P0")
                raw.append(value)
            else:
                check(not x["raw_p0"],"empty window treated as informative")
        check(tuple(x["scenario"] for x in u)==normalize.SCENARIOS,"normalization list")
        for i,x in enumerate(u):
            check(int(x["excluded"])+int(x["retained"])==230,"retained pairs")
            m=float(x["median"])
            vals=[v/m for v in raw]
            flags=[v<0.625 or v>0.90625 for v in vals]
            if i==0:
                initial=flags
            frac=sum(flags)/len(vals)
            first=0.625<=p/m<0.8125
            subtype=normalize.label(p/m,n*m,frac)
            rec=dict(overlap=n, raw_p0=p, normalized_p0=p/m, kinship=1-p/m, effective=n*m,
                     first_degree=first, eligible=first and n*m>=10000, windows=len(vals),
                     below=sum(z<0.625 for z in vals),above=sum(z>0.90625 for z in vals),
                     outside=sum(flags), changed_vs_original=sum(a!=b for a,b in zip(initial,flags)),
                     fraction=frac, margin_to_030=.30-frac, margin_to_035=.35-frac, subtype=subtype)
            for field,v in rec.items():
                compare(v,x[field],(panel,i,field))
            check(first and subtype==("Parent-offspring" if panel=="allsites" else "N/A"),"subtype")
    print("PASS: 22 autosomes in both panels; READv2 focal statistics under 10 supplied medians")

if __name__=="__main__":
    with tempfile.TemporaryDirectory() as d:
        tkg(Path(d))
    focal()
