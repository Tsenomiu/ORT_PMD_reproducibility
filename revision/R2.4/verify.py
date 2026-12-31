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

def ibs0():
    """Check nested IBS0 panels, retaining the original Figure 6b denominator."""
    targets = {"all_common": (5272558, 17988), "both_GP99": (4207191, 408)}
    benchmarks = {"all_common": 0.0183522345, "both_GP99": 0.0179489871}
    chroms = [str(c) for c in range(1, 23)]
    def panel(name, chromosomes):
        rows = read(HERE/"IBS0"/name)
        keyed = {(r["chromosome"], r["filter"]): r for r in rows}
        check(len(rows) == len(keyed) and set(keyed) == set(itertools.product(chromosomes, targets)),
              (name, "duplicate, missing or unexpected rows"))
        for key, r in keyed.items():
            n, k = int(r["sites"]), int(r["IBS0"])
            check(n > 0 and 0 <= k <= n, (key, "IBS0 counts"))
            u = float(r["expected_unrelated"])
            check(0.0162 <= u <= 0.125, (key, "unrelated expectation outside RAF bounds"))
            # Expectations and rates use 10 decimals; percentages and ratios use 8.
            compare(k/n, r["observed"], (key, "observed"), 5.01e-11)
            compare(100*k/n, r["percent"], (key, "percent"), 5.01e-9)
            compare(u/4, r["expected_full_siblings"], (key, "siblings"), 6.26e-11)
            compare((k/n)/(u/4), r["observed_over_full_sibling"], (key, "ratio"), 6e-9)
        for chrom in chromosomes:
            base, high = [keyed[chrom, filt] for filt in targets]
            check(int(high["IBS0"]) <= int(base["IBS0"]) and int(high["sites"]) < int(base["sites"])
                  and float(high["observed"]) < float(base["observed"]), (chrom, "GP99 subset"))
        return keyed

    by_chr = panel("autosomes.tsv", chroms)
    pooled = panel("overall.tsv", ["1-22"])
    for filt, target in targets.items():
        rows = [by_chr[c, filt] for c in chroms]
        row = pooled["1-22", filt]
        counts = tuple(sum(int(r[k]) for r in rows) for k in ("sites", "IBS0"))
        check(counts == target == (int(row["sites"]), int(row["IBS0"])), (filt, "pooled counts"))
        compare(row["expected_full_siblings"], benchmarks[filt], (filt, "pooled sibling benchmark"), 5.01e-11)
        for col in ("expected_unrelated", "expected_full_siblings"):
            weighted = math.fsum(int(r["sites"])*float(r[col]) for r in rows)/counts[0]
            compare(weighted, row[col], (filt, col), 1.01e-10)
    first = by_chr["1", "both_GP99"]
    check((int(first["sites"]), int(first["IBS0"])) == (324285, 36), "chromosome 1 GP99 counts")
    compare(first["expected_unrelated"], 0.0716928901, "chromosome 1 GP99 expectation")
    fig, = read(HERE/"Figure_6/king_ibs0.tsv")
    base = pooled["1-22", "all_common"]
    for col in ("sites", "IBS0"):
        check(fig[col] == base[col], ("Figure 6b", col))
    for stat, col in (("expected_unrelated", "unrelated_expected"),
                      ("expected_full_siblings", "full_sibling_expected")):
        compare(round(float(base[stat]), 5), fig[col], ("Figure 6b", col))
    print("PASS: IBS0, 22 autosomes; pooled counts, rates, weighted expectations and Figure 6b baseline")

def test_ibs0(out):
    sys.path.insert(0, str(HERE/"IBS0"))
    import rebuild
    calls = ["0|0\t0.99,0.01,0\t1/1\t0,0,1", "0/1\t0,1,0\t0/0\t1,0,0",
             "1/1\t0,0,1\t0/0\t0.989,0.011,0"]
    lines = [f"{c}\t1\t0.5\t{pair}\n" for c in range(1, 23) for pair in calls]
    source, dest = out/"synthetic.tsv", out/"tables"
    source.write_text("".join(lines), encoding="utf-8")
    rebuild.rebuild(source, dest)
    rows = read(dest/"autosomes.tsv")
    check(len(rows) == 44 and rows[0]["filter"] == "all_common", "synthetic autosomes")
    baseline, high = read(dest/"overall.tsv")
    for row, n, k in ((baseline, 66, 44), (high, 44, 22)):
        check((int(row["sites"]), int(row["IBS0"])) == (n, k), "synthetic counts")
        compare(row["observed"], k/n, "synthetic observed")
        compare(row["expected_full_siblings"], 0.03125, "synthetic expectation")
    try:
        rebuild.rebuild(source, dest)
    except FileExistsError:
        pass
    else:
        raise ValueError("accepted existing output directory")
    for bad in ("", "bad", lines[0].replace("0|0", "./."), lines[0].replace("0,0,1", "0,nan,1")):
        try:
            rebuild.aggregate(lines[:-3] if not bad else [bad] + lines)
        except ValueError:
            continue
        raise ValueError("accepted invalid synthetic input")
    print("PASS: synthetic IBS0 rebuild, input checks and overwrite guard")

if __name__=="__main__":
    with tempfile.TemporaryDirectory() as d:
        tkg(Path(d))
        test_ibs0(Path(d))
    focal()
    ibs0()
