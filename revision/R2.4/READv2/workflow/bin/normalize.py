"""Verify each corrected READv2 2.01 panel and re-score ORT15/16 windows."""
import csv
import math
from statistics import median
from windows import score, require
from panelcheck import _IDS

FOCAL = frozenset(("ORT15", "ORT16"))
COHORT = set(_IDS)
SCENARIOS = ("original", "exclude_focal", "supported_close", "all_close", "broad")


def close(a, b, tol=1e-12):
    return abs(float(a) - float(b)) <= tol


def read_pairs(path):
    pairs = {}
    with path.open(newline="", encoding="utf-8-sig") as src:
        for row in csv.DictReader(src, delimiter="\t"):
            names = row["PairIndividuals"].split(",")
            key = frozenset(names)
            require(len(names) == len(key) == 2 and key <= COHORT and key not in pairs,
                    "unexpected or duplicate pair")
            pairs[key] = row
    require(FOCAL in pairs and len(pairs) <= len(COHORT)*(len(COHORT)-1)//2,
            "missing focal pair or excess rows")
    return pairs


def cohort(folder, markers):
    means = read_pairs(folder / "meansP0_AncientDNA_normalized_READv2")
    results = read_pairs(folder / "Read_Results.tsv")
    require(means.keys() == results.keys(), "pair set differs across native outputs")
    rows = []
    base = median(float(m["Nonnormalized_P0"]) for m in means.values())
    require(math.isfinite(base) and base > 0, "invalid normalization median")
    for key, m in means.items():
        r = results[key]
        n = int(m["OverlapNSNPs"])
        raw = float(m["Nonnormalized_P0"])
        p = float(m["Norm2AlleleDiff"])
        require(0 < n <= markers and n == int(r["OverlapNSNPs"]) and 0 <= raw <= 1
                and close(raw, r["Nonnormalized_P0"]) and close(p, r["P0_mean"]),
                "native pair totals")
        require(close(raw/base, p) and close(1-p, r["KinshipCoefficient"])
                and close(n*base, r["NSNPsXNorm"], 1e-7), "native pair normalization")
        rows.append((key == FOCAL, raw, p, n))
    return rows, base, results[FOCAL]


def excluded(row, scenario, base):
    focal,raw,p,n = row
    if scenario=="original":
        return False
    # Exclude the focal pair unconditionally from every alternative median.
    # Only the additional candidate pairs are screened for support.
    if focal or scenario=="exclude_focal":
        return focal
    if scenario=="supported_close":
        return p<0.90625 and n*base>=10000
    if scenario=="all_close":
        return p<0.90625
    require(scenario=="broad", "unknown screen")
    return p<0.90625 or (p<=0.953125 and n*base>=3000)


def label(p, effective, fraction):
    if not (0.625<=p<0.8125 and effective>=10000):
        return "N/A"
    if fraction>=0.6:
        return "NotApplicable"
    if fraction>=0.35:
        return "Siblings"
    return "Parent-offspring" if fraction<=0.30 else "N/A"


def calculate(panel, rows, base, qc, w, scenario, initial=None):
    retained = [r[1] for r in rows if not excluded(r, scenario, base)]
    require(retained and (scenario=="original" or
            all(excluded(r,scenario,base) for r in rows if r[0])), "exclusion logic")
    normalizer = median(retained)
    require(normalizer>0, "zero median")
    p=qc["raw_p0"]/normalizer
    effective=qc["overlap"]*normalizer
    scores=[r["raw_p0"]/normalizer for r in w if r["overlap"]]
    low=sum(x<0.625 for x in scores)
    high=sum(x>0.90625 for x in scores)
    out=[int(x<0.625 or x>0.90625) for x in scores]
    frac=(low+high)/len(scores)
    changed=sum(x!=y for x,y in zip(out,initial)) if initial is not None else 0
    first=0.625<=p<0.8125
    result=dict(panel=panel,scenario=scenario,retained=len(retained),excluded=len(rows)-len(retained),
                median=normalizer,overlap=qc["overlap"],raw_p0=qc["raw_p0"],normalized_p0=p,
                kinship=1-p,effective=effective,first_degree=first,eligible=first and effective>=10000,
                windows=len(scores),below=low,above=high,outside=low+high,changed_vs_original=changed,
                fraction=frac,margin_to_030=0.30-frac,margin_to_035=0.35-frac,
                subtype=label(p,effective,frac))
    return result,out


def reproduce(y, ref):
    require(y["overlap"] == int(ref["OverlapNSNPs"])
            and y["first_degree"] == (ref["Rel"] == "First Degree")
            and y["subtype"] == ref["1st_Type"], "focal READv2 degree, subtype or overlap")
    for col, field in [("raw_p0", "Nonnormalized_P0"), ("normalized_p0", "P0_mean"),
                       ("fraction", "Perc_Win_1stdeg_P0"), ("kinship", "KinshipCoefficient"),
                       ("effective", "NSNPsXNorm")]:
        require(close(y[col], ref[field], 1e-7 if col == "effective" else 1e-12),
                "native focal mismatch: " + col)


def assess(folder, panel):
    """Return focal QC, five sensitivity rows and all ordered 20-Mb slices."""
    require(panel in ("allsites", "transversions"), "unknown panel")
    qc, w = score(folder)
    require(qc["chromosomes"] == list(range(1, 23)) and qc["het_joint"] == 0
            and all(qc["joint_by_chromosome"][i] > 0 for i in range(1, 23)),
            "missing autosome, absent focal coverage or heterozygosity")
    rows, base, ref = cohort(folder, qc["markers"])
    original, flags = calculate(panel, rows, base, qc, w, "original")
    reproduce(original, ref)
    qc.update(windows_total=len(w), eligible_windows=original["windows"],
              pair_rows=len(rows), baseline="PASS")
    summary = [original]
    for scenario in SCENARIOS[1:]:
        result, _ = calculate(panel, rows, base, qc, w, scenario, flags)
        summary.append(result)
    return qc, summary, [dict(panel=panel, **r) for r in w]
