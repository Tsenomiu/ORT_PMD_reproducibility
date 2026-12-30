"""Recheck displayed values from retained aggregate results; no sequencing inputs."""
from pathlib import Path
from statistics import median
from math import dist, isclose
import csv
root = Path(__file__).resolve().parents[1]

def table(path):
    with (root / path).open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f,delimiter="," if path.endswith(".csv") else "\t"))

control, = table("R2.4/ibs0_positive_control.tsv")
assert (int(control["IBS0"]),int(control["all_filtered_sites"])) == (5,408169)
assert f"{5/408169:.8f}" == control["IBS0_per_all_site"] == "0.00001225"
totals = [float(x["density220_sum_gt12_cM"]) for x in table(
    "Original_support/figures/_shared/ancibd_v62/KARYOGRAM_PAIR_SUMMARY.tsv")]
assert len(totals) == 8 and f"{min(totals):.1f} {max(totals):.1f}" == "2785.8 2988.3"
pairs={}
for row in table("R2.7/query_coordinates.tsv"):
    name, key = row["iid"].split("__")
    assert name not in pairs.setdefault(key,{})
    pairs[key][name] = float(row["pc1"]), float(row["pc2"])
assert len(pairs)==24
difference = median(dist(pair["IMP"],pair["PHAP"]) for pair in pairs.values())
ref, = [float(row["value"]) for row in table("R2.7/pca_metrics_matched48.csv")
        if row["metric"]=="imputed_vs_pseudohaploid_median" and row["space"]=="PC1-2"]
assert isclose(difference, ref, rel_tol=1e-12) and f"{difference:.5f}" == "0.00308"
profiles = table("Damage_S1/Figure_S1_profiles.tsv")
assert len(profiles) == len({(r["dataset"],r["end"],r["position_from_end"]) for r in profiles}) == 200
observed={}
for r in profiles:
    ratio=100*int(r["mismatches"])/int(r["eligible_bases"])
    assert isclose(float(r["percent"]),ratio,abs_tol=1e-9)
    if int(r["position_from_end"]) == 1:
        observed[r["dataset"],r["end"]] = f"{ratio:.2f}"
for end,group,expected in [("3p","fu",["1.30","1.34"]),("3p","nu",["26.02","23.92"]),("5p","nu",["2.60","3.59"])]:
    assert [observed[p+"_"+group,end] for p in ("ORT15","ORT16")] == expected
states = table("R2.3/data/R2_3_corrected_states.tsv")
results = {r["scope"]+"_"+r["id"]:r for r in states if r["scheme"]=="loco"}
ids = {r["id"] for r in states}
assert len(ids)==30
for key in ids:
    a,b = results["primary_"+key],results["unique_"+key]
    assert 0 <= int(a["covered"])-int(b["covered"]) <= 2
    assert a["delta_pp"]==b["delta_pp"]
print("PASS: 5/408169, 8 IBD totals, 24 PCA distances, 200 terminal profile points, 30 duplicate-key comparisons")
