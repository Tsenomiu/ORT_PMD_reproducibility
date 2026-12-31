#!/usr/bin/env python3
"""Check local evidence only. No bioinformatics tools, genome data or network are used."""
from collections import Counter
from pathlib import Path
import ast, csv, gzip, hashlib, json, math, subprocess, sys

ROOT = Path(__file__).resolve().parent
def need(ok, label):
    if not ok:
        raise SystemExit("FAILED: " + label)

def table(name):
    with (ROOT / name).open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))

def read(name):
    return (ROOT / name).read_text(encoding="utf-8")

def validate():
    files = table("provenance.tsv")
    copies = [r for r in files if r["scope"] == "unmodified"]
    for row in copies:
        item = ROOT / row["local_path"]
        need(hashlib.sha256(item.read_bytes()).hexdigest() == row["v1.2.2_file_sha256"], row["local_path"])
    need(len(copies) == 55, "source coverage")
    subprocess.run(["bash",str(ROOT/"workflows/test_config.sh")],check=True)
    lengths = table("data/summary/qc/ORT16_c_retained.tsv")
    total = sum(int(x["retained_nucleotides"]) for x in lengths)
    n = sum(int(x["retained_reads"]) for x in lengths)
    qc = table("data/summary/qc/library_qc.tsv")
    item = next(r for r in qc if r["individual"]=="ORT16" and r["library"]=="full-UDG library c")
    need((total,n)==(1678355582,27591314) and f"{total/n:.1f}"==item["mean_fragment_bp"]=="60.8","S1 retained length")
    for path in sorted(ROOT.rglob("*.py")):
        ast.parse(path.read_text(encoding="utf-8"), filename=path.name)
    for path in sorted(ROOT.rglob("*.sh")):
        subprocess.run(["bash", "-n", str(path)], check=True)
    print("PASS: original source hashes, Python parsing and shell syntax", flush=True)
    bins = json.loads(read("data/table1/rsquare_all16.json"))
    states = table("data/table1/Table_1_v09.tsv")
    nrds = {r["individual"]+"_"+r["key"]: r for r in states}
    need(len(nrds)==len(states)==20 and len(bins)==16, "state cardinality")
    need(all(r["shared_check"]=="yes" for r in states), "all 20 shared comparisons")
    for item in read("data/table1/end_specific.sha256").strip().splitlines():
        expected, filename = item.split()
        path = ROOT / "data/table1" / filename
        need(hashlib.sha256(path.read_bytes()).hexdigest()==expected, filename)
        key = filename.removeprefix("conc_").split(".")[0]
        need(key not in bins and nrds[key]["r2_source"]=="end_specific_bins_1_to_8", key)
        bins[key]=[]
        with gzip.open(path,"rt") as handle:
            for line in handle:
                b,n,maf,bg,ds = line.split()
                bins[key].append(dict(bin=int(b),n=int(n),meanMAF=float(maf),c4=float(bg),c5=float(ds)))
    need(set(nrds)==set(bins),"r² inputs")
    for key, row in nrds.items():
        need(f'{100 * int(row["discordant"]) / int(row["denominator"]):.2f}' == row["NRD_percent"], key+" NRD")
        data = [b for b in bins[key] if 1 <= b["bin"] <= 8]
        need(len(data)==8 and {b["bin"] for b in data}==set(range(1,9)), key+" bins")
        for c, name in (("c4","bestguess_r2"),("c5","dosage_r2")):
            value = sum(b[c]*b["n"] for b in data)/sum(b["n"] for b in data)
            need(f"{value:.4f}" == row[name], key+" "+name)
    print("PASS: Table 1, 20 NRD ratios and all 20 dosage/best-guess r² pairs from 16 primary + four end-only bin tables.")
    ref = json.loads(read("figures/_shared/ancibd_v62/resource_manifest_minimal.json"))
    need(len(ref["chromosomes"])==22 and ref["totals"]["exact"]==1100313, "marker resource")
    need(round(ref["callable_first_to_last_span_cM"],2)==3538.85, "map")
    grid = table("data/summary/ancibd/cross_treatment_pair_summary.tsv")
    asym = table("data/summary/ancibd/asymmetric_fulludg_raw.tsv")
    need(len(grid)==len({(r["iid1"],r["iid2"]) for r in grid})==64, "IBD grid")
    need(len(asym)==8 and all(r in grid for r in asym), "asymmetric anchor")
    base = next(r for r in grid if r["iid1"]=="ORT15_fu_raw" and r["iid2"]=="ORT16_fu_raw")
    need(int(base["density220_n_gt12"])==43 and round(float(base["density220_sum_gt12_cM"]),2)==3042.26, "IBD baseline")
    groups = table("figures/_shared/ancibd_v62/KARYOGRAM_PAIR_SUMMARY.tsv")
    seg = table("figures/_shared/ancibd_v62/KARYOGRAM_SEGMENTS_DENSITY220.tsv")
    need(len(seg)==383 and len(groups)==8 and all(float(x["snp_per_cM"])>220 for x in seg), "segment inputs")
    hits = Counter()
    for g in groups:
        passed = [x for x in seg if x["direction"]==g["direction"] and x["method"]==g["method"] and float(x["length_cM"])>12]
        need(len(passed)==int(g["density220_n_gt12"]), "segment count")
        need(math.isclose(sum(float(x["length_cM"]) for x in passed),float(g["density220_sum_gt12_cM"]),abs_tol=1e-5), "segment sum")
        need(not any(x["chromosome"]=="19" for x in passed), "chromosome 19")
        hits[g["direction"]] += any(x["chromosome"]=="22" for x in passed)
    need(hits=={"fu_x_nu":2,"nu_x_fu":4}, "chromosome 22")
    print("PASS: Fig. 4 (64 pairs, eight asymmetric), Fig. 5 (all eight count and length totals; zero chromosome 19 rows and 2 + 4 chromosome 22 rows).")
    result = table("data/summary/kinship/READv2_primary_only.tsv")
    need(len(result)==1 and result[0]["analysis"]=="primary_chr1_22_X_Y", "READv2 selection")
    primary=result[0]
    need(primary["OverlapNSNPs"]=="169172" and primary["First_Degree_Subtype"]=="Parent-offspring" and round(float(primary["KinshipCoefficient"]),4)==0.2310 and round(float(primary["Perc_Win_1stdeg_P0"]),4)==0.1341, "primary READv2")
    king=table("data/summary/kinship/king_ibs0_summary.tsv")
    need([(int(k["sites"]), int(k["IBS0"])) for k in king]==[(5272558,17988),(324285,36)], "IBS0")
    need(all(round(int(k["IBS0"])/int(k["sites"]),5)==float(k["observed_IBS0_per_site"]) for k in king), "IBS0 rates")
    print("PASS: primary READv2 and KING/IBS0 summary checks.")
    haps=table("data/summary/mtdna/haplogrep_classification.tsv")
    need([(r["sample"],r["haplogroup"],round(float(r["quality_score"]),3)) for r in haps]==[("ORT15","D4o1",0.891),("ORT16","D4o1",0.911)], "haplogroups")
    pcs=table("figures/figure_07_pca/inputs/query_coordinates.tsv")
    need(Counter(x["representation"] for x in pcs)=={"IMP":24,"PHAP":24} and len({x["iid"] for x in pcs})==48,"PCA query rows")
    axes=[float(x) for x in read("data/summary/pca/pca_aadr_matched48.eval").split()]
    need([round(100*x/sum(axes),2) for x in axes[:4]]==[6.45,4.37,1.53,1.04],"variance explained")
    design={r["metric"]:int(r["value"]) for r in table("data/processed/pca/projection_build_summary.tsv") if r["metric"] in {"reference_individuals","reference_populations","smartpca_markers_used"}}
    need(design=={"reference_individuals":985,"reference_populations":154,"smartpca_markers_used":1113348},"PCA design")
    print("PASS: D4o1 assignments; Fig. 7 query counts, reference summary and PC1–4 variance.",flush=True)
    subprocess.run([sys.executable,"-B",str(ROOT/"workflows/09_mtdna/test_mtdna_workflow.py")],check=True)

if __name__ == "__main__":
    validate()
