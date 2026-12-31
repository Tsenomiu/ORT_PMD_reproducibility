# Original support for the revised manuscript

This local module combines unchanged source material with the revised Table 1 and the verified library-QC correction. The original v1.2.2 software release has DOI **10.5281/zenodo.22502035** (annotated tag object cb6080a, release commit 888c579; original compressed archive MD5 ae578a77e83df29e4a026e32886a51e5). That DOI does **not** identify the revised bundle. The retained code and derived tables are subject to the included original MIT notice in `LICENSE`. No reference genomes, individual-level reference genotypes, raw reads or third-party tools are bundled.

## Offline checks

Run in this module with Python 3.10+ and Bash:

```sh
python3 -B check_support.py
```

This checks the five corrected chromosome templates and 55 unmodified source files against the original SHA-256 manifest; checks shell syntax, Python parsing, all 20 Table 1 rates and both r² columns, the ORT16-c read length, IBD intervals, kinship, haplogroup and PCA summaries; and runs 12 mitochondrial workflow tests including nested-input rejection. It neither remaps sequencing reads nor calls genotypes. `provenance.tsv` records the archived **input** hashes and indicates which files were changed or subsetted. The enclosing archive's integrity manifest covers the revised copies and additions.

To regenerate the supported plots in a new directory from local inputs, use an environment containing the packages in `requirements.txt` and run:

```sh
PYTHON=python3 sh render.sh ./check_plots
```

This builds Figures 4, 5 and 7 plus Supplementary Figures S7 and S8. Poppler's pdfinfo, if installed, checks each page count. Figures 4 and S8 also write the data displayed. The sole Figure 4 source change increases the top and right margins to keep titles inside the canvas. Its displayed values are identical to the unmodified build. Figure 7 uses the original 48 query coordinates and **aggregate** reference backgrounds. The individual-level reference scatter requires the external AADR panel; this export does not recreate it exactly. Rebuilt plots are checks, not a replacement for the submitted artwork.

## Data dictionary and source decisions

- **Table 1:** `data/table1/Table_1_v09.tsv` lists one row per individual and non-UDG state. The comparator is that individual's independently imputed uncorrected full-UDG data. The 20 rows retain the manuscript's v08 numbers; counts and the shared-check flag were cross-checked against the R2.1 Figure 3 table `NRD_counts.tsv`. NRD (%) = 100 × discordant / denominator. The denominator counts evaluable pairs with at least one non-reference genotype. In v1.4.0, shared_check is yes for all 20 rows. The counts are unchanged; see R2.1/data/all10 for the shared-SNP comparison. All 20 rates use unrounded counts, including ORT16 uncorrected (435,530 / 2,792,769, displayed as 15.59%). Do not substitute the archived rounded NRD table.
- **r²:** `rsquare_all16.json` holds 16 original GLIMPSE2 bin summaries. Four `conc_*.rsquare.grp.txt.gz` files and `end_specific.sha256` preserve the original 24 August 2026 3′-only summaries and checksums. Column order: bin, n, mean frequency, best-guess r² (c4), dosage r² (c5). Use n-weighted means over bins 1–8 (MAF ≥0.1%); do not include bin 0. All 40 displayed r² entries were checked directly against these inputs. These are not new shared-SNP r² estimates.
- **QC and contamination:** `data/summary/qc` supplies library, read-set and contamination summaries. In `library_qc.tsv`, the legacy column mean_fragment_bp denotes mean retained-read length, not fragment length. ORT16 full-UDG library c had been missing from the archived length column. The corrected value and corresponding note come from the 12 September 2026 Table S1 recovery audit. `ORT16_c_retained.tsv` contains only counts from the three original AdapterRemoval 2.3.2 reports: 1,678,355,582 retained nucleotides / 27,591,314 retained reads = 60.8 bp. Full-UDG terminal frequencies refer to the merged sample, not independent libraries. ANGSD X heterozygosity is a contamination check, not genetic sex estimation. The X/autosome sex ratios are reported in the manuscript; no calculation script was found in v1.2.2.
- **IBD:** `data/summary/ancibd` contains the original 64 ordered comparisons and the eight-row asymmetric subset used in Table S5. In these files, density220 means >220 SNPs/cM; gt12 means >12 cM. Recovery columns in these original files use the whole callable map span (3538.8511 cM), **not** the interval-overlap denominator of R2.5. `figures/_shared/ancibd_v62` contains the 22-autosome map metadata, segment rows and pair summaries; filter the segment table to >12 cM for Figure 5.
- **Kinship and mtDNA:** `data/summary/kinship` contains only the primary READv2 focal row (autosomes plus X and Y; 169,172 jointly observed SNPs) and KING/IBS0 summaries. Reproducing the original primary normalisation would require restricted nonfocal genotypes. The corrected secondary panels are in R2.4. The original chromosome 1 check is retained here for comparison; use R2.4/IBS0 for the 22-autosome sensitivity analysis. The mitochondrial tables cover haplogroup calls, pairwise SNP comparison, the artificial rCRS spacer at 3107 and aggregate support at 4215 and 7028. They do not by themselves establish parent direction.
- **PCA:** query identifiers encode representation (IMP, PHAP), person, library (fu, nu) and state (raw = uncorrected; rescaled = Rescale-12). `data/processed/pca` records the marker and reference counts, and `data/summary/pca` contains the eigenspectrum.

## Boundary with external and revised workflows

The archived workflow directories are parameterised reference scripts for the standard runs, not an automatic raw-to-final pipeline. They require the tools and versioned panels in Table S9 and the original release documentation. Review each script's usage, copy `workflows/config.example.sh` to a private location, set local paths and export ORT_CONFIG. Use a new output directory. No analysis stage is invoked by the checks.

1. Stages 01–03 cover mapping, duplicate removal, contamination and standard correction. The ENA study PRJEB112497 contains pre-mapping FASTQs already processed by AdapterRemoval. Do not apply AdapterRemoval twice. Use the original collapsed-only class for primary imputation, IBD and mitochondrial calling. Never combine nested read-set alternatives. Stage 05 covers GLIMPSE v1 phasing and imputation; concordance uses GLIMPSE2.
2. Stage 07 covers the original ancIBD matrix; stage 08 only KING/IBS0. Stage 09 verifies canonical full-UDG BAMs and their archived checksums before haploid calling. A fresh alignment can differ bytewise. Do not bypass that safeguard or present such a file as the archived input. Stage 10 documents the matched PCA projection; exact reference data and the original stochastic pseudo-haploid draws are not provided.
3. Use the revision modules, not v1.2.2, for R2.1 common-SNP NRD, R2.2 depth/thinning, R2.3 corrected allele extraction, retention and uncertainty, R2.4 kinship uncertainty and secondary panels, R2.5 overlap and end-specific IBD, and other revised evidence. Superseded extraction and secondary READv2 scripts are deliberately absent. The old Figure 1/2/3/6 generators are not used.

The original stage 07 site-catalog helper now intersects one chromosome (-r) with the marker list (-T), rather than combining two region selectors. Empty and wrong-chromosome outputs are rejected. Optional regression with bcftools on PATH: `python3 -B workflows/07_ancibd/test_catalog_query.py`. This uses synthetic sites only and does not run ancIBD. The R2.5 wrapper already used the intersection.
