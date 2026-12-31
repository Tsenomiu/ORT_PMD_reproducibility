# R2.4 | Kinship uncertainty and subtype sensitivity

From the directory containing R2.4: `python3 -B R2.4/verify.py` (Python 3.10+, standard library). The check recreates HRC state and paired intervals from 1,104 supplied estimates in a temporary directory; it checks the original point estimates, four-state matched-site digests, both Figure 6 inputs, READv2 calculations and threshold behavior. It does not infer new genotypes or estimate a new cemetery normalization median.

Run `python3 -B R2.4/check_guards.py` to test failure on misordered reference coordinates, duplicate positions and missing chromosome deletions, and rejection of transitions from the transversion panel.

## TKGWV2 source tables

All files are tab-delimited. ORT15 and ORT16 are compared in four directions. fu = full-UDG; nu = non-UDG (no dedicated pretreatment). 15nu_16fu and 16nu_15fu put the non-UDG library first. Each direction has raw, trim5, bamrefine5 and rescale5 estimates. Native = sites passing that state’s filters; shared = final sites common to the four states in that direction; shared_tv additionally requires transversions. Do not pool directions as independent observations.

- `TKGWV2/tkgwv2_pair_results.tsv`: 16 archived point estimates; `R2_4_TKGWV2_reproduction.tsv` reproduces their HRC, classification, n, counts0 and counts4. The last two are discordant and concordant pseudo-haploid calls, summing to n.
- `R2_4_TKGWV2_panels.tsv`: site counts, number of transversions and SHA-256 of ordered final sites (1-byte chromosome, 4-byte big-endian position and A1/A2 ASCII). Matching digests across all four treatments are required separately for shared and shared_tv.
- `estimates.tsv`: omit=0 uses all autosomes; 1–22 omit the named autosome. The original inner single-marker deletion of the TKGWV2 v1.0b estimator is retained within each calculation. `R2_4_TKGWV2_states.tsv` (48 states) and `R2_4_TKGWV2_contrasts.tsv` (60 paired contrasts) report halved relatedness, jackknife SE, full-data estimate ± t(21, 0.975) × SE, bias-corrected centre and deletion extrema. Contrast signs follow their names. shared_tv_minus_shared uses treatment-minus-raw differences in the two panels. 0.1875 is the code's unrounded first-degree boundary.
- `Figure_6/`: see its README. Run `python3 -B R2.4/Figure_6/plot_Figure_6.py --output-dir NEW_DIRECTORY` with ReportLab, Poppler and DejaVu Sans. The supplied vector PDF and 600-dpi PNG are siblings of that directory. The PNG reproduced byte-for-byte in the validation environment. Rendering can vary with fonts/software.

## READv2 source tables

- `READv2/primary_focal.tsv` is the unchanged focal row from the separate primary 21-person panel (including X and Y); it is not a result of the corrected secondary panel. Do not use the old secondary outputs from the previous release.
- The two `R2_4_READv2_corrected22_*` files tabulate joint calls/mismatches by autosome and the five normalizations per corrected 22-person panel. The numeric chromosome sort restores joint data on chromosomes 19, 21 and 22. Fixed independent pseudo-haploid draws: allsites 241501, transversions 241602. Joint calls: 165,350 and 32,557. The 230 evaluable pairs refer to this secondary calculation; they are not the 210 primary pairs.
- `windows.tsv` contains focal mismatch counts per native 20-Mb slice. Blank raw_p0 indicates no overlap. Retain the program's boundary convention: a boundary marker can occur in successive windows but is counted once genome-wide. Raw P0 = mismatches / jointly called SNPs. Normalized P0 = raw P0 / median. Kinship = 1 − normalized P0. Effective SNP count = overlap × median. Eligibility requires first degree (0.625 ≤ normalized P0 < 0.8125) and ≥10,000 effective SNPs. The fraction of informative windows outside [0.625, 0.90625] is compared with subtype thresholds 0.30 and 0.35. Only the all-site panel met subtype requirements.
- Each alternative median excludes the focal row alone, or additionally excludes baseline close pairs (P0 normalized <0.90625 with ≥10,000 effective sites, or without the support filter), or the broader set (all close plus normalized P0 ≤0.953125 with ≥3,000 effective sites). The check recalculates focal results conditional on supplied medians. Rebuilding the medians requires restricted cohort inputs; no nonfocal identities, genotypes or pair tables are provided.

## IBS0 across all 22 autosomes

`IBS0/autosomes.tsv` contains two rows per autosome for ORT15 and ORT16. `IBS0/overall.tsv` pools counts before division. The comparison used the existing imputed genotypes from uncorrected, collapsed-only full-UDG libraries (GLIMPSE 1.1.1; 1000 Genomes Phase 3, GRCh37).

- `all_common`: 17,988 opposite homozygotes (0/0 vs 1/1 in either order) among 5,272,558 complete diploid records with panel allele frequency 0.1–0.9 inclusive (0.34116%). This is the original Figure 6b comparison. Heterozygotes stay in the denominator. The historical count includes an additional record at a repeated position on chromosome 9; `sites` counts records, not distinct positions.
- `both_GP99`: 408 of 4,207,191 records (0.00970%) after requiring a maximum genotype posterior probability of at least 0.99 in each individual. This subset is a sensitivity check, not an independent sample or a new KING estimate.

`observed` = IBS0 / sites; `percent` = 100 × observed. The unrelated benchmark is the mean of 2p²(1−p)² for panel frequency p over the records in that row. The full-sibling benchmark is one quarter of this mean. The last column divides the observed rate by the full-sibling benchmark; it is not a relationship probability. The offline check verifies counts, rates, ratios and record-weighted chromosome expectations for each filter. Recalculating the benchmarks from individual allele frequencies requires external inputs.

**Chromosome 1 precision note.** The filtered count is unchanged (36/324,285). The full-sibling benchmark rounds to 0.01792. The unrelated benchmark (0.0716928901) rounds to 0.07169, not the historical 0.07168. Multiplying the rounded sibling value by four gives 0.07168, but the source of the earlier difference is unconfirmed. Neither observed count depends on these benchmarks.

**Optional replay from authorized genotypes.** From inside `revision/`, set `OUT` to the private directory containing the original all-autosome query. Rebuild both TSVs into a new subdirectory:

```sh
python3 -B R2.4/IBS0/rebuild.py "$OUT/common_raf01_09.tsv" "$OUT/ibs0_all22"
```

Input: headerless, tab-delimited CHROM POS RAF GT GP GT GP, chromosomes 1–22, common RAF only, complete biallelic diploid calls with three comma-separated probabilities per individual. Keep repeated positions. The script rejects incomplete panels and existing output directories. The offline check uses synthetic input, not individual genotypes.

To prepare the query, use `Original_support/workflows/08_kinship/run_king_ibs0.sh` with the two original indexed full-UDG imputed VCFs and a new private output directory (`ORT_CONFIG` must specify BCFTOOLS and PYTHON). That wrapper calls `Original_support/workflows/08_kinship/summarize_king_ibs0.py` for the historical outputs. Use its **all-autosome** query above, not its chromosome 1 subset.

## Optional upstream replay for TKGWV2 and READv2 with external inputs

Use Linux, the matching dependencies below and a **new private scratch directory** per task. Only the aggregate checks above run without external data. Workflows are path-portable adaptations of the analysis scripts, not the original scheduler bundles. Fixed host-specific CPU pinning was removed; resource declarations remain. Nextflow DSL2, local executor (24.10.0 was used). Run a single workflow at a time. Do not overwrite earlier results.

Set `MODULE` to this module’s absolute directory, `WORKFLOW` to the absolute workflow directory, and `ROOT` to the absolute directory of authorized inputs. Template paths begin with the literal placeholder `${ROOT}`; all basenames and checksums must match. `original_manifest_sha256` identifies the original private run manifest, not the path-portable template. Do not distribute generated manifests, native logs or whole-cohort files.

```sh
python3 -B "$MODULE/resolve_manifest.py" "$WORKFLOW/inputs.template.json" "$ROOT" inputs.json
nextflow run "$WORKFLOW/main.nf" --inputs "$PWD/inputs.json" --outdir "$PWD/results"
```

Choose either `TKGWV2/workflow` or `READv2/workflow`. These wrappers have not been rerun on genotype data after adapting paths.

**TKGWV2** (12 CPU slots, 24 GB): Python 3.8+, GNU C++14 with OpenSSL libcrypto headers. Requires all 16 archived PED/MAP pairs and the GRCh37-compatible Phase 3 East Asian FRQ in the layout in the template. CXX defaults to g++. `score.cpp` independently implements the original plink2tkrelated.R arithmetic (revision c8638d47d3143b82ec969259df66e16f63b2b0ae), checking ordered MAP data, duplicate frequency positions, allele eligibility and full native agreement before calculating intervals.

**READv2** (4 CPU slots, 8 GB): Python 3.8.10, NumPy 1.24.4, pandas 2.0.3, Matplotlib 3.7.5, plinkio 0.9.8, pileupCaller 1.5.4.0, PLINK v1.90b6.24, READv2 tag 2.1.0 (internal 2.01), AADR v62.0 target SNP and BED, and original 22-sample pileup. The template retains executable and data hashes, omitting the original private ancillary wrapper and scheduling interpreter. Use symbolic links for software if needed. The caller assigns anonymous labels at nonfocal positions; ORT15 and ORT16 must be samples 10 and 11 in the original order. Do not substitute another cohort. The code checks sorted rows for byte equality, joint depths, call order, alleles, chromosome completeness, PLINK transfer, and agreement with READv2 native focal outputs. Keep all native results private.
