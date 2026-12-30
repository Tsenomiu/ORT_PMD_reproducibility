# Comparator depth and random thinning

Run `python3 -B R2.2/verify.py` from the archive root (Python 3.11+, standard library). Keep the sibling R2.1 folder. The script recomputes the following six paired sensitivity results from integer counts and interval endpoints, checks all sampling probabilities and per-chromosome marker summaries, and checks the 33 ancIBD panel comparisons. It does not resample reads or rerun imputation.

```text
individual draw depth_seed thin_seed matched_trim5_minus_raw_pp matched_rescale5_minus_raw_pp matched_bamrefine5_minus_raw_pp thin_minus_trim5_pp CI95_low_pp CI95_high_pp thin_minus_trim5_recovery_pp
ORT15 r01 151201 152201 -0.089145 -0.938890 -1.012918 1.158409 0.966053 1.345896 -4.239133
ORT16 r01 161201 162201 -0.110405 -0.770877 -0.797452 1.079397 0.895080 1.265906 -2.359730
ORT15 r02 151202 152202 -0.097482 -0.917608 -1.029238 1.292077 1.086116 1.494268 -6.817236
ORT16 r02 161202 162202 -0.149756 -0.763601 -0.808939 1.192272 0.982600 1.406638 -0.037185
ORT15 r03 151203 152203 -0.076453 -0.925513 -1.024957 1.184104 0.954275 1.411547 -2.682435
ORT16 r03 161203 162203 -0.173400 -0.785526 -0.791611 1.122168 0.962762 1.277953 -1.603188
```

The two experiments change **different libraries**. Each draw starts from the same original deduplicated collapsed single-end BAM (.1), never from an earlier draw. Three seeds are technical replicates, not additional people. All twelve achieved means were within 1% of their target. Matching a mean does not match the same read depths at every position.

## Table S12B: 3′-only-10 versus Trim-5 at matched full-UDG depth

We reused the three imputed full-UDG draws per individual from Table S12A. We held the non-UDG genotypes fixed and compared both trimming settings with the same comparator in each draw. This added comparison concerns imputation agreement only. It did not require new imputation, random thinning of non-UDG reads or new IBD calls.

From the archive root, run:

```sh
python3 -B R2.2/code/matched_trim.py
python3 -B R2.2/code/matched_trim.py --print-table
```

The first command checks the new results against the chromosome counts, the original Trim-5 controls and [the printed panel](../Display_tables/si_18_S12B.tsv). The second prints the reconstructed TSV. Both use only the standard library and the enclosed tables.

NRD was lower with 3′-only-10 than with Trim-5 by 0.51–0.55 percentage points in ORT15 and 0.34–0.37 in ORT16. These are ranges across draws, calculated from unrounded differences. All six paired 95% intervals lay below zero. Each interval describes variation across chromosomes for one individual and draw. The three draws per person are technical repeats. Fig. 3e reports the separate comparison at original full-UDG depth.

Files in [data/matched_trim](data/matched_trim/):

- `marker_keys.tsv`: matched full-UDG records per draw, individual and autosome. After removal of four duplicate records, 77,818,341 unique keys remained. Of these, 245,463 fell outside the allele-frequency bins, leaving 77,572,878 eligible SNPs per comparison. GLIMPSE2_concordance 2.0.0 used full-UDG GT, non-UDG GP, external INFO/AF and no positive GP threshold, as in [R2.1](../R2.1/README.md).
- `chromosomes.tsv`: 264 rows (two people × three draws × two settings × 22 autosomes). RR, RA and AA refer to the full-UDG genotypes. Sum the three error counts for the numerator and subtract RR matches from the eligible count for the denominator. Pool these counts across chromosomes before computing NRD (%) = 100 × numerator / denominator. `matched_nrd.tsv` gives the 12 pooled results. In S12B, Discordant and Denominator are for 3′-only-10; S12A gives the Trim-5 counts.
- `leave_one_out.tsv`: 132 differences after omitting the same chromosome from both settings. `paired_jackknife.tsv`: six observed differences (A = trim3p10, B = trim5; A minus B), jackknife centres, standard errors and paired 95% intervals, in percentage points. The R2.1 jackknife uses the mean of 22 pseudovalues as the centre and 2.080 × SE as the half-width. Negative differences mean closer agreement with the comparator for 3′-only-10.
- `reindexed.tsv`, `shared_digests.tsv` and the final column of `marker_keys.tsv` record file hashes, not genotype calls. `QC.json` records the completed run, including source and runtime fingerprints. Private paths, the original scheduler scripts and external inputs are not included. The offline check validates the records and summaries, not the bytes of unavailable external files.

## Data dictionary

- `data/sources.tsv`: input identifiers, BAM basenames, source depth and counts, SHA-256 of original BAM and index. fu = full-UDG pool, nu = no dedicated UDG pretreatment. `data/{depth,thin}/r01`, `r02`, `r03` contain the three draws in each arm. `draws.tsv` records original seeds, retained probability (12 decimal places), target/observed mean depth, fractional relative error, alignment counts and output hashes. New file headers may change BAM bytes.
- **depth:** thin uncorrected full-UDG to the same individual's uncorrected non-UDG autosomal depth. Use samtools coverage with weights end minus start, rounded to six decimals before calculating the fraction. Table S12A uses four fixed non-UDG inputs. Table S12B adds the paired trimming comparison above. `depth_nrd.tsv` and `depth_effects.tsv` compare original (native) and matched comparator NRD by treatment or A minus B. Positive NRD differences mean worse agreement. See R2.1 for genotype classes and denominators.
- **thin:** retain a random fraction of uncorrected non-UDG reads equal to Trim-5 / uncorrected summed usable FORMAT/DP at 1,100,313 AADR v62 ancIBD markers. Keep the native full-UDG comparator. `thin_nrd.tsv`, `thin_chromosomes.tsv` and `leave_one_out.tsv` give discordance, paired chromosome counts and deletions. Intervals compare thinning minus Trim-5 within the same draw by R2.1's procedure. They do not represent variation over seeds.
- `marker_depth.tsv` and `marker_depth_chromosomes.tsv`: target count, emitted positions, zero depth (including unreported targets), DP ≥1, DP ≥3, summed DP (bases), mean over all targets and percent covered. Depth draw 1 contains 28 datasets, including both native treatment panels; the later draws add only their two new comparators. The thinning draw logs supply the corresponding counts. These are not the REF+ALT retention counts of R2.3.
- `native_segments.tsv`: nine original comparison pairs before strict filtering. StartM, EndM and lengthM are Morgans, length is marker steps. Keep length >12 cM and steps per cM >220. The original full/full reference contains 43 qualifying calls. Per arm, `*_strict_segments.tsv` gives the new qualifying calls in cM and bp; `panel_qc.tsv` checks all autosomes, genotypes, frequencies, alleles and map; `*_comparisons.tsv` reports unmerged counts, summed lengths and map percentage. For overlap, union intervals within chromosome first. For X_vs_Y, shared is their intersection, recovered (%) divides by X's union length, only and query_only refer to X and Y respectively, Jaccard divides by their combined union. Full/full is a comparison, not truth. All differences labelled pp are percentage points.
- `PROVENANCE.tsv`: imported source and archive SHA-256 values. Host directories in thinning tables were reduced to basenames. The portable Python wrappers retain the analytic operations and remove private scheduler, path and processor-affinity requirements; the two original GLIMPSE scripts retain their MIT notice.

## Optional external rerun

Only run with external data, in new work directories. No BAMs, VCFs, panel files or third-party binaries are redistributed. The original runs used samtools 1.13, bcftools 1.16, GLIMPSE 1.1.1, GLIMPSE2 concordance 2.0.0 and ancIBD 0.7. For each arm, draw and person, replace the example values below. The dry plan only prints the exact samtools -s argument.

```sh
python3 -B R2.2/code/draw.py depth r01 ORT15 bams draw01 --plan
python3 -B R2.2/code/draw.py depth r01 ORT15 bams draw01
python3 -B R2.2/code/draw.py thin r01 ORT15 bams thin01 --panel resources.json --reference hs37d5.fa
```

Input BAM and BAI bytes must match sources.tsv. The thinning check uses bcftools mpileup against the marker targets with -I -E --ignore-RG -q 30 -Q 20 -d 250 -a FORMAT/DP. The portable draw driver uses the recorded per-person target and remeasures the draw. For imputation, set ORT_REF_DIR to a folder with indexed hs37d5, Phase 3 v5b reference, constrained site alleles and b37 maps laid out as in config.example.sh. Put GLIMPSE tools and tabix on PATH. The shell scripts use 2-Mb windows, 200-kb buffers, phase seed 15052011, and one thread. Keep draw labels unchanged.

```sh
export ORT_CONFIG="$PWD/R2.2/code/config.example.sh"
for c in {1..22}; do
  bash R2.2/code/run_glimpse1_chromosome.sh ORT15_fu_matched_r01 ORT15 draw01/ORT15_fu_matched_r01.bam "$c" imputed
done
bash R2.2/code/concat_glimpse1_autosomes.sh ORT15_fu_matched_r01 imputed
```

Use Bash with fail-fast behaviour and unique output paths. Flat input folders for the following commands contain indexed `P_fu_matched_r01.imputed.allchr.vcf.gz` or `P_nu_thin5_r01.imputed.allchr.vcf.gz` for both individuals (use links to per-dataset output files and indexes). Use the shared panel made by the R2.1 driver. Compile check.cpp and thin_keys.cpp with C++17, -O2 and -lz into ./check and ./thin_keys respectively. Identical duplicates may be removed only at the four known keys; the thinning driver adds DS = GP1 + 2GP2 to four decimals.

```sh
python3 -B R2.1/code/compare.py depth flat_inputs depth01_nrd ./check --shared native_run/shared --draw r01
python3 -B R2.1/code/compare.py depth flat_inputs trim01_nrd ./check --shared native_run/shared --draw r01 --matched-trim
python3 -B R2.1/code/compare.py thin flat_inputs thin01_nrd ./thin_keys --shared native_run/shared --draw r01
python3 -B R2.2/code/anc_driver.py depth r01 depth_vcfs.tsv resources.json depth01_ibd
python3 -B R2.2/code/anc_driver.py thin r01 thin_vcfs.tsv resources.json thin01_ibd
```

For S12B alone, use the `--matched-trim` command with the saved imputed full-UDG comparator files and the shared non-UDG inputs from R2.1. Repeat with `r02` and `r03` and separate output directories. The option checks all six genotype-class counts per autosome, person, draw and treatment against the supplied chromosome rows. It does not run imputation or ancIBD.

anc_driver.py needs NumPy, h5py and ancIBD-run. Use indexed, phased GT/GP VCFs before concordance filtering. The TSV columns are iid and source_vcf. List ORT15 first then ORT16; for depth, append to each person in order _fu_matched_r01, _nu_raw, _nu_trim5, _nu_rescale5, _nu_bamrefine5. For thin append _fu_raw then _nu_thin5_r01. The driver checks all chromosome panels and reproduces strict call boundaries against the saved segments. Use the original AADR v62 / 1000 Genomes intersection. The resource JSON contains totals.exact = 1100313, map_output and map_output_sha256, and chromosomes keyed "1" to "22". Each chromosome object has exact_join_markers, marker_path (two columns without header: chromosome, position), af_path (header chr, pos, ref, alt, af), map_positions_path (position and Morgans) and corresponding marker_sha256, af_sha256 and map_positions_sha256. map_output is the ancIBD genetic-map input. Supply paths for your system and hashes for the original resources. ancIBD uses --min 8 --ibd-in 1 --ibd-out 10 and AF_ALL before strict filtering. Portable wrappers were checked for syntax and dry-run behaviour; the server-scale analysis was not rerun for packaging.

The [resource adapter](../External_inputs/README.md) verifies panel sizes and constructs the private JSON with totals.exact from the R2.5 template and external inputs.
