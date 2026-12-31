# Common-SNP imputation agreement and Figure 3

## Reproduce from supplied counts

Use Python 3.11+ from the `revision/` directory. No local path, server, genome or reference panel is needed for the first command.

```sh
python3 -B R2.1/verify.py
python3 -B R2.1/figure3/plot_Figure_3.py --out rebuilt_figure3
```

The plotter additionally needs NumPy and Matplotlib. The [figure source guide](figure3/README.md) explains the 16 original r² series, 20 NRD rates and two paired intervals. All ten non-UDG treatments per person had the same NRD numerator and denominator on the shared SNP set as in the original comparisons. This check did not recompute r².

## Data dictionary

Use `data/all10/` for the complete shared-SNP analysis. The earlier seven-treatment files in `data/` remain as inputs to the R2.2 controls. The verifier checks that those NRD counts match the corresponding rows in the complete tables.

- `data/common_eligibility.tsv`: one row per person and autosome, including shared unique CHROM/POS/REF/ALT keys, repeated keys, omissions and SNPs outside the frequency bins. For each person 77,818,341 minus 245,463 gives 77,572,878 eligible comparisons. The original comparison counted four extra concordant reference homozygotes.
- `data/panel_phase.tsv`: five repeated panel keys, allele frequency (AF), alternate count (AC) and number of people whose phased order or dosage differed. Only chr12:6608369 C>A differed in phase order, with unchanged dosage for all 2,504 panel individuals. This check concerns external frequencies only, not imputation or study GT.
- `data/all10/common_nrd.tsv`: full-UDG comparator genotype classes RR, RA, AA (reference homozygote, heterozygote, alternate homozygote), with matching or discordant non-UDG calls. The six cells sum to eligible. NRD (%) = 100 × sum of errors / (eligible − RR matches). Fixed SNPs do not imply fixed NRD denominators. Submitted results are count-based before rounding. `shift_pp` is common minus original, not a difference between methods. All 20 shifts are zero.
- `data/all10/marker_keys.tsv`: aggregate marker counts for the three additional treatments (Rescale-10, Rescale-12 and bamRefine-10) by person and chromosome. For each treatment the four repeated rows were removed before applying the frequency bins. No individual marker identifiers are included.
- `data/all10/chromosomes.tsv`: genotype-class counts for 2 people × 10 treatments × 22 autosomes. The verifier reconstructs all 20 pooled estimates from these 440 rows. `data/contrasts.tsv` gives ten selected A minus B differences in percentage points (pp).
- `data/all10/leave_one_out.tsv` and `data/all10/paired_jackknife.tsv`: 88 paired deletions and four intervals for 3′-only-10 minus Trim-5 and bamRefine-5 minus Rescale-5 in each person. Pool integer counts before taking each ratio. For each autosome omit it from both arms; the 22 pseudovalues are 22 × pooled − 21 × deleted difference. Report the observed pooled difference separately from the pseudovalue mean. The interval is that mean ± 2.080 × standard error of the mean of pseudovalues. This is within-genome uncertainty, not replication across people.
- `PROVENANCE.tsv` lists source and archived SHA-256 values for the imported analytical files. The public merge source now accepts all ten treatments. The aggregate files contain no raw reads, individual genotypes or private input hashes.

## Optional recomputation from external inputs

Requires indexed bgzip VCFs, C++17 with zlib, bcftools 1.16, tabix, bgzip and GLIMPSE2_concordance v2.0.0 (commit 3bed6d9) on PATH. Full VCFs are **not** included. The native arm uses one frequency panel, one independently imputed uncorrected full-UDG comparator and ten non-UDG target files per person. Place the following in a new input directory, with indexes:

- `panel.vcf.gz`: 1000 Genomes Phase 3 b37 SNP panel with INFO/AF and all 2,504 phased genotypes. Verify the build and chromosome naming (1–22).
- For each P = ORT15, ORT16: `P_fu_raw.vcf.gz` (GT) and `P_STATE.vcf.gz` (GT, GP and DS) with STATE in raw, trim5, trim10, trim3p5, trim3p10, bamrefine5, rescale5, rescale10, rescaled (Rescale-12), bamrefine10. All study VCFs must carry that person's sample ID. The same chromosome, position and alleles must match; FORMAT conflicts in study duplicates are not allowed.

```sh
python3 -B R2.1/code/test_keys.py
c++ -std=c++17 -O2 R2.1/code/common.cpp -o common
python3 -B R2.1/code/compare.py native inputs native_run ./common
```

The first command is a **synthetic** test of all three C++ utilities, including R2.2, testing alternate alleles at one coordinate, exact duplicates, conflicting records and dosage; no human data required. Set CXX to a suitable compiler if needed. The last command needs substantial fresh storage for temporary uncompressed chromosomes and indexed shared VCFs. Choose paths without spaces. The serial wrapper drops panel genotypes only after checking repeated-key frequencies and dosage; the merge retains exact keys by person. The native driver checks 440 single-autosome comparisons, then verifies pooled counts and paired jackknife intervals from those same archived counts. GLIMPSE2 used comparator GT, target GP, --af-tag AF, bin edges 0, .001, .01, .02, .05, .1, .2, .3, .4, .5 and the default zero GP filter. The wrapper compares all six cells with saved observations and leaves `native_run/shared` for the control arms. Files common0–17 keep the earlier numbering; common18–20 and common21–23 hold the additional targets for ORT15 and ORT16, respectively. No known-genotype reference is implied. This packaging check did not repeat the original server-scale run.

For private GT/GP targets that require dosage reconstruction, see [the input adapter](../External_inputs/README.md) before starting external comparisons.
