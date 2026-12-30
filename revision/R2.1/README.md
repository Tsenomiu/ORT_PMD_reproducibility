# Common-SNP imputation agreement and Figure 3

## Reproduce from supplied counts

Use Python 3.11+ from the archive root. No local path, server, genome or reference panel is needed for the first command.

```sh
python3 -B R2.1/verify.py
python3 -B R2.1/figure3/plot_Figure_3.py --out rebuilt_figure3
```

The plotter additionally needs NumPy and Matplotlib. The [figure source guide](figure3/README.md) explains the 16 original r² series, 20 NRD rates and two paired intervals. Figure 3 was regenerated from these inputs and its PNG matched the working manuscript figure byte for byte. The shared-SNP analysis covered seven non-UDG treatments per person. It did not recompute r² or the remaining six NRD rates.

## Data dictionary

- `data/common_eligibility.tsv`: one row per person and autosome, including shared unique CHROM/POS/REF/ALT keys, repeated keys, omissions and SNPs outside the frequency bins. For each person 77,818,341 minus 245,463 gives 77,572,878 eligible comparisons. The original comparison counted four extra concordant reference homozygotes.
- `data/panel_phase.tsv`: five repeated panel keys, allele frequency (AF), alternate count (AC) and number of people whose phased order or dosage differed. Only chr12:6608369 C>A differed in phase order, with unchanged dosage for all 2,504 panel individuals. This check concerns external frequencies only, not imputation or study GT.
- `data/common_nrd.tsv`: full-UDG comparator genotype classes RR, RA, AA (reference homozygote, heterozygote, alternate homozygote), with matching or discordant non-UDG calls. The six cells sum to eligible. NRD (%) = 100 × sum of errors / (eligible − RR matches). Fixed SNPs do not imply fixed NRD denominators. Submitted results are count-based before rounding. `shift_pp` is common minus original, not a difference between methods. All 14 shifts are zero.
- `data/contrasts.tsv`: A minus B in percentage points (pp). `chromosomes.tsv`: raw genotype-class counts for 2 people × 2 treatments × 22 autosomes. `leave_one_out.tsv` and `paired_jackknife.tsv` report paired 3′-only-10 minus Trim-5 differences. Pool integer counts before taking each ratio. For each autosome omit it from both arms; the 22 pseudovalues are 22 × pooled − 21 × deleted difference. Report the observed pooled difference separately from the pseudovalue mean. The interval is that mean ± 2.080 × standard error of the mean of pseudovalues. This is within-genome uncertainty, not replication across people.
- `PROVENANCE.tsv` lists source and archived SHA-256 values for the imported analytical files. This module uses the verified v1.2.3 comparisons and the exact v1.2.0 merge source approved by the duplicate audit. Newly packaged drivers replace host-specific orchestration.

## Optional recomputation from external inputs

Requires indexed bgzip VCFs, C++17 with zlib, bcftools 1.16, tabix, bgzip and GLIMPSE2_concordance v2.0.0 (commit 3bed6d9) on PATH. Full VCFs are **not** included. The native arm uses one frequency panel, one independently imputed uncorrected full-UDG comparator and seven non-UDG target files per person. Place the following in a new input directory, with indexes:

- `panel.vcf.gz`: 1000 Genomes Phase 3 b37 SNP panel with INFO/AF and all 2,504 phased genotypes. Verify the build and chromosome naming (1–22).
- For each P = ORT15, ORT16: `P_fu_raw.vcf.gz` (GT) and `P_STATE.vcf.gz` (GT, GP and DS) with STATE in raw, trim5, trim10, trim3p5, trim3p10, bamrefine5, rescale5. All study VCFs must carry that person's sample ID. The same chromosome, position and alleles must match; FORMAT conflicts in study duplicates are not allowed.

```sh
python3 -B R2.1/code/test_keys.py
c++ -std=c++17 -O2 R2.1/code/common.cpp -o common
python3 -B R2.1/code/compare.py native inputs native_run ./common
```

The first command is a **synthetic** test of all three C++ utilities, including R2.2, testing alternate alleles at one coordinate, exact duplicates, conflicting records and dosage; no human data required. Set CXX to a suitable compiler if needed. The last command needs substantial fresh storage for temporary uncompressed chromosomes and indexed shared VCFs. Choose paths without spaces. The serial wrapper drops panel genotypes only after checking repeated-key frequencies and dosage; the merge retains exact keys by person. The original analysis used 88 single-autosome jobs plus 10 pooled jobs. GLIMPSE2 used comparator GT, target GP, --af-tag AF, bin edges 0, .001, .01, .02, .05, .1, .2, .3, .4, .5 and the default zero GP filter. The wrapper compares all six cells with saved observations and leaves native_run/shared for the control arms. No known-genotype reference is implied. This packaging check did not repeat the original server-scale run.

For private GT/GP targets that require dosage reconstruction, see [the input adapter](../External_inputs/README.md) before starting external comparisons.
