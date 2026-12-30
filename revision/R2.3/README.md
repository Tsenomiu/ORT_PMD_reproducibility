# Supplementary Data and analysis code: ΔALT and covered-site retention

**Matched full-UDG and non-UDG ancient DNA libraries reveal trade-offs in post-mortem damage correction for imputation and kinship inference**  
ORT15 and ORT16 · revised allele counts and SNP retention

This module replaces the allele-count, ΔALT, covered-site retention and Figure 2 results for Sections 2.6 and 3.2 and Supplementary Table S3. It does not replace the other analyses in the [original software archive](https://doi.org/10.5281/zenodo.22502035). It does not contain sequence reads or reference panels.

## Where to find each result

| Question | File to open | Interpretation |
|---|---|---|
| What was the estimate for each library and treatment? | [S3A](data/S3A.tsv) | All 30 datasets. Site counts, unweighted means, ΔALT, retention and their autosome intervals. |
| What changed with 3′-only clipping versus Trim-5? | [S3B](data/S3B.tsv) | Four paired comparisons. Estimates precede rounding. The confidence limits refer to ΔALT differences, not NRD. |
| What was plotted? | [Figure 2 source](data/Figure_2_corrected_v1/Figure_2_source_data.tsv) | All 26 plotted points, bounds and bars. The four 3′-only rows are in S3A. |
| Does restricting the comparison to shared SNPs matter? | [State estimates](data/R2_3_corrected_states.tsv) and [paired differences](data/R2_3_corrected_contrasts.tsv) | Select `loco` and compare `primary` with the corresponding `common:` scope. Also includes exact-key and 5-/10-Mb checks. |
| Does matching ALT frequency affect the result? | [Estimates and both sets of intervals](data/R2_3_AF_interval_centring/matched_intervals.tsv) | 152 rows. Pair `full_pp` with `full_95_*` and `bias_corrected_pp` with `archived_95_*`. Full-data centring is a post hoc sensitivity analysis. |
| How many SNPs supported frequency matching? | [Counts, weights and balance](data/R2_3_af_states.tsv), [paired effects](data/R2_3_af_contrasts.tsv) and [22 deletions](data/R2_3_AF_interval_centring/matched_deletions.tsv) | The two reference populations are analysed separately. |
| How many base observations crossed below quality 20? | [Stored qualities](data/R2_3_bq_crossings.tsv), [net depth](data/R2_3_bq_effective_net.tsv) and [alignment checks](data/R2_3_bq_checks.tsv) | The first counts matched base observations, the second measures net depth after pileup filtering. Neither counts lost SNPs. |
| What changed in the allele counts? | [Before and after](data/aggregates/totals.tsv) and [targeted alignment checks](data/aggregates/bam_validation.tsv) | Historical columns explain the correction only. Use S3A and S3B for the revised results. |

## Reproduce from the supplied tables

Unzip the entire directory. In this directory, use Python 3.11 or newer (tested with 3.12). The numerical replay uses only the standard library. No downloads, sequence files or server access are needed.

```bash
python3 -B code/reproduce.py --check-only
python3 -B code/reproduce.py --out rebuilt
```

The first command checks the package hashes, audit totals, table arithmetic, pairing and confidence limits. The second also rebuilds the tables from the supplied genomic block, frequency and base-quality counts. Use a new output directory. Without `--out`, regenerated files are checked in temporary storage. A failed check stops the program. Additional deletion tables and QC records are retained with `--out`.

For a figure as well, install ReportLab and Poppler (`pdftocairo`) and provide Arial or DejaVu Sans. Run `python3 -B code/reproduce.py --figure --out rebuilt_with_figure`. The plotter reads the verified Figure 2 input estimates from the supplied state table and checks the regenerated source table. Rendered PDF metadata and fonts can vary.

For a new pileup-level run with **external** inputs, see [input specifications and commands](code/INPUTS.md). The separate synthetic regression test exercises allele ordering, absent ALT, repeated keys and shared-site comparisons. It is not a read-level replication of this study.

## How to interpret the correction

The original extraction could assign support for the first observed alternate allele to a different panel ALT. We selected the allele by chromosome, position, REF and ALT **before** applying the depth filters. The change affects both the mean ALT fractions and the number of qualifying sites. Illustrative example (synthetic): with a G→A panel SNP, two G and two C reads yield REF = 2 and panel ALT = 0. The site remains covered but the combined depth of two is too low for ΔALT.

Across the 30 datasets, all 26 corrections lowered ΔALT relative to their respective uncorrected libraries. This does not imply that every corrected contrast was below zero. For example, non-UDG Rescale-5 gave +0.164 percentage points in ORT15 and −0.108 in ORT16. Only the latter autosome interval included zero. The two libraries retained 99.425% and 99.485% of covered SNPs, respectively. A negative contrast alone does not establish loss of genuine variants. These within-genome comparisons are not independent biological replicates.

See the [data dictionary and reproducibility notes](DATA_DICTIONARY.md) for definitions, interval conventions, provenance and limits. The original scripts, archived release and unrelated analyses have not been reissued in this module.
