# Supplementary Data: how to read the tables

Tab-separated UTF-8 text. The first row contains field names. Numeric fields use a decimal point. Empty retention fields mean “not applicable”, not zero. Do not round components before subtraction. Signed terms are text, not spreadsheet formulas. Import as tab-delimited data with the terms column set to text.

## Identifiers and units

ORT15 and ORT16 each have matched full-UDG (`fu`) and non-UDG (`nu`) libraries. The 30 combinations of individual, library type and computational treatment are not 30 individuals. `raw` means no computational correction. The numbers after `trim`, `bamrefine` and `rescale` give the terminal window in bases. `trim3p5` and `trim3p10` are the 3′-only treatments. Ordinary trimming acts at both ends. We tested Rescale-10 only in non-UDG libraries.

All analyses use autosomes 1–22, GRCh37/hs37d5 coordinates and 1000 Genomes Phase 3 biallelic SNPs. Counts refer to observations, not genotype calls. We used the complete FORMAT/AD vector in pre-annotation pileups, with mapping quality ≥30, base quality ≥20, default BAQ, indels skipped and maximum depth 10,000 (bcftools/HTSlib 1.16). An absent panel ALT receives zero support only when there is no unresolved positive symbolic depth. Other alleles do not contribute to the denominator.

At combined REF and panel ALT depth ≥3, the site fraction is ALT/(REF + ALT). D denotes C→T and G→A SNPs, T denotes transversions. D and T count eligible SNPs, Dsum and Tsum sum the site fractions. D_pct and T_pct are the two means multiplied by 100. **ΔALT = D_pct − T_pct**, in percentage points (pp). Positive values are compatible with deamination but are not a direct estimate of damage. Covered sites include **all** SNP classes with combined depth ≥1. Retention is 100 × covered / raw_covered within the same individual and library type. A site may remain covered after losing observations.

## Primary and shared-site results

The full-precision S3A and S3B tables are convenient extracts. For complete results, use R2_3_corrected_states.tsv (252 rows) and R2_3_corrected_contrasts.tsv (300 rows). For each scheme:

- `primary`: 30 state estimates and 46 signed differences. Each state uses its own eligible panel rows. The original row multiplicities are retained.
- `unique`: the same analyses after counting each chromosome, position, REF, ALT key once. This checks repeated records without conflating distinct alleles at the same position.
- `common:<contrast>`: 24 contributing state rows and eight contrasts. Each contrast uses only distinct exact keys with depth ≥3 in **every term of that contrast**. No global intersection is imposed. Retention is undefined on this selected set.

The terms field gives the sign of every contributing state. For example, a rescaling shift contrast is (non-UDG rescaled − non-UDG raw) − (full-UDG rescaled − full-UDG raw). For S3B, retention_difference_pp is the difference between two retention percentages calculated from the same uncorrected denominator. The SE and CI in S3B describe ΔALT differences only.

### Uncertainty

The primary scheme (`loco`) omits one autosome at a time. The `5mb` and `10mb` schemes omit 577 and 289 genomic blocks, respectively. We built each grid independently and merged terminal segments shorter than half a block with the preceding block. We omitted the same region from all terms of a comparison and both counts in a retention ratio. These are within-genome sensitivity intervals, not between-person confidence limits.

For B regions, let x be the full-data estimate and m the mean of the B deletion estimates xᵢ. The jackknife SE is the square root of [(B−1)/B] × Σ(xᵢ−m)², with the whole product under the square root. The bias-corrected centre is Bx − (B−1)m. The two-sided 95% half-width equals SE times the 97.5th percentile of Student’s t with B−1 degrees of freedom. In the **unweighted** tables, delta_pp and retention_pct are full-data points. Their _lo and _hi columns are centred on the corresponding _bias_corrected values. Figure 2 uses those endpoints, not symmetric errors about the displayed points.

## Frequency-matched sensitivity

R2_3_af_states.tsv (60 rows) and R2_3_af_contrasts.tsv (92 rows) use unique eligible SNP keys, with separate global (AC/5008) and East Asian (EAS) frequencies. This matches **distributions between SNP classes within a state**, not sites between states. For each exact frequency in both classes, we gave each class the smaller of its two SNP counts as total weight, distributed equally within that class. We recomputed the weights after each autosome deletion.

- matched_D and matched_T are site counts before weighting on shared frequency support. support_D_pct and support_T_pct give their percentages of D and T. unsupported_D and unsupported_T count excluded sites. D_codes, T_codes and shared_codes count distinct frequency values.
- overlap_weight is the total matched weight per class. weight_D_pct and weight_T_pct express it relative to the original class counts. ess_D and ess_T are Kish effective site counts, not biological sample sizes.
- af_D and af_T give mean external ALT frequencies as proportions. af_diff is D minus T. tv_distance is half the sum of absolute differences between the two normalised frequency distributions. The matched_ versions describe balance after weighting. These are separate from the observed ALT fractions.
- unmatched_pp uses all eligible sites with an assigned frequency. support_pp uses only sites on shared frequency support without weighting. matched_pp uses the matched weights. shift_pp is matched minus unmatched. For contrasts, the same signed terms apply to each of these quantities. The *_lo and *_hi fields here follow the original bias-corrected convention.

**Use R2_3_AF_interval_centring/matched_intervals.tsv for reporting matched ΔALT.** It pairs full_pp with full_95_lo_pp and full_95_hi_pp (post hoc full-data centring), and bias_corrected_pp with archived_95_lo_pp and archived_95_hi_pp. These are two centres with the same jackknife SE, not separate experiments. “Archived” here means the initial frequency-matched analysis with corrected allele counts, not the erroneous first-ALT analysis. The companion matched_deletions.tsv contains 22 deletions for each of 152 endpoints.

Only global matching for ORT16 non-UDG Rescale-12 changed whether the interval included zero: −0.004 pp (−0.059 to +0.051) versus −0.103 pp (−0.158 to −0.048), respectively. The sign of the residual contrast is uncertain. All 26 paired correction-minus-uncorrected intervals lay below zero with both references and both centres.

## Base-quality and depth checks

R2_3_bq_crossings.tsv covers ten rescaling comparisons, each at two scopes. At MAPQ ≥30, we compared the same aligned read and position before and after rescaling. We excluded unmapped, secondary, QC-failed and duplicate-flagged reads. Scope `all` counts unambiguous A/C/G/T observations at panel positions. Scope `panel` restricts them to the REF or a panel ALT. Each observation is counted once per read and position, not once per allele key. Stored BAM qualities have no BAQ adjustment here.

- n_obs counts observations; missing_pre, missing_post and missing_either identify missing qualities. comparable excludes missing pairs. pre_pass and post_pass count observations with quality ≥20 at the respective step.
- down is the number initially ≥20 and subsequently <20, up the converse. same_high and same_low remain on the same side. **down_pct = 100 × down / pre_pass**, not down / n_obs. For Rescale-5, the all-base denominators in non-UDG libraries are 18,299,947 (ORT15) and 23,581,562 (ORT16).
- R2_3_bq_effective_net.tsv independently compares total filtered REF and ALT depth after default BAQ, counting REF once per position and each distinct panel ALT once. net_depth_decrease_pct divides the decrease by raw_effective_depth. The covered_positions fields count distinct positions, unlike the panel-row denominator in S3A. The stored fields repeat the panel-scope comparison, not the all-base counts.
- R2_3_bq_checks.tsv records BAM identity and filtering checks for the four libraries before and after rescaling. The 10-base setting applies only to non-UDG.

## Aggregate inputs and audit boundary

The files in data/aggregates retain the values and filenames of the original analysis outputs. All 56 were checked against the recorded SHA-256 lists. SHA256SUMS covers the complete distribution except itself.

- blocks.tsv: 47,608 state/scope/bin rows. The block label gives chromosome and zero-based 5-Mb bin from 1-based positions. The primary/unique covered count includes all classes. The common scopes supply class sums and counts only for analysis.
- The 30 *.freq.tsv files give counts and fraction sums by autosome and ALT frequency code (global integer AC or EAS fraction × 10⁹). af_ledger.tsv checks agreement with unique counts and tracks frequency exclusions. No eligible key was excluded for a conflicting frequency in these data.
- The four <library>.tsv files contain the BQ20 counts by chromosome and scope; <library>.qc.tsv files record the corresponding read checks. Fourteen *.effective.tsv files supply filtered depth by chromosome for uncorrected and rescaled states.
- bam_validation.tsv records the targeted alignment check. Across the 30 datasets and 22 autosomes, all 1,027,123 observed positions in the selected regions and examples agreed. This was not an exhaustive genome-wide BAM check.
- totals.tsv documents the counting correction for each state. archive_* uses the historical first-ALT assignment. resolved_* uses historical counts on rows for which target assignment was possible. exact_* uses corrected counts with the original row multiplicities and unique_* removes exact repeats. The main analyses use exact_*. Of 662,083,109 rows across states, 1,233,659 assigned positive support from a different first ALT and 1,227,930 changed numerically. These numbers differ because allele counts can coincide. Among originally eligible observations, 162,370 counts changed; 103,002 rows no longer met the three-read threshold. Across all SNP classes 845,556 rows no longer met the one-read threshold. These are repeated measurements across treatments, not distinct loci.

The supplied computation starts from aggregate data. It reproduces the uncertainty analysis, matching, BQ20 summaries, S3 and Figure 2 inputs. It checks the historical audit totals; it does not regenerate external reads, the targeted BAM audit, or the original processing pipeline. The optional external-input route uses the corrected allele indexing and requires separate study files. The original code archive is not required for the aggregate replay.
