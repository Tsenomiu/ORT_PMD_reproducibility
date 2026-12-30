# Figure 3: imputation agreement

Use Python 3 with Matplotlib and NumPy. From this folder, run `python3 plot_Figure_3.py --out preview` to write a new 600 dpi PNG and vector PDF. These inputs reproduce the figure, not the underlying imputation or jackknife.

- Panels a–b: `rsquare_all16.json` contains the archived GLIMPSE2 bin summaries for eight primary non-UDG states per individual. The plot uses meanMAF and c5 for bins 1–8. The shared-SNP check did not recalculate dosage or best-guess r².
- Panels c–d: `NRD_counts.tsv` gives the original Table 1 counts for the ten states per individual. NRD (%) = 100 × discordant / denominator. The denominator counts pairs with at least one non-reference genotype. The plotted values are calculated before rounding. ORT16 uncorrected: 435,530 / 2,792,769 × 100 = 15.5949167%, displayed as 15.59%. The shared_check column identifies the seven states per person with identical counts on 77,572,878 shared eligible SNPs. “no” means not rerun.
- Panel e: `NRD_paired.tsv` gives the observed difference (3′-only-10 minus Trim-5), bias-corrected centre, standard error and paired 95% confidence limits in percentage points to four decimals. The plot uses the original pooled counts for each point and the verified interval endpoints for the bars. The same autosome was omitted from both treatments in each of 22 replicates. The intervals describe uncertainty in the difference, not each NRD rate.

Run the [parent verification script](../verify.py) with Python 3 to check the 20 NRD ratios, 14 shared-SNP comparisons, and both paired intervals from the archived counts. The plotter reads the original r² values, not new shared-SNP estimates.
