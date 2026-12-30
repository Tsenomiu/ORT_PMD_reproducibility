# Supplementary Tables S4 and S10

From the extracted archive root run `python3 -B Supplement_checks/check.py` (Python 3.11+, standard library). No network or genomic files are needed. The check reads the other modules in place. To test a separately staged copy, pass an archive root as the only argument.

**S4.** `perchr_gcsv_rows.txt` contains 88 original GLIMPSE2 concordance GCsV lines prefixed by person, treatment and autosome. Match and discrepancy triplets are ordered RR, RA, AA. `perchr_nrd_counts.csv` gives discordant and non-reference-denominator counts for each chromosome. The script independently derives those counts, checks the pooled counts against both the original and shared-SNP totals and reconstructs all displayed S4 numbers. S4 used the original treatment-specific counts (not an imposed shared-SNP restriction). For each person, omit one chromosome from both arms and subtract the corresponding pooled Rescale-5 NRD from bamRefine-5 NRD. Average the 22 pseudovalues (22 times the full estimate minus 21 times the deleted estimate). The original interval uses this centre ± 2.080 times its jackknife standard error, in percentage points.

**S10.** `titration_depth.tsv` contains the undownsampled mean autosomal source depth (×) for each of the 24 datasets, not post-filter marker depth. Dataset keys use fu and nu for full-UDG and non-UDG; rescaled denotes Rescale-12. Values are those recorded for the PCA titration, not recomputed from alignments. The script expands grouped Table S10 rows, checks the four uncorrected depths against R2.2 and verifies the exact 1,694 projection IDs in R2.7. The full-depth point is unreplicated. Only targets at or below source depth were retained; ORT15 non-UDG Trim-10 does not have the 0.2× series. The script does not recompute PCA coordinates.

**Source SHA-256, before packaging**

- perchr_gcsv_rows.txt (unchanged): ff5811e4296ba8e7f6030ca65d226a71eb4b6a69c258065481fbfd11011e7a5c
- perchr_nrd_counts.csv (CRLF normalized to LF): 4bdf9d6daf8e7032efbbd8f53662d4a513e679f5d1f632ada8e059d5315d1a44
- current_depth.tsv (retained columns 1 and 3, omitted host paths and added field names): f34a6a1f082fe1cbb60595edfdf2e76c3db71e91223e31006e0f29d1da082808
