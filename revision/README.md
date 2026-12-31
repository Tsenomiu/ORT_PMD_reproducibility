# Supplementary Data and Code | ORT15 and ORT16

**Matched full-UDG and non-UDG ancient DNA libraries reveal trade-offs in post-mortem damage correction for imputation and kinship inference**

ORT PMD reproducibility workflow v1.4.0 · [GitHub](https://github.com/Tsenomiu/ORT_PMD_reproducibility/releases/tag/v1.4.0) · [Zenodo](https://doi.org/10.5281/zenodo.25826524)

This directory contains the supplementary data and code for the revised manuscript. The previous archives are [v1.3.0](https://doi.org/10.5281/zenodo.25779803) and [v1.2.2](https://doi.org/10.5281/zenodo.22502035).

## What changed

- [Table 1 and Figure 3](R2.1/README.md): We compared all ten non-UDG treatments with the same individual's uncorrected full-UDG data at the original sequencing depths. Using the same 77,572,878 eligible SNPs per individual did not change any of the 20 NRD numerators or denominators. The [source tables](R2.1/data/all10/) include all 440 chromosome comparisons. This check did not recalculate r².
- [Section 3.5 and supplementary methods before Table S6](R2.4/README.md): Across 22 autosomes, ORT15 and ORT16 had opposite homozygotes at 17,988 of 5,272,558 common-variant records. Requiring a maximum genotype posterior probability of at least 0.99 in each individual reduced this to 408 of 4,207,191 (0.00970%). See the [chromosome and pooled results](R2.4/IBS0/). Figure 6b shows the original unfiltered comparison.
- [Table S15](R2.8/README.md): The four control libraries came from the original extraction blank and were screened later on a MiSeq i100 Plus.

## Quick verification

Start in a fresh checkout or unpacked release on a Unix-like system. With Python 3.11 or later, Bash and standard Unix utilities:

```sh
cd revision
python3 -B verify.py --integrity-only
python3 -B verify.py
```

The first command checks each SHA-256 digest and rejects missing files, extra files and symbolic links. The second also parses Python/JSON, checks shell syntax, exercises test cases and reproduces or checks results from the enclosed tables. It checks the digests again at the end. Use a pristine extraction, without adding files or caches. An internal checksum manifest detects unintended changes, not the origin of the download.

The tests use temporary directories. They do not download inputs, transfer data, run aligners, generate new imputed genotypes, reanalyse the cohort or publish anything. Optional synthetic C++ checks need a C++17-capable compiler supporting both -std=c++17 (R2.1 and R2.2) and -std=c++14 (R2.3) and zlib development files. Use a compiler compatible with the module's own flags:

```sh
python3 -B R2.1/code/test_keys.py
python3 -B R2.3/code/test_driver.py
# Optional: requires bcftools on PATH; uses synthetic sites only
python3 -B Original_support/workflows/07_ancibd/test_catalog_query.py
```

## Table S12B: matched-depth trimming

[Table S12B](Display_tables/si_18_S12B.tsv) compares 3′-only-10 with Trim-5 using the same three downsampled full-UDG comparators per individual as [Table S12A](Display_tables/si_17_S12A.tsv). The [counts and paired intervals](R2.2/data/matched_trim/) support Sections 2.7, 3.3 and 4. The original-depth contrasts in Fig. 3e and the IBD analyses are unchanged.

Run `python3 -B R2.2/code/matched_trim.py --print-table` from the revision directory to rebuild the six rows. The full verification above compares them with the printed panel, checks each Trim-5 result against the earlier depth experiment and checks the two ranges in Section 3.3. See [R2.2](R2.2/README.md) for the methods and input files.

## Which files to use

- Start with [the crosswalk and dictionary](DATA_DICTIONARY.md) and the README in the relevant module. The folders R2.1 to R2.8 contain the individual analyses. Design contains the editable Figure 1, a strand-aware trimming entry point and the additional kinship tests. Original_support contains selected baseline resources, not a copy of the older release.
- [Display_tables](Display_tables/) contains transcriptions of the revised tables, not analysis inputs. Table S8 distinguishes the radiocarbon age from the calibration input. No dates were recalculated. Table_1_v09.tsv retains the original numerical values; its shared_check column now records all 20 comparisons. Use the source tables for calculations. [R2.3](R2.3/README.md) is the sole allele-counting implementation for the revised endpoints. Do not apply the original extractor or its tests, tables or figure scripts. Use [R2.4](R2.4/README.md) for both corrected secondary READv2 panels; the primary READv2 result is separate.
- Portable wrappers replace machine-specific paths, job scheduling and processor pinning. Configuration examples require editing in a separate working copy. Outputs from commands that rebuild data or figures belong outside the archive. Provenance fields marked as original or source hashes may refer to files not distributed; only MANIFEST.sha256 describes this tree.
- Use the separate figure instructions in Design/Figure_1_source, R2.1 (Fig. 3), R2.3 (Fig. 2), R2.4 (Fig. 6) and Original_support (Figs. 4, 5, 7, S7 and S8). The Fig. 7 background is aggregated; the original reference scatter requires external data. Unchanged artwork is not replaced by these check plots.

[Additional checks](Supplement_checks/README.md) cover the two S4 chromosome contrasts, S10 depths, the control IBS0 fraction and the PCA distance median. [External input preparation](External_inputs/README.md) explains dosage conversion and the R2.2 resource manifest. The configuration regression test checks the five literal chromosome templates before any external analysis.

## Scope of reproducibility

Author-written code and derived tables are covered by the [MIT licence](Original_support/LICENSE). Retain the included notices when redistributing these files.

ENA study PRJEB112497 (release planned for publication) identifies the focal pre-mapping, adapter-trimmed sequencing data, not the MiSeq controls or the other cemetery individuals. The 32 files represent eight libraries, not 32 independent replicates. No FASTQs, BAMs, individual genotypes, reference panels, nonfocal pair data, private review links or credentials are included. Original input access, permissions, version-matched tools, reference resources and sufficient scratch space are necessary for upstream runs. Follow each module's input specification and Supplementary Table S9. Never substitute inferred or invented source records.

The original primary READv2 random state is unavailable. Corrected sensitivity runs have fixed seeds but require the external cohort to reconstruct their normalisation medians. The supplied check uses those medians. The archived baseline lacks an executable genetic-sex calculation; the two reported ratios were relocated, not recomputed. The original iSeq 100 screening data were unavailable for reanalysis. See R2.8 for the limits of the exact-match evidence. No full raw-data rerun is claimed. The analyses measure agreement and stability for this pair, not accuracy against known genotypes.
