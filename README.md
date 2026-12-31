# ORT PMD reproducibility workflow

Analysis scripts, figure generators and compact derived data for:

> **Matched full-UDG and non-UDG ancient DNA libraries reveal trade-offs in
> post-mortem damage correction for imputation and kinship inference**

The study compares trimming, base-quality rescaling and SNP masking in matched
libraries from ORT15 and ORT16.

## Revised analyses (v1.4.0)

[Zenodo archive](https://doi.org/10.5281/zenodo.25826524) · [GitHub release](https://github.com/Tsenomiu/ORT_PMD_reproducibility/releases/tag/v1.4.0)

The [shared-SNP analysis](revision/R2.1/data/all10/) now covers all ten non-UDG
treatments for each individual. The [IBS0 sensitivity analysis](revision/R2.4/IBS0/)
covers all 22 autosomes and requires a maximum genotype posterior probability
of at least 0.99 in both individuals.

Start with [revision/](revision/README.md) for the updated manuscript.
From the repository root, verify the supplied results offline with Python 3.11+
and Bash:

```bash
python3 -B revision/verify.py
```

- [Results and file guide](revision/DATA_DICTIONARY.md) and [revised tables](revision/Display_tables/)
- [Shared-SNP comparisons](revision/R2.1/README.md) and [matched-depth comparisons](revision/R2.2/README.md), including [Table S12B](revision/Display_tables/si_18_S12B.tsv)
- [Corrected ΔALT and retention](revision/R2.3/README.md) and [kinship checks](revision/R2.4/README.md)
- Figures [1](revision/Design/Figure_1_source/), [2](revision/R2.3/README.md), [3](revision/R2.1/figure3/) and [6](revision/R2.4/Figure_6/)

The original [v1.2.2 release](https://doi.org/10.5281/zenodo.22502035)
is retained for comparison. Use the revised allele counts and secondary
READv2 results in `revision/`, not the earlier versions. No raw reads or
individual genotype files are in this release.

## Additional checks and original figure builds

```bash
git clone https://github.com/Tsenomiu/ORT_PMD_reproducibility.git
cd ORT_PMD_reproducibility
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
ORT_PCA_VALIDATION_MODE=ci-portable bash reproduce_all.sh
```

This checks the revision first, then verifies the original summaries and rebuilds original figures
in `_build/`. PCA raster validation and the titration PDFs also require
`pdftex` and `pdftoppm`; unavailable renderers produce explicit skips.

`ci-portable` uses the same numerical checks as the default `canonical-strict`
mode but allows documented renderer-dependent raster differences. For exact
canonical raster checks, run `bash reproduce_all.sh` with the recorded rendering
environment. See [validation](docs/VALIDATION.md) for details.

## Original workflow directories

| Directory | Purpose |
|---|---|
| [workflows](workflows/README.md) | Ten analysis stages, configuration and input instructions |
| [figures](figures/README.md) | Data-figure generators and input requirements |
| [data/summary](data/summary/README.md) | Derived tables used by figures and numerical checks |
| [data/processed](data/processed/README.md) | Processed verification inputs and records |
| [docs](docs/METHODS_DETAILS.md) | Methods, validation and reproducibility boundaries |

The original Figure 1 was created in PowerPoint. The original compact
package rebuilds main Figures 2–7 and Supplementary Figures S1–S4 and S7–S8;
S5–S6 require external spatial or CT inputs. See the [figure map](figures/README.md).

## Data and reproducibility

The authors deposited 32 FASTQ files for ORT15 and ORT16 in ENA under
[PRJEB112497](https://www.ebi.ac.uk/ena/browser/view/PRJEB112497).
Access is temporarily restricted, with release planned for publication.
The deposit excludes control reads.
BAMs, VCFs, reference panels, exact archaeological coordinates and raw CT volumes
are not bundled. A raw-read rerun requires external inputs and suitable compute.
The compact checks do not claim byte-identical regeneration of the historical
pseudo-haploid calls.

- [Data access](docs/DATA_ACCESS.md) and [third-party resources](docs/THIRD_PARTY_RESOURCES.md)
- [Reproducibility limitations](docs/reproducibility_limitations.md)
- [Validation and workflow provenance](docs/VALIDATION.md)
- [Software versions](software_versions.tsv) and [changelog](CHANGELOG.md)

## Citation and licence

Use [CITATION.cff](CITATION.cff) and cite the relevant software/resource papers.
Author-written code and derived tables use the [MIT licence](LICENSE).
The TKGWV2 compatibility patch is GPL-2.0-only; see its
[third-party notice](workflows/08_kinship/tkgwv2/THIRD_PARTY_NOTICE.md).
