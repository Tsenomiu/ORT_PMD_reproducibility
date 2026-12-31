# Input adapters for the optional upstream R2.1 and R2.2 runs

These are not needed to reproduce the manuscript numbers from the included tables. Use Python 3.11+ from the archive root and new private output paths. No downloads or original BAMs, VCFs, panels or maps are included. Do not distribute generated input manifests.

## R2.1: prepare non-UDG target VCFs

The GLIMPSE v1 shell wrapper returns one indexed GT/GP VCF per dataset. For the ten original-depth non-UDG targets per person in R2.1, reconstruct DS from GP using the included original dosage converter before the shared-key run. Do not use this step for the full-UDG comparator or the R2.2 thinning inputs; thin_keys.cpp adds DS internally. Use the original GT/GP VCFs for ancIBD.

```bash
python3 -B External_inputs/test_add_ds_from_gp.py
set -euo pipefail
# One example; repeat for the states in R2.1/README.md.
mkdir -p inputs
test ! -e inputs/ORT15_trim5.vcf.gz
python3 -B External_inputs/add_ds_from_gp.py imputed/ORT15_nu_trim5/ORT15_nu_trim5.imputed.allchr.vcf.gz | bgzip -c > inputs/ORT15_trim5.vcf.gz
tabix -p vcf inputs/ORT15_trim5.vcf.gz
```

The original converter and its synthetic regression test are unmodified (see LICENSE). Their SHA-256 values are c9f46852275a76e46a2a5daf5bea39fe7303f4cd5ab5f6293d335f925421ddc6 and 3e48cf966b4b090af695650fc5a6499ac8f5b1df515bec872ee11e20112fe3df. This does not regenerate the original full reference panel.

## R2.2: reuse R2.5 resource filenames, panel sizes and hashes

The supplied 67-file template in R2.5/workflow specifies the map, 22 marker lists, 22 AF tables and 22 chromosome maps. Its placeholder paths are not valid local paths and it does not contain the totals field used by R2.2. The historical Original_support manifest is also a different schema. Use this adapter if the original resource files are available.

```bash
# Offline: check template against all six R2.2 panel-QC ledgers.
python3 -B External_inputs/prepare_resources.py
# With external resources only: ROOT contains ancIBD/resources/ as in R2.5.
umask 077
python3 -B External_inputs/prepare_resources.py --root "$ROOT" --out resources.json
```

The second command checks every file against the recorded SHA-256, resolves paths and adds totals.exact = 1100313. Use this private JSON with R2.2/code/draw.py (thin only) and R2.2/code/anc_driver.py (both arms). Do not change the R2.5 template. Rebuilt files that differ in format or content are not automatically interchangeable with the recorded originals. A check of the template and counts alone is not an external-data rerun.
