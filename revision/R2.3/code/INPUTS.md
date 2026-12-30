# Recompute ΔALT from external pileups

This entry point starts with **one pre-annotation, single-sample pileup per
state** and a matched frequency panel. It does not fetch data, trim or rescale
reads, or call genotypes. Study alignments, pileups, panel, reference sequence
and original row tables are external inputs. The independent historical archive
checks and targeted BAM repileup audit are not rerun here. Supplying files with
the right shape is not proof that their provenance matches the study.

Use a 64-bit Unix host with Python 3.9+, a C++14 compiler and zlib headers and
library. Set `CXX` to the compiler executable if needed. No Python packages are
required. Run from the directory containing all the source files:

```sh
python3 test_driver.py
python3 run_from_inputs.py --states states.tsv --panel panel.tsv --out results
# For stored base-quality comparisons, use a new output directory:
python3 run_from_inputs.py --states states.tsv --panel panel.tsv --out results_bq --bq
```

The test uses artificial records, including an ALT at a later index, a missing
target ALT and repeated keys; it does not need BAMs. Real inputs can take tens
of GB. Allow additional scratch space on the output filesystem for the panel
indexes, one corrected count table and all states' eligible records. The output
directory must not exist; a run is complete only when the top-level `QC.json`
says `passed`. Native scratch indexes are not portable across architectures.

## Prepare the tables

Use uncompressed, tab-separated, LF-terminated files sorted by numeric
chromosome (1 through 22, no prefix) and ascending 1-based position within
each chromosome, GRCh37/hs37d5. Do not remove repeated rows. Keep uppercase
A/C/G/T alleles on the reference strand. Use identical panel coordinates and
alleles for all states.

- **Panel:** headerless `CHROM POS REF ALT AC AN EAS_AF`, one biallelic SNP
  per row, global integer ALT count and AN = 5008, East Asian ALT frequency
  as recorded (proportion, representable to nine decimal places). Use the
  1000 Genomes Phase 3 GRCh37 biallelic SNP panel. The study panel had
  77,818,346 rows, 77,818,341 distinct allele keys and 77,818,264 positions.
  Check the panel totals in `QC.json`; the driver also accepts smaller panels.
- **Pileup:** headerless `CHROM POS REF ALT DP AD`, single-sample FORMAT/DP
  and the **complete** comma-separated FORMAT/AD vector: REF first, then one
  entry per comma-separated observed ALT, including symbolic alleles. Numeric
  depths are required. Input must be restricted to panel positions. Identical
  repeated observations at a position are combined once; conflicting ones fail.
- **Manifest:** copy `states.example.tsv` to `states.tsv`, retaining the header
  and all 30 IDs. File paths are absolute or relative to the manifest, with
  one distinct pileup per state. Use `.` for unused files. The optional fourth
  column `archive` specifies the original per-state TSV, all states or none,
  with the literal header below. Provide it for the original primary row
  convention. Only keys, order and repeated rows are taken from that table;
  DP and REF_COUNT must agree with the pileup. Old ALT counts, fractions and
  classes are ignored. Without these files, each observed coordinate expands
  to all original panel rows there. This fallback can differ from an archive
  with different row multiplicities.

```text
CHR	POS	REF	ALT	DP	REF_COUNT	ALT_COUNT	ALT_FRAC	CLASS
```

Example input preparation in Bash with bcftools 1.16 / HTSlib 1.16. Start
with the autosomal biallelic SNP panel and one original pileup BCF. Repeat
the single-state command for each state. Keep stderr separate from data.

```bash
set -euo pipefail
bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t%INFO/AC\t%INFO/AN\t%INFO/EAS_AF\n' panel.bcf > panel.tsv
fmt='%CHROM\t%POS\t%REF\t%ALT[\t%DP\t%AD]\n'
bcftools query -f "$fmt" state.bcf > state.tsv
```

If regenerating a pileup from a coordinate-sorted indexed BAM, supply indexed
hs37d5 and the matching two-column CHROM/POS target list. Use the original
targets for comparison; an alternative list can be made with
`cut -f1,2 panel.tsv | uniq > targets.tsv`. Keep default BAQ behavior. Do not
substitute a first-ALT extraction, an annotated call set or a genotype caller.

```bash
bcftools mpileup -f hs37d5.fa -R targets.tsv -q 30 -Q 20 -I -d 10000 \
  -a FORMAT/DP,FORMAT/AD -Ou state.bam | bcftools query -f "$fmt" > state.tsv
```

## Outputs and checks

`portable.cpp` uses the parser, classes and summary primitives in `exact.cpp`.
A target absent from the observed ALT list gets zero only if unspecified
alleles have zero depth. The primary analysis preserves rows, the unique
analysis uses one observation per CHROM/POS/REF/ALT, and each common-site
contrast intersects eligible keys only among its own terms. Coverage uses
REF + target ALT ≥ 1, including other SNP classes. Eligibility uses ≥ 3.
ΔALT is 100 times the difference in mean per-site target ALT fraction between
C→T/G→A and transversions. Intervals resample genomic blocks within a person.

- `blocks.tsv` feeds `estimate.py`: `states.tsv`, `contrasts.tsv`,
  `state_delete_one.tsv`, `contrast_delete_one.tsv` and `interval_qc.json`.
- Per-state `*.freq.tsv` feeds `freq.py`: `af_states.tsv`, `af_contrasts.tsv`,
  `af_state_delete_one.tsv`, `af_contrast_delete_one.tsv` and `af_QC.json`.
  Frequency matching uses unique keys. Conflicting duplicate frequencies
  are excluded. Check `panel_qc.tsv` and `af_ledger.tsv` for exclusions.
- With `--bq`, supply the 14 BAM paths shown in the template: raw and
  rescale5/12 for each library, plus rescale10 for non-UDG. These are paired
  before/after **files of unpaired reads**, coordinate-sorted with identical
  reference dictionaries and matching reads and alignments; no BAM indexes
  are needed for this comparison. BAMs must correspond to the supplied
  pileups. `bq_checks.tsv` records identity checks, `bq_crossings.tsv` direct
  stored-quality crossings at panel positions (all unambiguous bases or
  only panel alleles), and `bq_effective_net.tsv` the separate net filtered
  depth change. Stored BQ crossings do not measure the effect of BAQ.

After the external run, use `python3 centre.py results` (or `results_bq`) to
generate both interval conventions from the new frequency tables and their
individual autosome deletions. Use a fresh result directory for each run.
`plot_figure_2.py` is intentionally pinned to the supplied verified results,
not an arbitrary external run.
