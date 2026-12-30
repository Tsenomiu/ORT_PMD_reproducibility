# R2.5 | IBD1 segment overlap and end-specific sensitivity

Run `python3 -B R2.5/verify.py` from the parent directory (Python 3.10+, standard library). This re-applies the two strict filters to the original 64 cell grid and the seven new runs (six end-specific cells plus a full/full control). It checks reconstructed per-chromosome input hashes, original and repeated full/full overlap, all pair and chromosome summaries, and all 12 end-specific contrasts. It does not rerun ancIBD or imputation.

## Source tables and units

Files are under `data/` and tab-delimited unless otherwise indicated. iid1/iid2 encode ORT15 and ORT16, library (fu = full-UDG; nu = non-UDG) and state. Coordinates in cM are genetic distances, not physical positions (bp). The interval reference is uncorrected full-UDG/full-UDG, not ground truth.

- `PAIR_DESIGN.tsv`, `CROSS64_*`, `POSTHOC_QC.json` and `ch_all.tsv` contain design, native calls, the density-filtered subset, original summaries, chromosome QC, and full-precision native calls, respectively. `overlap64.py NEW_DIRECTORY` regenerates the 64-pair and 1,408 chromosome rows of `ibd_pairs.tsv` and `ibd_chromosomes.tsv`. Native totals and endpoint sums may differ in the last decimal places. The pairwise check tolerates 1e-10 absolute numerical error. Counts and identifiers must match.
- `end_native.tsv` concatenates the 22 chromosome call tables in numerical order, with one header. `end_native_sources.sha256` lists their individual original hashes; verify.py restores each table in memory and checks them. Native lengthM, StartM and EndM are in Morgans. `strict_segments.tsv` contains the qualifying IBD1 calls, length >12 cM **and** density >220 SNPs/cM. The native 8-cM minimum is intermediate only. The six new chromosome 19 comparisons had 10 candidates >12 cM; none exceeded 220 SNPs/cM. Distinguish this from missing chromosome input.
- `R2_5_end_specific_ancIBD_*` records marker QC, 12 comparisons, 264 chromosome summaries and 12 contrasts. Each direction (ORT15 first) holds any full-UDG library uncorrected. For non-UDG, compare trim3p5 and trim3p10 (3′ only) against raw or symmetric trim5. The archived and repeated full/full controls each yield 43 qualifying segments (~3,042.26 cM).
- Shared cM = intersection length within chromosomes; recovery = 100 × shared/reference; Jaccard = 100 × shared/union. No gap bridging. NA means zero denominator. Counts refer to native calls before union. The fields hit_multiple and spans_multiple_ref count overlaps with multiple opposing intervals. Delta = end-only setting minus control; pp means percentage points. control_shared_cM is direct overlap of the end-specific and comparator calls. A change in segmentation or reference recovery is not evidence of a change in accuracy.

### Optional upstream replay with external inputs

Use Linux, the matching dependencies below and a **new private scratch directory** per task. Only the aggregate checks above run without external data. Workflows are path-portable adaptations of the analysis scripts, not the original scheduler bundles. Fixed host-specific CPU pinning was removed; resource declarations remain. Nextflow DSL2, local executor (24.10.0 was used). Run a single workflow at a time. Do not overwrite earlier results.

Before launching, export `ORT_INPUT_ROOT` equal to the absolute physical path of `ROOT`. Set `MODULE` to this module’s absolute directory, `WORKFLOW` to the absolute workflow directory, and `ROOT` to the absolute directory of authorized inputs. Template paths begin with the literal placeholder `${ROOT}`; all basenames and checksums must match. `original_manifest_sha256` identifies the original private run manifest, not the path-portable template. Do not distribute generated manifests, native logs or whole-cohort files.

```sh
python3 -B "$MODULE/resolve_manifest.py" "$WORKFLOW/inputs.template.json" "$ROOT" inputs.json
nextflow run "$WORKFLOW/main.nf" --inputs "$PWD/inputs.json" --outdir "$PWD/results"
```

Use `R2.5/workflow` (4 CPU slots, 18 GB; >32 GiB free). Requires Python 3.8.10, NumPy, h5py, bcftools 1.16, ancIBD 0.7. Set ANCIBD_EXECUTABLE and BCFTOOLS_EXECUTABLE if not on PATH. The original layout is replaced by these directories under ORT_INPUT_ROOT:

- `GLIMPSE/imp_out` and `imputation`: the two original-depth full-UDG raw VCFs and four terminal trim VCFs, phased GT/GP and their indices. See `workflow/inputs.template.json`. No downsampled or random-thinning VCFs.
- `ancIBD/resources`: the 67 required external marker, genetic map and frequency resources named in `workflow/resource.template.json`. The template preserves resource hashes and counts; its path prefix is resolved by the driver. Do not edit it. The driver checks 1,100,313 markers, map/AF and phasing.
- `ancIBD/controls`: copy the supplied POSTHOC_QC.json and CROSS64_PAIR_SUMMARY.tsv and put ch_all.tsv in the subfolder native_summary_0. In the portable wrapper, explicit VCF/index hashes replace the original path-based manifest lookup. Native imputation inputs and restricted panel resources are not bundled. The adjusted wrapper was checked for syntax, not rerun on the VCFs.
