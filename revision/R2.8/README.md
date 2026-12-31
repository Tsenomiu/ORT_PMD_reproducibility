# R2.8 | Negative controls and exact sequence checks

Use `python3 -B R2.8/verify.py` from the parent directory (Python 3.10+, standard library). This is a check of aggregate mapping, duplicate-removal and follow-up totals, **not** a rerun of alignment or read matching. The privately held control FASTQs, BAMs and sequences are not included.

The original iSeq 100 screening data were unavailable for reanalysis. The counts in Table S15 come from a subsequent MiSeq i100 Plus screen of four libraries prepared from the original extraction blank: one non-UDG library and three full-UDG libraries (A, B and C). The ENA deposit for ORT15 and ORT16 excludes the controls.

## Data dictionary

- `data/control_counts.tsv`: full pipeline counts for the four separately indexed control libraries from the subsequent screen. `data/control_counts_summary.tsv` is a verified subset of columns. Sample = sequencing index label. Pairs = input pairs. Collapsed = full-length collapsed records ≥30 bp. Pre/post = before/after per-control duplicate removal. Mapped includes decoy and virus, human = 1–22, X, Y, MT and human GL contigs. Q30 denotes MAPQ ≥30, not a base-quality filter. Archive columns compare qualifying alignments from the archived BAMs from the same MiSeq run; new_post_vs_archive counts final records absent from their archived alignment/sequence multiset, not additional mapped reads.
- Post-deduplication human counts in order non-UDG / full-UDG A / B / C: 12, 17, 39 and 34. At MAPQ ≥30: 10/276, 1/6,234, 25/13,014 and 21/8,611 relative to the collapsed read counts. These are four separately indexed control libraries from the ORT15 and ORT16 extraction batch, not four independent extraction blanks.
- `data/exact_match_by_file.tsv`: **only** the follow-up of the two non-UDG control records that had changed sequences (42 and 49 bp). Columns give counts of whole-record matches in both orientations and the recorded verification status of the submitted FASTQs. Of 57 final records, 55 had already been covered in earlier searches; the two updated records completed coverage. No exact match was found. The source file-by-file table is not an independent check of the other 55 sequences. No taxonomic assignment or exclusion of contamination follows.

### Optional upstream replay with external inputs

Use Linux, the matching dependencies below and a **new private scratch directory** per task. Only the aggregate checks above run without external data. Workflows are path-portable adaptations of the analysis scripts, not the original scheduler bundles. Fixed host-specific CPU pinning was removed; resource declarations remain. Nextflow DSL2, local executor (24.10.0 was used). Run a single workflow at a time. Do not overwrite earlier results.

Set `MODULE` to this module’s absolute directory, `WORKFLOW` to the absolute workflow directory, and `ROOT` to the absolute directory of authorized inputs. Template paths begin with the literal placeholder `${ROOT}`; all basenames and checksums must match. `original_manifest_sha256` identifies the original private run manifest, not the path-portable template. Do not distribute generated manifests, native logs or whole-cohort files.

```sh
python3 -B "$MODULE/resolve_manifest.py" "$WORKFLOW/inputs.template.json" "$ROOT" inputs.json
nextflow run "$WORKFLOW/main.nf" --inputs "$PWD/inputs.json" --outdir "$PWD/results"
```

Use `R2.8/workflow` (four CPU slots, 10 GB). Python 3.12, pysam 0.24.0, AdapterRemoval 2.2.2, BWA 0.7.17-r1188 and samtools 1.7 must be available on PATH. Requires a BWA-indexed hs37d5 reference, eight control FASTQs and four archived BAMs from the same MiSeq run; paths and expected hashes appear in the template. AdapterRemoval trims terminal Ns and bases with quality ≤25. Only the full collapsed set proceeds to BWA aln (-l 16500 -n 0.01 -o 2), samse, coordinate sort and markdup -s -r. No pooled controls, depth filter or downstream SNP BQ20 filter. The portable workflow was syntax checked; the original processing was not repeated.

## Optional exact-match replay

`python3 -B R2.8/replay_exact.py AUTHORIZED_INPUT_FOLDER` is a **new direct replay** of the comparison rule, not the original two-stage search script. It requires pysam and authorized inputs, and was not run on sequence data in this package check. Place the four final CONTROL.dedup.bam files (from the task work directory) and the 40 filenames listed in exact_match_by_file.tsv in one private input directory. Use original submitted FASTQs, not renamed archive exports. Confirm file identities independently before running.

The script compares complete sequences in either orientation against 215,939 primary MiSeq records, including unmapped records, and 428,818,142 records across 32 submitted FASTQs. Mates are counted separately. There is no target length, mapping or quality cutoff; exact equality necessarily requires equal lengths. It checks target counts and reports aggregate matches only. It does not compare the individuals directly or measure partial sharing.
