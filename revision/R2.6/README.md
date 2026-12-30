# R2.6 | Joint mitochondrial callability

Run `python3 -B R2.6/verify.py` for an offline arithmetic check on the supplied summaries (Python 3.10+, standard library). All tables are tab-delimited.

- `mt_joint.tsv` counts high-quality callable positions at summed INFO/DP4 depths 1, 3, 5 and 10. A position requires a supported haploid nucleotide call, not just nonzero depth. Joint = callable in both; only_15 and only_16 are exclusive; neither includes uncovered positions. Shared_SNV counts identical alternate calls within the joint set. The denominator is 16,568 positions: 16,569 minus the artificial rCRS N spacer at 3107; indel records are skipped without discarding genuine single-base calls at the upstream anchor.
- `haplogrep_classification.tsv`, `mtdna_pair_concordance.tsv`, `mtdna_3106_spacer_audit.tsv` and `mtdna_target_site_support.tsv` give the corrected input category, mitochondrial lineage, SNP summaries, spacer artifact and read support at 4215 and 7028. These are summaries, not read or genotype files. ORT16 C7028T has one supporting read; ORT15 has no qualifying coverage at 7028. This does not establish a discordance.
- Joint depth ≥3 gives 13,663 concordant positions (82.47%), including 36 shared alternate calls. Neither mitochondrial concordance nor the shared D4o1 assignment establishes the order of the parent–offspring relationship.

## Recheck from the original focal calls

`python3 -B R2.6/joint.py ORIGINAL_CALL_DIRECTORY NEW_DIRECTORY` reproduces the four callability rows from the original corrected, collapsed-only full-UDG callsets. It was verified against the existing files and reproduced mt_joint.tsv byte-for-byte. It does not remap reads or run HaploGrep.

This second check requires both all-sites `vcf/ORT{15,16}.mtDNA.collapsed_only.vcf.gz` (not a variants-only export), `metrics/ORT{15,16}.called_alt_snps.tsv`, and `provenance/SHA256SUMS.key_outputs.txt` within ORIGINAL_CALL_DIRECTORY. The four expected file hashes are provided in expected_inputs.sha256; the script checks them against the original provenance file and data. The genotype calls themselves are not redistributed. Calls used bcftools 1.16, haploid multiallelic mode, MAPQ and BQ ≥30, BAQ disabled. Do not merge nested read-set states. The separate comparison depth threshold does not change variant calling.
