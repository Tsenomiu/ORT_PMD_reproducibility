#!/usr/bin/env bash
# Strand-aware 3'-only soft clipping of the original unpaired, deduplicated collapsed library.
# Usage: bash trim_3prime.sh ORT15 INPUT.bam NEW_DIR [path/to/bamUtil/bam]
set -euo pipefail
[[ $# -eq 3 || $# -eq 4 ]] || { echo "Expected individual, indexed input BAM, fresh output directory, [bamUtil binary]" >&2; exit 2; }
id=$1
input=$2
out=$3
tool=${4:-bam}
case "$id" in
  ORT15) expected=20031270 ;;
  ORT16) expected=22432852 ;;
  *) echo "Unknown non-UDG library" >&2; exit 2 ;;
esac
[[ -s "$input" && -s "$input.bai" ]] || { echo "Input or .bam.bai missing" >&2; exit 3; }
samtools quickcheck -v "$input"
paired=$(samtools view -c -f 1 "$input")
n=$(samtools view -c "$input")
[[ "$paired" -eq 0 && "$n" -eq "$expected" ]] || { echo "Not the expected unpaired source; check provenance" >&2; exit 4; }
mkdir -- "$out"
printf 'individual\tstate\tinput_records\toutput_records\tpaired\n' > "$out/read_counts.tsv"
for length in 5 10; do
  state=trim3p$length
  target="$out/${id}_nu.collapsed.dedup.${state}.bam"
  tmp="$target.tmp.bam"
  "$tool" trimBam "$input" - -R "$length" -c | samtools sort -@ 2 -o "$tmp" -
  samtools quickcheck -v "$tmp"
  check=$(samtools view -c "$tmp")
  [[ "$check" -eq "$n" ]] || { echo "Read count changed: $state" >&2; exit 5; }
  mv "$tmp" "$target"
  samtools index -@ 2 "$target"
  printf '%s\t%s\t%s\t%s\t%s\n' "$id" "$state" "$n" "$check" "$paired" >> "$out/read_counts.tsv"
done
