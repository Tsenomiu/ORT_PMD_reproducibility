#!/usr/bin/env bash
# Exercise the five chromosome templates only. No data files or external tools required.
set -euo pipefail
cfg=${1:-"$(dirname "$0")/config.example.sh"}
names=(PHASE3_REF_PATTERN PHASE3_SITES_TSV_PATTERN GENETIC_MAP_PATTERN AF_TABLE_PATTERN CONCORDANCE_FREQ_PATTERN)
patterns=(
  '/path/to/1000G/chr{CHROM}.bcf'
  '/path/to/1000G/chr{CHROM}.sites.tsv.gz'
  '/path/to/maps/chr{CHROM}.gmap.gz'
  '/path/to/1000G_AF/v51.1_1240k_AF_ch{CHROM}.fixed.tsv'
  '/path/to/concordance_inputs/frequency/chr{CHROM}.vcf.gz'
)
check_patterns() {
  local i var pattern expected chrom observed
  for i in "${!names[@]}"; do
    var=${names[i]}
    pattern=${!var}
    expected=${patterns[i]}
    if [[ "$pattern" != "$expected" ]]; then
      printf 'Failed %s: %s\n' "$1" "$var" >&2
      return 1
    fi
    for chrom in 1 22; do
      # Same placeholder expansion as stage 05.
      observed=${pattern//\{CHROM\}/$chrom}
      [[ "$observed" == "${expected%%\{CHROM\}*}$chrom${expected#*\{CHROM\}}" ]] || return 1
    done
  done
}
unset "${names[@]}"
source "$cfg"
check_patterns defaults
source "$cfg"
check_patterns reloaded
for var in "${names[@]}"; do export "$var="; done
source "$cfg"
check_patterns empty
for i in "${!names[@]}"; do
  patterns[i]="custom path "${i}'/chr{CHROM}.example'
  export "${names[i]}=${patterns[i]}"
done
source "$cfg"
check_patterns overrides
source "$cfg"
check_patterns repeated_overrides
printf '%s\n' 'PASS: five chromosome templates; defaults, reloading, empty and exported paths with spaces; chr1 and chr22.'
