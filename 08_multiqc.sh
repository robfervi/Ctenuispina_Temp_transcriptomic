#!/usr/bin/env bash
# =============================================================================
# 08_multiqc.sh - one MultiQC report for the whole run: FastQC (raw/clean),
# SortMeRNA, trimming, Kraken2, HISAT2, samtools and featureCounts.
# =============================================================================
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$HERE/config.sh"
source "$HERE/lib.sh"

need multiqc
dirs=()
for d in "$DIR_QC" "$DIR_SMR/logs" "$DIR_TRIM/logs" "$DIR_CLEAN/logs" "$DIR_BAM/logs" "$DIR_BAMQC" "$DIR_COUNTS"; do
  [[ -d "$d" ]] && dirs+=("$d")
done
(( ${#dirs[@]} > 0 )) || die "nothing to summarise yet"

mkdir -p "$DIR_MULTIQC"
multiqc "${dirs[@]}" -o "$DIR_MULTIQC" -n multiqc_report --force --ignore "*multiqc*"
log "Report: $DIR_MULTIQC/multiqc_report.html"
