#!/usr/bin/env bash
# =============================================================================
# 06_bam_qc.sh - alignment QC, one pass per BAM, samples in parallel.
#
# Replaces 8b (FastQC on BAMs), 8c (samtools depth) and 8d (flagstat):
#   * FastQC on a BAM only re-reads the sequences; flagstat/idxstats/stats give
#     the alignment metrics and MultiQC reads them directly
#   * "samtools depth" wrote one line per genomic position (13 GB per sample).
#     "samtools coverage" writes one line per chromosome/scaffold instead.
#     For per-position coverage use mosdepth or bedtools genomecov -bga.
# Output: $DIR_BAMQC/<sample>.{flagstat,idxstats,stats}.txt, <sample>.coverage.tsv
# =============================================================================
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$HERE/config.sh"
source "$HERE/lib.sh"

need samtools parallel
need_file "$SAMPLES"
mkdir -p "$DIR_BAMQC"

bamqc_one() {
  set -euo pipefail
  local s="$1" bam="$DIR_BAM/$1.bam" o="$DIR_BAMQC/$1" t
  t="$(threads_for "$BAMQC_JOBS")"
  if is_done bamqc "$s"; then log "bamqc $s: already done"; return 0; fi
  [[ -f "$bam" ]] || die "bamqc $s: $bam not found"
  [[ -f "$bam.bai" ]] || samtools index -@ "$t" "$bam"
  samtools flagstat -@ "$t" "$bam" > "${o}.flagstat.txt"
  samtools idxstats "$bam"         > "${o}.idxstats.txt"
  samtools stats -@ "$t" "$bam"    > "${o}.stats.txt"
  samtools coverage "$bam"         > "${o}.coverage.tsv" || log "WARNING: 'samtools coverage' needs samtools >= 1.10"
  mark_done bamqc "$s"
  log "bamqc $s: done"
}
export -f bamqc_one
run_samples bamqc_one "$BAMQC_JOBS"
