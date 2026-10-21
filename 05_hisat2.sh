#!/usr/bin/env bash
# =============================================================================
# 05_hisat2.sh - map to the C. tenuispina reference genome (GCA_984588355.1).
#
# Changes vs. the previous script:
#   * index built once, with all threads, into a fixed location (before, the
#     index was written to the current directory but read from $GENOME_DIR)
#   * samtools sort gets several threads and memory (default: 1 thread, which
#     throttled HISAT2 no matter how many -p threads it had)
#   * MAP_JOBS samples at once; per-sample HISAT2 summary kept for MultiQC
#   * BAM indexed at the end (needed by samtools stats/coverage and IGV)
# Input : $DIR_CLEAN/<sample>_{1,2}.fq.gz
# Output: $DIR_BAM/<sample>.bam (+ .bai), $DIR_BAM/logs/<sample>.hisat2.log
# =============================================================================
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$HERE/config.sh"
source "$HERE/lib.sh"

need hisat2 hisat2-build samtools parallel
need_file "$SAMPLES" "$GENOME_FASTA"
mkdir -p "$DIR_BAM/logs" "$(dirname "$HISAT2_INDEX")" "$SCRATCH/sort"

# ---- 1. index (once) ---------------------------------------------------------
if [[ "$FORCE" == 1 || ( ! -e "${HISAT2_INDEX}.1.ht2" && ! -e "${HISAT2_INDEX}.1.ht2l" ) ]]; then
  build_extra=()
  if [[ "$HISAT2_USE_ANNOTATION" == 1 ]]; then
    need hisat2_extract_splice_sites.py hisat2_extract_exons.py
    gtf="$(prepare_gtf)"
    hisat2_extract_splice_sites.py "$gtf" > "${HISAT2_INDEX}.ss"
    hisat2_extract_exons.py "$gtf" > "${HISAT2_INDEX}.exon"
    build_extra=(--ss "${HISAT2_INDEX}.ss" --exon "${HISAT2_INDEX}.exon")
  fi
  log "Building HISAT2 index ($NCPU threads)"
  hisat2-build -p "$NCPU" ${build_extra[@]+"${build_extra[@]}"} "$GENOME_FASTA" "$HISAT2_INDEX" > "$LOGDIR/hisat2-build.log" 2>&1
fi

# ---- 2. one job per sample ---------------------------------------------------
map_one() {
  set -euo pipefail
  local s="$1" i1="$DIR_CLEAN/$1_1.fq.gz" i2="$DIR_CLEAN/$1_2.fq.gz"
  local bam="$DIR_BAM/$1.bam" t strand=()
  t="$(threads_for "$MAP_JOBS")"
  if is_done hisat2 "$s"; then log "hisat2 $s: already done"; return 0; fi
  [[ -f "$i1" && -f "$i2" ]] || die "hisat2 $s: missing cleaned reads"
  if [[ -n "$HISAT2_STRAND" ]]; then strand=(--rna-strandness "$HISAT2_STRAND"); fi
  log "hisat2 $s: start ($t + $SORT_THREADS threads)"

  # HISAT2 prints its alignment summary on stderr: keep it (MultiQC parses it).
  hisat2 -p "$t" -x "$HISAT2_INDEX" ${strand[@]+"${strand[@]}"} -1 "$i1" -2 "$i2" \
      2> "$DIR_BAM/logs/${s}.hisat2.log" \
    | samtools sort -@ "$SORT_THREADS" -m "$SORT_MEM" -T "$SCRATCH/sort/$s" -O bam -o "$bam.tmp" -
  mv "$bam.tmp" "$bam"
  samtools index -@ "$SORT_THREADS" "$bam"
  mark_done hisat2 "$s"
  log "hisat2 $s: done"
}
export -f map_one
run_samples map_one "$MAP_JOBS"
