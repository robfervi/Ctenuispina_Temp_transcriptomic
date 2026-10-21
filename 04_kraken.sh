#!/usr/bin/env bash
# =============================================================================
# 04_kraken.sh - remove reads classified as bacteria / archaea / virus / human.
#
# Changes vs. the previous script:
#   * --memory-mapping: the database is mapped from disk and shared through the
#     page cache, so KRAKEN_JOBS samples run at once without each one loading
#     its own copy of the DB into RAM (that load dominated the run time)
#   * --output /dev/null: the per-read classification table was printed to
#     stdout for every read and never used; the --report file is kept
#   * classified reads are not written unless KRAKEN_SAVE_CLASSIFIED=1
#   * unclassified reads are compressed (pigz if available) right away
# If the DB sits on a slow network disk, copy it to a local disk / /dev/shm and
# point KRAKEN_DB there.
# Input : $DIR_TRIM/<sample>_{1,2}.fq.gz
# Output: $DIR_CLEAN/<sample>_{1,2}.fq.gz  (reads passed on to HISAT2)
# =============================================================================
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$HERE/config.sh"
source "$HERE/lib.sh"

need kraken2 parallel
need_file "$SAMPLES" "$KRAKEN_DB"
mkdir -p "$DIR_CLEAN/logs" "$SCRATCH/kraken"

kraken_one() {
  set -euo pipefail
  local s="$1" i1="$DIR_TRIM/$1_1.fq.gz" i2="$DIR_TRIM/$1_2.fq.gz"
  local wd="$SCRATCH/kraken/$1" t gz args
  t="$(threads_for "$KRAKEN_JOBS")"
  if is_done kraken "$s"; then log "kraken $s: already done"; return 0; fi
  [[ -f "$i1" && -f "$i2" ]] || die "kraken $s: missing trimmed reads"
  log "kraken $s: start ($t threads)"

  safe_rm_dir "$wd"; mkdir -p "$wd"
  args=(--db "$KRAKEN_DB" --threads "$t" --paired --memory-mapping
        --output /dev/null --report "$DIR_CLEAN/logs/${s}_report.txt"
        --unclassified-out "$wd/${s}#.fq")
  if [[ "$KRAKEN_SAVE_CLASSIFIED" == 1 ]]; then args+=(--classified-out "$wd/${s}_classified#.fq"); fi
  kraken2 "${args[@]}" "$i1" "$i2"

  gz="$(gz_cmd "$t")"
  # shellcheck disable=SC2086   # gz is "pigz -p N" or "gzip"
  $gz "$wd/${s}_1.fq" "$wd/${s}_2.fq"
  mv "$wd/${s}_1.fq.gz" "$DIR_CLEAN/${s}_1.fq.gz"
  mv "$wd/${s}_2.fq.gz" "$DIR_CLEAN/${s}_2.fq.gz"
  if [[ "$KRAKEN_SAVE_CLASSIFIED" == 1 ]]; then
    mkdir -p "$DIR_CLEAN/classified"
    # shellcheck disable=SC2086
    $gz "$wd/${s}_classified_1.fq" "$wd/${s}_classified_2.fq"
    mv "$wd/${s}_classified_"*.fq.gz "$DIR_CLEAN/classified/"
  fi
  safe_rm_dir "$wd"
  mark_done kraken "$s"
  log "kraken $s: done"
}
export -f kraken_one
run_samples kraken_one "$KRAKEN_JOBS"
