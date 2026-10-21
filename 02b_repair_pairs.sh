#!/usr/bin/env bash
# =============================================================================
# 02b_repair_pairs.sh - fix R1/R2 pairing after SortMeRNA.
#
# SortMeRNA's internal parallel split/merge of reads can leave R1 and R2 out
# of sync (confirmed on this project's data, and also present in the old,
# fully serial P. lividus SortMeRNA runs - it is not specific to this
# pipeline's concurrency). fastp/Trimmomatic assume strict 1:1 R1/R2
# correspondence, so this step re-pairs reads by read ID with BBMap's
# repair.sh before trimming.
#
# Reads whose mate cannot be found are written to a separate "singletons"
# file (not used downstream) rather than silently dropped, so the exact
# number lost is known and can be reported in methods.
#
# Input : $DIR_SMR/<sample>_{1,2}.fq.gz        (raw SortMeRNA output)
# Output: $DIR_REPAIRED/<sample>_{1,2}.fq.gz   (re-paired, used by 03_trim.sh)
#         $DIR_REPAIRED/<sample>_singletons.fq.gz
#         $DIR_REPAIRED/logs/<sample>_repair.log
# =============================================================================
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$HERE/config.sh"
source "$HERE/lib.sh"

need "$BBMAP_REPAIR_CMD"
need_file "$SAMPLES"
mkdir -p "$DIR_REPAIRED/logs"

repair_one() {
  set -euo pipefail
  local s="$1"
  local i1="$DIR_SMR/$1_1.fq.gz" i2="$DIR_SMR/$1_2.fq.gz"
  local o1="$DIR_REPAIRED/$1_1.tmp.fq.gz" o2="$DIR_REPAIRED/$1_2.tmp.fq.gz"
  local os="$DIR_REPAIRED/$1_singletons.tmp.fq.gz"
  local log="$DIR_REPAIRED/logs/${1}_repair.log"
  local t n_s
  t="$(threads_for "$REPAIR_JOBS")"
  if is_done repair "$s"; then log "repair $s: already done"; return 0; fi
  [[ -f "$i1" && -f "$i2" ]] || die "repair $s: missing SortMeRNA output (run 02_sortmerna.sh first)"
  log "repair $s: start ($t threads)"

  # repair.sh is a BBTools/Java script, same -Xmx caveat as Trimmomatic
  # (see config.sh): pass an explicit heap, don't rely on its default.
  "$BBMAP_REPAIR_CMD" -Xmx"$REPAIR_XMX" t="$t" \
    in1="$i1" in2="$i2" \
    out1="$o1" out2="$o2" outs="$os" \
    overwrite=t \
    2> "$log"

  n_s=0
  if [[ -s "$os" ]]; then
    n_s=$(( $(zcat "$os" | wc -l) / 4 ))
  fi
  log "repair $s: $n_s singleton read(s) dropped (mate not found, see $log)"

  mv "$o1" "$DIR_REPAIRED/${s}_1.fq.gz"
  mv "$o2" "$DIR_REPAIRED/${s}_2.fq.gz"
  mv "$os" "$DIR_REPAIRED/${s}_singletons.fq.gz"
  mark_done repair "$s"
  log "repair $s: done"
}
export -f repair_one
run_samples repair_one "$REPAIR_JOBS"
