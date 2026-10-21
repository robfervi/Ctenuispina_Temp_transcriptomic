#!/usr/bin/env bash
# =============================================================================
# 03_trim.sh - adapter / quality trimming (fastp by default, TRIMMER in config.sh).
#
# fastp: adapters from ADAPTERS, 3' sliding-window trimming (window 5, mean
# quality 20) and minimum length 25 - the equivalent of the Trimmomatic
# settings used in earlier projects. This is the trimmer used for this dataset.
# TRIMMER=trimmomatic runs Trimmomatic instead (ILLUMINACLIP 2:30:10,
# SLIDINGWINDOW 5:20, MINLEN 25, see TRIM_STEPS in config.sh); results are
# similar but not bit-identical. Unpaired Trimmomatic outputs go to /dev/null.
# Both run TRIM_JOBS samples at a time with a few threads each.
# Input : $DIR_REPAIRED/<sample>_{1,2}.fq.gz  (SortMeRNA output re-paired by
#         02b_repair_pairs.sh - fastp/Trimmomatic require exact R1/R2 sync,
#         which SortMeRNA's own output does not guarantee, see that script)
# Output: $DIR_TRIM/<sample>_{1,2}.fq.gz
# =============================================================================
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$HERE/config.sh"
source "$HERE/lib.sh"

need parallel
case "$TRIMMER" in
  trimmomatic) need "${TRIMMOMATIC_CMD%% *}" ;;
  fastp)       need fastp ;;
  *) die "TRIMMER must be trimmomatic or fastp" ;;
esac
need_file "$SAMPLES" "$ADAPTERS"
mkdir -p "$DIR_TRIM/logs"

trim_one() {
  set -euo pipefail
  local s="$1" i1="$DIR_REPAIRED/$1_1.fq.gz" i2="$DIR_REPAIRED/$1_2.fq.gz"
  local o1="$DIR_TRIM/$1_1.tmp.fq.gz" o2="$DIR_TRIM/$1_2.tmp.fq.gz" t
  t="$(threads_for "$TRIM_JOBS")"
  if is_done trim "$s"; then log "trim $s: already done"; return 0; fi
  [[ -f "$i1" && -f "$i2" ]] || die "trim $s: missing repaired reads (run 02b_repair_pairs.sh first)"
  log "trim $s: start ($TRIMMER, $t threads)"

  if [[ "$TRIMMER" == trimmomatic ]]; then
    # shellcheck disable=SC2086   # TRIMMOMATIC_CMD and TRIM_STEPS must word-split
    # -Xmx must come before/around the passthrough args - the conda wrapper
    # scans the whole argv for -Xm* flags regardless of position, but pass it
    # up front for clarity. Without it the wrapper defaults to -Xmx1g, too
    # little for a multi-threaded run on these file sizes (see config.sh).
    $TRIMMOMATIC_CMD -Xmx"$TRIM_XMX" PE -threads "$t" -phred33 "$i1" "$i2" \
      "$o1" /dev/null "$o2" /dev/null \
      $TRIM_STEPS 2> "$DIR_TRIM/logs/${s}_trimming.log"
  else
    (( t > 16 )) && t=16
    fastp -i "$i1" -I "$i2" -o "$o1" -O "$o2" -w "$t" \
      --adapter_fasta "$ADAPTERS" \
      --cut_right --cut_right_window_size 5 --cut_right_mean_quality 20 \
      --length_required 25 \
      --json "$DIR_TRIM/logs/${s}.fastp.json" --html "$DIR_TRIM/logs/${s}.fastp.html" \
      2> "$DIR_TRIM/logs/${s}_fastp.log"
  fi
  mv "$o1" "$DIR_TRIM/${s}_1.fq.gz"
  mv "$o2" "$DIR_TRIM/${s}_2.fq.gz"
  mark_done trim "$s"
  log "trim $s: done"
}
export -f trim_one
run_samples trim_one "$TRIM_JOBS"
