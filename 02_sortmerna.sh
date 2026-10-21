#!/usr/bin/env bash
# =============================================================================
# 02_sortmerna.sh - remove rRNA reads.
#
# Changes vs. the previous script:
#   * the rRNA index is built ONCE (it was rebuilt for every sample)
#   * one private workdir per sample, so several samples run at the same time
#     (SMR_JOBS x THREADS) instead of one sample with 100 threads
#   * no --sam output, temporary rRNA reads/kvdb are deleted afterwards
#   * no "rm -rf $OUTPUT_DIR" at the start: re-running resumes where it stopped
# Output: $DIR_SMR/<sample>_1.fq.gz, <sample>_2.fq.gz (non-rRNA reads)
# =============================================================================
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$HERE/config.sh"
source "$HERE/lib.sh"

need "$SORTMERNA_CMD" parallel
need_file "$SMR_DB" "$SAMPLES"
mkdir -p "$DIR_SMR/logs" "$SCRATCH/smr"

# ---- 1. index the rRNA database once ----------------------------------------
# A non-empty $SMR_IDX is NOT proof the index is complete - a crashed/killed
# build leaves partial files there too (this bit us once already: SortMeRNA
# then refused to align with "index is not ready" against that leftover junk).
# Use an explicit done-marker instead, like every other step, and wipe
# $SMR_IDX before each real (re)build so no stale files can mix in.
if is_done smr_index idx; then
  log "SortMeRNA index: already built"
else
  log "Building SortMeRNA index in $SMR_IDX"
  rm -rf "$SMR_IDX"; mkdir -p "$SMR_IDX"
  # SortMeRNA 4.3.6's index-build-only mode (--index 1, no --reads) has proven
  # unreliable here: it has failed with "Missing required flag: reads" (a pure
  # argument-parsing error, before any real work starts) even with short /tmp
  # paths and a capped thread count - identical commands that fail from this
  # script succeed when typed by hand. Path length and thread count are both
  # ruled out; what's left is a race in the binary itself that shows up under
  # this script's execution context (nice/ionice, no tty, piped through tee,
  # inside screen) and not in an interactive shell. We can't fix the binary,
  # so retry a few times instead of failing the whole pipeline over it.
  build_tmp="$(mktemp -d /tmp/smr_idx_build.XXXXXX)"
  idx_threads=$(( NCPU < 16 ? NCPU : 16 ))
  retry 5 "$SORTMERNA_CMD" --ref "$SMR_DB" --idx-dir "$build_tmp/idx" --index 1 --workdir "$build_tmp/wd" --threads "$idx_threads"
  mv "$build_tmp/idx/"* "$SMR_IDX/"
  rm -rf "$build_tmp"
  mark_done smr_index idx
fi

# ---- 2. one job per sample ---------------------------------------------------
smr_one() {
  set -euo pipefail
  local s="$1" r1="$2" r2="$3"
  local wd="$SCRATCH/smr/$s" t f1 f2
  t="$(threads_for "$SMR_JOBS")"
  if is_done smr "$s"; then log "sortmerna $s: already done"; return 0; fi
  log "sortmerna $s: start ($t threads)"

  safe_rm_dir "$wd"; mkdir -p "$wd"
  # Same flaky-binary issue as the index build above: retry instead of letting
  # one bad invocation fail the whole run.
  retry 5 "$SORTMERNA_CMD" --ref "$SMR_DB" --idx-dir "$SMR_IDX" --index 0 \
    --reads "$r1" --reads "$r2" \
    --workdir "$wd" \
    --aligned "$wd/${s}_rRNA" --other "$wd/${s}_nonrRNA" \
    --fastx --out2 --log --threads "$t"

  # SortMeRNA appends _fwd/_rev (+ extension) to the --other prefix: find them.
  f1="$(find "$wd" -maxdepth 1 -name "${s}_nonrRNA*_fwd*.gz")"
  f2="$(find "$wd" -maxdepth 1 -name "${s}_nonrRNA*_rev*.gz")"
  [[ -n "$f1" && -n "$f2" && "$f1" != *$'\n'* && "$f2" != *$'\n'* ]] \
    || die "sortmerna $s: could not identify the non-rRNA output files in $wd"
  mv "$f1" "$DIR_SMR/${s}_1.fq.gz"
  mv "$f2" "$DIR_SMR/${s}_2.fq.gz"

  # Log (MultiQC reads it) and optionally the rRNA reads.
  find "$wd" -maxdepth 2 -name '*.log' | head -1 | while read -r l; do cp "$l" "$DIR_SMR/logs/${s}.log"; done
  if [[ "$KEEP_RRNA" == 1 ]]; then
    mkdir -p "$DIR_SMR/rRNA"; find "$wd" -maxdepth 1 -name "${s}_rRNA*.gz" -exec mv {} "$DIR_SMR/rRNA/" \;
  fi
  safe_rm_dir "$wd"
  mark_done smr "$s"
  log "sortmerna $s: done"
}
export -f smr_one
run_samples smr_one "$SMR_JOBS"
