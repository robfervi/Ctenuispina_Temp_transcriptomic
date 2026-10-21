#!/usr/bin/env bash
# =============================================================================
# lib.sh - shared helpers. Sourced by every step after config.sh.
# =============================================================================

# GNU parallel runs exported bash functions; make sure it uses bash.
export PARALLEL_SHELL=/bin/bash
export TMPDIR="${TMPDIR:-$SCRATCH}"
mkdir -p "$LOGDIR" "$SCRATCH"

log() { printf '[%s] %s\n' "$(date '+%F %T')" "$*" >&2; }
die() { log "ERROR: $*"; exit 1; }

# retry N CMD... : runs CMD, retrying up to N times total on failure, with a
# short pause between attempts. Some third-party binaries here are flaky under
# this server's scheduling (see 02_sortmerna.sh) - this papers over that
# without silently ignoring a real, persistent failure.
retry() {
  local n="$1" tries=0 rc
  shift
  until "$@"; do
    rc=$?
    tries=$((tries + 1))
    if (( tries >= n )); then return "$rc"; fi
    log "retry $tries/$n after failure (exit $rc): $*"
    sleep 5
  done
}

# need cmd... : abort early if a required program is missing.
need() {
  local c missing=0
  for c in "$@"; do
    command -v "$c" >/dev/null 2>&1 || { log "missing program: $c"; missing=1; }
  done
  [[ $missing -eq 0 ]] || die "install the missing programs (e.g. conda install -c bioconda ...) and retry"
}

# need_file file... : abort early if a required file/dir is missing.
need_file() {
  local f
  for f in "$@"; do [[ -e "$f" ]] || die "file not found: $f (check config.sh)"; done
}

# threads_for JOBS : cores per job so that JOBS x threads ~ NCPU (min 1).
threads_for() {
  local t=$(( NCPU / $1 ))
  (( t < 1 )) && t=1
  echo "$t"
}

# Resume support: each finished (step, sample) leaves a marker file.
done_marker() { echo "$OUT/.done/$1/$2"; }
is_done()     { [[ "$FORCE" != 1 && -e "$(done_marker "$1" "$2")" ]]; }
mark_done()   { mkdir -p "$OUT/.done/$1"; : > "$(done_marker "$1" "$2")"; }

# safe_rm_dir DIR : only removes directories located under $SCRATCH.
safe_rm_dir() {
  [[ -n "${1:-}" && "$1" == "$SCRATCH"/* ]] || die "refusing to delete '$1' (not under \$SCRATCH)"
  rm -rf -- "$1"
}

# gz_cmd : compressor for uncompressed FASTQ (pigz if available).
gz_cmd() { if command -v pigz >/dev/null 2>&1; then echo "pigz -p $1"; else echo "gzip"; fi; }

# run_samples FUNCTION JOBS
#   Calls FUNCTION <sample> <r1> <r2> for every row of samples.tsv, JOBS at a
#   time. FUNCTION must be defined by the caller and exported (export -f).
#   Stops at the first failure; re-running skips samples already marked done.
run_samples() {
  local fn="$1" jobs="$2"
  need_file "$SAMPLES"
  export -f log die is_done mark_done done_marker safe_rm_dir gz_cmd threads_for retry
  tail -n +2 "$SAMPLES" \
    | { if [[ -n "$ONLY" ]]; then awk -F'\t' -v s="$ONLY" '$1==s'; else cat; fi; } \
    | parallel --colsep '\t' -j "$jobs" --halt soon,fail=1 \
        --joblog "$LOGDIR/${fn}.joblog" "$fn" {1} {2} {3}
  log "$fn finished. Failed jobs, if any, are listed in $LOGDIR/${fn}.joblog"
}

# prepare_gtf : echo the path of a GTF for ANNOTATION, converting GFF if needed.
prepare_gtf() {
  local a="$ANNOTATION"
  need_file "$a"
  case "$a" in
    *.gtf) echo "$a" ;;
    *.gff|*.gff3)
      local g="${a%.*}.gtf"
      if [[ ! -s "$g" ]]; then
        if command -v agat_convert_sp_gff2gtf.pl >/dev/null 2>&1; then
          agat_convert_sp_gff2gtf.pl --gff "$a" -o "$g" >&2
        elif command -v gffread >/dev/null 2>&1; then
          gffread "$a" -T -o "$g" >&2
        else
          die "cannot convert $a to GTF: install agat or gffread"
        fi
      fi
      echo "$g" ;;
    *) die "ANNOTATION must end in .gtf, .gff or .gff3" ;;
  esac
}

# fc_paired_flags : flags for paired-end counting. Since subread 2.0.2, "-p" alone
# no longer counts fragments; "--countReadPairs" is required as well.
fc_paired_flags() {
  local v
  v="$(featureCounts -v 2>&1 | grep -oE 'v[0-9]+\.[0-9]+(\.[0-9]+)?' | head -1 | tr -d v || true)"
  if [[ -n "$v" && "$(printf '%s\n2.0.2\n' "$v" | sort -V | head -1)" == "2.0.2" ]]; then
    echo "-p --countReadPairs"
  else
    echo "-p"
  fi
}
