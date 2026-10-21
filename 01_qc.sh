#!/usr/bin/env bash
# =============================================================================
# 01_qc.sh <stage>      stage = raw | sortmerna | trimmed | clean   (default: raw)
# One generic FastQC + MultiQC script replacing the five near-identical copies.
# FastQC runs one file per core (QC_JOBS at once). Files that already have a
# report are skipped. run_all.sh only runs "raw" and "clean" (before/after);
# run the intermediate stages by hand if you need them.
# =============================================================================
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$HERE/config.sh"
source "$HERE/lib.sh"

stage="${1:-raw}"
need fastqc multiqc parallel
need_file "$SAMPLES"

case "$stage" in
  raw)       dir="" ;;
  sortmerna) dir="$DIR_SMR" ;;
  trimmed)   dir="$DIR_TRIM" ;;
  clean)     dir="$DIR_CLEAN" ;;
  *) die "unknown stage '$stage' (raw|sortmerna|trimmed|clean)" ;;
esac

outdir="$DIR_QC/$stage"
mkdir -p "$outdir"

# Collect the files to check (R1 and R2 of every sample).
files=()
while IFS=$'\t' read -r s r1 r2; do
  [[ -z "$ONLY" || "$s" == "$ONLY" ]] || continue
  if [[ -z "$dir" ]]; then files+=("$r1" "$r2"); else files+=("$dir/${s}_1.fq.gz" "$dir/${s}_2.fq.gz"); fi
done < <(tail -n +2 "$SAMPLES")

# Skip files that already have a FastQC report.
todo=()
for f in "${files[@]}"; do
  [[ -f "$f" ]] || die "input not found: $f (has the previous step finished?)"
  b="$(basename "$f")"; b="${b%.gz}"; b="${b%.fq}"; b="${b%.fastq}"
  if [[ "$FORCE" == 1 || ! -e "$outdir/${b}_fastqc.zip" ]]; then todo+=("$f"); fi
done

if (( ${#todo[@]} > 0 )); then
  log "FastQC [$stage]: ${#todo[@]} files, $QC_JOBS at a time"
  # Long-form flags only: some FastQC builds report "-d" as ambiguous against
  # their own --delete/--dir/--dup_length options and silently drop its value,
  # which then gets read as an extra input file ("Is a directory" error).
  printf '%s\n' "${todo[@]}" | parallel -j "$QC_JOBS" --halt soon,fail=1 fastqc --quiet --threads 1 --dir "$SCRATCH" --outdir "$outdir" {}
else
  log "FastQC [$stage]: all reports already present"
fi

multiqc "$outdir" -o "$outdir" -n "multiqc_${stage}" --force -q
log "QC [$stage] done: $outdir/multiqc_${stage}.html"
