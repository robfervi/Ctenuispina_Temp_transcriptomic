#!/usr/bin/env bash
# =============================================================================
# 00_make_samplesheet.sh
# Scans every directory in RAW_DIRS and groups FASTQ files by sample, writing
# $OUT/samples.tsv:
#
#     sample <TAB> r1 <TAB> r2
#
# Novogene delivers RNA-seq raw data in two different layouts depending on the
# order, and this script accepts both, even mixed within the same RAW_DIRS:
#   * per-sample subfolder: <RawData>/<sample>/<sample>..._1.fq.gz
#   * flat                : <RawData>/<sample>_1.fq.gz              (this run)
#
# If a sample has more than one read pair (several lanes and/or present in both
# sequencing batches) the pairs are concatenated into $OUT/00_merged/. Plain
# `cat` of .gz files is valid gzip, so no decompression is needed (the old notes
# used `zcat ... > x.fq.gz`, which writes an UNcompressed file with a .gz name).
#
# A mate's R2 is normally right beside its R1, but Novogene has been known to
# split the two mates of the SAME pair across different delivery batches (seen
# on this run: Cten21_7_1.fq.gz in _02, Cten21_7_2.fq.gz in _01). If the mate
# isn't next to R1, this script also looks for it in every other RAW_DIRS
# entry before giving up - that still counts as ONE pair, not two.
#
# CHECK THE PRINTED TABLE: merging assumes that the same sample name in two
# batches is the same library sequenced twice.
# =============================================================================
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$HERE/config.sh"
source "$HERE/lib.sh"

mkdir -p "$OUT" "$DIR_MERGED"
RAW_TSV="$OUT/samples_raw.tsv"

declare -A R1 R2 NPAIRS

# find_mate_r2 R1 : echoes the path of R1's mate, checking beside R1 first and
# then every RAW_DIRS entry (flat root and per-sample subfolder). Empty + fail
# if no mate is found anywhere.
find_mate_r2() {
  local r1="$1" suffix1 suffix2 base cand d
  case "$r1" in
    *_1.fq.gz)    suffix1="_1.fq.gz"    ; suffix2="_2.fq.gz" ;;
    *_1.fastq.gz) suffix1="_1.fastq.gz" ; suffix2="_2.fastq.gz" ;;
    *) die "unexpected R1 filename: $r1" ;;
  esac
  base="$(basename "$r1" "$suffix1")"

  cand="$(dirname "$r1")/${base}${suffix2}"
  [[ -f "$cand" ]] && { echo "$cand"; return 0; }

  for d in "${RAW_DIRS[@]}"; do
    for cand in "$d/${base}${suffix2}" "$d/${base}/${base}${suffix2}"; do
      [[ -f "$cand" ]] && { echo "$cand"; return 0; }
    done
  done
  return 1
}

# add_pair SAMPLE R1 : registers one read-pair for SAMPLE (mate file must exist
# somewhere in RAW_DIRS, see find_mate_r2 above).
add_pair() {
  local sample="$1" r1="$2" r2
  r2="$(find_mate_r2 "$r1")" || die "mate file not found for $r1 (checked its own folder and every RAW_DIRS entry)"
  if [[ "$(dirname "$r1")" != "$(dirname "$r2")" ]]; then
    log "NOTE: $sample mates split across batches: R1=$r1 R2=$r2"
  fi
  R1[$sample]+="${R1[$sample]:+,}$r1"
  R2[$sample]+="${R2[$sample]:+,}$r2"
  NPAIRS[$sample]=$(( ${NPAIRS[$sample]:-0} + 1 ))
}

for d in "${RAW_DIRS[@]}"; do
  need_file "$d"

  # Layout A: flat - <RawData>/<sample>_1.fq.gz directly (this run's layout).
  mapfile -t flat_r1 < <(find "$d" -maxdepth 1 -type f \( -name '*_1.fq.gz' -o -name '*_1.fastq.gz' \) | sort)
  for r1 in "${flat_r1[@]}"; do
    case "$r1" in
      *_1.fq.gz)    sample="$(basename "$r1" _1.fq.gz)" ;;
      *_1.fastq.gz) sample="$(basename "$r1" _1.fastq.gz)" ;;
    esac
    add_pair "$sample" "$r1"
  done

  # Layout B: per-sample subfolder - <RawData>/<sample>/*_1.fq.gz.
  for sdir in "$d"/*/; do
    [[ -d "$sdir" ]] || continue
    sample="$(basename "$sdir")"
    mapfile -t r1s < <(find "$sdir" -maxdepth 1 -type f \( -name '*_1.fq.gz' -o -name '*_1.fastq.gz' \) | sort)
    if (( ${#r1s[@]} == 0 )); then log "WARNING: no *_1.fq.gz in $sdir - skipped"; continue; fi
    for r1 in "${r1s[@]}"; do add_pair "$sample" "$r1"; done
  done
done
(( ${#R1[@]} > 0 )) || die "no samples found in RAW_DIRS (checked both flat and per-sample-subfolder layouts)"

# Table of what was found (sample, number of read pairs, r1 list, r2 list).
{
  printf 'sample\tn_pairs\tr1\tr2\n'
  for s in $(printf '%s\n' "${!R1[@]}" | sort); do
    printf '%s\t%s\t%s\t%s\n' "$s" "${NPAIRS[$s]}" "${R1[$s]}" "${R2[$s]}"
  done
} > "$RAW_TSV"

log "Found ${#R1[@]} samples:"
awk -F'\t' 'NR>1{printf "  %-12s %s read pair(s)%s\n",$1,$2,($2>1?"  -> will be concatenated":"")}' "$RAW_TSV" >&2

# Concatenate multi-pair samples (in parallel), keeping R1/R2 in the same order.
merge_one() {
  set -euo pipefail
  local sample="$1" r1s="$2" r2s="$3" a b
  IFS=, read -r -a a <<< "$r1s"
  IFS=, read -r -a b <<< "$r2s"
  if [[ -s "$DIR_MERGED/${sample}_1.fq.gz" && -s "$DIR_MERGED/${sample}_2.fq.gz" && "$FORCE" != 1 ]]; then
    log "merge $sample: already done"; return 0
  fi
  cat "${a[@]}" > "$DIR_MERGED/${sample}_1.fq.gz.tmp" && mv "$DIR_MERGED/${sample}_1.fq.gz.tmp" "$DIR_MERGED/${sample}_1.fq.gz"
  cat "${b[@]}" > "$DIR_MERGED/${sample}_2.fq.gz.tmp" && mv "$DIR_MERGED/${sample}_2.fq.gz.tmp" "$DIR_MERGED/${sample}_2.fq.gz"
  log "merge $sample: ${#a[@]} pairs concatenated"
}
export -f merge_one log
if awk -F'\t' 'NR>1 && $2>1{f=1} END{exit !f}' "$RAW_TSV"; then
  awk -F'\t' 'NR>1 && $2>1{print $1"\t"$3"\t"$4}' "$RAW_TSV" \
    | parallel --colsep '\t' -j 4 --halt now,fail=1 merge_one {1} {2} {3}
fi

# Final sample sheet used by all the other steps.
{
  printf 'sample\tr1\tr2\n'
  awk -F'\t' -v m="$DIR_MERGED" 'NR>1{ if($2>1) print $1"\t"m"/"$1"_1.fq.gz\t"m"/"$1"_2.fq.gz"; else print $1"\t"$3"\t"$4 }' "$RAW_TSV"
} > "$SAMPLES"

log "Sample sheet written to $SAMPLES"
