#!/usr/bin/env bash
# =============================================================================
# 07_featurecounts.sh - gene counts for all samples in ONE featureCounts call.
#
# Changes vs. the previous script:
#   * "-p" alone no longer counts fragments in subread >= 2.0.2, so
#     --countReadPairs is added automatically when the installed version needs it
#   * strandedness comes from LIB_STRAND (see 06b_infer_strandedness.sh)
#   * feature type is configurable (FC_FEATURE, default exon; was "gene")
#   * BAMs are taken from samples.tsv in that order (not a *.bam glob)
#   * by default ANNOTATION is the merged.gtf that 06c/06d assembled from your
#     own alignments with StringTie (no published annotation exists yet for
#     this assembly) - genes will be MSTRG.* IDs until you annotate them
# Output: $DIR_COUNTS/counts.txt (+ .summary) and counts_matrix.tsv, a clean
#         gene x sample matrix (column names = sample names) ready for DESeq2.
# =============================================================================
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$HERE/config.sh"
source "$HERE/lib.sh"

need featureCounts
need_file "$SAMPLES"
gtf="$(prepare_gtf)"
mkdir -p "$DIR_COUNTS"

bams=()
while IFS=$'\t' read -r s _ _; do
  [[ -f "$DIR_BAM/$s.bam" ]] || die "BAM not found for $s (has step 05 finished?)"
  bams+=("$DIR_BAM/$s.bam")
done < <(tail -n +2 "$SAMPLES")

log "featureCounts: ${#bams[@]} BAMs, -s $FC_STRAND, -t $FC_FEATURE -g $FC_ATTR"
# featureCounts rejects -T above 64 ("Value for argument -T is out of range: 1
# to 64"), unlike every other tool in this pipeline - clamp it here.
fc_threads=$(( NCPU < 64 ? NCPU : 64 ))
# shellcheck disable=SC2046,SC2086   # fc_paired_flags and FC_EXTRA must word-split
featureCounts $(fc_paired_flags) -T "$fc_threads" -s "$FC_STRAND" -t "$FC_FEATURE" -g "$FC_ATTR" $FC_EXTRA \
  -a "$gtf" -o "$DIR_COUNTS/counts.txt" "${bams[@]}" 2> "$DIR_COUNTS/featurecounts.log"

# Clean matrix: drop the comment line and the Chr/Start/End/Strand/Length columns.
awk -F'\t' 'NR==1{next}
  NR==2{printf "Geneid"; for(i=7;i<=NF;i++){n=$i; sub(".*/","",n); sub("\\.bam$","",n); printf "\t%s",n} printf "\n"; next}
  {printf "%s",$1; for(i=7;i<=NF;i++) printf "\t%s",$i; printf "\n"}' \
  "$DIR_COUNTS/counts.txt" > "$DIR_COUNTS/counts_matrix.tsv"
log "featureCounts done: $DIR_COUNTS/counts_matrix.tsv"
