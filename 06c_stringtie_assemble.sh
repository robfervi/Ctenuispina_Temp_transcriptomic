#!/usr/bin/env bash
# =============================================================================
# 06c_stringtie_assemble.sh - de novo transcript assembly per sample.
#
# GCA_984588355.1 (eaCosTenu1.1) has no published gene annotation yet (its
# GBFF only has source/assembly_gap features), so there is no GTF to count
# reads against. StringTie builds one from your own HISAT2 alignments: for
# each sample it assembles transcripts directly from the BAM, guided only by
# the splice junctions in the alignment, no reference annotation required.
# 06d_stringtie_merge.sh then combines all per-sample GTFs into one gene set.
#
# Resulting genes will be StringTie IDs (MSTRG.123), not named/functional
# genes - that is expected. Functional annotation is done afterwards by
# 09_transdecoder.sh (gffread + TransDecoder) and 10_eggnog.sh (eggNOG-mapper).
#
# Input : $DIR_BAM/<sample>.bam
# Output: $DIR_STRINGTIE/<sample>.gtf
# =============================================================================
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$HERE/config.sh"
source "$HERE/lib.sh"

need stringtie parallel
need_file "$SAMPLES"
mkdir -p "$DIR_STRINGTIE"

strand_flag=()
case "$LIB_STRAND" in
  forward) strand_flag=(--fr) ;;
  reverse) strand_flag=(--rf) ;;
esac
# LIB_STRAND is still "unstranded" the first time you run this (before
# 06b_infer_strandedness.sh has anything to test against) - that is fine,
# StringTie just assembles both-strand transcripts where it can't tell.

assemble_one() {
  set -euo pipefail
  local s="$1" bam="$DIR_BAM/$1.bam" t
  t="$(threads_for "$STRINGTIE_JOBS")"
  if is_done stringtie_asm "$s"; then log "stringtie $s: already done"; return 0; fi
  [[ -f "$bam" ]] || die "stringtie $s: $bam not found (has step 05 finished?)"
  log "stringtie $s: start ($t threads)"
  stringtie "$bam" -p "$t" ${strand_flag[@]+"${strand_flag[@]}"} \
    -o "$DIR_STRINGTIE/${s}.gtf" -l "STRG_${s}" \
    > "$DIR_STRINGTIE/${s}.log" 2>&1
  mark_done stringtie_asm "$s"
  log "stringtie $s: done"
}
export -f assemble_one
run_samples assemble_one "$STRINGTIE_JOBS"
