#!/usr/bin/env bash
# =============================================================================
# 09_transdecoder.sh - extract transcript sequences from the merged StringTie
# GTF and predict coding regions, producing a protein FASTA for eggNOG-mapper.
#
# No published annotation exists for this assembly (see 06c_stringtie / merge
# and 07_featurecounts.sh), so the merged GTF only carries MSTRG.* coordinates
# - eggNOG-mapper needs actual sequences. This script:
#   1) pulls transcript (nucleotide) sequences out of the merged GTF with gffread
#   2) runs TransDecoder to find the most likely ORF per transcript and
#      translate it, since eggNOG-mapper is both faster and more sensitive on
#      protein input than on raw nucleotide/transcript sequences
#
# TransDecoder (and gffread, needed just before it) are expected in their own
# conda env - kept separate from the main pipeline env to avoid dependency
# conflicts, same reasoning as sortmerna/bbmap earlier in the pipeline, and
# specifically NOT installed into base (installing gffread into base pulls in
# a full dependency re-solve against everything else there - trimmomatic,
# multiqc, r-base, openjdk - and can fail or silently change their versions):
#   conda create -n transdecoder -c bioconda -c conda-forge transdecoder gffread -y
#
# DIR_TRANSDECODER is set in config.sh (default below). GENOME_FASTA must be
# the same FASTA the HISAT2 index was built from.
#
# Input : $DIR_STRINGTIE/merged.gtf (via prepare_gtf, same helper 07 uses)
#         $GENOME_FASTA
# Output: $DIR_TRANSDECODER/transcripts.fa
#         $DIR_TRANSDECODER/transcripts.fa.transdecoder.pep   <- feed to 10_eggnog.sh
# =============================================================================
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$HERE/config.sh"
source "$HERE/lib.sh"

TRANSDECODER_ENV="${TRANSDECODER_ENV:-transdecoder}"
DIR_TRANSDECODER="${DIR_TRANSDECODER:-$OUT/09_transdecoder}"

need conda
need_file "$GENOME_FASTA"
gtf="$(prepare_gtf)"
mkdir -p "$DIR_TRANSDECODER"
cd "$DIR_TRANSDECODER"

out_pep="transcripts.fa.transdecoder.pep"
if [[ -s "$out_pep" ]]; then
  log "transdecoder: already done ($out_pep exists)"
  exit 0
fi

log "transdecoder: extracting transcript sequences from $gtf"
conda run -n "$TRANSDECODER_ENV" gffread -w transcripts.fa -g "$GENOME_FASTA" "$gtf"

log "transdecoder: finding long ORFs"
conda run -n "$TRANSDECODER_ENV" TransDecoder.LongOrfs -t transcripts.fa

log "transdecoder: predicting coding regions ($NCPU cpus)"
# --single_best_only: one ORF per transcript (the best-scoring one), matching
# the featureCounts gene-level counting downstream - we don't want multiple
# protein products competing for the same MSTRG.* gene id.
conda run -n "$TRANSDECODER_ENV" TransDecoder.Predict -t transcripts.fa --single_best_only

log "transdecoder: done -> $DIR_TRANSDECODER/$out_pep"
