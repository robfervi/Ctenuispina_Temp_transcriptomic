#!/usr/bin/env bash
# =============================================================================
# 10_eggnog.sh - functional annotation of the de novo transcriptome with
# eggNOG-mapper (diamond search engine), run once on the TransDecoder protein
# set from 09_transdecoder.sh.
#
# eggNOG-mapper is expected in its own conda env, kept separate for the same
# reason as transdecoder/sortmerna/bbmap (dependency isolation):
#   conda create -n eggnog -c bioconda -c conda-forge eggnog-mapper -y
#
# The reference database only needs to be downloaded once (several GB). Note:
# download_eggnog_data.py in current eggnog-mapper builds still points at the
# retired host eggnogdb.embl.de - if the download fails with a DNS error,
# sed the installed script (and the eggnogmapper package files) to point at
# eggnog5.embl.de instead, then retry:
#   conda run -n eggnog download_eggnog_data.py --data_dir "$EGGNOG_DB_DIR" -y
#
# DIR_TRANSDECODER, DIR_EGGNOG and EGGNOG_DB_DIR are set in config.sh
# (defaults below).
#
# Input : $DIR_TRANSDECODER/transcripts.fa.transdecoder.pep  (from 09)
# Output: $DIR_EGGNOG/<EGGNOG_PREFIX>.emapper.annotations (default cten_eggnog)
#         -> join on transcript/gene id to counts_matrix.tsv / DE results
# =============================================================================
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$HERE/config.sh"
source "$HERE/lib.sh"

EGGNOG_ENV="${EGGNOG_ENV:-eggnog}"
EGGNOG_PREFIX="${EGGNOG_PREFIX:-cten_eggnog}"
EGGNOG_DB_DIR="${EGGNOG_DB_DIR:-$OUT/eggnog_db}"
DIR_TRANSDECODER="${DIR_TRANSDECODER:-$OUT/09_transdecoder}"
DIR_EGGNOG="${DIR_EGGNOG:-$OUT/10_eggnog}"
EGGNOG_TAX_SCOPE="${EGGNOG_TAX_SCOPE:-}"

pep="$DIR_TRANSDECODER/transcripts.fa.transdecoder.pep"
need conda
need_file "$pep"
[[ -d "$EGGNOG_DB_DIR" ]] || die "eggnog: DB dir not found ($EGGNOG_DB_DIR) - run download_eggnog_data.py first (see header)"
mkdir -p "$DIR_EGGNOG"

out="$DIR_EGGNOG/${EGGNOG_PREFIX}.emapper.annotations"
if [[ -s "$out" ]]; then
  log "eggnog: already done ($out exists)"
  exit 0
fi

args=(-i "$pep" --itype proteins -m diamond
      --data_dir "$EGGNOG_DB_DIR" --cpu "$NCPU"
      -o "$EGGNOG_PREFIX" --output_dir "$DIR_EGGNOG")
[[ -n "$EGGNOG_TAX_SCOPE" ]] && args+=(--tax_scope "$EGGNOG_TAX_SCOPE")

log "eggnog: annotating $pep ($NCPU cpus)"
conda run -n "$EGGNOG_ENV" emapper.py "${args[@]}"

log "eggnog: done -> $out"
