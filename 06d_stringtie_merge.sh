#!/usr/bin/env bash
# =============================================================================
# 06d_stringtie_merge.sh - combine all per-sample assemblies into one gene set.
#
# `stringtie --merge` collapses the per-sample GTFs from 06c into a single
# non-redundant set of transcripts (same transcript assembled in several
# samples becomes one entry). This merged.gtf is what 07_featurecounts.sh
# counts against (it is ANNOTATION's default value in config.sh) and what
# 06b_infer_strandedness.sh needs to exist before it can run.
# Output: $DIR_STRINGTIE/merged.gtf
# =============================================================================
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$HERE/config.sh"
source "$HERE/lib.sh"

need stringtie
need_file "$SAMPLES"

gtfs=()
while IFS=$'\t' read -r s _ _; do
  f="$DIR_STRINGTIE/${s}.gtf"
  [[ -f "$f" ]] || die "missing $f (has 06c_stringtie_assemble.sh finished for all samples?)"
  gtfs+=("$f")
done < <(tail -n +2 "$SAMPLES")

log "stringtie --merge: ${#gtfs[@]} sample GTFs"
list="$DIR_STRINGTIE/gtf_list.txt"
printf '%s\n' "${gtfs[@]}" > "$list"
stringtie --merge -p "$NCPU" -o "$DIR_STRINGTIE/merged.gtf.tmp" "$list" > "$DIR_STRINGTIE/merge.log" 2>&1
mv "$DIR_STRINGTIE/merged.gtf.tmp" "$DIR_STRINGTIE/merged.gtf"

n=$(grep -c $'\ttranscript\t' "$DIR_STRINGTIE/merged.gtf" || true)
log "merged.gtf written: $n transcripts -> $DIR_STRINGTIE/merged.gtf"
