#!/usr/bin/env bash
# =============================================================================
# run_all.sh - runs the whole pipeline in order. Start it inside tmux/screen:
#
#     tmux new -s cten
#     bash run_all.sh 2>&1 | tee -a rnaseq_run.log
#
# Safe to re-run after an interruption: finished samples are skipped
# (markers in $OUT/.done). Use FORCE=1 to redo everything, ONLY=<sample> to
# process a single sample (recommended for a first test of each step), or run
# the numbered scripts one by one.
#
# Not included on purpose (run by hand when needed):
#   01_qc.sh sortmerna | trimmed   intermediate FastQC rounds
#   06b_infer_strandedness.sh      run once after 06d has produced merged.gtf,
#                                  then set LIB_STRAND and re-run 06d/07 if it
#                                  turns out to be stranded (FORCE=1)
# =============================================================================
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

run() { local script="$1"; echo; echo "=== $* ($(date '+%F %T')) ==="; shift; bash "$HERE/$script" "$@"; }

run 00_make_samplesheet.sh
run 01_qc.sh raw
run 02_sortmerna.sh
run 02b_repair_pairs.sh
run 03_trim.sh
run 04_kraken.sh
run 01_qc.sh clean
run 05_hisat2.sh
run 06_bam_qc.sh
run 06c_stringtie_assemble.sh
run 06d_stringtie_merge.sh
run 07_featurecounts.sh
run 08_multiqc.sh

echo; echo "Pipeline finished ($(date '+%F %T'))"
