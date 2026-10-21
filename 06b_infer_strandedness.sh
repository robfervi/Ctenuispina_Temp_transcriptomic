#!/usr/bin/env bash
# =============================================================================
# 06b_infer_strandedness.sh - decide LIB_STRAND for config.sh.
# Takes one sample (ONLY=<sample>, default: the first), keeps ~20 % of its
# read pairs and counts them with featureCounts -s 0, 1 and 2. The orientation
# that assigns most reads is the library type:
#   -s 1 clearly best -> LIB_STRAND="forward"
#   -s 2 clearly best -> LIB_STRAND="reverse"  (dUTP, typical Novogene stranded kit)
#   -s 1 and -s 2 similar -> LIB_STRAND="unstranded"
# Needs the annotation (by default $DIR_STRINGTIE/merged.gtf, built by
# 06d_stringtie_merge.sh) and one finished BAM (step 05).
# =============================================================================
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$HERE/config.sh"
source "$HERE/lib.sh"

need samtools featureCounts
need_file "$SAMPLES"
gtf="$(prepare_gtf)"

sample="${ONLY:-$(awk -F'\t' 'NR==2{print $1}' "$SAMPLES")}"
bam="$DIR_BAM/${sample}.bam"
need_file "$bam"

tmp="$SCRATCH/strand_test"; safe_rm_dir "$tmp"; mkdir -p "$tmp"
log "Strandedness test on $sample (20 % of the pairs)"
# featureCounts rejects -T above 64 ("Value for argument -T is out of range: 1
# to 64"); samtools has no such cap, so only clamp the featureCounts calls.
fc_threads=$(( NCPU < 64 ? NCPU : 64 ))
samtools view -@ "$NCPU" -s 42.2 -b "$bam" > "$tmp/sub.bam"

# shellcheck disable=SC2046   # fc_paired_flags returns 1-2 words
for s in 0 1 2; do
  featureCounts $(fc_paired_flags) -T "$fc_threads" -s "$s" -t "$FC_FEATURE" -g "$FC_ATTR" \
    -a "$gtf" -o "$tmp/counts_s$s.txt" "$tmp/sub.bam" > "$tmp/fc_s$s.log" 2>&1
done

echo -e "\nfeatureCounts -s   assigned   total   % assigned"
for s in 0 1 2; do
  awk -F'\t' -v s="$s" 'NR>1{t+=$2; if($1=="Assigned")a=$2} END{printf "        %s   %10d %9d   %6.1f\n", s, a, t, (t?100*a/t:0)}' "$tmp/counts_s$s.txt.summary"
done

awk -F'\t' '
  FNR==1{f++} FNR>1{t[f]+=$2; if($1=="Assigned")a[f]=$2}
  END{
    p1=(t[2]?a[2]/t[2]:0); p2=(t[3]?a[3]/t[3]:0)
    if (p1>0 && p1>=3*p2)      r="forward  (-s 1)"
    else if (p2>0 && p2>=3*p1) r="reverse  (-s 2)"
    else                       r="unstranded (-s 0)"
    printf "\nSuggested LIB_STRAND: %s\n", r
  }' "$tmp/counts_s0.txt.summary" "$tmp/counts_s1.txt.summary" "$tmp/counts_s2.txt.summary"
echo "Set LIB_STRAND in config.sh, then re-run 05_hisat2.sh (FORCE=1) only if you want HISAT2 to use --rna-strandness; featureCounts alone uses it in step 07."
safe_rm_dir "$tmp"
