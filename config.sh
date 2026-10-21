#!/usr/bin/env bash
# =============================================================================
# config.sh - single place to edit paths and resources for the whole pipeline.
# Sourced by every step (do not run directly).
#
# Project: Coscinasterias tenuispina thermal-stress RNA-seq
#          (reference genome GCA_984588355.1, eaCosTenu1.1, ATLASea/Genoscope)
#
# Design: every per-sample step runs JOBS samples at once with THREADS threads
# each (THREADS = NCPU / JOBS). Running one sample at a time with ~100 threads
# leaves most cores idle, because SortMeRNA, Trimmomatic, Kraken2 and gzip do
# not scale that far. Tune the *_JOBS values below to your machine.
#
# Everything marked "EDIT" has to be adapted before the first run (see README).
# =============================================================================

set -a   # export every variable below so GNU parallel jobs can see them

# ---- Input / output ---------------------------------------------------------
# EDIT: root folder of the project (raw data, genome, databases, results).
PROJECT="${PROJECT:-/path/to/project}"

# EDIT: one entry per sequencing delivery/batch. Samples that appear in more
# than one batch/lane are concatenated by 00_make_samplesheet.sh.
RAW_DIRS=(
  "$PROJECT/raw/batch_01/01.RawData"
  "$PROJECT/raw/batch_02/01.RawData"
)

OUT="$PROJECT/rnaseq_out"          # all results go here
SCRATCH="${SCRATCH:-$OUT/tmp}"     # temp files; point to a fast local disk if you can

# ---- Reference files --------------------------------------------------------
# EDIT: genome FASTA (decompressed). For C. tenuispina: GCA_984588355.1.
GENOME_FASTA="$PROJECT/genome/GCA_984588355.1_eaCosTenu1.1_genomic.fna"

# GTF used by featureCounts. GCA_984588355.1 has no published gene annotation
# (its GBFF only has source/assembly_gap features), so by default this points
# to the merged.gtf that 06c/06d build from the HISAT2 alignments with
# StringTie. If your genome HAS an annotation, point ANNOTATION at it and skip
# 06c/06d (see README). A .gff/.gff3 is converted to GTF automatically (needs
# AGAT or gffread).
ANNOTATION="$OUT/06c_stringtie/merged.gtf"   # must match DIR_STRINGTIE below

# EDIT: databases (see README, "Reference data and databases").
SMR_DB="$PROJECT/db/rRNA_databases_v4/smr_v4.3_default_db.fasta"
# Custom Kraken2 DB with contaminant groups only (bacteria + archaea + viral +
# human). Do NOT use a database that contains your study organism or close
# relatives (e.g. nt/core_nt-based DBs with eukaryotes): its reads would be
# classified and removed.
KRAKEN_DB="$PROJECT/db/kraken_db"
ADAPTERS="$PROJECT/adapter.fa"     # adapter sequences from the sequencing provider

# ---- Library type -----------------------------------------------------------
# unstranded | reverse (dUTP stranded kits; featureCounts -s 2) | forward (-s 1)
# Leave "unstranded" until you have run 06b_infer_strandedness.sh: counting with
# the wrong orientation loses almost all reads, counting unstranded loses very little.
LIB_STRAND="unstranded"

# ---- Resources --------------------------------------------------------------
NCPU=70           # EDIT: total cores you allow the pipeline to use
QC_JOBS="${QC_JOBS:-$NCPU}"        # FastQC instances in parallel (1 thread each)

SMR_JOBS=4                         # SortMeRNA: samples at once
TRIM_JOBS=8                        # trimming: samples at once
KRAKEN_JOBS=4                      # Kraken2: samples at once (they share the DB through the page cache)
MAP_JOBS=4                         # HISAT2: samples at once
BAMQC_JOBS=8                       # samtools stats/flagstat: samples at once
STRINGTIE_JOBS=8                   # StringTie assembly: samples at once
SORT_THREADS=4                     # extra samtools sort threads per HISAT2 job
SORT_MEM=2G                        # samtools sort memory PER sort thread

# ---- Tools living in their own conda environments ---------------------------
# EDIT: base of your conda installation (`conda info --base`).
CONDA_BASE="${CONDA_BASE:-$HOME/miniconda3}"

# The bioconda sortmerna build can crash with "Illegal instruction" on some
# CPUs (https://github.com/sortmerna/sortmerna/issues/438). 4.3.6 in its own
# env works (envs/sortmerna.yml). Check the path with:
#   conda run -n sortmerna which sortmerna
SORTMERNA_CMD="${SORTMERNA_CMD:-$CONDA_BASE/envs/sortmerna/bin/sortmerna}"

# BBMap repair.sh, re-pairs R1/R2 after SortMeRNA (envs/bbmap.yml)
BBMAP_REPAIR_CMD="${BBMAP_REPAIR_CMD:-$CONDA_BASE/envs/bbmap/bin/repair.sh}"

# conda env names used through `conda run` by 09 and 10
TRANSDECODER_ENV="${TRANSDECODER_ENV:-transdecoder}"
EGGNOG_ENV="${EGGNOG_ENV:-eggnog}"

# ---- Tool options -----------------------------------------------------------
TRIMMER="fastp"                    # fastp (default) | trimmomatic
TRIMMOMATIC_CMD="trimmomatic"      # or e.g. "java -jar /path/trimmomatic-0.39.jar"
# The conda Trimmomatic wrapper uses -Xmx1g unless you pass your own -Xm* flag.
# With TRIM_JOBS JVMs at once on large files, 1g is not enough ("OutOfMemoryError:
# Java heap space"). TRIM_JOBS x TRIM_XMX must stay well under free RAM
# (`free -h`); 8g x 8 jobs = 64g.
TRIM_XMX="8g"
TRIM_STEPS="ILLUMINACLIP:${ADAPTERS}:2:30:10 SLIDINGWINDOW:5:20 MINLEN:25"   # Trimmomatic only

KEEP_RRNA=0                        # 1 = keep the rRNA-aligned reads written by SortMeRNA
KRAKEN_SAVE_CLASSIFIED=0           # 1 = also keep classified (contaminant) reads for inspection
HISAT2_USE_ANNOTATION=0            # 1 = build the index with known splice sites/exons from ANNOTATION
                                   #     (only with a real annotation, never with merged.gtf)

# featureCounts
FC_FEATURE="exon"
FC_ATTR="gene_id"
FC_EXTRA=""                        # e.g. "-B -C" (both mates mapped, drop chimeric pairs)

# BBMap repair.sh
REPAIR_JOBS=8                      # samples repaired at once
REPAIR_XMX="16g"                   # repair.sh is Java too: same -Xmx default trap as Trimmomatic

# eggNOG-mapper
EGGNOG_PREFIX="cten_eggnog"        # EDIT: output file prefix
EGGNOG_TAX_SCOPE=""                # optional, e.g. 33208 (Metazoa); empty = automatic

# ---- Derived values (normally no need to edit) ------------------------------
SAMPLES="$OUT/samples.tsv"         # written by 00_make_samplesheet.sh
LOGDIR="$OUT/logs"
DIR_MERGED="$OUT/00_merged"
DIR_QC="$OUT/01_qc"
DIR_SMR="$OUT/02_sortmerna"
DIR_REPAIRED="$OUT/02b_repaired"   # re-paired reads, read by 03_trim.sh
DIR_TRIM="$OUT/03_trimmed"
DIR_CLEAN="$OUT/04_kraken"         # final cleaned reads: <sample>_1.fq.gz / _2.fq.gz
DIR_BAM="$OUT/05_hisat2"
DIR_BAMQC="$OUT/06_bam_qc"
DIR_STRINGTIE="$OUT/06c_stringtie"
DIR_COUNTS="$OUT/07_featurecounts"
DIR_MULTIQC="$OUT/08_multiqc"
DIR_TRANSDECODER="$OUT/09_transdecoder"
DIR_EGGNOG="$OUT/10_eggnog"
EGGNOG_DB_DIR="$PROJECT/db/eggnog_db"
SMR_IDX="$OUT/02_sortmerna_index"
HISAT2_INDEX="$OUT/hisat2_index/eaCosTenu1"   # EDIT the basename for another genome

case "$LIB_STRAND" in
  unstranded) FC_STRAND=0; HISAT2_STRAND="" ;;
  forward)    FC_STRAND=1; HISAT2_STRAND="FR" ;;
  reverse)    FC_STRAND=2; HISAT2_STRAND="RF" ;;
  *) echo "config.sh: LIB_STRAND must be unstranded|forward|reverse" >&2; return 1 2>/dev/null || exit 1 ;;
esac

# ONLY=<sample> runs a step on a single sample (use it to test each step),
# FORCE=1 ignores the ".done" markers and redoes finished samples.
ONLY="${ONLY:-}"
FORCE="${FORCE:-0}"
set +a
