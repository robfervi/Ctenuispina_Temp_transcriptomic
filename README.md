# Ctenuispina_Temp_transcriptomic
Analisis performed in "Thermal plasticity suggests potential physiological thresholds in Coscinasterias tenuispina"

# Genome-based RNA-seq analysis of *Coscinasterias tenuispina* under thermal stress

Code used to process and analyse the RNA-seq data of a thermal-stress experiment on the sea star *Coscinasterias tenuispina*. Individuals were kept at 16, 21 and 26 °C (8 individuals per temperature, 24 paired-end Illumina libraries). A bash pipeline goes from raw reads to a gene-by-sample count matrix and a functional annotation of the genes with eggNOG-mapper. Two R Markdown notebooks then run the differential expression analysis (DESeq2) and the GO enrichment (topGO) and produce the transcriptomic figures of the manuscript.

The reference genome (GCA_984588355.1, eaCosTenu1.1, ATLASea/Genoscope) has no published gene annotation, so the gene set is built from the RNA-seq alignments themselves with StringTie. The pipeline also works with an annotated genome; see [Using the pipeline in another project](#using-the-pipeline-in-another-project).

The manuscript "Thermal plasticity suggests potential physiological thresholds in Coscinasterias tenuispina"
is under review. The citation and the accession numbers of the raw data will be added here once they are available.

## Pipeline overview

| Step | Script | Tool | Main output |
|---|---|---|---|
| 00 | `00_make_samplesheet.sh` | bash | `samples.tsv` (merges lanes/batches) |
| 01 | `01_qc.sh raw` / `clean` | FastQC, MultiQC | QC before and after cleaning |
| 02 | `02_sortmerna.sh` | SortMeRNA 4.3.6 | reads without rRNA |
| 02b | `02b_repair_pairs.sh` | BBMap `repair.sh` | R1/R2 re-synchronised |
| 03 | `03_trim.sh` | fastp (or Trimmomatic) | adapter and quality trimmed reads |
| 04 | `04_kraken.sh` | Kraken2 | reads without bacteria, archaea, viruses, human |
| 05 | `05_hisat2.sh` | HISAT2, samtools | sorted and indexed BAMs |
| 06 | `06_bam_qc.sh` | samtools | flagstat, idxstats, stats, coverage |
| 06b | `06b_infer_strandedness.sh` | featureCounts | suggested library strandedness (run by hand) |
| 06c | `06c_stringtie_assemble.sh` | StringTie | one transcript assembly per sample |
| 06d | `06d_stringtie_merge.sh` | StringTie `--merge` | `merged.gtf`, the gene set |
| 07 | `07_featurecounts.sh` | featureCounts | `counts_matrix.tsv` |
| 08 | `08_multiqc.sh` | MultiQC | report for the whole run |
| 09 | `09_transdecoder.sh` | gffread, TransDecoder | predicted proteins (run by hand) |
| 10 | `10_eggnog.sh` | eggNOG-mapper | GO/KEGG/Pfam annotation (run by hand) |
| 11 | `11_DESeq2_fig3.Rmd` | DESeq2 | DE results for 21 vs 16, 26 vs 16 and 26 vs 21 °C, gene lists, Figure 3 |
| 12 | `12_topGO.Rmd` | topGO, REVIGO | GO enrichment and the 6-panel bubble plot |

`run_all.sh` runs steps 00 to 08. Steps 06b, 09 and 10 are run separately, and steps 11 and 12 are run in R (explained below).

Every per-sample step runs several samples at the same time (`*_JOBS` in `config.sh`) and leaves a marker in `rnaseq_out/.done/` when a sample finishes. If the run is interrupted, launching it again skips everything that was already done.

## Repository layout

```
config.sh                 all paths, resources and options (the only file you normally edit)
lib.sh                    shared helpers (logging, resume markers, parallel runner)
run_all.sh                runs steps 00-08 in order
00_ ... 10_*.sh           one script per step
11_DESeq2_fig3.Rmd        differential expression and Figure 3
12_topGO.Rmd              GO enrichment and bubble plot
metadata/                 sample table, adapters, database versions, GO screening list and REVIGO tables
envs/*.yml                conda environments (versions used in the analysis)
```

## Requirements

### Hardware

The pipeline was run on a Linux server with 70 cores allowed (`NCPU`) and 251 GB of RAM. The heaviest steps for memory are Trimmomatic and BBMap (Java heaps set by `TRIM_XMX` and `REPAIR_XMX`, multiplied by the number of parallel jobs), samtools sort (`SORT_THREADS x SORT_MEM` per HISAT2 job) and Kraken2, which needs enough RAM to hold its database in the page cache. On a smaller machine lower `NCPU` and the `*_JOBS` values.

Count on several hundred GB of free disk for a run of this size: every cleaning step writes a new copy of the reads. Once step 04 has finished and you are happy with the QC, the folders `02_sortmerna`, `02b_repaired` and `03_trimmed` can be deleted.

### Software

Everything is installed with conda (or mamba) from bioconda and conda-forge. Five environments are used, because some tools conflict with each other:

```bash
conda env create -f envs/rnaseq.yml        # main tools, activate it before running
conda env create -f envs/sortmerna.yml
conda env create -f envs/bbmap.yml
conda env create -f envs/transdecoder.yml
conda env create -f envs/eggnog.yml
conda activate rnaseq
```

SortMeRNA and BBMap are called through their full path (`SORTMERNA_CMD`, `BBMAP_REPAIR_CMD` in `config.sh`), built from `CONDA_BASE`. TransDecoder and eggNOG-mapper are called with `conda run -n <env>`. If your conda lives somewhere other than `~/miniconda3`, set `CONDA_BASE` (check it with `conda info --base`).

The files in `envs/` pin the versions used in the analysis (BBMap is not pinned). The reference databases and their versions are listed in `metadata/databases.txt`.

R packages for steps 11 and 12 (R 4.4.3, DESeq2 1.46.0, ashr 2.2.63, topGO 2.58.0, GO.db 3.20.0): DESeq2, apeglm, ashr, glmpca, dplyr, tidyr, ggplot2, ggrepel, patchwork, scales, pheatmap, RColorBrewer, ComplexHeatmap, circlize, topGO and GO.db.

## Reference data and databases

These are downloaded or built once and are not part of the repository. The default locations are under `$PROJECT/db/` and `$PROJECT/genome/`; change them in `config.sh` if you keep them elsewhere.

Genome. Download the assembly FASTA from NCBI (for example with `datasets download genome accession GCA_984588355.1`) and decompress it. `GENOME_FASTA` must point to the uncompressed `.fna`.

SortMeRNA rRNA database. Download `database.tar.gz` from the [SortMeRNA releases](https://github.com/sortmerna/sortmerna/releases) and point `SMR_DB` to `smr_v4.3_default_db.fasta`. The index is built automatically the first time step 02 runs.

Kraken2 database. A custom database with only the contaminant groups is used:

```bash
for lib in bacteria archaea viral human; do
  kraken2-build --download-library "$lib" --db db/kraken_db --threads 32
done
kraken2-build --download-taxonomy --db db/kraken_db
kraken2-build --build --db db/kraken_db --threads 32
```

Building it takes a long time and a lot of memory, mostly because of the bacterial library. Do not use a database that includes your study organism or close relatives (for example the standard database or those built from nt/core_nt, which contain echinoderms): those reads would be classified as "contaminants" and removed.

Adapters. `ADAPTERS` points to a FASTA with the adapter sequences of the library kit, as given by the sequencing provider.

eggNOG database (only for step 10):

```bash
conda run -n eggnog download_eggnog_data.py --data_dir db/eggnog_db -y
```

Some eggnog-mapper builds still point to the retired host `eggnogdb.embl.de`. If the download fails with a DNS error, replace that host with `eggnog5.embl.de` in the installed `download_eggnog_data.py` (and in the `eggnogmapper` package files that contain it), then retry.

## Input data

Raw reads are expected as gzipped paired FASTQ files ending in `_1.fq.gz`/`_2.fq.gz` (or `_1.fastq.gz`/`_2.fastq.gz`). Both delivery layouts used by Novogene are accepted, also mixed:

```
RawData/<sample>_1.fq.gz                      flat
RawData/<sample>/<sample>_..._1.fq.gz         one subfolder per sample
```

List every delivery folder in `RAW_DIRS`. The sample name is taken from the file name (or subfolder name). In this project the names follow the pattern `Cten<temperature>_<individual>`, for example `Cten16_1`, `Cten21_3` or `Cten26_12`; these names are carried through to the columns of the count matrix, and the DESeq2 notebook reads the temperature from them.

A sample that appears in more than one folder (several lanes or a re-sequencing) is concatenated into `00_merged/`. If the two mates of one pair were delivered in different batches, step 00 still finds them and treats them as one pair. Check the table that step 00 prints before going on: merging assumes that the same sample name means the same library.

## Running the pipeline

1. Edit `config.sh`. Every line marked `EDIT` has to be checked: `PROJECT`, `RAW_DIRS`, `GENOME_FASTA`, the database paths, `ADAPTERS`, `NCPU` and `CONDA_BASE`. Then adapt the `*_JOBS` and memory settings to your machine.

2. Test each step on one sample first. `ONLY` limits a step to a single sample:

   ```bash
   bash 00_make_samplesheet.sh
   ONLY=Cten16_8 bash 02_sortmerna.sh
   ```

3. Run everything inside `tmux` or `screen`, so the run survives a closed SSH session:

   ```bash
   tmux new -s rnaseq
   conda activate rnaseq
   bash run_all.sh 2>&1 | tee -a rnaseq_run.log
   ```

   `FORCE=1` ignores the done markers and redoes the samples. Any numbered script can also be run on its own.

4. Check the strandedness of the library. After the first complete run, `merged.gtf` exists and step 06b can count a subsample of one BAM in the three orientations:

   ```bash
   bash 06b_infer_strandedness.sh
   ```

   If it suggests `forward` or `reverse`, set `LIB_STRAND` in `config.sh` and redo the steps that use it:

   ```bash
   FORCE=1 bash 06c_stringtie_assemble.sh
   FORCE=1 bash 06d_stringtie_merge.sh
   bash 07_featurecounts.sh
   ```

   Re-mapping (step 05) is only needed if you want HISAT2 itself to use `--rna-strandness`.

5. Annotate the gene set once `merged.gtf` is final:

   ```bash
   bash 09_transdecoder.sh
   bash 10_eggnog.sh
   ```

## Differential expression and GO enrichment

Put the following files in one folder and use it as the R working directory:

- `counts_matrix.tsv` (step 07)
- `cten_eggnog.emapper.annotations` (step 10)
- `GO_exclusion_screening.csv` (in `metadata/`)
- the three REVIGO tables (`Revigo_BP_Table.tsv`, `Revigo_MF_Table.tsv`, `Revigo_CC_Table.tsv`, in `metadata/`)

Knit `11_DESeq2_fig3.Rmd` first and `12_topGO.Rmd` afterwards. The first notebook fits one DESeq2 model with temperature as factor, runs the three pairwise contrasts and writes, for each contrast, the full results, the lists of up- and down-regulated genes and the gene universe used as GO background. The second builds the gene-to-GO table from the eggNOG annotation (GO terms pooled across the isoforms of each gene), runs topGO and draws the bubble plot. It also writes one REVIGO input file per ontology (section 6a). These are submitted to REVIGO by hand with the settings described in the notebook, and the exported tables are read back in section 6b.

Analysis choices:

- DE genes are defined as padj < 0.05 and |log2FC| > 1.
- The GO background of each contrast is the set of genes actually tested in it (non-NA adjusted p-value), so genes removed by independent filtering do not bias the test.
- GO enrichment uses the elim algorithm with Fisher's test, and terms are reported at raw elim p < 0.05. The counts obtained with the other topGO algorithms and with a BH-corrected classic test are written to `GO_algorithm_comparison.csv` for reference.
- GO terms that cannot apply to sea stars are removed before choosing the terms shown in the bubble plot. A term is excluded when a formal GO taxon constraint excludes Asteroidea, or when it refers to a structure, cell type, molecule or process absent from echinoderms, or to a human disease or drug. Terms named after vertebrate homologues with possibly conserved functions are kept. Each decision and its reason are in `metadata/GO_exclusion_screening.csv` (770 terms excluded, 12 kept), the removed terms are written to `GO_excluded_terms.csv`, and all terms remain in the full result tables.
- Sample Cten26_7 had a lower alignment rate than the rest (about 67 % against 88 to 96 %). The DESeq2 notebook has a commented line to drop it if it separates from its replicates in the PCA.

## Outputs

All pipeline results are written to `$PROJECT/rnaseq_out/`, one numbered folder per step. The files you will normally use are:

| File | Content |
|---|---|
| `07_featurecounts/counts_matrix.tsv` | raw counts, genes x samples, input for DESeq2 |
| `07_featurecounts/counts.txt.summary` | assigned and unassigned reads per sample |
| `06c_stringtie/merged.gtf` | gene and transcript models (`MSTRG.*` IDs) |
| `08_multiqc/multiqc_report.html` | QC of every step in one report |
| `02b_repaired/logs/` | number of reads lost when re-pairing (for the methods) |
| `09_transdecoder/transcripts.fa.transdecoder.pep` | predicted proteins |
| `10_eggnog/cten_eggnog.emapper.annotations` | functional annotation |

The R notebooks write their tables and figures to the working directory, mainly `deseq2_results_<contrast>.csv`, `GO_enrichment_results_all_<contrast>_<direction>.csv`, `Fig3_PCA_DEG.pdf` and `GO_BubblePlots_6panel_elim_REVIGO.pdf`.

Genes in the count matrix are StringTie IDs (`MSTRG.123`). The eggNOG table is indexed by protein (`MSTRG.123.2.p1`, gene 123, transcript 2, ORF 1). `12_topGO.Rmd` handles this for the GO terms. To join the rest of the annotation to the counts or the DESeq2 results, remove the transcript and ORF suffix:

```bash
grep -v '^##' 10_eggnog/cten_eggnog.emapper.annotations \
  | awk -F'\t' 'BEGIN{OFS="\t"} NR==1{$1="gene_id\t"$1; print; next}
                {g=$1; sub(/\.[0-9]+\.p[0-9]+$/,"",g); $1=g"\t"$1; print}' \
  > eggnog_by_gene.tsv
```

A gene with several transcripts can then have several annotation rows; keep the one you prefer (for example the lowest e-value) before merging with the DESeq2 results.

StringTie IDs are only stable for a given `merged.gtf`. If you rebuild it (for example after changing `LIB_STRAND`), redo steps 07, 09 and 10 and the R notebooks, so that counts and annotation refer to the same gene set.

## Using the pipeline in another project

All the project-specific values are in `config.sh`; the scripts themselves do not need changes for a new species. What has to be adapted:

`PROJECT` and `RAW_DIRS`. Point them to your own data. If your files do not end in `_1.fq.gz`/`_2.fq.gz` or `_1.fastq.gz`/`_2.fastq.gz`, rename them or adapt the patterns in `00_make_samplesheet.sh`. Sample names come from the file names, so name the files the way you want the columns of the count matrix to look.

`GENOME_FASTA` and `HISAT2_INDEX`. Use the genome of your species and give the index a matching basename (here `eaCosTenu1`). Genomes larger than 4 Gb produce `.ht2l` index files; this is handled automatically.

`ANNOTATION`. If your genome has a gene annotation (GTF or GFF3), point `ANNOTATION` to it and skip 06c and 06d: remove them from `run_all.sh`. A GFF3 is converted to GTF automatically (needs AGAT or gffread in the main environment). With a real annotation you can also set `HISAT2_USE_ANNOTATION=1`, so HISAT2 uses the known splice sites, and check `FC_FEATURE`/`FC_ATTR` against the feature and attribute names of that file. Never set `HISAT2_USE_ANNOTATION=1` with the StringTie `merged.gtf`, which is itself built from the alignments. With an annotated genome, steps 09 and 10 are optional (only if the annotation lacks functional terms); `09_transdecoder.sh` extracts transcripts from whatever file `ANNOTATION` points to.

`KRAKEN_DB`. The contaminant database must not contain your study organism. For a human or mammalian study, for example, remove `human` from the libraries and think about which groups make sense as contaminants.

`ADAPTERS`. Use the adapters of your library kit.

`LIB_STRAND`. Leave it as `unstranded` for the first run and decide with step 06b.

`EGGNOG_PREFIX` and `EGGNOG_TAX_SCOPE`. Change the prefix of the output files (here `cten_eggnog`). Restricting the taxonomic scope (for example `33208` for Metazoa) can avoid annotations transferred from distant groups.

`NCPU`, the `*_JOBS` values and the memory settings. Adapt them to your machine (see [Hardware](#hardware)).

Trimming. The default is fastp with a 5 bp sliding window at Q20 and a minimum length of 25 bp. Set `TRIMMER="trimmomatic"` to use Trimmomatic with the equivalent `TRIM_STEPS`; the parameters of either tool can be edited in `03_trim.sh` and `config.sh`.

R notebooks. `11_DESeq2_fig3.Rmd` expects sample names of the form `<prefix><group>_<replicate>` and three groups; adapt the metadata block in section 1 and the contrasts in section 5 to your design.

## Known issues and design notes

SortMeRNA from bioconda can crash with "Illegal instruction" on some CPUs ([sortmerna#438](https://github.com/sortmerna/sortmerna/issues/438)). Version 4.3.6 in its own environment works. The same version has also failed intermittently with "Missing required flag: reads" when run without a terminal; the script retries up to five times before giving up.

SortMeRNA can leave R1 and R2 out of sync in its output. fastp and Trimmomatic require exact pairing, so step 02b re-pairs the reads by ID with BBMap. Reads whose mate was lost are kept in `<sample>_singletons.fq.gz` and counted in the log.

The conda wrappers of Trimmomatic and BBMap start Java with a 1 GB heap unless told otherwise, which is not enough for large files and fails with `OutOfMemoryError`. The heap is set explicitly with `TRIM_XMX` and `REPAIR_XMX`.

featureCounts refuses more than 64 threads; the scripts cap it. Since subread 2.0.2, `-p` alone counts reads instead of fragments, so `--countReadPairs` is added when the installed version needs it.

MultiQC shows the HISAT2 alignment summaries under the Bowtie 2 section (the log format is the same). This is expected.

Kraken2 runs with `--memory-mapping`, so parallel samples share one copy of the database through the page cache. If the database sits on a slow network disk, copying it to a local disk or `/dev/shm` speeds the step up considerably.

## Citation

If you use this pipeline, please cite the associated article (reference to be added on publication) and the tools listed in the overview table.

## Author

Robert Fernández-Vilert, Departament de Biologia Evolutiva, Ecologia i Ciències Ambientals, Universitat de Barcelona (IRBio).

## License

Released under the MIT License, see [LICENSE](LICENSE). The reference genome, databases and third-party tools used by the pipeline keep their own licenses.
