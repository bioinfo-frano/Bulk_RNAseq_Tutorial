# Part II – Preprocessing & Secondary analysis

## Table of Contents

- [Introduction](#introduction)  
- [Pipeline overview](#pipeline-overview)  
- [Bash: Preprocessing](#bash-preprocessing)  
    - [1. QC report of raw datasets](#bash-preprocessing)  
    - [2. Trimming / filtering of reads & QC](#2-trimmingfiltering--qc-cutadapt--fastqc--multiqc)
- [Bash: Secondary analysis](#bash-secondary-analysis) 
    - [1. Alignment / marking duplicates & QC](#1-alignment-mark-duplicates-and-qc-hisat2--markduplicates--multiqc)  
      - [Interpreting alignment and duplicate reports](#interpreting-alignment-and-duplicate-reports)
        - [1. samtools flagstat: alignment statistics](#1-samtools-flagstat-alignment-statistics)
        - [2. picard MarkDuplicates: duplication and library complexity](#2-picard-markduplicates-duplication-and-library-complexity)
    - [2. Determination of strandedness](#2-determination-of-strandedness)  
    - [3. featureCounts: Gene-level paired-end read quantification](#3-featurecounts-gene-level-paired-end-read-quantification)  
- [Visualization (IGV)](#visualization-igv)  


## Introduction

In this second part of bulk RNA-seq analysis, the two datasets downloaded in [Part I](README_Part1-3_setup_bulkrnaseq.md#part-i--setup--data-preparation) will be analysed with a series of bioinformatic tools within the conda `RNA1` environment. These tools are used in a predetermined order to evaluate and improve the quality of paired-reads of each dataset before the alignment-based quantification of gene expression takes place.  

In more details, the **preprocessing** consists of quality control (QC) of raw reads and, depending on the results, the reads are trimmed and filtered by length and quality, according to their Phred score, to retain only high quality reads with minimal adapter contamination. After these QC steps, the **secondary analysis** starts with the mapping or alignment of the quality-improved datasets to the reference genome, followed by flagging of PCR duplicates and quantification of aligned pair-end reads.

The way to arrange all these processes in a predetermined order, ensuring that each step in these processes is consistent across data and platforms is by drafting a ***bioinformatic pipeline***. Such pipelines utilize a programming or workflow language and bioinformatic tools, allowing these processes to be portable, (if possible) parallelizable, consistent, and interoperable. These pipelines can be implemented using a variety of workflow systems, for example:

- **Bash**: simple, transparent, ideal for small workflows. More details:  
    - [How to write a bash script](https://www.youtube.com/watch?v=F-gskSl4pwQ)
    
- **Nextflow** & **Snakemake**: reproducible, scalable, cloud‑ready, container‑friendly. More details:  
    - [An introduction to Nextflow](https://www.youtube.com/watch?v=Gq1KiMJyNB4&t=1705s)  
    - [An introduction to Snakemake](https://www.youtube.com/watch?v=tUTcfoMQl98&t=136s)
- **CWL** (Common Workflow Language) — standardized, portable workflows across platforms. More details:  
    - <https://www.commonwl.org>

- **WDL** (Workflow Description Language) + **Cromwell** — used by Broad Institute; strong support for large genomics pipelines. More details:   
    - [Welcome to Cromwel - GitHub](https://github.com/broadinstitute/cromwell)  
    - [Intro to learning miniwdl for WDL](https://www.youtube.com/watch?v=w0IUd-x_9NU)

- **Galaxy**: GUI‑based workflow system for non‑programmers who would like to learn bioinformatics. More details:  
    - [What is Galaxy?](https://www.youtube.com/watch?v=k6fTVIR4GME)  
    - **GUI**: Graphical User Interface  

In this tutorial, we will implement a pipeline using **Bash** and **Nextflow**. 

**Bash** is ideal for learning the underlying commands, bioinformatics tools, and the logic of each step because it is direct and transparent: you write exactly what each tool should do, following its documentation, and the paths and arguments are visible in the script itself. Its weakness is not correctness but maintenance and scale. In practice, each script tends to highly differ among users and the way of restarting failed steps. Good maintenance means keeping the script correct, readable, and adaptable as the project changes, so that you, or someone else, can pick it up later and run it. This might create some friction in collaborations. Because Bash simply executes from top to bottom, has no standard way to resume a partially completed run, and imposes no structure, every script ends up organized differently, which makes scripts harder to adapt, debug, and hand over as the project grows.

**Nextflow** adds reproducibility, scalability, and the ability to resume failed jobs, which are valuable skills for real-world research. It introduces a structured, dataflow-oriented way of writing. This structured way of drafting a Nextflow pipeline is valuable; however, it comes with a learning cost. You must learn how to define **processes**, connect them through **channels**, and think in terms of data flowing through the workflow rather than commands executing one after another. This is why Nextflow feels less immediately intuitive than Bash. In exchange, however, the workflow gains properties that are difficult to achieve reliably in a plain bash script: automatic dependency resolution (the engine determines execution order and parallelism), resume-on-failure (a crashed run restarts from the failed step, not from the beginning), portability across environments (the same pipeline can run on a laptop, an HPC cluster, or the cloud with configuration changes rather than rewrites), and provenance (a record of what ran, with which inputs and parameters). Nextflow also integrates with containers, so software environments travel with the pipeline rather than depending on what happens to be installed on a particular machine.

Both pipelines will cover **preprocessing** and **secondary analysis** of the datasets.  

<br>  

> [!IMPORTANT]  
> **By the end of Part II, you will have:**
> - Cleaned, trimmed FASTQ files ready for alignment
> - Aligned reads in BAM format, sorted, duplicate-marked, and indexed
> - Duplicate-marked BAM files for accurate quantification
> - A raw count matrix (`raw_counts.txt`) ready for differential expression analysis
> - Experience running the same pipeline with **Bash** and **Nextflow**

<br>  

---

## Pipeline overview

The following table summarizes the steps, tools, inputs, and outputs, and description of the bulk RNA-seq pipeline implemented in this tutorial:


| **Step** | **Tool** | **Input** | **Output** | **Description** |
| :--- | :--- | :--- | :--- | :--- |
| 1. QC (Raw) | `FastQC` + `MultiQC` | Raw FASTQ files | QC reports (HTML + ZIP) | Assess raw read quality, GC content, adapter contamination, and overrepresented sequences |
| 2. Trimming | `Cutadapt` | Raw FASTQ files | Trimmed FASTQ (`.fastq.gz`) | Remove adapter sequences, trim low-quality bases, and filter reads by length |
| 3. QC (Trimmed) | `FastQC` + `MultiQC` | Trimmed FASTQ files | QC reports (HTML + ZIP) | Re-evaluate read quality after trimming to confirm improvement |
| 4. Alignment | `HISAT2` +<br>`samtools sort` | Trimmed FASTQ files | Sorted BAM (`.sorted.bam`) | Align trimmed reads to the reference genome (GRCh38) and sort the resulting BAM files by genomic coordinates (chr and position) |
| 5. Duplicate Marking | `Picard MarkDuplicates` | Sorted BAM | Dedup BAM (`.dedup.bam`) + metrics | Flag PCR duplicates in aligned BAM files (without removing them, as required for RNA-seq) |
| 5.5. BAM Indexing | `samtools index` | Dedup BAM (`.dedup.bam`) | BAM index file (`.dedup.bam.bai`) | Create an index for the deduplicated BAM file to enable fast random access for downstream tools and visualization |
| 6. Strandedness | `RSeQC (infer_experiment.py)` | Dedup BAM + BED12 | Strandedness report (`.txt`) | Determine library strandedness to set the correct `-s` parameter for accurate **gene-level** quantification |
| 7. Quantification | `featureCounts` | Dedup BAM + GTF | Raw count matrix (`raw_counts.txt`) | Count paired-end reads mapping to genes to generate a **gene-level** raw count matrix for DE analysis|
| 8. Post-Alignment QC | `RSeQC` + `MultiQC` | Dedup BAM + BED12 | QC reports + MultiQC summary | Assess alignment quality, read distribution, and splice junction annotation |
| 9. Visualization | `IGV` | Dedup BAM + BAI | Interactive genome browser view | Visualize aligned reads, splice junctions, and coverage across genomic regions |

---

# Bash: Preprocessing  

## 1. QC report of raw datasets: FastQC & MultiQC  

This is the first step of the pipeline. In short, follow these steps described here below.

**Steps**:   

1. Navigate to `/path/to/Bulk_rnaseq/scripts`  
2. Create `RNA1_PRJNA437330_preprocessing_1_3.sh`  
3. Grant execute permissions  

```bash
# Run these commands one by one
cd /path/to/Bulk_rnaseq/scripts
touch RNA1_PRJNA437330_preprocessing_1_3.sh
chmod u+x RNA1_PRJNA437330_preprocessing_1_3.sh
```

4. Open the `.sh`. Use a text/script editor, e.g. nano, vim, etc. and copy/paste/save the **bash script** below:

**Bash script: raw datasets QC**  

```bash
#!/bin/bash

set -euo pipefail

#~ # Datasets: SRR6815993 (Mock) SRR6816017 (Infected)
#~ # <https://www.ncbi.nlm.nih.gov/Traces/study?acc=SRP134128&o=acc_s%3Aa>


#~ # ###################
#~ # PATHS
#~ # ###################

TRANSCRIPTOMICS="$1"		## set the path, e.g. /path/to/Bulk_rnaseq/
DATA_DIR="$TRANSCRIPTOMICS/data"
PROJECT_NAME="PRJNA437330"   # Literally, the project's name: PRJNA437330
PROJECT_DIR="$DATA_DIR/$PROJECT_NAME"   # e.g. /path/to/Bulk_rnaseq/data/PRJNA437330

THREADS=8
QC="$PROJECT_DIR/qc"                    # /path/to/Bulk_rnaseq/data/PRJNA437330/qc
QC_RAW="$QC/raw"
QC_TRIM="$QC/trimmed"

mkdir -p "$QC_RAW" 


#~ # ######################################
#~ # QC on RAW FASTQ files 
#~ # ######################################

echo
echo "============ PROJECT: $PROJECT_NAME ============"
echo

SAMPLES=(SRR6815993 SRR6816017)

for SAMPLE in "${SAMPLES[@]}"; do
  
  FASTQ_DIR="$PROJECT_DIR/$SAMPLE/raw_fastq"
  
  echo "============ DATASET: $SAMPLE ============"
  
  echo
  echo "#####################"
  echo "## Running FastQC  ##"
  echo "#####################"
  
  fastqc \
      --threads "$THREADS" \
      --outdir "$QC_RAW" \
      "$FASTQ_DIR"/*.fastq.gz
      
done

# MultiQC report from raw fastq files
  echo "#####################"
  echo "## Running MultiQC ##"
  echo "#####################"

multiqc \
  "$QC_RAW" \
  -o "$QC_RAW"    

```

5. Run the script:  
   
From `/path/to/Bulk_rnaseq/scripts` 
   
```bash
./RNA1_PRJNA437330_preprocessing_1_3.sh /path/to/Bulk_rnaseq/
```

<br>

> [!NOTE]  
> In the script, the line `TRANSCRIPTOMICS="$1"` indicates where is located the path to the project folder directory, in this case is `/path/to/Bulk_rnaseq`. The `$1` is a **command‑line argument** that you must provide when running the script.  
>
> **This is important**: You cannot simply run `RNA1_PRJNA437330_preprocessing_1_3.sh` on the Terminal because the script expects you to **pass the path** as an argument.
> 
> **Correct usage**:
> ```bash
> ./RNA1_01_bulkrnaseq_preprocessing.sh /path/to/Bulk_rnaseq
> ```
>
> **Incorrect usage** (will fail):
> ```bash
> ./RNA1_01_bulkrnaseq_preprocessing.sh
> ```
>
> Replace `/path/to/Bulk_rnaseq` with the actual path to your project folder.

<br>

6. **Folder structure**: Output files from **raw datasets QC**.  

See `/path/to/Bulk_rnaseq/data/PRJNA437330/qc/raw`  

<br>

```bash
Bulk_rnaseq/
├── data
│   └── PRJNA437330
│       ├── SRR6815993
│       │   └── raw_fastq
│       │       ├── SRR6815993_1.fastq.gz
│       │       └── SRR6815993_2.fastq.gz
│       └── SRR6816017
│       │   └── raw_fastq
│       │       ├── SRR6816017_1.fastq.gz
│       │       └── SRR6816017_2.fastq.gz
│       └── qc
│           └── raw
│               ├── SRR6815993_{1,2}_fastqc.html
│               ├── SRR6815993_{1,2}_fastqc.zip
│               ├── SRR6816017_{1,2}_fastqc.html
│               ├── SRR6816017_{1,2}_fastqc.zip
│               └── multiqc_raw
│                   ├── multiqc_data
│                   └── multiqc_report.html
├── reference
└── scripts
    ├── sra_PRJNA437330.sh
    └── RNA1_PRJNA437330_preprocessing_1_3.sh

```
<br>

7. **FastQC** and **MultiQC** reports

**FastQC** reports, for both samples and for each R1 and R2, show:

- Sequence length of 75bp and zero sequences flagged as poor quality  
- Good **Per base sequence quality**.  
  - The first base (1bp) might be trimmed because has a small fraction of **base N content**.  
  - The last base (75bp) shows lower quality than the rest, but it can be left untrimmed.
- Warning sign in **Per base sequence content**  
- Levels of **duplication** high
- There are **overrepresented sequences** and observed **adapter content**

<br>

**MultiQC** report:  
Since the quality of reads and bp is excellent, the most important issue are the overrepresented sequences and the adapter content. See the snapshot of the MutiQC report below, showing the overrepresented and adapter sequences content in R1 & R2 of both samples (`SRR6816017`, `SRR6815993`).

<br>

![**MultiQC of raw datasets**](images/multiqc_raw_samples_1.png)   
<br>

> [!IMPORTANT]  
> For these samples, adapter content is low overall, meaning no more than 2.6%, and only in `SRR6816017_1`. Therefore, at this level, the trimming of adapter sequences can be just skipped. FastQC raises a warning (yellow flag) only above 5% adapter content at any position, and fails (red flag) above 10%.  
> For the sake of learning, the Nextera transposase mosaic end (ME) from Illumina will still be passed to `Cutadapt` via `-a` / `-A`, so that adapters are detected and removed as part of a complete preprocessing workflow.
>


## 2. Trimming/filtering & QC: Cutadapt & FastQC & MultiQC

For the second part of the **preprocessing** bash script.
<br>
<br>
**Steps**:  
1. Copy/paste/save the **trimming & filtering of reads** and **post trimming QC** part to the `RNA1_01_bulkrnaseq_preprocessing.sh` file 

**Bash script: Trimming/filtering + QC**  
  
```bash


#~ # ###################
#~ # PATHS
#~ # ###################

TRANSCRIPTOMICS="$1"		## set the path, e.g. /path/to/Bulk_rnaseq/
DATA_DIR="$TRANSCRIPTOMICS/data"
PROJECT_NAME="PRJNA437330"   # Literally, the project's name: PRJNA437330
PROJECT_DIR="$DATA_DIR/$PROJECT_NAME"   # e.g. /path/to/Bulk_rnaseq/data/PRJNA437330

THREADS=8
QC="$PROJECT_DIR/qc"                    # /path/to/Bulk_rnaseq/data/PRJNA437330/qc
QC_TRIM="$QC/trimmed"


#~ # ######################################
#~ # Trimming & filtering of RAW FASTQ files 
#~ # ######################################

SAMPLES=(SRR6815993 SRR6816017)

for SAMPLE in "${SAMPLES[@]}"; do
  
  mkdir -p "$PROJECT_DIR/$SAMPLE/trimmed" 
  mkdir -p "$PROJECT_DIR/$SAMPLE/logs"
  
  TRIMMED="$PROJECT_DIR/$SAMPLE/trimmed"
  LOGS="$PROJECT_DIR/$SAMPLE/logs"
  FASTQ_DIR="$PROJECT_DIR/$SAMPLE/raw_fastq"              # /path/to/Bulk_rnaseq/data/PRJNA437330/(SRR6815993 SRR6816017)/raw_fastq

  R1_IN="$FASTQ_DIR/${SAMPLE}_1.fastq.gz"
  R2_IN="$FASTQ_DIR/${SAMPLE}_2.fastq.gz"
  R1_OUT="$TRIMMED/${SAMPLE}_R1.trimmed.fastq.gz"
  R2_OUT="$TRIMMED/${SAMPLE}_R2.trimmed.fastq.gz"

  echo
  echo "============ CUTADAPT STARTING FOR DATASET: $SAMPLE ============"
  
  cutadapt \
    -j "$THREADS" \
    -u 1 -U 1 \
    -q 24,24 \
    -m 30 \
    --poly-a \
    -a CTGTCTCTTATACACATCT \
    -A CTGTCTCTTATACACATCT \
    -b GTATCAACGCAGAGTACTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTT \
    -b TATCAACGCAGAGTACTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTT \
    -b GGTATCAACGCAGAGTACTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTT \
    -O 12 \
    -o "$R1_OUT" \
    -p "$R2_OUT" \
    "$R1_IN" "$R2_IN" \
    > "$LOGS/cutadapt_${SAMPLE}.log" 2>&1
  
done


#~ # ######################################
#~ # QC on TRIMMED FASTQ files 
#~ # ######################################

mkdir -p "$QC_TRIM" 

echo
echo "============ Post-trimming QC ============"

for SAMPLE in "${SAMPLES[@]}"; do
  
  FASTQ_TRIM="$PROJECT_DIR/$SAMPLE/trimmed"
  
  echo
  echo "============ DATASET: $SAMPLE ============"
  echo
  
  echo "#####################"
  echo "## Running FastQC  ##"
  echo "#####################"
  
  fastqc \
      --threads "$THREADS" \
      --outdir "$QC_TRIM" \
      "$FASTQ_TRIM"/*.fastq.gz
      
done

# MultiQC report from raw fastq files
  echo
  echo "#####################"
  echo "## Running MultiQC ##"
  echo "#####################"

multiqc \
  "$QC_TRIM" \
  -o "$QC_TRIM"    

echo

```
<br>
 
 
> [!NOTE]  
> **How the for loop works**:  
> 
> The `for` loop processes both samples (`SRR6815993` and `SRR6816017`) automatically.  
>
> There is no single correct way to write a `for` loop in Bash. You can implement it in different ways, as long as it correctly iterates over the input files.  
>
> `SAMPLE` corresponds to the name of a sample (dataset) of the list `SAMPLES=(SRR6815993 SRR6816017)`, whose elements are:  
> - `SRR6815993`  
> - `SRR6816017`  
> Therefore, during the iteration of the loop, the generated full paths within `$PROJECT_DIR/$SAMPLE` will be:  
> - `/path/to/Bulk_rnaseq/data/PRJNA437330/SRR6815993`  -> first iteration / loop  
> - `/path/to/Bulk_rnaseq/data/PRJNA437330/SRR6816017`  -> second iteration / loop  
> - No more elements -> stop any other iteration / loop  
> **Cutadapt options used**:  
> `-u 1 / -U 1`: Remove the first base from the beginning of Read 1 and Read 2, respectively, before quality trimming.  
> `-q 24,24`: Trim low-quality bases from both the 5′ and 3′ ends of Read 1 and Read 2 using a Phred quality cutoff of 24. Quality trimming is performed before adapter trimming.  
> `-m`: Discard reads shorter than the specified minimum length after trimming.  
> `--poly-a`: Trim poly-A tails from Read 1 and poly-T heads from Read 2 after adapter trimming.  
> `-a / -A`: Remove Illumina Nextera adapter sequences from Read 1 and Read 2.  
> `-O 12`: It sets the minimum overlap between read and all adapters listed in `-a`, `-b` and `-g`. This means that a match is only trimmed if at least 12 bp of the adapter overlap the read. This reduces false-positive trimming of real sequence that happens to resemble an adapter.
> `"$LOGS/cutadapt_${SAMPLE}.log" 2>&1`: Redirect both the standard output (stdout) and standard error (stderr) to a single log file for each sample. During a successful run, the log mainly contains Cutadapt's processing summary; if any errors occur, they are written to the same file.  
>
> **Order of Cutadapt operations**: 
> 1. Remove first 5 bases (`-u 5 / -U 5`) from R1 and R2 or last 5 bases (`-u -5 / -U -5`).
> 2. Perform quality trimming (`-q`).
> 3. Remove 3' adapter sequences at forward read (R1) or reverse (R2) (`-a / -A`).
> 4. Remove 5' adapter sequences at forward read (R1) or reverse (R2) (`-g / -G`).
> 5. Remove 5' or 3' adapter sequences at forward read (R1) or reverse (R2) (`-b / -B`)
> 6. Trim poly-A tails (R1) and poly-T heads (R2) (`--poly-a`).
> 7. Discard reads shorter than 30 nt (`-m`).



2. **Folder structure**: Output files from trimmed datasets and post QC.  

See:
- `/path/to/Bulk_rnaseq/data/PRJNA437330/qc/trimmed`  
- `/path/to/Bulk_rnaseq/data/PRJNA437330/SRR6815993/trimmed`  
- `/path/to/Bulk_rnaseq/data/PRJNA437330/SRR6816017/trimmed` 
- `/path/to/Bulk_rnaseq/data/PRJNA437330/SRR6815993/logs`  
- `/path/to/Bulk_rnaseq/data/PRJNA437330/SRR6816017/logs` 
- `/path/to/Bulk_rnaseq/scripts`

```
Bulk_rnaseq
├── data
│   └── PRJNA437330
│       ├── qc
│       │   ├── raw
│       │   │   ├── multiqc_data
│       │   │   ├── multiqc_report.html
│       │   │   ├── SRR6815993_1_fastqc.html
│       │   │   ├── SRR6815993_1_fastqc.zip
│       │   │   ├── SRR6815993_2_fastqc.html
│       │   │   ├── SRR6815993_2_fastqc.zip
│       │   │   ├── SRR6816017_1_fastqc.html
│       │   │   ├── SRR6816017_1_fastqc.zip
│       │   │   ├── SRR6816017_2_fastqc.html
│       │   │   └── SRR6816017_2_fastqc.zip
│       │   └── trimmed
│       │       ├── multiqc_data
│       │       ├── multiqc_report.html
│       │       ├── SRR6815993_R1.trimmed_fastqc.html
│       │       ├── SRR6815993_R1.trimmed_fastqc.zip
│       │       ├── SRR6815993_R2.trimmed_fastqc.html
│       │       ├── SRR6815993_R2.trimmed_fastqc.zip
│       │       ├── SRR6816017_R1.trimmed_fastqc.html
│       │       ├── SRR6816017_R1.trimmed_fastqc.zip
│       │       ├── SRR6816017_R2.trimmed_fastqc.html
│       │       └── SRR6816017_R2.trimmed_fastqc.zip
│       ├── SRR6815993
│       │   ├── logs
│       │   │   └── cutadapt_SRR6815993.log
│       │   ├── raw_fastq
│       │   │   ├── SRR6815993_1.fastq.gz
│       │   │   └── SRR6815993_2.fastq.gz
│       │   └── trimmed
│       │       ├── SRR6815993_R1.trimmed.fastq.gz
│       │       └── SRR6815993_R2.trimmed.fastq.gz
│       └── SRR6816017
│           ├── logs
│           │   └── cutadapt_SRR6816017.log
│           ├── raw_fastq
│           │   ├── SRR6816017_1.fastq.gz
│           │   └── SRR6816017_2.fastq.gz
│           └── trimmed
│               ├── SRR6816017_R1.trimmed.fastq.gz
│               └── SRR6816017_R2.trimmed.fastq.gz
├── reference
│   └── intervals
└── scripts
    ├── sra_PRJNA437330.sh
    └── RNA1_PRJNA437330_preprocessing_1_3.sh
```

3. **FastQC** and **MultiQC** reports

**FastQC** reports after trimming and filtering of reads, for both samples and for each R1 and R2, show:

- Sequence length of 30 - 74bp and zero sequences flagged as poor quality  
- Improved **Per base sequence quality**
- Warning sign in **Per base sequence content**  
- Levels of **duplication** high
- Less than 1% of reads with **overrepresented sequences** and less than 0.1% with **adapter content**

<br>

**MultiQC** report:  

- **Sequence Length Distribution**: There's a wider range of sequence lengths; however, most of the reads are 74bp
- **Mean Quality Scores**: Quality of reads improved even more
- **Overrepresented sequences by sample** & **Adapter Content**: content of overrepresented sequences and adapters is almost negligible. See the snapshot of the MutiQC report below, showing the overrepresented and adapter sequences content in R1 & R2 of both samples (`SRR6816017`, `SRR6815993`) after trimming.

<br>

![**MultiQC of raw datasets**](images/multiqc_aftertrimming_samples_1.png)   

---


## Bash: Secondary analysis

## 1. Alignment, mark duplicates and QC: HISAT2 + MarkDuplicates + MultiQC

1. Create another `.sh` script to perform read alignment with **HISAT2**, mark potential PCR duplicates, and generate a post-alignment QC report.

```bash
# Run these commands one by one
cd path/to/Bulk_rnaseq/scripts
touch RNA1_PRJNA437330_alignment_RG_MD_2_3.sh
chmod u+x RNA1_PRJNA437330_alignment_RG_MD_2_3.sh
```

2. Open the `.sh`. Use a text/script editor, e.g. nano, vim, etc. and copy/paste/save the **bash script** below   

**Bash script: Alignment + mark duplicates + QC**  

```bash
#!/bin/bash

set -euo pipefail


#~ # ###################
#~ # PATHS
#~ # ###################

TRANSCRIPTOMICS="$1"		## set the path, e.g. /path/to/Bulk_rnaseq/
DATA_DIR="$TRANSCRIPTOMICS/data"
PROJECT_NAME="PRJNA437330"   # Literally, the project's name: PRJNA437330
PROJECT_DIR="$DATA_DIR/$PROJECT_NAME"   # e.g. /path/to/Bulk_rnaseq/data/PRJNA437330

THREADS=10
SORT_THREADS=3
SORT_MEMORY="500M"

QC="$PROJECT_DIR/qc"                    # /path/to/Bulk_rnaseq/data/PRJNA437330/qc

REF="$TRANSCRIPTOMICS/reference"
HISAT2_INDEX="$REF/hisat2_index/grch38_tran/genome_tran"

MOCK_ID="SRR6815993"
INFECTED_ID="SRR6816017"

SAMPLES=("$MOCK_ID" "$INFECTED_ID")


echo
echo "################################################"
echo "##  Alignment of trimmed FASTQ files: HISAT2  ##"
echo "################################################"
echo

for SAMPLE in "${SAMPLES[@]}"; do
  
  FASTQ_TRIM="$PROJECT_DIR/$SAMPLE/trimmed"
  ALIGN="$PROJECT_DIR/$SAMPLE/aligned"
  LOGS="$PROJECT_DIR/$SAMPLE/logs"
  
  mkdir -p "$ALIGN" "$LOGS"
  
  # Input trimmed fastq files
  R1_TRIM="$FASTQ_TRIM/${SAMPLE}_R1.trimmed.fastq.gz"
  R2_TRIM="$FASTQ_TRIM/${SAMPLE}_R2.trimmed.fastq.gz"
  
  # --------------------------------------------------------
  # Assigning Read Groups metadata to samples
  # --------------------------------------------------------
  
  if [[ "$SAMPLE" == "$MOCK_ID" ]]; then
      RG_SM="6h_Mock_D3_264185"                          # human-readable, biologically informative, and linked to the patient identifier
      RG_LB="SRX3772957"
  elif [[ "$SAMPLE" == "$INFECTED_ID" ]]; then
      RG_SM="6h_STM-D23580_D3_288188"
      RG_LB="SRX3772981"
  else
      echo "ERROR: Unknown sample: $SAMPLE"
      exit 1
  fi 
  
  # Define the read-group fields
  RG_ID="$SAMPLE"
  RG_PL="ILLUMINA"
  RG_PU="Unknown"
  
  # --------------------------------------------------------
  # Output
  # --------------------------------------------------------
  
  # Align, sort, and compress in one streaming pipeline. Define the SORTED.BAM output and BWA log
  SORTED_BAM="$ALIGN/${SAMPLE}.sorted.bam"
  HISAT2_LOG="$LOGS/${SAMPLE}.hisat2.log"
  
  echo "###########################"
  echo "## Running HISAT2        ##"
  echo "## Sample: $SAMPLE    ##"
  echo "###########################"

  hisat2 \
    -x "$HISAT2_INDEX" \
    -1 "$R1_TRIM" \
    -2 "$R2_TRIM" \
    --rg-id "$RG_ID" \
    --rg "SM:$RG_SM" \
    --rg "LB:$RG_LB" \
    --rg "PL:$RG_PL" \
    --new-summary \
    --summary-file "$HISAT2_LOG" \
    -p "$THREADS" \
  | samtools sort \
    -@ "$SORT_THREADS" \
    -m "$SORT_MEMORY" \
    -o "$SORTED_BAM"

    echo "✅ Alignment complete for $SAMPLE"
    echo "Output: $SORTED_BAM"
    echo

done

echo "==== Verification of read group inserted correctly ===="
echo

for SAMPLE in "${SAMPLES[@]}"; do

  SORTED_BAM="$PROJECT_DIR/$SAMPLE/aligned/${SAMPLE}.sorted.bam"

  echo "Checking read group for $SAMPLE"

  samtools view -H "$SORTED_BAM" | grep '^@RG'
  echo
  
done


echo
echo "##########################"
echo "##  Marking duplicates  ##"
echo "##########################"
echo

for SAMPLE in "${SAMPLES[@]}"; do
  
  DEDUP_BAM="$ALIGN/${SAMPLE}.dedup.bam"
  METRICS="$LOGS/${SAMPLE}_dedup_metrics.txt"
  
  echo  
  echo "####################################"
  echo "## Running MarkDuplicates        ##"
  echo "## Sample: $SAMPLE           ##"
  echo "###################################"

  picard MarkDuplicates \
    I="$SORTED_BAM" \
    O="$DEDUP_BAM" \
    M="$METRICS" \
    REMOVE_DUPLICATES=false \
    CREATE_INDEX=false \
    VALIDATION_STRINGENCY=STRICT \
    2> "$LOGS/${SAMPLE}_markduplicates.log"

    echo "✅ Duplicate marking complete for $SAMPLE"
    echo "Output: $DEDUP_BAM"
    echo "Metrics: $METRICS"
    echo
    
    # Index the duplicate-marked BAM -> for IGV visualization
    echo "🔍 Indexing BAM file..."
    samtools index "$DEDUP_BAM"
    echo "✅ Indexing complete for sample: $SAMPLE"
    echo

done

#~ # ------- MultiQC Post-alignment -------

QC_POST_ALIGN="$QC/qc_post_align"
mkdir -p "$QC_POST_ALIGN"

echo "################################"
echo "## Running MultiQC            ##"
echo "## Directory: $QC_POST_ALIGN  ##"
echo "################################"

multiqc \
    "$PROJECT_DIR/$MOCK_ID/logs" \
    "$PROJECT_DIR/$INFECTED_ID/logs" \
    -o "$QC_POST_ALIGN" \
    -n multiqc_post_alignment.html
    
echo


#~ # ------- Verify the BAM files -------

for SAMPLE in "${SAMPLES[@]}"; do

    DEDUP_BAM="$PROJECT_DIR/$SAMPLE/aligned/${SAMPLE}.dedup.bam"

    echo "Checking $SAMPLE"

    samtools quickcheck -v "$DEDUP_BAM"

    samtools flagstat "$DEDUP_BAM" \
        > "$PROJECT_DIR/$SAMPLE/logs/${SAMPLE}.flagstat.txt"

    echo "Finished checking $SAMPLE"

done

```
<br>
 
 
> [!NOTE]  
> **How the alignment and mark duplicates loops work**:
>
> At this stage of the pipeline, the input files are the trimmed paired-end FASTQ files located in `/path/to/Bulk_rnaseq/data/PRJNA437330/$SAMPLE/trimmed`   
>
> The `for` loop processes both samples (`SRR6815993` and `SRR6816017`) automatically. The script defines a list called `SAMPLES`, which stores the sequencing accession IDs. This is in essence the same as for the previous script, in the trimming chunk. However, before the script loops over the alignment (HISAT2), it should be defined the read groups (RG) for each `SAMPLE`. During each iteration, the loop aligns one sample, adds the corresponding **RG** information, sorts the alignments with `samtools sort`, and saves a separate HISAT2 log file for that sample.
>
> Including **RG** information during alignment (by aligners such as **HISAT2**, **BWA-MEM**, and **STAR**), is considered good practice because it allows downstream tools to distinguish sequencing libraries and samples. The **RG** provides information about:
>
> - **ID**: Sample identifier (`SRR6815993` and `SRR6816017`)
> - **SM**: Name of biological sample (`6h_Mock_D3_264185`, `6h_STM-D23580_D3_288188`)
> - **LB**: Library. The authors stated that "Barcoded Illumina sequencing libraries (Nextera XT...) were generated..."; however, there's no clear information about the library ID or so. In this case, it will be used the corresponding **Experiment** ID for samples `SRR6815993` and `SRR6816017`, which is `SRX3772957` and `SRX3772981`, respectively. These IDs can be found in **SRA Run Selector**, project `PRJNA437330`.
> - **PL**: Platform information (`ILLUMINA`)
> - **PU**: Platform unit. A platform unit should identify the flowcell + lane + index, e.g. `HF7K2DMXX.1.ATCACG`. This information is not available in the SRA metadata and is stripped from the FASTQ headers. Thus, `PU` is set to the value `unknown`, thus, not included as RG. Picard MarkDuplicates does not require this field (`PU`).
>
> A second `for` loop runs `picard MarkDuplicates` on each sorted BAM file and flags those duplicated reads, generating a `.dedup.bam` file per sample, and one duplication metrics report `*_dedup_metrics.txt` and `*_markduplicates.log` per sample.   
>
> Duplicate reads are flagged, **NOT removed**, because of the option: `REMOVE_DUPLICATES=false` is used. This preserves all reads while allowing downstream tools to identify PCR duplicates if needed.
>
> Each `.dedup.bam` file is indexed with `samtools index`, generating a corresponding `.dedup.bam.bai` file. The `.dedup.bam` and `.dedup.bam.bai` are required for efficient read alignment visualization with **IGV**.  
>
> Finally, `samtools flagstat` provides alignment statistics, including mapped, paired and duplicate-flagged reads.

    
3. **Folder structure**: Output files alignment and post QC.  

See:
- `/path/to/Bulk_rnaseq/data/PRJNA437330/$SAMPLE/aligned`  
- `/path/to/Bulk_rnaseq/data/PRJNA437330/$SAMPLE/logs`  
- `/path/to/Bulk_rnaseq/data/PRJNA437330/qc/qc_post_align`
- `/path/to/Bulk_rnaseq/scripts`

```
Bulk_rnaseq
├── data
│   └── PRJNA437330
│       ├── qc
│       │   ├── raw
│       │   │   ├── multiqc_data
│       │   │   ├── multiqc_report.html
│       │   │   ├── SRR6815993_1_fastqc.html
│       │   │   ├── SRR6815993_1_fastqc.zip
│       │   │   ├── SRR6815993_2_fastqc.html
│       │   │   ├── SRR6815993_2_fastqc.zip
│       │   │   ├── SRR6816017_1_fastqc.html
│       │   │   ├── SRR6816017_1_fastqc.zip
│       │   │   ├── SRR6816017_2_fastqc.html
│       │   │   └── SRR6816017_2_fastqc.zip
│       │   ├── trimmed
│       │   │   ├── multiqc_data
│       │   │   ├── multiqc_report.html
│       │   │   ├── SRR6815993_R1.trimmed_fastqc.html
│       │   │   ├── SRR6815993_R1.trimmed_fastqc.zip
│       │   │   ├── SRR6815993_R2.trimmed_fastqc.html
│       │   │   ├── SRR6815993_R2.trimmed_fastqc.zip
│       │   │   ├── SRR6816017_R1.trimmed_fastqc.html
│       │   │   ├── SRR6816017_R1.trimmed_fastqc.zip
│       │   │   ├── SRR6816017_R2.trimmed_fastqc.html
│       │   │   └── SRR6816017_R2.trimmed_fastqc.zip
│       │   └── qc_post_align
│       │       ├── multiqc_post_alignment_data
│       │       └── multiqc_post_alignment_data.html
│       ├── SRR6815993
│       │   ├── aligned
│       │   │   ├── SRR6815993.dedup.bam
│       │   │   ├── SRR6815993.dedup.bam.bai
│       │   │   └── SRR6815993.sorted.bam
│       │   ├── logs
│       │   │   ├── cutadapt_SRR6815993.log
│       │   │   ├── SRR6815993.flagstat.txt
│       │   │   ├── SRR6815993.hisat2.log
│       │   │   ├── SRR6815993.hisat2.stderr.log
│       │   │   ├── SRR6815993_dedup_metrics.txt
│       │   │   └── SRR6815993_markduplicates.log
│       │   ├── raw_fastq
│       │   │   ├── SRR6815993_1.fastq.gz
│       │   │   └── SRR6815993_2.fastq.gz
│       │   └── trimmed
│       │       ├── SRR6815993_R1.trimmed.fastq.gz
│       │       └── SRR6815993_R2.trimmed.fastq.gz
│       └── SRR6816017
│           ├── aligned
│           │   ├── SRR6816017.dedup.bam
│           │   ├── SRR6816017.dedup.bam.bai
│           │   └── SRR6816017.sorted.bam
│           ├── logs
│           │   ├── cutadapt_SRR6816017.log
│           │   ├── SRR6816017.flagstat.txt
│           │   ├── SRR6816017.hisat2.log
│           │   ├── SRR6816017.hisat2.stderr.log
│           │   ├── SRR6816017_dedup_metrics.txt
│           │   └── SRR6816017_markduplicates.log
│           ├── raw_fastq
│           │   ├── SRR6816017_1.fastq.gz
│           │   └── SRR6816017_2.fastq.gz
│           └── trimmed
│               ├── SRR6816017_R1.trimmed.fastq.gz
│               └── SRR6816017_R2.trimmed.fastq.gz
├── reference
│   └── intervals
└── scripts
    ├── sra_PRJNA437330.sh
    ├── RNA1_PRJNA437330_preprocessing_1_3.sh
    └── RNA1_PRJNA437330_alignment_RG_MD_2_3.sh
    
```
    
4. **MultiQC** report  

- **HISAT2**: Pair-ends (PE) reads mapped uniquely  
  - `SRR6815993`: 82.6% ✅  
  - `SRR6816017`: 77.0% ✅  
  
- **Mark Duplicates**:   

| **Sample**    | **Unique Pairs** | **Duplicate Pairs nonoptical** |
| :---          | :---             | :---                           | 
| `SRR6815993`  | 64.1%            | 25.9%                          |
| `SRR6816017`  | 53.2%            | 36.2%                          |

<br>

> [!IMPORTANT]  
> It's important to notice the difference between **optical** and **non-optical duplicates**  
>
> **Optical duplicates**: It's a type of sequencing artefact, which happens when a single amplification cluster is incorrectly detected as multiple clusters by the optical sensor of the sequencing instrument 👉 [Documentation: MarkDuplicates (Picard)](https://gatk.broadinstitute.org/hc/en-us/articles/360036834611-MarkDuplicates-Picard).   
> Because SRA-stripped read names lack flow-cell, tile, and cluster coordinates, Picard cannot identify optical duplicates; supplying `--READ_NAME_REGEX` and `--OPTICAL_DUPLICATE_PIXEL_DISTANCE` would only help with FASTQs that retain full read names..  
>
> **Non-optical duplicates**: Another type of artifact, where identical DNA/RNA fragments are generated during library preparation, primarily via PCR amplification, rather than from optical sensor errors on the sequencer.
>
> <https://www.reddit.com/r/bioinformatics/comments/1as62s3/can_anyone_help_me_figure_out_what_is_duplicate/>

<br>

![**MultiQC of HISAT2 and MarkDuplicates**](images/multiqc_hisat2_md_samples_1.png)   

<br>

> [!NOTE]  
> **Optical Duplicates in SRA Data**:
> 
> In the MarkDuplicates metrics file, you may see `READ_PAIR_OPTICAL_DUPLICATES = 0`. This is because SRA datasets often have **stripped read names**, which means that flow cell metadata doesn't have information about tile, cluster, and X/Y coordinates. Without this information, Picard cannot distinguish optical duplicates (flow cell artifacts) from PCR duplicates.
> 
> **How to check your data**:
> ```bash
> zcat SRR6815993_1.fastq.gz | head -1
> ```
> 
> **If you see a header like this one**:
> ```
> @SRR6815993.1 1 length=75
> ```
>
> This means that the header doesn't have the read names, it lacks flow cell/tile/cluster info → **Optical duplicates cannot be calculated**.
> 
> **If you see**:
> ```
> @A00489:123:HF7K2DMXX:1:1101:10000:10000 1:N:0:ATCACG
> ```
> The read names contain full flow cell metadata → Optical duplicates **can** be calculated.   
> 
> Check the `SRR6815993_markduplicates.log` and `SRR6816017_markduplicates.log`, and you'll find this message "**Found 0 optical duplicate clusters.**". This means Picard cannot identify optical duplicates specifically. It can still identify duplicate reads based on their alignment positions and orientations.
>
> You can explicitly disable optical duplicate detection to avoid the warning in future runs: `READ_NAME_REGEX=null`. Add that option to `picard MarkDuplicates`. It tells Picard not to attempt optical duplicate detection. It does not disable ordinary duplicate detection.
>
> **What to do**:
> - If your bulk RNA-seq data is from SRA (like in this tutorial): **Accept that optical duplicates cannot be calculable** – this is normal. 
> - If your data is from your own sequencing run: Use the original FASTQ files with full read names.
> - Even without optical duplicate detection, other duplication metrics (`PERCENT_DUPLICATION`, `ESTIMATED_LIBRARY_SIZE`, and the duplicate set histogram) are still valid and useful for QC.
> 
> **Key takeaway**: The absence of optical duplicate detection is **not an error** – it's a limitation of the SRA data format. It does not affect the quality of your gene-level count matrix.  

<br>

> [!NOTE]
> 
> `picard MarkDuplicates` completed with `VALIDATION_STRINGENCY=STRICT` without validation errors, which is reassuring.    

<br>

- **Cutadapt**: 
  - Filtered Reads
    - `SRR6815993`: 97.2% ✅  
    - `SRR6816017`: 96.2% ✅  
  - Trimmed Sequence Lengths (3'): shows how many reads had N bases trimmed from their 3′ end (e.g., 5000 reads with 10 bp trimmed).

<br>


![**MultiQC of HISAT2 and MarkDuplicates**](images/multiqc_cutadapt_samples_1.png)  
<br>

> [!IMPORTANT]  
> As mentioned in [Part I – Create a BED12 file](README_Part1-3_setup_bulkrnaseq.md#v-create-a-bed12-file), it's important to know whether the chromosomes are displayed with the prefix "**chr**" or not in the `.bam` files.  
> To know about the presence of "**chr**" from the alignment files `SRR6815993.dedup.bam` and `SRR6816017.dedup.bam`, activate environment `RNA1`, and run this `**samtools view**` command:  
>
> ```bash   
> samtools view -H /path/to/Bulk_rnaseq/data/PRJNA437330/SRR6815993/aligned/SRR6815993.dedup.bam | grep '^@SQ' | head -n25
> ```   
> Output:  
>  
> @SQ	SN:1	LN:248956422  
> @SQ	SN:10	LN:133797422  
> @SQ	SN:11	LN:135086622  
> @SQ	SN:12	LN:133275309  
> @SQ	SN:13	LN:114364328  
> @SQ	SN:14	LN:107043718  
> @SQ	SN:15	LN:101991189  
> @SQ	SN:16	LN:90338345   
> @SQ	SN:17	LN:83257441  
> @SQ	SN:18	LN:80373285  
> @SQ	SN:19	LN:58617616  
> @SQ	SN:2	LN:242193529   
> @SQ	SN:20	LN:64444167  
> @SQ	SN:21	LN:46709983  
> @SQ	SN:22	LN:50818468  
> @SQ	SN:3	LN:198295559  
> @SQ	SN:4	LN:190214555  
> @SQ	SN:5	LN:181538259  
> @SQ	SN:6	LN:170805979  
> @SQ	SN:7	LN:159345973  
> @SQ	SN:8	LN:145138636  
> @SQ	SN:9	LN:138394717  
> @SQ	SN:MT	LN:16569  
> @SQ	SN:X	LN:156040895  
> @SQ	SN:Y	LN:57227415  
>
> There's no presence of "**chr**" prefix after "SN:". Chromosomes are then displayed as numbers and mitochondrial chromosome is represented as "MT".   
> Conclusion: similar to the HISAT2 indexes, the `bam` files don't have "chr" prefixes.  
> This information will be very useful at the moment of generating a proper gene-matrix with `featureCounts` because this tool requires a GTF file, which, with these particular `.bam` files, should have chromosomes without "**chr**" prefixes.  
  

### Interpreting alignment and duplicate reports

#### 1. **`samtools flagstat`: alignment statistics**  
  
`samtools flagstat` summarises the alignment records in a BAM file. It reports information about mapped reads, paired-end relationships, secondary alignments and duplicate flags.

An important distinction: **flagstat counts alignment records**, not necessarily unique sequenced reads. A read that maps to multiple genomic locations can contribute more than one alignment record.  
  
Example of `samtools flagstat`report: `SRR6815993.flagstat.txt`  
  
```text
16998464 + 0 in total (QC-passed reads + QC-failed reads)
12924648 + 0 primary
4073816 + 0 secondary
0 + 0 supplementary
3793871 + 0 duplicates
3793871 + 0 primary duplicates
16270437 + 0 mapped (95.72% : N/A)
12196621 + 0 primary mapped (94.37% : N/A)
12924648 + 0 paired in sequencing
6462324 + 0 read1
6462324 + 0 read2
11334958 + 0 properly paired (87.70% : N/A)
11623250 + 0 with itself and mate mapped
573371 + 0 singletons (4.44% : N/A)
42370 + 0 with mate mapped to a different chr
24144 + 0 with mate mapped to a different chr (mapQ>=5)
```

| Output | Meaning | Interpretation |
|---|---|---|
| `16998464 + 0 in total` | Total alignment records | Includes primary and secondary alignments. |
| `12924648 + 0 primary` | Primary alignment records | Exactly matches your original 12,924,648 individual reads. |
| `4073816 + 0 secondary` | Secondary alignment records | Additional alignments reported for reads that map to multiple locations. |
| `0 + 0 supplementary` | Supplementary alignments | No supplementary alignments were reported. |
| `3793871 + 0 duplicates` | Duplicate-flagged records | Records marked as duplicates by Picard. |
| `3793871 + 0 primary duplicates` | Primary duplicate records | All duplicate-flagged records counted here are primary alignments. |
| `16270437 + 0 mapped` | Mapped alignment records | Includes secondary alignments. |
| `12196621 + 0 primary mapped` | Mapped primary records | 94.37% of primary records mapped. |
| `12924648 + 0 paired in sequencing` | Reads belonging to pairs | All input reads are paired-end. |
| `6462324 + 0 read1` | First mates | Matches the expected number of R1 reads. |
| `6462324 + 0 read2` | Second mates | Matches the expected number of R2 reads. |
| `11334958 + 0 properly paired` | Records belonging to properly aligned pairs | 87.70% of primary records. |
| `11623250 + 0 with itself and mate mapped` | Records where both mates mapped | Both ends of the pair mapped, although not necessarily in the expected orientation or distance. |
| `573371 + 0 singletons` | Records where the read mapped but its mate did not | 4.44% of primary records. |
| `42370 + 0 with mate mapped to a different chr` | Records whose mate mapped to another chromosome | A relatively small fraction. |
| `24144 + 0 with mate mapped to a different chr (mapQ>=5)` | Same as above, but with MAPQ ≥ 5 | A subset with at least modest mapping confidence. |

The `+ 0` notation means that zero records were classified as QC-failed. That is reassuring.  

`12196621 + 0 primary mapped (94.37% : N/A)`: overall alignment rate of 94.37% for the mock sample.

`4073816 secondary` : The 4,073,816 secondary records represent additional alignments for reads that can map to multiple genomic locations.

`3793871 duplicates` : If we divide this by the number of primary alignment records: 3793871/12924648 * 100 = 29.35% -> **Duplicate-flagged records**

`11334958 + 0 properly paired (87.70% : N/A)` : 87.70% of primary alignment records belong to pairs that HISAT2/SAMtools classify as properly paired. The remaining records are not necessarily errors. They can include singletons, discordant pairs and other alignments that do not satisfy the proper-pair criteria.

<br>

> [!NOTE]  
> `3793871 duplicates` : 3,793,871 duplicate-flagged records, i.e. **29.35% of all primary records (including unmapped)**. Note that Picard's `PERCENT_DUPLICATION` uses a slightly different denominator — primary **mapped** records — and reports **31.11%** for this sample (see section 4).

<br>

**Summary of both flagstat samples**

| Metric | Mock (SRR6815993) | Infected (SRR6816017) |
|---|---:|---:|
| Total alignment records | 16,998,464 | 20,130,547 |
| Primary records | 12,924,648 | 12,361,498 |
| Secondary records | 4,073,816 | 7,769,049 |
| Supplementary records | 0 | 0 |
| Duplicate records | 3,793,871 | 4,930,538 |
| Primary duplicate records | 3,793,871 | 4,930,538 |
| Mapped records (including secondary) | 16,270,437 (95.72%) | 19,378,641 (96.26%) |
| Primary mapped records | 12,196,621 (94.37%) | 11,609,592 (93.92%) |
| Paired reads in sequencing | 12,924,648 | 12,361,498 |
| Read 1 | 6,462,324 | 6,180,749 |
| Read 2 | 6,462,324 | 6,180,749 |
| Properly paired records | 11,334,958 (87.70%) | 10,604,014 (85.78%) |
| Both mates mapped | 11,623,250 | 11,062,430 |
| Singletons | 573,371 (4.44%) | 547,162 (4.43%) |
| Mate mapped to a different chromosome | 42,370 | 76,244 |
| Different chromosome, MAPQ ≥ 5 | 24,144 | 41,020 |

<br>

**Interpreting the main metrics**  

A. **Total, primary and secondary alignments**  
  
| Metric | Mock | Infected |
|---|---:|---:|
| Primary | 12,924,648 | 12,361,498 |
| Secondary | 4,073,816 | 7,769,049 |
| Total | 16,998,464 | 20,130,547 |

- **Primary alignments**: the primary alignment selected for each read.
- **Secondary alignments**: additional reported alignments for reads that map to multiple genomic locations.
- **Supplementary alignments**: additional alignment segments, often associated with split or chimeric alignments.
  
Both samples have zero supplementary alignments.
  
The infected sample has substantially more secondary alignments. This suggests that a larger proportion of its reads have multiple possible mapping locations.
  
Likely contributors include repetitive genomic regions, homologous sequences and reads with limited sequence uniqueness.  

This is worth recording, but it does not automatically indicate a problem with the infected sample.  

B. **Mapping rate**
  
There are two mapping percentages in your output:
  
| Mapping statistic | Mock | Infected |
|---|---:|---:|
| Mapped, including secondary | 95.72% | 96.26% |
| Primary mapped | 94.37% | 93.92% |

For assessing how many sequenced reads successfully aligned, the focus should be on the **primary mapping percentage**.

- Mock: 94.37%.
- Infected: 93.92%.
These are good alignment rates against the host reference genome.  
These rates reflect human reference genome mapping and do not measure Salmonella transcript abundance.
  
  
C. **Paired-end alignment**  

| Metric | Mock | Infected |
|---|---:|---:|
| Read pairs sequenced | 6,462,324 | 6,180,749 |
| Properly paired records | 87.70% | 85.78% |
| Both mates mapped | 5,811,625 pairs ("= 11,623,250 records / 2") | 5,531,215 pairs |
| Singletons | 4.44% | 4.43% |

**Both mates mapped**: means that both reads in a pair have an alignment.  
**Properly paired**: the pair satisfies the expected orientation and distance criteria used by the aligner.  

Therefore, a pair can have both mates mapped but not be classified as properly paired.
  
  
D. **Mates mapped to different chromosomes**

| Metric | Mock | Infected |
|---|---:|---:|
| Different chromosome | 42,370 | 76,244 |
| Different chromosome, MAPQ ≥ 5 | 24,144 | 41,020 |

The infected sample has more records in this category. This can arise from discordant alignments, repetitive regions, mapping ambiguity or other biological and technical factors. These numbers alone should not be interpreted as evidence of contamination or poor sequencing quality.
  
<br>

#### 2. **`picard MarkDuplicates`: duplication and library complexity**  
   
**Comparison of Picard metrics** `*_dedup_metrics.txt`

| Metric | Mock | Infected |
|---|---:|---:|
| Library ID | SRX3772957 | SRX3772981 |
| Unpaired reads examined | 573,371 | 547,162 |
| Read pairs examined | 5,811,625 | 5,531,215 |
| Secondary/supplementary records | 4,073,816 | 7,769,049 |
| Unmapped reads | 728,027 | 751,906 |
| Unpaired read duplicates | 449,555 | 449,508 |
| Read-pair duplicates | 1,672,158 | 2,240,515 |
| Optical duplicate pairs | 0 | 0 |
| **Percent duplication** | **31.11%** | **42.47%** |
| **Estimated library size** | **8,051,373** | **4,821,964** |


A. **Unpaired reads examined**  
These are reads whose mates were not successfully mapped as part of a pair and which Picard examines individually.  

They match the flagstat singleton counts:   

| Sample | Picard | flagstat singletons |
|---|---:|---:|
| Mock | 573,371 | 573,371 |
| Infected | 547,162 | 547,162 |
  
Exact agreement.   
  
B. **Read pairs examined**  
Picard reports pairs, whereas flagstat reports individual alignment records.   

| Sample | Picard read pairs examined | × 2 | flagstat: both mates mapped |
|---|---:|---:|---:|
| Mock | 5,811,625 | 11,623,250 | 11,623,250 |
| Infected | 5,531,215 | 11,062,430 | 11,062,430 |
  
Exact agreement.  
  
C. **Secondary/supplementary records**  

| Sample | Picard | flagstat secondary |
|---|---:|---:|
| Mock | 4,073,816 | 4,073,816 |
| Infected | 7,769,049 | 7,769,049 |
  
Again, exact agreement.

D. **Unmapped reads**  

| Sample | Picard | Calculated from flagstat |
|---|---:|---:|
| Mock | 728,027 | 12,924,648 − 12,196,621 = 728,027 |
| Infected | 751,906 | 12,361,498 − 11,609,592 = 751,906 |

Exact agreement again.
  
These comparisons demonstrate that Picard and samtools are reporting consistent information about the same BAM files.  

<br>

3. **Understanding duplicate marking**  

Picard distinguishes between:  
- `UNPAIRED_READ_DUPLICATES`: duplicate individual reads.  
- `READ_PAIR_DUPLICATES`: duplicate paired-end fragments.  

Because your data are paired-end, each duplicate read pair contributes two duplicate alignment records to the BAM.

The relationship is:   
  
$$
\text{Total duplicate records} =
\text{Unpaired read duplicates}
+
2 \times \text{Read-pair duplicates}
$$
  
Let's verify it for both samples.  
  
**Mock**  
  
$$
449,555 + (2 \times 1,672,158)
=3,793,871
$$

**Infected**  
  
$$
449,508 + (2 \times 2,240,515)
=4,930,538
$$

  
Comparison:  

| Duplicate measure | Mock | Infected |
|---|---:|---:|
| Unpaired read duplicates | 449,555 | 449,508 |
| Read-pair duplicates | 1,672,158 | 2,240,515 |
| Total duplicate records (calculated) | 3,793,871 | 4,930,538 |
| flagstat duplicate records | 3,793,871 | 4,930,538 |
| Agreement | Exact | Exact |  
  
This confirms that the duplicate flags assigned by Picard are present in the BAM files and correctly recognised by samtools.  
  
Remember, the `picard MarkDuplicates` has: `REMOVE_DUPLICATES=false`  
Therefore, the duplicate reads remain in the BAM. They are marked, not removed.

<br>

4. **Percent duplication**: the most important difference between samples  
  
Picard reports:
  
| Sample | `PERCENT_DUPLICATION` | Converted into percentages |
|---|---|---:|
| Mock | 0.311059 | 31.11% |
| Infected | 0.424695 | 42.47% |

Picard calculates duplication using the reads examined by MarkDuplicates. In your case, the denominator is:
  
$$  
\text{Unpaired reads examined}
+
2 \times \text{Read pairs examined}
$$
  
**For mock**:

$$
573,371+(2\times5,811,625)=12,196,621
$$
  
**For infected**:

$$
547,162+(2\times5,531,215)=11,609,592
$$
  
These denominators correspond exactly to the primary mapped reads reported by flagstat.
  
**Therefore**:

$$
\text{Percent duplication} =
\frac{\text{Duplicate records}}{\text{Primary mapped records}}
\times100
$$
  
**For the mock sample**:

$$
\frac{3,793,871}{12,196,621}\times100
=31.11\%
$$
    
**For the infected sample**:

$$
\frac{4,930,538}{11,609,592}\times100
=42.47\%
$$  
  
The infected sample has approximately 11.36 percentage points more duplication.
  
This is a notable difference.

<br>

> [!IMPORTANT]
> RNA-seq duplication needs to be interpreted carefully. Highly expressed transcripts naturally produce many reads with identical alignment coordinates. Consequently, duplicate marking can identify both PCR-derived duplicates and reads originating from genuinely abundant transcripts.  
> Higher duplication does not automatically mean poorer library preparation.

<br>

5. **Estimated library size**  
Picard also estimates the number of distinct molecules represented in each library.  
   
| Sample | Estimated library size |
|---|---:|
| Mock | 8,051,373 |
| Infected | 4,821,964 |  

The infected sample has a lower estimated library size.
  
This is consistent with its higher duplication percentage.
  
In practical terms, Picard estimates that the infected library has fewer distinct fragments represented in the sequencing data than the mock library.
  
  
> [!NOTE]
> This way of calculating library size is a statistical estimate based on duplicate observations, not a direct measurement of the number of original RNA molecules.  
> In RNA-seq, transcript abundance strongly affects duplicate patterns, so I would avoid interpreting this estimate as a definitive measurement of library quality.

<br>

6. **Optical duplicates**  
  
Both samples report:  

`READ_PAIR_OPTICAL_DUPLICATES = 0` 
  
This is expected given your SRA read names. The reads do not contain the original Illumina tile and cluster coordinates needed for Picard to identify optical duplicates.  
  
Therefore:
- Zero optical duplicates does not mean there are no PCR duplicates.
- Picard still successfully marked duplicates based on alignment positions and orientations.
- The total duplicate counts remain valid outputs of the duplicate-marking procedure.

<br>

7. **Understanding the Picard histogram**  
The metrics files also contain a histogram, for example:

```text
BIN    CoverageMult    all_sets    non_optical_sets
1.0    1              3454966     3454966
2.0    1.485868       449932      449932
3.0    1.721936       104774      104774
```

This describes the distribution of duplicate sets according to their coverage multiplicity.

In simplified terms:
- **BIN**: the size of the duplicate set — the number of reads (or read pairs, for paired-end data) sharing the same alignment coordinates.  
- **CoverageMult**: the estimated coverage multiplier associated with that bin.  
- **all_sets**: number of duplicate sets in that category.  
- **non_optical_sets**: number of non-optical duplicate sets in that category.  
Because Picard could not identify optical duplicates from your SRA read names, the all_sets and non_optical_sets values are identical.

The histogram is useful for understanding library complexity and duplicate-set distribution, but you do not need to interpret every bin individually for routine RNA-seq QC.

<br>

8. **Direct comparison: what differs between mock and infected?**

| QC parameter | Mock | Infected | Observation |
|---|---:|---:|---|
| Sequenced read pairs | 6,462,324 | 6,180,749 | Mock has slightly more |
| Primary mapping rate | 94.37% | 93.92% | Very similar |
| Properly paired | 87.70% | 85.78% | Slightly higher in mock |
| Singleton percentage | 4.44% | 4.43% | Almost identical |
| Secondary alignments | 4,073,816 | 7,769,049 | Higher in infected |
| Duplicate records | 3,793,871 | 4,930,538 | Higher in infected |
| Percent duplication | 31.11% | 42.47% | Higher in infected |
| Estimated library size | 8,051,373 | 4,821,964 | Lower in infected |
| Optical duplicate pairs | 0 | 0 | Expected for SRA read names |

<br>  
  
Observations:  

**Bottom line**: The two libraries are comparable in mapping quality (≈94% primary mapped, ≈87% properly paired, ≈4.4% singletons). The main difference is duplication (31.11% vs. 42.47%) and the corresponding estimated library size — likely reflecting differences in transcript abundance between conditions rather than a technical failure. Duplicates were flagged, not removed, so they will still be visible downstream.

<br>

## 2. Determination of strandedness

During transcription, RNA polymerase reads the DNA **template** strand in the 3'→5' direction and synthesizes mRNA in the 5'→3' direction. The opposite DNA strand is the **coding** strand, which has the same sequence as the mRNA. Genes can be encoded on either strand, producing overlapping mRNAs when transcribed from opposite strands.
During the library preparation, using a **stranded** (strand-specific) library retains the information about the original strand of DNA from which the mRNA was transcribed. This improves **transcript annotation** and **quantification**, particularly when distinguishing overlapping genes, antisense transcripts, and non-coding RNAs transcribed from opposite strands. In contrast, conventional **non-stranded** RNA-seq libraries lose information about the strand of origin during double-stranded cDNA preparation.

See these papers for more details:  
- [Comprehensive comparative analysis of strand-specific RNA sequencing methods](https://www.nature.com/articles/nmeth.1491)  
- [Comparison of stranded and non-stranded RNA-seq transcriptome profiling and investigation of gene overlap](https://link.springer.com/article/10.1186/s12864-015-1876-7)  
- [Signal & Kahlke, 2022: how_are_we_stranded_here: quick determination of RNA‑Seq strandedness](https://pmc.ncbi.nlm.nih.gov/articles/PMC8783475/)  

**Assuming a stranded library as unstranded** can result in **over 10% false positives** and **over 6% false negatives** in downstream differential expression results (Signal et al., *BMC Bioinformatics*, 2022).  
The strandedness information **is not available** for RNA-sequencing samples in repositories such as ENA or SRA, and **publications often do not report this information in the methods**. In fact, a randomised investigation of 50 ENA paired-end studies found that only 56% explicitly stated or mentioned strandedness in their methods (Signal et al., *BMC Bioinformatics*, 2022). Therefore, **it is important to determine the strandedness of our datasets**.

`infer_experiment.py` from the package **RSeQC** is one of the tools used to determine the strandedness of RNA-seq data. The tool requires a **BED12** and a **BAM** alignment file. It compares the orientation of aligned reads against known gene annotations to infer strandedness.
  
`infer_experiment.py` reports three possible outcomes:

- **Stranded** (forward): reads map to the same strand as the transcript

- **Reverse stranded** (reverse): reads map to the opposite strand

- **Unstranded**: reads map to both strands with roughly equal frequency


**Before** testing strandedness, you must verify that the chromosome naming between your HISAT2 alignment file, **.bam**, and the annotation file, **BED12**, match.  

If you don't remember how the **BED12** file was created, check the **chapter V** "Create a BED12 file" from 👉 [Part I – Setup & data preparation](README_Part1-3_setup_bulkrnaseq.md#part-i--setup--data-preparation)

<br> Let's observe both files

**SRR6815993.dedup.bam**

```bash
samtools view -h SRR6815993.dedup.bam | head -26
```

Output:

```bash
@HD	VN:1.6	SO:coordinate
@SQ	SN:1	LN:248956422
@SQ	SN:10	LN:133797422
@SQ	SN:11	LN:135086622
...
@SQ	SN:20	LN:64444167
@SQ	SN:21	LN:46709983
@SQ	SN:3	LN:198295559
...
@SQ	SN:8	LN:145138636
@SQ	SN:9	LN:138394717
@SQ	SN:MT	LN:16569
@SQ	SN:X	LN:156040895
@SQ	SN:Y	LN:57227415
```

**SRR6816017.dedup.bam**

```bash
samtools view -h SRR6816017.dedup.bam | head -26
```

Output:

```bash
@HD	VN:1.6	SO:coordinate
@SQ	SN:1	LN:248956422
@SQ	SN:10	LN:133797422
@SQ	SN:11	LN:135086622
...
@SQ	SN:20	LN:64444167
@SQ	SN:21	LN:46709983
@SQ	SN:3	LN:198295559
...
@SQ	SN:8	LN:145138636
@SQ	SN:9	LN:138394717
@SQ	SN:MT	LN:16569
@SQ	SN:X	LN:156040895
@SQ	SN:Y	LN:57227415
```

Chromosomes don't show prefix `chr` for both datasets.

Since a **BED12** file without "chr" prefix was created (`gencode.v38.annotation.nochr.clean.bed`), we can use it for the strandedness analysis.  

1. Navigate to /path/to/Bulk_rnaseq/scripts    
2. Create file `strandedness_PRJNA437330.sh`  
3. Provide permission with `chmod u+x`
4. Copy/paste/save the bash script here below into the `strandedness_PRJNA437330.sh`   
  
**Bash script: strandedness** 
  
```bash

#!/bin/bash

set -euo pipefail


#~ # ###################
#~ # PATHS
#~ # ###################


TRANSCRIPTOMICS="$1"						# set the path, e.g. /path/to/Bulk_rnaseq/
DATA_DIR="$TRANSCRIPTOMICS/data"
PROJECT_NAME="PRJNA437330"   			# Literally, the project's name: PRJNA437330
PROJECT_DIR="$DATA_DIR/$PROJECT_NAME"	# e.g. /path/to/Bulk_rnaseq/data/PRJNA437330
REF_DIR="$TRANSCRIPTOMICS/reference"	# e.g. /path/to/Bulk_rnaseq/reference
INTERVALS="$REF_DIR/intervals"

BED12_NOCHR="$INTERVALS/gencode.v38.annotation.nochr.clean.bed"
STRANDED="$PROJECT_DIR/strandedness"

mkdir -p "$STRANDED"


#~ # ################
#~ # Strandedness
#~ # ################

SAMPLES=(SRR6815993 SRR6816017)

for SAMPLE in "${SAMPLES[@]}"; do
  
  ALIGN="$PROJECT_DIR/$SAMPLE/aligned"
  
  echo
  echo "###########################################"
  echo "## Running RSeQC (infer_experiment.py)   ##"
  echo "## Sample: $SAMPLE                    ##"
  echo "###########################################"
  
  echo
  
  infer_experiment.py \
  -r "$BED12_NOCHR" \
  -i "$ALIGN/${SAMPLE}.dedup.bam" \
  > "$STRANDED/${SAMPLE}_strandedness.txt"

done

```

<br>

Output: `SRR6815993_strandedness.txt`

```text
This is PairEnd Data
Fraction of reads failed to determine: 0.1108
Fraction of reads explained by "1++,1--,2+-,2-+": 0.4418
Fraction of reads explained by "1+-,1-+,2++,2--": 0.4474
```
<br>

Output: `SRR6816017_strandedness.txt`


```bash
This is PairEnd Data
Fraction of reads failed to determine: 0.1163
Fraction of reads explained by "1++,1--,2+-,2-+": 0.4424
Fraction of reads explained by "1+-,1-+,2++,2--": 0.4412
```
<br>

**Interpretation**   

Read:  
- R1 = 1  
- R2 = 2  
Read strand: + or -  
Gene strand: + or -  

So `1++` means: "Read 1 mapped to the + strand, and the gene is on the + strand."  
**Positive / Sense strand**: forward or coding strand that shares the same sequence direction and 5' - 3' orientation as the corresponding mRNA.

Group/Pattern 1: `"1++,1--,2+-,2-+": 0.4418 (Mock), 0.4424 (Infected) → the pattern expected for a **Forward stranded**   
Group/Pattern 2: `"1+-, 1-+, 2++, 2--": 0.4474 (Mock), 0.4412 (Infected) → the pattern expected for a **Reverse stranded**  

These patterns represent the two possible orientations expected from strand-specific paired-end libraries.
Both patterns occur at almost exactly the same frequency: 44.28% vs 44.22%

This is typical of an **unstranded** library

<br>

| **Library type**     | **Fraction 1** (`1++,1--,2+-,2-+`) | **Fraction 2** (`1+-,1-+,2++,2--`) |
|:---------------------|:-----------------------------------|:-----------------------------------|
| **Forward stranded** | **High** (> 0.7)                   | Low (< 0.2)                        |
| **Reverse stranded** | Low (< 0.2)                        | **High** (> 0.7)                   |
| **Unstranded**       | **~0.45**                          | **~0.45**                          |


<br>

The strandedness **describes** the relationship between the sequencing read and the original mRNA.

| Library type | Relationship | What `infer_experiment.py` shows |
| :--- | :--- | :--- |
| Forward stranded (sense) | R1 maps to the same strand as the mRNA | Group 1 high (`1++,1--,2+-,2-+`) |
| Reverse stranded (antisense) | R1 maps to the opposite strand of the mRNA | Group 2 high (`1+-,1-+,2++,2--`) |
| Unstranded | No strand information preserved | Both groups ≈ 45% |

<br>

For a strongly strand-specific library, one group should dominate the other. Typically, you would expect one fraction to be substantially higher than the other, often above 0.8.  
For an unstranded library, the two fractions are generally much more similar. Mock and infected sample show nearly identical fractions for the two patterns. Neither pattern dominates. Therefore, the results are consistent with an ***unstranded RNA-seq library***, rather than a clearly forward- or reverse-stranded library.  

**What does "Fraction of reads failed to determine" mean?**: RSeQC cannot assign these reads confidently to either orientation pattern.
  
This can happen for several reasons, including:  
- Reads that do not overlap an annotated gene.  
- Reads overlapping regions where strand assignment is ambiguous.  
- Reads that cannot be confidently assigned using the supplied gene annotation.  
  
<br>

> [!IMPORTANT]  
> A stranded kit preserves strand information for every transcript, **regardless of whether** the gene sits on the + strand or the − strand of the chromosome. The kit does not "prefer" genes on one strand. Whether the strandedness of reads is forward, reverse, or unstranded is crucially important for setting up the right `-s` parameter in featureCounts. If your library is reverse-stranded but you use `-s 1` (which means **forward stranded**), many reads will be discarded — sometimes half of them. This is the most common cause **of missing or under-counted genes**.  

<br>

A kit is either unstranded or stranded, and if it's stranded, it is specifically either forward-stranded or reverse-stranded. The forward/reverse distinction is not optional — it's baked into the chemistry of the kit.

The distinction comes from which strand of the cDNA is sequenced. Two common mechanisms:
| Mechanism | Result | Example kits |
| :--- | :--- | :--- |
| **dUTP method**: dUTP is incorporated during second-strand synthesis, then the second strand is degraded before sequencing. Only the first strand (antisense to mRNA) is read. | Reverse stranded | Illumina TruSeq Stranded mRNA, Illumina Stranded Total RNA, NEB Ultra II Directional |
| **Ligation-based directional methods**: Adapters are ligated in a specific orientation that preserves the original mRNA strand as the read. | Forward stranded | Some older ligation-based kits, certain Lexogen protocols |

The **dUTP method is by far the most common library kit in modern RNA-seq**, which is why most modern stranded kits are reverse-stranded.

The kit's chemistry determines the read orientation regardless of which gene you're looking at. So:

- A **reverse-stranded kit** always produces reads where R1 is antisense to the mRNA, for every gene, whether it's on the + or − strand. In other words, in a reverse-stranded library, R1 is the **reverse complement of the mRNA (antisense)**
- A **forward-stranded kit** always produces reads where R1 is sense to the mRNA, for every gene, whether it's on the + or − strand. In other words, in a forward-stranded library, R1 is the **same sequence as the mRNA (sense)**

This is why `infer_experiment.py` reports a single strandedness value for the whole library, not per-gene. The strandedness is a property of the protocol, not of any individual gene.

<br>

**Practical example**

**Reverse-Stranded Example: Two Genes, Same Kit**  
Take a **reverse-stranded kit** (dUTP method — the most common modern protocol) and two genes:  

| Gene | Gene strand | R1 maps to | R2 maps to | R1 vs. mRNA | `infer_experiment.py` codes |
| :--- | :--- | :--- | :--- | :--- | :--- |
| Gene A | + | − | + | Antisense | R1: `1-+` · R2: `2++` |
| Gene B | − | + | − | Antisense | R1: `1+-` · R2: `2--` |

All four codes fall into **Group 2** (`1+-,1-+,2++,2--`), which is diagnostic of a **reverse-stranded** library.  

In `infer_experiment.py` output, this group would show a fraction **> 0.7**, while Group 1 (`1++,1--,2+-,2-+`) would be **< 0.2**:  

```bash
This is PairEnd Data
Fraction of reads failed to determine: 0.11
Fraction of reads explained by "1++,1--,2+-,2-+": 0.10   ← Low (Group 1)
Fraction of reads explained by "1+-,1-+,2++,2--": 0.79   ← High (Group 2) → reverse stranded
```

**Forward-Stranded Example: Two Genes, Same Kit**  
Take a **forward-stranded kit** (ligation-based directional method) and the same two genes:  

| Gene | Gene strand | R1 maps to | R2 maps to | R1 vs. mRNA | `infer_experiment.py` codes |
| :--- | :--- | :--- | :--- | :--- | :--- |
| Gene A | + | + | - | Sense | R1: `1++` · R2: `2+-` |
| Gene B | − | - | + | Sense | R1: `1--` · R2: `2-+` |


All four codes fall into **Group 1** (`1++,1--,2+-,2-+`), which is diagnostic of a **forward-stranded** library.  

In `infer_experiment.py` output, this group would show a fraction > 0.7, while Group 2 (1+-,1-+,2++,2--) would be < 0.2:

```bash
This is PairEnd Data
Fraction of reads failed to determine: 0.11
Fraction of reads explained by "1++,1--,2+-,2-+": 0.79   ← High (Group 1) → forward stranded
Fraction of reads explained by "1+-,1-+,2++,2--": 0.10   ← Low (Group 2)
```

**Why is this important?**: The strandedness information must be passed to `featureCounts` via the `-s` parameter to ensure correct gene counting.

| Library type | Group 1 (`1++,1--,2+-,2-+`) | Group 2 (`1+-,1-+,2++,2--`) | featureCounts `-s` parameter |
| :--- | :--- | :--- | :--- |
| Forward stranded | High (> 0.7) | Low (< 0.2) | `-s 1` |
| Reverse stranded | Low (< 0.2) | High (> 0.7) | `-s 2` |
| Unstranded | ~0.45 | ~0.45 | `-s 0` |

<br>

**In summary**: "Stranded" refers to the protocol's ability to preserve strand-of-origin information, not to a preference for one chromosomal strand over the other. Both forward-stranded and reverse-stranded kits work for all genes. The difference is purely in the read orientation relative to the mRNA — and that difference is what `infer_experiment.py` detects and what `featureCounts -s` must match. Within stranded kits, the read orientation can be forward (sense) or reverse (antisense), depending on the chemistry. Most modern Illumina stranded kits are reverse-stranded (dUTP method). The strandedness is a property of the protocol, not of any individual gene.

<br>

## 3. featureCounts: Gene-level paired-end read quantification

Up to this point, the reads have been trimmed and quality checked, aligned, and the strandedness determined. The next step is the counting of "genes". In this case, a '**gene**' refers to a genomic locus, and the '**count**' represents the number of read pairs (fragments) that align to its exons. Each counted fragment (R1 + R2) originates from an mRNA (or non‑coding RNA) molecule present in the sample, so its abundance serves as a proxy for gene expression.  
The tool that calculates this, which considers the strandedness and the metadata of genes, is **featureCounts**.  
<br>
**featureCounts** is a highly efficient general-purpose read summarization program that counts mapped reads for genomic features such as genes, exons, promoter, gene bodies, genomic bins and chromosomal locations. It can be used to count both RNA-seq and genomic DNA-seq reads (Subread website, see documentation below).

**Documentation**  
1. [Subread](https://subread.sourceforge.net)  
2. [featureCounts](https://subread.sourceforge.net/featureCounts.html)  

<br>

**Step 1**: Generate a GTF file without prefix "chr"    
   
Since the BAM files, `SRR6815993.dedup.bam` and `SRR6816017.dedup.bam`, showed no presence of "chr" prefix, we must therefore use a GTF file without this prefix in order to make the generation of the gene matrix compatible between BAM and GTF files.

1. Create `stripping_chr_from_GTF_nochr.sh`   
2. Provide permission with `chmod u+x`  
3. Copy/paste/save the script here below to the `.sh` file   
  
**Bash script: Generation of GTF file without 'chr' prefix**   
  
```bash
#!/bin/bash

set -euo pipefail

#~ # ###################
#~ # PATHS
#~ # ###################

TRANSCRIPTOMICS="$1"		## set the path, e.g. /path/to/Bulk_rnaseq/
INTERVALS="$TRANSCRIPTOMICS/reference/intervals"
GTF="$INTERVALS"/gencode.v38.annotation.gtf.gz
GTF_NOCHR="$INTERVALS"/gencode.v38.annotation.nochr.gtf.gz

echo
echo "======= CREATING GTF WITHOUT 'chr' PREFIX ======="

zcat "$GTF" |
    sed -E 's/^chrM/MT/; s/^chr//' |
    gzip -c > "$GTF_NOCHR"

# Validate the compressed output
gzip -tv "$GTF_NOCHR"

echo
echo "GTF conversion completed successfully."
echo "Output: $GTF_NOCHR"


echo 
echo "======= Verification of GTF WITHOUT 'chr' PREFIX ======="

zcat "$GTF_NOCHR" | awk '!/^#/ {print $1}' | sort -u | awk 'NR<=26{print}'

echo
echo "======= Printing first 3 lines of GTF with and without 'chr' PREFIX ======="
echo

echo "GTF with"
zcat "$GTF" | awk '!/^#/' | awk 'NR<=3{print}'
echo
echo "GTF without 'chr'"
zcat "$GTF_NOCHR" | awk '!/^#/' | awk 'NR<=3{print}'
echo

```

Output:

```bash
======= CREATING GTF WITHOUT 'chr' PREFIX =======
/path/to/intervals/gencode.v38.annotation.nochr.gtf.gz:	 OK

GTF conversion completed successfully.
Output: /path/to/intervals/gencode.v38.annotation.nochr.gtf.gz

======= Verification of GTF WITHOUT 'chr' PREFIX =======
1
10
11
12
13
14
15
16
17
18
19
2
20
21
22
3
4
5
6
7
8
9
MT
X
Y

======= Printing first 3 lines of GTF with and without 'chr' PREFIX =======

GTF with
chr1	HAVANA	gene	11869	14409	.	+	.	gene_id "ENSG00000223972.5"; gene_type "transcribed_unprocessed_pseudogene"; gene_name "DDX11L1"; level 2; hgnc_id "HGNC:37102"; havana_gene "OTTHUMG00000000961.2";

GTF without 'chr'
1	HAVANA	gene	11869	14409	.	+	.	gene_id "ENSG00000223972.5"; gene_type "transcribed_unprocessed_pseudogene"; gene_name "DDX11L1"; level 2; hgnc_id "HGNC:37102"; havana_gene "OTTHUMG00000000961.2";

```

<br>

**Step 2**: Get to know the mapping quality (MAPQ) of the `.bam` samples  
   
In terminal, run these codes:
  
```bash
samtools view -F 0x904 /path/to/SRR6815993.dedup.bam |
awk '{count[$5]++}
END {
    print "MAPQ\tAlignments"
    for (q in count)
        print q "\t" count[q]
}' |
sort -n

samtools view -F 0x904 /path/to/SRR6816017.dedup.bam |
awk '{count[$5]++}
END {
    print "MAPQ\tAlignments"
    for (q in count)
        print q "\t" count[q]
}' |
sort -n
```

Output:

```bash
0	51181
MAPQ	Alignments
1	701713
60	11443727

0	97948
MAPQ	Alignments
1	1167141
60	10344503
```

The output shows that the **primary mapped alignments** have MAPQ values of 0, 1 and 60 in both samples.  

To apply a minimum mapping-quality threshold of 10 during gene counting, the featureCounts option -Q 10 will be used. This excludes alignments with MAPQ < 10 and retains alignments with MAPQ ≥ 10.  

Note: By default, featureCounts uses a minimum MAPQ threshold of 0, meaning that MAPQ 0 alignments are not excluded by this filter. Therefore, specifying -Q 10 establishes a more stringent mapping-quality threshold.  
  
<br>

> [!NOTE]  
> `samtools view -F 0x904` excludes unmapped, secondary and supplementary alignments. This means that the code will count primary alignments.  

<br>  
  
**Step 3**: Create a bash script to run `featureCounts`
  
1. Create `RNA1_PRJNA437330_featureCounts_3_3.sh`    
2. Provide permission with `chmod u+x`
3. Copy/paste/save the script here below to the `.sh` file  
  
**Bash script: featureCounts**

```bash
#!/bin/bash

set -euo pipefail


#~ # ###################
#~ # PATHS
#~ # ###################

TRANSCRIPTOMICS="$1"		## set the path, e.g. /path/to/Bulk_rnaseq/
DATA_DIR="$TRANSCRIPTOMICS/data"
PROJECT_NAME="PRJNA437330"   # Literally, the project's name: PRJNA437330
PROJECT_DIR="$DATA_DIR/$PROJECT_NAME"   # e.g. /path/to/Bulk_rnaseq/data/PRJNA437330
 
THREADS=10


QC="$PROJECT_DIR/qc"                    # /path/to/Bulk_rnaseq/data/PRJNA437330/qc

REF="$TRANSCRIPTOMICS/reference"	# e.g. /path/to/Bulk_rnaseq/reference
INTERVALS="$REF/intervals"
GTF="$INTERVALS/gencode.v38.annotation.nochr.gtf.gz"

COUNTS="$PROJECT_DIR/gene_counts"
OUTPUT="$COUNTS/PRJNA437330_gene_counts_nochr.txt"
mkdir -p "$COUNTS"

LOG="$COUNTS/featureCounts.log"

MOCK_ID="SRR6815993"
INFECTED_ID="SRR6816017"

SAMPLES=("$MOCK_ID" "$INFECTED_ID")


#~ # ###################
#~ # RUN FEATURECOUNTS
#~ # ###################


echo ""
echo "####################################"
echo "## Running featureCounts          ##"
echo "## Generating combined count      ##"
echo "## matrix for all samples         ##"
echo "####################################"
echo

featureCounts \
    -T "$THREADS" \
    -p \
    --countReadPairs \
    -B \
    -C \
    -Q 10 \
    -s 0 \
    -t exon \
    -g gene_id \
    -a "$GTF" \
    -o "$OUTPUT" \
    "$PROJECT_DIR/$MOCK_ID/aligned/${MOCK_ID}.dedup.bam" \
    "$PROJECT_DIR/$INFECTED_ID/aligned/${INFECTED_ID}.dedup.bam" \
    > "$LOG" 2>&1

echo
echo "########################################"
echo "## featureCounts completed successfully"
echo "########################################"

```

<br>

The output of `featureCounts` is a `.txt` file containing a table, showing metadata per gene in columns 1-6, and the so-called **raw counts** on the seventh column, which shows the counting information. **The count column is the name of each BAM file**.   
The columns are: Geneid, Chr (chromosome, without "chr" prefix), Start, End, Strand, Length, SRR6815993.dedup.bam, SRR6816017.dedup.bam.

Important: `-s 0` matches the unstranded result for these libraries. For a forward-stranded library use `-s 1`; for a reverse-stranded library use `-s 2`.

A few explanations:

| Option | Purpose |
|---|---|
| `-T 10` | Uses eight threads |
| `-p` | Specifies paired-end data |
| `--countReadPairs` | Counts read pairs as fragments rather than counting individual reads |
| `-B` | Requires both ends of a pair to be successfully mapped |
| `-C` | Excludes chimeric fragments |
| `-Q 10` | Excludes alignments with a mapping quality (MAPQ) below 10; retains alignments with MAPQ ≥ 10. |
| `-s` | Specifies strandedness |
| `-t exon` | Counts reads overlapping exons |
| `-g gene_id` | Aggregates exon counts by gene ID |
| `-a` | Supplies the GTF annotation |
| `-o` | Specifies the output count file |

The output will contain the gene counts for both samples in one matrix, along with a separate summary file.

One important detail: featureCounts uses the GTF directly (and without "**chr**" prefix); you do not need the BED12 annotation for this step.
  
  
Outputs from `featureCounts`:

1. Gene matrix `PRJNA437330_gene_counts_nochr.txt` (excerpt)  

| Geneid | Chr | Start | End | Strand | Length (bp) | `SRR6815993.dedup.bam` (Mock) | `SRR6816017.dedup.bam` (Infected) |
|---|---:|---:|---:|:---:|---:|---:|---:|
| ENSG00000225630.1 | 1 | 629640 | 630683 | + | 1044 | 254 | 1027 |
| ENSG00000237973.1 | 1 | 631074 | 632616 | + | 1543 | 97 | 229 |
  
The last two columns, represented as the two samples, are the ***raw gene-level fragment counts*** from these two BAM files.  

2. Summary `PRJNA437330_gene_counts_nochr.txt.summary`   
  
The `featureCounts summary` tells you what happened to each sequenced read pair (fragment) during gene assignment. Each fragment is placed into one category: either it was successfully assigned to a gene (`Assigned`) or it was not assigned for a particular reason (`Unassigned_*`).

```text
Status	/path/to/SRR6815993.dedup.bam	/path/to/SRR6816017.dedup.bam
Assigned	4745214	4408782
Unassigned_Unmapped	77328	102372
Unassigned_Read_Type	0	0
Unassigned_Singleton	825979	1162663
Unassigned_MappingQuality	0	0
Unassigned_Chimera	86767	132399
Unassigned_FragmentLength	0	0
Unassigned_Duplicate	0	0
Unassigned_MultiMapping	2222162	4101739
Unassigned_Secondary	0	0
Unassigned_NonSplit	0	0
Unassigned_NoFeatures	314661	222024
Unassigned_Overlapping_Length	0	0
Unassigned_Ambiguity	392526	304908
```

<br>

2.1. **Meaning of each status**
  
| Status | Meaning | Why fragments receive this status |
|---|---|---|
| **Assigned** | Successfully assigned to a gene. | The fragment overlaps an exon belonging to an annotated gene and meets the counting criteria. |
| **Unassigned_Unmapped** | Fragment was unmapped. | Neither mate provided a usable mapped alignment for counting. |
| **Unassigned_Read_Type** | Read type did not match the requested counting mode. | For example, the input alignment format or paired-end status did not match the featureCounts settings. Your value is zero, so this was not an issue. |
| **Unassigned_Singleton** | Only one mate was mapped. | You used `-B`, which requires both mates to be successfully mapped before a fragment can be counted. |
| **Unassigned_MappingQuality** | Mapping quality was below the required threshold. | featureCounts can exclude alignments with low MAPQ. Your value is zero, so no fragments were excluded for this reason. |
| **Unassigned_Chimera** | Fragment had a chimeric alignment. | You used `-C`, which excludes fragments whose mates map in a way that suggests a chimeric alignment, such as mapping to different chromosomes or incompatible strands. |
| **Unassigned_FragmentLength** | Fragment length did not meet the specified limits. | This can occur when minimum or maximum fragment-length filters are set. Your value is zero, meaning no fragments were excluded for this reason. |
| **Unassigned_Duplicate** | Fragment was marked as a duplicate. | Duplicate-marked fragments can be excluded when duplicate filtering is enabled. Your value is zero; you did not ask featureCounts to exclude duplicates. |
| **Unassigned_MultiMapping** | Fragment mapped to multiple genomic locations. | featureCounts does not count multi-mapping reads by default. You did not enable the `-M` option. |
| **Unassigned_Secondary** | Fragment had secondary alignments. | Secondary alignments are alternative reported alignments, rather than the primary alignment. Your value is zero, so this category did not exclude additional fragments. |
| **Unassigned_NonSplit** | Fragment did not meet split-alignment requirements. | Relevant when split-read counting options are used. Your value is zero. |
| **Unassigned_NoFeatures** | Fragment did not overlap an annotated feature. | The fragment mapped, but did not overlap an exon in your GENCODE annotation under the counting rules. |
| **Unassigned_Overlapping_Length** | Fragment did not meet the minimum overlap-length requirement. | Your minimum overlap requirement was the default of 1 base, and no fragments were assigned to this category. |
| **Unassigned_Ambiguity** | Fragment overlapped features belonging to more than one gene. | featureCounts could not assign it unambiguously to a single gene, so it was excluded. |

<br>

2.2. **Comparison between your samples**  
  
| Status | Mock | Infected | Interpretation |
|---|---:|---:|---|
| **Assigned** | 4,745,214 | 4,408,782 | Successfully assigned fragments |
| Unassigned_Unmapped | 77,328 | 102,372 | Unmapped fragments |
| Unassigned_Singleton | 825,979 | 1,162,663 | Only one mate mapped |
| Unassigned_Chimera | 86,767 | 132,399 | Chimeric fragments excluded |
| Unassigned_MultiMapping | 2,222,162 | 4,101,739 | Fragments mapping to multiple locations |
| Unassigned_NoFeatures | 314,661 | 222,024 | Mapped fragments not overlapping annotated exons |
| Unassigned_Ambiguity | 392,526 | 304,908 | Fragments overlapping multiple genes ambiguously |
  
<br>

> [!NOTE]  
> Since `REMOVE_DUPLICATES=false`, the duplicates are still in the BAM and featureCounts will count them by default.  
> If you want to exclude duplicate-flagged reads, use `--ignoreDup`.

<br>

> [!NOTE]  
> Roughly a quarter (mock) to two-fifths (infected) of fragments were excluded as multi-mapping. This is the largest unassigned category after `Unassigned_Singleton`, and it is consistent with the elevated secondary alignment counts observed for the infected sample. If you want to include multi-mapping fragments, the `-M` option to featureCounts would count them (with the trade-off of ambiguity at paralogous loci).

<br>

2.3. **Why are duplicate fragments not excluded?**  
  
It was used in `picard MarkDuplicates` the option `REMOVE_DUPLICATES=false`

This means duplicate records were retained in your BAM files.

Your featureCounts command did not include a duplicate-exclusion option, so duplicate-marked fragments were still eligible for counting. That is why Unassigned_Duplicate is zero.

This is a reasonable approach for RNA-seq: identical read positions can arise from genuinely abundant transcripts, not only PCR amplification.
  
<br>

2.4. **Important distinction: assigned does not mean uniquely mapped** 

Your `Assigned` category means that featureCounts successfully assigned a fragment to an annotated gene under your chosen settings. However, `Assigned` does not mean the fragment uniquely identifies its gene of origin. It passed featureCounts' alignment and assignment criteria — including the default exclusion of multi-mapping reads — but a read can still originate from a paralog or pseudogene with identical sequence.  

  
<br>

2.5. **What if the GTF file with "chr" prefixes would have been used?**

For this, it should be compared the `featureCounts` with a GTF with and without "chr"

| Metric | Mock: GTF with `chr` | Mock: GTF without `chr` | Infected: GTF with `chr` | Infected: GTF without `chr` |
|---|---:|---:|---:|---:|
| Total alignments | 8,664,637 | 8,664,637 | 10,434,887 | 10,434,887 |
| Assigned | 4,313,585 | **4,745,214** | 2,897,500 | **4,408,782** |
| Assignment rate | 49.8% | **54.8%** | 27.8% | **42.3%** |
| Unassigned_NoFeatures | 752,964 | **314,661** | 1,767,610 | **222,024** |
| Unassigned_Ambiguity | 385,852 | 392,526 | 270,604 | 304,908 |

The most important observation is the change in Unassigned_NoFeatures:
- Mock: decreased from 752,964 to 314,661.
- Infected: decreased from 1,767,610 to 222,024.
Unassigned_NoFeatures represents fragments that did not overlap an eligible annotated feature. When the chromosome names in the annotation do not match those in the BAM, reads can fail to overlap the corresponding genes even when their genomic coordinates are otherwise correct.

Your BAM reference names use names such as `1`, `2`, and `MT`, whereas the original GTF used `chr1`, `chr2`, and `chrM`. The modified GTF now uses the matching naming convention.

There is also a small increase in `Unassigned_Ambiguity`. This is not surprising: once more reads can overlap annotated genes, some may overlap multiple genes and therefore become ambiguous. That is a much smaller issue than the large reduction in `NoFeatures`.

A few things are reassuring:
- Features: 1,499,012 in both runs.
- Meta-features: 60,649 in both runs.
- Annotated chromosomes/contigs: 25 in both runs.
- Total alignments: identical between runs for each sample.
- Unassigned_Unmapped, Unassigned_Singleton, Unassigned_Chimera and Unassigned_MultiMapping: unchanged.
This is consistent with the same annotation structure and the same BAM files being used, with the chromosome naming corrected.  

**Conclusion**: The `PRJNA437330_gene_counts_nochr.txt` is the correct gene-count output. The corrected GTF substantially improved fragment assignment, especially for the infected sample. The results support using the no-chr GTF and its corresponding count matrix for the next stages of the pipeline.

<br>

3. **Folder structure**: Output files strandedness and featureCounts.  

See:
- `/path/to/Bulk_rnaseq/data/PRJNA437330/strandedness`  
- `/path/to/Bulk_rnaseq/data/PRJNA437330/gene_counts`

```bash
/path/to/Bulk_rnaseq/
├── data
│   └── PRJNA437330
│       ├── gene_counts
│       │   ├── featureCounts.log
│       │   ├── PRJNA437330_gene_counts_nochr.txt
│       │   ├── PRJNA437330_gene_counts_nochr.txt.summary
│       ├── qc
│       │   ├── qc_post_align
│       │   │   ├── multiqc_post_alignment_data
│       │   │   └── multiqc_post_alignment.html
│       │   ├── raw
│       │   │   ├── multiqc_data
│       │   │   ├── multiqc_report.html
│       │   │   ├── SRR6815993_1_fastqc.html
│       │   │   ├── SRR6815993_1_fastqc.zip
│       │   │   ├── SRR6815993_2_fastqc.html
│       │   │   ├── SRR6815993_2_fastqc.zip
│       │   │   ├── SRR6816017_1_fastqc.html
│       │   │   ├── SRR6816017_1_fastqc.zip
│       │   │   ├── SRR6816017_2_fastqc.html
│       │   │   └── SRR6816017_2_fastqc.zip
│       │   └── trimmed
│       │       ├── multiqc_data
│       │       ├── multiqc_report.html
│       │       ├── SRR6815993_R1.trimmed_fastqc.html
│       │       ├── SRR6815993_R1.trimmed_fastqc.zip
│       │       ├── SRR6815993_R2.trimmed_fastqc.html
│       │       ├── SRR6815993_R2.trimmed_fastqc.zip
│       │       ├── SRR6816017_R1.trimmed_fastqc.html
│       │       ├── SRR6816017_R1.trimmed_fastqc.zip
│       │       ├── SRR6816017_R2.trimmed_fastqc.html
│       │       └── SRR6816017_R2.trimmed_fastqc.zip
│       ├── SRR6815993
│       │   ├── aligned
│       │   │   ├── SRR6815993.dedup.bam
│       │   │   ├── SRR6815993.dedup.bam.bai
│       │   │   └── SRR6815993.sorted.bam
│       │   ├── logs
│       │   │   ├── cutadapt_SRR6815993.log
│       │   │   ├── SRR6815993_dedup_metrics.txt
│       │   │   ├── SRR6815993.flagstat.txt
│       │   │   ├── SRR6815993.hisat2.log
│       │   │   ├── SRR6815993.hisat2.stderr.log
│       │   │   └── SRR6815993_markduplicates.log
│       │   ├── raw_fastq
│       │   │   ├── SRR6815993_1.fastq.gz
│       │   │   └── SRR6815993_2.fastq.gz
│       │   └── trimmed
│       │       ├── SRR6815993_R1.trimmed.fastq.gz
│       │       └── SRR6815993_R2.trimmed.fastq.gz
│       ├── SRR6816017
│       │   ├── aligned
│       │   │   ├── SRR6816017.dedup.bam
│       │   │   ├── SRR6816017.dedup.bam.bai
│       │   │   └── SRR6816017.sorted.bam
│       │   ├── logs
│       │   │   ├── cutadapt_SRR6816017.log
│       │   │   ├── SRR6816017_dedup_metrics.txt
│       │   │   ├── SRR6816017.flagstat.txt
│       │   │   ├── SRR6816017.hisat2.log
│       │   │   ├── SRR6816017.hisat2.stderr.log
│       │   │   └── SRR6816017_markduplicates.log
│       │   ├── raw_fastq
│       │   │   ├── SRR6816017_1.fastq.gz
│       │   │   └── SRR6816017_2.fastq.gz
│       │   └── trimmed
│       │       ├── SRR6816017_R1.trimmed.fastq.gz
│       │       └── SRR6816017_R2.trimmed.fastq.gz
│       └── strandedness
│           ├── SRR6815993_strandedness.txt
│           └── SRR6816017_strandedness.txt
├── reference
│   ├── hisat2_index
│   │   ├── grch38_tran
│   │   │   ├── genome_tran.1.ht2
...         ... 
│   │   │   ├── genome_tran.8.ht2
│   │   │   └── make_grch38_tran.sh
│   │   └── grch38_tran.tar.gz
│   └── intervals
│       ├── gencode.v38.annotation.bed
│       ├── gencode.v38.annotation.genepred
│       ├── gencode.v38.annotation.gtf.gz
│       ├── gencode.v38.annotation.nochr.bed
│       ├── gencode.v38.annotation.nochr.clean.bed
│       └── gencode.v38.annotation.nochr.gtf.gz
└── scripts
    ├── RNA1_environment.yml
    ├── RNA1_PRJNA437330_preprocessing_1_3.sh    
    ├── RNA1_PRJNA437330_alignment_RG_MD_2_3.sh
    ├── RNA1_PRJNA437330_featureCounts_3_3.sh
    ├── sra_PRJNA437330.sh
    ├── strandedness_PRJNA437330.sh
    └── stripping_chr_from_GTF_nochr.sh
    
```

<br>

---

## Visualization (IGV)



---
<br>

If you have reached the end of **Part II**, I congratulate you!!  
A Nextflow version of the same analysis, also in three parts, is planned.  

Go back to the top of 👉 [Part II – Preprocessing & Secondary analysis](README_Part2-3_preprocess_secanalysis_bulkrnaseq.md#part-ii--preprocessing--secondary-analysis)

Go to the main page 👉 [Bulk RNA-seq Tutorial](README.md)