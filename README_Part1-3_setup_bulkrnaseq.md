# Part I – Setup & data preparation

## Table of Contents

- [Introduction](#introduction)
- [Creating the computing environment for bulk RNA-seq analysis](#creating-the-computing-environment-for-bulk-rna-seq-analysis)  
    - [I. Create a folder structure](#i-create-a-folder-structure)  
    - [II. Find & download paired-end RNA-seq datasets](#ii-find--download-paired-end-rna-seq-datasets)  
    - [III. Download a pre-built HISAT2 genome index](#iii-download-a-pre-built-hisat2-genome-index)  
    - [IV. Create a Conda environment](#iv-create-a-conda-environment)  
    - [V. Create a BED12 file](#v-create-a-bed12-file)  
    - [VI. Final folder structure: before starting bulk RNA-seq analysis](#vi-final-folder-structure-before-starting-bulk-rna-seq-analysis)

## Introduction

Analysing transcriptomic datasets independently can be quite difficult if you don't have the proper guidance and, importantly, enough patience, time, and computational resources. At the end, you would have to send your datasets to an external bioinformatician or try other options all of which may involve additional costs. This is the logical solution when the statistics, tables and plots are urgently needed for the submission of scientific manuscripts, reports or when preparing seminars.  
The purpose of this tutorial is to show that you can independently analyse your data using a personal computer (e.g., laptop) or workstation, which has limited computational resources.  
For the sake of learning, how to analyse your RNA-seq datasets, ideally, you should have some basic knowledge on command line, bash scripting, R programming, and python. However, if you don't have it, don't worry, **learn by doing!**

I would strongly suggest the following tutorials, so that you train yourself in these topics.
  
- [Learn Mac Terminal Basics - macmostvideo - YouTube](https://www.youtube.com/watch?v=ZkoEHvG3GI8)   
- [Command Line Basics for Beginners - Full Course - freeCodeCamp.org - YouTube](https://www.youtube.com/watch?v=mABpAI-pCw0)    
- [MASTERING Command Prompt Basics! | Tutorial (for Windows) - Skill Foundry - YouTube](https://www.youtube.com/watch?v=QBWX_4ho8D4)   
- [Bash Scripting Tutorial for Beginners  - TechWorld with Nana - YouTube](https://www.youtube.com/watch?v=PNhq_4d-5ek)   
- [Bash Scripting Tutorial for Beginners  - freeCodeCamp.org - YouTube](https://www.youtube.com/watch?v=PNhq_4d-5ek)   
- [How To Write Bash Scripts In Linux - Complete Guide - YouTube](https://www.youtube.com/watch?v=2733cRPudvI&list=PLT98CRl2KxKGj-VKtApD8-zCqSaN2mD4w)  


Optional, but highly recommended too:   
  
- [R programming in one hour - a crash course for beginners - R Programming 101 - YouTube](https://www.youtube.com/watch?v=eR-XRSKsuR4&t=176s)   
- [Python Full Course for Beginners - Programming with Mosh - YouTube](https://www.youtube.com/watch?v=K5KVEU3aaeQ)   

<br> 

> [!NOTE]  
> This guide was developed and tested on macOS running on Intel processors. Users on Apple Silicon (M1/M2/…/M5) or Linux systems may need to adapt certain steps.
  
<br> 

> [!IMPORTANT]
> **Conda prerequisites:**   
> This guide assumes that Miniconda3 is already installed on your computer. If not, please consult the official [documentation](https://docs.conda.io/projects/conda/en/stable/index.html) or watch this [YouTube](https://www.youtube.com/watch?v=hDGSZMLS5F4&t=67s) video.  
> When Miniconda is already installed, you should see the `(base)` environment activated in your Terminal.
  
<br>    

> [!IMPORTANT]
> **For Windows Users**: This tutorial relies on a Linux environment. If you are using Windows, the recommended approach is to install **Windows Subsystem for Linux (WSL2) with Ubuntu** to follow along with this tutorial. Once you open the WSL2 Ubuntu terminal on Windows, all steps from installing Miniconda (**Linux version**), creating conda environments, to running the bash scripts and Nextflow pipelines, must be performed within your WSL2 Ubuntu terminal.  
>  
> **Do not install the Windows version of Miniconda inside WSL2**. Install the **Linux version** of Miniconda directly within the WSL2 Ubuntu environment.
>  
>  WSL2 provides a genuine Linux environment inside Windows, ensuring compatibility with Conda, Bash scripts, bioinformatics software, and Nextflow workflows used throughout this tutorial.  
>
> Please watch this [YouTube](https://www.youtube.com/watch?v=1XuoUlaIEFo) video to learn how to install **WSL2** and **Linux Ubuntu** on your Windows.
>  
> Alternatives such as **Git Bash** or **Cygwin** may work for some basic commands, but **they are not recommended** for running the complete pipelines described in this tutorial.  
>  
> Once you have completed the **WSL2** and **Ubuntu** installation, you can continue following this tutorial. This means, when you open the **WSL2 Ubuntu terminal** on Windows, all steps—from installing Miniconda (**Linux version**), creating conda environments, to running the bash scripts and Nextflow pipelines must be performed within your **WSL2 Ubuntu terminal**.  
>  
> **For Windows 7 or 8 users**: Upgrading to Windows 10 (version 2004, Build 19041 or higher, Home or Pro) or Windows 11 is strongly recommended to use **WSL2**. The upgrade is free, and you will need a valid Windows license key for activation. Please also ensure your system meets the minimum hardware requirements.  

<br>  
  
Before starting, I would also recommend you to read the [Part I - Preparation & setup -  Introduction](https://github.com/bioinfo-frano/NGS_Workflow_Tutorial/blob/main/README_Part1-3_setup.md), where you can read a bit more about cloud computing alternatives and on what **FASTQ** files are.

With that foundational knowledge in mind, let's now set up our local environment for the actual analysis.  
  
From all analyses in this tutorial, the **alignment** is the most **computationally demanding** step. Therefore, since we are limited in terms of computational power, this tutorial will provide pipelines for the analysis of small numbers of RNA datasets that can be processed comfortably on standard workstations or laptops. Later on, when working in **R**, it will be possible to expand the number of RNA datasets by directly downloading raw counts, skipping all the preprocessing and alignment steps. Let's start.


## Creating the computing environment for bulk RNA-seq analysis

I.	Create a folder structure  

II.	Find & download paired-end RNA-seq datasets from a published scientific paper  

III. Download pre-built HISAT2 genome indexes (e.g., *Homo sapiens* GRCh38/hg38)  

IV.	Create conda environment `RNA1`  

V. Create a BED12 file   
  
---

## I. Create a folder structure  

All FASTQ files, reference genome indexes and scripts should be organised into specific folders. Below is a recommended folder structure:

```bash
Bulk_rnaseq/
├── data
├── reference
│   └── intervals
└── scripts
```

Multiple samples can be processed by creating one directory per SRA accession under `data/`.

In Terminal, create all directories at once:

```bash
mkdir -p Bulk_rnaseq/{data,scripts,reference/intervals}  
```
<br>
  
---

## II. Find & download paired-end RNA-seq datasets 

### 1. Finding a bulk RNA-seq dataset in PubMed

- **PubMed keywords**: dendritic cells, Salmonella, invasive, evasion, T cells
- **Title**: Invasive Salmonella exploits divergent immune evasion strategies in infected and bystander dendritic cell subsets
- [DOI: 10.1038/s41467-018-07329-0](https://www.nature.com/articles/s41467-018-07329-0)

![Figure 1: Finding a scientific paper with bulk RNA-seq samples](images/finding_dataset_pubmed1.png)  


- **Scientific question/hypothesis**: DCs differentially respond to genetically similar *S. typhimurium* strains
- **Scientific goal**: to survey the transcriptome of DCs challenged with invasive or non-invasive Salmonella
- **Method**: scRNA-seq complemented by bulk RNA-seq for population-level transcriptional profiling
- **Conclusion**: "… these observations contribute to a better understanding of the pathogenesis and dissemination of invasive Salmonelosis"
- **Data availability**: Gene Expression Omnibus (GEO): 
  - GEO accession: [**GSE111546**](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE111546)
  - BioProject: [**PRJNA437330**](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA437330)  
  

### 2. Select the datasets

2.1. Go to GEO accession: [**GSE111546**](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE111546)  
  
  
2.2. Click on **GSE111545** <br>  
![GEO. Choose "bulk RNA-seq" option](images/geo_bulkrnaseq_salmo1.png)   
   

2.3. Scroll down and click on BioProject:	**PRJNA437330**  

2.4. Now, you'll be sent to NCBI - BioProject **PRJNA437330**.  
Scroll down and click on **SRA Experiments** as shown below:
<br>

![**BioProject - SRA Experiments**](images/bioproject_sra_1.png)  
   
2.5. You are in SRA. All samples from BioProject **PRJNA437330** are gathered here. 

Click on any link.  
  
<br>

![**BioProject - SRA Experiments**](images/bioproject_sra_2.png)  

<br>  

2.6. Click on "**All runs**".  
<br>  

![**BioProject - SRA Experiments**](images/bioproject_sra_3.png)  

<br>  

This will send you to the **SRA Run Selector**, BioProject **PRJNA437330**.  
  
<br>  
  
2.7. Select and note down the these SRA Runs (datasets):  
- `SRR6815993` (status: Uninfected; time: 6h)   
- `SRR6816017` (status: Infected  ; time: 6h)   
<br>  

![**SRA Run Selector**](images/geo_bulkrnaseq_sraselector_salmo3.png)   

<br>  

These samples will be used for preprocessing and secondary analysis.  

<br>  
  
> [!NOTE]  
> An SRA "Run"" will be sometimes called just simply "**sample**" or "**dataset**, which is a folder containing the paired-ends R1 and R2 **FASTQ** files.


### 3. Create a Bash script to download the samples using **SRA Toolkit**
  
3.1. Go to Terminal, navigate to `Bulk_rnaseq/scripts`  

3.2. Create the file `sra_PRJNA437330.sh`. You can create this file using:
  - `nano` or `vim` 
  - `touch`
  - any script/text editor (e.g. Atom, Sublime)

3.3. Grant execute permissions:

```bash
cd Bulk_rnaseq/scripts
touch sra_PRJNA437330.sh
chmod u+x sra_PRJNA437330.sh
```
  
3.4. Activate conda `sra`.  

```bash
conda activate sra
```
You should see `(sra)` appear followed by the user name and directory.  

<br> 

> [!IMPORTANT]  
> If you don't have installed the conda environment `sra`, which contains the SRA Toolkit and other dependencies,  
then follow instructions right here 👉 [Part I - Preparation & setup - Find & download small-sized FASTQ datasets for cancer gene panels](https://github.com/bioinfo-frano/NGS_Workflow_Tutorial/blob/main/README_Part1-3_setup.md)

<br> 

3.5. Open `sra_PRJNA437330.sh` and copy/paste the bash script here below, which includes in this order:

- prefetch  
- vdb-validate  
- fasterq-dump  

```bash
#!/bin/bash

set -euo pipefail

#~ # ###########
#~ # PATHS
#~ # ###########

TRANSCRIPTOMICS="$1"		                # This is, e.g. ~/path/to/Bulk_rnaseq/, which should be given to ./sra_PRJNA437330.sh
DATA_DIR="$TRANSCRIPTOMICS/data"
PROJECT_NAME="PRJNA437330"              # Project's name: PRJNA307199
PROJECT_DIR="$DATA_DIR/$PROJECT_NAME"   # e.g. ~/path/to/Bulk_rnaseq/data/PRJNA437330

#~ # ######################################
#~ # SRA Toolkit + FASTQ files compression
#~ # ######################################

echo
echo "============ PROJECT: $PROJECT_NAME ============"
echo

mkdir -p "$PROJECT_DIR"

DATASETS=(SRR6815993 SRR6816017)

for SAMPLE in "${SAMPLES[@]}"; do
  
  FASTQ_DIR="$PROJECT_DIR/$SAMPLE/raw_fastq"
  mkdir -p "$FASTQ_DIR"
  
  echo "Processing dataset: $SAMPLE"
  echo "Downloading '$SAMPLE' with prefetch..."
  
  prefetch --transport http \
           --max-size 100G \
           --progress \
           --verify yes \
           -O "$PROJECT_DIR/$SAMPLE" "$SAMPLE"
  
  echo
  echo "Validating integrity of dataset: $SAMPLE"
  vdb-validate "$PROJECT_DIR/$SAMPLE/$SAMPLE" || { echo "Validation failed for $SAMPLE"; exit 1; }

  echo "Validation passed"
  echo
  
  echo "Converting $SAMPLE from SRA to FASTQ..."

  fasterq-dump "$PROJECT_DIR/$SAMPLE/$SAMPLE" \
  --split-files \
  --threads 12 \
  --mem 8G \
  --outdir "$FASTQ_DIR" \
  --progress
  
  echo "Conversion SRA -> FASTQ completed"

  echo
  echo "Dataset $SAMPLE downloaded successfully to $PWD"
  echo "Removing $SAMPLE"
  #~ rm -rf "$PROJECT_DIR/$SAMPLE/$SAMPLE"   # $SAMPLE.sra deleted
  echo "Compressing"
  gzip "$FASTQ_DIR"/*.fastq
  echo "Compression of $SAMPLE done!"
  gzip -t "$FASTQ_DIR"/*.fastq.gz
  echo "gzip integrity check passed"
  echo

done

```

3.6. Save and execute `sra_PRJNA437330.sh`

Navigate to `/scripts`

```bash
cd path/to/Bulk_rnaseq/scripts
```

Run the `sra_PRJNA437330.sh` passing the path right after the script's name.  
Bash takes that first piece of text `~/path/to/Bulk_rnaseq` and assigns it to `$1` (see `sra_PRJNA437330.sh` script).

```bash
./sra_PRJNA437330.sh ~/path/to/Bulk_rnaseq/
```

Expected output:  

In `Bulk_rnaseq/data`, these subfolders and dataset should appear:  

- `PRJNA437330/SRR6816017/raw_fastq/*.fastq`  
- `PRJNA437330/SRR6815993/raw_fastq/*.fastq`  
<br>
  
---

## III. Download a pre-built HISAT2 genome index  

A **pre-built HISAT2 genome index** is a ready-to-use reference file package that allows **HISAT2** to rapidly align RNA-seq reads to a reference genome.

The reference indexes consist in:  

- the DNA reference genome sequence (**GRCh38**) 
- splice-site junctions (canonical & alternative splice sites, and exon–exon junctions)
- transcript annotations (extracted from the **GENCODE** GTF) 
- organised into eight `.ht2` files
   
These `.ht2` files or indexes allow **HISAT2** to perform fast and splice-aware alignment of RNA-seq reads.  

1. **Setup directory**:

```bash
# Navigate to your project reference directory
mkdir -p ~/path/to/Bulk_rnaseq/reference/hisat2_index
cd ~/path/to/Bulk_rnaseq/reference/hisat2_index
```

2. **Download and extract indexes**:

Go to: <http://daehwankimlab.github.io/hisat2/download/#h-sapiens>

Copy link “***genome_tran***” → grch38_tran.tar.gz

Download the HISAT2 indexes using `wget` followed by `tar` decompression

```bash
# Download the compressed index folder
wget -nc https://genome-idx.s3.amazonaws.com/hisat/grch38_tran.tar.gz

# 2. Decompress AND extract the archive
tar -zxf grch38_tran.tar.gz
```

<br>

3. **Expected output**:

```bash
Bulk_rnaseq/
├── data
│   └──PRJNA437330
│       ├── SRR6815993
│       │   └── raw_fastq
│       │       ├── SRR6815993_1.fastq.gz
│       │       └── SRR6815993_2.fastq.gz
│       └── SRR6816017
│           └── raw_fastq
│               ├── SRR6816017_1.fastq.gz
│               └── SRR6816017_2.fastq.gz
├── reference
│   ├── hisat2_index
│   │   ├── grch38_tran
│   │   │   ├── genome_tran.1.ht2
│   │   │   ├── genome_tran.2.ht2
│   │   │   ├── genome_tran.3.ht2
│   │   │   ├── genome_tran.4.ht2
│   │   │   ├── genome_tran.5.ht2
│   │   │   ├── genome_tran.6.ht2
│   │   │   ├── genome_tran.7.ht2
│   │   │   ├── genome_tran.8.ht2
│   │   │   └── make_grch38_tran.sh
│   │   └── grch38_tran.tar.gz
│   └── intervals
└── scripts
    └── sra_PRJNA437330.sh 
```

<br> 

> [!IMPORTANT]  
> In the HISAT2 website, the option **genome_tran** → `grch38_tran.tar.gz` has the reference genome + splice-site junctions + transcript annotations (exons + splice junctions). This is the recommended index for RNA‑seq, because **HISAT2** can use known splice sites to improve alignment accuracy.  
Alteratives indexes such as **genome** and **genome_snp** are used when you **don't** need splice‑aware improvements from transcript annotations and when you consider known human SNPs during alignment, respectively.  
The alternative **genome_snp_tran** is when you want both variant‑aware mapping and splice‑aware mapping. It's substantially larger and might be unnecessary for this bulk RNA-seq workflow.  
The indexes **genome_rep(above 2.2.0)** and **genome_snp_rep(above 2.2.0)** correspond to studies involving repetitive elements (TEs, LINEs, SINEs) and genome + SNPs + repeat annotations, respectively.

<br>
  
> [!WARNING]  
> Building a human HISAT2 index from scratch can take a considerable amount of time and disk space, so we use the pre-built indexes provided by the HISAT2 developers.
  
<br>

> [!IMPORTANT]  
> As above mentioned in the beginning of this chapter, the HISAT2 indexes are used for the alignment of preprocessed fastq files. Since it is unknown whether the indexes are showing the chromosomes with or without the prefix "**chr**", I would strongly advise to retrieve this information. In Terminal, activate `RNA1` environment and run this command:
>
> ```bash   
> hisat2-inspect -n /path/to/Bulk_rnaseq/reference/hisat2_index/grch38_tran/genome_tran | head -n25     
> ```   
> Output: 
>
> 1 dna:chromosome chromosome:GRCh38:1:1:248956422:1 REF  
> 10 dna:chromosome chromosome:GRCh38:10:1:133797422:1 REF  
> 11 dna:chromosome chromosome:GRCh38:11:1:135086622:1 REF  
> 12 dna:chromosome chromosome:GRCh38:12:1:133275309:1 REF  
> 13 dna:chromosome chromosome:GRCh38:13:1:114364328:1 REF  
> 14 dna:chromosome chromosome:GRCh38:14:1:107043718:1 REF  
> 15 dna:chromosome chromosome:GRCh38:15:1:101991189:1 REF  
> 16 dna:chromosome chromosome:GRCh38:16:1:90338345:1 REF  
> 17 dna:chromosome chromosome:GRCh38:17:1:83257441:1 REF  
> 18 dna:chromosome chromosome:GRCh38:18:1:80373285:1 REF  
> 19 dna:chromosome chromosome:GRCh38:19:1:58617616:1 REF  
> 2 dna:chromosome chromosome:GRCh38:2:1:242193529:1 REF  
> 20 dna:chromosome chromosome:GRCh38:20:1:64444167:1 REF  
> 21 dna:chromosome chromosome:GRCh38:21:1:46709983:1 REF  
> 22 dna:chromosome chromosome:GRCh38:22:1:50818468:1 REF  
> 3 dna:chromosome chromosome:GRCh38:3:1:198295559:1 REF  
> 4 dna:chromosome chromosome:GRCh38:4:1:190214555:1 REF  
> 5 dna:chromosome chromosome:GRCh38:5:1:181538259:1 REF  
> 6 dna:chromosome chromosome:GRCh38:6:1:170805979:1 REF  
> 7 dna:chromosome chromosome:GRCh38:7:1:159345973:1 REF  
> 8 dna:chromosome chromosome:GRCh38:8:1:145138636:1 REF  
> 9 dna:chromosome chromosome:GRCh38:9:1:138394717:1 REF  
> MT dna:chromosome chromosome:GRCh38:MT:1:16569:1 REF  
> X dna:chromosome chromosome:GRCh38:X:1:156040895:1 REF  
> Y dna:chromosome chromosome:GRCh38:Y:2781480:56887902:1 REF  
>
> There's no presence of "**chr**" prefix on column 1. Chromosomes are displayed as numbers and mitochondrial chromosome is represented as "MT".  
> Conclusion: the HISAT2 indexes don't have "chr" prefixes.
  
---

## IV. Create the `RNA1` Conda environment

### 1. Create a `.yml` file with all dependencies for conda `RNA1` environment. Use `touch` or script/text editor  

1.1. Navigate to the path: `~/Bulk_rnaseq/scripts`
<br>  
1.2. Create the `.yml` file as: `RNA1_environment.yml`
<br>  
1.3. Copy/paste the script here below into the `.yml` file. Then, save it.

```yml
name: RNA1

channels:
  - conda-forge
  - bioconda
  - defaults

dependencies:
  - python=3.11
  
  # Pipeline engine
  - nextflow=25.10.4

  # QC
  - fastqc=0.12.1
  - multiqc=1.28

  # Trimming
  - cutadapt=5.2

  # Alignment
  - star=2.7.11b
  - hisat2=2.2.1
  - samtools=1.22.1
  
  # Duplicate marking
  - picard=3.4.0

  # Quantification
  - subread=2.1.1
  - salmon=1.10.3
  - kallisto=0.51.1
  
  # BED12 file generation
  - ucsc-gtftogenepred
  - ucsc-genepredtobed
  - rseqc
  - bedops

  # Annotation
  - gffread=0.12.7
  - biopython=1.85

  # Utilities
  - pigz
  - pbzip2
  - wget
  - curl
```

### 2. Create `RNA1` environment

2.1. Activate `base` Conda environment   
2.1. Navigate to `~/path/to/Bulk_rnaseq/scripts`  
2.2. Run `conda env create` using the `.yml`:  

```bash
# Navigate to:
cd ~/path/to/Bulk_rnaseq/scripts
# Create RNA1 env using the .yml
conda env create -f RNA1_environment.yml
```

**Expected output**:

```bash
Downloading and Extracting Packages:
                                                                                                                                                                                     
Preparing transaction: done                      
Verifying transaction: done                                
Executing transaction: done     
#                           
# To activate this environment, use                                    
#            
#     $ conda activate RNA1       
#                       
# To deactivate an active environment, use        
#                     
#     $ conda deactivate  
```

### 3. Verify `RNA1`

3.1. Activate `RNA1`, check the list of dependencies and verify (some) installations

```bash
conda activate RNA1

conda list

# Verify installations
fastqc --version
multiqc --version
cutadapt --version
STAR --version
hisat2 --version
samtools --version
featureCounts -v
infer_experiment.py --help   # from rseqc
gtfToGenePred                # from ucsc-gtftogenepred
genePredToBed                # from ucsc-genepredtobed
```

<br>  

---

## V. Create a BED12 file

A **BED12** file is a 12-column tab-delimited annotation file required by **RSeQC** (`infer_experiment.py`) to determine library **strandedness** of the samples. Once strandedness has been identified, the appropriate parameter can be supplied to `featureCounts` during read quantification for the generation of the **raw count matrix**.  
  
The **BED12** file derives from the `gencode.v38.annotation.gtf.gz` GTF file.

### 1. Downloading the **GTF** file

1.1. Navigate to `~/path/to/Bulk_rnaseq/reference/intervals`

1.2. Go to [**GENCODE**](https://www.gencodegenes.org/human/release_38.html) website  
  
1.3. Find the GTF  

- Regions: **CHR** → **This is the main annotation file for most users**  
- On **Download**, copy the **GTF** link (by right-clicking).  

1.4. Download GTF file using `wget`  

```bash
# Go to:
cd ~/path/to/Bulk_rnaseq/reference/intervals
# Download GTF
wget https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_38/gencode.v38.annotation.gtf.gz
```

### 2. Create the **BED12** file

2.1. In `RNA1` environment and in `~/path/to/Bulk_rnaseq/reference/intervals`, run:

```bash
gtfToGenePred gencode.v38.annotation.gtf.gz gencode.v38.annotation.genepred
genePredToBed gencode.v38.annotation.genepred gencode.v38.annotation.bed
```

**Expected output**: `~/path/to/Bulk_rnaseq/reference/intervals/gencode.v38.annotation.bed`

2.2. Verify **BED12** file  

```bash
head -2 gencode.v38.annotation.bed

grep "chrM" gencode.v38.annotation.bed | head -2
grep "chrY" gencode.v38.annotation.bed | head -1
grep "chrX" gencode.v38.annotation.bed | head -1
```

**Expected output**:

```bash
chr1	11868	14409	ENST00000456328.2	0	+	14409	14409	0	3	359,109,1189,	0,744,1352,
chr1	12009	13670	ENST00000450305.2	0	+	13670	13670	0	6	48,49,85,78,154,218,	0,169,603,965,1211,1443,

chrM	576	647	ENST00000387314.1	0	+	647	647	0	1	71,	0,
chrM	647	1601	ENST00000389680.2	0	+	1601	1601	0	1	954,	0,
chrY	253742	255091	ENST00000431238.7_PAR_Y	0	+	255091	255091	0	2	104,155,	0,1194,
chrX	253742	255091	ENST00000431238.7	0	+	255091	255091	0	2	104,155,	0,1194,
```

<br>

> [!IMPORTANT]  
> It's advisable to have two versions of the **BED12** file: one with and the other without the prefix "**chr**". This is because the chromosome naming must match between the HISAT2 alignment `.bam` and the annotation `.bed` files, when determining the strandedness of `.bam` files . Also, the "chrM", "chrX" and "chrY" should change to "MT", "X" and "Y", respectively.  

<br> 

### 3. Create a **BED12** file without the prefix "**chr**" and replaced "**chrM**" to "**MT**"

3.1. Use `sed` command: replace ‘chrM’ to ‘MT’ and strip ‘chr’

```bash
sed -E 's/^chrM/MT/; s/^chr//' gencode.v38.annotation.bed > gencode.v38.annotation.nochr.bed
```

3.2. Verify the new BED12 `gencode.v38.annotation.nochr.bed`  

```bash
head -2 gencode.v38.annotation.nochr.bed
grep "^MT" gencode.v38.annotation.nochr.bed | head -2
grep "^Y" gencode.v38.annotation.nochr.bed | head -1
```

**Expected output**:

```bash
1	11868	14409	ENST00000456328.2	0	+	14409	14409	0	3	359,109,1189,	0,744,1352,
1	12009	13670	ENST00000450305.2	0	+	13670	13670	0	6	48,49,85,78,154,218,	0,169,603,965,1211,1443,
MT	576	647	ENST00000387314.1	0	+	647	647	0	1	71,	0,
MT	647	1601	ENST00000389680.2	0	+	1601	1601	0	1	954,	0,
Y	253742	255091	ENST00000431238.7_PAR_Y	0	+	255091	255091	0	2	104,155,	0,1194,
X	253742	255091	ENST00000431238.7	0	+	255091	255091	0	2	104,155,	0,1194,
```

<br> 

> [!NOTE]  
> The **BED12** file will be used later in **Part II** of the tutorial to determine library strandedness before read quantification.  

<br>

### 4. Verify whether **BED12** file has empty lines (rows)

For some bioinformatic tools, the presence of empty lines in the **BED12** file might stop any analysis.

4.1. Count the number of empty lines

```bash
grep -c '^$' gencode.v38.annotation.nochr.bed
```
Output: 

```bash
1
```
**There's exactly 1 empty line**  
  
4.2. Find where this empty line is

```bash
grep -n '^$' gencode.v38.annotation.nochr.bed
```

Output:

```bash
237013:
```
**The line 237013 is the empty one**  
  
4.3. Remove the empty line and save it as clean **BED12**

```bash
sed '/^$/d' gencode.v38.annotation.nochr.bed > gencode.v38.annotation.nochr.clean.bed
```

4.4. Verify

```bash
grep -c '^$' gencode.v38.annotation.nochr.clean.bed
```

Output: 

```bash
0
```
**There's no empty line**  

<br>  

---

## VI. Final folder structure: before starting bulk RNA-seq analysis

```bash
Bulk_rnaseq/
├── data
│   └──PRJNA437330
│       ├── SRR6815993
│       │   └── raw_fastq
│       │       ├── SRR6815993_1.fastq.gz
│       │       └── SRR6815993_2.fastq.gz
│       └── SRR6816017
│           └── raw_fastq
│               ├── SRR6816017_1.fastq.gz
│               └── SRR6816017_2.fastq.gz
├── reference
│   ├── hisat2_index
│   │   ├── grch38_tran
│   │   │   ├── genome_tran.1.ht2
│   │   │   ├── genome_tran.2.ht2
│   │   │   ├── genome_tran.3.ht2
│   │   │   ├── genome_tran.4.ht2
│   │   │   ├── genome_tran.5.ht2
│   │   │   ├── genome_tran.6.ht2
│   │   │   ├── genome_tran.7.ht2
│   │   │   ├── genome_tran.8.ht2
│   │   │   └── make_grch38_tran.sh
│   │   └── grch38_tran.tar.gz
│   └── intervals
│       ├── gencode.v38.annotation.gtf.gz
│       ├── gencode.v38.annotation.bed
│       ├── gencode.v38.annotation.nochr.bed
│       └── gencode.v38.annotation.nochr.clean.bed
└── scripts
    └── sra_PRJNA437330.sh 
```





---

Congratulations if you have reached the end of **PART I** ! 🤓 👍🏾  

Continue to the 👉 [Part II – Preprocessing & Secondary analysis](README_Part2-3_preprocess_secanalysis_bulkrnaseq.md#part-ii--preprocessing--secondary-analysis), where you'll start with the quality control (QC), trimming and filtering of reads followed by alignment analysis till the generation of raw counts tables. For this, bash and nextflow scripting will be used and explained step-by-step.

Go back to the top of 👉 [Part I – Setup & data preparation](README_Part1-3_setup_bulkrnaseq.md#part-i--setup--data-preparation)  

Go to the main page 👉 [Bulk RNA-seq Tutorial](README.md)