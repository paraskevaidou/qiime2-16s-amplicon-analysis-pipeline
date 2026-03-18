# QIIME2 Amplicon Pipeline (16S rRNA Analysis)

End-to-end pipeline for 16S rRNA amplicon sequencing analysis using QIIME2.
This workflow covers preprocessing, denoising, taxonomic assignment, phylogenetics, diversity analysis, differential abundance testing, and data export for downstream analysis in R.

This pipeline is based on course material from the Metagenomics module of the MSc program "Applied Bioinformatics" (AUTH/IHU).

Original scripts developed by Dr. G. Rouskas.

---

## Table of Contents

* [Overview](#overview)
* [Environment Setup](#environment-setup)
* [Pipeline Workflow](#pipeline-workflow)

  * [1. Quality Control](#1-quality-control)
  * [2. Import Data into QIIME2](#2-import-data-into-qiime2)
  * [3. Adapter & Primer Trimming (Cutadapt)](#3-adapter--primer-trimming-cutadapt)
  * [4. Denoising (DADA2)](#4-denoising-dada2)
  * [5. Taxonomic Classification (VSEARCH)](#5-taxonomic-classification-vsearch)
  * [6. Phylogenetic Tree Construction](#6-phylogenetic-tree-construction)
  * [7. Diversity Analysis](#7-diversity-analysis)
  * [8. Rarefaction Analysis](#8-rarefaction-analysis)
  * [9. Differential Abundance (ANCOM)](#9-differential-abundance-ancom)
  * [10. Export Data for Downstream Analysis (R)](#10-export-data-for-downstream-analysis-r)
* [Outputs](#outputs)
* [Notes](#notes)

---

## Overview

This pipeline processes raw sequencing data into biologically meaningful results through the following stages:

* Quality control (FastQC, MultiQC)
* Adapter and primer trimming (Cutadapt)
* Denoising and ASV generation (DADA2)
* Taxonomic classification (VSEARCH with SILVA database)
* Phylogenetic tree construction (MAFFT and FastTree)
* Diversity analysis (alpha and beta metrics)
* Differential abundance testing (ANCOM)
* Export for downstream analysis in R

### QIIME2 File Types

QIIME2 uses two primary file formats:

* `.qza` — Artifact files storing data and provenance
* `.qzv` — Visualization files with interactive results

Visualization `.qzv` files can be explored interactively using the QIIME2 viewer:
https://view.qiime2.org

---

## Environment Setup

Before running the pipeline, create and activate your own conda environment for QIIME2.

```bash
module load gcc/14.2.0 miniconda3/24.7.1
source $CONDA_PROFILE/conda.sh
```

### Create a QIIME2 environment (first time only)

```bash
conda activate mamba_env

mamba env create -n <your_environment> \
    --file https://data.qiime2.org/distro/amplicon/qiime2-amplicon-2024.10-py310-linux-conda.yml -y
```

### Activate your environment

```bash
conda activate <your_environment>
qiime info
```

---

## Pipeline Workflow

### 1. Quality Control

Before processing, evaluate sequencing quality to identify issues such as low-quality reads or adapter contamination.

```bash
module load gcc/14.2.0 fastqc/0.12.1

fastqc -t 20 *.fastq.gz -o fastqc/
```

```bash
multiqc fastqc/ -o multiqc/
```

---

### 2. Import Data into QIIME2

QIIME2 requires input data in artifact format. A manifest file links each sample to its corresponding FASTQ files.

Manifest file format:

```
sample-id    absolute-filepath                        direction
sample1      /path/to/sample1_R1.fastq.gz             forward
sample1      /path/to/sample1_R2.fastq.gz             reverse
sample2      /path/to/sample2_R1.fastq.gz             forward
sample2      /path/to/sample2_R2.fastq.gz             reverse
```

Import the data:

```bash
qiime tools import \
    --type 'SampleData[PairedEndSequencesWithQuality]' \
    --input-path manifest.tsv \
    --output-path demux.qza \
    --input-format PairedEndFastqManifestPhred33
```

Visualize read quality:

```bash
qiime demux summarize \
    --i-data demux.qza \
    --o-visualization demux.qzv
```

---

### 3. Adapter & Primer Trimming (Cutadapt)

Remove primer sequences before downstream analysis.

```bash
qiime cutadapt trim-paired \
    --i-demultiplexed-sequences demux.qza \
    --p-cores 20 \
    --o-trimmed-sequences demux_trimmed.qza \
    --verbose
```

```bash
qiime demux summarize \
    --i-data demux_trimmed.qza \
    --o-visualization demux_trimmed.qzv
```

---

### 4. Denoising (DADA2)

DADA2 corrects sequencing errors and produces Amplicon Sequence Variants (ASVs).

```bash
qiime dada2 denoise-paired \
    --i-demultiplexed-seqs demux_trimmed.qza \
    --p-trim-left-f 17 \
    --p-trim-left-r 21 \
    --p-trunc-len-f 260 \
    --p-trunc-len-r 219 \
    --p-min-overlap 12 \
    --p-chimera-method consensus \
    --p-n-threads 20 \
    --o-table dada2_table.qza \
    --o-representative-sequences dada2_seqs.qza \
    --o-denoising-stats dada2_denoising_stats.qza
```

```bash
qiime metadata tabulate \
    --m-input-file dada2_denoising_stats.qza \
    --o-visualization dada2_denoising_stats.qzv
```

---

### 5. Taxonomic Classification (VSEARCH)

Assign taxonomy to ASVs using a reference database.

```bash
qiime feature-classifier classify-consensus-vsearch \
    --i-query dada2_seqs.qza \
    --i-reference-reads silva-132-97-16s.qza \
    --i-reference-taxonomy silva-132-97-16s-taxonomy.qza \
    --p-maxaccepts 1 \
    --p-perc-identity 0.97 \
    --p-threads 20 \
    --o-classification dada2_vsearch_classification.qza \
    --o-search-results dada2_vsearch_hits.qza
```

```bash
qiime metadata tabulate \
    --m-input-file dada2_vsearch_classification.qza \
    --o-visualization dada2_vsearch_classification.qzv
```

```bash
qiime taxa barplot \
    --i-table dada2_table.qza \
    --i-taxonomy dada2_vsearch_classification.qza \
    --m-metadata-file metadata.tsv \
    --o-visualization dada2_vsearch_classification_barplots.qzv
```

---

### 6. Phylogenetic Tree Construction

Build a phylogenetic tree for diversity analysis.

```bash
qiime phylogeny align-to-tree-mafft-fasttree \
    --i-sequences dada2_seqs.qza \
    --output-dir phylogenetic_tree \
    --p-n-threads 10 \
    --verbose \
    &> phylogenetic_tree_generation.log
```

---

### 7. Diversity Analysis

Compute alpha and beta diversity metrics.

```bash
qiime diversity core-metrics-phylogenetic \
    --i-phylogeny phylogenetic_tree/rooted-tree.qza \
    --i-table dada2_table.qza \
    --p-sampling-depth 21325 \
    --output-dir core-metrics \
    --m-metadata-file metadata.tsv \
    --p-n-jobs 10 \
    --verbose \
    &> core_metrics.log
```

---

### 8. Rarefaction Analysis

Evaluate sequencing depth sufficiency.

```bash
qiime diversity alpha-rarefaction \
    --i-table dada2_table.qza \
    --i-phylogeny phylogenetic_tree/rooted-tree.qza \
    --p-max-depth 21325 \
    --o-visualization rarefaction.qzv
```

---

### 9. Differential Abundance (ANCOM)

Identify taxa that differ between groups.

```bash
qiime composition add-pseudocount \
    --i-table dada2_table.qza \
    --o-composition-table comp-feature-table.qza
```

```bash
qiime composition ancom \
    --i-table comp-feature-table.qza \
    --m-metadata-file metadata.tsv \
    --m-metadata-column group \
    --p-transform-function clr \
    --o-visualization ancom-group.qzv
```

---

### 10. Export Data for Downstream Analysis (R)

Export data for use in R tools such as phyloseq.

```bash
qiime tools export \
    --input-path dada2_table.qza \
    --output-path export/table

biom convert \
    -i export/table/feature-table.biom \
    -o export/table/feature-table.tsv \
    --to-tsv
```

```bash
qiime tools export \
    --input-path dada2_seqs.qza \
    --output-path export/rep-seqs
```

```bash
qiime tools export \
    --input-path dada2_vsearch_classification.qza \
    --output-path export/taxonomy
```

```bash
qiime tools export \
    --input-path phylogenetic_tree/rooted-tree.qza \
    --output-path export/tree
```

---

## Outputs

* Feature table (ASVs)
* Taxonomic classifications
* Phylogenetic tree
* Diversity metrics
* Differential abundance results
* Exported files for R

---

## Notes

* Trimming parameters should be based on quality plots
* Rarefaction depth should reflect minimum sequencing depth
* `.qzv` files provide interactive visualizations


