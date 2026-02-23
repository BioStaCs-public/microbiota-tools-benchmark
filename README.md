# Tumor Microbiota Profiling Benchmark (Code & Workflows)

This repository contains the scripts and workflows used for the benchmarking study on microbiota data processing.

The repository is organized into three main sections corresponding to the analysis workflow: **Preprocessing**, **Taxonomic Profiling (Tools)**, and **Downstream Analysis**.

---

## Directory Structure

```text
.
├── 01_preprocess/      # Scripts for QC, Host removal, and Vector removal
├── 02_tools/           # Execution scripts for various taxonomic classifiers
└── 03_analysis/        # Scripts for statistical analysis
    ├── Fig_2/          # Pipeline statistics and microbial count changes
    ├── Fig_3_4/        # Qualitative and quantitative prokaryotic analysis
    └── Fig_5/          # Resource monitoring statistics
````

---

## 01_preprocess

This directory contains shell scripts for the initial processing of raw sequencing data. The workflow includes quality control, host decontamination, and the specific removal of vector contaminants.

* **run_fastp_all_modalities.sh**: Performs quality control and adapter trimming on raw reads using fastp.
* **run_host_removal.sh**: Aligns reads to the host genome (e.g., Human) to remove host contamination.
* **run_vector_removal.sh**: The core step of this study; removes reads aligned to vector sequences.

---

## 02_tools

This directory contains Python scripts (`.py`) and wrappers used to run various taxonomic classification and profiling tools.

> **Note:** These scripts are designed to process both pre-vector removal and post-vector removal datasets using identical parameters to ensure a fair comparison.

---

## 03_analysis

This directory contains scripts for statistical analysis and data aggregation underlying the figures in the study.

### Fig_2: Pipeline Statistics & Reads Impact

Focuses on the statistical changes in data volume throughout the preprocessing steps.

* **collect_pipeline_stats.py**: Aggregates read counts at each stage (Raw -> After QC -> Host Removed -> Vector Removed).
* **collect_genus_counts.py**: Compares microbial genus counts before and after vector removal.
* **config.yaml.txt**: Configuration file used for the analysis environment.

### Fig_3_4: Prokaryotic Qualitative & Quantitative Analysis

Performs qualitative (presence/absence) and quantitative (abundance/correlation) assessments of prokaryotic microorganisms after vector cleaning.

### Fig_5: Resource Monitoring

Contains scripts for benchmarking the computational efficiency of the tools.

Analyzes system resource usage (time, Peak RAM) for each tool when processing the clean datasets.

