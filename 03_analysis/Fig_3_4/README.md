## Fig_3_4: Data Harmonization & Prokaryotic Profiling

This directory contains the core ETL (Extract, Transform, Load) pipeline designed to standardize taxonomic profiling results. It unifies diverse output formats into a single, comprehensive dataset used for the qualitative and quantitative benchmarking (corresponding to Figures 3 and 4 in the study).

---

### Core Workflow (`main_pipeline.py`)

The `main_pipeline.py` is the central orchestration script. It performs the following steps:

- **Dynamic Adapter Loading:** Automatically identifies and imports tool-specific adapters based on the configured `TOOL_LIST`.
- **Data Extraction:** Iterates through WGS, WTS, and 16S data directories to load raw taxonomic profiles.
- **Standardization:** Converts tool-specific outputs (e.g., `"taxon/frequency"` from Taxy, or lineage strings from Sourmash) into a unified format containing N (Normal) and T (Tumor) abundances.
- **Taxonomy Mapping:** Uses `utils/ncbi_mapper.py` to map genus scientific names to unique NCBI TaxIDs.
- **Aggregation:** Merges all processed data into a final master file (`results/benchmark_analysis.csv`) for downstream statistical analysis.

---

### Subdirectories & Utilities

#### `adapters/`

Contains tool-specific interface scripts (e.g., `kraken2_adapter.py`, `taxy_adapter.py`). Each adapter is responsible for:

- Parsing the specific output format of a bioinformatics tool.
- Cleaning genus names (removing prefixes like `g__`, handling unclassified labels).
- Aligning paired samples (Normal vs. Tumor).

#### `utils/`

Shared helper libraries ensuring consistent data processing:

- **`ncbi_mapper.py`**: A taxonomy mapping module. It loads NCBI `nodes.dmp` and `names.dmp` to build a local index and converts genus scientific names to NCBI TaxIDs.
- **`taxid_collapse_utils.py`**: Provides functions to collapse and aggregate taxonomic features based on resolved TaxIDs (TaxIDs normalized via NCBI `merged.dmp`), ensuring data consistency after mapping.

---

### Configuration

- **Database:** Requires NCBI taxonomy dump files (`nodes.dmp`, `names.dmp`) located in the `db/` directory.
- **Input:** Expects a structured data directory containing subfolders for WGS, WTS, and 16S data.

---

### Recommended Project Structure

```text
microbiome-benchmark/
├── adapters/            # Stores tool-specific adapter scripts (e.g., tool_adapter.py)
├── utils/               # Contains utility scripts (ncbi_mapper.py, taxid_collapse_utils.py)
├── data/                # Stores raw sequencing analysis results (WGS, WTS, 16S)
├── db/                  # Stores NCBI taxonomy database files (nodes.dmp, names.dmp, merged.dmp, delnodes.dmp)
├── results/             # Directory for final output results
└── main_pipeline.py     # Main pipeline execution script
