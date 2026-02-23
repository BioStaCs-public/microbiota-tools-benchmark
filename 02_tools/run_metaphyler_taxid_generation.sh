#!/bin/bash

# ==============================================================================
# Script Name: run_metaphyler_taxid_generation.sh
# Description: Batch processing to generate TaxID-based abundance profiles.
#              Input:  *.classification files (from MetaPhyler output).
#              Output: TaxID-based .genus.taxprof files.
# Tool: taxprof (MetaPhyler utility)
# Note: This script runs taxprof to generate profiles specifically for TaxID mapping.
# ==============================================================================

# --- 1. System Configuration ---

# Path to the 'taxprof' binary
# Ensure this points to the correct version provided with MetaPhyler
TAXPROF_BIN="/path/to/MetaPhylerV1.25/taxprof"

# Classification Confidence Threshold (Default: 0.9)
THRESHOLD="0.9"

# Input/Output Directories
# Input: Directory containing .classification files
BASE_INPUT_DIR="/path/to/processed_data/MetaPhyler"

# Output: Directory to store TaxID-based profiles
# The script will create subdirectories: taxprof_taxid/
BASE_OUTPUT_DIR="/path/to/processed_data/MetaPhyler/taxid_profiles"

# ==============================================================================

run_taxid_generation () {
  local DTYPE="$1"
  
  local IN_DIR="${BASE_INPUT_DIR}/${DTYPE}"
  local OUT_DIR="${BASE_OUTPUT_DIR}/${DTYPE}"
  local LOG_FILE="${OUT_DIR}/generation_summary.tsv"

  if [[ ! -d "${IN_DIR}" ]]; then
    echo "[WARN] Input directory not found: ${IN_DIR}"
    return 0
  fi

  # Create output directory
  mkdir -p "${OUT_DIR}"
  
  echo "============================================================"
  echo "[INFO] Processing ${DTYPE}"
  echo "       Input:  ${IN_DIR}"
  echo "       Output: ${OUT_DIR}"
  echo "============================================================"

  # Initialize Summary Log
  echo -e "Sample\tClassification_File\tOutput_File\tStatus\tMessage" > "${LOG_FILE}"

  # Find classification files (recursively or flat, depending on your structure)
  # Here assuming standard structure: sample_id/*.classification OR flat *.classification
  find "${IN_DIR}" -name "*.classification" | while read cls_file; do
    
    # 1. Parse Sample Name
    filename=$(basename "${cls_file}")
    sample_name=${filename%".classification"}
    
    # 2. Define Output Paths
    # We create a specific folder for TaxID outputs to avoid overwriting name-based ones
    sample_out_dir="${OUT_DIR}/${sample_name}"
    mkdir -p "${sample_out_dir}"
    
    out_prefix="${sample_out_dir}/${sample_name}"
    genus_out="${sample_out_dir}/${sample_name}.genus.taxprof"

    # 3. Check if already exists (Resume capability)
    if [[ -s "${genus_out}" ]]; then
      echo -e "${sample_name}\t${cls_file}\t${genus_out}\tSKIP\tAlready Exists" >> "${LOG_FILE}"
      continue
    fi

    # 4. Check if classification is valid
    if [[ ! -s "${cls_file}" ]]; then
      echo -e "${sample_name}\t${cls_file}\t${genus_out}\tSKIP\tEmpty Classification" >> "${LOG_FILE}"
      continue
    fi

    # 5. Run taxprof
    # Cmd: taxprof <threshold> <classification_file> <output_prefix>
    # Note: 'taxprof' automatically appends suffixes like .genus.taxprof
    
    echo "  [EXEC] Generating TaxID profile for ${sample_name}..."
    
    set +e
    "${TAXPROF_BIN}" "${THRESHOLD}" "${cls_file}" "${out_prefix}" > /dev/null 2>&1
    exit_code=$?
    set -e

    # 6. Validate Output
    if [[ ${exit_code} -eq 0 ]] && [[ -s "${genus_out}" ]]; then
      echo -e "${sample_name}\t${cls_file}\t${genus_out}\tSUCCESS\tGenerated" >> "${LOG_FILE}"
    else
      echo -e "${sample_name}\t${cls_file}\t${genus_out}\tFAILED\tExit Code ${exit_code}" >> "${LOG_FILE}"
    fi

  done

  echo "[DONE] Summary log saved to: ${LOG_FILE}"
  echo ""
}

# --- Main Execution ---

# Check tool existence
if [[ ! -x "${TAXPROF_BIN}" ]]; then
  echo "[ERROR] taxprof binary not found or not executable: ${TAXPROF_BIN}"
  exit 1
fi

# Run for both modalities
run_taxid_generation "WGS"
run_taxid_generation "WTS"

echo "============================================================"
echo "[FINISHED] TaxID generation pipeline completed."
echo "============================================================"