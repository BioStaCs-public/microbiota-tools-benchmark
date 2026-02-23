#!/bin/bash

# ====================================================
# Description: Unified preprocessing pipeline for WGS, WTS, and 16S rRNA data
# Tool: fastp (v0.23.4)
# Parameters: Default (Auto-adapter detection, Q15, N5, L15)
# ====================================================

# --- 1. Set Base Paths (Please modify to your actual paths) ---
# Input directory containing subfolders: WGS, WTS, 16sRNA
BASE_INPUT_DIR="/path/to/raw_sequencing_data/Level1"

# Output base directory
BASE_OUTPUT_DIR="/path/to/processed_data/fastp"

# --- 2. Define Data Types to Process ---
# Unified list for all three modalities
DATA_TYPES_TO_PROCESS=("WGS" "WTS" "16sRNA")

# --- 3. Parallel Processing Configuration ---
# Adjust MAX_JOBS based on available CPU threads.
# Suggestion: Total Cores / 6 (approx fastp usage)
MAX_JOBS=20

echo "Starting unified processing pipeline... (Max parallel jobs: ${MAX_JOBS})"

# Loop through each data type
for data_type in "${DATA_TYPES_TO_PROCESS[@]}"
do
    INPUT_DIR="${BASE_INPUT_DIR}/${data_type}"
    OUTPUT_DIR="${BASE_OUTPUT_DIR}/${data_type}"

    mkdir -p "${OUTPUT_DIR}"

    echo "===================================================="
    echo "Processing Modality: ${data_type}"
    echo "Input: ${INPUT_DIR}"
    echo "Output: ${OUTPUT_DIR}"
    echo "===================================================="

    if [ ! -d "${INPUT_DIR}" ]; then
        echo "Warning: Directory ${INPUT_DIR} not found, skipping..."
        continue
    fi

    # Find R1 files (Assuming standard naming convention)
    find "${INPUT_DIR}" -name "*.R1.fq.gz" | while read r1_file
    do
        # --- Job Queue Control ---
        # Ensure we don't exceed MAX_JOBS
        while [ $(jobs -p | wc -l) -ge ${MAX_JOBS} ]
        do
            wait -n
        done

        # --- Submit Job to Background ---
        {
            # Deduce R2 file and Sample Name
            r2_file=$(echo "${r1_file}" | sed 's/\.R1.fq.gz$/.R2.fq.gz/')
            base_name=$(basename "${r1_file}")
            sample_name=$(echo "${base_name}" | sed 's/\.R1.fq.gz$//')
            
            # Validation
            if [ ! -f "${r2_file}" ]; then
                echo "Error: R2 file not found for ${sample_name}, skipping..."
                exit 1 
            fi

            # Check if already done
            EXPECTED_HTML_FILE="${OUTPUT_DIR}/${sample_name}.fastp.html"
            if [ -f "${EXPECTED_HTML_FILE}" ]; then
                echo "Skipping ${sample_name} (already processed)."
                exit 0
            fi

            echo "[START] ${sample_name} (${data_type})"
            start_time=$(date +%s)
            LOG_FILE="${OUTPUT_DIR}/${sample_name}.log"

            # Execute fastp with default parameters
            fastp -i "${r1_file}" \
                  -I "${r2_file}" \
                  -o "${OUTPUT_DIR}/${sample_name}.R1.clean.fq.gz" \
                  -O "${OUTPUT_DIR}/${sample_name}.R2.clean.fq.gz" \
                  -h "${OUTPUT_DIR}/${sample_name}.fastp.html" \
                  -j "${OUTPUT_DIR}/${sample_name}.fastp.json" > "${LOG_FILE}" 2>&1
            
            exit_code=$?
            end_time=$(date +%s)
            duration=$((end_time - start_time))

            if [ $exit_code -ne 0 ]; then
                 echo "[FAIL] ${sample_name} failed. Check ${LOG_FILE}"
                 exit 1
            else
                 echo "Processing completed: ${duration} seconds" >> "${LOG_FILE}"
                 echo "[DONE] ${sample_name} (${duration}s)"
            fi

        } & # Put task in background

    done 

    # Wait for all jobs of the current data type to finish before moving to the next
    echo "Waiting for remaining tasks in ${data_type}..."
    wait
    echo "Finished processing ${data_type}."

done

echo "All modalities processed successfully."