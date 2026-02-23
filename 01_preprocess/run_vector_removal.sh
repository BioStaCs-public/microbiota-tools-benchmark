#!/bin/bash

# ==============================================================================
# Script Name: run_vector_removal.sh
# Description: Screen and remove vector contamination using NCBI UniVec database.
#              Process: Input Host-Depleted BAM -> Sort -> BWA-MEM (UniVec) ->
#                       Keep Unmapped Pairs (Flag 12) -> Output Name-Sorted BAM.
# Tools: BWA (v0.7.17/19), Samtools (v1.x)
# ==============================================================================

# --- 1. System Configuration ---
# Database: NCBI UniVec (Indexed with bwa index)
VECTOR_DB="/path/to/database/UniVec/UniVec.fa"

# Base Directories
BASE_INPUT_DIR="/path/to/processed_data/host_depleted"
BASE_OUTPUT_DIR="/path/to/processed_data/vector_removed"

# Define Data Types and their specific input sub-paths/suffixes
# Format: "Type|SubDir|Suffix"
CONFIGS=(
    "WGS|WGS|.final.unmapped.namesorted.bam"
    "16sRNA|16sRNA|.final.unmapped.namesorted.bam"
    "WTS|WTS|.unmapped.bam"
)

# Parallelization
MAX_JOBS=5
THREADS_PER_JOB=10

echo "[START] Vector Removal Pipeline"

# --- 2. Main Loop ---
for config in "${CONFIGS[@]}"; do
    IFS="|" read -r dtype subdir suffix <<< "$config"
    
    INPUT_DIR="${BASE_INPUT_DIR}/${subdir}"
    OUTPUT_DIR="${BASE_OUTPUT_DIR}/${dtype}"
    LOG_DIR="${OUTPUT_DIR}/logs"
    TMP_DIR="${OUTPUT_DIR}/tmp"

    mkdir -p "${OUTPUT_DIR}" "${LOG_DIR}" "${TMP_DIR}"

    echo "========================================================"
    echo "Processing: ${dtype}"
    echo "Input: ${INPUT_DIR}"
    echo "Suffix: ${suffix}"
    echo "========================================================"

    if [ ! -d "${INPUT_DIR}" ]; then
        echo "[WARN] Directory ${INPUT_DIR} not found. Skipping."
        continue
    fi

    find "${INPUT_DIR}" -name "*${suffix}" | while read bam_file; do
        
        # Job Control
        while [ $(jobs -p | wc -l) -ge ${MAX_JOBS} ]; do
            wait -n
        done

        {
            # --- 2.1 Setup ---
            filename=$(basename "${bam_file}")
            sample_name=${filename%"$suffix"}
            
            # Temporary Files (Unique per sample to allow parallel execution)
            sample_tmp_dir="${TMP_DIR}/${sample_name}"
            mkdir -p "${sample_tmp_dir}"
            
            r1_fq="${sample_tmp_dir}/R1.fq.gz"
            r2_fq="${sample_tmp_dir}/R2.fq.gz"
            
            final_bam="${OUTPUT_DIR}/${sample_name}.vector_unmapped.PE.bam"
            log_file="${LOG_DIR}/${sample_name}.log"

            if [ -f "${final_bam}" ]; then
                echo "[SKIP] ${sample_name} already processed."
                rm -rf "${sample_tmp_dir}"
                exit 0
            fi

            echo "[PROCESSING] ${sample_name} ..."
            start_time=$(date +%s)

            # --- 2.2 Pipeline Execution ---
            # Step 1: Sort Input BAM by Name (Ensure pairs are adjacent)
            # Step 2: Convert to FASTQ
            # Step 3: Align to UniVec
            # Step 4: Filter (Flag 12: Both reads unmapped to Vector)
            # Step 5: Sort Output BAM by Name (Ready for Kaiju/etc.)
            
            (
                # 1. Sort & Extract FASTQ
                samtools sort -n -@ 2 -T "${sample_tmp_dir}/sort_in" "${bam_file}" | \
                samtools fastq -@ 2 -1 "${r1_fq}" -2 "${r2_fq}" -0 /dev/null -s /dev/null -n - 
                
                # 2. BWA MEM -> Filter -> Sort Output
                bwa mem -t "${THREADS_PER_JOB}" "${VECTOR_DB}" "${r1_fq}" "${r2_fq}" | \
                samtools view -u -f 12 - | \
                samtools sort -n -@ 2 -T "${sample_tmp_dir}/sort_out" -o "${final_bam}" -
            ) > "${log_file}" 2>&1

            exit_code=$?
            end_time=$(date +%s)
            duration=$((end_time - start_time))

            # --- 2.3 Cleanup ---
            rm -rf "${sample_tmp_dir}"

            if [ $exit_code -eq 0 ]; then
                echo "[DONE] ${sample_name} (${duration}s)"
            else
                echo "[FAIL] ${sample_name}. See ${log_file}"
                rm -f "${final_bam}" # Remove partial output
                exit 1
            fi

        } & 

    done
    
    echo "Waiting for remaining jobs in ${dtype}..."
    wait
done

echo "[FINISHED] Vector removal completed."