#!/bin/bash

# ==============================================================================
# Script Name: run_host_removal.sh
# Description: Two-stage host DNA/RNA removal pipeline (hg38 -> T2T-CHM13)
#              using BWA-MEM and rigorous paired-end filtering.
# Tools: BWA (v0.7.19-r1273), Samtools (v1.22.1)
# Logic: 
#   1. Align reads to hg38.
#   2. Retain only read pairs where BOTH reads are unmapped (Flag 12).
#   3. Align remaining reads to T2T-CHM13v2.0.
#   4. Retain only read pairs where BOTH reads are unmapped (Flag 12).
# ==============================================================================

# --- 1. System Configuration ---
# Adjust paths to your reference genomes
REF_HG38="/path/to/database/human/hg38/hg38.fa"
REF_T2T="/path/to/database/human/T2T-CHM13v2.0/chm13v2.0.fa"

# Input and Output Base Directories
BASE_INPUT_DIR="/path/to/processed_data/01_fastp"
BASE_OUTPUT_DIR="/path/to/processed_data/host_depleted"

# Define Sequencing Modalities to Process
MODALITIES=("WGS" "WTS" "16sRNA")

# Parallelization Settings
# Adjust based on system resources (Total Cores / Cores per Job)
THREADS_PER_JOB=10
MAX_JOBS=5

echo "[START] Host Removal Pipeline"

# --- 2. Main Processing Loop ---
for modality in "${MODALITIES[@]}"; do
    
    INPUT_DIR="${BASE_INPUT_DIR}/${modality}"
    OUTPUT_DIR="${BASE_OUTPUT_DIR}/${modality}"
    LOG_DIR="${OUTPUT_DIR}/logs"
    
    mkdir -p "${OUTPUT_DIR}" "${LOG_DIR}"
    
    echo "========================================================"
    echo "Processing Modality: ${modality}"
    echo "Input: ${INPUT_DIR}"
    echo "========================================================"

    if [ ! -d "${INPUT_DIR}" ]; then
        echo "[WARN] Directory ${INPUT_DIR} not found. Skipping."
        continue
    fi

    # Find clean paired-end reads (Modify suffix if needed)
    find "${INPUT_DIR}" -name "*.R1.clean.fq.gz" | while read r1_file; do
        
        # Job Queue Control
        while [ $(jobs -p | wc -l) -ge ${MAX_JOBS} ]; do
            wait -n
        done

        {
            # --- 2.1 File Setup ---
            # Infer R2 filename and Sample ID
            r2_file=$(echo "${r1_file}" | sed 's/\.R1\.clean\.fq\.gz$/.R2.clean.fq.gz/')
            sample_name=$(basename "${r1_file}" | sed 's/\.R1\.clean\.fq\.gz//')
            log_file="${LOG_DIR}/${sample_name}.log"
            
            # Output Files
            hg38_unmapped_bam="${OUTPUT_DIR}/${sample_name}.hg38_unmapped.bam"
            final_unmapped_bam="${OUTPUT_DIR}/${sample_name}.final.clean.bam"
            final_r1="${OUTPUT_DIR}/${sample_name}.host_depleted.R1.fq.gz"
            final_r2="${OUTPUT_DIR}/${sample_name}.host_depleted.R2.fq.gz"

            if [ ! -f "${r2_file}" ]; then
                echo "[ERROR] R2 file missing for ${sample_name}. Skipping."
                exit 1
            fi
            
            if [ -f "${final_r1}" ]; then
                echo "[SKIP] ${sample_name} already processed."
                exit 0
            fi

            echo "[PROCESSING] ${sample_name} ..."

            # --- 2.2 Stage 1: Filter against HG38 ---
            # Strategy: BWA MEM -> Samtools view -f 12 (Both Unmapped) -F 256 (Not Secondary)
            bwa mem -t "${THREADS_PER_JOB}" -M "${REF_HG38}" "${r1_file}" "${r2_file}" 2>> "${log_file}" | \
            samtools view -@ "${THREADS_PER_JOB}" -b -f 12 -F 256 - > "${hg38_unmapped_bam}"

            # Convert HG38 unmapped BAM to FASTQ for Stage 2
            # Use a temporary named pipe or file. Here we use intermediate files for safety.
            samtools sort -n -@ "${THREADS_PER_JOB}" "${hg38_unmapped_bam}" | \
            samtools bam2fq -@ "${THREADS_PER_JOB}" -1 "${OUTPUT_DIR}/${sample_name}.tmp.R1.fq" \
                            -2 "${OUTPUT_DIR}/${sample_name}.tmp.R2.fq" -0 /dev/null -s /dev/null -

            # --- 2.3 Stage 2: Filter against T2T-CHM13 ---
            # Strategy: BWA MEM -> Samtools view -f 12 (Both Unmapped)
            bwa mem -t "${THREADS_PER_JOB}" -M "${REF_T2T}" \
                    "${OUTPUT_DIR}/${sample_name}.tmp.R1.fq" \
                    "${OUTPUT_DIR}/${sample_name}.tmp.R2.fq" 2>> "${log_file}" | \
            samtools view -@ "${THREADS_PER_JOB}" -b -f 12 -F 256 - > "${final_unmapped_bam}"

            # --- 2.4 Final Conversion: BAM to FASTQ ---
            samtools sort -n -@ "${THREADS_PER_JOB}" "${final_unmapped_bam}" | \
            samtools bam2fq -@ "${THREADS_PER_JOB}" -1 "${final_r1}" -2 "${final_r2}" -0 /dev/null -s /dev/null -

            # --- 2.5 Cleanup ---
            rm "${hg38_unmapped_bam}" "${OUTPUT_DIR}/${sample_name}.tmp.R1.fq" "${OUTPUT_DIR}/${sample_name}.tmp.R2.fq"
            
            echo "[DONE] ${sample_name}"

        } & 

    done
    
    echo "Waiting for remaining jobs in ${modality}..."
    wait
done

echo "[FINISHED] Host removal pipeline completed."