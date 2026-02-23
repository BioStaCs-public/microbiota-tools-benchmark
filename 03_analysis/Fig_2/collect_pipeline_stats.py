#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Script Name: collect_pipeline_stats.py
Description: 
    Statistics of reads changes throughout the pipeline: Raw -> Clean -> Host Removal -> Vector Removal.
    Applicable to 16S, WGS, and WTS data types.

Usage:
    python count_reads_filter.py
"""

import os
import subprocess
import csv
from pathlib import Path

# ================= Configuration =================

# 1. Project Root Directory
BASE_DIR = Path("./results").expanduser()

# 2. Input File Path Templates
# {dtype} will be replaced by data type (16S/WGS/WTS)
# {sample} will be replaced by sample name
PATHS = {
    # Step 1: Fastp Log (Used to extract Raw and Clean reads)
    "fastp_log": BASE_DIR / "01_fastp/{dtype}/{sample}.log",

    # Step 2: Host Removal Output BAM (Unmapped reads)
    "host_bam":  BASE_DIR / "02_host_removal/{dtype}/{sample}.final.unmapped.namesorted.bam",

    # Step 3: Vector Removal Output BAM (Final Clean reads)
    "vector_bam": BASE_DIR / "03_vector_removal/{dtype}/{sample}.vector_unmapped.PE.bam"
}

# 3. Samples and Data Types
SAMPLES = [
    "P156N", "P156T", "P160N", "P160T", "P180N", "P180T",
    "P193N", "P193T", "P198N", "P198T", "P207N", "P207T",
    "P223N", "P223T", "P229N", "P229T", "P268N", "P268T",
    "P270N", "P270T", "P303N", "P303T", "P326N", "P326T",
    "P368N", "P368T", "P394N", "P394T"
]

DATA_TYPES = ["16S", "WGS", "WTS"]

# 4. Output Statistics File
OUTPUT_FILE = "pipeline_reads_summary.tsv"

# ================= Core Functions =================

def get_fastp_counts(log_path):
    """Parse Fastp log to get Raw and Clean reads"""
    raw = 0
    clean = 0
    if not os.path.exists(log_path):
        return 0, 0
    
    try:
        with open(log_path, 'r') as f:
            lines = f.readlines()
            for i, line in enumerate(lines):
                # Extract Raw Reads (Read1 count * 2)
                if "Read1 before filtering" in line:
                    for j in range(1, 4):
                        if "total reads:" in lines[i+j]:
                            raw_r1 = int(lines[i+j].split(":")[1].strip())
                            raw = raw_r1 * 2
                            break
                # Extract Clean Reads
                if "reads passed filter" in line:
                    clean = int(line.split(":")[1].strip())
                    break
    except Exception as e:
        print(f"[Warning] Error parsing log {log_path}: {e}")
        
    return raw, clean

def count_bam(bam_path, strict_pe=False):
    """
    Count reads in BAM file
    Args:
        strict_pe (bool): If True, use -f 12 to count only reads where both ends are unmapped
    """
    if not os.path.exists(bam_path):
        return "NA"
    
    try:
        cmd = ["samtools", "view", "-c"]
        if strict_pe:
            cmd.extend(["-f", "12"]) 
        cmd.append(str(bam_path))
        
        result = subprocess.check_output(cmd, text=True).strip()
        return int(result)
    except subprocess.CalledProcessError:
        return "Error"

# ================= Main =================

def main():
    print(f"Start processing... Output: {OUTPUT_FILE}")
    results = []
    
    for dtype in DATA_TYPES:
        for sample in SAMPLES:
            # 1. Construct paths
            p_log = str(PATHS["fastp_log"]).format(dtype=dtype, sample=sample)
            p_host = str(PATHS["host_bam"]).format(dtype=dtype, sample=sample)
            p_vector = str(PATHS["vector_bam"]).format(dtype=dtype, sample=sample)
            
            # 2. Calculate statistics
            # Raw -> Clean
            raw_reads, clean_reads = get_fastp_counts(p_log)
            
            # Host Removal (Count Host Unmapped)
            host_clean = count_bam(p_host, strict_pe=False)
            
            # Vector Removal (Count Vector Unmapped, enable Strict PE)
            # In WTS pipeline, Host Clean is used directly as Vector Input
            vector_clean = count_bam(p_vector, strict_pe=True)
            
            # 3. Collect results
            results.append({
                "Sample": sample,
                "Data_Type": dtype,
                "Raw_Reads": raw_reads,
                "Clean_Reads": clean_reads,
                "Host_Clean_Reads": host_clean,
                "Vector_Clean_Reads": vector_clean
            })
            
    # 4. Write to file
    headers = ["Sample", "Data_Type", "Raw_Reads", "Clean_Reads", "Host_Clean_Reads", "Vector_Clean_Reads"]
    
    with open(OUTPUT_FILE, 'w', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=headers, delimiter='\t')
        writer.writeheader()
        writer.writerows(results)
        
    print(f"Done. Processed {len(results)} entries.")

if __name__ == "__main__":
    main()