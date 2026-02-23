import os
import time
import subprocess
from pathlib import Path
import csv
import multiprocessing as mp
import shutil

"""
============================================================
Script Name: run_pathseq_pipeline.py
Description: GATK PathSeq taxonomic profiling pipeline.
Workflow:
  1. Extract FASTQ from BAM (cleaning orphans)
  2. Convert to unmapped BAM (uBAM) using FastqToSam to add Read Groups
  3. Run PathSeqPipelineSpark (Host filtration -> Microbial Alignment)
============================================================
"""

# ================= CONFIGURATION =================

# 1. System Paths
INPUT_ROOT = Path("/path/to/processed_data/vector_removed")
BASE_OUT = Path("/path/to/processed_data/PathSeq")

# Database Paths
DB_ROOT = Path("/path/to/database/pathseq_ref")
REF_CONFIG = {
    "filter_bwa_image": DB_ROOT / "hg38.fa.img",
    "kmer_file": DB_ROOT / "hg38.bfi",
    "microbe_bwa_image": DB_ROOT / "pathseq_microbe.fa.img",
    "microbe_dict": DB_ROOT / "pathseq_microbe.dict",
    "taxonomy_file": DB_ROOT / "pathseq_taxonomy.db"
}

# Tools
SAMTOOLS_EXEC = "samtools"
GATK_EXEC = "gatk"

# 2. Resources
MAX_JOBS = 3           # Parallel samples
THREADS_PER_JOB = 36   # Spark threads (local[N])
JAVA_MEM = "128g"      # Heap size for GATK
F2S_MEM = "32g"        # Heap size for FastqToSam

# 3. Parameters
TYPE_PARAMS = {
    "16sRNA": {
        "args": "--min-clipped-read-length 60 --min-score-identity 0.7 --filter-duplicates false --divide-by-genome-length false",
        "desc": "16S Amplicon"
    },
    "WGS": {
        "args": "--min-clipped-read-length 50 --filter-duplicates true --divide-by-genome-length true",
        "desc": "WGS Metagenomics"
    },
    "WTS": {
        "args": "--min-clipped-read-length 50 --filter-duplicates true --divide-by-genome-length true",
        "desc": "WTS Metatranscriptomics"
    }
}

# ================= UTILITY FUNCTIONS =================

def run_cmd(cmd, log_file, step_name):
    """Execute command with resource monitoring"""
    start_t = time.time()
    timed_cmd = f"/usr/bin/time -v {cmd}"
    
    print(f"  [EXEC] {step_name}...")
    peak_mem_kb = 0
    
    with open(log_file, "a") as f:
        f.write(f"\n{'='*60}\n[STEP] {step_name}\n[CMD] {timed_cmd}\n{'='*60}\n")
        f.flush()
        
        proc = subprocess.Popen(
            timed_cmd, shell=True, executable='/bin/bash',
            stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True
        )
        
        while True:
            line = proc.stdout.readline()
            if not line and proc.poll() is not None: break
            if line:
                f.write(line)
                if "Maximum resident set size" in line:
                    try: peak_mem_kb = int(line.strip().split(':')[1].strip())
                    except: pass
        proc.wait()

    duration = int(time.time() - start_t)
    peak_mb = round(peak_mem_kb / 1024, 2)
    return duration, peak_mb, (proc.returncode == 0)

# ================= WORKER FUNCTION =================

def process_sample(task):
    s_id, dtype, bam_path = task
    
    # Setup
    s_dir = BASE_OUT / dtype / s_id
    s_dir.mkdir(parents=True, exist_ok=True)
    log_file = s_dir / f"{s_id}_pathseq.log"
    
    # Files
    tmp_r1 = s_dir / f"{s_id}.R1.fq"
    tmp_r2 = s_dir / f"{s_id}.R2.fq"
    clean_ubam = s_dir / f"{s_id}.strict_pe.bam"
    
    final_bam = s_dir / f"{s_id}.pathseq.bam"
    final_score = s_dir / f"{s_id}.pathseq.csv"
    
    params = TYPE_PARAMS[dtype]
    
    result = {
        "sample": s_id, "data_type": dtype,
        "runtime_s": 0, "peak_mem_mb": 0, "status": "Started"
    }

    if final_score.exists() and final_score.stat().st_size > 0:
        result["status"] = "Skipped"
        return result

    print(f"[START] {dtype} - {s_id}")

    # --- Step 1: Extract FASTQ ---
    # Drops orphan reads (-s /dev/null) to ensure strict pairing
    cmd_ext = f"{SAMTOOLS_EXEC} fastq -@ 4 -n -1 {tmp_r1} -2 {tmp_r2} -0 /dev/null -s /dev/null {bam_path}"
    rt, mem, ok = run_cmd(cmd_ext, log_file, "Extract FASTQ")
    result["runtime_s"] += rt; result["peak_mem_mb"] = max(result["peak_mem_mb"], mem)
    
    if not ok: 
        result["status"] = "Fail_Extract"; return result

    # --- Step 2: FastqToSam (Add RG) ---
    # Critical for GATK compatibility
    cmd_f2s = (
        f"{GATK_EXEC} FastqToSam --java-options '-Xmx{F2S_MEM}' "
        f"--FASTQ {tmp_r1} --FASTQ2 {tmp_r2} "
        f"--OUTPUT {clean_ubam} "
        f"--SAMPLE_NAME {s_id} --LIBRARY_NAME lib_{dtype} "
        f"--PLATFORM ILLUMINA --SORT_ORDER queryname"
    )
    rt, mem, ok = run_cmd(cmd_f2s, log_file, "FastqToSam")
    result["runtime_s"] += rt; result["peak_mem_mb"] = max(result["peak_mem_mb"], mem)
    
    # Clean FASTQ
    for f in [tmp_r1, tmp_r2]:
        if f.exists(): os.remove(f)

    if not ok:
        result["status"] = "Fail_FastqToSam"; return result

    # --- Step 3: PathSeq Pipeline ---
    cmd_pathseq = (
        f"{GATK_EXEC} PathSeqPipelineSpark "
        f"--java-options '-Xmx{JAVA_MEM}' "
        f"--spark-master 'local[{THREADS_PER_JOB}]' "
        f"--input {clean_ubam} "
        f"--output {final_bam} "
        f"--scores-output {final_score} "
        f"--score-metrics {s_dir}/{s_id}.metrics.txt "
        f"--filter-metrics {s_dir}/{s_id}.filter_metrics.txt "
        f"--filter-bwa-image {REF_CONFIG['filter_bwa_image']} "
        f"--kmer-file {REF_CONFIG['kmer_file']} "
        f"--microbe-bwa-image {REF_CONFIG['microbe_bwa_image']} "
        f"--microbe-dict {REF_CONFIG['microbe_dict']} "
        f"--taxonomy-file {REF_CONFIG['taxonomy_file']} "
        f"{params['args']}"
    )
    
    rt, mem, ok = run_cmd(cmd_pathseq, log_file, "PathSeq")
    result["runtime_s"] += rt; result["peak_mem_mb"] = max(result["peak_mem_mb"], mem)

    # Clean uBAM
    if clean_ubam.exists(): os.remove(clean_ubam)

    if ok:
        result["status"] = "Success"
    else:
        result["status"] = "Fail_PathSeq"

    return result

# ================= MAIN =================

def main():
    if not INPUT_ROOT.exists():
        print(f"[ERROR] Input not found: {INPUT_ROOT}"); return

    BASE_OUT.mkdir(parents=True, exist_ok=True)
    
    tasks = []
    for dtype in ["16sRNA", "WGS", "WTS"]:
        d_dir = INPUT_ROOT / dtype
        if not d_dir.exists(): continue
        
        for s_dir in d_dir.iterdir():
            bam = list(s_dir.glob("*.vector_unmapped.PE.bam"))
            if bam:
                tasks.append((s_dir.name, dtype, bam[0]))

    print(f"[INFO] Found {len(tasks)} samples. Running {MAX_JOBS} parallel jobs.")

    with mp.Pool(processes=MAX_JOBS) as pool:
        results = pool.map(process_sample, tasks)

    # Summary
    with open(BASE_OUT / "pathseq_benchmark.tsv", "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=["sample", "data_type", "runtime_s", "peak_mem_mb", "status"], delimiter="\t")
        writer.writeheader()
        if results: writer.writerows(results)

if __name__ == "__main__":
    main()