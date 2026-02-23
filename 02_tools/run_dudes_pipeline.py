import os
import time
import subprocess
from pathlib import Path
import csv
import multiprocessing as mp
import shutil

"""
============================================================
Script Name: run_dudes_pipeline.py
Description: DUDes taxonomic profiling pipeline.
Workflow:
  1. Extract FASTQ from BAM
  2. Align reads using Bowtie 2 (Multi-mapping allowed)
  3. Run DUDes (LCA Classification)
============================================================
"""

# ================= CONFIGURATION =================

# 1. System Paths
INPUT_ROOT = Path("/path/to/processed_data/vector_removed")
BASE_OUT = Path("/path/to/processed_data/DUDes")

# Database Paths
DB_DIR = Path("/path/to/database/dudes/dudesdb_arc-bac_refseq-cg_201709")
DB_BT2_INDEX = DB_DIR / "arc-bac_refseq-cg_201709"
DB_DUDES_FILE = DB_DIR / "arc-bac_refseq-cg_201709.npz"

# Tools
SAMTOOLS_EXEC = "samtools"
BOWTIE2_EXEC = "bowtie2"
DUDES_EXEC = "dudes"

# 2. Resources
MAX_JOBS = 3           # Parallel samples
THREADS_PER_JOB = 36   # Threads per Bowtie2 instance

# 3. Parameters
# DUDes requires multi-mapping (-k 10)
# Script uses --very-fast for efficiency
TYPE_PARAMS = {
    "WGS": { 
        "bt2_params": "--no-unal --very-fast -k 10",
        "desc": "Standard DUDes WGS"
    },
    "WTS": { 
        "bt2_params": "--no-unal --very-fast -k 10",
        "desc": "Standard DUDes WTS"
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
    tmp_dir = s_dir / "tmp"
    tmp_dir.mkdir(exist_ok=True)
    log_file = s_dir / f"{s_id}_dudes.log"
    
    fq_r1 = s_dir / "R1.fq"
    fq_r2 = s_dir / "R2.fq"
    sam_file = tmp_dir / "aligned.sam"
    out_prefix = s_dir / f"{s_id}" # DUDes appends suffixes
    
    # Get params
    bt2_params = TYPE_PARAMS[dtype]["bt2_params"]
    
    result = {
        "sample": s_id, "data_type": dtype,
        "runtime_s": 0, "peak_mem_mb": 0, "status": "Started"
    }

    # Check completion
    if (s_dir / f"{s_id}.profile").exists():
        result["status"] = "Skipped"
        return result

    print(f"[START] {dtype} - {s_id}")

    # --- Step 1: Extract FASTQ ---
    cmd_ext = f"{SAMTOOLS_EXEC} fastq -@ 4 -n -1 {fq_r1} -2 {fq_r2} -0 /dev/null -s /dev/null {bam_path}"
    rt, mem, ok = run_cmd(cmd_ext, log_file, "Extract FASTQ")
    result["runtime_s"] += rt; result["peak_mem_mb"] = max(result["peak_mem_mb"], mem)
    
    if not ok: 
        result["status"] = "Fail_Extract"; return result

    # --- Step 2: Bowtie 2 Alignment ---
    cmd_bt2 = (
        f"{BOWTIE2_EXEC} -p {THREADS_PER_JOB} -x {DB_BT2_INDEX} "
        f"-1 {fq_r1} -2 {fq_r2} {bt2_params} -S {sam_file}"
    )
    rt, mem, ok = run_cmd(cmd_bt2, log_file, "Bowtie 2 Alignment")
    result["runtime_s"] += rt; result["peak_mem_mb"] = max(result["peak_mem_mb"], mem)
    
    if not ok: 
        result["status"] = "Fail_Bowtie2"; return result

    # --- Step 3: DUDes Profile ---
    cmd_dudes = f"{DUDES_EXEC} -s {sam_file} -d {DB_DUDES_FILE} -o {out_prefix}"
    rt, mem, ok = run_cmd(cmd_dudes, log_file, "DUDes Profile")
    result["runtime_s"] += rt; result["peak_mem_mb"] = max(result["peak_mem_mb"], mem)

    # Cleanup
    for f in [fq_r1, fq_r2, sam_file]:
        if f.exists(): os.remove(f)
    if tmp_dir.exists(): shutil.rmtree(tmp_dir)

    if ok:
        result["status"] = "Success"
    else:
        result["status"] = "Fail_DUDes"

    return result

# ================= MAIN =================

def main():
    if not INPUT_ROOT.exists():
        print(f"[ERROR] Input not found: {INPUT_ROOT}"); return

    BASE_OUT.mkdir(parents=True, exist_ok=True)
    
    tasks = []
    for dtype in ["WGS", "WTS"]:
        d_dir = INPUT_ROOT / dtype
        if not d_dir.exists(): continue
        
        # DUDes is not typically run on 16S in this context
        for s_dir in d_dir.iterdir():
            bam = list(s_dir.glob("*.vector_unmapped.PE.bam"))
            if bam:
                tasks.append((s_dir.name, dtype, bam[0]))

    print(f"[INFO] Found {len(tasks)} samples. Running {MAX_JOBS} parallel jobs.")

    with mp.Pool(processes=MAX_JOBS) as pool:
        results = pool.map(process_sample, tasks)

    # Summary
    with open(BASE_OUT / "dudes_benchmark.tsv", "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=["sample", "data_type", "runtime_s", "peak_mem_mb", "status"], delimiter="\t")
        writer.writeheader()
        if results: writer.writerows(results)

if __name__ == "__main__":
    main()