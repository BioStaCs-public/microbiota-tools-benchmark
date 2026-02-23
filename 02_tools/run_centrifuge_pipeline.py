import os
import time
import subprocess
from pathlib import Path
import csv
import multiprocessing as mp
import shutil

"""
============================================================
Script Name: run_centrifuge_pipeline.py
Description: Centrifuge taxonomic profiling pipeline.
Workflow:
  1. Extract FASTQ from BAM
  2. Run Centrifuge with type-specific parameters:
     - 16S: NCBI_202207 DB, -k 100
     - WGS/WTS: HPVC DB, default k (5)
  3. Compress results
============================================================
"""

# ================= CONFIGURATION =================

# 1. System Paths
INPUT_ROOT = Path("/path/to/processed_data/vector_removed")
BASE_OUT = Path("/path/to/processed_data/Centrifuge")

# Databases
DB_16S = "/path/to/database/centrifuge/NCBI_202207"
DB_HPVC = "/path/to/database/centrifuge/hpvc"

# Tools
SAMTOOLS_EXEC = "samtools"
CENTRIFUGE_EXEC = "centrifuge"

# 2. Resources
MAX_JOBS = 3           # Parallel samples
THREADS_PER_JOB = 36   # Threads per Centrifuge instance

# 3. Parameter Logic
TYPE_PARAMS = {
    "16sRNA": { 
        "db": DB_16S, 
        "k_arg": "-k 100", 
        "desc": "16S Specialized"
    },
    "WGS": { 
        "db": DB_HPVC, 
        "k_arg": "", # Default k=5
        "desc": "WGS Standard"
    },
    "WTS": { 
        "db": DB_HPVC, 
        "k_arg": "", # Default k=5
        "desc": "WTS Standard"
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
    log_file = s_dir / f"{s_id}_centrifuge.log"
    
    fq_r1 = s_dir / "R1.fq"
    fq_r2 = s_dir / "R2.fq"
    report_file = s_dir / f"{s_id}_report.tsv"
    results_file = s_dir / f"{s_id}_results.txt"
    
    # Get parameters
    params = TYPE_PARAMS[dtype]
    
    result = {
        "sample": s_id, "data_type": dtype,
        "runtime_s": 0, "peak_mem_mb": 0, "status": "Started"
    }

    if report_file.exists() and report_file.stat().st_size > 0:
        result["status"] = "Skipped"
        return result

    print(f"[START] {dtype} - {s_id}")

    # --- Step 1: Extract FASTQ ---
    cmd_ext = f"{SAMTOOLS_EXEC} fastq -@ 4 -n -1 {fq_r1} -2 {fq_r2} -0 /dev/null -s /dev/null {bam_path}"
    rt, mem, ok = run_cmd(cmd_ext, log_file, "Extract FASTQ")
    result["runtime_s"] += rt; result["peak_mem_mb"] = max(result["peak_mem_mb"], mem)
    
    if not ok: 
        result["status"] = "Fail_Extract"; return result

    # --- Step 2: Centrifuge ---
    cmd_cent = (
        f"{CENTRIFUGE_EXEC} -p {THREADS_PER_JOB} "
        f"-x {params['db']} "
        f"-1 {fq_r1} -2 {fq_r2} "
        f"{params['k_arg']} "
        f"-S {results_file} "
        f"--report-file {report_file}"
    )
    
    rt, mem, ok = run_cmd(cmd_cent, log_file, f"Centrifuge ({params['desc']})")
    result["runtime_s"] += rt; result["peak_mem_mb"] = max(result["peak_mem_mb"], mem)
    
    if not ok: 
        result["status"] = "Fail_Centrifuge"; return result

    # --- Step 3: Compress Results ---
    if results_file.exists():
        run_cmd(f"gzip -f {results_file}", log_file, "Compress Output")

    # Cleanup
    for f in [fq_r1, fq_r2]:
        if f.exists(): os.remove(f)

    result["status"] = "Success"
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
    with open(BASE_OUT / "centrifuge_benchmark.tsv", "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=["sample", "data_type", "runtime_s", "peak_mem_mb", "status"], delimiter="\t")
        writer.writeheader()
        if results: writer.writerows(results)

if __name__ == "__main__":
    main()