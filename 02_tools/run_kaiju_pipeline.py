import os
import time
import subprocess
from pathlib import Path
import csv
import multiprocessing as mp
import shutil

"""
============================================================
Script Name: run_kaiju_pipeline.py
Description: Kaiju taxonomic profiling pipeline.
Workflow:
  1. Extract FASTQ from BAM
  2. Run Kaiju (Greedy mode against NR database)
  3. Generate summary tables for standard ranks
============================================================
"""

# ================= CONFIGURATION =================

# 1. System Paths
INPUT_ROOT = Path("/path/to/processed_data/vector_removed")
BASE_OUT = Path("/path/to/processed_data/Kaiju")

# Database Paths
DB_DIR = Path("/path/to/database/kaiju")
DB_NODES = DB_DIR / "nodes.dmp"
DB_NAMES = DB_DIR / "names.dmp"
DB_FMI = DB_DIR / "kaiju_db_refseq_nr.fmi" # Ensure this matches your specific .fmi file

# Tools
SAMTOOLS_EXEC = "samtools"
KAIJU_BIN = "kaiju"
KAIJU2TABLE_BIN = "kaiju2table"

# 2. Resources
MAX_JOBS = 3           # Parallel samples
THREADS_PER_JOB = 36   # Threads per Kaiju instance

# 3. Parameters
# Default parameters (Greedy mode is default, mismatch allowed is 3)
TYPE_PARAMS = {
    "WGS": { "core_params": "" },
    "WTS": { "core_params": "" }
}
TARGET_RANKS = ["phylum", "class", "order", "family", "genus", "species"]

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
    summary_dir = s_dir / "summary"
    summary_dir.mkdir(exist_ok=True)
    log_file = s_dir / f"{s_id}_kaiju.log"
    
    fq_r1 = s_dir / "R1.fq"
    fq_r2 = s_dir / "R2.fq"
    kaiju_raw_out = s_dir / f"{s_id}.kaiju.out"
    
    # Check completion
    if (summary_dir / f"{s_id}.summary_species.tsv").exists():
        return { "sample": s_id, "data_type": dtype, "status": "Skipped", "runtime_s": 0, "peak_mem_mb": 0 }

    print(f"[START] {dtype} - {s_id}")
    
    result = {
        "sample": s_id, "data_type": dtype,
        "runtime_s": 0, "peak_mem_mb": 0, "status": "Started"
    }

    # --- Step 1: Extract FASTQ ---
    cmd_ext = f"{SAMTOOLS_EXEC} fastq -@ 4 -1 {fq_r1} -2 {fq_r2} -0 /dev/null -s /dev/null {bam_path}"
    rt, mem, ok = run_cmd(cmd_ext, log_file, "Extract FASTQ")
    result["runtime_s"] += rt; result["peak_mem_mb"] = max(result["peak_mem_mb"], mem)
    
    if not ok: 
        result["status"] = "Fail_Extract"; return result

    # --- Step 2: Run Kaiju ---
    # Default mode (Greedy)
    cmd_kaiju = (
        f"{KAIJU_BIN} -z {THREADS_PER_JOB} -t {DB_NODES} -f {DB_FMI} "
        f"-i {fq_r1} -j {fq_r2} -o {kaiju_raw_out}"
    )
    rt, mem, ok = run_cmd(cmd_kaiju, log_file, "Kaiju Classification")
    result["runtime_s"] += rt; result["peak_mem_mb"] = max(result["peak_mem_mb"], mem)
    
    if not ok: 
        result["status"] = "Fail_Kaiju"; return result

    # --- Step 3: Generate Summary Tables ---
    for rank in TARGET_RANKS:
        out_table = summary_dir / f"{s_id}.summary_{rank}.tsv"
        cmd_table = (
            f"{KAIJU2TABLE_BIN} -t {DB_NODES} -n {DB_NAMES} "
            f"-r {rank} -o {out_table} {kaiju_raw_out}"
        )
        # Lightweight, not monitoring resource for table generation to save overhead
        with open(log_file, "a") as f:
            subprocess.run(cmd_table, shell=True, stdout=f, stderr=f)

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
    for dtype in ["WGS", "WTS"]:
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
    with open(BASE_OUT / "kaiju_benchmark.tsv", "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=["sample", "data_type", "runtime_s", "peak_mem_mb", "status"], delimiter="\t")
        writer.writeheader()
        if results: writer.writerows(results)

if __name__ == "__main__":
    main()