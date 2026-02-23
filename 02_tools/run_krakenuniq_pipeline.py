import os
import time
import subprocess
from pathlib import Path
import csv
import multiprocessing as mp
import shutil

"""
============================================================
Script Name: run_krakenuniq_pipeline.py
Description: KrakenUniq and Bracken taxonomic profiling pipeline.
Workflow:
  1. Extract FASTQ from BAM
  2. Run KrakenUniq (Classification & Unique K-mer Counting)
  3. Run Bracken (Abundance Estimation) for Family, Genus, Species
============================================================
"""

# ================= CONFIGURATION =================

# 1. System Paths
INPUT_ROOT = Path("/path/to/processed_data/vector_removed")
BASE_OUT = Path("/path/to/processed_data/KrakenUniq")

# Databases
KRAKEN_DB = Path("/path/to/database/KrakenUniq")

# Tools
SAMTOOLS_EXEC = "samtools"
KRAKEN_EXEC = "krakenuniq"
BRACKEN_EXEC = "bracken"

# 2. Resources
MAX_JOBS = 3           # Parallel samples
THREADS_PER_JOB = 36   # Threads per KrakenUniq instance

# 3. Parameters
# Bracken Read Lengths & Levels
TYPE_PARAMS = {
    "16sRNA": { "read_len": 250, "levels": ["F", "G", "S"] },
    "WGS":    { "read_len": 150, "levels": ["F", "G", "S"] },
    "WTS":    { "read_len": 150, "levels": ["F", "G", "S"] }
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
    
    # Dirs
    s_dir = BASE_OUT / dtype / s_id
    s_dir.mkdir(parents=True, exist_ok=True)
    log_file = s_dir / f"{s_id}_krakenuniq.log"
    
    # Files
    fq_r1 = s_dir / "R1.fq"
    fq_r2 = s_dir / "R2.fq"
    k_report = s_dir / f"{s_id}.kreport"
    k_output = s_dir / f"{s_id}.kraken"
    
    # Params
    read_len = TYPE_PARAMS[dtype]["read_len"]
    levels = TYPE_PARAMS[dtype]["levels"]
    
    result = {
        "sample": s_id, "data_type": dtype,
        "runtime_s": 0, "peak_mem_mb": 0, "status": "Started"
    }

    # Check completion (Check last level)
    if (s_dir / f"{s_id}.S.bracken").exists():
        result["status"] = "Skipped"
        return result

    print(f"[START] {dtype} - {s_id}")

    # --- Step 1: Extract FASTQ ---
    cmd_ext = f"{SAMTOOLS_EXEC} fastq -@ 4 -n -1 {fq_r1} -2 {fq_r2} -0 /dev/null -s /dev/null {bam_path}"
    rt, mem, ok = run_cmd(cmd_ext, log_file, "Extract FASTQ")
    result["runtime_s"] += rt; result["peak_mem_mb"] = max(result["peak_mem_mb"], mem)
    
    if not ok: 
        result["status"] = "Fail_Extract"; return result

    # --- Step 2: KrakenUniq ---
    # --report-file: Standard Kraken report format (compatible with Bracken)
    cmd_k = (
        f"{KRAKEN_EXEC} --db {KRAKEN_DB} --threads {THREADS_PER_JOB} "
        f"--paired {fq_r1} {fq_r2} "
        f"--report-file {k_report} --output {k_output}"
    )
    rt, mem, ok = run_cmd(cmd_k, log_file, "KrakenUniq Classification")
    result["runtime_s"] += rt; result["peak_mem_mb"] = max(result["peak_mem_mb"], mem)
    
    if not ok: 
        result["status"] = "Fail_KrakenUniq"; return result

    # --- Step 3: Bracken ---
    # Running Bracken on KrakenUniq reports
    failed_lvls = []
    for lvl in levels:
        b_out = s_dir / f"{s_id}.{lvl}.bracken"
        cmd_bracken = (
            f"{BRACKEN_EXEC} -d {KRAKEN_DB} -i {k_report} -o {b_out} "
            f"-r {read_len} -l {lvl}"
        )
        rt, mem, ok = run_cmd(cmd_bracken, log_file, f"Bracken ({lvl})")
        result["runtime_s"] += rt; result["peak_mem_mb"] = max(result["peak_mem_mb"], mem)
        if not ok: 
            failed_lvls.append(lvl)
            print(f"[WARN] Bracken failed for {s_id} at level {lvl}")

    # Cleanup
    for f in [fq_r1, fq_r2]:
        if f.exists(): os.remove(f)

    if failed_lvls:
        result["status"] = f"Partial_Fail_{''.join(failed_lvls)}"
    else:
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
    with open(BASE_OUT / "krakenuniq_benchmark.tsv", "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=["sample", "data_type", "runtime_s", "peak_mem_mb", "status"], delimiter="\t")
        writer.writeheader()
        if results: writer.writerows(results)

if __name__ == "__main__":
    main()