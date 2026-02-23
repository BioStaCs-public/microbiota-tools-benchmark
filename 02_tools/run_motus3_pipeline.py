import os
import time
import subprocess
from pathlib import Path
import csv
import multiprocessing as mp
import shutil

"""
============================================================
Script Name: run_motus3_pipeline.py
Description: mOTUs 3 taxonomic profiling pipeline.
Workflow:
  1. Extract FASTQ from BAM (R1 & R2)
  2. Run 'motus profile' to map reads and generate intermediate .mgc file
  3. Run 'motus calc_motu' loop to generate TaxID-annotated profiles 
     (Abundance & Counts) at multiple taxonomic ranks (Phylum -> mOTU)
============================================================
"""

# ================= CONFIGURATION =================

# 1. System Paths
INPUT_ROOT = Path("/path/to/processed_data/vector_removed")
BASE_OUT = Path("/path/to/processed_data/mOTUs3")

# Tools
# Ensure 'motus' is in your PATH or provide absolute path
SAMTOOLS_EXEC = "samtools"
MOTUS_EXEC = "motus" 

# 2. Resources
MAX_JOBS = 3           # Parallel samples
THREADS_PER_JOB = 36   # Threads for BWA (inside mOTUs)

# 3. Parameters
# Output levels for benchmarking
LEVELS = ["mOTU", "genus", "family", "order", "class", "phylum"]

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
    
    # Setup Dirs
    s_dir = BASE_OUT / dtype / s_id
    s_dir.mkdir(parents=True, exist_ok=True)
    log_file = s_dir / f"{s_id}_motus3.log"
    
    # Files
    fq_r1 = s_dir / "R1.fq"
    fq_r2 = s_dir / "R2.fq"
    mgc_file = s_dir / f"{s_id}.mgc.tsv"
    profile_default = s_dir / f"{s_id}.profile.default.tsv"
    
    # Result container
    result = {
        "sample": s_id, "data_type": dtype,
        "runtime_s": 0, "peak_mem_mb": 0, "status": "Started"
    }

    # Check completion (Check if genus count file exists)
    genus_check = s_dir / f"{s_id}.profile.genus.taxid.counts.tsv"
    if genus_check.exists() and genus_check.stat().st_size > 0:
        result["status"] = "Skipped"
        return result

    print(f"[START] {dtype} - {s_id}")

    # --- Step 1: Extract FASTQ ---
    cmd_ext = f"{SAMTOOLS_EXEC} fastq -@ 4 -n -1 {fq_r1} -2 {fq_r2} -0 /dev/null -s /dev/null {bam_path}"
    rt, mem, ok = run_cmd(cmd_ext, log_file, "Extract FASTQ")
    result["runtime_s"] += rt; result["peak_mem_mb"] = max(result["peak_mem_mb"], mem)
    
    if not ok: 
        result["status"] = "Fail_Extract"; return result

    # --- Step 2: mOTUs Profile (Generate .mgc) ---
    # -M: Output intermediate file for recalibration/reformatting
    cmd_prof = (
        f"{MOTUS_EXEC} profile -f {fq_r1} -r {fq_r2} -n {s_id} "
        f"-t {THREADS_PER_JOB} -M {mgc_file} -o {profile_default}"
    )
    rt, mem, ok = run_cmd(cmd_prof, log_file, "mOTUs Profile")
    result["runtime_s"] += rt; result["peak_mem_mb"] = max(result["peak_mem_mb"], mem)
    
    if not ok: 
        result["status"] = "Fail_Profile"; return result

    # --- Step 3: Multi-level Generation (Abundance & Counts) ---
    for lvl in LEVELS:
        # A. Relative Abundance (-p for taxid)
        out_abund = s_dir / f"{s_id}.profile.{lvl}.taxid.abundance.tsv"
        cmd_abund = (
            f"{MOTUS_EXEC} calc_motu -i {mgc_file} -n {s_id} "
            f"-k {lvl} -p -o {out_abund}"
        )
        rt_a, mem_a, ok_a = run_cmd(cmd_abund, log_file, f"Calc Abundance ({lvl})")
        result["runtime_s"] += rt_a; result["peak_mem_mb"] = max(result["peak_mem_mb"], mem_a)

        # B. Counts (-c -p)
        out_counts = s_dir / f"{s_id}.profile.{lvl}.taxid.counts.tsv"
        cmd_counts = (
            f"{MOTUS_EXEC} calc_motu -i {mgc_file} -n {s_id} "
            f"-k {lvl} -p -c -o {out_counts}"
        )
        rt_c, mem_c, ok_c = run_cmd(cmd_counts, log_file, f"Calc Counts ({lvl})")
        result["runtime_s"] += rt_c; result["peak_mem_mb"] = max(result["peak_mem_mb"], mem_c)
        
        if not (ok_a and ok_c):
            result["status"] = f"Fail_Calc_{lvl}"; return result

    # Cleanup FASTQ (Keep .mgc for future use)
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
    with open(BASE_OUT / "motus3_benchmark.tsv", "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=["sample", "data_type", "runtime_s", "peak_mem_mb", "status"], delimiter="\t")
        writer.writeheader()
        if results: writer.writerows(results)

if __name__ == "__main__":
    main()