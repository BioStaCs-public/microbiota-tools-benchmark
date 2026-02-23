import os
import time
import subprocess
from pathlib import Path
import csv
import multiprocessing as mp
import shutil

"""
============================================================
Script Name: run_taxy_pipeline.py
Description: Taxy taxonomic profiling pipeline via Octave.
Workflow:
  1. Extract FASTQ from BAM (R1 & R2)
  2. Concatenate R1 and R2 into a single FASTQ
  3. Run Taxy via Octave (Oligonucleotide Frequency)
============================================================
"""

# ================= CONFIGURATION =================

# 1. System Paths
INPUT_ROOT = Path("/path/to/processed_data/vector_removed")
BASE_OUT = Path("/path/to/processed_data/Taxy")

# Tools
SAMTOOLS_EXEC = "samtools"
OCTAVE_EXEC = "octave"
TAXY_TOOLBOX_PATH = Path("/path/to/TaxyToolbox") # Path containing TaxyMain.m

# 2. Resources
MAX_JOBS = 3           # Parallel samples
THREADS_PER_JOB = 1    # Taxy in Octave is primarily single-threaded

# 3. Parameters
TYPE_PARAMS = {
    "WGS": { "word_len": 7 },
    "WTS": { "word_len": 7 }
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
    log_file = s_dir / f"{s_id}_taxy.log"
    
    temp_r1 = s_dir / "R1.fq"
    temp_r2 = s_dir / "R2.fq"
    merged_fq = s_dir / "merged.fastq"
    taxy_out_dir = s_dir / "output"
    
    # Get params
    word_len = TYPE_PARAMS[dtype]["word_len"]
    
    result = {
        "sample": s_id, "data_type": dtype,
        "runtime_s": 0, "peak_mem_mb": 0, "status": "Started"
    }

    # Check completion (Taxy usually produces .csv or .mat files in output)
    if taxy_out_dir.exists() and any(taxy_out_dir.iterdir()):
        result["status"] = "Skipped"
        return result

    print(f"[START] {dtype} - {s_id}")
    taxy_out_dir.mkdir(exist_ok=True)

    # --- Step 1: Extract FASTQ ---
    cmd_ext = f"{SAMTOOLS_EXEC} fastq -@ 4 -n -1 {temp_r1} -2 {temp_r2} -0 /dev/null -s /dev/null {bam_path}"
    rt, mem, ok = run_cmd(cmd_ext, log_file, "Extract FASTQ")
    result["runtime_s"] += rt; result["peak_mem_mb"] = max(result["peak_mem_mb"], mem)
    
    if not ok: 
        result["status"] = "Fail_Extract"; return result

    # --- Step 2: Concatenate ---
    cmd_cat = f"cat {temp_r1} {temp_r2} > {merged_fq}"
    rt, mem, ok = run_cmd(cmd_cat, log_file, "Concatenate")
    result["runtime_s"] += rt; result["peak_mem_mb"] = max(result["peak_mem_mb"], mem)
    
    if not ok: 
        result["status"] = "Fail_Cat"; return result

    # --- Step 3: Run Taxy (Octave) ---
    # Octave script execution
    octave_eval = (
        f"addpath('{TAXY_TOOLBOX_PATH}'); "
        f"TaxyMain('{merged_fq}', {word_len}, '{taxy_out_dir}'); "
        f"exit;"
    )
    cmd_taxy = f"{OCTAVE_EXEC} --no-gui --eval \"{octave_eval}\""
    
    rt, mem, ok = run_cmd(cmd_taxy, log_file, "Taxy Profile")
    result["runtime_s"] += rt; result["peak_mem_mb"] = max(result["peak_mem_mb"], mem)

    # Cleanup
    for f in [temp_r1, temp_r2, merged_fq]:
        if f.exists(): os.remove(f)

    if ok:
        result["status"] = "Success"
    else:
        result["status"] = "Fail_Taxy"

    return result

# ================= MAIN =================

def main():
    if not INPUT_ROOT.exists():
        print(f"[ERROR] Input not found: {INPUT_ROOT}"); return
    if not TAXY_TOOLBOX_PATH.exists():
        print(f"[ERROR] Toolbox not found: {TAXY_TOOLBOX_PATH}"); return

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
    with open(BASE_OUT / "taxy_benchmark.tsv", "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=["sample", "data_type", "runtime_s", "peak_mem_mb", "status"], delimiter="\t")
        writer.writeheader()
        if results: writer.writerows(results)

if __name__ == "__main__":
    main()