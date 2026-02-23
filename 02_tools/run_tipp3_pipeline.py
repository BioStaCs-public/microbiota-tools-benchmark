import os
import time
import subprocess
from pathlib import Path
import csv
import multiprocessing as mp
import shutil

"""
============================================================
Script Name: run_tipp3_pipeline.py
Description: TIPP3 taxonomic profiling pipeline.
Workflow: 
  1. Extract FASTQ from BAM
  2. Concatenate R1 and R2 (TIPP3 treats inputs as single stream)
  3. Generate TIPP3 config file dynamically
  4. Run TIPP3 (abundance mode)
============================================================
"""

# ================= CONFIGURATION =================

# 1. System Paths
INPUT_ROOT = Path("/path/to/processed_data/vector_removed")
BASE_OUT = Path("/path/to/processed_data/TIPP3")  # No number prefix

# TIPP3 Installation Paths
TIPP3_ROOT = Path("/path/to/TIPP3-main")
TIPP3_SCRIPT = TIPP3_ROOT / "run_tipp3.py"
TIPP3_REF = TIPP3_ROOT / "refpkg/tipp3-refpkg"

# Conda Environment Name (for running TIPP3)
CONDA_ENV = "tipp3_env"

# Dependencies
SAMTOOLS_EXEC = "samtools"

# Binary Paths for Config File
# Ensure these point to valid executables in your environment
TOOL_PATHS = {
    "blastn":  "/path/to/blastn",
    "pplacer": "/path/to/pplacer",
    "bscampp": "/path/to/bscampp",
    "witch":   "/path/to/witch.py",
    "awk":     "/usr/bin/awk"
}

# 2. Resources
MAX_JOBS = 3           # Parallel samples
THREADS_PER_JOB = 36   # Threads per TIPP3 instance

# ================= UTILITY FUNCTIONS =================

def run_cmd(cmd, log_file, step_name):
    """Execute command with resource monitoring"""
    start_t = time.time()
    # Use /usr/bin/time -v for peak memory tracking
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

def generate_config(config_path):
    """Generate TIPP3 configuration file"""
    with open(config_path, "w") as f:
        f.write("[binaries]\n")
        f.write(f"blastn_path = {TOOL_PATHS['blastn']}\n")
        f.write(f"pplacer_path = {TOOL_PATHS['pplacer']}\n")
        f.write(f"bscampp_path = {TOOL_PATHS['bscampp']}\n")
        f.write(f"witch_path = {TOOL_PATHS['witch']}\n")
        f.write(f"awk_path = {TOOL_PATHS['awk']}\n")

# ================= WORKER FUNCTION =================

def process_sample(task):
    s_id, dtype, bam_path, config_file = task
    
    # Directory Setup
    s_dir = BASE_OUT / dtype / s_id
    s_dir.mkdir(parents=True, exist_ok=True)
    log_file = s_dir / f"{s_id}_tipp3.log"
    
    # Intermediate Files
    temp_r1 = s_dir / "R1.fq"
    temp_r2 = s_dir / "R2.fq"
    merged_fq = s_dir / "combined.fastq" 
    tipp3_out_dir = s_dir / "output"
    
    # Result container
    result = {
        "sample": s_id, "data_type": dtype,
        "runtime_s": 0, "peak_mem_mb": 0, "status": "Started"
    }

    # Check existence
    if (tipp3_out_dir / "abundance.csv").exists():
        result["status"] = "Skipped"
        return result

    print(f"[START] {dtype} - {s_id}")

    # --- Step 1: Extract FASTQ ---
    cmd_ext = f"{SAMTOOLS_EXEC} fastq -@ 4 -n -1 {temp_r1} -2 {temp_r2} -0 /dev/null -s /dev/null {bam_path}"
    rt, mem, ok = run_cmd(cmd_ext, log_file, "Extract FASTQ")
    result["runtime_s"] += rt; result["peak_mem_mb"] = max(result["peak_mem_mb"], mem)
    
    if not ok: 
        result["status"] = "Fail_Extract"; return result

    # --- Step 2: Concatenate R1/R2 ---
    cmd_cat = f"cat {temp_r1} {temp_r2} > {merged_fq}"
    rt, mem, ok = run_cmd(cmd_cat, log_file, "Concatenate FASTQ")
    result["runtime_s"] += rt; result["peak_mem_mb"] = max(result["peak_mem_mb"], mem)
    
    if not ok: 
        result["status"] = "Fail_Cat"; return result

    # --- Step 3: Run TIPP3 ---
    # TIPP3 is run via conda inside a specific environment
    # Using 'bash -c' to handle directory switching and env activation
    cmd_tipp3 = (
        f"/bin/bash -c 'cd {TIPP3_ROOT} && "
        f"conda run -n {CONDA_ENV} python {TIPP3_SCRIPT} abundance "
        f"--keeptemp "
        f"-c {config_file} "
        f"-r {TIPP3_REF} "
        f"-i {merged_fq} "
        f"-d {tipp3_out_dir} "
        f"-t {THREADS_PER_JOB}'"
    )
    
    rt, mem, ok = run_cmd(cmd_tipp3, log_file, "TIPP3 Pipeline")
    result["runtime_s"] += rt; result["peak_mem_mb"] = max(result["peak_mem_mb"], mem)

    # --- Cleanup ---
    for f in [temp_r1, temp_r2, merged_fq]:
        if f.exists(): os.remove(f)

    if ok:
        result["status"] = "Success"
    else:
        result["status"] = "Fail_TIPP3"

    return result

# ================= MAIN =================

def main():
    if not INPUT_ROOT.exists():
        print(f"[ERROR] Input not found: {INPUT_ROOT}"); return

    BASE_OUT.mkdir(parents=True, exist_ok=True)
    
    # Generate config
    config_file = BASE_OUT / "tipp3_local.config"
    generate_config(config_file)

    # Find tasks
    tasks = []
    for dtype in ["WGS", "WTS"]:
        d_dir = INPUT_ROOT / dtype
        if not d_dir.exists(): continue
        
        # TIPP3 is typically not used for 16S in this context (usually SEP/UPP)
        # Assuming only shotgun data based on your logic
        for s_dir in d_dir.iterdir():
            bam = list(s_dir.glob("*.vector_unmapped.PE.bam"))
            if bam:
                tasks.append((s_dir.name, dtype, bam[0], config_file))

    print(f"[INFO] Found {len(tasks)} samples. Running {MAX_JOBS} parallel jobs.")

    with mp.Pool(processes=MAX_JOBS) as pool:
        results = pool.map(process_sample, tasks)

    # Summary
    with open(BASE_OUT / "tipp3_benchmark.tsv", "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=["sample", "data_type", "runtime_s", "peak_mem_mb", "status"], delimiter="\t")
        writer.writeheader()
        if results: writer.writerows(results)

if __name__ == "__main__":
    main()