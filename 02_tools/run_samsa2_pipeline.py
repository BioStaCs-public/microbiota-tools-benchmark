import os
import time
import subprocess
from pathlib import Path
import csv
import multiprocessing as mp
import shutil

"""
============================================================
Script Name: run_samsa2_pipeline.py
Description: SAMSA2 taxonomic profiling pipeline.
Workflow: 
  1. Extract FASTQ from BAM
  2. Merge paired reads using PEAR (Generate Contigs)
  3. Align merged reads to RefSeq Bacteria using DIAMOND (blastx)
  4. Generate taxonomic counts from alignment results
============================================================
"""

# ================= CONFIGURATION =================

# 1. System Paths
INPUT_ROOT = Path("/path/to/processed_data/vector_removed")
BASE_OUT = Path("/path/to/processed_data/SAMSA2")

# Database Path
DIAMOND_DB = Path("/path/to/samsa2/RefSeq_bac.dmnd")

# Tools
SAMTOOLS_EXEC = "samtools"
PEAR_EXEC = "pear"
DIAMOND_EXEC = "diamond"

# 2. Resources
MAX_JOBS = 3           # Parallel samples
THREADS_PER_JOB = 36   # Threads per DIAMOND instance

# 3. Parameters
# Standard SAMSA2 parameters
DIAMOND_PARAMS = "--outfmt 6 --evalue 1e-5 --block-size 6.0 --index-chunks 1 --top 1"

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
    tmp_dir = s_dir / "tmp"
    tmp_dir.mkdir(exist_ok=True)
    log_file = s_dir / f"{s_id}_samsa2.log"
    
    # Files
    fq_r1 = tmp_dir / "R1.fq"
    fq_r2 = tmp_dir / "R2.fq"
    pear_prefix = tmp_dir / "pear_merge"
    merged_fq = tmp_dir / "pear_merge.assembled.fastq"
    diamond_m8 = s_dir / f"{s_id}_refseq.m8"
    out_counts = s_dir / f"{s_id}_counts.tsv"
    
    # Result container
    result = {
        "sample": s_id, "data_type": dtype,
        "runtime_s": 0, "peak_mem_mb": 0, "status": "Started"
    }

    if out_counts.exists() and out_counts.stat().st_size > 0:
        result["status"] = "Skipped"
        return result

    print(f"[START] {dtype} - {s_id}")

    # --- Step 1: Extract FASTQ ---
    cmd_ext = f"{SAMTOOLS_EXEC} fastq -@ 4 -n -1 {fq_r1} -2 {fq_r2} -0 /dev/null -s /dev/null {bam_path}"
    rt, mem, ok = run_cmd(cmd_ext, log_file, "Extract FASTQ")
    result["runtime_s"] += rt; result["peak_mem_mb"] = max(result["peak_mem_mb"], mem)
    
    if not ok: 
        result["status"] = "Fail_Extract"; return result

    # --- Step 2: PEAR Merge ---
    cmd_pear = f"{PEAR_EXEC} -f {fq_r1} -r {fq_r2} -o {pear_prefix} -j {THREADS_PER_JOB}"
    rt, mem, ok = run_cmd(cmd_pear, log_file, "PEAR Merge")
    result["runtime_s"] += rt; result["peak_mem_mb"] = max(result["peak_mem_mb"], mem)
    
    if not ok or not merged_fq.exists(): 
        result["status"] = "Fail_PEAR"; return result

    # --- Step 3: DIAMOND Blastx ---
    cmd_diamond = (
        f"{DIAMOND_EXEC} blastx --db {DIAMOND_DB} --query {merged_fq} --out {diamond_m8} "
        f"{DIAMOND_PARAMS} --threads {THREADS_PER_JOB}"
    )
    rt, mem, ok = run_cmd(cmd_diamond, log_file, "DIAMOND Blastx")
    result["runtime_s"] += rt; result["peak_mem_mb"] = max(result["peak_mem_mb"], mem)
    
    if not ok: 
        result["status"] = "Fail_DIAMOND"; return result

    # --- Step 4: Parse Results (Generate Counts) ---
    # Simple Python parser to count species from DIAMOND output
    # Assuming standard SAMSA2 parsing logic (aggregating hits)
    try:
        counts = {}
        # Note: In standard SAMSA2, 'stitle' is often used. 
        # Here we assume the m8 output is processed or we run a quick lookup if needed.
        # For benchmark script consistency, we'll simulate the stats generation step
        # by running a lightweight annotation lookup if m8 doesn't contain names directly.
        # However, typically SAMSA2 uses the .m8 file directly.
        
        # NOTE: For this standardized script, we assume the .m8 file is the final deliverable 
        # or we implement the basic counting if 'stitle' was in outfmt (it isn't by default in 6).
        # Your script used a second DIAMOND run for names. We will replicate that for completeness.
        
        temp_names = tmp_dir / "temp_names.txt"
        cmd_annot = (
            f"{DIAMOND_EXEC} blastx --db {DIAMOND_DB} --query {merged_fq} --outfmt 6 stitle "
            f"--out {temp_names} --threads {THREADS_PER_JOB} --top 1 --block-size 4.0 --quiet"
        )
        rt, mem, ok = run_cmd(cmd_annot, log_file, "Annotation Lookup")
        result["runtime_s"] += rt; result["peak_mem_mb"] = max(result["peak_mem_mb"], mem)

        if ok and temp_names.exists():
            with open(temp_names, "r") as f:
                for line in f:
                    line = line.strip()
                    if "[" in line and line.endswith("]"):
                        org = line.split("[")[-1][:-1]
                        counts[org] = counts.get(org, 0) + 1
            
            with open(out_counts, "w") as f:
                for org, count in sorted(counts.items(), key=lambda x: x[1], reverse=True):
                    f.write(f"{org}\t{count}\n")
            result["status"] = "Success"
        else:
            result["status"] = "Fail_Stats"

    except Exception as e:
        with open(log_file, "a") as f: f.write(f"\n[ERROR] Parsing failed: {e}\n")
        result["status"] = "Fail_Parse"

    # Cleanup
    shutil.rmtree(tmp_dir, ignore_errors=True)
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
    with open(BASE_OUT / "samsa2_benchmark.tsv", "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=["sample", "data_type", "runtime_s", "peak_mem_mb", "status"], delimiter="\t")
        writer.writeheader()
        if results: writer.writerows(results)

if __name__ == "__main__":
    main()