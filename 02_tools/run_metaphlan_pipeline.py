import os
import time
import subprocess
from pathlib import Path
import csv
import multiprocessing as mp
import shutil

"""
============================================================
Script Name: run_metaphlan_pipeline.py
Description: MetaPhlAn 4 taxonomic profiling pipeline with explicit mapping.
Workflow:
  1. Extract FASTQ from BAM (R1 & R2)
  2. Calculate Total Reads (for normalization)
  3. Align reads using Bowtie 2 (Paired-end mode)
  4. Profile SAM file using MetaPhlAn 4
============================================================
"""

# ================= CONFIGURATION =================

# 1. System Paths
INPUT_ROOT = Path("/path/to/processed_data/vector_removed")
BASE_OUT = Path("/path/to/processed_data/MetaPhlAn4")

# Database Paths
# Ensure the directory contains the .pkl and bowtie2 index files
DB_DIR_PATH = Path("/path/to/metaphlan/databases")
DB_INDEX = "mpa_vJan25_CHOCOPhlAnSGB_202503"

# Tools
SAMTOOLS_EXEC = "samtools"
BOWTIE2_EXEC = "bowtie2"
METAPHLAN_EXEC = "metaphlan"

# 2. Resources
MAX_JOBS = 3           # Parallel samples
THREADS_PER_JOB = 36   # Threads per Bowtie2/MetaPhlAn instance

# 3. Parameters
TYPE_PARAMS = {
    "WGS": { "desc": "Standard WGS" },
    "WTS": { "desc": "Standard WTS" }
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

def count_total_reads(fastq_r1):
    """Calculate total paired reads for accurate normalization"""
    try:
        # Count lines in R1, divide by 4 (per read), multiply by 2 (paired)
        # Or just return total reads count (R1 count + R2 count) if expected by tool
        # MetaPhlAn --nreads expects total number of reads in input
        r1_lines = int(subprocess.check_output(f"wc -l < {fastq_r1}", shell=True).strip())
        return (r1_lines // 4) * 2
    except:
        return 0

def check_sam_alignments(sam_file):
    """Quick check if SAM has any alignments"""
    try:
        # Check for any line that is not a header and mapped (flag != 4 usually, or simple awk check)
        # Here checking if 3rd column is not *
        cmd = f"awk '!/^@/ && $3 != \"*\"' {sam_file} | head -n 1"
        output = subprocess.check_output(cmd, shell=True)
        return len(output.strip()) > 0
    except subprocess.CalledProcessError:
        return False

# ================= WORKER FUNCTION =================

def process_sample(task):
    s_id, dtype, bam_path = task
    
    # Setup
    s_dir = BASE_OUT / dtype / s_id
    s_dir.mkdir(parents=True, exist_ok=True)
    tmp_dir = s_dir / "tmp"
    tmp_dir.mkdir(exist_ok=True)
    log_file = s_dir / f"{s_id}_metaphlan.log"
    
    # Files
    fq_r1 = s_dir / "R1.fq"
    fq_r2 = s_dir / "R2.fq"
    sam_file = s_dir / "aligned.sam"
    profile_out = s_dir / f"{s_id}_profile.txt"
    
    result = {
        "sample": s_id, "data_type": dtype,
        "runtime_s": 0, "peak_mem_mb": 0, "status": "Started"
    }

    if profile_out.exists() and profile_out.stat().st_size > 0:
        result["status"] = "Skipped"
        return result

    print(f"[START] {dtype} - {s_id}")

    # --- Step 1: Extract FASTQ ---
    cmd_ext = f"{SAMTOOLS_EXEC} fastq -@ 4 -n -1 {fq_r1} -2 {fq_r2} -0 /dev/null -s /dev/null {bam_path}"
    rt, mem, ok = run_cmd(cmd_ext, log_file, "Extract FASTQ")
    result["runtime_s"] += rt; result["peak_mem_mb"] = max(result["peak_mem_mb"], mem)
    
    if not ok: 
        result["status"] = "Fail_Extract"; return result

    # --- Step 2: Count Reads ---
    total_reads = count_total_reads(fq_r1)
    
    # --- Step 3: Bowtie 2 Alignment ---
    # Explicit mapping to leverage paired-end info
    cmd_bt2 = (
        f"{BOWTIE2_EXEC} --threads {THREADS_PER_JOB} --very-sensitive --no-unal "
        f"-x {DB_DIR_PATH}/{DB_INDEX} -1 {fq_r1} -2 {fq_r2} -S {sam_file}"
    )
    rt, mem, ok = run_cmd(cmd_bt2, log_file, "Bowtie 2 Alignment")
    result["runtime_s"] += rt; result["peak_mem_mb"] = max(result["peak_mem_mb"], mem)
    
    if not ok: 
        result["status"] = "Fail_Bowtie2"; return result

    # Check alignments
    if not check_sam_alignments(sam_file):
        with open(log_file, "a") as f: f.write("\n[WARN] 0 mapped reads.\n")
        # Create empty profile
        with open(profile_out, "w") as f:
            f.write("#SampleID\tMetaphlan_Analysis\n#clade_name\tNCBI_tax_id\trelative_abundance\n")
        
        # Cleanup
        for f in [fq_r1, fq_r2, sam_file]:
            if f.exists(): os.remove(f)
        result["status"] = "No_Alignments"
        return result

    # --- Step 4: MetaPhlAn Profiling ---
    cmd_mpa = (
        f"{METAPHLAN_EXEC} {sam_file} --input_type sam "
        f"--nreads {total_reads} "
        f"--nproc {THREADS_PER_JOB} -o {profile_out} "
        f"--index {DB_INDEX} --db_dir {DB_DIR_PATH} --tmp_dir {tmp_dir}"
    )
    rt, mem, ok = run_cmd(cmd_mpa, log_file, "MetaPhlAn Profiling")
    result["runtime_s"] += rt; result["peak_mem_mb"] = max(result["peak_mem_mb"], mem)

    # Cleanup
    for f in [fq_r1, fq_r2, sam_file]:
        if f.exists(): os.remove(f)
    if tmp_dir.exists(): shutil.rmtree(tmp_dir)

    result["status"] = "Success" if ok else "Fail_MetaPhlAn"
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
    with open(BASE_OUT / "metaphlan_benchmark.tsv", "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=["sample", "data_type", "runtime_s", "peak_mem_mb", "status"], delimiter="\t")
        writer.writeheader()
        if results: writer.writerows(results)

if __name__ == "__main__":
    main()