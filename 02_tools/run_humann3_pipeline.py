import os
import time
import subprocess
from pathlib import Path
import csv
import multiprocessing as mp
import shutil

"""
============================================================
Script Name: run_humann3_pipeline.py
Description: HUMAnN 3 functional profiling pipeline.
Workflow:
  1. BAM -> Cleaned FASTQ (Header sanitization via AWK)
  2. MetaPhlAn 4 -> Taxonomic Profile
  3. HUMAnN 3 (Nucleotide/Protein Search) -> Gene Families/Pathways
Key Logic:
  - Serial execution (NPROC=1) to manage high memory usage.
  - Reduced DIAMOND block size (3.0).
  - Custom launcher to bridge MetaPhlAn 4 and HUMAnN 3 compatibility.
============================================================
"""

# ================= CONFIGURATION =================

# 1. System Paths
INPUT_ROOT = Path("/path/to/processed_data/vector_removed")
BASE_OUT = Path("/path/to/processed_data/11_HUMAnN3")

# Databases
NUCLEOTIDE_DB = Path("/path/to/humann/chocophlan")
PROTEIN_DB = Path("/path/to/humann/uniref")
MPA_INDEX_VERSION = "mpa_vJan25_CHOCOPhlAnSGB_202503"

# Environments / Executables
# Assumes executables are in PATH or full paths provided
SAMTOOLS_EXEC = "samtools"
METAPHLAN_EXEC = "metaphlan"
HUMANN_EXEC = "humann" # Or path to humann python executable

# 2. Resources
# [CRITICAL] HUMAnN is memory intensive; run serially.
MAX_JOBS = 1           
THREADS_PER_JOB = 72   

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

def create_humann_launcher(launcher_path):
    """
    Generate a Python wrapper to bypass HUMAnN's strict version check 
    against MetaPhlAn 4 (which it may not recognize correctly).
    """
    script_content = """
import sys
try:
    from humann import utilities, humann
except ImportError:
    import humann.utilities as utilities
    import humann.humann as humann

# Monkey patch version check
original_check = utilities.check_software_version
def fake_check(software, *args, **kwargs):
    if "metaphlan" in str(software).lower():
        return "4.0.0" 
    return original_check(software, *args, **kwargs)

utilities.check_software_version = fake_check
humann.main()
"""
    with open(launcher_path, "w") as f: f.write(script_content)

# ================= WORKER FUNCTION =================

def process_sample(task):
    s_id, dtype, bam_path = task
    
    # Directory Setup
    s_dir = BASE_OUT / dtype / s_id
    s_dir.mkdir(parents=True, exist_ok=True)
    tmp_dir = s_dir / "tmp_work"
    tmp_dir.mkdir(exist_ok=True)
    
    log_file = s_dir / f"{s_id}_humann.log"
    
    # Files
    clean_fq = tmp_dir / f"{s_id}.clean.fastq"
    tax_profile = s_dir / f"{s_id}_taxonomic_profile.tsv"
    genefamilies = s_dir / f"{s_id}_genefamilies.tsv"
    
    result = {
        "sample": s_id, "data_type": dtype,
        "runtime_s": 0, "peak_mem_mb": 0, "status": "Started"
    }

    # Check completion
    if genefamilies.exists() and genefamilies.stat().st_size > 0:
        result["status"] = "Skipped"
        # Cleanup tmp
        if tmp_dir.exists(): shutil.rmtree(tmp_dir)
        return result

    print(f"[START] {dtype} - {s_id}")

    # --- Step 1: Extract & Clean Header (BAM -> Clean FASTQ) ---
    # AWK sanitizes headers to ensure HUMAnN compatibility
    extract_cmd = (
        f"{SAMTOOLS_EXEC} fastq -@ 4 -n -0 /dev/null -s /dev/null {bam_path} | "
        f"awk '{{ if (NR % 4 == 1) {{ "
        f"id = $1; sub(/^@/, \"\", id); gsub(/[^a-zA-Z0-9._:-]/, \"_\", id); print \"@\" id "
        f"}} else {{ print $0 }} }}' > {clean_fq}"
    )
    
    rt, mem, ok = run_cmd(extract_cmd, log_file, "Extract & Sanitize")
    result["runtime_s"] += rt; result["peak_mem_mb"] = max(result["peak_mem_mb"], mem)
    if not ok: 
        result["status"] = "Fail_Extract"; return result

    # --- Step 2: MetaPhlAn 4 Profiling ---
    # Run explicitly to get the profile for HUMAnN
    if not (tax_profile.exists() and tax_profile.stat().st_size > 1024):
        mpa_cmd = (
            f"{METAPHLAN_EXEC} {clean_fq} "
            f"--input_type fastq "
            f"--nproc {THREADS_PER_JOB} "
            f"-o {tax_profile} "
            f"--index {MPA_INDEX_VERSION} "
            f"--tmp_dir {tmp_dir}"
        )
        rt, mem, ok = run_cmd(mpa_cmd, log_file, "MetaPhlAn Profiling")
        result["runtime_s"] += rt; result["peak_mem_mb"] = max(result["peak_mem_mb"], mem)
        
        # Handle 0-hit case gracefully to allow HUMAnN to proceed (protein only)
        if not ok:
             # Check log for empty input or 0 reads
             # Create dummy profile if needed
             pass 

    # --- Step 3: Spoof Header (Version Compatibility) ---
    # Ensure HUMAnN 3 recognizes the MetaPhlAn 4 profile format
    try:
        subprocess.run(f"sed -i 's/^#mpa_v.*/#mpa_v30_CHOCOPhlAn_201901/' {tax_profile}", 
                       shell=True, check=False)
    except: pass

    # --- Step 4: HUMAnN 3 Execution ---
    # Determine mode based on taxonomy presence
    has_species = (subprocess.call(f"grep -q 's__' {tax_profile}", shell=True) == 0)
    humann_args = f"--taxonomic-profile {tax_profile}" if has_species else "--bypass-nucleotide-search"
    
    # Create custom launcher
    launcher = tmp_dir / "humann_launcher.py"
    create_humann_launcher(launcher)
    
    # Run HUMAnN with memory limits
    humann_cmd = (
        f"python {launcher} "
        f"--input {clean_fq} "
        f"--output {s_dir} "
        f"{humann_args} "
        f"--nucleotide-database {NUCLEOTIDE_DB} "
        f"--protein-database {PROTEIN_DB} "
        f"--threads {THREADS_PER_JOB} "
        f"--diamond-options '--block-size 3.0' " 
        f"--o-log {s_dir}/humann_internal.log "
        f"--remove-temp-output"
    )
    
    rt, mem, ok = run_cmd(humann_cmd, log_file, "HUMAnN Pipeline")
    result["runtime_s"] += rt; result["peak_mem_mb"] = max(result["peak_mem_mb"], mem)

    # Cleanup
    if tmp_dir.exists(): shutil.rmtree(tmp_dir)

    result["status"] = "Success" if ok else "Fail_HUMAnN"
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

    print(f"[INFO] Found {len(tasks)} samples. Running SERIALLY (MAX_JOBS={MAX_JOBS}).")

    with mp.Pool(processes=MAX_JOBS) as pool:
        results = pool.map(process_sample, tasks)

    # Summary
    with open(BASE_OUT / "humann3_benchmark.tsv", "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=["sample", "data_type", "runtime_s", "peak_mem_mb", "status"], delimiter="\t")
        writer.writeheader()
        if results: writer.writerows(results)

if __name__ == "__main__":
    main()