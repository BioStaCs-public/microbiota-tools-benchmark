import os
import time
import subprocess
from pathlib import Path
import csv
import multiprocessing as mp
import shutil

"""
============================================================
Script Name: run_sourmash_pipeline.py
Description: Sourmash v4 taxonomic profiling pipeline.
Workflow:
  1. Extract FASTQ from BAM
  2. Compute MinHash signatures (sketch dna)
  3. Classify against GTDB (gather)
  4. Annotate and Summarize Taxonomy (tax metagenome)
  5. Extract Genus-level profiles
============================================================
"""

# ================= CONFIGURATION =================

# 1. System Paths
INPUT_ROOT = Path("/path/to/processed_data/vector_removed")
BASE_OUT = Path("/path/to/processed_data/sourmash_v4")

# Databases
DB_PATH = Path("/path/to/sourmash/gtdb-rs226-k31.dna.rocksdb")
TAXONOMY_SQLDB = Path("/path/to/sourmash/gtdb-rs226.taxonomy.sqldb")

# Tools
SAMTOOLS_EXEC = "samtools"
SOURMASH_EXEC = "sourmash"

# 2. Resources
MAX_JOBS = 3           # Parallel samples
THREADS_PER_JOB = 1    # Sourmash is efficient; often 1 thread is enough for gather/tax

# 3. Parameters
# k=31, scaled=1000 is standard for species-level ID
SKETCH_PARAMS = "k=31,scaled=1000,abund"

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

def extract_genus_from_tax_summary(sample_id, data_type, tax_summary_csv, genus_profile, genus_pa, log_file):
    """Parse 'tax metagenome' CSV output to extract Genus-level stats"""
    genus_rows = []
    try:
        with open(tax_summary_csv, "r") as fin:
            reader = csv.DictReader(fin)
            for row in reader:
                if row.get("rank") == "genus":
                    # Handle varying column names across versions
                    frac = float(row.get("fraction", 0) or 0)
                    lineage = row.get("lineage") or row.get("name") or row.get("taxname") or ""
                    
                    genus_rows.append({
                        "sample": sample_id,
                        "data_type": data_type,
                        "rank": "genus",
                        "genus_lineage": lineage,
                        "fraction": frac,
                        "f_weighted_at_rank": row.get("f_weighted_at_rank") or row.get("f_weighted") or 0,
                        "present": 1 if frac > 0 else 0,
                        "taxid": row.get("taxid", "")
                    })

        # Write Profile
        with open(genus_profile, "w", newline="") as fout:
            writer = csv.DictWriter(fout, fieldnames=genus_rows[0].keys(), delimiter="\t")
            writer.writeheader()
            writer.writerows(genus_rows)

        # Write Presence/Absence
        seen = set()
        with open(genus_pa, "w", newline="") as fout:
            writer = csv.DictWriter(fout, fieldnames=["sample", "data_type", "genus_lineage"], delimiter="\t")
            writer.writeheader()
            for row in genus_rows:
                if row["present"] == 1 and row["genus_lineage"] not in seen:
                    writer.writerow({"sample": sample_id, "data_type": data_type, "genus_lineage": row["genus_lineage"]})
                    seen.add(row["genus_lineage"])
        return True
        
    except Exception as e:
        with open(log_file, "a") as f: f.write(f"\n[ERROR] Genus extraction failed: {e}\n")
        return False

# ================= WORKER FUNCTION =================

def process_sample(task):
    s_id, dtype, bam_path = task
    
    # Setup
    s_dir = BASE_OUT / dtype / s_id
    s_dir.mkdir(parents=True, exist_ok=True)
    log_file = s_dir / f"{s_id}_sourmash.log"
    
    fq_r1 = s_dir / "R1.fq"
    fq_r2 = s_dir / "R2.fq"
    sig_out = s_dir / f"{s_id}.sig"
    gather_csv = s_dir / f"{s_id}.gather.csv"
    tax_base = s_dir / f"{s_id}.tax"
    
    # Check completion
    genus_out = s_dir / f"{s_id}.genus.profile.tsv"
    if genus_out.exists() and genus_out.stat().st_size > 50:
        return { "sample": s_id, "data_type": dtype, "status": "Skipped", "runtime_s": 0, "peak_mem_mb": 0 }

    print(f"[START] {dtype} - {s_id}")
    
    result = {
        "sample": s_id, "data_type": dtype,
        "runtime_s": 0, "peak_mem_mb": 0, "status": "Started"
    }

    # --- Step 1: Extract FASTQ ---
    cmd_ext = f"{SAMTOOLS_EXEC} fastq -@ 4 -n -1 {fq_r1} -2 {fq_r2} -0 /dev/null -s /dev/null {bam_path}"
    rt, mem, ok = run_cmd(cmd_ext, log_file, "Extract FASTQ")
    result["runtime_s"] += rt; result["peak_mem_mb"] = max(result["peak_mem_mb"], mem)
    if not ok: 
        result["status"] = "Fail_Extract"; return result

    # --- Step 2: Sketch ---
    cmd_sketch = f"{SOURMASH_EXEC} sketch dna {fq_r1} {fq_r2} -p {SKETCH_PARAMS} -o {sig_out} --name {s_id}"
    rt, mem, ok = run_cmd(cmd_sketch, log_file, "Sketch")
    result["runtime_s"] += rt; result["peak_mem_mb"] = max(result["peak_mem_mb"], mem)
    
    # Cleanup FASTQ immediately
    for f in [fq_r1, fq_r2]:
        if f.exists(): os.remove(f)
        
    if not ok: 
        result["status"] = "Fail_Sketch"; return result

    # --- Step 3: Gather ---
    cmd_gather = f"{SOURMASH_EXEC} gather {sig_out} {DB_PATH} -o {gather_csv}"
    rt, mem, ok = run_cmd(cmd_gather, log_file, "Gather")
    result["runtime_s"] += rt; result["peak_mem_mb"] = max(result["peak_mem_mb"], mem)
    
    if not ok: result["status"] = "Fail_Gather"; return result
    if not gather_csv.exists() or gather_csv.stat().st_size == 0:
        result["status"] = "No_Matches"; return result

    # --- Step 4: Tax Annotate & Metagenome ---
    # Annotate (creates directory with annotated CSVs)
    cmd_anno = f"{SOURMASH_EXEC} tax annotate --gather-csv {gather_csv} --taxonomy {TAXONOMY_SQLDB} -o {s_dir}"
    run_cmd(cmd_anno, log_file, "Tax Annotate") # Optional, not critical if it fails but helps metagenome step

    # Tax Metagenome (Summarize)
    cmd_tax = f"{SOURMASH_EXEC} tax metagenome --gather-csv {gather_csv} --taxonomy {TAXONOMY_SQLDB} -F csv_summary --output-base {tax_base}"
    rt, mem, ok = run_cmd(cmd_tax, log_file, "Tax Metagenome")
    result["runtime_s"] += rt; result["peak_mem_mb"] = max(result["peak_mem_mb"], mem)

    # Identify output file (version dependent)
    tax_sum = s_dir / f"{s_id}.tax.csv_summary.csv"
    if not tax_sum.exists(): tax_sum = s_dir / f"{s_id}.tax.summarized.csv"

    if ok and tax_sum.exists():
        # Extract Genus
        genus_pa = s_dir / f"{s_id}.genus.presence_absence.tsv"
        extract_genus_from_tax_summary(s_id, dtype, tax_sum, genus_out, genus_pa, log_file)
        result["status"] = "Success"
    else:
        result["status"] = "Fail_TaxSummary"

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
    with open(BASE_OUT / "sourmash_benchmark.tsv", "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=["sample", "data_type", "runtime_s", "peak_mem_mb", "status"], delimiter="\t")
        writer.writeheader()
        if results: writer.writerows(results)

if __name__ == "__main__":
    main()