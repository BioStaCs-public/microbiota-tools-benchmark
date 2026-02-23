import os
import time
import subprocess
from pathlib import Path
import shutil
import sys

"""
============================================================
Script Name: run_qiime2_16s_pipeline.py
Description: QIIME 2 pipeline for 16S rRNA analysis (Benchmark Version)
Workflow: BAM -> FASTQ -> Import -> Cutadapt -> DADA2 -> Taxonomy (NCBI)
============================================================
"""

# ================= CONFIGURATION =================

# 1. Paths (Please adjust to your environment)
# Input directory containing vector-depleted BAM files
INPUT_ROOT = Path("/path/to/processed_data/04_vector_removed")

# Output directory
BASE_OUT = Path("/path/to/processed_data/QIIME2/16s_NCBI")
FASTQ_DIR = BASE_OUT / "temp_fastqs"

# Tools
SAMTOOLS_EXEC = "samtools" # Ensure samtools is in PATH

# QIIME 2 Environment Name
ENV_16S_NAME = "qiime2-amplicon-2025.7"

# Database Path (Updated to NCBI RefSeq as per script logic)
DB_16S_CLASSIFIER = Path("/path/to/database/qiime2/ncbi-refseq-16s-V4-515f-806r-classifier.qza")

# 2. Resources
THREADS = 36
SAMTOOLS_THREADS = 2 

# 3. Parameters
# DADA2 Truncation (Based on quality profile)
PARAMS = {
    "trunc_len_f": 223,
    "trunc_len_r": 222
}

# Updated Primers (515F/806R with degenerate bases)
PRIMERS = {
    "front_f": "GTGYCAGCMGCCGCGGTAA",
    "front_r": "GGACTACNVGGGTWTCTAAT"
}

# 4. Global Benchmark Log
BENCHMARKS = []

# ================= UTILITY FUNCTIONS =================

def wrap_conda_cmd(base_cmd: str) -> str:
    """Wrap command to run inside specific Conda environment"""
    return f"conda run -n {ENV_16S_NAME} {base_cmd}"

def run_cmd(cmd, log_file: Path, step_name: str):
    """Execute command with runtime and peak memory monitoring"""
    start_t = time.time()
    # Using /usr/bin/time -v for system-level resource tracking
    timed_cmd = f"/usr/bin/time -v {cmd}"
    print(f"  [EXEC] {step_name}...")

    peak_mem_kb = 0

    with open(log_file, "a") as f:
        f.write(f"\n{'='*60}\n[STEP] {step_name}\n[TIME] {time.ctime()}\n[CMD] {timed_cmd}\n{'='*60}\n")
        f.flush()

        proc = subprocess.Popen(
            timed_cmd,
            shell=True,
            executable='/bin/bash',
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            text=True
        )

        while True:
            line = proc.stdout.readline()
            if not line and proc.poll() is not None:
                break
            if line:
                f.write(line)
                if "Maximum resident set size" in line:
                    try:
                        parts = line.strip().split(':')
                        if len(parts) > 1:
                            peak_mem_kb = int(parts[1].strip())
                    except: pass

        proc.wait()

    duration = int(time.time() - start_t)
    peak_mb = round(peak_mem_kb / 1024, 2)
    status = "Success" if proc.returncode == 0 else "Failed"

    BENCHMARKS.append({
        "step": step_name,
        "threads": THREADS,
        "runtime_s": duration,
        "peak_mem_mb": peak_mb,
        "status": status
    })

    return proc.returncode == 0

def extract_fastq_serial(s_id: str, bam_path: Path, log_file: Path):
    """STEP 0: Extract FASTQ from BAM (Serial)"""
    r1 = FASTQ_DIR / f"{s_id}_R1.fastq.gz"
    r2 = FASTQ_DIR / f"{s_id}_R2.fastq.gz"

    if r1.exists() and r2.exists():
        return (s_id, r1, r2)

    cmd = (
        f"{SAMTOOLS_EXEC} fastq "
        f"-@ {SAMTOOLS_THREADS} -n "
        f"-1 {r1} -2 {r2} "
        f"-0 /dev/null -s /dev/null "
        f"{bam_path}"
    )

    ok = run_cmd(cmd, log_file, f"STEP0 BAM->FASTQ {s_id}")
    if ok and r1.exists() and r2.exists():
        return (s_id, r1, r2)
    return None

def export_all_levels(table_qza: Path, taxonomy_qza: Path, output_dir: Path, log_file: Path):
    """STEP 4: Export Taxonomy Tables (Levels 1-7)"""
    LEVELS = {
        1: "Domain", 2: "Phylum", 3: "Class", 4: "Order",
        5: "Family", 6: "Genus", 7: "Species"
    }

    export_root = output_dir / "05_all_levels_tables"
    export_root.mkdir(parents=True, exist_ok=True)

    print("[INFO] Exporting multi-level tables...")

    for level, name in LEVELS.items():
        temp_collapsed = export_root / f"temp_L{level}.qza"
        temp_percent = export_root / f"temp_L{level}_rel.qza"
        cnt_out = export_root / f"Level-{level}_{name}_Counts.tsv"
        rel_out = export_root / f"Level-{level}_{name}_Relative.tsv"

        # 1. Collapse Counts
        run_cmd(wrap_conda_cmd(
            f"qiime taxa collapse --i-table {table_qza} --i-taxonomy {taxonomy_qza} "
            f"--p-level {level} --o-collapsed-table {temp_collapsed}"
        ), log_file, f"STEP4 Collapse Level {level}")

        # Export Counts
        exp_cnt = export_root / f"temp_cnt_L{level}"
        run_cmd(wrap_conda_cmd(f"qiime tools export --input-path {temp_collapsed} --output-path {exp_cnt}"), log_file, f"Export L{level}")
        
        if (exp_cnt / "feature-table.biom").exists():
            run_cmd(wrap_conda_cmd(f"biom convert -i {exp_cnt}/feature-table.biom -o {cnt_out} --to-tsv"), log_file, f"Convert L{level}")

        # 2. Relative Frequency
        run_cmd(wrap_conda_cmd(
            f"qiime feature-table relative-frequency --i-table {temp_collapsed} --o-relative-frequency-table {temp_percent}"
        ), log_file, f"STEP4 Relative Level {level}")

        # Export Relative
        exp_pct = export_root / f"temp_pct_L{level}"
        run_cmd(wrap_conda_cmd(f"qiime tools export --input-path {temp_percent} --output-path {exp_pct}"), log_file, f"Export Rel L{level}")
        
        if (exp_pct / "feature-table.biom").exists():
            run_cmd(wrap_conda_cmd(f"biom convert -i {exp_pct}/feature-table.biom -o {rel_out} --to-tsv"), log_file, f"Convert Rel L{level}")

        # Cleanup
        for p in [temp_collapsed, temp_percent]: 
            if p.exists(): os.remove(p)
        for d in [exp_cnt, exp_pct]:
            if d.exists(): shutil.rmtree(d)

def write_benchmark_summary(output_dir: Path):
    """STEP 6: Save Benchmark Data"""
    out_path = output_dir / "qiime2_benchmark_summary.tsv"
    with open(out_path, "w") as f:
        f.write("step\tthreads\truntime_s\tpeak_mem_mb\tstatus\n")
        for row in BENCHMARKS:
            f.write(f"{row['step']}\t{row['threads']}\t{row['runtime_s']}\t{row['peak_mem_mb']}\t{row['status']}\n")

# ================= MAIN =================

def main():
    if not INPUT_ROOT.exists():
        print(f"[Error] Input not found: {INPUT_ROOT}")
        return

    BASE_OUT.mkdir(parents=True, exist_ok=True)
    FASTQ_DIR.mkdir(parents=True, exist_ok=True)
    log_file = BASE_OUT / "qiime2_16s_pipeline.log"

    # --- Sample Discovery ---
    tasks = []
    data_type_dir = INPUT_ROOT / "16sRNA"
    if data_type_dir.is_dir():
        for sample_dir in data_type_dir.iterdir():
            # Find vector-depleted BAM
            bam = list(sample_dir.glob("*.vector_unmapped.PE.bam"))
            if bam:
                tasks.append((sample_dir.name, bam[0]))

    if not tasks:
        print("[ERROR] No 16S samples found.")
        return

    # --- STEP 0: BAM -> FASTQ ---
    valid_fastqs = []
    for s_id, bam_path in tasks:
        res = extract_fastq_serial(s_id, bam_path, log_file)
        if res: valid_fastqs.append(res)

    # Generate Manifest
    manifest_path = BASE_OUT / "manifest.tsv"
    with open(manifest_path, "w") as f:
        f.write("sample-id\tforward-absolute-filepath\treverse-absolute-filepath\n")
        for s_id, r1, r2 in valid_fastqs:
            f.write(f"{s_id}\t{r1.resolve()}\t{r2.resolve()}\n")

    # --- STEP 1: Import ---
    demux_qza = BASE_OUT / "demux.qza"
    run_cmd(wrap_conda_cmd(
        f"qiime tools import --type 'SampleData[PairedEndSequencesWithQuality]' "
        f"--input-path {manifest_path} --output-path {demux_qza} "
        f"--input-format PairedEndFastqManifestPhred33V2"
    ), log_file, "STEP1 Import Data")

    # --- STEP 1.5: Cutadapt Trim Primers ---
    demux_trimmed_qza = BASE_OUT / "demux_trimmed.qza"
    run_cmd(wrap_conda_cmd(
        f"qiime cutadapt trim-paired --i-demultiplexed-sequences {demux_qza} "
        f"--p-front-f {PRIMERS['front_f']} --p-front-r {PRIMERS['front_r']} "
        f"--p-match-adapter-wildcards --p-match-read-wildcards "
        f"--p-cores {THREADS} --o-trimmed-sequences {demux_trimmed_qza}"
    ), log_file, "STEP1.5 Cutadapt Trim Primers")

    # --- STEP 2: DADA2 ---
    table_qza = BASE_OUT / "table.qza"
    rep_seqs_qza = BASE_OUT / "rep-seqs.qza"
    stats_qza = BASE_OUT / "dada2_stats.qza"
    
    run_cmd(wrap_conda_cmd(
        f"qiime dada2 denoise-paired --i-demultiplexed-seqs {demux_trimmed_qza} "
        f"--p-trunc-len-f {PARAMS['trunc_len_f']} --p-trunc-len-r {PARAMS['trunc_len_r']} "
        f"--p-n-threads {THREADS} --o-table {table_qza} "
        f"--o-representative-sequences {rep_seqs_qza} --o-denoising-stats {stats_qza}"
    ), log_file, "STEP2 DADA2")

    # --- STEP 3: Taxonomy (NCBI) ---
    taxonomy_qza = BASE_OUT / "taxonomy.qza"
    run_cmd(wrap_conda_cmd(
        f"qiime feature-classifier classify-sklearn --i-classifier {DB_16S_CLASSIFIER} "
        f"--i-reads {rep_seqs_qza} --o-classification {taxonomy_qza} --p-n-jobs {THREADS}"
    ), log_file, "STEP3 Taxonomy")

    # --- STEP 4: Export ---
    export_all_levels(table_qza, taxonomy_qza, BASE_OUT, log_file)

    # --- STEP 6: Benchmark Summary ---
    write_benchmark_summary(BASE_OUT)
    print(f"[FINISHED] Pipeline completed. Output: {BASE_OUT}")

if __name__ == "__main__":
    main()