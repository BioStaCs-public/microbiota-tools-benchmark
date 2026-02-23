#!/usr/bin/env python3
import argparse
import subprocess
from pathlib import Path
import csv
import re
from collections import defaultdict
import shutil

"""
============================================================
Script Name: run_qiime2_postprocess.py
Description: Post-processing for QIIME 2 Shotgun (Moshpit) results.
             1. Extracts Kraken 2 reports from .qza artifacts.
             2. Builds a mapping of Genus Name -> NCBI TaxID.
             3. Joins TaxIDs to Genus-level abundance tables.
============================================================
"""

# ================= CONFIGURATION =================

# Default Apptainer Image (Can be overridden by arguments)
DEFAULT_SIF = "/path/to/containers/qiime2-moshpit-2025.7.sif"
DEFAULT_BIND = "/path/to/QIIME2_bind_dir"

# ================= UTILITY FUNCTIONS =================

def wrap_apptainer_cmd(base_cmd: str, sif_path: Path, bind_dir: str) -> str:
    """Run command inside Apptainer container"""
    return f"apptainer exec --bind {bind_dir} --cleanenv {sif_path} {base_cmd}"

def safe_mkdir(p: Path):
    p.mkdir(parents=True, exist_ok=True)

def find_header_line_idx(tsv_path: Path) -> int:
    """Find line index of #OTU ID header in BIOM-converted TSV"""
    with open(tsv_path, "r") as f:
        for i, line in enumerate(f):
            if line.startswith("#OTU ID"):
                return i
    raise ValueError(f"Cannot find '#OTU ID' header in {tsv_path}")

def extract_genus_from_taxpath(taxpath: str) -> str:
    """Extract genus name from QIIME 2 taxonomy string (e.g., '...;g__Borreliella;...')"""
    s = (taxpath or "").strip()
    m = re.search(r"(?:^|;)\s*g__([^;]+)", s)
    if m:
        genus = m.group(1).strip()
        return genus if genus else ""
    return ""

def detect_genus_tables(data_dir: Path):
    """Locate Level-6/7 (Genus) tables in the export directory"""
    root = data_dir / "05_all_levels_tables"
    if not root.exists(): return []
    # Match files containing 'Genus' (case insensitive if needed, but usually capitalized in Q2)
    return sorted([p for p in root.rglob("*.tsv") if "Genus" in p.name])

# ================= STEP 1: MAP BUILDER =================

def export_kraken2_reports(kraken2_qza: Path, export_dir: Path, sif_path: Path, bind_dir: str):
    """Export raw Kraken 2 report text files from QZA artifact"""
    safe_mkdir(export_dir)
    cmd = f"qiime tools export --input-path {kraken2_qza} --output-path {export_dir}"
    subprocess.run(wrap_apptainer_cmd(cmd, sif_path, bind_dir), shell=True, check=True, stdout=subprocess.DEVNULL)

def parse_kraken2_report_file(fp: Path, genus2taxids: dict):
    """Parse standard Kraken 2 report format for Genus (G) level TaxIDs"""
    with open(fp, "r") as f:
        for line in f:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 6: continue
            
            # Format: pct, reads_rooted, reads_direct, rank, taxid, name
            rank_code = parts[3].strip()
            taxid = parts[4].strip()
            name = parts[5].strip()

            if rank_code == "G" and taxid.isdigit() and name:
                genus2taxids[name].add(int(taxid))

def build_genus_taxid_map(export_dir: Path):
    """Scan all exported reports to build comprehensive Genus->TaxID map"""
    genus2taxids = defaultdict(set)
    for fp in export_dir.rglob("*"):
        if fp.is_file() and "report" in fp.name: # Basic filter
            try: parse_kraken2_report_file(fp, genus2taxids)
            except: pass
    return genus2taxids

def write_genus_taxid_map(genus2taxids, out_dir: Path):
    """Save mapping to TSV"""
    safe_mkdir(out_dir)
    map_tsv = out_dir / "genus_taxid_map.tsv"
    
    with open(map_tsv, "w", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["Genus", "Genus_TaxID", "Num_TaxIDs"])
        for genus in sorted(genus2taxids.keys()):
            taxids = sorted(genus2taxids[genus])
            # Handle potential ambiguity (though rare at genus level in one DB)
            taxid_str = ",".join(map(str, taxids))
            w.writerow([genus, taxid_str, len(taxids)])
    return map_tsv

def load_genus_taxid_map(map_tsv: Path):
    """Load mapping into dictionary"""
    genus2taxid = {}
    with open(map_tsv, "r") as f:
        reader = csv.DictReader(f, delimiter="\t")
        for row in reader:
            g = row.get("Genus", "").strip()
            t = row.get("Genus_TaxID", "").strip()
            if g: genus2taxid[g] = t
    return genus2taxid

# ================= STEP 2: TABLE JOINER =================

def join_genus_taxid_to_table(in_tsv: Path, genus2taxid: dict, out_tsv: Path):
    """Add Genus and TaxID columns to abundance table"""
    if out_tsv.exists(): return # Skip if exists
    
    header_idx = find_header_line_idx(in_tsv)
    lines = in_tsv.read_text().splitlines()
    
    pre_header = lines[:header_idx]
    header = lines[header_idx].split("\t")
    body = lines[header_idx + 1:]

    stats = {"rows": 0, "missing_taxid": 0}

    with open(out_tsv, "w", newline="") as f:
        # Write pre-header comments
        for line in pre_header: f.write(line + "\n")
        
        # Write new header
        new_header = ["Genus", "Genus_TaxID"] + header
        f.write("\t".join(new_header) + "\n")

        # Process data rows
        for line in body:
            if not line or line.startswith("#"): continue
            parts = line.split("\t")
            if len(parts) < 2: continue

            taxpath = parts[0]
            genus = extract_genus_from_taxpath(taxpath)
            taxid = genus2taxid.get(genus, "")
            
            if not taxid and genus: stats["missing_taxid"] += 1
            
            out_row = [genus, taxid] + parts
            f.write("\t".join(out_row) + "\n")
            stats["rows"] += 1
            
    return stats

# ================= WORKFLOW =================

def process_dir(data_dir: Path, sif_path: Path, bind_dir: str):
    data_dir = data_dir.expanduser().resolve()
    if not data_dir.exists():
        print(f"[WARN] Directory not found: {data_dir}")
        return

    kraken2_qza = data_dir / "kraken2_reports.qza"
    if not kraken2_qza.exists():
        print(f"[WARN] Skipping {data_dir.name}, kraken2_reports.qza not found.")
        return

    # Setup Output Directories
    map_out_dir = data_dir / "06_genus_taxid_map"
    join_out_dir = data_dir / "07_genus_tables_with_taxid"
    safe_mkdir(map_out_dir)
    safe_mkdir(join_out_dir)

    print(f"[INFO] Processing {data_dir.name}...")

    # 1. Export Reports
    export_dir = map_out_dir / "exported_reports"
    if not export_dir.exists() or not any(export_dir.iterdir()):
        print(f"  [EXEC] Exporting Kraken 2 reports...")
        export_kraken2_reports(kraken2_qza, export_dir, sif_path, bind_dir)
    
    # 2. Build Map
    map_tsv = map_out_dir / "genus_taxid_map.tsv"
    if not map_tsv.exists():
        print(f"  [EXEC] Building Genus->TaxID map...")
        genus2taxids = build_genus_taxid_map(export_dir)
        write_genus_taxid_map(genus2taxids, map_out_dir)
    
    genus2taxid = load_genus_taxid_map(map_tsv)

    # 3. Join Tables
    genus_tables = detect_genus_tables(data_dir)
    if not genus_tables:
        print(f"  [WARN] No genus-level tables found in {data_dir}")
        return

    print(f"  [EXEC] Joining TaxIDs to {len(genus_tables)} tables...")
    for in_tsv in genus_tables:
        out_tsv = join_out_dir / f"{in_tsv.stem}_with_taxid.tsv"
        try:
            stats = join_genus_taxid_to_table(in_tsv, genus2taxid, out_tsv)
            if stats:
                print(f"    - {in_tsv.name} -> Done (Rows: {stats['rows']}, MissingIDs: {stats['missing_taxid']})")
        except Exception as e:
            print(f"    - {in_tsv.name} -> Failed: {e}")

# ================= MAIN =================

def main():
    parser = argparse.ArgumentParser(description="QIIME 2 Post-Processing: Add TaxIDs to Genus Tables")
    parser.add_argument("--dirs", nargs="+", required=True, help="Input directories (e.g. .../WGS .../WTS)")
    parser.add_argument("--sif", type=Path, default=DEFAULT_SIF, help="Path to QIIME 2 SIF image")
    parser.add_argument("--bind", default=DEFAULT_BIND, help="Apptainer bind directory")
    args = parser.parse_args()

    sif_path = args.sif.expanduser().resolve()
    if not sif_path.exists():
        raise FileNotFoundError(f"Container image not found: {sif_path}")

    print("============================================================")
    print(" QIIME 2 Post-Processing Pipeline")
    print("============================================================")

    for d in args.dirs:
        process_dir(Path(d), sif_path, args.bind)

    print("\n[FINISHED] All tasks completed.")

if __name__ == "__main__":
    main()