#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Script: collect_genus_counts.py
Description: 
    Microbiome Genus Counter based on strict filtering logic from Jupyter Notebooks.
    Supports 17 bioinformatics tools.
    
    Changes in this version:
    - Removed all sample exclusion logic (process all found files).
    - Compatible with config files using non-numbered directory paths.
    
Usage: 
    python collect_genus_counts.py --config config.yaml --mode before_vector
    python collect_genus_counts.py --config config.yaml --mode after_vector
"""

import os
import glob
import argparse
import yaml
import pandas as pd
import re
import warnings

# Suppress FutureWarning for clean output
warnings.simplefilter(action='ignore', category=FutureWarning)

# ================= 1. Tool-Specific Processing Functions =================

def process_qiime2(df):
    """
    QIIME 2 Logic:
    - Filter indexes containing 'g__uncultured', 'g__Incertae_Sedis', 'g__Homo'.
    - Filter indexes starting with 'd__Unclassified' or ending with ';__'.
    - Count rows with abundance > 0 for each sample.
    """
    # Set first column as index (OTU ID)
    df = df.set_index(df.columns[0])
    idx = df.index.astype(str)
    
    # 1. Regex filter for unwanted genera
    drop_genus = (
        idx.str.contains(r"(?:^|;)g__uncultured(?:$|;)", regex=True) |
        idx.str.contains(r"(?:^|;)g__Incertae_Sedis(?:$|;)", regex=True) |
        idx.str.contains(r"(?:^|;)g__Homo(?:$|;)", regex=True)
    )
    # 2. Filter unclassified levels
    drop_unclassified = (
        idx.str.startswith("d__Unclassified") |
        idx.str.endswith(";__")
    )
    
    keep = ~(drop_genus | drop_unclassified)
    filtered_df = df.loc[keep]
    
    results = {}
    for col in filtered_df.columns:
        # Skip metadata columns
        if col.lower() in ['taxonomy', 'confidence']: continue
        try:
            # Count non-zero abundances
            count = (pd.to_numeric(filtered_df[col], errors='coerce').fillna(0) > 0).sum()
            results[col] = int(count)
        except:
            pass
    return results

def process_kraken_style(df, tool_name):
    """
    Tools: Kraken2, KrakenUniq, Bracken, Centrifuge
    Logic: Rank == 'G' (Genus), TaxID != 9605 (Homo).
    """
    col_map = {c.lower(): c for c in df.columns}
    rank_col = col_map.get('rank')
    taxid_col = col_map.get('taxid') or col_map.get('tax_id')
    
    # Handle headerless files (Standard Kreport: col3=rank, col4=taxid)
    if rank_col is None and df.shape[1] >= 6:
        rank_col = df.columns[3]
        taxid_col = df.columns[4]

    if rank_col is None: return 0

    # 1. Filter Genus
    genus_df = df[df[rank_col].astype(str).str.strip().str.upper().isin(['G', 'GENUS'])].copy()
    
    # 2. Exclude Homo (TaxID 9605)
    if taxid_col:
        genus_df[taxid_col] = genus_df[taxid_col].astype(str).str.strip()
        genus_df = genus_df[genus_df[taxid_col] != '9605']
        return int(genus_df[taxid_col].nunique())
    
    return len(genus_df)

def process_pathseq(df):
    """
    PathSeq Logic: Type/Rank == 'genus', count unique TaxIDs.
    """
    cols = {c.lower(): c for c in df.columns}
    type_col = cols.get('type') or cols.get('rank')
    taxid_col = cols.get('tax_id') or cols.get('taxid')

    if not type_col: return len(df)
    
    genus_df = df[df[type_col].astype(str).str.lower() == 'genus']
    if taxid_col:
        return int(genus_df[taxid_col].nunique())
    return len(genus_df)

def process_metaphlan_humann(df):
    """
    MetaPhlAn & HUMAnN3 Logic:
    - Exclude 'UNCLASSIFIED', 'No_Alignments'.
    - strict check: lineage split by '|', last item must start with 'g__'.
    """
    name_col = df.columns[0]
    for c in df.columns:
        if 'clade_name' in c.lower() or 'id' in c.lower() or 'name' in c.lower():
            name_col = c
            break
            
    # Filter invalid rows
    drop_labels = ["UNCLASSIFIED", "No_Alignments", "unclassified"]
    df = df[~df[name_col].astype(str).isin(drop_labels)]
    
    if df.empty: return 0

    # Strict level check (Must be Genus level, not Species)
    last_level = df[name_col].astype(str).str.split('|').str[-1]
    count = last_level.str.startswith('g__').sum()
    return int(count)

def process_motus(df):
    """
    mOTUs3 Logic: Count rows where abundance > 0.
    """
    if df.shape[1] < 3: return 0
    try:
        # Assuming 3rd column is count
        count_col = df.columns[2]
        mask = pd.to_numeric(df[count_col], errors='coerce').fillna(0) > 0
        return mask.sum()
    except:
        return 0

def process_metaphyler(df):
    """
    MetaPhyler Logic: Exclude 'other', 'unclassified'.
    """
    if df.empty: return 0
    names = df.iloc[:, 0].astype(str).str.lower().str.strip()
    mask = ~names.isin(["other", "unclassified"])
    return mask.sum()

def process_focus(df):
    """
    FOCUS Logic: Count non-empty Genus names.
    """
    col = df.columns[0]
    if "Genus" in df.columns: col = "Genus"
    valid = df[col].astype(str).str.strip()
    valid = valid[valid != ""]
    return valid.nunique()

def process_simple_list(df):
    """
    Tools: Sourmash, DUDes, Kaiju, Tipp3, Taxy
    Logic: Count lines (assuming input is a pre-filtered genus list).
    """
    return len(df)

# ================= 2. Helper Functions =================

def get_sample_name(fpath, tool_name):
    """
    Extract sample name from filename or parent directory.
    Priority:
    1. Regex PxxxN/T in filename.
    2. Regex PxxxN/T in parent directory name.
    3. Strip common suffixes.
    """
    fname = os.path.basename(fpath)
    
    # 1. Regex match in filename
    match = re.search(r"(P\d+(?:-\d+)?[NT])", fname)
    if match: return match.group(1)
    
    # 2. Regex match in parent directory
    parent = os.path.basename(os.path.dirname(fpath))
    match_dir = re.search(r"(P\d+(?:-\d+)?[NT])", parent)
    if match_dir: return match_dir.group(1)
    
    # 3. Fallback: Strip suffixes
    base = fname
    suffixes = [
        "_bracken_genuses.kreport", # Longest match first
        "_bracken.kreport",
        ".pathseq.csv", ".kreport", ".tsv", ".csv", ".txt", ".profile", 
        "_genus.summary", ".summary"
    ]
    for s in suffixes:
        if s in base: 
            base = base.split(s)[0]
            break
            
    return base

def analyze_file(fpath, tool_name):
    """Read file and dispatch to appropriate processing function."""
    try:
        # Handle files without headers (Kraken family, mOTUs)
        no_header_tools = ["Kraken", "Bracken", "Centrifuge", "mOTUs"]
        if any(x in tool_name for x in no_header_tools):
            df = pd.read_csv(fpath, sep='\t', header=None, comment='#')
            # Assign standard columns for Kraken/Centrifuge
            if "mOTUs" not in tool_name and df.shape[1] >= 6:
                df.columns = ["pct", "clade_reads", "taxon_reads", "rank", "taxid", "name"] + list(df.columns[6:])
        else:
            # Handle standard files with headers
            df = pd.read_csv(fpath, sep='\t', comment='#')
            if df.shape[1] < 2:
                df = pd.read_csv(fpath, sep=',', comment='#')
    except Exception:
        return {}

    if df.empty: return {}
    
    count = 0
    
    # Dispatch Logic
    if tool_name == "QIIME 2":
        return process_qiime2(df)
    elif tool_name == "PathSeq":
        count = process_pathseq(df)
    elif any(x in tool_name for x in ["Kraken", "Bracken", "Centrifuge"]):
        count = process_kraken_style(df, tool_name)
    elif tool_name in ["MetaPhlAn", "HUMAnN3"]:
        count = process_metaphlan_humann(df)
    elif tool_name == "mOTUs3":
        count = process_motus(df)
    elif tool_name == "MetaPhyler":
        count = process_metaphyler(df)
    elif tool_name == "FOCUS":
        count = process_focus(df)
    elif tool_name in ["Sourmash", "DUDes", "Kaiju", "Tipp3", "Taxy"]:
        count = process_simple_list(df)
    else:
        # Fallback
        count = len(df)

    sample = get_sample_name(fpath, tool_name)
    return {sample: count}

# ================= 3. Main Execution =================

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--config", required=True, help="Path to config.yaml")
    parser.add_argument("--mode", required=True, choices=["before_vector", "after_vector"])
    parser.add_argument("--output", default=".", help="Output directory")
    args = parser.parse_args()

    # Load Config
    with open(args.config, 'r') as f:
        config = yaml.safe_load(f)

    if args.mode not in config:
        print(f"Error: Mode '{args.mode}' not found in config.")
        return

    base_dir = config[args.mode]['base_dir']
    structure = config[args.mode]['structure']
    
    all_data = []
    print(f"=== Processing Mode: {args.mode} ===")
    print(f"Root Directory: {base_dir}")

    for tool, sub_path in structure.items():
        print(f"Scanning {tool}...")
        search_path = os.path.join(base_dir, sub_path)
        
        # --- File Discovery Patterns ---
        patterns = ["*.tsv", "*.csv", "*.txt", "*.kreport", "*.summary"]
        
        # Tool-specific pattern overrides
        if "QIIME" in tool: 
            patterns = ["*.tsv"]
        elif "Bracken" in tool:
            # Enforce strict pattern for Bracken in ALL modes
            patterns = ["*_bracken_genuses.kreport"]
        elif "Kraken" in tool: 
            patterns = ["*.kreport"]
            
        files = []
        for pat in patterns:
            files.extend(glob.glob(os.path.join(search_path, "**", pat), recursive=True))
        
        # Additional Filtering
        if "Kraken" in tool and "Bracken" not in tool:
            # Exclude Bracken files from Kraken searches
            files = [f for f in files if "_bracken" not in os.path.basename(f)]
            
        files = sorted(list(set(files)))
        
        if not files:
            if "Bracken" in tool:
                print(f"  [WARN] No '*_bracken_genuses.kreport' found for {tool}.")
            else:
                print(f"  [WARN] No files found for {tool}")
        else:
            print(f"  Found {len(files)} files.")

        # Process Files
        for f in files:
            # Infer Data Type from path
            f_lower = f.lower()
            if "16s" in f_lower: dtype = "16S"
            elif "wgs" in f_lower: dtype = "WGS"
            elif "wts" in f_lower or "rna" in f_lower: dtype = "WTS"
            else: dtype = "Unknown"

            # Analyze
            result_dict = analyze_file(f, tool)
            
            for sample, count in result_dict.items():
                # Clean Sample Name (Handle potential artifacts)
                if "." in sample and "P" in sample:
                     match = re.search(r"(P\d+(?:-\d+)?[NT])", sample)
                     if match: sample = match.group(1)
                
                # Filter 'Unknown' samples only
                if sample == "Unknown": continue
                
                # Infer Group
                group = "Unknown"
                if sample.endswith('N'): group = "Normal"
                elif sample.endswith('T'): group = "Tumor"

                all_data.append({
                    "Tool": tool,
                    "Data_Type": dtype,
                    "Sample": sample,
                    "Group": group,
                    "Detected_Genera": count,
                    "Mode": args.mode,
                    "File": os.path.basename(f)
                })

    # Save Results
    if all_data:
        os.makedirs(args.output, exist_ok=True)
        out_file = os.path.join(args.output, f"genus_counts_{args.mode}.csv")
        
        df = pd.DataFrame(all_data)
        # Deduplicate: Take max count if same sample appears multiple times
        df = df.groupby(["Tool", "Data_Type", "Sample", "Group", "Mode"])["Detected_Genera"].max().reset_index()
        df.sort_values(by=["Tool", "Data_Type", "Sample"], inplace=True)
        
        df.to_csv(out_file, index=False)
        print(f"✅ Successfully saved {len(df)} records to {out_file}")
    else:
        print("❌ No valid data collected.")

if __name__ == "__main__":
    main()