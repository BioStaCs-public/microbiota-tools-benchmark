import os
import glob
import pandas as pd
import numpy as np
import taxid_collapse_utils.py

# Constant definition
TOOL_NAME = "MetaPhyler"
EXCLUDE_NAMES = {"other", "unclassified", "unknown"}

def get_paired_columns(columns):
    """
    Identify N/T pairs from the sample list (column names).
    Assumes naming convention: PxxxN and PxxxT
    """
    cols = sorted(list(columns))
    n_cols = [c for c in cols if str(c).endswith("N")]
    pairs = []
    for n in n_cols:
        base = str(n)[:-1]
        t = base + "T"
        if t in cols:
            pairs.append((base, n, t))
    return pairs

def read_single_metaphyler_file(filepath):
    """Read a single .genus.taxprof file"""
    try:
        # MetaPhyler output usually has a header, with columns like Name, % Abundance, etc.
        df = pd.read_csv(filepath, sep="\t", header=0)
        df.columns = [c.strip() for c in df.columns]
        
        if "Name" not in df.columns or "% Abundance" not in df.columns:
            # Try reading without header (although rare, just in case)
            return None
            
        return df
    except Exception as e:
        print(f"[Warning] Failed to read {filepath}: {e}")
        return None

def process_metaphyler_directories(input_dirs, remove_samples=None):
    """
    Traverse directories to read all files, generating a Long DataFrame with original names
    input_dirs: dict, { "WGS": "/path/to/wgs", "WTS": "/path/to/wts" }
    """
    if remove_samples is None:
        remove_samples = set()

    chunks = []

    for data_type, base_dir in input_dirs.items():
        if not os.path.exists(base_dir):
            print(f"[Warning] Directory not found: {base_dir}")
            continue

        # Find P* directories
        sample_dirs = sorted([d for d in glob.glob(os.path.join(base_dir, "P*")) if os.path.isdir(d)])
        
        # Temporarily store wide table data for this batch {sample_name: Series}
        sample_series = {}

        for sd in sample_dirs:
            sample = os.path.basename(sd)
            if sample in remove_samples:
                continue

            # Construct file path
            fp = os.path.join(sd, f"{sample}.genus.taxprof")
            
            # Check file validity
            if (not os.path.exists(fp)) or os.path.getsize(fp) == 0:
                # Even if the file is missing, record as empty for subsequent pairing checks (optional)
                sample_series[sample] = pd.Series(dtype=float)
                continue

            df = read_single_metaphyler_file(fp)
            if df is None or df.empty:
                sample_series[sample] = pd.Series(dtype=float)
                continue

            # Clean data
            gname = df["Name"].astype(str).str.strip()
            # Filter invalid names
            keep = gname.ne("") & ~gname.str.lower().isin(EXCLUDE_NAMES)
            
            # Extract data
            val = pd.to_numeric(df.loc[keep, "% Abundance"], errors="coerce").fillna(0.0)
            name = gname.loc[keep]

            # Aggregate: If the same genus name appears multiple times in the same file (rare but possible after cleaning), sum them up
            ser = pd.Series(val.values, index=name.values).groupby(level=0).sum()
            sample_series[sample] = ser

        if not sample_series:
            continue

        # Build wide table (Rows: Genus Name, Cols: Samples)
        wide_df = pd.DataFrame(sample_series).fillna(0.0)

        # Identify pairs
        pairs = get_paired_columns(wide_df.columns)
        if not pairs:
            print(f"[Warning] No N/T pairs found in {data_type} ({base_dir})")
            continue

        # Convert to Long Format
        for pair_id, n_col, t_col in pairs:
            tmp = wide_df[[n_col, t_col]].copy()
            tmp = tmp.rename(columns={n_col: "N", t_col: "T"})
            tmp.index.name = "Name"
            tmp = tmp.reset_index()
            
            # Add metadata
            tmp["tool"] = TOOL_NAME
            tmp["data_type"] = data_type
            tmp["pair_id"] = pair_id
            tmp["N_sample"] = n_col
            tmp["T_sample"] = t_col
            
            # Keep only rows present in at least one sample (sparsification)
            mask = (tmp["N"] > 0) | (tmp["T"] > 0)
            tmp = tmp[mask].copy()
            
            chunks.append(tmp)

    if not chunks:
        return pd.DataFrame()

    return pd.concat(chunks, ignore_index=True)

def run_metaphyler_adapter(input_dirs, ncbi_manager, remove_samples=None):
    """
    Main entry function: Read -> Map TaxID -> Filter -> Aggregate
    
    Args:
        input_dirs (dict): {"WGS": path, ...}
        ncbi_manager: Loaded ncbi_mapper module or object, must contain nodes_map, names_map etc.
        remove_samples (set): Sample IDs to exclude
    """
    print(f"--- Processing {TOOL_NAME} ---")
    
    # 1. Read raw data (Name is genus name string)
    raw_df = process_metaphyler_directories(input_dirs, remove_samples)
    if raw_df.empty:
        print(f"No data found for {TOOL_NAME}")
        return pd.DataFrame()

    # 2. Map Name (Genus String) -> TaxID
    # Use ncbi_manager.get_taxid_from_name
    # Note: For efficiency, we first extract all unique Names for mapping, then map back
    unique_names = raw_df["Name"].unique()
    name_to_taxid_map = {}
    
    for name in unique_names:
        # Use fuzzy=False for strict matching to avoid incorrect matches
        tid = ncbi_manager.get_taxid_from_name(name, fuzzy=False)
        if tid:
            name_to_taxid_map[name] = tid
    
    # Replace Name column with TaxID
    raw_df["TaxID"] = raw_df["Name"].map(name_to_taxid_map)
    
    # Drop rows that cannot be mapped
    mapped_df = raw_df.dropna(subset=["TaxID"]).copy()
    mapped_df["TaxID"] = mapped_df["TaxID"].astype(int)
    
    print(f"  Mapping stats: {len(raw_df)} rows -> {len(mapped_df)} rows mapped to TaxIDs.")

    # 3. Filter & Validate (Prokaryote Only + Genus Rank)
    valid_rows = []
    
    # Cache TaxID validation results to avoid recalculation
    taxid_cache = {} # {taxid: bool_keep}

    for tid in mapped_df["TaxID"].unique():
        # Check if Bacteria/Archaea
        is_prok = ncbi_manager.is_prokaryote(tid)
        # Check if rank is genus
        rank = ncbi_manager.get_rank(tid)
        is_genus = (rank == "genus")
        
        taxid_cache[tid] = is_prok and is_genus

    # Apply filtering
    mapped_df = mapped_df[mapped_df["TaxID"].map(taxid_cache)]
    
    # Update Name column to TaxID (matches standard output format)
    mapped_df["Name"] = mapped_df["TaxID"]
    
    # 4. Aggregate (Collapse by TaxID)
    # There may be cases where multiple genus names map to the same TaxID (synonyms), or the same TaxID appears in different rows
    # Call qiime2_utils or groupby directly
    final_df = taxid_collapse_utils.py.collapse_by_resolved_taxid(
        mapped_df, 
        assert_consistent=False # Set to False here because it is a manual merge and does not need to check QIIME-specific index
    )

    # 5. Supplement presence columns (present_N, present_T)
    # The collapse function might have lost these columns, or they need to be recalculated
    # Standard format requirements:
    cols_order = ["Name", "tool", "data_type", "pair_id", "N_sample", "T_sample", "N", "T", "present_N", "present_T"]
    
    # Ensure numeric columns are float
    final_df["N"] = final_df["N"].astype(float)
    final_df["T"] = final_df["T"].astype(float)
    
    final_df["present_N"] = final_df["N"] > 0
    final_df["present_T"] = final_df["T"] > 0
    
    # Ensure column order, fill missing columns
    for c in cols_order:
        if c not in final_df.columns:
            final_df[c] = None # Theoretically should not happen
            
    final_df = final_df[cols_order]

    print(f"  Final Output: {final_df.shape}")
    return final_df