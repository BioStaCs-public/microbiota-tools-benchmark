import os
import glob
import pandas as pd
import numpy as np
import taxid_collapse_utils.py

# Constant definition
TOOL_NAME = "DUDes"

def read_dudes_out(path: str) -> pd.DataFrame:
    """
    Read DUDes *.out file
    Skip lines starting with # or @
    """
    rows = []
    try:
        with open(path, 'r') as f:
            for line in f:
                if line.startswith("#") or line.startswith("@"):
                    continue
                line = line.rstrip("\n")
                if not line:
                    continue
                rows.append(line.split("\t"))

        if not rows:
            return pd.DataFrame()

        # DUDes standard columns (The first 5 columns are usually fixed, take first 5 just in case)
        # Expected columns: TAXID, RANK, TAXPATH, TAXPATHSN, PERCENTAGE
        # Note: The number of columns in the file may vary, but the first 5 columns are key
        if len(rows[0]) < 5:
            return pd.DataFrame()

        df = pd.DataFrame(rows, columns=["TAXID", "RANK", "TAXPATH", "TAXPATHSN", "PERCENTAGE"])
        df["TAXID"] = df["TAXID"].astype(str).str.strip()
        df["RANK"] = df["RANK"].astype(str).str.strip()
        df["PERCENTAGE"] = pd.to_numeric(df["PERCENTAGE"], errors="coerce").fillna(0.0)
        
        return df
    except Exception as e:
        print(f"[Warning] Failed to read {path}: {e}")
        return pd.DataFrame()

def get_paired_columns(columns):
    """Identify N/T pairs"""
    cols = sorted(list(columns))
    n_cols = [c for c in cols if str(c).endswith("N")]
    pairs = []
    for n in n_cols:
        base = str(n)[:-1]
        t = base + "T"
        if t in cols:
            pairs.append((base, n, t))
    return pairs

def process_dudes_directories(input_dirs, remove_samples=None):
    """Traverse directories to read files, generating a wide table where Name is TaxID"""
    if remove_samples is None:
        remove_samples = set()

    chunks = []

    for data_type, base_dir in input_dirs.items():
        if not os.path.exists(base_dir):
            print(f"[Warning] Directory not found: {base_dir}")
            continue

        sample_dirs = sorted([d for d in glob.glob(os.path.join(base_dir, "P*")) if os.path.isdir(d)])
        sample_series = {}
        # Record presence (If the TaxID appears in the file, it is considered present, regardless of abundance value)
        sample_present_sets = {} 

        for sd in sample_dirs:
            sample = os.path.basename(sd)
            if sample in remove_samples:
                continue

            out_fp = os.path.join(sd, f"{sample}.out")
            if (not os.path.exists(out_fp)) or os.path.getsize(out_fp) == 0:
                sample_series[sample] = pd.Series(dtype=float)
                sample_present_sets[sample] = set()
                continue

            df = read_dudes_out(out_fp)
            if df.empty:
                sample_series[sample] = pd.Series(dtype=float)
                sample_present_sets[sample] = set()
                continue

            # 1. Filter Genus
            genus_df = df[df["RANK"] == "genus"].copy()
            
            # 2. Exclude Homo
            genus_df = genus_df[~genus_df["TAXID"].isin(["9605", "9606"])].copy()

            if genus_df.empty:
                sample_series[sample] = pd.Series(dtype=float)
                sample_present_sets[sample] = set()
                continue

            # 3. Extract data (Name = TaxID)
            # Convert to Int64 to ensure consistent subsequent processing
            taxid_series = pd.to_numeric(genus_df["TAXID"], errors="coerce").round(0).astype("Int64")
            genus_df = genus_df[taxid_series.notna()].copy()
            genus_df["Name"] = taxid_series[taxid_series.notna()].values
            
            # Aggregate
            ser = genus_df.groupby("Name")["PERCENTAGE"].sum()
            
            sample_series[sample] = ser
            sample_present_sets[sample] = set(ser.index) # Record appearing TaxIDs

        if not sample_series:
            continue

        # Build wide table
        wide_df = pd.DataFrame(sample_series).fillna(0.0)
        
        # Identify pairs
        pairs = get_paired_columns(wide_df.columns)
        if not pairs:
            print(f"[Warning] No N/T pairs found in {data_type} ({base_dir})")
            continue

        # Convert to long table
        for pair_id, n_col, t_col in pairs:
            tmp = wide_df[[n_col, t_col]].copy()
            tmp = tmp.rename(columns={n_col: "N", t_col: "T"})
            tmp.index.name = "Name"
            tmp = tmp.reset_index()
            
            # Calculate present columns (Based on set lookup, not just value > 0, keeping consistent with Notebook logic)
            n_set = sample_present_sets.get(n_col, set())
            t_set = sample_present_sets.get(t_col, set())
            
            tmp["present_N"] = tmp["Name"].isin(n_set)
            tmp["present_T"] = tmp["Name"].isin(t_set)
            
            tmp["tool"] = TOOL_NAME
            tmp["data_type"] = data_type
            tmp["pair_id"] = pair_id
            tmp["N_sample"] = n_col
            tmp["T_sample"] = t_col
            
            # Sparsify
            mask = (tmp["N"] > 0) | (tmp["T"] > 0)
            tmp = tmp[mask].copy()
            chunks.append(tmp)

    if not chunks:
        return pd.DataFrame()

    return pd.concat(chunks, ignore_index=True)

def run_dudes_adapter(input_dirs, ncbi_manager, remove_samples=None):
    """Main entry point: Read -> Filter (Prokaryote & Genus) -> Aggregate"""
    print(f"--- Processing {TOOL_NAME} ---")
    
    # 1. Read raw data (Name = TaxID)
    raw_df = process_dudes_directories(input_dirs, remove_samples)
    if raw_df.empty:
        print(f"No data found for {TOOL_NAME}")
        return pd.DataFrame()

    # 2. Validate and Filter TaxID (Prokaryote Only + Genus Rank)
    # Although DUDes comes with Rank='genus', for safety (to prevent Rank changes caused by database version differences),
    # and to ensure eukaryotes are excluded, we need to verify using ncbi_manager.
    
    unique_taxids = raw_df["Name"].unique()
    valid_taxids = set()
    
    for tid in unique_taxids:
        # Must be prokaryote
        if not ncbi_manager.is_prokaryote(tid):
            continue
        # Must be Genus rank (or considered Genus in our database)
        # Note: If DUDes considers it Genus but NCBI considers it Subgenus, it might be filtered here; this is intended in strict mode.
        if ncbi_manager.get_rank(tid) != "genus":
            continue
        valid_taxids.add(tid)
    
    print(f"  Filtering stats: {len(unique_taxids)} unique TaxIDs -> {len(valid_taxids)} kept (Prokaryote & Genus).")
    
    filtered_df = raw_df[raw_df["Name"].isin(valid_taxids)].copy()

    # 3. Aggregation and normalization
    # This step handles potential TaxID merging/deprecation
    final_df = taxid_collapse_utils.py.collapse_by_resolved_taxid(
        filtered_df,
        assert_consistent=False 
    )

    # 4. Standardize columns
    cols_order = ["Name", "tool", "data_type", "pair_id", "N_sample", "T_sample", "N", "T", "present_N", "present_T"]
    
    final_df["N"] = final_df["N"].astype(float)
    final_df["T"] = final_df["T"].astype(float)
    # Ensure present is boolean
    final_df["present_N"] = final_df["present_N"].astype(bool)
    final_df["present_T"] = final_df["present_T"].astype(bool)
    
    for c in cols_order:
        if c not in final_df.columns:
            final_df[c] = None
            
    final_df = final_df[cols_order]

    print(f"  Final Output: {final_df.shape}")
    return final_df