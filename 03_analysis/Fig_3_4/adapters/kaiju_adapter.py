import os
import glob
import pandas as pd
import numpy as np
import taxid_collapse_utils.py

# Constant definition
TOOL_NAME = "Kaiju"
DROP_NAMES = {"unclassified", "cannot be assigned to a (non-viral) genus"}

def read_kaiju_genus(path: str) -> pd.DataFrame:
    """Read Kaiju summary file"""
    try:
        df = pd.read_csv(path, sep="\t")
        df.columns = [c.strip() for c in df.columns]
        
        required = {"taxon_id", "taxon_name", "percent"}
        if not required.issubset(df.columns):
            return pd.DataFrame()
            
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

def process_kaiju_directories(input_dirs, remove_samples=None):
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
        sample_present_sets = {} # Record appeared TaxIDs

        for sd in sample_dirs:
            sample = os.path.basename(sd)
            if sample in remove_samples:
                continue

            # Path: {sample_dir}/summary/{sample}.summary_genus.tsv
            # Note: Kaiju summary is often placed in the summary subdirectory
            summary_dir = os.path.join(sd, "summary")
            if not os.path.exists(summary_dir):
                # Compatible with cases where it is directly in the directory
                genus_fp = os.path.join(sd, f"{sample}.summary_genus.tsv")
            else:
                genus_fp = os.path.join(summary_dir, f"{sample}.summary_genus.tsv")

            if (not os.path.exists(genus_fp)) or os.path.getsize(genus_fp) == 0:
                sample_series[sample] = pd.Series(dtype=float)
                sample_present_sets[sample] = set()
                continue

            df = read_kaiju_genus(genus_fp)
            if df.empty:
                sample_series[sample] = pd.Series(dtype=float)
                sample_present_sets[sample] = set()
                continue

            # Cleaning
            # 1. Filter invalid names
            tn = df["taxon_name"].astype(str).str.strip()
            mask = ~tn.str.lower().isin(DROP_NAMES)
            df = df[mask].copy()

            # 2. Ensure TaxID is valid
            df = df[df["taxon_id"].notna()].copy()

            # 3. Prepare data
            # Convert TaxID to Int64
            taxid_series = pd.to_numeric(df["taxon_id"], errors="coerce").round(0).astype("Int64")
            df = df[taxid_series.notna()].copy()
            df["Name"] = taxid_series[taxid_series.notna()].values
            
            df["percent"] = pd.to_numeric(df["percent"], errors="coerce").fillna(0.0)

            # Aggregate (Sum by TaxID)
            ser = df.groupby("Name")["percent"].sum()
            
            sample_series[sample] = ser
            sample_present_sets[sample] = set(ser.index)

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
            
            # Calculate present (based on set lookup)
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

def run_kaiju_adapter(input_dirs, ncbi_manager, remove_samples=None):
    """Main entry point: Read -> Filter (Prokaryote & Genus) -> Aggregate"""
    print(f"--- Processing {TOOL_NAME} ---")
    
    # 1. Read raw data (Name = TaxID)
    raw_df = process_kaiju_directories(input_dirs, remove_samples)
    if raw_df.empty:
        print(f"No data found for {TOOL_NAME}")
        return pd.DataFrame()

    # 2. Validate and Filter TaxID (Prokaryote Only + Genus Rank)
    unique_taxids = raw_df["Name"].unique()
    valid_taxids = set()
    
    for tid in unique_taxids:
        # Must be prokaryote
        if not ncbi_manager.is_prokaryote(tid):
            continue
        # Must be Genus rank
        if ncbi_manager.get_rank(tid) != "genus":
            continue
        valid_taxids.add(tid)
    
    print(f"  Filtering stats: {len(unique_taxids)} unique TaxIDs -> {len(valid_taxids)} kept (Prokaryote & Genus).")
    
    filtered_df = raw_df[raw_df["Name"].isin(valid_taxids)].copy()

    # 3. Aggregation and normalization
    final_df = taxid_collapse_utils.py.collapse_by_resolved_taxid(
        filtered_df,
        assert_consistent=False 
    )

    # 4. Standardize columns
    cols_order = ["Name", "tool", "data_type", "pair_id", "N_sample", "T_sample", "N", "T", "present_N", "present_T"]
    
    final_df["N"] = final_df["N"].astype(float)
    final_df["T"] = final_df["T"].astype(float)
    final_df["present_N"] = final_df["present_N"].astype(bool)
    final_df["present_T"] = final_df["present_T"].astype(bool)
    
    for c in cols_order:
        if c not in final_df.columns:
            final_df[c] = None
            
    final_df = final_df[cols_order]

    print(f"  Final Output: {final_df.shape}")
    return final_df