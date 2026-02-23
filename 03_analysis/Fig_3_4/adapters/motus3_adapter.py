import os
import glob
import pandas as pd
import numpy as np
import taxid_collapse_utils.py

# Constant definition
TOOL_NAME = "mOTUs3"

def _is_valid_taxid_str(s: pd.Series) -> pd.Series:
    """Check if TaxID string is valid"""
    x = s.astype(str).str.strip()
    bad = (
        x.eq("") |
        x.eq("NA") |
        x.str.lower().eq("nan") |
        x.eq("<NA>") |
        x.eq("-1") # mOTUs sometimes uses -1 for unmapped
    )
    return ~bad

def read_motus3_genus_counts(path: str) -> pd.DataFrame:
    """Read a single mOTUs3 tsv file"""
    try:
        # mOTUs3 output usually has comments starting with #, no header or header inside comments
        # Force read first 3 columns: consensus_taxonomy, NCBI_tax_id, sample_count
        df = pd.read_csv(path, sep="\t", comment="#", header=None)
        
        if df.shape[1] < 3:
            return pd.DataFrame(columns=["consensus_taxonomy", "NCBI_tax_id", "sample_count"])
            
        df = df.iloc[:, :3].copy()
        df.columns = ["consensus_taxonomy", "NCBI_tax_id", "sample_count"]

        df["consensus_taxonomy"] = df["consensus_taxonomy"].astype(str).str.strip()
        df["NCBI_tax_id"] = df["NCBI_tax_id"].astype(str).str.strip()
        df["sample_count"] = pd.to_numeric(df["sample_count"], errors="coerce").fillna(0.0)
        
        return df
    except Exception as e:
        print(f"[Warning] Failed to read {path}: {e}")
        return pd.DataFrame()

def get_paired_columns(columns):
    """Identify N/T pairs from column names"""
    cols = sorted(list(columns))
    n_cols = [c for c in cols if str(c).endswith("N")]
    pairs = []
    for n in n_cols:
        base = str(n)[:-1]
        t = base + "T"
        if t in cols:
            pairs.append((base, n, t))
    return pairs

def process_motus3_directories(input_dirs, remove_samples=None):
    """Traverse directories to read files, generating a Wide DataFrame"""
    if remove_samples is None:
        remove_samples = set()

    chunks = []

    for data_type, base_dir in input_dirs.items():
        if not os.path.exists(base_dir):
            print(f"[Warning] Directory not found: {base_dir}")
            continue

        sample_dirs = sorted([d for d in glob.glob(os.path.join(base_dir, "P*")) if os.path.isdir(d)])
        sample_series = {} 

        for sd in sample_dirs:
            sample = os.path.basename(sd)
            if sample in remove_samples:
                continue

            # Filename is usually sample.profile.genus.taxid.counts.tsv
            fp = os.path.join(sd, f"{sample}.profile.genus.taxid.counts.tsv")
            
            # Exclude unmapped files or other intermediate files
            if ".final.unmapped." in os.path.basename(fp):
                continue

            if (not os.path.exists(fp)) or os.path.getsize(fp) == 0:
                sample_series[sample] = pd.Series(dtype=float)
                continue

            df = read_motus3_genus_counts(fp)
            if df.empty:
                sample_series[sample] = pd.Series(dtype=float)
                continue

            # 1. Basic filtering
            ok_tax = _is_valid_taxid_str(df["NCBI_tax_id"])
            df = df[ok_tax].copy()
            df = df[df["sample_count"] > 0].copy()

            # 2. Exclude Homo (TaxID 9606, 9605)
            # Safer to compare as strings
            df = df[~df["NCBI_tax_id"].isin(["9606", "9605", "9606.0"])].copy()

            # 3. Convert to Int64 TaxID
            taxid_int = pd.to_numeric(df["NCBI_tax_id"], errors="coerce").round(0).astype("Int64")
            df = df[taxid_int.notna()].copy()
            df["Name"] = taxid_int  # Name column stores TaxID (Int)

            # 4. Aggregate (Possible duplicate TaxID rows in the same sample? Defensive aggregation)
            ser = df.groupby("Name")["sample_count"].sum()
            sample_series[sample] = ser

        if not sample_series:
            continue

        # Build wide table
        wide_df = pd.DataFrame(sample_series).fillna(0.0)
        
        # Ensure Index is Int64 (avoid float TaxID)
        wide_df.index = pd.to_numeric(wide_df.index, errors="coerce").astype("Int64")
        wide_df = wide_df[wide_df.index.notna()]
        wide_df.index.name = "Name" # Name is TaxID

        # Identify pairs
        pairs = get_paired_columns(wide_df.columns)
        if not pairs:
            print(f"[Warning] No N/T pairs found in {data_type} ({base_dir})")
            continue

        # Convert to long table
        for pair_id, n_col, t_col in pairs:
            tmp = wide_df[[n_col, t_col]].copy()
            tmp = tmp.rename(columns={n_col: "N", t_col: "T"})
            tmp = tmp.reset_index() # Name becomes a column
            
            tmp["tool"] = TOOL_NAME
            tmp["data_type"] = data_type
            tmp["pair_id"] = pair_id
            tmp["N_sample"] = n_col
            tmp["T_sample"] = t_col
            
            # Sparsify: Keep only rows where at least one exists
            mask = (tmp["N"] > 0) | (tmp["T"] > 0)
            tmp = tmp[mask].copy()
            
            chunks.append(tmp)

    if not chunks:
        return pd.DataFrame()

    return pd.concat(chunks, ignore_index=True)

def run_motus3_adapter(input_dirs, ncbi_manager, remove_samples=None):
    """
    Main entry point: Read -> Filter (Prokaryote & Genus) -> Aggregate
    """
    print(f"--- Processing {TOOL_NAME} ---")
    
    # 1. Read raw data (Name = TaxID)
    raw_df = process_motus3_directories(input_dirs, remove_samples)
    if raw_df.empty:
        print(f"No data found for {TOOL_NAME}")
        return pd.DataFrame()

    # 2. Validate and Filter TaxID (Prokaryote Only + Genus Rank)
    # Extract all unique TaxIDs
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
    
    print(f"  Filtering stats: {len(unique_taxids)} unique TaxIDs found -> {len(valid_taxids)} kept (Bacteria/Archaea & Genus rank).")
    
    filtered_df = raw_df[raw_df["Name"].isin(valid_taxids)].copy()

    # 3. Aggregation and normalization (Collapse by Resolved TaxID)
    # Although already TaxID, use standard utility function to handle TaxID changes or merged nodes
    final_df = taxid_collapse_utils.py.collapse_by_resolved_taxid(
        filtered_df,
        assert_consistent=False 
    )

    # 4. Add standard columns
    cols_order = ["Name", "tool", "data_type", "pair_id", "N_sample", "T_sample", "N", "T", "present_N", "present_T"]
    
    final_df["N"] = final_df["N"].astype(float)
    final_df["T"] = final_df["T"].astype(float)
    final_df["present_N"] = final_df["N"] > 0
    final_df["present_T"] = final_df["T"] > 0
    
    # Fill missing columns
    for c in cols_order:
        if c not in final_df.columns:
            final_df[c] = None
            
    final_df = final_df[cols_order]

    print(f"  Final Output: {final_df.shape}")
    return final_df