import os
import glob
import pandas as pd
import numpy as np
import taxid_collapse_utils

# Constant definition
TOOL_NAME = "Sourmash"
EXCLUDE_NAMES = {"other", "unknown", "unclassified"}

def extract_genus_name(genus_lineage: pd.Series) -> pd.Series:
    """
    Parse lineage string to extract genus name.
    Example: 'd__Bacteria;...;g__Prevotella' -> 'Prevotella'
    """
    s = genus_lineage.astype(str).str.strip()
    # Take the last segment after the semicolon
    last = s.str.split(";", expand=False).str[-1].astype(str).str.strip()
    # Remove potential g__ prefix
    last = last.str.replace(r"^g__", "", regex=True).str.strip()
    return last

def read_sourmash_profile(path: str) -> pd.DataFrame:
    """Read Sourmash profile tsv"""
    try:
        df = pd.read_csv(path, sep="\t", header=0)
        df.columns = [c.strip() for c in df.columns]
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

def process_sourmash_directories(input_dirs, remove_samples=None):
    """Traverse directories to read files, generating a wide table where Name is the genus name string"""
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

            # Prioritize exact match filenames
            exact = os.path.join(sd, f"{sample}.genus.profile.tsv")
            if os.path.exists(exact):
                prof_path = exact
            else:
                # Fuzzy match fallback
                cands = sorted(glob.glob(os.path.join(sd, "*.genus.profile.tsv")))
                if not cands:
                    sample_series[sample] = pd.Series(dtype=float)
                    continue
                prof_path = cands[0]

            if (not os.path.exists(prof_path)) or os.path.getsize(prof_path) == 0:
                sample_series[sample] = pd.Series(dtype=float)
                continue

            df = read_sourmash_profile(prof_path)
            if df.empty:
                sample_series[sample] = pd.Series(dtype=float)
                continue

            # Check required columns
            required = {"rank", "genus_lineage", "f_weighted_at_rank"}
            if not required.issubset(df.columns):
                print(f"[Warning] Missing columns in {prof_path}, skipping.")
                continue

            # Keep only genus rank
            sub = df[df["rank"].astype(str).str.strip().str.lower() == "genus"].copy()
            if sub.empty:
                sample_series[sample] = pd.Series(dtype=float)
                continue

            # Extract genus name
            lineage = sub["genus_lineage"].astype(str).str.strip()
            genus_name = extract_genus_name(lineage)

            # Basic filtering
            keep = (
                genus_name.ne("") &
                ~genus_name.str.lower().isin(EXCLUDE_NAMES) &
                ~lineage.str.lower().eq("unclassified")
            )

            val = pd.to_numeric(sub.loc[keep, "f_weighted_at_rank"], errors="coerce").fillna(0.0)
            name = genus_name.loc[keep]

            # Aggregate (Prevent the same genus name from appearing multiple times)
            ser = pd.Series(val.values, index=name.values).groupby(level=0).sum()
            sample_series[sample] = ser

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

def run_sourmash_adapter(input_dirs, ncbi_manager, remove_samples=None):
    """Main entry point: Read -> Map TaxID -> Filter -> Aggregate"""
    print(f"--- Processing {TOOL_NAME} ---")
    
    # 1. Read raw data (Name is genus name string)
    raw_df = process_sourmash_directories(input_dirs, remove_samples)
    if raw_df.empty:
        print(f"No data found for {TOOL_NAME}")
        return pd.DataFrame()

    # 2. Map Name (Genus String) -> TaxID
    unique_names = raw_df["Name"].unique()
    name_to_taxid_map = {}
    
    for name in unique_names:
        tid = ncbi_manager.get_taxid_from_name(name, fuzzy=False)
        if tid:
            name_to_taxid_map[name] = tid
            
    raw_df["TaxID"] = raw_df["Name"].map(name_to_taxid_map)
    mapped_df = raw_df.dropna(subset=["TaxID"]).copy()
    mapped_df["TaxID"] = mapped_df["TaxID"].astype(int)
    
    print(f"  Mapping stats: {len(raw_df)} rows -> {len(mapped_df)} rows mapped to TaxIDs.")

    # 3. Filter (Prokaryote + Genus Rank)
    valid_rows = []
    taxid_cache = {} 

    for tid in mapped_df["TaxID"].unique():
        is_prok = ncbi_manager.is_prokaryote(tid)
        # Strictly check if rank is genus
        rank = ncbi_manager.get_rank(tid)
        is_genus = (rank == "genus")
        
        taxid_cache[tid] = is_prok and is_genus

    mapped_df = mapped_df[mapped_df["TaxID"].map(taxid_cache)].copy()
    mapped_df["Name"] = mapped_df["TaxID"] # Update Name to TaxID

    # 4. Aggregate (Collapse by TaxID)
    final_df = taxid_collapse_utils.py.collapse_by_resolved_taxid(
        mapped_df, 
        assert_consistent=False
    )

    # 5. Standardize columns
    cols_order = ["Name", "tool", "data_type", "pair_id", "N_sample", "T_sample", "N", "T", "present_N", "present_T"]
    
    final_df["N"] = final_df["N"].astype(float)
    final_df["T"] = final_df["T"].astype(float)
    final_df["present_N"] = final_df["N"] > 0
    final_df["present_T"] = final_df["T"] > 0
    
    for c in cols_order:
        if c not in final_df.columns:
            final_df[c] = None
            
    final_df = final_df[cols_order]

    print(f"  Final Output: {final_df.shape}")
    return final_df