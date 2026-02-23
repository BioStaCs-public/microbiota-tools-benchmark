import os
import glob
import pandas as pd
import numpy as np
import taxid_collapse_utils.py

# Constant definition
TOOL_NAME = "HUMAnN3"
DROP_LABELS = {"UNCLASSIFIED", "NO_ALIGNMENTS"}

def read_humann3_profile(path: str) -> pd.DataFrame:
    """Read HUMAnN3 taxonomic_profile.tsv"""
    try:
        # Pre-read to find the header line
        with open(path) as f:
            lines = f.readlines()
        
        header_idx = -1
        for i, line in enumerate(lines):
            if line.startswith("#clade_name"):
                header_idx = i
                break
        
        if header_idx == -1:
            print(f"[Warning] No header (#clade_name) found in {path}")
            return pd.DataFrame()

        df = pd.read_csv(path, sep="\t", skiprows=header_idx)
        df.columns = [c.lstrip("#").strip() for c in df.columns]
        
        required = {"clade_name", "NCBI_tax_id", "relative_abundance"}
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

def process_humann3_directories(input_dirs, remove_samples=None):
    """Traverse directories to read files, generating a wide table"""
    if remove_samples is None:
        remove_samples = set()

    chunks = []

    for data_type, base_dir in input_dirs.items():
        if not os.path.exists(base_dir):
            print(f"[Warning] Directory not found: {base_dir}")
            continue

        sample_dirs = sorted([d for d in glob.glob(os.path.join(base_dir, "P*")) if os.path.isdir(d)])
        sample_series = {}
        sample_present_sets = {}

        for sd in sample_dirs:
            sample = os.path.basename(sd)
            if sample in remove_samples:
                continue

            # Filename is usually {sample}_taxonomic_profile.tsv
            profile_fp = os.path.join(sd, f"{sample}_taxonomic_profile.tsv")
            if (not os.path.exists(profile_fp)) or os.path.getsize(profile_fp) == 0:
                sample_series[sample] = pd.Series(dtype=float)
                sample_present_sets[sample] = set()
                continue

            df = read_humann3_profile(profile_fp)
            if df.empty:
                sample_series[sample] = pd.Series(dtype=float)
                sample_present_sets[sample] = set()
                continue

            # 1. Basic filtering (exclude UNCLASSIFIED)
            clade = df["clade_name"].astype(str).str.strip()
            df = df[~clade.str.upper().isin(DROP_LABELS)].copy()

            # 2. Keep only Genus level
            # Logic: Take the last segment after pipe splitting, check if it starts with g__
            last_level = df["clade_name"].astype(str).str.split("|").str[-1].str.strip()
            genus_df = df[last_level.str.startswith("g__")].copy()

            if genus_df.empty:
                sample_series[sample] = pd.Series(dtype=float)
                sample_present_sets[sample] = set()
                continue

            # 3. Extract identifier (Prioritize TaxID, fallback to Name)
            # NCBI_tax_id column is usually also pipe-separated (e.g. 1|2|1234)
            genus_taxid = genus_df["NCBI_tax_id"].astype(str).str.split("|").str[-1].str.strip()
            
            # Clean Genus Name (remove g__ prefix)
            genus_label = last_level.str.replace(r"^g__", "", regex=True)

            # If TaxID is valid (exists and is not an empty string), use TaxID; otherwise use Name
            # Note: We temporarily store mixed types here, map them uniformly later
            # Often HUMAnN provides specific TaxID, best to use it directly
            final_names = genus_taxid.where(genus_taxid.ne("") & genus_taxid.ne("None"), genus_label)
            
            genus_df["Name"] = final_names
            
            # 4. Extract values
            genus_df["relative_abundance"] = pd.to_numeric(genus_df["relative_abundance"], errors="coerce").fillna(0.0)

            # 5. Aggregate
            ser = genus_df.groupby("Name")["relative_abundance"].sum()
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
            
            n_set = sample_present_sets.get(n_col, set())
            t_set = sample_present_sets.get(t_col, set())
            
            tmp["present_N"] = tmp["Name"].isin(n_set)
            tmp["present_T"] = tmp["Name"].isin(t_set)
            
            tmp["tool"] = TOOL_NAME
            tmp["data_type"] = data_type
            tmp["pair_id"] = pair_id
            tmp["N_sample"] = n_col
            tmp["T_sample"] = t_col
            
            mask = (tmp["N"] > 0) | (tmp["T"] > 0)
            tmp = tmp[mask].copy()
            chunks.append(tmp)

    if not chunks:
        return pd.DataFrame()

    return pd.concat(chunks, ignore_index=True)

def run_humann3_adapter(input_dirs, ncbi_manager, remove_samples=None):
    """Main entry point"""
    print(f"--- Processing {TOOL_NAME} ---")
    
    # 1. Read data (Name can be TaxID string or Genus Name string)
    raw_df = process_humann3_directories(input_dirs, remove_samples)
    if raw_df.empty:
        print(f"No data found for {TOOL_NAME}")
        return pd.DataFrame()

    # 2. Uniformly convert to TaxID
    # Separate existing numeric TaxIDs and character Names
    # Try converting Name to number; if successful it is TaxID, otherwise query
    
    # Define a helper conversion function
    def resolve_to_taxid(val):
        val_str = str(val).strip()
        # If pure number, treat directly as TaxID
        if val_str.isdigit():
            return int(val_str)
        # Otherwise query NCBI
        tid = ncbi_manager.get_taxid_from_name(val_str, fuzzy=False)
        return tid

    # For efficiency, map unique Names
    unique_names = raw_df["Name"].unique()
    map_dict = {}
    for name in unique_names:
        tid = resolve_to_taxid(name)
        if tid:
            map_dict[name] = tid
            
    raw_df["TaxID"] = raw_df["Name"].map(map_dict)
    mapped_df = raw_df.dropna(subset=["TaxID"]).copy()
    mapped_df["TaxID"] = mapped_df["TaxID"].astype(int)
    
    print(f"  Mapping stats: {len(raw_df)} rows -> {len(mapped_df)} rows mapped to TaxIDs.")

    # 3. Filter (Prokaryote + Genus)
    unique_ids = mapped_df["TaxID"].unique()
    valid_ids = set()
    for tid in unique_ids:
        if ncbi_manager.is_prokaryote(tid) and ncbi_manager.get_rank(tid) == "genus":
            valid_ids.add(tid)
            
    filtered_df = mapped_df[mapped_df["TaxID"].isin(valid_ids)].copy()
    
    # Update Name to TaxID
    filtered_df["Name"] = filtered_df["TaxID"]

    # 4. Aggregate
    final_df = taxid_collapse_utils.py.collapse_by_resolved_taxid(
        filtered_df,
        assert_consistent=False 
    )

    # 5. Standardize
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