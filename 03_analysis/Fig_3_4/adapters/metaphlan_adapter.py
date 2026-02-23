#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Script: metaphlan_adapter.py
Description: 
    Adapter for processing MetaPhlAn 4 output profiles.
    - Reads MetaPhlAn profile files (*_profile.txt).
    - Filters for Genus level (clade_name ends with 'g__...') and valid taxIDs.
    - Uses NCBI TaxID as the primary identifier ('Name' column) where available.
    - Identifies paired samples (Normal/Tumor) and builds long-format DataFrame.
    - Integrates with taxonomy anchoring and collapsing workflows.

Dependencies:
    - taxid_collapse_utils (for collapse_by_resolved_taxid)
    - [External] validate_pairs_longdf
    - [External] add_anchor_columns
"""

import os
import glob
import numpy as np
import pandas as pd
from typing import Dict, List, Tuple, Set, Any

# ==============================================================================
# 1. Helper Functions
# ==============================================================================

def read_metaphlan_profile(path: str) -> pd.DataFrame:
    """
    Reads a MetaPhlAn profile file.
    Skips header lines starting with '#' until the column header line.
    """
    try:
        with open(path) as f:
            lines = f.readlines()
        
        # Find header line (starts with #clade_name)
        header_idx = next((i for i, line in enumerate(lines) if line.startswith("#clade_name")), None)
        
        if header_idx is None:
            raise ValueError(f"Header '#clade_name' not found in {path}")
            
        df = pd.read_csv(path, sep="\t", skiprows=header_idx)
        df.columns = [c.lstrip("#").strip() for c in df.columns]

        required = {"clade_name", "NCBI_tax_id", "relative_abundance"}
        missing = required - set(df.columns)
        if missing:
            raise KeyError(f"{os.path.basename(path)} missing columns: {sorted(missing)}. got={list(df.columns)}")
        return df
    except Exception as e:
        print(f"Error reading MetaPhlAn profile {path}: {e}")
        return pd.DataFrame()

def get_paired_columns(columns: list) -> List[Tuple[str, str, str]]:
    """
    Identify Normal(N)/Tumor(T) pairs from column names.
    Expects format PxxxN and PxxxT.
    Returns list of (base_id, n_col, t_col).
    """
    cols = list(columns)
    n_cols = sorted([c for c in cols if str(c).endswith("N")], key=str)
    pairs = []
    for n in n_cols:
        base = str(n)[:-1]
        t = base + "T"
        if t in cols:
            pairs.append((base, n, t))
    return pairs

def build_metaphlan_df(
    metaphlan_dirs: Dict[str, str], 
    *, 
    tool_name="MetaPhlAn", 
    remove_samples: Set[str] = None
) -> pd.DataFrame:
    """
    Builds a standardized long-format DataFrame from MetaPhlAn output directories.
    
    Args:
        metaphlan_dirs: Dict mapping data_type (e.g. "16S", "WGS") to directory path.
        tool_name: Name of the tool (default "MetaPhlAn").
        remove_samples: Set of sample names to exclude.
        
    Returns:
        DataFrame with columns: [Name, tool, data_type, pair_id, N_sample, T_sample, N, T, present_N, present_T]
    """
    if remove_samples is None:
        remove_samples = set()

    chunks = []

    for data_type, base_dir in metaphlan_dirs.items():
        # Look for *_profile.txt files
        files = sorted(glob.glob(os.path.join(base_dir, "*", "*_profile.txt")))

        if not files:
            print(f"Warning: No MetaPhlAn files found in {base_dir}")
            continue

        sample_series = {}   # sample -> Series(Name -> relative_abundance)
        sample_present = {}  # sample -> set(Name)

        for f in files:
            sample = os.path.basename(os.path.dirname(f))
            if sample in remove_samples:
                continue

            df = read_metaphlan_profile(f)
            if df.empty:
                continue

            # Drop special rows
            drop_set = {"NO_ALIGNMENTS", "UNCLASSIFIED"}
            clade = df["clade_name"].astype(str).str.strip()
            df = df[~clade.str.upper().isin(drop_set)].copy()

            # Filter for Genus level only (ends with 'g__...')
            # Logic: split by '|', take last element, check if it starts with 'g__'
            last_level = df["clade_name"].astype(str).str.split("|").str[-1].str.strip()
            genus_df = df[last_level.str.startswith("g__")].copy()

            if genus_df.empty:
                sample_series[sample] = pd.Series(dtype=float)
                sample_present[sample] = set()
                continue

            # Name extraction: Try NCBI TaxID first (last part of tax_id path)
            genus_taxid = genus_df["NCBI_tax_id"].astype(str).str.split("|").str[-1].str.strip()

            # Fallback to Genus Label if TaxID is missing/empty
            genus_label = (
                genus_df["clade_name"].astype(str)
                .str.split("|").str[-1]
                .str.strip()
            ) 
            genus_label = genus_label.str.replace(r"^g__", "", regex=True)

            # Use TaxID where available, else label
            # Note: Checking for non-empty string for taxid
            genus_df["Name"] = genus_taxid.where(genus_taxid.ne(""), genus_label)

            # Abundance
            genus_df["relative_abundance"] = pd.to_numeric(
                genus_df["relative_abundance"], errors="coerce"
            ).fillna(0.0)

            # Aggregate duplicates
            ser = genus_df.groupby("Name")["relative_abundance"].sum()

            sample_series[sample] = ser
            sample_present[sample] = set(ser.index.astype(str))

        if not sample_series:
            continue

        # Create Matrix
        table = pd.DataFrame(sample_series).fillna(0.0)

        # Identify Pairs
        pairs = get_paired_columns(table.columns)
        if len(pairs) == 0:
            print(f"Warning: [{data_type}] No N/T paired samples found in MetaPhlAn columns.")
            continue

        empty_set = set()

        for pair_id, n_col, t_col in pairs:
            tmp = table[[n_col, t_col]].copy()
            tmp = tmp.rename(columns={n_col: "N", t_col: "T"})

            n_set = sample_present.get(n_col, empty_set)
            t_set = sample_present.get(t_col, empty_set)

            names = tmp.index.astype(str)
            tmp["present_N"] = names.isin(n_set)
            tmp["present_T"] = names.isin(t_set)

            tmp.insert(0, "Name", names)
            tmp["tool"] = tool_name
            tmp["data_type"] = data_type
            tmp["pair_id"] = pair_id
            tmp["N_sample"] = n_col
            tmp["T_sample"] = t_col

            tmp = tmp.reset_index(drop=True)
            cols = ["Name", "tool", "data_type", "pair_id", "N_sample", "T_sample", "N", "T", "present_N", "present_T"]
            tmp = tmp[cols]
            chunks.append(tmp)

    if not chunks:
        return pd.DataFrame()

    metaphlan_df = pd.concat(chunks, ignore_index=True)

    metaphlan_df = metaphlan_df.sort_values(
        by=["tool", "data_type", "pair_id", "Name"],
        kind="mergesort"
    ).reset_index(drop=True)

    return metaphlan_df


# ==============================================================================
# 2. Pipeline Execution Wrapper
# ==============================================================================

def run_metaphlan_preprocessing(
    metaphlan_dirs: Dict[str, str],
    remove_samples: Set[str],
    parent_map: Dict[int, int],
    merged_map: Dict[int, int],
    delnodes_set: Set[int],
    rank_map: Dict[int, str],
    # External functions passed as arguments
    validate_pairs_longdf_func,
    add_anchor_columns_func,
    collapse_func,
    tool_name="MetaPhlAn"
) -> pd.DataFrame:
    """
    Executes the full MetaPhlAn preprocessing pipeline.
    """
    print(f"[{tool_name} Pipeline] Building base DataFrame...")
    metaphlan_df = build_metaphlan_df(
        metaphlan_dirs, 
        tool_name=tool_name, 
        remove_samples=remove_samples
    )

    if metaphlan_df.empty:
        print(f"Warning: {tool_name} DataFrame is empty.")
        return pd.DataFrame()

    # 1. Validate
    print(f"[{tool_name} Pipeline] Validating pairs...")
    summary, integrity, bad_pairs, bad_samples = validate_pairs_longdf_func(metaphlan_df, name="metaphlan_df")
    if not integrity:
        print(f"Warning: validation issues found in {tool_name} data.")

    # 2. Add Anchors
    print(f"[{tool_name} Pipeline] Adding taxonomy anchors...")
    metaphlan_df_add_anchor = add_anchor_columns_func(
        metaphlan_df,
        parent_map,
        merged_map,
        delnodes_set,
        rank_map=rank_map,
        name_col="Name",
        keep_prokaryote_only=True,
        add_genus_qc=True,
        build_genus_taxid_for_compare=True,
        keep_genus_only=True,     # Filter is_genus_after=False
        print_summary=True,
        show_progress=True,
        progress_desc=f"{tool_name}: classify taxids",
    )

    # 3. Collapse
    print(f"[{tool_name} Pipeline] Collapsing by resolved TaxID...")
    metaphlan_df_add_anchor_updated = collapse_func(
        metaphlan_df_add_anchor,
        assert_consistent=True
    )
    
    return metaphlan_df_add_anchor_updated