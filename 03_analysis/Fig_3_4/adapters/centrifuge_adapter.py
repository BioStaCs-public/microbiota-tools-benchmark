#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Script: centrifuge_adapter.py
Description: 
    Adapter for processing Centrifuge output reports.
    - Reads Centrifuge report files (*_report.tsv).
    - Filters for Genus level (taxRank='genus') and removes Homo (9605).
    - Uses TaxID as the primary identifier ('Name' column).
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

def read_centrifuge_report(path: str) -> pd.DataFrame:
    """
    Reads a Centrifuge report file (*_report.tsv).
    Expected columns: taxRank, taxID, numReads, etc.
    """
    try:
        df = pd.read_csv(path, sep="\t")
        df.columns = [c.strip() for c in df.columns]
        required = {"taxRank", "taxID", "numReads"}
        missing = required - set(df.columns)
        if missing:
            raise KeyError(f"{os.path.basename(path)} missing columns: {sorted(missing)}. got={list(df.columns)}")
        return df
    except Exception as e:
        print(f"Error reading Centrifuge report {path}: {e}")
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

def build_centrifuge_df(
    centrifuge_dirs: Dict[str, str], 
    *, 
    tool_name="Centrifuge", 
    remove_samples: Set[str] = None
) -> pd.DataFrame:
    """
    Builds a standardized long-format DataFrame from Centrifuge output directories.
    
    Args:
        centrifuge_dirs: Dict mapping data_type (e.g. "16S", "WGS") to directory path.
        tool_name: Name of the tool (default "Centrifuge").
        remove_samples: Set of sample names to exclude.
        
    Returns:
        DataFrame with columns: [Name, tool, data_type, pair_id, N_sample, T_sample, N, T, present_N, present_T]
    """
    if remove_samples is None:
        remove_samples = set()

    chunks = []

    for data_type, base_dir in centrifuge_dirs.items():
        # Look for *_report.tsv files
        files = sorted(glob.glob(os.path.join(base_dir, "*", "*_report.tsv")))

        if not files:
            print(f"Warning: No Centrifuge files found in {base_dir}")
            continue

        sample_series = {}   # sample -> Series(Name -> numReads)
        sample_present = {}  # sample -> set(Name)

        for f in files:
            sample = os.path.basename(os.path.dirname(f))
            if sample in remove_samples:
                continue

            df = read_centrifuge_report(f)
            if df.empty:
                continue

            # Filter: taxRank == 'genus' (case-insensitive)
            mask = df["taxRank"].astype(str).str.strip().str.lower().eq("genus")
            genus_df = df[mask].copy()

            # Remove Homo (9605)
            genus_df["taxID"] = genus_df["taxID"].astype(str).str.strip()
            genus_df = genus_df[genus_df["taxID"] != "9605"].copy()

            if genus_df.empty:
                sample_series[sample] = pd.Series(dtype=float)
                sample_present[sample] = set()
                continue

            # Name = taxID
            genus_df["Name"] = genus_df["taxID"].astype(str)

            # numReads -> float
            genus_df["numReads"] = pd.to_numeric(genus_df["numReads"], errors="coerce").fillna(0.0)

            # Aggregate duplicates (sum numReads)
            ser = genus_df.groupby("Name")["numReads"].sum()

            sample_series[sample] = ser
            sample_present[sample] = set(ser.index.astype(str))

        if not sample_series:
            continue

        # Create Matrix
        table = pd.DataFrame(sample_series).fillna(0.0)

        # Identify Pairs
        pairs = get_paired_columns(table.columns)
        if len(pairs) == 0:
            print(f"Warning: [{data_type}] No N/T paired samples found in Centrifuge columns.")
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

    centrifuge_df = pd.concat(chunks, ignore_index=True)

    centrifuge_df = centrifuge_df.sort_values(
        by=["tool", "data_type", "pair_id", "Name"],
        kind="mergesort"
    ).reset_index(drop=True)

    return centrifuge_df


# ==============================================================================
# 2. Pipeline Execution Wrapper
# ==============================================================================

def run_centrifuge_preprocessing(
    centrifuge_dirs: Dict[str, str],
    remove_samples: Set[str],
    parent_map: Dict[int, int],
    merged_map: Dict[int, int],
    delnodes_set: Set[int],
    rank_map: Dict[int, str],
    # External functions passed as arguments
    validate_pairs_longdf_func,
    add_anchor_columns_func,
    collapse_func,
    tool_name="Centrifuge"
) -> pd.DataFrame:
    """
    Executes the full Centrifuge preprocessing pipeline.
    """
    print(f"[{tool_name} Pipeline] Building base DataFrame...")
    centrifuge_df = build_centrifuge_df(
        centrifuge_dirs, 
        tool_name=tool_name, 
        remove_samples=remove_samples
    )

    if centrifuge_df.empty:
        print(f"Warning: {tool_name} DataFrame is empty.")
        return pd.DataFrame()

    # 1. Validate
    print(f"[{tool_name} Pipeline] Validating pairs...")
    summary, integrity, bad_pairs, bad_samples = validate_pairs_longdf_func(centrifuge_df, name="centrifuge_df")
    if not integrity:
        print(f"Warning: validation issues found in {tool_name} data.")

    # 2. Add Anchors
    print(f"[{tool_name} Pipeline] Adding taxonomy anchors...")
    centrifuge_df_add_anchor = add_anchor_columns_func(
        centrifuge_df,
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
    centrifuge_df_add_anchor_updated = collapse_func(
        centrifuge_df_add_anchor,
        assert_consistent=True
    )
    
    return centrifuge_df_add_anchor_updated