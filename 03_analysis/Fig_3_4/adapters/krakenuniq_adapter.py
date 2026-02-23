#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Script: krakenuniq_adapter.py
Description: 
    Adapter for processing KrakenUniq output reports.
    - Reads KrakenUniq report files (.kreport).
    - Filters for Genus level (rank='genus') and removes Homo (9605).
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

REQUIRED_COLS = ["%", "reads", "taxReads", "kmers", "dup", "cov", "taxID", "rank", "taxName"]

def read_krakenuniq_kreport(path: str) -> pd.DataFrame:
    """
    Reads a KrakenUniq report file.
    Handles comment lines (#) and specific column headers.
    """
    try:
        # KrakenUniq headers often start with #, read_csv comment='#' might skip header if it's the first line
        # But usually headers are explicit. We use sep="\t" and comment="#".
        df = pd.read_csv(path, sep="\t", comment="#", dtype={"taxID": str, "rank": str})
        df.columns = [c.strip() for c in df.columns]
        
        missing = [c for c in REQUIRED_COLS if c not in df.columns]
        if missing:
            # Sometimes header might be missing or different, strict check
            raise KeyError(f"{os.path.basename(path)} missing columns: {missing}. got={list(df.columns)}")

        df["%"] = pd.to_numeric(df["%"], errors="coerce").fillna(0.0)
        df["taxID"] = df["taxID"].astype(str).str.strip()
        df["rank"] = df["rank"].astype(str).str.strip()
        return df
    except Exception as e:
        print(f"Error reading KrakenUniq report {path}: {e}")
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

def build_krakenuniq_df(
    krakenuniq_dirs: Dict[str, str], 
    *, 
    tool_name="KrakenUniq", 
    remove_samples: Set[str] = None
) -> pd.DataFrame:
    """
    Builds a standardized long-format DataFrame from KrakenUniq output directories.
    
    Args:
        krakenuniq_dirs: Dict mapping data_type (e.g. "16S", "WGS") to directory path.
        tool_name: Name of the tool (default "KrakenUniq").
        remove_samples: Set of sample names to exclude.
        
    Returns:
        DataFrame with columns: [Name, tool, data_type, pair_id, N_sample, T_sample, N, T, present_N, present_T]
    """
    if remove_samples is None:
        remove_samples = set()

    chunks = []

    for data_type, base_dir in krakenuniq_dirs.items():
        # Find all .kreport files, exclude _bracken if any mix-up (though unlikely for uniq)
        files = sorted(
            f for f in glob.glob(os.path.join(base_dir, "*", "*.kreport"))
            if "_bracken" not in os.path.basename(f)
        )
        
        if not files:
            print(f"Warning: No KrakenUniq files found in {base_dir}")
            continue

        sample_series = {}   # sample -> Series(Name->%)
        sample_present = {}  # sample -> set(Name)

        for f in files:
            sample = os.path.basename(os.path.dirname(f))
            if sample in remove_samples:
                continue

            df = read_krakenuniq_kreport(f)
            if df.empty:
                continue

            # Filter: rank == "genus" (case-insensitive) + taxID != "9605" (Homo)
            # Note: KrakenUniq often outputs 'genus', not 'G'
            mask = (df["rank"].str.lower().eq("genus")) & (df["taxID"] != "9605")
            g = df[mask].copy()

            if g.empty:
                sample_series[sample] = pd.Series(dtype=float)
                sample_present[sample] = set()
                continue

            g["Name"] = g["taxID"].astype(str)
            g["%"] = pd.to_numeric(g["%"], errors="coerce").fillna(0.0)

            # Aggregate duplicates
            ser = g.groupby("Name")["%"].sum()

            sample_series[sample] = ser
            sample_present[sample] = set(ser.index.astype(str))

        if not sample_series:
            continue

        # Create Matrix
        table = pd.DataFrame(sample_series).fillna(0.0)

        # Identify Pairs
        pairs = get_paired_columns(table.columns)
        if len(pairs) == 0:
            print(f"Warning: [{data_type}] No N/T paired samples found in KrakenUniq columns.")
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

    krakenuniq_df = pd.concat(chunks, ignore_index=True)

    krakenuniq_df = krakenuniq_df.sort_values(
        by=["tool", "data_type", "pair_id", "Name"],
        kind="mergesort"
    ).reset_index(drop=True)

    return krakenuniq_df


# ==============================================================================
# 2. Pipeline Execution Wrapper
# ==============================================================================

def run_krakenuniq_preprocessing(
    krakenuniq_dirs: Dict[str, str],
    remove_samples: Set[str],
    parent_map: Dict[int, int],
    merged_map: Dict[int, int],
    delnodes_set: Set[int],
    rank_map: Dict[int, str],
    # External functions passed as arguments
    validate_pairs_longdf_func,
    add_anchor_columns_func,
    collapse_func,
    tool_name="KrakenUniq"
) -> pd.DataFrame:
    """
    Executes the full KrakenUniq preprocessing pipeline.
    """
    print(f"[{tool_name} Pipeline] Building base DataFrame...")
    krakenuniq_df = build_krakenuniq_df(
        krakenuniq_dirs, 
        tool_name=tool_name, 
        remove_samples=remove_samples
    )

    if krakenuniq_df.empty:
        print(f"Warning: {tool_name} DataFrame is empty.")
        return pd.DataFrame()

    # 1. Validate
    print(f"[{tool_name} Pipeline] Validating pairs...")
    summary, integrity, bad_pairs, bad_samples = validate_pairs_longdf_func(krakenuniq_df, name="krakenuniq_df")
    if not integrity:
        print(f"Warning: validation issues found in {tool_name} data.")

    # 2. Add Anchors
    print(f"[{tool_name} Pipeline] Adding taxonomy anchors...")
    krakenuniq_df_add_anchor = add_anchor_columns_func(
        krakenuniq_df,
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
    krakenuniq_df_add_anchor_updated = collapse_func(
        krakenuniq_df_add_anchor,
        assert_consistent=True
    )
    
    return krakenuniq_df_add_anchor_updated