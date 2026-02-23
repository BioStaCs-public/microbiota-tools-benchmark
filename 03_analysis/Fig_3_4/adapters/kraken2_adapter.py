#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Script: kraken2_adapter.py
Description: 
    Adapter for processing Kraken2 output reports (.kreport).
    - Reads standard Kraken2 reports (no header).
    - Filters for Genus level (Rank='G') and removes Homo sapiens.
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

def read_kreport(path: str) -> pd.DataFrame:
    """
    Reads a Kraken2 report file (.kreport).
    Format: pct, clade_reads, taxon_reads, rank, taxid, name
    """
    cols = ["pct", "clade_reads", "taxon_reads", "rank", "taxid", "name"]
    try:
        df = pd.read_csv(path, sep="\t", header=None, names=cols, dtype={"rank": str, "taxid": str})
        df["pct"] = pd.to_numeric(df["pct"], errors="coerce").fillna(0.0)
        df["taxid"] = df["taxid"].astype(str).str.strip()
        df["rank"]  = df["rank"].astype(str).str.strip()
        return df
    except Exception as e:
        print(f"Error reading kreport {path}: {e}")
        return pd.DataFrame(columns=cols)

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

def build_kraken2_df(
    kraken2_dirs: Dict[str, str], 
    *, 
    tool_name="Kraken2", 
    remove_samples: Set[str] = None
) -> pd.DataFrame:
    """
    Builds a standardized long-format DataFrame from Kraken2 output directories.
    
    Args:
        kraken2_dirs: Dict mapping data_type (e.g. "16S", "WGS") to directory path.
        tool_name: Name of the tool (default "Kraken2").
        remove_samples: Set of sample names to exclude.
        
    Returns:
        DataFrame with columns: [Name, tool, data_type, pair_id, N_sample, T_sample, N, T, present_N, present_T]
        Note: 'Name' column contains TaxIDs (as strings).
    """
    if remove_samples is None:
        remove_samples = set()

    chunks = []

    for data_type, base_dir in kraken2_dirs.items():
        # Find all .kreport files, strictly excluding Bracken outputs
        files = sorted(
            f for f in glob.glob(os.path.join(base_dir, "*", "*.kreport"))
            if "_bracken" not in os.path.basename(f)
        )
        
        if not files:
            print(f"Warning: No Kraken2 files found in {base_dir}")
            continue

        sample_series = {}   # sample -> Series(Name->pct)
        sample_present = {}  # sample -> set(Name)

        for f in files:
            # Assume sample name is the parent directory name
            sample = os.path.basename(os.path.dirname(f))
            if sample in remove_samples:
                continue

            df = read_kreport(f)
            if df.empty:
                continue

            # Filter: Genus level (Rank='G') + Remove Homo (9605, 9606)
            HUMAN_TAXIDS = {"9605", "9606"}
            mask = (df["rank"] == "G") & (~df["taxid"].isin(HUMAN_TAXIDS))
            g = df[mask].copy()

            if g.empty:
                # Record empty sample to maintain pairing if needed
                sample_series[sample] = pd.Series(dtype=float)
                sample_present[sample] = set()
                continue

            # Use TaxID as Name
            g["Name"] = g["taxid"].astype(str)
            g["pct"]  = pd.to_numeric(g["pct"], errors="coerce").fillna(0.0)

            # Aggregate duplicates (sum percentages)
            ser = g.groupby("Name")["pct"].sum()

            sample_series[sample] = ser
            sample_present[sample] = set(ser.index.astype(str))

        if not sample_series:
            continue

        # Create wide matrix: TaxID x Samples
        table = pd.DataFrame(sample_series).fillna(0.0)

        # Identify Pairs
        pairs = get_paired_columns(table.columns)
        if len(pairs) == 0:
            print(f"Warning: [{data_type}] No N/T paired samples found in Kraken2 columns.")
            continue

        empty_set = set()

        for pair_id, n_col, t_col in pairs:
            tmp = table[[n_col, t_col]].copy()
            tmp = tmp.rename(columns={n_col: "N", t_col: "T"})

            # Determine presence based on original report content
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

    kraken2_df = pd.concat(chunks, ignore_index=True)

    # Sort for consistency
    kraken2_df = kraken2_df.sort_values(
        by=["tool", "data_type", "pair_id", "Name"],
        kind="mergesort"
    ).reset_index(drop=True)

    return kraken2_df


# ==============================================================================
# 2. Pipeline Execution Wrapper
# ==============================================================================

def run_kraken2_preprocessing(
    kraken2_dirs: Dict[str, str],
    remove_samples: Set[str],
    parent_map: Dict[int, int],
    merged_map: Dict[int, int],
    delnodes_set: Set[int],
    rank_map: Dict[int, str],
    # External functions passed as arguments
    validate_pairs_longdf_func,
    add_anchor_columns_func,
    collapse_func,
    tool_name="Kraken2"
) -> pd.DataFrame:
    """
    Executes the full Kraken2 preprocessing pipeline:
    Build -> Validate -> Add Anchors -> Collapse
    """
    print(f"[{tool_name} Pipeline] Building base DataFrame...")
    kraken2_df = build_kraken2_df(
        kraken2_dirs, 
        tool_name=tool_name, 
        remove_samples=remove_samples
    )

    if kraken2_df.empty:
        print(f"Warning: {tool_name} DataFrame is empty.")
        return pd.DataFrame()

    # 1. Validate
    print(f"[{tool_name} Pipeline] Validating pairs...")
    summary, integrity, bad_pairs, bad_samples = validate_pairs_longdf_func(kraken2_df, name="kraken2_df")
    if not integrity:
        print(f"Warning: validation issues found in {tool_name} data.")

    # 2. Add Anchors (Taxonomy Classification)
    print(f"[{tool_name} Pipeline] Adding taxonomy anchors...")
    kraken2_df_add_anchor = add_anchor_columns_func(
        kraken2_df,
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

    # 3. Collapse by Resolved TaxID
    print(f"[{tool_name} Pipeline] Collapsing by resolved TaxID...")
    kraken2_df_add_anchor_updated = collapse_func(
        kraken2_df_add_anchor,
        assert_consistent=True
    )
    
    return kraken2_df_add_anchor_updated