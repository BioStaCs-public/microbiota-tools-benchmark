#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Script: krakenuniq_bracken_adapter.py
Description: 
    Adapter for processing Bracken (KrakenUniq) output reports.
    - Reads Bracken reports generated from KrakenUniq results.
    - Filters for Genus level (Rank='G') and removes Homo (9605).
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
    Reads a Bracken/Kraken report file.
    Format: pct, clade_reads, taxon_reads, rank, taxid, name
    """
    cols = ["pct", "clade_reads", "taxon_reads", "rank", "taxid", "name"]
    try:
        df = pd.read_csv(path, sep="\t", header=None, names=cols, dtype={"rank": str, "taxid": str})
        df["pct"] = pd.to_numeric(df["pct"], errors="coerce").fillna(0.0)
        df["rank"] = df["rank"].astype(str).str.strip()
        df["taxid"] = df["taxid"].astype(str).str.strip()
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

def build_krakenuniq_bracken_df(
    dirs: Dict[str, str], 
    *, 
    tool_name="Bracken (KrakenUniq)", 
    remove_samples: Set[str] = None
) -> pd.DataFrame:
    """
    Builds a standardized long-format DataFrame from KrakenUniq-Bracken output directories.
    
    Args:
        dirs: Dict mapping data_type (e.g. "16S", "WGS") to directory path.
        tool_name: Name of the tool (default "Bracken (KrakenUniq)").
        remove_samples: Set of sample names to exclude.
        
    Returns:
        DataFrame with columns: [Name, tool, data_type, pair_id, N_sample, T_sample, N, T, present_N, present_T]
    """
    if remove_samples is None:
        remove_samples = set()

    chunks = []

    for data_type, base_dir in dirs.items():
        # Look for *_bracken_genuses.kreport
        files = sorted(glob.glob(os.path.join(base_dir, "*", "*_bracken_genuses.kreport")))
        
        if not files:
            print(f"Warning: No Bracken(KU) files found in {base_dir}")
            continue

        sample_series = {}   # sample -> Series(Name->pct)
        sample_present = {}  # sample -> set(Name)

        for f in files:
            sample = os.path.basename(os.path.dirname(f))
            if sample in remove_samples:
                continue

            df = read_kreport(f)
            if df.empty:
                continue

            # Filter: Genus level (Rank='G') + Remove Homo (9605)
            # Note: KrakenUniq sometimes uses '9605' or '9606'
            mask = (df["rank"] == "G") & (~df["taxid"].isin(["9605", "9606"]))
            g = df[mask].copy()

            if g.empty:
                sample_series[sample] = pd.Series(dtype=float)
                sample_present[sample] = set()
                continue

            g["Name"] = g["taxid"].astype(str)
            g["pct"] = pd.to_numeric(g["pct"], errors="coerce").fillna(0.0)

            # Aggregate duplicates
            ser = g.groupby("Name")["pct"].sum()

            sample_series[sample] = ser
            sample_present[sample] = set(ser.index.astype(str))

        if not sample_series:
            continue

        # Create Matrix
        table = pd.DataFrame(sample_series).fillna(0.0)

        # Identify Pairs
        pairs = get_paired_columns(table.columns)
        if len(pairs) == 0:
            print(f"Warning: [{data_type}] No N/T paired samples found in Bracken(KU) columns.")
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

    ku_bracken_df = pd.concat(chunks, ignore_index=True)

    ku_bracken_df = ku_bracken_df.sort_values(
        by=["tool", "data_type", "pair_id", "Name"],
        kind="mergesort"
    ).reset_index(drop=True)

    return ku_bracken_df


# ==============================================================================
# 2. Pipeline Execution Wrapper
# ==============================================================================

def run_krakenuniq_bracken_preprocessing(
    ku_bracken_dirs: Dict[str, str],
    remove_samples: Set[str],
    parent_map: Dict[int, int],
    merged_map: Dict[int, int],
    delnodes_set: Set[int],
    rank_map: Dict[int, str],
    # External functions passed as arguments
    validate_pairs_longdf_func,
    add_anchor_columns_func,
    collapse_func,
    tool_name="Bracken (KrakenUniq)"
) -> pd.DataFrame:
    """
    Executes the full Bracken (KrakenUniq) preprocessing pipeline.
    """
    print(f"[{tool_name} Pipeline] Building base DataFrame...")
    ku_bracken_df = build_krakenuniq_bracken_df(
        ku_bracken_dirs, 
        tool_name=tool_name, 
        remove_samples=remove_samples
    )

    if ku_bracken_df.empty:
        print(f"Warning: {tool_name} DataFrame is empty.")
        return pd.DataFrame()

    # 1. Validate
    print(f"[{tool_name} Pipeline] Validating pairs...")
    summary, integrity, bad_pairs, bad_samples = validate_pairs_longdf_func(ku_bracken_df, name="krakenuniq_bracken_df")
    if not integrity:
        print(f"Warning: validation issues found in {tool_name} data.")

    # 2. Add Anchors
    print(f"[{tool_name} Pipeline] Adding taxonomy anchors...")
    ku_bracken_df_add_anchor = add_anchor_columns_func(
        ku_bracken_df,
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
    ku_bracken_df_add_anchor_updated = collapse_func(
        ku_bracken_df_add_anchor,
        assert_consistent=True
    )
    
    return ku_bracken_df_add_anchor_updated