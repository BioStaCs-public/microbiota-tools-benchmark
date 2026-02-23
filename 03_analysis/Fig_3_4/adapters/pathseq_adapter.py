#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Script: pathseq_adapter.py
Description: 
    Adapter for processing PathSeq output tables.
    - Reads PathSeq result files (.pathseq.csv).
    - Filters for Genus level and Bacteria/Archaea kingdoms.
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

REQUIRED_COLS = [
    "tax_id", "taxonomy", "type", "name", "kingdom", "score", "score_normalized",
    "reads", "unambiguous", "reference_length"
]

def read_pathseq_file(path: str) -> pd.DataFrame:
    """Reads a PathSeq result file, handling tab or comma separators."""
    try:
        df = pd.read_csv(path, sep="\t")
        if df.shape[1] <= 1:
            df = pd.read_csv(path)  # fallback to comma
        df.columns = [c.strip() for c in df.columns]
        
        missing = [c for c in REQUIRED_COLS if c not in df.columns]
        if missing:
            raise KeyError(f"{os.path.basename(path)} missing columns: {missing}. got={list(df.columns)}")
        return df
    except Exception as e:
        print(f"Error reading file {path}: {e}")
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

def build_pathseq_df(
    pathseq_dirs: Dict[str, str], 
    *, 
    tool_name="PathSeq", 
    remove_samples: Set[str] = None
) -> pd.DataFrame:
    """
    Builds a standardized long-format DataFrame from PathSeq output directories.
    
    Args:
        pathseq_dirs: Dict mapping data_type (e.g. "16S", "WGS") to directory path.
        tool_name: Name of the tool (default "PathSeq").
        remove_samples: Set of sample names to exclude.
        
    Returns:
        DataFrame with columns: [Name, tool, data_type, pair_id, N_sample, T_sample, N, T, present_N, present_T]
    """
    if remove_samples is None:
        remove_samples = set()

    chunks = []

    for data_type, base_dir in pathseq_dirs.items():
        # Find all .pathseq.csv files
        files = sorted(glob.glob(os.path.join(base_dir, "*", "*.pathseq.csv")))
        if not files:
            print(f"Warning: No PathSeq files found in {base_dir}")
            continue

        sample_series = {}   # sample -> pd.Series(Name -> value)
        sample_present = {}  # sample -> set(Name) for presence check

        for f in files:
            # Assume sample name is the parent directory name
            sample = os.path.basename(os.path.dirname(f))
            if sample in remove_samples:
                continue

            df = read_pathseq_file(f)
            if df.empty:
                continue

            # Filter: Genus level + Bacteria/Archaea
            # Note: PathSeq 'type' column usually contains rank info
            mask = (
                (df["type"].astype(str).str.strip().str.lower() == "genus") &
                (df["kingdom"].astype(str).str.strip().isin(["Bacteria", "Archaea"]))
            )
            g = df[mask].copy()

            if g.empty:
                continue

            g["Name"] = g["tax_id"].astype(str)
            # Use 'score_normalized' as the abundance metric
            g["score_normalized"] = pd.to_numeric(g["score_normalized"], errors="coerce").fillna(0.0)

            # Aggregate if multiple rows exist for same Name (summing score)
            ser = g.groupby("Name")["score_normalized"].sum()

            sample_series[sample] = ser
            sample_present[sample] = set(ser.index.astype(str))

        if not sample_series:
            continue

        # Combine all samples into a wide table [TaxID x Samples]
        table = pd.DataFrame(sample_series).fillna(0.0)

        # Identify Pairs
        pairs = get_paired_columns(table.columns)
        if len(pairs) == 0:
            print(f"Warning: [{data_type}] No N/T paired samples found in PathSeq table columns.")
            continue

        empty_set = set()

        for pair_id, n_col, t_col in pairs:
            tmp = table[[n_col, t_col]].copy()
            tmp = tmp.rename(columns={n_col: "N", t_col: "T"})
            
            # Determine presence based on whether the ID appeared in the original file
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
            
            # Reorder columns
            cols = ["Name", "tool", "data_type", "pair_id", "N_sample", "T_sample", "N", "T", "present_N", "present_T"]
            tmp = tmp[cols].reset_index(drop=True)
            chunks.append(tmp)

    if not chunks:
        return pd.DataFrame()

    pathseq_df = pd.concat(chunks, ignore_index=True)

    # Sort for consistency
    pathseq_df = pathseq_df.sort_values(
        by=["tool", "data_type", "pair_id", "Name"],
        kind="mergesort"
    ).reset_index(drop=True)

    return pathseq_df


# ==============================================================================
# 2. Pipeline Execution Wrapper
# ==============================================================================

def run_pathseq_preprocessing(
    pathseq_dirs: Dict[str, str],
    remove_samples: Set[str],
    parent_map: Dict[int, int],
    merged_map: Dict[int, int],
    delnodes_set: Set[int],
    rank_map: Dict[int, str],
    # External functions passed as arguments
    validate_pairs_longdf_func,
    add_anchor_columns_func,
    collapse_func,
    tool_name="PathSeq"
) -> pd.DataFrame:
    """
    Executes the full PathSeq preprocessing pipeline:
    Build -> Validate -> Add Anchors -> Collapse
    """
    print(f"[{tool_name} Pipeline] Building base DataFrame...")
    pathseq_df = build_pathseq_df(
        pathseq_dirs, 
        tool_name=tool_name, 
        remove_samples=remove_samples
    )

    if pathseq_df.empty:
        print(f"Warning: {tool_name} DataFrame is empty.")
        return pd.DataFrame()

    # 1. Validate
    print(f"[{tool_name} Pipeline] Validating pairs...")
    summary, integrity, bad_pairs, bad_samples = validate_pairs_longdf_func(pathseq_df, name="pathseq_df")
    if not integrity:
        print(f"Warning: validation issues found in {tool_name} data.")

    # 2. Add Anchors (Taxonomy Classification)
    print(f"[{tool_name} Pipeline] Adding taxonomy anchors...")
    pathseq_df_add_anchor = add_anchor_columns_func(
        pathseq_df,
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
    # Note: Even though it's named 'collapse_qiime2...', the logic is generic for this format
    print(f"[{tool_name} Pipeline] Collapsing by resolved TaxID...")
    pathseq_df_add_anchor_updated = collapse_func(
        pathseq_df_add_anchor,
        assert_consistent=True
    )
    
    return pathseq_df_add_anchor_updated