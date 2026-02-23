#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Script: qiime2_adapter.py
Description: 
    Adapter for processing QIIME 2 output tables.
    - Identifies paired columns (Normal/Tumor).
    - Builds standardized long-format DataFrame.
    - Integrates with taxonomy anchoring and collapsing workflows.

Dependencies:
    - taxid_collapse_utils (for collapse_by_resolved_taxid)
    - [External] validate_pairs_longdf (Expected from your validation module)
    - [External] add_anchor_columns (Expected from your taxonomy module)
"""

import numpy as np
import pandas as pd
from typing import Dict, List, Tuple, Set, Any

# ==============================================================================
# 1. Helper Functions (Defined in snippet)
# ==============================================================================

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


def build_qiime2_df(
    qiime2_tables: Dict[str, pd.DataFrame], 
    *, 
    tool_name="QIIME2", 
    remove_samples: Set[str] = None,
    name_col="Genus_TaxID", 
    keep_genus_col=True
) -> pd.DataFrame:
    """
    Convert dictionary of QIIME 2 tables (index='#OTU ID', columns=Samples + Metadata)
    into a standardized long-format DataFrame.
    
    Output Columns:
        Name (Int64 TaxID), tool, data_type, pair_id, N_sample, T_sample, N, T, [Genus]
    """
    if remove_samples is None:
        remove_samples = set()
    else:
        remove_samples = set(remove_samples)

    out_chunks = []

    for data_type, df in qiime2_tables.items():
        if name_col not in df.columns:
            raise ValueError(f"[{data_type}] Missing required column: {name_col}")

        # 1) Filter Sample Columns
        meta_cols = {"Genus", "Genus_TaxID"}
        sample_cols = [c for c in df.columns if c not in meta_cols and c not in remove_samples]

        # 2) Numeric Conversion
        d = df.loc[:, ["Genus", "Genus_TaxID"] + sample_cols].copy()
        d[sample_cols] = d[sample_cols].apply(pd.to_numeric, errors="coerce").fillna(0.0)

        # 3) Identify Pairs
        pairs = get_paired_columns(sample_cols)
        if len(pairs) == 0:
            raise ValueError(f"[{data_type}] No N/T paired columns found (e.g., PxxxN <-> PxxxT).")

        # 4) Process TaxIDs
        taxid = pd.to_numeric(d["Genus_TaxID"], errors="coerce")
        ok = taxid.notna()
        d = d.loc[ok].copy()
        d["Genus_TaxID"] = taxid.loc[ok].astype("Int64")

        # 5) Build Feature Rows per Pair
        for pair_id, n_col, t_col in pairs:
            # Select columns
            cols_to_select = [n_col, t_col, "Genus_TaxID"]
            if keep_genus_col and "Genus" in d.columns:
                cols_to_select.append("Genus")
            
            tmp = d[cols_to_select].copy()
            tmp = tmp.rename(columns={n_col: "N", t_col: "T"})

            # Name = Genus_TaxID
            tmp.insert(0, "Name", tmp["Genus_TaxID"].astype("Int64"))

            # Metadata
            tmp["tool"] = tool_name
            tmp["data_type"] = data_type
            tmp["pair_id"] = pair_id
            tmp["N_sample"] = n_col
            tmp["T_sample"] = t_col

            # Reorder
            final_cols = ["Name", "tool", "data_type", "pair_id", "N_sample", "T_sample", "N", "T"]
            if keep_genus_col and "Genus" in tmp.columns:
                final_cols.insert(1, "Genus")
            
            tmp = tmp[final_cols].reset_index(drop=True)
            out_chunks.append(tmp)

    if not out_chunks:
        return pd.DataFrame()

    qiime2_df = pd.concat(out_chunks, ignore_index=True)
    qiime2_df["Name"] = pd.to_numeric(qiime2_df["Name"], errors="coerce").astype("Int64")

    return qiime2_df


# ==============================================================================
# 2. Pipeline Execution Wrapper
# ==============================================================================

def run_qiime2_preprocessing(
    qiime2_tables: Dict[str, pd.DataFrame],
    remove_samples: Set[str],
    parent_map: Dict[int, int],
    merged_map: Dict[int, int],
    delnodes_set: Set[int],
    rank_map: Dict[int, str],
    # External functions passed as arguments to avoid import errors in this standalone script
    validate_pairs_longdf_func,
    add_anchor_columns_func,
    collapse_func
) -> pd.DataFrame:
    """
    Executes the full QIIME 2 preprocessing pipeline:
    Build -> Validate -> Add Anchors -> Collapse
    """
    print("[QIIME2 Pipeline] Building base DataFrame...")
    qiime2_df = build_qiime2_df(
        qiime2_tables, 
        tool_name="QIIME2", 
        remove_samples=remove_samples,
        name_col="Genus_TaxID", 
        keep_genus_col=False
    )

    # Add presence flags
    qiime2_df["present_N"] = qiime2_df["N"].astype(float).gt(0.0)
    qiime2_df["present_T"] = qiime2_df["T"].astype(float).gt(0.0)

    # 1. Validate
    print("[QIIME2 Pipeline] Validating pairs...")
    summary, integrity, bad_pairs, bad_samples = validate_pairs_longdf_func(qiime2_df, name="qiime2_df")
    if not integrity:
        print("Warning: validation issues found in QIIME 2 data.")

    # 2. Add Anchors (Taxonomy Classification)
    print("[QIIME2 Pipeline] Adding taxonomy anchors...")
    qiime2_df_add_anchor = add_anchor_columns_func(
        qiime2_df,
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
        progress_desc="qiime2: classify taxids",
    )

    # 3. Collapse by Resolved TaxID
    print("[QIIME2 Pipeline] Collapsing by resolved TaxID...")
    qiime2_df_add_anchor_updated = collapse_func(
        qiime2_df_add_anchor,
        assert_consistent=True
    )
    
    return qiime2_df_add_anchor_updated