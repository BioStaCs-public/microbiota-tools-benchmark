#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Script: ncbi_mapper.py
Description: 
    Builds NCBI genus name -> taxid index (with BA-ambiguous resolver)
    and maps genus names in a DataFrame to TaxIDs.
"""

from pathlib import Path
from collections import defaultdict
from functools import lru_cache
import pandas as pd
import re
from typing import Union

# -------------------------
# Build NCBI genus name -> taxid index (with BA-ambiguous resolver)
# -------------------------
def build_ncbi_genus_name_mapper(
    nodes_dmp: Union[str, Path],
    names_dmp: Union[str, Path],
    cache_size: int = 200000,
    verbose: bool = True,
):
    nodes_dmp = Path(nodes_dmp)
    names_dmp = Path(names_dmp)

    assert nodes_dmp.exists(), f"Missing: {nodes_dmp}"
    assert names_dmp.exists(), f"Missing: {names_dmp}"

    # ---- 1) genus taxids + parent map ----
    genus_taxids = set()
    parent_map = {}

    with nodes_dmp.open("r", encoding="utf-8", errors="replace") as f:
        for line in f:
            parts = [p.strip() for p in line.split("|")]
            if len(parts) < 3:
                continue
            tid, pid, rank = parts[0], parts[1], parts[2]
            if tid.isdigit() and pid.isdigit():
                tid_i = int(tid)
                pid_i = int(pid)
                parent_map[tid_i] = pid_i
                if rank == "genus":
                    genus_taxids.add(tid_i)

    # ---- 2) scientific names ----
    sci_name_to_taxids = defaultdict(set)  # scientific_name(lower) -> set(genus_taxid)
    taxid_to_sci_name = {}
    sci_name_all = {}  # all-rank scientific names for roots lookup

    with names_dmp.open("r", encoding="utf-8", errors="replace") as f:
        for line in f:
            parts = [p.strip() for p in line.split("|")]
            if len(parts) < 4:
                continue
            tid, name_txt, name_class = parts[0], parts[1], parts[3]
            if not tid.isdigit():
                continue
            tid_i = int(tid)

            if name_class == "scientific name":
                sci_name_all[tid_i] = name_txt

            if tid_i in genus_taxids and name_class == "scientific name":
                taxid_to_sci_name[tid_i] = name_txt
                sci_name_to_taxids[name_txt.lower()].add(tid_i)

    bacteria_roots = set([tid for tid, nm in sci_name_all.items() if nm == "Bacteria"])
    archaea_roots  = set([tid for tid, nm in sci_name_all.items() if nm == "Archaea"])
    assert bacteria_roots and archaea_roots, "Cannot find 'Bacteria'/'Archaea' in names.dmp"

    @lru_cache(maxsize=cache_size)
    def _in_lineage(tid: int, root: int) -> bool:
        cur = tid
        for _ in range(3000):
            if cur == root:
                return True
            if cur == 1:
                return False
            nxt = parent_map.get(cur)
            if nxt is None or nxt == cur:
                return False
            cur = nxt
        return False

    @lru_cache(maxsize=cache_size)
    def superkingdom_of(tid: int) -> str:
        for r in bacteria_roots:
            if _in_lineage(tid, r):
                return "Bacteria"
        for r in archaea_roots:
            if _in_lineage(tid, r):
                return "Archaea"
        return "Other"

    def _filter_to_ba(cands):
        kept = []
        if not isinstance(cands, (list, tuple, set)):
            return []
        for x in cands:
            try:
                tid = int(x)
            except Exception:
                continue
            if superkingdom_of(tid) in ("Bacteria", "Archaea"):
                kept.append(tid)
        return sorted(set(kept))

    def map_genus_to_taxid(genus):
        if genus is None:
            return (pd.NA, "no_genus", [])
        g = str(genus).strip()
        if g == "":
            return (pd.NA, "no_genus", [])
        key = g.lower()

        cands = sorted(sci_name_to_taxids.get(key, set()))
        if len(cands) == 0:
            return (pd.NA, "unmatched", [])
        if len(cands) == 1:
            return (cands[0], "unique", cands)

        kept = _filter_to_ba(cands)
        if len(kept) == 1:
            return (kept[0], "unique", kept)
        return (pd.NA, "ambiguous", kept if kept else cands)

    if verbose:
        print(f"[NCBI mapper] genus_taxids={len(genus_taxids):,}")
        print(f"[NCBI mapper] genus scientific names={len(sci_name_to_taxids):,}")
        print(f"[NCBI mapper] Bacteria_roots total={len(bacteria_roots)}")
        print(f"[NCBI mapper] Archaea_roots total={len(archaea_roots)}")

    return map_genus_to_taxid


# -------------------------
# Apply to a tool long df: Name(genus) -> Name(taxid Int64)
# -------------------------
def map_longdf_name_to_taxid_inplace(
    df_long: pd.DataFrame,
    map_genus_to_taxid_func,
    name_col: str = "Name",
    drop_unmapped: bool = True,
    keep_debug_cols: bool = False,
    print_summary: bool = True,
    tool_col: str = "tool",
    data_type_col: str = "data_type",
):
    assert name_col in df_long.columns, f"Missing column: {name_col}"

    out = df_long.copy()

    def _norm_genus(x):
        if x is None:
            return None
        s = str(x).strip()
        if s.startswith("[") and s.endswith("]") and len(s) >= 3:
            s = s[1:-1].strip()
        return s if s != "" else None

    out["_Genus_norm"] = out[name_col].map(_norm_genus)

    mapped = out["_Genus_norm"].map(map_genus_to_taxid_func)
    out["Genus_TaxID"] = [x[0] for x in mapped]
    out["TaxID_status"] = [x[1] for x in mapped]
    out["TaxID_candidates"] = [x[2] for x in mapped]

    if print_summary:
        u = out[["_Genus_norm", "TaxID_status"]].drop_duplicates()
        total_u = int(u["_Genus_norm"].notna().sum())
        ok_u = int(u["TaxID_status"].eq("unique").sum())

        total_r = int(out["_Genus_norm"].notna().sum())
        ok_r = int(out["TaxID_status"].eq("unique").sum())

        tool_name = out[tool_col].iloc[0] if tool_col in out.columns and len(out) else "NA"
        dtypes = sorted(out[data_type_col].dropna().unique().tolist()) if data_type_col in out.columns else []

        print(f"[map_longdf] tool={tool_name} data_type={dtypes}")
        print(f"[map_longdf] unique-genus mapped: {ok_u:,}/{total_u:,} ({(ok_u/total_u if total_u else 0):.2%})")
        print(f"[map_longdf] rows mapped:        {ok_r:,}/{total_r:,} ({(ok_r/total_r if total_r else 0):.2%})")
        print("[map_longdf] TaxID_status counts (rows):")
        print(out["TaxID_status"].value_counts(dropna=False))

    if drop_unmapped:
        out = out[out["TaxID_status"].eq("unique")].copy()

    out[name_col] = pd.to_numeric(out["Genus_TaxID"], errors="coerce").astype("Int64")

    if not keep_debug_cols:
        out = out.drop(columns=["_Genus_norm", "Genus_TaxID", "TaxID_status", "TaxID_candidates"], errors="ignore")

    return out

# -------------------------
# Usage Example (based on provided paths)
# -------------------------
if __name__ == "__main__":
    # Configure your paths here or pass them when importing
    NODES_DMP = "nodes.dmp"
    NAMES_DMP = "names.dmp"

    if Path(NODES_DMP).exists() and Path(NAMES_DMP).exists():
        print("Initializing NCBI mapper...")
        # 1) build mapper once
        map_genus_to_taxid = build_ncbi_genus_name_mapper(NODES_DMP, NAMES_DMP, verbose=True)
    else:
        print("Warning: DMP files not found at default paths. Please update paths.")