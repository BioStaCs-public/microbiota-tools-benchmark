#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Script: taxid_collapse_utils.py
Description: 
    Helper functions to collapse taxid by resolved TaxID.
"""

import pandas as pd

def collapse_by_resolved_taxid(
    df_add_anchor: pd.DataFrame,
    *,
    assert_consistent: bool = True,
    max_report_groups: int = 20,
    taxid_status_priority = ("merged", "ok"),
) -> pd.DataFrame:
    """
    - Replace Name with resolved_taxid (Int64).
    - Group by (Name, tool, data_type, pair_id).
      * N, T: sum
      * present_N, present_T: logical OR over group (any True)
      * taxid_status: priority reduction (merged > ok)
      * others: first (optionally assert consistency)
    """
    df = df_add_anchor.copy()

    # Name <- resolved_taxid (Int64)
    df["Name"] = pd.to_numeric(df["resolved_taxid"], errors="coerce").round(0).astype("Int64")
    df = df[df["Name"].notna()].copy()

    group_cols = ["Name", "tool", "data_type", "pair_id"]

    has_present_N = "present_N" in df.columns
    has_present_T = "present_T" in df.columns
    has_taxid_status = "taxid_status" in df.columns

    # -------------------------
    # Consistency check
    # -------------------------
    if assert_consistent:
        exclude = set(group_cols) | {"N", "T"}
        if has_present_N: exclude.add("present_N")
        if has_present_T: exclude.add("present_T")
        if has_taxid_status: exclude.add("taxid_status")

        check_cols = [c for c in df.columns if c not in exclude]

        if check_cols:
            nunique_df = df.groupby(group_cols, dropna=False)[check_cols].nunique(dropna=True)
            conflict_mask = (nunique_df > 1).any(axis=1)

            if conflict_mask.any():
                conflict_groups = nunique_df[conflict_mask].copy()

                report = []
                for idx, row in conflict_groups.head(max_report_groups).iterrows():
                    bad_cols = [c for c in check_cols if row[c] > 1]
                    report.append((idx, bad_cols))

                first_group = conflict_groups.index[0]
                cond = True
                for k, v in zip(group_cols, first_group):
                    cond = cond & (df[k] == v)
                example_rows = df.loc[cond, group_cols + ["N", "T"] + check_cols].head(10)

                msg_lines = [
                    "[collapse_taxid_by_resolved_taxid] Consistency check failed "
                    "(excluding N/T, present_*, taxid_status).",
                    f"Conflicting groups: {int(conflict_mask.sum()):,} (showing up to {max_report_groups}).",
                    "Examples (group -> conflicting columns):",
                ]
                for g, cols in report:
                    msg_lines.append(f"  {dict(zip(group_cols, g))} -> {cols}")

                msg_lines.append("\nFirst conflicting group sample rows (top 10):")
                msg_lines.append(example_rows.to_string(index=False))
                raise ValueError("\n".join(msg_lines))

    # -------------------------
    # Aggregations
    # -------------------------
    agg_dict = {}

    # sums
    if "N" in df.columns: agg_dict["N"] = "sum"
    if "T" in df.columns: agg_dict["T"] = "sum"

    # present OR
    def _any_true(x):
        # robust to bool/0/1/NaN
        s = pd.Series(x)
        return bool(s.fillna(False).astype(bool).any())

    if has_present_N: agg_dict["present_N"] = _any_true
    if has_present_T: agg_dict["present_T"] = _any_true

    # taxid_status priority reduction
    if has_taxid_status:
        pri = {s: i for i, s in enumerate(taxid_status_priority)}
        def _reduce_status(s):
            vals = [str(x).strip() for x in pd.Series(s).dropna().tolist()]
            if not vals:
                return pd.NA
            return min(vals, key=lambda x: pri.get(x, 10**9))
        agg_dict["taxid_status"] = _reduce_status

    # other columns: first
    for c in df.columns:
        if c in group_cols or c in agg_dict:
            continue
        agg_dict[c] = "first"

    out = (
        df.groupby(group_cols, as_index=False, sort=False)
          .agg(agg_dict)
    )

    # final tidy
    out["Name"] = pd.to_numeric(out["Name"], errors="coerce").astype("Int64")
    out = out.sort_values(["tool", "data_type", "pair_id", "Name"], kind="mergesort").reset_index(drop=True)
    return out