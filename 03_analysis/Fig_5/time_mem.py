#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Microbiota Taxonomic Profilers Benchmark Visualization Script
Description: A universal script for processing and visualizing benchmark data from taxonomic profiling tools.
"""

import pandas as pd
import seaborn as sns
import matplotlib.pyplot as plt
import matplotlib.ticker as ticker
import numpy as np
import os
import argparse
from datetime import datetime

# ==============================================================================
# 1. Global Configuration & Tool Mapping
# ==============================================================================
TOOL_ORDER = [
    "QIIME 2", "DUDes", "PathSeq", "MetaPhlAn 4", "MetaPhyler",
    "mOTUs3", "Tipp3", "SAMSA2", "HUMAnN 3", "Centrifuge",
    "Kaiju", "Kraken 2", "KrakenUniq", "Bracken", "FOCUS",
    "Sourmash v4", "Taxy"
]

DATA_TYPE_ORDER = ["16S", "WGS", "WTS"]

# Mapping Logic: Map filename keywords to formal display names
NAME_MAPPING = {
    "metaphyler": "MetaPhyler", "kaiju": "Kaiju", "dudes": "DUDes",
    "motus": "mOTUs3", "motus3": "mOTUs3", "taxy": "Taxy", "metaphlan": "MetaPhlAn 4",
    "pathseq": "PathSeq", "krakenuniq": "KrakenUniq", "centrifuge": "Centrifuge",
    "focus": "FOCUS", "humann3": "HUMAnN 3", "kraken2": "Kraken 2",
    "sourmash": "Sourmash v4", "samsa2": "SAMSA2", "tipp3": "Tipp3",
    "qiime2": "QIIME 2", "bracken": "Bracken"
}

VALID_STATUSES = [
    'success', 'no_alignments', 'no_match', 'no_hits', 'nomatch', 'success_no_hits',
    'partial_success(failed:g,s)', 'partial_success(failed:s)', 
    'failed_all_bracken', 'failed_bracken'
]

# ==============================================================================
# 2. Helper Functions
# ==============================================================================

def setup_plotting_style():
    plt.rcParams['pdf.fonttype'] = 42
    plt.rcParams['ps.fonttype'] = 42
    plt.rcParams['font.family'] = 'sans-serif'
    plt.rcParams['font.sans-serif'] = ['Arial', 'DejaVu Sans', 'Helvetica']
    sns.set(style="ticks", font_scale=1.1, rc={
        "xtick.color": "black", "ytick.color": "black",
        "xtick.direction": "out", "ytick.direction": "out"
    })

def polish_log_axis(ax, axis='x'):
    major_locator = ticker.LogLocator(base=10.0, numticks=20)
    minor_locator = ticker.LogLocator(base=10.0, subs=np.arange(2, 10), numticks=100)
    if axis in ['x', 'both']:
        ax.set_xscale('log')
        ax.xaxis.set_major_locator(major_locator)
        ax.xaxis.set_minor_locator(minor_locator)
    if axis in ['y', 'both']:
        ax.set_yscale('log')
        ax.yaxis.set_major_locator(major_locator)
        ax.yaxis.set_minor_locator(minor_locator)
    ax.grid(True, which='major', linestyle='-', linewidth=0.8, color='#d9d9d9', alpha=0.5)
    for spine in ['top', 'right']: ax.spines[spine].set_visible(False)

# ==============================================================================
# 3. Data Processing Core Logic
# ==============================================================================

def extract_tool_name(path):
    """Extract tool name from path or filename, automatically ignoring numeric prefixes."""
    filename = os.path.basename(path).lower()
    # Remove .tsv suffix
    clean_name = filename.replace('.tsv', '').replace('_benchmark_summary', '').replace('_resource_summary', '')
    
    # Try matching keys in the mapping table
    for key in NAME_MAPPING:
        if key in clean_name:
            return NAME_MAPPING[key]
    
    # If no match, try removing leading digits and capitalizing the first letter
    parts = clean_name.split('_')
    for p in parts:
        if not p.isdigit() and p:
            return p.capitalize()
    return clean_name

def process_qiime2(file_path, data_type):
    if not os.path.exists(file_path): return None
    try:
        df = pd.read_csv(file_path, sep='\t')
        df.columns = [c.lower().strip() for c in df.columns]
        if 'status' in df.columns:
            df = df[df['status'].str.lower().str.strip().isin(VALID_STATUSES)].copy()
        
        # Exclude non-computational core steps 
        exclude_keywords = ['export', 'convert', 'visualize', 'summarize', 'tabulate', 'collapse', 'relative']
        if not df.empty and 'step' in df.columns:
            pattern = '|'.join(exclude_keywords)
            df = df[~df['step'].astype(str).str.lower().str.contains(pattern)].copy()
            
        if not df.empty:
            return {
                'Tool': 'QIIME 2', 
                'data_type': data_type, 
                'runtime_s': df['runtime_s'].sum(), 
                'peak_mem_gb': df['peak_mem_mb'].max() / 1024
            }
    except Exception as e:
        print(f"❌ Error processing QIIME 2 ({data_type}): {e}")
    return None

def load_tool_data(paths, force_type=None, exclude_types=None):
    data_list = []
    for path in paths:
        if not os.path.exists(path): continue
        try:
            df = pd.read_csv(path, sep='\t', comment='#')
            df.columns = [c.lower().strip() for c in df.columns]
            
            df['Tool'] = extract_tool_name(path)
            if force_type: 
                df['data_type'] = force_type
            elif 'data_type' in df.columns:
                df['data_type'] = df['data_type'].astype(str).str.upper().replace('16SRNA', '16S')
            
            if exclude_types: 
                df = df[~df['data_type'].isin(exclude_types)]
            if 'status' in df.columns:
                df = df[df['status'].str.lower().str.strip().isin(VALID_STATUSES)].copy()
            if 'peak_mem_mb' in df.columns: 
                df['peak_mem_gb'] = df['peak_mem_mb'] / 1024
                
            data_list.append(df[['Tool', 'data_type', 'runtime_s', 'peak_mem_gb']])
        except Exception as e:
            print(f"❌ Error reading {path}: {e}")
    return pd.concat(data_list, ignore_index=True) if data_list else pd.DataFrame()

# ==============================================================================
# 4. Main Program
# ==============================================================================

def main():
    parser = argparse.ArgumentParser(description="Clean Benchmark Plotter for GitHub")
    parser.add_argument("--root_16s_wgs", required=True, help="16S/WGS Data Root Directory")
    parser.add_argument("--root_wts", required=True, help="WTS Data Root Directory")
    parser.add_argument("--outdir", default="./plots", help="Output Directory")
    args = parser.parse_args()

    if not os.path.exists(args.outdir):
        os.makedirs(args.outdir)

    setup_plotting_style()
    all_frames = []

    # --- 1. Define Tool List (Numeric prefixes removed) ---
    # Assuming directory structure is root/ToolName/tool_benchmark_summary.tsv
    tools_standard = [
        "MetaPhyler", "Kaiju", "DUDes", "Taxy", "MetaPhlAn_4", 
        "KrakenUniq", "Centrifuge", "FOCUS", "HUMAnN_3", 
        "Kraken_2", "SAMSA2", "Tipp3", "PathSeq", "mOTUs3", "Sourmash_v4"
    ]

    # --- 2. Load 16S & WGS ---
    old_files = []
    for tool in tools_standard:
        # Compatible with original multi-level structure, but not dependent on numeric prefixes
        p = os.path.join(args.root_16s_wgs, "time_mem_rerun", tool, f"{tool.lower().split('_')[0]}_benchmark_summary.tsv")
        if not os.path.exists(p): # Try secondary directory structure
            p = os.path.join(args.root_16s_wgs, tool, f"{tool.lower().split('_')[0]}_benchmark_summary.tsv")
        old_files.append(p)
    
    all_frames.append(load_tool_data(old_files, exclude_types=['WTS']))

    # --- 3. Load WTS ---
    wts_files = [os.path.join(args.root_wts, t, f"{t.lower().split('_')[0]}_benchmark_summary.tsv") for t in tools_standard]
    all_frames.append(load_tool_data(wts_files, force_type='WTS'))

    # --- 4. Special Processing for QIIME 2 ---
    q2_configs = [
        (os.path.join(args.root_16s_wgs, "QIIME_2/16s_NCBI/qiime2_benchmark_summary.tsv"), "16S"),
        (os.path.join(args.root_16s_wgs, "time_mem_rerun/QIIME_2/WGS/qiime2_WGS_resource_summary.tsv"), "WGS"),
        (os.path.join(args.root_wts, "QIIME_2/WTS/qiime2_WTS_resource_summary.tsv"), "WTS")
    ]
    for path, dtype in q2_configs:
        res = process_qiime2(path, dtype)
        if res: all_frames.append(pd.DataFrame([res]))

    # --- 5. Plotting ---
    final_df = pd.concat(all_frames, ignore_index=True)
    final_df = final_df[final_df['Tool'].isin(TOOL_ORDER)]
    final_df['Tool'] = pd.Categorical(final_df['Tool'], categories=TOOL_ORDER, ordered=True)
    final_df['data_type'] = pd.Categorical(final_df['data_type'], categories=DATA_TYPE_ORDER, ordered=True)

    print(">>> Saving Statistics...")
    final_df.to_csv(os.path.join(args.outdir, "benchmark_data_cleaned.csv"), index=False)

    print(">>> Plotting Figures...")
    for metric, ylabel, filename in [
        ('runtime_s', 'Runtime (s, Log)', 'Fig_Runtime.pdf'),
        ('peak_mem_gb', 'Peak Memory (GB, Log)', 'Fig_Memory.pdf')
    ]:
        g = sns.catplot(data=final_df, x=metric, y='Tool', col='data_type', kind='box', 
                         col_order=DATA_TYPE_ORDER, height=6, aspect=0.8, showfliers=False)
        g.map(sns.stripplot, metric, 'Tool', order=TOOL_ORDER, size=3, color=".3", alpha=0.5, jitter=True)
        for ax in g.axes.flat: 
            polish_log_axis(ax, 'x')
            ax.set_xlabel(ylabel)
        g.savefig(os.path.join(args.outdir, filename), bbox_inches='tight')

    print(f"✅ Done. Results in {args.outdir}")

if __name__ == "__main__":
    main()