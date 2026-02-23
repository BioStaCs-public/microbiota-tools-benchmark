import os
import sys
import pandas as pd
import gc
import importlib

# Ensure modules in adapters and utils folders can be imported
sys.path.append(os.path.join(os.path.dirname(__file__), 'adapters'))
sys.path.append(os.path.join(os.path.dirname(__file__), 'utils'))

import ncbi_mapper

# ================= Configuration =================

# All paths are relative to the project root directory
BASE_DIR = "."
DB_DIR = os.path.join(BASE_DIR, "db")
DATA_DIR = os.path.join(BASE_DIR, "data")

# Unified root directory mapping
PATH_MAP = {
    "WGS_ROOT": os.path.join(DATA_DIR, "WGS"),
    "WTS_ROOT": os.path.join(DATA_DIR, "WTS"),
    "16S_ROOT": os.path.join(DATA_DIR, "16S"),
}

# Tool list and corresponding subdirectories
TOOL_LIST = [
    "QIIME2", "PathSeq", "Kraken2", "Bracken", "KrakenUniq", 
    "KrakenUniq-Bracken", "Centrifuge", "MetaPhlAn4", "MetaPhyler", 
    "mOTUs3", "Sourmash", "FOCUS", "DUDes", "Taxy", "Kaiju", "HUMAnN3"
]

# Exclude samples
REMOVE_SAMPLES = {}

# ================= Processing Logic =================

def get_adapter_func(tool_name):
    """Dynamically get the corresponding adapter module and function based on the tool name"""
    module_name = tool_name.lower().replace('-', '_').replace('metaphlan4', 'metaphlan') + "_adapter"
    try:
        adapter = importlib.import_module(module_name)
        
        # Function name mapping logic
        func_key = tool_name.lower().replace('-', '_').replace('metaphlan4', 'metaphlan')
        func_name = f"run_{func_key}_adapter"
        
        # Special corrections
        special_cases = {
            "QIIME2": "run_qiime2_adapter",
            "KrakenUniq-Bracken": "run_krakenuniq_bracken_adapter"
        }
        func_name = special_cases.get(tool_name, func_name)
        
        return adapter, getattr(adapter, func_name, None)
    except ImportError:
        return None, None

def main():
    # 1. Load database
    if not os.path.exists(DB_DIR):
        print(f"Error: Database directory {DB_DIR} not found.")
        return
    ncbi_mapper.load_dmp(dmp_path=DB_DIR)

    all_dfs = []

    # 2. Iterate through tools and run
    for tool in TOOL_LIST:
        adapter, func = get_adapter_func(tool)
        if not func:
            print(f"[Skip] Adapter for {tool} not found.")
            continue

        # Dynamically construct paths
        dirs = {
            dtype: os.path.join(PATH_MAP[f"{dtype}_ROOT"], tool)
            for dtype in ["WGS", "WTS", "16S"]
            if os.path.exists(os.path.join(PATH_MAP[f"{dtype}_ROOT"], tool))
        }

        print(f"[*] Processing: {tool}")
        try:
            df = func(dirs, ncbi_manager=ncbi_mapper, remove_samples=REMOVE_SAMPLES)
            if not df.empty:
                all_dfs.append(df)
        except Exception as e:
            print(f"    !! Error processing {tool}: {e}")

        gc.collect()

    # 3. Merge and save
    if all_dfs:
        final_df = pd.concat(all_dfs, ignore_index=True).sort_values(
            by=["tool", "data_type", "pair_id", "Name"], kind="mergesort"
        ).reset_index(drop=True)

        os.makedirs("results", exist_ok=True)
        final_df.to_csv("results/benchmark_analysis.csv", index=False)
        final_df.to_pickle("results/benchmark_analysis.pkl")
        print(f"\n[Done] Result saved to 'results/'. Shape: {final_df.shape}")

if __name__ == "__main__":
    main()