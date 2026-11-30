#!/usr/bin/env python3
# -*- coding: utf-8 -*-
#
# Usage:
#   python3 get_consistency.py <input_dir>
#
# This script performs consistency analysis on k-mer presence across two subfolders ('w' and 'y')
# within the specified input directory. It checks required modules, parses arguments, builds a
# presence/absence matrix  and writes results to CSV files.

import importlib
import sys
import time
import argparse
import os
import glob
import random
import numpy as np
import pandas as pd
import statsmodels.stats.multitest as smm
import multiprocessing as mp

# Check that required modules are available
required = [
    "os", "glob", "random", "time", "numpy", "pandas",
    "statsmodels.stats.multitest", "multiprocessing", "argparse"
]
print(">>> Module status:", flush=True)
for m in required:
    try:
        importlib.import_module(m)
        print(f"    {m}: OK", flush=True)
    except ImportError as e:
        print(f"    {m}: MISSING → {e}", flush=True)
print("")

# Parse command-line arguments
parser = argparse.ArgumentParser(
    description="Run k-mer consistency analysis on 'w' and 'y' subfolders"
)
parser.add_argument(
    "input_dir",
    help="Path to the parent directory containing subfolders 'w' and 'y'"
)
args = parser.parse_args()

# Resolve and validate input directory
INPUT_DIR = os.path.abspath(args.input_dir)
if not os.path.isdir(INPUT_DIR):
    print(f"ERROR: Input directory '{INPUT_DIR}' does not exist or is not a directory.",
          file=sys.stderr)
    sys.exit(1)

# Base name for output files and log
BASE_NAME = os.path.basename(os.path.normpath(INPUT_DIR))
LOG_PATH = f"{BASE_NAME}_analysis.log"

# Open log file
try:
    log_file = open(LOG_PATH, "w")
except IOError as e:
    print(f"ERROR: Could not open log file '{LOG_PATH}': {e}", file=sys.stderr)
    sys.exit(1)

def log(msg):
    """Write timestamped message to log file and stdout."""
    timestamp = time.strftime("%Y-%m-%d %H:%M:%S", time.localtime())
    line = f"{timestamp} {msg}"
    log_file.write(line + "\n")
    log_file.flush()
    print(msg, flush=True)

# Prepare paths for subfolders 'y' and 'w'
DIRS = {
    "Y": os.path.join(INPUT_DIR, "y"),
    "W": os.path.join(INPUT_DIR, "w")
}
for side, folder in DIRS.items():
    if not os.path.isdir(folder):
        log(f"ERROR: Expected subfolder '{folder}' for side '{side}' not found.")
        log_file.close()
        sys.exit(1)

# Configuration parameters
N_PERM   = 1000    # total number of permutations
MIN_OCC  = 2       # pre-filter: at least this many sets
ALPHA    = 0.05    # FDR threshold
SEED     = 42      # random seed
N_PROCS  = 6       # number of parallel processes

random.seed(SEED)
np.random.seed(SEED)

def read_kmers(path):
    """Read k-mers from a text file, one k-mer per line (first column)."""
    with open(path) as fh:
        return [line.split()[0] for line in fh]

def build_numpy_matrix(kmer_sets, sets):
    """Build boolean matrix of shape (total_kmers × number_of_sets)."""
    all_kmers = sorted(set().union(*kmer_sets.values()))
    idx_map   = {k: i for i, k in enumerate(all_kmers)}
    M = np.zeros((len(all_kmers), len(sets)), dtype=bool)
    for j, s in enumerate(sets):
        for k in kmer_sets[s]:
            M[idx_map[k], j] = True
    return all_kmers, M

def perm_block(args):
    """Worker for multiprocessing: perform a block of permutations."""
    obs_freq, col_sums, n_block, seed = args
    random.seed(seed)
    greater = np.zeros_like(obs_freq, dtype=int)
    for _ in range(n_block):
        perm_freq = np.zeros_like(obs_freq, dtype=int)
        for c in col_sums:
            chosen = random.sample(range(len(obs_freq)), c)
            perm_freq[chosen] += 1
        greater += (perm_freq >= obs_freq)
    return greater

def analyze_side(side, folder):
    """Analyze one side ('W' or 'Y'): read data, permute, and write results."""
    start_time = time.time()
    log(f"\n=== BEGIN {side}-analysis (folder='{folder}') ===")

    # 1) Read k-mer lists
    t0 = time.time()
    files = sorted(glob.glob(os.path.join(folder, "*.txt")))
    sets = [os.path.splitext(os.path.basename(f))[0] for f in files]
    log(f"1) Found files ({len(files)}): {sets}")
    kmer_sets = {s: read_kmers(f) for s, f in zip(sets, files)}
    total_kmers = len(set().union(*kmer_sets.values()))
    log(f"   → {total_kmers} unique k-mers loaded ({time.time()-t0:.1f}s)")

    # 2) Build presence/absence matrix
    t1 = time.time()
    all_kmers, M_bool = build_numpy_matrix(kmer_sets, sets)
    obs_freq = M_bool.sum(axis=1).astype(int)
    col_sums = M_bool.sum(axis=0).astype(int)
    log(f"2) Matrix shape {M_bool.shape} built ({time.time()-t1:.1f}s)")

    # 6) Write output CSVs
    t5 = time.time()
    df = pd.DataFrame({
        "kmer":     all_kmers,
        "obs_freq": obs_freq,
    }).sort_values(["obs_freq"], ascending=[False])

    full_name = f"{BASE_NAME}_{side}_kmer_consistency_full.csv"
    df.to_csv(full_name, index=False)
    log(f"6) Files written: {full_name} ({time.time()-t5:.1f}s)")

    log(f"=== END {side}-analysis in {time.time()-start_time:.1f}s ===\n")

if __name__ == "__main__":
    overall_start = time.time()
    log(">>> SCRIPT START <<<")
    for side, folder in DIRS.items():
        analyze_side(side, folder)
    log(f">>> ALL ANALYSES COMPLETED in {time.time()-overall_start:.1f}s <<<")
    log_file.close()
