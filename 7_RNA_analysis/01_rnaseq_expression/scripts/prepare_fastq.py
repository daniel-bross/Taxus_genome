#!/usr/bin/env python3
# ---------------------------------------------------------------------------
# Purpose: Prepares the RNA-seq reads of one sequencing run for STAR:
#          1. lists all raw FASTQ files of the delivery (raw_file_list.txt),
#          2. creates uniformly named symlinks (<name>.fastq.gz) in FASTQ_DIR,
#          3. writes the per-sample input lists used by the mapping step
#             (fastq_R1.txt, fastq_R2.txt, readgroups.txt, output_names.txt).
# Author:  Malte Mader
# Input:   --raw-dir    delivery directory with one sub-directory per sample
#                       (01.RawData), files <sample>/<name>.fq.gz
#          --fastq-dir  directory for the symlinks
#          --meta-dir   output directory for the lists
#          --no-links   only write the lists (symlinks must exist)
# Output:  <fastq-dir>/<name>.fastq.gz (symlinks)
#          <meta-dir>/raw_file_list.txt  <raw dir name>/<sample>/<file> without
#                                        ".fq.gz", one line per file, sorted
#          <meta-dir>/fastq_R1.txt       per sample: comma-separated R1 file
#          <meta-dir>/fastq_R2.txt       names / R2 file names (names only, the
#                                        mapping step prefixes FASTQ_DIR)
#          <meta-dir>/readgroups.txt     per sample: STAR --outSAMattrRGline
#                                        entries separated by " , "
#          <meta-dir>/output_names.txt   per sample: sample name
#          All per-sample files list the samples in the same (sorted) order.
# Steps:   see Purpose
# Tools:   Python 3 (standard library only)
# Usage:   prepare_fastq.py --raw-dir DIR --fastq-dir DIR --meta-dir DIR
#          (called by 00_prepare_fastq.sh)
# ---------------------------------------------------------------------------

import argparse
import gzip
import os
import sys


def list_raw_files(raw_dir):
    """Raw FASTQ files as '<basename of raw_dir>/<sample>/<file>' without
    the '.fq.gz' extension, sorted and unique."""
    raw_dir = os.path.normpath(raw_dir)
    parent = os.path.dirname(raw_dir)
    files = set()
    for root, _dirs, names in os.walk(raw_dir):
        for name in names:
            if name.endswith(".fq.gz"):
                rel = os.path.relpath(os.path.join(root, name), parent)
                files.add(rel[:-len(".fq.gz")])
    return sorted(files)


def link_name(raw_entry):
    # <raw>/<sample>/BK_11_2_EKRN260032595-1A_23HHVJLT4_L3_1
    # -> BK_11_2_EKRN260032595-1A_23HHVJLT4_L3_1 (first 7 underscore fields)
    target = raw_entry.split("/")[2].split("_")
    return "_".join(target[:7])


def create_links(raw_entries, raw_dir, fastq_dir):
    parent = os.path.dirname(os.path.normpath(raw_dir))
    os.makedirs(fastq_dir, exist_ok=True)
    for entry in raw_entries:
        src = os.path.join(parent, entry + ".fq.gz")
        dst = os.path.join(fastq_dir, link_name(entry) + ".fastq.gz")
        if os.path.islink(dst):
            if os.readlink(dst) != src:
                sys.exit(f"ERROR: {dst} exists and points to {os.readlink(dst)}, expected {src}")
            continue
        os.symlink(src, dst)


# Sample name is everything in front of the library id, e.g.
# BK_11_2_EKRN260032595-1A_23HHVJLT4_L3_1.fastq.gz -> BK_11_2
def get_sample(filename):
    return filename.split("_EKRN")[0]


def get_run_id(fastq_file):
    """Run id = second field of the first FASTQ header
    (@instrument:run:flowcell:lane:...)."""
    with gzip.open(fastq_file, 'rt') as f:
        header = f.readline().strip()
    return header.split(":")[1]


# BK_11_2_EKRN260032595-1A_23HHVJLT4_L3_1.fastq.gz
# -> sample BK_11_2, library EKRN260032595-1A, flowcell 23HHVJLT4, lane 3
def make_rg_string(fastq_dir, filename):
    fields = filename.replace(".fastq.gz", "").split("_")
    sample = "_".join(fields[:-4])
    library = fields[-4]
    flowcell = fields[-3]
    lane = fields[-2].lstrip("L")
    run_id = get_run_id(os.path.join(fastq_dir, filename))
    rg_id = f"{sample}.{run_id}.{flowcell}.{lane}"
    pu = f"{flowcell}.{lane}"
    return f"ID:{rg_id} SM:{sample} LB:{sample}.{library} PL:ILLUMINA PU:{pu}"


def write_lists(fastq_dir, meta_dir):
    fastq_files = [f for f in sorted(os.listdir(fastq_dir)) if f.endswith(".fastq.gz")]
    if not fastq_files:
        sys.exit(f"ERROR: no fastq files found in {fastq_dir}")

    # FASTQ files per sample, R1 and R2 separately (sorted file names, so
    # the lanes/flowcells of R1 and R2 are in the same order).
    samples = {}
    for filename in fastq_files:
        sample = get_sample(filename)
        if sample not in samples:
            samples[sample] = {"R1": [], "R2": []}
        if filename.endswith("_1.fastq.gz"):
            samples[sample]["R1"].append(filename)
        elif filename.endswith("_2.fastq.gz"):
            samples[sample]["R2"].append(filename)

    for sample in sorted(samples):
        n_r1 = len(samples[sample]["R1"])
        n_r2 = len(samples[sample]["R2"])
        if n_r1 != n_r2 or n_r1 == 0:
            sys.exit(f"ERROR: unpaired fastq files for sample {sample}: {n_r1} R1, {n_r2} R2")

    # One STAR read group per R1 file (= per flowcell lane), in the same
    # order as the files in fastq_R1.txt.
    readgroups = {}
    for filename in fastq_files:
        if not filename.endswith("_1.fastq.gz"):
            continue
        readgroups.setdefault(get_sample(filename), []).append(make_rg_string(fastq_dir, filename))

    os.makedirs(meta_dir, exist_ok=True)
    with open(os.path.join(meta_dir, "fastq_R1.txt"), 'w') as r1_f, \
         open(os.path.join(meta_dir, "fastq_R2.txt"), 'w') as r2_f:
        for sample in sorted(samples):
            r1_f.write(",".join(samples[sample]["R1"]) + "\n")
            r2_f.write(",".join(samples[sample]["R2"]) + "\n")

    with open(os.path.join(meta_dir, "readgroups.txt"), 'w') as rg_f:
        for sample in sorted(readgroups):
            rg_f.write(" , ".join(readgroups[sample]) + "\n")

    with open(os.path.join(meta_dir, "output_names.txt"), 'w') as names_f:
        for sample in sorted(samples):
            names_f.write(sample + "\n")

    print(f"Wrote {len(samples)} samples to {meta_dir}")


def main():
    parser = argparse.ArgumentParser(description="Create FASTQ symlinks and STAR input lists for one RNA-seq run.")
    parser.add_argument("--raw-dir", required=True, help="delivery directory (01.RawData)")
    parser.add_argument("--fastq-dir", required=True, help="directory for the uniformly named symlinks")
    parser.add_argument("--meta-dir", required=True, help="output directory for the lists")
    parser.add_argument("--no-links", action="store_true", help="do not create symlinks, only write the lists")
    args = parser.parse_args()

    raw_entries = list_raw_files(args.raw_dir)
    if not raw_entries:
        sys.exit(f"ERROR: no .fq.gz files found below {args.raw_dir}")

    os.makedirs(args.meta_dir, exist_ok=True)
    with open(os.path.join(args.meta_dir, "raw_file_list.txt"), 'w') as out_f:
        for entry in raw_entries:
            out_f.write(entry + "\n")

    if not args.no_links:
        create_links(raw_entries, args.raw_dir, args.fastq_dir)

    write_lists(args.fastq_dir, args.meta_dir)


if __name__ == "__main__":
    main()
