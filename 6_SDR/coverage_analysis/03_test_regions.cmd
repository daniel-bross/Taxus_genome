#!/bin/bash -eu
#SBATCH --nodes=1				# min (and max, when only one value is listed) numbers of clusters that the job will consider (can also specifiy by name instead)
#SBATCH --ntasks=1				# max numbers of concurrent tasks
#SBATCH --cpus-per-task=5			# CPUs requested per task
#SBATCH --mem=5000MB				# RAM allocation (per array job)
#SBATCH --partition=main			# node group (small-jobs or main)
#SBATCH --array 1,2,4%3   		 	# job array setup, with IDs 1 to 10 and 1 job running at a time
#SBATCH --job-name=03_test_regions		# job name to be used for logs, etc.
#SBATCH --mail-type=BEGIN,FAIL,END		# when to send emails
#SBATCH --mail-user=	# where to send emails
#SBATCH --output slurm_logs/%A_%x/%x_%a.out	# output log location (A = job id, x = job name, a = array id)
#SBATCH --error slurm_logs/%A_%x/%x_%a.err	# error log locationSBATCH --error slurm_logs/%A_%x/%x_%a.err       # error log location

# note for array jobs: one

printf '[%(%Y-%m-%d %H:%M:%S)T] ' && echo "INFO: running ${0##*/} with the following slurm setup:"
echo "Name:		$SLURM_JOB_NAME"
echo "ID:		$SLURM_JOB_ID"
echo "Active directory: $SLURM_SUBMIT_DIR"
echo "Partition:	$SLURM_JOB_PARTITION"
echo "Tasks:		$SLURM_NTASKS"
echo "CPUs:		$SLURM_CPUS_PER_TASK"
echo "Memory:		$SLURM_MEM_PER_NODE"

HAPS=('vpTaxBacc_B23-6_hap1' 'vpTaxBacc_B23-6_hap2' 'vpTaxBacc_B34-6_hap1' 'vpTaxBacc_B34-6_hap2')
HAP=${HAPS[$(($SLURM_ARRAY_TASK_ID - 1))]}

mkdir -p results/regions/

module load python/3.14.2

python - "${HAP}" << 'EOL'

from pathlib import Path
import sys
import numpy as np
import polars as pl
import pyarrow.parquet as pq
from scipy.stats import mannwhitneyu

PARQUET = Path(f"results/parquet/{sys.argv[1]}.parquet")
RESULTS = Path(f"results/regions/{sys.argv[1]}_tests.bed")

sample_info = pl.read_csv("data/sample_list.tsv", separator="\t")
median_info = pl.read_csv(f"results/{sys.argv[1]}_sample_medians.tsv", separator="\t", has_header=False)

val = pl.read_parquet(PARQUET, n_rows=1).item(0, 0)[0:4]
if val == "B236":
    hemi_group, nocov_group = "female", "male"
elif val == "B346":
    hemi_group, nocov_group = "male", "female"

GROUP_A = (
    sample_info
    .filter(pl.col("sex") == hemi_group)
    .get_column("DCGC_Lib_ID")
    .to_list()
)

GROUP_B = (
    sample_info
    .filter(pl.col("sex") == nocov_group)
    .get_column("DCGC_Lib_ID")
    .to_list()
)

parquet_columns = set(pl.scan_parquet(PARQUET).collect_schema().names())
GROUP_A = [sample for sample in GROUP_A if sample in parquet_columns]
GROUP_B = [sample for sample in GROUP_B if sample in parquet_columns]

samples = median_info[:, 0].to_list()
medians = median_info[:, 1].to_list()
median_map = dict(zip(samples, medians))

median_value = pl.Series(medians).median()

pf = pq.ParquetFile(PARQUET)

with open(RESULTS, "w") as f:
    f.write("chrom\tstart\tend\tref_median\tnonref_median\tU\tp_value\tdelta\n")

    for batch in pf.iter_batches(
        batch_size=10_000):

        df = pl.from_arrow(batch) 
        
        # Normalize over samples
        df = df.with_columns(
        pl.col(s) * (median_map[s] / median_value)
        for s in df.columns[3:]
        )

        # Calculate medians
        df = df.with_columns(
            pl.concat_list(GROUP_A).list.median().alias("ref_median"),
            pl.concat_list(GROUP_B).list.median().alias("nonref_median"),
        )

        # Apply filters
        df = df.filter(
            (pl.col("ref_median") >= 4) &
            (pl.col("ref_median") <= 20) &
            (pl.col("nonref_median") <= 5)
        )

        # MWU for each surviving row
        for row in df.iter_rows(named=True):
            full = [row[c] for c in GROUP_A]
            half = [row[c] for c in GROUP_B]

            u, p = mannwhitneyu(full, half, alternative="greater")
            delta = u / (len(GROUP_A) * len(GROUP_B))

            f.write(
                f"{row['chrom']}\t"
                f"{row['start']}\t"
                f"{row['end']}\t"
                f"{row['ref_median']:.4g}\t"
                f"{row['nonref_median']:.4g}\t"
                f"{u:.4g}\t"
                f"{p:.6g}\t"
                f"{delta:.2g}\n"
            )

EOL

awk -v OFS="\t" 'NR==1 || $7 <= 0.05 {print $0}' results/regions/${HAP}_tests.bed > results/regions/${HAP}_significant_windows.bed

printf '[%(%Y-%m-%d %H:%M:%S)T] ' && echo "INFO: all scripts finished for ${0##*/}"
