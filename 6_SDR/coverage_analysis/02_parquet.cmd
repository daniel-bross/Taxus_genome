#!/bin/bash -eu
#SBATCH --nodes=1				# min (and max, when only one value is listed) numbers of clusters that the job will consider (can also specifiy by name instead)
#SBATCH --ntasks=1				# max numbers of concurrent tasks
#SBATCH --cpus-per-task=5			# CPUs requested per task
#SBATCH --mem=10000MB				# RAM allocation (per array job)
#SBATCH --partition=main			# node group (small-jobs or main)
#SBATCH --array 1,2,4%3			 	# job array setup, with IDs 1 to 10 and 1 job running at a time
#SBATCH --job-name=02_parquet		# job name to be used for logs, etc.
#SBATCH --mail-type=BEGIN,FAIL,END		# when to send emails
#SBATCH --mail-user=	# where to send emails
#SBATCH --output slurm_logs/%A_%x/%x_%a.out	# output log location (A = job id, x = job name, a = array id)
#SBATCH --error slurm_logs/%A_%x/%x_%a.err	# error log locationSBATCH --error slurm_logs/%A_%x/%x_%a.err       # error log location

# note for array jobs: one per assembly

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

mkdir -p results/parquet/

module load python/3.14.2

python - "${HAP}" << 'EOL'

from pathlib import Path
import polars as pl
import sys

INPUT_DIR = Path(f"results/coverage_{sys.argv[1]}")
OUTPUT = Path(f"results/parquet/{sys.argv[1]}.parquet")

bed_files = sorted(INPUT_DIR.glob("*.regions.bed.gz"))
lazy_frames = []

for i, bed_file in enumerate(bed_files):
    sample = bed_file.name.removesuffix(".regions.bed.gz")

    if i == 0:
        lf = (
            pl.scan_csv(
                bed_file,
                separator="\t",
                has_header=False,
                new_columns=["chrom", "start", "end", sample],
                schema_overrides={
                    "chrom": pl.String,
                    "start": pl.Int64,
                    "end": pl.Int64,
                    sample: pl.Float64,
                },
            )
            .select(["chrom", "start", "end", sample])
        )
    else:
        lf = (
            pl.scan_csv(
                bed_file,
                separator="\t",
                has_header=False,
                new_columns=["chrom", "start", "end", sample],
                schema_overrides={
                    "chrom": pl.String,
                    "start": pl.Int64,
                    "end": pl.Int64,
                    sample: pl.Float64,
                },
            )
            .select([sample])
        )

    lazy_frames.append(lf)

result = pl.concat(lazy_frames, how="horizontal_extend")

result.sink_parquet(
    OUTPUT,
    compression="zstd",
    row_group_size=1_000_000,
    engine="streaming",
)

EOL


printf '[%(%Y-%m-%d %H:%M:%S)T] ' && echo "INFO: all scripts finished for ${0##*/}"
