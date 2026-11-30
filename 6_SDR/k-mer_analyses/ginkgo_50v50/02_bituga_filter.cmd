#!/bin/bash -eu
#SBATCH --nodes=1				# min (and max, when only one value is listed) numbers of clusters that the job will consider (can also specifiy by name instead)
#SBATCH --ntasks=1				# max numbers of concurrent tasks
#SBATCH --cpus-per-task=5			# CPUs requested per task
#SBATCH --mem=5000MB				# RAM allocation (per array job)
#SBATCH --partition=main			# node group (small-jobs or main)
#SBATCH --array 10-10%1                   # job array setup, with IDs 1 to 10 and 1 job running at a time
#SBATCH --job-name=02_bituga_filter		# job name to be used for logs, etc.
#SBATCH --mail-type=BEGIN,FAIL,END		# when to send emails
#SBATCH --mail-user=daniel.bross@thuenen.de	# where to send emails
#SBATCH --output slurm_logs/%A_%x/%x_%a.out	# output log location (A = job id, x = job name, a = array id)
#SBATCH --error slurm_logs/%A_%x/%x_%a.err		# error log location

# note for array jobs: one per filter

printf '[%(%Y-%m-%d %H:%M:%S)T] ' && echo "INFO: running ${0##*/} with the following slurm setup:"
echo "Name:		$SLURM_JOB_NAME"
echo "ID:		$SLURM_JOB_ID"
echo "Active directory: $SLURM_SUBMIT_DIR"
echo "Partition:	$SLURM_JOB_PARTITION"
echo "Tasks:		$SLURM_NTASKS"
echo "CPUs:		$SLURM_CPUS_PER_TASK"
echo "Memory:		$SLURM_MEM_PER_NODE"

FILTERS=('55_45' '60_40' '65_35' '70_30' '75_25' '80_20' '85_15' '90_10' '95_05' '100_0')
FILTER=${FILTERS[$(($SLURM_ARRAY_TASK_ID - 1))]}

mkdir -p results/filter_${FILTER}/results
cp -r ${PWD}/results/logging results/filter_${FILTER}/
cp -r ${PWD}/results/metadata* results/filter_${FILTER}/
ln -s ${PWD}/results/results/pooled_kmc_files results/filter_${FILTER}/results/
cp -r ${PWD}/results/results/statistics/ results/filter_${FILTER}/results/

./BiTUGA/BiTUGA.sh \
--input-dir ${PWD}/data/fastq_trimmed_reads \
--trait-info ${PWD}/data/trait_info.tsv \
--out-dir ${PWD}/results/filter_${FILTER} \
--k 31 \
--threads $SLURM_CPUS_PER_TASK \
--mem-gb $(( $SLURM_MEM_PER_NODE / 1024 )) \
--prev-min 0 \
--prev-max 1 \
--group-min $(echo $FILTER | cut -d_ -f1 | printf "%.2f\n" "$(bc -l <<< "$(cat)/100")") \
--group-max $(echo $FILTER | cut -d_ -f2 | printf "%.2f\n" "$(bc -l <<< "$(cat)/100")") \
--start-pass 2 \
--no-homopolymer-filter \
--end-pass 2

printf '[%(%Y-%m-%d %H:%M:%S)T] ' && echo "INFO: all scripts finished for ${0##*/}"
