#!/bin/bash -eu
#SBATCH --nodes=1				# min (and max, when only one value is listed) numbers of clusters that the job will consider (can also specifiy by name instead)
#SBATCH --ntasks=1				# max numbers of concurrent tasks
#SBATCH --cpus-per-task=5			# CPUs requested per task
#SBATCH --mem=5000MB				# RAM allocation (per array job)
#SBATCH --partition=main			# node group (small-jobs or main)
#SBATCH --array 1-10%10			 	# job array setup, with IDs 1 to 10 and 1 job running at a time
#SBATCH --job-name=02_bituga_filter		# job name to be used for logs, etc.
#SBATCH --mail-type=BEGIN,FAIL,END		# when to send emails
#SBATCH --mail-user=daniel.bross@thuenen.de	# where to send emails
#SBATCH --output slurm_logs/%A_%x/%x_%a.out	# output log location (A = job id, x = job name, a = array id)
#SBATCH --error slurm_logs/%A_%x/%x_%a.err	# error log location

# note for array jobs: one set

printf '[%(%Y-%m-%d %H:%M:%S)T] ' && echo "INFO: running ${0##*/} with the following slurm setup:"
echo "Name:		$SLURM_JOB_NAME"
echo "ID:		$SLURM_JOB_ID"
echo "Active directory: $SLURM_SUBMIT_DIR"
echo "Partition:	$SLURM_JOB_PARTITION"
echo "Tasks:		$SLURM_NTASKS"
echo "CPUs:		$SLURM_CPUS_PER_TASK"
echo "Memory:		$SLURM_MEM_PER_NODE"

# the sets are 5v5, so the filters of 0.8 and 0.2 correspond to "all but one"

./BiTUGA/BiTUGA.sh \
--input-dir ${PWD}/data/Set_$SLURM_ARRAY_TASK_ID \
--trait-info ${PWD}/data/ginkgo_trait_info.tsv \
--out-dir ${PWD}/results/Set_$SLURM_ARRAY_TASK_ID \
--k 31 \
--threads $SLURM_CPUS_PER_TASK \
--mem-gb $(( $SLURM_MEM_PER_NODE / 1024 )) \
--no-homopolymer-filter \
--prev-min 0 \
--prev-max 1 \
--group-min 0.8 \
--group-max 0.2 \
--start-pass 2 \
--end-pass 2

printf '[%(%Y-%m-%d %H:%M:%S)T] ' && echo "INFO: all scripts finished for ${0##*/}"
