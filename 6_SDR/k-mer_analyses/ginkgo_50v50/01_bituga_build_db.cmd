#!/bin/bash -eu
#SBATCH --nodes=1				# min (and max, when only one value is listed) numbers of clusters that the job will consider (can also specifiy by name instead)
#SBATCH --ntasks=1				# max numbers of concurrent tasks
#SBATCH --cpus-per-task=96			# CPUs requested per task
#SBATCH --mem=500000MB				# RAM allocation (per array job)
#SBATCH --partition=big-jobs			# node group (small-jobs or main)
#SBATCH --job-name=01_bituga_build_db		# job name to be used for logs, etc.
#SBATCH --mail-type=BEGIN,FAIL,END		# when to send emails
#SBATCH --mail-user=daniel.bross@thuenen.de	# where to send emails
#SBATCH --output slurm_logs/%A_%x/%x.out	# output log location (A = job id, x = job name, a = array id)
#SBATCH --error slurm_logs/%A_%x/%x.err		# error log location

printf '[%(%Y-%m-%d %H:%M:%S)T] ' && echo "INFO: running ${0##*/} with the following slurm setup:"
echo "Name:		$SLURM_JOB_NAME"
echo "ID:		$SLURM_JOB_ID"
echo "Active directory: $SLURM_SUBMIT_DIR"
echo "Partition:	$SLURM_JOB_PARTITION"
echo "Tasks:		$SLURM_NTASKS"
echo "CPUs:		$SLURM_CPUS_PER_TASK"
echo "Memory:		$SLURM_MEM_PER_NODE"

mkdir -p results/

./BiTUGA/BiTUGA.sh \
--input-dir ${PWD}/data/fastq/ \
--trait-info ${PWD}/data/ginkgo_trait_info.tsv \
--out-dir ${PWD}/results/ \
--k 31 \
--threads $SLURM_CPUS_PER_TASK \
--mem-gb $(( $SLURM_MEM_PER_NODE / 1024 )) \
--end-pass 1

printf '[%(%Y-%m-%d %H:%M:%S)T] ' && echo "INFO: all scripts finished for ${0##*/}"
