#!/bin/bash -eu
#SBATCH --nodes=1				# min (and max, when only one value is listed) numbers of clusters that the job will consider (can also specifiy by name instead)
#SBATCH --ntasks=1				# max numbers of concurrent tasks
#SBATCH --cpus-per-task=5			# CPUs requested per task
#SBATCH --mem=50000MB				# RAM allocation (per array job)
#SBATCH --partition=main			# node group (small-jobs or main)
#SBATCH --array 1-400%40			# job array setup, with IDs 1 to 10 and 1 job running at a time
#SBATCH --job-name=iget_d4_depth		# job name to be used for logs, etc.
#SBATCH --mail-type=BEGIN,FAIL,END		# when to send emails
#SBATCH --mail-user=	# where to send emails
#SBATCH --output slurm_logs/%A_%x/%x_%a.out	# output log location (A = job id, x = job name, a = array id)
#SBATCH --error slurm_logs/%A_%x/%x_%a.err	# error log location

# note for array jobs: one for each mapping file (100 samples x 4 haploypes = 400)

printf '[%(%Y-%m-%d %H:%M:%S)T] ' && echo "INFO: running ${0##*/} with the following slurm setup:"
echo "Name:		$SLURM_JOB_NAME"
echo "ID:		$SLURM_JOB_ID"
echo "Active directory: $SLURM_SUBMIT_DIR"
echo "Partition:	$SLURM_JOB_PARTITION"
echo "Tasks:		$SLURM_NTASKS"
echo "CPUs:		$SLURM_CPUS_PER_TASK"
echo "Memory:		$SLURM_MEM_PER_NODE"

mkdir -p results/depths/

FILE=$( ls data/*_mappings/*.bam | grep -v -e L131040 -e L131049 -e L131067 | head -n $SLURM_ARRAY_TASK_ID | tail -n 1 )
OUT=$( echo $FILE | cut -d / -f 2 | cut -d _ -f 1 )_$( basename -s .bam $FILE ).d4

ml mamba
mamba activate d4tools_0.3.11

mkdir -p results/depths/
d4tools create -t $SLURM_CPUS_PER_TASK $FILE results/depths/$OUT
bgzip --index results/depths/$OUT

mamba deactivate
printf '[%(%Y-%m-%d %H:%M:%S)T] ' && echo "INFO: all scripts finished for ${0##*/}"
