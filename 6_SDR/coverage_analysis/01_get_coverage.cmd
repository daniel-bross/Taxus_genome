#!/bin/bash -eu
#SBATCH --nodes=1				# min (and max, when only one value is listed) numbers of clusters that the job will consider (can also specifiy by name instead)
#SBATCH --ntasks=1				# max numbers of concurrent tasks
#SBATCH --cpus-per-task=10			# CPUs requested per task
#SBATCH --mem=100000MB				# RAM allocation (per array job)
#SBATCH --partition=main			# node group (small-jobs or main)
#SBATCH --array 1-4%4   		 	# job array setup, with IDs 1 to 10 and 1 job running at a time
#SBATCH --job-name=01_get_coverage		# job name to be used for logs, etc.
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

mkdir -p results/coverage_${HAP}/

module load mosdepth/0.3.11

SMPLS=$(awk 'NR > 1 && $1 !~ "(L131040|L131049|L131067)" {print $1}' data/sample_list.tsv)

parallel -j ${SLURM_CPUS_PER_TASK} "
mosdepth -b 100 -n -x -Q 20 -t 1 results/coverage_${HAP}/{} data/${HAP}_mappings/{}_MKDUP.bam
" ::: ${SMPLS}

for i in results/coverage_${HAP}/*.regions.bed.gz; do
SMPL=$(basename -s .regions.bed.gz $i)
zcat ${i} | awk -v sam=${SMPL} -v OFS="\t" '{a[i++]=$4}END{
	n = asort(a)
	midpos = int((n / 2))
	if (n % 2) {
		print sam, a[midpos];
	} else {
		print sam, (a[midpos] + a[(midpos + 1)]) / 2.0;
	}
}' >> results/${HAP}_sample_medians.tsv
done

printf '[%(%Y-%m-%d %H:%M:%S)T] ' && echo "INFO: all scripts finished for ${0##*/}"
