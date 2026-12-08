#!/bin/bash -eu
#SBATCH --nodes=1                               # min (and max, when only one value is listed) numbers of clusters that the job will consider (can also specifiy by name instead)
#SBATCH --ntasks=1                              # max numbers of concurrent tasks
#SBATCH --cpus-per-task=25                      # CPUs requested per task
#SBATCH --mem=300000MB                          # RAM allocation (per array job)
#SBATCH --partition=main                        # node group (small-jobs or main)
#SBATCH --array 1-4%4	                        # job array setup, with IDs 1 to 10 and 1 job running at a time
#SBATCH --job-name=04_fit_lmm                   # job name to be used for logs, etc.
#SBATCH --mail-type=BEGIN,FAIL,END              # when to send emails
#SBATCH --mail-user=     # where to send emails
#SBATCH --output slurm_logs/%A_%x/%x_%a.out      # output log location (A = job id, x = job name, a = array id)
#SBATCH --error slurm_logs/%A_%x/%x_%a.err       # error log location

# note for array jobs: one per haplotype / dataset

printf '[%(%Y-%m-%d %H:%M:%S)T] ' && echo "INFO: running ${0##*/} with the following slurm setup:"
echo "Execution dir is: $SLURM_SUBMIT_DIR"
echo "Job id: " $SLURM_JOB_ID
echo "Job name: " $SLURM_JOB_NAME
echo "Job runs on: "  $SLURM_JOB_PARTITION
echo "Job # of tasks: " $SLURM_NTASKS
echo "Job mem allocation: " $SLURM_MEM_PER_NODE

HAPS=('vpTaxBacc_B23-6_hap1' 'vpTaxBacc_B23-6_hap2' 'vpTaxBacc_B34-6_hap1' 'vpTaxBacc_B34-6_hap2')
HAP=${HAPS[$(($SLURM_ARRAY_TASK_ID - 1))]}

module load GEMMA/0.98.5

mkdir -p results/covariates/
mkdir -p results/lmm_results/

awk '{printf "1"; for (i=3; i<9; i++) {printf " " $i}; print ""}' results/plink_files/${HAP}_popstruct_pca.eigenvec > results/covariates/${HAP}.covar

gemma -bfile results/plink_files/${HAP}_sdr \
	-k results/relationship_matrices/${HAP}_RelMat.cXX.txt \
	-lmm 2 \
	-c results/covariates/${HAP}.covar \
	-r2 1.0 \
	-maf 0 \
    -hwe 0 \
	-miss 1.0 \
	-outdir results/lmm_results/ \
	-o ${HAP}_gwas.lmm

printf '[%(%Y-%m-%d %H:%M:%S)T] ' && echo "INFO: all scripts finished for ${0##*/}"
