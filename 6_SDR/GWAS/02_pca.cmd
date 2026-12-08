#!/bin/bash -eu
#SBATCH --nodes=1                               # min (and max, when only one value is listed) numbers of clusters that the job will consider (can also specifiy by name instead)
#SBATCH --ntasks=1                              # max numbers of concurrent tasks
#SBATCH --cpus-per-task=1                       # CPUs requested per task
#SBATCH --mem=300000MB                          # RAM allocation (per array job)
#SBATCH --partition=main                        # node group (small-jobs or main)
#SBATCH --array 1-4%4	                        # job array setup, with IDs 1 to 10 and 1 job running at a time
#SBATCH --job-name=02_pca                       # job name to be used for logs, etc.
#SBATCH --mail-type=BEGIN,FAIL,END              # when to send emails
#SBATCH --mail-user=     # where to send emails
#SBATCH --output slurm_logs/%A_%x/%x_%a.out      # output log location (A = job id, x = job name, a = array id)
#SBATCH --error slurm_logs/%A_%x/%x_%a.err       # error log location

# note for array jobs: one per haplotype / dataset

printf '[%(%Y-%m-%d %H:%M:%S)T] ' && echo "INFO: running ${0##*/} with the following slurm setup:"
echo "Name:             $SLURM_JOB_NAME"
echo "ID:               $SLURM_JOB_ID"
echo "Active directory: $SLURM_SUBMIT_DIR"
echo "Partition:        $SLURM_JOB_PARTITION"
echo "Tasks:            $SLURM_NTASKS"
echo "CPUs:             $SLURM_CPUS_PER_TASK"
echo "Memory:           $SLURM_MEM_PER_NODE"

HAPS=('vpTaxBacc_B23-6_hap1' 'vpTaxBacc_B23-6_hap2' 'vpTaxBacc_B34-6_hap1' 'vpTaxBacc_B34-6_hap2')
HAP=${HAPS[$(($SLURM_ARRAY_TASK_ID - 1))]}

mkdir -p results/plink_files

module load plink/1.90b7
module load bcftools/1.21

INPUT=results/plink_files/${HAP}_popstruct

plink --bfile ${INPUT} --make-bed --threads ${SLURM_CPUS_PER_TASK} --memory ${SLURM_MEM_PER_NODE} --allow-extra-chr --allow-no-sex \
--hwe 0.00000001 --out results/plink_files/${HAP}_popstruct_filtered

plink --bfile results/plink_files/${HAP}_popstruct_filtered --threads ${SLURM_CPUS_PER_TASK} --memory ${SLURM_MEM_PER_NODE} --allow-extra-chr --allow-no-sex \
--indep-pairwise 100 20 0.2 --out results/plink_files/${HAP}_popstruct_filtered_pruning

plink --bfile results/plink_files/${HAP}_popstruct_filtered --make-bed --threads ${SLURM_CPUS_PER_TASK} --memory ${SLURM_MEM_PER_NODE} --allow-extra-chr --allow-no-sex \
--extract results/plink_files/${HAP}_popstruct_filtered_pruning.prune.in --out results/plink_files/${HAP}_popstruct_pruned

plink --bfile results/plink_files/${HAP}_popstruct_pruned --threads ${SLURM_CPUS_PER_TASK} --memory ${SLURM_MEM_PER_NODE} --allow-extra-chr --allow-no-sex \
--pca 999 --out results/plink_files/${HAP}_popstruct_pca

printf '[%(%Y-%m-%d %H:%M:%S)T] ' && echo "INFO: all scripts finished for ${0##*/}"
