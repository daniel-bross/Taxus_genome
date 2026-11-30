#!/bin/bash -eu
#SBATCH --nodes=1				# min (and max, when only one value is listed) numbers of clusters that the job will consider (can also specifiy by name instead)
#SBATCH --ntasks=1				# max numbers of concurrent tasks
#SBATCH --cpus-per-task=24			# CPUs requested per task
#SBATCH --mem=250000MB				# RAM allocation (per array job)
#SBATCH --partition=main			# node group (small-jobs or main)
#SBATCH --array 1-1%1			# job array setup, with IDs 1 to 10 and 1 job running at a time
#SBATCH --job-name=03_calc_stats		# job name to be used for logs, etc.
#SBATCH --mail-type=BEGIN,FAIL,END		# when to send emails
#SBATCH --mail-user=	# where to send emails
#SBATCH --output slurm_logs/%A_%x/%x_%a.out	# output log location (A = job id, x = job name, a = array id)
#SBATCH --error slurm_logs/%A_%x/%x_%a.err	# error log location

# note for array jobs: one per haplotype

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

ml mamba
mamba activate clam

clam stat -o results/stats/${HAP} --force-samples -w 1000000 --chunk-size 5000000 -t $SLURM_CPUS_PER_TASK -c results/callables/${HAP}.zarr data/${HAP}_100s_popstruct.vcf.gz

ASMSIZE=$(awk '{sum += $2}END{print sum}' data/vpTaxBacc_B23-6_hap1.gs)
awk -v asmsize=$ASMSIZE '
    NR>1 {
        size = $3 - $2 + 1
        wavg[$4][$5] += $6 * size
    }
    END {
        print("pop1", "pop2", "fst")
        for (i in wavg){
            for (j in wavg[i]) {
                printf "%s\t%s\t%.6f\n", i, j, (wavg[i][j] / asmsize)
            }
        }
    } ' results/stats/vpTaxBacc_B23-6_hap1/fst.tsv > results/weighted_fst.tsv

ASMSIZE=$(awk '{sum += $2}END{print sum}' data/vpTaxBacc_B23-6_hap1.gs)
awk -v asmsize=$ASMSIZE '
    NR>1 {
        size = $3 - $2 + 1
        wavg[$4] += $5 * size
    }
    END {
        print("population","pi")
        for (i in wavg){
                printf "%s\t%.6f\n", i, (wavg[i] / asmsize)
        }
    } ' results/stats/vpTaxBacc_B23-6_hap1/pi.tsv > results/weighted_pi.tsv

mamba deactivate
printf '[%(%Y-%m-%d %H:%M:%S)T] ' && echo "INFO: all scripts finished for ${0##*/}"
