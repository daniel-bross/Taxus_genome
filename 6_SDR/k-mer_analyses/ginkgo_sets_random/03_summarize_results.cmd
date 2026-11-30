#!/bin/bash -eu
#SBATCH --nodes=1				# min (and max, when only one value is listed) numbers of clusters that the job will consider (can also specifiy by name instead)
#SBATCH --ntasks=1				# max numbers of concurrent tasks
#SBATCH --cpus-per-task=5			# CPUs requested per task
#SBATCH --mem=500000MB				# RAM allocation (per array job)
#SBATCH --partition=main			# node group (small-jobs or main)
##SBATCH --array 1-10%10			 	# job array setup, with IDs 1 to 10 and 1 job running at a time
#SBATCH --job-name=03_summarize_results		# job name to be used for logs, etc.
#SBATCH --mail-type=BEGIN,FAIL,END		# when to send emails
#SBATCH --mail-user=daniel.bross@thuenen.de	# where to send emails
#SBATCH --output slurm_logs/%A_%x/%x_%a.out	# output log location (A = job id, x = job name, a = array id)
#SBATCH --error slurm_logs/%A_%x/%x_%a.err	# error log location

# note for array jobs: -

printf '[%(%Y-%m-%d %H:%M:%S)T] ' && echo "INFO: running ${0##*/} with the following slurm setup:"
echo "Name:		$SLURM_JOB_NAME"
echo "ID:		$SLURM_JOB_ID"
echo "Active directory: $SLURM_SUBMIT_DIR"
echo "Partition:	$SLURM_JOB_PARTITION"
echo "Tasks:		$SLURM_NTASKS"
echo "CPUs:		$SLURM_CPUS_PER_TASK"
echo "Memory:		$SLURM_MEM_PER_NODE"

mkdir -p results/summary/

# set sizes
grep -H '^post_bias_' results/Set_*/results/statistics/kmer_candidates.txt | \
sed -e 's/:/\t/' -e 's/^results\///' -e 's/\/results\/statistics\/kmer_candidates.txt//' -e 's/post_bias_//' > results/summary/set_sizes.tsv

grep -H '^post_all' results/Set_*/results/statistics/kmer_candidates.txt | \
sed -e 's/:/\t/' -e 's/^results\///' -e 's/\/results\/statistics\/kmer_candidates.txt//' -e 's/post_all//' -e 's/_0f*e*male//' > results/summary/perfect_contrast_set_sizes.tsv

# consistency
# we need to make the bituga pass II output (FASTA) compatible with get_consistency.py (fork of quali_stats.py)
mkdir -p results/summary/consistency/y
mkdir -p results/summary/consistency/w
mkdir -p results/summary/perfect_contrast_consistency/y
mkdir -p results/summary/perfect_contrast_consistency/w

for i in $(ls results/Set_*/results/candidate_kmers.fasta); do
    set=$(echo $i | cut -d "/" -f 2)
    grep -A1 -E '^>[[:digit:]]+f[01]m[45]' $i | grep '[ACTG]' >> results/summary/consistency/y/${set}_y_candidates.txt
    grep -A1 -E '^>[[:digit:]]+f[45]m[01]' $i | grep '[ACTG]' >> results/summary/consistency/w/${set}_w_candidates.txt
    grep -A1 -E '^>[[:digit:]]+f0m5' $i | grep '[ACTG]' >> results/summary/perfect_contrast_consistency/y/${set}_y_candidates.txt
    grep -A1 -E '^>[[:digit:]]+f5m0' $i | grep '[ACTG]' >> results/summary/perfect_contrast_consistency/w/${set}_w_candidates.txt
done

# use get_consistency.py with python 3.10.19
ml python/3.10.19
python get_consistency.py results/summary/consistency/
python get_consistency.py results/summary/perfect_contrast_consistency/
mv consistency* results/summary/
mv perfect_contrast_consistency* results/summary/

cat > results/summary/consistency_counts.tsv << EOL
$(printf "set\tconsistency\tn\n")
$(awk -F, 'NR>1{print $2}' results/summary/consistency_W_kmer_consistency_full.csv | uniq -c | awk -v OFS="\t" '{print "W", $2, $1}')
$(awk -F, 'NR>1{print $2}' results/summary/consistency_Y_kmer_consistency_full.csv | uniq -c | awk -v OFS="\t" '{print "Y", $2, $1}')
$(awk -F, 'NR>1{print $2}' results/summary/perfect_contrast_consistency_W_kmer_consistency_full.csv | uniq -c | awk -v OFS="\t" '{print "Wp", $2, $1}')
$(awk -F, 'NR>1{print $2}' results/summary/perfect_contrast_consistency_Y_kmer_consistency_full.csv | uniq -c | awk -v OFS="\t" '{print "Yp", $2, $1}')
EOL

printf '[%(%Y-%m-%d %H:%M:%S)T] ' && echo "INFO: all scripts finished for ${0##*/}"
