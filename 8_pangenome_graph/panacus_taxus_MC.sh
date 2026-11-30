#!/bin/bash
#SBATCH -o outfile_panacus_taxus_MC-%J
#SBATCH -e errfile_panacus_taxus_MC-%J
#SBATCH -n 30
#SBATCH --mem=1GB
#SBATCH --mail-type=BEGIN,END,FAIL

module load mamba

source activate /mamba/24.3.0-0/.conda/envs/panacus

# Taxus baccata MC pangenome (clipped graph, ref B236ref), 4 haplotypes:
# B236ref#0, B236#2, B346#1, B346#2  -> group by haplotype (-H), not sample (-S),
# because B236 hap1 is named "B236ref" and -S would split B236 into two samples
DIR=/MC
GFA=$DIR/taxus_MC.gfa
OUT=/3.results/panacus/taxus_MC
mkdir -p $OUT

panacus histgrowth -t30 -l 1,1 -q 0,1 -H -a -c bp $GFA > $OUT/taxus_MC_histgrowth_bp_private_shared.tsv
panacus-visualize -e $OUT/taxus_MC_histgrowth_bp_private_shared.tsv > $OUT/taxus_MC_histgrowth_bp_private_shared.pdf

panacus histgrowth -t30 -l 1,1 -q 0,1 -H -a -c node $GFA > $OUT/taxus_MC_histgrowth_node_private_shared.tsv
panacus-visualize -e $OUT/taxus_MC_histgrowth_node_private_shared.tsv > $OUT/taxus_MC_histgrowth_node_private_shared.pdf

conda deactivate
