#!/bin/bash
#SBATCH -o outfile_minigraph_cactus_v.3.1.2-%J
#SBATCH -e errfile_minigraph_cactus_v.3.1.2-%J
#SBATCH -n 1
#SBATCH	-c 20
#SBATCH -N 1
#SBATCH --mem=500GB
#SBATCH --mail-type=BEGIN,END,FAIL


#################################################
# file_list.txt is the list of fasta assemblies #
#################################################

module purge
module load cactus/3.1.2

OUT=/MC

cactus-pangenome ./js ./file_list.txt --outDir $OUT --outName taxus_MC --reference B236ref --vcf --giraffe --gfa --gbz --odgi --chrom-og --chrom-vg --viz --workDir "$OUT" --maxCores 20 --maxMemory 500G --mgCores 20 --mgSplit --consCores 20 --indexCores 20 --stats --logInfo
