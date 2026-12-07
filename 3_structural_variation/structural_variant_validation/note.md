create mcooler file for chromosome 3
```bash 
name="B236-h1-3"
cores=16 

## create a chromosome 8 cram file, in order to just use the chrom 8 fasta we need to filter out all other fasta seqeuecnes from the bam header 
set +H
cmd="samtools view -h -@ ${cores} pretext_rerun.bam ${name} |   awk '/^@SQ/ && !/SN:${name}\t/ {next} {print}' | samtools view -C -@ ${cores} -T asm.fa.split/asm.part_${name}.fa --write-index -o ${name}.hic.cram -"
set -H
sbatch -c ${cores} -n 1 --mem=100G --time=24:00:00 -J create-cram-${name} --wrap="echo \"${cmd}\" && ${cmd}";

## create size file for chromosome 8, which is needed for pairtools parse 
ln -s asm.fa.split/asm.part_${name}.fa ${name}.fa 
samtools faidx ${name}.fa
cut -f1,2 ${name}.fa.fai > ${name}.chrom.sizes

## create pairs file !! --> we need to run samtools collate because the read pairs need to be sorted next to each other. Otherwise all pairs are tagged as XX and therefore useless
name="B236-h1-3"
cores=16 
cmd="samtools view -h -T ${name}.fa -@ ${cores} ${name}.hic.cram | samtools collate -O -@  ${cores} - | pixi run --manifest-path /projects/martin/prog/pixi/pairtools pairtools parse --chroms-path ${name}.chrom.sizes --min-mapq 0 --drop-seq --drop-sam -o parsed_${name}.pairs"
sbatch -c ${cores} -n 1 --mem=100G --time=24:00:00 -J cram2pairs-${name} --wrap="echo \"${cmd}\" && ${cmd}";

## sort pairs file 
name="B236-h1-3"
cores=16
cmd="pixi run --manifest-path /projects/martin/prog/pixi/pairtools pairtools sort --nproc 8 -o sorted_${name}.pairs parsed_${name}.pairs"
sbatch -c 18 -n 1 --mem=100G --time=24:00:00 -J sortHiCPairs-${name} --wrap="echo \"${cmd}\" && ${cmd}";

## create cooler file 
name="B236-h1-3"
cores=16
cmd="pixi run --manifest-path /projects/martin/prog/pixi/pretext cooler cload pairs -c1 2 -p1 3 -c2 4 -p2 5 ${name}.chrom.sizes:10000 sorted_${name}.pairs ${name}.cool"
sbatch -c 16 -n 1 --mem=100G --time=24:00:00 -J cool-${name} --wrap="echo \"${cmd}\" && ${cmd}";

## create zoom steps 
name="B236-h1-3"
cores=16
cmd="pixi run --manifest-path /projects/martin/prog/pixi/pretext cooler zoomify -p ${cores} --resolutions 10000,20000,30000,40000,50000,100000,200000,250000,500000,750000,1000000,1250000,1500000,1750000,2000000 -o ${name}.mcool ${name}.cool"
sbatch -c ${cores} -n 1 --mem=100G --time=24:00:00 -J mcool-${name} --wrap="echo \"${cmd}\" && ${cmd}";

```