# Prepare Ginkgo WGS reads for BiTUGA runs

scripts are similar to the Taxus approaches
for raw data, we use Illumina short reads published in:

Resequencing 545 ginkgo genomes across the world reveals the evolutionary history of the living fossil
Y.-P. Zhao, G. Fan, P.-P. Yin, S. Sun, N. Li, X. Hong, et al.
Nat. Commun. 2019 Vol. 10 Issue 4201 Pages 1–10
DOI: 10.1038/s41467-019-12133-5

and use supplementary data from the parallel study 

Recent origin of an XX/XY sex-determination system in the ancient plant lineage Ginkgo biloba
H. Zhang, R. Zhang, X. Yang, K.-J. Gu, W. Chen, Y. Chang, et al.
bioRxiv 2019 Pages 517946

to connect the sex phenotype to the samples.

## Sample selection
for each accession, metadata from NCBI run selector or from the Zhang paper supplementals was used to choose samples as follows:
1. filter out samples that were sequenced on an Illumina platform or with an AvgSpotLen other than 50 to eliminate bias (most were sequenced on BGISEQ-500)
2. filter out all samples with coverage less than 5 or greater than 9 (assuming 10Gb genome size)
3. filter out samples with mapping rate less than 90
4. remove random samples from the largest origin group (> 88% of samples are from China) until 50 females and 50 males remain

The final selection is shown in `idlist.tsv`

## Steps

### 0. Store metadata of selected runs in data/idlist.tsv (only the accession is used)

### 1. Download and extract from SRA
Run `01_download_ginkgo_acc.cmd`

### 2. Extract and compress fastq files
This is done in one combined step due to disk space concerns (https://github.com/ncbi/sra-tools/wiki/08.-prefetch-and-fasterq-dump)
The accessions are 4.4 TB, so the extracted fastq files should be around 31 TB. The extraction process also needs temporary space of around 7.5 TB.
Note that the metadata indicactes paired-end reads. We do not find this to be the case (determined with `vdb-dump`). Since our analysis is k-mer based, we do not rely on the pair information, we use these files reagrdless. In our case, some of the files extracted to _1 and _2 fastq files, while some extracted to just one fastq file.
Run `02_extract_ginkgo_reads.cmd`

### 3. QC check
to add BGI adapters for fastqc and trimmomatic, create a text and a fasta file with BGI adapters (taken from the [fastp github](https://github.com/OpenGene/fastp))
```
cat << EOF > data/bgi_adapters.tsv
MGI_BGI_adapter_forward AAGTCGGAGGCCAAGCGGTCTTAGGAAGACAA
MGI_BGI_adapter_reverse AAGTCGGATCGTAGCCATGTCGTTCTGTGAGCCAAGGAGTTG
EOF

cat << EOF > data/bgi_adapters.fa
>MGI_BGI adapter_forward
AAGTCGGAGGCCAAGCGGTCTTAGGAAGACAA
>MGI_BGI adapter_reverse
AAGTCGGATCGTAGCCATGTCGTTCTGTGAGCCAAGGAGTTG
EOF
```
Run `03_fastqc.cmd`
Afterwards, use multiqc to summarize results and confirm sample quality
```
mkdir -p results/QC_raw/multiqc/
srun --partition=main --nodes=1 --ntasks=1 --mem=10GB --pty /bin/bash -l `
ml multiqc/1.35
multiqc -f -o results/QC_raw/multiqc/ results/QC_raw/
`
```