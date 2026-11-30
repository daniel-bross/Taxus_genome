## qualitataive k-mer analysis of WGS data from Ginkgo biloba to detect sex-specific k-mers in sets of 10 individuals

1. preparations:
    - put the [BiTUGA repo](https://github.com/JMittelbach/BiTUGA/) in the working directory
    - collect fastq files in a subdiretory called `data/fastq/`
    - collect metadata in a [trait info file for BiTUGA](https://github.com/JMittelbach/BiTUGA/blob/main/trait_info_example.tsv) in `data/ginkgo_trait_info.tsv`

2. generate ten sets of 5 females and 5 males, link all their short read files into separate numbered dirs in data/
```
list_path="data/ginkgo_trait_info.tsv"
reads_dir="data/fastq/"
mapfile -t fIDS < <(cat $list_path | awk '$2 == "female" {print $1}' | shuf)
mapfile -t mIDS < <(cat $list_path | awk '$2 == "male" {print $1}' | shuf)
for i in {1..10}; do
    mkdir -p data/Set_$i
    start=$(( (i-1)*5 ))
    flist=("${fIDS[@]:start:5}")
    mlist=("${mIDS[@]:start:5}")
    for j in "${flist[@]}" "${mlist[@]}"; do
        cp -P ${reads_dir}${j}*.fastq.gz data/Set_$i/
    done
done

# list set contents for documentation
ls data/Set_* | cut -d- -f 1 | uniq > data/sets.txt
```

3. Run BiTUGA pass I 
Run `01_bituga_build_db.cmd`

4. Run BiTUGA pass II
Run `02_bituga_filter.cmd`

5. Summarize results
Run `03_summarize_results.cmd`