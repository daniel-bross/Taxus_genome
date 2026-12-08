#!/bin/bash -eu
#SBATCH --nodes=1                               # min (and max, when only one value is listed) numbers of clusters that the job will consider (can also specifiy by name instead)
#SBATCH --ntasks=1                              # max numbers of concurrent tasks
#SBATCH --cpus-per-task=1                       # CPUs requested per task
#SBATCH --mem=300000MB                          # RAM allocation (per array job)
#SBATCH --partition=main                        # node group (small-jobs or main)
#SBATCH --array 1-4%4	                        # job array setup, with IDs 1 to 10 and 1 job running at a time
#SBATCH --job-name=pca_viz                       # job name to be used for logs, etc.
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

mkdir -p results/plots

module load R/4.5.0

Rscript - "${HAP}" <<'EOL'

hap <- commandArgs(trailingOnly=TRUE)[1]

library(tidyverse)
library(viridis)
library(patchwork)

colors <- c("#E85845","#6A9AD9")

pca <- read_table(paste0("results/plink_files/", args, "_popstruct_pca.eigenvec"), col_names = FALSE) %>% select(2:10)
names(pca)[1] <- "sample"
names(pca)[2:ncol(pca)] <- paste0("PC", 1:(ncol(pca)-1))

eigenval <- scan(paste0("results/plink_files/", args, "_popstruct_pca.eigenval"))
pve <- data.frame(PC = 1:length(eigenval), pve = eigenval/sum(eigenval)*100)

metadata <- read_tsv(paste0("data/sample_metadata.tsv"))
pca_final <- left_join(pca, metadata, by=join_by("IID" == "sample"))

pc_pairs <- list(c(1, 2), c(3, 4), c(5, 6), c(7, 8))

pca_plots <- lapply(pc_pairs, function(pcs) {
  x_pc <- paste0("PC", pcs[1])
  y_pc <- paste0("PC", pcs[2])

  ggplot(pca_final, aes(x = .data[[x_pc]], y = .data[[y_pc]], shape = provenance, color = sex)) +
    geom_point(size = 2) +
    geom_text(aes(label = sample, color = sex), check_overlap=FALSE, size=1, alpha = 0.5) +
    xlab(paste0(x_pc, " (", signif(pve$pve[pcs[1]], 3), "%)")) +
    ylab(paste0(y_pc, " (", signif(pve$pve[pcs[2]], 3), "%)")) +
    theme(plot.margin = margin(t = 0, r = 0, b = 0, l = 0), legend.margin = margin(t = 0, r = 0, b = 0, l = 0), legend.key.size = unit(5, "mm")) +
    coord_equal() +
    theme_classic(base_size = 7) +
    scale_shape_manual(values = c(8,10,13,21,22,23,24,25)) +
    scale_colour_manual(values = colors)
})

pca_combined <- pca_plots[[1]] + pca_plots[[2]] + pca_plots[[3]] + pca_plots[[4]] + plot_layout(ncol = 2)

ggsave(paste0("results/plots/", args, "_pca_overview.pdf"), pca_combined, device = "pdf", width = 4, height = 4)
write_tsv(pca_final, paste0("results/plots/", args, "_pca_overview_sourcedata.tsv"))

EOL

printf '[%(%Y-%m-%d %H:%M:%S)T] ' && echo "INFO: all scripts finished for ${0##*/}"
