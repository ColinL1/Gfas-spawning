# 09_pca_per_day.R
# Supp. Fig. 17a: PCA of the samples of each day, on log10(count + 1) of the transcript counts.
# Run from the repository root: Rscript scripts/09_pca_per_day.R

library(phyloseq)
library(microbiome)
library(ggplot2)
library(ggrepel)
library(patchwork)

## Paths -----------------------------------------------------------------------

counts_file   <- "results/star_salmon/salmon.merged.transcript_counts.tsv"
metadata_file <- "sample_metadata.tsv"
out_dir       <- "results/deseq2_R/figures"

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

## Data ------------------------------------------------------------------------

cnt <- read.table(counts_file, header = TRUE, sep = "\t", row.names = 1)
cnt <- cnt[, -1]
cnt <- round(cnt[, order(colnames(cnt))], digits = 0)

# samples used in DESeq2 (Day0_1 and Day3_C4 are excluded, see sample_metadata.tsv)
meta <- read.delim(metadata_file, colClasses = "character")
meta <- meta[meta$used_in_DESeq2 == "yes", ]
stopifnot(all(meta$sample %in% colnames(cnt)))
cnt  <- cnt[, colnames(cnt) %in% meta$sample]
meta <- meta[match(colnames(cnt), meta$sample), ]

# Day, Treatment (0 = Day 0, C = control, T = dark cue) and Replicate (colony)
metadata <- data.frame(Sample    = meta$sample,
                       Day       = factor(paste0("Day", meta$day)),
                       Treatment = factor(c(baseline = "0", moonlight_control = "C", dark_cue = "T")[meta$treatment]),
                       Replicate = factor(meta$colony),
                       row.names = meta$sample)

phy <- phyloseq(otu_table(cnt, taxa_are_rows = TRUE), sample_data(metadata))
phy.t <- microbiome::transform(phy, transform = "log10", target = "OTU", shift = 0, scale = 1)

## PCA per day (RDA without constraints) ---------------------------------------

plot_day <- function(day, title) {
    x <- prune_samples(as.character(sample_data(phy.t)$Day) == day, phy.t)
    o <- ordinate(x, method = "RDA", distance = "euclidean")
    pct <- round(100 * o$CA$eig[1:2] / sum(o$CA$eig), 1)

    plot_ordination(x, o, color = "Treatment", shape = "Replicate") +
        geom_point(size = 3, alpha = 1) +
        theme_bw(base_family = "serif") +
        theme(plot.title = element_text(hjust = 0.5)) +
        geom_text_repel(aes(label = Sample), family = "serif", seed = 42) +
        labs(x = sprintf("PC1 [%.1f%%]", pct[1]), y = sprintf("PC2 [%.1f%%]", pct[2])) +
        theme(legend.position = "none") +
        labs(title = title)
}

plot1 <- plot_day("Day0", "Day 0")
plot2 <- plot_day("Day1", "Day 1")
plot3 <- plot_day("Day3", "Day 3")
plot5 <- plot_day("Day5", "Day 5")

fig <- (plot1 + plot2 + plot3 + plot5 + plot_layout(ncol = 2)) +
    theme(legend.position = "right")

ggsave(file.path(out_dir, "SuppFig17a_PCA_per_day.png"), fig, width = 14, height = 7.2, dpi = 300)
ggsave(file.path(out_dir, "SuppFig17a_PCA_per_day.pdf"), fig, width = 14, height = 7.2)
