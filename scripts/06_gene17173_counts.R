# 06_gene17173_counts.R
# Supp. Fig. 7: normalised counts of gene 17173, control (Cue -) vs dark cue (Cue +); lines join fragments of a colony.
# Run from the repository root: Rscript scripts/06_gene17173_counts.R

library(ggplot2)

## Paths -----------------------------------------------------------------------

norm_file   <- "results/deseq2_R/Normalized_counts/Gfas_2024_DESeq2_normalized_counts.tsv"   # 03_deseq2.R
sf_file     <- "results/deseq2_R/Normalized_counts/Gfas_2024_DESeq2_size_factors.tsv"       # 03_deseq2.R
counts_file <- "results/star_salmon/salmon.merged.transcript_counts.tsv"
out_dir     <- "results/deseq2_R/figures"

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

gene <- "gfas1.m1.17173.m1"

## Normalised counts -----------------------------------------------------------

norm <- read.delim(norm_file, row.names = 1, check.names = FALSE)
sf   <- read.delim(sf_file)
sf   <- setNames(sf[[2]], sf[[1]])

# Day3_C4 is not in the DESeq2 run: normalise it against the same 40-sample reference
# (median ratio to the geometric means, same scaling as DESeq2)
cnt <- read.delim(counts_file, row.names = 1, check.names = FALSE)
cnt <- round(as.matrix(cnt[, -1]))

ref <- exp(rowMeans(log(cnt[, names(sf)])))
raw_sf <- function(x) {
    ok <- is.finite(log(ref)) & ref > 0 & x > 0
    exp(median(log(x[ok] / ref[ok])))
}
scaling <- exp(mean(log(sapply(names(sf), function(k) raw_sf(cnt[, k]))))) / exp(mean(log(sf)))
stopifnot(abs(raw_sf(cnt[, names(sf)[1]]) / scaling - sf[1]) < 1e-6)   # reproduces the DESeq2 size factors

sf_c4 <- raw_sf(cnt[, "Day3_C4"]) / scaling
norm$Day3_C4 <- cnt[, "Day3_C4"] / sf_c4

## Plot ------------------------------------------------------------------------

samples <- grep("^Day[135]_[CT]", colnames(norm), value = TRUE)

d <- data.frame(sample = samples, value = log2(unlist(norm[gene, samples]) + 1))
d$Day    <- paste("Day", sub("Day(.)_.*", "\\1", d$sample))
d$Cue    <- factor(ifelse(grepl("_C", d$sample), "Cue (-)", "Cue (+)"), levels = c("Cue (-)", "Cue (+)"))
d$colony <- as.integer(sub(".*_[CT]", "", d$sample))
d$Sex    <- factor(ifelse(d$colony <= 3, "Male", "Female"), levels = c("Female", "Male"))
d$pair   <- factor((d$colony - 1) %% 3 + 1)   # same colour for colonies 1/4, 2/5, 3/6

write.table(d, file.path(out_dir, "SuppFig7_17173_values.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

p <- ggplot(d, aes(Cue, value, group = colony, colour = pair)) +
    geom_line(alpha = 0.7, linewidth = 0.6) +
    geom_point(size = 2.6) +
    facet_grid(Sex ~ Day) +
    scale_y_continuous(breaks = 2:7) +
    labs(x = NULL, y = expression(log[2] * "(normalized count +1)")) +
    theme_classic(base_size = 15) +
    theme(legend.position = "none",
          strip.background = element_blank(),
          strip.text = element_text(size = 14),
          strip.text.y = element_text(angle = -90),
          axis.text = element_text(colour = "black", size = 14),
          panel.spacing.x = unit(0.2, "lines"),
          panel.spacing.y = unit(0, "lines"))

ggsave(file.path(out_dir, "SuppFig7_17173.png"), p, width = 6.2, height = 4.6, dpi = 300)
ggsave(file.path(out_dir, "SuppFig7_17173.pdf"), p, width = 6.2, height = 4.6)
