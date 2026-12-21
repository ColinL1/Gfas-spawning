# 10_sex_pcoa.R
# Supp. Fig. 18: (a) PCoA of all samples coloured by sex; (b) distance to the sex centroid (betadisper).
# Also writes PERMANOVA for sex (adonis2).
# Run from the repository root: Rscript scripts/10_sex_pcoa.R

library(DESeq2)
library(vegan)
library(dplyr)
library(ggplot2)
library(patchwork)

## Paths -----------------------------------------------------------------------

counts_file   <- "results/star_salmon/salmon.merged.gene_counts_length_scaled.tsv"
metadata_file <- "sample_metadata.tsv"
out_dir       <- "results/deseq2_R/figures"

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

set.seed(2024)

col_sex <- c(M = "#2a78d6", F = "#eb6834")
theme_set(theme_classic(base_size = 9) +
          theme(strip.background = element_blank(),
                panel.grid.major.y = element_line(colour = "grey92", linewidth = 0.3)))

## Data ------------------------------------------------------------------------

cnt <- read.table(counts_file, header = TRUE, sep = "\t", row.names = 1)
cnt <- round(cnt[, -1])
cnt <- cnt[, order(colnames(cnt))]

# samples used in DESeq2 (Day0_1 and Day3_C4 are excluded, see sample_metadata.tsv)
meta <- read.delim(metadata_file, colClasses = "character")
meta <- meta[meta$used_in_DESeq2 == "yes", ]
stopifnot(all(meta$sample %in% colnames(cnt)))
CNT  <- as.matrix(cnt[, colnames(cnt) %in% meta$sample])
meta <- meta[match(colnames(CNT), meta$sample), ]

# treatment C = control, T = dark cue, B = Day 0 baseline
META <- data.frame(Sample    = meta$sample,
                   Day       = factor(paste0("Day", meta$day)),
                   Treatment = factor(c(moonlight_control = "C", dark_cue = "T", baseline = "B")[meta$treatment],
                                      levels = c("C", "T", "B")),
                   Colony    = factor(meta$colony),
                   Sex       = factor(c(male = "M", female = "F")[meta$sex], levels = c("F", "M")),
                   row.names = meta$sample)

# blind VST on genes with >= 10 counts in >= 3 samples
dds <- DESeqDataSetFromMatrix(CNT, META, ~ 1)
dds <- dds[rowSums(CNT >= 10) >= 3, ]
vs  <- assay(vst(dds, blind = TRUE))

## Statistics ------------------------------------------------------------------

d <- dist(t(vs))
a_sex <- adonis2(d ~ Sex, data = META, permutations = 9999)
bd <- betadisper(d, META$Sex, type = "centroid")
pt <- permutest(bd, permutations = 9999)

stats <- data.frame(n_samples = ncol(vs),
                    n_genes = nrow(vs),
                    PERMANOVA_R2_sex = round(a_sex$R2[1], 3),
                    PERMANOVA_F_sex = round(a_sex$F[1], 2),
                    PERMANOVA_p_sex = a_sex$`Pr(>F)`[1],
                    mean_dist_to_centroid_M = round(mean(bd$distances[META$Sex == "M"]), 3),
                    mean_dist_to_centroid_F = round(mean(bd$distances[META$Sex == "F"]), 3),
                    F_spread = round(pt$tab$F[1], 2),
                    p_spread_differs = pt$tab$`Pr(>F)`[1])
write.table(stats, file.path(out_dir, "SuppFig18_stats.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
print(stats)

## PCoA coordinates ------------------------------------------------------------

pc <- wcmdscale(d, k = 2, eig = TRUE)
eg <- pc$eig[pc$eig > 0]
pct <- round(100 * eg[1:2] / sum(eg), 1)

coords <- data.frame(Sample = rownames(META),
                     Sex = META$Sex,
                     Colony = META$Colony,
                     Treatment = recode(as.character(META$Treatment), C = "Control", T = "Dark", B = "Day0"),
                     PCo1 = pc$points[, 1],
                     PCo2 = pc$points[, 2],
                     dist_to_centroid = bd$distances)
write.table(coords, file.path(out_dir, "SuppFig18_coordinates.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

cents <- coords %>%
    group_by(Sex) %>%
    summarise(PCo1 = mean(PCo1), PCo2 = mean(PCo2), .groups = "drop")
segs <- coords %>%
    left_join(cents %>% rename(cx = PCo1, cy = PCo2), by = "Sex")

## Plot ------------------------------------------------------------------------

pA <- ggplot(coords, aes(PCo1, PCo2, colour = Sex)) +
    geom_segment(data = segs, aes(xend = cx, yend = cy), linewidth = 0.2, alpha = 0.4) +
    geom_point(aes(shape = Treatment), size = 1.8, stroke = 0.6) +
    geom_point(data = cents, shape = 23, size = 4, fill = "white", stroke = 1.2) +
    scale_colour_manual(values = col_sex, labels = c(M = "Male", F = "Female"), guide = guide_legend(order = 2)) +
    scale_shape_manual(values = c(Day0 = 15, Control = 16, Dark = 1), guide = guide_legend(order = 1)) +
    labs(x = paste0("PCo1 (", pct[1], "%)"), y = paste0("PCo2 (", pct[2], "%)"))

y_br <- max(coords$dist_to_centroid) * 1.06
tick <- max(coords$dist_to_centroid) * 0.03

pB <- ggplot(coords, aes(Sex, dist_to_centroid, colour = Sex)) +
    geom_boxplot(outlier.shape = NA, width = 0.5, linewidth = 0.3) +
    geom_point(position = position_jitter(width = 0.12, seed = 1), size = 1.2) +
    annotate("path", x = c(1, 1, 2, 2), y = c(y_br - tick, y_br, y_br, y_br - tick), linewidth = 0.3) +
    annotate("text", x = 1.5, y = y_br, vjust = -0.5, size = 2.6,
             label = paste0("F = ", stats$F_spread, ", p = ", signif(stats$p_spread_differs, 2))) +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.12))) +
    scale_colour_manual(values = col_sex, guide = "none") +
    scale_x_discrete(labels = c(M = "Male", F = "Female")) +
    labs(x = NULL, y = "Distance to sex centroid")

fig <- pA + pB +
    plot_layout(widths = c(2.2, 1), guides = "collect") +
    plot_annotation(tag_levels = "a") &
    theme(plot.tag = element_text(face = "bold"), legend.position = "bottom")

ggsave(file.path(out_dir, "SuppFig18_sex_PCoA.pdf"), fig, width = 180, height = 95, units = "mm", device = cairo_pdf)
ggsave(file.path(out_dir, "SuppFig18_sex_PCoA.png"), fig, width = 180, height = 95, units = "mm", dpi = 300)
