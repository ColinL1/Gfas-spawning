# 04_deg_heatmaps_sex_overlap.R
# Fig. 4a-b: log2FC heatmaps of spawning-process DEGs (dark cue, Day 0 vs Days 1, 3, 5), females and males.
# Fig. 4c: overlap of these DEGs between females and males.
# Run from the repository root: Rscript scripts/04_deg_heatmaps_sex_overlap.R

library(pheatmap)
library(ggplot2)
source("scripts/venn_two_sets.R")

## Paths -----------------------------------------------------------------------

deg_dir <- "results/deseq2_R/DEG_results"   # Dark_Day0-Day<d>_<Sex>.tsv from 03_deseq2.R
out_dir <- "results/deseq2_R/figures"

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

days  <- c(1, 3, 5)
sexes <- c("Female", "Male")

## Heatmaps --------------------------------------------------------------------

# genes that are DEGs on at least one day; 0 on days where the gene is not a DEG
lfc_matrix <- function(sex) {
    deg <- lapply(days, function(i) {
        r <- read.delim(file.path(deg_dir, sprintf("Dark_Day0-Day%d_%s.tsv", i, sex)), quote = "")
        r[r$significant, c("gene_id", "log2FoldChange")]
    })
    genes <- unique(unlist(lapply(deg, `[[`, "gene_id")))

    m <- sapply(deg, function(d) {
        v <- d$log2FoldChange[match(genes, d$gene_id)]
        v[is.na(v)] <- 0
        v
    })
    matrix(m, ncol = length(days), dimnames = list(genes, paste0("Day", days)))
}

draw_heatmap <- function(m, file, sex) {
    max_abs_lfc <- max(abs(m), na.rm = TRUE)
    hm <- function() {
        pheatmap(m,
                 color = colorRampPalette(c("blue", "white", "red"))(100),
                 breaks = seq(-max_abs_lfc, max_abs_lfc, length.out = 101),
                 cluster_rows = TRUE,
                 cluster_cols = FALSE,
                 show_rownames = FALSE,
                 show_colnames = TRUE,
                 labels_col = paste("Day", days),
                 angle_col = 0,
                 main = paste("Log2 Fold Change: Dark (Day 0 vs Days 1,3,5) -", sex),
                 fontsize = 12,
                 fontsize_col = 12,
                 na_col = "grey90")
    }

    png(paste0(file, ".png"), width = 2000, height = 2400, res = 300)
    hm()
    dev.off()

    pdf(paste0(file, ".pdf"), width = 2000 / 300, height = 2400 / 300)
    hm()
    dev.off()
}

panel <- c(Female = "a", Male = "b")
mats <- list()
for (s in sexes) {
    m <- lfc_matrix(s)
    mats[[s]] <- m

    write.table(data.frame(gene_id = rownames(m), m),
                file.path(out_dir, sprintf("Fig4ab_heatmap_%s_log2FC.tsv", s)),
                sep = "\t", quote = FALSE, row.names = FALSE)
    draw_heatmap(m, file.path(out_dir, sprintf("Fig4%s_heatmap_%s", panel[s], s)), s)
    cat(s, ":", nrow(m), "genes\n")
}

## Venn ------------------------------------------------------------------------

female <- rownames(mats$Female)
male   <- rownames(mats$Male)

p <- venn_two_sets(female, male,
                   names = c("Female", "Male"),
                   fills = c("#ffdadf", "#7fb7df"),
                   overlap_fill = "#bfb6cf",
                   names_bold = TRUE,
                   pct_digits = 1,
                   rx = 1.08, ry = 0.95, centre = 0.62,
                   outline_width = 1,
                   text_size = 6, name_size = 6.5)

ggsave(file.path(out_dir, "Fig4c_venn.png"), p, width = 5, height = 4.6, dpi = 300, bg = "white")
ggsave(file.path(out_dir, "Fig4c_venn.pdf"), p, width = 5, height = 4.6)

cat("Venn: female only", length(setdiff(female, male)),
    "| both", length(intersect(female, male)),
    "| male only", length(setdiff(male, female)), "\n")
