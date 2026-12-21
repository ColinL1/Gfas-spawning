# 08_annotation_summary.R
# Supp. Fig. 16: share of genes annotated from SwissProt, TrEMBL or NR (counted in that order of priority).
# Run from the repository root: Rscript scripts/08_annotation_summary.R

library(ggplot2)
library(dplyr)

## Paths -----------------------------------------------------------------------

ann_dir     <- "gfas_ref/annotation"
gene_list   <- file.path(ann_dir, "Gfas_1.0_gene_list.txt")
sprot_hits  <- file.path(ann_dir, "Gfas_1.0_SwissProt_best_hits.tsv")
trembl_hits <- file.path(ann_dir, "Gfas_1.0_TrEMBL_best_hits.tsv")
nr_hits     <- file.path(ann_dir, "Gfas_1.0_NR_best_hits.tsv")
out_dir     <- "results/deseq2_R/figures"

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

## Counts ----------------------------------------------------------------------

read_ids <- function(file) {
    unique(read.delim(file, quote = "", check.names = FALSE)[[1]])
}

gene_list_ids <- read_ids(gene_list)
sprot_v       <- read_ids(sprot_hits)
trembl_v      <- read_ids(trembl_hits)
nr_v          <- read_ids(nr_hits)

# SwissProt > TrEMBL > NR
genes_in_sprot  <- intersect(gene_list_ids, sprot_v)
genes_in_trembl <- intersect(gene_list_ids, trembl_v)
genes_in_nr     <- intersect(gene_list_ids, nr_v)

annotated_sprot  <- length(genes_in_sprot)
annotated_trembl <- length(setdiff(genes_in_trembl, genes_in_sprot))
annotated_nr     <- length(setdiff(genes_in_nr, union(genes_in_sprot, genes_in_trembl)))
unannotated      <- length(gene_list_ids) - length(union(genes_in_sprot, union(genes_in_trembl, genes_in_nr)))

pie_data <- data.frame(
    category = c("NR", "TrEMBL", "SwissProt", "Unannotated"),
    count = c(annotated_nr, annotated_trembl, annotated_sprot, unannotated)
)

pie_data <- pie_data %>%
    arrange(desc(category)) %>%
    mutate(
        fraction = count / sum(count),
        ymax = cumsum(count),
        ymin = c(0, head(ymax, n = -1)),
        label_position = (ymax + ymin) / 2,
        label = ifelse(
            category %in% c("Unannotated", "TrEMBL"),
            paste0(category, "\n", count, "\n(", round(fraction * 100, 1), "%)"),
            paste0(category, "\n", count, " - (", round(fraction * 100, 1), "%)")
        )
    )

write.table(pie_data[, c("category", "count", "fraction")], file.path(out_dir, "SuppFig16_annotation_counts.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
print(pie_data[, c("category", "count", "fraction")])

## Plot ------------------------------------------------------------------------

p <- ggplot(pie_data, aes(x = "", y = count, fill = category)) +
    geom_col(width = 1, colour = "white", linewidth = 1.5) +
    coord_polar(theta = "y", start = 0) +
    geom_text(aes(y = label_position, label = label),
              x = ifelse(pie_data$category == "NR", 1.6,
                         ifelse(pie_data$category == "Unannotated", 1.7, 1.65)),
              size = 5, fontface = "bold", family = "serif") +
    geom_segment(aes(y = label_position, yend = label_position, x = 1.05, xend = 1.55),
                 color = "gray30", linewidth = 0.7) +
    scale_fill_manual(values = c("#1b9e77", "#d95f02", "#7570b3", "#e7298a")) +
    theme_void(base_family = "serif") +
    ggtitle("Gene Annotation Distribution") +
    theme(plot.title = element_text(hjust = 0.5, size = 18, face = "bold"),
          legend.position = "right",
          legend.title = element_blank(),
          legend.text = element_text(size = 12))

ggsave(file.path(out_dir, "SuppFig16_annotation_pie.png"), p, width = 13.8, height = 8.9, dpi = 300, bg = "white")
ggsave(file.path(out_dir, "SuppFig16_annotation_pie.pdf"), p, width = 13.8, height = 8.9, device = cairo_pdf)
