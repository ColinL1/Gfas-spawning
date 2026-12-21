# 07_GO_enrichment.R
# Supplementary Files 1: GO enrichment (clusterProfiler::enricher) of the DEGs (padj < 0.05, |log2FC| > 1) of each comparison.
# Run from the repository root: Rscript scripts/07_GO_enrichment.R

library(clusterProfiler)
library(enrichplot)
library(ggplot2)
library(dplyr)
library(tidyr)

## Paths -----------------------------------------------------------------------

deg_dir         <- "results/deseq2_R/DEG_results"   # 03_deseq2.R
annotation_file <- "gfas_ref/annotation/Gfas_1.0_annotation_SwissProt_TrEMBL.tsv"
out_dir         <- "results/deseq2_R/GO_enrichment"
plot_dir        <- file.path(out_dir, "plots")

dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)

## GO annotation ---------------------------------------------------------------

strip_m1 <- function(x) sub("\\.m1$", "", x)   # transcript id -> gene id

gene2go <- read.delim(annotation_file, check.names = FALSE) %>%
    mutate(gene_id = strip_m1(gene_id)) %>%
    filter(!is.na(GO) & GO != "None") %>%
    dplyr::select(gene_id, GO, GO_Name) %>%
    separate_rows(GO, GO_Name, sep = ";") %>%
    mutate(GO = trimws(GO), GO_Name = trimws(GO_Name)) %>%
    filter(GO != "") %>%
    distinct()

TERM2GENE <- distinct(gene2go[, c("GO", "gene_id")])
TERM2NAME <- gene2go %>%
    dplyr::select(GO, GO_Name) %>%
    distinct() %>%
    filter(GO_Name != "")

universe <- unique(gene2go$gene_id)   # all genes with a GO term
cat("GO universe:", length(universe), "genes\n")

## Plot names and folders --------------------------------------------------------

plot_name <- function(k) {
    switch(k,
           Comparison0_All     = "DESeq_Comparison0_All",
           Comparison4_colony1 = "DESeq_Comparison4_all_colony_1_day_Treatment",
           paste0("DESeq_Comparison_", k))
}

sex_folder <- function(k) {
    if (grepl("_Female$", k)) return("Female comp")
    if (grepl("_Male$", k)) return("Male comp")
    "Both"
}

save_plot <- function(ego, type, name, dir) {
    dir.create(dir, recursive = TRUE, showWarnings = FALSE)
    p <- if (type == "barplot") barplot(ego, showCategory = 20) else dotplot(ego, showCategory = 20)
    pdf(file.path(dir, sprintf("GO_enrichment_%s_%s.pdf", type, name)), width = 10, height = 8)
    print(p + ggtitle(paste0("GO Enrichment (", name, ")")))
    dev.off()
}

## Enrichment ------------------------------------------------------------------

files <- Sys.glob(file.path(deg_dir, "*.tsv"))
files <- files[basename(files) != "DEG_summary.tsv"]

summ <- list()
for (f in files) {
    k <- sub("\\.tsv$", "", basename(f))
    r <- read.delim(f, quote = "")

    keep  <- r$significant & is.finite(r$log2FoldChange) & abs(r$log2FoldChange) > 1
    genes <- unique(strip_m1(r$gene_id[keep]))

    n_terms <- NA_integer_
    if (length(genes) >= 3) {
        ego <- enricher(genes, universe = universe, TERM2GENE = TERM2GENE, TERM2NAME = TERM2NAME,
                        pAdjustMethod = "BH", pvalueCutoff = 0.05, qvalueCutoff = 0.2)
        n_terms <- if (is.null(ego)) 0L else nrow(as.data.frame(ego))
    }
    summ[[k]] <- data.frame(comparison = k, DEGs_absLFC_gt1 = length(genes), enriched_terms = n_terms)

    if (is.na(n_terms) || n_terms == 0) next

    write.table(as.data.frame(ego), file.path(out_dir, paste0("GO_enrichment_", k, ".tsv")),
                sep = "\t", quote = FALSE, row.names = FALSE)

    names_out <- plot_name(k)
    if (k == "DarkvControl_Day5") {
        names_out <- c(names_out, "DESeq_Comparison1_Day5")   # saved twice, also as Comparison1_Day5
    }

    folder <- file.path(plot_dir, sex_folder(k))
    for (nm in names_out) {
        save_plot(ego, "barplot", nm, folder)
        if (sex_folder(k) != "Both") {   # dot plots only for the single-sex comparisons
            save_plot(ego, "dotplot", nm, file.path(folder, "Dot"))
        }
    }
}

summ <- do.call(rbind, summ)
write.table(summ, file.path(out_dir, "GO_enrichment_summary.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
print(summ, row.names = FALSE)
