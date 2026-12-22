# 03_deseq2.R
# Differential expression for every comparison, normalised counts and VST values.
# Run from the repository root: Rscript scripts/03_deseq2.R

library(DESeq2)
library(parallel)

## Paths -----------------------------------------------------------------------

counts_file     <- "results/star_salmon/salmon.merged.transcript_counts.tsv"
metadata_file   <- "sample_metadata.tsv"
annotation_file <- "gfas_ref/annotation/Gfas_1.0_annotation_SwissProt_TrEMBL.tsv"

out_dir  <- "results/deseq2_R"
deg_dir  <- file.path(out_dir, "DEG_results")
norm_dir <- file.path(out_dir, "Normalized_counts")

dir.create(deg_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(norm_dir, recursive = TRUE, showWarnings = FALSE)

n_cores <- as.integer(Sys.getenv("N_CORES", "8"))

write_tsv <- function(x, file, ...) {
    write.table(x, file, sep = "\t", quote = FALSE, row.names = FALSE, ...)
}

## Data ------------------------------------------------------------------------

cnt <- read.delim(counts_file, row.names = 1, check.names = FALSE)
cnt <- round(as.matrix(cnt[, -1]))   # drop the gene_id column

# Day0_1 and Day3_C4 are not used (unusual GC content)
meta <- read.delim(metadata_file)
meta <- meta[meta$used_in_DESeq2 == "yes", ]
rownames(meta) <- meta$sample
meta$Day       <- paste0("Day", meta$day)
meta$Treatment <- c(baseline = "0", moonlight_control = "C", dark_cue = "T")[meta$treatment]
meta$Sex       <- c(male = "Male", female = "Female")[meta$sex]

cnt <- cnt[, rownames(meta)]

ann <- read.delim(annotation_file, check.names = FALSE)
ann <- ann[, c("gene_id", "Uniprot_ID", "Short_Name", "Full_Name", "Organism",
               "GO", "GO_Name", "Pfam", "Pfam_Name", "annotation_origin")]

## Comparisons -----------------------------------------------------------------
# keep: samples; num vs ref: Treatment contrast; day0_as_C: Day 0 samples count as control;
# min_samples: filter is >= 10 counts in >= min_samples samples (default 3)

day0 <- meta$Day == "Day0"
sex_samples <- list(Male   = meta$Sex == "Male",
                    Female = meta$Sex == "Female",
                    Both   = rep(TRUE, nrow(meta)))
sex_suffix <- c(Male = "_Male", Female = "_Female", Both = "")

cmp <- list()
for (s in names(sex_samples)) {
    for (i in c(1, 3, 5)) {
        dayx <- meta$Day == paste0("Day", i)
        sx   <- sex_samples[[s]]
        tag  <- paste0(i, sex_suffix[s])

        # Day 0 vs Day X within each treatment
        cmp[[paste0("Dark_Day0-Day", tag)]] <- list(
            keep = sx & (day0 | (dayx & meta$Treatment == "T")),
            design = ~Treatment, num = "T", ref = "0")
        cmp[[paste0("control_Day0-Day", tag)]] <- list(
            keep = sx & (day0 | (dayx & meta$Treatment == "C")),
            design = ~Treatment, num = "C", ref = "0")

        # Day 0, control and dark Day X in one model; dark Day X vs Day 0 (used for GO only)
        cmp[[paste0("DarkvControl_Day0-Day", tag)]] <- list(
            keep = sx & (day0 | dayx),
            design = ~Treatment, num = "T", ref = "0")

        # dark cue vs control on Day X
        cmp[[paste0("DarkvControl_Day", tag)]] <- list(
            keep = sx & dayx,
            design = ~Treatment, num = "T", ref = "C")
    }
}

# dark cue vs control over all days
for (s in c("Male", "Female")) {
    cmp[[paste0("DarkVControl_AllDay_", s)]] <- list(
        keep = sex_samples[[s]],
        design = ~Day + Treatment, num = "T", ref = "C", day0_as_C = TRUE,
        min_samples = 4)    # 4, not 3: with Day 0 as control, gfas1.m1.1501 (0 counts in dark cue) would pass with log2FC -21
}

# used for GO only
# all samples in one model; dark cue (Days 1-5) vs Day 0
cmp[["Comparison0_All"]] <- list(
    keep = rep(TRUE, nrow(meta)),
    design = ~Treatment, num = "T", ref = "0")
# colony 1, Days 1-5; dark cue vs control
cmp[["Comparison4_colony1"]] <- list(
    keep = meta$colony == 1 & !day0,
    design = ~Day + Treatment, num = "T", ref = "C")

## DESeq2 ----------------------------------------------------------------------

run_cmp <- function(cm) {
    m <- meta[cm$keep, , drop = FALSE]
    if (isTRUE(cm$day0_as_C)) {
        m$Treatment[m$Treatment == "0"] <- "C"
    }
    m$Treatment <- relevel(factor(m$Treatment), ref = cm$ref)
    m$Day <- factor(m$Day)

    dds <- DESeqDataSetFromMatrix(cnt[, rownames(m)], m, design = cm$design)
    dds <- DESeq(dds, quiet = TRUE)
    min_samples <- if (is.null(cm$min_samples)) 3 else cm$min_samples
    dds <- dds[rowSums(counts(dds) >= 10) >= min_samples, ]   # filter after fitting

    r <- results(dds, contrast = c("Treatment", cm$num, cm$ref), alpha = 0.05,
                 cooksCutoff = FALSE, independentFiltering = FALSE)
    r <- data.frame(gene_id = rownames(r), as.data.frame(r), row.names = NULL)
    r$significant <- !is.na(r$padj) & r$padj < 0.05

    r <- merge(r, ann, by = "gene_id", all.x = TRUE, sort = FALSE)
    r[order(r$padj, -abs(r$log2FoldChange)), ]
}

res <- mclapply(cmp, run_cmp, mc.cores = n_cores)
stopifnot(!vapply(res, inherits, logical(1), "try-error"))

for (k in names(res)) {
    write_tsv(res[[k]], file.path(deg_dir, paste0(k, ".tsv")), na = "")
}
saveRDS(res, file.path(deg_dir, "DEG_results_all.rds"))

summ <- do.call(rbind, lapply(names(res), function(k) {
    r <- res[[k]]
    m <- meta[cmp[[k]]$keep, ]
    data.frame(comparison   = k,
               samples      = paste(m$sample, collapse = ","),
               n_samples    = nrow(m),
               design       = deparse(cmp[[k]]$design),
               genes_tested = nrow(r),
               DEGs         = sum(r$significant),
               up           = sum(r$significant & r$log2FoldChange > 0),
               down         = sum(r$significant & r$log2FoldChange < 0))
}))
write_tsv(summ, file.path(deg_dir, "DEG_summary.tsv"))
print(summ[, c("comparison", "n_samples", "genes_tested", "DEGs", "up", "down")], row.names = FALSE)

## Normalised counts and VST (all 40 samples) -----------------------------------

dds_all <- DESeqDataSetFromMatrix(cnt, meta, design = ~1)
dds_all <- estimateSizeFactors(dds_all)

norm <- counts(dds_all, normalized = TRUE)
write_tsv(data.frame(gene_id = rownames(norm), round(norm, 3), check.names = FALSE),
          file.path(norm_dir, "Gfas_2024_DESeq2_normalized_counts.tsv"))

sf <- sizeFactors(dds_all)
write_tsv(data.frame(sample = names(sf), size_factor = sf),
          file.path(norm_dir, "Gfas_2024_DESeq2_size_factors.tsv"))

vs <- assay(vst(dds_all[rowSums(counts(dds_all) >= 10) >= 3, ], blind = TRUE))
write_tsv(data.frame(gene_id = rownames(vs), round(vs, 4), check.names = FALSE),
          file.path(norm_dir, "Gfas_2024_DESeq2_VST.tsv"))
