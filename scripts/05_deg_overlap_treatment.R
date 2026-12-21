# 05_deg_overlap_treatment.R
# Supp. Fig. 6a, c: overlap of spawning-process DEGs (any day) between control and dark-cue fragments, per sex.
# Supp. Fig. 6b, d-f: log2FC of DEGs shared by both treatments on the same day, with Spearman's rho.
# Run from the repository root: Rscript scripts/05_deg_overlap_treatment.R

library(ggplot2)
source("scripts/venn_two_sets.R")

## Paths -----------------------------------------------------------------------

deg_dir <- "results/deseq2_R/DEG_results"   # {control,Dark}_Day0-Day<d>_<Sex>.tsv from 03_deseq2.R
out_dir <- "results/deseq2_R/figures"

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

days <- c(1, 3, 5)

# Venn colours: control, dark cue, overlap
venn_cols <- list(Female = c("#f2cfed", "#78206e", "#8c3d83"),
                  Male   = c("#c0e4f5", "#104861", "#2d6279"))

## Functions -------------------------------------------------------------------

read_deg <- function(treatment, day, sex) {
    read.delim(file.path(deg_dir, sprintf("%s_Day0-Day%d_%s.tsv", treatment, day, sex)), quote = "")
}

sig <- function(x) x$gene_id[x$significant]

# P label as a x 10^b; R reports P < 2.2e-16 as its lower limit
p_label <- function(p) {
    if (p < 2.2e-16) {
        lab <- "italic(P)~'<'~'2.2'~'×'~10^-16"
    } else {
        e <- floor(log10(p))
        lab <- sprintf("italic(P)~'='~'%.2f'~'×'~10^%d", p / 10^e, as.integer(e))
    }
    sub("'2.20'", "'2.2'", lab)
}

scatter_plot <- function(x, sex, day, ct) {
    xr <- range(x$log2FC_control)
    yr <- range(x$log2FC_dark)
    lab_x <- xr[1] + 0.5 * diff(xr)
    lab_y <- yr[1] + 0.2 * diff(yr)

    ggplot(x, aes(log2FC_control, log2FC_dark)) +
        geom_hline(yintercept = 0, colour = "grey40", linewidth = 0.3) +
        geom_vline(xintercept = 0, colour = "grey40", linewidth = 0.3) +
        geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey40", linewidth = 0.3) +
        geom_point(size = 2.2) +
        annotate("text", x = lab_x, y = lab_y, hjust = 0, size = 3.6,
                 label = sprintf("Spearman's ρ = %.3f", ct$estimate)) +
        annotate("text", x = lab_x, y = lab_y, hjust = 0, vjust = 1.6, size = 3.6,
                 label = p_label(ct$p.value), parse = TRUE) +
        labs(title = sprintf("%s Day %d", sex, day),
             x = sprintf("Control log2FC (Day %d vs Day 0)", day),
             y = sprintf("Dark log2FC (Day %d vs Day 0)", day)) +
        theme_classic(base_size = 8) +
        theme(plot.title = element_text(size = 8, margin = margin(b = 2)),
              plot.title.position = "plot",
              axis.line = element_line(linewidth = 0.3))
}

## Venns and scatter plots -----------------------------------------------------

shared_all <- list()
rho_all <- list()

for (s in c("Female", "Male")) {
    ctrl <- lapply(days, function(i) read_deg("control", i, s))
    dark <- lapply(days, function(i) read_deg("Dark", i, s))

    # Venn: DEGs on any day
    v <- list(`Constant light` = unique(unlist(lapply(ctrl, sig))),
              `Dark-cue`       = unique(unlist(lapply(dark, sig))))

    p <- venn_two_sets(v[[1]], v[[2]],
                       names = names(v),
                       fills = venn_cols[[s]][1:2],
                       overlap_fill = venn_cols[[s]][3],
                       title = s,
                       centre = 0.8,
                       outline_width = 0.7,
                       text_size = 4.6, name_size = 4.8)
    ggsave(file.path(out_dir, sprintf("SuppFig6_venn_%s.png", s)), p, width = 4.5, height = 3.2, dpi = 300, bg = "white")
    ggsave(file.path(out_dir, sprintf("SuppFig6_venn_%s.pdf", s)), p, width = 4.5, height = 3.2)

    cat(s, "Venn: control only", length(setdiff(v[[1]], v[[2]])),
        "| both", length(intersect(v[[1]], v[[2]])),
        "| dark only", length(setdiff(v[[2]], v[[1]])), "\n")

    # scatter: DEGs shared on the same day
    for (k in seq_along(days)) {
        d <- days[k]
        g <- intersect(sig(ctrl[[k]]), sig(dark[[k]]))
        if (length(g) == 0) next

        ic <- match(g, ctrl[[k]]$gene_id)
        id <- match(g, dark[[k]]$gene_id)
        x <- data.frame(sex = s, day = d, gene_id = g,
                        log2FC_control = ctrl[[k]]$log2FoldChange[ic],
                        padj_control   = ctrl[[k]]$padj[ic],
                        log2FC_dark    = dark[[k]]$log2FoldChange[id],
                        padj_dark      = dark[[k]]$padj[id])
        shared_all[[paste(s, d)]] <- x

        if (nrow(x) < 3) next   # too few genes for a correlation

        ct <- suppressWarnings(cor.test(x$log2FC_control, x$log2FC_dark, method = "spearman"))
        rho_all[[paste(s, d)]] <- data.frame(sex = s, day = d, n_shared = nrow(x),
                                             rho = unname(ct$estimate), p = ct$p.value)

        p <- scatter_plot(x, s, d, ct)
        ggsave(file.path(out_dir, sprintf("SuppFig6_scatter_%s_Day%d.png", s, d)), p,
               width = 4.6, height = 3.2, dpi = 300)
        ggsave(file.path(out_dir, sprintf("SuppFig6_scatter_%s_Day%d.pdf", s, d)), p,
               width = 4.6, height = 3.2, device = cairo_pdf)
    }
}

## Tables ----------------------------------------------------------------------

shared <- do.call(rbind, shared_all)
write.table(shared, file.path(out_dir, "SuppFig6_shared_DEGs.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

rho <- do.call(rbind, rho_all)
rownames(rho) <- NULL
write.table(rho, file.path(out_dir, "SuppFig6_spearman.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
print(rho)
