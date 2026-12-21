# Results

Outputs of nf-core/rnaseq and the scripts.

```text
results
├── fastqc/, trimgalore/, multiqc/star_salmon/, pipeline_info/   <- nf-core/rnaseq: QC reports, run parameters, versions
├── star_salmon/                <- nf-core/rnaseq: STAR alignments, Salmon quantification
│   ├── salmon.merged.transcript_counts.tsv             <- input of all DESeq2 analyses
│   ├── salmon.merged.gene_counts_length_scaled.tsv
│   ├── salmon.merged.gene_counts.tsv, salmon.merged.gene_tpm.tsv
│   └── <sample>/, tx2gene.tsv, ...
├── symbiont_mapping/mapping/   <- 01
│   ├── <sample>/               <- BAM, Bowtie2 log, mapped / unmapped reads (fq.gz)
│   └── stats.txt               <- seqkit stats of the mapped and unmapped reads
├── paper_summary/              <- 02
│   ├── figures/                <- Supp. Figs. 13-15, 17b
│   └── tables/                 <- values behind the figures; per_sample_statistics_with_symbiont.csv is the
│                                  per-sample QC table (Zenodo dataset, QC_stats/)
└── deseq2_R/                   <- 03-10
    ├── DEG_results/            <- 03: one table per comparison (all tested genes, with annotation), DEG_summary.tsv
    ├── Normalized_counts/      <- 03: normalised counts, size factors, VST
    ├── figures/                <- 04-06, 08-10: PNG + PDF, with the plotted values as TSV
    └── GO_enrichment/          <- 07: tables and plots (Supplementary Files 1)
```
