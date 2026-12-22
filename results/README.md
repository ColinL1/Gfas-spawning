# Results

Outputs of nf-core/rnaseq and the scripts.

```text
results
├── fastqc/                     <- nf-core/rnaseq: read QC
├── trimgalore/                 <- nf-core/rnaseq: trimming reports
├── multiqc/star_salmon/        <- nf-core/rnaseq: MultiQC report
├── pipeline_info/              <- nf-core/rnaseq: run parameters, versions
├── star_salmon/                <- nf-core/rnaseq: STAR alignments, Salmon quantification
│   ├── salmon.merged.transcript_counts.tsv          <- input of all DESeq2 analyses
│   ├── salmon.merged.gene_counts_length_scaled.tsv
│   ├── salmon.merged.gene_counts.tsv, salmon.merged.gene_tpm.tsv
│   └── <sample>/, tx2gene.tsv, ...
├── symbiont_mapping/mapping/   <- 01_symbiont_mapping.sh
│   ├── <sample>/               <- BAM, Bowtie2 log, mapped / unmapped reads (fq.gz)
│   └── stats.txt               <- seqkit stats of the mapped and unmapped reads
├── qc_summary/                 <- 02_qc_summary.py
│   ├── figures/                <- Supp. Figs. 13-15, 17b
│   └── tables/                 <- values behind the figures; per-sample QC table
└── deseq2_R/
    ├── DEG_results/            <- 03_deseq2.R: one table per comparison, DEG_summary.tsv
    ├── Normalized_counts/      <- 03_deseq2.R: normalised counts, size factors, VST
    ├── figures/                <- 04-06, 08-10: PNG + PDF, most with the plotted values as TSV
    └── GO_enrichment/          <- 07_GO_enrichment.R: tables and plots (Supplementary Files 1)
```
