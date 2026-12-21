# Scripts

Analysis after nf-core/rnaseq. How to run them: [main README](../README.md#quick-start).

| Script | Does | Reads | Writes |
|---|---|---|---|
| `00_functional_annotation.sh` | Gene list; MMseqs2 search of the transcripts against SwissProt, TrEMBL and nr; best hit per transcript; UniProt names, GO and Pfam terms; merged annotation table | `gfas_ref/gfas_1.0.transcripts.fasta` | `gfas_ref/annotation/` |
| `01_symbiont_mapping.sh` | Builds the Symbiodiniaceae reference, maps the raw reads to it (Bowtie2), counts mapped / unmapped reads (seqkit) | `input_fq/`, `samplesheet.csv` | `gfas_ref/sym/`, `results/symbiont_mapping/` |
| `02_qc_summary.py` | Per-sample read, mapping, symbiont and expression statistics; QC and PCA plots | `results/multiqc/`, `results/star_salmon/` (gene counts and TPM), `results/symbiont_mapping/mapping/stats.txt`, `nf-params.json` | `results/paper_summary/` |
| `03_deseq2.R` | Differential expression for every comparison; normalised counts, size factors, VST | `results/star_salmon/salmon.merged.transcript_counts.tsv`, `sample_metadata.tsv`, `gfas_ref/annotation/` | `results/deseq2_R/DEG_results/`, `results/deseq2_R/Normalized_counts/` |
| `04_deg_heatmaps_sex_overlap.R` | Heatmaps of spawning-process DEGs per sex; female/male Venn | `results/deseq2_R/DEG_results/` | `results/deseq2_R/figures/` |
| `05_deg_overlap_treatment.R` | Control vs dark-cue DEG Venns; log2FC scatter plots with Spearman's rho | `results/deseq2_R/DEG_results/` | `results/deseq2_R/figures/` |
| `06_gene17173_counts.R` | Normalised counts of gene 17173, control vs dark cue per colony | `results/deseq2_R/Normalized_counts/`, `results/star_salmon/salmon.merged.transcript_counts.tsv` | `results/deseq2_R/figures/` |
| `07_GO_enrichment.R` | GO enrichment of the DEGs of each comparison | `results/deseq2_R/DEG_results/`, `gfas_ref/annotation/` | `results/deseq2_R/GO_enrichment/` |
| `08_annotation_summary.R` | Share of genes annotated from SwissProt, TrEMBL, nr | `gfas_ref/annotation/` | `results/deseq2_R/figures/` |
| `09_pca_per_day.R` | PCA of the samples of each day | `results/star_salmon/salmon.merged.transcript_counts.tsv`, `sample_metadata.tsv` | `results/deseq2_R/figures/` |
| `10_sex_pcoa.R` | Female vs male PCoA, PERMANOVA and dispersion test | `results/star_salmon/salmon.merged.gene_counts_length_scaled.tsv`, `sample_metadata.tsv` | `results/deseq2_R/figures/` |

Helpers: `annotation_best_hit.py`, `annotation_uniprot_info.py`, `annotation_merge.py` (used by `00`; the UniProt step
reads uniprot.org), `symbiont_stats.py` (used by `02`), `venn_two_sets.R` (used by `04` and `05`).

## Analysis settings

**Differential expression (`03`).** Day0_1 and Day3_C4 are excluded (unusual GC content; `used_in_DESeq2` in
`sample_metadata.tsv`), leaving 40 samples. Each comparison is fitted on its own samples, on the rounded transcript counts.
After fitting, genes with >= 10 counts in >= 3 of the comparison's samples are kept and Benjamini-Hochberg padj is computed
over them (`cooksCutoff = FALSE`, `independentFiltering = FALSE`). DEG = padj < 0.05.

| Comparison | Samples and contrast |
|---|---|
| `Dark_Day0-Day<d>[_<Sex>]` | dark-cue fragments, Day d vs Day 0 |
| `control_Day0-Day<d>[_<Sex>]` | moonlight-control fragments, Day d vs Day 0 |
| `DarkvControl_Day<d>[_<Sex>]` | dark cue vs moonlight control on Day d |
| `DarkvControl_Day0-Day<d>[_<Sex>]` | Day 0, moonlight control and dark cue Day d in one model; dark Day d vs Day 0 |
| `DarkVControl_AllDay_<Sex>` | dark cue vs moonlight control over all days (`~ Day + Treatment`, Day 0 counted as moonlight control) |
| `Comparison0_All` | all 40 samples (`~ Treatment`); dark cue (Days 1-5) vs Day 0 |
| `Comparison4_colony1` | colony 1, Days 1-5 (`~ Day + Treatment`); dark cue vs moonlight control |

Without `_<Sex>` the comparison uses both sexes.

**GO enrichment (`07`).** clusterProfiler `enricher` with the GO terms of the SwissProt/TrEMBL annotation; DEGs with
padj < 0.05 and |log2FC| > 1; universe = all genes with a GO term; BH correction, p.adjust < 0.05, q < 0.2. Plot names
and folders follow Supplementary Files 1.

**Gene 17173 (`06`).** Day3_C4 is shown although it is not in the DESeq2 run; it is normalised against the same
40-sample reference as the DESeq2 size factors.

**Ordinations (`09`, `10`).** `09`: log10(count + 1) of the rounded transcript counts. `10`: blind VST of the
length-scaled gene counts (genes with >= 10 counts in >= 3 samples).

**Symbiont mapping (`01`).** Bowtie2 with default settings against the Symbiodiniaceae genomes listed in
`gfas_ref/README.md`.
