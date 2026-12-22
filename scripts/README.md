# Scripts

Analysis after nf-core/rnaseq. How to run them: [Quick start](../README.md#quick-start). Output layout:
[Results](../results/README.md).

## Functional annotation (`00_functional_annotation.sh`)

MMseqs2 search of the transcripts against SwissProt, TrEMBL and nr, best hit per transcript, then
gene names, GO and Pfam terms from UniProt (online), merged into one annotation table.

- In: `gfas_ref/gfas_1.0.transcripts.fasta`
- Out: `gfas_ref/annotation/`
- Helpers: `annotation_best_hit.py`, `annotation_uniprot_info.py`, `annotation_merge.py`

## Symbiont mapping (`01_symbiont_mapping.sh`)

Builds the Symbiodiniaceae reference (genomes listed in [Reference files](../gfas_ref/README.md)), maps the raw
reads to it with Bowtie2 (default settings) and counts mapped and unmapped reads with seqkit.

- In: `input_fq/`, `samplesheet.csv`
- Out: `gfas_ref/sym/`, `results/symbiont_mapping/`

## QC summary (`02_qc_summary.py`)

Per-sample read, mapping, symbiont and expression statistics; QC and PCA plots.

- In: `results/multiqc/`, `results/star_salmon/`, `results/symbiont_mapping/`
- Out: `results/qc_summary/`
- Helper: `symbiont_stats.py`

## Differential expression (`03_deseq2.R`)

DESeq2 for every comparison below; normalised counts, size factors and VST.

- In: `results/star_salmon/salmon.merged.transcript_counts.tsv`, `sample_metadata.tsv`, `gfas_ref/annotation/`
- Out: `results/deseq2_R/DEG_results/`, `results/deseq2_R/Normalized_counts/`

Day0_1 and Day3_C4 are excluded (unusual GC content; `used_in_DESeq2` in `sample_metadata.tsv`), leaving 40 samples.
Each comparison is fitted on its own samples, on the rounded transcript counts. After fitting, genes with ≥ 10 counts in
≥ 3 of the comparison's samples are kept and Benjamini-Hochberg padj is computed over them (`cooksCutoff = FALSE`,
`independentFiltering = FALSE`). DEG = padj < 0.05.

`DarkVControl_AllDay_<Sex>` uses ≥ 4 samples instead. There Day 0 counts as control, so with ≥ 3 a gene expressed only
in the controls passes the filter: gfas1.m1.1501 (0 counts in the dark cue) would be called with log2FC -21.

| Comparison | Contrast |
|---|---|
| `Dark_Day0-Day<d>` | dark cue: Day d vs Day 0 |
| `control_Day0-Day<d>` | moonlight control: Day d vs Day 0 |
| `DarkvControl_Day<d>` | dark cue vs moonlight control on Day d |
| `DarkvControl_Day0-Day<d>` | Day 0 + both treatments on Day d in one model; dark cue Day d vs Day 0 |
| `DarkVControl_AllDay_<Sex>` | dark cue vs moonlight control over all days (`~ Day + Treatment`, Day 0 as control) |
| `Comparison0_All` | all 40 samples (`~ Treatment`): dark cue (Days 1-5) vs Day 0 |
| `Comparison4_colony1` | colony 1, Days 1-5 (`~ Day + Treatment`): dark cue vs moonlight control |

The first four are also run per sex (suffix `_Female` / `_Male`).

## Figures and GO enrichment (`04`-`10`)

Figures go to `results/deseq2_R/figures/`.

- `04_deg_heatmaps_sex_overlap.R`: heatmaps of spawning-process DEGs per sex; female/male Venn.
- `05_deg_overlap_treatment.R`: control vs dark-cue DEG Venns; log2FC scatter plots with Spearman's rho.
- `06_gene17173_counts.R`: normalised counts of gene 17173 per colony. Day3_C4 is shown although it is not in the
  DESeq2 run; it is normalised against the same 40-sample reference.
- `07_GO_enrichment.R`: clusterProfiler `enricher` on DEGs with padj < 0.05 and |log2FC| > 1; GO terms from the
  SwissProt/TrEMBL annotation; universe = all genes with a GO term; p.adjust (BH) < 0.05, q < 0.2. Writes
  `results/deseq2_R/GO_enrichment/`, named as in Supplementary Files 1.
- `08_annotation_summary.R`: share of genes annotated from SwissProt, TrEMBL and nr.
- `09_pca_per_day.R`: PCA per day on log10(count + 1) of the rounded transcript counts.
- `10_sex_pcoa.R`: female vs male PCoA, PERMANOVA and dispersion test on the blind VST of the length-scaled gene
  counts (genes with ≥ 10 counts in ≥ 3 samples).

`04` and `05` use the helper `venn_two_sets.R`.
