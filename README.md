# Gfas-spawning

<!-- TODO: add static/badges/doi-data.svg once the Zenodo dataset has a DOI, then uncomment.
[![Data DOI](static/badges/doi-data.svg)](https://doi.org/ZENODO_DOI)
-->

[![Nextflow](static/badges/nextflow.svg)](https://www.nextflow.io/)
[![nf-core/rnaseq](static/badges/nf-core-rnaseq.svg)](https://nf-co.re/rnaseq/3.14.0)
[![run with singularity](static/badges/singularity.svg)](https://sylabs.io/singularity/)
[![run with conda](static/badges/conda.svg)](https://docs.conda.io/)
[![License: MIT](static/badges/license.svg)](LICENSE)

Code for the RNA-seq analysis in *Moonlight gates synchronized coral spawning at a reproductive checkpoint*.

Reads are processed with nf-core/rnaseq (STAR + Salmon) against the *Galaxea fascicularis* genome v1.0, symbiont reads are
counted by mapping to Symbiodiniaceae genomes, differential expression is tested with DESeq2 and GO enrichment is run with
clusterProfiler. Every figure and table can be regenerated from the raw reads.

## Citation

<!-- TODO: fill in journal, year, volume and DOI, then uncomment.

Tan ES, Lin C-H, Colin L, Mulla AJ, Fong C-L, Mattos F, Lee C-H, Ishii Y, Nozawa Y, Voolstra CR, Takahashi S (YEAR).
Moonlight gates synchronized coral spawning at a reproductive checkpoint. *JOURNAL* VOLUME:PAGES.
doi:[DOI](https://doi.org/DOI)
-->

## Data

| Data | Where |
|---|---|
| Raw reads | NCBI BioProject [PRJNA1545726](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1545726) ([`input_fq/`](input_fq/README.md)) |
| *G. fascicularis* genome v1.0 | <http://gfas.reefgenomics.org/download/> ([`gfas_ref/`](gfas_ref/README.md)) |
| Count matrices, normalised counts, DEG results, gene annotation, QC statistics | Zenodo [ZENODO_DOI](https://doi.org/ZENODO_DOI) |

## Experimental design

- 6 colonies of *G. fascicularis* (1-3 male, 4-6 female)
- Two treatments: moonlight control (`C`, "Cue (-)") and dark cue (`T`, "Cue (+)")
- Day 0 baseline (before the treatment), then Days 1, 3 and 5
- 42 samples (6 baseline + 6 colonies x 2 treatments x 3 days), paired-end 150 bp. Per-sample design:
  `sample_metadata.tsv`.

## Workflow

```mermaid
flowchart LR
    subgraph inputs [1 Inputs]
        direction TB
        reads[Raw reads<br/>PRJNA1545726]
        genome[Gfas genome v1.0]
    end
    subgraph processing [2 Processing]
        direction TB
        nf[nf-core/rnaseq<br/>counts + QC]
        s00[00 Functional annotation]
        s01[01 Symbiont mapping]
    end
    subgraph analysis [3 Analysis]
        direction TB
        s02[02 QC summary]
        s03[03 DESeq2]
    end
    subgraph figures [4 Figures and GO]
        direction TB
        s04[04-10<br/>Fig. 4, Supp. Figs. 6-7, 16-18, GO]
    end
    inputs --> processing --> analysis --> figures
```

Details: [`scripts/`](scripts/README.md), [`results/`](results/README.md).

## Quick start

Requirements: [Nextflow](https://www.nextflow.io/) 23.10.1, Singularity and conda/mamba. Run everything from the
repository root. Put the reads in `input_fq/` and the genome and annotation in `gfas_ref/` first (see their READMEs).

```bash
# environments (pinned versions)
for e in annotation sym_mapping rnaseq_qc r_env_DESeq2; do mamba env create -f envs/$e.yml; done
# clusterProfiler 4.14.6 and enrichplot 1.26.6 are not on bioconda: install the final Bioconductor 3.20 release
mamba run -n r_env_DESeq2 Rscript -e 'BiocManager::install(c("clusterProfiler", "enrichplot"), version = "3.20", update = FALSE)'

# nf-core/rnaseq 3.14.0 (Trim Galore, STAR 2.7.10a, Salmon 1.10.1; no rRNA removal)
NXF_VER=23.10.1 nextflow run nf-core/rnaseq -r 3.14.0 -profile singularity -params-file nf-params.json

# 00 (optional: its output is in the Zenodo dataset)
mamba activate annotation
THREADS=20 bash scripts/00_functional_annotation.sh

mamba activate sym_mapping
THREADS=20 bash scripts/01_symbiont_mapping.sh

mamba activate rnaseq_qc
python3 scripts/02_qc_summary.py

mamba activate r_env_DESeq2
N_CORES=8 Rscript scripts/03_deseq2.R
for s in scripts/0[4-9]_*.R scripts/10_*.R; do Rscript "$s"; done
```

**Without rerunning nf-core/rnaseq:** scripts 03-10 only need two count matrices. Copy them from the Zenodo dataset
(`Raw_counts/`) into `results/star_salmon/`: `Gfas_2024_salmon_transcript_counts.tsv` as
`salmon.merged.transcript_counts.tsv` and `Gfas_2024_salmon_gene_counts_length_scaled.tsv` as
`salmon.merged.gene_counts_length_scaled.tsv`. Scripts 01-02 need the raw reads and the full nf-core/rnaseq output.

## Paper figures and tables

| Paper item | Script | Output (`results/`) |
|---|---|---|
| Fig. 4a-c (heatmaps, Venn) | `04_deg_heatmaps_sex_overlap.R` | `deseq2_R/figures/Fig4*` |
| Supp. Fig. 6 (Venns, Spearman) | `05_deg_overlap_treatment.R` | `deseq2_R/figures/SuppFig6_*` |
| Supp. Fig. 7 (gene 17173) | `06_gene17173_counts.R` | `deseq2_R/figures/SuppFig7_*` |
| Supp. Fig. 13a-e (mapping) | `02_qc_summary.py` | `paper_summary/figures/`: `mapping_*.png`, `read_composition_overview.png`, `coral_vs_symbiont_scatter.png` |
| Supp. Fig. 14 (symbiont reads) | `02_qc_summary.py` | `paper_summary/figures/symbiont_statistics.png` |
| Supp. Fig. 15 (expression distribution) | `02_qc_summary.py` | `paper_summary/figures/expression_distribution.png` |
| Supp. Fig. 16 (annotation) | `08_annotation_summary.R` | `deseq2_R/figures/SuppFig16_*` |
| Supp. Fig. 17a (PCA per day) | `09_pca_per_day.R` | `deseq2_R/figures/SuppFig17a_*` |
| Supp. Fig. 17b (PCA, all samples) | `02_qc_summary.py` | `paper_summary/figures/pca_plot.png` |
| Supp. Fig. 18 (sex PCoA, dispersion) | `10_sex_pcoa.R` | `deseq2_R/figures/SuppFig18_*` |
| Supp. Table 1 | `03_deseq2.R` | `deseq2_R/DEG_results/Dark_Day0-Day5_Male.tsv` |
| Supp. Table 2 | `03_deseq2.R` | `deseq2_R/DEG_results/{control,Dark}_Day0-Day<d>_<Sex>.tsv` |
| Supp. Table 3 | `03_deseq2.R` | `deseq2_R/DEG_results/DarkvControl_*.tsv`, `DarkVControl_AllDay_*.tsv` |
| Supplementary Files 1 (GO enrichment) | `07_GO_enrichment.R` | `deseq2_R/GO_enrichment/plots/` (names and folders as in the paper) |

## License

MIT, see [LICENSE](LICENSE).
