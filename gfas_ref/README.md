# Reference files

## *Galaxea fascicularis* genome v1.0

Download the genome, gene models and transcripts from <http://gfas.reefgenomics.org/download/> (Liew et al. 2016,
*Database*, doi:10.1093/database/baw152) and unpack them here under the names used in `nf-params.json`:

```text
gfas_ref/gfas_final_1.0.fasta
gfas_ref/gfas_1.0.genes.gff
gfas_ref/gfas_1.0.transcripts.fasta
```

## Functional annotation (`annotation/`)

Download the folder `Gene_annotation/` of the Zenodo dataset into `gfas_ref/annotation/`.

It was made with `scripts/00_functional_annotation.sh`: MMseqs2 15.6f452 search of the transcripts against
UniProtKB/Swiss-Prot and TrEMBL (release 2024_02) and NCBI nr, best hit per transcript, and gene names, GO, Pfam and
PANTHER terms from UniProt (retrieved June 2024). Rerunning the script downloads the current database releases, so its
output will differ slightly from these files.

## Symbiodiniaceae reference (`sym/`)

Built by `scripts/01_symbiont_mapping.sh`: the 23 Symbiodiniaceae genome assemblies in NCBI (taxon 252141) on 2025-11-04,
concatenated and indexed with Bowtie2:

- *Breviolum minutum* (2): GCA_000507305.1, GCA_965643015.1
- *Cladocopium goreaui* (1): GCA_947184155.2
- *Durusdinium trenchii* (2): GCA_963969995.1, GCA_963970005.1
- *Effrenium voratum* (3): GCA_963377065.1, GCA_963377175.1, GCA_963377275.1
- *Symbiodinium kawagutii* (1): GCA_009767595.1
- *Symbiodinium microadriaticum* (3): GCA_001939145.1, GCA_018327485.1, GCA_905231925.1
- *Symbiodinium natans* (1): GCA_905221605.1
- *Symbiodinium necroappetens* (1): GCA_905231915.1
- *Symbiodinium pilosum* (3): GCA_905231905.1, GCA_964212085.1, GCA_964212145.1
- *Symbiodinium tridacnidarum* (1): GCA_965279495.1
- *Symbiodinium* sp. (5): GCA_003297005.1 (clade A Y106), GCA_003297045.1 (clade C Y103), GCA_905221615.1 (CCMP2592),
  GCA_905221625.1 (KB8), GCA_905221635.1 (CCMP2456)
