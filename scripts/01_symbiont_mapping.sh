#!/usr/bin/env bash
# 01_symbiont_mapping.sh
# Maps the raw reads to the 23 Symbiodiniaceae genomes in NCBI (taxon 252141, 2025-11-04; Bowtie2, default settings)
# and counts mapped / unmapped reads (seqkit). Supp. Figs. 13-14.
# Run from the repository root: THREADS=20 bash scripts/01_symbiont_mapping.sh

set -euo pipefail

# ---- Paths and settings ----------------------------------------------------------------------

THREADS=${THREADS:-20}
REF_DIR=gfas_ref/sym
REF=$REF_DIR/252141_sym-20251104.fna
INDEX=$REF_DIR/index/252141_sym-20251104
OUT=results/symbiont_mapping/mapping

ACCESSIONS=(
    GCA_000507305.1 GCA_001939145.1 GCA_003297005.1 GCA_003297045.1 GCA_009767595.1 GCA_018327485.1
    GCA_905221605.1 GCA_905221615.1 GCA_905221625.1 GCA_905221635.1 GCA_905231905.1 GCA_905231915.1
    GCA_905231925.1 GCA_947184155.2 GCA_963377065.1 GCA_963377175.1 GCA_963377275.1 GCA_963969995.1
    GCA_963970005.1 GCA_964212085.1 GCA_964212145.1 GCA_965279495.1 GCA_965643015.1
)

# ---- 1. reference --------------------------------------------------------------------------
if [ ! -s "$REF" ]; then
    mkdir -p "$REF_DIR"
    datasets download genome accession "${ACCESSIONS[@]}" --include genome --filename "$REF_DIR/sym_genomes.zip"
    unzip -o -q "$REF_DIR/sym_genomes.zip" -d "$REF_DIR/sym_genomes"
    cat "$REF_DIR"/sym_genomes/ncbi_dataset/data/GCA_*/*.fna > "$REF"
fi

# ---- 2. Bowtie2 index ----------------------------------------------------------------------
if [ ! -s "$INDEX.rev.1.bt2l" ]; then
    mkdir -p "$(dirname "$INDEX")"
    bowtie2-build --large-index --threads "$THREADS" "$REF" "$INDEX"
fi

# ---- 3. mapping, one sample at a time ------------------------------------------------------
for s in $(tail -n +2 samplesheet.csv | cut -d, -f1); do
    d=$OUT/$s
    [ -s "$d/$s.bam" ] && continue
    mkdir -p "$d"
    bowtie2 -x "$INDEX" -1 "input_fq/${s}_1.fq.gz" -2 "input_fq/${s}_2.fq.gz" -p "$THREADS" \
        --un-conc-gz "$d/$s.symbiodiniaceae.unmapped_%.fq.gz" \
        --al-conc-gz "$d/$s.symbiodiniaceae.mapped_%.fq.gz" \
        2> "$d/$s.bowtie2.log" | samtools view -b -o "$d/$s.bam.tmp"
    mv "$d/$s.bam.tmp" "$d/$s.bam"    # only a finished BAM counts as done; an interrupted sample is rerun
done

# ---- 4. read counts --------------------------------------------------------------------------
(cd "$OUT" && seqkit stats -j "$THREADS" */*.symbiodiniaceae.*mapped_[12].fq.gz) > "$OUT/stats.txt"
