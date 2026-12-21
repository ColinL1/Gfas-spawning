#!/usr/bin/env bash
# 00_functional_annotation.sh
# Functional annotation of the G. fascicularis transcripts -> gfas_ref/annotation/
# Run from the repository root: bash scripts/00_functional_annotation.sh

set -euo pipefail

## Paths -----------------------------------------------------------------------

transcripts="gfas_ref/gfas_1.0.transcripts.fasta"
db_dir="gfas_ref/mmseqs_databases"
work="gfas_ref/annotation_work"
out="gfas_ref/annotation"
threads="${THREADS:-16}"

mkdir -p "$db_dir" "$work" "$out" "$work/tmp"

## 1. Gene list (all transcripts, in FASTA order) --------------------------------

{ echo "gene_id"; grep ">" "$transcripts" | sed 's/>//; s/ .*//'; } > "$out/Gfas_1.0_gene_list.txt"

## 2. Databases ---------------------------------------------------------------

mmseqs databases UniProtKB/Swiss-Prot "$db_dir/sprot"  "$work/tmp"
mmseqs databases UniProtKB/TrEMBL     "$db_dir/trembl" "$work/tmp"
mmseqs databases NR                   "$db_dir/nr"     "$work/tmp"

## 3. Search (translated transcripts vs proteins), best hit per transcript -------

mmseqs createdb "$transcripts" "$work/gfas_1.0_transcripts_db"

header=$'query\ttarget\tfident\talnlen\tmismatch\tgapopen\tqstart\tqend\ttstart\ttend\tevalue\tbitscore'
for d in sprot trembl nr; do
    mmseqs search "$work/gfas_1.0_transcripts_db" "$db_dir/$d" "$work/gfas_1.0_transcripts_$d" "$work/tmp" --threads "$threads"
    mmseqs convertalis "$work/gfas_1.0_transcripts_db" "$db_dir/$d" "$work/gfas_1.0_transcripts_$d" \
        "$work/gfas_1.0_transcripts_${d}_outfmt6"
    python3 scripts/annotation_best_hit.py -i "$work/gfas_1.0_transcripts_${d}_outfmt6" -o "$work/best.tmp"
    { echo "$header"; cat "$work/best.tmp"; } > "$work/gfas_1.0_transcripts_${d}_outfmt6_best.tsv"
done
cp "$work/gfas_1.0_transcripts_nr_outfmt6_best.tsv" "$out/Gfas_1.0_NR_best_hits.tsv"

## 4. UniProt names, GO, Pfam, PANTHER of each SwissProt / TrEMBL best hit -------

python3 scripts/annotation_uniprot_info.py "$work/gfas_1.0_transcripts_sprot_outfmt6_best.tsv"  "$out/Gfas_1.0_SwissProt_best_hits.tsv"
python3 scripts/annotation_uniprot_info.py "$work/gfas_1.0_transcripts_trembl_outfmt6_best.tsv" "$out/Gfas_1.0_TrEMBL_best_hits.tsv"

## 5. One row per transcript: SwissProt hit, else TrEMBL hit, else NA ------------
# rows whose UniProt fields are all empty are removed

python3 scripts/annotation_merge.py "$out/Gfas_1.0_gene_list.txt" \
    "$out/Gfas_1.0_SwissProt_best_hits.tsv" "$out/Gfas_1.0_TrEMBL_best_hits.tsv" "$work/merged.tsv"
awk -F'\t' 'NR == 1 || $26 == "NA" { print; next }
            { for (i = 13; i <= 25; i++) if ($i != "\"None\"") { print; next } }' \
    "$work/merged.tsv" > "$out/Gfas_1.0_annotation_SwissProt_TrEMBL.tsv"
