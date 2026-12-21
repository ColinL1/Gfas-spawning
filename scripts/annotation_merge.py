#!/usr/bin/env python3
"""
annotation_merge.py
One annotation row per transcript: the SwissProt best hit if there is one, else the TrEMBL best hit, else NA;
text quoted, NA unquoted (R write.table format). Used by 00_functional_annotation.sh.
Usage: annotation_merge.py <gene_list.txt> <sprot_best_hits.tsv> <trembl_best_hits.tsv> <out.tsv>
"""

import sys

COLUMNS = ["gene_id", "target", "fident", "alnlen", "mismatch", "gapopen", "qstart", "qend", "tstart", "tend",
           "evalue", "bitscore", "Uniprot_ID", "Short_Name", "Full_Name", "Organism", "NCBI_TaxID", "GO", "GO_Name",
           "Pfam", "Pfam_Name", "Panther", "Panther_Name", "Group", "Function", "annotation_origin"]


def read_hits(path):
    with open(path) as fh:
        next(fh)   # header
        return {line.split("\t")[0]: line.rstrip("\n").split("\t") for line in fh}


def main(gene_list, sprot, trembl, out):
    with open(gene_list) as fh:
        genes = sorted(line.strip() for line in fh if line.strip() and line.strip() != "gene_id")
    hits = {"swiss_prot": read_hits(sprot), "trembl": read_hits(trembl)}

    def q(x):
        return '"' + x + '"'

    with open(out, "w") as fh:
        fh.write("\t".join(q(c) for c in COLUMNS) + "\n")
        for g in genes:
            origin = next((o for o in ("swiss_prot", "trembl") if g in hits[o]), None)
            if origin:
                row = [q(x) for x in hits[origin][g]] + [q(origin)]
            else:
                row = [q(g)] + ["NA"] * (len(COLUMNS) - 1)
            fh.write("\t".join(row) + "\n")


if __name__ == "__main__":
    if len(sys.argv) != 5:
        sys.exit(__doc__)
    main(*sys.argv[1:])
