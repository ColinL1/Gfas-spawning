#!/usr/bin/env python3
"""
annotation_best_hit.py
Best hit (highest bit score) per query from MMseqs2 tabular output (12 columns, bit score last). Used by 00_functional_annotation.sh.
Usage: annotation_best_hit.py -i <outfmt6> -o <best.tsv>
"""

import argparse

parser = argparse.ArgumentParser(description="best hit per query from MMseqs2 outfmt6")
parser.add_argument('-i', '--outfmt6', required=True, help="mmseqs2 outfmt6")
parser.add_argument('-o', '--output', required=True, help="best hit per query")
args = parser.parse_args()

best = {}
with open(args.outfmt6) as fl:
    for line in fl:
        line = line.strip()
        query, bitscore = line.split("\t")[0], float(line.split("\t")[11])
        if query not in best or best[query][0] < bitscore:
            best[query] = (bitscore, line)

with open(args.output, "w") as out:
    for bitscore, line in best.values():
        out.write(line + "\n")
