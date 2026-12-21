#!/usr/bin/env python3
"""
annotation_uniprot_info.py
Adds UniProt names, organism, GO, Pfam and PANTHER terms (read from uniprot.org) to each hit of a best-hit table.
Used by 00_functional_annotation.sh. Usage: annotation_uniprot_info.py <best_hits.tsv with header> <out.tsv>
"""

import requests
import argparse
from collections import namedtuple
from tqdm import tqdm

ProteinInfo = namedtuple('ProteinInfo', ['full_name', 'short_name', 'uniprot_ID', 'organism', 'NCBI_TaxID', 'go', 'go_name', 'pfam', 'pfam_name', 'panther', 'panther_name', 'group', 'function'])

session = requests.Session()

def get_protein_info(accession):
    url = f"https://www.uniprot.org/uniprot/{accession}.txt"
    response = session.get(url)
    if response.status_code == 200:
        data = response.text
        protein_info = ProteinInfo(None, None, None, None, None, None, None, None, None, None, None, None, None)
        lines = data.split('\n')
        for line in lines:
            if line.startswith("DE   "):
                parts = line.split("; ")
                if "Full=" in parts[0]:
                    protein_info = protein_info._replace(full_name=parts[0].split("Full=")[1])
                if "Short=" in parts[0]:
                    protein_info = protein_info._replace(short_name=parts[0].split("Short=")[1])
                elif "AltName" in parts[0]:
                    alt_name = parts[0].split("AltName: ")[1]
                    if "Full" in alt_name:
                        protein_info = protein_info._replace(full_name=alt_name.split("Full=")[1])
            elif line.startswith("DR   InterPro;"):
                protein_info = protein_info._replace(group=line.split("; ")[1])
            elif line.startswith("ID"):
                if line.split(" ")[3].split("_")[0] == accession:
                    protein_info = protein_info._replace(uniprot_ID=line.split(" ")[3].split("_")[-1])
                else:
                    protein_info = protein_info._replace(uniprot_ID=line.split(" ")[3])
            elif line.startswith("DR   GO;"):
                protein_info = protein_info._replace(go=line.split("; ")[1], go_name=line.split("; ")[2])
            elif line.startswith("DR   Pfam;"):
                protein_info = protein_info._replace(pfam=line.split("; ")[1], pfam_name=line.split("; ")[2])
            elif line.startswith("DR   PANTHER;"):
                protein_info = protein_info._replace(panther=line.split("; ")[1], panther_name=line.split("; ")[2])
            elif line.startswith("CC   -!- FUNCTION:"):
                protein_info = protein_info._replace(function=line.split("FUNCTION: ")[1].rstrip("."))
            elif line.startswith("OS"):
                protein_info = protein_info._replace(organism=line.split("OS ")[1].rstrip("."))
            elif line.startswith("OX "):
                parts = line.split("; ")
                if "NCBI_TaxID=" in parts[0]:
                    protein_info = protein_info._replace(NCBI_TaxID=line.split("NCBI_TaxID=")[1].split(" ")[0].split(";")[0].rstrip("."))
        return protein_info
    else:
        print(f"Failed to retrieve information for accession: {accession}")
        return None

def add_protein_info_to_tsv(input_tsv, output_tsv):
    with open(input_tsv, 'r') as f, open(output_tsv, 'w') as out_file:
        lines = f.readlines()
        header = lines[0].strip() + '\tUniprot_ID\tShort_Name\tFull_Name\tOrganism\tNCBI_TaxID\tGO\tGO_Name\tPfam\tPfam_Name\tPanther\tPanther_Name\tGroup\tFunction\n'
        out_file.write(header)
        for line in tqdm(lines[1:], desc="Processing", unit="line"):
            columns = line.strip().split('\t')
            accession = columns[1]
            protein_info = get_protein_info(accession)
            if protein_info:
                line_with_info = '\t'.join([line.strip(), str(protein_info.uniprot_ID), str(protein_info.short_name), str(protein_info.full_name), str(protein_info.organism), str(protein_info.NCBI_TaxID), str(protein_info.go), str(protein_info.go_name), str(protein_info.pfam), str(protein_info.pfam_name), str(protein_info.panther), str(protein_info.panther_name), str(protein_info.group), str(protein_info.function)]) + '\n'
                out_file.write(line_with_info)
            else:
                out_file.write(line)

def main(input_tsv, output_tsv):
    add_protein_info_to_tsv(input_tsv, output_tsv)

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Add protein information to TSV file")
    parser.add_argument("input_tsv", help="Path to input TSV file")
    parser.add_argument("output_tsv", help="Path to output TSV file")
    args = parser.parse_args()

    main(args.input_tsv, args.output_tsv)
