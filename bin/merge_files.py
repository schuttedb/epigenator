#!/usr/bin/env python

import argparse
import csv
import os

################################################
################################################
## PARSE ARGUMENTS
################################################
################################################

Description = "Merge all the files from the different analysis pipelines for each comparison into one file"
Epilog = "Example usage: merge_files.py <ANNALYSED FILES> --outdir <OUTDIR>"

parser = argparse.ArgumentParser(description=Description, epilog=Epilog)

##Required parameters
parser.add_argument("samplesheet", help="Samplesheet containing paths to comparison tsv files.")
parser.add_argument("-p", "--prefix", help="Prefix that should be added to each output file name.")
parser.add_argument("-o","--outdir", help="Full path to output directory.")
args = parser.parse_args()

################################################
################################################
## SUBFUNCTIONS
################################################
################################################

## Read files
def load_genes(file):
    with open(file) as f:
        file_content = f.read()
        return file_content.split("\n")

################################################
################################################
## MAIN FUNCTION
################################################
################################################

## Initiate global parameters
gene_dict = {}
protein_targets = {}
rna_present = False
atac_present = False

## Read contents from samplesheet
with open(args.samplesheet) as csv_file:
          records = list(csv.DictReader(csv_file))

## Seperate individual gene records according to target
for record in records:
    target = record["id"]
    content = load_genes(record["file"])[:-1]
    headings = content.pop(0)
    content_list = []
    for r in content:
        record = r.split("\t")
        content_list.append(record)
        if record[0] not in gene_dict:
            gene_dict[record[0]] = []
    if target == "rna":
        rna_present = True
        rna = content_list
    elif target == "dna":
        atac_present = True
        atac = content_list
    else:
        protein_targets[target] = (content_list)

## Load genes with target RNA
if rna_present:
    for record in rna:
        gene_dict[record[0]].append("\t".join(record))

## Load genes with target RNA
if atac_present:
    for record in atac:
        gene_dict[record[0]].append("\t".join(record))


## Load genes with protein targets
if protein_targets:
    ptargets = list(protein_targets.keys())
    ptargets.sort()

    for file in ptargets:
        for record in protein_targets[file]:
            gene_dict[record[0]].append("\t".join(record))   

output_list = [f"{headings}\n"]

gene_list = list(gene_dict.keys())
gene_list.sort()

## Load genes into final output 
for gene in gene_list:
    output_list.append(f"{'\n'.join(gene_dict[gene])}\n")

## Save file
with open(os.path.join(args.outdir,f"{args.prefix}.tsv"), "w") as f:
    f.writelines(output_list)