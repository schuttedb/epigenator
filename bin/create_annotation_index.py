#!/usr/bin/env python

import argparse
import os

################################################
################################################
## PARSE ARGUMENTS
################################################
################################################

Description = "Extract gene meta data from annotation file and create an index"
Epilog = "Example usage: create_annotation_index.py <ANNOTATION_FILES> --outdir <OUTDIR>"

parser = argparse.ArgumentParser(description=Description, epilog=Epilog)

##Required parameters
parser.add_argument("annotation", help="GTF file containing genome annotation.")
parser.add_argument("-o","--outdir", help="Full path to output directory.")
args = parser.parse_args()

################################################
################################################
## MAIN FUNCTION
################################################
################################################

## Initiate global parameters
index = ["Id,Type,Name,Chr,Start,End,Strand\n"]
attribute = {}

## Read contents of annotation file into list
with open(args.annotation) as f:
        file_content = f.read()
        records = file_content.split("\n")

## Create index
for r in records:
            record = r.split("\t")
            if len(record)>1:
                type = record[2]
                if type == "gene":
                    chr = record[0]
                    start = record[3]
                    end = record[4]
                    strand = record[6]
                    attributes = record[8].split(";")[:-1]
                    for x in range(len(attributes)):
                           splitted = attributes[x].split()
                           attribute[splitted[0]] = splitted[1][1:-1]
                    gene_id = attribute["gene_id"]

                    if "gene_type" in list(attribute.keys()):
                        gene_type = attribute["gene_type"]
                    elif "gene_biotype" in list(attribute.keys()):
                        gene_type = attribute["gene_biotype"]
                    else:
                        gene_type = "-"

                    if "gene_name" in list(attribute.keys()):
                        gene_name = attribute["gene_name"]
                    elif "gene" in list(attribute.keys()):
                        gene_name = attribute["gene"]
                    else:
                        gene_name = "-"

                    new_record = f"{gene_id},{gene_type},{gene_name},{chr},{start},{end},{strand}"
                    index.append(f"{new_record}\n")

# Write error messages to log file
with open(os.path.join(args.outdir,"Gene_index.txt"), "w") as f:
    f.writelines(index)