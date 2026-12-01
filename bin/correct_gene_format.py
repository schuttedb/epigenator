#!/usr/bin/env python

import argparse
import csv
import os

################################################
################################################
## PARSE ARGUMENTS
################################################
################################################

Description = "Correct the format of the differential file to allow merging with other differential files. Also annotate each gene with gene type and name."
Epilog = "Example usage: correct_gene_format.py <DIFFERENTIAL FILES> --index <ANNOTATION INDEX> --prefix <PREFIX> --target <TARGET> --outdir <OUTDIR>"

parser = argparse.ArgumentParser(description=Description, epilog=Epilog)

##Required parameters
parser.add_argument("differential", help="File contining differntial analysis data. Either directly obtained from PyDeSEQ2 or obtained from ChIPSeeker.")
parser.add_argument("-i","--index", help="Annotation index file containing Gene id, Gene type and Gene name.")
parser.add_argument("-p", "--prefix", help="Prefix that should be added to each output file name.")
parser.add_argument("-t","--target", help="Target molecule under investigation")
parser.add_argument("-o","--outdir", help="Full path to output directory.")
args = parser.parse_args()

################################################
################################################
## SUBFUNCTIONS
################################################
################################################

## Read files
def import_data(file):
    with open(file) as csv_file:
        return list(csv.DictReader(csv_file))

################################################
################################################
## MAIN FUNCTION
################################################
################################################

## Initiate global parameters
index = {}
sep = "\t"
corrected = [sep.join(["GeneId",
             "Target",
             "GeneName",
             "GeneType",
             "Chr",
             "Start",
             "End",
             "Strand",
             "Length",
             "BaseMean",
             "Log2FoldChange",
             "LfcSE",
             "Stat",
             "Pvalue",
             "Padj",
             "GeneStart",
             "GeneEnd",
             "GeneLength",
             "GeneStrand",
             "GenePeakId",
             "DistanceToTSS",
             "Annotation",
             "FlankGeneIds",
             "FlankGeneDist\n"])]

all_corrected_ids = [sep.join(["GeneId",
             "Target",
             "GeneName",
             "GeneType",
             "Chr",
             "Start",
             "End",
             "Strand",
             "Length",
             "BaseMean",
             "Log2FoldChange",
             "LfcSE",
             "Stat",
             "Pvalue",
             "Padj",
             "GeneStart",
             "GeneEnd",
             "GeneLength",
             "GeneStrand",
             "GenePeakId",
             "DistanceToTSS",
             "Indentification\n"])]

## Import contents of diffirential files
diff = import_data(args.differential)

## Import contents of gene index
annotation = import_data(args.index)

for record in annotation:
    index[record["Id"]] = {"type": record["Type"], "name": record["Name"], "chr": record["Chr"], "start": record["Start"], "end": record["End"], "strand": record["Strand"]}

for record in diff:
    update_record = {}
    complete = {}
    keys = list(record.keys())
    if "seqnames" in keys:
        update_record = sep.join([
            record["geneId"],
            args.target,
            index[record["geneId"]]["name"],
            index[record["geneId"]]["type"],
            record["seqnames"],
            record["start"],
            record["end"],
            record["Strand"],
            record["Length"],
            record["baseMean"],
            record["log2FoldChange"],
            record["lfcSE"],
            record["stat"],
            record["pvalue"],
            record["padj"],
            record["geneStart"],
            record["geneEnd"],
            record["geneLength"],
            record["geneStrand"],
            record["Geneid"],
            record["distanceToTSS"],
            record["annotation"],
            record["flank_geneIds"],
            record["flank_gene_distances"],
            "\n"
        ])
        alternative = record["flank_geneIds"].split(";")
        for alt in alternative:
            if len(alternative) == 1:
                alt = record["geneId"]
            
            if alt == record["geneId"]:
                id = "primary"
            else:
                id = "secondary"

            complete = sep.join([
                alt,
                args.target,
                index[alt]["name"],
                index[alt]["type"],
                record["seqnames"],
                record["start"],
                record["end"],
                record["Strand"],
                record["Length"],
                record["baseMean"],
                record["log2FoldChange"],
                record["lfcSE"],
                record["stat"],
                record["pvalue"],
                record["padj"],
                index[alt]["start"],
                index[alt]["end"],
                f"{int(index[alt]["end"]) - int(index[alt]["start"])}",
                index[alt]["strand"],
                record["Geneid"],
                f"{int(record["start"]) - int(index[alt]["start"])}",
                id,
                "\n"
            ])
            all_corrected_ids.append(complete)
    else:
        update_record = sep.join([
            record["Geneid"],
            args.target,
            index[record["Geneid"]]["name"],
            index[record["Geneid"]]["type"],
            record["Chr"],
            record["Start"],
            record["End"],
            record["Strand"],
            record["Length"],
            record["baseMean"],
            record["log2FoldChange"],
            record["lfcSE"],
            record["stat"],
            record["pvalue"],
            record["padj"],
            record["Start"],
            record["End"],
            record["Length"],
            "-",
            "-",
            "-",
            "-",
            "-\n"
        ])

        complete = sep.join([
            record["Geneid"],
            args.target,
            index[record["Geneid"]]["name"],
            index[record["Geneid"]]["type"],
            record["Chr"],
            record["Start"],
            record["End"],
            record["Strand"],
            record["Length"],
            record["baseMean"],
            record["log2FoldChange"],
            record["lfcSE"],
            record["stat"],
            record["pvalue"],
            record["padj"],
            record["Start"],
            record["End"],
            record["Length"],
            "-",
            "-\n"
        ])
        all_corrected_ids.append(complete)
        
    corrected.append(update_record)

with open(os.path.join(args.outdir,f"{args.prefix}_primary.tsv"), "w") as f:
    f.writelines(corrected)

with open(os.path.join(args.outdir,f"{args.prefix}_all.tsv"), "w") as f:
    f.writelines(all_corrected_ids)