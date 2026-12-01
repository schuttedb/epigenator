#!/usr/bin/env python

import argparse
import csv
import pyranges1 as pr

################################################
################################################
## PARSE ARGUMENTS
################################################
################################################

Description = "Combine multiple peak files (format: bed) to create a consensus peak file"
Epilog = "Example usage: python create_consensus_peak_file.py <ANNOTATION_FILES> --outdir <OUTDIR> --id <ID> --distance <DISTANCE>"

parser = argparse.ArgumentParser(description=Description, epilog=Epilog)

##Required parameters
parser.add_argument("samplesheet", help="CSV file containing peak files and meta data.")
parser.add_argument("-o","--outdir", help="Full path to output directory.")
parser.add_argument("-i", "--id", help="Unique ID that will be used as prefix to the newly created 'saf' file.")
parser.add_argument("-d", "--distance", type=int, help="Number of base pairs that may separate two peaks, while still considering the peaks to overlap.")
args = parser.parse_args()

################################################
################################################
## MAIN FUNCTION
################################################
################################################

# Initiate global parameters
record_dict = {}
peak_list = []

# Read data from samplesheet
with open(args.samplesheet) as csv_file:
          records = list(csv.DictReader(csv_file))

# Group replicates together
for record in records:
        condition = record["condition"]
        group = record["group"]
        file = record["files"]
        if condition in record_dict:
                if group in record_dict[condition]:
                        record_dict[condition][group].append(file)
                else:
                        record_dict[condition][group] = [file]
        else:
                record_dict[condition] = {group: [file]}

for condition in list(record_dict.keys()):
        for group in list(record_dict[condition].keys()):
                prs_list = [pr.read_bed(f) for f in record_dict[condition][group]]
                merged_list = [x.merge_overlaps(slack=args.distance) for x in prs_list]
                unfiltered = []
                for x in merged_list:
                        overlaps = x
                        for y in merged_list:
                                overlaps = overlaps.count_overlaps(y, strand_behavior = "ignore")
                                overlaps = overlaps[overlaps["Count"] >= 1]
                                del overlaps["Count"]
                        unfiltered.append(overlaps)
                merge = pr.concat(unfiltered)
                peak_list.append(merge)

data = pr.concat(peak_list)

data = data.merge_overlaps(slack=args.distance)

data["Strand"] = "."

data= data.rename(columns={"Chromosome" : "Chr"})

npeaks = len(data)
peak_ids = []

for x in range(npeaks):
    peak_ids.append(f"peak_{x}")

data.insert(0, "GeneID", peak_ids)

data.to_csv(f"{args.id}_consensus_peakset.saf", sep="\t", index=False)