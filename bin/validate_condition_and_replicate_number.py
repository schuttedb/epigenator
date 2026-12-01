#!/usr/bin/env python

import argparse
import csv
import os

################################################
################################################
## PARSE ARGUMENTS
################################################
################################################

Description = "Annalyse input sample sheet to validate the number of conditions per target and the number of replicates per condition."
Epilog = "Example usage: validate_number_of_sample_replicates.py <SAMPLE_SHEET> --outdir <OUTDIR>"

parser = argparse.ArgumentParser(description=Description, epilog=Epilog)

##Required parameters
parser.add_argument("samplesheet", help="CSV file containing paths to input data files along with meta data.")
parser.add_argument("-o","--outdir", help="Full path to output directory.")
args = parser.parse_args()

################################################
################################################
## MAIN FUNCTION
################################################
################################################

## Initiate global parameters
error_log = ["The following errors were found in the sample sheet:"]
method_list =[]
target_dict = {}
error_count = 0

## Read contents from samplesheet
with open(args.samplesheet) as csv_file:
        records = list(csv.DictReader(csv_file))

## Create sample dictionary {target_1:[{condition_1:[replicate_1, replicate_2]}, {condition_2:[replicate_1, replicate_2]}]}
for record in records:
    if record["method"] in ["cutandrun", "cutandtag", "chipseq"]:
        method_list.append(record["method"])
    if not record["target"] in list(target_dict.keys()):
        target_dict[record["target"]] = {record["condition"]: [record["replicate"]]}
    else:
        if not record["condition"] in list(target_dict[record["target"]].keys()):
            target_dict[record["target"]][record["condition"]] = [record["replicate"]]
        else:
            target_dict[record["target"]][record["condition"]].append(record["replicate"])

##Validate number of methods used to generate Protein-DNA Interaction data
n_methods = len(list(set(method_list)))
if n_methods > 1:
    error_count+=1
    error_log.append(f"{error_count}) {n_methods} methods was used to generate the Protein-DNA interaction data. Only one of the following methods may be used: either `cutandrun` or `cutandtag` or `chipseq`")            

## Validate number of conditions per sample and number of replicates per condition   
for target in list(target_dict.keys()):
    if target.lower() == "control":
        pass
    else:
        if len(list(target_dict[target].keys()))<2:
            error_count+=1
            error_log.append(f"{error_count}) Not enough conditions was found for target: {target}. At least two conditions per target are required.")            

        for condition in list(target_dict[target].keys()):
            n_replicates = len(list(set(target_dict[target][condition])))
            if n_replicates < 2:
                error_count+=1
                error_log.append(f"{error_count}) Not enough replicates was found for target: {target}; condition: {condition}. At least two replicates per condition are required. Three or more replicates per condition are preferred.")

## Write error messages to log file
with open(os.path.join(args.outdir,"Samplesheet_log.csv"), "w") as f:
    if error_log == ["The following errors were found in the sample sheet:"]:
        pass
    else:
        error = "\n".join(error_log)
        f.writelines(error)