#!/usr/bin/env python

import argparse
import csv

import numpy as np
import seaborn as sns
from matplotlib import pyplot as plt
from pandas import DataFrame, concat
from pydeseq2.dds import DeseqDataSet
from pydeseq2.default_inference import DefaultInference
from pydeseq2.ds import DeseqStats
from sklearn.decomposition import PCA

################################################
################################################
## PARSE ARGUMENTS
################################################
################################################

Description = "Perform differential analysis"
Epilog = "Example usage: pydeseq2.py <SAMPLESHEET> --normalisation <NORMALISATION> --graphs <True/False> --context <CONTEXT> --style <STYLE> --alpha <ALPHA> --height <HEIGHT> --width <WIDTH> --unit <UNIT> --format <FORMAT> --threads <THREADS> --outdir <OUTDIR>"

parser = argparse.ArgumentParser(description=Description, epilog=Epilog)

##Required parameters
parser.add_argument("samplesheet", help="Samplesheet containing meta data and paths to FeatureCounts.tsv files.")
parser.add_argument("-p", "--prefix", help="Prefix that should be added to each output file name.")
parser.add_argument("-n", "--normalisation", choices=["spike-in", "total", "peaks", "background", "mr"], help="Method that should be used for normalisation")
parser.add_argument("-g", "--graphs", help="Whether to generate graphs from the differential results")
parser.add_argument("-c", "--context", choices=["notebook", "talk", "paper", "poster"], help="Context for seaborn plots")
parser.add_argument("-s", "--style", choices=["white", "dark", "whitegrid", "darkgrid", "ticks"], help="Style for seaborn plots")
parser.add_argument("-a", "--alpha", type=float, help="Significance threshold for differential expression")
parser.add_argument("-y", "--height", type=int, help="Height of generated graphs.")
parser.add_argument("-x", "--width", type=int, help="Width of generated graphs.")
parser.add_argument("-u", "--unit", type=str, choices=["cm", "in", "px"], help="Unit of measurement for graph dimensions.")
parser.add_argument("-f", "--format", type=str, choices=["pdf", "png", "svg"], help="File format to save generated graphs.")
parser.add_argument("-t", "--threads", type=int, help="Number of threads to use for differential analysis.")
parser.add_argument("-o","--outdir", help="Full path to output directory.")
args = parser.parse_args()

################################################
################################################
## SUBFUNCTIONS
################################################
################################################

## Read FeatureCounts.tsv
def import_data(file):
     with open(file) as f:
          file_content = f.read()
          return file_content.split("\n")

## Load gene counts from FeatureCounts.tsv
def load_genes(file):
     data = import_data(file)[2:-1]
     gene_dict = {}
     gene_metadata = {}
     for line in data:
          record = line.split("\t")
          gene_dict[record[0]] = int(record[6])
          gene_metadata[record[0]] = {"Chr":record[1], "Start":record[2], "End":record[3], "Strand":record[4], "Length":record[5]}
     return [gene_dict, gene_metadata]

#Extract normalised countdata for significant genes for specific samples
def extract_norm_count_data(data, genes, samples):
    extracted = data.loc[samples, genes]
    return DataFrame(extracted.to_numpy().ravel().tolist())

#Create PCA plots
def pca_plot(counts, meta, name):
     if multifactorial:
          style = "group"
     else:
          style = "condition"

     plt.figure(figsize=(args.width, args.height, args.unit), dpi=300)
     pca = PCA(n_components=2)
     pca_features = pca.fit_transform(counts)
     pca_df = DataFrame(data=pca_features, columns=["PC1", "PC2"], index=counts.index)
     pca_df = pca_df.merge(meta, left_index=True, right_index=True)
     sns.set_style(args.style)
     sns.set_context(args.context)
     sns.scatterplot(
          data=pca_df, 
          x="PC1", 
          y="PC2", 
          hue="condition",
          style=style,
          s=100
     )
     var_explained = pca.explained_variance_ratio_ * 100
     plt.tight_layout(rect = [0.1, 0.1, 0.9, 0.9])
     plt.xlabel(f"PC1 ({var_explained[0]:.2f}% Variance)")
     plt.ylabel(f"PC2 ({var_explained[1]:.2f}% Variance)")
     plt.title("PCA Plot of VST-Normalised Counts")
     plt.legend(bbox_to_anchor=(1.05, 1), loc="upper left")
     plt.tight_layout()
     plt.savefig(f"{name}.{args.format}")
     plt.close()

#Create gene expression heatmaps
def gene_expression_heatmap(counts, name):
     transposed_counts = counts.T
     plt.figure(figsize=(args.width, args.height, args.unit), dpi=300)
     sns.set_style(args.style)
     sns.set_context(args.context)
     g = sns.clustermap(transposed_counts, cmap="viridis", row_cluster=True, col_cluster=True)
     g.ax_heatmap.set_yticklabels([])
     g.ax_heatmap.set_yticks([])
     g.ax_heatmap.set_ylabel("")
     plt.tight_layout(rect = [0.1, 0.1, 0.9, 0.9])
     plt.savefig(f"{name}.{args.format}")
     plt.close()

#Create correlation heatmaps
def correlation_heatmap(counts, name):
     transposed_counts = counts.T
     corr_matrix= transposed_counts.corr(method="pearson")
     plt.figure(figsize=(args.width, args.height, args.unit), dpi=300)
     sns.set_style(args.style)
     sns.set_context(args.context)
     sns.clustermap(corr_matrix, standard_scale=0, cmap="viridis")
     plt.tight_layout(rect = [0.1, 0.1, 0.9, 0.9])
     plt.savefig(f"{name}.{args.format}")
     plt.close()

################################################
################################################
## MAIN FUNCTION
################################################
################################################

## Initiate global parameters
metadata = {}
counts = {}
norm = {}
conditions = []
condition_pairs = []
empty_files = ["There are less than 3 significant genes/peaks for the following comparisons:\n","\n"]

## Read contents from samplesheet
with open(args.samplesheet) as csv_file:
          records = list(csv.DictReader(csv_file))
        
## Create metadata and counts dictionaries from samplesheet
for record in records:
     if record["group"] != "false":
          metadata[record["id"]] = {"condition":record["condition"], "group":record["group"]}
          multifactorial = True
     else:
          metadata[record["id"]] = {"condition":record["condition"]}
          multifactorial = False

     norm[record["id"]] = {"spike_in_count":float(record["spike_in_counts"]), "total_counts":float(record["counts"])}
     conditions.append(record["condition"])
     genes = load_genes(record["files"])
     counts[record["id"]] = genes[0]
     gene_metadata = genes[1]

## Create list of unique condition pairs for differential analysis
unique_conditions = sorted(set(conditions))

for i in range(len(unique_conditions)):
     for j in range(i+1, len(unique_conditions)):
          condition_pairs.append([unique_conditions[i], unique_conditions[j]])

## Create pandas DataFrames from metadata normalisation data and counts dictionaries
metadata_df = DataFrame(metadata).T
norm_df = DataFrame(norm).T
counts_df = DataFrame(counts).T
gene_metadata_df = DataFrame(gene_metadata).T

## Sort DataFrames
counts_df = counts_df.sort_index(axis=0).sort_index(axis=1)
metadata_df = metadata_df.sort_index(axis=0)

## Calculate normalisation scale factors
norm_df["peaks"] = counts_df.sum(axis=1)
norm_df["background"] = norm_df["total_counts"] - norm_df["peaks"]
median = norm_df.median(axis=0)

scale_factors_df = DataFrame(index=norm_df.index)
scale_factors_df["spike-in"] = norm_df["spike_in_count"] / median["spike_in_count"]
scale_factors_df["total"] = norm_df["total_counts"] / median["total_counts"]
scale_factors_df["peaks"] = norm_df["peaks"] / median["peaks"]
scale_factors_df["background"] = norm_df["background"] / median["background"] 


## Filter out samples with missing condition information and genes with low counts
samples_to_keep = ~metadata_df.condition.isna()
counts_df = counts_df.loc[samples_to_keep]
metadata_df = metadata_df.loc[samples_to_keep]
norm_df = norm_df.loc[samples_to_keep]

genes_to_keep = counts_df.columns[counts_df.sum(axis=0) >= 10]
counts_df = counts_df[genes_to_keep]

##Determine whether to perform single or multi factor analysis
if multifactorial:
     experimental_design = "~condition + group"
else:
     experimental_design = "~condition"

## Create DESeq2 object and perform differential analysis
inference = DefaultInference(n_cpus=args.threads)
dds = DeseqDataSet(counts=counts_df, metadata=metadata_df, design= experimental_design, refit_cooks=True, inference=inference)
dds.fit_size_factors()

scale_factors_df["mr"] = dds.obs["size_factors"]
dds.obs["size_factors"] = scale_factors_df[args.normalisation]

dds.fit_genewise_dispersions()
dds.fit_dispersion_trend()
dds.fit_dispersion_prior()
dds.fit_MAP_dispersions()
dds.fit_LFC()
dds.calculate_cooks()
if dds.refit_cooks:
     dds.refit()

if args.graphs == "true":
     vst_dds = dds
     vst_dds.vst()
     vst_counts = DataFrame(vst_dds.layers["vst_counts"], index=dds.obs_names, columns=vst_dds.var_names)

for pair in condition_pairs:
     ds = DeseqStats(dds, contrast=["condition", pair[1], pair[0]], inference=inference)
     ds.summary()

     background_genes = ds.results_df
     significant_genes = ds.results_df[ds.results_df["padj"]<args.alpha]
     merged_df = significant_genes.merge(gene_metadata_df, left_index=True, right_index=True)
     merged_df.index.name = "Geneid"

     merged_background_df = background_genes.merge(gene_metadata_df, left_index=True, right_index=True)
     merged_background_df.index.name = "Geneid"

     is_sig = significant_genes.index
     if len(list(is_sig)) >= 3:
          merged_df.to_csv(f"{pair[1]}_vs_{pair[0]}.{args.prefix}.significant.csv")
          merged_background_df.to_csv(f"{pair[1]}_vs_{pair[0]}.{args.prefix}.background.csv")

          if args.graphs == "true":

               #Create MA plots
               plt.figure(figsize=(args.width, args.height, args.unit), dpi=300)
               ds.plot_MA(s=20)
               sns.set_style(args.style)
               sns.set_context(args.context)
               plt.tight_layout(rect = [0.1, 0.1, 0.9, 0.9])
               plt.gcf().set_figheight(8) 
               plt.title(f"{pair[1]} vs {pair[0]}")
               plt.savefig(f"{args.prefix}_{pair[1]}_vs_{pair[0]}_MA_PLOT.{args.format}")
               plt.close()

               #Create Box plots
               is_up = significant_genes[significant_genes["log2FoldChange"] > 0].index
               is_down = significant_genes[significant_genes["log2FoldChange"] < 0].index
               control_samples = metadata_df[metadata_df["condition"] == pair[0]].index
               test_samples = metadata_df[metadata_df["condition"] == pair[1]].index

               df_sig_test = extract_norm_count_data(vst_counts, is_sig, test_samples)
               df_sig_control = extract_norm_count_data(vst_counts, is_sig, control_samples)
               df_up_test = extract_norm_count_data(vst_counts, is_up, test_samples)
               df_up_control = extract_norm_count_data(vst_counts, is_up, control_samples)
               df_down_test = extract_norm_count_data(vst_counts, is_down, test_samples)
               df_down_control = extract_norm_count_data(vst_counts, is_down, control_samples)

               boxplot_dict = {pair[1]:df_sig_test, pair[0]:df_sig_control, f"{pair[1]} +":df_up_test, f"{pair[0]} +":df_up_control, f"{pair[1]} -":df_down_test, f"{pair[0]} -":df_down_control}
               boxplot_data = concat(boxplot_dict.values(), axis=1, keys=boxplot_dict.keys())
               boxplot_data.columns = boxplot_data.columns.get_level_values(0)

               tab ="\t"

               plt.figure(figsize=(args.width, args.height, args.unit), dpi=300)
               sns.set_style(args.style)
               sns.set_context(args.context)

               ax = boxplot_data.plot.box(showfliers=True, flierprops={"marker": "o", "color": "red", "alpha": 0.5}, medianprops={"color": "black"}, patch_artist=True, notch=True, title=f"{pair[1]} vs {pair[0]}", ylabel = "log2 normalised counts", xlabel=f"+ Increased expression in {pair[1]} \n- Increased expression in {pair[0]}")
               colour1 = "blue"
               colour2 = "orange"

               for i, patch in enumerate(ax.patches):
                    if i % 2 == 0:
                         patch.set_facecolor(colour1)
                    else:
                         patch.set_facecolor(colour2)

               plt.tight_layout(rect = [0.1, 0.1, 0.9, 0.9])
               plt.savefig(f"{args.prefix}_{pair[1]}_vs_{pair[0]}_Boxplot.{args.format}")
               plt.close()

               #Create Volcano plots
               plt.figure(figsize=(args.width, args.height, args.unit), dpi=300)
               sns.set_style(args.style)
               sns.set_context(args.context)
               ds.results_df["-log10(padj)"] = -np.log10(ds.results_df["padj"])
               sns.scatterplot(data=ds.results_df, x="log2FoldChange", y="-log10(padj)", alpha=0.5)
               sns.scatterplot(data=ds.results_df.loc[is_sig], x="log2FoldChange", y="-log10(padj)", color="red")
               plt.tight_layout(rect = [0.1, 0.1, 0.9, 0.9])
               plt.title(f"{pair[1]} vs {pair[0]}")
               plt.xlabel("Log2 Fold Change")
               plt.ylabel("-Log10 Adjusted P-value")
               plt.axhline(-np.log10(args.alpha), color="black", linestyle="--")
               plt.savefig(f"{args.prefix}_{pair[1]}_vs_{pair[0]}_Volcano_plot.{args.format}")
               plt.close()

               #Create PCA plots
               subsample = control_samples.append(test_samples)
               extracted = vst_counts.loc[subsample, is_sig]
               extracted_meta = metadata_df.loc[subsample]
               pca_plot(extracted, extracted_meta, f"{args.prefix}_{pair[1]}_vs_{pair[0]}_PCA")

               #Create Gene expression heatmaps
               gene_expression_heatmap(extracted, f"{args.prefix}_{pair[1]}_vs_{pair[0]}_Gene_Expression_Heatmap")

               #Create correlation heatmap
               correlation_heatmap(extracted, f"{args.prefix}_{pair[1]}_vs_{pair[0]}_Correlation_Heatmap")
     else:
          empty_files.append(f"{pair[1]}_vs_{pair[0]}\n")
          empty_files.append(f"{merged_df.to_string()}\n\n")

if args.graphs == "true":
     #Create PCA plots
     pca_plot(vst_counts, metadata_df, f"{args.prefix}_PCA_Plot")

     #Create correlation heatmap
     correlation_heatmap(vst_counts, f"{args.prefix}_Correlation_Heatmap")

     #Create heatmap of scaling factors
     sorted_scale_factors_df = scale_factors_df.sort_index(axis=0)
     plt.figure(figsize=(args.width, args.height, args.unit), dpi=300)
     sns.set_style(args.style)
     sns.set_context(args.context)
     sns.heatmap(sorted_scale_factors_df, annot=True, center = 1, cmap="viridis", linewidths=0.5)
     plt.tight_layout(rect = [0.1, 0.2, 0.9, 0.9])
     plt.title(f"Available Normalisation Factors for {args.prefix}")
     plt.xlabel("Normalisation methods", labelpad=15)
     plt.ylabel("Samples", labelpad=20)
     plt.xticks(rotation=90, ha="left")
     plt.savefig(f"{args.prefix}_Available_Norm_Factors.{args.format}")
     plt.close()

with open(f"{args.prefix}_empty_files.txt", "w") as f:
     f.writelines(empty_files)