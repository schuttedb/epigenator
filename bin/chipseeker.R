#!/usr/bin/env Rscript


################################################
################################################
## Load libraries
################################################
################################################
library("ChIPseeker")
library("GenomicFeatures")
library("GenomicRanges")
library("GenomeInfoDb")
library("optparse")
library("ggupset")
library("ggimage")

rm(list = ls())
gc()

################################################
################################################
## Subfuntions
################################################
################################################
save_graphs <- function(expr,name){
    if (opt$format == "png") {
        png(file=name)
    } else if (opt$format == "svg") {
        svg(file=name)
    } else {
        pdf(file=name)
    }
    print(expr)
    dev.off()
}

################################################
################################################
## PARSE ARGUMENTS
################################################
################################################
option_list <- list(
    make_option(c("-d", "--diffpeaks"), type="character", help="Comma-separated list of differential peak files"),
    make_option(c("-a", "--annotation"), type="character", help="TXDB object"),
    make_option(c("-g", "--graphs"), type="character", help="TXDB object"),
    make_option(c("-f", "--format"), type="character", help="Output format for graphs (pdf, png, svg)"),
    make_option(c("-p", "--prefix"), type="character", help="Prefix that should be added to each output file name."),
    make_option(c("-o", "--outdir"), type="character", help="Output directory")
)

opt_parser <- OptionParser(option_list=option_list)
opt <- parse_args(opt_parser)

################################################
################################################
## Main function
################################################
################################################
txdb <- loadDb(opt$annotation)

peaks_df <- read.csv(opt$diffpeaks, header = TRUE, sep = ",")

peaks_gr <- GRanges(
    seqnames = peaks_df$Chr,
    ranges = IRanges(start = peaks_df$Start, end = peaks_df$End),
    Geneid = peaks_df$Geneid,
    baseMean = peaks_df$baseMean,
    log2FoldChange = peaks_df$log2FoldChange,
    lfcSE = peaks_df$lfcSE,
    stat = peaks_df$stat,
    pvalue = peaks_df$pvalue,
    padj = peaks_df$padj,
    Strand = peaks_df$Strand,
    Length = peaks_df$Length
)

peaks_gr <- keepStandardChromosomes(peaks_gr, pruning.mode = "coarse")
seqlevelsStyle(peaks_gr) <- seqlevelsStyle(txdb)

annotated_peaks <- annotatePeak(
    peak       = peaks_gr, 
    TxDb       = txdb, 
    tssRegion  = c(-3000, 3000), 
    verbose    = FALSE,
    addFlankGeneInfo = TRUE,
    level = "gene",
    overlap = "all"
)

if (opt$graphs == "true"){
    save_graphs(plotAnnoPie(annotated_peaks), paste(opt$prefix, "_pie.", opt$format, sep=""))
    save_graphs(upsetplot(annotated_peaks), paste(opt$prefix, "_upsetplot.", opt$format, sep=""))
    save_graphs(plotDistToTSS(annotated_peaks, title="Distribution of protein peak location relative to TSS"), paste(opt$prefix, "_distplot.", opt$format, sep=""))
}

write.csv(as.data.frame(annotated_peaks), file = paste(opt$prefix, "_annotated.csv", sep=""), row.names = FALSE)

