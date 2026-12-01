#!/usr/bin/env Rscript

################################################
################################################
## Load libraries
################################################
################################################
library("txdbmaker")
library("optparse")

rm(list = ls())
gc()

################################################
################################################
## PARSE ARGUMENTS
################################################
################################################
option_list <- list(
    make_option(c("-a", "--annotation"), type="character", help="Annotation file path"),
    make_option(c("-o", "--outdir"), type="character", help="Output directory")
)

opt_parser <- OptionParser(option_list=option_list)
opt <- parse_args(opt_parser)

################################################
################################################
## Main function
################################################
################################################
txdb <- makeTxDbFromGFF(file=opt$annotation)
saveDb(txdb, file.path(opt$outdir, "txdb.sqlite"))

rm(txdb)
gc()