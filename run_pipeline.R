#!/usr/bin/env Rscript
# Raw data extraction and platform-specific preprocessing.
# Run from the project root:  Rscript run_pipeline.R
# Packages: renv.lock (renv activates itself through .Rprofile; the restore below installs what is missing).
# Output: data/results/<dataset>_preprocessed_gene-level_matrix.tsv

renv::restore(prompt = FALSE)

message("Stage 1: extract the archived raw GEO files")
source("extract_raw_data.R")

message("Stage 2: platform-specific preprocessing")
source("platform-specific-preprocessing/affymetrix_GSE9984.R")
source("platform-specific-preprocessing/affymetrix_GSE122214.R")
source("platform-specific-preprocessing/affymetrix_GSE37901.R")
source("platform-specific-preprocessing/illumina_GSE100051.R")
source("platform-specific-preprocessing/abi_GSE28551.R")
source("platform-specific-preprocessing/agilent_GSE93520.R")

message("Finished: gene-level matrices are in data/results")
