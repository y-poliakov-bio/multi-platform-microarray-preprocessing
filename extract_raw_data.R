#!/usr/bin/env Rscript
# Extract the archived raw GEO files of every dataset (run from the project root):
#   data/raw/<platform>/<dataset>.tar.xz -> data/extracted/<platform>/<dataset>/
# Each archive holds the raw GEO supplementary files of the series and, for the probe-level platforms,
# the GEO platform annotation file (GPL*.annot) used to map probes to Entrez genes.

library(yaml)

config <- yaml::read_yaml("config.yaml")
raw_archives_folder <- config$paths$raw_archives_folder
extracted_raw_folder <- config$paths$extracted_raw_folder

message("Extracting GSE9984 (Affymetrix, 12 CEL files)")
utils::untar(file.path(raw_archives_folder, "affymetrix", "GSE9984.tar.xz"), exdir = file.path(extracted_raw_folder, "affymetrix", "GSE9984"), tar = "internal")

message("Extracting GSE122214 (Affymetrix, 8 CEL files)")
utils::untar(file.path(raw_archives_folder, "affymetrix", "GSE122214.tar.xz"), exdir = file.path(extracted_raw_folder, "affymetrix", "GSE122214"), tar = "internal")

message("Extracting GSE37901 (Affymetrix, 4 CEL files)")
utils::untar(file.path(raw_archives_folder, "affymetrix", "GSE37901.tar.xz"), exdir = file.path(extracted_raw_folder, "affymetrix", "GSE37901"), tar = "internal")

message("Extracting GSE100051 (Illumina, non-normalized table + GPL10558.annot)")
utils::untar(file.path(raw_archives_folder, "illumina", "GSE100051.tar.xz"), exdir = file.path(extracted_raw_folder, "illumina", "GSE100051"), tar = "internal")

message("Extracting GSE28551 (ABI, 37 TXT files + GPL2986.annot)")
utils::untar(file.path(raw_archives_folder, "abi", "GSE28551.tar.xz"), exdir = file.path(extracted_raw_folder, "abi", "GSE28551"), tar = "internal")

message("Extracting GSE93520 (Agilent, 44 TXT files + GPL6480.annot)")
utils::untar(file.path(raw_archives_folder, "agilent", "GSE93520.tar.xz"), exdir = file.path(extracted_raw_folder, "agilent", "GSE93520"), tar = "internal")
