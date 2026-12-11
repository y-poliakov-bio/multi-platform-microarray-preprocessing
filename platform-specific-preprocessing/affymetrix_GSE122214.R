#!/usr/bin/env Rscript
# Affymetrix GSE122214 (GPL570) -> gene-level matrix identical to reference-data/GSE122214.tsv
# 1. RMA with the Brainarray Entrez CDF on ALL CEL files of the series (excluded samples too)
# 2. protein-coding genes only, then the samples with should_be_processed == TRUE

library(yaml)
library(affy)
library(AnnotationDbi)
library(org.Hs.eg.db)

dataset_id <- "GSE122214"
platform_folder_name <- "affymetrix"

config <- yaml::read_yaml("config.yaml")
phenodata_file <- config$paths$phenodata_file

raw_folder <- file.path(config$paths$extracted_raw_folder, platform_folder_name, dataset_id)
results_folder <- config$paths$results_folder
dir.create(results_folder, recursive = TRUE, showWarnings = FALSE)

phenodata <- utils::read.delim(phenodata_file, sep = "\t", header = TRUE, stringsAsFactors = FALSE, check.names = FALSE)
dataset_phenodata <- phenodata[phenodata$dataset_id == dataset_id, , drop = FALSE]
included_sample_ids <- dataset_phenodata$sample_id[dataset_phenodata$should_be_processed == TRUE]

# Brainarray Entrez CDF 1.87.1, shipped in platform-specific-preprocessing/affymetrix_cdfs
entrez_cdf_package_name <- "hgu133plus2hsentrezgcdf"
entrez_cdf_name <- "hgu133plus2hsentrezg"
entrez_cdf_package_path <- file.path("platform-specific-preprocessing", "affymetrix_cdfs", entrez_cdf_package_name)
entrez_cdf_package_is_installed <- requireNamespace(entrez_cdf_package_name, quietly = TRUE)
if (!entrez_cdf_package_is_installed || as.character(utils::packageVersion(entrez_cdf_package_name)) != "1.87.1") {
  utils::install.packages(entrez_cdf_package_path, repos = NULL, type = "source")
}
library(entrez_cdf_package_name, character.only = TRUE)

# 1. RMA over all CEL files of the series
cel_files <- sort(list.files(raw_folder, pattern = "GSM.*\\.[cC][eE][lL]$", full.names = TRUE))
cel_sample_ids <- regmatches(basename(cel_files), regexpr("GSM[0-9]+", basename(cel_files)))
message(dataset_id, ": RMA on ", length(cel_files), " CEL files")
affy_batch <- affy::ReadAffy(filenames = cel_files, sampleNames = cel_sample_ids, cdfname = entrez_cdf_name)
rma_matrix <- Biobase::exprs(affy::rma(affy_batch))
rownames(rma_matrix) <- sub("_at$", "", rownames(rma_matrix))

# 2. Protein-coding genes (org.Hs.eg.db GENETYPE)
gene_types <- AnnotationDbi::select(org.Hs.eg.db, keys(org.Hs.eg.db, keytype = "ENTREZID"), "GENETYPE", "ENTREZID")
protein_coding_genes <- gene_types$ENTREZID[gene_types$GENETYPE %in% "protein-coding"]
gene_matrix <- rma_matrix[rownames(rma_matrix) %in% protein_coding_genes, ]

# 3. Included samples only
gene_matrix <- gene_matrix[, included_sample_ids]

utils::write.table(gene_matrix, file = file.path(results_folder, paste0(dataset_id, "_preprocessed_gene-level_matrix.tsv")), sep = "\t", quote = FALSE, row.names = TRUE)
message(dataset_id, ": ", nrow(gene_matrix), " genes x ", ncol(gene_matrix), " samples written to ", results_folder)
