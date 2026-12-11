#!/usr/bin/env Rscript
# ABI GSE28551 (GPL2986) -> gene-level matrix identical to reference-data/GSE28551.tsv

library(yaml)
library(limma)
library(AnnotationDbi)
library(org.Hs.eg.db)

dataset_id <- "GSE28551"
platform_id <- "GPL2986"
platform_folder_name <- "abi"

config <- yaml::read_yaml("config.yaml")
phenodata_file <- config$paths$phenodata_file

raw_folder <- file.path(config$paths$extracted_raw_folder, platform_folder_name, dataset_id)
results_folder <- config$paths$results_folder
dir.create(results_folder, recursive = TRUE, showWarnings = FALSE)

phenodata <- utils::read.delim(phenodata_file, sep = "\t", header = TRUE, stringsAsFactors = FALSE, check.names = FALSE)
dataset_phenodata <- phenodata[phenodata$dataset_id == dataset_id, , drop = FALSE]
included_sample_ids <- dataset_phenodata$sample_id[dataset_phenodata$should_be_processed == TRUE]

# 1. All 37 arrays, regular probes only
abi_files <- sort(list.files(raw_folder, pattern = "^GSM.*\\.txt$", full.names = TRUE))
message(dataset_id, ": reading ", length(abi_files), " ABI files")
abi_tables <- lapply(abi_files, function(abi_file) utils::read.delim(abi_file, quote = "", stringsAsFactors = FALSE))
abi_sample_ids <- sub("\\.txt$", "", basename(abi_files))
is_probe <- abi_tables[[1]]$Probe_Type == "probe"
probe_ids <- as.character(abi_tables[[1]]$Probe_ID[is_probe])
signal_matrix <- sapply(abi_tables, function(abi_table) abi_table$Signal[is_probe])
signal_to_noise_matrix <- sapply(abi_tables, function(abi_table) abi_table$S_N[is_probe])
colnames(signal_matrix) <- abi_sample_ids
colnames(signal_to_noise_matrix) <- abi_sample_ids

# 2. Probe filter: S/N >= 3 in more than half of the arrays
probe_is_detected <- rowSums(signal_to_noise_matrix >= 3) > ncol(signal_to_noise_matrix) / 2
signal_matrix <- signal_matrix[probe_is_detected, ]
probe_ids <- probe_ids[probe_is_detected]

# 3. log2 + quantile normalization over all arrays (every detected probe has a positive Signal)
normalized_matrix <- normalizeBetweenArrays(log2(signal_matrix), method = "quantile")

# 4. Probe -> Entrez from GPL2986.annot; probes annotated to several genes ("a///b") are dropped
annotation_lines <- readLines(file.path(raw_folder, paste0(platform_id, ".annot")))
table_start <- grep("^!platform_table_begin", annotation_lines)
table_end <- grep("^!platform_table_end", annotation_lines)
annotation_table <- utils::read.delim(text = paste(annotation_lines[(table_start + 1):(table_end - 1)], collapse = "\n"), quote = "", stringsAsFactors = FALSE, check.names = FALSE)
entrez_ids <- trimws(annotation_table[["Gene ID"]][match(probe_ids, as.character(annotation_table$ID))])
has_single_entrez <- grepl("^[0-9]+$", entrez_ids)
normalized_matrix <- normalized_matrix[has_single_entrez, ]
entrez_ids <- entrez_ids[has_single_entrez]

# One probe per gene: highest mean over all normalized arrays
probe_order <- order(entrez_ids, -rowMeans(normalized_matrix))
normalized_matrix <- normalized_matrix[probe_order, ]
entrez_ids <- entrez_ids[probe_order]
gene_matrix <- normalized_matrix[!duplicated(entrez_ids), ]
rownames(gene_matrix) <- entrez_ids[!duplicated(entrez_ids)]

# 5. Protein-coding genes (org.Hs.eg.db GENETYPE), then the included samples
gene_types <- AnnotationDbi::select(org.Hs.eg.db, keys(org.Hs.eg.db, keytype = "ENTREZID"), "GENETYPE", "ENTREZID")
protein_coding_genes <- gene_types$ENTREZID[gene_types$GENETYPE %in% "protein-coding"]
gene_matrix <- gene_matrix[rownames(gene_matrix) %in% protein_coding_genes, included_sample_ids]

utils::write.table(gene_matrix, file = file.path(results_folder, paste0(dataset_id, "_preprocessed_gene-level_matrix.tsv")), sep = "\t", quote = FALSE, row.names = TRUE)
message(dataset_id, ": ", nrow(gene_matrix), " genes x ", ncol(gene_matrix), " samples written to ", results_folder)
