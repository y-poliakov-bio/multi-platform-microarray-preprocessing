#!/usr/bin/env Rscript
# Agilent GSE93520 (GPL6480) -> gene-level matrix identical to reference-data/GSE93520.tsv

library(yaml)
library(limma)
library(AnnotationDbi)
library(org.Hs.eg.db)

dataset_id <- "GSE93520"
platform_id <- "GPL6480"
platform_folder_name <- "agilent"

config <- yaml::read_yaml("config.yaml")
phenodata_file <- config$paths$phenodata_file

raw_folder <- file.path(config$paths$extracted_raw_folder, platform_folder_name, dataset_id)
results_folder <- config$paths$results_folder
dir.create(results_folder, recursive = TRUE, showWarnings = FALSE)

phenodata <- utils::read.delim(phenodata_file, sep = "\t", header = TRUE, stringsAsFactors = FALSE, check.names = FALSE)
dataset_phenodata <- phenodata[phenodata$dataset_id == dataset_id, , drop = FALSE]
included_sample_ids <- dataset_phenodata$sample_id[dataset_phenodata$should_be_processed == TRUE]

# 1. All 44 arrays, green channel gMedianSignal
agilent_files <- sort(list.files(raw_folder, pattern = "^GSM.*\\.txt$", full.names = TRUE))
message(dataset_id, ": reading ", length(agilent_files), " Agilent files")
agilent_data <- read.maimages(agilent_files, source = "agilent.median", green.only = TRUE,
  other.columns = c("gIsWellAboveBG", "gIsFeatNonUnifOL"), verbose = FALSE)
colnames(agilent_data$E) <- sub("_.*$", "", basename(agilent_files))

# 2. Spot filter evaluated in the first array of the series only
is_regular_probe <- agilent_data$genes$ControlType == 0
first_array_well_above_background <- agilent_data$other$gIsWellAboveBG[, 1] == 1
first_array_uniform_feature <- agilent_data$other$gIsFeatNonUnifOL[, 1] == 0
spot_is_kept <- is_regular_probe & first_array_well_above_background & first_array_uniform_feature
signal_matrix <- agilent_data$E[spot_is_kept, ]
probe_names <- agilent_data$genes$ProbeName[spot_is_kept]

# 3. log2 + quantile normalization over all arrays, then replicate spots averaged per probe name
normalized_matrix <- normalizeBetweenArrays(log2(signal_matrix), method = "quantile")
normalized_matrix <- avereps(normalized_matrix, ID = probe_names)

# 4. Probe -> Entrez from GPL6480.annot
annotation_lines <- readLines(file.path(raw_folder, paste0(platform_id, ".annot")))
table_start <- grep("^!platform_table_begin", annotation_lines)
table_end <- grep("^!platform_table_end", annotation_lines)
annotation_table <- utils::read.delim(text = paste(annotation_lines[(table_start + 1):(table_end - 1)], collapse = "\n"), quote = "", stringsAsFactors = FALSE, check.names = FALSE)
entrez_ids <- trimws(annotation_table[["Gene ID"]][match(rownames(normalized_matrix), annotation_table$ID)])
entrez_ids <- sub(" *///.*$", "", entrez_ids)
has_entrez <- grepl("^[0-9]+$", entrez_ids)
normalized_matrix <- normalized_matrix[has_entrez, ]
entrez_ids <- entrez_ids[has_entrez]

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
