#!/usr/bin/env Rscript
# Illumina GSE100051 (GPL10558) -> gene-level matrix identical to reference-data/GSE100051.tsv

library(yaml)
library(limma)
library(AnnotationDbi)
library(org.Hs.eg.db)

dataset_id <- "GSE100051"
platform_id <- "GPL10558"
platform_folder_name <- "illumina"

config <- yaml::read_yaml("config.yaml")
phenodata_file <- config$paths$phenodata_file

raw_folder <- file.path(config$paths$extracted_raw_folder, platform_folder_name, dataset_id)
results_folder <- config$paths$results_folder
dir.create(results_folder, recursive = TRUE, showWarnings = FALSE)

phenodata <- utils::read.delim(phenodata_file, sep = "\t", header = TRUE, stringsAsFactors = FALSE, check.names = FALSE)
dataset_phenodata <- phenodata[phenodata$dataset_id == dataset_id, , drop = FALSE]
all_sample_ids <- dataset_phenodata$sample_id
included_sample_ids <- dataset_phenodata$sample_id[dataset_phenodata$should_be_processed == TRUE]

# Read the non-normalized table: line 1 holds sample labels (one per AVG_Signal / Detection Pval pair), line 2 column names
non_normalized_file <- file.path(raw_folder, paste0(dataset_id, "_non-normalized.txt"))
header_lines <- readLines(non_normalized_file, n = 2L)
sample_header <- strsplit(header_lines[1], "\t", fixed = TRUE)[[1]]
value_header <- strsplit(header_lines[2], "\t", fixed = TRUE)[[1]]
for (i in seq_along(sample_header)) {
  if (i > 1 && !nzchar(sample_header[i])) {
    sample_header[i] <- sample_header[i - 1]
  }
}
illumina_table <- utils::read.delim(non_normalized_file, sep = "\t", header = TRUE, skip = 1, quote = "", stringsAsFactors = FALSE, check.names = FALSE)
value_columns <- which(nzchar(value_header))
illumina_table <- illumina_table[, value_columns]
sample_header <- sample_header[value_columns]
value_header <- value_header[value_columns]
column_names <- value_header
column_names[-1] <- paste(sample_header[-1], value_header[-1], sep = "_")
colnames(illumina_table) <- column_names

# Sample labels of the file follow the phenodata sample order of this series
sample_labels <- unique(sub("_(AVG_Signal|Detection Pval)$", "", column_names[-1]))
sample_id_of_label <- stats::setNames(all_sample_ids[seq_along(sample_labels)], sample_labels)

signal_matrix <- as.matrix(illumina_table[, paste0(sample_labels, "_AVG_Signal")])
detection_matrix <- as.matrix(illumina_table[, paste0(sample_labels, "_Detection Pval")])
mode(signal_matrix) <- "numeric"
mode(detection_matrix) <- "numeric"
colnames(signal_matrix) <- unname(sample_id_of_label[sample_labels])
colnames(detection_matrix) <- unname(sample_id_of_label[sample_labels])
rownames(signal_matrix) <- illumina_table[[1]]
rownames(detection_matrix) <- illumina_table[[1]]

# 1. neqc on all 54 arrays (background from the detection p-values)
raw_elist <- new("EListRaw", list(E = signal_matrix, other = list(Detection = detection_matrix)))
normalized_matrix <- limma::neqc(raw_elist)$E

# 2. Probe filter: detected (p <= 0.05) in every sample of at least one trimester
detected_in_a_whole_trimester <- rep(FALSE, nrow(detection_matrix))
for (trimester in unique(dataset_phenodata$trimester)) {
  trimester_sample_ids <- dataset_phenodata$sample_id[dataset_phenodata$trimester == trimester]
  detected_in_all_trimester_samples <- rowMeans(detection_matrix[, trimester_sample_ids] <= 0.05) == 1
  detected_in_a_whole_trimester <- detected_in_a_whole_trimester | detected_in_all_trimester_samples
}
normalized_matrix <- normalized_matrix[detected_in_a_whole_trimester, ]

# 3. Probe -> Entrez from GPL10558.annot
annotation_lines <- readLines(file.path(raw_folder, paste0(platform_id, ".annot")))
table_start <- grep("^!platform_table_begin", annotation_lines)
table_end <- grep("^!platform_table_end", annotation_lines)
annotation_table <- utils::read.delim(text = paste(annotation_lines[(table_start + 1):(table_end - 1)], collapse = "\n"), quote = "", stringsAsFactors = FALSE, check.names = FALSE, fill = TRUE)
entrez_ids <- trimws(annotation_table[["Gene ID"]][match(rownames(normalized_matrix), trimws(annotation_table$ID))])
has_single_entrez <- grepl("^[0-9]+$", entrez_ids)
normalized_matrix <- normalized_matrix[has_single_entrez, ]
entrez_ids <- entrez_ids[has_single_entrez]

# One probe per gene: highest mean over all 54 normalized arrays
probe_order <- order(entrez_ids, -rowMeans(normalized_matrix))
normalized_matrix <- normalized_matrix[probe_order, ]
entrez_ids <- entrez_ids[probe_order]
gene_matrix <- normalized_matrix[!duplicated(entrez_ids), ]
rownames(gene_matrix) <- entrez_ids[!duplicated(entrez_ids)]

# 4. Protein-coding genes (org.Hs.eg.db GENETYPE), then the included samples
gene_types <- AnnotationDbi::select(org.Hs.eg.db, keys(org.Hs.eg.db, keytype = "ENTREZID"), "GENETYPE", "ENTREZID")
protein_coding_genes <- gene_types$ENTREZID[gene_types$GENETYPE %in% "protein-coding"]
gene_matrix <- gene_matrix[rownames(gene_matrix) %in% protein_coding_genes, included_sample_ids]

utils::write.table(gene_matrix, file = file.path(results_folder, paste0(dataset_id, "_preprocessed_gene-level_matrix.tsv")), sep = "\t", quote = FALSE, row.names = TRUE)
message(dataset_id, ": ", nrow(gene_matrix), " genes x ", ncol(gene_matrix), " samples written to ", results_folder)
