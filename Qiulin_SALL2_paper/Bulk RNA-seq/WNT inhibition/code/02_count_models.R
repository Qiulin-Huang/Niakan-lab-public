# Fit genotype in untreated cells and treatment in paired mutant clones.
# Fractional counts are rounded as in the original models.
options(stringsAsFactors = FALSE, width = 120)
args <- commandArgs(trailingOnly = TRUE)
script_arg <- grep("^--file=", commandArgs(), value = TRUE)
script_file <- normalizePath(sub("^--file=", "", script_arg[[1]]), winslash = "/")
root <- dirname(dirname(script_file))
default_input <- file.path(root, "data")
input_dir <- if (length(args) >= 1) args[[1]] else default_input
output_dir <- if (length(args) >= 2) args[[2]] else root
table_dir <- file.path(output_dir, "tables")
qc_dir <- file.path(output_dir, "qc")
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(qc_dir, recursive = TRUE, showWarnings = FALSE)
suppressPackageStartupMessages(library(DESeq2))

read_matrix <- function(name) {
  x <- as.matrix(read.csv(file.path(input_dir, name), row.names = 1, check.names = FALSE))
  storage.mode(x) <- "numeric"
  stopifnot(!anyDuplicated(rownames(x)), !anyDuplicated(colnames(x)))
  x
}
write_table <- function(x, name) {
  write.csv(x, file.path(table_dir, name), row.names = FALSE, na = "")
}

message("Reading and verifying original count provenance")
merged <- read_matrix("Exp_merged.csv")
filtered_ens <- read_matrix("Exp_merged_filtered.csv")
filtered_symbol <- read_matrix("Exp_merged_filtered_symboled.csv")
stringent <- read_matrix("Exp_merged_filtered_symboled_stringent.csv")
stopifnot(identical(dim(filtered_ens), dim(filtered_symbol)),
          identical(colnames(filtered_ens), colnames(filtered_symbol)))
filled_ens <- filtered_ens
filled_ens[is.na(filled_ens)] <- 0
stopifnot(isTRUE(all.equal(unname(filled_ens), unname(filtered_symbol), tolerance = 1e-10)))
row_i <- match(rownames(stringent), rownames(filtered_symbol))
stopifnot(!anyNA(row_i),
          isTRUE(all.equal(stringent, filtered_symbol[row_i, , drop = FALSE], tolerance = 1e-10)))
ensembl <- rownames(filtered_ens)[row_i]
original <- merged[ensembl, colnames(stringent), drop = FALSE]
stopifnot(identical(rownames(original), ensembl))
missing_exp2 <- apply(is.na(original[, 1:6, drop = FALSE]), 1, any)
missing_exp3 <- apply(is.na(original[, 7:12, drop = FALSE]), 1, any)
has_both <- !missing_exp2 & !missing_exp3
stopifnot(all(is.finite(stringent)), all(stringent >= 0))
annotation <- data.frame(
  symbol = rownames(stringent),
  ensembl = ensembl,
  gene_symbol = sub(" ENSG[0-9]+$", "", rownames(stringent)),
  original_missing_exp2 = missing_exp2,
  original_missing_exp3 = missing_exp3,
  included_count_models = has_both,
  exclusion_reason = ifelse(missing_exp2, "absent from original Exp2 annotation/count table",
                    ifelse(missing_exp3, "absent from original Exp3 annotation/count table", ""))
)
annotation$gene_symbol[annotation$gene_symbol == "nan"] <- annotation$ensembl[annotation$gene_symbol == "nan"]
write_table(annotation, "gene_annotation_and_count_exclusions.csv")

sample_names <- c("F12", "B2", "B11", "B10", "C3", "E11",
                  "B10_DMSO", "C3_DMSO", "E11_DMSO", "B10_XAV", "C3_XAV", "E11_XAV")
stopifnot(identical(colnames(stringent), sample_names))
metadata <- data.frame(
  sample = sample_names,
  line = c("F12", "B2", "B11", "B10", "C3", "E11", rep(c("B10", "C3", "E11"), 2)),
  genotype = c(rep("WT", 3), rep("KO", 9)),
  treatment = c(rep("Untreated", 6), rep("DMSO", 3), rep("XAV", 3)),
  batch = c(rep("Exp2", 6), rep("Exp3", 6)),
  group = c(rep("WT_untreated", 3), rep("KO_untreated", 3), rep("KO_DMSO", 3), rep("KO_XAV", 3)),
  comparison = c(rep("KO_vs_WT", 6), rep("XAV_vs_DMSO_paired", 6)),
  row.names = sample_names
)
write_table(metadata, "sample_design_count_models.csv")

count_fractional <- stringent[has_both, , drop = FALSE]
count_integer <- round(count_fractional)
storage.mode(count_integer) <- "integer"
annotation_fit <- annotation[has_both, , drop = FALSE]

fit_one <- function(columns, design_formula, contrast, filename) {
  info <- metadata[columns, , drop = FALSE]
  info$genotype <- factor(info$genotype, levels = c("WT", "KO"))
  info$treatment <- factor(info$treatment, levels = c("DMSO", "XAV"))
  info$line <- factor(info$line)
  message("Fitting ", filename, " with design ", deparse(design_formula))
  dds <- DESeqDataSetFromMatrix(countData = count_integer[, columns, drop = FALSE],
                                colData = info, design = design_formula)
  dds <- DESeq(dds, quiet = FALSE, parallel = FALSE)
  res <- as.data.frame(results(dds, contrast = contrast, alpha = 0.05))
  stopifnot(identical(rownames(res), annotation_fit$symbol))
  # Include a row for every gene passing both count filters, including explicit exclusions.
  full <- annotation
  for (nm in names(res)) full[[nm]] <- res[match(full$symbol, rownames(res)), nm]
  full$contrast <- paste(contrast[[2]], "vs", contrast[[3]])
  full$design <- deparse(design_formula)
  write_table(full, filename)
  normalized <- as.data.frame(counts(dds, normalized = TRUE), check.names = FALSE)
  normalized <- cbind(annotation_fit[, c("symbol", "ensembl", "gene_symbol")], normalized)
  write_table(normalized, sub("count_model_", "normalized_counts_", filename))
  sf <- data.frame(sample = columns, size_factor = as.numeric(sizeFactors(dds)),
                   design = deparse(design_formula),
                   fractional_library_sum = colSums(count_fractional[, columns, drop = FALSE]),
                   rounded_library_sum = colSums(count_integer[, columns, drop = FALSE]),
                   fractional_values = colSums(count_fractional[, columns, drop = FALSE] != count_integer[, columns, drop = FALSE]),
                   max_absolute_rounding_error = apply(abs(count_fractional[, columns, drop = FALSE] - count_integer[, columns, drop = FALSE]), 2, max),
                   stringsAsFactors = FALSE)
  write_table(sf, sub("count_model_", "size_factors_", filename))
  design_matrix <- model.matrix(design_formula, info)
  write_table(data.frame(sample = rownames(design_matrix), design_matrix, check.names = FALSE),
              sub("count_model_", "design_matrix_", filename))
  summary <- data.frame(contrast = paste(contrast[[2]], "vs", contrast[[3]]),
                         design = deparse(design_formula),
                         samples = length(columns),
                         design_rank = qr(design_matrix)$rank,
                         residual_degrees_freedom = nrow(design_matrix) - qr(design_matrix)$rank,
                         genes_input = nrow(count_integer),
                         all_zero_genes = sum(rowSums(count_integer[, columns, drop = FALSE]) == 0),
                         finite_lfc = sum(is.finite(res$log2FoldChange)),
                         finite_pvalue = sum(is.finite(res$pvalue)),
                         finite_padj = sum(is.finite(res$padj)),
                         fdr_below_005 = sum(res$padj < 0.05, na.rm = TRUE),
                         fdr_below_005_abs_lfc_ge_1 = sum(res$padj < 0.05 & abs(res$log2FoldChange) >= 1, na.rm = TRUE),
                         stringsAsFactors = FALSE)
  list(dds = dds, results = res, summary = summary)
}

ko <- fit_one(sample_names[1:6], ~ genotype, c("genotype", "KO", "WT"), "count_model_ko.csv")
xav <- fit_one(sample_names[7:12], ~ line + treatment, c("treatment", "XAV", "DMSO"), "count_model_xav.csv")
write_table(rbind(ko$summary, xav$summary), "count_model_qc_summary.csv")

# Coupling and integration audit: condition-preserving removeBatchEffect aligns
# Exp2 KO and Exp3 KO-DMSO means by construction. It is a visualization matrix.
integrated <- read_matrix("Integrated_vsd_counts_Stringent.csv")
uncorrected_vsd <- read_matrix("Merged_exp_DESeq_vsd_Stringent.csv")
stopifnot(identical(dimnames(integrated), dimnames(stringent)),
          identical(dimnames(uncorrected_vsd), dimnames(stringent)))
mean_difference <- rowMeans(integrated[, c("B10", "C3", "E11")]) -
                   rowMeans(integrated[, c("B10_DMSO", "C3_DMSO", "E11_DMSO")])
audit <- data.frame(metric = c("supplied_stringent_genes", "included_count_model_genes",
                               "missing_original_exp2_genes", "missing_original_exp3_genes",
                               "maximum_integrated_KO_batch_mean_difference",
                               "maximum_absolute_Exp3_rounding_error", "edgeR_installed"),
                     value = c(nrow(stringent), sum(has_both), sum(missing_exp2), sum(missing_exp3),
                               max(abs(mean_difference)), max(abs(count_fractional[, 7:12] - count_integer[, 7:12])),
                               requireNamespace("edgeR", quietly = TRUE)))
write_table(audit, "input_count_and_integration_audit.csv")

capture.output(sessionInfo(), file = file.path(qc_dir, "R_sessionInfo_count_models.txt"))
message("Completed count models. Results in ", normalizePath(table_dir, winslash = "/"))
