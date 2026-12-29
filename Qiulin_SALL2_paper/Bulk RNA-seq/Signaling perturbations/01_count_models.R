# Day-10 signaling experiments. Each volcano plot is a separate six-sample fit.
suppressPackageStartupMessages(library(DESeq2))
args <- commandArgs(trailingOnly = FALSE)
script <- sub("^--file=", "", grep("^--file=", args, value = TRUE)[1])
root <- dirname(normalizePath(script, winslash = "/"))
shared <- Sys.getenv("SALL2_INPUT_ROOT")
input <- if (nzchar(shared)) file.path(shared, "Signaling perturbations") else file.path(root, "inputs")
out <- file.path(root, "tables")
dir.create(out, showWarnings = FALSE, recursive = TRUE)

source_file <- file.path(input, "gene_counts_basic_multimapping_trimmed_filtered_symboled.csv")
mat <- read.csv(source_file, row.names = 1, check.names = FALSE, na.strings = "")
ctl <- c("F12", "B2", "B11")
ko <- c("B10", "C3", "E11")
conditions <- c("N2B27", "E6", "E6+TGFb", "E6+FGF2", "E6+TGFb+FGF2", "E8", "E8+A83", "E8+Ulix")
samples <- unlist(lapply(conditions, function(x) paste(c(ctl, ko), x, sep = "_")))
stopifnot(!anyDuplicated(colnames(mat)), setequal(colnames(mat), samples))
mat <- as.matrix(mat[, samples, drop = FALSE])
stopifnot(is.numeric(mat), all(is.finite(mat)), all(mat >= 0), all(mat == round(mat)))
# The original filter was applied before selecting individual contrasts.
mat <- mat[rowSums(mat >= 30) >= 2, , drop = FALSE]
stopifnot(nrow(mat) >= 1000)
storage.mode(mat) <- "integer"
metadata <- data.frame(row.names = samples, clone = sub("_.*", "", samples),
                       condition = sub("^[^_]+_", "", samples))
metadata$genotype <- ifelse(metadata$clone %in% ctl, "control", "knockout")
metadata$group <- paste(metadata$condition, metadata$genotype, sep = "_")

# One blind=FALSE variance-stabilizing transform across all 48 libraries.
all_groups <- data.frame(row.names = samples, group = factor(metadata$group))
full <- DESeqDataSetFromMatrix(mat, all_groups, design = ~ group)
vsd <- assay(vst(full, blind = FALSE))
write.csv(data.frame(symbol = rownames(vsd), vsd, check.names = FALSE),
          file.path(out, "DESeq_vsd_basic_multimapping_counts.csv"), row.names = FALSE)

both <- "E6+TGFb+FGF2"
add_pair <- function(panel, first, first_gt, second, second_gt) {
  a <- paste(first, first_gt, sep = "_")
  b <- paste(second, second_gt, sep = "_")
  data.frame(panel = panel, numerator = a, denominator = b, stringsAsFactors = FALSE)
}
comparisons <- rbind(
  add_pair("6A", "E6+TGFb", "control", both, "control"),
  add_pair("6A", "E6+TGFb", "knockout", both, "knockout"),
  add_pair("6B", "E8+A83", "control", "E8", "control"),
  add_pair("6B", "E8+A83", "knockout", "E8", "knockout"),
  add_pair("S7A", both, "knockout", both, "control"),
  add_pair("S7A", "E8", "knockout", "E8", "control"),
  add_pair("S7A", "E6+FGF2", "control", both, "control"),
  add_pair("S7A", "E6+FGF2", "knockout", both, "knockout"),
  add_pair("S7A", "E6", "control", both, "control"),
  add_pair("S7A", "E6", "knockout", both, "control")
)

# Fix the factor order across operating systems. Supply the requested contrast explicitly.
group_order <- unlist(lapply(c("E6", "E6+FGF2", "E6+TGFb", both, "E8", "E8+A83"),
                            function(x) paste(x, c("control", "knockout"), sep = "_")))
for (i in seq_len(nrow(comparisons))) {
  a <- comparisons$numerator[i]
  b <- comparisons$denominator[i]
  selected <- c(which(metadata$group == a), which(metadata$group == b))
  lev <- group_order[group_order %in% c(a, b)]
  sample_info <- data.frame(row.names = samples[selected],
                            group = factor(metadata$group[selected], levels = lev))
  stopifnot(length(lev) == 2L, all(table(sample_info$group) == 3L))
  dds <- DESeqDataSetFromMatrix(mat[, selected], sample_info, design = ~ group)
  dds <- DESeq(dds, test = "Wald", quiet = TRUE)
  res <- as.data.frame(results(dds, contrast = c("group", a, b), pAdjustMethod = "BH"))
  file <- paste0(a, "_vs_", b, "_df.csv")
  write.csv(data.frame(GeneID = rownames(res), res), file.path(out, file),
            row.names = FALSE, na = "")
  comparisons$file[i] <- file
  message(comparisons$panel[i], "  ", a, " vs ", b)
}
write.csv(comparisons, file.path(out, "contrasts.csv"), row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(out, "R_session.txt"))
