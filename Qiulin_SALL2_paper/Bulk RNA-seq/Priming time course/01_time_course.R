# Guided and spontaneous priming. The transformation uses both experiments.
# Each time point and arm has its own six-sample DESeq2 model for inference.
suppressPackageStartupMessages({
  library(DESeq2)
  library(limma)
})
args <- commandArgs(trailingOnly = FALSE)
script <- sub("^--file=", "", grep("^--file=", args, value = TRUE)[1])
root <- dirname(normalizePath(script, winslash = "/"))
shared <- Sys.getenv("SALL2_INPUT_ROOT")
input <- if (nzchar(shared)) file.path(shared, "Priming time course") else file.path(root, "inputs")
out <- file.path(root, "tables")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
mat <- read.csv(file.path(input, "Exp_merged_filtered_symboled_stringent.csv"),
                row.names = 1, check.names = FALSE, na.strings = "")
clones <- c("B2", "B11", "F12", "C3", "B10", "E11")
times <- c("naive", "day 5", "day 10", "p5")
arms <- c("G", "S")
meta <- expand.grid(clone = clones, time = times, arm = arms, stringsAsFactors = FALSE)
rownames(meta) <- with(meta, paste(clone, time, paste0("(", arm, ")")))
stopifnot(!anyDuplicated(colnames(mat)), setequal(colnames(mat), rownames(meta)))
mat <- as.matrix(mat[, rownames(meta), drop = FALSE])
stopifnot(is.numeric(mat), all(is.finite(mat)), all(mat >= 0), all(mat == round(mat)),
          all(rowSums(mat >= 50) >= 5))
storage.mode(mat) <- "integer"
meta$genotype <- factor(ifelse(meta$clone %in% clones[1:3], "control", "knockout"))
# The two naive sets share a condition within genotype and link the two batches.
meta$condition <- with(meta, factor(paste(genotype, ifelse(time == "naive", "naive",
                                      paste(time, paste0("(", arm, ")"))))))
meta$batch <- factor(ifelse(meta$arm == "G" & meta$time != "p5", "Exp2", "Exp3"))
design <- model.matrix(~ condition, meta)
stopifnot(nlevels(meta$condition) == 14, sum(meta$batch == "Exp2") == 18)
full <- DESeqDataSetFromMatrix(mat, meta, design = ~ condition)
vsd <- assay(vst(full, blind = FALSE))
adjusted <- removeBatchEffect(vsd, batch = meta$batch, design = design)
write.csv(data.frame(symbol = rownames(vsd), vsd, check.names = FALSE),
          file.path(out, "vsd.csv"), row.names = FALSE)
write.csv(data.frame(symbol = rownames(adjusted), adjusted, check.names = FALSE),
          file.path(out, "integrated_vsd.csv"), row.names = FALSE)
write.csv(data.frame(sample = rownames(meta), meta), file.path(out, "samples.csv"), row.names = FALSE)

time_names <- c("Naive", "Day5", "Day10", "P5")
arm_names <- c(G = "Guided", S = "Spontaneous")
for (arm in arms) {
  for (i in seq_along(times)) {
    keep <- meta$time == times[i] & meta$arm == arm
    grouping <- meta[keep, "genotype", drop = FALSE]
    stopifnot(all(table(grouping$genotype) == 3))
    dds <- DESeqDataSetFromMatrix(mat[, keep], grouping, design = ~ genotype)
    dds <- DESeq(dds, test = "Wald", quiet = TRUE)
    res <- as.data.frame(results(dds, contrast = c("genotype", "knockout", "control"),
                                 pAdjustMethod = "BH"))
    nm <- paste(time_names[i], arm_names[[arm]], "DEG.csv", sep = "_")
    write.csv(data.frame(GeneID = rownames(res), res), file.path(out, nm),
              row.names = FALSE, na = "")
    message("Saved ", nm)
  }
}
writeLines(capture.output(sessionInfo()), file.path(out, "R_session.txt"))
