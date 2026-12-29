# Recreate the joint VST and the condition-preserving batch correction for display.
suppressPackageStartupMessages({
  library(DESeq2)
  library(limma)
})
script <- sub("^--file=", "", grep("^--file=", commandArgs(), value=TRUE)[1])
folder <- file.path(dirname(dirname(normalizePath(script))), "data")
x <- read.csv(file.path(folder, "Exp_merged_filtered_symboled_stringent.csv"),
              row.names=1, check.names=FALSE)
stopifnot(identical(colnames(x), c("F12", "B2", "B11", "B10", "C3", "E11",
                                   "B10_DMSO", "C3_DMSO", "E11_DMSO",
                                   "B10_XAV", "C3_XAV", "E11_XAV")))
meta <- data.frame(
  condition=factor(rep(c("Control", "KO", "KO XAV"), times=c(3, 6, 3))),
  batch=factor(rep(c("Exp2", "Exp3"), each=6)),
  row.names=colnames(x)
)
dds <- DESeqDataSetFromMatrix(round(as.matrix(x)), meta, ~ condition + batch)
dds <- DESeq(dds)
v <- assay(vst(dds, blind=FALSE))
# The untreated KO and KO-DMSO groups are the bridge between experiments.
adjusted <- removeBatchEffect(v, batch=meta$batch, design=model.matrix(~condition, meta))
write.csv(v, file.path(folder, "Merged_exp_DESeq_vsd_Stringent.csv"))
write.csv(adjusted, file.path(folder, "Integrated_vsd_counts_Stringent.csv"))
