# Figure S4F. Estimate size factors independently within the two experiments.
# The marker scores use all measured genes, including low-abundance markers.
options(stringsAsFactors=FALSE, width=140)
script_file <- normalizePath(sub('^--file=', '', grep('^--file=',commandArgs(),value=TRUE)[1]), winslash='/')
root <- dirname(dirname(script_file))
suppressPackageStartupMessages(library(DESeq2))
write_table <- function(x, name, folder='tables') write.csv(x,file.path(root,folder,name),row.names=FALSE,na='')
metadata <- read.csv(file.path(root,'tables/sample_metadata.csv'),check.names=FALSE)

fit_study <- function(study) {
  raw <- as.matrix(read.csv(file.path(root,'data',paste0(study,'_raw_counts.csv')),row.names=1,check.names=FALSE))
  ann <- read.csv(file.path(root,'data',paste0(study,'_gene_annotation.csv')),check.names=FALSE)
  stopifnot(identical(ann$gene_id,rownames(raw)),all(is.finite(raw)),all(raw>=0))
  info <- metadata[metadata$study==study,]; rownames(info) <- info$sample
  stopifnot(identical(info$sample,colnames(raw)))
  info$genotype <- factor(info$genotype,levels=c('WT','KO'))
  integer_counts <- round(raw); storage.mode(integer_counts) <- 'integer'
  eligible <- rowSums(integer_counts>=10)>=3
  message('Study ',study,': ',sum(eligible),' / ',nrow(raw),' eligible genes')
  dds <- DESeqDataSetFromMatrix(integer_counts[eligible,,drop=FALSE],info,~genotype)
  dds <- estimateSizeFactors(dds)
  sf <- sizeFactors(dds)
  normalized <- sweep(integer_counts, 2, sf, '/')
  write_table(cbind(ann[, c("gene_id","gene_symbol")],
                    as.data.frame(normalized, check.names=FALSE)),
              paste0(study, "_normalized_counts.csv"))
  write_table(data.frame(sample=colnames(raw), size_factor=sf,
                         eligible_for_size_factors=sum(eligible)),
              paste0(study, "_normalization.csv"), "qc")
}
for (study in c("primed", "day10")) fit_study(study)
capture.output(sessionInfo(), file=file.path(root, "qc", "R_session_info.txt"))
