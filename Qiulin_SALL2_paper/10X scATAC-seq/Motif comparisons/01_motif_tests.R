# Figures 5O and 5Q. Reproduce the original B10 chromVAR marker tests in base R.
# Supply the B10 five-cluster partition used for 5K, 5O and 5Q.
script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
root <- if (length(script)) dirname(normalizePath(script[[1]])) else getwd()
shared <- Sys.getenv("SALL2_INPUT_ROOT")
input <- if (nzchar(shared)) file.path(shared, "Motif comparisons") else file.path(root, "inputs")
out <- file.path(root, "results")
dir.create(out, showWarnings = FALSE)
cells <- read.delim(file.path(input, "Figure_5KM_LSI.tsv.gz"), stringsAsFactors = FALSE)
cells <- subset(cells, sample == "B10")
stopifnot(all(c("barcode", "cluster") %in% names(cells)),
          !anyNA(cells$barcode), !anyDuplicated(cells$barcode),
          all(cells$cluster %in% 0:4), setequal(cells$cluster, 0:4))

data <- readRDS(file.path(input, "Figure_5OQ_chromvar.rds"))
z <- data$scores
stopifnot(is.matrix(z), !is.null(rownames(z)), !anyDuplicated(rownames(z)),
          !anyDuplicated(colnames(z)), setequal(colnames(z), cells$barcode),
          all(is.finite(z)), !anyDuplicated(names(data$motif_names)),
          all(rownames(z) %in% names(data$motif_names)))
z <- z[, cells$barcode, drop = FALSE]
stopifnot(identical(colnames(z), cells$barcode))
print(table(cells$cluster))

# Preserve the original Seurat data-slot transformation. This value is a
# historical plotting statistic for chromVAR scores, not an RNA abundance.
log_mean <- function(x) {
  v <- (rowSums(expm1(x)) + 1) / ncol(x)
  ans <- rep(NA_real_, length(v))
  ok <- is.finite(v) & v > 0
  ans[ok] <- log2(v[ok])
  ans
}

run_cluster <- function(cluster) {
  first <- cells$cluster == cluster
  selected <- z[, first, drop = FALSE]
  other <- z[, !first, drop = FALSE]
  pct1 <- round(rowMeans(selected > 0), 3)
  pct2 <- round(rowMeans(other > 0), 3)
  effect <- log_mean(selected) - log_mean(other)
  keep <- is.finite(effect) & effect >= 0.1 & pmax(pct1, pct2) >= 0.01
  ids <- rownames(z)[keep]
  if (!length(ids)) stop("Empty motif comparison")
  p <- vapply(ids, function(id) {
    wilcox.test(selected[id, ], other[id, ], alternative = "two.sided",
                exact = FALSE, correct = TRUE)$p.value
  }, numeric(1))
  stopifnot(all(is.finite(p)))
  tab <- data.frame(
    Motif_ID = ids, p_val = p, avg_log2FC = effect[keep],
    pct.1 = pct1[keep], pct.2 = pct2[keep],
    p_val_adj = p.adjust(p, method = "bonferroni", n = nrow(z)),
    tf_name = unname(data$motif_names[ids]), stringsAsFactors = FALSE
  )
  tab <- tab[order(tab$p_val, -abs(tab$pct.1 - tab$pct.2)), ]
  path <- file.path(out, paste0("cluster", cluster, "_motifs_5clusters_named.csv"))
  write.csv(tab, path, row.names = FALSE)
  message("Cluster ", cluster, " vs the remaining cells: ", nrow(tab), " motifs")
}

for (cluster in c(4, 1)) run_cluster(cluster)
writeLines(capture.output(sessionInfo()), file.path(out, "R_session.txt"))
