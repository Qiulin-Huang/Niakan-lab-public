# Hartigan-Wong k-means on once-log-normalized stage means, with fixed label order.
# The original Mfuzz kmeans2 helper delegates hard clustering to R's stats::kmeans.
args <- commandArgs(trailingOnly = TRUE)
script_arg <- grep("^--file=", commandArgs(), value = TRUE)
script_dir <- dirname(normalizePath(sub("^--file=", "", script_arg[[1]]), mustWork = TRUE))
default_dir <- file.path(script_dir, "results")
input_path <- if (length(args) >= 1L) args[[1]] else {
  file.path(default_dir, "df_mean_expression_TFs_mbtx_corrected.tsv")
}
output_dir <- if (length(args) >= 2L) args[[2]] else default_dir
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
input_path <- normalizePath(input_path, mustWork = TRUE)
output_dir <- normalizePath(output_dir, mustWork = TRUE)

stage_order <- c(
  "Morula", "Pre-implantation Epiblast", "9 dpf Epiblast",
  "10 dpf Epiblast", "12 dpf Epiblast", "14 dpf Epiblast",
  "Gastrulation Epiblast", "Primitive Streak", "Nascent Mesoderm"
)
tab <- read.delim(input_path, check.names = FALSE, stringsAsFactors = FALSE,
                  quote = "", comment.char = "")
stopifnot(identical(names(tab), c("GENE.ID", stage_order)))
stopifnot(!anyNA(tab$GENE.ID), !anyDuplicated(tab$GENE.ID),
          all(nzchar(tab$GENE.ID)))
stopifnot(all(vapply(tab[stage_order], is.numeric, logical(1))))
x <- as.matrix(tab[stage_order])
rownames(x) <- tab$GENE.ID
storage.mode(x) <- "double"
stopifnot(all(is.finite(x)), all(x >= 0))

k <- 50L
seed <- 20260917L
nstart <- 100L
iter_max <- 1000L
n_unique <- nrow(unique(x))
stopifnot(nrow(x) >= k, n_unique >= k)
# Preserve all genes supplied by the verified common-measured-TF input,
# including genuinely unexpressed or nearly constant expression profiles.
zero_profile_count <- sum(rowSums(x) == 0)
near_constant_count <- sum(apply(x, 1L, function(z) diff(range(z))) <= 1e-12)

RNGkind(kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
set.seed(seed)
fit <- stats::kmeans(x, centers = k, iter.max = iter_max,
                     nstart = nstart, algorithm = "Hartigan-Wong")
stopifnot(is.null(fit$ifault) || fit$ifault == 0L,
          length(fit$size) == k, all(fit$size > 0L), sum(fit$size) == nrow(x))

peak_before <- max.col(fit$centers, ties.method = "first")
center_mass_before <- as.vector(fit$centers %*% seq_along(stage_order)) /
  rowSums(fit$centers)
center_mass_before[!is.finite(center_mass_before)] <- 0
cluster_order <- order(peak_before, center_mass_before, rowMeans(fit$centers), seq_len(k))
old_to_ordered <- integer(k)
old_to_ordered[cluster_order] <- seq_len(k)
fit$cluster <- setNames(old_to_ordered[fit$cluster], rownames(x))
fit$centers <- fit$centers[cluster_order, , drop = FALSE]
rownames(fit$centers) <- as.character(seq_len(k))
fit$size <- fit$size[cluster_order]
fit$withinss <- fit$withinss[cluster_order]

# Recompute components from final gene-keyed assignments before saving.
recomputed_centers <- t(vapply(seq_len(k), function(i) {
  colMeans(x[fit$cluster == i, , drop = FALSE])
}, numeric(ncol(x))))
center_error <- max(abs(recomputed_centers - fit$centers))
residual <- x - fit$centers[fit$cluster, , drop = FALSE]
recomputed_withinss <- sum(residual * residual)
stopifnot(center_error < 1e-10,
          abs(recomputed_withinss - fit$tot.withinss) < 1e-8,
          identical(as.integer(tabulate(fit$cluster, nbins = k)), as.integer(fit$size)))

fit$analysis_metadata <- list(
  input = basename(input_path),
  input_md5 = unname(tools::md5sum(input_path)),
  expression_scale = "Per-cell library-size normalization, natural log1p once, then arithmetic mean within each stage",
  feature_policy = "Only TFs measured in every contributing source; no further expression filtering",
  gene_wise_scaling = FALSE,
  method = "stats::kmeans; Hartigan-Wong; squared Euclidean distance",
  seed = seed, nstart = nstart, iter_max = iter_max,
  n_genes = nrow(x), n_stages = ncol(x),
  stage_order = stage_order,
  label_order = "Peak stage, expression-weighted ordinal stage center of mass, mean expression, fitted label",
  zero_profiles_retained = zero_profile_count,
  near_constant_profiles_retained = near_constant_count,
  R_version = R.version.string,
  created_utc = format(Sys.time(), tz = "UTC", usetz = TRUE)
)
saveRDS(fit, file.path(output_dir, "MFuzz_kmean_cluster_TFs_only_50c_mbtx_corrected.RDS"))

# Preserve the original CSV convention for existing plotting consumers.
assignments <- data.frame(fit$cluster, check.names = FALSE)
names(assignments) <- "kl_50c$cluster"
rownames(assignments) <- rownames(x)
write.csv(assignments, file.path(output_dir, "MFuzz_kmean_cluster_TFs_only_50c_mbtx_corrected.csv"))
centers_tab <- data.frame(cluster = seq_len(k), n_TFs = fit$size,
                          peak_stage = stage_order[max.col(fit$centers, ties.method = "first")],
                          fit$centers, check.names = FALSE)
write.table(centers_tab, file.path(output_dir, "cluster_centers_corrected.tsv"),
             sep = "\t", quote = FALSE, row.names = FALSE)
write.csv(data.frame(fitted_cluster = cluster_order, corrected_cluster = seq_len(k)),
          file.path(output_dir, "cluster_label_order.csv"), row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(output_dir, "R_session.txt"))
message(sprintf("Assigned %d TFs to %d clusters with within-cluster sum of squares %.12g",
                nrow(x), k, fit$tot.withinss))
