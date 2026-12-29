# Optional extraction from the two original Seurat objects and the vector
# plots read by read_lsi_points.py. The clustering in the RDS files predates
# the five-cluster plots. Confirm every point before assigning any barcode.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L) stop("Supply the directory containing both original Seurat RDS files")
script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
root <- if (length(script)) dirname(normalizePath(script[[1]])) else getwd()
shared <- Sys.getenv("SALL2_INPUT_ROOT")
input <- if (nzchar(shared)) file.path(shared, "Motif comparisons") else file.path(root, "inputs")
dir.create(input, showWarnings = FALSE, recursive = TRUE)
lsi_path <- file.path(input, "Figure_5KM_LSI.tsv.gz")
score_path <- file.path(input, "Figure_5OQ_chromvar.rds")
if (any(file.exists(c(lsi_path, score_path)))) stop("Use an empty inputs directory to prepare new files")

verify_axis <- function(coord, points, sign) {
  fit <- lm(points ~ coord)
  err <- max(abs(resid(fit)))
  stopifnot(is.finite(err), err < 0.006, sign * unname(coef(fit)[2]) > 0)
  err
}

extract_sample <- function(sample, object_name) {
  obj <- readRDS(file.path(args[1], object_name))
  lsi <- attr(attr(obj, "reductions")[["lsi"]], "cell.embeddings")
  dots <- read.delim(file.path(root, "results", paste0(sample, "_points.tsv")))
  stopifnot(is.matrix(lsi), identical(colnames(lsi)[2:3], c("LSI_2", "LSI_3")),
            !is.null(rownames(lsi)), !anyDuplicated(rownames(lsi)),
            nrow(lsi) == nrow(dots), all(dots$cluster %in% 0:4), setequal(dots$cluster, 0:4))
  # The PDF y coordinate increases downwards. Both fits use the original
  # draw order, with a tolerance for PDF coordinate rounding in points.
  dx <- verify_axis(lsi[, 2], dots$x, 1)
  dy <- verify_axis(lsi[, 3], dots$y, -1)
  message(sample, ": ", nrow(dots), " matched cells. Largest residual in points: ", max(dx, dy))
  cells <- data.frame(sample = sample, barcode = rownames(lsi), cluster = dots$cluster,
                      LSI_2 = lsi[, 2], LSI_3 = lsi[, 3], row.names = NULL)
  if (sample == "B11") return(list(cells = cells))
  assays <- attr(obj, "assays")
  z <- attr(assays[["chromvar"]], "data")
  names_by_id <- unlist(attr(attr(assays[["ATAC"]], "motifs"), "motif.names"))
  stopifnot(is.matrix(z), setequal(colnames(z), cells$barcode),
            !anyDuplicated(colnames(z)), !anyDuplicated(rownames(z)),
            all(rownames(z) %in% names(names_by_id)))
  list(cells = cells, chromvar = list(scores = z, motif_names = names_by_id[rownames(z)]))
}

mutant <- extract_sample("B10", "atac_chromvar_SALL2KO.rds")
invisible(gc())
control <- extract_sample("B11", "atac_chromvar.rds")
all_cells <- rbind(mutant$cells, control$cells)
print(table(all_cells$sample, all_cells$cluster))
saveRDS(mutant$chromvar, score_path)
stream <- gzfile(lsi_path, open = "wt")
tryCatch(write.table(all_cells, stream, sep = "\t", row.names = FALSE, quote = FALSE),
         finally = close(stream))
