# Render the two sample embeddings and four chromVAR maps on LSI axes 2 and 3.
library(scales)
script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
root <- if (length(script)) dirname(normalizePath(script[[1]])) else getwd()
shared <- Sys.getenv("SALL2_INPUT_ROOT")
input <- if (nzchar(shared)) file.path(shared, "Motif comparisons") else file.path(root, "inputs")
out <- file.path(root, "results")
dir.create(out, showWarnings = FALSE)
cells <- read.delim(file.path(input, "Figure_5KM_LSI.tsv.gz"), stringsAsFactors = FALSE)
z <- readRDS(file.path(input, "Figure_5OQ_chromvar.rds"))$scores
stopifnot(!anyNA(cells), !anyDuplicated(cells[c("sample", "barcode")]),
          all(is.finite(cells$LSI_2)), all(is.finite(cells$LSI_3)),
          setequal(cells$sample, c("B10", "B11")), all(cells$cluster %in% 0:4))

# Keys follow each sample's own partition in 5K and 5M.
states <- c("Naive-like", "WNT-responsive", "WNT-unresponsive", "BMP-responsive", "FGF-responsive")
keys <- list(B10 = c(2, 3, 0, 4, 1), B11 = c(1, 2, 0, 4, 3))
cols <- c("#249E6B", "#D62728", "#1F77B4", "#FF7F0E", "#8759A5")
titles <- c(B10 = "5K    SALL2 mutant (B10)", B11 = "5M    Control (B11)")

draw_map <- function(tbl, color, title) {
  plot(tbl$LSI_2, tbl$LSI_3, xlab = "LSI 2", ylab = "LSI 3",
       pch = 16, cex = 0.28, col = color, bty = "l", las = 1)
  title(main = title, adj = 0, cex.main = 1)
}

pdf(file.path(out, "Figure_5KM.pdf"), width = 10, height = 5.7, useDingbats = FALSE)
layout(matrix(c(1, 2, 3, 3), nrow = 2, byrow = TRUE), heights = c(5, 0.7))
par(mar = c(3.8, 3.8, 2.6, 1), mgp = c(2.1, 0.65, 0), cex.axis = 0.85)
for (id in names(keys)) {
  tbl <- cells[cells$sample == id, ]
  stopifnot(setequal(tbl$cluster, keys[[id]]))
  idx <- match(tbl$cluster, keys[[id]])
  draw_map(tbl, cols[idx], titles[[id]])
  print(table(factor(states[idx], levels = states)))
}
par(mar = c(0, 0, 0, 0))
plot.new()
legend("center", states, col = cols, pch = 16, horiz = TRUE, bty = "n", cex = 0.86)
invisible(dev.off())

features <- c(FOS = "MA0476.1", JUND = "MA0491.2", GATA4 = "MA0482.2", GATA6 = "MA1104.2")
mutant <- cells[cells$sample == "B10", ]
stopifnot(!anyDuplicated(colnames(z)), setequal(mutant$barcode, colnames(z)),
          all(features %in% rownames(z)))
z <- z[features, mutant$barcode, drop = FALSE]
stopifnot(all(is.finite(z)))
ramp <- colour_ramp(c("lightgrey", "blue"))

pdf(file.path(out, "Figure_5PR.pdf"), width = 10.5, height = 9, useDingbats = FALSE)
par(mfrow = c(2, 2), mar = c(3.7, 3.7, 2.6, 4.6), mgp = c(2.1, 0.65, 0), cex.axis = 0.85)
for (i in seq_along(features)) {
  score <- z[i, ]
  colors <- ramp(rescale(score))
  panel <- if (i <= 2) "5P" else "5R"
  heading <- sprintf("%s    %s (%s)", panel, names(features)[i], features[i])
  draw_map(mutant, colors, heading)
  # Match the original per-motif color limits and label both endpoints.
  box <- par("usr")
  dx <- box[2] - box[1]
  dy <- box[4] - box[3]
  x <- box[2] + dx * 0.02
  edge <- seq(box[3] + dy * 0.15, box[4] - dy * 0.15, length.out = 257)
  rect(x, head(edge, -1), x + 0.035 * dx, tail(edge, -1),
       col = ramp(seq(0, 1, length.out = 256)), border = NA, xpd = NA)
  text(x + 0.05 * dx, range(edge), sprintf("%.1f", range(score)),
       adj = 0, xpd = NA, cex = 0.83)
  text(x + 0.10 * dx, mean(edge), "chromVAR z-score", srt = 90, cex = 0.85, xpd = NA)
}
invisible(dev.off())
