# Reproduce the chromVAR distributions in Figure 5L (B10) and 5N (B11).
# Use the five-state assignments supplied with the score table.
# The two original Seurat objects store a different clustering.
library(grid)
script_arg <- grep("^--file=", commandArgs(), value = TRUE)
root <- if (length(script_arg)) dirname(normalizePath(sub("^--file=", "", script_arg[1]))) else getwd()
shared <- Sys.getenv("SALL2_INPUT_ROOT")
input <- if (nzchar(shared)) file.path(shared, "Figure 5LN") else file.path(root, "inputs")
out <- file.path(root, "results")
dir.create(out, showWarnings=FALSE)
data_file <- file.path(input, "Figure_5LN_per_cell_scores.tsv.gz")
cells <- read.delim(data_file, check.names = FALSE, stringsAsFactors = FALSE)
motifs <- c(DUX4="MA0468.1", ZFP42="MA1651.1", POU5F1="MA1115.1",
            TCFL5="MA0632.2", SMAD5="MA1557.1", FOXA2="MA0047.3")

states <- c("Naive-like", "WNT-responsive", "WNT-unresponsive", "BMP-responsive", "FGF-responsive")
sample_files <- c(KO="atac_chromvar_SALL2KO.rds", WT="atac_chromvar.rds")
keys <- list(KO=c(3,2,0,4,1), WT=c(1,2,0,4,3))
stopifnot(!anyDuplicated(cells[c("genotype","barcode")]),
          setequal(cells$genotype, names(keys)),
          all(motifs %in% names(cells)),
          all(cells$cell_state %in% states))
for (g in names(keys)) {
  rows <- which(cells$genotype == g)
  stopifnot(identical(cells$cell_state[rows], states[match(cells$cluster[rows], keys[[g]])]))
  stopifnot(all(table(factor(cells$cell_state[rows], levels=states)) >= 2))
  if ("--from-rds" %in% commandArgs(trailingOnly = TRUE)) {
    object <- readRDS(file.path(input, sample_files[[g]]))
    z <- attr(attr(object, "assays")[["chromvar"]], "data")
    stopifnot(setequal(cells$barcode[rows], colnames(z)), all(motifs %in% rownames(z)))
    extracted <- as.matrix(t(z[motifs, cells$barcode[rows], drop=FALSE]))
    stopifnot(max(abs(extracted - as.matrix(cells[rows, motifs]))) < 1e-12)
    cells[rows, motifs] <- extracted
    rm(object,z,extracted)
    invisible(gc())
  }
}
stopifnot(all(is.finite(as.matrix(cells[,motifs]))))

# Each fill encodes the median, scaled across the five states for one motif
# in one genotype. The violin height uses the unscaled per-cell chromVAR z-score.
parts <- list()
for (g in names(keys)) {
  for (factor_name in names(motifs)) {
    id <- motifs[[factor_name]]
    sample <- cells[cells$genotype == g, ]
    z <- split(sample[[id]], factor(sample$cell_state, levels=states))
    median_z <- vapply(z, median, numeric(1))
    spread <- diff(range(median_z))
    scaled <- if (spread > 0) (median_z-min(median_z))/spread else rep(0.5, length(z))
    parts[[length(parts)+1L]] <- data.frame(panel=sample$panel[1], genotype=g, TF=factor_name,
      motif=id, cluster=keys[[g]], cell_state=states, n_cells=lengths(z),
      minimum_z=vapply(z,min,numeric(1)), median_z=median_z, maximum_z=vapply(z,max,numeric(1)),
      normalized_median=scaled, row.names=NULL)
  }
}
stats <- do.call(rbind, parts)
write.csv(stats, file.path(out, "Figure_5LN_cluster_summary.csv"), row.names=FALSE)
draw <- function() {
  width <- 10.45
  height <- 6.35
  pdf(file.path(out,"Figure_5LN.pdf"), width=width, height=height,
      useDingbats=FALSE, title="Figure 5L and 5N | chromVAR motif activity")
  on.exit(dev.off())
  grid.newpage()
  x <- function(v) unit(v,"inches")
  y <- function(v) unit(height-v,"inches")
  ink <- "#202020"
  text <- function(label, left, top, size=9, face="plain", align="left", color=ink) {
    grid.text(label,x(left),y(top),just=align,gp=gpar(fontfamily="Helvetica",fontsize=size,
              fontface=face,col=color,lineheight=0.96))
  }
  line <- function(x1,y1,x2,y2,color,width=0.5) {
    grid.lines(x(c(x1,x2)),y(c(y1,y2)),gp=gpar(col=color,lwd=width))
  }
  ramp <- colorRamp(c("white","red"),space="Lab")
  fill <- function(val) {
    rgb_values <- round(ramp(pmin(1,pmax(0,val))))
    rgb(rgb_values[,1],rgb_values[,2],rgb_values[,3],maxColorValue=255)
  }
  top <- 1.19
  row_height <- 0.755
  labels <- c("Naive-like","WNT-\nresponsive","WNT-\nunresponsive","BMP-\nresponsive","FGF-\nresponsive")
  lefts <- c(KO=1.26,WT=5.96)
  col_width <- 0.84
  for (g in names(keys)) {
    origin <- lefts[[g]]
    sample <- cells[cells$genotype==g,]
    text(if (g=="KO") "5L" else "5N",origin-0.16,0.29,15,"bold")
    text(if (g=="KO") expression(paste("Motif activity   ",italic("SALL2")^"-/-")) else
         expression(paste("Motif activity   ",italic("SALL2")^"+/+")),
         origin+0.28,0.29,13)
    centers <- origin + col_width*((1:5)-0.5)
    counts <- table(factor(sample$cell_state, levels=states))
    for (k in 1:5) {
      text(labels[k],centers[k],0.73,9,"plain","center")
      text(paste0("n = ",format(counts[k],big.mark=",",trim=TRUE)),centers[k],1.01,7.4,"plain","center","#4e4e4e")
    }
    for (i in seq_along(motifs)) {
      tf <- names(motifs)[i]
      id <- motifs[[i]]
      s <- stats[stats$genotype == g & stats$motif == id,]
      z <- split(sample[[id]],factor(sample$cell_state,levels=states))
      zr <- range(sample[[id]])
      rtop <- top+(i-1)*row_height
      yscore <- function(val) rtop+0.625 - 0.596*(val-zr[1])/diff(zr)
      if (g == "KO") {
        text(tf,0.17,rtop+0.23,10.6,"bold")
        text(id,0.17,rtop+0.43,8.3,"plain","left","#4e4e4e")
      }
      ticks <- pretty(zr,n=3)
      ticks <- ticks[ticks >= zr[1] & ticks <= zr[2]]
      if (length(ticks) < 2) {
        ticks <- pretty(zr,n=5)
        ticks <- ticks[ticks >= zr[1] & ticks <= zr[2]]
      }
      for (tick in ticks) {
        yy <- yscore(tick)
        line(origin+0.04,yy,origin+5*col_width-0.03,yy,if(tick==0) "#c7c7c7" else "#e4e4e4",0.45)
        text(format(tick,trim=TRUE),origin-0.02,yy,7.0,"plain","right","#555555")
      }
      for (k in 1:5) {
        values <- z[[k]]
        # Seurat's width-scaled violin: same maximum width in each group,
        # Gaussian kernel, R's nrd0 bandwidth, trimmed to the observed range.
        dens <- density(values,bw="nrd0",kernel="gaussian",n=512,from=min(values),to=max(values))
        dx <- 0.335*dens$y/max(dens$y)
        grid.polygon(x(c(centers[k]-dx,rev(centers[k]+dx))),y(c(yscore(dens$x),rev(yscore(dens$x)))),
                     gp=gpar(col="#303030",fill=fill(s$normalized_median[k]),lwd=0.65,linejoin="round"))
      }
    }
  }
  text("Vertical axes show chromVAR deviation z-scores.",0.17,6.02,8.7)
  text("Cluster median within each motif and genotype",5.44,6.02,8.7)
  grid.raster(as.raster(matrix(fill(seq(0,1,length.out=201)),nrow=1)),x=x(8.52),y=y(6.02),
              width=x(1.14),height=x(0.095),just="left",interpolate=TRUE)
  text("Min",8.52,6.19,7.3)
  text("Max",9.66,6.19,7.3,"plain","right")
}
draw()
