# Figure 1D: population-level ASE discovery counts by tissue.

read_pase_counts <- function(path) {
  data <- read.csv(path, stringsAsFactors = FALSE)
  if (!all(c("tissue", "n_pase_snps") %in% names(data)) || !nrow(data)) {
    stop("Expected a CSV with tissue and n_pase_snps columns.")
  }
  tissue <- trimws(data$tissue)
  if (anyNA(tissue) || any(!nzchar(tissue)) || anyDuplicated(tissue)) {
    stop("Expected one row per nonempty tissue label.")
  }
  counts <- data$n_pase_snps
  if (!is.numeric(counts) || any(!is.finite(counts) | counts < 0 | counts != floor(counts))) {
    stop("pASE counts must be nonnegative integers.")
  }
  data$tissue <- tissue
  data
}

draw_pase_counts <- function(data) {
  par(mar = c(6.8, 6.1, 1.25, 1), family = "sans", mgp = c(3.7, 0.75, 0))
  orange <- "#EF7D2D"
  upper <- max(1, data$n_pase_snps) * 1.23
  ticks <- pretty(c(0, upper), n = 5)
  ticks <- ticks[ticks <= upper]
  centers <- barplot(
    data$n_pase_snps, col = orange, border = NA, axes = FALSE,
    ylim = c(0, upper), yaxs = "i", axisnames = FALSE, space = 0.55
  )
  axis(1, at = centers, labels = FALSE, tck = -0.025, lwd = 0, lwd.ticks = 1)
  axis(2, at = ticks, labels = format(ticks, big.mark = ",", trim = TRUE, scientific = FALSE),
       las = 1, lwd = 0, lwd.ticks = 1)
  box(bty = "l")
  title(ylab = "Number of pASE SNPs")
  text(centers, -upper * 0.027, data$tissue, srt = 53, adj = c(1, 0.5), xpd = NA)
  legend("top", "Population level, BH-FDR < 0.01", fill = orange,
         border = NA, bty = "n", cex = 0.9)
}

main <- function(args) {
  if (length(args) != 2L) stop("Usage: Rscript R/figure_1d.R pase_counts.csv output_prefix")
  if (!capabilities("cairo")) stop("Use an R build with Cairo graphics support.")
  data <- read_pase_counts(args[1])
  width_mm <- 105
  height_mm <- 95
  pointsize <- 8
  grDevices::cairo_pdf(paste0(args[2], ".pdf"), width = width_mm / 25.4, height = height_mm / 25.4,
                       family = "Helvetica", pointsize = pointsize)
  tryCatch(draw_pase_counts(data), finally = grDevices::dev.off())
  if (requireNamespace("svglite", quietly = TRUE)) {
    svglite::svglite(paste0(args[2], ".svg"), width = width_mm / 25.4,
                     height = height_mm / 25.4, pointsize = pointsize)
  } else {
    grDevices::svg(paste0(args[2], ".svg"), width = width_mm / 25.4, height = height_mm / 25.4,
                   family = "Helvetica", pointsize = pointsize)
  }
  tryCatch(draw_pase_counts(data), finally = grDevices::dev.off())
  grDevices::png(paste0(args[2], ".png"), width = width_mm, height = height_mm, units = "mm",
                 res = 600, pointsize = pointsize, bg = "white", type = "cairo")
  tryCatch(draw_pase_counts(data), finally = grDevices::dev.off())
}

if (sys.nframe() == 0L) main(commandArgs(trailingOnly = TRUE))
