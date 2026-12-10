# Figure 2C: annotation enrichment from aggregate source results.

read_enrichment <- function(path) {
  data <- read.csv(path, check.names = FALSE, stringsAsFactors = FALSE)
  if (!all(c("Category", "fold_change", "pValue") %in% names(data)) || !nrow(data)) {
    stop("Expected a CSV with Category, fold_change, and pValue columns.")
  }
  if (anyNA(data$Category) || any(!nzchar(trimws(data$Category))) || anyDuplicated(data$Category)) {
    stop("Expected one row per nonempty annotation category.")
  }
  fc <- data$fold_change
  p <- data$pValue
  if (!is.numeric(fc) || any(!is.finite(fc) | fc < 0) ||
      !is.numeric(p) || any(!is.finite(p) | p < 0 | p > 1)) {
    stop("Fold changes must be nonnegative and P values must be between 0 and 1.")
  }
  data$color_value <- rep(300, length(p))
  positive <- p > 0
  data$color_value[positive] <- pmin(-log10(p[positive]), 300)
  data$marked <- p < 0.001 & (fc > 1.2 | fc < 0.8)
  data[rev(order(fc, decreasing = TRUE)), ]
}

draw_enrichment <- function(data) {
  palette <- grDevices::colorRampPalette(c("#82CBDE", "#174B7F"))(301)
  layout(matrix(c(1, 2), nrow = 1), widths = c(7.3, 1))
  par(mar = c(4.1, 10.5, 3.0, 0.8), family = "sans", mgp = c(2.4, 0.65, 0))
  x_max <- max(1, max(data$fold_change)) + 0.18
  centers <- barplot(
    data$fold_change, horiz = TRUE, xlim = c(0, x_max), xaxs = "i", axes = FALSE,
    col = palette[1 + round(data$color_value)], border = "#222222",
    space = 0.42, xlab = "Fold Change (Enrichment Ratio)"
  )
  axis(1, at = seq(0, x_max, by = 0.25), las = 1)
  axis(2, at = centers, labels = data$Category, las = 1, tick = FALSE, line = -0.5)
  box(bty = "l")
  abline(v = 1, lty = 2, lwd = 1.1, col = "#D62728")
  text(data$fold_change[data$marked] + 0.025, centers[data$marked],
       labels = "**", adj = c(0, 0.35), cex = 1.05)
  mtext("** denotes P < 0.001 and (FC > 1.2 or FC < 0.8)", side = 3, line = 1.25)

  par(mar = c(4.1, 0.25, 3.0, 2.6), family = "sans")
  plot.new()
  plot.window(xlim = c(0, 1), ylim = c(-115, 420), xaxs = "i", yaxs = "i")
  stops <- seq(0, 300, length.out = length(palette) + 1)
  rect(0.37, head(stops, -1), 0.67, tail(stops, -1), col = palette, border = NA)
  rect(0.37, 0, 0.67, 300, border = "#222222")
  axis(4, at = c(0, 100, 200, 300), pos = 0.67, las = 1, tck = -0.025, cex.axis = 0.88)
  text(0.52, 344, expression(-log[10](italic(P))), cex = 0.9, xpd = NA)
  text(0.52, 320, "(capped at 300)", cex = 0.8, xpd = NA)
}

main <- function(args) {
  if (length(args) != 2L) stop("Usage: Rscript R/figure_2c.R enrichment.csv output_prefix")
  data <- read_enrichment(args[1])
  width_mm <- 183
  height_mm <- 130
  pointsize <- 9
  if (!capabilities("cairo")) stop("Use an R build with Cairo graphics support.")
  grDevices::cairo_pdf(paste0(args[2], ".pdf"), width = width_mm / 25.4, height = height_mm / 25.4,
                       family = "Helvetica", pointsize = pointsize)
  tryCatch(draw_enrichment(data), finally = grDevices::dev.off())
  if (requireNamespace("svglite", quietly = TRUE)) {
    svglite::svglite(paste0(args[2], ".svg"), width = width_mm / 25.4,
                     height = height_mm / 25.4, pointsize = pointsize)
  } else {
    grDevices::svg(paste0(args[2], ".svg"), width = width_mm / 25.4, height = height_mm / 25.4,
                   family = "Helvetica", pointsize = pointsize)
  }
  tryCatch(draw_enrichment(data), finally = grDevices::dev.off())
  grDevices::png(paste0(args[2], ".png"), width = width_mm, height = height_mm, units = "mm",
                 res = 600, pointsize = pointsize, bg = "white", type = "cairo")
  tryCatch(draw_enrichment(data), finally = grDevices::dev.off())
}

if (sys.nframe() == 0L) main(commandArgs(trailingOnly = TRUE))
