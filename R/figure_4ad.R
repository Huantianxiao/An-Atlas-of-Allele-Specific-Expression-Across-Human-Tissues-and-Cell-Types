# Figure 4A/D: descriptive overlap with reported cis-eQTLs and cis-sQTLs.

maf_bins <- c("0.1-0.5", "0.05-0.1", "0.01-0.05", "<0.01")
tissues <- c("Whole blood", "Lung", "PBMCs", "T cells", "Monocytes", "Nasal epithelium")
tissue_colors <- c("#1F77B4", "#F47C10", "#2CA02C", "#D62728", "#9467BD", "#8C564B")
tissue_symbols <- c(16, 17, 15, 18, 1, 2)

read_qtl_overlap <- function(path) {
  data <- read.csv(path, stringsAsFactors = FALSE)
  needed <- c("qtl", "tissue", "maf_bin", "n_overlap", "n_pase_snps")
  if (!all(needed %in% names(data))) stop("See README for the required CSV columns.")
  if (anyNA(data[needed]) || anyDuplicated(data[c("qtl", "tissue", "maf_bin")])) {
    stop("Expected one complete row per QTL type, tissue, and MAF bin.")
  }
  numeric_fields <- data[c("n_overlap", "n_pase_snps")]
  if (!all(vapply(numeric_fields, is.numeric, logical(1)))) stop("Overlap counts must be numeric.")
  n <- data$n_overlap
  d <- data$n_pase_snps
  if (any(!is.finite(n) | !is.finite(d) | n < 0 | d <= 0 | n > d |
          n != floor(n) | d != floor(d))) stop("Invalid overlap counts or denominators.")

  detailed_low_bins <- c("0.005-0.01", "0.001-0.005", "<0.001")
  if (any(!data$qtl %in% c("eQTL", "sQTL")) || any(!data$tissue %in% tissues) ||
      any(!data$maf_bin %in% c("All", maf_bins, detailed_low_bins))) stop("Unexpected plot category.")
  data <- data[data$maf_bin != "All", ]
  for (group in split(data$maf_bin, list(data$qtl, data$tissue), drop = TRUE)) {
    low <- intersect(group, detailed_low_bins)
    if (length(low) && (!setequal(low, detailed_low_bins) || "<0.01" %in% group)) {
      stop("Use either all three detailed low-MAF bins or a single <0.01 bin per group.")
    }
  }
  data$maf_bin[data$maf_bin %in% detailed_low_bins] <- "<0.01"
  totals <- aggregate(cbind(n_overlap, n_pase_snps) ~ qtl + tissue + maf_bin, data, sum)
  if (nrow(totals) != 2L * length(tissues) * length(maf_bins)) {
    stop("Expected all four plot bins for both QTL types and all six tissues.")
  }
  totals$percent <- 100 * totals$n_overlap / totals$n_pase_snps
  totals
}

draw_qtl_panel <- function(data, qtl, label) {
  par(mar = c(3.9, 5.2, 2.7, 1.1), family = "sans", mgp = c(2.6, 0.65, 0))
  plot(NA_real_, NA_real_, xlim = c(0.85, 4.15), ylim = c(0, 100), xaxs = "i", yaxs = "i",
       axes = FALSE, xlab = "Minor allele frequency",
       ylab = paste0("pASE SNPs overlapping cis-", qtl, "s (%)"))
  abline(h = seq(20, 80, 20), col = "#E9E9E9", lwd = 0.7)
  axis(1, at = seq_along(maf_bins), labels = maf_bins, tck = -0.02)
  axis(2, at = seq(0, 100, 20), las = 1, tck = -0.02)
  box(col = "#595959", lwd = 0.7)
  for (i in seq_along(tissues)) {
    values <- data[data$qtl == qtl & data$tissue == tissues[i], ]
    y <- values$percent[match(maf_bins, values$maf_bin)]
    lines(seq_along(maf_bins), y, type = "o", col = tissue_colors[i], pch = tissue_symbols[i],
          cex = 0.65, lwd = 1.15)
  }
  title(main = paste0("cis-", qtl, " overlap"), line = 1)
  mtext(label, side = 3, adj = 0, line = 1, font = 2)
}

draw_qtl_figure <- function(data, qtl_types) {
  panel_count <- length(qtl_types)
  layout(rbind(seq_len(panel_count), rep(panel_count + 1L, panel_count)), heights = c(5, 1))
  for (label in names(qtl_types)) draw_qtl_panel(data, qtl_types[[label]], label)
  par(mar = rep(0, 4), family = "sans")
  plot.new()
  legend("center", tissues, col = tissue_colors, pch = tissue_symbols,
         lty = 1, lwd = 1.15, bty = "n", ncol = if (panel_count == 2L) 6L else 3L)
}

main <- function(args) {
  if (!(length(args) %in% c(2L, 3L)) || !grepl("[.](pdf|svg|png)$", args[2]) ||
      (length(args) == 3L && !args[3] %in% c("A", "D"))) {
    stop("Usage: Rscript R/figure_4ad.R qtl_overlap.csv output.pdf|output.svg|output.png [A|D]")
  }
  if (!capabilities("cairo")) stop("Use an R build with Cairo graphics support.")
  data <- read_qtl_overlap(args[1])
  qtl_types <- c(A = "eQTL", D = "sQTL")
  if (length(args) == 3L) qtl_types <- qtl_types[args[3]]
  width_mm <- if (length(qtl_types) == 2L) 183 else 100
  height_mm <- 100
  if (endsWith(args[2], ".pdf")) {
    grDevices::cairo_pdf(args[2], width = width_mm / 25.4, height = height_mm / 25.4,
                         family = "Helvetica", pointsize = 8)
  } else if (endsWith(args[2], ".png")) {
    grDevices::png(args[2], width = width_mm, height = height_mm, units = "mm",
                   res = 600, pointsize = 8, type = "cairo", bg = "white")
  } else if (requireNamespace("svglite", quietly = TRUE)) {
    svglite::svglite(args[2], width = width_mm / 25.4, height = height_mm / 25.4, pointsize = 8)
  } else {
    grDevices::svg(args[2], width = width_mm / 25.4, height = height_mm / 25.4,
                   family = "Helvetica", pointsize = 8)
  }
  on.exit(grDevices::dev.off())
  draw_qtl_figure(data, qtl_types)
}

if (sys.nframe() == 0L) main(commandArgs(trailingOnly = TRUE))
