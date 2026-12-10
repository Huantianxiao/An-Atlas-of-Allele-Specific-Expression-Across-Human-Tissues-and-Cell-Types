# Figure 1B–C: WASP comparison and SNP-level allelic-ratio filtering.

read_wasp_bias <- function(path) {
  bias <- read.delim(path, check.names = FALSE, quote = "", comment.char = "")
  columns <- c("before_wasp", "after_wasp")
  if (all(columns %in% names(bias))) {
    bias <- bias[columns]
  } else if (ncol(bias) == 3L) {
    bias <- setNames(bias[2:3], columns)
  } else {
    stop("Expected before_wasp and after_wasp fractions.")
  }
  for (column in columns) {
    x <- bias[[column]]
    if (!is.numeric(x) || any(!is.na(x) & (!is.finite(x) | x < 0 | x > 1)) ||
        !any(is.finite(x))) {
      stop("Expected fractions in [0, 1] with at least one value in ", column)
    }
  }
  bias
}

plot_wasp_bias <- function(bias) {
  par(mar = c(3.8, 6.2, 1.3, 0.8), mgp = c(3.55, 0.7, 0), las = 1, family = "sans")
  boxplot(bias, names = c("Without correction", "After correction"), boxwex = 0.55,
          col = c("#D55E00", "#0072B2"), border = "#252525",
          ylab = "Fraction of non-tied heterozygous SNPs\nfavoring the reference allele",
          frame.plot = FALSE, outline = TRUE, outpch = 16, outcex = 0.55)
  box(bty = "l")
}

summarize_allele_counts <- function(path, limit = 5200, bins = 600L) {
  con <- if (endsWith(path, ".gz")) gzfile(path, "rt") else file(path, "rt")
  on.exit(close(con))
  header_line <- readLines(con, n = 1L, warn = FALSE)
  if (!length(header_line)) stop("The allele-count file is empty.")
  header <- strsplit(header_line, "\t", fixed = TRUE)[[1]]
  ref <- intersect(c("ref_count", "refCount"), header)[1]
  alt <- intersect(c("alt_count", "altCount"), header)[1]
  if (anyNA(c(ref, alt))) stop("Expected ref_count and alt_count columns.")
  classes <- setNames(rep("NULL", length(header)), header)
  classes[c(ref, alt)] <- "numeric"
  pixels <- numeric(bins * bins)
  total <- excluded <- displayed <- 0
  repeat {
    lines <- readLines(con, n = 100000L, warn = FALSE)
    if (!length(lines)) break
    if (!any(nzchar(trimws(lines)))) next
    rows <- read.delim(text = lines, col.names = header, colClasses = classes,
                       header = FALSE, check.names = FALSE, quote = "", comment.char = "")
    r <- rows[[ref]]
    a <- rows[[alt]]
    counts <- c(r, a)
    depth <- r + a
    if (any(!is.finite(counts) | counts < 0 | counts != floor(counts)) || any(depth <= 0)) {
      stop("Expected nonnegative integer allele counts and positive informative depth.")
    }
    total <- total + length(depth)
    # With integer counts, this applies both inclusive thresholds without rounding ratios.
    excluded <- excluded + sum(50 * r <= depth | 50 * a <= depth)
    show <- r <= limit & a <= limit
    displayed <- displayed + sum(show)
    x <- pmin(bins, floor(r[show] / limit * bins) + 1L)
    y <- pmin(bins, floor(a[show] / limit * bins) + 1L)
    pixels <- pixels + tabulate(y + (x - 1) * bins, nbins = bins * bins)
  }
  if (!total) stop("No individual–SNP observations found.")
  list(pixels = matrix(pixels, nrow = bins)[bins:1, ], limit = limit,
       totals = data.frame(n_observations = total, n_excluded = excluded,
                           percent_excluded = 100 * excluded / total, n_displayed = displayed))
}

plot_allele_counts <- function(result) {
  par(mar = c(4.2, 4.7, 1, 1), mgp = c(3.15, 0.7, 0), las = 1, family = "sans")
  limit <- result$limit
  plot(NA_real_, NA_real_, xlim = c(0, limit), ylim = c(0, limit),
       xaxs = "i", yaxs = "i", asp = 1, bty = "l",
       xlab = "Reference-allele read count", ylab = "Alternate-allele read count")
  shade <- exp(-result$pixels / 8)
  raster <- as.raster(matrix(grDevices::rgb(shade, shade, shade), nrow = nrow(result$pixels)))
  rasterImage(raster, 0, 0, limit, limit, interpolate = FALSE)
  abline(a = 0, b = 49, col = "#D62728", lwd = 0.8)
  abline(a = 0, b = 1 / 49, col = "#D62728", lwd = 0.8)
  box(bty = "l")
}

main <- function(args) {
  if (length(args) != 3L || !args[1] %in% c("B", "C")) {
    stop("Usage: Rscript R/figure_1bc.R B|C input.tsv[.gz] output.pdf")
  }
  if (!capabilities("cairo")) stop("Use an R build with Cairo graphics support.")
  if (args[1] == "B") {
    bias <- read_wasp_bias(args[2])
    print(colMeans(bias, na.rm = TRUE))
    draw <- function() plot_wasp_bias(bias)
  } else {
    counts <- summarize_allele_counts(args[2])
    print(counts$totals, row.names = FALSE)
    draw <- function() plot_allele_counts(counts)
  }
  grDevices::cairo_pdf(args[3], width = 100 / 25.4, height = 100 / 25.4,
                       family = "Helvetica", pointsize = 8)
  on.exit(grDevices::dev.off())
  draw()
}

if (sys.nframe() == 0L) main(commandArgs(trailingOnly = TRUE))
