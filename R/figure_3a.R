# Figure 3A: distribution of SNP-specific beta-binomial dispersion in whole blood.

read_dispersion <- function(path) {
  header <- names(read.delim(path, nrows = 0L, check.names = FALSE))
  key <- intersect(c("variant", "grch38_snp"), header)[1]
  if (is.na(key) || !"rho" %in% header) stop("Expected variant (or grch38_snp) and rho columns.")
  classes <- setNames(rep("NULL", length(header)), header)
  classes[key] <- "character"
  classes["rho"] <- "numeric"
  results <- read.delim(path, colClasses = classes, check.names = FALSE, quote = "", comment.char = "")
  ids <- results[[key]]
  if (anyNA(ids) || any(!nzchar(ids)) || anyDuplicated(ids)) stop("Expected one row per SNP.")
  rho <- results$rho[!is.na(results$rho)]
  if (!length(rho) || any(!is.finite(rho) | rho < 0 | rho >= 1)) {
    stop("Expected valid dispersion estimates in [0, 1).")
  }
  rho
}

dispersion_summary <- function(rho) {
  counts <- c(sum(rho > 0.05), sum(rho > 0.30))
  data.frame(threshold = c(0.05, 0.30), n_snps = length(rho), n_above = counts,
             percent_above = 100 * counts / length(rho))
}

draw_dispersion_histogram <- function(rho, summary) {
  displayed_max <- 0.6
  histogram <- hist(rho, breaks = seq(0, 1, by = 0.02), plot = FALSE, include.lowest = TRUE)
  y_top <- max(1, histogram$counts[head(histogram$breaks, -1) < displayed_max])
  ticks <- pretty(c(0, y_top))
  ylim <- c(0, max(ticks))
  par(mar = c(4.1, 5.6, 4.8, 1), mgp = c(3.05, 0.7, 0), las = 1, family = "sans")
  plot(histogram, freq = TRUE, col = "skyblue", border = "white",
       main = "", xlab = "Dispersion (rho)", ylab = "Frequency",
       xlim = c(0, displayed_max), ylim = ylim, axes = FALSE)
  axis(1, at = seq(0, displayed_max, by = 0.1))
  axis(2, at = ticks, labels = format(ticks, big.mark = ",", trim = TRUE, scientific = FALSE))
  abline(v = 0.05, col = "#D62728", lty = 2)
  mtext(c(sprintf("rho > %.2f: n = %s", summary$threshold,
                  format(summary$n_above, big.mark = ",", trim = TRUE, scientific = FALSE)),
          "Dashed line: rho = 0.05"),
        side = 3, line = c(3.1, 1.95, 0.8), adj = 1, cex = 0.92)
}

main <- function(args) {
  if (length(args) != 2L) stop("Usage: Rscript R/figure_3a.R whole_blood_population.tsv output.pdf")
  if (!capabilities("cairo")) stop("Use an R build with Cairo graphics support.")
  rho <- read_dispersion(args[1])
  summary <- dispersion_summary(rho)
  print(summary, row.names = FALSE)
  grDevices::cairo_pdf(args[2], width = 105 / 25.4, height = 88 / 25.4,
                       family = "Helvetica", pointsize = 8)
  on.exit(grDevices::dev.off())
  draw_dispersion_histogram(rho, summary)
}

if (sys.nframe() == 0L) main(commandArgs(trailingOnly = TRUE))
