# Reference-allele fraction histograms for Figures 3C/F/H and 5B/D.
source("R/plot_ase_scatter.R")

reference_fractions <- function(observations) {
  if (!nrow(observations) || anyDuplicated(observations$sample)) {
    stop("Expected one row per participant at the selected SNP.")
  }
  counts <- c(observations$ref_count, observations$alt_count)
  depth <- observations$ref_count + observations$alt_count
  if (any(!is.finite(counts) | counts < 0 | counts != floor(counts)) || any(depth <= 0)) {
    stop("Expected nonnegative integer allele counts and positive informative depth.")
  }
  list(fraction = observations$ref_count / depth, depth = depth)
}

plot_dispersion_histogram <- function(counts, annotation) {
  values <- counts$fraction
  if (length(values) < 2L) stop("A density estimate requires at least two observations.")
  observed <- hist(values, breaks = 30L, plot = FALSE, include.lowest = TRUE)
  xrange <- range(observed$breaks)
  density_estimate <- density(values, from = xrange[1], to = xrange[2])
  p <- mean(values)
  variance <- p * (1 - p) / round(mean(counts$depth))
  if (variance <= 0) stop("The binomial reference curve requires a mean fraction between 0 and 1.")
  x <- sort(c(seq(xrange[1], xrange[2], length.out = 512L), p))
  reference <- dnorm(x, mean = p, sd = sqrt(variance))
  reference <- reference / max(reference) * max(observed$density)
  plot(observed, freq = FALSE, col = "skyblue", border = "white",
       xlab = "Reference-allele fraction", ylab = "Density", main = "",
       ylim = c(0, 1.07 * max(observed$density, density_estimate$y, reference)))
  lines(density_estimate, col = "darkblue", lwd = 1.2)
  lines(x, reference, col = "#D62728", lty = 2, lwd = 1.2)
  mtext(sprintf("rho = %.2f, Dip P = %s", annotation$rho, format_p(annotation$dip_p_value)),
        side = 3, line = 0.35, cex = 0.92)
}

cluster_histograms <- function(values, n_clusters) {
  if (length(unique(values)) < n_clusters) stop("Too few distinct fractions for k-means.")
  set.seed(123)
  fit <- kmeans(values, centers = n_clusters)
  breaks <- seq(0, 1, length.out = 51L)
  lapply(order(fit$centers[, 1]), function(cluster) {
    hist(values[fit$cluster == cluster], breaks = breaks, plot = FALSE,
         include.lowest = TRUE, right = FALSE)
  })
}

plot_modality_histogram <- function(values, n_clusters) {
  histograms <- cluster_histograms(values, n_clusters)
  colors <- grDevices::adjustcolor(c("skyblue", "salmon", "lightgreen"), alpha.f = 0.7)
  max_count <- max(vapply(histograms, function(h) max(h$counts), integer(1)))
  plot(NA_real_, NA_real_, xlim = c(0, 1), ylim = c(0, 1.08 * max_count), yaxs = "i",
       xlab = "Reference-allele fraction", ylab = "Count", xaxt = "n", bty = "l")
  axis(1, at = seq(0, 1, by = 0.25))
  grid(col = "grey92", lty = 1)
  for (i in seq_along(histograms)) {
    h <- histograms[[i]]
    rect(head(h$breaks, -1L), 0, tail(h$breaks, -1L), h$counts,
         col = colors[i], border = NA)
  }
}

draw_histogram <- function(observations, annotation, panel, label, path, format) {
  counts <- reference_fractions(observations)
  width <- 95 / 25.4
  height <- 82 / 25.4
  if (format == "pdf") {
    grDevices::cairo_pdf(path, width = width, height = height, pointsize = 8, family = "Helvetica")
  } else if (format == "png") {
    grDevices::png(path, width = width, height = height, units = "in", res = 600,
                   type = "cairo", pointsize = 8, bg = "white")
  } else if (requireNamespace("svglite", quietly = TRUE)) {
    svglite::svglite(path, width = width, height = height, pointsize = 8)
  } else {
    grDevices::svg(path, width = width, height = height, pointsize = 8, family = "Helvetica")
  }
  on.exit(grDevices::dev.off())
  par(mar = c(4.1, 4.1, 3.5, 1), mgp = c(2.55, 0.65, 0), las = 1, family = "sans")
  cluster_count <- c(Fig5B = 2L, Fig5D = 3L)[panel]
  if (is.na(cluster_count)) plot_dispersion_histogram(counts, annotation)
  else plot_modality_histogram(counts$fraction, cluster_count)
  mtext(label, side = 3, line = 1.75, font = 2, cex = 1.2)
}

main <- function(args) {
  if (length(args) < 5L || !args[4] %in% c("pdf", "svg", "png") ||
      any(!grepl("^Fig(3[CFH]|5[BD])=[^=]+$", args[-seq_len(4)]))) {
    stop("Usage: Rscript R/plot_ase_histograms.R individual.tsv population.tsv out_dir pdf|svg|png Fig3C=variant [...]")
  }
  if (!capabilities("cairo")) stop("Use an R build with Cairo graphics support.")
  requests <- strsplit(args[-seq_len(4)], "=", fixed = TRUE)
  panels <- vapply(requests, function(request) request[1], character(1))
  labels <- vapply(requests, function(request) request[2], character(1))
  if (anyDuplicated(panels)) stop("Panel names must be unique.")
  population <- read_scatter_input(args[2], c(
    variant = "grch38_snp", rsid = "variantID", rho = "rho", dip_p_value = "dip_pval"
  ), optional = "rsid")
  annotations <- lapply(labels, function(label) resolve_variant(population, label))
  keys <- vapply(annotations, function(annotation) annotation$variant, character(1))
  individual <- read_scatter_input(args[1], c(
    sample = "TOPMed_id", variant = "grch38_snp", ref_count = "refCount", alt_count = "altCount"
  ))
  selected <- individual[individual$variant %in% keys, ]
  if (anyNA(selected$sample) || any(!nzchar(selected$sample))) stop("Missing participant ID.")
  if (!dir.exists(args[3])) dir.create(args[3], recursive = TRUE)
  for (i in seq_along(panels)) {
    annotation <- annotations[[i]]
    label <- annotation$rsid
    if (is.null(label) || is.na(label) || label %in% c("", ".")) label <- labels[i]
    path <- file.path(args[3], paste(panels[i], args[4], sep = "."))
    draw_histogram(selected[selected$variant == keys[i], ], annotation,
                   panels[i], label, path, args[4])
  }
}

if (sys.nframe() == 0L) main(commandArgs(trailingOnly = TRUE))
