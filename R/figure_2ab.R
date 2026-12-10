# Run from the repository root. Figure 2A uses whole blood and Figure 2B uses lung.
source("R/counts.R")

read_replication_results <- function(path, numeric_fields) {
  results <- read.delim(
    path, check.names = FALSE, colClasses = c(variant = "character"),
    quote = "", comment.char = ""
  )
  fields <- c("variant", numeric_fields)
  missing_fields <- setdiff(fields, names(results))
  if (length(missing_fields)) {
    stop(path, " is missing columns: ", paste(missing_fields, collapse = ", "))
  }
  results <- results[, fields]
  for (field in numeric_fields) {
    values <- results[[field]]
    if (!is.numeric(values) && !all(is.na(values))) {
      stop(path, " requires a numeric column for ", field, ".")
    }
    results[[field]] <- as.numeric(values)
  }
  results
}

add_allele_key <- function(results) {
  key <- sub("^chr", "", trimws(results$variant), ignore.case = TRUE)
  key <- toupper(key)
  if (anyNA(key) || any(!grepl("^[^:]+:[1-9][0-9]*:[ACGT]:[ACGT]$", key))) {
    stop("Expected GRCh38 SNP keys in chromosome:position:REF:ALT format.")
  }
  results$ref <- sub("^.*:([ACGT]):[ACGT]$", "\\1", key)
  alt <- sub("^.*:([ACGT])$", "\\1", key)
  if (any(results$ref == alt)) stop("REF and ALT must differ.")
  locus <- sub(":[ACGT]:[ACGT]$", "", key)
  results$match_id <- paste(locus, pmin(results$ref, alt), pmax(results$ref, alt), sep = ":")
  results$variant <- NULL
  results <- unique(results)
  if (anyDuplicated(results$match_id)) {
    stop("Conflicting rows for the same SNP in a replication input.")
  }
  results
}

match_replication <- function(topmed, gtex) {
  discovery <- with(topmed, topmed[
    is.finite(ase_fdr) & ase_fdr < 0.01 & is.finite(effect_size) & effect_size != 0, ])
  testable <- with(gtex, gtex[
    is.finite(n_samples) & n_samples >= 5 & is.finite(effect_size) &
      is.finite(z_value) & is.finite(p_value), ])
  discovery <- add_allele_key(discovery)
  testable <- add_allele_key(testable)
  pairs <- merge(discovery, testable, by = "match_id", suffixes = c("_topmed", "_gtex"))
  if (!nrow(pairs)) stop("No testable GTEx SNPs matched TOPMed discoveries.")

  orientation <- ifelse(pairs$ref_topmed == pairs$ref_gtex, 1, -1)
  pairs$effect_gtex_aligned <- pairs$effect_size_gtex * orientation
  z_aligned <- pairs$z_value * orientation
  pairs$p_directional <- pmax(
    pnorm(z_aligned * sign(pairs$effect_size_topmed), lower.tail = FALSE),
    .Machine$double.xmin
  )
  list(pairs = pairs, discoveries = nrow(discovery))
}

summarize_replication <- function(replication) {
  pairs <- replication$pairs
  if (nrow(pairs) < 100L) warning("Fewer than 100 directional P values. The pi1 estimate may be unstable.")
  pi0_fit <- qvalue::pi0est(
    p = pairs$p_directional, lambda = seq(0.05, 0.95, by = 0.05),
    pi0.method = "bootstrap"
  )
  data.frame(
    n_discovery = replication$discoveries,
    n_testable = nrow(pairs),
    fraction_testable = nrow(pairs) / replication$discoveries,
    directional_pi1 = 1 - pi0_fit$pi0,
    spearman_rho = cor(pairs$effect_size_topmed, pairs$effect_gtex_aligned, method = "spearman"),
    direction_concordance = mean(sign(pairs$effect_size_topmed) == sign(pairs$effect_gtex_aligned))
  )
}

plot_replication <- function(pairs, stats, title) {
  label <- with(stats, sprintf(
    "N = %s\nSpearman \u03c1 = %.3f\nDirection concordance = %.1f%%\nDirectional \u03c0\u2081 = %.3f",
    scales::comma(n_testable), spearman_rho, 100 * direction_concordance, directional_pi1
  ))
  ggplot(pairs, aes(x = effect_size_topmed, y = effect_gtex_aligned)) +
    geom_hline(yintercept = 0, linewidth = 0.3, linetype = "dashed", colour = "#808080") +
    geom_vline(xintercept = 0, linewidth = 0.3, linetype = "dashed", colour = "#808080") +
    geom_abline(intercept = 0, slope = 1, linewidth = 0.5, colour = "#C94C4C") +
    geom_hex(bins = 70) +
    scale_fill_gradient(
      name = "SNP count", low = "#EDF3F8", high = "#174A75",
      trans = "log10", labels = scales::comma
    ) +
    annotate(
      "label", x = -0.48, y = 0.48, label = label, hjust = 0, vjust = 1,
      lineheight = 1.12, size = 2.5, colour = "black",
      fill = scales::alpha("white", 0.90), linewidth = 0,
      label.padding = grid::unit(1.5, "mm")
    ) +
    coord_fixed(xlim = c(-0.5, 0.5), ylim = c(-0.5, 0.5), expand = FALSE) +
    labs(
      title = title,
      x = expression(TOPMed~pASE~effect~(mu - 0.5)),
      y = expression(GTEx~pASE~effect~(mu - 0.5))
    ) +
    theme_classic(base_size = 7) +
    theme(
      axis.line = element_line(linewidth = 0.35, colour = "black"),
      axis.ticks = element_line(linewidth = 0.35, colour = "black"),
      axis.title = element_text(size = 7.5),
      axis.text = element_text(size = 6.5, colour = "black"),
      plot.title = element_text(size = 8, face = "bold", hjust = 0.5),
      legend.title = element_text(size = 6.5),
      legend.text = element_text(size = 6),
      plot.margin = margin(4, 4, 4, 4)
    )
}

main <- function(args) {
  titles <- c(blood = "Blood", lung = "Lung")
  if (length(args) != 4L || !(args[1] %in% names(titles))) {
    stop("Usage: Rscript R/figure_2ab.R blood|lung topmed.tsv gtex.tsv output_prefix")
  }
  for (pkg in c("ggplot2", "hexbin", "scales", "qvalue")) {
    if (!requireNamespace(pkg, quietly = TRUE)) stop("Install the ", pkg, " R package.")
  }
  suppressPackageStartupMessages(library(ggplot2))
  topmed <- read_replication_results(args[2], c("effect_size", "ase_fdr"))
  gtex <- read_replication_results(args[3], c("effect_size", "z_value", "p_value", "n_samples"))
  replication <- match_replication(topmed, gtex)
  stats <- cbind(tissue = args[1], summarize_replication(replication))
  panel <- plot_replication(replication$pairs, stats, titles[[args[1]]])
  ggsave(paste0(args[4], ".pdf"), panel, device = grDevices::cairo_pdf,
         width = 105, height = 90, units = "mm")
  write_tsv(stats, paste0(args[4], "_statistics.tsv"))
}

if (sys.nframe() == 0L) main(commandArgs(trailingOnly = TRUE))
