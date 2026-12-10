# Whole-blood beta-binomial dispersion versus coverage and sample size.

prepare_dispersion <- function(results) {
  fields <- c("rho", "total_reads", "n_samples")
  if (!all(fields %in% names(results)) ||
      !any(c("contig", "variant") %in% names(results))) {
    stop("Expected rho, total_reads, n_samples, and either contig or variant.")
  }
  if (!all(vapply(results[fields], is.numeric, logical(1)))) {
    stop("Expected numeric rho, total_reads, and n_samples.")
  }
  contig <- results$contig
  if (is.null(contig)) contig <- sub(":.*$", "", results$variant)
  chromosome <- toupper(sub("^chr", "", trimws(contig), ignore.case = TRUE))
  is_x <- chromosome %in% c("X", "23")
  mean_depth <- results$total_reads / results$n_samples
  keep <- (chromosome %in% as.character(1:22) | is_x) &
    is.finite(results$n_samples) & results$n_samples > 0 &
    is.finite(mean_depth) & mean_depth > 0 &
    is.finite(results$rho) & results$rho >= 0 & results$rho < 1
  out <- data.frame(
    mean_depth = mean_depth[keep], n_samples = results$n_samples[keep],
    rho = results$rho[keep],
    chr_group = factor(ifelse(is_x[keep], "X chromosome", "Autosomes"),
                       levels = c("Autosomes", "X chromosome"))
  )
  if (length(unique(out$chr_group)) != 2L) {
    stop("Expected valid estimates for both autosomal and X-linked SNPs in whole blood.")
  }
  out
}

dispersion_plot <- function(results, x_column, breaks, title, x_label) {
  ggplot2::ggplot(results, ggplot2::aes(x = .data[[x_column]], y = rho)) +
    ggplot2::geom_point(alpha = 0.1, size = 0.4) +
    ggplot2::scale_x_log10(breaks = breaks, labels = as.character(breaks)) +
    ggplot2::facet_wrap(~ chr_group, ncol = 1) +
    ggplot2::labs(title = title, x = x_label,
                  y = expression("Beta-binomial dispersion (" * hat(rho) * ")")) +
    ggplot2::theme_classic(base_size = 12)
}

main <- function(args) {
  if (length(args) != 2L) {
    stop("Usage: Rscript R/supplementary_figure_2.R whole_blood_population.tsv output_prefix")
  }
  if (!requireNamespace("ggplot2", quietly = TRUE)) stop("Install the ggplot2 R package.")
  results <- read.delim(args[1], check.names = FALSE, quote = "", comment.char = "")
  plot_data <- prepare_dispersion(results)
  panel_a <- dispersion_plot(
    plot_data, "mean_depth", c(8, 10, 20, 50, 100, 200, 500, 1000),
    "Dispersion versus read depth in whole blood",
    "Mean informative read depth per SNP (log10 scale)"
  ) +
    ggplot2::coord_cartesian(xlim = c(8, 1000)) +
    ggplot2::labs(subtitle = "Zoomed view: mean informative depth of 8-1,000 reads")
  panel_b <- dispersion_plot(
    plot_data, "n_samples", c(5, 10, 20, 50, 100, 200, 500, 1000, 2000, 3000),
    "Relationship between dispersion and informative sample size",
    "Number of informative heterozygous individuals per SNP (log10 scale)"
  )
  ggplot2::ggsave(paste0(args[2], "A.png"), panel_a,
                  width = 10, height = 6, units = "in", dpi = 300, bg = "white")
  ggplot2::ggsave(paste0(args[2], "B.png"), panel_b,
                  width = 10, height = 6, units = "in", dpi = 300, bg = "white")
}

if (sys.nframe() == 0L) main(commandArgs(trailingOnly = TRUE))
