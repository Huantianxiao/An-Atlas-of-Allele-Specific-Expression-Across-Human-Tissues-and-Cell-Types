# QQ diagnostics from the raw ASE and Dip-test P values for one tissue.

qq_plot <- function(p_values, title) {
  observed <- -log10(sort(p_values))
  expected <- -log10(seq_along(observed) / length(observed))
  lambda <- median(qchisq(p_values, df = 1, lower.tail = FALSE)) / qchisq(0.5, df = 1)
  plot(expected, observed, pch = 19, cex = 0.7,
       xlab = expression(Expected~~-log[10](italic(p))),
       ylab = expression(Observed~~-log[10](italic(p))),
       xlim = c(0, max(expected, 1)), ylim = c(0, max(observed, 1)), main = title)
  abline(a = 0, b = 1, col = "orange")
  legend("topleft", legend = bquote(lambda == .(round(lambda, 2))), bty = "n")
}

main <- function(args) {
  if (length(args) != 3L || !args[1] %in% c("population", "individual")) {
    stop("Usage: Rscript R/qq_diagnostics.R population|individual model_results.tsv output.pdf")
  }
  columns <- if (args[1] == "population") {
    list("Population-level ASE" = c("p_value", "p_bb_population"),
         "Dip test" = c("dip_p_value", "dip_pval"))
  } else {
    list("Individual-level ASE" = c("p_value", "p_bb_individual"))
  }
  header <- names(read.delim(args[2], nrows = 0L, check.names = FALSE))
  fields <- vapply(columns, function(aliases) {
    matches <- intersect(aliases, header)
    if (!length(matches)) stop("Expected a raw P-value column named ", aliases[1])
    matches[1]
  }, character(1))
  classes <- setNames(rep("NULL", length(header)), header)
  classes[fields] <- "numeric"
  results <- read.delim(args[2], colClasses = classes, check.names = FALSE,
                        quote = "", comment.char = "")
  p_values <- lapply(results[fields], function(p) p[is.finite(p) & p > 0 & p <= 1])
  if (any(lengths(p_values) == 0L)) stop("Expected at least one P value in (0, 1] per test.")

  grDevices::pdf(args[3], width = 6, height = 6, useDingbats = FALSE)
  on.exit(grDevices::dev.off())
  for (i in seq_along(p_values)) qq_plot(p_values[[i]], names(fields)[i])
}

if (sys.nframe() == 0L) main(commandArgs(trailingOnly = TRUE))
