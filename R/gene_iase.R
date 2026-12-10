source("R/poe_common.R")

fit_gene_dispersion <- function(paternal, maternal) {
  max_iterations <- 100L
  model <- tryCatch(
    VGAM::vglm(cbind(paternal, maternal) ~ 1,
               family = VGAM::betabinomial(), trace = FALSE,
               control = VGAM::vglm.control(maxit = max_iterations)),
    error = function(err) NULL
  )
  if (is.null(model)) return(list(rho = NA_real_, status = "fit_failed"))
  if ("iter" %in% methods::slotNames(model) &&
      any(methods::slot(model, "iter") >= max_iterations)) {
    return(list(rho = NA_real_, status = "iteration_limit"))
  }
  parameters <- tryCatch(VGAM::Coef(model), error = function(err) NULL)
  if (length(parameters) < 2L) {
    return(list(rho = NA_real_, status = "parameter_extraction_failed"))
  }
  rho <- unname(parameters[2])
  if (!is.finite(rho) || rho < 0 || rho >= 1) {
    return(list(rho = NA_real_, status = "invalid_rho"))
  }
  list(rho = rho, status = "ok")
}

gene_iase_log_p <- function(paternal, maternal, rho) {
  depth <- paternal + maternal
  smaller <- pmin(paternal, maternal)
  log_tail <- if (rho == 0) {
    pbinom(smaller, size = depth, prob = 0.5, log.p = TRUE)
  } else {
    VGAM::pbetabinom(smaller, size = depth, prob = 0.5, rho = rho, log.p = TRUE)
  }
  pmin(0, log(2) + log_tail)
}

test_gene_iase <- function(counts) {
  counts$paternal_fraction <- counts$paternal_count /
    (counts$paternal_count + counts$maternal_count)
  counts$effect_size <- counts$paternal_fraction - 0.5
  counts$n_offspring_gene <- nrow(counts)
  dispersion <- fit_gene_dispersion(counts$paternal_count, counts$maternal_count)
  counts$rho <- dispersion$rho
  counts$fit_status <- dispersion$status
  counts$log_p_bb_individual <- NA_real_
  if (dispersion$status == "ok") {
    counts$log_p_bb_individual <- tryCatch(
      gene_iase_log_p(counts$paternal_count, counts$maternal_count, dispersion$rho),
      error = function(err) rep(NA_real_, nrow(counts))
    )
    counts$fit_status[is.na(counts$log_p_bb_individual)] <- "individual_test_failed"
  }
  counts$p_bb_individual <- exp(counts$log_p_bb_individual)
  counts
}

run_gene_iase <- function(counts, bounds = NULL) {
  genes <- poe_groups(counts, minimum = 5L)
  if (!length(genes)) stop("No genes with at least five eligible offspring.")
  if (!is.null(bounds)) {
    if (any(!is.finite(bounds) | bounds != floor(bounds)) || bounds[1] < 1L ||
        bounds[2] < bounds[1] || bounds[2] > length(genes)) {
      stop("Invalid 1-based gene interval after eligibility filtering.")
    }
    genes <- genes[seq.int(bounds[1], bounds[2])]
  }
  do.call(rbind, lapply(genes, function(i) test_gene_iase(counts[i, ])))
}

adjust_gene_iase <- function(counts, results) {
  keys <- c("sample", "gene_id")
  if (!all(c(keys, "log_p_bb_individual") %in% names(results))) {
    stop("Expected raw individual-level gene ASE output.")
  }
  if (!is.numeric(results$log_p_bb_individual) ||
      any(results$log_p_bb_individual > 0, na.rm = TRUE)) {
    stop("Raw log P values must lie in [-Inf, 0].")
  }
  rows <- unlist(poe_groups(counts, minimum = 5L), use.names = FALSE)
  expected <- counts[rows, keys, drop = FALSE]
  ordered_keys <- function(x) {
    index <- order(x$sample, x$gene_id, method = "radix")
    list(x$sample[index], x$gene_id[index])
  }
  if (!nrow(expected) || anyNA(results[keys]) ||
      !identical(ordered_keys(expected), ordered_keys(results))) {
    stop("The raw chunks must contain every planned offspring–gene pair exactly once.")
  }
  # Failed tests stay in the per-offspring Bonferroni denominator.
  results$n_genes_planned <- ave(rep(1L, nrow(results)), results$sample, FUN = length)
  results$log_p_bonferroni <- pmin(0, results$log_p_bb_individual +
                                    log(results$n_genes_planned))
  results$p_bonferroni <- exp(results$log_p_bonferroni)
  results$significant_iase <- results$log_p_bonferroni < log(0.05)
  genes <- split(seq_len(nrow(results)), results$gene_id)
  summary <- do.call(rbind, lapply(genes, function(i) {
    n_significant <- sum(results$significant_iase[i], na.rm = TRUE)
    data.frame(
      gene_id = results$gene_id[i[1]], n_offspring_planned = length(i),
      n_offspring_valid = sum(!is.na(results$log_p_bb_individual[i])),
      n_offspring_significant = n_significant,
      significant_in_at_least_one = n_significant > 0L
    )
  }))
  list(tests = results, gene_summary = summary)
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) %in% c(3L, 5L) && args[1] == "fit") {
    if (!requireNamespace("VGAM", quietly = TRUE)) stop("Install the VGAM R package.")
    bounds <- if (length(args) == 5L) suppressWarnings(as.numeric(args[4:5])) else NULL
    write_tsv(run_gene_iase(read_poe_counts(args[2]), bounds), args[3])
  } else if (length(args) >= 4L && args[1] == "adjust") {
    chunks <- lapply(args[-seq_len(3L)], read.delim,
                     colClasses = c(sample = "character", gene_id = "character",
                                    log_p_bb_individual = "numeric"),
                     quote = "", comment.char = "")
    result <- adjust_gene_iase(read_poe_counts(args[2]), do.call(rbind, chunks))
    write_tsv(result$tests, paste0(args[3], "_tests.tsv"))
    write_tsv(result$gene_summary, paste0(args[3], "_gene_summary.tsv"))
  } else {
    stop(paste("Usage: Rscript R/gene_iase.R fit counts.tsv out.tsv [first last]",
               "or: Rscript R/gene_iase.R adjust counts.tsv output_prefix raw1.tsv [raw2.tsv ...]",
               sep = "\n"))
  }
}
