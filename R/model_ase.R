# Run from the repository root. Fit one tissue or cohort at a time.
source("R/counts.R")
args <- commandArgs(trailingOnly = TRUE)
if (!(length(args) %in% c(3L, 5L)) || !(args[1] %in% c("population", "individual"))) {
  stop("Usage: Rscript R/model_ase.R population|individual counts.tsv out.tsv [first last]")
}
if (!requireNamespace("VGAM", quietly = TRUE)) stop("Install the VGAM R package.")
if (args[1] == "population" && !requireNamespace("diptest", quietly = TRUE)) {
  stop("Install the diptest R package for population-level analysis.")
}

fit_variant <- function(counts, mode) {
  fit <- tryCatch(
    VGAM::vglm(cbind(ref_count, alt_count) ~ 1,
               family = VGAM::betabinomial, data = counts, trace = FALSE),
    error = function(err) NULL
  )
  if (is.null(fit)) return(NULL)
  estimates <- tryCatch(VGAM::Coef(fit), error = function(err) NULL)
  if (length(estimates) < 2L || any(!is.finite(estimates[1:2]))) return(NULL)
  mu <- unname(estimates[1])
  rho <- unname(estimates[2])

  if (mode == "individual") {
    depth <- counts$ref_count + counts$alt_count
    p_left <- VGAM::pbetabinom(counts$ref_count, depth, prob = 0.5, rho = rho)
    p_right <- 1 - VGAM::pbetabinom(counts$ref_count - 1, depth, prob = 0.5, rho = rho)
    counts$rho <- rho
    counts$effect_size <- counts$ref_count / depth - 0.5
    counts$p_value <- pmin(1, 2 * pmin(p_left, p_right))
    return(counts)
  }

  coef_table <- tryCatch(coef(summary(fit)), error = function(err) NULL)
  if (is.null(coef_table)) return(NULL)
  logit_mu <- coef_table[1, "Estimate"]
  logit_se <- coef_table[1, "Std. Error"]
  z <- coef_table[1, "z value"]
  p <- coef_table[1, "Pr(>|z|)"]
  if (any(!is.finite(c(logit_mu, logit_se, z, p)))) return(NULL)
  ci <- plogis(logit_mu + c(-1, 1) * qnorm(0.975) * logit_se)
  dip <- diptest::dip.test(counts$ref_count / (counts$ref_count + counts$alt_count))
  data.frame(
    variant = counts$variant[1], mu = mu, rho = rho,
    mu_lower = ci[1], mu_upper = ci[2], se_logit_mu = logit_se,
    effect_size = mu - 0.5, z_value = z, p_value = p,
    n_samples = nrow(counts), total_reads = sum(counts$ref_count + counts$alt_count),
    dip_stat = unname(dip$statistic), dip_p_value = dip$p.value
  )
}

counts <- read_counts(args[2])
depth <- counts$ref_count + counts$alt_count
fraction <- counts$ref_count / depth
counts <- counts[depth >= 8 & fraction > 0.02 & fraction < 0.98, ]
groups <- split(seq_len(nrow(counts)), factor(counts$variant, levels = unique(counts$variant)))
groups <- groups[lengths(groups) >= 5]
if (length(args) == 5L) {
  bounds <- suppressWarnings(as.numeric(args[4:5]))
  if (any(!is.finite(bounds) | bounds != floor(bounds)) ||
      bounds[1] < 1 || bounds[2] < bounds[1] || bounds[2] > length(groups)) {
    stop("Invalid 1-based variant interval after eligibility filtering.")
  }
  groups <- groups[seq.int(bounds[1], bounds[2])]
}
if (!length(groups)) stop("No variants with at least five eligible samples.")
results <- lapply(groups, function(rows) fit_variant(counts[rows, ], args[1]))
failed <- sum(vapply(results, is.null, logical(1)))
if (failed) message(failed, " variant fits could not be reported.")
result <- do.call(rbind, results)
if (is.null(result)) stop("No variant fits could be reported.")
write_tsv(result, args[3])
