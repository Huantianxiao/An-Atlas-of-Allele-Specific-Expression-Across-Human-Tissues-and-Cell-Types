# Allelic read-count scatter plots for Figures 3B/E/G, 4B/C/F, and 5A/C.

read_scatter_input <- function(path, fields, optional = character()) {
  header <- names(read.delim(path, nrows = 0L, check.names = FALSE))
  for (field in names(fields)) {
    if (field %in% header) fields[field] <- field
  }
  missing_fields <- !fields %in% header
  required <- !names(fields) %in% optional
  if (any(missing_fields & required)) {
    stop(path, " is missing columns: ", paste(names(fields)[missing_fields & required], collapse = ", "))
  }
  fields <- fields[!missing_fields]

  classes <- setNames(rep("NULL", length(header)), header)
  classes[fields] <- "numeric"
  ids <- names(fields) %in% c("sample", "variant", "rsid")
  classes[fields[ids]] <- "character"
  input <- read.delim(path, colClasses = classes, check.names = FALSE, quote = "", comment.char = "")
  input <- input[, unname(fields), drop = FALSE]
  names(input) <- names(fields)
  input
}

resolve_variant <- function(population, id) {
  hits <- which(population$variant == id)
  if (!length(hits)) hits <- which(population$rsid == id)
  if (length(hits) != 1L) stop("Expected one result for ", id, ". Use an exact GRCh38 key if the rsID is ambiguous.")
  population[hits, , drop = FALSE]
}

classify_significance <- function(binomial_p, beta_binomial_p, alpha = 0.05) {
  ifelse(is.na(binomial_p) | is.na(beta_binomial_p), "unavailable",
         ifelse(beta_binomial_p < alpha, "beta",
                ifelse(binomial_p < alpha, "binomial", "neither")))
}

format_p <- function(p) {
  if (!is.finite(p)) return("NA")
  if (p == 0) return("below numerical precision")
  if (p < 0.001) return(formatC(p, format = "e", digits = 2))
  formatC(p, format = "g", digits = 3)
}

check_scatter_counts <- function(observations, variant) {
  if (!nrow(observations)) stop("No individual observations for ", variant)
  if (anyNA(observations$sample) || any(!nzchar(observations$sample))) stop("Missing sample ID for ", variant)
  if (anyDuplicated(observations$sample)) stop("Duplicate observations for ", variant)
  counts <- c(observations$ref_count, observations$alt_count)
  if (any(!is.finite(counts) | counts < 0 | counts != floor(counts))) {
    stop("Expected nonnegative integer allele counts for ", variant)
  }
  alleles <- strsplit(variant, ":", fixed = TRUE)[[1]]
  if (length(alleles) != 4L) stop("Expected a chrom:position:REF:ALT key.")
  alleles[3:4]
}

draw_count_points <- function(observations, alleles, colors, cex = 0.7) {
  limits <- c(0, max(1, observations$ref_count, observations$alt_count) * 1.35)
  plot(NA_real_, NA_real_, type = "n", xlim = limits, ylim = limits,
       asp = 1, xaxs = "i", yaxs = "i",
       xlab = paste0("Alternate-allele read count (", alleles[2], ")"),
       ylab = paste0("Reference-allele read count (", alleles[1], ")"), cex.axis = 0.9)
  grid(col = "grey92", lty = "dotted")
  abline(a = 0, b = 1, lty = 2, col = "grey35")
  points(observations$alt_count, observations$ref_count, pch = 19, col = colors, cex = cex)
  box(col = "grey55")
}

draw_scatter <- function(observations, annotation, path) {
  alleles <- check_scatter_counts(observations, annotation$variant)
  rsid <- annotation$rsid
  if (is.null(rsid) || is.na(rsid) || rsid %in% c("", ".")) rsid <- annotation$variant

  palette <- c(neither = "blue", binomial = "green3", beta = "red", unavailable = "grey60")
  labels <- c(
    neither = "Not significant in either test",
    binomial = "Binomial only (Bonferroni P < 0.05)",
    beta = "Beta-binomial (Bonferroni P < 0.05)",
    unavailable = "Adjusted significance unavailable"
  )
  category <- classify_significance(observations$adjusted_binomial_p, observations$p_bonferroni)
  present <- names(palette)[names(palette) %in% category]
  header <- with(annotation, c(
    sprintf("SNP: %s | Individual samples: %d", rsid, nrow(observations)),
    sprintf("Population beta-binomial: P = %s | BH-FDR = %s", format_p(p_value), format_p(ase_fdr)),
    sprintf("Population reference fraction = %.3f (95%% CI %.3f to %.3f), n = %s",
            mu, mu_lower, mu_upper, n_samples),
    sprintf("rho = %.3f | Dip P = %s", rho, format_p(dip_p_value))
  ))

  grDevices::pdf(path, width = 170 / 25.4, height = 170 / 25.4,
                 pointsize = 10, useDingbats = FALSE)
  on.exit(grDevices::dev.off())
  par(mar = c(4.8, 5, 7.2, 1.2), mgp = c(2.8, 0.8, 0), las = 1, family = "sans")
  draw_order <- order(match(category, names(palette)))
  draw_count_points(observations[draw_order, ], alleles, palette[category[draw_order]])
  mtext(header, side = 3, line = c(5.5, 4.1, 2.8, 1.5),
        cex = c(1.05, 0.85, 0.82, 0.85), font = c(2, 1, 1, 1))
  legend("topright", inset = 0.025, legend = labels[present], col = palette[present],
         pch = 19, pt.cex = 0.95, cex = 0.78, y.intersp = 1.25, bg = "white", box.col = "grey85")
}

main <- function(args) {
  if (length(args) < 4L || any(!grepl("^[A-Za-z][A-Za-z0-9_-]*=[^=]+$", args[-(1:3)]))) {
    stop("Usage: Rscript R/plot_ase_scatter.R individual.tsv population.tsv out_dir panel=variant [...]")
  }
  requests <- strsplit(args[-(1:3)], "=", fixed = TRUE)
  panels <- vapply(requests, `[`, character(1), 1L)
  if (anyDuplicated(panels)) stop("Panel names must be unique.")

  population <- read_scatter_input(args[2], c(
    variant = "grch38_snp", rsid = "variantID", mu = "mu",
    mu_lower = "mu_lower", mu_upper = "mu_upper", n_samples = "n_samples",
    rho = "rho", p_value = "p_bb_population", ase_fdr = "FDR_bb_population",
    dip_p_value = "dip_pval"
  ), optional = "rsid")
  annotations <- lapply(requests, function(request) resolve_variant(population, request[2]))
  keys <- vapply(annotations, function(annotation) annotation$variant, character(1))

  individual <- read_scatter_input(args[1], c(
    sample = "TOPMed_id", variant = "grch38_snp", ref_count = "refCount",
    alt_count = "altCount", binomial_p_value = "ase_pval", p_bonferroni = "BF_p_bb_individual"
  ))
  if (anyNA(individual[c("sample", "variant")]) ||
      any(!nzchar(individual$sample) | !nzchar(individual$variant))) stop("Missing sample or variant IDs.")
  for (field in c("binomial_p_value", "p_bonferroni")) {
    p <- individual[[field]]
    if (any(!is.na(p) & (!is.finite(p) | p < 0 | p > 1))) stop("Invalid P values in ", field)
  }
  test_counts <- table(unique(individual[c("sample", "variant")])$sample)
  selected <- individual[individual$variant %in% keys, ]
  selected$adjusted_binomial_p <- pmin(
    1, selected$binomial_p_value * as.integer(test_counts[selected$sample])
  )

  out_dir <- args[3]
  if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)
  for (i in seq_along(panels)) {
    draw_scatter(selected[selected$variant == keys[i], ], annotations[[i]],
                 file.path(out_dir, paste0(panels[i], ".pdf")))
  }
}

if (sys.nframe() == 0L) main(commandArgs(trailingOnly = TRUE))
