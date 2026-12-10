source("R/poe_common.R")

# One Bernoulli(0.5) swap per offspring, shared across that offspring's genes.
flipped_rows <- function(samples, permutation_id) {
  ids <- unique(samples)
  set.seed(20261007L + permutation_id)
  sample(c(FALSE, TRUE), size = length(ids), replace = TRUE)[match(samples, ids)]
}

candidate_results <- function(path) {
  x <- read_poe_results(path)
  x <- x[which(x$n_offspring >= 20 & x$fdr < 0.01 & is.finite(x$p_value)), ]
  if (!nrow(x)) stop("No primary POE candidates in the observed results.")
  x
}

run_permutations <- function(counts_path, observed_path, output, first, last) {
  if (!requireNamespace("VGAM", quietly = TRUE)) stop("Install the VGAM R package.")
  if (any(!is.finite(c(first, last))) || first != floor(first) ||
      last != floor(last) || first < 1L || last > 1000L || last < first) {
    stop("Permutation bounds must be an inclusive interval within 1 to 1000.")
  }
  observed <- candidate_results(observed_path)
  counts <- read_poe_counts(counts_path)
  counts <- counts[counts$gene_id %in% observed$gene_id, ]
  groups <- poe_groups(counts, minimum = 20L)
  if (!setequal(names(groups), observed$gene_id)) stop("Candidate genes must have eligible counts.")
  if (!all(lengths(groups)[observed$gene_id] == observed$n_offspring)) {
    stop("Counts do not match the observed sample sizes.")
  }
  paternal <- counts$paternal_count
  maternal <- counts$maternal_count
  result <- lapply(seq.int(first, last), function(id) {
    flip <- flipped_rows(counts$sample, id)
    a <- ifelse(flip, maternal, paternal)
    b <- ifelse(flip, paternal, maternal)
    p <- vapply(groups, function(i) fit_poe_gene(a[i], b[i])[["p_value"]], numeric(1))
    data.frame(gene_id = names(groups), permutation_id = id, p_value = unname(p))
  })
  write_tsv(do.call(rbind, result), output)
}

summarize_permutations <- function(observed, null) {
  fields <- c("gene_id", "permutation_id", "p_value")
  if (!all(fields %in% names(null))) stop("Missing permutation result columns.")
  if (anyNA(null) || anyDuplicated(null[c("gene_id", "permutation_id")])) {
    stop("Permutation results contain missing values or duplicate gene–permutation rows.")
  }
  if (!setequal(null$gene_id, observed$gene_id) ||
      !is.numeric(null$permutation_id) || !is.numeric(null$p_value) ||
      any(!is.finite(null$p_value) | null$p_value < 0 | null$p_value > 1)) {
    stop("Invalid permutation results or a mismatch with the observed candidate genes.")
  }
  by_gene <- split(null, null$gene_id)
  n_as_extreme <- vapply(seq_len(nrow(observed)), function(i) {
    d <- by_gene[[observed$gene_id[i]]]
    if (!setequal(d$permutation_id, seq_len(1000L))) {
      stop("Expected all 1000 valid permutations for gene ", observed$gene_id[i])
    }
    sum(d$p_value <= observed$p_value[i])
  }, integer(1))
  data.frame(gene_id = observed$gene_id, p_observed = observed$p_value,
             n_permutations = 1000L, n_as_extreme = n_as_extreme,
             empirical_p = (n_as_extreme + 1) / 1001)
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) == 6L && args[1] == "run") {
    run_permutations(args[2], args[3], args[4], as.numeric(args[5]), as.numeric(args[6]))
  } else if (length(args) >= 4L && args[1] == "summarize") {
    observed <- candidate_results(args[2])
    null <- do.call(rbind, lapply(args[-seq_len(3L)], read.delim,
                                 colClasses = c(gene_id = "character"),
                                 quote = "", comment.char = ""))
    write_tsv(summarize_permutations(observed, null), args[3])
  } else {
    stop(paste("Usage: Rscript R/poe_permutation.R run counts.tsv observed.tsv raw.tsv first last",
               "or: Rscript R/poe_permutation.R summarize observed.tsv empirical.tsv raw.tsv [more.tsv ...]",
               sep = "\n"))
  }
}
