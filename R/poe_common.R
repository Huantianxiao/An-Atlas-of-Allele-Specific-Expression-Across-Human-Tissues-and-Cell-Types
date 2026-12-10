source("R/counts.R")

read_poe_counts <- function(path) {
  ids <- c(sample = "character", gene_id = "character")
  counts <- read.delim(path, colClasses = ids, quote = "", comment.char = "")
  fields <- c(names(ids), "paternal_count", "maternal_count")
  if (!all(fields %in% names(counts))) stop("Expected columns: ", paste(fields, collapse = ", "))
  counts <- counts[, fields]
  if (anyNA(counts$sample) || anyNA(counts$gene_id) ||
      any(!nzchar(counts$sample) | !nzchar(counts$gene_id))) stop("Missing sample or gene ID.")
  if (anyDuplicated(counts[c("sample", "gene_id")])) stop("Duplicate offspring–gene rows.")
  for (column in c("paternal_count", "maternal_count")) {
    x <- counts[[column]]
    if (!is.numeric(x) || any(!is.finite(x) | x < 0 | x != floor(x))) {
      stop("Expected finite, nonnegative integer counts in ", column)
    }
  }
  counts[counts$paternal_count + counts$maternal_count >= 8, ]
}

poe_groups <- function(counts, minimum) {
  groups <- split(seq_len(nrow(counts)),
                  factor(counts$gene_id, levels = unique(counts$gene_id)))
  groups[lengths(groups) >= minimum]
}

fit_poe_gene <- function(paternal, maternal) {
  failed <- c(mu = NA_real_, rho = NA_real_, lower95 = NA_real_,
              upper95 = NA_real_, z_value = NA_real_, p_value = NA_real_)
  tryCatch({
    fit <- VGAM::vglm(cbind(paternal, maternal) ~ 1,
                      family = VGAM::betabinomial, trace = FALSE)
    natural <- unname(VGAM::Coef(fit))
    stats <- coef(summary(fit))[1, ]
    values <- unname(stats[c("Estimate", "Std. Error", "z value", "Pr(>|z|)")])
    if (any(!is.finite(c(natural[1:2], values)))) return(failed)
    interval <- plogis(values[1] + c(-1, 1) * qnorm(0.975) * values[2])
    c(mu = natural[1], rho = natural[2], lower95 = interval[1],
      upper95 = interval[2], z_value = values[3], p_value = values[4])
  }, error = function(error) failed)
}

fit_poe <- function(counts, minimum) {
  groups <- poe_groups(counts, minimum)
  if (!length(groups)) stop("No genes meet the offspring-count threshold.")
  fit <- lapply(groups, function(i) {
    result <- fit_poe_gene(counts$paternal_count[i], counts$maternal_count[i])
    data.frame(gene_id = counts$gene_id[i[1]],
               n_offspring = length(i),
               total_reads = sum(counts$paternal_count[i] + counts$maternal_count[i]),
               as.list(result), check.names = FALSE)
  })
  fit <- do.call(rbind, fit)
  eligible <- fit$n_offspring >= 20 & is.finite(fit$p_value)
  fit$effect_size <- fit$mu - 0.5
  fit$fdr <- NA_real_
  fit$fdr[eligible] <- p.adjust(fit$p_value[eligible], method = "BH")
  fit$poe_candidate <- !is.na(fit$fdr) & fit$fdr < 0.01
  fit$strong_bias <- fit$poe_candidate & (fit$mu < 0.2 | fit$mu > 0.8)
  rownames(fit) <- NULL
  fit
}

read_poe_results <- function(path) {
  x <- read.delim(path, colClasses = c(gene_id = "character"), quote = "", comment.char = "")
  needed <- c("gene_id", "n_offspring", "mu", "p_value", "fdr", "effect_size")
  if (!all(needed %in% names(x))) stop("Input must be a POE model result table.")
  if (anyNA(x$gene_id) || anyDuplicated(x$gene_id)) stop("Gene IDs must be present and unique.")
  x
}
