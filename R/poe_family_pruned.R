source("R/poe_common.R")

# Retain trios in pedigree-ID order, with no shared recorded member.
choose_offspring <- function(pedigree) {
  columns <- c("sample", "offspring_id", "father_id", "mother_id")
  if (!all(columns %in% names(pedigree))) stop("Missing nuclear-family pedigree columns.")
  pedigree <- unique(pedigree[columns])
  pedigree[] <- lapply(pedigree, function(x) {
    x <- trimws(as.character(x))
    x[x %in% c("", "0", "-9", "NA")] <- NA_character_
    x
  })
  if (anyNA(pedigree$offspring_id) || anyDuplicated(pedigree$offspring_id)) {
    stop("Offspring pedigree IDs must be present and unique.")
  }
  pedigree <- pedigree[!is.na(pedigree$sample), ]
  if (anyDuplicated(pedigree$sample)) stop("RNA-seq sample IDs must be unique.")
  pedigree <- pedigree[order(pedigree$offspring_id, method = "radix"), ]
  used <- character()
  keep <- logical(nrow(pedigree))
  for (i in seq_len(nrow(pedigree))) {
    members <- unlist(pedigree[i, columns[-1L]], use.names = FALSE)
    members <- members[!is.na(members)]
    if (anyDuplicated(members)) stop("A trio has a repeated pedigree member.")
    if (!any(members %in% used)) {
      keep[i] <- TRUE
      used <- c(used, members)
    }
  }
  pedigree$sample[keep]
}

compare_poe <- function(full, pruned) {
  full <- full[which(full$n_offspring >= 20 & is.finite(full$fdr)), ]
  pruned <- pruned[which(pruned$n_offspring >= 20 & is.finite(pruned$fdr)), ]
  combined <- merge(full, pruned, by = "gene_id", suffixes = c("_full", "_pruned"))
  candidates <- merge(full[full$fdr < 0.01, ], pruned, by = "gene_id", all.x = TRUE,
                      suffixes = c("_full", "_pruned"))
  comparable <- with(combined, effect_size_full != 0 & effect_size_pruned != 0)
  same <- with(combined, sign(effect_size_full) == sign(effect_size_pruned))
  candidates$evaluable_in_subset <- !is.na(candidates$fdr_pruned)
  candidates$retained_significant <- with(candidates, evaluable_in_subset & fdr_pruned < 0.01)
  candidates$direction_concordant <- with(candidates, ifelse(
    evaluable_in_subset & effect_size_full != 0 & effect_size_pruned != 0,
    sign(effect_size_full) == sign(effect_size_pruned), NA
  ))
  safe_cor <- function(method) {
    if (nrow(combined) < 3L || length(unique(combined$effect_size_full)) < 2L ||
        length(unique(combined$effect_size_pruned)) < 2L) return(NA_real_)
    cor(combined$effect_size_full, combined$effect_size_pruned, method = method)
  }
  summary <- data.frame(
    n_jointly_evaluable = nrow(combined),
    spearman_rho = safe_cor("spearman"),
    pearson_r = safe_cor("pearson"),
    n_direction_comparable = sum(comparable),
    n_direction_concordant = sum(same[comparable]),
    n_full_candidates = nrow(candidates),
    n_candidates_evaluable = sum(candidates$evaluable_in_subset),
    n_candidates_significant = sum(candidates$retained_significant),
    n_candidates_significant_and_concordant =
      sum(candidates$retained_significant & candidates$direction_concordant, na.rm = TRUE)
  )
  list(candidates = candidates, summary = summary)
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) != 4L) {
    stop("Usage: Rscript R/poe_family_pruned.R counts.tsv pedigree.tsv observed.tsv output_prefix")
  }
  if (!requireNamespace("VGAM", quietly = TRUE)) stop("Install the VGAM R package.")
  counts <- read_poe_counts(args[1])
  pedigree <- read.delim(args[2], colClasses = "character", quote = "", comment.char = "")
  retained <- choose_offspring(pedigree)
  if (!length(retained)) stop("No offspring were retained.")
  # Refit at five offspring. FDR and comparisons use at least 20, as in the reported summary.
  fit <- fit_poe(counts[counts$sample %in% retained, ], minimum = 5L)
  comparison <- compare_poe(read_poe_results(args[3]), fit)
  comparison$summary$n_offspring_selected <- length(retained)
  write_tsv(fit, paste0(args[4], "_gene_fits.tsv"))
  write_tsv(comparison$candidates, paste0(args[4], "_candidate_comparison.tsv"))
  write_tsv(comparison$summary, paste0(args[4], "_summary.tsv"))
}
