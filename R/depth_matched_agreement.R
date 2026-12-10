# Run from the repository root. Each input contains one tissue or cell type.
source("R/counts.R")
args <- commandArgs(trailingOnly = TRUE)
if (!(length(args) %in% c(3L, 4L))) {
  stop("Usage: Rscript R/depth_matched_agreement.R out.tsv tissue1=table.tsv tissue2=table.tsv [tissue3=table.tsv]")
}
spec <- args[-1]
if (any(!grepl("^[^=]+=.+$", spec))) stop("Use label=path for each tissue.")
labels <- sub("=.*$", "", spec)
paths <- sub("^[^=]*=", "", spec)
if (anyDuplicated(labels)) stop("Tissue labels must be unique.")

inputs <- lapply(seq_along(paths), function(i) {
  counts <- read_counts(paths[i])
  counts <- counts[counts$ref_count + counts$alt_count >= 8, ]
  names(counts)[3:4] <- paste0(c("ref_", "alt_"), i)
  counts
})
joint <- Reduce(function(x, y) merge(x, y, by = c("sample", "variant")), inputs)
n_per_site <- table(joint$variant)
joint <- joint[joint$variant %in% names(n_per_site)[n_per_site >= 5], ]
if (!nrow(joint)) stop("No shared variants with at least five eligible donors.")

ref_fields <- paste0("ref_", seq_along(labels))
alt_fields <- paste0("alt_", seq_along(labels))
matched_depth <- do.call(pmin, unname(as.list(joint[ref_fields] + joint[alt_fields])))
set.seed(20261006)
fractions <- vapply(seq_along(labels), function(i) {
  rhyper(nrow(joint), joint[[ref_fields[i]]], joint[[alt_fields[i]]], matched_depth) /
    matched_depth
}, numeric(nrow(joint)))

pairs <- combn(seq_along(labels), 2)
weighted_correlations <- function(donor_weight) {
  keep <- donor_weight > 0
  weights <- donor_weight[keep]
  weights <- weights / ave(weights, joint$variant[keep], FUN = sum)
  weights <- weights / sum(weights)
  values <- fractions[keep, , drop = FALSE]
  apply(pairs, 2, function(j) {
    x <- values[, j[1]]
    y <- values[, j[2]]
    x <- x - sum(weights * x)
    y <- y - sum(weights * y)
    denom <- sqrt(sum(weights * x^2) * sum(weights * y^2))
    if (denom > 0) sum(weights * x * y) / denom else NA_real_
  })
}
point <- weighted_correlations(rep(1, nrow(joint)))
donors <- unique(joint$sample)
donor_index <- match(joint$sample, donors)
set.seed(701)
bootstrap <- replicate(1000L, {
  sampled <- sample.int(length(donors), replace = TRUE)
  multiplicity <- tabulate(sampled, nbins = length(donors))
  weighted_correlations(multiplicity[donor_index])
})
bootstrap <- matrix(bootstrap, nrow = ncol(pairs))
limits <- t(apply(bootstrap, 1, function(x) {
  x <- x[is.finite(x)]
  if (length(x)) unname(quantile(x, c(0.025, 0.975))) else c(NA_real_, NA_real_)
}))
result <- data.frame(
  tissue_1 = labels[pairs[1, ]], tissue_2 = labels[pairs[2, ]],
  weighted_pearson_r = point, lower95 = limits[, 1], upper95 = limits[, 2],
  n_donors = length(donors), n_variants = length(unique(joint$variant)),
  n_donor_variant_pairs = nrow(joint)
)
write_tsv(result, args[1])
