# Combine the raw outputs from all chunks in the same tissue before adjusting.
source("R/counts.R")
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3L || !(args[1] %in% c("population", "individual"))) {
  stop("Usage: Rscript R/adjust_ase.R population|individual out.tsv raw1.tsv [raw2.tsv ...]")
}
id_classes <- c(variant = "character")
if (args[1] == "individual") id_classes <- c(id_classes, sample = "character")
all_results <- lapply(args[-c(1L, 2L)], function(path) {
  read.delim(path, colClasses = id_classes,
             check.names = FALSE, quote = "", comment.char = "")
})
result <- do.call(rbind, all_results)
if (!nrow(result)) stop("No model results to adjust.")

if (args[1] == "population") {
  stopifnot(all(c("variant", "p_value", "dip_p_value") %in% names(result)))
  if (anyDuplicated(result$variant)) stop("A variant occurs in more than one chunk.")
  result$ase_fdr <- p.adjust(result$p_value, method = "BH")
  result$dip_fdr <- p.adjust(result$dip_p_value, method = "BH")
} else {
  stopifnot(all(c("sample", "variant", "p_value") %in% names(result)))
  if (anyDuplicated(result[c("sample", "variant")])) {
    stop("A sample-variant observation occurs in more than one chunk.")
  }
  result$p_bonferroni <- ave(
    result$p_value, result$sample, FUN = function(p) p.adjust(p, method = "bonferroni")
  )
}
write_tsv(result, args[2])
