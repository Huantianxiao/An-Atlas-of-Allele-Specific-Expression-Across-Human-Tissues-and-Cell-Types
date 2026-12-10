read_counts <- function(path) {
  counts <- read.delim(
    path, check.names = FALSE, colClasses = c(sample = "character", variant = "character"),
    quote = "", comment.char = ""
  )
  fields <- c("sample", "variant", "ref_count", "alt_count")
  if (!all(fields %in% names(counts))) {
    stop("Expected columns: ", paste(fields, collapse = ", "))
  }
  counts <- counts[, fields]
  for (field in c("sample", "variant")) {
    if (anyNA(counts[[field]]) || any(!nzchar(counts[[field]]))) {
      stop("Missing identifiers in column: ", field)
    }
  }
  for (field in c("ref_count", "alt_count")) {
    values <- counts[[field]]
    if (!is.numeric(values) || any(!is.finite(values) | values < 0 | values != floor(values))) {
      stop("Expected nonnegative integer counts in column: ", field)
    }
  }
  if (anyDuplicated(counts[c("sample", "variant")])) {
    stop("Each tissue must have at most one row per sample and variant.")
  }
  counts
}

write_tsv <- function(x, path) {
  write.table(x, path, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
}
