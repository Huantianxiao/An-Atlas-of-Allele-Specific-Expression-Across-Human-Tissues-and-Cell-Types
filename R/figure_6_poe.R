# Parental read-count scatter plots and boxplots for Figure 6.

read_figure_6_counts <- function(path) {
  aliases <- c(sample = "TOPMed_id", gene_id = "name",
               paternal_count = "aCount", maternal_count = "bCount",
               gene_name = "geneSymbol", gw_phased = "gw_phased")
  header <- names(read.delim(path, nrows = 0L, check.names = FALSE))
  for (field in names(aliases)) {
    if (field %in% header) aliases[field] <- field
  }
  required <- c("sample", "gene_id", "paternal_count", "maternal_count")
  if (!all(aliases[required] %in% header)) stop("See README for the required POE count columns.")
  fields <- aliases[aliases %in% header]
  classes <- setNames(rep("NULL", length(header)), header)
  classes[fields] <- "character"
  classes[fields[c("paternal_count", "maternal_count")]] <- "numeric"
  rows <- read.delim(path, colClasses = classes, check.names = FALSE, quote = "", comment.char = "")
  rows <- rows[, unname(fields), drop = FALSE]
  names(rows) <- names(fields)
  rows
}

get_paired_counts <- function(rows, gene, id = NULL) {
  if (is.null(id)) {
    if (is.null(rows$gene_name)) stop("Supply gene_name or the three exact gene IDs.")
    ids <- unique(rows$gene_id[which(rows$gene_name == gene)])
    if (length(ids) != 1L || is.na(ids[1]) || !nzchar(ids[1])) {
      stop("Expected one gene ID for ", gene)
    }
    id <- ids[1]
  }
  counts <- rows[which(rows$gene_id == id), ]
  if (!is.null(counts$gw_phased)) counts <- counts[counts$gw_phased %in% "1", ]
  values <- c(counts$paternal_count, counts$maternal_count)
  if (any(!is.finite(values) | values < 0 | values != floor(values))) {
    stop("Expected complete, nonnegative integer parental counts for ", gene)
  }
  counts <- counts[counts$paternal_count + counts$maternal_count >= 8, ]
  if (!nrow(counts)) stop("No eligible parent-oriented observations for ", gene)
  if (anyNA(counts$sample) || any(!nzchar(counts$sample)) || anyDuplicated(counts$sample)) {
    stop("Expected one observation per offspring for ", gene)
  }
  counts
}

plot_parental_counts <- function(data, title, type, path) {
  grDevices::cairo_pdf(path, width = 100 / 25.4, height = 94 / 25.4,
                       family = "Helvetica", pointsize = 8)
  on.exit(grDevices::dev.off())
  par(mar = c(4.8, 4.3, 2.2, 1), mgp = c(2.65, 0.7, 0), family = "sans", las = 1)
  paternal <- data$paternal_count
  maternal <- data$maternal_count
  if (type == "scatter") {
    limits <- c(0, max(1, paternal, maternal))
    plot(paternal, maternal, asp = 1, xlim = limits, ylim = limits,
         pch = 16, col = "#2C7BB6", cex = 0.65, main = title,
         xlab = "Paternal allele count (aCount)", ylab = "Maternal allele count (bCount)")
    abline(a = 0, b = 1, col = "grey60", lty = 2)
  } else {
    boxplot(paternal, maternal, xaxt = "n", col = c("#4575B4", "#D73027"),
            ylab = "Read count", outcex = 0.55)
    axis(1, at = 1:2, labels = FALSE, tick = FALSE)
    mtext(sprintf("%s\n(n = %s)", c("Paternal", "Maternal"), nrow(data)),
          side = 1, at = 1:2, line = 1.05)
  }
}

main <- function(args) {
  if (!length(args) %in% c(2L, 5L)) {
    stop("Usage: Rscript R/figure_6_poe.R poe_counts.tsv output_dir [BMP8A_ID PPIEL_ID SNU13_ID]")
  }
  if (!capabilities("cairo")) stop("Use an R build with Cairo graphics support.")
  source_counts <- read_figure_6_counts(args[1])
  genes <- c("BMP8A", "PPIEL", "SNU13")
  panels <- list(c("C", "D"), c("E", "F"), c("K", "L"))
  ids <- if (length(args) == 5L) as.list(args[3:5]) else rep(list(NULL), length(genes))
  data <- Map(function(gene, id) get_paired_counts(source_counts, gene, id), genes, ids)
  if (!dir.exists(args[2])) dir.create(args[2], recursive = TRUE)
  for (i in seq_along(genes)) {
    counts <- data[[i]]
    title <- sprintf("%s (%s)", genes[i], counts$gene_id[1])
    paths <- file.path(args[2], paste0("Fig6", panels[[i]], ".pdf"))
    plot_parental_counts(counts, title, "scatter", paths[1])
    plot_parental_counts(counts, title, "box", paths[2])
  }
}

if (sys.nframe() == 0L) main(commandArgs(trailingOnly = TRUE))
