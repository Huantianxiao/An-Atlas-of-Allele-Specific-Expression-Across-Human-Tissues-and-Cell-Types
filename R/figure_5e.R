# Figure 5E: phased PADI2 haplotypes and T-oriented allele counts.
source("R/counts.R")

read_padi2_vcf <- function(path) {
  con <- if (endsWith(path, ".gz")) gzfile(path, "rt") else file(path, "rt")
  on.exit(close(con))
  lines <- readLines(con, warn = FALSE)
  lines <- lines[!startsWith(lines, "##") & nzchar(lines)]
  if (!length(lines) || !startsWith(lines[1], "#CHROM\t")) {
    stop("Expected a sample-containing, two-site VCF.")
  }
  fields <- strsplit(lines[1], "\t", fixed = TRUE)[[1]]
  if (length(fields) < 10L || fields[9] != "FORMAT") stop("VCF needs FORMAT and sample columns.")
  samples <- fields[-seq_len(9)]
  if (anyDuplicated(samples) || any(!nzchar(samples))) stop("VCF sample IDs must be unique and nonempty.")
  rows <- strsplit(unique(lines[-1]), "\t", fixed = TRUE)
  if (length(rows) != 2L || any(lengths(rows) != length(fields))) {
    stop("Expected one VCF record per target SNP with genotype columns for all samples.")
  }
  get_site <- function(position, alleles) {
    match_site <- vapply(rows, function(row) {
      sub("^chr", "", row[1], ignore.case = TRUE) == "1" &&
        row[2] == position && setequal(toupper(row[4:5]), alleles)
    }, logical(1))
    if (sum(match_site) != 1L) stop("Missing or ambiguous GRCh38 SNP at chr1:", position)
    row <- rows[[which(match_site)]]
    format <- strsplit(row[9], ":", fixed = TRUE)[[1]]
    cells <- strsplit(row[-seq_len(9)], ":", fixed = TRUE)
    get_field <- function(name) {
      index <- match(name, format)
      if (is.na(index)) return(rep(NA_character_, length(samples)))
      values <- vapply(cells, function(cell) cell[index], character(1))
      values[values %in% c(".", "")] <- NA_character_
      values
    }
    list(alleles = toupper(row[4:5]), gt = get_field("GT"), ps = get_field("PS"))
  }
  list(samples = samples,
       ase = get_site("17067553", c("T", "A")),
       eqtl = get_site("17099124", c("A", "G")))
}

read_padi2_counts <- function(path) {
  counts <- read.delim(path, colClasses = "character", check.names = FALSE,
                       quote = "", comment.char = "")
  aliases <- c(sample = "TOPMed_id", ref_allele = "refAllele", alt_allele = "altAllele",
               ref_count = "refCount", alt_count = "altCount")
  for (name in names(aliases)) {
    old <- aliases[[name]]
    if (!name %in% names(counts) && old %in% names(counts)) names(counts)[names(counts) == old] <- name
  }
  if (!all(names(aliases) %in% names(counts))) stop("See README for the required count columns.")
  if ("variantID" %in% names(counts) && !all(counts$variantID %in% "rs35058101")) {
    stop("RNA counts must contain only rs35058101.")
  }
  counts <- counts[, names(aliases)]
  if (anyNA(counts$sample) || any(!nzchar(counts$sample)) || anyDuplicated(counts$sample)) {
    stop("RNA sample IDs must be unique and nonempty.")
  }
  ref <- toupper(counts$ref_allele)
  alt <- toupper(counts$alt_allele)
  t_is_ref <- ref %in% "T" & alt %in% "A"
  if (!all(t_is_ref | (ref %in% "A" & alt %in% "T"))) stop("Expected RNA read counts for T and A.")
  ref_count <- as.numeric(counts$ref_count)
  alt_count <- as.numeric(counts$alt_count)
  values <- c(ref_count, alt_count)
  if (any(!is.na(values) & (!is.finite(values) | values < 0 | values != floor(values)))) {
    stop("Expected nonnegative integer read counts.")
  }
  data.frame(sample = counts$sample, t_count = ifelse(t_is_ref, ref_count, alt_count),
             a_count = ifelse(t_is_ref, alt_count, ref_count))
}

prepare_padi2 <- function(vcf, counts, chromosome_wide_phase = FALSE) {
  ase <- vcf$ase$gt
  eqtl <- vcf$eqtl$gt
  eqtl_het <- grepl("^[01][|/][01]$", eqtl) & substr(eqtl, 1, 1) != substr(eqtl, 3, 3)
  ps_known <- !is.na(vcf$ase$ps) & !is.na(vcf$eqtl$ps)
  same_ps <- ps_known & vcf$ase$ps == vcf$eqtl$ps
  phase_ok <- ase %in% c("0|1", "1|0") & grepl("^[01][|/][01]$", eqtl) &
    (!eqtl_het | (grepl("^[01][|][01]$", eqtl) &
                    (same_ps | (!ps_known & chromosome_wide_phase))))
  index <- match(counts$sample, vcf$samples)
  depth <- counts$t_count + counts$a_count
  keep <- which(!is.na(index) & phase_ok[index] & is.finite(depth) & depth >= 8)
  if (!length(keep)) stop("No participants have usable phase and sufficient RNA coverage.")
  i <- index[keep]

  t_first <- vcf$ase$alleles[as.integer(substr(ase[i], 1, 1)) + 1L] == "T"
  q_first <- vcf$eqtl$alleles[as.integer(substr(eqtl[i], 1, 1)) + 1L]
  q_second <- vcf$eqtl$alleles[as.integer(substr(eqtl[i], 3, 3)) + 1L]
  q_on_t <- ifelse(t_first, q_first, q_second)
  q_on_a <- ifelse(t_first, q_second, q_first)
  hyphen <- "\u2013"
  labels <- paste0("T", hyphen, q_on_t, " / A", hyphen, q_on_a)
  groups <- c("T\u2013G / A\u2013G", "T\u2013A / A\u2013G",
              "T\u2013G / A\u2013A", "T\u2013A / A\u2013A")
  data.frame(
    t_count = counts$t_count[keep], a_count = counts$a_count[keep],
    t_fraction = counts$t_count[keep] / depth[keep],
    haplotype = factor(labels, levels = groups),
    phase_contrast = as.integer(q_on_t == "A") - as.integer(q_on_a == "A")
  )
}

plot_padi2 <- function(data, path) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) stop("Install the ggplot2 R package.")
  plot <- ggplot2::ggplot(data, ggplot2::aes(x = haplotype, y = t_fraction)) +
    ggplot2::geom_violin(width = 0.55, trim = FALSE, alpha = 0.5) +
    ggplot2::geom_boxplot(width = 0.15, outlier.shape = NA) +
    ggplot2::geom_point(position = ggplot2::position_jitter(width = 0.08, height = 0, seed = 5),
                       alpha = 0.25, size = 1) +
    ggplot2::geom_hline(yintercept = 0.5, linetype = "dashed") +
    ggplot2::scale_x_discrete(drop = FALSE) +
    ggplot2::scale_y_continuous(breaks = seq(0, 1, 0.25)) +
    ggplot2::coord_cartesian(ylim = c(0, 1)) +
    ggplot2::labs(x = NULL, y = "T-allele fraction at rs35058101") +
    ggplot2::theme_classic(base_size = 8)
  ggplot2::ggsave(path, plot, device = grDevices::cairo_pdf, width = 105, height = 72, units = "mm")
}

test_phase_models <- function(data) {
  if (!requireNamespace("VGAM", quietly = TRUE)) stop("Install the VGAM R package.")
  if (length(unique(data$haplotype)) != 4L) stop("All four haplotype groups are required for the model comparisons.")
  fit <- function(formula) {
    model <- VGAM::vglm(
      formula, family = VGAM::betabinomial(lmu = "logitlink", lrho = "logitlink", zero = 2),
      data = data, trace = FALSE, control = VGAM::vglm.control(maxit = 100L)
    )
    if (methods::slot(model, "iter") >= 100L ||
        any(!is.finite(c(coef(model), as.numeric(logLik(model)))))) stop("Check model convergence.")
    model
  }
  lrt <- function(null, alternative, label) {
    df <- length(coef(alternative)) - length(coef(null))
    lr <- 2 * as.numeric(logLik(alternative) - logLik(null))
    if (df <= 0L || lr < -1e-5) stop("Invalid nested model comparison.")
    lr <- max(lr, 0)
    data.frame(comparison = label, n = nrow(data), lr_statistic = lr, df = df,
               p_value = pchisq(lr, df, lower.tail = FALSE),
               log_p_value = pchisq(lr, df, lower.tail = FALSE, log.p = TRUE))
  }
  null <- fit(cbind(t_count, a_count) ~ 1)
  contrast <- fit(cbind(t_count, a_count) ~ phase_contrast)
  groups <- fit(cbind(t_count, a_count) ~ haplotype)
  rbind(lrt(null, contrast, "Phase contrast vs intercept"),
        lrt(null, groups, "Four haplotype groups vs intercept"),
        lrt(contrast, groups, "Four haplotype groups vs phase contrast"))
}

main <- function(args) {
  if (!(length(args) %in% c(4L, 5L)) || !args[1] %in% c("plot", "model") ||
      (length(args) == 5L && args[5] != "--chromosome-wide-phase")) {
    stop("Usage: Rscript R/figure_5e.R plot|model phased.vcf[.gz] counts.tsv output [--chromosome-wide-phase]")
  }
  data <- prepare_padi2(read_padi2_vcf(args[2]), read_padi2_counts(args[3]), length(args) == 5L)
  print(table(data$haplotype))
  if (args[1] == "plot") plot_padi2(data, args[4])
  else write_tsv(test_phase_models(data), args[4])
}

if (sys.nframe() == 0L) main(commandArgs(trailingOnly = TRUE))
