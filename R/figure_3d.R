# Figure 3D: dispersion among autosomal and screened X-linked whole-blood SNPs.

prepare_chr_dispersion <- function(population, x_obs) {
  if (!all(c("variant", "rho") %in% names(population)) ||
      !all(c("variant", "sex_code") %in% names(x_obs))) {
    stop("Expected allele-resolved variant keys, population rho, and X-observation sex_code.")
  }
  if (anyNA(population$variant) || any(!nzchar(population$variant)) ||
      anyDuplicated(population$variant)) stop("Expected unique population variant keys.")
  if (!is.numeric(population$rho)) stop("Expected a numeric rho column.")
  contig <- population$contig
  if (is.null(contig)) contig <- sub(":.*$", "", population$variant)
  chromosome <- toupper(sub("^chr", "", trimws(contig), ignore.case = TRUE))
  autosomal <- chromosome %in% as.character(1:22)
  is_x <- chromosome %in% c("X", "23")

  sex_code <- suppressWarnings(as.numeric(as.character(x_obs$sex_code)))
  obs <- x_obs[sex_code %in% c(1, 2), , drop = FALSE]
  code_one <- sex_code[sex_code %in% c(1, 2)] == 1
  if (anyNA(obs$variant) || any(!nzchar(obs$variant))) stop("Missing X-observation variant keys.")
  group <- obs$rsid
  if (is.null(group)) group <- obs$variant
  if (anyNA(group) || any(!nzchar(group) | group == ".")) {
    stop("Supply complete rsIDs for rsID-based screening, or use variant keys.")
  }
  if (!is.null(obs$rsid) && anyDuplicated(unique(obs[c("variant", "rsid")])$variant)) {
    stop("An X variant maps to more than one rsID.")
  }
  code_one_count <- tapply(code_one, group, sum)
  eligible_x <- unique(obs$variant[group %in% names(code_one_count)[code_one_count < 3]])
  valid <- is.finite(population$rho) & population$rho >= 0 & population$rho < 1
  result <- list(Autosomes = population$rho[valid & autosomal],
                 "X chromosome" = population$rho[valid & is_x & population$variant %in% eligible_x])
  if (any(lengths(result) < 2L)) stop("Expected at least two valid estimates per chromosome group.")
  result
}

draw_chr_dispersion <- function(groups) {
  densities <- lapply(groups, density)
  largest_density <- max(vapply(densities, function(d) max(d$y), numeric(1)))
  y_range <- range(unlist(lapply(densities, function(d) d$x), use.names = FALSE))
  colors <- c("#1F77B4", "#FF7F0E")
  par(mar = c(4, 4.2, 2.4, 0.85), mgp = c(2.6, 0.65, 0), las = 1, family = "sans")
  plot(NA_real_, NA_real_, xlim = c(0.48, 2.52), ylim = y_range, axes = FALSE,
       xlab = "", ylab = "Dispersion (rho)", main = "Autosomes and X chromosome")
  ticks <- pretty(y_range)
  ticks <- ticks[ticks >= 0 & ticks <= y_range[2]]
  abline(h = ticks, col = "#EAEAEA")
  for (i in seq_along(densities)) {
    curve <- densities[[i]]
    width <- 0.43 * curve$y / largest_density
    polygon(c(i - width, rev(i + width)), c(curve$x, rev(curve$x)),
            col = grDevices::adjustcolor(colors[i], alpha.f = 0.8), border = "grey25")
  }
  boxplot(groups, add = TRUE, at = seq_along(groups), axes = FALSE, outline = FALSE,
          boxwex = 0.11, col = colors, border = "grey20", staplewex = 0)
  axis(1, at = seq_along(groups), labels = names(groups), tick = FALSE)
  axis(2, at = ticks, tick = FALSE)
}

main <- function(args) {
  if (length(args) != 3L) {
    stop("Usage: Rscript R/figure_3d.R whole_blood_population.tsv xchr_heterozygotes.tsv output.pdf")
  }
  if (!capabilities("cairo")) stop("Use an R build with Cairo graphics support.")
  population <- read.delim(args[1], check.names = FALSE, quote = "", comment.char = "")
  x_obs <- read.delim(args[2], check.names = FALSE, quote = "", comment.char = "",
                      colClasses = "character")
  if (!"variant" %in% names(population)) population$variant <- population$grch38_snp
  if (!"variant" %in% names(x_obs)) x_obs$variant <- x_obs$grch38_snp
  if (!"sex_code" %in% names(x_obs)) x_obs$sex_code <- x_obs$y
  if (!"rsid" %in% names(x_obs)) x_obs$rsid <- x_obs$variantID
  groups <- prepare_chr_dispersion(population, x_obs)
  print(data.frame(group = names(groups), n_snps = lengths(groups),
                   median_rho = vapply(groups, median, numeric(1)), row.names = NULL))
  grDevices::cairo_pdf(args[3], width = 105 / 25.4, height = 88 / 25.4,
                       family = "Helvetica", pointsize = 8)
  on.exit(grDevices::dev.off())
  draw_chr_dispersion(groups)
}

if (sys.nframe() == 0L) main(commandArgs(trailingOnly = TRUE))
