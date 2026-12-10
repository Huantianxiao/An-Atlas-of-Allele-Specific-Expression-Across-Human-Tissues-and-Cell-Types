# Cohort-specific rs35058101 scatter plots using the Figure 3B plotting code.
source("R/plot_ase_scatter.R")

main <- function(args) {
  if (length(args) != 5L) {
    stop("Usage: Rscript R/supplementary_figure_3.R variant fhs.tsv whi.tsv copdgene.tsv output.pdf")
  }
  if (!capabilities("cairo")) stop("Use an R build with Cairo graphics support.")
  variant <- args[1]
  cohorts <- c("FHS", "WHI", "COPDGene")
  counts <- lapply(args[2:4], function(path) {
    observations <- read_scatter_input(path, c(
      sample = "TOPMed_id", variant = "grch38_snp", ref_count = "refCount", alt_count = "altCount"
    ))
    observations[which(observations$variant == variant), ]
  })
  alleles <- lapply(counts, check_scatter_counts, variant = variant)

  grDevices::cairo_pdf(args[5], width = 183 / 25.4, height = 67 / 25.4,
                       family = "Helvetica", pointsize = 8)
  on.exit(grDevices::dev.off())
  par(mfrow = c(1, 3), mar = c(4.1, 4, 2.5, 0.8), mgp = c(2.55, 0.65, 0),
      las = 1, family = "sans")
  for (i in seq_along(cohorts)) {
    draw_count_points(counts[[i]], alleles[[i]], colors = "black", cex = 0.6)
    title(main = cohorts[i], line = 0.7)
  }
}

if (sys.nframe() == 0L) main(commandArgs(trailingOnly = TRUE))
