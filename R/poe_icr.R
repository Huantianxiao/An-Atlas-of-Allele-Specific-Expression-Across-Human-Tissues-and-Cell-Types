# Candidate ICR proximity and matched-background enrichment for POE genes.
source("R/counts.R")

read_icr_input <- function(path, fields, aliases = character()) {
  x <- read.delim(path, check.names = FALSE, colClasses = "character", comment.char = "")
  for (original in names(aliases)) {
    target <- aliases[[original]]
    if (original %in% names(x) && !target %in% names(x)) names(x)[names(x) == original] <- target
  }
  missing <- setdiff(fields, names(x))
  if (length(missing)) stop(path, " is missing columns: ", paste(missing, collapse = ", "))
  x <- x[, fields, drop = FALSE]
  x[] <- lapply(x, trimws)
  x
}

normalize_chrom <- function(x) {
  chr <- toupper(sub("^chr", "", x, ignore.case = TRUE))
  if (anyNA(chr) || any(!nzchar(chr))) stop("Missing chromosome label.")
  chr[chr == "MT"] <- "M"
  paste0("chr", chr)
}

check_coordinates <- function(start, end) {
  if (any(!is.finite(start) | !is.finite(end) | start < 1 | end < start |
          start != floor(start) | end != floor(end))) {
    stop("Expected valid 1-based inclusive coordinates.")
  }
}

quantile_bin <- function(x, n_bins) {
  breaks <- unique(quantile(x, seq(0, 1, length.out = n_bins + 1L), names = FALSE))
  if (length(breaks) == 1L) return(rep.int(1L, length(x)))
  cut(x, breaks = breaks, include.lowest = TRUE, labels = FALSE)
}

run_icr_enrichment <- function(genes, candidate_ids, regions, window = 50000L,
                               n_draws = 1000L, seed = 20261130L) {
  genes <- subset(genes, is.finite(n_offspring) & n_offspring >= 20 &
                    is.finite(p_value) & p_value >= 0 & p_value <= 1)
  if (any(!is.finite(genes$total_reads) | genes$total_reads <= 0)) {
    stop("Eligible genes require positive, finite total informative reads.")
  }
  check_coordinates(genes$start, genes$end)
  check_coordinates(regions$start, regions$end)
  candidates <- match(candidate_ids, genes$gene_id)
  if (!length(candidates) || anyNA(candidates)) stop("All candidate genes must be in the eligible background.")
  shared <- intersect(genes$chrom, regions$chrom)
  if (!length(shared)) stop("Gene and ICR tables have no chromosomes in common.")

  # Cumulative endpoints preserve matches to intervals nested within or overlapping others.
  genes$near_icr <- FALSE
  for (chrom in shared) {
    rows <- which(genes$chrom == chrom)
    r <- regions[regions$chrom == chrom, ]
    r <- r[order(r$start), ]
    latest <- findInterval(genes$end[rows] + window, r$start)
    available <- latest > 0L
    matching <- rows[available]
    genes$near_icr[matching] <- cummax(r$end)[latest[available]] >=
      pmax(1, genes$start[matching] - window)
  }

  depth <- genes$total_reads / genes$n_offspring
  gene_length <- genes$end - genes$start + 1
  matching_variables <- data.frame(n_offspring = genes$n_offspring,
                                   mean_allelic_depth = depth, gene_length = gene_length)
  stratum <- paste(quantile_bin(genes$n_offspring, 4L),
                   quantile_bin(log1p(depth), 4L), quantile_bin(log1p(gene_length), 3L), sep = "_")
  needed <- table(stratum[candidates])
  pools <- split(seq_len(nrow(genes)), stratum)
  available <- lengths(pools[names(needed)])
  forced <- available == as.integer(needed)
  if (any(forced)) warning("Some occupied strata have no sampling freedom.")

  set.seed(seed)
  random_hits <- integer(n_draws)
  random_medians <- matrix(NA_real_, nrow = n_draws, ncol = ncol(matching_variables))
  for (b in seq_len(n_draws)) {
    draw <- unlist(lapply(names(needed), function(group) {
      pool <- pools[[group]]
      pool[sample.int(length(pool), needed[[group]], replace = FALSE)]
    }), use.names = FALSE)
    random_hits[b] <- sum(genes$near_icr[draw])
    random_medians[b, ] <- vapply(matching_variables[draw, ], median, numeric(1))
  }

  observed <- sum(genes$near_icr[candidates])
  expected <- mean(random_hits)
  summary <- data.frame(
    n_eligible_genes = nrow(genes), n_candidates = length(candidates),
    n_random_sets = n_draws, window_each_side_bp = window, seed = seed,
    observed_hits = observed, observed_percent = 100 * observed / length(candidates),
    mean_background_hits = expected, mean_background_percent = 100 * expected / length(candidates),
    background_count_q025 = unname(quantile(random_hits, 0.025)),
    background_count_q975 = unname(quantile(random_hits, 0.975)),
    fold_enrichment = if (expected > 0) observed / expected else NA_real_,
    empirical_enrichment_p = (1 + sum(random_hits >= observed)) / (n_draws + 1),
    n_candidates_in_forced_strata = sum(needed[forced])
  )
  diagnostics <- data.frame(
    variable = names(matching_variables),
    candidate_median = vapply(matching_variables[candidates, ], median, numeric(1)),
    mean_random_set_median = colMeans(random_medians),
    random_set_median_q025 = apply(random_medians, 2L, quantile, probs = 0.025),
    random_set_median_q975 = apply(random_medians, 2L, quantile, probs = 0.975)
  )
  # Preserve all matched ICR IDs and one row for each unmatched candidate.
  matches <- lapply(candidates, function(i) {
    hits <- which(regions$chrom == genes$chrom[i] &
                    regions$start <= genes$end[i] + window &
                    regions$end >= pmax(1, genes$start[i] - window))
    if (!length(hits)) hits <- NA_integer_
    data.frame(gene_id = genes$gene_id[i], chrom = genes$chrom[i],
               gene_start = genes$start[i], gene_end = genes$end[i],
               near_icr = genes$near_icr[i], icr_id = regions$icr_id[hits],
               icr_start = regions$start[hits], icr_end = regions$end[hits])
  })
  list(summary = summary, candidate_matches = do.call(rbind, matches),
       random_set_counts = data.frame(draw = seq_len(n_draws), n_overlap = random_hits),
       matching_diagnostics = diagnostics,
       matching_strata = data.frame(stratum = names(needed), n_required = as.integer(needed),
                                    n_available = available, forced_stratum = forced))
}

main <- function(args) {
  if (!length(args) %in% c(4L, 5L) || (length(args) == 5L && args[5] != "bed")) {
    stop("Usage: Rscript R/poe_icr.R background.tsv candidates.tsv icr.tsv output_prefix [bed]")
  }
  genes <- read_icr_input(args[1],
    c("gene_id", "chrom", "start", "end", "n_offspring", "total_reads", "p_value"),
    c(seqname = "chrom", contig = "chrom", start.y = "start",
      n_samples = "n_offspring", p_bb_population = "p_value"))
  candidates <- read_icr_input(args[2], "gene_id")$gene_id
  regions <- read_icr_input(args[3], c("icr_id", "chrom", "start", "end"),
                            c(ID = "icr_id", Chr = "chrom"))
  for (ids in list(genes$gene_id, candidates)) {
    if (anyNA(ids) || any(!nzchar(ids)) || anyDuplicated(ids)) {
      stop("Background and candidate tables must each have nonempty, unique gene IDs.")
    }
  }
  if (anyNA(regions$icr_id) || any(!nzchar(regions$icr_id))) stop("Missing ICR IDs.")
  gene_fields <- c("start", "end", "n_offspring", "total_reads", "p_value")
  genes[gene_fields] <- lapply(genes[gene_fields], as.numeric)
  regions[c("start", "end")] <- lapply(regions[c("start", "end")], as.numeric)
  if (length(args) == 5L) regions$start <- regions$start + 1
  genes$chrom <- normalize_chrom(genes$chrom)
  regions$chrom <- normalize_chrom(regions$chrom)
  results <- run_icr_enrichment(genes, candidates, unique(regions))
  for (name in names(results)) write_tsv(results[[name]], paste0(args[4], "_", name, ".tsv"))
}

if (sys.nframe() == 0L) main(commandArgs(trailingOnly = TRUE))
