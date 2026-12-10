# Allele-specific expression analysis

This repository contains the core analysis code extracted from the TOPMed allele-specific expression (ASE) study scripts. It uses explicit file paths and removes cohort-specific job submission and sample-matching steps. The aggregate source data for Figures 1D, 2C, and 4A/D are included. Use authorized access to obtain the participant-level inputs described in the manuscript.

## Alignment, allelic counts, and haplotypic counts

The shell scripts use Bash and expect bcftools, STAR with WASP support, samtools, GATK ASEReadCounter, and phASER on the PATH. The supplied scripts used STAR 2.6.1c and phASER 1.0.1. Input references, reads, and variant coordinates must use the same genome build and contig naming convention. Use a reference FASTA with its sequence dictionary and FASTA index, a coordinate-sorted BAM with its index, and a BGZF-compressed VCF with its index.

```bash
bash scripts/prepare_sample_vcf.sh cohort.vcf.gz SAMPLE sample_hets.vcf.gz
bash scripts/star_wasp.sh reference/star_index reads_1.fastq.gz reads_2.fastq.gz sample_hets.vcf.gz SAMPLE output
bash scripts/count_ase.sh output.wasp.sorted.bam output.wasp.sorted.bam.bai reference.fa sample_hets.vcf.gz counts.tsv
bash scripts/phaser_counts.sh phased_sample.vcf.gz output.wasp.sorted.bam SAMPLE gencode_v30_features.bed sample_phaser
```

- `prepare_sample_vcf.sh` extracts and indexes the PASS biallelic heterozygous SNPs for one sample. Use an already phased cohort VCF when preparing the sample VCF for phASER.
- `star_wasp.sh` aligns paired reads and produces a WASP-filtered, sorted, indexed BAM for downstream counting. The VCF contains the sample's heterozygous sites.
- `count_ase.sh` produces raw GATK allele counts with minimum depth 8, minimum mapping quality 255, and minimum base quality 10. It uses GATK's default duplicate-read filter.
- `phaser_counts.sh` starts with an already phased sample VCF. It produces haplotypic counts and aggregates them using GENCODE v30 gene features. Parental-origin assignment and gene-level POE testing are separate steps.

## SNP-level modeling

Run the R commands from the repository root. Install `VGAM` and `diptest` first. The beta-binomial models use `VGAM`, and the population-level output includes Hartigan's Dip statistic and its P value.

Prepare one tab-delimited count table per tissue or cohort. Supply the following columns for quality-controlled heterozygous sites.

| Column | Contents |
| --- | --- |
| `sample` | Participant identifier within the analysis. Use the same identifier across paired tissue files. |
| `variant` | Allele-resolved variant key used consistently across participants and tissues, such as `chr1:101:A:G` on GRCh38. |
| `ref_count`, `alt_count` | Nonnegative integer counts for the reference and alternate alleles. |

Prepare this table from the per-sample GATK outputs after the upstream variant and sample QC described in the manuscript. For GTEx, use the authorized allelic count data and map `VARIANT_ID`, `REF_COUNT`, and `ALT_COUNT` to `variant`, `ref_count`, and `alt_count`, respectively, and supply a participant identifier. Convert GTEx keys such as `chr1_101_A_G_b38` to `chr1:101:A:G` before fitting.

```bash
Rscript R/model_ase.R population topmed_tissue_counts.tsv topmed_raw.tsv
Rscript R/adjust_ase.R population topmed_adjusted.tsv topmed_raw.tsv
Rscript R/model_ase.R individual topmed_tissue_counts.tsv individual_raw.tsv
Rscript R/adjust_ase.R individual individual_adjusted.tsv individual_raw.tsv
Rscript R/model_ase.R population gtex_whole_blood_counts.tsv gtex_raw.tsv
```

The model retains observations with at least eight informative reads and reference fractions strictly between 0.02 and 0.98. Variants require at least five eligible participants. Population-level inference uses a Wald test of the logit-scale intercept, corresponding to a mean reference fraction of 0.5. The individual-level test uses the fitted SNP-specific dispersion under a reference fraction of 0.5.

To split model fitting into jobs, append a 1-based inclusive variant interval to `model_ase.R` and use the same input table in every job. Pass all raw chunk outputs from the same tissue to `adjust_ase.R` together. Population-level ASE and Dip test P values are adjusted separately with Benjamini–Hochberg across variants. Individual-level ASE P values use Bonferroni adjustment within each participant.

### Supplementary Data 1–6

`R/model_ase.R population` generates the SNP-level population ASE (pASE) results
reported in Supplementary Data 1–6. `R/adjust_ase.R population` adds the
within-tissue BH-adjusted P values for pASE and the Dip test. Run both commands
separately for each tissue or cell type listed below. The individual-mode commands
produce the separate SNP-level iASE results.

| Supplementary Data | Tissue or cell type |
| --- | --- |
| 1 | Whole blood |
| 2 | Lung |
| 3 | Peripheral blood mononuclear cells (PBMCs) |
| 4 | T cells |
| 5 | Monocytes |
| 6 | Nasal epithelium |

## Figure 1B–C WASP comparison and allelic-ratio filtering

`R/figure_1bc.R` draws the two panels using base R and Cairo graphics
support. Run from the repository root.

```bash
Rscript R/figure_1bc.R B fhs_wasp_bias.tsv Figure_1B.pdf
Rscript R/figure_1bc.R C whole_blood_before_ratio_filter.tsv Figure_1C.pdf
```

- **Figure 1B.** Supply one row per participant with `before_wasp` and
  `after_wasp` columns. For each condition, the input is the fraction of
  non-tied heterozygous sites where the reference count exceeds the
  alternate count. The script also accepts the original three-column
  layout with a participant ID followed by the before and after fractions.
  It prints the mean fraction for each condition.
- **Figure 1C.** Supply one row per eligible individual–SNP observation
  before applying the allelic-ratio filter, with `ref_count` and `alt_count`
  columns (or the original `refCount` and `altCount` names). The plot shows
  the reference and alternate read counts up to 5,200 reads per axis. It
  aggregates all in-range observations into a raster density layer to
  keep the PDF small. The red lines show reference-allele fractions of
  0.02 and 0.98. The script prints the fraction meeting the inclusive
  exclusion thresholds across the full input, including observations
  outside the plotted range.

## Figure 1D pASE discovery counts

`R/figure_1d.R` plots the number of population-level ASE SNPs at
BH-FDR < 0.01 across the six tissues and cell types in the source CSV.
Run from the repository root with base R and Cairo graphics support.

```bash
Rscript R/figure_1d.R data/figure_1d_pase_counts.csv Figure_1D
```

The script preserves the CSV row order and exports a PDF, SVG, and
600-dpi PNG.

## GTEx replication and Figure 2A–B

`R/figure_2ab.R` generates the whole-blood (A) and lung (B) replication panels.
Install the Bioconductor package `qvalue` and the CRAN packages `ggplot2`,
`hexbin`, and `scales`, then run the script separately for each tissue.

```bash
Rscript R/figure_2ab.R blood topmed_blood_adjusted.tsv gtex_blood_raw.tsv Figure_2A
Rscript R/figure_2ab.R lung topmed_lung_adjusted.tsv gtex_lung_raw.tsv Figure_2B
```

Use the tissue-matched TOPMed output from `R/adjust_ase.R population` and the
corresponding GTEx output from `R/model_ase.R population`. Supply the complete
TOPMed results after within-tissue BH adjustment. Each input needs an
allele-resolved GRCh38 SNP key in `variant` (for example, `chr1:101:A:G`) and
`effect_size`. The TOPMed table also needs `ase_fdr`. The GTEx table also needs
`z_value`, `p_value`, and `n_samples`. The model output supplies these columns
and uses the signed Wald statistic for `z_value`.

The script matches TOPMed discoveries (BH-FDR < 0.01) to testable GTEx SNPs
by position and allele pair. It aligns the GTEx effect and signed statistic to
the TOPMed reference allele before calculating one-sided replication P values.
The output prefix identifies a PDF panel and a `_statistics.tsv` file with the
discovery and testable counts, directional pi1, Spearman correlation, and
effect-direction concordance. Both cohorts must use GRCh38 and the same strand.

## Figure 2C annotation enrichment

`R/figure_2c.R` recreates the annotation-enrichment panel from the
included aggregate CSV. Run from the repository root with base R and Cairo support.

```bash
Rscript R/figure_2c.R data/figure_2c_enrichment.csv Figure_2C
```

The script takes annotation labels, fold changes, and P values directly
from `Category`, `fold_change`, and `pValue`. Bars are ordered by decreasing
fold change. The dashed line marks a fold change of 1, and `**` marks
P < 0.001 and (fold change > 1.2 or < 0.8). Bar colors show `-log10(P)`
capped at 300. P values recorded as zero receive the darkest color.
The script exports PDF, SVG, and a 600-dpi PNG.

## Figure 3A whole-blood dispersion histogram

`R/figure_3a.R` plots the SNP-specific beta-binomial dispersion estimates
from the full whole-blood population-model output, regardless of pASE or
Dip-test significance. Supply a TSV with one row per `variant` and a
`rho` column. The original `grch38_snp` column name is also accepted.
Run from the repository root with base R and Cairo graphics support.

```bash
Rscript R/figure_3a.R whole_blood_population.tsv Figure_3A.pdf
```

The dashed line marks `rho = 0.05`. The annotations count estimates
strictly above 0.05 and 0.30 across all valid input SNPs. The displayed
horizontal range is 0–0.60.

## Figure 3D X-linked and autosomal dispersion

`R/figure_3d.R` plots whole-blood SNP-specific beta-binomial dispersion
with one violin and box plot per chromosome group. Run from the repository
root with base R and Cairo graphics support.

```bash
Rscript R/figure_3d.R whole_blood_population.tsv xchr_heterozygotes.tsv Figure_3D.pdf
```

- **Population table.** Supply one row per allele-resolved `variant`
  with `rho`, using the whole-blood population-model output. The
  `grch38_snp` name is also accepted. Chromosomes are read from
  `contig`, if present, or from the variant key. The autosomal group
  includes chromosomes 1–22. X and 23 are accepted as chromosome X.
- **X-linked observations.** Supply one row per heterozygous
  participant–SNP observation with the same `variant` key and a
  `sex_code` column joined from the original study metadata. The
  original names `grch38_snp` and `y` are also accepted. Only codes 1
  and 2 contribute to the screen. It retains SNPs with fewer than
  three observations coded 1, as in the original plot script. Include
  `rsid` (or `variantID`) to apply the original rsID-based screen.
  Without that column, the screen is applied by allele-resolved SNP key.

The script counts each retained allele-resolved variant once, uses all valid
dispersion estimates in each group, and prints the group sizes and medians.
This filter permits one or two observations coded 1 for a retained SNP.

## Allelic read-count scatter plots

`R/plot_ase_scatter.R` generates the scatter plots for Figures 3B/E/G,
4B/C/F, and 5A/C. Run it from the repository root with R and two
tab-delimited files from the same tissue. Supply one `panel=variant` argument
per PDF. Use the GRCh38 key or a unique rsID from the optional `rsid` column
in the population table.

```bash
Rscript R/plot_ase_scatter.R individual_plot.tsv population_plot.tsv panels Fig3B=rs8132 Fig3E=rs1207613 Fig3G=rs2230488
Rscript R/plot_ase_scatter.R individual_plot.tsv population_plot.tsv panels Fig4B=rs3738725 Fig4C=rs73881945 Fig4F=rs273259
Rscript R/plot_ase_scatter.R individual_plot.tsv population_plot.tsv panels Fig5A=rs1133071 Fig5C=rs35058101
```

- **Individual input.** Use the full within-individual SNP testing family,
  with one row per `sample` and `variant`, `ref_count`, `alt_count`, raw
  binomial P values in `binomial_p_value`, and adjusted beta-binomial P
  values in `p_bonferroni` from the same testing family. Join the raw binomial
  results to the adjusted individual-mode output by sample and variant. The
  script multiplies the binomial P value by the number of distinct tested
  SNPs for that individual before selecting observations for plotting.
- **Population input.** Use the adjusted population-mode output with
  `variant`, `mu`, `mu_lower`, `mu_upper`, `n_samples`, `rho`, `p_value`,
  `ase_fdr`, and `dip_p_value`. Add `rsid` for the commands above, or use
  allele-resolved keys on the command line. Both files must use matching
  `chrom:position:REF:ALT` keys and allele orientation. The original study
  column names, including `grch38_snp`, `variantID`, `ase_pval`, and
  `BF_p_bb_individual`, are also accepted.

Each PDF shows participant-level counts and a dashed line for equal
allelic counts. Colors indicate individual-level significance at
Bonferroni-adjusted P < 0.05. The legend shows the categories present.
Population-level results provide the panel header.

### Allelic-fraction histograms for Figure 3C/F/H and Figure 5B/D

`R/plot_ase_histograms.R` uses the same participant–SNP observations as the
companion scatter plots. It computes the reference-allele fraction as
`ref_count / (ref_count + alt_count)` and includes all eligible plotted
observations regardless of individual test significance. Run from the
repository root with base R and Cairo graphics support.

```bash
Rscript R/plot_ase_histograms.R individual_plot.tsv population_plot.tsv panels pdf Fig3C=rs8132 Fig3F=rs1207613 Fig3H=rs2230488 Fig5B=rs1133071 Fig5D=rs35058101
```

Figure 3C/F/H show density histograms and kernel density estimates. The dashed
reference curve uses a normal approximation to binomial sampling at the mean
observed fraction and rounded mean informative depth. Its peak is scaled to
the observed histogram for display. Figure 5B/D show count histograms with
two and three k-means clusters, respectively. Cluster colors are ordered by
increasing cluster center. These clusters are descriptive. Use `svg` or
`png` in place of `pdf` to change the export format.

## Figure 4A/D cis-QTL overlap by minor allele frequency

`R/figure_4ad.R` plots the percentage of pASE SNPs overlapping reported
cis-eQTLs (A) or cis-sQTLs (D) from the aggregate counts. The original
workbook is included as `data/summary_overlap_eQTL_sQTL.xlsx`.
`data/figure_4ad_qtl_overlap.csv` transcribes the overlap counts, pASE
denominators, and displayed percentages from both workbook sheets.
The CSV can be plotted with base R and Cairo graphics support.

```bash
Rscript R/figure_4ad.R data/figure_4ad_qtl_overlap.csv Figure_4AD.pdf
Rscript R/figure_4ad.R data/figure_4ad_qtl_overlap.csv Figure_4A.pdf A
Rscript R/figure_4ad.R data/figure_4ad_qtl_overlap.csv Figure_4D.pdf D
```

Percentages are calculated as 100 times the overlap count divided by the
pASE count within each tissue and MAF bin. Below MAF 0.01, the whole-blood
numerators and denominators are summed across the three workbook bins
before division. The plot uses the reported within-bin denominators. Their
sums are 4–24 SNPs below the workbook's `All` denominators, depending on the
tissue. The `All` rows are retained in the CSV for reference. Zero reported
overlaps in the lowest MAF bin outside whole blood reflect the reporting
threshold of the cis-QTL resources. Use a `.svg` or `.png` output filename
for those formats.

## Figure 5E phased haplotypes at PADI2

`R/figure_5e.R` joins rs35058101 whole-blood allele counts to phased
genotypes at rs35058101 and rs2235911 and produces the Figure 5E PDF.
Use a sample-containing two-site GRCh38 VCF extracted from the original
chromosome-wide phased VCF. Preserve the allele coding, participant IDs,
and phase information when extracting the sites. The counts TSV must
contain only rs35058101, with one row per participant and columns
`sample`, `ref_allele`, `alt_allele`, `ref_count`, and `alt_count`.
The study columns `TOPMed_id`, `refAllele`, `altAllele`, `refCount`,
and `altCount` are also accepted.

```bash
Rscript R/figure_5e.R plot padi2_two_snps.vcf.gz padi2_counts.tsv Figure_5E.pdf --chromosome-wide-phase
Rscript R/figure_5e.R model padi2_two_snps.vcf.gz padi2_counts.tsv padi2_model_tests.tsv --chromosome-wide-phase
```

The `plot` command uses `ggplot2`. The `model` command uses `VGAM` to
compare intercept-only, additive phase-contrast, and four-group beta-binomial
models on the same observations. Both commands require phased rs35058101
heterozygotes and at least eight informative RNA reads. Counts are reoriented
to the T allele using the input allele labels. For double heterozygotes,
different recorded phase sets are always excluded. Use
`--chromosome-wide-phase` only when the original phasing establishes
consistent cross-site phase for samples missing a phase-set tag. This
option reproduces the study's phase assumption.

## Figure 6 parent-of-origin plots

`R/figure_6_poe.R` generates the paternal-versus-maternal count scatter
plots and paired count boxplots for BMP8A (C/D), PPIEL (E/F), and
SNU13 (K/L). Provide a tab-delimited table with one row per offspring
and gene from the figure's analysis subset. Counts must already be
oriented to the parental alleles.

```bash
Rscript R/figure_6_poe.R poe_plot_counts.tsv panels
Rscript R/plot_ase_scatter.R individual_plot.tsv population_plot.tsv panels Fig6G=rs3738676
```

The gene table needs `sample`, `gene_id`, `paternal_count`, and
`maternal_count`. Include `gene_name` for symbol lookup, or supply the
three exact gene IDs in BMP8A, PPIEL, and SNU13 order after `panels` in
the command. The original `TOPMed_id`, `name`, `aCount`, and `bCount`
columns are accepted if the counts are already parent-oriented.
When present, `gw_phased` is used to retain rows with confirmed phase
(`gw_phased = 1`). The gene plots require at least eight combined
informative reads per offspring and gene. Figure 6G uses the same
input format and significance coding as Figure 4B/C.

## Figure provenance

| Panel | Source and preparation |
| --- | --- |
| Figure 1A | The author designed the study workflow and used ChatGPT to assist with drawing the flowchart. |
| Figure 4E | The author drew the splicing schematic in Microsoft Word. |
| Figure 6A | The author drew the parent-of-origin schematic in Microsoft Word. |
| Figure 6B | The panel was extracted from the UCSC Genome Browser. |
| Figures 6I–J | The BMP8A and PPIEL whole-blood panels were extracted from the GTEx Portal by searching for rs3738676. |

## Supplementary Figures 1 and 4

Supplementary Figure 1 shows histograms of the number of heterozygous sites
per sample, grouped by tissue or cell type. Supplementary Figure 4 shows a
histogram of the number of informative haplotype blocks per offspring in the
trio-based ASE analysis. These histograms use participant-level counts.
The underlying count tables are available through controlled access.

## Supplementary Figure 2

`R/supplementary_figure_2.R` uses `ggplot2` to generate the two whole-blood
dispersion plots from the full population-mode output, including SNPs
regardless of pASE significance. The TSV needs `variant` (or `contig`),
`rho`, `total_reads`, and `n_samples`. Chromosome labels 1–22 are
autosomes and X or 23 denotes chromosome X.

```bash
Rscript R/supplementary_figure_2.R topmed_blood_adjusted.tsv Supplementary_Figure_2
```

The script writes two 300-dpi PNGs. Panel A plots dispersion against mean
informative depth (`total_reads / n_samples`) with a view of 8–1,000 reads.
Panel B plots dispersion against the number of informative heterozygotes.
Both panels show autosomes and X-linked SNPs separately, with logarithmic
horizontal axes.

### QQ diagnostics

`R/qq_diagnostics.R` reproduces the supplied QQ diagnostics for a single
tissue. Run it on population- or individual-mode model output. It uses raw
P values and displays the genomic inflation factor in each panel. For
population results, it plots the pASE and Dip P values on separate pages.
For individual results, it plots the beta-binomial iASE P values.

```bash
Rscript R/qq_diagnostics.R population topmed_blood_adjusted.tsv blood_population_qq.pdf
Rscript R/qq_diagnostics.R individual individual_adjusted.tsv blood_individual_qq.pdf
```

## Supplementary Figure 3

`R/supplementary_figure_3.R` reuses the Figure 3B scatter-plot code for
rs35058101 in whole blood from FHS, WHI, and COPDGene. The input is one
quality-controlled count table per cohort, with `sample`, `variant`,
`ref_count`, and `alt_count` as described under SNP-level modeling.
The output is a three-panel PDF with black points, cohort titles, and
dashed equal-count lines.

```bash
Rscript R/supplementary_figure_3.R chr1:17067553:T:A fhs_counts.tsv whi_counts.tsv copdgene_counts.tsv Supplementary_Figure_3.pdf
```

## Read-depth-matched tissue comparisons

Provide two or three count tables with quality control already applied and allele coding harmonized across tissues. The script matches participants and variants across all supplied tissues, requires at least eight informative reads per tissue and five matched donors per variant, and downsamples to the smallest depth within each matched observation. It reports SNP-weighted Pearson correlations and percentile confidence intervals from 1,000 donor-level bootstrap resamples.

```bash
Rscript R/depth_matched_agreement.R blood_nasal.tsv whole_blood=wb_counts.tsv nasal=nasal_counts.tsv
Rscript R/depth_matched_agreement.R blood_cells.tsv PBMC=pbmc_counts.tsv T_cell=t_counts.tsv monocyte=mono_counts.tsv
```

## Gene-level parent-of-origin expression

Use a tab-delimited table with one row per offspring and gene and columns
`sample`, `gene_id`, `paternal_count`, and `maternal_count`.
Supply gene-level counts already oriented to the paternal and maternal haplotypes
using the trio-based assignments. In the study's gene count object these correspond
to the participant ID, `name`, and the paternal- and maternal-oriented `aCount` and
`bCount` columns. Confirm this orientation before preparing the input.

```bash
Rscript R/poe_model.R poe_counts.tsv poe_observed.tsv
Rscript R/poe_permutation.R run poe_counts.tsv poe_observed.tsv poe_null_1_500.tsv 1 500
Rscript R/poe_permutation.R run poe_counts.tsv poe_observed.tsv poe_null_501_1000.tsv 501 1000
Rscript R/poe_permutation.R summarize poe_observed.tsv poe_empirical.tsv poe_null_1_500.tsv poe_null_501_1000.tsv
Rscript R/poe_family_pruned.R poe_counts.tsv pedigree.tsv poe_observed.tsv poe_pruned
```

- **Primary model.** Retains offspring–gene observations with at least eight informative
  reads, including observations with paternal fractions of 0 or 1. Reports
  beta-binomial Wald statistics and BH-adjusted P values across testable genes with
  at least 20 informative offspring. Candidates have BH FDR below 0.01. Strong
  bias is defined by a fitted paternal fraction below 0.2 or above 0.8.
- **Candidate-gene permutations.** Uses the primary candidate set. Each permutation
  starts with the same observed counts and swaps labels for each offspring with
  probability 0.5 across all of their genes together. Preserve the input row order
  across jobs for reproducible swaps. The summary requires 1,000 valid fits per
  candidate and computes the empirical P value as `(b + 1) / 1001`, where `b`
  counts permutation Wald P values at least as small as the observed value.
- **Nuclear-family-pruned sensitivity.** The pedigree TSV must contain `sample`,
  `offspring_id`, `father_id`, and `mother_id`. Use the same `sample` identifier
  as in the count table. Trio members must be coded in the same pedigree ID
  system. The script greedily retains trios that share no recorded members, refits
  genes with at least five offspring, and uses the 20-offspring threshold for FDR
  and comparison with the primary analysis. More distant relatives may remain.

The POE scripts start from parent-oriented gene counts supplied after trio
phasing and count orientation.

### POE enrichment near imprinting control regions

`R/poe_icr.R` maps candidate POE genes to candidate imprinting control
regions (ICRs) and tests enrichment against matched random gene sets.

```bash
Rscript R/poe_icr.R poe_observed_annotated.tsv poe_empirical.tsv icr.tsv poe_icr
```

- **Background.** Annotate the full `poe_model.R` output with gene-body
  `chrom`, `start`, and `end` by `gene_id`. Keep one row per gene.
  The analysis uses `gene_id`, the coordinates, `n_offspring`, `total_reads`,
  and `p_value`. The original background names `seqname`, `start.y`,
  `n_samples`, and `p_bb_population` are also accepted. Preserve the
  background row order to reproduce the seeded draws.
- **Candidates.** Supply the final set of candidate `gene_id` values.
  Use the same identifiers in both files, including any version suffixes.
- **Regions.** The headered ICR TSV needs `icr_id`, `chrom`, `start`, and
  `end` (or the original names `ID`, `Chr`, `start`, and `end`).
  Coordinates must use the same assembly as the gene annotation and
  be 1-based inclusive. Append `bed` to the command for 0-based,
  half-open ICR coordinates in a headered TSV.

A gene is ICR-proximal if its body overlaps an ICR or comes within 50 kb
of one. Each gene contributes at most once to the count. The background
includes genes with valid POE P values and at least 20 informative
offspring. The script generates 1,000 sets by sampling without replacement
within joint quantile strata of offspring count, mean informative allelic
depth, and gene-body length. Candidate genes remain eligible for sampling.
The outputs record candidate–ICR matches, enrichment, counts from the
random sets, and matching diagnostics.

## Individual-level gene ASE in FHS offspring

`gene_iase.R` uses the same parent-oriented count table as the POE analysis. It
requires at least eight reads per offspring–gene observation and at least five
eligible offspring per gene. Fractions of 0 and 1 are retained. It estimates a
gene-specific dispersion across offspring and tests each offspring–gene observation
against a paternal fraction of 0.5 using a two-sided beta-binomial P value in log
space. Failed fits retain their rows and status codes.

```bash
Rscript R/gene_iase.R fit poe_counts.tsv gene_iase_raw.tsv
Rscript R/gene_iase.R adjust poe_counts.tsv gene_iase gene_iase_raw.tsv
```

For chunked fitting, append the inclusive gene bounds to `fit` and supply all raw
chunks to `adjust`. The adjustment checks complete coverage against the input
count table and applies Bonferroni correction across all planned genes within
each offspring. It reports adjusted tests and the number of offspring with
significant ASE per gene. Keep offspring-level outputs within the controlled-access
analysis environment.
