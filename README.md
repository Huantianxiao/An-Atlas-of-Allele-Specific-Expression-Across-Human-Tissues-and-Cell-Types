# TOPMed allele-specific expression atlas

Analysis code for the TOPMed atlas of allele-specific expression (ASE) across human tissues and cell types. The repository includes aggregate source data for Figures 1D, 2C, and 4A/D. Participant-level inputs require controlled access.

## Analysis

Run commands from the repository root. The alignment scripts use bcftools, STAR with WASP, samtools, GATK ASEReadCounter, and phASER. R analyses use VGAM and diptest for modeling, qvalue for GTEx replication, and ggplot2 and hexbin for selected figures. Some exports require Cairo graphics support.

```bash
bash scripts/prepare_sample_vcf.sh cohort.vcf.gz SAMPLE sample_hets.vcf.gz
bash scripts/star_wasp.sh reference/star_index reads_1.fastq.gz reads_2.fastq.gz sample_hets.vcf.gz SAMPLE output
bash scripts/count_ase.sh output.wasp.sorted.bam output.wasp.sorted.bam.bai reference.fa sample_hets.vcf.gz counts.tsv
bash scripts/phaser_counts.sh phased_sample.vcf.gz output.wasp.sorted.bam SAMPLE gencode_v30_features.bed sample_phaser
```

SNP-level count TSVs use `sample`, `variant` (GRCh38 `chr:pos:REF:ALT`), `ref_count`, and `alt_count`. The model uses observations with at least eight reads and reference-allele fractions strictly between 0.02 and 0.98. Run the population model and adjustment separately for each tissue. These outputs correspond to Supplementary Data 1–6 in order: whole blood, lung, PBMCs, T cells, monocytes, and nasal epithelium.

```bash
Rscript R/model_ase.R population tissue_counts.tsv population_raw.tsv
Rscript R/adjust_ase.R population population_adjusted.tsv population_raw.tsv
Rscript R/model_ase.R individual tissue_counts.tsv individual_raw.tsv
Rscript R/adjust_ase.R individual individual_adjusted.tsv individual_raw.tsv
```

For POE, supply a TSV with `sample`, `gene_id`, `paternal_count`, and `maternal_count`. Orient counts to parental origin before fitting. The family-pruning input contains `sample`, `offspring_id`, `father_id`, and `mother_id`.

```bash
Rscript R/poe_model.R poe_counts.tsv poe_observed.tsv
Rscript R/poe_permutation.R run poe_counts.tsv poe_observed.tsv poe_null.tsv 1 1000
Rscript R/poe_permutation.R summarize poe_observed.tsv poe_empirical.tsv poe_null.tsv
Rscript R/poe_family_pruned.R poe_counts.tsv pedigree.tsv poe_observed.tsv poe_pruned
Rscript R/poe_icr.R poe_observed_annotated.tsv poe_empirical.tsv icr.tsv poe_icr
Rscript R/gene_iase.R fit poe_counts.tsv gene_iase_raw.tsv
Rscript R/gene_iase.R adjust poe_counts.tsv gene_iase gene_iase_raw.tsv
Rscript R/depth_matched_agreement.R blood_nasal.tsv whole_blood=wb_counts.tsv nasal=nasal_counts.tsv
```

For ICR enrichment, annotate the full POE results with `chrom`, `start`, and `end`. The ICR TSV uses `icr_id`, `chrom`, `start`, and `end`. Use the same genome build and 1-based inclusive coordinates, or append `bed` for 0-based, half-open ICR intervals.

## Figures

```bash
Rscript R/figure_1bc.R B fhs_wasp_bias.tsv Figure_1B.pdf
Rscript R/figure_1bc.R C whole_blood_before_ratio_filter.tsv Figure_1C.pdf
Rscript R/figure_1d.R data/figure_1d_pase_counts.csv Figure_1D
Rscript R/figure_2ab.R blood topmed_blood_adjusted.tsv gtex_blood_raw.tsv Figure_2A
Rscript R/figure_2ab.R lung topmed_lung_adjusted.tsv gtex_lung_raw.tsv Figure_2B
Rscript R/figure_2c.R data/figure_2c_enrichment.csv Figure_2C
Rscript R/figure_3a.R whole_blood_population.tsv Figure_3A.pdf
Rscript R/figure_3d.R whole_blood_population.tsv xchr_heterozygotes.tsv Figure_3D.pdf
Rscript R/plot_ase_scatter.R individual_plot.tsv population_plot.tsv panels Fig3B=rs8132 Fig3E=rs1207613 Fig3G=rs2230488 Fig4B=rs3738725 Fig4C=rs73881945 Fig4F=rs273259 Fig5A=rs1133071 Fig5C=rs35058101 Fig6G=rs3738676
Rscript R/plot_ase_histograms.R individual_plot.tsv population_plot.tsv panels pdf Fig3C=rs8132 Fig3F=rs1207613 Fig3H=rs2230488 Fig5B=rs1133071 Fig5D=rs35058101
Rscript R/figure_4ad.R data/figure_4ad_qtl_overlap.csv Figure_4AD.pdf
Rscript R/figure_5e.R plot padi2_two_snps.vcf.gz padi2_counts.tsv Figure_5E.pdf --chromosome-wide-phase
Rscript R/figure_5e.R model padi2_two_snps.vcf.gz padi2_counts.tsv padi2_model_tests.tsv --chromosome-wide-phase
Rscript R/figure_6_poe.R poe_plot_counts.tsv panels
Rscript R/supplementary_figure_2.R topmed_blood_adjusted.tsv Supplementary_Figure_2
Rscript R/supplementary_figure_3.R chr1:17067553:T:A fhs_counts.tsv whi_counts.tsv copdgene_counts.tsv Supplementary_Figure_3.pdf
```

| Panels | Input notes |
| --- | --- |
| 1B–C | Supply paired `before_wasp` and `after_wasp` fractions of non-tied sites favoring the reference allele for 1B, and pre-filter allele counts for 1C. |
| 2A–B | Use tissue-matched TOPMed adjusted and GTEx raw population-model results. |
| 3A, 3D, Supplementary 2 | Use whole-blood population dispersion estimates. For 3D, supply X-linked observations with `variant` and `sex_code` and optionally `rsid`. The original screen retained SNPs with fewer than three observations coded 1. |
| Scatter plots and histograms | Supply the adjusted individual and population results. Attach raw `binomial_p_value` to the complete individual testing family for scatter plots, and add `rsid` to the population table to use the example commands. |
| 4A/D | The plotting CSV comes from the included Excel workbook. Percentages use the within-bin denominators. The whole-blood bins below MAF 0.01 are combined by summing counts before division. |
| 5E | Supply the two-site phased GRCh38 VCF and rs35058101 counts with `ref_allele` and `alt_allele`. Use `--chromosome-wide-phase` only when the input phasing supports cross-site phase in the absence of phase-set tags. |
| 6C/D, 6E/F, 6K/L | Use parent-oriented gene counts with `gene_name`, or append the exact BMP8A, PPIEL, and SNU13 gene IDs in that order. |
| Supplementary 3 | Supply separate quality-controlled count tables for FHS, WHI, and COPDGene. |

Supplementary Figure 1 shows heterozygous-site counts per sample by tissue. Supplementary Figure 4 shows informative haplotype-block counts per offspring. Both histograms use controlled-access participant-level data.

### Figure provenance

- **Figure 1A** was designed by the author with ChatGPT assistance in drawing the flowchart.
- **Figures 4E and 6A** were drawn in Microsoft Word.
- **Figure 6B** was extracted from the UCSC Genome Browser.
- **Figures 6I–J** were extracted from the GTEx Portal using rs3738676.
