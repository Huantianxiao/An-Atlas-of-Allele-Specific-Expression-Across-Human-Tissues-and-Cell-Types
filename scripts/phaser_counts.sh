#!/usr/bin/env bash
set -euo pipefail

if [[ $# -ne 5 ]]; then
    echo "Usage: $0 phased_sample.vcf.gz wasp.sorted.bam sample_label gencode_v30_features.bed output_prefix" >&2
    exit 2
fi
phased_vcf=$1
bam=$2
sample=$3
features=$4
prefix=$5

phaser.py --vcf "$phased_vcf" --bam "$bam" --sample "$sample" \
    --paired_end 1 --mapq 255 --baseq 10 --threads 4 --o "$prefix"
phaser_gene_ae.py --haplotypic_counts "${prefix}.haplotypic_counts.txt" \
    --features "$features" --o "${prefix}.gene_ae.txt"
