#!/usr/bin/env bash
set -euo pipefail

if [[ $# -ne 3 ]]; then
    echo "Usage: $0 cohort.vcf.gz sample_label sample_hets.vcf.gz" >&2
    exit 2
fi

# Subset first so the heterozygosity filter applies to this sample only.
bcftools view -s "$2" -f PASS -m2 -M2 -v snps -Ou "$1" |
    bcftools view -g het -Ou |
    bcftools norm -d exact -Ou |
    bcftools sort -Oz -o "$3"
bcftools index -t "$3"
