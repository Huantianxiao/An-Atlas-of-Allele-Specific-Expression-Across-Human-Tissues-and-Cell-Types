#!/usr/bin/env bash
set -euo pipefail

if [[ $# -ne 5 ]]; then
    echo "Usage: $0 wasp.sorted.bam bam_index reference.fa sample_hets.vcf.gz counts.tsv" >&2
    exit 2
fi
gatk ASEReadCounter -I "$1" --read-index "$2" -R "$3" -V "$4" -O "$5" \
    --min-depth 8 --min-mapping-quality 255 --min-base-quality 10
