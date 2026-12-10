#!/usr/bin/env bash
set -euo pipefail

if [[ $# -ne 6 ]]; then
    echo "Usage: $0 star_index reads_1.fastq.gz reads_2.fastq.gz sample_hets.vcf.gz sample_label output_prefix" >&2
    exit 2
fi
index=$1
read1=$2
read2=$3
vcf=$4
sample=$5
prefix=$6

STAR --runMode alignReads --runThreadN 6 --genomeDir "$index" \
    --twopassMode Basic --alignSJoverhangMin 8 --alignSJDBoverhangMin 1 \
    --limitBAMsortRAM 49306086723 --outFilterMultimapNmax 20 \
    --outFilterMismatchNmax 999 --outFilterMismatchNoverLmax 0.1 \
    --alignIntronMin 20 --alignIntronMax 1000000 --alignMatesGapMax 1000000 \
    --outFilterType BySJout --outFilterScoreMinOverLread 0.33 \
    --outFilterMatchNminOverLread 0.33 --limitSjdbInsertNsj 1200000 \
    --readFilesIn "$read1" "$read2" --readFilesCommand zcat \
    --outFileNamePrefix "${prefix}." --outSAMstrandField intronMotif \
    --outFilterIntronMotifs None --alignSoftClipAtReferenceEnds Yes \
    --quantMode TranscriptomeSAM GeneCounts --outSAMtype BAM Unsorted \
    --outSAMunmapped Within --genomeLoad NoSharedMemory \
    --chimSegmentMin 15 --chimJunctionOverhangMin 15 \
    --chimOutType Junctions WithinBAM SoftClip --chimMainSegmentMultNmax 1 \
    --outSAMattributes NH HI AS nM NM MD vA vG vW \
    --outSAMattrRGline "ID:$sample" "SM:$sample" --waspOutputMode SAMtag \
    --varVCFfile <(gzip -dc -- "$vcf")

# Keep MAPQ 255 alignments other than those with WASP failure tags 2 through 7.
samtools view -h -q 255 "${prefix}.Aligned.out.bam" |
    awk 'BEGIN { FS = "\t" } /^@/ { print; next }
         { for (i = 12; i <= NF; i++) if ($i ~ /^vW:i:[2-7]$/) next; print }' |
    samtools sort -o "${prefix}.wasp.sorted.bam" -
samtools index "${prefix}.wasp.sorted.bam"
