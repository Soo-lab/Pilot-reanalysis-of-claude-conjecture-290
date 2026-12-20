#!/usr/bin/env bash
# Stage 3 prep: build the HISAT2 alignment index for GRCm39.
# The index is a searchable version of the genome: without it, finding where a
# 150-base read belongs among 2.7 billion bases would be hopelessly slow.
# Runs once. Takes 1-2 hours. Needs ~8 GB RAM and ~6 GB disk.
set -euo pipefail
cd "$(dirname "$0")/.."
REF=data/ref
LOG=logs/01_index_build.log
{
  echo "start:  $(date -u +%FT%TZ)"
  echo "genome: $(cat $REF/SOURCE.txt | head -1)"
  echo "md5:    $(grep MD5 $REF/SOURCE.txt)"
  echo "hisat2: $(hisat2 --version | head -1)"
} > "$LOG"
# hisat2-build cannot read gzip, so decompress once and keep the plain FASTA:
# samtools and bcftools need the plain FASTA later anyway.
[ -f "$REF/GRCm39.fa" ] || gunzip -k "$REF/GRCm39.fa.gz"
samtools faidx "$REF/GRCm39.fa"                      # index for random access by position
hisat2-build -p 10 "$REF/GRCm39.fa" "$REF/GRCm39" >> "$LOG" 2>&1
echo "end:    $(date -u +%FT%TZ)" >> "$LOG"
ls -lh "$REF"/GRCm39*.ht2 >> "$LOG"
