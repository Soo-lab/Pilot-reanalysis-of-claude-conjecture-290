#!/usr/bin/env bash
# Stage 4: find positions where our samples differ from the reference genome.
#
# How it works: samtools mpileup stacks up every read covering each position,
# bcftools call decides whether the disagreement is real. We call all 10 samples
# together ("joint calling") so that a position variant in one sample is also
# reported for the others. That matters here: our whole question is "does
# sample B share sample A's mutation?", and "no reads support it" is a very
# different answer from "we never looked".
#
# Thresholds are set in THRESHOLDS below and echoed to the log, so nothing is silent.
set -euo pipefail
cd "$(dirname "$0")/.."
REF=data/ref/GRCm39.fa
OUT=results/variants
LOG=logs/03_call_variants.log
mkdir -p "$OUT"

MIN_BQ=20        # ignore bases the machine is unsure about (<99% confident)
MIN_MQ=20        # ignore reads that could have come from several genome locations
MAX_DP=2000      # skip pileups this deep: they are repeats/rRNA, not real genes

CRAMS=$(ls data/cram/*.cram)
N=$(echo "$CRAMS" | wc -l | tr -d ' ')
{
  echo "=== start $(date -u +%FT%TZ)"
  echo "samples:  $N"
  echo "bcftools: $(bcftools --version | head -1)"
  echo "genome:   GRCm39 Ensembl 113"
  echo "THRESHOLDS min_base_quality=$MIN_BQ min_mapping_quality=$MIN_MQ max_depth=$MAX_DP"
  echo "mode:     joint calling across all samples"
} | tee "$LOG"

bcftools mpileup -f "$REF" -q "$MIN_MQ" -Q "$MIN_BQ" -d "$MAX_DP" \
         --annotate FORMAT/AD,FORMAT/DP,INFO/AD \
         --threads 4 -Ou $CRAMS 2>> "$LOG" \
  | bcftools call -m -v -Oz -o "$OUT/raw.vcf.gz" --threads 4 2>> "$LOG"
bcftools index -t "$OUT/raw.vcf.gz"

echo "raw variant sites: $(bcftools index -n "$OUT/raw.vcf.gz")" | tee -a "$LOG"
echo "=== end $(date -u +%FT%TZ)" | tee -a "$LOG"
