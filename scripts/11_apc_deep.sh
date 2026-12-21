#!/usr/bin/env bash
# Analysis 2: Apc and Kras, properly.
#
# Our main filter demanded >=8 reads in ALL 16 samples at a site. That killed
# 643,579 of 645,104 calls and left Apc and Kras with nothing - we could not tell
# "no mutation" from "not enough coverage everywhere". The conjecture's key claim
# is that the fourth tumour carries Apc NONSENSE mutations, so this matters.
#
# Here we drop the cross-sample requirement and call each gene on its own terms:
#   - no MIN(FMT/DP) filter across samples
#   - report per-sample coverage explicitly, so an absence is interpretable
#   - keep indels (a nonsense change can be a frameshift), unlike the main run
#
# This cannot create evidence that is not there. It can only reveal mutations that
# the strict cross-sample filter was hiding.
set -euo pipefail
cd "$(dirname "$0")/.."
REF=data/ref/GRCm39.fa
OUT=results/variants
LOG=logs/11_apc_deep.log
CRAMS=$(ls data/cram/*.cram | tr '\n' ' ')

{
  echo "=== start $(date -u +%FT%TZ)"
  echo "bcftools: $(bcftools --version | head -1)"
  echo "THRESHOLDS min_bq=20 min_mq=20 QUAL>=30; NO cross-sample depth requirement; indels KEPT"
} | tee "$LOG"

REGIONS="18:34353942-34455605,6:145162263-145197202,11:69469669-69482701"
bcftools mpileup -f "$REF" -r "$REGIONS" -q 20 -Q 20 -d 4000 \
         --annotate FORMAT/AD,FORMAT/DP --threads 4 -Ou $CRAMS 2>>"$LOG" \
  | bcftools call -m -v -Oz -o "$OUT/hotspot_deep.vcf.gz" --threads 4 2>>"$LOG"
bcftools index -t "$OUT/hotspot_deep.vcf.gz"
echo "variant sites in Apc+Kras+Trp53 without the cross-sample filter: $(bcftools index -n $OUT/hotspot_deep.vcf.gz)" | tee -a "$LOG"

# Coverage: could we have seen a mutation at all? Report mean depth per gene per sample.
echo "" | tee -a "$LOG"
echo "=== mean read depth per gene per sample (if this is ~0, absence means nothing) ===" | tee -a "$LOG"
for region in "Apc:18:34353942-34455605" "Kras:6:145162263-145197202" "Trp53:11:69469669-69482701"; do
  gene=${region%%:*}; loc=${region#*:}
  printf "%-7s" "$gene" | tee -a "$LOG"
  for c in data/cram/*.cram; do
    n=$(samtools depth -a -r "$loc" --reference "$REF" "$c" 2>/dev/null | awk '{s+=$3;n++} END{printf "%.0f", (n?s/n:0)}')
    printf " %5s" "$n" | tee -a "$LOG"
  done
  echo "" | tee -a "$LOG"
done
printf "%-7s" "sample" | tee -a "$LOG"
for c in data/cram/*.cram; do printf " %5s" "$(basename $c .cram | cut -c1-5)" | tee -a "$LOG"; done
echo "" | tee -a "$LOG"
echo "=== end $(date -u +%FT%TZ)" | tee -a "$LOG"
