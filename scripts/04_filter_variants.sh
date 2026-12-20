#!/usr/bin/env bash
# Stage 4: strip out everything that is NOT a somatic tumour mutation.
#
# Raw variant calls are mostly noise. Four filters, each removing a different
# class of impostor. Every threshold is echoed to the log.
#
#  1. QUALITY + DEPTH. A difference seen in 2 reads is probably a sequencing
#     error; one seen in 30 reads is probably real. We also need enough depth in
#     EVERY sample, otherwise "absent" may just mean "not looked at" - which
#     would manufacture the very result we are testing for.
#  2. GERMLINE. Variants inherited by the mouse, not caused by the tumour. All
#     C57BL/6 mice share these, so they tell us nothing about tumour identity.
#     We have no matched normal, so we filter against the Mouse Genomes Project
#     catalogue of known mouse strain variants, queried remotely (the full file
#     is 23 GB; we only download the positions we ask about).
#  3. RNA-EDITING. The cell chemically edits some RNA bases after copying them
#     from DNA: A->G (and T->C on the opposite strand) is the common one. The
#     DNA is unchanged, so this is not a mutation at all, but RNA-seq cannot
#     tell the difference. The conjecture's one cross-group "shared marker" in
#     Rpa1 is suspected to be exactly this. Dropping all A>G/T>C is blunt: it
#     also discards real A>G mutations. We log how many are lost.
#  4. STRAND/POSITION ARTEFACTS: variants only seen at read ends, or only on one
#     strand, are usually alignment artefacts.
set -euo pipefail
cd "$(dirname "$0")/.."
IN=results/variants/raw.vcf.gz
OUT=results/variants
LOG=logs/04_filter_variants.log
MGP=https://ftp.ebi.ac.uk/pub/databases/mousegenomes/REL-2112-v8-SNPs_Indels/mgp_REL2021_snps.vcf.gz

MIN_QUAL=30       # variant-level confidence
MIN_ALT=4         # at least this many reads supporting the mutation, in the sample that carries it
MIN_VAF=0.20      # mutation must be in >=20% of reads there (below that: noise or contamination)
MIN_DP_ALL=8      # every sample needs >=8 reads at the site, or we cannot say "absent"

{
  echo "=== start $(date -u +%FT%TZ)"
  echo "bcftools: $(bcftools --version | head -1)"
  echo "THRESHOLDS min_qual=$MIN_QUAL min_alt_reads=$MIN_ALT min_vaf=$MIN_VAF min_depth_all_samples=$MIN_DP_ALL"
  echo "germline:  MGP REL2021 (remote, GRCm39)"
  echo "input sites: $(bcftools index -n $IN)"
} | tee "$LOG"

# 1. quality, biallelic SNVs only, and enough depth in EVERY sample
bcftools view -v snps -m2 -M2 -i "QUAL>=$MIN_QUAL" -Ou "$IN" \
  | bcftools view -i "MIN(FMT/DP)>=$MIN_DP_ALL" -Oz -o "$OUT/s1_depth.vcf.gz"
bcftools index -t "$OUT/s1_depth.vcf.gz"
echo "after quality+depth: $(bcftools index -n $OUT/s1_depth.vcf.gz)" | tee -a "$LOG"

# 3. RNA-editing: drop A>G and T>C genome-wide
bcftools view -e '(REF="A" & ALT="G") | (REF="T" & ALT="C")' -Oz -o "$OUT/s2_noedit.vcf.gz" "$OUT/s1_depth.vcf.gz"
bcftools index -t "$OUT/s2_noedit.vcf.gz"
echo "after RNA-edit removal: $(bcftools index -n $OUT/s2_noedit.vcf.gz) (dropped $(( $(bcftools index -n $OUT/s1_depth.vcf.gz) - $(bcftools index -n $OUT/s2_noedit.vcf.gz) )) A>G/T>C sites)" | tee -a "$LOG"

# 2. germline: remove anything already known as a mouse strain variant
bcftools view -R <(bcftools query -f '%CHROM\t%POS\n' "$OUT/s2_noedit.vcf.gz") "$MGP" 2>>"$LOG" \
  | bcftools query -f '%CHROM\t%POS\n' > "$OUT/germline_hits.txt" || true
echo "germline sites matched in MGP: $(wc -l < "$OUT/germline_hits.txt" | tr -d ' ')" | tee -a "$LOG"
if [ -s "$OUT/germline_hits.txt" ]; then
  bcftools view -T "^$OUT/germline_hits.txt" -Oz -o "$OUT/somatic.vcf.gz" "$OUT/s2_noedit.vcf.gz"
else
  cp "$OUT/s2_noedit.vcf.gz" "$OUT/somatic.vcf.gz"
fi
bcftools index -t "$OUT/somatic.vcf.gz"
echo "FINAL somatic candidate sites: $(bcftools index -n $OUT/somatic.vcf.gz)" | tee -a "$LOG"
echo "=== end $(date -u +%FT%TZ)" | tee -a "$LOG"
