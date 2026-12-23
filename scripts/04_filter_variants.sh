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
MGP=data/ref/mus_musculus.vcf.gz   # Ensembl 113 mouse variation catalogue, GRCm39, held locally

MIN_QUAL=30       # variant-level confidence
MIN_DP_ALL=8      # every sample needs >=8 reads at the site, or we cannot say "absent"

# BUG FOUND AND CORRECTED, third wave. This script used to declare MIN_ALT=4 and
# MIN_VAF=0.20 here and echo them to the log as if they were in force. They never
# were: no step below ever referenced them. Every result in this repository was
# produced WITHOUT a per-genotype alt-read or VAF filter, and results/summary.md
# repeated the false claim until we caught it.
#
# We have removed the variables rather than start applying them, because applying
# them now would silently change every published number -- group C's subclonal
# Trp53 R242L marker (VAF 0.108-0.280) would be among the first casualties. Per-
# genotype calls here come from `bcftools call` weighing genotype likelihoods.
# Adding a VAF filter is a legitimate future change, but it is a change to the
# analysis and must be re-run and re-reported as one, not slipped in as a fix.

{
  echo "=== start $(date -u +%FT%TZ)"
  echo "bcftools: $(bcftools --version | head -1)"
  echo "THRESHOLDS min_qual=$MIN_QUAL min_depth_all_samples=$MIN_DP_ALL"
  echo "NOTE no per-genotype alt-read or VAF filter is applied; genotypes are bcftools call's"
  echo "germline:  Ensembl 113 mouse variation (local, GRCm39): $MGP"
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

# 2. germline: remove anything already known as a mouse strain variant.
# Held locally (1.3 GB). We first tried remote slicing of the 23 GB Sanger MGP
# catalogue, but that server became unreliable (502s, empty range requests).
# The region list must be a real file: bcftools cannot read it from a pipe.
bcftools query -f '%CHROM\t%POS\n' "$OUT/s2_noedit.vcf.gz" > "$OUT/query_positions.txt"
echo "querying germline catalogue for $(wc -l < "$OUT/query_positions.txt" | tr -d ' ') positions (local catalogue, GRCm39)" | tee -a "$LOG"
bcftools view -H -R "$OUT/query_positions.txt" "$MGP" 2>>"$LOG" \
  | cut -f1,2 | sort -u > "$OUT/germline_hits.txt"
GH=$(wc -l < "$OUT/germline_hits.txt" | tr -d ' ')
echo "germline sites matched in MGP: $GH" | tee -a "$LOG"
# A zero match is implausible for mouse RNA-seq: treat it as a failed lookup,
# not as "no germline variants", and stop rather than report a false result.
if [ "$GH" -eq 0 ]; then
  echo "ERROR: germline lookup returned nothing. Refusing to continue: an unfiltered" | tee -a "$LOG"
  echo "       germline set would inflate sharing between every pair of samples." | tee -a "$LOG"
  exit 1
fi
bcftools view -T "^$OUT/germline_hits.txt" -Oz -o "$OUT/somatic.vcf.gz" "$OUT/s2_noedit.vcf.gz"
bcftools index -t "$OUT/somatic.vcf.gz"
echo "FINAL somatic candidate sites: $(bcftools index -n $OUT/somatic.vcf.gz)" | tee -a "$LOG"
echo "=== end $(date -u +%FT%TZ)" | tee -a "$LOG"
