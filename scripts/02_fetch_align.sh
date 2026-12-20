#!/usr/bin/env bash
# Stage 2+3: for each run, stream a fixed number of reads from ENA, QC them,
# align to GRCm39, keep only a compressed CRAM, then delete the raw reads.
#
# Disk discipline (we have ~12 GB free, the full data is ~100 GB):
#   - stream only the first N reads instead of whole files
#   - keep the downloaded FASTQ gzipped; fastp then writes UNCOMPRESSED reads
#     because HISAT2 handles .gz by making a pipe in /tmp, which is blocked here
#     (its --temp-directory flag does not take effect). Raw gz is deleted before
#     alignment starts, so peak usage is ~6 GB per sample, not ~9 GB.
#   - write CRAM, not BAM (~40% smaller; CRAM stores only differences from the
#     reference genome, so the reference must be kept alongside it)
#   - delete each sample's reads before starting the next sample
#
# Usage: scripts/02_fetch_align.sh [N_READS]   (default 10000000)
set -uo pipefail
cd "$(dirname "$0")/.."
N_READS="${1:-8000000}"
N_LINES=$(( N_READS * 4 ))          # FASTQ = 4 lines per read
REF_FA=data/ref/GRCm39.fa
REF_IDX=data/ref/GRCm39
THREADS=8
mkdir -p data/fastq data/cram logs/align results

MAIN_LOG=logs/02_fetch_align.log
{
  echo "=== start $(date -u +%FT%TZ)"
  echo "reads_per_run: $N_READS (FIRST N reads of each file, not a random sample)"
  echo "hisat2:   $(hisat2 --version | head -1)"
  echo "fastp:    $(fastp --version 2>&1 | head -1)"
  echo "samtools: $(samtools --version | head -1)"
  echo "genome:   GRCm39 Ensembl 113 (md5 9abe776b097e85b1fc7208779653ccdf)"
} >> "$MAIN_LOG"

while IFS=$'\t' read -r run study year label type note; do
  [ "$run" = "run" ] && continue
  CRAM=data/cram/${run}.cram
  if [ -s "$CRAM" ]; then echo "skip $run (CRAM exists)" | tee -a "$MAIN_LOG"; continue; fi

  # ENA gives one URL for single-end runs, two (semicolon-separated) for paired-end.
  URLS=$(awk -F'\t' -v r="$run" '$1==r{print $2}' data/meta/fastq_urls.tsv)
  IFS=';' read -r U1 U2 <<< "$URLS"
  echo "--- $run ($label, $type) $(date -u +%FT%TZ)" | tee -a "$MAIN_LOG"

  # Stream the first N reads of one file, with retries. head closes the pipe
  # early so curl/gunzip get SIGPIPE: expected, hence the || true. We verify by
  # counting reads afterwards rather than trusting exit codes.
  fetch() {   # fetch <url> <outfile>
    local url="$1" out="$2" try got
    for try in 1 2 3; do
      { curl -sfL --retry 2 --retry-delay 3 "https://$url" | gunzip -c | head -n "$N_LINES" | gzip -1 > "$out"; } 2>/dev/null || true
      got=$(( $(gunzip -c "$out" 2>/dev/null | wc -l) / 4 ))
      if [ "$got" -ge 1000000 ]; then echo "$got"; return 0; fi
      echo "    attempt $try for $(basename "$out") gave $got reads, retrying" >> "$MAIN_LOG"
      sleep 5
    done
    echo "0"; return 1
  }

  G1=$(fetch "$U1" data/fastq/${run}_1.fq.gz)
  G2=0
  if [ -n "${U2:-}" ]; then G2=$(fetch "$U2" data/fastq/${run}_2.fq.gz); fi

  # Both mates must be present and the SAME length, or fastp silently yields
  # zero pairs and the sample vanishes from the analysis.
  if [ "$G1" -lt 1000000 ] || { [ -n "${U2:-}" ] && [ "$G2" != "$G1" ]; }; then
    echo "FAIL $run: read counts mate1=$G1 mate2=$G2 (need >=1M and equal)" | tee -a "$MAIN_LOG"
    rm -f data/fastq/${run}_*.fq.gz; continue
  fi
  echo "    retrieved mate1=$G1 mate2=$G2 reads ($(du -ch data/fastq/${run}_*.fq.gz | tail -1 | cut -f1))" | tee -a "$MAIN_LOG"

  # fastp trims adapters and drops low-quality reads. A bad base looks exactly
  # like a mutation, so this filter protects every later conclusion.
  if [ -n "${U2:-}" ]; then
    fastp -i data/fastq/${run}_1.fq.gz -I data/fastq/${run}_2.fq.gz \
          -o data/fastq/${run}_1.t.fq -O data/fastq/${run}_2.t.fq \
          --detect_adapter_for_pe -w "$THREADS" \
          -j logs/align/${run}.fastp.json -h logs/align/${run}.fastp.html >> logs/align/${run}.fastp.log 2>&1
    rm -f data/fastq/${run}_1.fq.gz data/fastq/${run}_2.fq.gz   # free space early
    IN_ARGS=(-1 data/fastq/${run}_1.t.fq -2 data/fastq/${run}_2.t.fq)
  else
    fastp -i data/fastq/${run}_1.fq.gz -o data/fastq/${run}_1.t.fq -w "$THREADS" \
          -j logs/align/${run}.fastp.json -h logs/align/${run}.fastp.html >> logs/align/${run}.fastp.log 2>&1
    rm -f data/fastq/${run}_1.fq.gz
    IN_ARGS=(-U data/fastq/${run}_1.t.fq)
  fi

  if [ ! -s data/fastq/${run}_1.t.fq ]; then
    echo "FAIL $run: fastp produced no reads (see logs/align/${run}.fastp.log)" | tee -a "$MAIN_LOG"
    rm -f data/fastq/${run}_*.fq data/fastq/${run}_*.fq.gz; continue
  fi

  # HISAT2 is splice-aware: it can place one read across two exons that sit far
  # apart in the genome. --rg tags the file with the sample name for later.
  hisat2 -p "$THREADS" -x "$REF_IDX" "${IN_ARGS[@]}" \
         --rg-id "$run" --rg "SM:${label}" --rg "PL:ILLUMINA" \
         --new-summary --summary-file logs/align/${run}.hisat2.txt \
    2> logs/align/${run}.hisat2.err | samtools sort -@ 4 -m 768M -O cram --reference "$REF_FA" -o "$CRAM" -
  samtools index "$CRAM"
  samtools flagstat "$CRAM" > logs/align/${run}.flagstat.txt

  rm -f data/fastq/${run}_*.fq data/fastq/${run}_*.fq.gz   # free disk before next sample

  # Do not let a failed alignment pass silently: an absent/empty CRAM is a FAIL.
  if [ ! -s "$CRAM" ]; then
    echo "FAIL $run: alignment produced no CRAM (see logs/align/${run}.hisat2.err)" | tee -a "$MAIN_LOG"; continue
  fi
  echo "    done: $(du -h "$CRAM" | cut -f1), $(grep -i 'overall alignment rate' logs/align/${run}.hisat2.txt | head -1)" | tee -a "$MAIN_LOG"
  df -h . | awk 'NR==2{print "    disk free: "$4}' | tee -a "$MAIN_LOG"
done < data/meta/samples.tsv

echo "=== end $(date -u +%FT%TZ)" >> "$MAIN_LOG"
