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
MIN_READS=3000000                   # floor: below this a sample is too shallow to compare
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
  # ENA sometimes lists three files: an orphan unpaired file PLUS _1 and _2.
  # Always prefer the _1/_2 pair; fall back to the single file if there is no pair.
  U1=$(tr ';' '\n' <<< "$URLS" | grep -E '_1\.fastq\.gz$' | head -1)
  U2=$(tr ';' '\n' <<< "$URLS" | grep -E '_2\.fastq\.gz$' | head -1)
  if [ -z "$U1" ]; then U1=$(tr ';' '\n' <<< "$URLS" | head -1); U2=""; fi
  echo "--- $run ($label, $type) $(date -u +%FT%TZ)" | tee -a "$MAIN_LOG"

  # Download in resumable byte-range chunks rather than one long stream.
  # A single long transfer through this connection truncates often
  # ("gunzip: unexpected end of file"); a chunk that fails is simply refetched.
  # We grab a fixed number of BYTES, then take the first N reads from them, so a
  # short final chunk is harmless: we only ever read the head of the file.
  CHUNK=100000000                      # 100 MB per request
  TARGET=$(( 3000000000 ))             # upper bound only; we stop as soon as we have
                                       # N_READS. Mate 2 compresses worse than mate 1,
                                       # so a fixed byte budget silently short-changes it.
  fetch() {   # fetch <url> <outfile.gz>  -> prints reads obtained
    local url="$1" out="$2" off=0 end rc tmp="$2.chunk"
    : > "$out"
    while [ "$off" -lt "$TARGET" ]; do
      end=$(( off + CHUNK - 1 ))
      [ "$end" -ge "$TARGET" ] && end=$(( TARGET - 1 ))
      rc=1
      for try in 1 2 3 4; do
        if curl -sfL --retry 3 --retry-all-errors --max-time 600 \
                -r "${off}-${end}" "https://$url" -o "$tmp" 2>/dev/null; then rc=0; break; fi
        sleep $(( try * 3 ))
      done
      if [ "$rc" -ne 0 ] || [ ! -s "$tmp" ]; then break; fi   # end of file, or gave up
      cat "$tmp" >> "$out"; rm -f "$tmp"
      # stop early once we already hold enough reads
      if [ $(( $(gunzip -c "$out" 2>/dev/null | head -n "$N_LINES" | wc -l) )) -ge "$N_LINES" ]; then break; fi
      off=$(( end + 1 ))
    done
    gunzip -c "$out" 2>/dev/null | head -n "$N_LINES" > "${out%.gz}" || true
    rm -f "$out" "$tmp"
    echo $(( $(wc -l < "${out%.gz}") / 4 ))
  }

  G1=$(fetch "$U1" data/fastq/${run}_1.fq.gz)
  G2=0
  if [ -n "${U2:-}" ]; then G2=$(fetch "$U2" data/fastq/${run}_2.fq.gz); fi

  # Mates must end up the SAME length or fastp silently yields zero pairs and the
  # sample vanishes. If one mate came up short (slow link, server cut us off),
  # trim BOTH to their common length rather than throwing the sample away: the
  # two files are in the same read order, so the first G reads still pair up.
  if [ -n "${U2:-}" ] && [ "$G1" -ne "$G2" ]; then
    G=$(( G1 < G2 ? G1 : G2 ))
    if [ "$G" -ge "$MIN_READS" ]; then
      head -n $(( G * 4 )) data/fastq/${run}_1.fq > data/fastq/${run}_1.tmp && mv data/fastq/${run}_1.tmp data/fastq/${run}_1.fq
      head -n $(( G * 4 )) data/fastq/${run}_2.fq > data/fastq/${run}_2.tmp && mv data/fastq/${run}_2.tmp data/fastq/${run}_2.fq
      echo "    mates differed ($G1 vs $G2); trimmed both to $G reads" | tee -a "$MAIN_LOG"
      G1=$G; G2=$G
    fi
  fi

  if [ "$G1" -lt "$MIN_READS" ] || { [ -n "${U2:-}" ] && [ "$G2" != "$G1" ]; }; then
    echo "FAIL $run: read counts mate1=$G1 mate2=$G2 (need >=$MIN_READS and equal)" | tee -a "$MAIN_LOG"
    rm -f data/fastq/${run}_*.fq data/fastq/${run}_*.fq.gz; continue
  fi
  echo "    retrieved mate1=$G1 mate2=$G2 reads" | tee -a "$MAIN_LOG"

  # fastp trims adapters and drops low-quality reads. A bad base looks exactly
  # like a mutation, so this filter protects every later conclusion.
  if [ -n "${U2:-}" ]; then
    fastp -i data/fastq/${run}_1.fq -I data/fastq/${run}_2.fq \
          -o data/fastq/${run}_1.t.fq -O data/fastq/${run}_2.t.fq \
          --detect_adapter_for_pe -w "$THREADS" \
          -j logs/align/${run}.fastp.json -h logs/align/${run}.fastp.html >> logs/align/${run}.fastp.log 2>&1
    rm -f data/fastq/${run}_1.fq data/fastq/${run}_2.fq   # free space early
    IN_ARGS=(-1 data/fastq/${run}_1.t.fq -2 data/fastq/${run}_2.t.fq)
  else
    fastp -i data/fastq/${run}_1.fq -o data/fastq/${run}_1.t.fq -w "$THREADS" \
          -j logs/align/${run}.fastp.json -h logs/align/${run}.fastp.html >> logs/align/${run}.fastp.log 2>&1
    rm -f data/fastq/${run}_1.fq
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

  # Guard: a sample that lost most of its reads on the way (corrupt gzip member,
  # truncated stream) aligns at a fine-looking RATE but on almost no reads.
  # A rate without a denominator is meaningless, so check the denominator.
  ALN=$(grep -oE "Total (pairs|reads):[[:space:]]+[0-9]+" logs/align/${run}.hisat2.txt | grep -oE "[0-9]+$" || echo 0)
  if [ "${ALN:-0}" -lt $(( MIN_READS - 500000 )) ]; then
    echo "FAIL $run: only $ALN read pairs/reads reached the aligner (expected ~$N_READS)" | tee -a "$MAIN_LOG"
    rm -f "$CRAM" "$CRAM".crai; continue
  fi

  # Guard: base quality. A run whose bases are mostly below Q30 will generate
  # false variants that masquerade as a distinct tumour.
  Q30=$(python3 -c "import json;print(json.load(open('logs/align/${run}.fastp.json'))['summary']['after_filtering']['q30_rate'])" 2>/dev/null || echo 1)
  if python3 -c "import sys;sys.exit(0 if float('$Q30')<0.5 else 1)"; then
    echo "FAIL $run: q30 rate $Q30 below 0.5 - base quality too poor for variant calling" | tee -a "$MAIN_LOG"
    rm -f "$CRAM" "$CRAM".crai; continue
  fi
  echo "    q30=$Q30 reads_to_aligner=$ALN" | tee -a "$MAIN_LOG"

  # Do not let a failed alignment pass silently: an absent/empty CRAM is a FAIL.
  if [ ! -s "$CRAM" ]; then
    echo "FAIL $run: alignment produced no CRAM (see logs/align/${run}.hisat2.err)" | tee -a "$MAIN_LOG"; continue
  fi
  echo "    done: $(du -h "$CRAM" | cut -f1), $(grep -i 'overall alignment rate' logs/align/${run}.hisat2.txt | head -1)" | tee -a "$MAIN_LOG"
  df -h . | awk 'NR==2{print "    disk free: "$4}' | tee -a "$MAIN_LOG"
done < data/meta/samples.tsv

echo "=== end $(date -u +%FT%TZ)" >> "$MAIN_LOG"
