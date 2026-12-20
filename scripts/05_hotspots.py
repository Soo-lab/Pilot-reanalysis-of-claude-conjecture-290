#!/usr/bin/env python3
"""Stage 5: report Kras, Trp53 and Apc mutations per sample.

A variant's genomic position does not tell you whether it matters. What matters
is the effect on the protein: a 'missense' change swaps one amino acid for
another, a 'nonsense' change truncates the protein entirely. The conjecture
predicts the fourth tumour carries *nonsense* Apc mutations while other groups
carry *missense* ones, so we must know which is which.

We ask Ensembl's Variant Effect Predictor (VEP) over its public REST API. Only
the handful of variants inside our five genes are sent, so this is a small
request, and it keeps us on the same genome build and annotation as the
conjecture (GRCm39, Ensembl).

Outputs results/hotspots.tsv and prints a per-sample summary.
"""
import json, subprocess, sys, time, urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
VCF = ROOT / "results/variants/somatic.vcf.gz"
GENES = ROOT / "data/meta/genes.tsv"
OUT = ROOT / "results/hotspots.tsv"
LOG = ROOT / "logs/05_hotspots.log"
REST = "https://rest.ensembl.org/vep/mus_musculus/region"

def log(msg):
    print(msg)
    with open(LOG, "a") as fh:
        fh.write(msg + "\n")

def sh(cmd):
    return subprocess.run(cmd, shell=True, capture_output=True, text=True, check=True).stdout

def main():
    genes = [l.split("\t") for l in GENES.read_text().strip().split("\n")[1:]]
    samples = sh(f"bcftools query -l {VCF}").split()
    log(f"=== start {time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())}")
    log(f"samples: {len(samples)} -> {', '.join(samples)}")

    rows = []
    for name, chrom, start, end, strand, ens, why in genes:
        region = f"{chrom}:{start}-{end}"
        # GT per sample, plus allele depths, for every variant in this gene
        q = sh(f"bcftools query -r {region} -f '%CHROM\\t%POS\\t%REF\\t%ALT[\\t%GT:%AD]\\n' {VCF}")
        lines = [l for l in q.strip().split("\n") if l]
        log(f"{name:7s} {region}: {len(lines)} variant sites pass filters")
        for line in lines:
            f = line.split("\t")
            rows.append(dict(gene=name, chrom=f[0], pos=int(f[1]), ref=f[2], alt=f[3],
                             calls=dict(zip(samples, f[4:]))))

    if not rows:
        log("No variants in the hotspot genes passed filtering. "
            "That is itself informative: see results/summary.md.")
        OUT.write_text("gene\tchrom\tpos\tref\talt\tconsequence\tprotein_change\t" + "\t".join(samples) + "\n")
        return

    # --- annotate with VEP (one request, all variants) ---
    variants = [f"{r['chrom']} {r['pos']} . {r['ref']} {r['alt']} . . ." for r in rows]
    req = urllib.request.Request(
        REST, data=json.dumps({"variants": variants}).encode(),
        headers={"Content-Type": "application/json", "Accept": "application/json"})
    try:
        with urllib.request.urlopen(req, timeout=120) as fh:
            vep = json.load(fh)
    except Exception as e:
        log(f"VEP request failed ({e}); writing positions without protein annotation.")
        vep = []

    ann = {}
    for v in vep:
        key = (str(v.get("seq_region_name")), int(v.get("start", 0)))
        best = None
        for tc in v.get("transcript_consequences", []):
            terms = tc.get("consequence_terms", [])
            # prefer the most damaging annotation available
            rank = ("stop_gained" in terms) * 3 + ("missense_variant" in terms) * 2 + 1
            cand = (rank, ",".join(terms), tc.get("amino_acids", ""), tc.get("protein_start", ""))
            if best is None or cand[0] > best[0]:
                best = cand
        if best:
            aa = best[2].replace("/", str(best[3])) if best[2] else ""
            ann[key] = (best[1], aa)

    with open(OUT, "w") as fh:
        fh.write("gene\tchrom\tpos\tref\talt\tconsequence\tprotein_change\t" + "\t".join(samples) + "\n")
        for r in rows:
            cons, aa = ann.get((r["chrom"], r["pos"]), ("", ""))
            calls = "\t".join(r["calls"][s] for s in samples)
            fh.write(f"{r['gene']}\t{r['chrom']}\t{r['pos']}\t{r['ref']}\t{r['alt']}\t{cons}\t{aa}\t{calls}\n")

    log(f"wrote {OUT} ({len(rows)} variants)")
    log("GT key: 0/0 = reference (no mutation), 0/1 = one copy mutated, 1/1 = both copies. "
        "AD = reads supporting reference,alternate.")

if __name__ == "__main__":
    main()
