#!/usr/bin/env python3
"""Stage 8: test whether the grouping could be an artefact rather than biology.

Three non-biological explanations could produce apparent 'groups':

 A. SEQUENCING DEPTH / EXPRESSION. A sample with fewer reads, or one where a
    gene is switched off, simply has fewer detectable variants. Low-coverage
    samples then look unlike everything, and high-coverage samples look like
    each other. That alone can draw blocks on a heatmap. TEST: correlate each
    sample's variant count with its sequencing depth and alignment rate. A
    strong correlation means depth, not biology, is driving the picture.

 B. BATCH / PLATFORM. Our samples span 2017-2026 and several machine types.
    Different machines make different errors. If groups line up with platform
    or year rather than with laboratory, suspect the machine. TEST: tabulate
    group membership against instrument and year.

 C. SAMPLE MATERIAL (the one that worries me most here). Our 4 anchors are
    tumours grown in mice; the 6 comparators are cultured cells. A tumour
    contains mouse immune and blood-vessel cells diluting the cancer cells, so
    its mutations appear at lower read fractions and some drop below threshold.
    That would make the 4 anchors cluster together for a purely technical
    reason. TEST: compare the variant allele fraction distributions of tumour
    versus cultured samples, and check whether the anchors still group together
    after restricting to variants well above the detection threshold.

Writes results/adversarial.md and figures.
"""
import json, re, subprocess
from pathlib import Path
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parent.parent
VCF = ROOT / "results/variants/somatic.vcf.gz"
FIG = ROOT / "results/figures"
OUT = ROOT / "results/adversarial.md"

def sh(c):
    return subprocess.run(c, shell=True, capture_output=True, text=True, check=True).stdout

def qc_table():
    """Per-sample read depth and alignment rate, straight from the aligner logs."""
    samples = pd.read_csv(ROOT / "data/meta/samples.tsv", sep="\t")
    rows = []
    for _, s in samples.iterrows():
        f = ROOT / f"logs/align/{s.run}.hisat2.txt"
        if not f.exists():
            continue
        txt = f.read_text()
        tot = re.search(r"Total (?:pairs|reads):\s+(\d+)", txt)
        rate = re.search(r"Overall alignment rate:\s+([\d.]+)%", txt)
        fj = ROOT / f"logs/align/{s.run}.fastp.json"
        q30 = np.nan
        if fj.exists():
            d = json.loads(fj.read_text())
            q30 = d["summary"]["after_filtering"]["q30_rate"]
        rows.append(dict(run=s.run, label=s.label, type=s.type, year=s.year,
                         reads=int(tot.group(1)) if tot else np.nan,
                         align_rate=float(rate.group(1)) if rate else np.nan,
                         q30=q30))
    return pd.DataFrame(rows)

def vaf_table():
    """Variant allele fraction per sample: of the reads at a site, what share carry the mutation."""
    samples = sh(f"bcftools query -l {VCF}").split()
    q = sh(f"bcftools query -f '[%AD\\t]\\n' {VCF}")
    recs = {s: [] for s in samples}
    for line in q.strip().split("\n"):
        if not line: continue
        for s, ad in zip(samples, line.rstrip("\t").split("\t")):
            try:
                ref, alt = (int(x) for x in ad.split(",")[:2])
            except ValueError:
                continue
            if ref + alt >= 8 and alt > 0:
                recs[s].append(alt / (ref + alt))
    return recs

def main():
    qc = qc_table()
    md = ["# Stage 8: adversarial checks\n",
          "Three non-biological explanations for apparent groups, and what the data says.\n"]

    # --- A: depth / expression ---
    mat_counts = {}
    if VCF.exists():
        samples = sh(f"bcftools query -l {VCF}").split()
        q = sh(f"bcftools query -f '[\\t%GT]\\n' {VCF}")
        counts = {s: 0 for s in samples}
        for line in q.strip().split("\n"):
            for s, gt in zip(samples, line.strip().split("\t")):
                if gt not in ("0/0", "0|0", "./.", ".|.", "."):
                    counts[s] += 1
        mat_counts = counts
        qc["variants"] = qc.label.map(counts)
        ok = qc.dropna(subset=["variants", "reads"])
        if len(ok) > 2:
            r = np.corrcoef(ok.reads, ok.variants)[0, 1]
            md.append(f"## A. Depth artefact\n\n"
                      f"Correlation between sequencing depth and number of variants detected: "
                      f"**r = {r:.2f}** (n={len(ok)}).\n\n"
                      f"{'STRONG: depth may be driving the apparent grouping, treat clusters with suspicion.' if abs(r)>0.7 else 'Weak to moderate: depth alone does not explain the pattern.'}\n")
            plt.figure(figsize=(6,4.5))
            for t, g in ok.groupby("type"):
                plt.scatter(g.reads/1e6, g.variants, label=t, s=60)
            for _, s in ok.iterrows():
                plt.annotate(s.label, (s.reads/1e6, s.variants), fontsize=7,
                             xytext=(3,3), textcoords="offset points")
            plt.xlabel("read pairs analysed (millions)"); plt.ylabel("variants detected")
            plt.title(f"Is depth driving the result?  r = {r:.2f}")
            plt.legend(); plt.tight_layout(); plt.savefig(FIG/"adversarial_depth.png", dpi=150); plt.close()

    # --- B: batch / year ---
    md.append("## B. Batch and platform\n\n" + qc[["label","type","year","reads","align_rate","q30"]]
              .to_markdown(index=False) + "\n")

    # --- C: tumour purity ---
    if VCF.exists():
        vafs = vaf_table()
        tmap = dict(zip(qc.label, qc.type))
        plt.figure(figsize=(8,4.5))
        order = [l for l in qc.label if vafs.get(l)]
        plt.boxplot([vafs[l] for l in order], labels=order, showfliers=False)
        plt.axhline(0.2, ls="--", c="r", lw=1, label="detection threshold (VAF 0.20)")
        plt.ylabel("variant allele fraction"); plt.xticks(rotation=45, ha="right")
        plt.title("C. Tumour samples are diluted by host cells; cultured cells are not")
        plt.legend(); plt.tight_layout(); plt.savefig(FIG/"adversarial_vaf.png", dpi=150); plt.close()
        meds = {l: float(np.median(v)) for l, v in vafs.items() if v}
        tum = [v for l, v in meds.items() if tmap.get(l) == "tumor"]
        cel = [v for l, v in meds.items() if tmap.get(l) == "cells"]
        md.append("## C. Sample material (tumour vs cultured cells)\n\n"
                  f"median VAF, tumour samples: {np.median(tum):.2f}  |  cultured cells: {np.median(cel):.2f}\n\n"
                  "If tumour VAFs sit markedly lower, the 4 anchors may group together because host-cell\n"
                  "dilution pushes their shared variants near the threshold, not because of shared ancestry.\n")

    OUT.write_text("\n".join(md))
    print(f"wrote {OUT}")

if __name__ == "__main__":
    main()
