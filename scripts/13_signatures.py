#!/usr/bin/env python3
"""Analysis 4: which chemical actually caused each tumour? COSMIC signature fitting.

Our earlier spectrum used 6 classes (C>A, C>T, ...). The standard in the field uses
96: each mutation is labelled with the letters either side of it, because the
NEIGHBOURS matter. A C>T between two Gs is caused by different chemistry than a C>T
between two As. That 96-channel profile is a far more specific fingerprint.

COSMIC publishes reference profiles (SBS1, SBS4, SBS18...) for known causes. We fit
our groups' profiles as a non-negative mixture of those references, which turns
"C>T rich, consistent with dimethylhydrazine" into a quantified decomposition.

TWO HONEST CAVEATS, both handled in code:
 1. We removed all A>G / T>C to suppress RNA editing. Those 16 channels are empty by
    construction, so we MASK them out of the fit entirely rather than letting the
    fit try to explain artificial zeros.
 2. COSMIC profiles are defined on the human genome, and our variants come from
    mouse RNA-seq (expressed genes only), so trinucleotide availability differs.
    Signature identities should therefore be read as "which known process does this
    most resemble", not as a definitive assignment.
"""
from pathlib import Path
import subprocess, itertools
import numpy as np, pandas as pd, pysam
from scipy.optimize import nnls
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parent.parent
VCF  = ROOT / "results/variants/somatic.vcf.gz"
FA   = ROOT / "data/ref/GRCm39.fa"
COSMIC = ROOT / "data/ref/cosmic/COSMIC_SBS.txt"
LOG  = ROOT / "logs/13_signatures.log"

GROUPS = {"A anchors":  ["anchor4a","anchor4b","anchor4c","anchor4d"],
          "B majority": ["mc38_2018","mc38_2019","mc38_2021","mc38_2022","mc38_2023","tum_2019","tum_2020"],
          "C 2020line": ["mc38_2020","sib_2020","mc38_2020b"]}
FLIP = {"A":"T","C":"G","G":"C","T":"A"}
SUBS = ["C>A","C>G","C>T","T>A","T>C","T>G"]
CHANNELS = [f"{l}[{s}]{r}" for s in SUBS for l in "ACGT" for r in "ACGT"]
MASKED = [c for c in CHANNELS if "T>C" in c]     # emptied by our RNA-editing filter

def log(m):
    print(m)
    with open(LOG,"a") as fh: fh.write(str(m)+"\n")

def sh(c):
    return subprocess.run(c, shell=True, capture_output=True, text=True, check=True).stdout

fa = pysam.FastaFile(str(FA))
samples = sh(f"bcftools query -l {VCF}").split()
rows = sh(f"bcftools query -f '%CHROM\\t%POS\\t%REF\\t%ALT[\\t%GT]\\n' {VCF}").strip().split("\n")

counts = {g: dict.fromkeys(CHANNELS, 0) for g in GROUPS}
skipped = 0
for line in rows:
    if not line: continue
    p = line.split("\t")
    chrom, pos, ref, alt = p[0], int(p[1]), p[2], p[3]
    gts = dict(zip(samples, p[4:]))
    try:
        ctx = fa.fetch(chrom, pos-2, pos+1).upper()      # the base before, the base, the base after
    except Exception:
        skipped += 1; continue
    if len(ctx) != 3 or ctx[1] != ref:
        skipped += 1; continue
    l, r = ctx[0], ctx[2]
    if ref in "AG":                                       # write from the C/T side
        ref, alt, l, r = FLIP[ref], FLIP[alt], FLIP[r], FLIP[l]
    ch = f"{l}[{ref}>{alt}]{r}"
    if ch not in counts["A anchors"]: continue
    for g, members in GROUPS.items():
        if any(gts.get(m) not in ("0/0","0|0","./.",".|.",".",None) for m in members):
            counts[g][ch] += 1

obs = pd.DataFrame(counts)[list(GROUPS)]
obs.index.name = "channel"
obs.to_csv(ROOT/"results/signatures_96.tsv", sep="\t")
log(f"96-channel profiles built; {skipped} sites skipped (context unavailable)")
log(obs.sum().to_string())

# --- fit to COSMIC ---
cos = pd.read_csv(COSMIC, sep="\t", index_col=0)
cos = cos.reindex(CHANNELS).dropna(how="all")
keep = [c for c in cos.index if c not in MASKED]
log(f"\nfitting {len(keep)} channels ({len(MASKED)} T>C channels masked out: emptied by our RNA-editing filter)")

results = {}
for g in GROUPS:
    y = obs.loc[keep, g].values.astype(float)
    if y.sum() == 0: continue
    y = y / y.sum()
    A = cos.loc[keep].values.astype(float)
    A = A / A.sum(axis=0, keepdims=True)
    w, _ = nnls(A, y)
    recon = A @ w
    cosine = float(np.dot(y, recon) / (np.linalg.norm(y)*np.linalg.norm(recon) + 1e-12))
    contrib = pd.Series(w, index=cos.columns)
    contrib = (contrib / contrib.sum() * 100).sort_values(ascending=False)
    results[g] = (contrib, cosine)
    log(f"\n=== {g}   (reconstruction cosine similarity {cosine:.3f})")
    for name, pct in contrib.head(5).items():
        if pct >= 1:
            log(f"   {name:10s} {pct:5.1f}%")

pd.DataFrame({g: r[0] for g, r in results.items()}).round(2).to_csv(
    ROOT/"results/signature_fit.tsv", sep="\t")

# --- plot 96-channel profiles ---
colors = {"C>A":"#2EBAED","C>G":"#000000","C>T":"#DE1C14","T>A":"#D4D2D2","T>C":"#ADCC54","T>G":"#F0D0CE"}
fig, axes = plt.subplots(len(obs.columns), 1, figsize=(15, 3.1*len(obs.columns)), sharex=True)
for ax, g in zip(np.atleast_1d(axes), obs.columns):
    v = obs[g] / max(obs[g].sum(), 1) * 100
    ax.bar(range(96), v.values, color=[colors[c[2:5]] for c in CHANNELS], width=.85)
    ax.set_ylabel("% of mutations")
    cs = results.get(g)
    top = ", ".join(f"{n} {p:.0f}%" for n, p in cs[0].head(3).items() if p >= 5) if cs else "n/a"
    ax.set_title(f"{g}   (n={obs[g].sum():,})   best fit: {top}", fontsize=10, loc="left")
    for i, s in enumerate(SUBS):
        ax.axvspan(i*16-.5, i*16+15.5, color=colors[s], alpha=.08)
        ax.text(i*16+7.5, ax.get_ylim()[1]*.92, s, ha="center", fontsize=9, weight="bold")
np.atleast_1d(axes)[-1].set_xticks(range(96))
np.atleast_1d(axes)[-1].set_xticklabels([c[0]+c[-1] for c in CHANNELS], fontsize=5, rotation=90)
plt.suptitle("96-channel mutation profiles (T>C block emptied by our RNA-editing filter)", y=.999)
plt.tight_layout(); plt.savefig(ROOT/"results/figures/signatures_96.png", dpi=140); plt.close()
log(f"\nwrote results/figures/signatures_96.png")
