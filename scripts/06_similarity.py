#!/usr/bin/env python3
"""Stage 6 + 7: sample-by-sample similarity from shared somatic variants,
plus the negative control that tells us whether the structure is meaningful.

HOW TO READ THE HEATMAP
Each square compares two samples. We use the Jaccard index: of all the variants
seen in either sample, what fraction is seen in BOTH?
    1.0 = identical variant sets
    0.0 = nothing in common
Samples from the same tumour should be hot (high overlap). Samples from
different tumours should be cold. Blocks of hot squares along the diagonal =
groups.

THE CONTROL (Stage 7)
A heatmap always *looks* like it has structure; the eye invents blocks. So we
rebuild it from shuffled data, keeping each sample's number of variants the
same but randomising which variants it has. That shows what "no grouping"
looks like with our exact sample sizes. If the real blocks are not clearly
hotter than the shuffled ones, we have found nothing.
"""
import subprocess, sys
from pathlib import Path
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
import seaborn as sns

ROOT = Path(__file__).resolve().parent.parent
VCF = ROOT / "results/variants/somatic.vcf.gz"
FIG = ROOT / "results/figures"
LOG = ROOT / "logs/06_similarity.log"
RNG = np.random.default_rng(290)          # fixed seed: the shuffle is reproducible

def log(m):
    print(m)
    with open(LOG, "a") as fh: fh.write(m + "\n")

def genotype_matrix():
    """rows = variants, cols = samples, value True if the sample carries it."""
    samples = subprocess.run(f"bcftools query -l {VCF}", shell=True, capture_output=True,
                             text=True, check=True).stdout.split()
    q = subprocess.run(f"bcftools query -f '%CHROM:%POS[\\t%GT]\\n' {VCF}", shell=True,
                       capture_output=True, text=True, check=True).stdout
    idx, data = [], []
    for line in q.strip().split("\n"):
        if not line: continue
        parts = line.split("\t")
        idx.append(parts[0])
        # carries the variant if either copy is mutated; './.' means no call
        data.append([gt not in ("0/0", "0|0", "./.", ".|.", ".") for gt in parts[1:]])
    return pd.DataFrame(data, index=idx, columns=samples)

def jaccard(mat):
    n = mat.shape[1]
    out = np.ones((n, n))
    arr = mat.values
    for i in range(n):
        for j in range(i + 1, n):
            both = np.logical_and(arr[:, i], arr[:, j]).sum()
            either = np.logical_or(arr[:, i], arr[:, j]).sum()
            out[i, j] = out[j, i] = both / either if either else np.nan
    return pd.DataFrame(out, index=mat.columns, columns=mat.columns)

def draw(df, title, path, subtitle=""):
    plt.figure(figsize=(8.5, 7))
    ax = sns.heatmap(df, vmin=0, vmax=1, cmap="rocket_r", annot=True, fmt=".2f",
                     square=True, linewidths=.5, cbar_kws={"label": "Jaccard: fraction of variants shared"})
    ax.set_title(title + ("\n" + subtitle if subtitle else ""), fontsize=11)
    plt.xticks(rotation=45, ha="right"); plt.yticks(rotation=0)
    plt.tight_layout(); plt.savefig(path, dpi=150); plt.close()
    log(f"wrote {path}")

def main():
    mat = genotype_matrix()
    log(f"variants: {mat.shape[0]}  samples: {mat.shape[1]}")
    log("variants carried per sample:\n" + mat.sum().to_string())
    if mat.shape[0] < 50:
        log("WARNING: very few variants survived filtering; similarity will be unstable.")

    real = jaccard(mat)
    real.to_csv(ROOT / "results/similarity_real.tsv", sep="\t")
    draw(real, "Shared somatic variants between MC38-labelled samples",
         FIG / "heatmap_real.png",
         f"{mat.shape[0]} variants after filtering. Hot blocks on the diagonal = candidate groups.")

    # --- negative control: same variant counts per sample, random identities ---
    shuf = mat.copy()
    for c in shuf.columns:
        col = shuf[c].values.copy(); RNG.shuffle(col); shuf[c] = col
    ctrl = jaccard(shuf)
    ctrl.to_csv(ROOT / "results/similarity_shuffled.tsv", sep="\t")
    draw(ctrl, "NEGATIVE CONTROL: same data, sample labels randomised",
         FIG / "heatmap_shuffled.png",
         "This is what NO grouping looks like. Compare against the real heatmap.")

    off = lambda d: d.values[np.triu_indices_from(d.values, k=1)]
    r, c = off(real), off(ctrl)
    log(f"\nreal     pairwise Jaccard: median {np.nanmedian(r):.3f}  max {np.nanmax(r):.3f}")
    log(f"shuffled pairwise Jaccard: median {np.nanmedian(c):.3f}  max {np.nanmax(c):.3f}")
    log("If the real max is not well above the shuffled max, the grouping is not real.")

if __name__ == "__main__":
    main()
