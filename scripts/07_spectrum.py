#!/usr/bin/env python3
"""Stage 7b: mutation spectrum per group - which chemical caused each tumour?

Different carcinogens leave different fingerprints. Not in WHERE they mutate,
but in WHICH LETTER SWAPS they favour. By convention every mutation is written
from the C or T side (C>A, C>G, C>T, T>A, T>C, T>G), because a G>T on one DNA
strand is the same event as a C>A on the other.

The conjecture claims:
  - groups A/B/C are C>A rich (46-57%), fitting methylcholanthrene damage
  - the rare fourth tumour is C>T rich (91%), fitting dimethylhydrazine,
    the chemical used to make the original 1975 Colon 38 tumour
We can test this directly on our own groups.

CAVEAT: we removed A>G and T>C to suppress RNA editing, so the T>C bar is
artificially empty. We therefore compare C>A against C>T, which is untouched.
"""
from pathlib import Path
import subprocess
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parent.parent
VCF = ROOT / "results/variants/somatic.vcf.gz"
GROUPS = {   # assigned from the Stage 6 heatmap, not from the spectrum itself
    "Group A: anchors (4)":   ["anchor4a", "anchor4b", "anchor4c", "anchor4d"],
    "Group B: majority (7)":  ["mc38_2018", "mc38_2019", "mc38_2021", "mc38_2022",
                               "mc38_2023", "tum_2019", "tum_2020"],
    "Group C: 2020 line (3)": ["mc38_2020", "sib_2020", "mc38_2020b"],
}
# mc38_2023b and mc38_2023c are excluded: only 9 and 5 variants passed filtering
# in them, too few to compute a spectrum from. See results/summary.md.
COMP = {"G": "C", "A": "T", "C": "C", "T": "T"}
FLIP = {"A": "T", "C": "G", "G": "C", "T": "A"}
CLASSES = ["C>A", "C>G", "C>T", "T>A", "T>C", "T>G"]

def norm(ref, alt):
    """Write every mutation from the C/T side (pyrimidine convention)."""
    if ref in "CT":
        return f"{ref}>{alt}"
    return f"{FLIP[ref]}>{FLIP[alt]}"

samples = subprocess.run(f"bcftools query -l {VCF}", shell=True, capture_output=True,
                         text=True, check=True).stdout.split()
q = subprocess.run(f"bcftools query -f '%REF\\t%ALT[\\t%GT]\\n' {VCF}", shell=True,
                   capture_output=True, text=True, check=True).stdout

counts = {g: {c: 0 for c in CLASSES} for g in GROUPS}
for line in q.strip().split("\n"):
    if not line: continue
    p = line.split("\t")
    ref, alt, gts = p[0], p[1], dict(zip(samples, p[2:]))
    cls = norm(ref, alt)
    if cls not in CLASSES: continue
    for g, members in GROUPS.items():
        # count the variant once for a group if the group's samples carry it
        if any(gts.get(m) not in ("0/0", "0|0", "./.", ".|.", ".", None) for m in members):
            counts[g][cls] += 1

df = pd.DataFrame(counts).T
pct = df.div(df.sum(axis=1), axis=0) * 100
pct.round(1).to_csv(ROOT / "results/spectrum.tsv", sep="\t")

ax = pct.plot(kind="bar", figsize=(9, 5), width=.8,
              color=["#2EBAED", "#000000", "#DE1C14", "#D4D2D2", "#ADCC54", "#F0D0CE"])
ax.set_ylabel("% of somatic variants"); ax.set_xlabel("")
ax.set_title("Mutation spectrum by group\n(T>C bar is suppressed by our RNA-editing filter; compare C>A vs C>T)")
plt.xticks(rotation=0); plt.legend(ncol=6, fontsize=8); plt.tight_layout()
plt.savefig(ROOT / "results/figures/spectrum.png", dpi=150); plt.close()

print(df.to_string()); print()
print(pct.round(1).to_string())
print("\nconjecture predicts: fourth tumour C>T rich (dimethylhydrazine),")
print("groups A/B/C C>A rich (methylcholanthrene).")
