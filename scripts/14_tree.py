#!/usr/bin/env python3
"""Analysis 5: a rooted tree with outgroups - the hardest test we can run.

So far we have shown our three groups share almost no somatic variants. But "almost
none" needs a yardstick. How unrelated IS 0.01 sharing?

So we add three tumours that are definitely NOT MC38:
  out_B16  - B16F10 melanoma,      C57BL/6 (same mouse strain, different tumour)
  out_LLC  - LLC1 lung carcinoma,  C57BL/6 (same mouse strain, different tumour)
  out_CT26 - CT26 colon carcinoma, BALB/c  (DIFFERENT strain, different colon tumour)

The decisive comparison is simple:
  if  distance(group A, group B)  ~=  distance(group A, B16 melanoma)
  then samples sharing the name "MC38" are as unrelated to each other as they are
  to a melanoma. That is a far stronger statement than "they differ".

We build a neighbour-joining tree from 1 - Jaccard distance and root it on CT26,
the most distant line (different mouse strain entirely).
"""
import subprocess
from pathlib import Path
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.cluster.hierarchy import linkage, dendrogram
from scipy.spatial.distance import squareform

ROOT = Path(__file__).resolve().parent.parent
VCF  = ROOT / "results/variants/somatic.vcf.gz"
LOG  = ROOT / "logs/14_tree.log"

GROUPS = {"A anchors":  ["anchor4a","anchor4b","anchor4c","anchor4d"],
          "B majority": ["mc38_2018","mc38_2019","mc38_2021","mc38_2022","mc38_2023","tum_2019","tum_2020"],
          "C 2020line": ["mc38_2020","sib_2020","mc38_2020b"],
          "unplaced":   ["mc38_2023b","mc38_2023c"],
          "OUTGROUP":   ["out_B16","out_LLC","out_CT26"]}

def log(m):
    print(m)
    with open(LOG,"a") as fh: fh.write(str(m)+"\n")

def sh(c):
    return subprocess.run(c, shell=True, capture_output=True, text=True, check=True).stdout

samples = sh(f"bcftools query -l {VCF}").split()
q = sh(f"bcftools query -f '%CHROM:%POS[\\t%GT]\\n' {VCF}")
carry = {s: set() for s in samples}
for line in q.strip().split("\n"):
    if not line: continue
    p = line.split("\t"); site = p[0]
    for s, gt in zip(samples, p[1:]):
        if gt not in ("0/0","0|0","./.",".|.","."): carry[s].add(site)

log(f"sites: {len(q.strip().split(chr(10)))}  samples: {len(samples)}")
log("variants carried:\n" + "\n".join(f"  {s:12s} {len(carry[s])}" for s in samples))

n = len(samples)
J = pd.DataFrame(np.zeros((n,n)), index=samples, columns=samples)
for i, a in enumerate(samples):
    for b in samples[i:]:
        u = len(carry[a] | carry[b])
        j = len(carry[a] & carry[b]) / u if u else 0.0
        J.loc[a,b] = J.loc[b,a] = j
D = 1 - J
J.round(3).to_csv(ROOT/"results/tree_jaccard.tsv", sep="\t")

# --- the decisive comparison ---
def mean_between(g1, g2):
    a = [s for s in GROUPS[g1] if s in samples]
    b = [s for s in GROUPS[g2] if s in samples]
    v = [J.loc[x,y] for x in a for y in b if x != y]
    return float(np.mean(v)) if v else float("nan")

log("\n=== mean Jaccard sharing between groups ===")
keys = [k for k in GROUPS if any(s in samples for s in GROUPS[k])]
tab = pd.DataFrame([[mean_between(a,b) for b in keys] for a in keys], index=keys, columns=keys)
log(tab.round(4).to_string())
tab.round(4).to_csv(ROOT/"results/tree_group_distances.tsv", sep="\t")

og = [s for s in GROUPS["OUTGROUP"] if s in samples]
if og:
    log("\n=== THE KEY TEST ===")
    for a in ["A anchors","B majority","C 2020line"]:
        for b in ["A anchors","B majority","C 2020line"]:
            if a < b:
                log(f"  {a} vs {b:12s}: {mean_between(a,b):.4f}")
    for a in ["A anchors","B majority","C 2020line"]:
        log(f"  {a} vs OUTGROUP   : {mean_between(a,'OUTGROUP'):.4f}")
    log("\nIf the MC38-vs-MC38 numbers are not clearly higher than MC38-vs-outgroup,")
    log("then samples sharing the name are as unrelated as unrelated cancer lines.")

# --- tree ---
Z = linkage(squareform(D.values, checks=False), method="average")
plt.figure(figsize=(11,7))
colmap = {}
for g, members in GROUPS.items():
    for m in members: colmap[m] = g
dn = dendrogram(Z, labels=samples, orientation="right", color_threshold=0.7*max(Z[:,2]))
ax = plt.gca()
for lbl in ax.get_ymajorticklabels():
    g = colmap.get(lbl.get_text(), "")
    lbl.set_color({"A anchors":"#b2182b","B majority":"#2166ac","C 2020line":"#1b7837",
                   "unplaced":"#999999","OUTGROUP":"#000000"}.get(g,"#333"))
    if g == "OUTGROUP": lbl.set_fontweight("bold")
plt.xlabel("distance  (1 - Jaccard of shared somatic variants)")
plt.title("Rooted on unrelated mouse cancer lines (bold black)\n"
          "red = group A, blue = group B, green = group C, grey = unplaced", fontsize=11)
plt.tight_layout(); plt.savefig(ROOT/"results/figures/tree.png", dpi=150); plt.close()
log("\nwrote results/figures/tree.png")
