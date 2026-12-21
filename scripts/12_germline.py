#!/usr/bin/env python3
"""Analysis 3: did these tumours come from the SAME MOUSE?

Everything so far compared SOMATIC mutations - acquired by the tumour. This asks a
different question using the variants we deliberately THREW AWAY.

Germline variants are inherited: present in every cell of the mouse, in its
littermates, often across a whole colony. Two tumours from the same mouse (or the
same inbred sub-colony) must match almost perfectly at these sites. Two tumours
from different mice can differ.

Conjecture #290 reports groups A and B differing at 100 of 7,442 germline sites
(1.3%), and argues they came from different mice. We test the same logic.

IMPORTANT LIMIT. C57BL/6J *is* the reference genome, and all these mice are
C57BL/6 derivatives, so germline differences are expected to be few. A small
percentage is therefore meaningful, and the comparison that matters is BETWEEN
groups versus WITHIN groups - not the absolute number.

METHOD. Take raw calls, keep only positions in the Ensembl mouse variation
catalogue (i.e. known inherited variation, not somatic noise), require solid
depth in every sample, then measure genotype disagreement between every pair.
"""
import subprocess
from pathlib import Path
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
import seaborn as sns

ROOT = Path(__file__).resolve().parent.parent
RAW = ROOT / "results/variants/raw.vcf.gz"
GERM = ROOT / "data/ref/mus_musculus.vcf.gz"
OUT = ROOT / "results/variants"
LOG = ROOT / "logs/12_germline.log"
MIN_DP = 10

GROUPS = {"A": ["anchor4a","anchor4b","anchor4c","anchor4d"],
          "B": ["mc38_2018","mc38_2019","mc38_2021","mc38_2022","mc38_2023","tum_2019","tum_2020"],
          "C": ["mc38_2020","sib_2020","mc38_2020b"]}

def log(m):
    print(m)
    with open(LOG, "a") as fh: fh.write(str(m) + "\n")

def sh(c, check=True):
    r = subprocess.run(c, shell=True, capture_output=True, text=True)
    if check and r.returncode: raise SystemExit(r.stderr[-500:])
    return r.stdout

log(f"=== germline concordance, min depth {MIN_DP} in every sample")

# positions of raw calls, then intersect with the known-variation catalogue
sh(f"bcftools query -f '%CHROM\\t%POS\\n' {RAW} > {OUT}/raw_positions.txt")
sh(f"bcftools view -H -R {OUT}/raw_positions.txt {GERM} | cut -f1,2 | sort -u > {OUT}/germline_positions.txt")
n_g = sum(1 for _ in open(f"{OUT}/germline_positions.txt"))
log(f"raw calls at known germline positions: {n_g}")

sh(f"bcftools view -v snps -m2 -M2 -T {OUT}/germline_positions.txt -i 'QUAL>=30' -Ou {RAW} "
   f"| bcftools view -i 'MIN(FMT/DP)>={MIN_DP}' -Oz -o {OUT}/germline_sites.vcf.gz")
sh(f"bcftools index -t {OUT}/germline_sites.vcf.gz")
n = int(sh(f"bcftools index -n {OUT}/germline_sites.vcf.gz").strip())
log(f"germline sites with >={MIN_DP} reads in ALL samples: {n}")
if n < 50:
    log("WARNING: too few sites for a stable estimate.")

samples = sh(f"bcftools query -l {OUT}/germline_sites.vcf.gz").split()
q = sh(f"bcftools query -f '[%GT\\t]\\n' {OUT}/germline_sites.vcf.gz")
gts = [l.rstrip("\t").split("\t") for l in q.strip().split("\n") if l]
M = pd.DataFrame(gts, columns=samples)

def norm(g):
    if g in ("0/0","0|0"): return 0
    if g in ("1/1","1|1"): return 2
    if g in ("./.",".|.","."): return np.nan
    return 1
G = M.map(norm)

n_s = len(samples)
diff = pd.DataFrame(np.zeros((n_s,n_s)), index=samples, columns=samples)
for i in range(n_s):
    for j in range(n_s):
        a, b = G.iloc[:,i], G.iloc[:,j]
        ok = a.notna() & b.notna()
        diff.iloc[i,j] = (a[ok] != b[ok]).mean()*100 if ok.sum() else np.nan
diff.round(2).to_csv(ROOT/"results/germline_discordance.tsv", sep="\t")

order = [s for g in GROUPS.values() for s in g if s in samples]
order += [s for s in samples if s not in order]
plt.figure(figsize=(10,8))
sns.heatmap(diff.loc[order,order], cmap="mako_r", annot=True, fmt=".1f", square=True,
            linewidths=.4, cbar_kws={"label":"% of germline sites where genotypes differ"})
plt.title(f"Same mouse?  Genotype disagreement at {n} inherited sites\n"
          "Low = same mouse/colony. High = different mice.", fontsize=11)
plt.xticks(rotation=45, ha="right"); plt.yticks(rotation=0)
plt.tight_layout(); plt.savefig(ROOT/"results/figures/germline_heatmap.png", dpi=150); plt.close()

log("\n=== mean % germline disagreement ===")
res = {}
for ga, ma in GROUPS.items():
    ma = [m for m in ma if m in samples]
    for gb, mb in GROUPS.items():
        mb = [m for m in mb if m in samples]
        vals = [diff.loc[x,y] for x in ma for y in mb if x != y]
        if vals: res[(ga,gb)] = np.nanmean(vals)
tab = pd.DataFrame([[res.get((a,b), np.nan) for b in GROUPS] for a in GROUPS],
                   index=list(GROUPS), columns=list(GROUPS))
log(tab.round(2).to_string())
log("\nDiagonal = within a group (same mouse expected). Off-diagonal = between groups.")
log("If off-diagonal clearly exceeds the diagonal, the groups trace to different mice.")
