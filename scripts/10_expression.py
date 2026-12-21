#!/usr/bin/env python3
"""Analysis 1: is any group actually a gut tumour? An INDEPENDENT axis of evidence.

Everything so far rests on mutations. This uses none of them. It asks a different
question: which genes are each group's cells actually switching ON?

MC38 is supposed to be a COLON tumour. Colon cells express a characteristic set of
genes (Epcam, Gpa33, Cdx2, Vil1...). Conjecture #290 reports that only the rare
fourth tumour expresses them, while groups A/B/C barely do - which is why it
suspects those three are not gut tumours at all.

We can check that directly from our alignments.

METHOD. For each gene we count reads landing inside it, then divide by the sample's
total mapped reads to get CPM (counts per million) - otherwise a deeply sequenced
sample would look like it expresses everything. We then compare groups.

CONTROLS, so a null result cannot be blamed on broken counting:
  - housekeeping genes (Actb, Gapdh, Rpl13a) must be high in EVERY sample
  - Ptprc (CD45) measures host immune cells, i.e. how impure the tumour samples are
  - mesenchymal genes (Col1a1, Vim, Acta2) test the conjecture's follow-up question:
    are the non-gut groups connective-tissue (sarcoma-like) instead?

CAVEAT. Gene-body read counting over a whole locus is cruder than a proper
transcript quantifier, and CPM is not TPM (no length normalisation), so compare
each gene ACROSS samples, not different genes against each other.
"""
import subprocess
from pathlib import Path
import pandas as pd, numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
import seaborn as sns

ROOT = Path(__file__).resolve().parent.parent
PANEL = pd.read_csv(ROOT / "data/meta/expression_panel.tsv", sep="\t")
SAMPLES = pd.read_csv(ROOT / "data/meta/samples.tsv", sep="\t")
REF = ROOT / "data/ref/GRCm39.fa"
LOG = ROOT / "logs/10_expression.log"

GROUPS = {
    "A anchors":  ["anchor4a", "anchor4b", "anchor4c", "anchor4d"],
    "B majority": ["mc38_2018", "mc38_2019", "mc38_2021", "mc38_2022", "mc38_2023",
                   "tum_2019", "tum_2020"],
    "C 2020line": ["mc38_2020", "sib_2020", "mc38_2020b"],
    "unplaced":   ["mc38_2023b", "mc38_2023c"],
}

def log(m):
    print(m)
    with open(LOG, "a") as fh: fh.write(str(m) + "\n")

def sh(c):
    return subprocess.run(c, shell=True, capture_output=True, text=True).stdout.strip()

rows = []
for _, s in SAMPLES.iterrows():
    cram = ROOT / f"data/cram/{s.run}.cram"
    if not cram.exists():
        continue
    # total mapped reads, for normalisation. Taken from the flagstat written at
    # alignment time; samtools idxstats rejects the extra flags on CRAM input.
    fs = ROOT / f"logs/align/{s.run}.flagstat.txt"
    total = 0
    if fs.exists():
        for line in fs.read_text().split("\n"):
            if " mapped (" in line and "primary" not in line:
                total = int(line.split()[0]); break
    if not total:
        total = int(sh(f"samtools view -c -F 0x904 --reference {REF} {cram}") or 0)
    if not total:
        raise SystemExit(f"FAIL {s.label}: could not determine total mapped reads")
    rec = {"label": s.label, "type": s.type, "total_mapped": total}
    for _, g in PANEL.iterrows():
        n = sh(f"samtools view -c -q 10 --reference {REF} {cram} {g.chrom}:{g.start}-{g.end}")
        rec[g.gene] = (int(n) / total * 1e6) if total and n else 0.0
    rows.append(rec)
    log(f"{s.label}: {total:,} mapped reads counted")

df = pd.DataFrame(rows).set_index("label")
df.to_csv(ROOT / "results/expression_cpm.tsv", sep="\t")

genes = list(PANEL.gene)
order = [l for g in GROUPS.values() for l in g if l in df.index]
mat = df.loc[order, genes]

# log scale: expression spans orders of magnitude
plt.figure(figsize=(12, 7))
ax = sns.heatmap(np.log10(mat + 1), cmap="viridis", annot=mat.round(0), fmt=".0f",
                 annot_kws={"size": 6}, linewidths=.4,
                 cbar_kws={"label": "log10(CPM + 1)"})
ax.set_title("Which genes is each group switching on?  (numbers = CPM)\n"
             "Independent of all mutation evidence", fontsize=11)
for i, (name, members) in enumerate(GROUPS.items()):
    pos = [order.index(m) for m in members if m in order]
    if pos:
        ax.hlines(max(pos) + 1, 0, len(genes), colors="white", lw=2.5)
plt.xticks(rotation=45, ha="right"); plt.yticks(rotation=0)
plt.tight_layout(); plt.savefig(ROOT / "results/figures/expression_heatmap.png", dpi=150)
plt.close()

# per-group means, by panel
log("\n=== mean CPM by group ===")
summary = {}
for name, members in GROUPS.items():
    present = [m for m in members if m in df.index]
    if not present: continue
    summary[name] = mat.loc[present].mean()
summ = pd.DataFrame(summary).T
summ.round(1).to_csv(ROOT / "results/expression_by_group.tsv", sep="\t")
log(summ.round(1).to_string())

intest = [g for g in PANEL[PANEL.panel == "intestinal"].gene]
house  = [g for g in PANEL[PANEL.panel == "housekeeping"].gene]
mesen  = [g for g in PANEL[PANEL.panel == "mesenchymal"].gene]
log("\n=== panel scores (mean CPM) ===")
score = pd.DataFrame({
    "intestinal": summ[intest].mean(axis=1),
    "housekeeping (control)": summ[house].mean(axis=1),
    "mesenchymal": summ[mesen].mean(axis=1),
    "Ptprc (host immune)": summ["Ptprc"],
})
log(score.round(1).to_string())
log("\nIf housekeeping is high everywhere, the counting works and a low intestinal")
log("score is a real biological absence, not a technical failure.")
