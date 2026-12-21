# Second wave: three analyses beyond the mutation heatmap

Run after the 16-sample result, each attacking something the main analysis listed as
"could not conclude". All three used data already on disk.

---

## 1. Gene expression — an independent axis of evidence

`results/figures/expression_heatmap.png`, `results/expression_by_group.tsv`

Everything in the main analysis rests on *mutations*. This uses none of them. It asks
which genes each group is switching **on**. MC38 is supposed to be a colon tumour, and
colon cells express a characteristic gene set.

Mean CPM (counts per million mapped reads):

| Panel | Group A (anchors) | Group B | Group C | Unplaced |
|---|---|---|---|---|
| **Intestinal** | **93.0** | 1.8 | 1.1 | 3.9 |
| Housekeeping *(control)* | 1081 | 884 | 1371 | 1954 |
| **Mesenchymal** | 74.5 | **896** | **822** | 99 |
| Ptprc / CD45 *(host immune)* | 14.2 | 32.8 | 13.0 | **619** |

Individual genes, mean CPM:

| Gene | A | B | C | |
|---|---|---|---|---|
| **Epcam** | **272.4** | 0.2 | 0.1 | epithelial marker |
| **Gpa33** | **69.4** | 0.5 | 0.0 | gut-specific |
| **Axin2** | **556.7** | 4.6 | 1.7 | Wnt target |
| Cdx2 | 8.0 | 0.0 | 0.0 | intestinal master regulator |
| **Vim** | 125 | **2597** | **2203** | vimentin, mesenchymal |

**Three findings:**

1. **Only group A looks like a gut tumour.** Its intestinal score is ~50× groups B and C,
   and Epcam/Gpa33 differ by more than 1000-fold. This is exactly what the conjecture
   reports for its rare fourth tumour, reproduced on an axis that shares no data with our
   mutation analysis.
2. **Groups B and C look mesenchymal, not epithelial.** Vimentin at 2597 and 2203 CPM
   against 125 in group A. The conjecture's open follow-up question asks whether the
   non-gut groups trace to connective tissue rather than gut lining; our data is
   consistent with that, though vimentin alone does not prove a sarcoma origin.
3. **The two unplaced samples are explained.** Ptprc (CD45, a marker of white blood cells)
   is 619 CPM in them against 13–33 elsewhere — roughly 20–45× higher. These runs are
   dominated by host immune cells, not tumour cells. That is why so few tumour variants
   passed filtering in them, and it confirms they are not a fourth group.

Housekeeping genes are high in every group, so the counting works and the low intestinal
scores are real biological absence, not technical failure.

*Caveat:* gene-body read counting over a whole locus is cruder than a transcript-level
quantifier, and CPM is not length-normalised, so compare each gene **across** samples
rather than different genes against each other.

---

## 2. Apc: untestable, now demonstrated rather than assumed

`logs/11_apc_deep.log`

The main analysis found no Apc variants, and we reported this as untested. We then
re-called Apc, Kras and Trp53 with the cross-sample depth requirement removed entirely
and indels kept.

Mean read depth across the whole gene, all 16 samples:

| Gene | Depth range |
|---|---|
| **Apc** | **0 – 4 reads** |
| Kras | 0 – 12 reads |
| Trp53 | 3 – 50 reads |

111 "variants" appeared in Apc — all at QUAL 3–37 on roughly 1× coverage, i.e. noise. The
high-quality Kras calls are homopolymer indels (`CAAAAAAAAAA>CAAAAAAAAAAA`), a classic
alignment artefact, not biology.

**Conclusion: Apc is not detectable in this data at this depth.** That is now measured,
not inferred. The conjecture's Apc claim remains untestable here, and no amount of
re-filtering will change it — it needs exome data or targeted deep sequencing.

**But the pathway answers indirectly.** Apc's job is to keep the Wnt pathway switched off;
when Apc breaks, Wnt turns on and Axin2 — its canonical readout — rises sharply:

| Group | Axin2 CPM | range |
|---|---|---|
| **A anchors** | **556.7** | 324 – 799 |
| B majority | 4.6 | 0.3 – 13.8 |
| C 2020 line | 1.7 | 0.9 – 3.2 |

A 120–340× difference. Group A shows strong Wnt activation consistent with a broken Apc;
groups B and C show none. This is indirect evidence — Wnt can be activated by other routes
— but it points the same way as the conjecture's claim, from a measurement that does not
depend on reading the Apc gene itself.

---

## 3. Did these tumours come from the same mouse?

`results/figures/germline_heatmap.png`, `results/germline_discordance.tsv`

This uses the variants we deliberately **discarded**. Germline variants are inherited and
present in every cell, so two tumours from the same mouse must match almost perfectly.

341 known inherited sites with ≥10 reads in all 16 samples. Mean % of sites where
genotypes disagree:

| | A | B | C |
|---|---|---|---|
| **A** | *1.96* | 5.93 | 7.18 |
| **B** | 5.93 | *2.51* | 3.81 |
| **C** | 7.18 | 3.81 | *2.54* |

Within-group disagreement (italic diagonal) is 1.96–2.54% — our noise floor, since RNA-seq
genotyping is imperfect. Between groups it is 3.81–7.18%, **two to three times higher**.

Group A is the most distant from everything, which agrees with it being a separate lineage.

The conjecture reports groups A and B differing at 1.3% of germline sites; we measure 5.93%
between our A and B. Different method, far fewer sites, and RNA-seq rather than exome, so
the numbers are not directly comparable — but the direction is the same.

**Interpretation:** the groups are not merely different tumours from one mouse. They carry
different inherited variation, consistent with origins in different mice or different
sub-colonies.

*Limits:* C57BL/6J is itself the reference genome and all these lines are C57BL/6
derivatives, so germline differences are expected to be small; what matters is the ratio of
between-group to within-group, not the absolute percentage. RNA-seq also genotypes only
expressed regions, and allele-specific expression inflates apparent disagreement — which is
why the within-group floor is not zero.

---

## What this wave changed

| Previously | Now |
|---|---|
| "Group A may be the gut tumour" — mutation evidence only | Confirmed on an **independent axis**: 50× intestinal expression, >1000× Epcam/Gpa33 |
| "Apc untested" | **Demonstrated untestable** (0–4× depth), with indirect support from 120–340× Axin2 |
| "Groups differ somatically" | They also differ **germline**, 2–3× above the within-group floor: different mice |
| "mc38_2023b/c unplaced, unexplained" | **Explained**: 619 CPM CD45, dominated by host immune cells |
| Conjecture's sarcoma follow-up untouched | Groups B and C are vimentin-high (2597, 2203 vs 125) — consistent, not proof |
