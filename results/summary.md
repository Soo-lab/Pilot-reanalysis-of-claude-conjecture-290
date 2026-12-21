# Pilot re-analysis of Claude Conjecture #290 — what we found

**Question.** Conjecture #290 claims that public samples labelled "MC38" (a mouse colon
cancer line) come from at least four unrelated tumours, and that the rarest group may be
the original 1975 Colon 38 tumour. We tested whether that split is visible at small scale.

**Data.** 16 public RNA-seq runs from 14 independent studies, 2018–2026, six sequencing
platforms. 8 million read pairs each, aligned to GRCm39.

**Short answer.** Samples labelled "MC38" are **not one cell line**. We find three
distinct groups, each with its own Trp53 mutation and its own mutation spectrum, sharing
essentially no somatic variants with each other. Every artefact explanation we tested was
eliminated, including the one that threatened our own design. We cannot confirm the
specific count of four, nor the historical identification with Colon 38.

---

## 1. Three groups, ~98% group-exclusive variants

`results/figures/heatmap_real.png`. Each square is the Jaccard index: of all somatic
variants seen in either of two samples, the fraction seen in **both**.

| Group | n | Samples | Within-group | Between-group | Exclusive variants |
|---|---|---|---|---|---|
| **A — anchors** | 4 | anchor4a–d (PRJNA698537, PRJNA1378553) | 0.80 – 0.97 | 0.00 – 0.01 | 395 / 401 (98.5%) |
| **B — majority** | 7 | mc38_2018/19/21/22/23, tum_2019, tum_2020 | 0.40 – 0.85 | 0.00 – 0.01 | 327 / 333 (98.2%) |
| **C — 2020 line** | 3 | mc38_2020, sib_2020, mc38_2020b | 0.83 – 0.96 | 0.00 – 0.01 | 194 / 199 (97.5%) |

Two samples from genuinely the same cell line should share most of their founding
mutations. 0.01 is not a weak relationship; it is no relationship.

Each group spans multiple independent laboratories, so the groups are not laboratories.
Group A spans 2021 and 2026; group B spans 2018–2023 and six studies. They are not years.

## 2. Three mutually exclusive Trp53 mutations — one per group

`results/hotspots.tsv`. This is the conjecture's central claim, reproduced exactly.

| Mutation | Carried by | Depth in non-carriers |
|---|---|---|
| **Trp53 G260V** (chr11:69,480,413) | all 4 of group A, VAF 0.60–0.73 | 13–296 reads, **zero** alternate |
| **Trp53 G239V** (chr11:69,480,028) | all 7 of group B, VAF 0.82–0.99 | 16–296 reads, **zero** alternate |
| **Trp53 R242L** (chr11:69,480,037) | group C, VAF 0.11–0.28 | 17–208 reads, **zero** alternate |

**These are not coverage artefacts.** Every non-carrier was examined at 13–296 reads and
showed *not a single* alternate read. The three mutations sit within 385 bases of each
other in the same gene, so no sample lacked coverage of the others' sites.

Three groups, three different Trp53 mutations, mutually exclusive, perfectly partitioned.

*Honest detail:* group C's R242L is subclonal (VAF 0.11–0.28). In mc38_2020 it is present
at 15/139 reads but fell below our 0.20 threshold and was formally called reference. Its
two group-mates carry it above threshold. We report it as group C's marker while noting
it is weaker evidence than the other two.

## 3. Mutation spectra agree, independently

`results/figures/spectrum.png`. Computed *after* the groups were defined, using no spectrum
information to form them.

| Group | C>A | C>T | Conjecture predicts |
|---|---|---|---|
| **A — anchors** | 2.2% | **87.0%** | fourth tumour C>T rich (91%) — dimethylhydrazine, the chemical used to make Colon 38 in 1975 |
| **C — 2020 line** | **47.7%** | 25.6% | groups A/B/C C>A rich (46–57%) — methylcholanthrene |
| **B — majority** | 30.0% | 18.3% | — intermediate |

Group A and group C land almost exactly on the predicted values, from a measurement that
played no part in defining them. Two independent lines of evidence agreeing is the
strongest part of this pilot.

*Caveat:* our RNA-editing filter removes all T>C, so that bar is empty by construction. We
compare C>A against C>T, neither of which that filter touches.

## 4. The confounder that threatened this result is dead

Our 10-sample pilot had a structural flaw: every anchor was tumour tissue and every
comparator was cultured cells, so "tumour vs cultured" and "group A vs group B" were the
same axis. Host-cell dilution in tumours could have produced the whole pattern.

**We added two tumours from non-anchor studies (tum_2019, tum_2020) specifically to break
this.** Both landed in **group B**, with the cultured cells (Jaccard 0.40–0.77), and
**neither** shows any similarity to the anchors (0.00–0.01). Both carry group B's Trp53
G239V, not group A's G260V.

Material type does not drive the split. The confounder is eliminated by design, not argued
away.

## 5. mc38_2020 was real

In the 10-sample pilot, mc38_2020 matched nothing and we flagged it as n=1 and unproven.
We added a run from its own study (sib_2020) and one from a different study (mc38_2020b).

Result: **0.96 and 0.83** similarity. Group C is genuine, spans two independent studies,
and has its own Trp53 mutation. A hypothesis we explicitly refused to assert has now been
confirmed by targeted sampling.

## 6. Two samples we cannot place — and why they are not a fourth group

mc38_2023b and mc38_2023c carry only 9 and 5 variants respectively. They appear to pair
with each other at 0.40, which looks like a fourth group.

**It is not.** Three of their four shared variants lie on `JH584304.1`, an unplaced
scaffold — a known artefact region, not a chromosome. Their apparent similarity is built
on four variants, three of them junk.

This is not a depth problem: mc38_2023b has median depth 51 at our sites, comparable to
other samples. These two runs simply carry almost none of the variants that define groups
A, B or C. They may belong to a further lineage, or be low-complexity libraries. **We
report them as unplaced and draw no conclusion.** We flag them here precisely because a
careless reading of the heatmap would call them a fourth group.

## 7. Artefact checks

`results/adversarial.md`.

- **Depth.** Correlation between sequencing depth and variants detected: **r = −0.15**.
  All 16 samples were deliberately run at 7.5–8.0M reads.
- **Platform.** Groups cut *across* platforms. Group B contains HiSeq 1500, 2000, 2500 and
  NovaSeq 6000 samples; group A is NovaSeq 6000 and NovaSeq X Plus. mc38_2022 and mc38_2023
  share a platform with the anchors yet cluster with group B. A machine effect cannot do that.
- **Purity.** Median variant allele fraction: tumours 0.44, cultured cells 0.30 — the
  opposite of what dilution predicts (see §4).

## 8. Negative control

`results/figures/heatmap_shuffled.png`. Variant counts per sample preserved, identities
randomised, fixed seed 290.

| | median pairwise | max pairwise |
|---|---|---|
| Real data | 0.009 | **0.969** |
| Shuffled | 0.114 | 0.256 |

The real data is more extreme at *both* ends: near-zero between groups (below chance) and
up to 0.97 within groups (far above the shuffled maximum). That two-sided divergence is the
signature of genuine block structure.

---

## What is robust

1. Samples labelled "MC38" are **not one cell line**. Between-group sharing ≈ 0.01.
2. **Three distinct groups**, each ~98% group-exclusive in its variants.
3. **Three mutually exclusive Trp53 mutations**, one per group, with zero alternate reads
   in every non-carrier at 13–296 reads of coverage.
4. Group A's C>T-rich spectrum (87.0%) matches the conjecture's fourth-tumour prediction.
5. Not caused by depth, platform, batch, laboratory, year, or tumour purity.

## What is uncertain

1. **Group C's Trp53 R242L is subclonal** (VAF 0.11–0.28) and fell below threshold in one
   of its three samples.
2. **Group B may not be homogeneous** — internal sharing spans 0.40–0.85.
3. **mc38_2023b and mc38_2023c are unplaced** (§6).
4. **Group identity is unmapped.** We cannot say which of our groups is the conjecture's
   A, B or C; we did not genotype its published marker sets.

## What we could NOT conclude

1. **The number four.** We see three solid groups plus two unplaced samples. The
   conjecture's count rests on 126 studies; 16 samples cannot confirm or refute it.
2. **That group A is the original Colon 38.** Its spectrum is *consistent* with
   dimethylhydrazine, but a spectrum identifies a chemical class, not a specific tumour.
   This needs the germline dating and intestinal-expression evidence we did not attempt.
3. **Anything about Kras or Apc.** No variants in either gene survived filtering. Absence
   of evidence, not evidence of absence: our depth requirement across all 16 samples is
   strict, RNA-seq sees only expressed genes, and nonsense mutations — the class the
   conjecture predicts in Apc — trigger decay of the very RNA we would need to read.
4. **Frequencies in the wild.** Samples were chosen deliberately; our 4:7:3 split says
   nothing about how common each group is.
5. **Any immunotherapy or growth claim.** Out of scope.

## Reproducing this

```
conda env create -f envs/environment.yml
bash scripts/run_all.sh
```

Genome GRCm39, Ensembl 113 (md5 9abe776b097e85b1fc7208779653ccdf). Germline filter:
Ensembl 113 mouse variation catalogue. 8M read pairs per run, first-N reads (not random).
Negative-control seed 290. Thresholds: QUAL≥30, ≥8 reads in every sample, VAF≥0.20.
All tool versions, parameters and every bug found and fixed are in `logs/`.
Results from the earlier 10-sample pass are kept in `results/pilot10/` for comparison.

## Look at the reads yourself

`results/igv_regions.md` has the full list. The decisive three sit within 385 bases:

- **chr11:69,480,413** — Trp53 G260V, group A only
- **chr11:69,480,028** — Trp53 G239V, group B only
- **chr11:69,480,037** — Trp53 R242L, group C only (subclonal)

Load `data/cram/*.cram` in IGV with genome mm39 and `data/ref/GRCm39.fa` present. A real
mutation shows the same non-reference base in many reads, on both strands, away from read
ends.

---

# PI Test

Three questions a lab PI would ask, and which result answers each.

## Q1. "Your anchors are tumours and your comparators are cultured cells. Haven't you just rediscovered that difference?"

**Answered, by design rather than by argument.**

This was a real flaw in the 10-sample version, where the two variables were perfectly
confounded. We fixed it by adding two tumours from non-anchor studies (§4). Both joined
group B with the cultured cells (0.40–0.77) and showed zero similarity to the anchors
(0.00–0.01). Both carry group B's Trp53 G239V.

Supporting evidence: tumour VAF 0.44 vs cultured 0.30 — dilution runs the opposite way to
what the confounder requires. And dilution can only make a mutation harder to see; it
cannot put G260V into all four anchors at VAF 0.60–0.73 while 12 other samples show zero
alternate reads at 13–296× coverage.

**Residual gap:** we still have no cultured sample known to belong to group A. The full
2×2 would need one.

## Q2. "Sixteen samples. How much of this is luck?"

**Differs by claim, and the honest answers differ sharply.**

| Claim | Status |
|---|---|
| Not one cell line | **Robust.** Between-group 0.01 vs shuffled max 0.256 |
| Three groups exist | **Robust.** Each ~98% group-exclusive, each with its own Trp53 mutation |
| Group C is real | **Now established.** Predicted from n=1, confirmed by two added samples (0.96, 0.83) |
| Exactly four groups | **Not addressed.** We see three plus two unplaced |
| Group B is one lineage | **Uncertain.** Internal range 0.40–0.85 is wide |

The group C result is the strongest methodological point: we declined to call it a group
at n=1, predicted what we would see if it were real, sampled specifically to test that,
and the prediction held.

## Q3. "You found no Kras and no Apc variants. The conjecture's fourth-tumour argument rests on Apc nonsense mutations. Doesn't that contradict it?"

**No — and the distinction between 'refuted' and 'untested' matters here.**

Three reasons this pilot would miss them even if present:

1. **The depth filter.** We required ≥8 reads in *all sixteen* samples. Of 645,104 raw
   calls, 643,579 died there. We chose that strictness so "absent" could never mean "not
   looked at" — which is exactly what makes §2's zero-alternate-read claim meaningful.
   The cost is reach, and it got worse as we added samples (2,222 sites at n=10 → 928 at n=16).
2. **Nonsense-mediated decay.** A nonsense mutation truncates the protein and usually
   triggers the cell to destroy that RNA. The specific mutation class predicted in Apc is
   the class RNA-seq is worst at seeing.
3. **8M read pairs** is pilot depth, not discovery depth.

**What would settle it:** per-sample rather than cross-sample depth filtering, targeted
deep sequencing of Apc, or exome data where expression is irrelevant. Until then this
pilot is *silent* on Apc, not negative.
