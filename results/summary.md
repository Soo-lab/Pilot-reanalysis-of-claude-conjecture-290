# Pilot re-analysis of Claude Conjecture #290 — what we found

**Question.** Conjecture #290 claims that public samples labelled "MC38" (a mouse
colon cancer line) come from at least four unrelated tumours, and that the rarest
group may be the original 1975 Colon 38 tumour. We tested whether that split is
visible at small scale: 10 public RNA-seq runs, 8 million read pairs each.

**Short answer.** Yes, clearly — at least three distinct groups, not one cell line.
The separation is far stronger than our negative control, survives every artefact
check we ran, and is independently corroborated by mutation spectra we did not use
to define the groups. With 10 samples we cannot confirm the specific count of four,
nor the historical identification with Colon 38.

---

## 1. The samples split into three groups

`results/figures/heatmap_real.png`. Each square is the Jaccard index: of all somatic
variants seen in either of two samples, the fraction seen in **both**.

| Group | Samples | Within-group sharing | Sharing with other groups |
|---|---|---|---|
| **Anchors** (claimed fourth tumour) | anchor4a, anchor4b, anchor4c, anchor4d | 0.66 – 0.91 | 0.00 – 0.01 |
| **Comparators** | mc38_2018, 2019, 2021, 2022, 2023 | 0.42 – 0.83 | 0.00 – 0.01 |
| **Singleton** | mc38_2020 | — | 0.01 with everything |

Between groups, sharing is essentially zero. Two samples from genuinely the same
cell line should share most of their founding mutations; 0.01 is not a weak
relationship, it is no relationship.

The anchors come from two different laboratories five years apart (2021 and 2026)
and still share 0.75–0.76 of their variants. The comparators span 2018–2023 and
five independent laboratories. So the groups are not laboratories, and not years.

**mc38_2020 matches nothing.** It carries 450 somatic variants shared with no other
sample, and lacks both Trp53 mutations below. On this evidence it is a fourth
distinct entity, but a single sample is a hypothesis, not a finding.

## 2. Two mutually exclusive Trp53 mutations

`results/hotspots.tsv`. Only three variants in the five hotspot genes survived filtering,
but two of them split the samples perfectly:

| Variant | Carried by | Absent in |
|---|---|---|
| **Trp53 G239V** (chr11:69,480,028 G>T) | 5 comparators | all 4 anchors, mc38_2020 |
| **Trp53 G260V** (chr11:69,480,413 G>T) | all 4 anchors | all 6 others |
| Rpa1 T241I (chr11:75,205,697 G>A) | all 4 anchors | all 6 others |

This is the conjecture's central claim — different groups carry **different** Trp53
mutations — reproduced directly.

Critically, **this is not a coverage artefact.** At G239V the anchors have 67–187 reads
each and *every single one* matches the reference. At G260V the comparators have 48–187
reads each, all reference. Both sites were examined in all samples with ample depth,
and genuinely differ. (Our filter required ≥8 reads in every sample precisely so that
"absent" could not mean "not looked at".)

We found **no** surviving Kras or Apc variants — see limitations.

## 3. Mutation spectra agree, independently

`results/figures/spectrum.png`. Carcinogens leave characteristic letter-swap fingerprints.
We computed these *after* the groups were defined, using no spectrum information to
form them, so this is an independent check.

| Group | C>A | C>T | Conjecture predicts |
|---|---|---|---|
| Anchors | 4.1% | **83.9%** | fourth tumour C>T rich (91%), fits dimethylhydrazine — the chemical used to make Colon 38 in 1975 |
| mc38_2020 | **50.7%** | 20.2% | groups A/B/C C>A rich (46–57%), fits methylcholanthrene |
| Comparators | 33.1% | 18.8% | — mixed, intermediate |

The anchors and mc38_2020 land almost exactly on the predicted values. That two
independent lines of evidence — shared-variant clustering and chemical fingerprint —
agree is the strongest part of this pilot.

*Caveat:* our RNA-editing filter removes all T>C, so that bar is empty by construction.
We therefore compare C>A against C>T, neither of which is touched by that filter.

## 4. Artefact checks (Stage 8)

`results/adversarial.md`. Three non-biological explanations, all tested:

- **Sequencing depth.** Correlation between depth and variants detected: **r = −0.15**.
  Depth does not explain the grouping. All 10 samples had 7.7–8.0M reads by design.
- **Platform / batch.** The groups cut *across* platforms. mc38_2022 and mc38_2023 were
  sequenced on NovaSeq 6000, the same machine type as the anchors, yet cluster with
  HiSeq samples instead. A machine effect cannot produce that.
- **Tumour purity.** This was our biggest design worry: the 4 anchors are tumours grown
  in mice (diluted by host cells), the 6 comparators are cultured cells. Dilution could
  make anchors cluster for a technical reason. **It did not happen:** median variant
  allele fraction is **0.44 in tumours vs 0.30 in cultured cells** — the opposite
  direction. Dilution cannot explain this result.

## 5. Negative control (Stage 7)

`results/figures/heatmap_shuffled.png`. We rebuilt the heatmap keeping each sample's
variant count identical but randomising which variants it holds (fixed seed 290).

| | median pairwise | max pairwise |
|---|---|---|
| Real data | 0.007 | **0.914** |
| Shuffled | 0.123 | 0.277 |

The real data is more extreme at *both* ends: near-zero between groups (below chance)
and up to 0.91 within groups (far above the shuffled maximum of 0.28). That two-sided
divergence is the signature of genuine block structure, not of noise.

---

## What is robust

1. The 10 samples are **not one cell line**. Between-group variant sharing is ~0.01.
2. **At least three** distinct groups exist, and probably four if mc38_2020 is its own.
3. The four anchors are a genuine coherent group, across two laboratories and five years.
4. Two mutually exclusive Trp53 mutations separate anchors from comparators, at high depth.
5. The anchors' C>T-rich spectrum matches the conjecture's prediction for the fourth tumour.
6. The result is not caused by depth, platform, batch or tumour purity.

## What is uncertain

1. **mc38_2020 is a single sample.** One sample cannot establish a group.
2. **The comparators may not be homogeneous.** Their internal sharing ranges 0.42–0.83,
   which is wide. They may be two related sublines rather than one group.
3. **Group identity is unmapped.** We cannot say which of our groups corresponds to the
   conjecture's A, B or C; we did not genotype its published marker sets.

## What we could NOT conclude from ~10 samples

1. **The number four.** We see three, possibly four. The conjecture's count rests on 126
   studies; ours cannot confirm or refute it.
2. **That the anchors are the original Colon 38.** The spectrum is *consistent* with
   dimethylhydrazine, but a spectrum identifies a chemical class, not a specific tumour.
   This needs the germline dating and intestinal-expression evidence we did not attempt.
3. **Anything about Kras or Apc.** No variants in either gene survived filtering. This is
   an absence of evidence, not evidence of absence: our depth requirement across all 10
   samples is strict, and RNA-seq only sees expressed genes. The conjecture's Apc nonsense
   claim is untested here.
4. **Frequencies in the wild.** We chose samples deliberately, so our 4:5:1 split says
   nothing about how common each group is in public data.
5. **Any immunotherapy or growth claim.** Out of scope.

## Reproducing this

```
conda env create -f envs/environment.yml
bash scripts/run_all.sh
```
Tool versions, genome build, every threshold, and all nine bugs found and fixed are
recorded in `logs/`. Genome: GRCm39, Ensembl 113 (md5 9abe776b097e85b1fc7208779653ccdf).
Germline filter: Ensembl 113 mouse variation catalogue. 8M read pairs per run,
first-N reads (not random). Negative-control seed: 290.

## Look at the reads yourself

`results/igv_regions.md` lists exact coordinates. The decisive ones:

- **chr11:69,479,968-69,480,088** — Trp53 G239V, present in comparators only
- **chr11:69,480,353-69,480,473** — Trp53 G260V, present in anchors only
- **chr11:75,205,637-75,205,757** — Rpa1 T241I, anchors only

Load `data/cram/*.cram` in IGV with genome mm39 and `data/ref/GRCm39.fa` present.
A real mutation shows the same non-reference base in many reads, on both strands,
away from read ends.
