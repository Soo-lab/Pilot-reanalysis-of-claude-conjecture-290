# Pilot re-analysis of Claude Conjecture #290

Claim under test (https://conjectures.claude.com/c/290): public samples labeled
"MC38" (mouse colon cancer line) derive from at least four unrelated tumors
(A, B, C and a rare "fourth tumor" with Apc nonsense mutations).

This is a small teaching pilot: 16 public RNA-seq runs labelled "MC38" plus 3
unrelated mouse cancer lines as outgroups, subsampled reads. Results are
suggestive, not proof.

## Layout
- `scripts/` numbered pipeline steps (`00_`, `01_`, ...)
- `logs/`    tool versions, genome build, parameters, thresholds per stage
- `results/` tables, `figures/`, and `summary.md`
- `data/`    downloads (git-ignored)
- `envs/environment.yml` pinned conda environment
- `GLOSSARY.md` running glossary

## Stages
0 Setup · 1 Concepts · 2 Samples · 3 Alignment · 4 Variant calling + filters ·
5 Hotspots (Kras/Trp53/Apc) · 6 Similarity heatmap · 7 Negative control ·
8 Adversarial checks · 10 Expression · 11 Apc depth · 12 Germline ·
13 COSMIC signatures · 14 Rooted tree with outgroups

## mc38id: lineage checker and evidence browser
- Checks your own BAM, CRAM or VCF against the three pilot MC38 lineages (A, B, C), or refuses to call.
- Also browses the pilot results. Needs no network, no npm, no build step.
- Run: `conda activate mc38-pilot && bash mc38id/run.sh`, then open `http://127.0.0.1:8765`.
- Command line: `cd mc38id && python -m mc38id.cli report YOURFILE`.
- Full guide and caveats: [mc38id/README.md](mc38id/README.md)
