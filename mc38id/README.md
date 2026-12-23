# mc38id

mc38id answers one question: which MC38 lineage is my cell line or sequencing file?

It has two parts:

1. **The lineage checker.** You give it your own BAM, CRAM, or VCF. It looks at three
   diagnostic Trp53 sites and at a set of group-specific variant panels. It then calls a
   lineage, or refuses to call one, and says why.
2. **The evidence browser.** A web page that shows the pilot's results. It reads the real
   files in `results/` each time you load it.

Read the section **What this cannot tell you** before you trust a call.

---

## Background in one minute

Public RNA-seq runs labelled "MC38" are not one cell line. The pilot in this repository
found three groups. Each group shares almost no somatic variants with the others. Each
group also carries its own Trp53 mutation:

| Pilot group | Trp53 mutation (GRCm39) | Clonality in the pilot | Nickname in the pilot |
|---|---|---|---|
| A | G260V, `chr11:69,480,413` | clonal, VAF 0.60-0.73 | anchors |
| B | G239V, `chr11:69,480,028` | clonal, VAF 0.82-0.99 | majority |
| C | R242L, `chr11:69,480,037` | **subclonal**, VAF 0.11-0.28 | 2020-line |

VAF means variant allele fraction: the share of reads at a site that carry the mutation.

In the pilot's expression check (`results/advanced.md`), group A shows intestinal
expression. Groups B and C look mesenchymal. This supports the pilot's reading. It does
not show that group A is the original tumour.

These A, B, and C labels are internal to this pilot. They are not the labels used by the
conjecture this pilot tests. See `results/summary.md` for the full study.

---

## Before you start: a fresh clone cannot run the checker yet

**Read this first.** The lineage checker needs one file that git does not track:

**`results/variants/somatic.vcf.gz`** (with its `.tbi` index). This is the source of the
panels. The root `.gitignore` contains `*.vcf.gz*`, so it is not tracked, and a fresh
clone of this repository does not have it.

`data/meta/samples.tsv` is **not** required by the checker. It is also untracked, because
the root `.gitignore` contains `data/`, but the checker runs without it: only the evidence
browser's sample table, which joins study, year and platform onto each run, needs it. With
it missing, `status` and `report` still work and exit 0, and that one table says it has no
data rather than inventing any.

Without the VCF, the checker cannot build its panels. `python -m mc38id.cli status`
then prints:

```
Panels: not available
Reason: The somatic variant file is not present at .../results/variants/somatic.vcf.gz. ...
```

Pick one way to get the file:

- **Run the pipeline** from the repository root. It writes `results/variants/somatic.vcf.gz`.
  Follow the setup in the root `README.md`.
- **Get a copy** of `somatic.vcf.gz` and its `.tbi` from someone who ran the pipeline, and
  put it at `results/variants/somatic.vcf.gz`. Or leave it elsewhere and set `MC38ID_VCF`
  to its path.

The checker also needs its own two small config tables, `mc38id/data/groups.tsv` (which
sample belongs to which group) and `mc38id/data/marker_sites.tsv` (the three Trp53 sites).
The root `.gitignore` pattern `data/` matches any folder named `data`, including this one,
which would have silently dropped both files from a fresh clone and left you with a tool
that cannot start. `mc38id/.gitignore` re-includes them, so they travel with the code. If
they are ever missing, the checker names them and refuses rather than guessing.

Once `status` shows "Panels: available", the checker works.

---

## Setup

### 1. Create the conda environment

Run this from the repository root. It creates the environment named `mc38-pilot`, which
has Python 3.11 and pysam. It also installs the pipeline tools.

```
conda env create -f envs/environment.yml
conda activate mc38-pilot
```

The pinned file is `envs/environment.yml` at the repository root.

### 2. Check the setup

```
cd mc38id
python -m mc38id.cli status
```

Look for "Panels: available". If it says "not available", see the section above.

mc38id uses only the Python standard library for its server. There is no npm, no build
step, and no CDN. The web page works offline.

---

## Run the web app

```
conda activate mc38-pilot
bash mc38id/run.sh
```

The server prints its address. The default is `http://127.0.0.1:8765/`. Open that address
in your browser. To change the port, pass `--port`:

```
bash mc38id/run.sh --port 8800
```

**Exit codes for `run.sh`.** Exit code 2 means pysam cannot be imported. Activate
`mc38-pilot` and try again. Exit code 3 means the sandbox blocked local port binding (the
server prints "sandbox blocked port binding" or an `EPERM` message). This is an environment
limit, not a bug in your file. The command-line checker below does not need a port.

---

## Check your own file (command line)

Run these from inside the `mc38id/` directory.

```
cd mc38id
python -m mc38id.cli report /path/to/your.cram --ref /path/to/GRCm39.fa
python -m mc38id.cli report /path/to/your.vcf.gz --sample YOURSAMPLE
python -m mc38id.cli status
```

- `report` checks one file and prints the verdict, the three Trp53 sites, and the panel
  scores. Add `--json` to get the same structure the web API returns.
- `status` shows whether the inputs exist and how big each panel is.

**Which file to use.** A BAM or CRAM is best. It shows you how many reads cover each site,
so mc38id can tell "absent" from "not covered". A VCF is weaker. See the input section below.

**CRAM needs a reference.** A CRAM file needs the GRCm39 FASTA. Pass it with `--ref`, or set
`MC38ID_REF_FASTA`. Without it, the report prints `INPUT ERROR (reference_missing)` with
a plain message and exits 1. It does not print a traceback.

**Exit codes.** A call and a refusal both exit 0. A refusal is a correct answer. Exit 1
means a real error: the file is missing, unreadable, or unusable, or the panels are not
available. Exit 2 is a usage error.

---

## Reading the verdict

The checker applies eight rules in order. The first rule that fires wins.

1. `input_unusable`: the file could not be read or used.
2. `insufficient_coverage`: too few panel sites, or no marker site, has enough reads.
3. `conflicting_markers`: two or more of the three Trp53 markers are present. The tool does
   not pick one. This can mean a mixed culture or cross-contamination.
4. `matches_nothing`: all three markers are absent at good depth, and the best panel match
   is under 10%. This may not be MC38 at all.
5. `host_dominated_pattern`: panel sites are well covered, but the best match is weak and no
   marker is present. The tool names host immune cells as one possibility to investigate.
   It does not measure expression, so it does not establish host content for your file.
6. `marker_panel_disagreement`: the marker and the best panel match point to different
   groups. The tool does not call.
7. `ambiguous_panels`: no marker is present, and the panel signal is not decisive.
8. `call`: a group is called. The confidence is `high` or `moderate`.

Group C calls are never `high`. Its marker is subclonal.

### What each site state means

Each Trp53 site gets one state.

| State | Meaning |
|---|---|
| `present` | The mutant allele is seen at enough depth and VAF. |
| `trace` | Some mutant reads are seen, but not enough to call. |
| `absent` | Enough reads cover the site, and none carry the mutation. |
| `not_covered` | The site has too few reads to judge. |
| `contig_absent` | The chromosome name is not in your file. The site was not tested. |
| `unknown_from_vcf` | The VCF has no record for this site. |
| `error` | The site could not be genotyped. The note says why. |

**`absent` and `not_covered` are different answers. Do not mix them up.**

- `absent` means "we looked, and the mutant is not there." For example, 0 alt reads at 200x
  is strong evidence the mutation is absent.
- `not_covered` means "we did not look well enough." It is no evidence either way.

The tool never treats `not_covered` as a zero. Please do not read it as one.

### A worked example: the CT26 check

The repository includes a CT26 colon tumour, from a different tumour line. CT26 comes from a
BALB/c mouse, not a C57BL/6 mouse. The checker refuses to call it. Here is the result from
the pilot run, on the 19-sample VCF:

| File | Result |
|---|---|
| `DRR1000053` (CT26) | **Refuses**, rule `matches_nothing`. All three Trp53 markers are absent at depth 93, 110 and 111. Panels: A 1/360, B 0/303, C 0/180. |

The refusal text it prints is:

> Does not match any MC38 lineage in this pilot. All three lineage markers are absent at
> adequate depth and the best panel match is 0.3% (group A). This may not be MC38 at all, or
> it may be a lineage not represented here.

The refusal rests on the three Trp53 sites. They were covered at depth 93-111, and none
carried a mutant read. The tool did not refuse because the data were missing.

---

## Validation results

These results were measured on 2026-12-23, with `scripts/calibrate.py --full`, against the
19-sample VCF. The panels were A 360, B 303 and C 180 exclusive sites at that time. The
two same-strain outgroups are new test material. Both refuse with zero panel support.

| File | What it is | Result |
|---|---|---|
| `SRR13594944` | group A anchor | **CALL group A**, high. G260V VAF 0.727, depth 150. Other two markers absent at depth 146 and 155. Panels: A 292/360 (0.81), B 0/303, C 0/180 |
| `SRR8558688` | group B | **CALL group B**, high. G239V VAF 0.947, depth 169. Other two markers absent at depth 187 and 193. Panels: B 155/303 (0.51), A 0/360, C 0/180 |
| `SRR11171670` | group C | **CALL group C**, *moderate* (capped). R242L VAF 0.108, depth 139 (15 alternate reads). Other two markers absent at depth 153 and 120. Panels: C 161/180 (0.89), A 0/360, B 0/303 |
| `DRR1000053` | CT26, BALB/c, different strain | **REFUSES**, rule `matches_nothing`. All three markers absent at depth 93, 110 and 111. Panels: A 1/360, B 0/303, C 0/180 |
| `SRR36700426` | B16F10 melanoma, same strain as MC38 | **REFUSES**, rule `matches_nothing`. All three markers absent at depth 128, 119 and 124. Panels: A 0/360, B 0/303, C 0/180 |
| `SRR15702205` | LLC1 lung carcinoma, same strain as MC38 | **REFUSES**, rule `matches_nothing`. All three markers absent at depth 84, 108 and 111. Panels: A 0/360, B 0/303, C 0/180 |

**Why the two same-strain refusals matter.** B16F10 and LLC1 are C57BL/6 tumours, the same
mouse strain as MC38. A strain difference alone could explain a refusal for CT26, since
CT26 is BALB/c. It cannot explain the refusals for B16F10 and LLC1. So they are a harder
test of whether the checker can say "not MC38" when the host mouse is the same.

To spot-check the known samples yourself, run the fast check first:

```
cd mc38id
python scripts/calibrate.py --runs SRR13594944,SRR8558688,SRR11171670,DRR1000053
```

This default mode reads only the three Trp53 sites. It gives a marker reading only, with no
panel scores and no lineage verdict. For the full verdict, add `--full`:

```
cd mc38id
python scripts/calibrate.py --runs SRR13594944 --full
```

`--full` checks every panel site and runs the same verdict as `report`. It is slower than the
default mode. Run `calibrate.py` with no `--runs` to check every CRAM in `data/cram/`. Both
modes read CRAM files from `data/cram/` and need `data/ref/GRCm39.fa` (or `--ref`).

The pilot's outgroup test is in `results/summary.md` §9. COSMIC signature fitting, which is
a separate analysis, is in §10 of the same file.

---

## How the panels are made

A panel is a list of variant sites that define one group.

1. A sample "carries" a site if its genotype has any non-reference allele.
2. A group's full set is every site carried by at least one of its members.
3. A group's **exclusive** panel is that set minus every site carried by either of the
   other two groups, and minus every site carried by any outgroup.
4. Outgroups are samples labelled `out_*` or `outgroup` in `groups.tsv`. They add no
   members and no sites to any group's full set, but their carriers are subtracted from
   every exclusive panel. The samples marked `unplaced` are left out of both sides.

The panels are not typed into the code. They are read from `results/variants/somatic.vcf.gz`
and `mc38id/data/groups.tsv` every time they are built. The result is cached in
`mc38id/cache/`. The cache is only used when the VCF and the groups file still match.

An exclusive panel is the full set minus the sites carried by the other two groups and by
the outgroups. The outgroup step works like this. A site that one of the three unrelated
cancer lines also carries is not evidence of MC38 lineage. It might be a variant common in
mice, not something MC38 acquired. So it is removed from the exclusive panels. It stays in
the group's full set. In the 19-sample run, this step removed 2 sites from group A, 2 from
group B and 0 from group C. In total, 240 of the 1,090 somatic sites are carried by at least
one outgroup.

These rules reproduce the pilot's panel sizes in `results/summary.md` (line 33 and §1): group
A 360 exclusive of 367, group B 303 of 310, and group C 180 of 185. The tool checks its own
numbers against those figures and records the match.

Panel sizes are derived at runtime from the VCF, so they are not fixed. They will change
again when the VCF is regenerated. Any panel number printed in this README is a snapshot
from the 19-sample run. Run `python -m mc38id.cli status` to see the sizes the tool derives
from your copy of the VCF.

To rebuild the panels and print the counts:

```
cd mc38id
python scripts/derive_panels.py
```

Use `--vcf PATH` to point at another VCF, and `--no-cache` to skip the cache.

---

## Input formats

- **BAM or CRAM.** Best choice. The tool counts reads at each site. CRAM needs `--ref`.
- **VCF or VCF.gz.** Usable, with limits. A variants-only VCF has no record for most sites
  that are not variable. A site with no record is `unknown_from_vcf`. It is not reference.
  Calls rest only on sites that have a record for your sample. If the VCF has several
  samples, pass `--sample NAME`.
- **BCF.** Accepted by the format detector.

---

## What this cannot tell you

**Read this section before you use a call for anything important.**

- **Group C is capped at moderate confidence.** Its marker R242L is subclonal, with VAF
  0.11-0.28. In one of its three pilot samples (mc38_2020, 15 of 139 reads), it was genotyped
  reference by the pilot's caller although 15 reads carry the alternate allele. The tool never
  reports group C as high confidence.
- **Apc is not detectable at this depth.** Across the gene, the pilot sees 0 to 4 reads
  (`results/advanced.md` §2). The pilot is silent on Apc. It is not negative. Nothing this tool
  reports speaks to Apc.
- **The count of four groups is not confirmed.** This pilot sees three groups. It also sees
  two unplaced samples, mc38_2023b and mc38_2023c. Their RNA-seq shows high host immune
  expression (Ptprc/CD45 at 619 CPM, against 13-33 elsewhere, `results/advanced.md` §1).
  They are not a fourth group.
- **The A, B, and C labels are pilot-internal.** They are not mapped to the conjecture's
  published A, B, and C labels. Do not assume that they match.
- **RNA-seq sees only expressed genes.** A missing variant can mean the gene is not
  expressed, not that the mutation is absent.
- **Jaccard is narrow.** The Jaccard index is the share of variants that two samples have in
  common, out of all the variants seen in either. The tool reports it only over this pilot's
  panel sites that your file covered. It is not genome-wide. It is not comparable with the
  study's headline numbers.
- **Panel sizes will change.** They come from the 19-sample joint call and will change if the
  VCF is regenerated. Any number in this README is a snapshot.
- **Refusals are tested against three outgroups only.** The outgroup step removes sites that
  these three lines carry. It does not show that a sample is MC38 when it matches none of
  them. A tumour that is not MC38 but shares many variants with one of the MC38 groups could
  still be called. The checker compares against the pilot's panels, and nothing more.
- **A VCF cannot separate "examined and reference" from "never covered."** For a firm answer,
  supply a BAM or CRAM.

---

## Layout of `mc38id/`

| Path | What it is |
|---|---|
| `run.sh` | Starts the web server. Checks that pysam imports first. |
| `mc38id/config.py` | Paths, thresholds, and the `MC38ID_*` environment variables. |
| `mc38id/genotype.py` | Reads the file and counts reads or variants at each site. Sets the per-site state. |
| `mc38id/panels.py` | Builds the A, B, and C panels from the VCF and `groups.tsv`. Caches them. |
| `mc38id/call.py` | The eight decision rules. Returns a call or a refusal, with caveats. |
| `mc38id/api.py` | Builds the full report. The CLI, the API, and `calibrate.py` all use it. |
| `mc38id/evidence.py` | Reads the `results/` files for the evidence browser. |
| `mc38id/server.py` | The HTTP server. Serves the web page and the JSON API. |
| `mc38id/cli.py` | The command-line checker. |
| `mc38id/web/` | The browser page: HTML, CSS, and plain ES-module JavaScript. Charts are inline SVG. |
| `data/marker_sites.tsv` | The three Trp53 sites. |
| `data/groups.tsv` | Which sample belongs to which group. |
| `scripts/derive_panels.py` | Rebuilds and prints the panels. |
| `scripts/calibrate.py` | Checks known CRAM files against the panels. |
| `tests/` | The unit and end-to-end tests. |

Environment variables, all optional:

- `MC38ID_REPO_ROOT`, `MC38ID_VCF`, `MC38ID_SAMPLES`, `MC38ID_REF_FASTA`, `MC38ID_CACHE_DIR`
- Thresholds: `MC38ID_MIN_BASEQ` (default 20), `MC38ID_MIN_MAPQ` (20), `MC38ID_MIN_DEPTH` (8),
  `MC38ID_MIN_ALT_READS` (3), `MC38ID_MIN_VAF` (0.10), `MC38ID_SUBCLONAL_MIN_VAF` (0.05)

The base-quality default is 20, deliberately matching the pilot's own pipeline
(`scripts/03_call_variants.sh` uses `-q 20 -Q 20`). At 20 this tool reproduces
`results/hotspots.tsv` exactly on all three Trp53 markers across every validation CRAM; at
the looser value of 13 three of those cells differ by one to three reads. A lineage checker
should not disagree with the analysis that defined the lineages. Set `MC38ID_MIN_BASEQ=13`
if you want the looser `bcftools` default instead.

---

## Run the tests

```
cd mc38id
python -m unittest
```

The tests use only the standard library. Which parts need which inputs:

- **Needs `results/variants/somatic.vcf.gz`:** the panel and end-to-end tests. Without this file
  they are skipped with a message.
- **Needs `data/meta/samples.tsv`:** some tests read it. Without it, a copy of the repository
  without `data/` gives failures and errors in these tests.
- **Needs `MC38ID_SLOW_TESTS=1` and `data/cram/`:** the full-panel CRAM runs. They are slow.
  They are off by default.

The tests are not independent of the data. In a copy with no `data/` folder, some tests fail
or error, because `data/meta/samples.tsv` is missing. To see every test pass, run them from
a copy that has `data/meta/` and the somatic VCF.

---

## Data and git

`data/` in the repository root is git-ignored. Do not commit anything
from it. `mc38id/cache/` is also git-ignored. Do not commit it either.
