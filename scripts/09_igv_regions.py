#!/usr/bin/env python3
"""Stage 9: write the genomic locations you can open yourself in IGV or the
UCSC Genome Browser, so you can look at the actual reads rather than trust us.

For each hotspot gene we emit:
  - the whole-gene view (to see overall coverage)
  - a tight window around each variant that survived filtering (to see the reads)

Open IGV, set the genome to Mouse GRCm39/mm39, File > Load from File, choose
data/cram/*.cram (IGV needs data/ref/GRCm39.fa too, since CRAM stores only
differences from the reference). Paste a location into the search box.
"""
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
VCF = ROOT / "results/variants/somatic.vcf.gz"
OUT = ROOT / "results/igv_regions.md"
PAD = 60

genes = [l.split("\t") for l in (ROOT/"data/meta/genes.tsv").read_text().strip().split("\n")[1:]]
lines = ["# Locations to inspect yourself (GRCm39 / mm39)\n",
         "IGV: set genome to **Mouse GRCm39 (mm39)**, load `data/cram/*.cram`,",
         "and keep `data/ref/GRCm39.fa` in place (CRAM needs it).\n",
         "What to look for: a real mutation shows the same non-reference base in many reads,",
         "on both strands, away from read ends. An artefact clusters at read ends or on one strand only.\n"]

for name, chrom, start, end, strand, ens, why in genes:
    lines.append(f"\n## {name}  (`{chrom}:{start}-{end}`)\n\n_{why}_\n")
    if VCF.exists():
        q = subprocess.run(
            f"bcftools query -r {chrom}:{start}-{end} -f '%CHROM\\t%POS\\t%REF\\t%ALT\\n' {VCF}",
            shell=True, capture_output=True, text=True).stdout.strip()
        if q:
            for line in q.split("\n"):
                c, p, r, a = line.split("\t")
                p = int(p)
                lines.append(f"- `{c}:{p-PAD}-{p+PAD}` — {r}>{a} at {c}:{p}")
        else:
            lines.append("- no variants survived filtering in this gene")

OUT.write_text("\n".join(lines) + "\n")
print(f"wrote {OUT}")
