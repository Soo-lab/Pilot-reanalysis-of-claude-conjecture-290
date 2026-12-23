#!/usr/bin/env python3
"""Regenerate the MC38 group panels from the somatic VCF and groups.tsv.

Usage (from the repository root):
    python mc38id/scripts/derive_panels.py
    python mc38id/scripts/derive_panels.py --out panels.tsv        # writes mc38id/cache/panels.tsv
    python mc38id/scripts/derive_panels.py --vcf /path/copy.vcf.gz --no-cache

Prints per-group union and exclusive counts, the sites each group lost to outgroup
carriers (out-removed), the outgroup carrier union, the published-figure checks, the
sample count, skipped samples and the VCF mtime. Nothing is hand-copied: every number
comes from derive_panels().

Owner: forge-data.
"""

import argparse
import logging
import sys
from datetime import datetime
from pathlib import Path

APP_DIR = Path(__file__).resolve().parents[1]  # .../mc38id (holds the mc38id package)
if str(APP_DIR) not in sys.path:
    sys.path.insert(0, str(APP_DIR))

from mc38id import config  # noqa: E402
from mc38id import panels  # noqa: E402


def _write_tsv(p, out_name):
    cache_dir = Path(config.CACHE_DIR).resolve()
    target = (cache_dir / out_name).resolve()
    if cache_dir != target.parent and cache_dir not in target.parents:
        raise SystemExit(f"--out must stay inside {cache_dir}; got {out_name!r}")
    target.parent.mkdir(parents=True, exist_ok=True)
    with open(target, "w", encoding="utf-8") as fh:
        fh.write("group\tchrom\tpos\tref\talt\n")
        for g in panels.MC38_GROUPS:
            for chrom, pos, ref, alt in p.groups[g].sites:
                fh.write(f"{g}\t{chrom}\t{pos}\t{ref}\t{alt}\n")
    return target


def _fmt_mtime(mtime):
    if mtime is None:
        return "unknown"
    return datetime.fromtimestamp(mtime).astimezone().isoformat(timespec="seconds")


def main(argv=None):
    ap = argparse.ArgumentParser(description="Derive the A/B/C exclusive panels from the VCF.")
    ap.add_argument("--vcf", help="somatic VCF (default: config.VARIANTS_VCF, env MC38ID_VCF)")
    ap.add_argument("--groups", help="groups.tsv (default: mc38id/data/groups.tsv)")
    ap.add_argument("--out", metavar="NAME.tsv",
                    help="write the exclusive panels to a TSV inside mc38id/cache/")
    ap.add_argument("--no-cache", action="store_true", help="ignore and do not write the disk cache")
    ap.add_argument("-v", "--verbose", action="store_true", help="also show excluded-sample notes")
    args = ap.parse_args(argv)

    logging.basicConfig(
        level=logging.INFO if args.verbose else logging.WARNING,
        format="%(levelname)s: %(message)s",
    )

    p = panels.derive_panels(vcf_path=args.vcf, groups_path=args.groups, use_cache=not args.no_cache)
    if not p.available:
        print(f"Panels not available: {p.error}", file=sys.stderr)
        return 1

    print(f"VCF:        {p.vcf_path}")
    print(f"VCF mtime:  {_fmt_mtime(p.vcf_mtime)}   size: {p.vcf_size} bytes")
    print(f"groups.tsv: {p.groups_path}")
    print(f"Samples in VCF: {p.source_sample_count}   records: {len(p.all_sites)} sites"
          f"   (duplicates merged: {p.duplicate_sites}, no-ALT records dropped: {p.unusable_sites})")
    print(f"Source: {'disk cache' if p.from_cache else 'fresh build'}")
    print()
    print(f"{'group':<8}{'union':>8}{'exclusive':>12}{'out-removed':>13}   members")
    for g in panels.MC38_GROUPS:
        gp = p.groups[g]
        print(f"{g:<8}{gp.union_size:>8}{gp.exclusive_size:>12}{gp.outgroup_removed:>13}"
              f"   {', '.join(gp.members)}")
    print()
    print(f"Outgroup carriers: {p.outgroup_union_size} sites are carried by at least one outgroup sample.")
    print("  out-removed: sites that would be exclusive to the group but an outgroup also carries.")
    print("  exclusive = union minus sites carried by another MC38 group or by an outgroup.")
    print()
    if p.checks:
        for c in p.checks:
            status = "matches" if c["match"] else "DIFFERS"
            print(f"published check {c['group']}: union {c['union']} / exclusive {c['exclusive']}"
                  f"  (published {c['published_union']} / {c['published_exclusive']})  {status}")
        print()
    print(f"Skipped samples: {len(p.skipped)}")
    for s in p.skipped:
        print(f"  {s['sample']}: {s['reason']}")

    if args.out:
        target = _write_tsv(p, args.out)
        print()
        print(f"Wrote exclusive panels to {target}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
