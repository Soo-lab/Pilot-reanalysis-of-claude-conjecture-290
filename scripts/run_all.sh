#!/usr/bin/env bash
# Run the whole pilot end to end, in order. Each step logs to logs/.
# Prerequisite: conda env create -f envs/environment.yml
set -euo pipefail
cd "$(dirname "$0")/.."
bash scripts/00_system_check.sh
bash scripts/01_build_index.sh            # ~10 min, once
bash scripts/02_fetch_align.sh 8000000    # ~30 min per sample
bash scripts/03_call_variants.sh
bash scripts/04_filter_variants.sh
python3 scripts/05_hotspots.py
python3 scripts/06_similarity.py
python3 scripts/08_adversarial.py
python3 scripts/09_igv_regions.py
python3 scripts/13_signatures.py          # COSMIC 96-channel signature fitting
python3 scripts/14_tree.py                # rooted tree, needs the three outgroup samples
echo "Done. See results/summary.md"
