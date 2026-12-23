#!/usr/bin/env bash
# Wave 3 chain: re-call variants across all 19 samples (16 MC38-labelled + 3 outgroups),
# re-filter, then build the rooted tree. Run after the three outgroup CRAMs are in place.
set -euo pipefail
cd "$(dirname "$0")/.."
source /opt/anaconda3/etc/profile.d/conda.sh
conda activate mc38-pilot
bash scripts/03_call_variants.sh
bash scripts/04_filter_variants.sh
python3 scripts/14_tree.py
echo "WAVE3_CHAIN_DONE"
