#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
python3 -B catalog.py --check
python3 -B rounds/171/check.py ../../computations/CP-IR02
for n in {172..184}; do
    python3 -B "rounds/$n/check.py"
done
python3 -B rounds/180/mordell.py
python3 -B rounds/183/minors.py
bash rounds/185/verify.sh
