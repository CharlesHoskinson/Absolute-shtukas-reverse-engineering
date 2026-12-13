#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
python3 -B rounds/212/residues.py
for n in {213..221}; do
    if [[ $n == 217 ]]; then
        python3 -B rounds/217/classify.py
        python3 -B rounds/217/controls.py
        python3 -B rounds/217/bernstein.py
    fi
    python3 -B "rounds/$n/check.py"
done
python3 -B rounds/222/check.py
