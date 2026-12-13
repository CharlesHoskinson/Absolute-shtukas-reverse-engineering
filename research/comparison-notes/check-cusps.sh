#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
for n in 195 196 197 198 199 200 201 202; do
    python3 -B "rounds/$n/check.py"
done
python3 -B rounds/200/pell.py
