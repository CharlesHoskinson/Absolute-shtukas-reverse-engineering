#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
for n in 188 189 190 191 192 193; do
    python3 -B "rounds/$n/check.py"
done
