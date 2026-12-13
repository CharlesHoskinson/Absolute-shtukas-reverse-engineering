#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
for n in {204..211}; do
    python3 -B "rounds/$n/check.py"
done
