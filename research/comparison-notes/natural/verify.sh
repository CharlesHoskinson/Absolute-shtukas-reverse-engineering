#!/usr/bin/env bash
# Run in a capped scope from the project root after preparing formal/.lake.
set -euo pipefail
cd "$(dirname "$0")"
export GIT_NO_LAZY_FETCH=1
lib=../library/natural_lean
mkdir -p ../library
rev=14305b83fab2ae2681c63605af4af8312084c55c
if [ ! -d "$lib" ]; then
    git clone --no-checkout https://github.com/medovina/natural_lean.git "$lib"
    git -C "$lib" checkout --detach "$rev"
fi
test "$(git -C "$lib" rev-parse HEAD)" = "$rev"
git -C "$lib" diff --exit-code HEAD -- Natural.lean Natural
cmp ../formal/lean-toolchain "$lib/lean-toolchain"
test "$(git -C ../formal/.lake/packages/mathlib rev-parse HEAD)" = 56a005855ea17e0b0958f73ec801ae140b0a1679
bash build-natural.sh
bash run.sh -o .build/Formula.olean Formula.lean
bash run.sh -o .build/Audit.olean Audit.lean
bash compile.sh
python3 -B audit.py
bash test.sh .build/audit/*.lean
if grep -E 'PANIC|sorryAx|uses .sorry.' .build/{logs,read}/*.log; then exit 1; fi
