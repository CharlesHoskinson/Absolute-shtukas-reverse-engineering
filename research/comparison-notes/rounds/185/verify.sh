#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
python3 -B check.py
for mode in full no-mix no-arch; do
    expected=sat
    if [[ $mode == full ]]; then expected=unsat; fi
    a=$(python3 -B boxes.py "$mode" | z3 -in)
    b=$(python3 -B boxes.py "$mode" | cvc5 --lang=smt2 --check-proofs)
    printf '%s  z3=%s  cvc5=%s\n' "$mode" "$a" "$b"
    [[ $a == "$expected" && $b == "$expected" ]]
done
