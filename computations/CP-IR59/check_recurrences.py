"""Exact finite checks for CP-IR59. Optional argument: statement archive path."""
import hashlib
import math
import re
import sys
import tarfile
from fractions import Fraction
from pathlib import Path


def check_archive(archive):
    assert hashlib.sha256(archive.read_bytes()).hexdigest() == (
        "8320c39d8c43ba74d4ba5d3b2e3bb87a6340764d1c2e5d923d3f99f848636796")
    with tarfile.open(archive, "r:gz") as source:
        entries = [e for e in source if e.isfile() and e.name.endswith(".lean")]
        files = {Path(e.name).stem: source.extractfile(e).read() for e in entries}
    root = Path(__file__).resolve().parents[2]
    audit = (root / "checkpoints/CP-IR59/statement-map.md").read_text()
    rows = [s for s in re.findall(r"^\| ([A-Z]\w+) \|", audit, re.M) if s != "File"]
    assert len(entries) == len(files) == len(rows) == 41 and set(rows) == set(files)
    for name in sorted(files):
        assert b"theorem statement : Statement := sorry" in files[name]
        if name.startswith("Skolem"):
            print(name, hashlib.sha256(files[name]).hexdigest())
    print(len(rows), "distinct statement files and matching rows")


def grid_checks():
    # One period of target-grid fractional parts, with both signs of the
    # convergent error. Include equality with a grid point and m=q.
    checks = 0
    for q in range(2, 53):
        for p in range(1, q):
            if math.gcd(p, q) != 1:
                continue
            inv = pow(p, -1, q)
            for i in [0, q // 2, q - 1]:
                for f in [0, 1, 5, 10]:
                    target = (i + Fraction(f, 11)) / q
                    for sign in (-1, 1):
                        for e in (1, 10):
                            rot = Fraction(p, q) + sign * Fraction(e, 11*q*q)
                            for side in (-1, 1):
                                j = math.floor(side * q * target) + (1 if sign == side else 2)
                                m = ((side * j * inv - 1) % q) + 1
                                dist = (side * (m * rot - target)) % 1
                                assert 0 < dist < Fraction(2, q) and 1 <= m <= q
                                checks += 1
    print(checks, "one-sided grid inclusions")


def local_checks():
    # Independent check of (S) in the statement comparison, away from 2, 3.
    count = 0
    for a in range(32):
        for b in range(32):
            for t in range(32):
                data = [3*a, 2*b, t]
                g = min(data)
                if data.count(g) < 2 or g >= 12:
                    continue
                u, v, w = (x - g for x in data)
                cond = 0 if t == 0 else (1 if a == 0 else 2)
                assert 6 * int(max(u, v, w) > 0) <= 2*u + 3*v + 6*cond - g
                count += 1
    print(count, "valuation tuples for the tame inequality")


if __name__ == "__main__":
    if len(sys.argv) > 1:
        check_archive(Path(sys.argv[1]))
    grid_checks()
    local_checks()
