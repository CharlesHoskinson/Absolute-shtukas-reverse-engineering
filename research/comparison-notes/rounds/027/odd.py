"""Reproduce Projection.md on the local A45 mirror. Requires NumPy, no downloads."""
import hashlib
import sys
from collections import Counter
from fractions import Fraction
from pathlib import Path

if not __debug__:
    raise RuntimeError("Assertions must be enabled")
sys.dont_write_bytecode = True
root = Path(__file__).resolve().parents[2] / 'brox/ad742051/computations'
for path, digest in {
    'CP-A41/scalar.py': '30a4c8a29cff72f2a98fa0b25e220964cf2a6b04b1169130c4895f0bc47f4095',
    'CP-A41/local_scalar.py': '3c94cb8e9ab2a28837a0f6367206ed8419006b0784c2c6bb50d5f70ee663122d',
    'CP-A45/check_next_digits.py': 'c8b6710314523cddcb745aff5000d2b9463dbf65f69e9c8b0c8ea386b48f8395',
}.items():
    assert hashlib.sha256((root / path).read_bytes()).hexdigest() == digest, path
sys.path.insert(0, str(root / 'CP-A45'))
import check_next_digits as a

places = (3, 5, 7, 17, 43)
tops = (0, 0, 1, 1, 0)
lam = Fraction(96, 215)
charts = (lam, 1/lam, 1-lam, 1-lam, 1/lam)

def odd_bit(value, p, chart):
    # Cancel the valuation using the leading half-nome before Euler's test.
    x = Fraction(value)
    while x.numerator % p == 0:
        x /= chart / 16
    while x.denominator % p == 0:
        x *= chart / 16
    residue = x.numerator * pow(x.denominator, -1, p) % p
    return int(pow(residue, (p-1)//2, p) == p-1)

def free_bit(value):
    v = 0
    while value % 2 == 0:
        value //= 2
        v += 1
    return (v + (value**2-1)//8) % 2

def main():
    ref, sol = a.run()
    assert len(sol) == 512
    print('Python', sys.version.split()[0], 'NumPy', a.np.__version__)
    for p, i, chart in zip(places, tops, charts):
        assert chart / 16 == a.PLACES[p][0]
        for sw in (1, 3):
            assert ref(a.local_gens(p, sw)[0])[i] == 0
        for value in a.U:
            assert odd_bit(value, p, chart) == a.loc(value, p)[0]
    first = tuple(odd_bit((15, 1)[i], p, t) for p, i, t in zip(places, tops, charts))
    assert first == (1, 0, 0, 0, 0)
    for p in (7, 17):
        assert odd_bit(1-lam, p, 1-lam) == 0
    assert free_bit(-510) == 1 and free_bit(30) == 1
    assert all(free_bit(v) == 0 for v in (-1, 10, -1190, -714))
    base = a.pair(2, 15)
    by_pair = {x >> 21: x for x in sol}
    assert len(by_pair) == 512
    seen = set()
    counts = Counter()
    for mask in range(16):
        c1, c2, c3, c4 = bits = [(mask >> j) & 1 for j in range(4)]
        pair = base
        for b, v in zip(bits, a.C):
            if b:
                pair ^= v
        for tors in a.span(a.T0):
            x = by_pair[pair ^ tors]
            assert x not in seen
            seen.add(x)
            chars = [a.rad((x >> (7*j)) & 127) for j in range(5)]
            odd = tuple(odd_bit(chars[i], p, t) for p, i, t in zip(places, tops, charts))
            digit = a.hil(chars[1], 2)
            assert digit == c1 ^ c2
            assert odd == (c2 ^ c4, 0, digit, digit, 0)
            assert free_bit(2*chars[4]) == 1
            counts[odd] += 1
    assert seen == set(sol) and sorted(counts.values()) == [128]*4
    print('R(y1)/4 mod 2', first)
    print('R(Y)/16 mod 2 counts', sorted(counts.items()))
    print('A244 relation checked on', len(seen), 'necessary patterns')

if __name__ == '__main__':
    main()
