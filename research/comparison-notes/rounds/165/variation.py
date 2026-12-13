"""Test the freedom to change a solution by a rational quadratic character."""

from fractions import Fraction
from itertools import product


def value(a, p):
    # The odd valuation of mu is -1 at 5,43 and +1 at 7,17.
    u = Fraction(119, 215) * (p if p in (5, 43) else Fraction(1, p))
    x = a if a != p else -u.numerator * pow(u.denominator, -1, p)
    return int(pow(x, (p - 1) // 2, p) != 1)


def vector(a):
    return tuple(value(a, p) for p in (5, 43, 7, 17))


rows = list(map(vector, (-1, 2, 3)))
assert rows == [(0, 1, 1, 0), (1, 1, 0, 0), (1, 1, 1, 1)]
assert {vector((-1) ** i * 2**j * 3**k) for i, j, k in product((0, 1), repeat=3)} == {
    v for v in product((0, 1), repeat=4) if sum(v) % 2 == 0
}
print(rows)
