"""Exact finite checks for the two polynomial splittings and Taylor repair in IR54."""
from collections import defaultdict
from itertools import product
from math import comb


def indices(rectangle):
    return product(*(range(d + 1) for d in rectangle))


def add_to(result, poly):
    for monomial, coefficient in poly.items():
        result[monomial] += coefficient


def mul(left, right):
    result = defaultdict(int)
    for i, x in left.items():
        for j, y in right.items():
            result[tuple(a + b for a, b in zip(i, j))] += x * y
    return dict(result)


def factor_list(poly, rect, w, base, prime=None):
    """Expand a = sum of w-fold products of polynomials in the smaller box."""
    blocks = defaultdict(dict)
    for index, coefficient in poly.items():
        offsets = tuple(min(i // d, w - 1) for i, d in zip(index, rect))
        rem = tuple(i - j * d for i, j, d in zip(index, offsets, rect))
        if prime is not None:
            assert coefficient % (prime**w) == 0
            blocks[offsets, w - 1][rem] = coefficient // (prime ** (w - 1))
        else:
            assert abs(coefficient) <= base**w
            magnitude = abs(coefficient)
            sign = 1 if coefficient >= 0 else -1
            for v in range(w):
                if v == w - 1:
                    n = magnitude
                else:
                    magnitude, n = divmod(magnitude, base)
                if n:
                    blocks[offsets, v][rem] = sign * n

    for (offsets, v), last in sorted(blocks.items()):
        factors = []
        for rank in range(w - 1):
            index = tuple(d if rank < j else 0 for j, d in zip(offsets, rect))
            factors.append({index: (prime or base) if rank < v else 1})
        yield factors + [last]


def check_factors(poly, rect, w, base, prime):
    z = (0,) * len(rect)
    result = defaultdict(int)
    count = 0
    for factors in factor_list(poly, rect, w, base, prime):
        assert len(factors) == w
        count += 1
        term = {z: 1}
        for f in factors:
            for index, c in f.items():
                assert all(0 <= i <= d for i, d in zip(index, rect))
                if prime is None:
                    assert abs(c) <= base
                else:
                    assert c % prime == 0
            term = mul(term, f)
        add_to(result, term)
    assert count <= w ** (len(rect) + (prime is None))
    assert {i: x for i, x in result.items() if x} == {i: x for i, x in poly.items() if x}
    return count


def boxes():
    count = terms = 0
    for w in range(1, 7):
        for rect in [(3,), (2, 4), (1, 2, 3), (2, 1, 2, 1)]:
            indices_big = list(indices(tuple(w * x for x in rect)))
            for base in (3, 5, 11):
                radius = base**w
                # Both exact endpoints and mixed signed digits.
                poly = {i: (173 * j + j**2) % (2 * radius + 1) - radius
                        for j, i in enumerate(indices_big)}
                poly[indices_big[-1]] = radius
                terms += check_factors(poly, rect, w, base, None)
                prime = 7
                scaled = {i: prime**6 * x for i, x in poly.items()}
                terms += check_factors(scaled, rect, w, base, prime)
                count += 2
    print("polynomial reconstructions", count, "products", terms)


# All arithmetic below takes place in Z[sqrt(2)]. The three rational primes
# test ramified, inert and split reductions, respectively.
def mult(x, y):
    a, b = x
    c, d = y
    return a * c + 2 * b * d, a * d + b * c


def scale(n, x):
    return n * x[0], n * x[1]


def plus(x, y):
    return x[0] + y[0], x[1] + y[1]


def residues(x, n):
    return x[0] % n, x[1] % n


def power(x, n):
    z = (1, 0)
    for _ in range(n):
        z = mult(z, x)
    return z


def taylor():
    cells = rows = 0
    for prime, nodes in ((2, 1), (3, 2), (7, 5)):
        for prec in range(1, 6):
            order = 8
            modulus = prime**prec
            t = (3, -5)
            delta = scale(prime, (-19, 3))
            target = plus(t, delta)
            coefficients = [residues(power(delta, u), modulus) for u in range(prec)]
            for j in range(nodes):
                shifted = plus((j, 0), t)
                shifted_target = plus((j, 0), target)
                # Compare the operators on every input monomial, before
                # changing the domain basis to Hermite cardinal polynomials.
                for exponent in range(order * nodes):
                    for h in range(order):
                        expected = ((0, 0) if h > exponent else
                                    scale(comb(exponent, h), power(shifted_target, exponent - h)))
                        actual = row_combination = (0, 0)
                        for u in range(min(prec, exponent - h + 1)):
                            entry = mult(coefficients[u], power(shifted, exponent - h - u))
                            actual = plus(actual, scale(comb(exponent, h) *
                                                      comb(exponent - h, u), entry))
                            if h + u < order:
                                row_combination = plus(
                                    row_combination,
                                    scale(comb(h + u, u) * comb(exponent, h + u), entry))
                        assert residues(expected, modulus) == residues(actual, modulus)
                        cells += 1
                        if h + prec <= order:
                            assert actual == row_combination
                            rows += 1
    print("Taylor congruences", cells, "row identities", rows)


if __name__ == "__main__":
    boxes()
    taylor()
