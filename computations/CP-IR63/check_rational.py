"""Verify the integral rational splitting and both lists of minima in IR63."""
from fractions import Fraction
from math import gcd
from check_minimum import divisors, enumerate_short, phi, q_power, ram


def determinant(mat):
    a = [list(row) for row in mat]
    d = 1
    sign = 1
    for i in range(len(a)-1):
        j = next(j for j in range(i, len(a)) if a[j][i])
        if i != j:
            a[i], a[j] = a[j], a[i]
            sign = -sign
        for row in a[i+1:]:
            b = row[i]
            for k in range(i+1, len(a)):
                v = row[k]*a[i][i] - b*a[i][k]
                row[k], r = divmod(v, d)
                assert not r
            row[i] = 0
        d = a[i][i]
    return sign*a[-1][-1]


def inverse(mat):
    n = len(mat)
    z = [[Fraction(x) for x in row] + [Fraction(j == i) for j in range(n)]
         for i, row in enumerate(mat)]
    for i in range(n):
        diag = z[i][i]
        assert diag > 0
        z[i] = [x/diag for x in z[i]]
        for j in range(n):
            if j != i:
                v = z[j][i]
                z[j] = [x-v*y for x, y in zip(z[j], z[i])]
    return [row[n:] for row in z]


def full_span(vectors, n):
    pivots = {}
    for v in vectors:
        z = [Fraction(x) for x in v]
        for i, row in pivots.items():
            z = [x-z[i]*y for x, y in zip(z, row)]
        i = next((i for i in range(n) if z[i]), None)
        if i is not None:
            pivots[i] = [x/z[i] for x in z]
        if len(pivots) == n:
            return True
    return False


def primitive(m):
    n = phi(m)
    gram = [[ram(m, a-b) for a in range(n)] for b in range(n)]
    primes = [p for p in divisors(m) if len(divisors(p)) == 2]
    count = 0
    for g, bound in ((gram, n), (inverse(gram), Fraction(2**len(primes), m))):
        vectors = []
        for v, sq in enumerate_short(g, bound):
            assert sq == bound
            vectors.append(v)
        assert full_span(vectors, n)
        count += len(vectors)
    return count


def split(n, g):
    b = max(t for t in divisors(n) if gcd(t, g) == 1)
    a = n//b
    ulist = divisors(a)
    rows = []
    for m in divisors(n):
        for h in range(phi(m)):
            # Apply V_(n/m) to q^h tau_m(g). At fixed conductor u | A use
            # Fourier inversion in the prime-to-g group ring of order B.
            row = []
            for u in ulist:
                powers = q_power(u, h)
                for x in range(b):
                    v = sum((n//m)*g**(m//(u*t))*ram(t, h-x)
                            for t in divisors(b) if m % (u*t) == 0)
                    value, rem = divmod(v, b*g*(a//u))
                    assert rem == 0
                    row.extend(value*y for y in powers)
            assert len(row) == n
            rows.append(row)
    assert abs(determinant(rows)) == 1


if __name__ == "__main__":
    total = sum(primitive(m) for m in range(1, 25))
    count = 0
    for n in range(1, 37):
        for g in (1, 2, 3, 4, 6, 9, 10, 12, 210, 900):
            split(n, g)
            count += 1
    print("primitive pairs", 24, "shortest vectors on both sides", total)
    print("integral basis changes", count)
