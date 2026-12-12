"""Actual graph and ordinary conormal matrices. Python 3.12."""
from functools import lru_cache
from math import gcd
from pathlib import Path
import sys

for num in (55, 62, 65,):
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / f"CP-IR{num}"))
from check_qwitt import phi, q_power
from check_planes import val
from check_slopes import image_length


def root_of_order(p, t, height):
    for x in range(2, p):
        if pow(x, t, p) == 1 and all(pow(x, i, p) != 1 for i in range(1, t)):
            return pow(x, p**(height-1), p**height)
    raise ValueError('missing tame root')


def coefficients(p, e, height, t=1, cyclo=None):
    modulus = p**height
    if not cyclo:
        z = root_of_order(p, t, height) if t > 1 else 1

        @lru_cache(maxsize=None)
        def pair(a, b):
            # pi^a*(g pi)^b in pi^e=p, g pi=z*pi.
            shift, index = divmod(a+b, e)
            return tuple(int(i == index)*pow(z, b, modulus)*p**shift % modulus
                         for i in range(e))
        return pair

    # Uniformizer pi=zeta-1 in the power basis of zeta.
    depth, g = cyclo
    assert e == phi(p, depth)

    @lru_cache(maxsize=None)
    def pair(a, b):
        if a+b == 0:
            return (1,)+(0,)*(e-1)
        w, step = (pair(a-1, b), 1) if a else (pair(a, b-1), g)
        v = [-x for x in w]
        for i, x in enumerate(w):
            for r, sign in q_power(p, depth, i+step):
                v[r] += sign*x
        return tuple(x % modulus for x in v)
    return pair


def product_columns(p, e, j, high, sa, sb, b, c, pairs, graph=False):
    # All q-translates of the two V-Teich lifts of stages sa and sb,
    # multiplied at "high" then carried to stage j by V^(j-high).
    low = min(sa, sb)
    coeff = []
    for r in range(low+1):
        a0, b0 = b*p**(sa-r), c*p**(sb-r)
        if graph:
            coeff.append([x-y for x, y in zip(pairs(a0, b0), pairs(a0+b0, 0))])
        else:
            coeff.append(pairs(a0+b0, 0))
    scale = p**(j+high-sa-sb)
    for z in range(p**low):
        row = [0]*(e*p**j)
        for r in range(low+1):
            start = e*(p**(r-1) if r else 0)
            for q, sign in q_power(p, r, z):
                for i, x in enumerate(coeff[r]):
                    row[start+e*q+i] = sign*scale*x
        if any(row):
            yield row


def intersection(p, e, j, t=1, cyclo=None):
    height = 2*j+5
    pairs = coefficients(p, e, height, t, cyclo)
    full_index = e*(p**j-1)//(p-1)

    def index(rows):
        values = [k*e*p**j-image_length(rows, p, k)-full_index
                  for k in (height-1, height)]
        assert values[0] == values[1]
        return values[0]
    rows = []
    raw = None
    for high in range(j, -1, -1):
        for r in range(high+1):
            for s in range(high+1):
                for b in range(e):
                    for c in range(1, e):
                        rows.extend(product_columns(p, e, j, high, r, s, b, c,
                                                    pairs, graph=True))
        if high == j:
            raw = index(rows)
    closed = index(rows)
    i = p**val(p, cyclo[1]-1) if cyclo else 1
    assert closed == p**j*i
    assert 0 <= raw-closed <= (e-1)*(p**j-1)//(p-1)
    if e <= p-1:
        assert raw-closed == (e//t)*(p**j-1)//(p-1)
    return raw, closed


def disc(p, e, j):
    height = 2*j+3
    pairs = coefficients(p, e, height)
    total = cases = 0
    for w in range(2, p**j+9):
        r = 0
        while p**(r+1) < w:
            r += 1
        l = min(val(p, w), r, j)
        rows = []
        for u in range(1, w//2+1):
            v = w-u
            for sa in range(1+min(j, val(p, u))):
                for sb in range(1+min(j, val(p, v))):
                    for b in range(e):
                        for c in range(e):
                            for row in product_columns(p, e, j, j, sa, sb, b, c, pairs):
                                rows.append(row[:e*p**l])
        full = e*((j-l)*p**l+(p**l-1)//(p-1))
        actual = height*e*p**l-image_length(rows, p, height)-full
        assert actual == (height-1)*e*p**l-image_length(rows, p, height-1)-full
        assert actual == e*p**l*max(j-r, 0)
        total += actual
        cases += 1
    assert total == e*(j*p**j-(p**j-1)//(p-1))
    return cases


def main():
    tame = wild = weights = 0
    for p in (3, 5, 7, 11, 13):
        for e in range(2, p):
            if (p-1) % e:
                continue
            for t in range(2, e+1):
                if e % t:
                    continue
                for j in range(4):
                    if e*p**j <= 80:
                        intersection(p, e, j, t)
                        tame += 1
    print(tame, 'tame graph matrix pairs')
    for p, degree in ((2, 2), (2, 3), (2, 4), (3, 2)):
        e = phi(p, degree)
        for g in range(2, p**degree):
            if gcd(p, g) != 1:
                continue
            for j in range(4):
                if e*p**j <= 50:
                    a, b = intersection(p, e, j, cyclo=(degree, g))
                    wild += 1
                    if j == 2 and degree <= 3:
                        print('cyclotomic', p, degree, g, j, 'raw', a, 'closed', b)
    print(wild, 'cyclotomic graph matrix pairs')
    for p in (2, 3, 5, 7):
        for j in range(4):
            for e in (1, 2, 3):
                if e*p**j <= 45:
                    weights += disc(p, e, j)
    print(weights, 'ordinary conormal product matrices')


if __name__ == '__main__':
    main()
