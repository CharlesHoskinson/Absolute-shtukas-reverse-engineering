"""Gaussian q-Witt formulas, direct exact checks. Python 3.12."""
from collections import Counter
from functools import lru_cache
from math import factorial, gcd, prod
from pathlib import Path
import sys

for num in (55, 62, 65,):
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / f"CP-IR{num}"))
from check_qwitt import direct_matrix, phi, q_power
from check_planes import comp, power_ring, val
from check_slopes import image_length


@lru_cache(maxsize=None)
def gaussian(u, v, d):
    """Gaussian binomial in Z[q]/(q^d-1), by its recurrence."""
    if not u or not v:
        return (1,)+(0,)*(d-1)
    if u > v:
        return gaussian(v, u, d)
    a, b = gaussian(u, v-1, d), gaussian(u-1, v, d)
    return tuple(x+b[(i-v) % d] for i, x in enumerate(a))


def times(a, b):
    return tuple(sum(x*b[(i-j) % len(b)] for j, x in enumerate(a))
                 for i in range(len(b)))


def multinomial(a, u, d):
    t = gaussian(u, 0, d)
    for i in range(1, a):
        t = times(t, gaussian(u, i*u, d))
    return t


def digits(p, b):
    return [p**i for i in range(b.bit_length())
            for _ in range(b//p**i % p)]


def scalar(p, t, parts, layer):
    r = p**t
    bs = [x*p**layer for x in parts]
    u, rest = divmod(factorial(r*sum(bs)),
                     factorial(r)**len(bs)*prod(factorial(x)**r for x in bs))
    assert not rest
    return u


def coefficients():
    k = h = s = m = 0
    for u in range(1, 37):
        for v in range(1, 37):
            g = gcd(u, v)
            assert all(x*g % (u+v) == 0 for x in gaussian(u, v, g))
            k += 1
        for a in range(1, min(12, 144//u)+1):
            t = multinomial(a, u, u)
            assert all(x % factorial(a) == 0 for x in t)
            assert all(x % (a*factorial(a)) == 0 for x in times(t, t))
            h += 1
    for p in (2, 3, 5, 7):
        for j in range(4):
            for t in (1, 2, 3):
                a = p**t
                for b in range(1, min(144//p**(t+j), 30)+1):
                    q = multinomial(a, b*p**j, p**j)
                    z = (a-1)//(p-1)*(len(digits(p, b))-1)
                    divisor = factorial(a)*p**z
                    assert all(x % divisor == 0 for x in q)
                    assert sum(q)//divisor % p != 0
                    s += 1
        for t in (1, 2):
            for b in range(1, 11):
                for r in range(1, min(b, 5)+1):
                    for parts in comp(b-r, r):
                        parts = tuple(x+1 for x in parts)
                        c = scalar(p, t, parts, 0)
                        z = val(p, c)
                        assert (z == 0) == (sorted(parts) == digits(p, b))
                        for layer in (1, 2):
                            if b*p**(t+layer) > 1600:
                                break
                            new = scalar(p, t, parts, layer)
                            assert (new-c) % p**(layer+z) == 0
                            c = new
                        m += 1
    return k, h, s, m


def compare(p, e, u, j, a, b, c):
    """Compare actual F columns at a monomial of depth c>0 to the
    products of divided powers on digit factors, using triangular
    elimination on the receiving q-Witt coefficients.
    """
    assert 1 <= c <= a
    mod = p**(a+j)
    power = power_ring(p, e, u, mod)
    size = e*p**j
    target = [[p**(a-c)*col.get(i, 0) for i in range(size)]
              for col in direct_matrix(p, e, u, j, c)]
    rows = []

    def add(layers, i, q, exponent, scale):
        for q0, sign in q_power(p, i, q):
            for k, x in enumerate(power(exponent)):
                if x:
                    layers[i][e*q0+k] += sign*x*scale % mod

    def solve(layers):
        col = [0]*size
        for i in range(j, -1, -1):
            off = e*(p**(i-1) if i else 0)
            for s, x in layers[i].items():
                rem, scale = x % mod, p**(j-i)
                assert rem % scale == 0
                t = rem // scale
                col[off+s] = t % p**a
                q, exponent = divmod(s, e)
                for low in range(i):
                    add(layers, low, q, exponent*p**(i-low), -scale*t)
        return col

    for t in range(1, c+1):
        parts = [x*p**(a-t) for x in digits(p, b)]
        # Evaluate Gaussian scalars by power series modulo q^(p^j)-1
        # and then on each cyclotomic factor by polynomial remainder.
        g = gaussian(0, 0, p**j)
        total = 0
        for x in parts:
            y = multinomial(p**t, x*p**j, p**j)
            g = times(g, tuple(z//factorial(p**t) for z in y))
            g = times(g, gaussian(total, x*p**(t+j), p**j))
            total += x*p**(t+j)
        scales = []
        for i in range(j+1):
            layer = [0]*phi(p, i)
            for z, x in enumerate(g):
                for y, sign in q_power(p, i, z):
                    layer[y] += x*sign
            assert not any(layer[1:])
            assert layer[0] == scalar(p, t, parts, j-i)
            scales.append(layer[0])
        for q in range(p**j):
            for k in range(e):
                layers = [Counter() for _ in range(j+1)]
                for i in range(j+1):
                    add(layers, i, q, k*p**(t+j-i), scales[i]*p**(a-t))
                rows.append(solve(layers))
    # Equality of both subgroup lengths and of the length of their sum.
    assert (image_length(rows, p, a) == image_length(target, p, a)
            == image_length(target+rows, p, a))


def main():
    print('Rotation, divided-power (two exponents), valuation, digit tests:',
          coefficients())
    n = wild = 0
    for p in (2, 3, 5, 7):
        for j in range(3):
            for a in range(1, 4):
                for b in range(1, 11):
                    if b*p**(j+a) > 144 or p**j > 12:
                        continue
                    for e in range(1, 6):
                        for u in ([0] if e == 1 else [0, 1]):
                            for c in range(1, a+1):
                                compare(p, e, u, j, a, b, c)
                                n += 1
                                wild += int(e % p == 0)
    print(n, 'exact subgroup comparisons, including', wild, 'wild')


if __name__ == '__main__':
    main()
