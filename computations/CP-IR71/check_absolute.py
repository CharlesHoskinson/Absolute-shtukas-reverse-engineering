"""Absolute q-Witt plane index. Exact checks against finite ghost lattices."""
from fractions import Fraction
from random import Random

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "CP-IR70"))

from check_filtered import example, phi


def recursion(p, e, chart, j):
    """Digits from square pivot matrices over Z_p[pi], pi^e=p."""
    m, r = len(chart), len(chart[0])
    n = m+r
    # At stage a the image contains p^a C^m. A pivot division
    # loses at most a p-adic digits. The modulus leaves j+3 spare.
    prec = j+3+m*j*(j+1)//2
    modulus = p**prec
    zero = (0,)*e
    one = (1,)+(0,)*(e-1)

    def val(x):
        out = e*prec
        for i, t in enumerate(x):
            if t:
                z = i
                while t % p == 0:
                    t //= p
                    z += e
                out = min(out, z)
        return out

    def times(a, x):
        return tuple(v*a % modulus for v in x)

    def add(x, y):
        return tuple((a+b) % modulus for a, b in zip(x, y))

    def prod(x, y):
        z = [0]*e
        for i, a in enumerate(x):
            for t, b in enumerate(y):
                k = i+t
                z[k % e] += a*b*(p if k >= e else 1)
        return tuple(c % modulus for c in z)

    def power(x, k):
        a = one
        while k:
            if k % 2:
                a = prod(a, x)
            x = prod(x, x)
            k //= 2
        return a

    def divide(x, y):
        k = val(y)
        assert k <= j*e and val(x) >= k

        def shift(u):
            return tuple(u[(i+k) % e]//p**((i+k)//e) for i in range(e))

        w = shift(y)
        b = times(pow(w[0], -1, p), one)
        scale = 1
        while scale < prec*e:
            b = prod(b, add(times(2, one), times(-1, prod(w, b))))
            scale *= 2
        return prod(shift(x), b)

    def dot(row, col):
        out = zero
        for x, y in zip(row, col):
            out = add(out, prod(x, y))
        return out

    # Store only Pi B_a(h), and solve for G_a by column operations.
    pi = [[times(-1, x) for x in line]+
          [one if t == k else zero for t in range(m)]
          for k, line in enumerate(chart)]
    blocks = [pi]*(j+1)
    qs, digits = [], []
    for a in range(j+1):
        # First m columns will be the pivot columns. Move to end below.
        cols = [list(x)+[one if i == t else zero for t in range(n)]
                for i, x in enumerate(zip(*blocks[0]))]
        unused = set(range(m))
        qlength = 0
        for l in range(m):
            v, k, i = min((val(cols[i][k]), k, i)
                          for i in range(l, n) for k in unused)
            assert v <= e*a
            qlength += v
            cols[l], cols[i] = cols[i], cols[l]
            unused.remove(k)
            for i in range(l+1, n):
                u = times(-1, divide(cols[i][k], cols[l][k]))
                cols[i] = [add(x, prod(u, y))
                           for x, y in zip(cols[i], cols[l])]
        for col in cols[m:]:
            assert all(val(x) >= e*(j+1) for x in col[:m])
        if a:
            digits.append(m*e+qs[-1]-qlength)
            assert 0 <= digits[-1] <= m*e
        qs.append(qlength)
        out = []
        for h, layer in enumerate(blocks[1:], 1):
            new = [[times(p if l >= r else 1, power(x, p**h)) for x in col[m:]]
                   for l, col in enumerate(cols[m:]+cols[:m])]
            out.append([[dot(row, col) for col in new] for row in layer])
        blocks = out
    return digits


def cost(p, ell, depth, e, u, c, j, direct=True):
    n, r = len(c)+len(c[0]), len(c[0])
    ds = example(p, ell, depth, e, u, n, r, j, c, long=not direct)
    num = sum((y-x)*p**(j-i) for i, (x, y) in enumerate(zip(ds, ds[1:]), 1))
    return ds, Fraction(num, e*phi(ell, depth)*p**j)


def extend(c, degree, f=1):
    return [[tuple(y for b in range(0, len(x), f)
                   for y in x[b:b+f]+(0,)*(f*(degree-1))) for x in row]
            for row in c]


def main():
    rng = Random(712026)
    ram = binary = direct = unram = 0
    for p in (2, 3, 5):
        for e in (2, 3, 4):
            for j in (1, 2, 3):
                for n, r in ((2, 1), (3, 1), (3, 2), (4, 2)):
                    if e*(n-r)*p**(2*j) > 160:
                        continue
                    for trial in range(6):
                        c = [[tuple(rng.randrange(-4, 5)*p**(trial % 2)
                                    for _ in range(e)) for _ in range(r)]
                             for _ in range(n-r)]
                        ds = recursion(p, e, c, j)
                        predict = sum(Fraction(x, e*p**(2*a))
                                      for a, x in enumerate(ds, 1))
                        if n == 2:
                            y = list(c[0][0])
                            v = e*j
                            for b, t in enumerate(y[1:], 1):
                                if t:
                                    l = b
                                    while t % p == 0:
                                        t //= p
                                        l += e
                                    v = min(v, l)
                            k, t = divmod(v, e)
                            assert ds == [0 if a <= k else
                                          e-t if (a-k) % 2 else t
                                          for a in range(1, j+1)]
                            binary += 1
                        old = cost(p, 2, 0, e, 0, c, j)[1]
                        use_direct = e*(n-r)*p**(2*j) <= 68
                        new = cost(p, 2, 0, e*p**j, 0, extend(c, p**j), j,
                                   use_direct)[1]
                        assert predict == new <= old, (p, e, j, c, ds, predict, new)
                        direct += int(use_direct)
                        ram += 1
    print(ram, "ramified square recursions,", binary, "binary formulas,",
          direct, "direct upper-field matrices")
    tame = 0
    for p, ell, depth in ((2, 3, 1), (2, 5, 1), (3, 2, 2), (5, 3, 1)):
        f = phi(ell, depth)
        for j in (1, 2, 3):
            for n, r in ((2, 1), (3, 1), (3, 2), (4, 2)):
                if f*(n-r)*p**(2*j) > 150:
                    continue
                for _ in range(3):
                    c = [[tuple(rng.randrange(-4, 5) for _ in range(f))
                          for _ in range(r)] for _ in range(n-r)]
                    ds, old = cost(p, ell, depth, 1, 0, c, j)
                    pred = sum(Fraction(y-x, f*p**(2*a))
                               for a, (x, y) in enumerate(zip(ds, ds[1:]), 1))
                    new = cost(p, ell, depth, p**j, 0, extend(c, p**j, f), j,
                               f*(n-r)*p**(2*j) <= 72)[1]
                    assert pred == new <= old
                    b = 3 if p == 2 else 2
                    mid = cost(p, ell, depth, b, 0, extend(c, b, f), j, False)[1]
                    assert new <= mid <= old
                    assert old-mid <= r*Fraction((p**j-1)*(b-1), p**j*(p-1)*b)
                    if j == 1:
                        assert mid == old*Fraction((b+p-1)//p, b)
                    unram += 1
                    tame += 1
    print(unram, "unramified digit tests,", tame, "tame trace bounds")
    c = [[(0, 1)]]
    vals = [cost(2, 3, 1, 8, u, extend(c, 8, 2), 3)[1] for u in (0, 1)]
    assert vals == [Fraction(17, 64), Fraction(5, 16)]
    print("absolute and nonoptimal at e=8:", *vals)


if __name__ == "__main__":
    main()
