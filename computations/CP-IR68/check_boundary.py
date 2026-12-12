"""Sharp primitive incidence, high graph products, and tensor charges. Python 3.12."""
from itertools import product, permutations, combinations
from functools import reduce
from math import gcd, prod
from random import Random
from pathlib import Path
import sys

for num in (55, 62, 65,):
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / f"CP-IR{num}"))
from check_planes import val
from check_slopes import image_length


def boundary_tests():
    cases = 0
    for p in (2, 3, 5, 7):
        for e in range(1, 13):
            for ns in product(range(1, 11), repeat=3):
                h = gcd(*ns)
                k = min(h, e)
                ls = tuple(x//h for x in ns)
                assert any(x % p for x in ls)
                assert k <= min(e, *(x+e*val(p, y) for x, y in zip(ns, ls)))
                ys = list(ns)
                while len(ys) > 1:
                    n = min(ys)
                    ys.remove(n)
                    ys = [n]+[z-n for z in ys if z > n]
                    assert gcd(*ys) == h
                assert ys == [h]
                for a in (2, 3, p*p):
                    up = [a*x for x in ns]
                    h2 = gcd(*up)
                    assert min(a*e, h2) == a*k
                    assert tuple(y//h2 for y in up) == ls
                cases += 1
    return cases


def graph_grade(N, values):
    # Work in the T-basis, T^N=1, multiplying all the graph differences.
    a = [1]+[0]*(N-1)
    for x in values:
        a = [a[(i-x) % N]-a[i] for i in range(N)]
    # For all but the last factor divide by T-1 with augmentation zero.
    for _ in range(len(values)-1):
        assert sum(a) == 0
        b = [0]
        for x in a[1:]:
            b.append(b[-1]-x)
        assert sum(b) % N == 0
        z = sum(b)//N
        a = [x-z for x in b]
    assert sum(a) == 0
    return sum(i*x for i, x in enumerate(a)) % N


def graph_tests(rng):
    count = high = 0
    for p in (2, 3, 5, 7):
        for H in range(1, 5):
            n = p**H
            if n > 200:
                continue
            for m in range(1, 19):
                for _ in range(18):
                    powers = [rng.randrange(1, 5*n+1) for i in range(m)]
                    assert graph_grade(n, powers) == prod(powers) % n
                    count += 1
                    high += int(m >= n)
    return count, high


def tensor(p, e, r, m, t, rng):
    k = rng.randint(1, e)
    H = (m*k+e-1)//e
    mod = p**(H*t+1)
    # lambda primitive, with first component a unit.
    ls = [1]+[rng.randint(1, 8) for _ in range(1, r)]
    words = list(product(range(r), repeat=m))
    zero = (0,)*e
    one = (1,)+(0,)*(e-1)

    def element():
        return tuple(rng.randint(-3, 3)*p**rng.randrange(3) for _ in range(e))

    def times(a, b):
        c = [0]*e
        for i, x in enumerate(a):
            for j, y in enumerate(b):
                u, v = divmod(i+j, e)
                c[v] += x*y*p**u
        return tuple(x % mod for x in c)

    def shift(a, s):
        c = [0]*e
        for i, x in enumerate(a):
            u, v = divmod(i+s, e)
            c[v] = x*p**u % mod
        return tuple(c)

    def valuation(a):
        return min([i+e*val(p, x) for i, x in enumerate(a) if x]+[e*(H*t+1)])

    def add(a, b, mul=1):
        return tuple((x+mul*y) % mod for x, y in zip(a, b))

    # W has a unit minor in the original coordinates.
    first = rng.sample(words, t)
    plane = []
    for i in range(t):
        col = {word: element() for word in words}
        for z, word in enumerate(first):
            col[word] = one if i == z else zero
        plane.append(col)

    def contract(col, mask):
        out = {}
        for word, c in col.items():
            w = tuple(x for j, x in enumerate(word) if j not in mask)
            out[w] = add(out.get(w, zero), c, prod(ls[word[j]] for j in mask))
        return out

    # Embed each quotient C/(pi^a) in C/p^H by pi^(eH-a).
    # All subset outputs of each input are concatenated before elimination.
    rows = []
    for col in plane:
        values = []
        for n in range(1, m+1):
            for mask in combinations(range(m), n):
                values += [shift(x, e*H-n*k) for x in contract(col, mask).values()]
        for i in range(e):
            rows.append([z for x in values for z in shift(x, i)])
    a = image_length(rows, p, H)

    # Independent adapted basis and all minors in its tensor product.
    transform = [ls]+[[int(i == j) for j in range(r)] for i in range(1, r)]
    new = []
    for col in plane:
        out = []
        for v in words:
            z = zero
            for w, c in col.items():
                mul = prod(transform[i][j] for i, j in zip(v, w))
                if mul:
                    z = add(z, c, mul)
            out.append(z)
        new.append(out)
    b = 0
    for indices in combinations(range(len(words)), t):
        det = zero
        for perm in permutations(range(t)):
            sign = (-1)**sum(x > y for j, x in enumerate(perm) for y in perm[j+1:])
            term = reduce(times, (new[j][indices[i]] for i, j in enumerate(perm)), one)
            det = add(det, term, sign)
        b = max(b, k*sum(words[i].count(0) for i in indices)-valuation(det))
    assert a == b, (p, e, r, m, t, a, b)
    return k, a


def main():
    rng = Random(20261212)
    print(boundary_tests(), 'contact, subdivision, and ramified extension cases')
    n, high = graph_tests(rng)
    print(n, 'exact augmentation product checks,', high, 'at degree >= group order')
    count = nontrivial = 0
    for p in (2, 3, 5):
        for e in range(1, 6):
            for r, m in ((2, 1), (2, 2), (2, 3), (2, 4), (3, 2)):
                for t in range(1, min(3, r**m)+1):
                    for _ in range(4):
                        k, a = tensor(p, e, r, m, t, rng)
                        count += 1
                        nontrivial += int(0 < a < k*m*t)
    print(count, 'joint tensor image vs Plucker charge tests,', nontrivial,
          'strictly between 0 and k*m*t')


if __name__ == '__main__':
    main()
