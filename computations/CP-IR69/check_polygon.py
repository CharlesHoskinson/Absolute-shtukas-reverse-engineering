"""Tensor polygon checks with exact integers, standard library."""
from collections import Counter
from itertools import combinations, product, combinations_with_replacement
from math import factorial, prod, comb
from random import Random


def polygon_intervals():
    # The segment lengths of the base polygon are multiplicities of slopes.
    count = weights = complements = 0
    rng = Random(6901)
    for a in range(1, 7):
        for m in range(1, 6):
            for _ in range(8):
                slopes = sorted((rng.randrange(-3, 5) for i in range(a)), reverse=True)
                b = sum(max(0, s) for s in slopes)
                pieces = Counter(slopes)
                # Full words, symmetric and exterior powers.
                for which, wordset in enumerate((product(range(a), repeat=m),
                         combinations_with_replacement(range(a), m),
                         combinations(range(a), m))):
                    z = list(wordset)
                    if not z:
                        continue
                    w = sorted((sum(slopes[i] for i in x) for x in z), reverse=True)
                    c = sorted((x.count(0) for x in z), reverse=True)
                    err = sorted((prod(pieces[slopes[i]]**pieces[slopes[i]]
                                       *factorial(pieces[slopes[i]]) for i in x)
                                  for x in z), reverse=True)
                    assert max(err) <= (a**a*factorial(a))**m
                    if which == 0:
                        # Independent computation by contents of HN blocks.
                        by_content = Counter()
                        d = list(pieces)
                        for ids in combinations_with_replacement(range(len(d)), m):
                            mult = Counter(ids)
                            n = factorial(m) // prod(factorial(b) for b in mult.values())
                            for i in ids:
                                n *= pieces[d[i]]
                            by_content[sum(d[i] for i in ids)] += n
                        assert Counter(w) == by_content
                        assert sum(w) == m*a**(m-1)*sum(slopes)
                        if a == 2:
                            assert c == [j for j in range(m, -1, -1)
                                         for _ in range(comb(m, j))]
                    dual = sorted((-u for u in w), reverse=True)
                    right = sum(dual)
                    top = coeff = 0
                    for t, (u, v) in enumerate(zip(w, c), 1):
                        top += u
                        coeff += v
                        right -= dual[-t]
                        assert top == sum(slopes)*m*len(z)//a + right
                        assert top <= coeff*b
                        assert m*t <= a*coeff
                        weights += 1
                        if which == 2:
                            assert coeff == min(t, comb(a-1, m-1))
                        complements += int(t*2 > len(z))
                    count += 1
    print(count, "lists,", weights, "partial sums,", complements, "long sides")


def rank_two_intersections():
    # Graph lattices in E^{tensor m} with diagonal metric powers of p.
    # Work in log p units for the weights. Integer Plucker minors also give
    # a direct upper bound for the actual induced determinant degree.
    rng = Random(6902)
    checks = strict = 0
    for m in range(1, 8):
        d = 2**m
        for p in (2, 3, 5):
            for t in (1, 2):
                slopes = [2*i-(m-i) for i in range(m, -1, -1)
                          for _ in range(comb(m, i))]
                for _ in range(5):
                    rows = [[int(i == j) if i < t else rng.randrange(-2, 3)
                             for j in range(t)] for i in range(d)]
                    if t == 1:
                        minors = ((r[0], s) for r, s in zip(rows, slopes))
                    else:
                        minors = ((rows[i][0]*rows[j][1]-rows[i][1]*rows[j][0],
                                   slopes[i]+slopes[j])
                                  for i, j in combinations(range(d), 2))
                    # Primitive since the leading minor is 1. Norm squared
                    # after division by the minimal allowed squared norm.
                    ratio = sum(a*a*p**(2*(sum(slopes[:t])-s)) for a, s in minors)
                    assert ratio >= 1
                    strict += int(ratio > 1)
                    checks += 1
    print(checks, "rank-two ambient checks,", strict, "strict")


if __name__ == "__main__":
    polygon_intervals()
    rank_two_intersections()
