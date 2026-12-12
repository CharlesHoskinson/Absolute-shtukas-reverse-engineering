"""Exact checks for IR52, over Q[a] with a^4=2. Python standard library."""

from collections import defaultdict
from math import comb

# Sparse Z[X,Y,a]/(a^4-2).  The same variables serve for Taylor increments.
def add(*polys):
    out = defaultdict(int)
    for poly in polys:
        for index, value in poly.items():
            out[index] += value
    return {i: x for i, x in out.items() if x}


def scale(n, poly):
    return {i: n * x for i, x in poly.items() if n * x}


one = {(0, 0, 0): 1}
x = {(1, 0, 0): 1}
y = {(0, 1, 0): 1}
a = {(0, 0, 1): 1}


def mul(*polys):
    product = one
    for poly in polys:
        out = defaultdict(int)
        for (i, j, k), u in product.items():
            for (p, q, r), v in poly.items():
                m, b = divmod(k + r, 4)
                out[i + p, j + q, b] += u * v * 2**m
        product = {i: u for i, u in out.items() if u}
    return product


def power(f, n):
    return mul(*([f] * n))


def sub(f, g):
    return add(f, scale(-1, g))


def substitute(f, t, z):
    return add(*(scale(u, mul(power(t, i), power(z, j), power(a, k)))
                 for (i, j, k), u in f.items()))


def divided_difference(f, b, c):
    # f(X,Y)-f(b,c) = (X-b)D_1(X,b,c)+(Y-c)D_2(X,Y,c).
    first, second = {}, {}
    for (i, j, k), u in f.items():
        assert k == 0
        for v in range(i):
            first = add(first, scale(u, mul(power(x, v), power(b, i-1-v), power(c, j))))
        for v in range(j):
            second = add(second, scale(u, mul(power(x, i), power(y, v), power(c, j-1-v))))
    assert sub(f, substitute(f, b, c)) == add(mul(sub(x, b), first),
                                               mul(sub(y, c), second))
    return first, second


def trace_dual(poly, j):
    # Tr(z*a^j/(4*a^3)) = coefficient of a^(3-j) in z for 0<=j<4.
    return {(i, h, 0): u for (i, h, k), u in poly.items() if k == 3-j}


def check():
    b, c = add(a, power(a, 2)), add(scale(2, a), power(a, 2))
    t, z = sub(y, x), sub(scale(2, x), y)
    f, g = sub(power(t, 2), z), sub(power(z, 2), scale(2, one))
    assert not substitute(f, b, c) and not substitute(g, b, c)
    r, s = divided_difference(f, b, c)
    u, v = divided_difference(g, b, c)
    det = sub(mul(r, v), mul(s, u))
    tau = substitute(det, b, c)
    assert tau == scale(-4, power(a, 3))
    count = 0
    for order in range(1, 6):
        result = {}
        for j in range(order):
            coefficient = (-1)**j * comb(order + j - 1, j)
            result = add(result, scale(coefficient,
                mul(power(tau, order-1-j), power(sub(det, tau), j))))
        result = mul(power(det, order), result)
        for j in range(4):
            h = trace_dual(result, j)
            assert max(i + k for i, k, _ in h) <= 2 * (2*order-1)
            jet = substitute(h, add(x, b), add(y, c))
            jet = {key: u for key, u in jet.items() if key[0]+key[1] < order}
            # tau = -4*a^3 so the expected value is -tau^(2s-2)*a^j.
            assert jet == scale(-1, mul(power(tau, 2*order-2), power(a, j)))
            count += 1
        # Coefficient congruence for two shifts differing by 7^s in the dual.
        new = trace_dual(mul(result, add(one, scale(7**order, a))), 0)
        diff = sub(new, trace_dual(result, 0))
        assert diff and all(u % 7**order == 0 for u in diff.values())
    print("divided differences 2, determinant -4*a^3")
    print("trace-dual jets", count, "orders 1 through 5, congruences 5")


if __name__ == "__main__":
    check()
