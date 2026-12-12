"""Finite truncated-ring checks by modular polynomial arithmetic."""


def order(n, p):
    assert n
    d = 0
    while n % p == 0:
        d += 1
        n //= p
    return d


def check(num, den, p, m):
    d = order(num, p)
    assert d >= 1 and den % p and m >= 2
    h = d+1
    mod = p**(2*p*d+2)
    x = num * pow(den, -1, mod) % mod
    idx = range(m+1)

    def add(*terms):
        return [sum(t) % mod for t in zip(*terms)]

    def scale(c, u):
        return [c*a % mod for a in u]

    def mul(u, v):
        return [sum(u[i]*v[j-i] for i in range(j+1)) % mod for j in idx]

    one = [1] + [0]*m
    s = [0, 1] + [0]*(m-1)

    def power(u, n):
        t = one
        for _ in range(n):
            t = mul(t, u)
        return t

    def inverse(u):
        a = pow(u[0], -1, mod)
        v = [a]
        for j in range(1, m+1):
            v.append((-a*sum(u[i]*v[j-i] for i in range(1, j+1))) % mod)
        assert mul(u, v) == one
        return v

    def center(u):
        c = add(one, scale(-1, u), mul(u, u))
        t = mul(mul(add(one, u), add(scale(2, u), scale(-1, one))),
                add(u, scale(-2, one)))
        return scale(2, mul(t, inverse(c)))

    w = add(one, s)
    X = scale(x, w)
    y = power(X, p)
    z = add(one, scale(-1, power(add(one, scale(-1, X)), p)))
    for u, depth in [(y, p*d), (z, h)]:
        D = scale(27648, mul(power(u, 2), power(add(one, scale(-1, u)), 2)))
        assert order(D[0], p) == 2*depth
        assert all(t % p**(2*depth) == 0 for t in D)
    gap = add(center(z), scale(-1, center(y)))
    target = add(scale(-2*p, X), scale(p*(p-1), mul(X, X)))
    assert all((a-b) % p**(2*h) == 0 for a, b in zip(gap, target))
    assert [order(t, p) for t in gap[:3]] == [h, h, 2*h-1]
    unit = [t//p**h for t in gap]
    assert mul(unit, inverse(unit)) == one
    # Substitute s + (p-1)x s^2 / 2, the inverse linearizing change modulo p^h.
    t = add(s, scale((p-1)*x//2, mul(s, s)))
    r = [0]*(m+1)
    for a in reversed(gap):
        r = add(mul(t, r), scale(a, one))
    assert r[:2] == gap[:2] and all(a % p**(2*h) == 0 for a in r[2:])
    return [a % p**(2*h) for a in gap[:3]]


for p in (5, 7, 11, 13):
    for d in range(1, 7):
        for u in (1, 2, p-1):
            check(u*p**d, p+2, p, 2*p+1)
for num, den in [(215, 96), (80000, 533871)]:
    print(num, den, check(num, den, 5, 12))
