"""Frobenius cofiber Smith exponents from exact ghost matrices, Python 3.12.

Each direct matrix uses the tower basis V^{j-r} q^a tau_r(pi^b) and
an Eisenstein equation pi^e=p*sum_i c_i*pi^i. For u=0 or 1 these
coefficients are supplied by 1+u*pi, with u=0 in degree one.
The competing fast algorithm uses only tame inertia exponents.
"""
from functools import lru_cache
from collections import Counter


def phi(p, j):
    return p**j - (p**(j-1) if j else 0)


@lru_cache(maxsize=None)
def q_power(p, i, a):
    """Sparse integral coordinates of q^a modulo Phi_(p^i)."""
    a %= p**i
    if a < phi(p, i):
        return [(a, 1)]
    return [(a - k * p**(i-1), -1) for k in range(1, p)]


def direct_matrix(p, e, u, j, h):
    """Columns of F^h on q-Witt bases modulo p^h."""
    if isinstance(u, int):
        coeffs = [1] if u == 0 else [1, u]
    else:
        coeffs = u
    assert 1 <= len(coeffs) <= e and coeffs[0] % p
    modulus = p**(j+h)
    small_mod = p**h

    def times_pi(poly):
        a = [0] + poly[:-1]
        for i, c in enumerate(coeffs):
            a[i] = (a[i] + p*c*poly[-1]) % modulus
        return a

    # Powers of order at least e*(j+h) vanish in C modulo p^(j+h).
    powers = [[1] + [0]*(e-1)]
    for _ in range(1, e*(j+h)):
        powers.append(times_pi(powers[-1]))

    def layer_ghost(i, r, a, b):
        exponent = b*p**(r-i)
        if exponent < len(powers):
            for l, v in q_power(p, i, a):
                for k, w in enumerate(powers[exponent]):
                    if w:
                        yield e*l+k, v*w

    def coords(r, a, b):
        # Forget ghosts above j of a basis vector at level j+h.
        layers = [Counter() for _ in range(j+1)]
        for i in range(j+1):
            for index, value in layer_ghost(i, r, a, b):
                layers[i][index] += p**(j+h-r)*value
        answer = {}
        # Descending triangular solution in W_j(C).
        for i in range(j, -1, -1):
            shift = e*(p**(i-1) if i else 0)
            for index, value in layers[i].items():
                assert value % p**(j-i) == 0
                x = value // p**(j-i) % (p**(h+i))
                if not x:
                    continue
                if x % small_mod:
                    answer[shift+index] = x % small_mod
                m, n = divmod(index, e)
                for low in range(i):
                    for z, w in layer_ghost(low, i, m, n):
                        layers[low][z] -= x*p**(j-i)*w
        return answer

    # V^h of the full lower basis gives p^h W_j(C), zero in this matrix.
    # At larger source levels q exponents repeat upon projection to q^(p^j)=1.
    for r in range(j+1, j+h+1):
        for a in range(min(phi(p, r), p**j)):
            for b in range(e):
                yield coords(r, a, b)


def direct_smith(p, e, u, j, h):
    """Positive p-exponents of W_j/im F^h. Eliminate over Z/p^h Z."""
    cols = list(direct_matrix(p, e, u, j, h))
    mod = p**h
    counts = Counter()
    for a in range(h):
        m = p**a
        pivots = {}
        others = []
        for v in cols:
            for row, w in pivots.items():
                if row in v:
                    x = v[row] // m
                    for r, y in w.items():
                        t = (v.get(r, 0) - x*y) % mod
                        if t:
                            v[r] = t
                        else:
                            v.pop(r, None)
            if v:
                row = next((r for r, x in v.items() if x % (m*p)), None)
                if row is None:
                    others.append(v)
                else:
                    inv = pow(v[row] // m, -1, mod)
                    pivots[row] = {r: inv*y % mod for r, y in v.items()}
        # Clear pivot rows also for the columns divisible by p^(a+1).
        for v in others:
            for row, w in pivots.items():
                if row in v:
                    x = v[row] // m
                    for r, y in w.items():
                        t = (v.get(r, 0) - x*y) % mod
                        if t:
                            v[r] = t
                        else:
                            v.pop(r, None)
        counts[a] = len(pivots)
        cols = others
    counts[h] = e*p**j - sum(counts.values())
    counts.pop(0)
    return +counts


def tame_length(p, e, j, h, s):
    """Length of p^s(N_{j,h}/B_j), for pi^e=p with p not dividing e."""
    assert e % p and 0 <= s <= h
    total = 0
    for lam in range(1, e):
        b = [lam * pow(p, -i, e) % e for i in range(j+h+1)]
        pairs = [(0, 0)]
        for t in range(s+1, h+1):
            pairs.append((t-s, p**t * b[j+t] // e))
        for r in range(j, -1, -1):
            maxima = {}
            for a, d in pairs:
                maxima[d] = max(maxima.get(d, 0), a)
            _, pivot = max((a-d, d) for d, a in maxima.items())
            total += phi(p, r) * (maxima[pivot] - pivot)
            if r:
                c = p*b[r] // e
                pairs = [(0, 0)] + [(a + int(d < pivot), p*d+c)
                                      for d, a in maxima.items() if d <= pivot]
    return total


def tame_smith(p, e, j, h):
    lengths = [tame_length(p, e, j, h, s) for s in range(h+1)]
    ge = [(e-1)*p**j] + [a-b for a, b in zip(lengths, lengths[1:])]
    return +Counter({h-k: ge[k]-ge[k+1] for k in range(h)})


def residue_maps(p, e, u):
    """S=F_p[t]/t^e.  phi on S and rho on its kernel."""
    if isinstance(u, int):
        coeffs = [1] if u == 0 else [1, u]
    else:
        coeffs = u

    def phi_map(y):
        return [(y[i//p] % p if i % p == 0 else 0) for i in range(e)]

    def rho_map(y):
        assert not any(phi_map(y))
        z = [0]*e
        for i, b in enumerate(y):
            if b % p:
                for k, c in enumerate(coeffs):
                    power = i*p-e+k
                    if power < e:
                        z[power] = (z[power] + b*c) % p
        return z

    return phi_map, rho_map


def echelon(p, vectors):
    """Leftmost pivots in valuation order, so high rows span each tail."""
    pivots = {}
    for y in vectors:
        z = y.copy()
        for i, w in enumerate(z):
            if w % p:
                if i in pivots:
                    for k in range(i, len(z)):
                        z[k] = (z[k]-w*pivots[i][k]) % p
                else:
                    inv = pow(w, -1, p)
                    pivots[i] = [(v*inv) % p for v in z]
                    break
    return list(pivots.values())


def adjacent_rank(p, e, u, j):
    phi_map, rho_map = residue_maps(p, e, u)
    rows = [[int(i == k) for k in range(e)] for i in range(e)]
    ans = 0
    for i in range(j+1):
        active = [phi_map(y) for y in rows if any(phi_map(y))]
        ans += phi(p, j-i) * len(active)
        inactive = [rho_map(y) for y in rows if not any(phi_map(y))]
        rows = echelon(p, active+inactive)
    return ans


def denominator(p, e, u, j, h):
    if e == 1:
        return 0
    a = 0
    while p**(a+1) < e:
        a += 1
    phi_map, rho_map = residue_maps(p, e, u)
    y = [int(i == p**a) for i in range(e)]
    eta = 0
    for _ in range(j+1):
        y[0] = 0
        if any(phi_map(y)):
            eta = 1
            break
        y = rho_map(y)
    if e != p**(a+1):
        assert eta == int(p**(a+1+j) < e * sum(p**i for i in range(j+1)))
    return min(h, a+eta)


def check(p, e, u, j, h):
    items = direct_smith(p, e, u, j, h)
    if e % p:
        predicted = tame_smith(p, e, j, h)
        assert predicted == items, (p, e, u, j, h, predicted, items)
    rank = (e-1)*p**j
    length = sum(val*n for val, n in items.items())
    loss = h*rank-length
    if h == 1:
        assert e*p**j - sum(items.values()) == adjacent_rank(p, e, u, j)
    observed = h if sum(items.values()) < rank else h-min(items, default=h)
    assert observed == denominator(p, e, u, j, h), (p, e, u, j, h, observed)
    assert (loss == 0) == (e <= p)
    assert (abs(loss - p**j*((e-1)//p))*p*p <= 32*e*p**j)
    c = 0
    while p**c*(p-1) < e:
        c += 1
    assert length >= max(0, h-c)*rank
    if h > c:
        assert sum(items.values()) == rank
        assert min(items, default=h) >= h-c
    return loss, items


def main():
    tame = wild = 0
    for p, jmax, emax in [(2, 4, 17), (3, 3, 15), (5, 2, 13), (7, 2, 10)]:
        for j in range(jmax+1):
            for e in range(1, min(emax, 190 // p**j)+1):
                for u in ([0] if e == 1 else [0, 1]):
                    old = -1
                    for h in range(1, 5):
                        loss, items = check(p, e, u, j, h)
                        if e % p:
                            tame += 1
                        else:
                            wild += 1
                        assert loss >= old
                        c = 0
                        while p**c*(p-1) < e:
                            c += 1
                        if h > max(1, 2*c):
                            assert loss == old
                        old = loss
    print(f'{tame} tame direct matrix and recurrence comparisons')
    print(f'{wild} wild direct matrix checks of bounds and threshold')
    for args in [(2, 7, 0, 3, 4), (3, 8, 1, 2, 4), (5, 5, 1, 2, 3),
                 (3, 9, 0, 2, 3), (3, 9, 1, 2, 3)]:
        loss, items = check(*args)
        print(f'{args}: loss {loss}, positive exponents {dict(sorted(items.items()))}')
    for alpha in (0, 1):
        cs = (1, 0, alpha, 0, 0, 0, 0, 1)
        loss, items = check(2, 8, cs, 2, 1)
        assert items == {1: 21-alpha}
        print(f'equal different, alpha {alpha}: graph rank {32 - items[1]}')
    # Large cyclotomic levels without any matrices.
    for p, e, j, h in [(2, 7, 60, 4), (3, 19, 40, 4)]:
        print((p, e, j, h), dict(sorted(tame_smith(p, e, j, h).items())))


if __name__ == '__main__':
    main()
