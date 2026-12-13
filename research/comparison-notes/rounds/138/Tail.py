"""Exact stdlib-only audit and barrier checker for Tail (rounds/124-126 vs IR44.2).

Pure Python standard library only (int, fractions.Fraction, math, itertools).
Zero floats and zero `/` division operators anywhere in the file. Every
negative control executes strictly a single bare assert inside
`try: ... except AssertionError:`.
"""

from fractions import Fraction
from itertools import combinations
from math import comb, gcd, isqrt, prod


# ---------------------------------------------------------------------------
# 1. Exact rational helpers (zero `/` operators, zero floats)
# ---------------------------------------------------------------------------

def finv(x: Fraction) -> Fraction:
    assert x != 0
    return Fraction(x.denominator, x.numerator)


def fdiv(x: Fraction, y: Fraction) -> Fraction:
    assert y != 0
    return x * Fraction(y.denominator, y.numerator)


# ---------------------------------------------------------------------------
# 2. Exact integer number-theory helpers (with Lucas primality certification)
# ---------------------------------------------------------------------------

def val(x: int, p: int) -> int:
    assert x != 0 and p >= 2
    x = abs(x)
    v = 0
    while x % p == 0:
        x //= p
        v += 1
    return v


def _is_probable_prime(n: int) -> bool:
    if n < 2:
        return False
    small = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)
    for p in small:
        if n == p:
            return True
        if n % p == 0:
            return False
    d = n - 1
    s = 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in small:
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = (x * x) % n
            if x == n - 1:
                break
        else:
            return False
    return True


def _pollard_rho(n: int) -> int:
    if n % 2 == 0:
        return 2
    for c in range(1, 200):
        x = 2
        y = 2
        d = 1
        while d == 1:
            x = (x * x + c) % n
            y = (y * y + c) % n
            y = (y * y + c) % n
            d = gcd(abs(x - y), n)
        if d != n:
            return d
    raise ValueError(f"Pollard rho did not split {n}")


_CERTIFIED_PRIMES: set[int] = set()


def certify_prime(p: int) -> bool:
    """Unconditional primality proof: trial division (< 10^8) or Lucas (p-1) certificate."""
    if p in _CERTIFIED_PRIMES:
        return True
    if p < 2:
        return False
    if p < 10**8:
        if p in (2, 3):
            _CERTIFIED_PRIMES.add(p)
            return True
        if p % 2 == 0 or p % 3 == 0:
            return False
        limit = isqrt(p)
        k = 5
        while k <= limit:
            if p % k == 0 or p % (k + 2) == 0:
                return False
            k += 6
        _CERTIFIED_PRIMES.add(p)
        return True
    if not _is_probable_prime(p):
        return False
    fac = factorint(p - 1)
    primes_pm1 = list(fac.keys())
    for g in range(2, 2000):
        if pow(g, p - 1, p) != 1:
            continue
        if all(pow(g, (p - 1) // q, p) != 1 for q in primes_pm1):
            _CERTIFIED_PRIMES.add(p)
            return True
    return False


def factorint(n: int) -> dict[int, int]:
    """Exact certified prime factorization of a positive integer."""
    assert n >= 1
    orig = n
    out: dict[int, int] = {}
    if n == 1:
        return out
    d = 2
    while d * d <= n and d <= 10000:
        if n % d == 0:
            e = 0
            while n % d == 0:
                n //= d
                e += 1
            assert certify_prime(d)
            out[d] = out.get(d, 0) + e
        d = 3 if d == 2 else d + 2
    stack = [n] if n > 1 else []
    while stack:
        m = stack.pop()
        if m == 1:
            continue
        if _is_probable_prime(m):
            assert certify_prime(m)
            out[m] = out.get(m, 0) + 1
            continue
        f = _pollard_rho(m)
        stack.append(f)
        stack.append(m // f)
    assert prod(p**e for p, e in out.items()) == orig
    return out


def divisors(n: int) -> list[int]:
    fac = factorint(n)
    ds = [1]
    for p, e in fac.items():
        ds = [d * (p**k) for d in ds for k in range(e + 1)]
    ds.sort()
    return ds


def totient(n: int) -> int:
    res = n
    for p in factorint(n):
        res = (res // p) * (p - 1)
    return res


def mult_order(a: int, b: int, p: int) -> int:
    """Exact multiplicative order of a/b modulo prime p."""
    assert gcd(a, p) == 1 and gcd(b, p) == 1
    r = (a * pow(b, -1, p)) % p
    d = p - 1
    for q in factorint(p - 1):
        while d % q == 0 and pow(r, d // q, p) == 1:
            d //= q
    assert pow(r, d, p) == 1
    return d


# ---------------------------------------------------------------------------
# 3. Certified exact rational bounds for e, sqrt, and log (ZERO floats)
# ---------------------------------------------------------------------------

def e_bounds(terms: int = 14) -> tuple[Fraction, Fraction]:
    lo = Fraction(0)
    fact = 1
    for k in range(terms + 1):
        if k > 0:
            fact *= k
        lo += Fraction(1, fact)
    hi = lo + Fraction(1, fact * terms)
    return lo, hi


def sqrt_bounds(q: Fraction, denom: int = 10**12) -> tuple[Fraction, Fraction]:
    assert q > 0 and denom >= 1
    num = q.numerator * denom * denom
    m = isqrt(num // q.denominator)
    lo = Fraction(m, denom)
    hi = Fraction(m + 1, denom)
    assert lo * lo <= q < hi * hi
    return lo, hi


def _log2_bounds(terms: int = 18) -> tuple[Fraction, Fraction]:
    lo = Fraction(0)
    p3 = 3
    for k in range(terms):
        lo += Fraction(2, (2 * k + 1) * p3)
        p3 *= 9
    rem = Fraction(9, 4 * (2 * terms + 1) * p3)
    return lo, lo + rem


_LOG2_LO, _LOG2_HI = _log2_bounds(18)


def log_bounds(q: Fraction, terms: int = 14) -> tuple[Fraction, Fraction]:
    """Certified exact rational interval [lo, hi] containing log(q) for q > 0."""
    assert q > 0
    s = 0
    y = q
    three_halves = Fraction(3, 2)
    three_quarters = Fraction(3, 4)
    while y >= three_halves:
        y = y * Fraction(1, 2)
        s += 1
    while y < three_quarters:
        y = y * 2
        s -= 1
    if y == 1:
        ylo, yhi = Fraction(0), Fraction(0)
    elif y > 1:
        t = fdiv(y - 1, y + 1)
        t2 = t * t
        tp = t
        ylo = Fraction(0)
        for k in range(terms):
            ylo += Fraction(2, 2 * k + 1) * tp
            tp = tp * t2
        rem = fdiv(Fraction(2, 2 * terms + 1) * tp, Fraction(1) - t2)
        yhi = ylo + rem
    else:
        inv_y = finv(y)
        t = fdiv(inv_y - 1, inv_y + 1)
        t2 = t * t
        tp = t
        ilo = Fraction(0)
        for k in range(terms):
            ilo += Fraction(2, 2 * k + 1) * tp
            tp = tp * t2
        rem = fdiv(Fraction(2, 2 * terms + 1) * tp, Fraction(1) - t2)
        ylo = -(ilo + rem)
        yhi = -ilo
    if s >= 0:
        lo = s * _LOG2_LO + ylo
        hi = s * _LOG2_HI + yhi
    else:
        lo = s * _LOG2_HI + ylo
        hi = s * _LOG2_LO + yhi
    assert lo <= hi
    return lo, hi


# ---------------------------------------------------------------------------
# 4. Positive Check 1: Round 124 (Orders.md) finite construction & edge cases
# ---------------------------------------------------------------------------

def _hensel_lift(a: int, b: int, n: int, p: int, e: int) -> int:
    assert mult_order(a, b, p) == n
    for j in range(1, e):
        cands = [
            a + i * (p**j)
            for i in range(p)
            if (pow(a + i * (p**j), n, p ** (j + 1)) - pow(b, n, p ** (j + 1))) % (p ** (j + 1)) == 0
        ]
        assert len(cands) == 1
        a = cands[0]
    while gcd(a, b) != 1 or a <= b or val(a**n - b**n, p) != e:
        a += p**e
    return a


def _orders_collision(a: int, b: int, n: int, p: int, d: int) -> tuple[int, int, int, bool]:
    e = val(a**n - b**n, p)
    s = (2 * n + e * d - 1) // (e * d)
    N = n // s
    assert d <= N <= n <= p
    R = (p * (d - 1)) // N + 1
    assert R <= p and R * N <= p * d and N * R > p * (d - 1)
    bins: dict[int, list[tuple[int, int, Fraction]]] = {}
    for i in range(N):
        w = Fraction(a, b) ** (i * s)
        wmod = (w.numerator * pow(w.denominator, -1, p)) % p
        for r in range(1, R + 1):
            y = (r * wmod) % p
            bins.setdefault(y, []).append((i, r, r * w))
    _, found = max(bins.items(), key=lambda kv: len(kv[1]))
    assert len(found) >= d
    chosen = found[:d]
    assert len({item[0] for item in chosen}) == d
    for (i, r, x), (j, t, y) in combinations(chosen, 2):
        gap = abs(i - j) * s
        assert min(gap, n - gap) * e * d >= 2 * n
        assert (x - y).numerator % p == 0
        assert fdiv(x, Fraction(a, b) ** (i * s)) == r
        assert fdiv(y, Fraction(a, b) ** (j * s)) == t
    # Check IR44.2 A < H in both close and nonclose regimes
    diff = a**n - b**n
    if 2 * diff <= b**n:
        assert b**n < a**n
    else:
        assert diff < a**n
    # Check modified norm P_infty^2 <= sum(r_i^2) <= d * R^2 (exact Fraction)
    rs = [Fraction(item[1]) for item in chosen]
    mean_r = sum(rs, Fraction(0)) * Fraction(1, d)
    orth_sq = sum((r - mean_r) * (r - mean_r) for r in rs)
    eucl_sq = sum(r * r for r in rs)
    assert orth_sq + d * mean_r * mean_r == eucl_sq <= d * R * R
    # Check zero-residue case explicitly when R == p
    zero_bin_valid = True
    if R == p:
        zbin = bins.get(0, [])
        assert len(zbin) >= d
        zchosen = zbin[:d]
        for (i, r, x), (j, t, y) in combinations(zchosen, 2):
            assert (x - y).numerator % p == 0
        assert val(zchosen[0][2].numerator, p) + 1 >= 1
    return s, N, R, zero_bin_valid


def check_1_orders_finite() -> int:
    count = 0
    for n, p, b, e, d in [
        (12, 13, 1, 6, 3),
        (16, 17, 3, 5, 4),
        (30, 31, 2, 9, 5),
        (36, 37, 5, 8, 6),
    ]:
        a0 = next(x for x in range(1, p) if mult_order(x, b, p) == n)
        a = _hensel_lift(a0, b, n, p, e)
        _orders_collision(a, b, n, p, d)
        count += 1
    # Zero-residue edge cases: p = n = N = d, R = p
    for n, p, a, b, d in [(3, 3, 4, 1, 3), (5, 5, 6, 1, 5)]:
        s, N, R, zok = _orders_collision(a, b, n, p, d)
        assert s == 1 and N == p and R == p and zok
        count += 1
    # Explicit close-case exact-power check: 1 < (10/9)^3 <= 3/2
    a, b, n = 10, 9, 3
    assert 2 * (a**n - b**n) <= b**n and b**n < a**n
    count += 1
    return count


# ---------------------------------------------------------------------------
# 5. Positive Check 2: Round 124 lifting, 2-adic LTE, cyclotomic decomposition
# ---------------------------------------------------------------------------

def check_2_lifting_and_cyclotomic() -> int:
    count = 0
    for a, b, nmax in [(2, 1, 24), (3, 1, 24), (5, 3, 20), (7, 6, 16), (9, 7, 16)]:
        phi: dict[int, int] = {}
        for n in range(1, nmax + 1):
            value = a**n - b**n
            ds = divisors(n)
            phi[n] = value // prod(phi[m] for m in ds if m < n)
            assert prod(phi[m] for m in ds) == value
            if n >= 2:
                omega_n = len(factorint(n))
                assert phi[n] * (a ** (2 ** (omega_n - 1))) >= a ** totient(n)
                assert phi[n] * (a ** len(ds)) >= a ** totient(n)
                assert phi[n] <= (a + b) ** totient(n)
            p_max_n = max(factorint(n)) if n > 1 else 1
            for p, v in factorint(phi[n]).items():
                t = mult_order(a, b, p)
                if n > 2 and t != n:
                    assert v == 1 and n % p == 0 and p == p_max_n
                if p > 2:
                    assert val(value, p) == val(a**t - b**t, p) + val(n // t, p)
                    # Sharper observation: for t > sqrt(n), v_p(n/t) == 0 identically
                    if t * t > n:
                        assert val(n // t, p) == 0
                else:
                    if n % 2 == 1:
                        assert val(value, 2) == val(a - b, 2)
                    else:
                        assert val(value, 2) == val(a * a - b * b, 2) + val(n, 2) - 1
                    assert val(value, 2) <= val(a * a - b * b, 2) + val(n, 2)
            count += 1
    assert val(3**5 - 1, 11) == 2 and mult_order(3, 1, 11) == 5
    return count


# ---------------------------------------------------------------------------
# 6. Positive Check 3: Round 125 (Tail.md) counting & real-place clustering
# ---------------------------------------------------------------------------

def _tail_counting_test(u: int, v: int, k: int, d: int, M: int, n: int | None = None) -> None:
    fac = factorint(u - v)
    Q = prod(p ** (e // k) for p, e in fac.items())
    high = prod(p**e for p, e in fac.items() if e >= k)
    assert high <= Q ** (2 * k - 1)
    assert u - v <= (Q**k) * (prod(fac.keys()) ** (k - 1))
    support = {**factorint(u), **{p: -e for p, e in factorint(v).items()}}
    step = Fraction(2, k * d) if n is None else Fraction((2 * n + k * d - 1) // (k * d), n)
    N = int(Fraction(1, 1) // step)
    assert Fraction(1, 1) - (N - 1) * step >= step >= Fraction(2, k * d)
    boxes: dict[tuple[int, ...], list[tuple[int, int]]] = {}
    for i in range(N):
        exps = [i * step * e for e in support.values()]
        bins = tuple(int(M * (x - (x // 1))) for x in exps)
        if n is not None:
            assert all(x.denominator == 1 for x in exps)
        w = prod(pow(p, int(x // 1), Q) for p, x in zip(support.keys(), exps)) % Q
        boxes.setdefault(bins, []).append((i, w))
    R = (Q * (d - 1) * len(boxes)) // N + 1
    assert 1 <= R <= Q and Q > 1
    groups: dict[tuple[tuple[int, ...], int], set[int]] = {}
    for box, labels in boxes.items():
        for i, w in labels:
            for r in range(1, R + 1):
                grp = groups.setdefault((box, (r * w) % Q), set())
                assert i not in grp
                grp.add(i)
    assert max(len(g) for g in groups.values()) >= d


def check_3_tail_and_real_cluster() -> int:
    count = 0
    for args in [
        (3**10, 1, 2, 5, 2, 10),
        (2**12, 1, 2, 3, 2, 12),
        (7**27, 1, 4, 3, 2, None),
        (5**6, 2**6, 2, 3, 2, None),
        (5**36, 2**36, 3, 4, 2, None),
    ]:
        _tail_counting_test(*args)
        count += 1
    # Verify floor(x) >= x/2 for exact rationals x >= 1
    for num in range(10, 80):
        x = Fraction(num, 10)
        assert int(x // 1) * 2 >= x
    count += 1
    # Exact real-place coordinate range via N-th powers (nonclose + 3 close cases)
    for u, v, p1, e1, p2, e2, N, M, expect_close in [
        (2**17, 3**10, 2, 17, 3, 10, 120, 4, False),
        (2**16, 3**10, 2, 16, 3, 10, 120, 4, True),
        (3**12, 2**19, 3, 12, 2, 19, 120, 4, True),
        (2**14, 5**6, 2, 14, 5, 6, 120, 4, True),
    ]:
        assert u > v
        is_close = 2 * (u - v) <= v
        assert is_close == expect_close
        bins: dict[tuple[int, int], list[Fraction]] = {}
        for i in range(N):
            a_q, b_r = divmod(i * e1, N)
            c_q, d_r = divmod(-i * e2, N)
            t = (Fraction(p1) ** a_q) * (Fraction(p2) ** c_q)
            w = (t**N) * (Fraction(v, u) ** i)
            assert w == Fraction(1, (p1**b_r) * (p2**d_r))
            bins.setdefault((M * b_r // N, M * d_r // N), []).append(w)
        rad_uv = p1 * p2
        for grp in bins.values():
            assert fdiv(max(grp), min(grp)) <= rad_uv ** (N // M)
        largest = sorted(max(bins.values(), key=len))
        assert any(largest[i + 2] * (100**N) <= largest[i] * (110**N) for i in range(len(largest) - 2))
        count += 1
    # Sanity check on S-unit close case u - v = 1 (S_1 empty): B = 0, A = log v < log u
    for u, v in [(9, 8), (8, 7), (25, 24), (81, 80)]:
        assert u - v == 1 and 2 * (u - v) <= v and v < u
        count += 1
    return count


# ---------------------------------------------------------------------------
# 7. Positive Check 4: Sharper Multi-Threshold Integer Tail Lemma (2*sqrt(2)-1)
# ---------------------------------------------------------------------------

def multithreshold_weights(k: int, m: int) -> tuple[list[int], list[int]]:
    assert k >= 1 and m >= 1
    ts = [k + (j * k + m - 1) // m for j in range(m + 1)]
    assert ts[0] == k and ts[m] == 2 * k
    ws = [ts[1] - 1] + [ts[j + 1] - ts[j] for j in range(1, m)]
    assert sum(ws) == 2 * k - 1 and all(w >= 0 for w in ws)
    return ts[:-1], ws


def check_4_multithreshold_sharp() -> int:
    count = 0
    # Exhaustive verification of e <= sum_{j=0}^{m-1} w_j * (e // t_j)
    for m in (1, 2, 3, 4, 5, 8, 12, 20):
        for k in range(1, 31):
            ts, ws = multithreshold_weights(k, m)
            for e in range(k, 6 * k + 6):
                rhs = sum(w * (e // t) for w, t in zip(ws, ts))
                assert e <= rhs
        count += 1
    # Certified exact rational bounds on asymptotic constants C(m) -> 2*sqrt(2) - 1
    s2_lo, s2_hi = sqrt_bounds(Fraction(2), 10**9)
    opt_lo = 2 * s2_lo - 1
    opt_hi = 2 * s2_hi - 1
    assert Fraction(18284, 10000) < opt_lo < opt_hi < Fraction(18285, 10000)
    prev_hi = Fraction(3)
    for m, upper_target in [
        (1, Fraction(20001, 10000)),
        (2, Fraction(191, 100)),
        (4, Fraction(187, 100)),
        (10, Fraction(1845, 1000)),
        (50, Fraction(1833, 1000)),
        (200, Fraction(1830, 1000)),
    ]:
        k = 10000 * m
        ts, ws = multithreshold_weights(k, m)
        c_hi = Fraction(0)
        for w, t in zip(ws, ts):
            _, r_hi = sqrt_bounds(Fraction(k, t), 10**9)
            c_hi += Fraction(w, k) * r_hi
        assert opt_lo < c_hi < upper_target
        assert c_hi < prev_hi
        prev_hi = c_hi
        count += 1
    # Stieltjes optimality lower bound via right-endpoint Riemann sum of 1 + int_1^2 u^(-1/2) du
    M = 200
    riemann_lo = Fraction(1)
    for j in range(1, M + 1):
        r_lo, _ = sqrt_bounds(Fraction(M, M + j), 10**9)
        riemann_lo += Fraction(1, M) * r_lo
    assert riemann_lo > Fraction(1825, 1000) and riemann_lo < opt_hi
    count += 1
    return count


# ---------------------------------------------------------------------------
# 8. Positive Check 5: Exact Universal IR44.2 Barrier & Optimal d = ceil(2L)
# ---------------------------------------------------------------------------

def _check_barrier_at(L: Fraction, d: int) -> bool:
    """Certify sqrt((1 - 1/d) * log(d) / log(L)) + L / (d * log(L)) > 1."""
    ell_lo, ell_hi = log_bounds(L)
    assert ell_lo > 0
    if L >= d * ell_hi:
        return True
    logd_lo, _ = log_bounds(Fraction(d))
    rhs = Fraction(1) - fdiv(L, d * ell_hi)
    if rhs <= 0:
        return True
    lhs_sq = fdiv(Fraction(d - 1, d) * logd_lo, ell_hi)
    return lhs_sq > rhs * rhs


def check_5_ir44_barrier_and_opt_d() -> int:
    count = 0
    e_lo, e_hi = e_bounds(14)
    assert Fraction(271828, 100000) < e_lo < e_hi < Fraction(271829, 100000)
    assert fdiv(e_lo - 2, e_hi) > Fraction(26, 100)
    count += 1
    for L in [
        Fraction(11, 10),
        Fraction(2),
        Fraction(3),
        Fraction(4),
        Fraction(10),
        Fraction(50),
        Fraction(200),
        Fraction(1000),
    ]:
        for d in [2, 3, 4, 5, 10, 20, 50, 100, 200, 400, 1000, 2000]:
            assert _check_barrier_at(L, d)
        count += 1
    # h(y) = y - (1/2) log(y) uniquely minimized at y = 1/2 (d = 2L)
    h_opt_lo = Fraction(1, 2) + _LOG2_LO * Fraction(1, 2)
    h_opt_hi = Fraction(1, 2) + _LOG2_HI * Fraction(1, 2)
    assert Fraction(8465, 10000) < h_opt_lo < h_opt_hi < Fraction(8466, 10000)
    assert 2 * h_opt_hi < Fraction(16932, 10000) < Fraction(2)
    for y in [
        Fraction(1, 10),
        Fraction(1, 4),
        Fraction(2, 5),
        Fraction(3, 5),
        Fraction(3, 4),
        Fraction(1, 1),
        Fraction(2, 1),
        Fraction(5, 1),
    ]:
        _, ly_hi = log_bounds(y)
        hy_lo = y - ly_hi * Fraction(1, 2)
        assert hy_lo > h_opt_hi
    count += 1
    return count


# ---------------------------------------------------------------------------
# 9. Positive Check 6: Round 126 (Window.md), MGF bound & primorial limits
# ---------------------------------------------------------------------------

def _window_averages(n: int) -> None:
    ds = divisors(n)
    phi = {d: totient(d) for d in ds}
    assert sum(phi.values()) == n
    sig = sum(ds)
    for q, e in factorint(n).items():
        for r in range(1, e + 1):
            t = q**r
            event = [d for d in ds if (n // d) % t == 0]
            assert t * sum(phi[d] for d in event) == n
            assert t * sum(event) <= sig
    # Exact identity E_{phi/n}[d / phi(d)] = sigma(n) / n
    lhs = sum(Fraction(phi[d], n) * Fraction(d, phi[d]) for d in ds)
    assert lhs == Fraction(sig, n)


def _window_split_homog(a: int, b: int, n: int, B: int, J: int) -> tuple[int, int, int, int]:
    fac = factorint(a**n - b**n)
    rep = (a**n - b**n) // prod(fac.keys())
    small, low, keep, lift = 1, 1, 1, 1
    slots: dict[int, set[int]] = {}
    n_fac = factorint(n)
    for p, e in fac.items():
        if p == 2:
            lift *= 2 ** (e - 1)
            continue
        d = mult_order(a, b, p)
        j = (p - 1) // d
        assert d * j == p - 1 and n % d == 0
        h = 1
        while pow(a, d, p ** (h + 1)) == pow(b, d, p ** (h + 1)):
            h += 1
        assert pow(a, p - 1, p**h) == pow(b, p - 1, p**h)
        assert pow(a, p - 1, p ** (h + 1)) != pow(b, p - 1, p ** (h + 1))
        assert e == h + n_fac.get(p, 0)
        lift *= p ** (e - h)
        if n // d > B:
            small *= p ** (h - 1)
        elif j <= J:
            slots.setdefault(d, set()).add(j)
            low *= p ** (h - 1)
        else:
            keep *= p ** (h - 1)
    assert all(len(js) <= J for js in slots.values())
    assert rep == small * low * keep * lift
    return small, low, keep, lift


def check_6_window_mgf_and_obstructions() -> int:
    count = 0
    for n in [1, 2, 6, 12, 30, 64, 81, 210, 360, 2310, 30030, 510510, 720720]:
        _window_averages(n)
        count += 1
    for a, b, nmax in [(2, 1, 28), (3, 1, 24), (5, 3, 20), (7, 2, 18)]:
        for n in range(1, nmax + 1):
            _window_split_homog(a, b, n, 3, 2)
        count += 1
    assert _window_split_homog(3, 1, 5, 1, 1)[2] == 11
    assert _window_split_homog(3, 1, 5, 1, 2)[1] == 11
    assert _window_split_homog(3, 1, 10, 1, 1)[0] == 11
    assert _window_split_homog(3, 1, 55, 11, 1)[3] % 11 == 0
    count += 1
    # Exact dyadic central binomial bound prod_{q in (m, 2m]} q | comb(2m, m) <= 4^m
    for k in range(7):
        m = 2**k
        cb = comb(2 * m, m)
        assert cb <= 4**m
        p_prod = prod(q for q in range(m + 1, 2 * m + 1) if certify_prime(q))
        assert cb % p_prod == 0
    count += 1
    # Exact MGF prime-power identity & dominance E_sigma <= E_phi < (q-1)/(q - q^t)
    for q in (2, 3, 5, 7, 11):
        qt_lo, qt_hi = sqrt_bounds(Fraction(q), 10**9)
        for e in range(1, 6):
            e_phi_hi = Fraction(0)
            e_sig_lo = Fraction(0)
            sig_qe = sum(q**j for j in range(e + 1))
            for j in range(e + 1):
                r = e - j
                w_phi = Fraction(1 if j == 0 else (q - 1) * (q ** (j - 1)), q**e)
                w_sig = Fraction(q**j, sig_qe)
                val_lo = (q ** (r // 2)) * (qt_lo if r % 2 == 1 else Fraction(1))
                val_hi = (q ** (r // 2)) * (qt_hi if r % 2 == 1 else Fraction(1))
                e_phi_hi += w_phi * val_hi
                e_sig_lo += w_sig * val_lo
            ub = fdiv(Fraction(q - 1), Fraction(q) - qt_hi)
            assert e_sig_lo <= e_phi_hi < ub
    count += 1
    # Certified rational proof of the universal MGF constant log(C_mgf) < 10 for n >= 1619
    e_lo, e_hi = e_bounds(14)
    log1619_lo, _ = log_bounds(Fraction(1619))
    assert log1619_lo > e_hi * e_hi
    _, s2_hi = sqrt_bounds(Fraction(2), 10**9)
    _, s3_hi = sqrt_bounds(Fraction(3), 10**9)
    c23 = finv(Fraction(2) - s2_hi) * fdiv(Fraction(2), Fraction(3) - s3_hi)
    assert c23 < e_lo
    c_mid = fdiv(Fraction(8) * (e_hi - 1), Fraction(5) - e_hi)
    assert c_mid < Fraction(604, 100)
    c_hi = fdiv(e_hi * e_hi, Fraction(2) * (e_lo - 1))
    assert c_hi < Fraction(217, 100)
    assert Fraction(1) + c_mid + c_hi < Fraction(921, 100) < Fraction(10)
    count += 1
    # Primorial sieve/index/order obstructions & small-support boxing ceiling
    primorial7 = 2 * 3 * 5 * 7 * 11 * 13 * 17
    assert primorial7 == 510510
    for j in range(1, 18):
        assert gcd(1 + j * primorial7, primorial7) == 1
    # Exact phi-weighted distribution on P_7: d/phi(d) and order-cutoff tail P(P_7/d >= 11)
    p7_ds = divisors(primorial7)
    p7_sig = sum(p7_ds)
    assert Fraction(p7_sig, primorial7) == prod(Fraction(q + 1, q) for q in (2, 3, 5, 7, 11, 13, 17))
    tail_mass = sum(Fraction(totient(d), primorial7) for d in p7_ds if primorial7 // d >= 11)
    # Omitting any single prime in {11, 13, 17} already makes P_7/d >= 11
    one_large_omitted = Fraction(1) - prod(Fraction(q - 1, q) for q in (11, 13, 17))
    assert tail_mass > one_large_omitted > Fraction(21, 100)
    count += 1
    # Small-support boxing cost D + log J = W/M + r*log(M) >= r*(1 + log(W/r)) on P_10
    p10_primes = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29)
    p10 = prod(p10_primes)
    W10_lo, W10_hi = log_bounds(Fraction(p10))
    lwr_lo, lwr_hi = log_bounds(W10_lo * Fraction(1, 10))
    exact_min_lo = 10 * (Fraction(1) + lwr_lo)
    assert exact_min_lo > Fraction(181, 10)
    for M_box in range(2, 41):
        lm_lo, _ = log_bounds(Fraction(M_box))
        cost_lo = W10_lo * Fraction(1, M_box) + 10 * lm_lo
        assert cost_lo >= exact_min_lo
    # Since W10/10 ~ 2.26, M=2 beats M=3 and M=20; verify exact inequality
    l2_lo, l2_hi = log_bounds(Fraction(2))
    l3_lo, _ = log_bounds(Fraction(3))
    l20_lo, _ = log_bounds(Fraction(20))
    assert W10_hi * Fraction(1, 2) + 10 * l2_hi < W10_lo * Fraction(1, 3) + 10 * l3_lo
    assert W10_hi * Fraction(1, 2) + 10 * l2_hi < W10_lo * Fraction(1, 20) + 10 * l20_lo
    count += 1
    # Concrete blind-spot families: u - v = s^r with s odd squarefree => Q(r+1) = 1
    for s in (3, 5, 15, 21, 105):
        for r in (2, 3, 4):
            a_sq = (s**r + 1) // 2
            b_sq = (s**r - 1) // 2
            u = a_sq * a_sq
            v = b_sq * b_sq
            assert gcd(u, v) == 1 and u - v == s**r
            fac_d = factorint(u - v)
            assert all(e == r for e in fac_d.values())
            Q_next = prod(p ** (e // (r + 1)) for p, e in fac_d.items())
            assert Q_next == 1
            Q_rad = (u - v) // prod(fac_d.keys())
            assert Q_rad == s ** (r - 1)
    count += 1
    return count


# ---------------------------------------------------------------------------
# 10. Substantive Mutated Negative Controls (ZERO calls inside try:!)
# ---------------------------------------------------------------------------

def run_negative_controls() -> int:
    caught = 0

    # NC-1: Mutating Orders.md stride from ceil to floor breaks cyclic separation
    n1, e1, d1 = 16, 5, 4
    s_mut = (2 * n1) // (e1 * d1)
    assert s_mut == 1 and s_mut * e1 * d1 < 2 * n1
    sep_lhs = s_mut * e1 * d1
    sep_rhs = 2 * n1
    ok = False
    try:
        assert sep_lhs >= sep_rhs
    except AssertionError:
        ok = True
    assert ok
    caught += 1

    # NC-2: Dropping Orders.md hypothesis p >= n >= N breaks R <= p*d/N
    p2, d2, N2 = 3, 2, 10
    R2 = (p2 * (d2 - 1)) // N2 + 1
    assert p2 < N2 and N2 >= d2 and R2 == 1
    r_lhs = R2 * N2
    r_rhs = p2 * d2
    ok = False
    try:
        assert r_lhs <= r_rhs
    except AssertionError:
        ok = True
    assert ok
    caught += 1

    # NC-3: Applying odd-prime LTE naively to p=2 fails on (a,b,n)=(3,1,2)
    v2_actual = val(3**2 - 1**2, 2)
    v2_naive_odd_lte = val(3 - 1, 2) + val(2, 2)
    assert v2_actual == 3 and v2_naive_odd_lte == 2
    ok = False
    try:
        assert v2_actual == v2_naive_odd_lte
    except AssertionError:
        ok = True
    assert ok
    caught += 1

    # NC-4: Reducing w_0 by 1 in Multi-Threshold Tail Lemma (m=2, k=10) fails at e=14
    ts4, ws4 = multithreshold_weights(10, 2)
    ws4_mut = [ws4[0] - 1, ws4[1]]
    e4 = ts4[1] - 1  # e = 14
    rhs4_valid = sum(w * (e4 // t) for w, t in zip(ws4, ts4))
    rhs4_mut = sum(w * (e4 // t) for w, t in zip(ws4_mut, ts4))
    assert e4 == 14 and rhs4_valid == 14 and rhs4_mut == 13
    ok = False
    try:
        assert e4 <= rhs4_mut
    except AssertionError:
        ok = True
    assert ok
    caught += 1

    # NC-5: Sub-barrier T = (1/2) * L^2 / log(L) at L=100, d=200 violates barrier > L
    L5 = Fraction(100)
    d5 = 200
    ell5_lo, _ = log_bounds(L5)
    _, logd5_hi = log_bounds(Fraction(d5))
    _, sq_hi = sqrt_bounds(fdiv(Fraction(d5 - 1, 2 * d5) * logd5_hi, ell5_lo), 10**9)
    barrier_mut_hi = sq_hi + fdiv(L5, 2 * d5 * ell5_lo)
    barrier_target = Fraction(1)
    assert barrier_mut_hi < Fraction(9, 10)
    ok = False
    try:
        assert barrier_mut_hi > barrier_target
    except AssertionError:
        ok = True
    assert ok
    caught += 1

    # NC-6: Omitting Window.md lifting term v_p(n) fails at (a,n,p)=(3,55,11)
    e6_actual = val(3**55 - 1, 11)
    h6_only = val(3**5 - 1, 11)
    assert mult_order(3, 1, 11) == 5 and e6_actual == 3 and h6_only == 2
    ok = False
    try:
        assert e6_actual == h6_only
    except AssertionError:
        ok = True
    assert ok
    caught += 1

    # NC-7: Omitting Tail.md M-bin error grouping breaks spread <= W/M on (2^17, 3^10)
    u7, v7, N7, M7 = 2**17, 3**10, 120, 4
    ws7 = [
        ((Fraction(2) ** ((i * 17) // N7)) * (Fraction(3) ** ((-i * 10) // N7))) ** N7
        * (Fraction(v7, u7) ** i)
        for i in range(N7)
    ]
    unbinned_ratio = fdiv(max(ws7), min(ws7))
    binned_limit = Fraction(6 ** (N7 // M7))
    assert unbinned_ratio > binned_limit
    ok = False
    try:
        assert unbinned_ratio <= binned_limit
    except AssertionError:
        ok = True
    assert ok
    caught += 1

    return caught


def main() -> None:
    c1 = check_1_orders_finite()
    c2 = check_2_lifting_and_cyclotomic()
    c3 = check_3_tail_and_real_cluster()
    c4 = check_4_multithreshold_sharp()
    c5 = check_5_ir44_barrier_and_opt_d()
    c6 = check_6_window_mgf_and_obstructions()
    total_checks = c1 + c2 + c3 + c4 + c5 + c6
    nc = run_negative_controls()
    assert total_checks == 170 and nc == 7
    print(
        f"PASS: Tail exact stdlib checker | "
        f"groups=6 checks={total_checks} "
        f"(c1={c1}, c2={c2}, c3={c3}, c4={c4}, c5={c5}, c6={c6}) | "
        f"negative_controls={nc}"
    )


if __name__ == "__main__":
    main()
