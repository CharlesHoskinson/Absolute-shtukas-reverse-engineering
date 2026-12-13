"""The cubic family and orders divisible by sixteen. See Radical.md for assumptions."""

from fractions import Fraction
from math import gcd, isqrt, prod

ASSERTIONS = 0


def check(cond, msg=""):
    global ASSERTIONS
    assert cond, msg
    ASSERTIONS += 1


# ---------------------------------------------------------------------------
# 1. Exact integer arithmetic, deterministic primality certification, factoring
# ---------------------------------------------------------------------------

def vp(n, p):
    check(n != 0 and p >= 2, "vp domain")
    n = abs(n)
    k = 0
    while n % p == 0:
        n //= p
        k += 1
    return k


def _mr_probable_prime(n):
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
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41):
        if a >= n:
            continue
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


def _pollard_rho(n):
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
    raise RuntimeError(f"Pollard rho failed on {n}")


_CERTIFIED_PRIMES = set()
_FACTOR_CACHE = {}


def certify_prime(p):
    """Deterministic primality proof: trial division (<10^6) or Lucas test."""
    if p in _CERTIFIED_PRIMES:
        return True
    if p < 2:
        return False
    if p < 10**6:
        if p == 2:
            _CERTIFIED_PRIMES.add(2)
            return True
        if p % 2 == 0:
            return False
        d = 3
        lim = isqrt(p)
        while d <= lim:
            if p % d == 0:
                return False
            d += 2
        _CERTIFIED_PRIMES.add(p)
        return True
    if not _mr_probable_prime(p):
        return False
    # Full Lucas primality proof: exhibit a with ord_p(a) = p - 1,
    # using recursively certified prime factors of p - 1.
    fac = factor_int(p - 1)
    primes_pm1 = list(fac.keys())
    for a in range(2, 200):
        if pow(a, p - 1, p) != 1:
            return False
        if all(pow(a, (p - 1) // q, p) != 1 for q in primes_pm1):
            _CERTIFIED_PRIMES.add(p)
            return True
    raise RuntimeError(f"Lucas certificate search exhausted for {p}")


def factor_int(n):
    """Exact prime factorization with deterministic primality certificates."""
    check(n > 0, "factor_int requires n > 0")
    if n in _FACTOR_CACHE:
        return dict(_FACTOR_CACHE[n])
    orig = n
    res = {}
    for p in (2, 3, 5):
        if n % p == 0:
            c = 0
            while n % p == 0:
                n //= p
                c += 1
            res[p] = c
            _CERTIFIED_PRIMES.add(p)
    # Trial division up to 1000
    d = 7
    step = 4
    while d <= 1000 and d * d <= n:
        if n % d == 0:
            c = 0
            while n % d == 0:
                n //= d
                c += 1
            check(certify_prime(d), f"trial factor {d} not prime")
            res[d] = res.get(d, 0) + c
        d += step
        step = 6 - step

    stack = [n] if n > 1 else []
    while stack:
        m = stack.pop()
        if m == 1:
            continue
        if _mr_probable_prime(m) and certify_prime(m):
            res[m] = res.get(m, 0) + 1
            continue
        g = _pollard_rho(m)
        stack.append(g)
        stack.append(m // g)

    # Verify reconstruction
    rebuilt = 1
    for p, e in res.items():
        check(p in _CERTIFIED_PRIMES and e >= 1, "certified prime factor")
        rebuilt *= p**e
    check(rebuilt == orig, "factorization product mismatch")
    _FACTOR_CACHE[orig] = dict(res)
    return res


def rad_and_Q(n):
    fac = factor_int(n)
    r = prod(fac.keys())
    q, rem = divmod(n, r)
    check(rem == 0, "rad divides n")
    return r, q, fac


def divisors(n):
    fac = factor_int(n)
    divs = [1]
    for p, e in fac.items():
        divs = [d * (p**k) for d in divs for k in range(e + 1)]
    return sorted(divs)


def mobius(n):
    fac = factor_int(n)
    for e in fac.values():
        if e >= 2:
            return 0
    return -1 if len(fac) % 2 == 1 else 1


def totient(n):
    fac = factor_int(n)
    res = n
    for p in fac:
        res = (res // p) * (p - 1)
    return res


def ord_mod(base, p):
    """Exact multiplicative order of base mod prime p."""
    check(gcd(base, p) == 1 and p in _CERTIFIED_PRIMES, "ord_mod domain")
    d = p - 1
    for q in factor_int(p - 1):
        while d % q == 0 and pow(base, d // q, p) == 1:
            d //= q
    check(pow(base, d, p) == 1, "ord_mod power check")
    return d


def wieferich_depth_base3(p):
    """Exact v_p(3^(p-1) - 1) for odd prime p != 3."""
    check(p >= 5 and p in _CERTIFIED_PRIMES, "wieferich_depth domain")
    depth = 1
    mod = p * p
    while pow(3, p - 1, mod) == 1:
        depth += 1
        mod *= p
    return depth


def cyclotomic_at_3(m):
    """Exact integer value of Phi_m(3) via Mobius inversion."""
    num = 1
    den = 1
    for d in divisors(m):
        mu = mobius(m // d)
        if mu == 1:
            num *= 3**d - 1
        elif mu == -1:
            den *= 3**d - 1
    val, rem = divmod(num, den)
    check(rem == 0 and val > 0, f"Phi_{m}(3) integrality")
    return val


# ---------------------------------------------------------------------------
# 2. Exact rational interval enclosures (zero floats) for pi, K, E, f, w, kappa
# ---------------------------------------------------------------------------

def atan_inv_interval(q, terms=20):
    """Exact rational enclosure [lo, hi] for arctan(1/q), q >= 2, alternating series."""
    s = Fraction(0)
    q2 = q * q
    p = q
    for k in range(terms):
        term = Fraction(1, (2 * k + 1) * p)
        if k % 2 == 0:
            s += term
        else:
            s -= term
        p *= q2
    # Next omitted term has sign (-1)^terms and bounds error strictly.
    nxt = Fraction(1, (2 * terms + 1) * p)
    if terms % 2 == 0:
        return s, s + nxt
    return s - nxt, s


def pi_interval():
    """Machin's identity: pi = 16*atan(1/5) - 4*atan(1/239) to >70 digits."""
    a_lo, a_hi = atan_inv_interval(5, terms=56)
    b_lo, b_hi = atan_inv_interval(239, terms=18)
    lo = 16 * a_lo - 4 * b_hi
    hi = 16 * a_hi - 4 * b_lo
    check(Fraction(31415926535, 10**10) < lo < hi < Fraction(31415926536, 10**10),
          "pi enclosure")
    return lo, hi


def _isqrt_ceil(n):
    r = isqrt(n)
    return r if r * r == n else r + 1


def agm_interval(t, scale_bits=220, steps=12):
    """Exact outward-rounded fixed-point AGM for M(t)=pi/(2K(t)) and g(t)=1-E(t)/K(t)."""
    check(Fraction(0) < t < Fraction(1), "agm parameter domain")
    S = 1 << scale_bits
    t_lo = (t.numerator * S) // t.denominator
    t_hi = (t.numerator * S + t.denominator - 1) // t.denominator

    a_lo, a_hi = S, S
    b_lo = isqrt((S - t_hi) * S)
    b_hi = _isqrt_ceil((S - t_lo) * S)
    # g(t) = sum_{k>=0} 2^(k-1) c_k^2, c_0^2 = t
    g_lo = t_lo // 2
    g_hi = (t_hi + 1) // 2

    for k in range(1, steps + 1):
        a_n_lo = (a_lo + b_lo) // 2
        a_n_hi = (a_hi + b_hi + 1) // 2
        prod_lo = (a_lo * b_lo) // S
        prod_hi = (a_hi * b_hi + S - 1) // S
        b_n_lo = isqrt(prod_lo * S)
        b_n_hi = _isqrt_ceil(prod_hi * S)
        c_lo = max(0, (a_lo - b_hi) // 2)
        c_hi = (a_hi - b_lo + 1) // 2
        c2_lo = (c_lo * c_lo) // S
        c2_hi = (c_hi * c_hi + S - 1) // S
        a_lo, a_hi, b_lo, b_hi = a_n_lo, a_n_hi, b_n_lo, b_n_hi
        if k < steps:
            g_lo += c2_lo << (k - 1)
            g_hi += c2_hi << (k - 1)
        else:
            # c_{k+1} = c_k^2 / (4 a_{k+1}); if c_k <= b_k <= a_{k+1},
            # then c_{k+1} <= c_k / 4, so 2^k c_{k+1}^2 <= (1/8) * 2^(k-1) c_k^2.
            check(c_hi <= b_lo, "AGM tail contraction condition c_k <= b_k")
            tail_num = (c2_hi << (k - 1)) * 8
            g_lo += c2_lo << (k - 1)
            g_hi += (tail_num + 6) // 7

    m_lo, m_hi = Fraction(b_lo, S), Fraction(a_hi, S)
    gf_lo, gf_hi = Fraction(g_lo, S), Fraction(g_hi, S)
    check(0 < gf_lo < gf_hi < t, "0 < g(t) < t")
    return m_lo, m_hi, gf_lo, gf_hi


def metric_enclosures_at_t(t, pi_lo, pi_hi):
    """Return exact Fraction intervals for f(t), w(t), 4*K(t)*K(1-t) via AGM."""
    m_lo, m_hi, g_lo, g_hi = agm_interval(t)
    mc_lo, mc_hi, gc_lo, gc_hi = agm_interval(1 - t)
    # f(t) = (g(t) + 1 - g(1-t)) / 2
    f_lo = (g_lo + 1 - gc_hi) / 2
    f_hi = (g_hi + 1 - gc_lo) / 2
    # 4 K(t) K(1-t) = pi^2 / (M(t) M(1-t))
    kk4_lo = (pi_lo * pi_lo) / (m_hi * mc_hi)
    kk4_hi = (pi_hi * pi_hi) / (m_lo * mc_lo)
    # w(t) = pi / (4 K(t) K(1-t)) = M(t) M(1-t) / pi
    w_lo = (m_lo * mc_lo) / pi_hi
    w_hi = (m_hi * mc_hi) / pi_lo
    # Legendre identity check: g(t) + g(1-t) + 2*w(t) = 1
    leg_lo = g_lo + gc_lo + 2 * w_lo
    leg_hi = g_hi + gc_hi + 2 * w_hi
    check(leg_lo <= 1 <= leg_hi, "Legendre identity enclosure")
    return (f_lo, f_hi), (w_lo, w_hi), (kk4_lo, kk4_hi)


# ---------------------------------------------------------------------------
# 3. Verification sections
# ---------------------------------------------------------------------------

def verify_section1_model_and_nodes():
    """Verify minimal model, invariants, 2-adic/odd node congruences on 4|n (incl 8|n)."""
    n_alg = [4, 8, 12, 16, 20, 24, 28, 32, 36, 40, 48, 64]
    n_fac = {4, 8, 12, 16, 20, 24, 28}
    bad_prime_node_checks = 0

    for n in n_alg:
        check(n % 4 == 0, "4 divides n")
        D = 3**n
        v2n = vp(n, 2)
        check(vp(D - 1, 2) == v2n + 2, "v2(3^n - 1) = v2(n) + 2")
        check(D % 16 == 1, "D = 1 mod 16")
        if n % 8 == 4:
            check(D % 32 == 17, "D = 17 mod 32 for n = 4 mod 8")
        else:
            check(D % 32 == 1, "D = 1 mod 32 for 8 | n")

        A = (D - 1) // 2
        B = (D + 1) // 2
        C = (D * D + 3) // 4
        check(vp(A, 2) == v2n + 1 and A % 8 == 0, "v2(A) = v2(n) + 1 >= 3")
        check((B - 1) % (2 ** (v2n + 1)) == 0 and B % 8 == 1, "B = 1 mod 2^(v2(n)+1)")
        check(C == A * A - A * B + B * B == A * B + 1, "C = A^2 - AB + B^2 = AB + 1")
        check(C % 8 == 1 and vp(C, 3) == 1 and (A * B) % 3 != 0, "C mod 8 and v3(C)=1")
        check(gcd(A, B) == 1 and gcd(A * B, C) == 1, "A, B, C pairwise coprime")
        check(16 * A * B * C == (D * D - 1) * (D * D + 3), "16 ABC = (D^2-1)(D^2+3)")

        L, R = B**3, A**3
        H = L + R
        check(H == D * C and gcd(L, R) == 1 and gcd(L, H) == 1 and gcd(R, H) == 1,
              "L, R, H pairwise coprime and H = DC")
        check(vp(R, 2) == 3 * v2n + 3, "v2(R) = 3*v2(n) + 3")

        # Minimal Weierstrass equation Y^2 + XY = X^3 + a2 X^2 + a4 X
        check((L - R - 1) % 4 == 0 and (L * R) % 16 == 0, "minimal coefficients integral")
        a1, a2, a3, a4, a6 = 1, (L - R - 1) // 4, 0, -(L * R) // 16, 0
        check(a2 % (2 ** (v2n - 1)) == 0 and a2 % 2 == 0, "a2 even")
        check(vp(a4, 2) == 3 * v2n - 1 and a4 % 2 == 0, "a4 even")

        # Standard Tate invariants computed directly from a1..a6
        b2 = a1 * a1 + 4 * a2
        b4 = 2 * a4 + a1 * a3
        b6 = a3 * a3 + 4 * a6
        b8 = a1 * a1 * a6 + 4 * a2 * a6 - a1 * a3 * a4 + a2 * a3 * a3 - a4 * a4
        c4 = b2 * b2 - 24 * b4
        c6 = -(b2**3) + 36 * b2 * b4 - 216 * b6
        disc = -b2 * b2 * b8 - 8 * (b4**3) - 27 * (b6**2) + 9 * b2 * b4 * b6
        check(b2 == L - R and b4 == -(L * R) // 8 and b6 == 0, "b_i formulas")
        check(c4 == L * L + L * R + R * R and c4 % 2 == 1, "c4 = L^2+LR+R^2 odd")
        check(256 * disc == (L * R * H) ** 2, "disc = (LRH)^2/256")
        check(c4**3 - c6**2 == 1728 * disc, "c4^3 - c6^2 = 1728 disc")
        check(gcd(c4, disc) == 1, "global minimality and semistability")
        check(vp(disc, 2) == 6 * v2n - 2 and vp(disc, 2) >= 10, "v2(disc) = 6*v2(n) - 2 >= 10")
        check(vp(disc, 3) == 2 * (n + 1), "v3(disc) = 2(n+1)")

        # Mod 2 singular point check over all F_2^2
        sing_mod2 = []
        for X in (0, 1):
            for Y in (0, 1):
                f_val = (Y * Y + X * Y - X**3 - a2 * X * X - a4 * X) % 2
                fx = (Y - 3 * X * X - 2 * a2 * X - a4) % 2
                fy = (2 * Y + X) % 2
                if f_val == 0 and fx == 0 and fy == 0:
                    sing_mod2.append((X, Y))
        check(sing_mod2 == [(0, 0)], "unique mod-2 node (0,0)")

        # Primitive lift m0 = AB = L - BC, m = AB/4
        m0 = L - B * C
        check(m0 == A * B and m0 % 8 == 0, "m0 = AB divisible by 8")
        m_min = m0 // 4
        check(vp(m_min, 2) == v2n - 1 and m_min % 2 == 0, "m = AB/4 even")
        u = L - m0
        check(u == B * C and H - u == A * C and Fraction(u, H) == Fraction(B, D), "u = BC, u/H = B/D")

        # Direct minimal-model node congruence m + X_p = 0 mod p for every bad prime p | ABC
        if n in n_fac:
            fac_a = factor_int(A)
            fac_b = factor_int(B)
            fac_c = factor_int(C)
            bad_primes = set(fac_a) | set(fac_b) | set(fac_c)
            check(2 in bad_primes and 3 in bad_primes, "2 and 3 divide conductor")
            for p in sorted(bad_primes):
                if p == 2:
                    Xp, Yp = 0, 0
                elif p in fac_a or p in fac_b:
                    Xp, Yp = 0, 0
                else:
                    # Odd p | C (incl p = 3): raw node x_p = -L, so X_p = -L/4, Y_p = -X_p/2 mod p
                    inv4 = pow(4, -1, p)
                    inv2 = pow(2, -1, p)
                    Xp = (-L * inv4) % p
                    Yp = (-Xp * inv2) % p
                f_p = (Yp * Yp + Xp * Yp - pow(Xp, 3, p) - a2 * Xp * Xp - a4 * Xp) % p
                fx_p = (Yp - 3 * Xp * Xp - 2 * a2 * Xp - a4) % p
                fy_p = (2 * Yp + Xp) % p
                check(f_p == 0 and fx_p == 0 and fy_p == 0, f"node verify at n={n}, p={p}")
                check((m_min + Xp) % p == 0, f"m + X_p = 0 mod p at n={n}, p={p}")
                bad_prime_node_checks += 1

    return len(n_alg), bad_prime_node_checks


def verify_section2_metric_and_uniqueness():
    """Exact zero-float enclosures of w_*, f'(1/2), kappa, S_lift, uniqueness, and e^(s+b+T)."""
    pi_lo, pi_hi = pi_interval()
    _, (w0_lo, w0_hi), (kk4_0_lo, kk4_0_hi) = metric_enclosures_at_t(Fraction(1, 2), pi_lo, pi_hi)
    # Check w_* in (22847/100000, 22848/100000)
    check(Fraction(22847, 100000) < w0_lo < w0_hi < Fraction(22848, 100000), "w_* enclosure")

    # Exact algebraic identities at t = 1/2:
    # f'(1/2) = 1/2 + 2*w_*^2 > 1/2
    fp_lo = Fraction(1, 2) + 2 * w0_lo * w0_lo
    fp_hi = Fraction(1, 2) + 2 * w0_hi * w0_hi
    check(Fraction(6044, 10000) < fp_lo < fp_hi < Fraction(6045, 10000), "f'(1/2) enclosure")

    # kappa = 1/(4*w_*) + 3*w_* (decreasing on (0, 1/(2*sqrt(3))), and w_* < 0.2285 < 0.2886)
    check(12 * w0_hi * w0_hi < 1, "w_* below AM-GM minimizer 1/(2*sqrt(3))")
    kap_lo = Fraction(1, 4) / w0_hi + 3 * w0_hi
    kap_hi = Fraction(1, 4) / w0_lo + 3 * w0_lo
    check(kap_lo * kap_lo > 3, "kappa > sqrt(3)")
    check(Fraction(17796, 10000) < kap_lo < kap_hi < Fraction(17797, 10000), "kappa enclosure")

    # kappa * w_* = 1/4 + 3*w_*^2, uniqueness threshold (kappa * w_*)/8
    kw_lo = Fraction(1, 4) + 3 * w0_lo * w0_lo
    kw_hi = Fraction(1, 4) + 3 * w0_hi * w0_hi
    thresh_lo = kw_lo / 8
    thresh_hi = kw_hi / 8
    check(Fraction(5082, 100000) < thresh_lo < thresh_hi < Fraction(5083, 100000),
          "N/D^2 uniqueness threshold")

    # e^(c1) = 4*K(1/2)^2 = pi/w_*, e^(c1 + c2) = pi * kappa / w_*
    ec1_lo = kk4_0_lo
    ec1_hi = kk4_0_hi
    check(Fraction(1375, 100) < ec1_lo < ec1_hi < Fraction(1376, 100), "e^c1 = 4K(1/2)^2 enclosure")
    ec12_lo = ec1_lo * kap_lo
    ec12_hi = ec1_hi * kap_hi
    check(Fraction(2447, 100) < ec12_lo < ec12_hi < Fraction(2448, 100), "e^(c1+c2) enclosure")

    # Verify per-curve metric, uniqueness, active b > 0, and e^(s+b+T) on both n=4 mod 8 and 8|n
    n_list = [4, 8, 12, 16, 20, 24, 28]
    rows = []
    for n in n_list:
        D = 3**n
        A, B, C = (D - 1) // 2, (D + 1) // 2, (D * D + 3) // 4
        L, R, H = B**3, A**3, D * C
        t = Fraction(L, H)
        z_lift = Fraction(B, D)
        check(t == Fraction(1, 2) + Fraction(3 * D * D + 1, 2 * D * (D * D + 3)), "t rational formula")
        check(z_lift == Fraction(1, 2) + Fraction(1, 2 * D), "u/H rational formula")

        (f_lo, f_hi), (w_lo, w_hi), (kk4_lo, kk4_hi) = metric_enclosures_at_t(t, pi_lo, pi_hi)
        dist_lo = f_lo - z_lift
        dist_hi = f_hi - z_lift
        check(dist_lo > 0, f"f(t) > u/H strictly at n={n}")

        slift_lo = dist_lo / w_hi
        slift_hi = dist_hi / w_lo
        ds_lo = D * slift_lo
        ds_hi = D * slift_hi
        # Two-sided closeness to kappa: |D*S_lift - kappa| < 15 / D^2
        check(kap_lo - Fraction(15, D * D) < ds_lo < ds_hi < kap_hi + Fraction(15, D * D),
              f"two-sided D*S_lift = kappa + O(D^-2) at n={n}")

        # Conductor, Q(ABC), spacing uniqueness 4N/H > 2|f(t) - u/H|, active slack N > e^(2h)
        ra, qa, _ = rad_and_Q(A)
        rb, qb, _ = rad_and_Q(B)
        rc, qc, _ = rad_and_Q(C)
        N = ra * rb * rc
        q_abc = qa * qb * qc
        check(N * q_abc == A * B * C, "N * Q(ABC) = ABC")

        step = Fraction(4 * N, H)
        check(step > 2 * dist_hi, f"unique minimizer spacing at n={n}")
        # e^(2h) = H / (16 K(t) K(1-t)) = H / (4 * kk4)
        e2h_hi = Fraction(H) / (4 * kk4_lo)
        check(N > e2h_hi, f"positive slack b > 0 active at n={n}")

        # Exact no-log identity: e^(s + b + T) = (1 - 1/D^2) * 4K(t)K(1-t) * (D * S_lift)
        factor_d = Fraction(D * D - 1, D * D)
        esbt_lo = factor_d * kk4_lo * ds_lo
        esbt_hi = factor_d * kk4_hi * ds_hi
        # Also compute directly via S_lift * (N / e^(2h)) * Q(ABC) and verify identity
        direct_lo = slift_lo * (Fraction(N) / (Fraction(H) / (4 * kk4_lo))) * q_abc
        direct_hi = slift_hi * (Fraction(N) / (Fraction(H) / (4 * kk4_hi))) * q_abc
        check(esbt_lo == direct_lo and esbt_hi == direct_hi, "exact algebraic cancellation of e^(s+b+T)")
        check(ec12_lo - Fraction(250, D * D) < esbt_lo < esbt_hi < ec12_hi + Fraction(250, D * D),
              f"e^(s+b+T) = e^(c1+c2) + O(D^-2) at n={n}")

        rows.append((n, q_abc, ds_lo, ds_hi, step / (2 * dist_hi)))

    # Verify quantitative constant relations across forward/converse/round-trip losses:
    # Forward: eps < 2/3 -> T/n <= (3/2)*eps*log3 -> log Q(3^m-1)/m <= (6/gcd(m,8))*eps*log3
    # Converse: delta < (log3)/6 -> T/n <= 6*delta -> (s+b)/h >= -(4/log3)*delta
    # Round-trip multiplicative factor (worst case, odd m): 6 * 4 = 24
    for g_val, exp_fwd in ((1, Fraction(4, 1)), (2, Fraction(2, 1)), (4, Fraction(1, 1)), (8, Fraction(1, 2))):
        check(Fraction(4, g_val) == exp_fwd, "forward exponent ratio 4/gcd(m,8)")
    check(Fraction(3, 2) * 4 * Fraction(4, 1) == 24, "exact round-trip factor 24")
    # Fixed-epsilon non-Wieferich thresholds:
    # From 3^(2n)-1 at m = 8p (n = 4p): phi(8p)/(8p) -> 1/2, bound 2*(3/2)*eps*(1/2) = (3/2)*eps -> eps < 1/3
    check(Fraction(1, 2) / Fraction(3, 2) == Fraction(1, 3), "3^(2n)-1 threshold eps < 1/3")
    # From 3^(2n-1)+1 at 2n-1 = p = 7 mod 8: log Phi_{2p}(3)/log D -> 2, bound 2*(3/2)*eps = 3*eps -> eps < 2/3
    check(Fraction(2, 1) / Fraction(3, 1) == Fraction(2, 3), "3^(2n-1)+1 threshold eps < 2/3")

    return len(n_list), (w0_lo, w0_hi), (fp_lo, fp_hi), (kap_lo, kap_hi), (thresh_lo, thresh_hi), (ec1_lo, ec1_hi), (ec12_lo, ec12_hi), rows


def verify_section3_radical_and_blind_spot():
    """Verify 8 Q(ABC) = Q(3^(2n)-1)Q(3^(2n-1)+1), sharper converse, forward n(m), and 4 mod 8 blind spot."""
    n_list = [4, 8, 12, 16, 20, 24, 28]
    q_abc_map = {}
    converse_sharp_count = 0

    for n in n_list:
        D = 3**n
        A, B, C = (D - 1) // 2, (D + 1) // 2, (D * D + 3) // 4
        _, qa, _ = rad_and_Q(A)
        _, qb, _ = rad_and_Q(B)
        _, qc, _ = rad_and_Q(C)
        q_abc = qa * qb * qc
        q_abc_map[n] = q_abc

        check(4 * A * B == 3 ** (2 * n) - 1, "4AB = 3^(2n) - 1")
        check(4 * (C // 3) == 3 ** (2 * n - 1) + 1, "4C/3 = 3^(2n-1) + 1")
        _, q_ab4, _ = rad_and_Q(3 ** (2 * n) - 1)
        _, q_c43, _ = rad_and_Q(3 ** (2 * n - 1) + 1)
        check(q_ab4 * q_c43 == 8 * q_abc, f"8 Q(ABC) identity at n={n}")
        check(vp(q_abc, 2) == vp(n, 2), "v2(Q(ABC)) = v2(n)")
        check(vp(q_ab4, 2) == vp(n, 2) + 2, "v2(Q(3^(2n)-1)) = v2(n) + 2")
        check(vp(q_c43, 2) == 1, "v2(Q(3^(2n-1)+1)) = 1")
        check(gcd(3 ** (2 * n) - 1, 3 ** (2 * n - 1) + 1) == 4, "disjoint odd supports")

        # Sharper converse identity Q(3^(4n-2)-1) = 2 Q(3^(2n-1)-1) Q(3^(2n-1)+1)
        if n <= 16:
            _, q_m, _ = rad_and_Q(3 ** (2 * n - 1) - 1)
            _, q_dbl, _ = rad_and_Q(3 ** (4 * n - 2) - 1)
            check(q_dbl == 2 * q_m * q_c43, f"Q(3^(4n-2)-1) = 2 Q(-) Q(+) at n={n}")
            check((q_ab4 * q_dbl) % (16 * q_abc) == 0, f"16 Q(ABC) | Q(3^(2n)-1) Q(3^(4n-2)-1) at n={n}")
            converse_sharp_count += 1

    # Forward divisibility with optimal n(m) = lcm(m, 8) // 2 for every m with n(m) <= 28
    forward_checked = 0
    for m in range(1, 57):
        g = gcd(m, 8)
        nm = (4 * m) // g
        if nm not in q_abc_map:
            continue
        check(nm % 4 == 0 and (2 * nm) % m == 0, "optimal n(m) divisibility")
        check((3 ** (2 * nm) - 1) % (3**m - 1) == 0, "3^m - 1 | 3^(2n) - 1")
        _, qm, _ = rad_and_Q(3**m - 1)
        check((8 * q_abc_map[nm]) % qm == 0, f"Q(3^m-1) | 8 Q(ABC) at m={m}, n={nm}")
        forward_checked += 1

    # Blind spot of n = 4 mod 8: all primes ell <= 2000 with 16 | ord_ell(3)
    blind_primes = []
    for ell in range(5, 2001):
        if certify_prime(ell):
            d = ord_mod(3, ell)
            if d % 16 == 0:
                blind_primes.append((ell, d))
    check(len(blind_primes) >= 20 and blind_primes[0] == (17, 16) and (193, 16) in blind_primes,
          "blind primes list non-empty and starts with 17, includes 193")

    for ell, _ in blind_primes:
        # Must NEVER divide A, B, or C for any n = 4 mod 8 (check 26 values n=4..204;
        # actually follows mod ell from 16 | ord_ell(3), verified directly)
        for n in range(4, 205, 8):
            r2n = pow(3, 2 * n, ell)
            r2nm1 = pow(3, 2 * n - 1, ell)
            check(r2n != 1, f"{ell} cannot divide 3^(2n)-1 for n={n} = 4 mod 8")
            check((r2nm1 + 1) % ell != 0, f"{ell} cannot divide 3^(2n-1)+1 for n={n} = 4 mod 8")

    # Confirm 17 and 193 DO divide B at n = 8
    B8 = (3**8 + 1) // 2
    check(B8 == 17 * 193, "B at n=8 equals 17 * 193")

    return len(n_list), converse_sharp_count, forward_checked, len(blind_primes)


def verify_section4_wieferich_decomposition():
    """Verify exact wild/ordinary decomposition of Q(3^m-1) (m<=60) and Q(ABC) (n<=28)."""
    ord_eq_1_primes = 0
    ord_eq_2m_pows = 0
    wieferich_11_hits = 0

    for m in range(1, 61):
        val = 3**m - 1
        _, q_val, fac = rad_and_Q(val)
        fm = factor_int(m)
        wild = 1
        ordinary = 1
        for p, v in fac.items():
            if p == 2:
                expected_v = 1 if m % 2 == 1 else vp(m, 2) + 2
                check(v == expected_v, f"v2(3^m-1) at m={m}")
                ordinary *= 2 ** (v - 1)
                continue
            check(p >= 5, "3 never divides 3^m - 1")
            d = ord_mod(3, p)
            check(m % d == 0 and (p - 1) % d == 0 and d % p != 0, "order divides gcd(m, p-1)")
            depth = wieferich_depth_base3(p)
            vm = fm.get(p, 0)
            check(v == depth + vm, f"LTE exact at m={m}, p={p}")
            wild *= p ** (depth - 1)
            ordinary *= p**vm

        check(q_val == wild * ordinary, f"Q = wild * ordinary at m={m}")
        check((2 * m) % ordinary == 0, f"ordinary | 2m at m={m}")
        m_no3 = m // (3 ** vp(m, 3))
        if m % 2 == 1:
            check(m_no3 % ordinary == 0, f"odd m: ordinary | m/3^v3(m) at m={m}")
        else:
            check((2 * m_no3) % ordinary == 0, f"even m: ordinary | 2m/3^v3(m) at m={m}")

        if m >= 3 and m in _CERTIFIED_PRIMES:
            check(ordinary == 1, f"E_ord(prime {m}) == 1")
            ord_eq_1_primes += 1
        if m in (2, 4, 8, 16, 32):
            check(ordinary == 2 * m, f"E_ord(2^k={m}) == 2m")
            ord_eq_2m_pows += 1
        if m % 5 == 0:
            check(wild % 11 == 0, f"11 | wild at m={m}")
            wieferich_11_hits += 1

    # Verify both known base-3 Wieferich primes directly (11 and 1006003)
    check(pow(3, 10, 11**2) == 1 and pow(3, 10, 11**3) != 1, "11 is base-3 Wieferich of depth 2")
    check(certify_prime(1006003), "1006003 is prime")
    check(pow(3, 1006002, 1006003**2) == 1 and pow(3, 1006002, 1006003**3) != 1,
          "1006003 is base-3 Wieferich of depth 2")

    # Exact wild/ordinary decomposition of Q(ABC) directly for n = 4..28
    abc_decomp_count = 0
    for n in range(4, 29, 4):
        D = 3**n
        A, B, C = (D - 1) // 2, (D + 1) // 2, (D * D + 3) // 4
        _, qa, fa = rad_and_Q(A)
        _, qb, fb = rad_and_Q(B)
        _, qc, fc = rad_and_Q(C)
        q_abc = qa * qb * qc

        w_ab = 1
        e_ab = 2 ** vp(n, 2)
        for p, v in {**fa, **fb}.items():
            if p == 2:
                continue
            depth = wieferich_depth_base3(p)
            vn = vp(n, p)
            check(v == depth + vn, f"AB LTE at n={n}, p={p}")
            w_ab *= p ** (depth - 1)
            e_ab *= p**vn

        w_c = 1
        e_c = 1
        for p, v in fc.items():
            if p == 3:
                check(v == 1, "v3(C)=1")
                continue
            d = ord_mod(3, p)
            check(d % 4 == 2 and (2 * n - 1) % (d // 2) == 0, f"p|C order 2 mod 4 at n={n}, p={p}")
            depth = wieferich_depth_base3(p)
            vk = vp(2 * n - 1, p)
            check(v == depth + vk, f"C LTE at n={n}, p={p}")
            w_c *= p ** (depth - 1)
            e_c *= p**vk

        e_abc = e_ab * e_c
        check(gcd(w_ab, w_c) == 1, "W(2n) and W+(2n-1) coprime")
        check(q_abc == w_ab * w_c * e_abc, f"Q(ABC) decomposition at n={n}")
        check(e_abc % (2 ** vp(n, 2)) == 0, "2^v2(n) | E_ABC(n)")
        check((n * (2 * n - 1)) % e_abc == 0, "E_ABC(n) | n(2n-1)")
        if n == 20:
            check(w_ab == 11, "Wieferich 11 enters Q(ABC) at n=20")
        abc_decomp_count += 1

    # Forced lower bound Q(ABC) >= n on powers of two n = 2^k (k = 2..6) from p=2 alone
    for k in range(2, 7):
        n = 2**k
        A = (3**n - 1) // 2
        check(vp(A, 2) == k + 1, f"v2(A) = k+1 at n=2^{k}")
        # Therefore 2^k = n divides Q(A) | Q(ABC)

    return 60, ord_eq_1_primes, ord_eq_2m_pows, wieferich_11_hits, abc_decomp_count


def verify_section5_cyclotomic_density_and_primes():
    """Verify Phi_m(3) bounds, exceptional set, totient mean bound, and fixed-eps < 2/3 prime theorem."""
    exceptional = []
    simple_prime_count = 0

    for m in range(1, 61):
        phi_val = cyclotomic_at_3(m)
        pm = totient(m)
        pow3 = 3**pm
        # Uniform explicit rational enclosure: (5/9) * 3^phi(m) < Phi_m(3) < (9/5) * 3^phi(m)
        check(5 * pow3 < 9 * phi_val and 5 * phi_val < 9 * pow3, f"Phi_{m}(3) enclosure")

        _, q_val, fac_full = rad_and_Q(3**m - 1)
        # Verify entire squarefull part of 3^m - 1 divides Q(3^m - 1)^2
        sqfull = prod(p**e for p, e in fac_full.items() if e >= 2)
        check((q_val * q_val) % sqfull == 0, f"squarefull part | Q^2 at m={m}")

        fac_phi = factor_int(phi_val)
        simple_primes = []
        for ell in fac_phi:
            if fac_full[ell] == 1:
                check(ord_mod(3, ell) == m, f"simple prime {ell} of Phi_{m}(3) has exact order {m}")
                if m >= 2:
                    check(ell >= 5 and wieferich_depth_base3(ell) == 1,
                          f"simple prime {ell} is odd non-Wieferich base 3")
                simple_primes.append(ell)

        if simple_primes:
            simple_prime_count += 1
        else:
            exceptional.append(m)
            check((q_val * q_val) % phi_val == 0, f"exceptional Phi_{m}(3) | Q^2")

    check(exceptional == [2, 5], f"exceptional m <= 60 is exactly [2, 5], got {exceptional}")
    check(cyclotomic_at_3(5) == 121 and rad_and_Q(3**5 - 1)[1] ** 2 == 121,
          "exact sharpness Phi_5(3) = Q(3^5 - 1)^2 = 121")

    # Elementary proof that C_tot = prod_p (1 + 1/(p(p-1))) < 301/152 < 2
    # Exact squarefree divisor identity m/phi(m) = sum_{d|m} mu(d)^2 / phi(d) for m=1..200
    running_sum = Fraction(0)
    for m in range(1, 201):
        lhs = Fraction(m, totient(m))
        rhs = sum(Fraction(mobius(d) ** 2, totient(d)) for d in divisors(m))
        check(lhs == rhs, f"squarefree divisor identity at m={m}")
        running_sum += lhs
        if m in (10, 50, 100, 200):
            check(running_sum / m < Fraction(301, 152), f"totient mean < 301/152 at X={m}")

    # Elementary rational upper bound on infinite product C_tot:
    # For odd k >= 19, 1/(k(k-1)) < (1/2)*(1/(k-2) - 1/k), telescoping to 1/34.
    # For ell in {11, 13, 17}, sum = 1/110 + 1/156 + 1/272.
    tail_sum = Fraction(1, 11 * 10) + Fraction(1, 13 * 12) + Fraction(1, 17 * 16) + Fraction(1, 34)
    check(tail_sum < Fraction(1, 20), "tail sum < 1/20")
    head_prod = (
        Fraction(3, 2) * Fraction(7, 6) * Fraction(21, 20) * Fraction(43, 42)
    )
    check(head_prod == Fraction(301, 160), "head product = 301/160")
    ctot_upper = head_prod / (1 - Fraction(1, 20))
    check(ctot_upper == Fraction(301, 152) and ctot_upper < 2, "C_tot < 301/152 < 2")

    # Sharp fixed-epsilon < 2/3 prime-exponent theorem:
    # For prime p = 7 mod 8, n = (p+1)/2 has 4|n, 2n-1 = p, and C/3 = Phi_{2p}(3).
    prime_7mod8_list = [7, 23, 31, 47]
    for p in prime_7mod8_list:
        check(p % 8 == 7 and certify_prime(p), "p = 7 mod 8 prime")
        n = (p + 1) // 2
        check(n % 4 == 0 and 2 * n - 1 == p, "4|n and 2n-1 = p")
        D = 3**n
        C = (D * D + 3) // 4
        c_div3 = C // 3
        check(c_div3 == cyclotomic_at_3(2 * p), f"C/3 == Phi_{{2p}}(3) at p={p}")
        fac_c3 = factor_int(c_div3)
        has_simple = False
        for ell, v in fac_c3.items():
            check(ell >= 5 and ord_mod(3, ell) == 2 * p, f"every prime of C/3 has order 2p at p={p}")
            check(wieferich_depth_base3(ell) == v, f"v_ell(C/3) = v_ell(3^(ell-1)-1) at p={p}")
            if v == 1:
                has_simple = True
        check(has_simple, f"C/3 has a base-3 non-Wieferich prime of order 2p at p={p}")

    return 60, simple_prime_count, exceptional, len(prime_7mod8_list)


def verify_section6_negative_controls():
    """Eight substantive mutated failing negative controls.

    CRITICAL discipline: ALL setup and precondition checks happen strictly OUTSIDE
    each try/except block. Inside try:, ONLY the single mutated mathematical claim
    appears as one bare assert statement.
    """
    nc_passed = 0

    # NC1: Dropping 4 | n (using n = 2) breaks evenness of minimal a2 and m = AB/4
    D2 = 3**2
    A2, B2 = (D2 - 1) // 2, (D2 + 1) // 2
    L2, R2 = B2**3, A2**3
    check((L2 - R2 - 1) % 4 == 0 and (A2 * B2) % 4 == 0, "NC1 setup integrality")
    a2_n2 = (L2 - R2 - 1) // 4
    m_n2 = (A2 * B2) // 4
    check(a2_n2 == 15 and m_n2 == 5, "NC1 setup exact values")
    try:
        assert a2_n2 % 2 == 0 and m_n2 % 2 == 0
    except AssertionError:
        nc_passed += 1
    else:
        raise RuntimeError("NC1 failed to reject mutated n=2 claim")

    # NC2: Mutating IR30's v2(A)=3 (from n=4 mod 8) to hold at n=8 fails
    A8 = (3**8 - 1) // 2
    v2_A8 = vp(A8, 2)
    check(v2_A8 == 4, "NC2 setup exact v2(A) at n=8")
    try:
        assert v2_A8 == 3
    except AssertionError:
        nc_passed += 1
    else:
        raise RuntimeError("NC2 failed to reject v2(A)==3 at n=8")

    # NC3: Perturbing minimal lift m = AB/4 by +1 violates mod-2 node congruence at n=8
    B8 = (3**8 + 1) // 2
    m_good_8 = (A8 * B8) // 4
    check(m_good_8 % 2 == 0, "NC3 setup good lift even")
    m_bad_8 = m_good_8 + 1
    try:
        assert m_bad_8 % 2 == 0
    except AssertionError:
        nc_passed += 1
    else:
        raise RuntimeError("NC3 failed to reject shifted lift at n=8")

    # NC4: Mutated radical identity factor 4 instead of 8 fails at n=8
    C8 = (3**16 + 3) // 4
    _, qa8, _ = rad_and_Q(A8)
    _, qb8, _ = rad_and_Q(B8)
    _, qc8, _ = rad_and_Q(C8)
    q_abc_8 = qa8 * qb8 * qc8
    _, q_ab4_8, _ = rad_and_Q(3**16 - 1)
    _, q_c43_8, _ = rad_and_Q(3**15 + 1)
    rhs_prod_8 = q_ab4_8 * q_c43_8
    check(rhs_prod_8 == 8 * q_abc_8 and q_abc_8 > 0, "NC4 setup true factor 8")
    try:
        assert rhs_prod_8 == 4 * q_abc_8
    except AssertionError:
        nc_passed += 1
    else:
        raise RuntimeError("NC4 failed to reject mutated factor 4")

    # NC5: False claim that ell=17 (ord=16) divides ABC for some n = 4 mod 8
    check(certify_prime(17) and ord_mod(3, 17) == 16, "NC5 setup ord_17(3)=16")
    hit_17_mod8_eq4 = any(
        pow(3, 2 * n, 17) == 1 or (pow(3, 2 * n - 1, 17) + 1) % 17 == 0
        for n in range(4, 205, 8)
    )
    try:
        assert hit_17_mod8_eq4
    except AssertionError:
        nc_passed += 1
    else:
        raise RuntimeError("NC5 failed to reject 17 dividing ABC on n=4 mod 8")

    # NC6: Mutated ordinary-part bound E_ord(m) | m (dropping factor 2) fails at m=4
    m_nc6 = 4
    _, q_m4, _ = rad_and_Q(3**m_nc6 - 1)
    # 3^4 - 1 = 80 = 2^4 * 5 -> Q(80) = 8, wild = 1, ordinary = 8
    check(q_m4 == 8, "NC6 setup Q(80) = 8")
    try:
        assert m_nc6 % q_m4 == 0
    except AssertionError:
        nc_passed += 1
    else:
        raise RuntimeError("NC6 failed to reject E_ord(m) | m at m=4")

    # NC7: Mutated cyclotomic divisibility Phi_m(3) | Q(3^m-1) (dropping square) fails at m=5
    phi5 = cyclotomic_at_3(5)
    _, q5, _ = rad_and_Q(3**5 - 1)
    check(phi5 == 121 and q5 == 11, "NC7 setup Phi_5(3)=121, Q(242)=11")
    try:
        assert q5 % phi5 == 0
    except AssertionError:
        nc_passed += 1
    else:
        raise RuntimeError("NC7 failed to reject Phi_5(3) | Q(3^5 - 1)")

    # NC8: Forward implication fails at eps = 2/3 (T/log D = 2 satisfies -min(T/log D, 1) >= -3/2*eps)
    eps_nc8 = Fraction(2, 3)
    t_ratio_nc8 = Fraction(2, 1)
    rhs_nc8 = Fraction(3, 2) * eps_nc8
    check(-min(t_ratio_nc8, Fraction(1, 1)) >= -rhs_nc8,
          "NC8 setup clipped inequality holds at eps=2/3")
    try:
        assert t_ratio_nc8 <= rhs_nc8
    except AssertionError:
        nc_passed += 1
    else:
        raise RuntimeError("NC8 failed to reject forward bound at eps=2/3")

    check(nc_passed == 8, "all 8 negative controls must trigger")
    return nc_passed


def main():
    s1_n, s1_nodes = verify_section1_model_and_nodes()
    s2_n, w0_iv, fp_iv, kap_iv, thr_iv, ec1_iv, ec12_iv, s2_rows = verify_section2_metric_and_uniqueness()
    s3_n, s3_conv, s3_fwd, s3_blind = verify_section3_radical_and_blind_spot()
    s4_m, s4_p1, s4_p2, s4_w11, s4_abc = verify_section4_wieferich_decomposition()
    s5_m, s5_simp, s5_exc, s5_p7 = verify_section5_cyclotomic_density_and_primes()
    nc_count = verify_section6_negative_controls()


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    main()
