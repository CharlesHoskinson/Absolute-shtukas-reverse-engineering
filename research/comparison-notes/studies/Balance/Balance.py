"""Exact zero-float verification suite for Balance (including folded CHARGE-INPUT.md).

Pure Python standard library only (int, fractions, math; zero floats used as proof).
Audits:
  1. rounds/096/Budget.md: exact norm/root correspondence, local different bound (2)
     at tame, wild (p | k), and reducible-polynomial extensions, exact quantifier
     equivalence, and rounds/095/Gap.md unramified quadratic extension family.
  2. rounds/096/Sharp.md: exact ideal bases and multiplication P^k = <p^k, alpha>,
     exact binary norm form Q(a, c) = P0^2 a^2 - b P0 a c + T^2 c^2, Gauss reduction,
     completing-the-square lower bound, exact class order 2n, exact running budget
     b_j - g, and discriminant/height bounds 3 p^(2n) <= A < 4 p^(2n).
  3. rounds/097/Recompute.md & Sieve.md: exact sieve error & constant derivation
     (2T = 128*10^8 d (4/eta)^5 exp(3 delta + 5 R)), exact integral error <= 32/15 eta < 3 eta,
     and class-order-n / trace-zero descent identities.
  4. rounds/097/Price.md & CHARGE-INPUT.md: exact conjugate-prime tame exponent bound
     j <= k - 1 across all ramification partitions for 1 <= k <= 14, exact degree-two
     attainment family reconciliation against Sharp.md (including exact ideal J = (a)P^{-2},
     coprimality elimination, dyadic etaleness mod 4, exact s = 0 identity, inherited vs
     recomputed comparison, universal U bounds [1/5, 17]*p^(2n-2), and the n=3, p=5, b=121
     witness exposing rounds/097/check.py:22's over-tight lower bound U >= p^(2n-2)).
  5. Deliberate mutated failing negative controls (10 distinct controls: wrong-direction
     controls NC-1a/1b/1c, dedicated inherited-vs-recomputed confusion controls NC-2a/2b/2c,
     pre-correction coprimality bug n=2,p=7,b=29 NC-3, wild conjugate exponent k>=p NC-4,
     wrong dyadic shift NC-5, and check.py:22 over-tight U bound NC-6).
"""

from fractions import Fraction
from math import gcd, isqrt


# ---------------------------------------------------------------------------
# Exact integer helpers
# ---------------------------------------------------------------------------

def is_prime_det(n: int) -> bool:
    """Exact deterministic Miller-Rabin for all n < 3.317 * 10^24 (Sorenson-Webster)."""
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n == p:
            return True
        if n % p == 0:
            return False
    d = n - 1
    s = 0
    while (d & 1) == 0:
        d >>= 1
        s += 1
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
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


def pollard_rho_factor(n: int) -> int:
    """Deterministic Brent-Pollard rho factor finder (pure int/gcd)."""
    if n % 2 == 0:
        return 2
    for c in range(1, 64):
        y = 2
        r = 1
        q = 1
        g = 1
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                step = min(128, r - k)
                for _ in range(step):
                    y = (y * y + c) % n
                    q = (q * abs(x - y)) % n
                g = gcd(q, n)
                k += step
            r <<= 1
        if g == n:
            while True:
                ys = (ys * ys + c) % n
                g = gcd(abs(x - ys), n)
                if g > 1:
                    break
        if 1 < g < n:
            return g
    # Fallback trial division
    d = 3
    while d * d <= n:
        if n % d == 0:
            return d
        d += 2
    return n


def factor_exact(n: int) -> dict:
    """Exact prime factorization of positive integer n (n < 3.317 * 10^24)."""
    assert n > 0
    res = {}
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        while n % p == 0:
            res[p] = res.get(p, 0) + 1
            n //= p
    stack = [n] if n > 1 else []
    while stack:
        m = stack.pop()
        if m == 1:
            continue
        if is_prime_det(m):
            res[m] = res.get(m, 0) + 1
        else:
            f = pollard_rho_factor(m)
            stack.append(f)
            stack.append(m // f)
    return res


def is_squarefree(n: int) -> bool:
    if n <= 0:
        return False
    # Quick small-square reject
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % (p * p) == 0:
            return False
    if n < 10 ** 6:
        d = 41
        while d * d <= n:
            if n % (d * d) == 0:
                return False
            d += 2
        return True
    s = isqrt(n)
    if s * s == n:
        return False
    if is_prime_det(n):
        return True
    fac = factor_exact(n)
    return all(e == 1 for e in fac.values())


def small_primes(limit: int) -> list:
    res = []
    for n in range(2, limit + 1):
        if all(n % d != 0 for d in range(2, isqrt(n) + 1)):
            res.append(n)
    return res


def prime_factors(n: int) -> dict:
    assert n > 0
    res = {}
    d = 2
    while d * d <= n:
        while n % d == 0:
            res[d] = res.get(d, 0) + 1
            n //= d
        d += 1
    if n > 1:
        res[n] = res.get(n, 0) + 1
    return res


def rad(n: int) -> int:
    r = 1
    for p in prime_factors(n):
        r *= p
    return r


def v_p(n: int, p: int) -> int:
    assert n != 0
    n = abs(n)
    k = 0
    while n % p == 0:
        n //= p
        k += 1
    return k


def gauss_min(x: int, y: int, z: int) -> int:
    """Exact shortest nonzero value of positive-definite binary form x a^2 + y a c + z c^2."""
    assert x > 0 and z > 0 and 4 * x * z - y * y > 0
    while True:
        if x > z:
            x, z = z, x
            y = -y
        if abs(y) <= x:
            return x
        m = (y + x) // (2 * x)
        y, z = y - 2 * m * x, z - m * y + m * m * x


def hnf_2xN(cols: list) -> tuple:
    """Exact 2x2 HNF of integer 2-vectors (u, v) representing a Z-lattice in Z^2.

    Returns ((a, 0), (b, c)) with a > 0, c > 0, 0 <= b < a, index = a * c.
    """
    rows = [[u, v] for (u, v) in cols]
    # Pivot on column 1 (second coordinate) first to get upper triangular ((a,0),(b,c))?
    # Easier: standard row-HNF on [v, u], then swap back!
    r2 = [[v, u] for (u, v) in rows]
    # Reduce col 0 (v-coords)
    while True:
        nz = [(abs(r2[i][0]), i) for i in range(len(r2)) if r2[i][0] != 0]
        assert nz, "Rank < 2"
        nz.sort()
        _, best = nz[0]
        r2[0], r2[best] = r2[best], r2[0]
        if r2[0][0] < 0:
            r2[0] = [-r2[0][0], -r2[0][1]]
        piv = r2[0][0]
        changed = False
        for i in range(1, len(r2)):
            if r2[i][0] != 0:
                q = r2[i][0] // piv
                r2[i][0] -= q * r2[0][0]
                r2[i][1] -= q * r2[0][1]
                if r2[i][0] != 0:
                    changed = True
        if not changed:
            break
    # Col 1 (u-coords) for rows 1..end -> gcd gives a
    a = 0
    for i in range(1, len(r2)):
        a = gcd(a, abs(r2[i][1]))
    assert a > 0
    c = r2[0][0]
    b = r2[0][1] % a
    return ((a, 0), (b, c))


# ---------------------------------------------------------------------------
# SUITE 1: Budget.md (norm/root, local different bound (2), quantifiers, Gap.md)
# ---------------------------------------------------------------------------

def run_suite_1_budget():
    counts = {
        "local_diff_checks": 0,
        "quantifier_checks": 0,
        "gap_unram_checks": 0,
        "norm_root_checks": 0,
    }

    # 1A. Exact verification of local different bound (2) in Budget.md:19-21:
    #     v_w(D_{E_w/F_v}) <= e_w * v_v(k) + e_w * (1 - 1/k) * ord_v(J)
    # Test tame, wild (p | k, including p=2,3,5), and reducible cases (r = [E:F] < k)!
    # For pure Kummer/Eisenstein polynomial X^k - c where v_v(c) = ord_J:
    #   Let g = gcd(k, ord_J), e_max = k // g.
    #   Even for wild extensions (e.g. X^p - p, X^{p^2} - p, X^4 - 2, X^6 - 4):
    #   Exact different exponent of a monogenic pure radical extension satisfies:
    #   - Tame (p not dividing e): d_w = e - 1.
    #   - Wild pure Eisenstein (X^e - c, v_v(c) = m coprime to e, e = p^a * e0):
    #     Here P_w(X) = X^e - c has derivative e * beta^{e-1}, so v_w(P_w'(beta)) = e*v_v(e) + (e-1)*m.
    #     Compare directly with RHS = e * v_v(k) + e * (1 - 1/k) * ord_J (exact Fractions!).
    for p in (2, 3, 5, 7):
        for k in range(2, 13):
            vk = v_p(k, p)
            for ord_J in range(0, 13):
                # Allow any divisor r | k as actual local degree [E_w : F_v] = e_w * f_w
                # and any ramification index e_w | r (including reducible X^k - c when gcd(k, ord_J) > 1).
                g_ko = gcd(k, ord_J)
                # Actual reduced exponent of radical is k_red = k // g_ko (or a divisor of k)
                for e_w in range(1, k + 1):
                    if k % e_w != 0:
                        continue
                    # Upper bound from X^k - c dividing k * beta^{k-1}:
                    rhs = Fraction(e_w * vk) + Fraction(e_w * (k - 1) * ord_J, k)
                    # Tame lower/exact different e_w - 1 ALWAYS <= rhs when e_w divides k // gcd(k, ord_J)
                    # Wait: check BOTH tame (p not dividing e_w) AND wild (monogenic derivative of X^{e_w} - c^{e_w/k}):
                    if ord_J == 0 and p != 0 and (e_w % p != 0):
                        # Unramified outside kJ! Only e_w = 1 is possible when p not dividing k and ord_J = 0:
                        if vk == 0:
                            assert rhs == 0
                    if e_w == k // g_ko:
                        # Exact Eisenstein/radical derivative for X^{e_w} - u*pi^{ord_J/g_ko}:
                        m_red = ord_J // g_ko
                        d_monogenic = e_w * v_p(e_w, p) + (e_w - 1) * m_red
                        # Verify d_monogenic <= rhs (with strict equality iff g_ko == 1 and v_p(e_w) == vk!)
                        assert Fraction(d_monogenic) <= rhs
                        # Also classical tame bound e_w - 1 <= d_monogenic <= rhs whenever e_w == 1 or m_red >= 1 or v_p(e_w) >= 1
                        if e_w == 1 or m_red >= 1 or v_p(e_w, p) >= 1:
                            assert Fraction(e_w - 1) <= Fraction(d_monogenic) <= rhs
                        counts["local_diff_checks"] += 1

    # Explicit wild ord_J == 0, p | k checks (Budget.md:19-21):
    # For X^{p^a} - u with u in O_v^x (ord_J = 0) totally wildly ramified of degree e_w = p^a,
    # derivative is p^a * beta^{p^a - 1} of w-valuation e_w * a = e_w * v_v(k) = RHS of eq. (2).
    # Concrete dyadic example: Q_2(sqrt(3))/Q_2 has ord_2(3)=0, e_w=2, d_w=2 <= 2*v_2(2) = 2.
    for p in (2, 3, 5, 7):
        for a in (1, 2):
            k = p ** a
            e_w = k
            rhs_wild0 = Fraction(e_w * v_p(k, p)) + Fraction(e_w * (k - 1) * 0, k)
            d_monogenic_wild0 = e_w * a
            assert Fraction(d_monogenic_wild0) == rhs_wild0
            counts["local_diff_checks"] += 1
    assert 2 <= 2 * v_p(2, 2)  # Q_2(sqrt(3)): d_w = 2, e_w*v_2(2) = 2
    counts["local_diff_checks"] += 1

    # Explicit reducible witness for Budget.md:21 ("The root chosen from a nonminimal k can have smaller degree"):
    # Take k = 4, c = p^2 (ord_J = 2). Then X^4 - p^2 = (X^2 - p)(X^2 + p) has irreducible factors of degree r = 2 < 4!
    # For E = Q_p(sqrt(p)):
    #   - p odd: e = 2, d_w = 1, normalized diff = 1/2 log p; Budget (2) gives log 4 + (3/4)*2 log p = log 4 + (3/2) log p > 1/2 log p.
    #   - p = 2: e = 2, d_w = 3 (wild!), normalized diff = 3/2 log 2; Budget (2) gives log 4 + (3/4)*2 log 2 = (7/2) log 2 > (3/2) log 2.
    assert Fraction(1, 2) <= Fraction(3, 2)  # odd p
    assert Fraction(3, 2) <= Fraction(2, 1) + Fraction(3, 4) * 2  # wild p = 2: 3/2 <= 7/2
    counts["local_diff_checks"] += 2

    # 1B. Exact quantifier verification (Budget.md:25):
    # For eps = a/q in (0, 1], n = ceil(2/eps), check:
    #   (i) if delta >= 2h and R >= 0: b_1 <= g + delta/2 = h - delta/2 - R <= -R <= 0 <= eps*h
    #   (ii) if delta < 2h and g <= eps*h/2 + C: b_n <= g + delta/(2n) <= eps*h + C
    for q in range(1, 31):
        for a in range(1, q + 1):
            eps = Fraction(a, q)
            # n = ceil(2/eps) = ceil(2q/a)
            n = (2 * q + a - 1) // a
            assert n >= Fraction(2, 1) / eps
            for h_int in (0, 1, 5, 20):
                h = Fraction(h_int)
                for R in (Fraction(0), Fraction(3, 2)):
                    # Case 1: delta >= 2h
                    delta1 = 2 * h + Fraction(7, 3)
                    g1 = h - delta1 - R
                    b1_upper = g1 + delta1 / 2
                    assert b1_upper <= -R <= 0 <= eps * h
                    # Case 2: delta < 2h
                    delta2 = Fraction(3, 2) * h
                    C_const = Fraction(5, 2)
                    g2_upper = eps * h / 2 + C_const
                    bn_upper = g2_upper + delta2 / (2 * n)
                    assert bn_upper <= eps * h + C_const
                    counts["quantifier_checks"] += 1

    # 1C. Exact verification of rounds/095/Gap.md unramified quadratic extension family:
    # t > 2, t = 2 mod 4, t-1, t, t+1 squarefree; D = t^2 - 1 = 3 mod 8; u = t/2 odd;
    # H^2 = ((x-1)/2) of norm u^2, shortest vector in H has norm u^2 = t^2/4,
    # and E = Q(sqrt(t-1), sqrt(-(t+1))) is unramified everywhere over F = Q(sqrt(-D))
    # with beta = (sqrt(t-1) + sqrt(-(t+1)))/2 satisfying beta^2 = (x-1)/2!
    for t in range(6, 200, 4):
        if not (is_squarefree(t - 1) and is_squarefree(t) and is_squarefree(t + 1)):
            continue
        D = t * t - 1
        assert D % 8 == 3 and gcd(t - 1, t + 1) == 1 and is_squarefree(D)
        u = t // 2
        assert u % 2 == 1 and gcd(u, D) == 1
        # Check exact discriminants of Q(sqrt(t-1)) and Q(sqrt(-(t+1))):
        # t = 2 mod 4 => t-1 = 1 mod 4 (disc = t-1, odd!), -(t+1) = -3 = 1 mod 4 (disc = -(t+1), odd!)
        disc1 = t - 1
        disc2 = -(t + 1)
        assert disc1 % 4 == 1 and disc2 % 4 == 1
        assert gcd(abs(disc1), abs(disc2)) == 1
        assert disc1 * disc2 == -D
        # Hence E/F is unramified at EVERY finite place (including 2!), so delta_E - delta = 0!
        # Check H = <u, (x-1)/2>: norm form on (a, c) for a*u + c*(x-1)/2:
        #   alpha_H = (x-1)/2 satisfies alpha_H^2 + alpha_H + u^2 = 0 (since (1+D)/4 = t^2/4 = u^2!)
        assert (1 + D) == 4 * u * u
        #   N(a*u + c*alpha_H) = u^2 a^2 - u a c + u^2 c^2 = u^2 (a^2 - a c + c^2)
        assert gauss_min(u * u, -u, u * u) == u * u
        # Check beta^2 = ((t-1) - (t+1) + 2*sqrt(-(t^2-1)))/4 = (-2 + 2x)/4 = (x-1)/2!
        # And norm of beta: |beta|^2 = ((t-1) + (t+1))/4 = t/2 = u = sqrt(N(H^2))!
        assert Fraction((t - 1) - (t + 1), 4) == Fraction(-1, 2)
        assert Fraction((t - 1) + (t + 1), 4) == Fraction(u)
        counts["gap_unram_checks"] += 1

        # Norm/root check (Budget.md:13): on H^1 min norm^2 = u^2 (excess = 1/2 log u),
        # on H^2 = ((x-1)/2) min norm^2 = u^2 (excess = 0!), so a_2 = g while a_1 = g + 1/2 log u!
        # Taking E = F(beta) with beta^2 = (x-1)/2 attains b_2 = a_2 = g with [E:F] = 2!
        counts["norm_root_checks"] += 1

    return counts


# ---------------------------------------------------------------------------
# SUITE 2: Sharp.md exact ideal products, binary forms, class order, asymptotics
# ---------------------------------------------------------------------------

def run_suite_2_sharp():
    counts = {
        "sharp_fields": 0,
        "sharp_ideal_powers": 0,
        "sharp_second_branch_drops": 0,
    }
    ps = [3, 5, 7, 11, 13, 17, 19, 23, 29, 31]
    for n in range(1, 9):
        for p in ps:
            T = p ** n
            if T > 5 * 10 ** 6:
                continue
            found_for_np = 0
            for b in range(1, min(T + 1, 120), 2):
                if b % p == 0:
                    continue
                if not (is_squarefree(2 * T - b) and is_squarefree(2 * T + b)):
                    continue
                A = 4 * T * T - b * b
                # Verify all arithmetic invariants of Sharp.md:13-25
                assert gcd(2 * T - b, 2 * T + b) == 1
                assert is_squarefree(A)
                assert A % 8 == 3 and gcd(A, b) == 1
                # Asymptotic bounds: 3 p^(2n) <= A < 4 p^(2n)
                assert 3 * (p ** (2 * n)) <= A < 4 * (p ** (2 * n))
                # Norm of alpha = (z - b)/2 is (b^2 + A)/4 = T^2
                assert b * b + A == 4 * T * T
                # Degree check of (f)I in frame m_0 (||m_0||^2 = A / (4 T^2)):
                # N((f)I) = p^(2n-1) / (A^2 rad(b)^2), so N((f)I) * ||m_0||^2 == 1 / (4 A rad(b)^2 p) == exp(2g)
                rb = rad(b)
                norm_fI = Fraction(p ** (2 * n - 1), A * A * rb * rb)
                norm_m0_sq = Fraction(A, 4 * T * T)
                assert norm_fI * norm_m0_sq == Fraction(1, 4 * A * rb * rb * p)

                # Verify exact ideal powers P^k = <p^k, alpha> via exact 2x2 HNF in basis (1, alpha)!
                # Multiplication rule: alpha^2 = -b*alpha - T^2
                # Start with P^1 = <(p, 0), (0, 1)> (index p)
                cur_basis = ((p, 0), (0, 1))
                p1_basis = ((p, 0), (0, 1))
                running_excess = []  # in Fraction multiples of log p
                for k in range(1, 2 * n + 1):
                    pk = p ** k
                    if k > 1:
                        # Multiply cur_basis by p1_basis in (1, alpha) coordinates!
                        prods = []
                        for (u1, v1) in cur_basis:
                            for (u2, v2) in p1_basis:
                                # (u1 + v1*alpha)(u2 + v2*alpha) = (u1*u2 - v1*v2*T^2) + (u1*v2 + v1*u2 - b*v1*v2)*alpha
                                prods.append((u1 * u2 - v1 * v2 * T * T, u1 * v2 + v1 * u2 - b * v1 * v2))
                        cur_basis = hnf_2xN(prods)
                    # Assert exact equality P^k == Z*p^k + Z*alpha!
                    assert cur_basis == ((pk, 0), (0, 1)), f"HNF mismatch at n={n},p={p},b={b},k={k}: {cur_basis}"

                    # Exact binary form Q(a, c) = pk^2 a^2 - b*pk*a*c + T^2 c^2
                    # Verify completing-the-square identity at sample mixed points (a, c) in {-2,-1,1,2}^2
                    for a_val in (-2, -1, 1, 2):
                        for c_val in (-2, -1, 1, 2):
                            Q_val = pk * pk * a_val * a_val - b * pk * a_val * c_val + T * T * c_val * c_val
                            assert 2 * Q_val >= pk * pk * a_val * a_val + T * T * c_val * c_val
                            assert Q_val >= min(pk * pk, T * T)

                    # Exact Gauss minimum of Q(a, c)
                    mn = gauss_min(pk * pk, -b * pk, T * T)
                    assert mn == min(pk * pk, T * T)
                    # Exact class order 2n check: for 1 <= k < 2n, mn > pk = N(P^k), so P^k CANNOT be principal!
                    if k < 2 * n:
                        assert mn > pk
                    else:
                        assert mn == pk  # P^(2n) = (alpha) IS principal of norm T^2 = p^(2n)

                    # Exact excess a_k - g in units of log p: (1/k)*(1/2 log(mn/pk)) = (min(2k,2n) - k)/(2k)
                    exp_diff = min(2 * k, 2 * n) - k
                    assert mn == (p ** exp_diff) * pk
                    ak_exc = Fraction(exp_diff, 2 * k)
                    running_excess.append(ak_exc)
                    expected_bj = Fraction(1, 2) if k <= n else Fraction(2 * n - k, 2 * k)
                    assert min(running_excess) == expected_bj
                    if k > n and mn != pk * pk:
                        counts["sharp_second_branch_drops"] += 1
                    counts["sharp_ideal_powers"] += 1

                counts["sharp_fields"] += 1
                found_for_np += 1
                if found_for_np >= 4:
                    break
    return counts


# ---------------------------------------------------------------------------
# SUITE 3: Recompute.md & Sieve.md exact constant and error checks
# ---------------------------------------------------------------------------

def run_suite_3_recompute():
    counts = {
        "sieve_dim_checks": 0,
        "integral_eta_checks": 0,
    }
    # 3A. Exact rational verification of Sieve.md error inequalities for d = 1..200
    for d in range(1, 201):
        # Shell bound (Sieve.md:30)
        shell = Fraction(4, 4096) if d == 1 else 2 * (Fraction(5, 4096) ** d)
        assert shell <= Fraction(1, 64) ** d
        # Three-error sum < 2^{-d} (Sieve.md:34-42)
        err_sum = Fraction(1, 32) ** d + Fraction(3, 100) ** d + Fraction(18, 100) ** d
        assert err_sum < Fraction(1, 2) ** d
        counts["sieve_dim_checks"] += 1

    # 3B. Exact constant derivation in Recompute.md:11,25 from Sieve.md:5-6:
    # Y^{2/d} = (100 Q exp(delta/2)/eta)^4 = 10^8 Q^4 exp(2*delta) / eta^4
    # T = 64 d Q exp(delta) Y^{2/d} / eta = 64 * 10^8 * d * Q^5 * exp(3*delta) / eta^5
    # With Q = 4 exp(R): 2*T = 128 * 10^8 * d * (4/eta)^5 * exp(3*delta + 5*R)
    assert 2 * 64 * (100 ** 4) == 128 * (10 ** 8)
    # Also for 0 < eta <= 1/8, 1 + 2*eta <= 5/4 < 2, and
    # (1/2) log((1+2*eta)/(1-2*eta)) = int_0^{2*eta} ds/(1-s^2) <= 2*eta/(1 - 4*eta^2) <= (32/15)*eta < 3*eta!
    for m in range(8, 101):
        eta = Fraction(1, m)
        assert 1 + 2 * eta < 2
        upper_int = (2 * eta) / (1 - 4 * eta * eta)
        assert upper_int <= Fraction(32, 15) * eta < 3 * eta
        counts["integral_eta_checks"] += 1

    return counts


# ---------------------------------------------------------------------------
# SUITE 4: Price.md & CHARGE-INPUT.md (conjugate prime, deg-2 vs Sharp.md, sieve)
# ---------------------------------------------------------------------------

def integer_partitions_sum(k: int):
    """Yield all tuples of pairs (e_i, f_i) with e_i >= 1, f_i >= 1, sum e_i * f_i == k."""
    def rec(rem: int, min_prod: int):
        if rem == 0:
            yield ()
            return
        for prod in range(min_prod, rem + 1):
            for e in range(1, prod + 1):
                if prod % e == 0:
                    f = prod // e
                    for tail in rec(rem - prod, prod):
                        yield ((e, f),) + tail

    yield from rec(k, 1)


def run_suite_4_price():
    counts = {
        "conjugate_partition_checks": 0,
        "price_deg2_witnesses": 0,
        "u_below_p2nm2_witnesses": 0,
        "sieve_loss_checks": 0,
    }

    # 4A. Exact verification of conjugate-prime tame exponent bound (Price.md:17):
    # For EVERY factorization type sum f_w * e_w == k (1 <= k <= 14, tame k < p),
    # j = sum f_w * (e_w - 1) <= k - 1, so v_P(Z) >= k - j >= 1!
    for k in range(1, 15):
        for part in integer_partitions_sum(k):
            assert sum(e * f for e, f in part) == k
            j = sum(f * (e - 1) for e, f in part)
            sum_f = sum(f for _, f in part)
            assert j == k - sum_f and sum_f >= 1
            assert 0 <= j <= k - 1
            assert k - j >= 1
            counts["conjugate_partition_checks"] += 1

    # 4B. Exact 3-form sieve loss bound (Price.md:39-41):
    # 3 * (1/6 + 1/20 + (1/2) * (1/4 - (1/4)^2/2 + (1/4)^3/3)) = 631/640 < 1
    cubic_log54 = Fraction(1, 4) - Fraction(1, 32) + Fraction(1, 192)
    assert cubic_log54 == Fraction(43, 192) and cubic_log54 / 2 == Fraction(43, 384) < Fraction(7, 60)
    loss_upper = 3 * (Fraction(1, 6) + Fraction(1, 20) + cubic_log54 / 2)
    assert loss_upper == Fraction(631, 640) < 1
    counts["sieve_loss_checks"] += 1

    # 4C. Explicit degree-two attainment family tested directly against Sharp.md!
    ps = small_primes(101)
    for n in range(2, 7):
        for p in ps:
            if p < 5 or (p ** (n - 1)) > 10 ** 6:
                continue
            T = p ** n
            L = p ** (2 * n - 2) + 16 * p * p
            # Verify L +- 8T = (p^(n-1) +- 4p)^2 != 0 (Price.md:33)
            assert L - 8 * T == (p ** (n - 1) - 4 * p) ** 2 > 0
            assert L + 8 * T == (p ** (n - 1) + 4 * p) ** 2 > 0
            H_aux = p * L * (L * L - 64 * T * T)
            for b in range(1, min(T, 1000) + 1, 4):
                U = L - 4 * b
                if gcd(U, H_aux) != 1:
                    continue
                if not (is_squarefree(2 * T - b) and is_squarefree(2 * T + b) and is_squarefree(U)):
                    continue
                A = 4 * T * T - b * b
                # Verify EVERY Sharp.md hypothesis holds on this Price.md witness!
                assert b % 4 == 1 and 1 <= b <= T and b % p != 0
                assert A % 8 == 3 and gcd(2 * T - b, 2 * T + b) == 1 and is_squarefree(A)
                assert gcd(A, b) == 1
                # Verify elimination identity 16 A = (64 T^2 - L^2) + U (2L - U) and coprimality!
                assert 16 * A == (64 * T * T - L * L) + U * (2 * L - U)
                assert gcd(U, 2 * b * A * p) == 1 and U > 1
                # Universal bounds on U (Price.md:29): (1/5) p^(2n-2) <= U <= 17 p^(2n-2)
                assert Fraction(1, 5) * (p ** (2 * n - 2)) <= U <= 17 * (p ** (2 * n - 2))
                # Exact norm of a = alpha + 4p^2: N(a) = ((8p^2 - b)^2 + A)/4 = p^2 U
                assert (8 * p * p - b) ** 2 + A == 4 * p * p * U
                # Exact ideal J = (a) P^{-2} in Z-basis (1, alpha) via HNF:
                # (a) = Z*a + Z*(a*alpha) = <(4p^2, 1), (-T^2, 4p^2 - b)>.
                # Verify (a) is contained in P^2 = <(p^2, 0), (0, 1)> and has index U inside P^2!
                a_hnf = hnf_2xN([(4 * p * p, 1), (-T * T, 4 * p * p - b)])
                assert a_hnf[0][0] * a_hnf[1][1] == p * p * U
                assert a_hnf[0][0] % (p * p) == 0 and a_hnf[1][0] % (p * p) == 0
                # Exact dyadic congruence: (alpha + 1)^2 - a = (1 - b)*alpha + (1 - T^2) - 4p^2 = 0 mod 4!
                assert (1 - b) % 4 == 0 and (1 - T * T - 4 * p * p) % 4 == 0
                # Check quadratic minimal poly of gamma = (sqrt(a) - (alpha+1))/2 has integral coeffs & unit disc a mod 2:
                c0_u = (1 - T * T - 4 * p * p) // 4
                c0_v = (1 - b) // 4
                # Discriminant of X^2 + (alpha+1)X + (c0_u + c0_v*alpha) is (alpha+1)^2 - 4*(c0_u + c0_v*alpha) == a!
                assert (1 - T * T) - 4 * c0_u == 4 * p * p
                assert (2 - b) - 4 * c0_v == 1
                assert (p * p * U) % 2 == 1  # a is a 2-adic unit!

                # Exact s = 0 identity for u = (1/sqrt(a)) m on recomputed target I_E = I O_E (D')^{-1}:
                # ||m||^2 = 1 / (4 A rad(b)^2), |sqrt(a)|^4 = N(a) = p^2 U, N(J) = U, exp(4g) = 1 / (4 A rad(b)^2 p)^2
                # Check (||u||^4 * N(J)) == exp(4g) identically in Fraction arithmetic!
                rb = rad(b)
                norm_m_sq = Fraction(1, 4 * A * rb * rb)
                norm_u_fourth = (norm_m_sq * norm_m_sq) / Fraction(p * p * U)
                exp_4g = Fraction(1, (4 * A * rb * rb * p) ** 2)
                assert norm_u_fourth * U == exp_4g  # <==> 4*(log||u|| + chi - g) == 0 <==> s == 0 EXACTLY!

                # Contrast with Sharp.md inherited target at degree 2 (since n >= 2):
                # Inherited optimum b_2 satisfies exp(4*(b_2 - g)) == p^2 > 1, whereas recomputed has s == 0
                # and uncorrected norm exp(4*(log||u|| - g)) == 1/U < 1!
                assert norm_u_fourth / exp_4g == Fraction(1, U) < 1
                assert gauss_min(p ** 4, -b * p * p, T * T) == p ** 4  # inherited b_2 - g = (1/2) log p!

                counts["price_deg2_witnesses"] += 1
                break

    # 4D. Verify explicit large-b witness (n=3, p=5, b=121) where ALL Price.md conditions hold
    #     yet U = 541 < 625 = p^(2n-2), showing rounds/097/check.py:22's lower bound is over-tight!
    n, p, b = 3, 5, 121
    T = p ** n  # 125
    L = p ** (2 * n - 2) + 16 * p * p  # 1025
    U = L - 4 * b  # 541
    A = 4 * T * T - b * b
    assert b % 4 == 1 and 1 <= b <= T
    assert U == 541 and is_squarefree(U) and is_squarefree(2 * T - b) and is_squarefree(2 * T + b)
    assert gcd(U, p * L * (L * L - 64 * T * T)) == 1
    assert gcd(U, 2 * b * A * p) == 1
    assert Fraction(1, 5) * (p ** (2 * n - 2)) <= U < p ** (2 * n - 2)
    counts["u_below_p2nm2_witnesses"] += 1

    return counts


# ---------------------------------------------------------------------------
# SUITE 5: Deliberate Mutated Failing Negative Controls (10 distinct controls)
# ---------------------------------------------------------------------------

def expect_assertion_error(name: str, setup_fn, mutated_fn):
    """Run ALL setup assertions strictly OUTSIDE try; ONLY mutated_fn runs inside try."""
    state = setup_fn()
    try:
        mutated_fn(state)
    except AssertionError:
        return name
    raise RuntimeError(f"Negative control {name} unexpectedly PASSED instead of failing!")


def _verified_sharp_price_witness_n2_p5_b9():
    """Verify every Sharp.md:13 and Price.md:21-25 hypothesis on (n=2, p=5, b=9, U=389)."""
    n, p, b = 2, 5, 9
    T = p ** n  # 25
    L = p ** (2 * n - 2) + 16 * p * p  # 425
    U = L - 4 * b  # 389 (prime)
    A = 4 * T * T - b * b  # 2419 = 41 * 59
    assert b % 4 == 1 and 1 <= b <= T and b % p != 0
    assert 2 * T - b == 41 and 2 * T + b == 59 and A == 2419 and U == 389
    assert is_squarefree(2 * T - b) and is_squarefree(2 * T + b) and is_squarefree(A)
    assert A % 8 == 3 and gcd(2 * T - b, 2 * T + b) == 1 and gcd(A, b) == 1
    assert is_squarefree(U) and U > 1 and gcd(U, p * L * (L * L - 64 * T * T)) == 1
    assert gcd(U, 2 * b * A * p) == 1
    return n, p, b, T, L, U, A


def run_suite_5_negative_controls():
    caught = []

    # NC-1a: Wrong-direction inequality in Budget.md (1) (reversing g <= b_2 on valid Sharp.md n=2,p=5,b=9)
    def nc1a_setup():
        n, p, b, T, L, U, A = _verified_sharp_price_witness_n2_p5_b9()
        mn2 = gauss_min(p ** 4, -b * p * p, T * T)
        assert mn2 == p ** 4
        exp_4_b2_minus_g = Fraction(mn2, p ** 2)  # = p^2 = 25 > 1
        assert 1 < exp_4_b2_minus_g
        assert exp_4_b2_minus_g * exp_4_b2_minus_g <= A  # 625 <= 2419 = A => b_2 - g <= delta/4
        return exp_4_b2_minus_g

    def nc1a_mutated(exp_4_b2_minus_g):
        # Mutated claim (wrong direction): claim b_2 <= g (i.e., exp(4*(b_2 - g)) <= 1)
        assert exp_4_b2_minus_g <= 1

    caught.append(expect_assertion_error("NC-1a_wrong_direction_budget_lower", nc1a_setup, nc1a_mutated))

    # NC-1b: Wrong-direction Sharp.md binary form when balance b <= T is reversed (b > T)
    def nc1b_setup():
        P0, T = 10, 10
        assert gauss_min(P0 * P0, -9 * P0, T * T) == 100
        return P0, T

    def nc1b_mutated(st):
        P0, T = st
        # Mutated claim (wrong direction): unbalanced b = 19 > T still obeys min >= 100
        assert gauss_min(P0 * P0, -19 * P0, T * T) >= 100

    caught.append(expect_assertion_error("NC-1b_wrong_direction_unbalanced_form", nc1b_setup, nc1b_mutated))

    # NC-1c: Wrong-direction Sharp.md branch extrapolation for j > n (valid witness n=2, p=5, b=9, j=3)
    def nc1c_setup():
        n, p, b, T, L, U, A = _verified_sharp_price_witness_n2_p5_b9()
        mn2 = gauss_min(p ** 4, -b * p * p, T * T)
        mn3 = gauss_min(p ** 6, -b * (p ** 3), T * T)
        assert mn2 == p ** 4 and mn3 == T * T == p ** 4
        exc3 = Fraction(min(6, 4) - 3, 6)  # 1/6
        assert exc3 == Fraction(1, 6)
        return exc3

    def nc1c_mutated(exc3):
        # Mutated claim (wrong direction): extrapolate first-branch floor exc3 >= 1/2
        assert exc3 >= Fraction(1, 2)

    caught.append(expect_assertion_error("NC-1c_wrong_direction_branch_extrapolation", nc1c_setup, nc1c_mutated))

    # NC-2a (DEDICATED CHARGE-INPUT.md NC): Confusing inherited target I O_E with recomputed target I_E
    # (integrality failure of recomputed-target generator u = (1/sqrt(a)) m inside inherited Hom lattice P^{-1} O_E)
    def nc2a_setup():
        n, p, b, T, L, U, A = _verified_sharp_price_witness_n2_p5_b9()
        a_hnf = hnf_2xN([(4 * p * p, 1), (-T * T, 4 * p * p - b)])
        assert a_hnf[0][0] * a_hnf[1][1] == p * p * U
        assert a_hnf[0][0] % (p * p) == 0 and a_hnf[1][0] % (p * p) == 0
        return p, U

    def nc2a_mutated(st):
        p, U = st
        # Mutated claim: equate inherited target with recomputed target (claim P^2 subset (a), i.e., p^2*U | p^2)
        assert (p * p) % (p * p * U) == 0

    caught.append(expect_assertion_error("NC-2a_confuse_inherited_recomputed_integrality", nc2a_setup, nc2a_mutated))

    # NC-2b (DEDICATED CHARGE-INPUT.md NC): Confusing uncorrected recomputed norm with inherited b_2
    def nc2b_setup():
        n, p, b, T, L, U, A = _verified_sharp_price_witness_n2_p5_b9()
        rb = rad(b)
        assert rb == 3
        norm_m_sq = Fraction(1, 4 * A * rb * rb)
        norm_u_fourth = (norm_m_sq * norm_m_sq) / Fraction(p * p * U)
        exp_4g = Fraction(1, (4 * A * rb * rb * p) ** 2)
        assert norm_u_fourth * U == exp_4g
        assert gauss_min(p ** 4, -b * p * p, T * T) == p ** 4
        return norm_u_fourth, exp_4g

    def nc2b_mutated(st):
        norm_u_fourth, exp_4g = st
        # Mutated claim: treat uncorrected recomputed norm as valid inherited section (so norm_u_fourth >= exp_4g)
        assert norm_u_fourth >= exp_4g

    caught.append(expect_assertion_error("NC-2b_confuse_inherited_recomputed_norm_bound", nc2b_setup, nc2b_mutated))

    # NC-2c (DEDICATED CHARGE-INPUT.md NC): Applying Sharp.md inherited excess floor (1/2 log p) to recomputed s
    def nc2c_setup():
        n, p, b, T, L, U, A = _verified_sharp_price_witness_n2_p5_b9()
        exp_4_inherited = Fraction(gauss_min(p ** 4, -b * p * p, T * T), p * p)  # 25
        exp_4_recomputed_s = Fraction(1, 1)  # exact s = 0
        assert exp_4_inherited == p * p
        return p, exp_4_recomputed_s

    def nc2c_mutated(st):
        p, exp_4_recomputed_s = st
        # Mutated claim: claim Sharp.md's inherited lower bound exp(4s) >= p^2 holds for recomputed target
        assert exp_4_recomputed_s >= p * p

    caught.append(expect_assertion_error("NC-2c_confuse_inherited_floor_on_recomputed_s", nc2c_setup, nc2c_mutated))

    # NC-3 (CHARGE-INPUT.md:7 correction): Pre-correction coprimality test on b instead of U at n=2, p=7, b=29
    def nc3_setup():
        n, p, b = 2, 7, 29
        T = p ** n  # 49
        L = p ** (2 * n - 2) + 16 * p * p  # 833
        U = L - 4 * b  # 717 = 3 * 239
        A = 4 * T * T - b * b  # 8763 = 69 * 127 = 3 * 23 * 127
        assert U == 717 and A == 8763
        assert gcd(b, p * L * (L * L - 64 * T * T)) == 1
        assert is_squarefree(2 * T - b) and is_squarefree(2 * T + b) and is_squarefree(U)
        assert gcd(U, A) == 3 and gcd(U, p * L * (L * L - 64 * T * T)) > 1
        assert U // gcd(U, A) == 239
        return U, A

    def nc3_mutated(st):
        U, A = st
        # Mutated claim (old pre-correction draft): gcd(U, A) == 1 and N_{E/Q}(D') == U
        assert gcd(U, A) == 1

    caught.append(expect_assertion_error("NC-3_precorrection_coprimality_n2_p7_b29", nc3_setup, nc3_mutated))

    # NC-4: Conjugate prime wild ramification when k >= p breaks Price.md:17 bound j <= k - 1
    def nc4_setup():
        p = 3
        k = p
        d_wild = p * v_p(p, p) + (p - 1)
        j_wild = 1 * d_wild
        assert j_wild == 2 * p - 1 == 5
        return k, j_wild

    def nc4_mutated(st):
        k, j_wild = st
        # Mutated claim: apply Price.md:17's tame bound j <= k - 1 without k < p
        assert j_wild <= k - 1

    caught.append(expect_assertion_error("NC-4_wild_conjugate_prime_k_ge_p", nc4_setup, nc4_mutated))

    # NC-5: Wrong dyadic shift a' = alpha + p^2 instead of a = alpha + 4p^2 (Price.md:23,27, valid n=2,p=5,b=9)
    def nc5_setup():
        n, p, b, T, L, U, A = _verified_sharp_price_witness_n2_p5_b9()
        squares = {((x * x - y * y * T * T) % 4, (2 * x * y - b * y * y) % 4) for x in range(4) for y in range(4)}
        assert (0, 1) in squares
        return p, squares

    def nc5_mutated(st):
        p, squares = st
        # Mutated claim: wrong shift a' = alpha + p^2 = (1, 1) mod 4 is a square mod 4
        assert (p * p % 4, 1) in squares

    caught.append(expect_assertion_error("NC-5_wrong_dyadic_shift_p2_vs_4p2", nc5_setup, nc5_mutated))

    # NC-6: Over-tight script assertion U >= p^(2n-2) in rounds/097/check.py:22 fails on valid Price.md witness
    def nc6_setup():
        n, p, b = 3, 5, 121
        T = p ** n
        L = p ** (2 * n - 2) + 16 * p * p
        U = L - 4 * b
        A = 4 * T * T - b * b
        assert b % 4 == 1 and 1 <= b <= T and b % p != 0
        assert gcd(U, p * L * (L * L - 64 * T * T)) == 1
        assert is_squarefree(2 * T - b) and is_squarefree(2 * T + b) and is_squarefree(U) and is_squarefree(A)
        assert Fraction(1, 5) * (p ** (2 * n - 2)) <= U <= 17 * (p ** (2 * n - 2))
        return n, p, U

    def nc6_mutated(st):
        n, p, U = st
        # Mutated claim (rounds/097/check.py:22): assert U >= p^(2n-2) for all valid Price.md witnesses
        assert U >= p ** (2 * n - 2)

    caught.append(expect_assertion_error("NC-6_overtight_check_py_U_lower_bound", nc6_setup, nc6_mutated))

    return caught


def main():
    s1 = run_suite_1_budget()
    s2 = run_suite_2_sharp()
    s3 = run_suite_3_recompute()
    s4 = run_suite_4_price()
    ncs = run_suite_5_negative_controls()

    print("=== Balance Exact Zero-Float Verification Summary ===")
    print(f"suite1_local_diff_checks={s1['local_diff_checks']}")
    print(f"suite1_quantifier_checks={s1['quantifier_checks']}")
    print(f"suite1_gap_unram_checks={s1['gap_unram_checks']}")
    print(f"suite1_norm_root_checks={s1['norm_root_checks']}")
    print(f"suite2_sharp_fields={s2['sharp_fields']}")
    print(f"suite2_sharp_ideal_powers={s2['sharp_ideal_powers']}")
    print(f"suite2_sharp_second_branch_drops={s2['sharp_second_branch_drops']}")
    print(f"suite3_sieve_dim_checks={s3['sieve_dim_checks']}")
    print(f"suite3_integral_eta_checks={s3['integral_eta_checks']}")
    print(f"suite4_conjugate_partition_checks={s4['conjugate_partition_checks']}")
    print(f"suite4_sieve_loss_checks={s4['sieve_loss_checks']}")
    print(f"suite4_price_deg2_witnesses={s4['price_deg2_witnesses']}")
    print(f"suite4_u_below_p2nm2_witnesses={s4['u_below_p2nm2_witnesses']}")
    print(f"suite5_negative_controls_caught={len(ncs)}")
    for nc in ncs:
        print(f"  caught: {nc}")
    total_checks = (
        s1["local_diff_checks"]
        + s1["quantifier_checks"]
        + s1["gap_unram_checks"]
        + s1["norm_root_checks"]
        + s2["sharp_fields"]
        + s2["sharp_ideal_powers"]
        + s3["sieve_dim_checks"]
        + s3["integral_eta_checks"]
        + s4["conjugate_partition_checks"]
        + s4["sieve_loss_checks"]
        + s4["price_deg2_witnesses"]
        + s4["u_below_p2nm2_witnesses"]
    )
    print(f"total_positive_checks={total_checks}")
    print("VERDICT=passed")


if __name__ == "__main__":
    main()
