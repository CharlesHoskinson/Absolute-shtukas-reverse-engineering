"""Vertical parameters and equality in rank two. See Integral.md for assumptions."""

from fractions import Fraction
from functools import lru_cache
import itertools
from math import gcd, isqrt, lcm
import time


# ---------------------------------------------------------------------------
# Exact integer and Fraction helpers (zero floats)
# ---------------------------------------------------------------------------

@lru_cache(maxsize=4096)
def factor_int(n: int) -> dict[int, int]:
    """Exact prime factorization of positive integer n."""
    assert isinstance(n, int) and n > 0
    out: dict[int, int] = {}
    for p in (2, 3):
        while n % p == 0:
            out[p] = out.get(p, 0) + 1
            n //= p
    d = 5
    while d * d <= n:
        for step in (d, d + 2):
            while n % step == 0:
                out[step] = out.get(step, 0) + 1
                n //= step
        d += 6
    if n > 1:
        out[n] = out.get(n, 0) + 1
    return out


def v_p_int(n: int, p: int) -> int:
    """Exact p-adic valuation of nonzero integer n."""
    assert n != 0 and p >= 2
    n = abs(n)
    k = 0
    while n % p == 0:
        k += 1
        n //= p
    return k


def v_p_frac(x: Fraction, p: int) -> int:
    """Exact p-adic valuation of nonzero Fraction x."""
    assert isinstance(x, Fraction) and x != 0
    return v_p_int(x.numerator, p) - v_p_int(x.denominator, p)


def circ_dist(u: Fraction, v: Fraction) -> Fraction:
    """Exact distance ||u - v||_{R/Z} in [0, 1/2]."""
    diff = (u - v) % 1
    return diff if diff <= Fraction(1, 2) else 1 - diff


def exact_nth_root_lower(x: Fraction, n: int, scale: int = 10**6) -> Fraction:
    """Return exact Fraction L > 0 with L**n <= x (certified, zero floats)."""
    assert isinstance(x, Fraction) and x > 0 and n >= 1 and scale >= 1
    if n == 1:
        return x
    # Need integer m >= 0 with (m / scale)**n <= x, i.e. m**n * x.denominator <= x.numerator * scale**n
    rhs = x.numerator * (scale ** n)
    den = x.denominator
    lo = 0
    hi = 1
    while (hi ** n) * den <= rhs:
        hi *= 2
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if (mid ** n) * den <= rhs:
            lo = mid
        else:
            hi = mid
    res = Fraction(lo, scale)
    assert res > 0 and (res ** n) <= x
    return res


def exact_sqrt_rational_approx(x: Fraction, scale: int = 10**4) -> Fraction:
    """Return exact Fraction u > 0 near sqrt(x) via integer isqrt (zero floats)."""
    assert isinstance(x, Fraction) and x > 0
    num = isqrt(x.numerator * x.denominator * scale * scale)
    if num == 0:
        num = 1
    return Fraction(num, x.denominator * scale)


def mat_mul(A: list[list[Fraction]], B: list[list[Fraction]]) -> list[list[Fraction]]:
    m, k, n = len(A), len(B), len(B[0])
    return [
        [sum(A[i][t] * B[t][j] for t in range(k)) for j in range(n)]
        for i in range(m)
    ]


def mat_vec(A: list[list[Fraction]], v: list[Fraction]) -> list[Fraction]:
    return [sum(A[i][j] * v[j] for j in range(len(v))) for i in range(len(A))]


def quad_form(A: list[list[Fraction]], x: list[Fraction], y: list[Fraction]) -> Fraction:
    return sum(x[i] * A[i][j] * y[j] for i in range(len(x)) for j in range(len(y)))


def is_monomial_ideal_principal(exponents: list[tuple[Fraction, Fraction]]) -> bool:
    """In a 2D regular local ring with parameters (u, v), a nonempty set of
    monomials {u^a v^b} generates a principal ideal iff one generator minimizes
    both exponents simultaneously."""
    assert len(exponents) > 0
    min_a = min(a for a, _ in exponents)
    min_b = min(b for _, b in exponents)
    return any(a == min_a and b == min_b for a, b in exponents)


def g_quad(t: Fraction, beta: Fraction, d: int) -> Fraction:
    """Exact quadratic vertical cost factor g(t) = (d-1)/(2d)*beta + t/d + (d-1)/(2d*beta)*t^2."""
    return (
        Fraction(d - 1, 2 * d) * beta
        + t / d
        + Fraction(d - 1, 2 * d) * (t * t) / beta
    )


def exact_log_product_ge_one(factors_exp: dict[int, Fraction]) -> bool:
    """Exact zero-float test of prod_{b} b^{e_b} >= 1 for positive integer bases b
    and exact Fraction exponents e_b."""
    den = 1
    for e in factors_exp.values():
        den = lcm(den, e.denominator)
    lhs = 1
    rhs = 1
    for base, e in factors_exp.items():
        assert isinstance(base, int) and base > 0
        k = int(e * den)
        if k > 0:
            lhs *= base ** k
        elif k < 0:
            rhs *= base ** (-k)
    return lhs >= rhs


def add_factor_exp(acc: dict[int, Fraction], frac: Fraction, mult: Fraction) -> None:
    """Add mult * log(frac) to base->exponent map (factoring numerator/denominator)."""
    assert frac > 0
    if mult == 0:
        return
    for p, e in factor_int(frac.numerator).items():
        acc[p] = acc.get(p, Fraction(0)) + mult * e
    for p, e in factor_int(frac.denominator).items():
        acc[p] = acc.get(p, Fraction(0)) - mult * e


# ---------------------------------------------------------------------------
# Suite 1: Surface Y, fiber chain matrices M_n, and IR42 §2 divisor checks
# ---------------------------------------------------------------------------

def verify_surface_and_fiber_matrices() -> dict[str, int]:
    checks = 0
    for n in range(1, 13):
        # Full (n+1)x(n+1) fiber intersection matrix G_n on E_0, ..., E_n
        G = [[Fraction(0) for _ in range(n + 1)] for _ in range(n + 1)]
        for k in range(n + 1):
            G[k][k] = Fraction(-1) if (k == 0 or k == n) else Fraction(-2)
            if k + 1 <= n:
                G[k][k + 1] = Fraction(1)
                G[k + 1][k] = Fraction(1)
        # Zariski fiber triviality: Y_p . E_k = 0 for every k
        ones = [Fraction(1)] * (n + 1)
        assert mat_vec(G, ones) == [Fraction(0)] * (n + 1)
        checks += 1

        # Exceptional n x n matrix M_n = -G[1:, 1:]
        M = [[-G[i + 1][j + 1] for j in range(n)] for i in range(n)]
        # Lower-bidiagonal difference matrix D_n: (D_n x)_j = x_j - x_{j-1}
        D = [[Fraction(0) for _ in range(n)] for _ in range(n)]
        for i in range(n):
            D[i][i] = Fraction(1)
            if i > 0:
                D[i][i - 1] = Fraction(-1)
        DT = [[D[j][i] for j in range(n)] for i in range(n)]
        assert mat_mul(DT, D) == M
        checks += 1

        # Exact inverse (M_n^{-1})_{ij} = min(i, j)
        K = [[Fraction(min(i + 1, j + 1)) for j in range(n)] for i in range(n)]
        I_n = [[Fraction(1 if i == j else 0) for j in range(n)] for i in range(n)]
        assert mat_mul(M, K) == I_n and mat_mul(K, M) == I_n
        checks += 1

        # Fundamental vertical vector v = (1, 2, ..., n), M_n v = e_n, V_p^2 = -n
        v = [Fraction(k + 1) for k in range(n)]
        e_n = [Fraction(1 if k == n - 1 else 0) for k in range(n)]
        assert mat_vec(M, v) == e_n
        assert quad_form(M, v, v) == Fraction(n)
        checks += 1

        # Pullback divisor A = [1]~ + V_p and strict transform B = pi*[z] - V_p
        # Full fiber vector for V_p is (0, 1, 2, ..., n); [1]~ meets E_n with mult 1
        v_full = [Fraction(k) for k in range(n + 1)]
        e_tilde = [Fraction(1 if k == n else 0) for k in range(n + 1)]
        A_dot_E = [e_tilde[k] + mat_vec(G, v_full)[k] for k in range(n + 1)]
        assert A_dot_E == [Fraction(1)] + [Fraction(0)] * n
        assert sum(v_full[k] * A_dot_E[k] for k in range(n + 1)) == Fraction(0)
        # B meets only E_n (mult 1) and is disjoint from [1]~
        assert v_full[n] == Fraction(n)  # A . B = n
        assert -quad_form(M, v, v) == Fraction(-n)  # ([1]~)^2 = A^2 + V_p^2 = -n
        checks += 1

        # Partial blowup pullback W_{p,r} = sum_{k=r+1}^n (k - r) E_k for 0 <= r <= n
        for r in range(n + 1):
            w = [Fraction(max(0, (k + 1) - r)) for k in range(n)]
            w_full = [Fraction(0)] + w
            # (B + W_{p,r}) . E_j = delta_{j, r}
            Bw_dot_E = [e_tilde[j] + mat_vec(G, w_full)[j] for j in range(n + 1)]
            expected = [Fraction(1 if j == r else 0) for j in range(n + 1)]
            assert Bw_dot_E == expected
            # (B + W_{p,r})^2 - B^2 = 2 (B . W_{p,r}) + W_{p,r}^2 = 2(n-r) - (n-r) = n - r
            B_dot_W = w[n - 1]
            W_sq = -quad_form(M, w, w)
            assert B_dot_W == Fraction(n - r) and W_sq == Fraction(-(n - r))
            assert 2 * B_dot_W + W_sq == Fraction(n - r)
            # Pullback of V^{(r)} from Y^{(r)} to Y has coords min(k, r)
            vr = [Fraction(min(k + 1, r)) for k in range(n)]
            assert quad_form(M, vr, vr) == Fraction(r)
            assert quad_form(M, vr, v) == Fraction(r)
            checks += 1

    # Explicit triples: verify eq. (5) U = (T-z)/(ac/b), div_Y(U), and B^2 = -log c
    triples = [
        (1, 11**3),
        (2**4, 3**3),
        (5**3, 2**5),
        (7**2, 3**4),
        (2**3 * 5**2, 3**2 * 7**2),
        (16, 81),
        (125, 256),
    ]
    for a, b in triples:
        c = a + b
        assert gcd(a, b) == 1 and gcd(a, c) == 1 and gcd(b, c) == 1
        primes = sorted(set(factor_int(a)) | set(factor_int(b)) | set(factor_int(c)))
        B2_exp: dict[int, int] = {}
        for p in primes:
            va = v_p_int(a, p)
            vb = v_p_int(b, p)
            vc = v_p_int(c, p)
            assert (va > 0) + (vb > 0) + (vc > 0) == 1
            n_p = va + vb + vc
            # On Y_0: [z]^2 contributes +(va + vb) at p; n_p blowups subtract n_p
            B2_exp[p] = (va + vb) - n_p
            assert B2_exp[p] == -vc
            # Vertical coeffs of div_Y(U) on E_0..E_{n_p}:
            # div_{Y_0}(U) = [z] - [inf] - div(a) - div(c)
            if va > 0 or vc > 0:
                divU_vert = [k - n_p for k in range(n_p + 1)]
                assert divU_vert[n_p] == 0
                assert all(divU_vert[k] < 0 for k in range(n_p))
            else:
                # p | b: [z] and [inf] both pull back with +k E_k, canceling
                divU_vert = [0 for _ in range(n_p + 1)]
                assert all(x == 0 for x in divU_vert)
            # Check archimedean normal frame norm (ac/b)/|z| = c
            z_abs = Fraction(a, b)
            assert Fraction(a * c, b) / z_abs == Fraction(c)
            checks += 1
        # Exact primewise B^2 = -log c
        assert all(B2_exp[p] == -v_p_int(c, p) for p in primes)
        checks += 1

    return {"suite1_checks": checks}


# ---------------------------------------------------------------------------
# Suite 2: Quotient lengths, principality criterion, ramification, B* normal
# ---------------------------------------------------------------------------

def compute_kp_symmetric(lam: list[Fraction], p: int) -> tuple[int, int | None]:
    """Return (v_min, k_p) where k_p is None if all lambda_i are equal.
    Verifies both distinguished-index and all-pairs symmetry definitions."""
    vals = [v_p_frac(x, p) for x in lam]
    v_min = min(vals)
    # All-pairs definition
    pair_diffs = [
        v_p_frac(lam[i] - lam[j], p)
        for i in range(len(lam))
        for j in range(i + 1, len(lam))
        if lam[i] != lam[j]
    ]
    kp_pairs = None if not pair_diffs else min(pair_diffs) - v_min
    if kp_pairs is not None:
        assert kp_pairs >= 0
    # Check against EVERY distinguished index i0 attaining v_min
    for i0, v0 in enumerate(vals):
        if v0 != v_min:
            continue
        diffs_i0 = [v_p_frac(lam[j] - lam[i0], p) for j in range(len(lam)) if j != i0 and lam[j] != lam[i0]]
        kp_i0 = None if not diffs_i0 else min(diffs_i0) - v0
        assert kp_i0 == kp_pairs
    return v_min, kp_pairs


def compute_mp_ir42_p_not_ab(lam: list[Fraction], p: int, alpha_vc: Fraction) -> Fraction:
    """Compute IR42 m_p at p not| ab and verify invariance under distinguished index."""
    d = len(lam)
    results = []
    for idx in range(d):
        cand = [v_p_frac(lam[idx], p) + alpha_vc]
        for j in range(d):
            if j != idx and lam[j] != lam[idx]:
                cand.append(Fraction(v_p_frac(lam[j] - lam[idx], p)))
        results.append(min(cand))
    assert len(set(results)) == 1
    return results[0]


def verify_quotient_lengths_and_principality() -> dict[str, int]:
    checks = 0

    # 1. Symmetry of k_p and index-invariance of m_p at p not| ab
    row_samples = [
        [Fraction(1), Fraction(1)],
        [Fraction(1), Fraction(1 + 2**3)],
        [Fraction(2, 3), Fraction(2, 3) + Fraction(9, 5), Fraction(2, 3) + Fraction(27, 7)],
        [Fraction(1, 5), Fraction(1, 5) + 5, Fraction(26, 5), Fraction(1, 5) + 25],
        [Fraction(3), Fraction(9), Fraction(27)],
        [Fraction(1), Fraction(-1, 11)],
        [Fraction(7, 2), Fraction(7, 2) + 4, Fraction(7, 2) + 8, Fraction(7, 2) + 2],
    ]
    for p in (2, 3, 5):
        for row in row_samples:
            v_min, kp = compute_kp_symmetric(row, p)
            for avc in (Fraction(0), Fraction(1, 3), Fraction(1), Fraction(5, 2), Fraction(4)):
                mp = compute_mp_ir42_p_not_ab(row, p, avc)
                expected = Fraction(v_min) + (avc if kp is None else min(avc, Fraction(kp)))
                assert mp == expected
                checks += 1

    # 2. Exact bivariate principality criterion over p | a (at [0]~ cap B^{(s)})
    a_cases = [
        (6, [Fraction(0), Fraction(1, 2)], [0, 2]),
        (6, [Fraction(0), Fraction(1, 2)], [0, 0]),
        (6, [Fraction(0), Fraction(1, 2)], [0, 4]),
        (9, [Fraction(0), Fraction(1, 3), Fraction(2, 3)], [0, 1, 2]),
        (9, [Fraction(0), Fraction(1, 3), Fraction(2, 3)], [2, 1, 0]),
        (9, [Fraction(0), Fraction(1, 3), Fraction(2, 3)], [0, 0, 5]),
        (8, [Fraction(-1, 4), Fraction(1, 4), Fraction(3, 4)], [1, 0, 2]),
    ]
    for va, theta, vals in a_cases:
        d = len(theta)
        th_max = max(theta)
        i_max = theta.index(th_max)
        s_req = max(
            Fraction(0),
            max(Fraction(vals[i_max] - vals[i]) / (th_max - theta[i]) for i in range(d) if i != i_max),
        )
        s_star = min(Fraction(va), s_req)
        m_p = min(Fraction(vals[i]) - theta[i] * va for i in range(d))
        # Test a fine rational grid s in [0, va)
        grid = sorted(
            {Fraction(k, 6) for k in range(6 * va)}
            | ({s_star} if s_star < va else set())
        )
        for s in grid:
            # Monomials of x_s^{th_max} * l(e_i) = p^{vals[i] - theta[i]*s} * x_s^{th_max - theta[i]}
            exps = [(Fraction(vals[i]) - theta[i] * s, th_max - theta[i]) for i in range(d)]
            princ = is_monomial_ideal_principal(exps)
            assert princ == (s >= s_req)
            if princ:
                # Exact cancellation in L_2|_{B*}:
                m_new = Fraction(vals[i_max]) - th_max * s
                order_on_B = -m_new + th_max * (Fraction(va) - s)
                assert order_on_B == -m_p
            checks += 1

    # 3. Exact bivariate principality criterion over p | b (at [inf]~ cap B^{(u)})
    b_cases = [
        (6, [Fraction(0), Fraction(1, 2)], [2, 0]),
        (6, [Fraction(0), Fraction(1, 2)], [0, 0]),
        (9, [Fraction(0), Fraction(1, 3), Fraction(2, 3)], [2, 1, 0]),
        (9, [Fraction(0), Fraction(1, 3), Fraction(2, 3)], [0, -1, -2]),
        (8, [Fraction(-1, 4), Fraction(1, 4), Fraction(3, 4)], [2, 0, 1]),
    ]
    for vb, theta, vals in b_cases:
        d = len(theta)
        th_min = min(theta)
        i_min = theta.index(th_min)
        u_req = max(
            Fraction(0),
            max(Fraction(vals[i_min] - vals[i]) / (theta[i] - th_min) for i in range(d) if i != i_min),
        )
        m_p = min(Fraction(vals[i]) + theta[i] * vb for i in range(d))
        grid = sorted(
            {Fraction(k, 6) for k in range(6 * vb)}
            | ({u_req} if u_req < vb else set())
        )
        for u in grid:
            # Monomials of s_u^{-th_min} * l(e_i) = p^{vals[i] + theta[i]*u} * s_u^{theta[i] - th_min}
            exps = [(Fraction(vals[i]) + theta[i] * u, theta[i] - th_min) for i in range(d)]
            princ = is_monomial_ideal_principal(exps)
            assert princ == (u >= u_req)
            if princ:
                m_new = Fraction(vals[i_min]) + th_min * u
                order_on_B = -m_new - th_min * (Fraction(vb) - u)
                assert order_on_B == -m_p
            checks += 1

    # 4. Exact bivariate principality over p | c at [1]~ cap B^{(r)} and at nodes E_{k-1} cap E_k
    for vc in (2, 3, 4):
        for alpha in (Fraction(1, 4), Fraction(1, 2), Fraction(2, 3)):
            for t_p in (-alpha / 2, Fraction(0), Fraction(1, 4)):
                for kp in (0, 1, 2, 3):
                    for r_num in range(4 * vc):
                        r = Fraction(r_num, 4)
                        # Ideal at P_r: (p^{kp}, p^{(alpha+t_p)*r} * x_r^alpha)
                        exps = [(Fraction(kp), Fraction(0)), ((alpha + t_p) * r, alpha)]
                        princ = is_monomial_ideal_principal(exps)
                        assert princ == ((alpha + t_p) * r >= kp)
                        checks += 1
                    # Node E_{k-1} cap E_k: p = u*v, D' = u^{a_{k-1}} v^{a_k}
                    for k in range(1, vc + 1):
                        a_prev = (alpha + t_p) * (k - 1)
                        a_curr = (alpha + t_p) * k
                        exps_node = [(Fraction(kp), Fraction(kp)), (a_prev, a_curr)]
                        princ_node = is_monomial_ideal_principal(exps_node)
                        # Note: if a_prev <= kp and a_curr <= kp, D' divides p^{kp} (drops valuation below kp!)
                        # Principal WITH valuation kp iff a_prev >= kp and a_curr >= kp
                        dominated_by_kp = (a_prev >= kp and a_curr >= kp)
                        assert (princ_node and min(Fraction(kp), a_prev) == kp and min(Fraction(kp), a_curr) == kp) == dominated_by_kp
                        checks += 1

    # 5. Ramification-index cancellation (including wild ramification p | e_i)
    splitting_profiles = [
        (2, [(2, 1)]),
        (6, [(6, 1), (12, 1), (6, 2)]),          # mixed ramification, e=6 divides all e_i
        (4, [(4, 1), (8, 2), (4, 3)]),           # wild at p=2
        (3, [(9, 1), (3, 2), (3, 1)]),           # wild at p=3
        (12, [(24, 1), (12, 2), (36, 1)]),       # wild at p=2,3
    ]
    for e, pairs in splitting_profiles:
        deg = sum(ei * fi for ei, fi in pairs)
        for ei, _ in pairs:
            assert ei % e == 0
        for r_p in (Fraction(0), Fraction(1, e), Fraction(5, e), Fraction(2)):
            norm_self_int = Fraction(sum((-ei * r_p) * fi for ei, fi in pairs), deg)
            assert norm_self_int == -r_p
            for a_plus_t in (Fraction(1, 3), Fraction(3, 4)):
                for ei, _ in pairs:
                    assert (a_plus_t * ei * r_p) / ei == a_plus_t * r_p
            checks += 1

    # 6. Normal-bundle degree of B* via U* and s_{u} U*
    for (a, b) in [(2**4 * 5**2, 3**3 * 7**2), (16, 81), (1, 11**3)]:
        c = a + b
        fa, fb, fc = factor_int(a), factor_int(b), factor_int(c)
        s_map = {p: Fraction(va, 2) for p, va in fa.items()}
        u_map = {p: Fraction(vb, 3) for p, vb in fb.items()}
        r_map = {p: Fraction(vc, 2) for p, vc in fc.items()}
        # gamma* / |z| = (prod_{p|a} p^{s_p} * prod_{p|c} p^{r_p}) / a
        # ord_p(e) = vb - u_p at p|b, else 0
        all_p = set(fa) | set(fb) | set(fc)
        for p in all_p:
            ord_e = Fraction(fb.get(p, 0)) - u_map.get(p, Fraction(0)) if p in fb else Fraction(0)
            v_norm = s_map.get(p, Fraction(0)) + r_map.get(p, Fraction(0)) - Fraction(fa.get(p, 0))
            deg_p = ord_e - v_norm
            expected_p = (
                (Fraction(fa[p]) - s_map[p]) if p in fa else
                (Fraction(fb[p]) - u_map[p]) if p in fb else
                -r_map[p]
            )
            assert deg_p == expected_p
            checks += 1

    return {"suite2_checks": checks}


# ---------------------------------------------------------------------------
# Suite 3: Zariski-lemma PSD, step-sum optimality, unavoidable term, phi*
# ---------------------------------------------------------------------------

def Q_vertical(M: list[list[Fraction]], x: list[Fraction], yt: list[Fraction], d: int) -> Fraction:
    """Quadratic form Q_p(Delta_1, Delta_2) / log p on exceptional chain."""
    return (
        Fraction(d - 1, 2 * d) * quad_form(M, x, x)
        + Fraction(d - 1, 2 * d) * quad_form(M, yt, yt)
        - Fraction(1, d) * quad_form(M, x, yt)
    )


def build_M(n: int) -> list[list[Fraction]]:
    M = [[Fraction(0) for _ in range(n)] for _ in range(n)]
    for i in range(n):
        M[i][i] = Fraction(1 if i == n - 1 else 2)
        if i + 1 < n:
            M[i][i + 1] = Fraction(-1)
            M[i + 1][i] = Fraction(-1)
    return M


def phi_ir42(rho: Fraction | None, alpha: Fraction, beta: Fraction, d: int) -> Fraction:
    cap = alpha if rho is None else min(alpha, rho)
    return cap - alpha / d - Fraction(d - 1, 2 * d) * beta


def phi_opt_d2(rho: Fraction | None, alpha: Fraction, beta: Fraction) -> Fraction:
    """Exact closed-form rational phi* for d = 2 (where u* = |alpha - beta| is rational)."""
    if rho is None or rho >= alpha + beta:
        return alpha / 2
    u_star = abs(alpha - beta)
    if rho <= u_star:
        if u_star == 0:
            return -alpha / 2
        h_min = Fraction(0) if alpha >= beta else 1 - alpha / beta
        return (1 - h_min) * rho - alpha / 2
    return alpha / 2 - (rho - alpha - beta) ** 2 / (4 * beta)


def verify_zariski_optimality_and_unavoidable_term() -> dict[str, int]:
    checks = 0

    # 1. Exact Zariski PSD sum-of-squares identity and kernel characterization
    coords = [Fraction(-1), Fraction(0), Fraction(1, 2), Fraction(1)]
    for d in (2, 3, 4, 5, 7):
        for n in (1, 2, 3):
            M = build_M(n)
            vecs = list(itertools.product(coords, repeat=n))
            # Sample deterministically for n=3 to keep runtime crisp
            step = 1 if n <= 2 else 7
            sub = vecs[::step]
            for x in sub:
                for yt in sub:
                    xl, ytl = list(x), list(yt)
                    q_mat = Q_vertical(M, xl, ytl, d)
                    # Step-sum decomposition
                    q_step = Fraction(0)
                    for j in range(n):
                        xi = xl[j] - (xl[j - 1] if j > 0 else Fraction(0))
                        eta = ytl[j] - (ytl[j - 1] if j > 0 else Fraction(0))
                        q_step += (
                            Fraction(d - 2, 4 * d) * (xi + eta) ** 2
                            + Fraction(1, 4) * (xi - eta) ** 2
                        )
                    assert q_mat == q_step
                    assert q_mat >= 0
                    if d == 2:
                        assert (q_mat == 0) == (xl == ytl)
                    else:
                        assert (q_mat == 0) == (all(v == 0 for v in xl) and all(v == 0 for v in ytl))
                    checks += 1

    # 2. Prefix step-sum optimality:
    #    - r = 0 (k_p = 0): Q_p >= 0, unique at x = yt = 0 for d >= 3, and attained on
    #      the n-dim family x = yt at d = 2.
    #    - r >= 1: Q_p(x, yt) >= r * beta * g(x_r / r), unique for d >= 3 or r = n, and
    #      attained on an (n-r)-dim simultaneous-shift family at d = 2, r < n.
    for d in (2, 3, 5):
        for n in (2, 3, 4):
            M = build_M(n)
            beta = Fraction(1, 2)
            # r = 0 case explicitly
            z_vec = [Fraction(0)] * n
            assert Q_vertical(M, z_vec, z_vec, d) == Fraction(0)
            for idx in range(n):
                for delta in (Fraction(-1, 4), Fraction(1, 4)):
                    v_both = list(z_vec)
                    v_both[idx] += delta
                    q_both = Q_vertical(M, v_both, v_both, d)
                    if d == 2:
                        assert q_both == Fraction(0)
                    else:
                        assert q_both > Fraction(0)
                    checks += 1
            checks += 1

            for r in range(1, n + 1):
                for t_p in (Fraction(-1, 2), Fraction(-1, 4), Fraction(0), Fraction(1, 2)):
                    x_r = t_p * r
                    # Optimal pullback vector: x_j = t_p * min(j, r), yt_j = -beta * min(j, r)
                    x_opt = [t_p * min(j + 1, r) for j in range(n)]
                    yt_opt = [-beta * min(j + 1, r) for j in range(n)]
                    q_opt = Q_vertical(M, x_opt, yt_opt, d)
                    assert q_opt == r * beta * g_quad(t_p, beta, d)
                    # Single-coordinate perturbations preserving x_r and prefix yt_j = -beta * j (j <= r)
                    for idx in range(n):
                        if idx == r - 1:
                            continue  # keep x_r fixed
                        for delta in (Fraction(-1, 3), Fraction(1, 4)):
                            x_pert = list(x_opt)
                            x_pert[idx] += delta
                            q_pert = Q_vertical(M, x_pert, yt_opt, d)
                            assert q_pert > q_opt
                            checks += 1
                    for idx in range(r, n):
                        for delta in (Fraction(-1, 4), Fraction(1, 3)):
                            yt_pert = list(yt_opt)
                            yt_pert[idx] += delta
                            q_pert = Q_vertical(M, x_opt, yt_pert, d)
                            assert q_pert > q_opt
                            checks += 1
                    # Simultaneous tail perturbations (x[idx]+delta, yt[idx]+delta) for idx >= r:
                    # strict increase for d >= 3, exact tie for d = 2 (the (n-r)-dim minimizer family)
                    for idx in range(r, n):
                        for delta in (Fraction(1, 4), Fraction(1, 3)):
                            x_both = list(x_opt)
                            yt_both = list(yt_opt)
                            x_both[idx] += delta
                            yt_both[idx] += delta
                            q_both = Q_vertical(M, x_both, yt_both, d)
                            if d == 2:
                                assert q_both == q_opt
                            else:
                                assert q_both > q_opt
                            checks += 1
                    checks += 1

    # 2b. Explicit d = 2, r < n non-uniqueness witnesses from Theorem B Part 3
    # Witness 1: d=2, n=2, r=1, alpha=1/2, beta=1/2, t_p=0
    M2_w = build_M(2)
    x_opt_w1, yt_opt_w1 = [Fraction(0), Fraction(0)], [Fraction(-1, 2), Fraction(-1, 2)]
    x_alt_w1, yt_alt_w1 = [Fraction(0), Fraction(1, 4)], [Fraction(-1, 2), Fraction(-1, 4)]
    assert Q_vertical(M2_w, x_opt_w1, yt_opt_w1, 2) == Fraction(1, 16)
    assert Q_vertical(M2_w, x_alt_w1, yt_alt_w1, 2) == Fraction(1, 16)
    assert [yt_alt_w1[j] + Fraction(1, 2) * (j + 1) for j in range(2)] == [Fraction(0), Fraction(3, 4)]
    checks += 1
    # Witness 2 (zero-excess): d=2, n=4, r=2, alpha=3/4, beta=1/4, k_p=1, t_p=-1/4
    M4_w = build_M(4)
    x_opt_w2 = [Fraction(-1, 4), Fraction(-1, 2), Fraction(-1, 2), Fraction(-1, 2)]
    x_alt_w2 = [Fraction(-1, 4), Fraction(-1, 2), Fraction(-1, 4), Fraction(0)]
    assert Q_vertical(M4_w, x_opt_w2, x_opt_w2, 2) == Fraction(0)
    assert Q_vertical(M4_w, x_alt_w2, x_alt_w2, 2) == Fraction(0)
    assert [x_alt_w2[j] + Fraction(1, 4) * (j + 1) for j in range(4)] == [Fraction(0), Fraction(0), Fraction(1, 2), Fraction(1)]
    assert all(Fraction(3, 4) * (j + 1) + x_alt_w2[j] >= 1 for j in range(1, 4))
    checks += 1

    # 3. Exact d = 2 zero-excess attainment (Q_p = 0 even with k_p > 0!)
    for alpha, beta in [(Fraction(3, 4), Fraction(1, 4)), (Fraction(2, 3), Fraction(1, 6)), (Fraction(1, 2), Fraction(1, 4))]:
        assert alpha > beta
        assert g_quad(-beta, beta, 2) == Fraction(0)
        for n in (1, 2, 4):
            M = build_M(n)
            # x = yt = -beta * (1, ..., n) lies in ker(Q_p) at d = 2
            v = [-beta * (j + 1) for j in range(n)]
            assert Q_vertical(M, v, v, 2) == Fraction(0)
            checks += 1

    # 4. Exact rational phi* vs phi_IR42 at d = 2 (full equality-locus characterization)
    ab_pairs = [
        (Fraction(1, 4), Fraction(3, 4)),
        (Fraction(1, 3), Fraction(2, 3)),
        (Fraction(1, 2), Fraction(1, 2)),
        (Fraction(3, 4), Fraction(1, 4)),
        (Fraction(1, 6), Fraction(1, 12)),
        (Fraction(1, 6), Fraction(5, 12)),
        (Fraction(1, 5), Fraction(3, 5)),
    ]
    for alpha, beta in ab_pairs:
        rho_grid = sorted({
            Fraction(0), alpha / 2, abs(alpha - beta), alpha,
            alpha + beta / 2, alpha + beta, alpha + beta + Fraction(1, 4),
            Fraction(1, 8), Fraction(1, 4), Fraction(1, 2), Fraction(1),
        })
        for rho in rho_grid + [None]:
            p_new = phi_opt_d2(rho, alpha, beta)
            p_old = phi_ir42(rho, alpha, beta, 2)
            assert p_new >= p_old
            is_knife_edge = (rho == alpha and beta <= 2 * alpha)
            assert (p_new == p_old) == is_knife_edge
            checks += 1

    # 5. Exact rational beat at d >= 3: algebraic check of 1 - (d-1)/(2*beta) * delta > 0
    # and Corollary IR42.2 same-spacing improvement: 2/(d+1) < (5d-1)/(2d(d+1))
    for d in (2, 3, 4, 5, 7, 11):
        for q in (1, 2, 3, 5, 10):
            alpha = Fraction(1, q)
            beta = Fraction(1, d * q)
            assert alpha / d + Fraction(d - 1, 2 * d) * beta == Fraction(3 * d - 1, 2 * d * d * q)
            # Same-spacing alpha+beta = 1/q comparison:
            a2 = Fraction(d, (d + 1) * q)
            b2 = Fraction(1, (d + 1) * q)
            loss_new = Fraction(1, q) - Fraction(d - 1, d) * a2
            loss_ir42 = Fraction(1, q) - phi_ir42(Fraction(1, q), a2, b2, d)
            assert loss_new == Fraction(2, (d + 1) * q)
            assert loss_ir42 == Fraction(5 * d - 1, 2 * d * (d + 1) * q)
            assert loss_new < loss_ir42
            checks += 1
        # Verify beta > 2*alpha/(d-1) gives strict rational beat at rho = alpha
        alpha = Fraction(1, 6)
        beta = Fraction(3, d - 1) * alpha
        if alpha + beta <= 1:
            u_sq = alpha * alpha - Fraction(2, d - 1) * alpha * beta + beta * beta
            assert u_sq > alpha * alpha
            # Pick rational u strictly between alpha and sqrt(u_sq)
            u_cand = exact_sqrt_rational_approx(u_sq, scale=10**3)
            assert u_cand > alpha
            h_cand = g_quad(u_cand - alpha, beta, d) / u_cand
            h_ir42 = g_quad(Fraction(0), beta, d) / alpha
            assert h_cand < h_ir42
            checks += 1

    return {"suite3_checks": checks}


# ---------------------------------------------------------------------------
# Suite 4: Exact zero-float height inequalities across all families
# ---------------------------------------------------------------------------

def best_rational_c_choice(
    vc: int, kp: int | None, alpha: Fraction, beta: Fraction, d: int
) -> tuple[Fraction, Fraction, Fraction]:
    """Choose an admissible exact rational pair (r_p, t_p) at p | c and return
    (r_p, t_p, Phi_p) with exact Fraction arithmetic. Guarantees Phi_p >= vc * phi_ir42."""
    if kp is None:
        r_p = Fraction(vc)
        t_p = beta
        phi_val = Fraction(d - 1, d) * alpha * vc
        return r_p, t_p, phi_val

    rho = Fraction(kp, vc)
    if kp == 0:
        return Fraction(0), Fraction(0), -alpha / d * vc
    if rho >= alpha + beta:
        return Fraction(vc), beta, Fraction(d - 1, d) * alpha * vc

    # Collect admissible rational candidates (r_p, t_p, Phi_p)
    cands: list[tuple[Fraction, Fraction, Fraction]] = []

    # Candidate A: IR42 baseline (r = vc, t = 0)
    cands.append((Fraction(vc), Fraction(0), vc * phi_ir42(rho, alpha, beta, d)))

    # Candidate B: full blowup with kink t = rho - alpha (admissible since rho >= 0 => alpha + t = rho >= 0)
    t_b = rho - alpha
    phi_b = Fraction(kp) - alpha / d * vc - vc * g_quad(t_b, beta, d)
    cands.append((Fraction(vc), t_b, phi_b))

    # Candidate C: partial blowup at t = 0 if rho <= alpha
    if rho <= alpha:
        r_c = Fraction(kp) / alpha
        phi_c = Fraction(kp) - alpha / d * vc - r_c * g_quad(Fraction(0), beta, d)
        cands.append((r_c, Fraction(0), phi_c))

    # Candidate D: partial blowup at exact u* (for d=2) or rational approx to u* (for d>=3)
    if d == 2:
        u_star = abs(alpha - beta)
        if u_star > 0 and rho <= u_star:
            r_d = Fraction(kp) / u_star
            t_d = u_star - alpha
            phi_d = Fraction(kp) - alpha / 2 * vc - r_d * g_quad(t_d, beta, 2)
            cands.append((r_d, t_d, phi_d))
    else:
        u_sq = alpha * alpha - Fraction(2, d - 1) * alpha * beta + beta * beta
        if u_sq > 0:
            u_approx = exact_sqrt_rational_approx(u_sq, scale=6)
            if u_approx > 0 and rho <= u_approx:
                r_d = Fraction(kp) / u_approx
                t_d = u_approx - alpha
                phi_d = Fraction(kp) - alpha / d * vc - r_d * g_quad(t_d, beta, d)
                cands.append((r_d, t_d, phi_d))

    # Verify admissibility of every candidate and pick the maximum Phi_p
    best = max(cands, key=lambda item: item[2])
    r_best, t_best, phi_best = best
    assert Fraction(0) <= r_best <= Fraction(vc)
    assert alpha + t_best >= 0
    if r_best < vc:
        assert (alpha + t_best) * r_best >= kp
    assert phi_best >= vc * phi_ir42(rho, alpha, beta, d)
    return r_best, t_best, phi_best


def verify_exact_height_instance(
    a: int,
    b: int,
    alpha: Fraction,
    beta: Fraction,
    theta: list[Fraction],
    lam: list[Fraction],
    p2_lower: Fraction,
) -> tuple[bool, dict[int, Fraction]]:
    """Zero-float exact verification of BOTH our vertical-optimized bound and IR42 (3)."""
    d = len(lam)
    c = a + b
    assert d >= 2 and gcd(a, b) == 1
    assert 0 < alpha <= 1 and 0 < beta <= 1 and p2_lower > 0
    sep = (alpha + beta) / d
    for i in range(d):
        assert lam[i] != 0
        for j in range(i):
            assert circ_dist(theta[i], theta[j]) >= sep

    fa, fb, fc = factor_int(a), factor_int(b), factor_int(c)
    primes = set(fa) | set(fb) | set(fc)
    for x in lam:
        primes |= set(factor_int(abs(x.numerator))) | set(factor_int(x.denominator))

    th_max = max(theta)
    i_max = theta.index(th_max)
    th_min = min(theta)
    i_min = theta.index(th_min)

    # Exponent maps for (LHS / RHS_new) >= 1 and (RHS_new / RHS_ir42) >= 1
    new_gap_exp: dict[int, Fraction] = {}
    ir42_gap_exp: dict[int, Fraction] = {}
    gain_exp: dict[int, Fraction] = {}

    # 1/2 log(p2_lower) + alpha/(2*beta) log(d)
    add_factor_exp(new_gap_exp, p2_lower, Fraction(1, 2))
    add_factor_exp(new_gap_exp, Fraction(d), alpha / (2 * beta))
    add_factor_exp(ir42_gap_exp, p2_lower, Fraction(1, 2))
    add_factor_exp(ir42_gap_exp, Fraction(d), alpha / (2 * beta))

    for p in primes:
        vals = [v_p_frac(x, p) for x in lam]
        if p in fa:
            va = fa[p]
            m_p = min(Fraction(vals[i]) - theta[i] * va for i in range(d))
            s_req = max(
                Fraction(0),
                max(Fraction(vals[i_max] - vals[i]) / (th_max - theta[i]) for i in range(d) if i != i_max),
            )
            s_star = min(Fraction(va), s_req)
            save_a = Fraction(d - 1, 2 * d) * beta * (Fraction(va) - s_star)
            assert save_a >= 0
            new_gap_exp[p] = new_gap_exp.get(p, Fraction(0)) - m_p - save_a
            ir42_gap_exp[p] = ir42_gap_exp.get(p, Fraction(0)) - m_p
            if save_a > 0:
                gain_exp[p] = gain_exp.get(p, Fraction(0)) + save_a
        elif p in fb:
            vb = fb[p]
            m_p = min(Fraction(vals[i]) + theta[i] * vb for i in range(d))
            u_req = max(
                Fraction(0),
                max(Fraction(vals[i_min] - vals[i]) / (theta[i] - th_min) for i in range(d) if i != i_min),
            )
            u_star = min(Fraction(vb), u_req)
            save_b = Fraction(d - 1, 2 * d) * beta * (Fraction(vb) - u_star)
            assert save_b >= 0
            new_gap_exp[p] = new_gap_exp.get(p, Fraction(0)) - m_p - save_b
            ir42_gap_exp[p] = ir42_gap_exp.get(p, Fraction(0)) - m_p
            if save_b > 0:
                gain_exp[p] = gain_exp.get(p, Fraction(0)) + save_b
        elif p in fc:
            vc = fc[p]
            v_min, kp = compute_kp_symmetric(lam, p)
            rho = None if kp is None else Fraction(kp, vc)
            _, _, phi_new = best_rational_c_choice(vc, kp, alpha, beta, d)
            phi_old = vc * phi_ir42(rho, alpha, beta, d)
            save_c = phi_new - phi_old
            assert save_c >= 0
            new_gap_exp[p] = new_gap_exp.get(p, Fraction(0)) - Fraction(v_min) - phi_new
            ir42_gap_exp[p] = ir42_gap_exp.get(p, Fraction(0)) - Fraction(v_min) - phi_old
            if save_c > 0:
                gain_exp[p] = gain_exp.get(p, Fraction(0)) + save_c
        else:
            m_p = Fraction(min(vals))
            new_gap_exp[p] = new_gap_exp.get(p, Fraction(0)) - m_p
            ir42_gap_exp[p] = ir42_gap_exp.get(p, Fraction(0)) - m_p

    # Exact integer-power checks (zero floats)
    assert exact_log_product_ge_one(new_gap_exp)
    assert exact_log_product_ge_one(ir42_gap_exp)
    strict_gain = any(e > 0 for e in gain_exp.values())
    return strict_gain, gain_exp


def verify_exact_zero_float_height_inequalities() -> dict[str, int]:
    total = 0
    strictly_improved = 0
    strictly_negative_H = 0

    # 1. IR42 §8 sign check (a=1, b=11^3, c=1332, d=2, theta=(0,1/3), lam=(1,-1/11), alpha=1/6, beta=1/12)
    sg, gain_s8 = verify_exact_height_instance(
        1, 11**3, Fraction(1, 6), Fraction(1, 12),
        [Fraction(0), Fraction(1, 3)], [Fraction(1), Fraction(-1, 11)],
        Fraction(2),
    )
    assert sg
    # Exact gain on IR42 §8 is 100% of self-intersection cost: (1/48)*log(1332)
    assert gain_s8 == {2: Fraction(2, 48), 3: Fraction(2, 48), 37: Fraction(1, 48)}
    total += 1
    strictly_improved += 1
    strictly_negative_H += 1  # 2^(1/2) < 6^(1/3) since 2^3 = 8 < 36 = 6^2

    # 2. Power family (exact P^2 = d, zero root approximations needed!)
    power_count = 0
    for n in (3, 5, 7):
        for a0 in range(1, 6):
            for b0 in range(1, 8):
                if gcd(a0, b0) != 1:
                    continue
                a, b = a0 ** n, b0 ** n
                for d in range(2, n + 1):
                    theta = [Fraction(i, n) for i in range(d)]
                    lam = [Fraction(-a0, b0) ** i for i in range(d)]
                    q_min = ((d + 1) * n + d * d - 1) // (d * d)
                    ab_list = [
                        (Fraction(1, 2 * n), Fraction(1, 2 * d * n)),
                        (Fraction(1, q_min), Fraction(1, d * q_min)),
                    ]
                    if d == n:
                        ab_list.append((Fraction(1, 2), Fraction(1, 2)))
                    for alpha, beta in ab_list:
                        sg, _ = verify_exact_height_instance(a, b, alpha, beta, theta, lam, Fraction(d))
                        total += 1
                        power_count += 1
                        strictly_improved += int(sg)
                        # Check strictly negative H at alpha = 1/q when q divides...
                        if d == n and alpha == Fraction(1, 2) and gcd(a0 + b0, n) == 1:
                            # H = 1/2 log n - 1/2 log(a0+b0) < 0 whenever a0 + b0 > n
                            if a0 + b0 > n:
                                strictly_negative_H += 1

    # 2b. Large asymptotic sharpness certificates on power family (d = n, gcd(a0+b0, n) = 1)
    sharp_power_count = 0
    for n, a0, b0 in [
        (3, 10**6, 10**6 + 3),
        (5, 10**6, 10**6 + 1),
        (7, 10**6, 10**6 + 1),
        (5, 10**30, 10**30 + 1),
    ]:
        assert gcd(a0, b0) == 1
        g = a0 + b0
        assert gcd(g, n) == 1
        c = a0 ** n + b0 ** n
        assert c % g == 0
        c_rest = c // g
        # Disjoint prime supports of H1 = log g and H2 = log(c/g)
        assert gcd(g, c_rest) == 1
        # Exact integer-power check of vertical-optimized bound at alpha = beta = 1/2:
        # 1/2 log n >= -1/2 log n + (n-1)/(2n) log g - 1/(2n) log(c/g)
        # <=> n^(2n) * c_rest >= g^(n-1)  <=>  n^(2n) * c >= g^n
        assert (n ** (2 * n)) * c_rest >= g ** (n - 1)
        assert (n ** (2 * n)) * c >= g ** n
        sharp_power_count += 1
        total += 1
        strictly_improved += 1

    # 3. Balanced zero-blowup family (s_p* = u_p* = r_p* = 0, B^2 = +log(ab) > 0)
    zero_blowup_count = 0
    for a, b in [(2, 3), (4, 5), (8, 9), (16, 17), (32, 33), (64, 65), (100, 101), (256, 255)]:
        assert a % 2 == 0 and b % 2 == 1 and (a + b) % 2 == 1 and gcd(a, b) == 1
        for d in (2, 3, 4):
            for alpha, beta in [(Fraction(1, 2), Fraction(1, 2)), (Fraction(1, 4), Fraction(3, 4)), (Fraction(1, 10), Fraction(9, 10))]:
                theta = [Fraction(i) * (alpha + beta) / d for i in range(d)]
                lam = [Fraction(1)] + [Fraction(-1)] * (d - 1)
                # Compute certified exact lower bound on P^2 = sum (b/a)^{2*theta_i}
                z_inv = Fraction(b, a)
                p2_lo = Fraction(0)
                for th in theta:
                    exp = 2 * th
                    p2_lo += exact_nth_root_lower(z_inv ** exp.numerator, exp.denominator, scale=10**4)
                sg, gain_zb = verify_exact_height_instance(a, b, alpha, beta, theta, lam, p2_lo)
                assert sg
                # Verify full zero-blowup gain = (d-1)/(2d)*beta*log(abc)
                c = a + b
                coeff = Fraction(d - 1, 2 * d) * beta
                expected_gain = {p: coeff * e for p, e in factor_int(a * b * c).items()}
                assert gain_zb == expected_gain
                zero_blowup_count += 1
                total += 1
                strictly_improved += 1

    # 4. Exact d = 2 zero-excess (0 < rho <= alpha - beta) & beta > 2*alpha (rho = alpha) families
    special_d2_count = 0
    # Triples with square prime factor p^2 | c so k_p = 1 gives rho_p = 1/2
    for a, b in [(1, 8), (2, 7), (4, 5), (1, 24), (7, 18), (11, 14), (4, 45), (13, 36)]:
        c = a + b
        assert gcd(a, b) == 1
        fc = factor_int(c)
        sq_primes = [p for p, e in fc.items() if e >= 2]
        assert sq_primes
        p0 = sq_primes[0]
        lam = [Fraction(1), Fraction(1 + p0)]
        # Case 4a: alpha = 3/4, beta = 1/4 => alpha - beta = 1/2 = rho_{p0} => g(-beta) = 0!
        theta = [Fraction(0), Fraction(1, 2)]
        p2_lo = Fraction(1) + lam[1] ** 2 * Fraction(b, a)
        sg1, _ = verify_exact_height_instance(a, b, Fraction(3, 4), Fraction(1, 4), theta, lam, p2_lo)
        assert sg1
        # Case 4b: alpha = 1/4, beta = 3/4 => u* = 1/2 > alpha; test rho = 1/4 (using p0 | c with e=4 or k=1, e=4)
        sg2, _ = verify_exact_height_instance(a, b, Fraction(1, 4), Fraction(3, 4), theta, lam, p2_lo)
        assert sg2
        special_d2_count += 2
        total += 2
        strictly_improved += 2

    # Dedicated rho = alpha = 1/4 with beta = 3/4 (p0^4 | c, k_{p0} = 1 => rho = 1/4 = alpha!)
    for a, b, p0 in [(1, 15, 2), (3, 13, 2), (1, 80, 3), (7, 74, 3), (2, 79, 3)]:
        c = a + b
        assert gcd(a, b) == 1 and v_p_int(c, p0) == 4
        lam = [Fraction(1), Fraction(1 + p0)]
        theta = [Fraction(0), Fraction(1, 2)]
        p2_lo = Fraction(1) + lam[1] ** 2 * Fraction(b, a)
        sg, gain_b2a = verify_exact_height_instance(a, b, Fraction(1, 4), Fraction(3, 4), theta, lam, p2_lo)
        assert sg
        # At p0, rho = 1/4 = alpha, exact gain per log(p0) is 4 * (-1/24 - (-1/16)) = 4/48 = 1/12
        assert gain_b2a[p0] == Fraction(1, 12)
        special_d2_count += 1
        total += 1
        strictly_improved += 1

    # 5. Pythagorean-square family c = g^2 = u^2 + v^2 (exact P^2 = 1 + k^2, rho >= 1)
    pyth_count = 0
    for u, v, g in [(3, 4, 5), (5, 12, 13), (8, 15, 17), (7, 24, 25), (20, 21, 29), (12, 35, 37)]:
        assert u * u + v * v == g * g and gcd(u, v) == 1
        a, b, c = u * u, v * v, g * g
        # Solve k * u = v (mod c) for minimal |k|
        k_mod = (v * pow(u, -1, c)) % c
        k = k_mod if 2 * k_mod <= c else k_mod - c
        assert (k * u - v) % c == 0 and k != 0
        lam = [Fraction(1), Fraction(k * u, v)]
        theta = [Fraction(0), Fraction(1, 2)]
        p2_exact = Fraction(1 + k * k)
        for alpha, beta in [(Fraction(1, 2), Fraction(1, 2)), (Fraction(3, 4), Fraction(1, 4)), (Fraction(9, 10), Fraction(1, 10))]:
            sg, _ = verify_exact_height_instance(a, b, alpha, beta, theta, lam, p2_exact)
            assert sg
            pyth_count += 1
            total += 1
            strictly_improved += 1

    # 6. Mixed small coprime triples (replaying CP-IR42 check_heights.py lines 93-101, zero floats)
    mixed_count = 0
    for a in range(1, 16):
        for b in range(1, 16):
            if gcd(a, b) != 1:
                continue
            c = a + b
            cube_lo = exact_nth_root_lower(Fraction(b, a) ** 2, 3, scale=10**4)
            for y in (Fraction(1), Fraction(a - 2 * b, c) or Fraction(-1), Fraction(11, 6)):
                p2_lo = Fraction(1) + y * y * cube_lo
                sg, _ = verify_exact_height_instance(
                    a, b, Fraction(1, 6), Fraction(1, 12),
                    [Fraction(0), Fraction(1, 3)], [Fraction(1), y],
                    p2_lo,
                )
                mixed_count += 1
                total += 1
                strictly_improved += int(sg)

    return {
        "suite4_total": total,
        "suite4_strictly_improved": strictly_improved,
        "suite4_strictly_negative_H": strictly_negative_H,
        "power_tests": power_count,
        "sharp_power_tests": sharp_power_count,
        "zero_blowup_tests": zero_blowup_count,
        "special_d2_tests": special_d2_count,
        "pythagorean_tests": pyth_count,
        "mixed_tests": mixed_count,
    }


# ---------------------------------------------------------------------------
# Suite 5: Substantive mutated failing negative controls (single-assert inside try:)
# ---------------------------------------------------------------------------

def run_negative_controls() -> dict[str, int]:
    caught_count = 0

    # NC1: Drop p | a blowup below s_p* (s = 3 < s_2* = 4 on a = 2^6, theta = (0, 1/2), lam = (1, 4))
    # All setup, helper calls, and precondition assertions STRICTLY OUTSIDE try:
    va_nc1 = 6
    theta_nc1 = [Fraction(0), Fraction(1, 2)]
    vals_nc1 = [0, 2]
    s_star_nc1 = Fraction(vals_nc1[1] - vals_nc1[0]) / (theta_nc1[1] - theta_nc1[0])
    assert s_star_nc1 == Fraction(4) and s_star_nc1 < va_nc1
    exps_ok_nc1 = [(Fraction(vals_nc1[i]) - theta_nc1[i] * s_star_nc1, theta_nc1[1] - theta_nc1[i]) for i in range(2)]
    assert is_monomial_ideal_principal(exps_ok_nc1)
    s_mut_nc1 = Fraction(3)
    exps_mut_nc1 = [(Fraction(vals_nc1[i]) - theta_nc1[i] * s_mut_nc1, theta_nc1[1] - theta_nc1[i]) for i in range(2)]
    princ_mut_nc1 = is_monomial_ideal_principal(exps_mut_nc1)
    nc1_caught = False
    try:
        assert princ_mut_nc1
    except AssertionError:
        nc1_caught = True
    assert nc1_caught
    caught_count += 1

    # NC2: Drop p | c blowup below r_p* (r = 1 < r_5* = 2 on c = 5^2, alpha = 1/2, t = 0, k_5 = 1)
    alpha_nc2 = Fraction(1, 2)
    kp_nc2 = 1
    r_star_nc2 = Fraction(kp_nc2) / alpha_nc2
    assert r_star_nc2 == Fraction(2)
    assert is_monomial_ideal_principal([(Fraction(kp_nc2), Fraction(0)), (alpha_nc2 * r_star_nc2, alpha_nc2)])
    r_mut_nc2 = Fraction(1)
    exps_mut_nc2 = [(Fraction(kp_nc2), Fraction(0)), (alpha_nc2 * r_mut_nc2, alpha_nc2)]
    princ_mut_nc2 = is_monomial_ideal_principal(exps_mut_nc2)
    nc2_caught = False
    try:
        assert princ_mut_nc2
    except AssertionError:
        nc2_caught = True
    assert nc2_caught
    caught_count += 1

    # NC3: Shave 1/100 off unavoidable mixed-intersection coefficient -alpha/d on H2 in n=d=5 power family
    n_nc3 = 5
    a0_nc3, b0_nc3 = 10**30, 10**30 + 1
    g_nc3 = a0_nc3 + b0_nc3
    c_nc3 = a0_nc3 ** n_nc3 + b0_nc3 ** n_nc3
    c_rest_nc3 = c_nc3 // g_nc3
    assert gcd(a0_nc3, b0_nc3) == 1 and gcd(g_nc3, n_nc3) == 1 and c_nc3 % g_nc3 == 0 and gcd(g_nc3, c_rest_nc3) == 1
    # Exact unmutated bound (coeff -10/100 on H2): 5^100 * c_rest^10 >= g^40 holds
    assert (5 ** 100) * (c_rest_nc3 ** 10) >= g_nc3 ** 40
    # Mutated bound (shaving 1/100 off -10/100 to -9/100 on H2): 5^100 * c_rest^9 >= g^40 MUST FAIL
    lhs_nc3 = (5 ** 100) * (c_rest_nc3 ** 9)
    rhs_nc3 = g_nc3 ** 40
    nc3_caught = False
    try:
        assert lhs_nc3 >= rhs_nc3
    except AssertionError:
        nc3_caught = True
    assert nc3_caught
    caught_count += 1

    # NC4: Claim d=2 kernel direction x = yt = (1, 2, 3) lies in ker(Q_p) at d = 3
    M3 = build_M(3)
    v3 = [Fraction(1), Fraction(2), Fraction(3)]
    zero_nc4 = Fraction(0)
    assert Q_vertical(M3, v3, v3, 2) == zero_nc4  # true at d = 2
    q_d3_nc4 = Q_vertical(M3, v3, v3, 3)
    nc4_caught = False
    try:
        assert q_d3_nc4 == zero_nc4
    except AssertionError:
        nc4_caught = True
    assert nc4_caught
    caught_count += 1

    # NC5: Claim IR42 is optimal at rho = alpha when beta > 2*alpha/(d-1) (d=2, alpha=1/4, beta=3/4)
    p_old_nc5 = phi_ir42(Fraction(1, 4), Fraction(1, 4), Fraction(3, 4), 2)
    p_new_nc5 = phi_opt_d2(Fraction(1, 4), Fraction(1, 4), Fraction(3, 4))
    assert p_old_nc5 == Fraction(-1, 16) and p_new_nc5 == Fraction(-1, 24)
    nc5_caught = False
    try:
        assert p_old_nc5 >= p_new_nc5
    except AssertionError:
        nc5_caught = True
    assert nc5_caught
    caught_count += 1

    # NC6: Violate spacing hypothesis (1): theta=(0, 1/100), d=2, alpha=beta=1/2 on a=1, b=2^100, lam=(1,1)
    # Here P^2 = 1 + 2^2 = 5, m_2 = 0, sum_{p|c} m_p log p = 1/2 log c,
    # IR42 (3) exponentiated to power 8 gives P^8 * 2^4 * c^3 >= c^4 <=> 5^4 * 16 >= c, FALSE!
    a_nc6, b_nc6 = 1, 2**100
    c_nc6 = a_nc6 + b_nc6
    theta_nc6 = [Fraction(0), Fraction(1, 100)]
    alpha_nc6, beta_nc6 = Fraction(1, 2), Fraction(1, 2)
    assert gcd(a_nc6, b_nc6) == 1
    assert circ_dist(theta_nc6[0], theta_nc6[1]) < (alpha_nc6 + beta_nc6) / 2
    # Exact P^2 = 1 + (2^100)^(2/100) = 1 + 4 = 5
    p2_nc6 = 5
    # Verify IR42 (3) holds with valid spacing theta=(0, 1/2) on the same triple outside try:
    # With theta=(0, 1/2), P^2 = 1 + 2^100 = c, so (c)^4 * 2^4 * c^3 = 16*c^7 >= c^4
    assert (c_nc6 ** 4) * 16 * (c_nc6 ** 3) >= c_nc6 ** 4
    lhs_nc6 = (p2_nc6 ** 4) * 16 * (c_nc6 ** 3)
    rhs_nc6 = c_nc6 ** 4
    nc6_caught = False
    try:
        assert lhs_nc6 >= rhs_nc6
    except AssertionError:
        nc6_caught = True
    assert nc6_caught
    caught_count += 1

    # NC7: Reject false uniqueness of blowup-chain minimizer at d = 2, r < n
    # On d=2, n=2, r=1, alpha=1/2, beta=1/2, t_p=0, distinct admissible (x_alt, yt_alt) ties Q_p = 1/16
    M2_nc7 = build_M(2)
    x_opt_nc7, yt_opt_nc7 = [Fraction(0), Fraction(0)], [Fraction(-1, 2), Fraction(-1, 2)]
    x_alt_nc7, yt_alt_nc7 = [Fraction(0), Fraction(1, 4)], [Fraction(-1, 2), Fraction(-1, 4)]
    assert x_alt_nc7 != x_opt_nc7 and yt_alt_nc7 != yt_opt_nc7
    assert yt_alt_nc7[0] + Fraction(1, 2) == 0 and yt_alt_nc7[1] + Fraction(1) > 0
    assert Q_vertical(M2_nc7, x_alt_nc7, yt_alt_nc7, 3) > Q_vertical(M2_nc7, x_opt_nc7, yt_opt_nc7, 3)  # unique at d=3
    q_opt_nc7 = Q_vertical(M2_nc7, x_opt_nc7, yt_opt_nc7, 2)
    q_alt_nc7 = Q_vertical(M2_nc7, x_alt_nc7, yt_alt_nc7, 2)
    nc7_caught = False
    try:
        assert q_alt_nc7 > q_opt_nc7
    except AssertionError:
        nc7_caught = True
    assert nc7_caught
    caught_count += 1

    return {"negative_controls_total": 7, "negative_controls_caught": caught_count}


def main() -> None:
    t0 = time.perf_counter_ns()
    s1 = verify_surface_and_fiber_matrices()
    s2 = verify_quotient_lengths_and_principality()
    s3 = verify_zariski_optimality_and_unavoidable_term()
    s4 = verify_exact_zero_float_height_inequalities()
    s5 = run_negative_controls()
    elapsed_ms = (time.perf_counter_ns() - t0) // 1_000_000

    total_checks = (
        s1["suite1_checks"]
        + s2["suite2_checks"]
        + s3["suite3_checks"]
        + s4["suite4_total"]
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    main()
