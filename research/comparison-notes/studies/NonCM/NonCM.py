"""Exact zero-float verifier for NonCM (rounds/088/Unit.md audit & non-CM quadratic extension).

Stdlib-only exact arithmetic (int, fractions.Fraction, math exact integer ops, itertools).
Zero floating-point numbers or float-returning functions are used anywhere in this script.
"""

from fractions import Fraction as Q
from itertools import permutations
from math import comb, factorial, isqrt


# ---------------------------------------------------------------------------
# 0. Exact certified rational interval bounds for log and sinh (zero floats)
# ---------------------------------------------------------------------------

def log2_bounds(terms=14):
    """Certified exact Fraction bounds (lo, hi) with lo < log(2) < hi."""
    # log(2) = 2 * artanh(1/3) = 2 * sum_{j>=0} 1 / ((2j+1) * 3^(2j+1))
    lo = Q(0)
    p3 = 3
    for j in range(terms):
        lo += Q(2, (2 * j + 1) * p3)
        p3 *= 9
    # Geometric tail bound: sum_{j>=terms} <= term_terms / (1 - 1/9) = (9/8) * term_terms
    tail = Q(2, (2 * terms + 1) * p3) * Q(9, 8)
    return lo, lo + tail


LOG2_LO, LOG2_HI = log2_bounds(16)


def log_bounds(x, terms=12):
    """Certified exact Fraction bounds (lo, hi) with lo <= log(x) <= hi for Q x > 0."""
    x = Q(x)
    assert x > 0
    if x == 1:
        return Q(0), Q(0)
    m = 0
    y = x
    while y > Q(4, 3):
        y *= Q(1, 2)
        m += 1
    while y < Q(2, 3):
        y *= 2
        m -= 1
    # Now y in [2/3, 4/3], so |u| = |(y-1)/(y+1)| <= 1/5
    u = (y - 1) / (y + 1)
    neg = False
    if u < 0:
        u = -u
        neg = True
    # 2 * artanh(u) = 2 * sum_{j>=0} u^(2j+1) / (2j+1)
    u2 = u * u
    up = u
    s_lo = Q(0)
    for j in range(terms):
        s_lo += 2 * up / (2 * j + 1)
        up *= u2
    s_hi = s_lo + (2 * up / (2 * terms + 1)) / (1 - u2)
    if neg:
        ly_lo, ly_hi = -s_hi, -s_lo
    else:
        ly_lo, ly_hi = s_lo, s_hi
    if m >= 0:
        return m * LOG2_LO + ly_lo, m * LOG2_HI + ly_hi
    return m * LOG2_HI + ly_lo, m * LOG2_LO + ly_hi


def sinh_bounds(t, terms=8):
    """Certified exact Fraction bounds (lo, hi) for sinh(t) with 0 < t < 1."""
    t = Q(t)
    assert 0 < t < 1
    lo = Q(0)
    t2 = t * t
    tp = t
    for j in range(terms):
        lo += tp / factorial(2 * j + 1)
        tp *= t2
    rem_first = tp / factorial(2 * terms + 1)
    ratio = t2 / Q((2 * terms + 2) * (2 * terms + 3))
    hi = lo + rem_first / (1 - ratio)
    return lo, hi


def is_prime(n):
    return n > 1 and all(n % d for d in range(2, isqrt(n) + 1))


def first_m_primes(m):
    out = []
    n = 2
    while len(out) < m:
        if is_prime(n):
            out.append(n)
        n += 1
    return out


# ---------------------------------------------------------------------------
# 1. Exact polynomial arithmetic over Q and F_p (Sturm, irreducibility, Res)
# ---------------------------------------------------------------------------

def poly_trim_q(f):
    f = [Q(c) for c in f]
    while len(f) > 1 and f[-1] == 0:
        f.pop()
    return f


def poly_eval_q(f, x):
    x = Q(x)
    acc = Q(0)
    for c in reversed(f):
        acc = acc * x + c
    return acc


def poly_deriv_q(f):
    if len(f) <= 1:
        return [Q(0)]
    return poly_trim_q([i * Q(f[i]) for i in range(1, len(f))])


def poly_rem_q(a, b):
    a = poly_trim_q(a)
    b = poly_trim_q(b)
    db = len(b) - 1
    assert not (db == 0 and b[0] == 0)
    lead = b[-1]
    while len(a) - 1 >= db and not (len(a) == 1 and a[0] == 0):
        c = a[-1] / lead
        sh = len(a) - 1 - db
        for i in range(db + 1):
            a[sh + i] -= c * b[i]
        a = poly_trim_q(a)
    return a


def sturm_chain(f):
    """Exact Sturm chain for a squarefree polynomial f in Q[X]."""
    p0 = poly_trim_q(f)
    p1 = poly_deriv_q(p0)
    chain = [p0, p1]
    while len(chain[-1]) > 1:
        r = poly_rem_q(chain[-2], chain[-1])
        if len(r) == 1 and r[0] == 0:
            raise ValueError("Polynomial is not squarefree")
        chain.append([-c for c in r])
    return chain


def sturm_sign_changes(chain, x):
    """Count sign changes of Sturm chain at x (x = 'inf', '-inf', or Q)."""
    vals = []
    for p in chain:
        if x == "inf":
            v = p[-1]
        elif x == "-inf":
            v = p[-1] if (len(p) - 1) % 2 == 0 else -p[-1]
        else:
            v = poly_eval_q(p, x)
        if v != 0:
            vals.append(1 if v > 0 else -1)
    return sum(1 for a, b in zip(vals, vals[1:]) if a * b < 0)


def sturm_count_roots(f, lo, hi):
    """Exact count of real roots of squarefree f in (lo, hi] (or (-inf, inf))."""
    chain = sturm_chain(f)
    if lo != "-inf":
        assert poly_eval_q(f, lo) != 0, "lo is a root"
    if hi != "inf":
        assert poly_eval_q(f, hi) != 0, "hi is a root"
    return sturm_sign_changes(chain, lo) - sturm_sign_changes(chain, hi)


def poly_mul_int(a, b):
    res = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                res[i + j] += x * y
    while len(res) > 1 and res[-1] == 0:
        res.pop()
    return res


def poly_compose_int(P, Qp):
    res = [0]
    for c in reversed(P):
        res = poly_mul_int(res, Qp)
        res[0] += c
    while len(res) > 1 and res[-1] == 0:
        res.pop()
    return res


def poly_trim_mod(f, p):
    f = [c % p for c in f]
    while len(f) > 1 and f[-1] == 0:
        f.pop()
    return f


def poly_mul_mod(a, b, p):
    res = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                res[i + j] = (res[i + j] + x * y) % p
    return poly_trim_mod(res, p)


def poly_divmod_mod(a, b, p):
    a = poly_trim_mod(a, p)
    b = poly_trim_mod(b, p)
    db = len(b) - 1
    inv = pow(b[-1], -1, p)
    if len(a) - 1 < db:
        return [0], a
    q = [0] * (len(a) - db)
    while len(a) - 1 >= db and not (len(a) == 1 and a[0] == 0):
        c = (a[-1] * inv) % p
        sh = len(a) - 1 - db
        q[sh] = c
        for i in range(db + 1):
            a[sh + i] = (a[sh + i] - c * b[i]) % p
        a = poly_trim_mod(a, p)
    return poly_trim_mod(q, p), a


def poly_gcd_mod(a, b, p):
    a = poly_trim_mod(a, p)
    b = poly_trim_mod(b, p)
    while not (len(b) == 1 and b[0] == 0):
        _, r = poly_divmod_mod(a, b, p)
        a, b = b, r
    inv = pow(a[-1], -1, p)
    return [(c * inv) % p for c in a]


def poly_powmod(base, exp, modp, p):
    res = [1]
    _, b = poly_divmod_mod(base, modp, p)
    while exp > 0:
        if exp & 1:
            _, res = poly_divmod_mod(poly_mul_mod(res, b, p), modp, p)
        _, b = poly_divmod_mod(poly_mul_mod(b, b, p), modp, p)
        exp >>= 1
    return res


def ddf_degrees_mod(f, p):
    """Exact distinct-degree factorization degrees for squarefree f mod p."""
    f = poly_trim_mod(f, p)
    inv = pow(f[-1], -1, p)
    f = [(c * inv) % p for c in f]
    df = poly_trim_mod([(i * f[i]) % p for i in range(1, len(f))], p)
    if (len(df) == 1 and df[0] == 0) or len(poly_gcd_mod(f, df, p)) > 1:
        return None
    degs = []
    h = [0, 1]
    k = 1
    while len(f) > 1:
        h = poly_powmod(h, p, f, p)
        diff = h[:]
        if len(diff) < 2:
            diff += [0] * (2 - len(diff))
        diff[1] = (diff[1] - 1) % p
        diff = poly_trim_mod(diff, p)
        g = poly_gcd_mod(f, diff, p)
        dg = len(g) - 1
        if dg > 0:
            degs.extend([k] * (dg // k))
            f, _ = poly_divmod_mod(f, g, p)
            _, h = poly_divmod_mod(h, f, p)
        k += 1
        if 2 * k > len(f) - 1 and len(f) > 1:
            degs.append(len(f) - 1)
            break
    return sorted(degs)


def det_exact(M):
    """Exact determinant of a matrix of Fractions via bareiss/Gaussian elimination."""
    n = len(M)
    A = [[Q(x) for x in row] for row in M]
    det = Q(1)
    for col in range(n):
        piv = None
        for r in range(col, n):
            if A[r][col] != 0:
                piv = r
                break
        if piv is None:
            return Q(0)
        if piv != col:
            A[col], A[piv] = A[piv], A[col]
            det = -det
        pv = A[col][col]
        det *= pv
        for r in range(col + 1, n):
            if A[r][col] != 0:
                fac = A[r][col] / pv
                for c in range(col, n):
                    A[r][c] -= fac * A[col][c]
    return det


def resultant_int(f, g):
    """Exact integer resultant Res(f, g) via Sylvester matrix determinant."""
    df = len(f) - 1
    dg = len(g) - 1
    n = df + dg
    M = [[Q(0)] * n for _ in range(n)]
    for i in range(dg):
        for j, c in enumerate(reversed(f)):
            M[i][i + j] = Q(c)
    for i in range(df):
        for j, c in enumerate(reversed(g)):
            M[dg + i][i + j] = Q(c)
    d = det_exact(M)
    assert d.denominator == 1
    return d.numerator


def cheb_CS(n):
    """Monic Chebyshev polynomials C_n, S_n with C_n(2cos t)=2cos(nt), S_n(2cos t)=sin(nt)/sin t."""
    a, b = [0] * (n + 1), [1] + [0] * n
    for _ in range(n):
        a, b = b, [-a[0]] + [x - y for x, y in zip(b, a[1:])]
    C = [2 * x - y for x, y in zip(b, [0] + a)]
    while len(C) > 1 and C[-1] == 0:
        C.pop()
    S = a[:]
    while len(S) > 1 and S[-1] == 0:
        S.pop()
    return C, S


# ---------------------------------------------------------------------------
# 2. Finite Galois group machinery for exact Unit.md averaging checks
# ---------------------------------------------------------------------------

def perm_compose(p, q):
    """Composition (p o q)(x) = p[q[x]]."""
    return tuple(p[q[i]] for i in range(len(p)))


def perm_inv(p):
    inv = [0] * len(p)
    for i, x in enumerate(p):
        inv[x] = i
    return tuple(inv)


def generate_group(gens, deg):
    ident = tuple(range(deg))
    seen = {ident}
    queue = [ident]
    while queue:
        cur = queue.pop()
        for g in gens:
            for nxt in (perm_compose(cur, g), perm_compose(g, cur)):
                if nxt not in seen:
                    seen.add(nxt)
                    queue.append(nxt)
    return sorted(seen)


def verify_unit_md_averaging(G, H, G_K, G_L, G_E, vals_on_G, b, k, check_right_cosets=False):
    """Exact verification of rounds/088/Unit.md:9-19 on a finite Galois group G.

    vals_on_G[sigma] gives a fixed log-modulus L(sigma) = log|sigma(theta)|_w in Q
    (so L(sigma) depends only on the left coset sigma*G_E, i.e., theta in E).
    The relative conjugates theta_i over K are g_i(theta) for left coset reps g_i of G_E in G_K.
    """
    H_set = set(H)
    G_K_set = set(G_K)
    G_L_set = set(G_L)
    G_E_set = set(G_E)

    assert len(G) % len(G_K) == 0
    assert len(G) // len(G_K) == k
    assert G_L_set.issubset(G_E_set) and G_E_set.issubset(G_K_set)

    # Verify L(sigma) depends only on sigma*G_E (theta in E)
    for sig in G:
        for u in G_E:
            assert vals_on_G[perm_compose(sig, u)] == vals_on_G[sig]

    # Build relative conjugate reps g_1, ..., g_r in G_K (left cosets of G_E in G_K)
    reps = []
    covered = set()
    for g in G_K:
        if g not in covered:
            reps.append(g)
            for u in G_E:
                covered.add(perm_compose(g, u))
    r = len(reps)
    assert r == len(G_K) // len(G_E)

    # For each sigma in G and i in 0..r-1, sigma(theta_i) = (sigma o g_i)(theta)
    def val_i(sig, i):
        return vals_on_G[perm_compose(sig, reps[i])]

    # Check Unit.md:9 H-norm condition: for every sigma, i, j:
    # sum_{h in H} (val_i(sigma o h) - val_j(sigma o h)) == 0
    for sig in G:
        for i in range(r):
            for j in range(r):
                s_diff = sum(val_i(perm_compose(sig, h), i) - val_i(perm_compose(sig, h), j) for h in H)
                assert s_diff == 0, f"H-norm condition failed: {s_diff}"

    # Compute D_i(sigma) and D(sigma) exactly (Unit.md:13)
    D_i = {}
    D = {}
    for sig in G:
        vs = [val_i(sig, j) for j in range(r)]
        mx = max(vs)
        for i in range(r):
            d_val = mx - vs[i]
            assert d_val >= 0
            D_i[(sig, i)] = d_val
        D[sig] = sum(D_i[(sig, i)] for i in range(r)) / Q(r)
        assert D[sig] >= 0

    eta_w = sum(D[sig] for sig in G) / Q(len(G))

    # Unit.md:15: D(sigma) depends only on sigma|_K (left coset sigma*G_K), k equally frequent cosets
    k_cosets = {}
    for sig in G:
        coset_id = min(perm_compose(sig, u) for u in G_K)
        if coset_id in k_cosets:
            assert D[sig] == k_cosets[coset_id]
        else:
            k_cosets[coset_id] = D[sig]
        assert D[sig] <= k * eta_w
    assert len(k_cosets) == k

    # Unit.md:17: For fixed sigma, mean_{h in H} D_i(sigma o h) is independent of i and == mean D(sigma h) <= k*eta_w
    for sig in G:
        mean_D = sum(D[perm_compose(sig, h)] for h in H) / Q(len(H))
        assert mean_D <= k * eta_w
        for i in range(r):
            mean_Di = sum(D_i[(perm_compose(sig, h), i)] for h in H) / Q(len(H))
            assert mean_Di == mean_D

    # Unit.md:17: H_i = Gal(Omega / (M * g_i L)) = H intersect (g_i G_L g_i^-1)
    # Check [H : H_i] <= b, constancy on LEFT cosets h H_i, and D_i(sigma) <= m_i * k * eta_w <= b*k*eta_w <= b^2*eta_w
    right_coset_violation_found = False
    for i in range(r):
        gi = reps[i]
        gi_inv = perm_inv(gi)
        G_giL = {perm_compose(gi, perm_compose(u, gi_inv)) for u in G_L}
        H_i = sorted(H_set.intersection(G_giL))
        assert len(H) % len(H_i) == 0
        m_i = len(H) // len(H_i)
        assert m_i <= b, f"m_i={m_i} > b={b}"
        for sig in G:
            # Left cosets h H_i: (h o u) gives identical D_i(sig o h o u) == D_i(sig o h)
            for h in H:
                base_val = D_i[(perm_compose(sig, h), i)]
                for u in H_i:
                    assert D_i[(perm_compose(sig, perm_compose(h, u)), i)] == base_val
                    if check_right_cosets:
                        if D_i[(perm_compose(sig, perm_compose(u, h)), i)] != base_val:
                            right_coset_violation_found = True
            assert D_i[(sig, i)] <= m_i * k * eta_w
            assert D_i[(sig, i)] <= b * k * eta_w
            assert D_i[(sig, i)] <= b * b * eta_w

    # Unit.md:19: |log |sigma(theta_i/theta_j)|_w| = |D_j(sigma) - D_i(sigma)| <= b*k*eta_w <= b^2*eta_w
    max_ratio = Q(0)
    for sig in G:
        for i in range(r):
            for j in range(r):
                diff = abs(D_i[(sig, j)] - D_i[(sig, i)])
                assert diff <= b * k * eta_w <= b * b * eta_w
                if diff > max_ratio:
                    max_ratio = diff

    return {
        "order_G": len(G),
        "order_H": len(H),
        "r": r,
        "k": k,
        "b": b,
        "eta_w": eta_w,
        "max_ratio": max_ratio,
        "right_coset_violation": right_coset_violation_found,
    }


def build_wreath_c2_s3():
    """Build G = C_2 wr S_3 (order 48) acting on 6 points {0,1, 2,3, 4,5}.

    Models a non-CM quadratic extension L/F of a non-Galois degree-3 field F:
      - Blocks {0,1}, {2,3}, {4,5} are the 3 embeddings of F (G_F stabilizes {0,1}, index 3).
      - Point 0 is L (G_L stabilizes 0, index 6, so b = [L:F] = 2).
      - H = Gal(Omega/M) = C_2^3 (order 8, flips within blocks).
      - K = Q (G_K = G, k = 1), E = L (G_E = G_L, r = 6).
    """
    flip0 = (1, 0, 2, 3, 4, 5)
    swap01 = (2, 3, 0, 1, 4, 5)
    cyc012 = (2, 3, 4, 5, 0, 1)
    G = generate_group([flip0, swap01, cyc012], 6)
    assert len(G) == 48
    # H fixes blocks {0,1}, {2,3}, {4,5} setwise
    H = [g for g in G if {g[0], g[1]} == {0, 1} and {g[2], g[3]} == {2, 3} and {g[4], g[5]} == {4, 5}]
    assert len(H) == 8
    G_L = [g for g in G if g[0] == 0]
    assert len(G_L) == 8
    G_F = [g for g in G if {g[0], g[1]} == {0, 1}]
    assert len(G_F) == 16
    return G, H, G_F, G_L


def build_nonnormal_hi_case():
    """Build G = S_3 x S_3 (order 36) with non-normal H_i of index b = 3 in H = S_3.

    Action on 6 points: {0,1,2} = F-conjugate labels (S_3), {3,4,5} = L/F fiber (S_3).
      - F is fixed by <(0 1)> x S_3 (degree 3); its Galois closure M is fixed by H = {id} x S_3 (order 6).
      - L is fixed by G_L = <(0 1)> x <(3 4)> (order 4, degree 9, so b = [L:F] = 3).
      - K = Q (G_K = G, k = 1), E = L (G_E = G_L, r = 9).
      - Each conjugate H_i = H cap g_i G_L g_i^-1 has order 2 and index 3 in H = S_3, hence is non-normal in H.
    """
    s01 = (1, 0, 2, 3, 4, 5)
    c012 = (1, 2, 0, 3, 4, 5)
    s34 = (0, 1, 2, 4, 3, 5)
    c345 = (0, 1, 2, 4, 5, 3)
    G = generate_group([s01, c012, s34, c345], 6)
    assert len(G) == 36
    H = [g for g in G if g[:3] == (0, 1, 2)]
    assert len(H) == 6
    G_L = [g for g in G if g[2] == 2 and g[5] == 5]
    assert len(G_L) == 4  # <(0 1)> x <(3 4)>
    return G, H, G, G_L, G_L  # k=1, b=3, r=9


def build_k2_b2_case():
    """Build G = S_3 x C_2 (order 12) with nontrivial base field k = [K:Q] = 2 outside M.

    Action on 5 points: {0,1,2} = F-conjugate labels (S_3), {3,4} = quadratic K-embeddings (C_2).
      - F is fixed by <(0 1)> x C_2 (degree 3); M is fixed by H = {id} x C_2 (order 2).
      - K is fixed by G_K = S_3 x {id} (k = 2, K not contained in M, so H acts nontrivially on K).
      - L = K * F is fixed by G_L = <(0 1)> x {id} (order 2, degree 6, b = [L:F] = 2, r = [L:K] = 3).
    """
    s01 = (1, 0, 2, 3, 4)
    c012 = (1, 2, 0, 3, 4)
    flip = (0, 1, 2, 4, 3)
    G = generate_group([s01, c012, flip], 5)
    assert len(G) == 12
    H = [g for g in G if g[:3] == (0, 1, 2)]  # order 2
    assert len(H) == 2
    G_K = [g for g in G if g[3] == 3]  # S_3 x {id}, index k = 2
    assert len(G_K) == 6
    G_L = [g for g in G if g[2] == 2 and g[3] == 3]  # <(0 1)> x {id}, order 2, index 6, b = 2, r = 3
    assert len(G_L) == 2
    return G, H, G_K, G_L, G_L


# ---------------------------------------------------------------------------
# 3. Run all exact positive checks and 6 deliberate negative controls
# ---------------------------------------------------------------------------

def main():
    checks_passed = 0
    neg_controls_passed = 0

    # =======================================================================
    # SECTION A: Exact Unit.md & IR61 §7 inequalities and threshold audit
    # =======================================================================

    # A1. Exact polynomial SOS/positivity proof of IR61 §7 real bound:
    # 4 - 27 t^2 (t^2 - 1)^2 == (1 - 3 t^2)^2 (4 - 3 t^2) >= 0 on [-1, 1]
    for num in range(-20, 21):
        t = Q(num, 20)
        lhs = 4 - 27 * (t ** 2) * ((t ** 2 - 1) ** 2)
        rhs = ((1 - 3 * (t ** 2)) ** 2) * (4 - 3 * (t ** 2))
        assert lhs == rhs and lhs >= 0
    # Verify algebraic identity on polynomial coefficients (degree 6)
    # 4 - 27 t^2 (t^4 - 2 t^2 + 1) = [4, 0, -27, 0, 54, 0, -27]
    # (1 - 6 t^2 + 9 t^4)(4 - 3 t^2) = [4, 0, -27, 0, 54, 0, -27]
    p_lhs = [4, 0, -27, 0, 54, 0, -27]
    p_rhs = poly_mul_int([1, 0, -6, 0, 9], [4, 0, -3])
    assert p_lhs == p_rhs
    checks_passed += 1

    # A2. Exact integer proof that log(2)/(9 b^4) < c / b^2 for all b >= 1,
    # where c = log(3*sqrt(3)/2)/4.
    # Equivalent at b = 1 to: log(2)/9 < log(27/4)/8  <=>  8 log 2 < 9 log(27/4)
    # <=> 2^8 < (27/4)^9  <=>  2^26 < 3^27.
    assert 2 ** 26 == 67108864
    assert 3 ** 27 == 7625597484987
    assert 3 ** 27 > 2 ** 26
    # Even stronger: c > 3 * (log(2)/9) = log(2)/3 <=> 3 log(27/4) > 8 log 2 <=> 3^9 > 2^14
    assert 3 ** 9 == 19683 > 16384 == 2 ** 14
    # Verify with certified log bounds for b = 1..10
    c_lo, c_hi = log_bounds(Q(27, 4))
    c_lo, c_hi = c_lo / 8, c_hi / 8  # (1/4) log(3 sqrt(3)/2) = (1/8) log(27/4)
    for b in range(1, 11):
        assert LOG2_HI / (9 * (b ** 4)) < c_lo / (b ** 2)
    checks_passed += 1

    # A3. Exact Farey denominator grids (Unit.md:19 & Barrier.md:29) for b = 1..12
    # Generic bound: denominators <= 3b => min gap == 1 / (3b*(3b-1)) > 1 / (9 b^2)
    for b in range(1, 13):
        vals = sorted({Q(a, e) for e in range(1, 3 * b + 1) for a in range(e + 1)})
        min_gap = min(y - x for x, y in zip(vals, vals[1:]))
        assert min_gap == Q(1, 3 * b * (3 * b - 1))
        assert min_gap > Q(1, 9 * b * b)
    checks_passed += 1

    # A4. Sharp b = 2 pairwise symmetric denominator bound (Theorem B Case 2a):
    # e(L/Q) in {1, 2, 3, 4, 6}, v1 + v2 = m in Z => nonzero |v1 - v2| = |2*a/e - m| >= 1/3
    sym_diffs = set()
    for e in (1, 2, 3, 4, 6):
        for a in range(-12, 13):
            for m in range(-6, 7):
                d = abs(Q(2 * a, e) - m)
                if d > 0:
                    sym_diffs.add(d)
    assert min(sym_diffs) == Q(1, 3)
    checks_passed += 1

    # A5. Bounded ramification & mod-7 Frobenius check on F_p for p in {11, 347} (first two primes == 11 mod 336)
    for p in (11, 347):
        assert is_prime(p) and p % 336 == 11
        C, S = cheb_CS(p)
        S_pad = S + [0] * (len(C) - len(S))
        f = [c - 3 * s for c, s in zip(C, S_pad)]
        # Verify exact polynomial identity (4 - X^2) f' = (p(13 - X^2) - 3X) S_p + 3p f
        df = [i * f[i] for i in range(1, len(f))]
        lhs_poly = poly_mul_int([4, 0, -1], df)
        rhs1 = poly_mul_int([13 * p, -3, -p], S)
        rhs2 = [3 * p * c for c in f]
        deg_max = max(len(lhs_poly), len(rhs1), len(rhs2))
        for i in range(deg_max):
            lv = lhs_poly[i] if i < len(lhs_poly) else 0
            rv = (rhs1[i] if i < len(rhs1) else 0) + (rhs2[i] if i < len(rhs2) else 0)
            assert lv == rv
        # Characteristic 2: f == (X + 1) S_p mod 2, X = 1 is simple root, all other roots mult == 2
        f_mod2 = poly_trim_mod(f, 2)
        prod_mod2 = poly_mul_mod([1, 1], S, 2)
        assert f_mod2 == prod_mod2
        # Check S_p(1) == 1 mod 2 (since 3 does not divide p)
        assert sum(S) % 2 == 1
        # Check Hasse derivatives mod l for l in {2, 3, 5, 7, 11, p}:
        # At l=2, mult <= 2 (gcd with 1st and 2nd Hasse derivs is 1!)
        h1_2 = poly_trim_mod([comb(i, 1) * f[i] for i in range(1, len(f))], 2)
        h2_2 = poly_trim_mod([comb(i, 2) * f[i] for i in range(2, len(f))], 2)
        assert poly_gcd_mod(poly_gcd_mod(f_mod2, h1_2, 2), h2_2, 2) == [1]
        # At odd l, mult <= 3 (gcd through 3rd Hasse deriv is 1)
        for ell in (3, 5, 7, 11, p):
            g = poly_trim_mod(f, ell)
            for j in range(1, 4):
                hj = poly_trim_mod([comb(i, j) * f[i] for i in range(j, len(f))], ell)
                g = poly_gcd_mod(g, hj, ell)
            assert g == [1]
        # Mod 7: exact values [3, 4, 4, 1, 0, 0, 2] at x = 0..6, squarefree, exactly 2 roots in F_7
        vals7 = [sum(c * pow(x, i, 7) for i, c in enumerate(f)) % 7 for x in range(7)]
        assert vals7 == [3, 4, 4, 1, 0, 0, 2]
        df7 = poly_trim_mod(df, 7)
        assert poly_gcd_mod(poly_trim_mod(f, 7), df7, 7) == [1]
    checks_passed += 1

    # =======================================================================
    # SECTION B: Non-abelian finite Galois averaging checks for Unit.md
    # =======================================================================

    # B1. G = C_2 wr S_3 (order 48), H = C_2^3, b = 2, k = 1, r = 6 (models non-CM quadratic L/F)
    G, H, G_F, G_L = build_wreath_c2_s3()
    # Assign valuations on the 6 conjugates {0,1, 2,3, 4,5} with zero sum on each block (H-norm = 0):
    # Block 0: (+5/3, -5/3), Block 1: (+1/2, -1/2), Block 2: (+7/6, -7/6)
    pt_vals = [Q(5, 3), Q(-5, 3), Q(1, 2), Q(-1, 2), Q(7, 6), Q(-7, 6)]
    vals_G = {sig: pt_vals[sig[0]] for sig in G}
    res_b1 = verify_unit_md_averaging(G, H, G, G_L, G_L, vals_G, b=2, k=1)
    assert res_b1["eta_w"] == Q(5, 3) and res_b1["max_ratio"] == Q(10, 3)
    # Notice max_ratio == 10/3 == b*k*eta_w == 2 * (5/3), SHARP equality!
    assert res_b1["max_ratio"] == 2 * res_b1["eta_w"]
    checks_passed += 1

    # B2. Non-normal H_i in H = S_3 (G = S_3 x S_3, order 36, b = 3, k = 1, r = 9)
    G2, H2, GK2, GL2, GE2 = build_nonnormal_hi_case()
    # Valuation depends on (sig[2], sig[5]) in {0,1,2} x {3,4,5}, with sum over sig[5] in {3,4,5} constant per sig[2]
    # Specifically, for each F-block a in {0,1,2}, give L/F-fiber valuations summing to 0:
    fiber_table = {
        (0, 3): Q(2, 1), (0, 4): Q(-1, 1), (0, 5): Q(-1, 1),
        (1, 3): Q(1, 2), (1, 4): Q(1, 2),  (1, 5): Q(-1, 1),
        (2, 3): Q(0, 1), (2, 4): Q(0, 1),  (2, 5): Q(0, 1),
    }
    vals_G2 = {sig: fiber_table[(sig[2], sig[5])] for sig in G2}
    res_b2 = verify_unit_md_averaging(G2, H2, GK2, GL2, GE2, vals_G2, b=3, k=1, check_right_cosets=True)
    # Confirm H_i is genuinely non-normal and right-coset constancy fails while left-coset constancy holds!
    assert res_b2["right_coset_violation"] is True
    checks_passed += 1

    # B3. Nontrivial base field k = 2 (K not in M): G = S_3 x C_2 (order 12), H = C_2, b = 2, k = 2, r = 3
    G3, H3, GK3, GL3, GE3 = build_k2_b2_case()
    # Valuation on (sig[2], sig[3]) in {0,1,2} x {3,4}:
    # H = {id} x C_2 flips sig[3] between 3 and 4; H-norm condition says for each a,b in {0,1,2}:
    # (v(a,3) - v(b,3)) + (v(a,4) - v(b,4)) == 0, i.e., v(a,3) + v(a,4) is independent of a!
    table3 = {
        (0, 3): Q(3, 1), (1, 3): Q(0, 1), (2, 3): Q(0, 1),
        (0, 4): Q(-2, 1), (1, 4): Q(1, 1), (2, 4): Q(1, 1),
    }
    vals_G3 = {sig: table3[(sig[2], sig[3])] for sig in G3}
    res_b3 = verify_unit_md_averaging(G3, H3, GK3, GL3, GE3, vals_G3, b=2, k=2)
    assert res_b3["eta_w"] == Q(3, 2)  # D(sig_3) = 2, D(sig_4) = 1 => mean = 3/2
    assert res_b3["max_ratio"] == Q(3, 1) <= 4 * res_b3["eta_w"]
    checks_passed += 1

    # B4. Replay rounds/088/check.py:77-82 cyclic orbit check (and confirm its sharpness)
    for n in range(2, 7):
        for a in permutations(range(n)):
            t = [[max(a) - a[(i + h) % n] for i in range(n)] for h in range(n)]
            assert len(set(map(sum, zip(*t)))) == 1
            assert max(map(max, t)) <= n * Q(sum(map(sum, t)), n * n)
    checks_passed += 1

    # B5. Theorem B Case 1 (non-rational norm: h([gamma_1:...:gamma_p]) <= b*eta)
    # and Case 2b (non-integral q = 5/7 product-formula cancellation in eta(theta) = (1/2) log |u|_house)
    # (i) Pointwise local inequality max_u (v_{u+} + v_{u-}) <= 2 * max_j v_j (including negative log-moduli!)
    for vec in (
        [Q(5, 3), Q(-1, 2), Q(-2, 3), Q(1, 4), Q(-7, 6), Q(0, 1)],
        [Q(-3, 2), Q(-5, 2), Q(-1, 2), Q(-4, 3), Q(-2, 1), Q(-7, 3)],  # all negative (all |theta_j|_w < 1)
    ):
        block_sums = [vec[2 * u] + vec[2 * u + 1] for u in range(3)]
        assert max(block_sums) <= 2 * max(vec)
    # (ii) Exact product-formula cancellation for non-integral rational norm q = 5/7 in Case 2b:
    # v_5(theta_j) = 1/2, v_7(theta_j) = -1/2 for all j => finite contributions:
    # - (1/2) log 5 + (1/2) log 7 = (1/2) log(7/5) = -(1/2) log(5/7), canceling +(1/2) log(5/7) at infinity!
    q_nonint = Q(5, 7)
    l5_lo, l5_hi = log_bounds(Q(5))
    l7_lo, l7_hi = log_bounds(Q(7))
    lq_lo, lq_hi = log_bounds(q_nonint)
    # Exact algebraic cancellation in log(5/7) - log(5) + log(7) == 0 verified via interval enclosure of 0:
    assert (lq_lo - l5_hi + l7_lo) <= 0 <= (lq_hi - l5_lo + l7_hi)
    # Exact valuation symmetry: 2 * v_l(theta_j) - v_l(q) == 0 at l = 5, 7
    assert 2 * Q(1, 2) - 1 == 0 and 2 * Q(-1, 2) - (-1) == 0
    checks_passed += 1

    # =======================================================================
    # SECTION C: Exact verification of Theorems C, D, E (Non-CM quadratic b=2)
    # =======================================================================

    # C1. Exact rational proof that 2*sinh(1/5) < 1/2 (used in Theorem C Vandermonde bound)
    sh_lo, sh_hi = sinh_bounds(Q(1, 5), terms=8)
    assert 2 * sh_hi < Q(1, 2)
    assert 2 * sh_lo > Q(4, 10)
    checks_passed += 1

    # C2. Exact algebraic verification of pairwise Vandermonde cancellation identity:
    # (L^b - L^a)(L^-a - L^-b) == (L^((b-a)/2) - L^(-(b-a)/2))^2
    # Test with L = x^2 (rational x > 1) so L^(1/2) = x is exact in Q!
    for x in (Q(3, 2), Q(5, 4), Q(11, 10)):
        L = x * x
        for a in range(5):
            for b_idx in range(a + 1, 6):
                lhs = (L ** b_idx - L ** a) * (L ** (-a) - L ** (-b_idx))
                rhs = (x ** (b_idx - a) - x ** (-(b_idx - a))) ** 2
                assert lhs == rhs and lhs > 0
    checks_passed += 1

    # C3. Exact verification of Theorem C's N choice:
    # For A = (p-s)/(s*log 2) >= 1, N = ceil(2*A*log(2*A)) + 1 satisfies (N-1)*log 2 >= ((p-s)/s)*log N
    # and N - 1 <= 4*A*log(2*A). Check across a grid of (p, s) pairs with certified log_bounds!
    for p, s in [(11, 1), (11, 2), (11, 5), (347, 1), (347, 10), (347, 50), (347, 173), (1019, 32)]:
        lam = Q(p - s, s)
        # Upper and lower bounds on A = lam / log(2)
        A_lo = lam / LOG2_HI
        A_hi = lam / LOG2_LO
        assert A_lo > 1  # since s < p/2 => lam > 1 => lam / log(2) > 1.44 > 1
        # Choose integer N >= 2 * A_hi * log_hi(2 * A_hi) + 1
        _, l2A_hi = log_bounds(2 * A_hi)
        l2A_lo, _ = log_bounds(2 * A_lo)
        # Ceiling of 2*A_hi*l2A_hi
        t_val = 2 * A_hi * l2A_hi
        N_minus_1 = t_val.numerator // t_val.denominator + (1 if t_val.numerator % t_val.denominator else 0)
        N = N_minus_1 + 1
        _, lN_hi = log_bounds(Q(N))
        assert Q(N - 1) * LOG2_LO >= lam * lN_hi
        assert Q(N - 1) <= 4 * A_hi * l2A_hi
        # Also verify 2*(p-s)/(s*log 2) < 3*p
        assert 2 * A_hi < 3 * p
    # Also verify s >= p/2 gives N = 2 directly
    for p, s in [(11, 6), (11, 10), (347, 174), (347, 346)]:
        lam = Q(p - s, s)
        assert lam <= 1
        assert Q(2 - 1) * LOG2_LO >= lam * LOG2_LO  # (2-1)*log2 >= lam*log2 trivially!
    checks_passed += 1

    # C4. Exact verification of Hasse-derivative Confluent Vandermonde determinant formula:
    # det(W) = prod_{a<b} (x_b - x_a)^(m_a * m_b) with ZERO factorials!
    def check_confluent_vandermonde(points_and_mults):
        N = sum(m for _, m in points_and_mults)
        M = []
        for x, mult in points_and_mults:
            for t in range(mult):
                row = [Q(comb(j, t)) * (x ** (j - t)) if j >= t else Q(0) for j in range(N)]
                M.append(row)
        d_mat = det_exact(M)
        d_prod = Q(1)
        for idx_a in range(len(points_and_mults)):
            xa, ma = points_and_mults[idx_a]
            for idx_b in range(idx_a + 1, len(points_and_mults)):
                xb, mb = points_and_mults[idx_b]
                d_prod *= (xb - xa) ** (ma * mb)
        assert d_mat == d_prod, f"mismatch: {d_mat} vs {d_prod}"

    check_confluent_vandermonde([(Q(2), 3), (Q(5), 2)])
    check_confluent_vandermonde([(Q(-1), 2), (Q(2), 2), (Q(3), 1), (Q(7), 1)])
    check_confluent_vandermonde([(Q(1, 2), 3), (Q(-3, 2), 2), (Q(5, 3), 2)])
    checks_passed += 1

    # C5. Exact verification of Fermat divisibility q^d | Res(P(X), P(X^q)) != 0
    # on concrete non-cyclotomic irreducible polynomials (including Lehmer's L(z) of degree 10!)
    test_polys = [
        ("x^2 - x - 1 (golden)", [-1, -1, 1]),
        ("x^2 - 3x + 1 (real unit)", [1, -3, 1]),
        ("x^4 - x^3 - 1 (non-recip)", [-1, 0, 0, -1, 1]),
        ("Lehmer L(z) (deg 10 Salem)", [1, 1, 0, -1, -1, -1, -1, -1, 0, 1, 1]),
    ]
    for name, P in test_polys:
        d_deg = len(P) - 1
        for q in (2, 3, 5):
            # Build P(X^q)
            Pq = [0] * (d_deg * q + 1)
            for i, c in enumerate(P):
                Pq[i * q] = c
            R_q = resultant_int(P, Pq)
            assert R_q != 0, f"{name} vanished at q={q}"
            assert R_q % (q ** d_deg) == 0, f"{name} failed q^d | R_q at q={q}"
    checks_passed += 1

    # C6. Exact verification of Cantor-Straus (Theorem D) & unified bound (Theorem E) inequalities:
    # (i) Verify q_r <= 2*r*log(r+2) for all 1 <= r <= 200 using certified log_bounds
    primes_200 = first_m_primes(200)
    for r_idx, q_val in enumerate(primes_200, 1):
        lr_lo, _ = log_bounds(Q(r_idx + 2))
        assert Q(q_val) <= 2 * r_idx * lr_lo
    # (ii) Exact integer checks from Theorem D (k >= 9):
    # e^2 < 9 (since e < 272/100 => e^2 < 7.3984 < 9), (k^2+k)^3 < k^9 <= k^k at k=9,
    # denom factor 1/1458 + (82/81)*(2 + 1/81) < 11/5, (10/9)*(11/5) = 22/9 < 5/2,
    # 5*(7/2)^3 = 1715/8 < 215.
    assert Q(272, 100) ** 2 < 9
    assert (9 * 9 + 9) ** 3 == 729000 < 9 ** 9
    assert Q(1, 1458) + Q(82, 81) * (2 + Q(1, 81)) < Q(11, 5)
    assert Q(10, 9) * Q(11, 5) == Q(22, 9) < Q(5, 2)
    assert 5 * (Q(7, 2) ** 3) == Q(1715, 8) < 215
    # (iii) Exact integer check from Theorem E: sqrt(log(2)/4300) > 1/80 <=> 6400*log(2) > 4300
    assert 6400 * LOG2_LO > 4300
    # Also Voutier constant check: sqrt(log(2)/80) > 1/11 <=> 121*log(2) > 80
    assert 121 * LOG2_LO > 80
    # (iv) Exact concrete Cantor-Straus master inequality check (with Hasse t! factor) at d = 2*11 = 22:
    # k = 7, m = 16 gives log M(u) > 14/1000 (beating Voutier's 12.16/1000!)
    d_22, k_cs, m_cs = 22, 7, 16
    N_cs = d_22 * (k_cs + m_cs)
    sum_lq_lo = sum(log_bounds(Q(q))[0] for q in primes_200[:m_cs])
    sum_q_cs = sum(primes_200[:m_cs])
    _, logN_hi = log_bounds(Q(N_cs))
    sum_log_fact_lo = sum(log_bounds(Q(factorial(t)))[0] for t in range(k_cs))
    lhs_cs = k_cs * sum_lq_lo - Q(k_cs * k_cs + m_cs, 2) * logN_hi + sum_log_fact_lo
    denom_cs = Q((k_cs + m_cs) * (k_cs + sum_q_cs))
    assert lhs_cs / denom_cs > Q(14, 1000)
    checks_passed += 1

    # =======================================================================
    # SECTION D: Exact non-CM quadratic families (Sturm + F_p irreducibility)
    # =======================================================================

    # D1. F_p Salem unit family (p = 5, 7, 11, 13): L_p = F_p(sqrt(alpha_p^2 - 4))
    # Exact Sturm sequence proves ALL p roots real, p-1 in (-2, 2), 1 in (36/10, 37/10) subset (2, 4).
    # Hence u_p = (alpha_p + sqrt(alpha_p^2 - 4))/2 is a primitive Salem unit of L_p with eta_fin = 0!
    for p in (5, 7, 11, 13):
        C, S = cheb_CS(p)
        S_pad = S + [0] * (len(C) - len(S))
        fp = [c - 3 * s for c, s in zip(C, S_pad)]
        assert sturm_count_roots(fp, "-inf", "inf") == p
        assert sturm_count_roots(fp, Q(-2), Q(2)) == p - 1
        assert sturm_count_roots(fp, Q(36, 10), Q(37, 10)) == 1
        # Verify u_p house bounds: x = z + 1/z in (3605/1000, 361/100) => z in (330/100, 331/100)
        assert sturm_count_roots(fp, Q(3605, 1000), Q(361, 100)) == 1
        if p >= 7:
            assert sturm_count_roots(fp, Q(36055, 10000), Q(36056, 10000)) == 1
        assert Q(330, 100) + Q(100, 330) < Q(3605, 1000)  # 1189/330 < 3605/1000
        assert Q(331, 100) + Q(100, 331) > Q(361, 100)    # 119561/33100 > 361/100
    checks_passed += 1

    # D2. Lehmer quintic K_5 and non-CM quadratic L_10 = K_5(sqrt(v^2 - 4)) (s = 1, r1 = 2, r2 = 4)
    P_L = [3, 4, -5, -5, 1, 1]
    L_z = [1, 1, 0, -1, -1, -1, -1, -1, 0, 1, 1]
    # Exact irreducibility over Q: P_L irred mod 17; L_z has degrees (2,8) mod 3 and (5,5) mod 17 -> empty common subset sum
    assert ddf_degrees_mod(P_L, 17) == [5]
    assert ddf_degrees_mod(L_z, 3) == [2, 8]
    assert ddf_degrees_mod(L_z, 17) == [5, 5]
    # Verify algebraic relation z^5 P_L(z + 1/z) == L_z(z) identically
    # Compute sum_{k=0}^5 P_L[k] * z^(5-k) * (z^2 + 1)^k
    reconstructed_L = [0] * 11
    for k_deg, coeff in enumerate(P_L):
        # coeff * z^(5-k) * (z^2 + 1)^k
        term = [0] * (5 - k_deg) + [coeff]
        for _ in range(k_deg):
            term = poly_mul_int(term, [1, 0, 1])
        for i, c in enumerate(term):
            reconstructed_L[i] += c
    assert reconstructed_L == L_z
    # Exact Sturm root counts for P_L: 5 real roots, 4 in (-2, 2), 1 in (2026/1000, 2027/1000)
    assert sturm_count_roots(P_L, "-inf", "inf") == 5
    assert sturm_count_roots(P_L, Q(-2), Q(2)) == 4
    assert sturm_count_roots(P_L, Q(2026, 1000), Q(2027, 1000)) == 1
    # Exact house bound for u_L: 1176/1000 < lambda_L < 1177/1000
    assert poly_eval_q(L_z, Q(1176, 1000)) < 0 < poly_eval_q(L_z, Q(1177, 1000))
    # Verify eta(u_L) = log(lambda_L) < c = log(3*sqrt(3)/2)/4 < log(2)/2 (beats Barrier/Projective constants!)
    _, log_lamL_hi = log_bounds(Q(1177, 1000))
    assert log_lamL_hi < Q(17, 100) < c_lo < LOG2_LO / 2
    checks_passed += 1

    # D3. Quadratic lift K_10 = Q[w]/(P_L(w^2 - 2)) and non-CM quadratic L_20 = K_10(sqrt(w^2 - 4)) (s = 2, r1 = 4, r2 = 8)
    P_L2 = poly_compose_int(P_L, [-2, 0, 1])
    L_z2 = poly_compose_int(L_z, [0, 0, 1])
    assert P_L2 == [-1, 0, 12, 0, -31, 0, 27, 0, -9, 0, 1]
    # Exact irreducibility of P_L2 over Q: mod 3 -> (2, 8), mod 17 -> (5, 5), empty proper subset-sum intersection!
    assert ddf_degrees_mod(P_L2, 3) == [2, 8]
    assert ddf_degrees_mod(P_L2, 17) == [5, 5]
    # Exact Sturm root counts for P_L2: ALL 10 roots real, 8 in (-2, 2), 1 in (-2007/1000, -2006/1000), 1 in (2006/1000, 2007/1000)
    assert sturm_count_roots(P_L2, "-inf", "inf") == 10
    assert sturm_count_roots(P_L2, Q(-2), Q(2)) == 8
    assert sturm_count_roots(P_L2, Q(-2007, 1000), Q(-2006, 1000)) == 1
    assert sturm_count_roots(P_L2, Q(2006, 1000), Q(2007, 1000)) == 1
    # Since K_10 is totally real and u_2 (with u_2 + u_2^-1 = w) is non-real at 8 embeddings,
    # [L_20 : K_10] = 2 and [Q(u_2) : Q] = 20, proving L_z2 is irreducible of degree 20 over Q!
    # Verify exact house bound: 1084/1000 < |u_2|_house = sqrt(lambda_L) < 1085/1000
    assert poly_eval_q(L_z2, Q(1084, 1000)) < 0 < poly_eval_q(L_z2, Q(1085, 1000))
    log_lamL_lo, _ = log_bounds(Q(1176, 1000))
    _, log_u2_hi = log_bounds(Q(1085, 1000))
    # Strictly beats even Lehmer's Salem log house!
    assert log_u2_hi < Q(82, 1000) < log_lamL_lo
    checks_passed += 1

    # =======================================================================
    # SECTION E: Six deliberate mutated FAILING negative controls (>= 3 req)
    # =======================================================================

    # NC1: Drop H-norm condition in Unit.md:9,17 on G = C_2 wr S_3 -> averaging proof MUST fail!
    bad_pt_vals = [Q(10, 1), Q(0, 1), Q(0, 1), Q(0, 1), Q(0, 1), Q(0, 1)]
    bad_vals_G = {sig: bad_pt_vals[sig[0]] for sig in G}
    nc1_failed = False
    try:
        verify_unit_md_averaging(G, H, G, G_L, G_L, bad_vals_G, b=2, k=1)
    except AssertionError:
        nc1_failed = True
    assert nc1_failed
    # Also directly verify that D_i(sig) > b*k*eta_w actually occurs without the H-norm condition!
    # Here max = 10, mean of D_i over i=0..5 is (0 + 5*10)/6 = 25/3 = eta_w, wait:
    # For pt_vals = [10, 10, 10, 10, 10, 0]: D_5 = 10, eta_w = 10/6 = 5/3, b*k*eta_w = 10/3 < 10 = D_5!
    spike_vals = [Q(10, 1), Q(10, 1), Q(10, 1), Q(10, 1), Q(10, 1), Q(0, 1)]
    eta_spike = sum(Q(10, 1) - v for v in spike_vals) / Q(6)
    assert eta_spike == Q(5, 3)
    assert Q(10, 1) > 2 * 1 * eta_spike  # D_5 = 10 > b*k*eta_w = 10/3!
    neg_controls_passed += 1

    # NC2: Wrong coset side (right cosets H_i h instead of left cosets h H_i) for non-normal H_i in H = S_3 -> MUST fail!
    # In B2 we already verified left cosets h H_i are constant while right cosets H_i h violate constancy.
    # Explicitly assert that enforcing right-coset constancy fails on B2!
    nc2_failed = False
    try:
        assert not res_b2["right_coset_violation"]
    except AssertionError:
        nc2_failed = True
    assert nc2_failed
    neg_controls_passed += 1

    # NC3: Unbounded ramification e = p (modeled on rounds/088/Escape.md) breaks the 1/(9 b^2) and 1/3 gaps!
    # Take b = 2, p = 127 (Escape.md sample prime, q = 10*127+12 = 1282, v_2(q) = 1, valuations +/- 1/127):
    p_esc = 127
    q_esc = 10 * p_esc + 12
    v_spread_esc = Q(2, p_esc)
    # Spread 2/127 violates both the Barrier generic bound 1/(9 b^2) = 1/36 AND our sharp b=2 bound 1/3!
    nc3_failed = False
    try:
        assert v_spread_esc >= Q(1, 9 * 2 * 2)
    except AssertionError:
        nc3_failed = True
    assert nc3_failed
    # Moreover Escape.md's eta = log(q_esc)/p_esc = log(1282)/127 is strictly below Unit.md's threshold log(2)/144?
    # At p = 1567 (Escape.md sample prime): q = 15682, log(15682)/1567 ~ 0.00616; at p = 3007 -> < log(2)/144!
    # Verify exact threshold crossing at p = 2527 (2527 == 7 mod 120, prime? Check 2647 == 7 mod 120, prime!):
    p_big = 2647
    assert is_prime(p_big) and p_big % 120 == 7
    _, lq_hi = log_bounds(Q(10 * p_big + 12))
    assert lq_hi / p_big < LOG2_LO / (9 * (2 ** 4))
    neg_controls_passed += 1

    # NC4: Root-of-unity / torsion mutation in Cantor-Straus -> Res(P(X), P(X^q)) == 0, nonvanishing MUST fail!
    # Take cyclotomic polynomial Phi_5(X) = 1 + X + X^2 + X^3 + X^4 and prime q = 11 == 1 mod 5 (or q = 2, 3!)
    Phi5 = [1, 1, 1, 1, 1]
    # For ANY q coprime to 5 (e.g. q = 2, 3), zeta_5^q is still a primitive 5th root of unity, so Res(Phi5(X), Phi5(X^q)) == 0!
    Phi5_q2 = [0] * (4 * 2 + 1)
    for i, c in enumerate(Phi5):
        Phi5_q2[i * 2] = c
    R_torsion = resultant_int(Phi5, Phi5_q2)
    nc4_failed = False
    try:
        assert R_torsion != 0
    except AssertionError:
        nc4_failed = True
    assert nc4_failed and R_torsion == 0
    neg_controls_passed += 1

    # NC5: CM constant-archimedean-modulus assertion tested on non-CM quadratic unit u_L (and u_11) -> MUST fail!
    # In Barrier.md:27 (CM), a unit ratio t must have |sigma(t)| = 1 at all archimedean embeddings (log house = 0).
    # For non-CM L_10/K_5, u_L is a unit (zero finite valuations) yet lambda_L > 1176/1000 > 1 (nonzero archimedean spread!).
    nc5_failed = False
    try:
        # Claim: all real conjugates of u_L have |z| <= 1 (equivalently P_L has all roots in [-2, 2])
        assert sturm_count_roots(P_L, Q(-2), Q(2)) == 5
    except AssertionError:
        nc5_failed = True
    assert nc5_failed
    neg_controls_passed += 1

    # NC6: Dropping non-Galois/nonsolvable hypothesis in Theorem A subfield rigidity (dihedral D_10, p=5) -> MUST fail!
    # In D_10 (order 10, solvable), a Galois field L of degree 2p = 10 has p = 5 DISTINCT degree-p subfields!
    rot = (1, 2, 3, 4, 0)
    ref = (0, 4, 3, 2, 1)
    D10 = generate_group([rot, ref], 5)
    assert len(D10) == 10
    # Subgroups of order 2 (= index p = 5, corresponding to degree-p subfields of L):
    subgroups_idx5 = [
        frozenset([tuple(range(5)), g])
        for g in D10
        if g != tuple(range(5)) and perm_compose(g, g) == tuple(range(5))
    ]
    nc6_failed = False
    try:
        assert len(subgroups_idx5) == 1  # Theorem A uniqueness claim
    except AssertionError:
        nc6_failed = True
    assert nc6_failed and len(subgroups_idx5) == 5
    neg_controls_passed += 1

    print(
        f"NonCM.py PASS: positive_checks={checks_passed}, "
        f"negative_controls_rejected={neg_controls_passed}, zero_floats=True"
    )


if __name__ == "__main__":
    main()
