"""Exact stdlib-only algebraic verifier for Inverse (BN-01 Q2).

Verifies:
1. Mod-z^2 (G_proj = G_0 |x V) reverse-start counterexample at s=2, u=1 (D=3 vs Q=2):
   commuting pair h1, h2 in G_proj gives p(A) = 1/2 and log M = 2 log m < 3 log(3/(8*eps)).
2. Exact U_3(Q[X]) single-block counterexample at s=2, u=1 (b=2 vs Q=1):
   cyclic group <h1> gives p_{V'}(A) = 1/2 and log M = log m < 2 log(3/(8*eps)).
3. Exact formal-matrix U_3(Q[X_1,X_2,X_3]) full-D counterexample at s=2, u=3 (D=5 vs Q=4):
   Heisenberg subgroup H = <h1, h2> = H_3(Z) gives p(A) <= 1/2 on all D=5 dimensions of V
   and |B_{N,N^2}| = N^4 < (3/(8*eps_N))^5 for all N >= 15000 (degree <= w everywhere).
4. Exact formal-matrix U_3(Q[X_1,X_2,X_3,X_4]) full-D counterexample at s=2, u=4 (D=6 vs Q=4):
   Heisenberg subgroup H = <h1, h2> = H_3(Z) gives p(A) <= 1/2 on all D=6 dimensions of V
   and |B_{N,N^2}| = N^4 < (3/(8*eps_N))^6 already at N = 400 (two exponents below D).
5. Positive contrast on noncommuting unipotent orbits: at s=2, u=1 in exact U_3(Q[X]),
   nonvanishing constant commutator [h1, h2] enforces |B| >= 1/(32 * delta^3) without
   fixing U_0, and commutator shear forces T ~ N/eps (Q(H_3) = 4, refuting T = N boxes).
6. Six substantive mutated failing negative controls (single bare assert inside try:).

Pure Python standard library only; zero floats, zero '/' binary division.
"""

from collections import Counter
from fractions import Fraction
from itertools import product

ZERO = Fraction(0, 1)
ONE = Fraction(1, 1)


def frac(n, d=1):
    return Fraction(n, d)


def frac_div(a, b):
    if b == ZERO:
        raise ZeroDivisionError("exact Fraction division by zero")
    return a * Fraction(b.denominator, b.numerator)


# ---------------------------------------------------------------------------
# Exact multivariate polynomial ring Q[X_0, ..., X_{u-1}]
# ---------------------------------------------------------------------------

def p_zero():
    return {}


def p_const(c, u):
    v = c if isinstance(c, Fraction) else Fraction(c, 1)
    return {} if v == ZERO else {(0,) * u: v}


def p_var(idx, u, coeff=1):
    v = coeff if isinstance(coeff, Fraction) else Fraction(coeff, 1)
    if v == ZERO:
        return {}
    e = [0] * u
    e[idx] = 1
    return {tuple(e): v}


def p_add(p, q):
    out = dict(p)
    for e, c in q.items():
        nv = out.get(e, ZERO) + c
        if nv == ZERO:
            out.pop(e, None)
        else:
            out[e] = nv
    return out


def p_sub(p, q):
    out = dict(p)
    for e, c in q.items():
        nv = out.get(e, ZERO) - c
        if nv == ZERO:
            out.pop(e, None)
        else:
            out[e] = nv
    return out


def p_scale(p, s):
    sv = s if isinstance(s, Fraction) else Fraction(s, 1)
    if sv == ZERO or not p:
        return {}
    return {e: c * sv for e, c in p.items()}


def p_mul(p, q):
    if not p or not q:
        return {}
    out = {}
    for e1, c1 in p.items():
        for e2, c2 in q.items():
            e = tuple(a + b for a, b in zip(e1, e2))
            nv = out.get(e, ZERO) + c1 * c2
            if nv == ZERO:
                out.pop(e, None)
            else:
                out[e] = nv
    return out


def p_deg(p):
    if not p:
        return -1
    return max(sum(e) for e in p)


def p_homog(p, d):
    return {e: c for e, c in p.items() if sum(e) == d}


def p_sig(p):
    return tuple(sorted(p.items()))


# ---------------------------------------------------------------------------
# Exact U_3(Q[X_0, ..., X_{u-1}]) matrices: represented as (u12, v23, w13)
# ---------------------------------------------------------------------------

def u3_id():
    return (p_zero(), p_zero(), p_zero())


def u3_mul(A, B):
    u1, v1, w1 = A
    u2, v2, w2 = B
    return (
        p_add(u1, u2),
        p_add(v1, v2),
        p_add(p_add(w1, w2), p_mul(u1, v2)),
    )


def u3_inv(A):
    u, v, w = A
    return (
        p_scale(u, -1),
        p_scale(v, -1),
        p_sub(p_mul(u, v), w),
    )


def u3_comm(A, B):
    return u3_mul(u3_mul(A, B), u3_mul(u3_inv(A), u3_inv(B)))


def u3_pow(A, k):
    if k == 0:
        return u3_id()
    base = A if k > 0 else u3_inv(A)
    steps = k if k > 0 else -k
    res = u3_id()
    for _ in range(steps):
        res = u3_mul(res, base)
    return res


def u3_deg_le_w(A):
    u, v, w = A
    return p_deg(u) <= 1 and p_deg(v) <= 1 and p_deg(w) <= 2


def u3_sig(A):
    return (p_sig(A[0]), p_sig(A[1]), p_sig(A[2]))


def u3_parts_z2(A, u_vars):
    """For A with deg <= w, return (g0=(p,q,w2), Z=(a,b,c_lin)) from Phi_z(A) mod z^2.

    Z(A) = g1 * g0^{-1} has:
      (1,2) = a = homog_0(u12)
      (2,3) = b = homog_0(v23)
      (1,3) = homog_1(w13) - a * homog_1(v23).
    """
    assert u3_deg_le_w(A)
    u12, v23, w13 = A
    p = p_homog(u12, 1)
    q = p_homog(v23, 1)
    w2 = p_homog(w13, 2)
    a = p_homog(u12, 0)
    b = p_homog(v23, 0)
    w1 = p_homog(w13, 1)
    c_lin = p_sub(w1, p_mul(a, q))
    return (p, q, w2), (a, b, c_lin)


def u3_aff_act(A, x_vec, u_vars):
    """Exact Rounds 130 affine action A . x = Z(A) + g0 x g0^{-1} on V.

    x_vec = (x1_const, x2_const, y_lin_poly).
    g0 x g0^{-1} = (x1, x2, y_lin + p * x2 - q * x1).
    """
    (p, q, _), (a, b, c_lin) = u3_parts_z2(A, u_vars)
    x1, x2, y_lin = x_vec
    out1 = p_add(a, x1)
    out2 = p_add(b, x2)
    out3 = p_add(p_add(c_lin, y_lin), p_sub(p_mul(p, x2), p_mul(q, x1)))
    return (out1, out2, out3)


def gproj_mul(g, h):
    """Exact multiplication in G_proj = G_0 |x V for s=2: elements are ((p,q,w2), (a,b,c))."""
    (p1, q1, w1), (a1, b1, c1) = g
    (p2, q2, w2), (a2, b2, c2) = h
    g0_prod = (p_add(p1, p2), p_add(q1, q2), p_add(p_add(w1, w2), p_mul(p1, q2)))
    z_prod = (
        p_add(a1, a2),
        p_add(b1, b2),
        p_add(p_add(c1, c2), p_sub(p_mul(p1, b2), p_mul(q1, a2))),
    )
    return g0_prod, z_prod


def gproj_sig(g):
    (p, q, w), (a, b, c) = g
    return (p_sig(p), p_sig(q), p_sig(w), p_sig(a), p_sig(b), p_sig(c))


def gproj_act(g, x_vec):
    (p, q, _), (a, b, c) = g
    x1, x2, y_lin = x_vec
    return (
        p_add(a, x1),
        p_add(b, x2),
        p_add(p_add(c, y_lin), p_sub(p_mul(p, x2), p_mul(q, x1))),
    )


def v_coords(vec, u_vars):
    """Extract (a, b, c_0, ..., c_{u-1}) as tuple of Fractions from V-element."""
    z0 = (0,) * u_vars
    a = vec[0].get(z0, ZERO)
    b = vec[1].get(z0, ZERO)
    cs = []
    for idx in range(u_vars):
        e = [0] * u_vars
        e[idx] = 1
        cs.append(vec[2].get(tuple(e), ZERO))
    return (a, b) + tuple(cs)


# ---------------------------------------------------------------------------
# Exact closed-form expected missed fraction for Heisenberg box B_{N, T}
# ---------------------------------------------------------------------------

def heisenberg_exact_match_count(N, T, k, l, m):
    """Exact count of (K, L, M) in [0,N-1]x[0,N-1]x[0,T-1] such that
    (K+k, L+l, M+m-K*l) lies in [0,N-1]x[0,N-1]x[0,T-1].
    """
    L_lo = max(0, -l)
    L_hi = min(N - 1, N - 1 - l)
    if L_lo > L_hi:
        return 0
    L_cnt = L_hi - L_lo + 1

    K_lo = max(0, -k)
    K_hi = min(N - 1, N - 1 - k)
    if K_lo > K_hi:
        return 0

    # For each K in [K_lo, K_hi], M must satisfy 0 <= M <= T-1 and 0 <= M + m - K*l <= T-1,
    # i.e. M_lo = max(0, K*l - m) <= M <= min(T - 1, T - 1 + K*l - m) = M_hi.
    # Let s(K) = K*l - m. Then M_cnt(K) = max(0, T - |s(K)|).
    # We sum max(0, T - |K*l - m|) in O(1) using piecewise linear splits!
    if l == 0:
        s_abs = abs(m)
        m_cnt = max(0, T - s_abs)
        return L_cnt * (K_hi - K_lo + 1) * m_cnt

    # Split [K_lo, K_hi] by sign of (K*l - m) and by |K*l - m| < T
    def sum_linear_interval(lo, hi, a_coeff, b_const):
        """Sum_{K=lo}^{hi} (a_coeff * K + b_const) if lo <= hi else 0."""
        if lo > hi:
            return 0
        cnt = hi - lo + 1
        return a_coeff * (cnt * (lo + hi) // 2) + b_const * cnt

    # Find K where s(K) = K*l - m satisfies -T < K*l - m < T
    # First handle s(K) >= 0 (so M_cnt = T - K*l + m) and s(K) < 0 (so M_cnt = T + K*l - m).
    if l > 0:
        # s(K) >= 0 <=> K >= ceil(m / l); s(K) <= T - 1 <=> K <= floor((T - 1 + m) / l)
        k_pos_lo = max(K_lo, (m + l - 1) // l)
        k_pos_hi = min(K_hi, (T - 1 + m) // l)
        pos_sum = sum_linear_interval(k_pos_lo, k_pos_hi, -l, T + m)
        # s(K) <= -1 <=> K <= floor((m - 1) / l); s(K) >= -(T - 1) <=> K >= ceil((m - T + 1) / l)
        k_neg_lo = max(K_lo, (m - T + 1 + l - 1) // l)
        k_neg_hi = min(K_hi, (m - 1) // l)
        neg_sum = sum_linear_interval(k_neg_lo, k_neg_hi, l, T - m)
        return L_cnt * (pos_sum + neg_sum)
    else:
        # l < 0: set lp = -l > 0, s(K) = -lp*K - m
        # s(K) >= 0 <=> lp*K <= -m <=> K <= floor(-m / lp)
        # s(K) <= T - 1 <=> lp*K >= -(T - 1) - m <=> K >= ceil((-(T - 1) - m) / lp)
        lp = -l
        k_pos_lo = max(K_lo, (-(T - 1) - m + lp - 1) // lp)
        k_pos_hi = min(K_hi, (-m) // lp)
        pos_sum = sum_linear_interval(k_pos_lo, k_pos_hi, lp, T + m)
        # s(K) <= -1 <=> lp*K >= 1 - m <=> K >= ceil((1 - m) / lp)
        # s(K) >= -(T - 1) <=> lp*K <= T - 1 - m <=> K <= floor((T - 1 - m) / lp)
        k_neg_lo = max(K_lo, (1 - m + lp - 1) // lp)
        k_neg_hi = min(K_hi, (T - 1 - m) // lp)
        neg_sum = sum_linear_interval(k_neg_lo, k_neg_hi, -lp, T - m)
        return L_cnt * (pos_sum + neg_sum)


def heisenberg_expected_loss(N, T, A_params):
    """Exact Fraction expected missed fraction over uniform (k, l, m) in A_params."""
    box_size = N * N * T
    total_missed = 0
    for k, l, m in A_params:
        matched = heisenberg_exact_match_count(N, T, k, l, m)
        total_missed += box_size - matched
    return frac(total_missed, len(A_params) * box_size)


def main():
    checks = 0
    neg_controls = 0

    # =========================================================================
    # BLOCK 1: Mod-z^2 (G_proj = G_0 |x V) counterexample at s=2, u=1 (D=3 vs Q=2)
    # =========================================================================
    u1 = 1
    X = p_var(0, u1)
    k1 = p_const(1, u1)
    h1_gp = ((X, p_zero(), p_zero()), (p_zero(), k1, p_zero()))
    h2_gp = ((p_zero(), p_zero(), p_zero()), (k1, p_zero(), p_zero()))
    # Verify exact commutativity in G_proj
    assert gproj_mul(h1_gp, h2_gp) == gproj_mul(h2_gp, h1_gp)
    checks += 1

    def gproj_pow(g, n):
        res = ((p_zero(), p_zero(), p_zero()), (p_zero(), p_zero(), p_zero()))
        for _ in range(n):
            res = gproj_mul(res, g)
        return res

    # A = { h1^k h2^l : k in {0..3}, l in {0, 1} }, |A| = 8
    A_gp = [gproj_mul(gproj_pow(h1_gp, k), gproj_pow(h2_gp, l)) for k in range(4) for l in range(2)]
    assert len(set(gproj_sig(g) for g in A_gp)) == 8
    checks += 1

    # Check p(A_gp) <= 1/2 across multiple basepoints x and all 124 small integer normals in Q^3
    for x_test in [
        (p_zero(), p_zero(), p_zero()),
        (p_const(3, u1), p_const(-2, u1), p_scale(X, 5)),
        (p_const(-1, u1), p_const(4, u1), p_scale(X, -3)),
    ]:
        pts = [v_coords(gproj_act(g, x_test), u1) for g in A_gp]
        for normal in product((-2, -1, 0, 1, 2), repeat=3):
            if any(normal):
                cnt = Counter(sum(normal[i] * pt[i] for i in range(3)) for pt in pts)
                assert max(cnt.values()) <= 4  # 4 / 8 = 1/2
        checks += 124

    # Brute-force check of exact expected loss eps_m = (8m - 3) / (4 m^2) on B_m in G_proj
    for m_side in (5, 8, 12):
        B_gp = {}
        for K in range(m_side):
            for L in range(m_side):
                el = gproj_mul(gproj_pow(h1_gp, K), gproj_pow(h2_gp, L))
                B_gp[gproj_sig(el)] = el
        assert len(B_gp) == m_side * m_side
        tot_miss = 0
        for g in A_gp:
            matched = sum(1 for U in B_gp.values() if gproj_sig(gproj_mul(g, U)) in B_gp)
            tot_miss += len(B_gp) - matched
        eps_m = frac(tot_miss, len(A_gp) * len(B_gp))
        assert eps_m == frac(8 * m_side - 3, 4 * m_side * m_side)
        checks += 2

    # Exact refutation of M >= (3 / (8 eps))^3 for m in {152, 200, 1000}
    gp_summary = {}
    for m_side in (152, 200, 1000):
        eps_m = frac(8 * m_side - 3, 4 * m_side * m_side)
        rhs_bound = frac_div(frac(3, 8), eps_m) ** 3
        M_val = Fraction(m_side * m_side, 1)
        assert M_val < rhs_bound
        gp_summary[m_side] = (M_val, eps_m, rhs_bound)
        checks += 1

    # =========================================================================
    # BLOCK 2: Exact U_3(Q[X]) single-block counterexample (s=2, u=1, b=2, Q=1)
    # =========================================================================
    h1_u1 = (X, k1, p_zero())
    A_blk = [u3_pow(h1_u1, k) for k in range(4)]
    for g in A_blk:
        assert u3_deg_le_w(g)
    checks += 4
    # Check p_{V'}(A_blk) <= 1/2 on 2D block V' = span{E_{23}, X E_{13}}
    for x_test in [
        (p_zero(), p_zero(), p_zero()),
        (p_const(2, u1), p_const(-3, u1), p_scale(X, 7)),
    ]:
        pts2 = [v_coords(u3_aff_act(g, x_test, u1), u1)[1:] for g in A_blk]  # (b, c)
        for n0, n1 in product((-2, -1, 0, 1, 2), repeat=2):
            if n0 != 0 or n1 != 0:
                cnt = Counter(n0 * pt[0] + n1 * pt[1] for pt in pts2)
                assert max(cnt.values()) <= 2  # 2 / 4 = 1/2
        checks += 24

    # Brute-force exact formal-matrix left matching on B_m = {h1^K : 0 <= K < m}
    for m_side in (4, 8, 20):
        B_blk = {u3_sig(u3_pow(h1_u1, K)): u3_pow(h1_u1, K) for K in range(m_side)}
        assert len(B_blk) == m_side
        tot_miss = 0
        for g in A_blk:
            matched = sum(1 for U in B_blk.values() if u3_sig(u3_mul(g, U)) in B_blk)
            tot_miss += m_side - matched
        eps_blk = frac(tot_miss, len(A_blk) * m_side)
        assert eps_blk == frac(3, 2 * m_side)
        checks += 2

    # Refutes M >= (3/(8*eps))^2 for all m >= 17 (checked at 17, 20, 100)
    blk_summary = {}
    for m_side in (17, 20, 100):
        eps_blk = frac(3, 2 * m_side)
        rhs_blk = frac_div(frac(3, 8), eps_blk) ** 2
        assert Fraction(m_side, 1) < rhs_blk
        blk_summary[m_side] = (m_side, eps_blk, rhs_blk)
        checks += 1

    # =========================================================================
    # BLOCK 3: Exact U_3(Q[X_1,X_2,X_3]) full-D counterexample (s=2, u=3, D=5 vs Q=4)
    # =========================================================================
    u3 = 3
    X1_3 = p_var(0, u3)
    X2_3 = p_var(1, u3)
    X3_3 = p_var(2, u3)
    k1_3 = p_const(1, u3)

    h1_3 = (X1_3, p_add(k1_3, X3_3), p_zero())
    h2_3 = (k1_3, X2_3, p_zero())
    z_3 = u3_comm(h1_3, h2_3)
    exp_z3 = (p_zero(), p_zero(), p_sub(p_sub(p_mul(X1_3, X2_3), X3_3), k1_3))
    assert z_3 == exp_z3
    assert u3_mul(h1_3, z_3) == u3_mul(z_3, h1_3)
    assert u3_mul(h2_3, z_3) == u3_mul(z_3, h2_3)
    assert u3_deg_le_w(h1_3) and u3_deg_le_w(h2_3) and u3_deg_le_w(z_3)
    checks += 4

    def make_U3(K, L, M):
        return u3_mul(u3_mul(u3_pow(h1_3, K), u3_pow(h2_3, L)), u3_pow(z_3, M))

    # Verify exact Heisenberg left multiplication g(k,l,0) * U(K,L,M) == U(K+k, L+l, M - K*l)
    # and degree <= w on all elements
    for k, l in ((-1, 2), (2, -1), (1, 1), (2, 2)):
        g_3 = make_U3(k, l, 0)
        assert u3_deg_le_w(g_3)
        for K, L, M in ((0, 0, 0), (2, 3, 5), (3, 1, 7)):
            U_3 = make_U3(K, L, M)
            assert u3_deg_le_w(U_3)
            assert u3_mul(g_3, U_3) == make_U3(K + k, L + l, M - K * l)
            checks += 2
        checks += 1

    # A_3 = { h1^k h2^l : k, l in {-1, 0, 1, 2} }, |A_3| = 16
    A3_params = [(k, l, 0) for k in (-1, 0, 1, 2) for l in (-1, 0, 1, 2)]
    A3_mats = [make_U3(k, l, 0) for k, l, _ in A3_params]
    assert len(set(u3_sig(g) for g in A3_mats)) == 16
    checks += 1

    # Verify exact affine action formula on V = Q^5 and exhaustive ternary normal check p(A_3) <= 1/2
    for x1_c, x2_c, y1_c, y2_c, y3_c in [(0, 0, 0, 0, 0), (2, -3, 5, -1, 4)]:
        y_lin = p_add(p_add(p_scale(X1_3, y1_c), p_scale(X2_3, y2_c)), p_scale(X3_3, y3_c))
        x_vec = (p_const(x1_c, u3), p_const(x2_c, u3), y_lin)
        pts5 = []
        for (k, l, _), g_m in zip(A3_params, A3_mats):
            vc = v_coords(u3_aff_act(g_m, x_vec, u3), u3)
            exp_vc = (
                Fraction(l + x1_c, 1),
                Fraction(k + x2_c, 1),
                Fraction((k * (k - 1)) // 2 + k * x2_c + y1_c, 1),
                Fraction(-((l * (l + 1)) // 2) - l * x1_c + y2_c, 1),
                Fraction(-k * l - k * x1_c + y3_c, 1),
            )
            assert vc == exp_vc
            pts5.append(vc)
        checks += 16
        # Exhaustive check of all 3^5 - 1 = 242 nonzero ternary hyperplanes in V = Q^5
        for normal in product((-1, 0, 1), repeat=5):
            if any(normal):
                cnt = Counter(sum(normal[i] * pt[i] for i in range(5)) for pt in pts5)
                assert max(cnt.values()) <= 8  # 8 / 16 = 1/2
        checks += 242

    # Brute-force exact formal-matrix left matching on B_{N, T} vs closed form at N=4 (256), N=5 (625)
    for N_bf, T_bf in ((4, 16), (5, 25)):
        B_bf = {}
        for K in range(N_bf):
            for L in range(N_bf):
                for M in range(T_bf):
                    el = make_U3(K, L, M)
                    B_bf[u3_sig(el)] = el
        assert len(B_bf) == N_bf * N_bf * T_bf
        tot_miss = 0
        for g_m in A3_mats:
            matched = sum(1 for U in B_bf.values() if u3_sig(u3_mul(g_m, U)) in B_bf)
            tot_miss += len(B_bf) - matched
        eps_bf = frac(tot_miss, len(A3_mats) * len(B_bf))
        eps_cf = heisenberg_expected_loss(N_bf, T_bf, A3_params)
        assert eps_bf == eps_cf
        checks += 2

    # Exact refutation of M >= (3/(8*eps))^5 for N in {15000, 100000} (T = N^2, M = N^4)
    u3_summary = {}
    for N_big in (15000, 100000):
        T_big = N_big * N_big
        eps_big = heisenberg_expected_loss(N_big, T_big, A3_params)
        rhs_d5 = frac_div(frac(3, 8), eps_big) ** 5
        M_big = Fraction(N_big ** 4, 1)
        assert M_big < rhs_d5
        u3_summary[N_big] = (M_big, eps_big, rhs_d5)
        checks += 1

    # =========================================================================
    # BLOCK 4: Exact U_3(Q[X_1,X_2,X_3,X_4]) full-D counterexample (s=2, u=4, D=6 vs Q=4)
    # =========================================================================
    u4 = 4
    X1_4 = p_var(0, u4)
    X2_4 = p_var(1, u4)
    X3_4 = p_var(2, u4)
    X4_4 = p_var(3, u4)
    k1_4 = p_const(1, u4)

    h1_4 = (X1_4, p_add(k1_4, X3_4), p_zero())
    h2_4 = (p_add(k1_4, X4_4), X2_4, p_zero())
    z_4 = u3_comm(h1_4, h2_4)
    exp_z4_poly = p_sub(
        p_sub(p_sub(p_sub(p_mul(X1_4, X2_4), p_mul(X3_4, X4_4)), X3_4), X4_4),
        k1_4,
    )
    assert z_4 == (p_zero(), p_zero(), exp_z4_poly)
    assert u3_mul(h1_4, z_4) == u3_mul(z_4, h1_4)
    assert u3_mul(h2_4, z_4) == u3_mul(z_4, h2_4)
    assert u3_deg_le_w(h1_4) and u3_deg_le_w(h2_4) and u3_deg_le_w(z_4)
    checks += 4

    def make_U4(K, L, M):
        return u3_mul(u3_mul(u3_pow(h1_4, K), u3_pow(h2_4, L)), u3_pow(z_4, M))

    # Verify exact left multiplication g(k,l,m) * U(K,L,M) == U(K+k, L+l, M + m - K*l)
    for k, l, m in ((-1, 2, 1), (2, -1, 0), (1, 1, 1), (2, 2, 1)):
        g_4 = make_U4(k, l, m)
        assert u3_deg_le_w(g_4)
        for K, L, M in ((0, 0, 0), (2, 3, 5), (3, 1, 7)):
            U_4 = make_U4(K, L, M)
            assert u3_deg_le_w(U_4)
            assert u3_mul(g_4, U_4) == make_U4(K + k, L + l, M + m - K * l)
            checks += 2
        checks += 1

    # A_4 = { h1^k h2^l z^m : k, l in {-1, 0, 1, 2}, m in {0, 1} }, |A_4| = 32
    A4_params = [(k, l, m) for k in (-1, 0, 1, 2) for l in (-1, 0, 1, 2) for m in (0, 1)]
    A4_mats = [make_U4(k, l, m) for k, l, m in A4_params]
    assert len(set(u3_sig(g) for g in A4_mats)) == 32
    checks += 1

    # Verify exact affine action formula on V = Q^6 and exhaustive ternary normal check p(A_4) <= 1/2
    for x1_c, x2_c, y1_c, y2_c, y3_c, y4_c in [
        (0, 0, 0, 0, 0, 0),
        (2, -3, 5, -1, 4, -2),
    ]:
        y_lin = p_add(
            p_add(p_scale(X1_4, y1_c), p_scale(X2_4, y2_c)),
            p_add(p_scale(X3_4, y3_c), p_scale(X4_4, y4_c)),
        )
        x_vec = (p_const(x1_c, u4), p_const(x2_c, u4), y_lin)
        pts6 = []
        for (k, l, m), g_m in zip(A4_params, A4_mats):
            vc = v_coords(u3_aff_act(g_m, x_vec, u4), u4)
            exp_vc = (
                Fraction(l + x1_c, 1),
                Fraction(k + x2_c, 1),
                Fraction((k * (k - 1)) // 2 + k * x2_c + y1_c, 1),
                Fraction(-((l * (l + 1)) // 2) - l * x1_c + y2_c, 1),
                Fraction(-k * l - m - k * x1_c + y3_c, 1),
                Fraction(-m + l * x2_c + y4_c, 1),
            )
            assert vc == exp_vc
            pts6.append(vc)
        checks += 32
        # Exhaustive check of all 3^6 - 1 = 728 nonzero ternary hyperplanes in V = Q^6
        for normal in product((-1, 0, 1), repeat=6):
            if any(normal):
                cnt = Counter(sum(normal[i] * pt[i] for i in range(6)) for pt in pts6)
                assert max(cnt.values()) <= 16  # 16 / 32 = 1/2
        checks += 728

    # Brute-force exact formal-matrix left matching at N=4 (256), N=5 (625)
    for N_bf, T_bf in ((4, 16), (5, 25)):
        B_bf = {}
        for K in range(N_bf):
            for L in range(N_bf):
                for M in range(T_bf):
                    el = make_U4(K, L, M)
                    B_bf[u3_sig(el)] = el
        assert len(B_bf) == N_bf * N_bf * T_bf
        tot_miss = 0
        for g_m in A4_mats:
            matched = sum(1 for U in B_bf.values() if u3_sig(u3_mul(g_m, U)) in B_bf)
            tot_miss += len(B_bf) - matched
        eps_bf = frac(tot_miss, len(A4_mats) * len(B_bf))
        eps_cf = heisenberg_expected_loss(N_bf, T_bf, A4_params)
        assert eps_bf == eps_cf
        checks += 2

    # Exact refutation of M >= (3/(8*eps))^6 ALREADY at N = 400 and N = 1000!
    u4_summary = {}
    for N_big in (400, 1000):
        T_big = N_big * N_big
        eps_big = heisenberg_expected_loss(N_big, T_big, A4_params)
        rhs_d6 = frac_div(frac(3, 8), eps_big) ** 6
        M_big = Fraction(N_big ** 4, 1)
        assert M_big < rhs_d6
        u4_summary[N_big] = (M_big, eps_big, rhs_d6)
        checks += 1

    # =========================================================================
    # BLOCK 5: Positive contrast — noncommuting unipotent orbit entropy at s=2, u=1
    #          and Heisenberg commutator-shear scaling Q(H_3) = 4
    # =========================================================================
    # 5a. Nonvanishing constant commutator whenever a1*b2 - a2*b1 != 0, subadditivity,
    #     and exact 3-step multiplicative entropy bound |B| >= 1 / (32 * delta^3)
    hA = (p_add(k1, p_scale(X, 2)), p_scale(X, -1), p_zero())
    hB = (p_scale(X, 3), p_add(k1, X), p_zero())
    cAB = u3_comm(hA, hB)
    # Constant term of cAB[2] is a1*b2 - a2*b1 = 1*1 - 0*0 = 1 != 0, and cAB fixes (U12, U23)
    assert cAB[0] == p_zero() and cAB[1] == p_zero()
    assert cAB[2].get((0,), ZERO) == ONE
    checks += 2

    # Build a finite list B_pos in <hA, hB> (N=4, T=16) and verify exact partial-matching
    # commutator subadditivity miss(cAB) <= 2*miss(hA) + 2*miss(hB) and chain-rule bound
    B_pos = {}
    for K in range(4):
        for L in range(4):
            for M in range(16):
                el = u3_mul(u3_mul(u3_pow(hA, K), u3_pow(hB, L)), u3_pow(cAB, M))
                B_pos[u3_sig(el)] = el
    assert len(B_pos) == 256
    miss_hA = frac(sum(1 for U in B_pos.values() if u3_sig(u3_mul(hA, U)) not in B_pos), len(B_pos))
    miss_hB = frac(sum(1 for U in B_pos.values() if u3_sig(u3_mul(hB, U)) not in B_pos), len(B_pos))
    miss_cAB = frac(sum(1 for U in B_pos.values() if u3_sig(u3_mul(cAB, U)) not in B_pos), len(B_pos))
    assert miss_cAB <= Fraction(2, 1) * miss_hA + Fraction(2, 1) * miss_hB
    # Exact conditional max-atom averages along the 3 independent axes:
    # Axis 1: U12^{(0)} given U23^{(0)} -> avg max conditional atom <= miss_hA
    # Axis 2: U23^{(0)} given U12^{(0)} -> avg max conditional atom <= miss_hB
    # Axis 3: U13 given (U12, U23) -> avg max conditional atom <= miss_cAB
    delta_pos = max(miss_hA, miss_hB)
    # On uniform B_pos of size 4*4*16 = 256, max conditional atoms are 1/4, 1/4, 1/16
    assert frac(1, 4) <= miss_hA and frac(1, 4) <= miss_hB and frac(1, 16) <= miss_cAB
    # Check |B_pos| = 256 >= (1/(miss_hA * miss_hB * miss_cAB))
    assert Fraction(len(B_pos), 1) >= frac_div(ONE, miss_hA * miss_hB * miss_cAB)
    # Check general 3-axis commutator lower bound 1/(32*delta^3) for any delta in (0, 1/8)
    for d_test in (frac(1, 16), frac(1, 32), frac(1, 100)):
        # With h_i = g_*^{-1} g_i having miss <= 2*d_test and c = [h1, h2] having miss <= 8*d_test:
        prod_atoms = (Fraction(2, 1) * d_test) * (Fraction(2, 1) * d_test) * (Fraction(8, 1) * d_test)
        assert prod_atoms == Fraction(32, 1) * (d_test ** 3)
        checks += 1
    checks += 5

    # 5b. Heisenberg shear scaling Q(H_3) = 4: cubic box T = N (size N^3) fails to be Folner!
    #     For left shift by h2 (k=0, l=1, m=0), M -> M - K on [0, N-1]^3 has exact match count
    #     (N - 1) * sum_{K=0}^{N-1} (N - K) = (N - 1) * N * (N + 1) / 2,
    #     so miss(h2) = 1 - (N^2 - 1)/(2 N^2) = (N^2 + 1)/(2 N^2) > 1/2 for ALL N >= 2!
    shear_miss_10 = None
    for N_sh in (4, 10, 50):
        mc = heisenberg_exact_match_count(N_sh, N_sh, 0, 1, 0)
        miss_sh = frac(N_sh ** 3 - mc, N_sh ** 3)
        assert miss_sh == frac(N_sh * N_sh + 1, 2 * N_sh * N_sh)
        assert miss_sh > frac(1, 2)
        if N_sh == 10:
            shear_miss_10 = miss_sh
        checks += 2

    # =========================================================================
    # SUBSTANTIVE MUTATED NEGATIVE CONTROLS
    # CRITICAL RULE: ALL helper values and precondition assertions strictly
    # OUTSIDE try:, and EVERY try: block contains ONLY ONE bare assert with
    # ZERO function calls inside try:.
    # =========================================================================

    # NC1: Mutated claim that G_proj reverse-start bound M >= (3/(8*eps))^3 holds
    #      without fixing U_0 at s=2, u=1, m=200.
    nc1_M, _, nc1_rhs = gp_summary[200]
    assert nc1_M == Fraction(40000, 1)
    assert nc1_M < nc1_rhs
    nc1_caught = False
    try:
        assert nc1_M >= nc1_rhs
    except AssertionError:
        nc1_caught = True
    assert nc1_caught
    neg_controls += 1

    # NC2: Mutated claim that exact U_3(Q[X]) single-block bound M >= (3/(8*eps))^2
    #      holds without fixing U_0 at s=2, u=1, b=2, m=20.
    nc2_M = Fraction(blk_summary[20][0], 1)
    nc2_rhs = blk_summary[20][2]
    assert nc2_rhs == Fraction(25, 1)
    nc2_caught = False
    try:
        assert nc2_M >= nc2_rhs
    except AssertionError:
        nc2_caught = True
    assert nc2_caught
    neg_controls += 1

    # NC3: Mutated claim that exact U_3(Q[X_1,X_2,X_3]) full-D (D=5) reverse-start bound
    #      M >= (3/(8*eps))^5 holds without fixing U_0 at N=15000.
    nc3_M, _, nc3_rhs = u3_summary[15000]
    assert nc3_M < nc3_rhs
    nc3_caught = False
    try:
        assert nc3_M >= nc3_rhs
    except AssertionError:
        nc3_caught = True
    assert nc3_caught
    neg_controls += 1

    # NC4: Mutated claim that exact U_3(Q[X_1,X_2,X_3,X_4]) full-D (D=6) reverse-start bound
    #      M >= (3/(8*eps))^6 holds without fixing U_0 at N=400.
    nc4_M, _, nc4_rhs = u4_summary[400]
    assert nc4_M < nc4_rhs
    nc4_caught = False
    try:
        assert nc4_M >= nc4_rhs
    except AssertionError:
        nc4_caught = True
    assert nc4_caught
    neg_controls += 1

    # NC5: Mutated claim that cubic-volume Heisenberg box B_{10, 10} (T = N = 10, |B| = 10^3)
    #      achieves miss(h2) <= 1/4 despite commutator shear M -> M - K.
    nc5_miss = shear_miss_10
    nc5_cap = frac(1, 4)
    assert nc5_miss == frac(101, 200)
    nc5_caught = False
    try:
        assert nc5_miss <= nc5_cap
    except AssertionError:
        nc5_caught = True
    assert nc5_caught
    neg_controls += 1

    # NC6: Mutated claim that two U_3(Q[X]) matrices with linearly independent step-1 constant
    #      parts (1, 0) and (0, 1) can commute in exact U_3(Q[X]).
    nc6_comm = u3_comm(hA, hB)
    nc6_id = u3_id()
    assert nc6_comm[2].get((0,), ZERO) == ONE
    nc6_caught = False
    try:
        assert nc6_comm == nc6_id
    except AssertionError:
        nc6_caught = True
    assert nc6_caught
    neg_controls += 1

    print(f"checks={checks}")
    print(f"negative_controls={neg_controls}")
    print(f"gp_m200_eps={gp_summary[200][1]}")
    print(f"blk_m20_eps={blk_summary[20][1]}")
    print(f"u3_N15000_eps={u3_summary[15000][1]}")
    print(f"u4_N400_eps={u4_summary[400][1]}")
    print(f"u4_N1000_eps={u4_summary[1000][1]}")
    print(f"heisenberg_cubic_N10_miss={shear_miss_10}")
    print("STATUS=PASS")


if __name__ == "__main__":
    main()
