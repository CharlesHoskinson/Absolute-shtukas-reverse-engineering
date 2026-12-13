"""Smooth metrics and the Bott–Chern remainder. See Metric.md for assumptions."""

from fractions import Fraction as F
from math import gcd


# ---------------------------------------------------------------------------
# Minimal exact algebraic helpers (Q polynomials, Q[i], Q matrices, Q multivariate polys)
# ---------------------------------------------------------------------------

def poly_trim(p):
    p = list(p)
    while len(p) > 1 and p[-1] == 0:
        p.pop()
    return p


def poly_add(a, b):
    n = max(len(a), len(b))
    out = [F(0)] * n
    for i, c in enumerate(a):
        out[i] += c
    for i, c in enumerate(b):
        out[i] += c
    return poly_trim(out)


def poly_sub(a, b):
    return poly_add(a, [-c for c in b])


def poly_mul(a, b):
    out = [F(0)] * (len(a) + len(b) - 1)
    for i, ca in enumerate(a):
        for j, cb in enumerate(b):
            out[i + j] += ca * cb
    return poly_trim(out)


def poly_deriv(p):
    if len(p) <= 1:
        return [F(0)]
    return poly_trim([F(i) * p[i] for i in range(1, len(p))])


def poly_eval(p, x):
    acc = F(0)
    for c in reversed(p):
        acc = acc * x + c
    return acc


def poly_int(p, a, b):
    """Exact definite integral of polynomial p(x) over [a, b]."""
    anti = [F(0)] + [p[i] / F(i + 1) for i in range(len(p))]
    return poly_eval(anti, b) - poly_eval(anti, a)


def poly_compose_linear(p, m, k):
    """Exact polynomial p(m*x + k)."""
    lin = [F(k), F(m)]
    res = [F(0)]
    power = [F(1)]
    for c in p:
        res = poly_add(res, [c * x for x in power])
        power = poly_mul(power, lin)
    return poly_trim(res)


# Exact Gaussian rationals Q[i] represented as (re, im) pairs of Fraction
def qi(re, im=0):
    return (F(re), F(im))


def qi_add(x, y):
    return (x[0] + y[0], x[1] + y[1])


def qi_sub(x, y):
    return (x[0] - y[0], x[1] - y[1])


def qi_mul(x, y):
    return (x[0] * y[0] - x[1] * y[1], x[0] * y[1] + x[1] * y[0])


def qi_conj(x):
    return (x[0], -x[1])


def qi_norm_sq(x):
    return x[0] * x[0] + x[1] * x[1]


def qi_div(x, y):
    ns = qi_norm_sq(y)
    assert ns != 0
    num = qi_mul(x, qi_conj(y))
    return (num[0] / ns, num[1] / ns)


def qi_mat_mul(A, B):
    m, k = len(A), len(A[0])
    assert len(B) == k
    n = len(B[0])
    out = [[qi(0) for _ in range(n)] for _ in range(m)]
    for i in range(m):
        for j in range(n):
            s = qi(0)
            for t in range(k):
                s = qi_add(s, qi_mul(A[i][t], B[t][j]))
            out[i][j] = s
    return out


def qi_mat_conj_t(A):
    m, n = len(A), len(A[0])
    return [[qi_conj(A[i][j]) for i in range(m)] for j in range(n)]


# Exact Q matrix algebra
def mat_mul(A, B):
    m, k = len(A), len(A[0])
    assert len(B) == k
    n = len(B[0])
    return [[sum(A[i][t] * B[t][j] for t in range(k)) for j in range(n)] for i in range(m)]


def mat_T(A):
    m, n = len(A), len(A[0])
    return [[A[i][j] for i in range(m)] for j in range(n)]


def mat_add(A, B):
    return [[A[i][j] + B[i][j] for j in range(len(A[0]))] for i in range(len(A))]


def mat_sub(A, B):
    return [[A[i][j] - B[i][j] for j in range(len(A[0]))] for i in range(len(A))]


def mat_scale(c, A):
    return [[c * x for x in row] for row in A]


def mat_eye(n):
    return [[F(1) if i == j else F(0) for j in range(n)] for i in range(n)]


def mat_zero(m, n):
    return [[F(0) for _ in range(n)] for _ in range(m)]


def mat_trace(A):
    assert len(A) == len(A[0])
    return sum((A[i][i] for i in range(len(A))), F(0))


def mat_det(A):
    n = len(A)
    assert all(len(row) == n for row in A)
    M = [[F(x) for x in row] for row in A]
    det = F(1)
    for col in range(n):
        piv = None
        for r in range(col, n):
            if M[r][col] != 0:
                piv = r
                break
        if piv is None:
            return F(0)
        if piv != col:
            M[col], M[piv] = M[piv], M[col]
            det = -det
        pv = M[col][col]
        det *= pv
        for r in range(col + 1, n):
            fac = M[r][col] / pv
            for c in range(col, n):
                M[r][c] -= fac * M[col][c]
    return det


def mat_inv(A):
    n = len(A)
    M = [[F(A[i][j]) for j in range(n)] + [F(1) if i == j else F(0) for j in range(n)] for i in range(n)]
    for col in range(n):
        piv = None
        for r in range(col, n):
            if M[r][col] != 0:
                piv = r
                break
        assert piv is not None, "Singular matrix"
        if piv != col:
            M[col], M[piv] = M[piv], M[col]
        pv = M[col][col]
        M[col] = [x / pv for x in M[col]]
        for r in range(n):
            if r != col and M[r][col] != 0:
                fac = M[r][col]
                M[r] = [M[r][c] - fac * M[col][c] for c in range(2 * n)]
    return [row[n:] for row in M]


def mat_rank(A):
    if not A or not A[0]:
        return 0
    m, n = len(A), len(A[0])
    M = [[F(x) for x in row] for row in A]
    r = 0
    for col in range(n):
        piv = None
        for i in range(r, m):
            if M[i][col] != 0:
                piv = i
                break
        if piv is None:
            continue
        M[r], M[piv] = M[piv], M[r]
        pv = M[r][col]
        for i in range(r + 1, m):
            fac = M[i][col] / pv
            for j in range(col, n):
                M[i][j] -= fac * M[r][j]
        r += 1
        if r == m:
            break
    return r


def mat_is_spd(A):
    """Exact Sylvester criterion for symmetric positive definiteness over Q."""
    n = len(A)
    if any(A[i][j] != A[j][i] for i in range(n) for j in range(n)):
        return False
    return all(mat_det([[A[i][j] for j in range(k)] for i in range(k)]) > 0 for k in range(1, n + 1))


def block_diag(blocks):
    total = sum(len(B) for B in blocks)
    out = mat_zero(total, total)
    off = 0
    for B in blocks:
        s = len(B)
        for i in range(s):
            for j in range(s):
                out[off + i][off + j] = B[i][j]
        off += s
    return out


# Multivariate polynomial algebra over Q: dict[tuple[tuple[str, int], ...], Fraction]
def mv_clean(p):
    return {k: v for k, v in p.items() if v != 0}


def mv_var(name, coeff=1):
    return mv_clean({((name, 1),): F(coeff)})


def mv_const(c):
    return mv_clean({(): F(c)})


def mv_add(a, b):
    out = dict(a)
    for k, v in b.items():
        out[k] = out.get(k, F(0)) + v
    return mv_clean(out)


def mv_sub(a, b):
    out = dict(a)
    for k, v in b.items():
        out[k] = out.get(k, F(0)) - v
    return mv_clean(out)


def mv_scale(c, a):
    c = F(c)
    if c == 0:
        return {}
    return mv_clean({k: c * v for k, v in a.items()})


def mv_mul(a, b):
    out = {}
    for ka, va in a.items():
        for kb, vb in b.items():
            d = dict(ka)
            for name, exp in kb:
                d[name] = d.get(name, 0) + exp
            key = tuple(sorted((n, e) for n, e in d.items() if e != 0))
            out[key] = out.get(key, F(0)) + va * vb
    return mv_clean(out)


def mv_sub_vars(p, subs):
    """Substitute each variable name in subs with a multivariate polynomial."""
    res = {}
    for mon, coeff in p.items():
        term = mv_const(coeff)
        for name, exp in mon:
            base = subs[name] if name in subs else mv_var(name)
            for _ in range(exp):
                term = mv_mul(term, base)
        res = mv_add(res, term)
    return mv_clean(res)


# Number-theoretic helpers
def factor_int(n):
    n = abs(n)
    assert n > 0
    out = {}
    i = 2
    while i * i <= n:
        while n % i == 0:
            out[i] = out.get(i, 0) + 1
            n //= i
        i += 1
    if n > 1:
        out[n] = 1
    return out


def ord_p(x, p):
    x = F(x)
    assert x != 0
    def v(n):
        k = 0
        while n % p == 0:
            k += 1
            n //= p
        return k
    return v(abs(x.numerator)) - v(x.denominator)


def circ_dist(u, v):
    d1 = (u - v) % 1
    d2 = (v - u) % 1
    return d1 if d1 <= d2 else d2


def ir42_data(a, b, theta, lam, alpha, beta):
    """Compute exact IR42 invariants: m_p dictionary and exact separation verification."""
    assert a > 0 and b > 0 and gcd(a, b) == 1
    d = len(lam)
    assert d >= 2 and len(theta) == d
    assert 0 < alpha <= 1 and 0 < beta <= 1
    assert all(x != 0 for x in lam)
    sep_req = (alpha + beta) / F(d)
    for i in range(d):
        for j in range(i):
            assert circ_dist(theta[i], theta[j]) >= sep_req
    c = a + b
    z = F(-a, b)
    primes = set()
    for x in [F(a), F(b), F(c)] + list(lam):
        primes.update(factor_int(abs(x.numerator)))
        primes.update(factor_int(x.denominator))
    for i in range(d):
        for j in range(i):
            diff = lam[i] - lam[j]
            if diff != 0:
                primes.update(factor_int(abs(diff.numerator)))
                primes.update(factor_int(diff.denominator))
    m_map = {}
    for p in sorted(primes):
        vals = [ord_p(x, p) for x in lam]
        if (a * b) % p == 0:
            vz = ord_p(z, p)
            mp = min(v - th * vz for v, th in zip(vals, theta))
        else:
            cap = alpha * ord_p(c, p)
            minima = []
            for idx, (x, v) in enumerate(zip(lam, vals)):
                cands = [v + cap] + [ord_p(lam[j] - x, p) for j in range(d) if lam[j] != x]
                minima.append(min(cands))
            assert len(set(minima)) == 1, "m_p must not depend on distinguished index"
            mp = minima[0]
        if mp != 0:
            m_map[p] = mp
    return c, z, m_map


def check_ir42_ineq_exact(P_sq, d, c, m_map, alpha, beta,
                          c_logd=None, c_df=None, c_f2=None, flip_H=False):
    """Exact zero-float check of IR42 eq. (3) or a mutated variant.

    IR42 (3): H >= -c_logd * log(d) - c_df * log(c) - c_f2 * log(c)
    with default coefficients c_logd = alpha/(2*beta), c_df = alpha/d, c_f2 = (d-1)*beta/(2*d).
    Exponentiating:
      if not flip_H: P * d^c_logd * c^(c_df + c_f2) >= prod_p p^(m_p)
      if flip_H:     (prod_p p^(m_p)) * d^c_logd * c^(c_df + c_f2) >= P
    We clear all rational denominators by raising to the exact common LCM power L (even).
    """
    if c_logd is None:
        c_logd = alpha / (2 * beta)
    if c_df is None:
        c_df = alpha / F(d)
    if c_f2 is None:
        c_f2 = F(d - 1, 2 * d) * beta
    c_c = c_df + c_f2
    # Clear denominators across 1/2 (for P = sqrt(P_sq)), c_logd, c_c, and all m_p.
    L = 2
    for q in [c_logd, c_c] + list(m_map.values()):
        L = L * q.denominator // gcd(L, q.denominator)
    # Build exact Fraction LHS and RHS for the L-th power.
    def rat_pow(base, exp_int):
        if exp_int >= 0:
            return F(base) ** exp_int
        return F(1) / (F(base) ** (-exp_int))

    P_pow = rat_pow(P_sq, L // 2)
    M_pow = F(1)
    for p, mp in m_map.items():
        e = int(mp * L)
        M_pow *= rat_pow(p, e)
    d_pow = rat_pow(d, int(c_logd * L))
    c_pow = rat_pow(c, int(c_c * L))
    if not flip_H:
        return P_pow * d_pow * c_pow >= M_pow
    return M_pow * d_pow * c_pow >= P_pow


# ---------------------------------------------------------------------------
# Main verification suite
# ---------------------------------------------------------------------------

def main():
    checks = 0
    neg_controls = 0

    # =======================================================================
    # MODULE 1: Cutoff spline phi_delta(u) = u * chi(u/delta)^2 (IR42 §§5-6)
    # =======================================================================
    splines = {
        "C2_quintic": ([F(1), F(0), F(0), F(-10), F(15), F(-6)], 2),
        "C3_septic": ([F(1), F(0), F(0), F(0), F(-35), F(84), F(-70), F(20)], 3),
    }
    C_chi_vals = {}
    for name, (p_t, reg) in splines.items():
        # t = 2*v + 2 maps v in [-1, -1/2] to t in [0, 1]
        chi = poly_compose_linear(p_t, 2, 2)
        assert poly_eval(chi, F(-1)) == 1
        assert poly_eval(chi, F(-1, 2)) == 0
        checks += 2
        dchi = chi
        for _ in range(reg):
            dchi = poly_deriv(dchi)
            assert poly_eval(dchi, F(-1)) == 0
            assert poly_eval(dchi, F(-1, 2)) == 0
            checks += 2
        # Nonnegativity and monotonicity on [-1, -1/2] (verify exact derivative factorization)
        dp_t = poly_deriv(p_t)
        if name == "C2_quintic":
            # dp_t = -30 * t^2 * (1 - t)^2
            fact = poly_mul([F(0), F(0), F(-30)], poly_mul([F(1), F(-1)], [F(1), F(-1)]))
            assert dp_t == fact
        else:
            # dp_t = -140 * t^3 * (1 - t)^3
            om = [F(1), F(-1)]
            fact = poly_mul([F(0), F(0), F(0), F(-140)], poly_mul(om, poly_mul(om, om)))
            assert dp_t == fact
        checks += 1
        # psi_0(v) = v * chi(v)^2
        psi0 = poly_mul([F(0), F(1)], poly_mul(chi, chi))
        psi0_p = poly_deriv(psi0)
        psi0_pp = poly_deriv(psi0_p)
        # Boundary conditions of psi_0
        assert poly_eval(psi0, F(-1)) == F(-1)
        assert poly_eval(psi0, F(-1, 2)) == F(0)
        assert poly_eval(psi0_p, F(-1)) == F(1)
        assert poly_eval(psi0_p, F(-1, 2)) == F(0)
        checks += 4
        # Total curvature integral: -int_{-1}^{-1/2} psi_0''(v) dv = 1
        tot_curv = -poly_int(psi0_pp, F(-1), F(-1, 2))
        assert tot_curv == F(1)
        checks += 1
        # Self-intersection integral: Way 1 == Way 2 == IBP == -C_chi <= -1
        way1 = poly_int(poly_mul(poly_sub(psi0, [F(0), F(1)]), psi0_pp), F(-1), F(-1, 2))
        way2 = poly_int(poly_mul(psi0, psi0_pp), F(-1), F(-1, 2))
        ibp = F(1) - poly_int(poly_mul(psi0_p, psi0_p), F(-1), F(-1, 2))
        assert way1 == way2 == ibp
        C_chi = -ibp
        assert C_chi > F(1)
        C_chi_vals[name] = C_chi
        checks += 2
        # Nested same-center cross-integral vanishes identically: int_{-1}^{-1/2} v * psi_0''(v) dv = 0
        nested_zero = poly_int(poly_mul([F(0), F(1)], psi0_pp), F(-1), F(-1, 2))
        assert nested_zero == F(0)
        checks += 1
        # Curvature c_1 = -(1/(2pi)) phi'' changes sign: psi_0''(-7/8) > 0 (c_1 < 0) and psi_0''(-5/8) < 0 (c_1 > 0)
        assert poly_eval(psi0_pp, F(-7, 8)) > 0
        assert poly_eval(psi0_pp, F(-5, 8)) < 0
        checks += 2
        # Exact linear scaling in delta for phi_delta(u) = delta * psi_0(u/delta)
        for delta in (F(1), F(1, 2), F(1, 7), F(1, 100)):
            phi_d = [delta * c for c in poly_compose_linear(psi0, F(1) / delta, 0)]
            phi_d_pp = poly_deriv(poly_deriv(phi_d))
            self_int = poly_int(poly_mul(phi_d, phi_d_pp), -delta, -delta / 2)
            assert self_int == -delta * C_chi
            checks += 1

    # =======================================================================
    # MODULE 2: Pair-bundle metric matrix H_std, H_hol & rank-r extension
    # =======================================================================
    for t_val in (F(1, 5), F(1, 3), F(1, 2), F(2, 3), F(4, 5)):
        k = (F(1) - t_val * t_val) / (F(1) + t_val * t_val)
        h = (F(1) + t_val * t_val) ** 2 / (4 * t_val * t_val)
        assert h > 1 and 0 < k < 1
        assert h * (1 - k * k) == 1
        assert h * (1 - k) == F(1) / (1 + k)
        checks += 3
        H_std = [[qi(h), qi(-h * k)], [qi(-h * k), qi(h)]]
        H_inv = [[qi(1), qi(k)], [qi(k), qi(1)]]
        assert qi_mat_mul(H_std, H_inv) == [[qi(1), qi(0)], [qi(0), qi(1)]]
        # Swap isometry tau = [[0,1],[1,0]]
        tau = [[qi(0), qi(1)], [qi(1), qi(0)]]
        assert qi_mat_mul(tau, qi_mat_mul(H_std, tau)) == H_std
        checks += 2
        for f in (qi(1, 0), qi(2, 3), qi(-5, 7)):
            C = [[qi(1), f], [qi(1), qi(0)]]
            H_hol = qi_mat_mul(qi_mat_conj_t(C), qi_mat_mul(H_std, C))
            inv_1pk = F(1) / (1 + k)
            expected = [
                [qi(2 * inv_1pk), qi(f[0] * inv_1pk, f[1] * inv_1pk)],
                [qi(f[0] * inv_1pk, -f[1] * inv_1pk), qi(h * qi_norm_sq(f))],
            ]
            assert H_hol == expected
            det_hol = qi_sub(qi_mul(H_hol[0][0], H_hol[1][1]), qi_mul(H_hol[0][1], H_hol[1][0]))
            assert det_hol == qi(h * qi_norm_sq(f))
            schur = qi_sub(H_hol[0][0], qi_div(qi_mul(H_hol[0][1], H_hol[1][0]), H_hol[1][1]))
            assert schur == qi(1)
            checks += 3

    # Multirow rank-r tensor product H_std (x) G_L (r = 2, 3) with non-diagonal SPD G_L
    for G_L in (
        [[F(3), F(1)], [F(1), F(2)]],
        [[F(4), F(1), F(-1)], [F(1), F(3), F(1)], [F(-1), F(1), F(5)]],
    ):
        r_m = len(G_L)
        assert mat_is_spd(G_L)
        k_m = F(3, 5)
        h_m = F(1) / (1 - k_m * k_m)
        H_tens = mat_zero(2 * r_m, 2 * r_m)
        tau_r = mat_zero(2 * r_m, 2 * r_m)
        for i in range(r_m):
            tau_r[i][r_m + i] = F(1)
            tau_r[r_m + i][i] = F(1)
            for j in range(r_m):
                H_tens[i][j] = h_m * G_L[i][j]
                H_tens[r_m + i][r_m + j] = h_m * G_L[i][j]
                H_tens[i][r_m + j] = -h_m * k_m * G_L[i][j]
                H_tens[r_m + i][j] = -h_m * k_m * G_L[i][j]
        assert mat_is_spd(H_tens)
        assert mat_det(H_tens) == (h_m ** r_m) * (mat_det(G_L) ** 2)
        assert mat_mul(tau_r, mat_mul(H_tens, tau_r)) == H_tens
        # Schur complement of top-left h_m * G_L block in H_tens equals G_L
        A11 = [[H_tens[i][j] for j in range(r_m)] for i in range(r_m)]
        A12 = [[H_tens[i][r_m + j] for j in range(r_m)] for i in range(r_m)]
        schur_r = mat_sub(A11, mat_mul(A12, mat_mul(mat_inv(A11), A12)))
        assert schur_r == G_L
        checks += 5

    # =======================================================================
    # MODULE 3: Exact second fundamental forms A_1, A_2 and non-split remainder
    # =======================================================================
    def check_pair_sff(h_V, h_L, k, B, dk):
        """Verify induced metrics and exact second fundamental form traces on M = V (+) L_1 (+) L_2."""
        s = len(h_V)  # rank V = d - r
        r = len(h_L)  # rank L = r
        assert mat_is_spd(h_V) and mat_is_spd(h_L)
        assert 0 < k < 1
        h = F(1) / (1 - k * k)
        # Build h_M on V (+) L_1 (+) L_2 (size s + 2r)
        n = s + 2 * r
        h_M = mat_zero(n, n)
        for i in range(s):
            for j in range(s):
                h_M[i][j] = h_V[i][j]
        for i in range(r):
            for j in range(r):
                h_M[s + i][s + j] = h * h_L[i][j]
                h_M[s + r + i][s + r + j] = h * h_L[i][j]
                h_M[s + i][s + r + j] = -h * k * h_L[i][j]
                h_M[s + r + i][s + j] = -h * k * h_L[i][j]
        assert mat_is_spd(h_M)
        # Check -B* : L_1 -> V satisfies <B v, l>_{h_L} = <v, B* l>_{h_V}
        # i.e. B_adj = h_V^{-1} B^T h_L (matrix of B* : L -> V)
        h_V_inv = mat_inv(h_V)
        h_L_inv = mat_inv(h_L)
        B_adj = mat_mul(h_V_inv, mat_mul(mat_T(B), h_L))  # s x r
        # Trace tr(B* B) = tr(B_adj B) = tr(h_V^{-1} B^T h_L B)
        tr_B = mat_trace(mat_mul(B_adj, B))

        # --- Sequence E_1: 0 -> S_1 (V (+) L_1) -> M -> L_2 -> 0 ---
        S1_cols = [[F(1) if i == j else F(0) for j in range(s + r)] for i in range(n)]
        h_Eprime = mat_mul(mat_T(S1_cols), mat_mul(h_M, S1_cols))
        assert h_Eprime == block_diag([h_V, mat_scale(h, h_L)])
        # Isometric orthogonal lift W_1 of L_2: (0, k I_r, I_r)^T
        W1 = mat_zero(n, r)
        for i in range(r):
            W1[s + i][i] = k
            W1[s + r + i][i] = F(1)
        assert mat_mul(mat_T(S1_cols), mat_mul(h_M, W1)) == mat_zero(s + r, r)
        assert mat_mul(mat_T(W1), mat_mul(h_M, W1)) == h_L
        # dbar_M(W1) = (-k B_adj, dk * I_r, 0)^T (already in S_1!)
        dbar_W1 = mat_zero(n, r)
        for i in range(s):
            for j in range(r):
                dbar_W1[i][j] = -k * B_adj[i][j]
        for i in range(r):
            dbar_W1[s + i][i] = dk
        # Orthogonal projection of dbar_W1 onto S_1: solve (S1^T h_M S1) X = S1^T h_M dbar_W1
        neg_A1_adj = mat_mul(mat_inv(h_Eprime), mat_mul(mat_T(S1_cols), mat_mul(h_M, dbar_W1)))
        # Squared Frobenius/Hilbert-Schmidt norm tr(A_1^* A_1) = tr(h_L^{-1} (-A_1^*)^T h_E' (-A_1^*))
        tr_A1 = mat_trace(mat_mul(h_L_inv, mat_mul(mat_T(neg_A1_adj), mat_mul(h_Eprime, neg_A1_adj))))
        assert tr_A1 == k * k * tr_B + F(r) * h * dk * dk

        # --- Sequence E_2: 0 -> S_2 (L_2) -> M -> E (V (+) L_1) -> 0 ---
        S2_cols = [[F(1) if i == s + r + j else F(0) for j in range(r)] for i in range(n)]
        h_S2 = mat_mul(mat_T(S2_cols), mat_mul(h_M, S2_cols))
        assert h_S2 == mat_scale(h, h_L)
        # Isometric orthogonal lift W_2 of E = V (+) L_1: (v, l_1, k l_1)
        W2 = mat_zero(n, s + r)
        for i in range(s):
            W2[i][i] = F(1)
        for i in range(r):
            W2[s + i][s + i] = F(1)
            W2[s + r + i][s + i] = k
        h_E = block_diag([h_V, h_L])
        assert mat_mul(mat_T(S2_cols), mat_mul(h_M, W2)) == mat_zero(r, s + r)
        assert mat_mul(mat_T(W2), mat_mul(h_M, W2)) == h_E
        # dbar_M(W2): on V-columns -> 0; on L_1-columns -> (-B_adj, 0, dk * I_r)^T
        dbar_W2 = mat_zero(n, s + r)
        for i in range(s):
            for j in range(r):
                dbar_W2[i][s + j] = -B_adj[i][j]
        for i in range(r):
            dbar_W2[s + r + i][s + i] = dk
        # Orthogonal projection of dbar_W2 onto S_2
        neg_A2_adj = mat_mul(mat_inv(h_S2), mat_mul(mat_T(S2_cols), mat_mul(h_M, dbar_W2)))
        # Exact cancellation of B_adj in projection onto S_2
        expected_A2_adj = mat_zero(r, s + r)
        for i in range(r):
            expected_A2_adj[i][s + i] = dk
        assert neg_A2_adj == expected_A2_adj
        tr_A2 = mat_trace(mat_mul(mat_inv(h_E), mat_mul(mat_T(neg_A2_adj), mat_mul(h_S2, neg_A2_adj))))
        assert tr_A2 == F(r) * h * dk * dk

        # Exact Bott-Chern remainder
        diff = tr_A1 - tr_A2
        assert diff == k * k * tr_B
        return diff, tr_B

    sff_cases = [
        # (h_V, h_L, k, B, dk)
        ([[F(1)]], [[F(1)]], F(3, 5), [[F(0)]], F(7, 11)),
        ([[F(2), F(1)], [F(1), F(3)]], [[F(5)]], F(4, 5), [[F(0), F(0)]], F(2, 3)),
        ([[F(2), F(1)], [F(1), F(3)]], [[F(4), F(1)], [F(1), F(2)]], F(3, 5),
         [[F(0), F(0)], [F(0), F(0)]], F(5, 7)),
        ([[F(1)]], [[F(1)]], F(3, 5), [[F(2)]], F(7, 11)),
        ([[F(2), F(1)], [F(1), F(3)]], [[F(5)]], F(4, 5), [[F(3), F(-2)]], F(2, 3)),
        ([[F(3), F(1)], [F(1), F(2)]], [[F(4), F(1)], [F(1), F(3)]], F(5, 13),
         [[F(1), F(-1)], [F(2), F(3)]], F(1, 4)),
        ([[F(2), F(0), F(1)], [F(0), F(3), F(1)], [F(1), F(1), F(4)]],
         [[F(5), F(2)], [F(2), F(3)]], F(7, 25),
         [[F(1), F(2), F(-1)], [F(0), F(3), F(2)]], F(9, 5)),
    ]
    for h_V, h_L, k_val, B_mat, dk_val in sff_cases:
        diff, tr_B = check_pair_sff(h_V, h_L, k_val, B_mat, dk_val)
        is_zero_B = all(x == 0 for row in B_mat for x in row)
        if is_zero_B:
            assert diff == 0 and tr_B == 0
        else:
            assert diff > 0 and tr_B > 0
        checks += 9

    # Independent global P^1_Z Euler-sequence sanity check (polynomial identities + exact integrals)
    # G_E'(u) = (1/(1+u)) * [[1+u+u^2, 1], [1, 2+u]] => det numerator = (1+u+u^2)(2+u) - 1 == (1+u)^3
    p_1pu = [F(1), F(1)]
    p_2pu = [F(2), F(1)]
    p_1pu3 = poly_mul(p_1pu, poly_mul(p_1pu, p_1pu))
    det_num = poly_sub(poly_mul([F(1), F(1), F(1)], p_2pu), [F(1)])
    assert det_num == p_1pu3
    # Combined integrand numerator: (1+u)(2+u) - u(1+u) - u == 2 + u
    u_poly = [F(0), F(1)]
    comb_num = poly_sub(poly_sub(poly_mul(p_1pu, p_2pu), poly_mul(u_poly, p_1pu)), u_poly)
    assert comb_num == p_2pu
    # Partial fraction identity in w = 1+u: 1 == (w+1) - w(w+1) + w^2(w+1) - w^3
    w_p = [F(0), F(1)]
    wp1 = [F(1), F(1)]
    pf_rhs = poly_sub(poly_add(poly_sub(wp1, poly_mul(w_p, wp1)), poly_mul(poly_mul(w_p, w_p), wp1)),
                      poly_mul(w_p, poly_mul(w_p, w_p)))
    assert pf_rhs == [F(1)]
    # Exact rational arithmetic degrees on the P^1_Z Euler test case
    c1_O1_sq = F(1, 2)
    ch2_L_minus_J = F(0)
    ch2_L = F(1, 2) * c1_O1_sq  # 1/4
    delta_BC_p1 = F(1, 4)       # (1/2) * int_0^inf du/(1+u)^3 = 1/4
    delta_met_p1 = F(1, 2)      # c1(O(1))_FS . J = 1/2
    ch2_Eprime = (ch2_L_minus_J - ch2_L) + delta_BC_p1
    assert ch2_Eprime == F(0)
    delta_Eprime = F(1, 4) * c1_O1_sq - ch2_Eprime
    delta_naive = F(0) - F(1, 4) * c1_O1_sq
    assert delta_Eprime == F(1, 8) and delta_naive == F(-1, 8)
    assert delta_Eprime - delta_naive == delta_met_p1 - delta_BC_p1 == F(1, 4)
    checks += 7

    # Non-constant row (alpha > 1) Fubini-Study curvature at zeta = 0 & leading Psi integral
    for theta_vec in ([F(0), F(1, 3)], [F(0), F(1, 5), F(2, 5)], [F(1, 7), F(3, 7), F(5, 7), F(6, 7)]):
        d_t = len(theta_vec)
        mean_th = sum(theta_vec) / F(d_t)
        fs_0 = (F(d_t) * sum(t * t for t in theta_vec) - sum(theta_vec) ** 2) / F(d_t * d_t)
        var_1 = sum((t - mean_th) ** 2 for t in theta_vec) / F(d_t)
        var_2 = sum((ti - tj) ** 2 for ti in theta_vec for tj in theta_vec) / F(2 * d_t * d_t)
        assert fs_0 == var_1 == var_2 and fs_0 > 0
        checks += 2
    for alpha_gt1 in (F(3, 2), F(2), F(5, 2), F(3)):
        # int_0^1 (-2*alpha*log(rho) - 1 + rho^(2*alpha)) rho drho = alpha/2 - 1/2 + 1/(2*alpha+2)
        d_met_lead = alpha_gt1 / 2
        d_bc_lead = F(1, 2) - F(1) / (2 * alpha_gt1 + 2)
        d_net_lead = d_met_lead - d_bc_lead
        assert d_bc_lead == alpha_gt1 / (2 * (alpha_gt1 + 1))
        assert d_net_lead == (alpha_gt1 * alpha_gt1) / (2 * (alpha_gt1 + 1))
        assert d_met_lead > d_bc_lead > 0 and d_net_lead > 0
        checks += 3

    # Overlapping-curvature-annulus exact projection norm |B_j|^2 = 4 p(1-p) |d phi_i|^2
    for a_vec, b_vec, e2phi, dphi in [
        ([F(1), F(-2)], [F(3)], F(4, 9), F(5, 7)),
        ([F(2), F(1), F(-1)], [F(1), F(2)], F(9, 16), F(3, 11)),
    ]:
        A0 = sum(x * x for x in a_vec)
        B0 = sum(x * x for x in b_vec)
        Sigma = A0 + e2phi * B0
        # v_perp = (a_vec, e2phi * b_vec); dbar(v_perp) = (0, 2 * dphi * e2phi * b_vec)
        # h_{j-1} = I on V_i (+) (1/e2phi) I on V_i^perp
        vperp_norm_sq = A0 + (F(1) / e2phi) * (e2phi * e2phi * B0)
        assert vperp_norm_sq == Sigma
        dbar_norm_sq = (F(1) / e2phi) * (4 * dphi * dphi * e2phi * e2phi * B0)
        ip = (F(1) / e2phi) * (2 * dphi * e2phi * e2phi * B0)
        proj_norm_sq = dbar_norm_sq - (ip * ip) / vperp_norm_sq
        B_j_sq = proj_norm_sq / vperp_norm_sq
        p_ang = A0 / Sigma
        assert B_j_sq == 4 * p_ang * (1 - p_ang) * dphi * dphi
        assert B_j_sq > 0
        checks += 3

    # =======================================================================
    # MODULE 4: Strict section equation (5), blowup arithmetic & radius shift
    # =======================================================================
    ab_samples = [
        (1, 1331), (9, 16), (1, 8), (32, 81), (125, 539), (221, 360),
    ]
    for a, b in ab_samples:
        assert gcd(a, b) == 1
        c = a + b
        z = F(-a, b)
        scale_U = F(a * c, b)
        assert scale_U / abs(z) == F(c)
        primes = set(factor_int(a)) | set(factor_int(b)) | set(factor_int(c))
        # Compare Method 1 (normal frame 1/U: -log c) vs Method 2 (blowup: log(ab) - log(abc) = -log c)
        m1_exp = {}
        m2_exp = {}
        for p in primes:
            va = ord_p(F(a), p)
            vb = ord_p(F(b), p)
            vc = ord_p(F(c), p)
            assert (va > 0) + (vb > 0) + (vc > 0) == 1
            vU = ord_p(scale_U, p)
            if va > 0:
                assert vU == va
            elif vc > 0:
                assert vU == vc
            else:
                assert vU == -vb
                # Along B at p | b: U = (a * p^vb / (b * c)) * u_B; coefficient must be a p-adic unit
                assert ord_p(F(a * (p ** vb), b * c), p) == 0
            m1_exp[p] = -vc
            m2_exp[p] = (va + vb) - (va + vb + vc)
        assert m1_exp == m2_exp
        checks += 4

    # Radius-shrinking self-intersection identity: ||s_2(w_j)|| = (1/q_j) * (|w_j| / R_j)
    for p_j, q_j, R_j in [(3, 5, F(1, 4)), (-7, 11, F(1, 8)), (1, 1, F(1, 8)), (-1, 1331, F(1, 2662))]:
        assert gcd(abs(p_j), q_j) == 1 and q_j > 0 and R_j > 0
        w_abs = F(abs(p_j), q_j)
        s2_norm = F(abs(p_j), q_j * q_j) / R_j
        assert s2_norm == (F(1, q_j)) * (w_abs / R_j)
        checks += 1

    # =======================================================================
    # MODULE 5: Exact multivariate polynomial verification of IR42 §7 & S03.2
    # =======================================================================
    # Bogomolov-Gieseker identity: c_2 - ((d-1)/(2d)) c_1^2 == (1/(2d)) c_1^2 - ch_2
    c1_sym = mv_var("c1")
    c2_sym = mv_var("c2")
    ch2_sym = mv_sub(mv_scale(F(1, 2), mv_mul(c1_sym, c1_sym)), c2_sym)
    for d in (2, 3, 4, 5, 7, 10):
        lhs_bg = mv_sub(c2_sym, mv_scale(F(d - 1, 2 * d), mv_mul(c1_sym, c1_sym)))
        rhs_bg = mv_sub(mv_scale(F(1, 2 * d), mv_mul(c1_sym, c1_sym)), ch2_sym)
        assert lhs_bg == rhs_bg
        checks += 1

    # IR42 §7 & Corollary IR42.2 exact symbolic check
    D_s, F_s = mv_var("D"), mv_var("F")
    l1_s, l2_s = mv_var("l1"), mv_var("l2")
    c1_E2 = mv_sub(mv_scale(-1, D_s), F_s)
    ch2_E2 = mv_add(
        mv_add(mv_scale(-1, mv_mul(l1_s, D_s)), mv_scale(-1, mv_mul(l2_s, F_s))),
        mv_scale(F(1, 2), mv_add(mv_mul(D_s, D_s), mv_mul(F_s, F_s))),
    )
    for d in (2, 3, 4, 5, 7, 10):
        disc_E2 = mv_sub(mv_scale(F(1, 2 * d), mv_mul(c1_E2, c1_E2)), ch2_E2)
        expected_E2 = mv_add(
            mv_add(mv_mul(l1_s, D_s), mv_mul(l2_s, F_s)),
            mv_add(
                mv_scale(F(1, d), mv_mul(D_s, F_s)),
                mv_scale(F(-(d - 1), 2 * d), mv_add(mv_mul(D_s, D_s), mv_mul(F_s, F_s))),
            ),
        )
        assert disc_E2 == expected_E2
        # Check Corollary IR42.2 coefficient at alpha = 1/q, beta = 1/(d*q)
        for q in (1, 2, 6, 15):
            al, be = F(1, q), F(1, d * q)
            c_logd = al / (2 * be)
            c_H = al / F(d) + F(d - 1, 2 * d) * be
            assert c_logd == F(d, 2)
            assert c_H == F(3 * d - 1, 2 * d * d * q) == F(3, 2 * d * q) - F(1, 2 * d * d * q)
            checks += 1
        checks += 1

    # CP-S03 (S03.2) exact polynomial identity for k = 1..5 and arbitrary ranks r_j
    s03_rank_configs = [
        (2, [1]),
        (3, [1, 1]),
        (4, [1, 2, 1]),
        (5, [2, 1, 2, 1]),
        (6, [1, 2, 1, 3, 2]),
        (4, [4, 2]),         # r_1 = d twist invariance check
        (5, [1, 1, 1, 1]),   # sequential vs simultaneous collapse check
    ]
    for d, ranks in s03_rank_configs:
        k_len = len(ranks)
        Js = [mv_var(f"J{j}") for j in range(k_len)]
        ls = [mv_var(f"l{j}") for j in range(k_len)]
        c1_Ek = {}
        ch2_Ek = {}
        for j in range(k_len):
            c1_Ek = mv_sub(c1_Ek, mv_scale(ranks[j], Js[j]))
            ch2_Ek = mv_add(
                ch2_Ek,
                mv_sub(mv_scale(F(ranks[j], 2), mv_mul(Js[j], Js[j])), mv_mul(ls[j], Js[j])),
            )
        disc_Ek = mv_sub(mv_scale(F(1, 2 * d), mv_mul(c1_Ek, c1_Ek)), ch2_Ek)
        expected_s03 = {}
        for j in range(k_len):
            expected_s03 = mv_add(expected_s03, mv_mul(ls[j], Js[j]))
            expected_s03 = mv_sub(
                expected_s03,
                mv_scale(F(ranks[j] * (d - ranks[j]), 2 * d), mv_mul(Js[j], Js[j])),
            )
        for i in range(k_len):
            for j in range(i + 1, k_len):
                expected_s03 = mv_add(
                    expected_s03,
                    mv_scale(F(ranks[i] * ranks[j], d), mv_mul(Js[i], Js[j])),
                )
        assert disc_Ek == expected_s03
        checks += 1

    # Explicit twist-invariance check (r_1 = d, l_1 = 0, l_j = l_j0 - r_j J_0)
    for d, r2, r3 in [(4, 1, 2), (5, 2, 2)]:
        J0, J1, J2 = mv_var("J0"), mv_var("J1"), mv_var("J2")
        l10, l20 = mv_var("l10"), mv_var("l20")
        l1_tw = mv_sub(l10, mv_scale(r2, J0))
        l2_tw = mv_sub(l20, mv_scale(r3, J0))
        ranks = [d, r2, r3]
        Js = [J0, J1, J2]
        ls = [mv_const(0), l1_tw, l2_tw]
        disc_tw = {}
        for j in range(3):
            disc_tw = mv_add(disc_tw, mv_mul(ls[j], Js[j]))
            disc_tw = mv_sub(disc_tw, mv_scale(F(ranks[j] * (d - ranks[j]), 2 * d), mv_mul(Js[j], Js[j])))
        for i in range(3):
            for j in range(i + 1, 3):
                disc_tw = mv_add(disc_tw, mv_scale(F(ranks[i] * ranks[j], d), mv_mul(Js[i], Js[j])))
        disc_untw = mv_add(
            mv_add(mv_mul(l10, J1), mv_mul(l20, J2)),
            mv_add(
                mv_scale(F(r2 * r3, d), mv_mul(J1, J2)),
                mv_add(
                    mv_scale(F(-r2 * (d - r2), 2 * d), mv_mul(J1, J1)),
                    mv_scale(F(-r3 * (d - r3), 2 * d), mv_mul(J2, J2)),
                ),
            ),
        )
        assert disc_tw == disc_untw
        checks += 1

    # Sequential-vs-simultaneous collapse at same divisor J: -m(d-1)/(2d) + C(m,2)/d == -m(d-m)/(2d)
    for d in range(2, 9):
        for m in range(1, d + 1):
            seq_coeff = -F(m * (d - 1), 2 * d) + F(m * (m - 1), 2 * d)
            sim_coeff = -F(m * (d - m), 2 * d)
            assert seq_coeff == sim_coeff
            checks += 1

    # =======================================================================
    # MODULE 6: Multirow sheet-independence, Hadamard defect, nested k=3, S03.1
    # =======================================================================
    # Sheet-independence of Q_j^{(x)} (Q_j^{(x)})^* across N=4 roots of unity xi in {1, i, -1, -i}
    mu4 = [qi(1, 0), qi(0, 1), qi(-1, 0), qi(0, -1)]
    A_multi = [[qi(1), qi(2), qi(-1), qi(3)], [qi(2), qi(-1), qi(1), qi(1)]]  # 2 x 4
    w_weights = [F(1), F(2), F(3), F(5)]  # |w|^{-2*theta_i} (positive rationals)
    exp_Ntheta = [0, 1, 2, 3]
    gram_ref = None
    for xi in mu4:
        # D_x = diag(sqrt(w_i) * xi^{-exp_i}); since w_i enters squared in D_x D_x^*, form
        # G(xi) = A_multi * D_xi * diag(w_weights) * D_xi^* * A_multi^*
        D_xi = [[qi(0) for _ in range(4)] for _ in range(4)]
        W_diag = [[qi(0) for _ in range(4)] for _ in range(4)]
        for idx in range(4):
            # xi^{-e} = conj(xi)^e
            p = qi(1, 0)
            cxi = qi_conj(xi)
            for _ in range(exp_Ntheta[idx]):
                p = qi_mul(p, cxi)
            D_xi[idx][idx] = p
            W_diag[idx][idx] = qi(w_weights[idx])
        AD = qi_mat_mul(A_multi, D_xi)
        gram = qi_mat_mul(qi_mat_mul(AD, W_diag), qi_mat_conj_t(AD))
        if gram_ref is None:
            gram_ref = gram
        else:
            assert gram == gram_ref
        checks += 1

    # Strict Hadamard/Gram defect for non-orthogonal multirow A vs equality for orthogonal A
    # (1) Identity weight D_w = I_3
    A_nonorth = [[F(1), F(1), F(1)], [F(1), F(2), F(3)]]
    G_nonorth = mat_mul(A_nonorth, mat_T(A_nonorth))  # [[3, 6], [6, 14]], det = 6
    assert mat_det(G_nonorth) == F(6)
    row_prod_nonorth = G_nonorth[0][0] * G_nonorth[1][1]  # 3 * 14 = 42
    assert mat_det(G_nonorth) < row_prod_nonorth
    A_orth = [[F(1), F(1), F(0)], [F(1), F(-1), F(0)]]
    G_orth = mat_mul(A_orth, mat_T(A_orth))
    assert mat_det(G_orth) == G_orth[0][0] * G_orth[1][1]
    checks += 3

    # (2) Non-identity diagonal weights D_{w_j} = diag(|w_j|^{-2*theta_i}) != I
    # Orthogonal A = I_2 with D_w = diag(1/4, 1/16): true defect = 0, wrong D_w^2 ratio = 64 > 1
    D_w2 = [[F(1, 4), F(0)], [F(0), F(1, 16)]]
    D_w2_sq = mat_mul(D_w2, D_w2)
    I2 = mat_eye(2)
    G_dw_orth = mat_mul(I2, mat_mul(D_w2, mat_T(I2)))
    assert G_dw_orth == D_w2
    assert mat_det(G_dw_orth) == G_dw_orth[0][0] * G_dw_orth[1][1] == F(1, 64)
    G_dw_orth_wrong = mat_mul(I2, mat_mul(D_w2_sq, mat_T(I2)))
    wrong_prod_orth = G_dw_orth_wrong[0][0] * G_dw_orth_wrong[1][1]
    assert wrong_prod_orth == F(1, 4096) and mat_det(G_dw_orth) / wrong_prod_orth == F(64) > 1
    # Non-orthogonal A = [[1, 1], [1, 2]] with D_w = diag(1/4, 1/16): true ratio = 1/10 < 1
    A_dw2 = [[F(1), F(1)], [F(1), F(2)]]
    G_dw_non = mat_mul(A_dw2, mat_mul(D_w2, mat_T(A_dw2)))
    assert G_dw_non == [[F(5, 16), F(3, 8)], [F(3, 8), F(1, 2)]]
    assert mat_det(G_dw_non) == F(1, 64) and G_dw_non[0][0] * G_dw_non[1][1] == F(5, 32)
    assert mat_det(G_dw_non) / (G_dw_non[0][0] * G_dw_non[1][1]) == F(1, 10) < 1
    # Non-orthogonal rank-2 in d=3 with D_w = diag(1, 1/4, 1/9): det = 13/18 and determinant ratio = 26/147
    D_w3 = [[F(1), F(0), F(0)], [F(0), F(1, 4), F(0)], [F(0), F(0), F(1, 9)]]
    G_dw3 = mat_mul(A_nonorth, mat_mul(D_w3, mat_T(A_nonorth)))
    assert mat_det(G_dw3) == F(13, 18)
    assert F(0) < mat_det(G_dw3) < G_dw3[0][0] * G_dw3[1][1] == F(49, 12)
    checks += 8

    # Nested k=3 sheet-independence and non-commutativity [Pi_1, Pi_2] != 0 (d=3, Q[i])
    # V_1^perp spanned by u1 = (1, 1, 1) -> Pi_1 = (1/3) J_3
    Pi1 = [[qi(F(1, 3)) for _ in range(3)] for _ in range(3)]
    I3 = [[qi(1) if i == j else qi(0) for j in range(3)] for i in range(3)]
    PiV1 = [[qi_sub(I3[i][j], Pi1[i][j]) for j in range(3)] for i in range(3)]
    psi1_w2 = qi(F(1, 2), F(1, 4))
    psi1_w3 = qi(F(3, 5), F(1, 5))
    # Fixed reference row q2 at w2 -> v2 = (PiV1 + psi1_w2 Pi1)^* q2^*
    q2_row = [[qi(1), qi(-1), qi(2)]]
    M1_w2 = [[qi_add(PiV1[i][j], qi_mul(psi1_w2, Pi1[i][j])) for j in range(3)] for i in range(3)]
    M1_w3 = [[qi_add(PiV1[i][j], qi_mul(psi1_w3, Pi1[i][j])) for j in range(3)] for i in range(3)]
    q2_eff0 = qi_mat_mul(q2_row, M1_w2)  # 1 x 3
    q2_n2 = qi_mat_mul(q2_eff0, qi_mat_conj_t(q2_eff0))[0][0]
    assert q2_n2[1] == 0 and q2_n2[0] > 0
    Pi2_0 = qi_mat_mul(qi_mat_conj_t(q2_eff0), q2_eff0)
    Pi2_0 = [[qi_div(Pi2_0[i][j], q2_n2) for j in range(3)] for i in range(3)]
    PiV2_0 = [[qi_sub(I3[i][j], Pi2_0[i][j]) for j in range(3)] for i in range(3)]
    # Verify non-commutativity [Pi1, Pi2_0] != 0
    assert qi_mat_mul(Pi1, Pi2_0) != qi_mat_mul(Pi2_0, Pi1)
    checks += 1
    # Verify exact sheet-independence across omega in mu4 and gamma23 phase in mu4
    q3_row = [[qi(2), qi(1), qi(-3)]]
    gram3_ref = None
    for omega in mu4:
        U_om = [[qi_add(PiV1[i][j], qi_mul(omega, Pi1[i][j])) for j in range(3)] for i in range(3)]
        U_om_star = qi_mat_conj_t(U_om)
        F1_w3 = qi_mat_mul(M1_w3, U_om)
        for ph2 in mu4:
            gamma23 = qi_mul(qi(F(1, 3)), ph2)
            M2_0 = [[qi_add(PiV2_0[i][j], qi_mul(gamma23, Pi2_0[i][j])) for j in range(3)] for i in range(3)]
            F2_w3 = qi_mat_mul(U_om_star, qi_mat_mul(M2_0, U_om))
            q3_eff = qi_mat_mul(q3_row, qi_mat_mul(F1_w3, F2_w3))
            g3 = qi_mat_mul(q3_eff, qi_mat_conj_t(q3_eff))[0][0]
            if gram3_ref is None:
                gram3_ref = g3
            else:
                assert g3 == gram3_ref
            checks += 1

    # Circle-packing automatic tau <= 1 and S03.1 rank criterion on k=3,4 multirow configs
    s031_configs = [
        # (d, theta, list of (a_j, A_j))
        # Full-spark k=3, d=4, ranks (1, 2, 1), tau = 1/5 + 2*(1/5) + 1/5 = 4/5 <= 1
        (4, [F(0), F(1, 4), F(1, 2), F(3, 4)], [
            (F(1, 5), [[F(1), F(1), F(1), F(1)]]),
            (F(1, 5), [[F(1), F(2), F(3), F(4)], [F(1), F(4), F(9), F(16)]]),
            (F(1, 5), [[F(1), F(-1), F(2), F(-3)]]),
        ]),
        # Sparse non-full-spark k=3, d=4, ranks (2, 1, 1), tau = 2*(1/4) + 1/4 + 1/4 = 1
        (4, [F(0), F(1, 4), F(1, 2), F(3, 4)], [
            (F(1, 4), [[F(1), F(1), F(0), F(0)], [F(0), F(0), F(1), F(1)]]),
            (F(1, 4), [[F(1), F(0), F(1), F(0)]]),
            (F(1, 4), [[F(0), F(1), F(0), F(1)]]),
        ]),
        # Full-spark k=4, d=5, ranks (1, 1, 1, 2), tau = 1/6 + 1/6 + 1/6 + 2*(1/6) = 5/6 <= 1
        (5, [F(i, 5) for i in range(5)], [
            (F(1, 6), [[F(1), F(1), F(1), F(1), F(1)]]),
            (F(1, 6), [[F(1), F(2), F(3), F(4), F(5)]]),
            (F(1, 6), [[F(1), F(-1), F(2), F(-2), F(3)]]),
            (F(1, 6), [[F(1), F(1), F(1), F(1), F(1)], [F(1), F(2), F(4), F(8), F(16)]]),
        ]),
    ]
    for d_s, th_s, mods in s031_configs:
        ranks_s = [mat_rank(A) for _, A in mods]
        tau = sum(a_j * r_j for (a_j, _), r_j in zip(mods, ranks_s))
        # Circle-packing verification
        min_gap = min(circ_dist(th_s[i], th_s[j]) for i in range(d_s) for j in range(i))
        assert min_gap >= tau / F(d_s)
        assert tau <= 1
        assert all(a_j <= F(1, r_j) <= 1 for (a_j, _), r_j in zip(mods, ranks_s))
        # Check S03.1 for all 2^d subsets I
        for mask in range(1 << d_s):
            I = [idx for idx in range(d_s) if (mask >> idx) & 1]
            lhs = F(0)
            for a_j, A in mods:
                sub = [[row[idx] for idx in I] for row in A]
                lhs += a_j * mat_rank(sub)
            assert lhs >= tau * F(len(I), d_s)
        checks += 4

    # Real-line pigeonhole maximal-disk containment: for 0 < w1 < w2, {|T-w1|<w1} subset {|T-w2|<w2}
    # Proof: for any T = x + i y with (x-w1)^2 + y^2 < w1^2, we have x > 0 and
    #   (x-w2)^2 + y^2 - w2^2 = x^2 + y^2 - 2 w2 x < 2 w1 x - 2 w2 x = -2(w2 - w1) x < 0.
    for w1, w2 in ((F(1, 3), F(1)), (F(1), F(5, 2)), (F(2, 7), F(9, 4))):
        assert 0 < w1 < w2
        for x_t, y_t in ((w1, F(0)), (w1 / 2, w1 / 2), (F(3, 2) * w1, w1 / 3)):
            d1_gap = (x_t - w1) ** 2 + y_t * y_t - w1 * w1
            d2_gap = (x_t - w2) ** 2 + y_t * y_t - w2 * w2
            assert d1_gap < 0 and x_t > 0
            assert d2_gap == d1_gap - 2 * (w2 - w1) * x_t and d2_gap < 0
            checks += 2

    # =======================================================================
    # MODULE 7: IR42 §8 sign check, Pythagorean sharp family, and power checks
    # =======================================================================
    # IR42 §8 exact sign check: a=1, b=11^3=1331, c=1332, d=2, theta=(0,1/3), lam=(1,-1/11), alpha=1/6, beta=1/12
    c8, z8, m8 = ir42_data(1, 11 ** 3, [F(0), F(1, 3)], [F(1), F(-1, 11)], F(1, 6), F(1, 12))
    assert c8 == 1332 and z8 == F(-1, 1331)
    assert m8 == {2: F(1, 3), 3: F(1, 3)}
    # P^2 = 1^2 + (-1/11)^2 * (11^3)^(2/3) = 1 + 1 = 2
    P8_sq = F(2)
    # e^(6 H) = P^6 / (2^2 * 3^2) = 8 / 36 = 2 / 9 < 1
    assert F(P8_sq ** 3, 2 ** 2 * 3 ** 2) == F(2, 9) < 1
    assert check_ir42_ineq_exact(P8_sq, 2, c8, m8, F(1, 6), F(1, 12))
    # Explicit integer check from IR42 (3): (2/9)^8 * 2^48 * 1332^5 >= 1
    assert (2 ** 56) * (1332 ** 5) >= 9 ** 8
    # Note: §8 alone has H > -alpha/(2*beta) * log(d) = -log(2) because (2/9) > 2^(-6) = 1/64
    assert F(2, 9) > F(1, 64)
    checks += 6

    # Pythagorean sharp family: A = s^2 - t^2, B = 2st, C = s^2 + t^2, a = A^2, b = B^2, c = C^2
    pyth_pairs = []
    for s in range(2, 13):
        for t in range(1, s):
            if gcd(s, t) == 1 and (s - t) % 2 == 1:
                pyth_pairs.append((s, t))
    assert len(pyth_pairs) == 31
    for s, t in pyth_pairs:
        A, B, C = s * s - t * t, 2 * s * t, s * s + t * t
        a, b = A * A, B * B
        assert a + b == C * C and gcd(a, b) == 1
        assert t * A - s * B == -t * C
        lam = [F(s * B), F(t * A)]
        th = [F(0), F(1, 2)]
        P_sq = F(s * s * B * B) + F(t * t * A * A) * F(b, a)
        assert P_sq == F(C * B * B)
        c_p, _, m_p = ir42_data(a, b, th, lam, F(1, 2), F(1, 2))
        assert c_p == C * C
        # Exact product of p^(m_p) equals B * C
        prod_m = F(1)
        for p, mp in m_p.items():
            assert mp.denominator == 1
            prod_m *= F(p) ** int(mp)
        assert prod_m == F(B * C)
        # Hence e^(4 H) = (P^2)^2 / (B*C)^4 = (C^2 B^4) / (B^4 C^4) = 1 / C^2 = 1 / c => H = -(1/4) H_c!
        assert (P_sq ** 2) / (prod_m ** 4) == F(1, c_p)
        assert check_ir42_ineq_exact(P_sq, 2, c_p, m_p, F(1, 2), F(1, 2))
        assert check_ir42_ineq_exact(P_sq, 2, c_p, m_p, F(1, 2), F(1, 20))
        checks += 6

    # Representative exact power-family checks from IR42 check_heights.py (a = a0^n, b = b0^n)
    power_checked = 0
    for n in (3, 5, 7):
        for a0, b0 in ((1, 2), (2, 3), (3, 5), (4, 7)):
            a, b = a0 ** n, b0 ** n
            for d in (2, 3):
                th = [F(i, n) for i in range(d)]
                q_min = ((d + 1) * n + d * d - 1) // (d * d)
                for q in (2 * n, q_min):
                    al, be = F(1, q), F(1, d * q)
                    for sc in (F(1), F(-7 * (a + b), 30)):
                        row = [sc * (F(-a0, b0) ** i) for i in range(d)]
                        c_pw, _, m_pw = ir42_data(a, b, th, row, al, be)
                        r_prod = F(1)
                        for p, mp in m_pw.items():
                            assert (q * mp).denominator == 1
                            r_prod *= F(p) ** int(q * mp)
                        assert r_prod == (abs(sc) ** q) * gcd(a + b, (a0 + b0) ** q)
                        assert check_ir42_ineq_exact(F(d) * sc * sc, d, c_pw, m_pw, al, be)
                        power_checked += 1
                        checks += 2
    assert power_checked == 96

    # =======================================================================
    # MODULE 8: 10 Substantive Mutated Negative Controls (single assert in try:)
    # =======================================================================

    # NC-1: False positivity H >= 0 refuted by IR42 §8 (1, 1331, 1332) where e^(6H) = 2/9 < 1
    nc1_lhs, nc1_rhs = P8_sq ** 3, F(2 ** 2 * 3 ** 2)
    assert nc1_lhs == F(8) and nc1_rhs == F(36)
    try:
        assert nc1_lhs >= nc1_rhs
    except AssertionError:
        neg_controls += 1
    else:
        raise RuntimeError("NC-1 failed to reject false positivity H >= 0")

    # Setup for NC-2, NC-3, NC-4 on Pythagorean triple (9, 16, 25) (s=2, t=1, A=3, B=4, C=5)
    c_py1, _, m_py1 = ir42_data(9, 16, [F(0), F(1, 2)], [F(8), F(3)], F(1, 2), F(1, 2))
    P_py1_sq = F(5 * 16)
    assert c_py1 == 25 and P_py1_sq == F(80)
    assert check_ir42_ineq_exact(P_py1_sq, 2, c_py1, m_py1, F(1, 2), F(1, 2))

    # NC-2: Flipped F^2 sign (+beta^2 H instead of -beta^2 H => c_f2 = -(d-1)*beta/(2d))
    nc2_ok = check_ir42_ineq_exact(P_py1_sq, 2, c_py1, m_py1, F(1, 2), F(1, 2), c_f2=-F(1, 8))
    try:
        assert nc2_ok
    except AssertionError:
        neg_controls += 1
    else:
        raise RuntimeError("NC-2 failed to reject flipped F^2 sign")

    # NC-3: Flipped D*F mixed intersection sign (-alpha*beta H instead of +alpha*beta H => c_df = -alpha/d)
    nc3_ok = check_ir42_ineq_exact(P_py1_sq, 2, c_py1, m_py1, F(1, 2), F(1, 2), c_df=-F(1, 4))
    try:
        assert nc3_ok
    except AssertionError:
        neg_controls += 1
    else:
        raise RuntimeError("NC-3 failed to reject flipped D*F sign")

    # NC-4: Flipped l_1*D sign (-alpha/2 log d instead of +alpha/2 log d => c_logd = -alpha/(2*beta))
    c_py4, _, m_py4 = ir42_data(9, 16, [F(0), F(1, 2)], [F(8), F(3)], F(1, 2), F(1, 100))
    assert check_ir42_ineq_exact(P_py1_sq, 2, c_py4, m_py4, F(1, 2), F(1, 100))
    nc4_ok = check_ir42_ineq_exact(P_py1_sq, 2, c_py4, m_py4, F(1, 2), F(1, 100), c_logd=-F(25))
    try:
        assert nc4_ok
    except AssertionError:
        neg_controls += 1
    else:
        raise RuntimeError("NC-4 failed to reject flipped l_1*D sign")

    # NC-5: Flipped l_2*F sign (-H instead of +H) refuted by lam = (1, 100) on (9, 16, 25)
    c_py5, _, m_py5 = ir42_data(9, 16, [F(0), F(1, 2)], [F(1), F(100)], F(1, 2), F(1, 2))
    P_py5_sq = F(1) + F(10000) * F(16, 9)
    assert check_ir42_ineq_exact(P_py5_sq, 2, c_py5, m_py5, F(1, 2), F(1, 2))
    nc5_ok = check_ir42_ineq_exact(P_py5_sq, 2, c_py5, m_py5, F(1, 2), F(1, 2), flip_H=True)
    try:
        assert nc5_ok
    except AssertionError:
        neg_controls += 1
    else:
        raise RuntimeError("NC-5 failed to reject flipped l_2*F (-H) sign")

    # NC-6: Weakened mixed coefficient (1/d mutated from 1/2 to 3/10 => c_df = (3/10)*alpha = 3/20) on s=1000, t=1
    A6, B6, C6 = 1000 * 1000 - 1, 2000, 1000 * 1000 + 1
    c_py6, _, m_py6 = ir42_data(A6 * A6, B6 * B6, [F(0), F(1, 2)], [F(1000 * B6), F(A6)], F(1, 2), F(1, 10))
    P_py6_sq = F(C6 * B6 * B6)
    assert c_py6 == C6 * C6
    assert check_ir42_ineq_exact(P_py6_sq, 2, c_py6, m_py6, F(1, 2), F(1, 10))
    nc6_ok = check_ir42_ineq_exact(P_py6_sq, 2, c_py6, m_py6, F(1, 2), F(1, 10), c_df=F(3, 20))
    try:
        assert nc6_ok
    except AssertionError:
        neg_controls += 1
    else:
        raise RuntimeError("NC-6 failed to reject weakened D*F coefficient")

    # NC-7: Bott-Chern cancellation falsely claimed when B != 0 (non-split / alpha > 1 / overlapping curvature)
    nc7_diff, nc7_trB = check_pair_sff([[F(1)]], [[F(1)]], F(3, 5), [[F(2)]], F(7, 11))
    assert nc7_trB == F(4) and nc7_diff == F(36, 25)
    try:
        assert nc7_diff == 0
    except AssertionError:
        neg_controls += 1
    else:
        raise RuntimeError("NC-7 failed to reject false Bott-Chern cancellation for B != 0")

    # NC-8: Naive diagonal quotient metric falsely claimed equal to rank-2 induced quotient metric
    nc8_det = mat_det(G_nonorth)
    nc8_diag_prod = G_nonorth[0][0] * G_nonorth[1][1]
    assert nc8_det == F(6) and nc8_diag_prod == F(42)
    try:
        assert nc8_det == nc8_diag_prod
    except AssertionError:
        neg_controls += 1
    else:
        raise RuntimeError("NC-8 failed to reject naive diagonal metric for non-orthogonal rows")

    # NC-9: False nonnegativity of smooth cutoff self-intersection (-C_chi >= 0)
    nc9_val = -C_chi_vals["C2_quintic"]
    assert nc9_val < -1
    try:
        assert nc9_val >= 0
    except AssertionError:
        neg_controls += 1
    else:
        raise RuntimeError("NC-9 failed to reject nonnegativity of cutoff self-intersection")

    # NC-10: S03.1 coordinate-rank criterion violated by sparse k=3 rows zero in column 1 (I = {0})
    nc10_mods = [
        (F(1, 3), [[F(0), F(1), F(1)]]),
        (F(1, 3), [[F(0), F(1), F(-1)]]),
        (F(1, 3), [[F(0), F(2), F(3)]]),
    ]
    nc10_tau = sum(a_j * mat_rank(A) for a_j, A in nc10_mods)
    assert nc10_tau == F(1)
    nc10_lhs = sum(a_j * mat_rank([[row[0]] for row in A]) for a_j, A in nc10_mods)
    nc10_rhs = nc10_tau * F(1, 3)
    assert nc10_lhs == F(0) and nc10_rhs == F(1, 3)
    try:
        assert nc10_lhs >= nc10_rhs
    except AssertionError:
        neg_controls += 1
    else:
        raise RuntimeError("NC-10 failed to reject S03.1 violation for zero-column sparse modification")

    # NC-11: Mutated Hadamard denominator using D_{w_j}^2 (i.e. ||(A_j D_{w_j})_nu||^2) instead of
    # D_{w_j} (i.e. ||(A_j D_{w_j}^{1/2})_nu||^2 = (A_j D_{w_j} A_j^*)_{nu,nu}) reverses sign on D_w != I
    nc11_det = mat_det(G_dw_non)
    nc11_true_diag_prod = G_dw_non[0][0] * G_dw_non[1][1]
    G_dw_non_wrong = mat_mul(A_dw2, mat_mul(D_w2_sq, mat_T(A_dw2)))
    nc11_wrong_diag_prod = G_dw_non_wrong[0][0] * G_dw_non_wrong[1][1]
    assert nc11_det == F(1, 64) and nc11_true_diag_prod == F(5, 32) and nc11_det < nc11_true_diag_prod
    assert nc11_wrong_diag_prod == F(85, 16384) and nc11_det / nc11_wrong_diag_prod == F(256, 85) > 1
    try:
        assert nc11_det <= nc11_wrong_diag_prod
    except AssertionError:
        neg_controls += 1
    else:
        raise RuntimeError("NC-11 failed to reject wrong D_{w_j}^2 Hadamard denominator")

    assert neg_controls == 11


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    main()
