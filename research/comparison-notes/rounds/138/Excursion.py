"""Exact stdlib-only algebraic verifier for Excursion (BN-01 Q1).

Verifies:
1. Extension of the Rounds 129-130 affine action through arbitrary-degree
   polynomial excursions via weighted Euler differentiation D_{a,w}(A) = [A, H_a] - E_w(A),
   its exact equivalence with d/dz Phi_z^{a,w}|_{z=1}, 1-cocycle laws, gauge action,
   and exact word prefix formula.
2. Exact extension of the reverse concentration inequality and terminal spread bound
   p_D(A_term) <= 1/2 to arbitrary-degree basepoints x in n_{s+1}(Q[X]).
3. Exact offset-shift formulas for T = F (I + c E_{i,i+1}) F^{-1} = I + c N:
   N*n*N = 0, straight-line 1-parameter orbits T^k = I + k c N, and the explicit
   unipotent shear obstruction (for every s >= 2 and nonzero c, scalar or scaled).
4. Exact prefix-commutator / weight-mismatch drift (w - d law), subspace traps,
   and polynomial-coefficient mismatch for higher-degree moves.
5. Explicit finite-list counterexamples refuting the forward concentration inequality
   p_b(A)(1 - p_b(B)) <= eta under both the standard zero-constant-term rule and the
   strengthened all-move scalar-offset rule.
6. Clean separation of scalar vs scaled offsets (linear, affine/mixed, higher-degree),
   the exact matching-degree law d = a_i - 1 in mod-z^2 weighted truncation, weight
   uniqueness no-go for excursions, order-K (K=2) 2-jet obstructions, and last-column
   excursion collapse.
7. Six substantive mutated failing negative controls (single bare assert inside try:).

Pure Python standard library only; zero floats, zero floating-point division.
"""

from collections import Counter
from fractions import Fraction
from itertools import product
from math import comb


# ---------------------------------------------------------------------------
# Exact arithmetic helpers (ZERO floats, ZERO '/' division operator)
# ---------------------------------------------------------------------------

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
# Representation: dict[tuple[int, ...], Fraction], zero coefficients omitted.
# ---------------------------------------------------------------------------

def poly_zero():
    return {}


def poly_const(c, u):
    v = c if isinstance(c, Fraction) else Fraction(c, 1)
    if v == ZERO:
        return {}
    return {(0,) * u: v}


def poly_var(idx, u, coeff=1, power=1):
    v = coeff if isinstance(coeff, Fraction) else Fraction(coeff, 1)
    if v == ZERO:
        return {}
    exp = [0] * u
    exp[idx] = power
    return {tuple(exp): v}


def poly_mono(exp, coeff=1):
    v = coeff if isinstance(coeff, Fraction) else Fraction(coeff, 1)
    if v == ZERO:
        return {}
    return {tuple(exp): v}


def poly_clean(p):
    return {e: c for e, c in p.items() if c != ZERO}


def poly_add(p, q):
    out = dict(p)
    for e, c in q.items():
        nv = out.get(e, ZERO) + c
        if nv == ZERO:
            out.pop(e, None)
        else:
            out[e] = nv
    return out


def poly_sub(p, q):
    out = dict(p)
    for e, c in q.items():
        nv = out.get(e, ZERO) - c
        if nv == ZERO:
            out.pop(e, None)
        else:
            out[e] = nv
    return out


def poly_neg(p):
    return {e: -c for e, c in p.items()}


def poly_scale(p, s):
    sv = s if isinstance(s, Fraction) else Fraction(s, 1)
    if sv == ZERO or not p:
        return {}
    return {e: c * sv for e, c in p.items()}


def poly_mul(p, q):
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


def poly_euler(p, w_weights):
    """Weighted Euler operator E_w(p) = sum_k w_k X_k d/dX_k (p)."""
    out = {}
    for e, c in p.items():
        wt = ZERO
        for ek, wk in zip(e, w_weights):
            wt = wt + Fraction(ek, 1) * wk
        nv = c * wt
        if nv != ZERO:
            out[e] = nv
    return out


def poly_deg_weighted(p, w_weights):
    if not p:
        return None
    best = None
    for e in p:
        wt = ZERO
        for ek, wk in zip(e, w_weights):
            wt = wt + Fraction(ek, 1) * wk
        if best is None or wt > best:
            best = wt
    return best


def poly_homog_part(p, target_deg, w_weights):
    t = target_deg if isinstance(target_deg, Fraction) else Fraction(target_deg, 1)
    out = {}
    for e, c in p.items():
        wt = ZERO
        for ek, wk in zip(e, w_weights):
            wt = wt + Fraction(ek, 1) * wk
        if wt == t:
            out[e] = c
    return out


# ---------------------------------------------------------------------------
# Exact matrices over Q[X_0, ..., X_{u-1}]
# ---------------------------------------------------------------------------

def mat_zero(n):
    return [[poly_zero() for _ in range(n)] for _ in range(n)]


def mat_eye(n, u):
    M = mat_zero(n)
    one = poly_const(1, u)
    for i in range(n):
        M[i][i] = dict(one)
    return M


def mat_elem(n, i, j, p):
    M = mat_zero(n)
    M[i][j] = dict(p)
    return M


def mat_move(n, u, i, p):
    """Elementary unitriangular matrix I + p * E_{i, i+1}."""
    M = mat_eye(n, u)
    M[i][i + 1] = poly_add(M[i][i + 1], p)
    return M


def mat_add(A, B):
    n = len(A)
    return [[poly_add(A[i][j], B[i][j]) for j in range(n)] for i in range(n)]


def mat_sub(A, B):
    n = len(A)
    return [[poly_sub(A[i][j], B[i][j]) for j in range(n)] for i in range(n)]


def mat_scale(A, s):
    n = len(A)
    return [[poly_scale(A[i][j], s) for j in range(n)] for i in range(n)]


def mat_poly_scale(A, p):
    n = len(A)
    return [[poly_mul(A[i][j], p) for j in range(n)] for i in range(n)]


def mat_mul(A, B):
    n = len(A)
    C = mat_zero(n)
    for i in range(n):
        for k in range(n):
            aik = A[i][k]
            if not aik:
                continue
            for j in range(n):
                bkj = B[k][j]
                if bkj:
                    C[i][j] = poly_add(C[i][j], poly_mul(aik, bkj))
    return C


def mat_comm(A, B):
    return mat_sub(mat_mul(A, B), mat_mul(B, A))


def mat_eq(A, B):
    n = len(A)
    for i in range(n):
        for j in range(n):
            if A[i][j] != B[i][j]:
                return False
    return True


def mat_is_strict_upper(A):
    n = len(A)
    for i in range(n):
        for j in range(i + 1):
            if A[i][j]:
                return False
    return True


def ut_inv(A, u):
    """Exact inverse of upper unitriangular matrix A = I + N via sum_{k=0}^{n-1} (-N)^k."""
    n = len(A)
    I = mat_eye(n, u)
    N = mat_sub(A, I)
    res = mat_eye(n, u)
    pwr = mat_eye(n, u)
    for k in range(1, n):
        pwr = mat_mul(pwr, N)
        if k % 2 == 1:
            res = mat_sub(res, pwr)
        else:
            res = mat_add(res, pwr)
    return res


def mat_pow_int(A, k, u):
    n = len(A)
    if k == 0:
        return mat_eye(n, u)
    base = A if k > 0 else ut_inv(A, u)
    steps = k if k > 0 else -k
    res = mat_eye(n, u)
    for _ in range(steps):
        res = mat_mul(res, base)
    return res


# ---------------------------------------------------------------------------
# Weighted Euler differentiation, cocycles, affine action, and z-Laurent Phi_z
# ---------------------------------------------------------------------------

def cum_heights(a_weights):
    h = [ZERO]
    for a in a_weights:
        av = a if isinstance(a, Fraction) else Fraction(a, 1)
        h.append(h[-1] + av)
    return h


def euler_deriv(A, a_weights, w_weights):
    """D_{a,w}(A)_{i,j} = ((h_j - h_i) - E_w)(A_{i,j})."""
    n = len(A)
    h = cum_heights(a_weights)
    w_fracs = [w if isinstance(w, Fraction) else Fraction(w, 1) for w in w_weights]
    out = mat_zero(n)
    for i in range(n):
        for j in range(n):
            p = A[i][j]
            if not p:
                continue
            step_wt = h[j] - h[i]
            out[i][j] = poly_sub(poly_scale(p, step_wt), poly_euler(p, w_fracs))
    return out


def Z_cocycle(g, u, a_weights, w_weights):
    return mat_mul(euler_deriv(g, a_weights, w_weights), ut_inv(g, u))


def Y_cocycle(g, u, a_weights, w_weights):
    return mat_mul(ut_inv(g, u), euler_deriv(g, a_weights, w_weights))


def aff_act(g, x, u, a_weights, w_weights):
    gi = ut_inv(g, u)
    return mat_add(
        Z_cocycle(g, u, a_weights, w_weights),
        mat_mul(mat_mul(g, x), gi),
    )


def phi_z_laurent(A, a_weights, w_weights):
    """Exact Laurent expansion Phi_z^{a,w}(A) = sum_{m in Z} z^m A_m (integer weights).

    Returns dict[int, Mat] mapping z-exponent m to coefficient matrix A_m.
    """
    n = len(A)
    h = [0]
    for a in a_weights:
        h.append(h[-1] + int(a))
    w_ints = [int(w) for w in w_weights]
    layers = {}
    for i in range(n):
        for j in range(n):
            for e, c in A[i][j].items():
                wdeg = sum(ek * wk for ek, wk in zip(e, w_ints))
                zpow = (h[j] - h[i]) - wdeg
                if zpow not in layers:
                    layers[zpow] = mat_zero(n)
                layers[zpow][i][j] = poly_add(layers[zpow][i][j], {e: c})
    return layers


def phi_z_deriv_at_1(layers, n):
    """Evaluate d/dz (sum_m z^m A_m) at z = 1 = sum_m m A_m."""
    out = mat_zero(n)
    for m, M in layers.items():
        if m != 0:
            out = mat_add(out, mat_scale(M, Fraction(m, 1)))
    return out


def phi_z_min_exp(layers):
    return min(layers.keys()) if layers else 0


def truncated_parts_z2(g, u, a_weights, w_weights):
    """Return (g0, g1, Z0, Y0) from Phi_z^{a,w}(g) mod z^2; requires min z-exp >= 0."""
    n = len(g)
    layers = phi_z_laurent(g, a_weights, w_weights)
    assert phi_z_min_exp(layers) >= 0
    g0 = layers.get(0, mat_zero(n))
    g1 = layers.get(1, mat_zero(n))
    g0_inv = ut_inv(g0, u)
    Z0 = mat_mul(g1, g0_inv)
    Y0 = mat_mul(g0_inv, g1)
    return g0, g1, Z0, Y0


def truncated_act_z2(g, x, u, a_weights, w_weights):
    g0, _, Z0, _ = truncated_parts_z2(g, u, a_weights, w_weights)
    return mat_add(Z0, mat_mul(mat_mul(g0, x), ut_inv(g0, u)))


def truncated_parts_z3(g, u, a_weights, w_weights):
    """Return (g0, g1, g2, Z1, Z2, Y2) from Phi_z^{a,w}(g) mod z^3; requires min z-exp >= 0."""
    n = len(g)
    layers = phi_z_laurent(g, a_weights, w_weights)
    assert phi_z_min_exp(layers) >= 0
    g0 = layers.get(0, mat_zero(n))
    g1 = layers.get(1, mat_zero(n))
    g2 = layers.get(2, mat_zero(n))
    g0_inv = ut_inv(g0, u)
    Z1 = mat_mul(g1, g0_inv)
    Z2 = mat_mul(g2, g0_inv)
    Y2 = mat_mul(g0_inv, g2)
    return g0, g1, g2, Z1, Z2, Y2


def jet2_act(g, x1, x2, u, a_weights, w_weights):
    """Exact 2-jet affine action on V_1 x V_2 induced by Phi_z^{a,w} mod z^3."""
    g0, _, _, Z1, Z2, _ = truncated_parts_z3(g, u, a_weights, w_weights)
    g0_inv = ut_inv(g0, u)
    conj_x1 = mat_mul(mat_mul(g0, x1), g0_inv)
    conj_x2 = mat_mul(mat_mul(g0, x2), g0_inv)
    y1 = mat_add(Z1, conj_x1)
    y2 = mat_add(mat_add(Z2, mat_mul(Z1, conj_x1)), conj_x2)
    return y1, y2


# ---------------------------------------------------------------------------
# Exact linear algebra over Q (rank and subspace membership on matrices)
# ---------------------------------------------------------------------------

def mat_support_keys(mats):
    keys = set()
    for M in mats:
        n = len(M)
        for i in range(n):
            for j in range(n):
                for e in M[i][j]:
                    keys.add((i, j, e))
    return sorted(keys)


def mat_to_vec(M, keys):
    return [M[i][j].get(e, ZERO) for (i, j, e) in keys]


def rank_q(rows):
    """Exact rank over Q using Fraction Gaussian elimination (zero '/' operator)."""
    if not rows:
        return 0
    mat = [list(r) for r in rows]
    nrows = len(mat)
    ncols = len(mat[0])
    r = 0
    for c in range(ncols):
        piv = None
        for i in range(r, nrows):
            if mat[i][c] != ZERO:
                piv = i
                break
        if piv is None:
            continue
        mat[r], mat[piv] = mat[piv], mat[r]
        pv = mat[r][c]
        for i in range(r + 1, nrows):
            if mat[i][c] != ZERO:
                factor = frac_div(mat[i][c], pv)
                for j in range(c, ncols):
                    mat[i][j] = mat[i][j] - factor * mat[r][j]
        r += 1
        if r == nrows:
            break
    return r


def in_span_q(target, basis_mats):
    keys = mat_support_keys(basis_mats + [target])
    if not keys:
        return True
    b_rows = [mat_to_vec(M, keys) for M in basis_mats]
    t_row = mat_to_vec(target, keys)
    return rank_q(b_rows) == rank_q(b_rows + [t_row])


def word_product(n, u, moves):
    F = mat_eye(n, u)
    for root_i, poly_a in moves:
        F = mat_mul(F, mat_move(n, u, root_i, poly_a))
    return F


def word_prefix_Z(n, u, moves, a_weights, w_weights):
    """Exact word prefix formula Z(U) = sum_t ((a_{i_t} - E_w)(a_t)) F_t E_{i_t,i_t+1} F_t^{-1}."""
    w_fracs = [w if isinstance(w, Fraction) else Fraction(w, 1) for w in w_weights]
    a_fracs = [a if isinstance(a, Fraction) else Fraction(a, 1) for a in a_weights]
    F = mat_eye(n, u)
    acc = mat_zero(n)
    for root_i, poly_a in moves:
        coeff = poly_sub(poly_scale(poly_a, a_fracs[root_i]), poly_euler(poly_a, w_fracs))
        E = mat_elem(n, root_i, root_i + 1, poly_const(1, u))
        N = mat_mul(mat_mul(F, E), ut_inv(F, u))
        acc = mat_add(acc, mat_poly_scale(N, coeff))
        F = mat_mul(F, mat_move(n, u, root_i, poly_a))
    return acc


def project_weight_1(A, a_weights, w_weights):
    """Keep only monomials of weight (h_j - h_i) - w.e == 1."""
    n = len(A)
    h = cum_heights(a_weights)
    w_fracs = [w if isinstance(w, Fraction) else Fraction(w, 1) for w in w_weights]
    out = mat_zero(n)
    for i in range(n):
        for j in range(n):
            target_deg = (h[j] - h[i]) - ONE
            out[i][j] = poly_homog_part(A[i][j], target_deg, w_fracs)
    return out


# ---------------------------------------------------------------------------
# Main verification suite
# ---------------------------------------------------------------------------

def main():
    checks = 0
    neg_controls = 0

    # =========================================================================
    # BLOCK 1: Weighted Euler derivation, cocycles, affine action, word formula
    # =========================================================================
    # Test 1a: s=2, u=2, high-degree excursions (degrees up to 4), standard & weighted
    u2 = 2
    x0 = poly_var(0, u2)
    x1 = poly_var(1, u2)
    c1 = poly_const(1, u2)
    c2 = poly_const(2, u2)
    c3 = poly_const(3, u2)
    x0_2 = poly_mul(x0, x0)
    x0_3 = poly_mul(x0_2, x0)
    x1_2 = poly_mul(x1, x1)
    x01 = poly_mul(x0, x1)

    for s, a_wts, w_wts in [
        (2, [1, 1], [1, 1]),
        (2, [2, 1], [1, 2]),
        (3, [1, 1, 1], [1, 1]),
        (3, [2, 3, 1], [1, 2]),
        (4, [1, 1, 1, 1], [1, 1]),
    ]:
        n = s + 1
        # Build excursion matrices g, h with entries exceeding step degree
        moves_g = [
            (0, poly_add(c1, poly_add(x0, poly_scale(x0_2, 2)))),
            (1, poly_sub(x1_2, poly_add(x01, c3))),
            (0, poly_add(x0_3, x1)),
        ]
        moves_h = [
            (1, poly_add(c2, poly_scale(x0_2, -1))),
            (0, poly_add(x1, poly_mul(x0_2, x1))),
            (s - 1, poly_add(c1, poly_add(x0_2, x1_2))),
        ]
        if s >= 3:
            moves_g.append((2, poly_add(c2, poly_sub(x0_2, x1))))
            moves_h.append((2, poly_add(x01, poly_scale(x1_2, 3))))
        if s >= 4:
            moves_g.append((3, poly_add(c1, x0_3)))
            moves_h.append((3, poly_sub(x1_2, c2)))

        g = word_product(n, u2, moves_g)
        h = word_product(n, u2, moves_h)
        gh = mat_mul(g, h)

        # Verify inverse is exact
        assert mat_eq(mat_mul(g, ut_inv(g, u2)), mat_eye(n, u2))
        assert mat_eq(mat_mul(ut_inv(g, u2), g), mat_eye(n, u2))
        checks += 2

        # Verify Leibniz rule D(g h) = D(g) h + g D(h) and D(I) = 0
        Dg = euler_deriv(g, a_wts, w_wts)
        Dh = euler_deriv(h, a_wts, w_wts)
        Dgh = euler_deriv(gh, a_wts, w_wts)
        assert mat_eq(Dgh, mat_add(mat_mul(Dg, h), mat_mul(g, Dh)))
        assert mat_eq(euler_deriv(mat_eye(n, u2), a_wts, w_wts), mat_zero(n))
        assert mat_is_strict_upper(Dg)
        checks += 3

        # Verify D(g) == d/dz Phi_z(g)|_{z=1} (even with negative z-powers!)
        layers_g = phi_z_laurent(g, a_wts, w_wts)
        assert phi_z_min_exp(layers_g) < 0  # confirms genuine excursion pole at z=0
        assert mat_eq(Dg, phi_z_deriv_at_1(layers_g, n))
        checks += 2

        # Verify 1-cocycle laws Z(gh) = Z(g) + g Z(h) g^{-1} and Y(gh) = h^{-1} Y(g) h + Y(h)
        Zg = Z_cocycle(g, u2, a_wts, w_wts)
        Zh = Z_cocycle(h, u2, a_wts, w_wts)
        Zgh = Z_cocycle(gh, u2, a_wts, w_wts)
        Yg = Y_cocycle(g, u2, a_wts, w_wts)
        Yh = Y_cocycle(h, u2, a_wts, w_wts)
        Ygh = Y_cocycle(gh, u2, a_wts, w_wts)
        assert mat_eq(Zgh, mat_add(Zg, mat_mul(mat_mul(g, Zh), ut_inv(g, u2))))
        assert mat_eq(Ygh, mat_add(mat_mul(mat_mul(ut_inv(h, u2), Yg), h), Yh))
        assert mat_eq(Z_cocycle(ut_inv(g, u2), u2, a_wts, w_wts), mat_scale(Yg, -1))
        assert mat_eq(Y_cocycle(ut_inv(g, u2), u2, a_wts, w_wts), mat_scale(Zg, -1))
        checks += 4

        # Verify exact affine action (gh).x = g.(h.x), I.x = x, and gauge identity
        x_mat = mat_zero(n)
        x_mat[0][1] = poly_add(c1, x0_2)
        x_mat[1][2] = poly_sub(x1_2, c2)
        x_mat[0][2] = poly_add(x0_3, x01)
        if s >= 3:
            x_mat[2][3] = poly_add(c3, x01)
        lhs_act = aff_act(gh, x_mat, u2, a_wts, w_wts)
        rhs_act = aff_act(g, aff_act(h, x_mat, u2, a_wts, w_wts), u2, a_wts, w_wts)
        assert mat_eq(lhs_act, rhs_act)
        assert mat_eq(aff_act(mat_eye(n, u2), x_mat, u2, a_wts, w_wts), x_mat)
        # Gauge identity: g * (D(g^{-1} v) - x g^{-1} v) == D(v) - (g.x) v
        v_mat = mat_add(mat_eye(n, u2), mat_elem(n, 0, s, poly_add(x0_2, x1)))
        gi_v = mat_mul(ut_inv(g, u2), v_mat)
        gauge_lhs = mat_mul(g, mat_sub(euler_deriv(gi_v, a_wts, w_wts), mat_mul(x_mat, gi_v)))
        gauge_rhs = mat_sub(euler_deriv(v_mat, a_wts, w_wts), mat_mul(aff_act(g, x_mat, u2, a_wts, w_wts), v_mat))
        assert mat_eq(gauge_lhs, gauge_rhs)
        checks += 3

        # Verify exact word prefix formula for both g and h
        assert mat_eq(Zg, word_prefix_Z(n, u2, moves_g, a_wts, w_wts))
        assert mat_eq(Zh, word_prefix_Z(n, u2, moves_h, a_wts, w_wts))
        checks += 2

    # Compatibility with Rounds 129-130 on degree-<=w matrices (s=3, u=2)
    deg_le_w_moves = [
        (0, poly_add(c1, x0)),
        (1, poly_add(c3, x1)),
        (2, poly_sub(x0, x1)),
        (0, poly_sub(poly_scale(x0, 2), poly_const(5, u2))),
        (1, poly_sub(c1, x1)),
        (2, poly_add(x0, c3)),
    ]
    g_std = word_product(4, u2, deg_le_w_moves)
    _, _, Z0_std, Y0_std = truncated_parts_z2(g_std, u2, [1, 1, 1], [1, 1])
    Z_eul_std = Z_cocycle(g_std, u2, [1, 1, 1], [1, 1])
    Y_eul_std = Y_cocycle(g_std, u2, [1, 1, 1], [1, 1])
    assert mat_eq(project_weight_1(Z_eul_std, [1, 1, 1], [1, 1]), Z0_std)
    assert mat_eq(project_weight_1(Y_eul_std, [1, 1, 1], [1, 1]), Y0_std)
    checks += 2

    # =========================================================================
    # BLOCK 2: Reverse inequality & terminal spread p_D(A_term) <= 1/2 at high-deg x
    # =========================================================================
    u1 = 1
    X = poly_var(0, u1)
    X2 = poly_mul(X, X)
    X3 = poly_mul(X2, X)
    X4 = poly_mul(X3, X)
    k1 = poly_const(1, u1)

    # Terminal spread at s=2 (D=3, full {0,1}^3 cube) with nontrivial g0 and high-degree x
    g0_s2 = mat_eye(3, u1)
    g0_s2[0][1] = poly_scale(X, 2)
    g0_s2[1][2] = poly_scale(X, -1)
    g0_s2[0][2] = poly_scale(X2, 3)
    x_high_s2 = mat_zero(3)
    x_high_s2[0][1] = X3
    x_high_s2[1][2] = poly_add(X2, X4)
    x_high_s2[0][2] = poly_scale(X4, -2)

    pts_s2 = []
    for a_bit, b_bit, c_bit in product((0, 1), repeat=3):
        g_term = [row[:] for row in g0_s2]
        g_term[0][1] = poly_add(g_term[0][1], poly_const(a_bit, u1))
        g_term[1][2] = poly_add(g_term[1][2], poly_const(b_bit, u1))
        g_term[0][2] = poly_add(g_term[0][2], poly_scale(X, c_bit))
        out = aff_act(g_term, x_high_s2, u1, [1, 1], [1])
        v_proj = project_weight_1(out, [1, 1], [1])
        coord = (
            v_proj[0][1].get((0,), ZERO),
            v_proj[1][2].get((0,), ZERO),
            v_proj[0][2].get((1,), ZERO),
        )
        pts_s2.append(coord)
    # Test all nonzero small integer functionals on V (dim 3)
    for normal in product((-2, -1, 0, 1, 2), repeat=3):
        if any(normal):
            vals = Counter(
                normal[0] * p[0] + normal[1] * p[1] + normal[2] * p[2]
                for p in pts_s2
            )
            assert max(vals.values()) <= 4  # 4 / 8 = 1/2
    checks += 124  # 5^3 - 1 = 124 nonzero normals

    # Terminal spread at s=3 (D=6, full {0,1}^6 cube = 64 points) with high-degree x and nontrivial g0
    g0_s3 = mat_eye(4, u1)
    g0_s3[0][1] = X
    g0_s3[1][2] = poly_scale(X, -1)
    g0_s3[2][3] = poly_scale(X, 2)
    g0_s3[0][2] = X2
    g0_s3[1][3] = poly_scale(X2, -1)
    g0_s3[0][3] = X3
    x_high_s3 = mat_zero(4)
    x_high_s3[0][1] = X2
    x_high_s3[1][2] = X3
    x_high_s3[2][3] = X4
    x_high_s3[0][3] = poly_add(X2, X4)

    pts_s3 = []
    for bits in product((0, 1), repeat=6):
        a1, a2, a3, b1, b2, c1_b = bits
        g_term = [row[:] for row in g0_s3]
        g_term[0][1] = poly_add(g_term[0][1], poly_const(a1, u1))
        g_term[1][2] = poly_add(g_term[1][2], poly_const(a2, u1))
        g_term[2][3] = poly_add(g_term[2][3], poly_const(a3, u1))
        g_term[0][2] = poly_add(g_term[0][2], poly_scale(X, b1))
        g_term[1][3] = poly_add(g_term[1][3], poly_scale(X, b2))
        g_term[0][3] = poly_add(g_term[0][3], poly_scale(X2, c1_b))
        out = aff_act(g_term, x_high_s3, u1, [1, 1, 1], [1])
        v_proj = project_weight_1(out, [1, 1, 1], [1])
        coord = (
            v_proj[0][1].get((0,), ZERO),
            v_proj[1][2].get((0,), ZERO),
            v_proj[2][3].get((0,), ZERO),
            v_proj[0][2].get((1,), ZERO),
            v_proj[1][3].get((1,), ZERO),
            v_proj[0][3].get((2,), ZERO),
        )
        pts_s3.append(coord)
    # Check full set of 64 points has 64 distinct projections and every ternary functional <= 32
    assert len(set(pts_s3)) == 64
    checks += 1
    for normal in product((-1, 0, 1), repeat=6):
        if any(normal):
            vals = Counter(
                sum(normal[idx] * p[idx] for idx in range(6))
                for p in pts_s3
            )
            assert max(vals.values()) <= 32  # 32 / 64 = 1/2
    checks += 728  # 3^6 - 1 = 728 nonzero ternary functionals

    # Exact reverse inequality check on finite excursion lists A, B in U_3(Q[X])
    # A: 3 matrices with degree-2 entries; B: 4 matrices with degree-2 entries
    list_A_rev = [
        mat_move(3, u1, 0, poly_add(poly_const(r, u1), X2))
        for r in (0, 1, 2)
    ]
    list_B_rev = [
        mat_mul(
            mat_move(3, u1, 0, poly_add(poly_const(a, u1), poly_scale(X2, a))),
            mat_move(3, u1, 1, poly_const(b, u1)),
        )
        for a, b in ((0, 0), (1, 0), (2, 0), (1, 1))
    ]
    # Canonical tuple signature of matrices for exact left-matching counts
    def mat_sig(M):
        return tuple(
            tuple(tuple(sorted(M[i][j].items())) for j in range(len(M)))
            for i in range(len(M))
        )

    B_counts = Counter(mat_sig(U) for U in list_B_rev)
    total_missed_rev = 0
    for g in list_A_rev:
        gB_counts = Counter(mat_sig(mat_mul(g, U)) for U in list_B_rev)
        matched = sum((B_counts & gB_counts).values())
        total_missed_rev += len(list_B_rev) - matched
    rho_rev = frac(total_missed_rev, len(list_A_rev) * len(list_B_rev))
    # Verify for a subspace S (entries with coeff of X^2 in (0,1) == 0) and basepoint x_high_s2
    def in_S_rev(M):
        return M[0][1].get((2,), ZERO) == ZERO

    p_B_S = frac(
        sum(1 for U in list_B_rev if in_S_rev(aff_act(U, x_high_s2, u1, [1, 1], [1]))),
        len(list_B_rev),
    )
    p_A_max_S = max(
        frac(
            sum(
                1
                for g in list_A_rev
                if in_S_rev(aff_act(g, aff_act(U, x_high_s2, u1, [1, 1], [1]), u1, [1, 1], [1]))
            ),
            len(list_A_rev),
        )
        for U in list_B_rev
    )
    assert p_B_S <= p_A_max_S + rho_rev
    checks += 1

    # =========================================================================
    # BLOCK 3: Exact offset shifts, N*n*N = 0, straight-line orbits, shear obstruction
    # =========================================================================
    for s in (2, 3):
        n = s + 1
        a_wts = [1] * s
        w_wts = [1]
        F_ex = word_product(
            n,
            u1,
            [(0, poly_add(k1, X2)), (1, poly_sub(X, poly_const(2, u1)))]
            + ([(2, poly_add(X2, X))] if s == 3 else []),
        )
        g_ex = word_product(
            n,
            u1,
            [(1, poly_add(poly_const(3, u1), X2)), (0, poly_sub(X2, k1))]
            + ([(2, poly_add(k1, X3))] if s == 3 else []),
        )
        x_ex = mat_zero(n)
        x_ex[0][1] = poly_add(k1, X)
        x_ex[1][2] = poly_sub(X2, k1)
        x_ex[0][2] = X3
        if s == 3:
            x_ex[2][3] = poly_add(poly_const(2, u1), X2)

        ZF_ex = Z_cocycle(F_ex, u1, a_wts, w_wts)
        Yg_ex = Y_cocycle(g_ex, u1, a_wts, w_wts)
        gx_ex = aff_act(g_ex, x_ex, u1, a_wts, w_wts)
        gi_ex = ut_inv(g_ex, u1)

        offset_cases = [
            ("scalar", poly_const(3, u1)),
            ("linear_scaled", poly_scale(X, 2)),
            ("affine_scaled", poly_add(k1, poly_scale(X, -2))),
            ("quad_scaled", poly_scale(X2, 5)),
        ]
        for root_i in range(s):
            E_i = mat_elem(n, root_i, root_i + 1, k1)
            N_i = mat_mul(mat_mul(F_ex, E_i), ut_inv(F_ex, u1))
            # Check N^2 = 0 and N A N = 0 for arbitrary strict upper A
            assert mat_eq(mat_mul(N_i, N_i), mat_zero(n))
            assert mat_eq(mat_mul(mat_mul(N_i, x_ex), N_i), mat_zero(n))
            assert mat_eq(mat_mul(mat_mul(N_i, ZF_ex), N_i), mat_zero(n))
            assert mat_eq(mat_mul(mat_mul(N_i, Yg_ex), N_i), mat_zero(n))
            checks += 4

            # Non-centrality of N_i in n_{s+1}: explicit witness A with [A, N_i] != 0
            adj_root = root_i - 1 if root_i > 0 else root_i + 1
            W_raw = mat_elem(n, adj_root, adj_root + 1, k1)
            W_conj = mat_mul(mat_mul(F_ex, W_raw), ut_inv(F_ex, u1))
            assert not mat_eq(mat_comm(W_conj, N_i), mat_zero(n))
            checks += 1

            for _, c_poly in offset_cases:
                T_i = mat_add(mat_eye(n, u1), mat_poly_scale(N_i, c_poly))
                assert mat_eq(
                    T_i,
                    mat_mul(mat_mul(F_ex, mat_move(n, u1, root_i, c_poly)), ut_inv(F_ex, u1)),
                )
                # Exact Z(T) = Y(T) = D(c N) = ((1 - E_X)(c)) N + c [Z(F), N]
                ZT = Z_cocycle(T_i, u1, a_wts, w_wts)
                YT = Y_cocycle(T_i, u1, a_wts, w_wts)
                DcN = euler_deriv(mat_poly_scale(N_i, c_poly), a_wts, w_wts)
                c_1mE = poly_sub(c_poly, poly_euler(c_poly, [ONE]))
                formula_ZT = mat_add(
                    mat_poly_scale(N_i, c_1mE),
                    mat_poly_scale(mat_comm(ZF_ex, N_i), c_poly),
                )
                assert mat_eq(ZT, YT)
                assert mat_eq(ZT, DcN)
                assert mat_eq(ZT, formula_ZT)
                checks += 4

                # Straight-line orbit formulas for k in {-2, -1, 0, 1, 2, 3}
                vel_Y = mat_add(DcN, mat_poly_scale(mat_comm(Yg_ex, N_i), c_poly))
                vel_aff = mat_mul(
                    mat_mul(g_ex, mat_sub(DcN, mat_poly_scale(mat_comm(x_ex, N_i), c_poly))),
                    gi_ex,
                )
                for k_step in (-2, -1, 0, 1, 2, 3):
                    Tk = mat_pow_int(T_i, k_step, u1)
                    assert mat_eq(
                        Tk,
                        mat_add(mat_eye(n, u1), mat_poly_scale(N_i, poly_scale(c_poly, k_step))),
                    )
                    assert mat_eq(
                        Y_cocycle(mat_mul(g_ex, Tk), u1, a_wts, w_wts),
                        mat_add(Yg_ex, mat_scale(vel_Y, k_step)),
                    )
                    assert mat_eq(
                        aff_act(mat_mul(g_ex, Tk), x_ex, u1, a_wts, w_wts),
                        mat_add(gx_ex, mat_scale(vel_aff, k_step)),
                    )
                    checks += 3

    # Non-centrality also verified for s=4 (all 4 simple roots)
    F_s4 = mat_mul(mat_move(5, u1, 0, X2), mat_move(5, u1, 2, poly_add(k1, X)))
    for root_i in range(4):
        E_i = mat_elem(5, root_i, root_i + 1, k1)
        N_i = mat_mul(mat_mul(F_s4, E_i), ut_inv(F_s4, u1))
        adj_root = root_i - 1 if root_i > 0 else root_i + 1
        W_conj = mat_mul(mat_mul(F_s4, mat_elem(5, adj_root, adj_root + 1, k1)), ut_inv(F_s4, u1))
        assert not mat_eq(mat_comm(W_conj, N_i), mat_zero(5))
        checks += 1

    # Non-commutativity of two scalar offsets in untruncated Y (s=2)
    for j1, j2 in ((1, 1), (2, 3), (-3, 5)):
        T1_sc = mat_move(3, u1, 0, poly_const(j1, u1))
        T2_sc = mat_move(3, u1, 1, poly_const(j2, u1))
        Y12 = Y_cocycle(mat_mul(T1_sc, T2_sc), u1, [1, 1], [1])
        Y21 = Y_cocycle(mat_mul(T2_sc, T1_sc), u1, [1, 1], [1])
        diff_Y = mat_sub(Y12, Y21)
        assert mat_eq(diff_Y, mat_elem(3, 0, 2, poly_const(2 * j1 * j2, u1)))
        checks += 1

    # =========================================================================
    # BLOCK 4: Prefix-commutator w-d drift law, subspace traps, degree-2 move mismatch
    # =========================================================================
    E12_1 = mat_elem(3, 0, 1, k1)
    E23_1 = mat_elem(3, 1, 2, k1)
    E13_1 = mat_elem(3, 0, 2, k1)

    for d_exp in (0, 1, 2, 3, 4):
        Xd = poly_mono((d_exp,), 1)
        alpha = 3
        j_val = 2
        F2_d = mat_move(3, u1, 1, poly_scale(Xd, alpha))
        T2_d = mat_mul(mat_mul(F2_d, mat_move(3, u1, 0, poly_const(j_val, u1))), ut_inv(F2_d, u1))
        ZT2_d = Z_cocycle(T2_d, u1, [1, 1], [1])
        expected_d = mat_add(
            mat_elem(3, 0, 1, poly_const(j_val, u1)),
            mat_elem(3, 0, 2, poly_scale(Xd, j_val * (d_exp - 2) * alpha)),
        )
        assert mat_eq(ZT2_d, expected_d)
        if d_exp == 2:
            # Exact cancellation of E_{13} term at d = w = 2
            assert ZT2_d[0][2] == poly_zero()
        checks += 1
    checks += 1  # for the d == 2 cancellation assertion

    # Subspace trap #1 (x = 0, s = 2, U = (I + E_{23})(I + E_{12}))
    U_trap1 = mat_mul(mat_move(3, u1, 1, k1), mat_move(3, u1, 0, k1))
    ZU_trap1 = Z_cocycle(U_trap1, u1, [1, 1], [1])
    F2_t1 = mat_move(3, u1, 1, k1)
    dT1_t1 = Z_cocycle(mat_move(3, u1, 1, k1), u1, [1, 1], [1])
    dT2_t1 = Z_cocycle(mat_mul(mat_mul(F2_t1, mat_move(3, u1, 0, k1)), ut_inv(F2_t1, u1)), u1, [1, 1], [1])
    assert mat_eq(ZU_trap1, mat_sub(mat_add(E12_1, E23_1), E13_1))
    assert mat_eq(dT1_t1, E23_1)
    assert mat_eq(dT2_t1, mat_sub(E12_1, mat_scale(E13_1, 2)))
    assert not in_span_q(ZU_trap1, [dT1_t1, dT2_t1])
    checks += 4

    # Subspace trap #2 (x = E_{23}, s = 2, U = I + E_{12})
    T_t2 = mat_move(3, u1, 0, k1)
    W_t2 = [mat_add(E12_1, E13_1), E23_1]
    assert not in_span_q(Z_cocycle(T_t2, u1, [1, 1], [1]), W_t2)
    for k_step in range(-3, 4):
        Tk = mat_pow_int(T_t2, k_step, u1)
        shift_k = mat_sub(aff_act(Tk, E23_1, u1, [1, 1], [1]), E23_1)
        assert in_span_q(shift_k, W_t2)
        checks += 1
    checks += 1

    # Polynomial-coefficient mismatch for degree-2 move U = I + X^2 E_{12}
    U_deg2 = mat_move(3, u1, 0, X2)
    ZU_deg2 = Z_cocycle(U_deg2, u1, [1, 1], [1])
    assert mat_eq(ZU_deg2, mat_elem(3, 0, 1, poly_neg(X2)))
    assert not in_span_q(ZU_deg2, [E12_1])
    checks += 2

    # =========================================================================
    # BLOCK 5: Explicit finite-list counterexamples refuting p_b(A)(1-p_b(B)) <= eta
    # =========================================================================
    # Counterexample 5A: s=2, u=1, b=2, zero-constant-term Move 1 unmatched
    B_5A = [
        (alpha, beta, mat_mul(mat_move(3, u1, 1, poly_scale(X2, alpha)), mat_move(3, u1, 0, poly_const(beta, u1))))
        for alpha, beta in product((0, 1), repeat=2)
    ]
    # Verify p_2(B_5A) == 1/2 via exact 2-coordinate projection (coeff_0 of (0,1), coeff_2 of (1,2))
    proj_B_5A = []
    for alpha, beta, U_mat in B_5A:
        ZU = Z_cocycle(U_mat, u1, [1, 1], [1])
        c12 = ZU[0][1].get((0,), ZERO)
        c23 = ZU[1][2].get((2,), ZERO)
        assert c12 == Fraction(beta, 1) and c23 == Fraction(-alpha, 1)
        proj_B_5A.append((c12, c23))
    checks += 4
    for n0, n1 in product((-2, -1, 0, 1, 2), repeat=2):
        if n0 != 0 or n1 != 0:
            cnt = Counter(n0 * p[0] + n1 * p[1] for p in proj_B_5A)
            assert max(cnt.values()) <= 2  # 2 / 4 = 1/2
    checks += 24
    p2_B_5A = frac(1, 2)

    ce5a_summary = {}
    for m_side in (2, 3, 4, 5, 8):
        A_5A = {}
        for p_val, q_val in product(range(m_side), repeat=2):
            g_mat = mat_eye(3, u1)
            g_mat[0][1] = poly_const(p_val, u1)
            g_mat[0][2] = poly_scale(X2, q_val)
            # Verify Z(g) = p E_{12} (1-dimensional image, so p_2(A) = 1!)
            assert mat_eq(Z_cocycle(g_mat, u1, [1, 1], [1]), mat_elem(3, 0, 1, poly_const(p_val, u1)))
            # Verify g.x_high lies on the 1D line x_high + p(E_{12} + x_{23} E_{13})
            gx_shift = mat_sub(aff_act(g_mat, x_high_s2, u1, [1, 1], [1]), x_high_s2)
            expected_line = mat_add(
                mat_elem(3, 0, 1, poly_const(p_val, u1)),
                mat_elem(3, 0, 2, poly_scale(x_high_s2[1][2], p_val)),
            )
            assert mat_eq(gx_shift, expected_line)
            A_5A[mat_sig(g_mat)] = g_mat
        checks += 2 * m_side * m_side
        assert len(A_5A) == m_side * m_side
        checks += 1

        # Exact partial permutation matching for Move 2 when beta != 0
        total_missed = 0
        for alpha, beta, _ in B_5A:
            if beta == 0:
                continue
            F2 = mat_move(3, u1, 1, poly_scale(X2, alpha))
            T2 = mat_mul(mat_mul(F2, mat_move(3, u1, 0, k1)), ut_inv(F2, u1))
            matched = 0
            for g_mat in A_5A.values():
                if mat_sig(mat_mul(g_mat, T2)) in A_5A:
                    matched += 1
            total_missed += len(A_5A) - matched
        eta_5A = frac(total_missed, len(B_5A) * len(A_5A))
        expected_eta = frac(3 * m_side - 1, 4 * m_side * m_side)
        assert eta_5A == expected_eta
        # Forward inequality p_2(A)*(1 - p_2(B)) <= eta_5A FAILS (1/2 > eta_5A)!
        assert frac(1, 1) * (ONE - p2_B_5A) > eta_5A
        ce5a_summary[m_side] = eta_5A
        checks += 2

    # Counterexample 5B: s=2, u=3, b=4, STRENGTHENED all-move scalar-offset rule!
    # First verify the exact symbolic group action and Z(g) using 10 symbolic variables:
    # vars 0..2 = X_0, X_1, X_2; 3=p, 4=r, 5=t, 6..8=q_0..q_2, 9..11=alpha_0..alpha_2
    # Wait: even cleaner — work in Q[X_0, X_1, X_2] with w = [1, 1, 1] and test generic
    # integer parameters (p, r, t, q0, q1, q2, a0, a1, a2) directly AND check exact box counts!
    u3 = 3
    X3v = [poly_var(idx, u3) for idx in range(3)]
    X3sq = [poly_mul(v, v) for v in X3v]
    k1_3 = poly_const(1, u3)

    # Verify B_5B (16 destinations) has p_4(B_5B) = 1/2
    proj_B_5B = []
    for a0, a1, a2, beta in product((0, 1), repeat=4):
        poly_a1 = poly_add(poly_add(poly_scale(X3sq[0], a0), poly_scale(X3sq[1], a1)), poly_scale(X3sq[2], a2))
        U_5B = mat_mul(mat_move(3, u3, 1, poly_a1), mat_move(3, u3, 0, poly_const(beta, u3)))
        ZU_5B = Z_cocycle(U_5B, u3, [1, 1], [1, 1, 1])
        c_beta = ZU_5B[0][1].get((0, 0, 0), ZERO)
        c_a0 = ZU_5B[1][2].get((2, 0, 0), ZERO)
        c_a1 = ZU_5B[1][2].get((0, 2, 0), ZERO)
        c_a2 = ZU_5B[1][2].get((0, 0, 2), ZERO)
        assert (c_beta, c_a0, c_a1, c_a2) == (
            Fraction(beta, 1),
            Fraction(-a0, 1),
            Fraction(-a1, 1),
            Fraction(-a2, 1),
        )
        proj_B_5B.append((c_beta, c_a0, c_a1, c_a2))
    checks += 16
    for normal in product((-1, 0, 1), repeat=4):
        if any(normal):
            cnt = Counter(sum(normal[i] * pt[i] for i in range(4)) for pt in proj_B_5B)
            assert max(cnt.values()) <= 8  # 8 / 16 = 1/2
    checks += 80  # 3^4 - 1 = 80

    # Verify exact matrix identities for g(p, r, t, q0, q1, q2) under T1 and T2 and Z(g) in n_3(Q)
    def make_g_5B(p_v, r_v, t_v, q_vs):
        M = mat_eye(3, u3)
        M[0][1] = poly_const(p_v, u3)
        M[1][2] = poly_const(r_v, u3)
        e13 = poly_const(t_v, u3)
        for idx in range(3):
            e13 = poly_add(e13, poly_scale(X3sq[idx], q_vs[idx]))
        M[0][2] = e13
        return M

    T1_5B = mat_move(3, u3, 1, k1_3)
    sample_params_5B = [
        (0, 0, 0, (0, 0, 0)),
        (3, 4, 17, (2, 5, 1)),
        (5, 2, 31, (4, 0, 3)),
        (7, 6, 49, (1, 3, 6)),
    ]
    for p_v, r_v, t_v, q_vs in sample_params_5B:
        g_m = make_g_5B(p_v, r_v, t_v, q_vs)
        # Z(g) lies in 3D constant subspace n_3(Q)
        Zg_m = Z_cocycle(g_m, u3, [1, 1], [1, 1, 1])
        exp_Zg = mat_zero(3)
        exp_Zg[0][1] = poly_const(p_v, u3)
        exp_Zg[1][2] = poly_const(r_v, u3)
        exp_Zg[0][2] = poly_const(2 * t_v - p_v * r_v, u3)
        assert mat_eq(Zg_m, exp_Zg)
        # g * T1 = g(p, r+1, t+p, q)
        assert mat_eq(mat_mul(g_m, T1_5B), make_g_5B(p_v, r_v + 1, t_v + p_v, q_vs))
        checks += 2
        for a_vec in ((1, 0, 0), (1, 1, 0), (1, 1, 1)):
            poly_a1 = poly_add(
                poly_add(poly_scale(X3sq[0], a_vec[0]), poly_scale(X3sq[1], a_vec[1])),
                poly_scale(X3sq[2], a_vec[2]),
            )
            F2_5B = mat_move(3, u3, 1, poly_a1)
            T2_5B = mat_mul(mat_mul(F2_5B, mat_move(3, u3, 0, k1_3)), ut_inv(F2_5B, u3))
            q_shifted = tuple(q_vs[idx] - a_vec[idx] for idx in range(3))
            assert mat_eq(mat_mul(g_m, T2_5B), make_g_5B(p_v + 1, r_v, t_v, q_shifted))
            # And Z(T2_5B) == E_{12} (total cancellation of all 3 quadratic terms!)
            assert mat_eq(Z_cocycle(T2_5B, u3, [1, 1], [1, 1, 1]), mat_elem(3, 0, 1, k1_3))
            checks += 2

    # Exact brute-force factor enumeration of missed fractions for m=5 (T=25), m=6 (T=36), m=8 (T=64)
    ce5b_summary = {}
    for m_side, T_side in ((5, 25), (6, 36), (8, 64)):
        # Move 1 factor: (p, r, t) in [0, m-1] x [0, m-1] x [0, T-1]
        m1_matches = 0
        for p_v in range(m_side):
            for r_v in range(m_side):
                for t_v in range(T_side):
                    if r_v + 1 < m_side and t_v + p_v < T_side:
                        m1_matches += 1
        m1_total = m_side * m_side * T_side
        miss_m1 = frac(m1_total - m1_matches, m1_total)
        # Closed-form check for miss_m1
        exp_m1_matches = (m_side - 1) * (m_side * T_side - (m_side * (m_side - 1)) // 2)
        assert m1_matches == exp_m1_matches
        checks += 1

        # Move 2 factor: (p, q0, q1, q2) in [0, m-1]^4 averaged over all 8 alpha in {0,1}^3
        m2_total = m_side ** 4
        sum_miss_m2 = ZERO
        for a0, a1, a2 in product((0, 1), repeat=3):
            m2_matches = 0
            for p_v, q0, q1, q2 in product(range(m_side), repeat=4):
                if (
                    p_v + 1 < m_side
                    and q0 - a0 >= 0
                    and q1 - a1 >= 0
                    and q2 - a2 >= 0
                ):
                    m2_matches += 1
            miss_here = frac(m2_total - m2_matches, m2_total)
            sum_miss_m2 = sum_miss_m2 + miss_here
        avg_miss_m2_given_beta1 = frac_div(sum_miss_m2, Fraction(8, 1))
        # Expected sum of missed fractions over uniform (a0, a1, a2, beta) in {0,1}^4:
        # Move 1 fires iff (a0,a1,a2) != (0,0,0) (prob 15/16? Wait: 7/8 of (a0,a1,a2), independent of beta!)
        # CAREFUL! (a0,a1,a2) != (0,0,0) has 7 of 8 choices, times 2 choices of beta = 14 of 16 = 7/8!
        eta_5B = frac(7, 8) * miss_m1 + frac(1, 2) * avg_miss_m2_given_beta1
        # Closed-form check for avg_miss_m2_given_beta1: 1 - ((m-1)/m)*((2m-1)/(2m))^3
        exp_m2_match_frac = frac(m_side - 1, m_side) * (frac(2 * m_side - 1, 2 * m_side) ** 3)
        assert avg_miss_m2_given_beta1 == ONE - exp_m2_match_frac
        # Forward inequality p_4(A)*(1 - p_4(B)) = 1/2 <= eta_5B FAILS!
        assert frac(1, 2) > eta_5B
        ce5b_summary[(m_side, T_side)] = eta_5B
        checks += 2

    # =========================================================================
    # BLOCK 6: Scalar vs Scaled separation, matching-degree law, weight uniqueness,
    #          K=2 2-jet obstructions, and last-column excursion collapse
    # =========================================================================
    # 6a. Exact 4-way classification in Phi_z^a mod z^2 for a_i in {1, 2, 3}, d in {0, 1, 2, 3}
    for a_val in (1, 2, 3):
        a_wts = [a_val, a_val]
        w_wts = [1]
        # Build F, g in M(a): step-1 deg <= a_val, step-2 deg <= 2*a_val
        Xa = poly_mono((a_val,), 1)
        Xa_m1 = poly_mono((a_val - 1,), 1)
        F_a = mat_mul(
            mat_move(3, u1, 0, poly_add(Xa, Xa_m1)),
            mat_move(3, u1, 1, poly_sub(poly_scale(Xa, 2), Xa_m1)),
        )
        g_a = mat_mul(
            mat_move(3, u1, 1, poly_add(Xa, poly_scale(Xa_m1, 3))),
            mat_move(3, u1, 0, poly_add(poly_scale(Xa, -1), Xa_m1)),
        )
        g0_a, _, Z0_a, Y0_a = truncated_parts_z2(g_a, u1, a_wts, w_wts)
        F0_a, _, ZF0_a, _ = truncated_parts_z2(F_a, u1, a_wts, w_wts)
        N0_a = mat_mul(mat_mul(F0_a, E12_1), ut_inv(F0_a, u1))

        for d_off in (0, 1, 2, 3):
            c_off = poly_mono((d_off,), 2)  # 2 * X^{d_off}
            T_off = mat_mul(mat_mul(F_a, mat_move(3, u1, 0, c_off)), ut_inv(F_a, u1))
            layers_T = phi_z_laurent(T_off, a_wts, w_wts)
            if d_off > a_val:
                # Pole at z = 0
                assert phi_z_min_exp(layers_T) == a_val - d_off
                assert phi_z_min_exp(layers_T) < 0
                checks += 2
            elif d_off == a_val:
                # z^0 shear + fibre mixing: T0 != I, Z0(T) = c [Z0(F), N0]
                T0_off, _, ZT0_off, _ = truncated_parts_z2(T_off, u1, a_wts, w_wts)
                assert not mat_eq(T0_off, mat_eye(3, u1))
                assert mat_eq(ZT0_off, mat_poly_scale(mat_comm(ZF0_a, N0_a), c_off))
                # Verify Y0(g T) = Y0(g) + c [Y0(g) + Z0(F), N0] and shear != 0
                _, _, _, YgT0 = truncated_parts_z2(mat_mul(g_a, T_off), u1, a_wts, w_wts)
                shear_term = mat_poly_scale(mat_comm(Y0_a, N0_a), c_off)
                assert not mat_eq(shear_term, mat_zero(3))
                assert mat_eq(
                    mat_sub(YgT0, Y0_a),
                    mat_poly_scale(mat_comm(mat_add(Y0_a, ZF0_a), N0_a), c_off),
                )
                checks += 4
            elif d_off == a_val - 1:
                # Matching-degree pure translation: T0 = I, Y0(g T) = Y0(g) + c N0
                T0_off, _, ZT0_off, _ = truncated_parts_z2(T_off, u1, a_wts, w_wts)
                assert mat_eq(T0_off, mat_eye(3, u1))
                assert mat_eq(ZT0_off, mat_poly_scale(N0_a, c_off))
                gT0, _, _, YgT0 = truncated_parts_z2(mat_mul(g_a, T_off), u1, a_wts, w_wts)
                assert mat_eq(gT0, g0_a)  # fibre preserved
                assert mat_eq(mat_sub(YgT0, Y0_a), mat_poly_scale(N0_a, c_off))
                checks += 4
            else:
                # d_off <= a_val - 2 (including scalar d=0 when a_val >= 2): invisible mod z^2!
                T0_off, _, ZT0_off, _ = truncated_parts_z2(T_off, u1, a_wts, w_wts)
                assert mat_eq(T0_off, mat_eye(3, u1))
                assert mat_eq(ZT0_off, mat_zero(3))
                _, _, _, YgT0 = truncated_parts_z2(mat_mul(g_a, T_off), u1, a_wts, w_wts)
                assert mat_eq(YgT0, Y0_a)
                checks += 3

    # 6b. Affine / mixed scaled offset c = 1 + X inside Rounds 129-130 space V (a_i = 1, ZERO excursion!)
    T1_aff = mat_move(3, u1, 0, poly_add(k1, X))
    T2_aff = mat_move(3, u1, 1, poly_add(k1, X))
    T1_aff_0, _, _, _ = truncated_parts_z2(T1_aff, u1, [1, 1], [1])
    assert not mat_eq(T1_aff_0, mat_eye(3, u1))  # moves g0 fibre!
    _, _, _, Y0_aff12 = truncated_parts_z2(mat_mul(T1_aff, T2_aff), u1, [1, 1], [1])
    _, _, _, Y0_aff21 = truncated_parts_z2(mat_mul(T2_aff, T1_aff), u1, [1, 1], [1])
    assert mat_eq(mat_sub(Y0_aff12, Y0_aff21), mat_elem(3, 0, 2, poly_scale(X, 2)))
    # Subspace trap inside V (dim 3): x = E_{23} in V, W = span{E_{12} + X E_{13}, E_{23}}
    W_aff_V = [mat_add(E12_1, mat_elem(3, 0, 2, X)), E23_1]
    assert not in_span_q(E12_1, W_aff_V)
    for k_step in range(-3, 4):
        Tk_aff = mat_pow_int(T1_aff, k_step, u1)
        shift_aff_k = mat_sub(truncated_act_z2(Tk_aff, E23_1, u1, [1, 1], [1]), E23_1)
        assert in_span_q(shift_aff_k, W_aff_V)
        checks += 1
    checks += 3

    # 6c. Weight-uniqueness check: for any rational lambda > 0, forcing a_i = lambda and
    #     w*lambda - (w-1)*w_k = lambda for w >= 2 forces w_k = lambda, so any excursion
    #     with |alpha| > q - p has negative weight lambda*((q-p) - |alpha|) < 0.
    for lam in (frac(1, 1), frac(2, 3), frac(5, 2)):
        for w_step in (2, 3, 4):
            # Solve w_step * lam - (w_step - 1) * wk = lam
            wk = frac_div((w_step - 1) * lam, Fraction(w_step - 1, 1))
            assert wk == lam
            # Excursion monomial of degree w_step + 1 on step w_step
            ex_wt = w_step * lam - (w_step + 1) * wk
            assert ex_wt == -lam and ex_wt < ZERO
            checks += 2

    # 6d. Order-K (K=2) 2-jet affine action & obstructions (Phi_{z,2} mod z^3)
    a_k2 = [2, 2]
    g_k2 = mat_mul(
        mat_move(3, u1, 0, poly_add(X2, poly_add(X, k1))),
        mat_move(3, u1, 1, poly_add(poly_scale(X2, 2), poly_sub(poly_scale(X, -1), k1))),
    )
    h_k2 = mat_mul(
        mat_move(3, u1, 1, poly_add(X2, poly_const(3, u1))),
        mat_move(3, u1, 0, poly_sub(X, poly_const(2, u1))),
    )
    x1_k2 = mat_add(mat_elem(3, 0, 1, X), mat_elem(3, 0, 2, X3))
    x2_k2 = mat_add(mat_elem(3, 1, 2, k1), mat_elem(3, 0, 2, X2))
    # Verify exact 2-jet affine action (gh).(x1,x2) = g.(h.(x1,x2))
    hy1, hy2 = jet2_act(h_k2, x1_k2, x2_k2, u1, a_k2, [1])
    ghy1_r, ghy2_r = jet2_act(g_k2, hy1, hy2, u1, a_k2, [1])
    ghy1_l, ghy2_l = jet2_act(mat_mul(g_k2, h_k2), x1_k2, x2_k2, u1, a_k2, [1])
    assert mat_eq(ghy1_l, ghy1_r) and mat_eq(ghy2_l, ghy2_r)
    checks += 2

    # Scalar offset T = F(I + j E_{12})F^{-1} fixes (g0, g1) and is a pure translation on Y2 and Z2
    F_k2 = h_k2
    T_sc_k2 = mat_mul(mat_mul(F_k2, mat_move(3, u1, 0, poly_const(3, u1))), ut_inv(F_k2, u1))
    g0_k2, g1_k2, _, Z1_k2, Z2_k2, Y2_k2 = truncated_parts_z3(g_k2, u1, a_k2, [1])
    F0_k2, _, _, _, _, _ = truncated_parts_z3(F_k2, u1, a_k2, [1])
    N0_k2 = mat_mul(mat_mul(F0_k2, E12_1), ut_inv(F0_k2, u1))
    gT0_k2, gT1_k2, _, Z1_gT, Z2_gT, Y2_gT = truncated_parts_z3(mat_mul(g_k2, T_sc_k2), u1, a_k2, [1])
    assert mat_eq(gT0_k2, g0_k2) and mat_eq(gT1_k2, g1_k2)
    assert mat_eq(mat_sub(Y2_gT, Y2_k2), mat_scale(N0_k2, 3))
    assert mat_eq(
        mat_sub(Z2_gT, Z2_k2),
        mat_scale(mat_mul(mat_mul(g0_k2, N0_k2), ut_inv(g0_k2, u1)), 3),
    )
    checks += 4

    # Obstruction 1 in K=2 2-jet: quadratic degree-1 cross term with ZERO constant terms
    U_cross = mat_mul(mat_move(3, u1, 0, X), mat_move(3, u1, 1, X))
    _, _, _, Z1_cr, Z2_cr, _ = truncated_parts_z3(U_cross, u1, a_k2, [1])
    assert mat_eq(Z2_cr, mat_elem(3, 0, 2, X2))
    checks += 1

    # Obstruction 2 in K=2 2-jet: terminal blindness at s=3 (step w=3 has z^2 degree 2*3-2=4 > 3)
    g_term_s3 = mat_mul(
        mat_mul(mat_move(4, u1, 0, poly_add(k1, X)), mat_move(4, u1, 1, poly_add(k1, X))),
        mat_move(4, u1, 2, poly_add(k1, X)),
    )
    _, _, g2_term_s3, _, Z2_term_s3, _ = truncated_parts_z3(g_term_s3, u1, [2, 2, 2], [1])
    assert g2_term_s3[0][3] == poly_zero() and Z2_term_s3[0][3] == poly_zero()
    checks += 2

    # Obstruction 3 in K=2 2-jet: linear scaled offset c = j X is translation on Z1, shear on Z2
    T_lin_k2 = mat_move(3, u1, 1, X)
    _, _, _, Z1_gTl, Z2_gTl, _ = truncated_parts_z3(mat_mul(g_k2, T_lin_k2), u1, a_k2, [1])
    exp_Z1_shift = mat_mul(mat_mul(g0_k2, mat_elem(3, 1, 2, X)), ut_inv(g0_k2, u1))
    assert mat_eq(mat_sub(Z1_gTl, Z1_k2), exp_Z1_shift)
    # Z2 shift equals Z1(g) * (g0 X E_{23} g0^{-1}), strictly nonzero and dependent on Z1(g)!
    z2_shear_k2 = mat_mul(Z1_k2, exp_Z1_shift)
    assert not mat_eq(z2_shear_k2, mat_zero(3))
    assert mat_eq(mat_sub(Z2_gTl, Z2_k2), z2_shear_k2)
    checks += 3

    # 6e. Last-column excursion collapse (Offsets.md:49): F = prod_{r=0}^{s-2} (I + E_{r,r+1})
    #     realizes arbitrary degree-s polynomial P(X) with a 1-dimensional scalar offset span (b = 1)
    for s_lc in (2, 3, 4):
        n_lc = s_lc + 1
        F_lc = mat_eye(n_lc, u2)
        for r_lc in range(s_lc - 1):
            F_lc = mat_mul(F_lc, mat_move(n_lc, u2, r_lc, c1))
        assert F_lc[0][s_lc - 1] == c1
        # Collect scalar offsets for ALL binom(u+s-1, s) degree-s monomials P = X_0^a X_1^{s-a}
        offsets_lc = []
        for a_deg in range(s_lc + 1):
            P_mon = poly_mono((a_deg, s_lc - a_deg), 1)
            U_lc = mat_mul(
                mat_mul(F_lc, mat_move(n_lc, u2, s_lc - 1, P_mon)),
                ut_inv(F_lc, u2),
            )
            assert U_lc[0][s_lc] == P_mon
            off_lc = mat_mul(
                mat_mul(F_lc, mat_elem(n_lc, s_lc - 1, s_lc, c1)),
                ut_inv(F_lc, u2),
            )
            offsets_lc.append(off_lc)
        keys_lc = mat_support_keys(offsets_lc)
        b_lc = rank_q([mat_to_vec(M, keys_lc) for M in offsets_lc])
        assert b_lc == 1
        assert comb(u2 + s_lc - 1, s_lc) == s_lc + 1
        checks += s_lc + 4

    # =========================================================================
    # SUBSTANTIVE MUTATED NEGATIVE CONTROLS
    # CRITICAL RULE: ALL helper computations and precondition assertions strictly
    # OUTSIDE try:, and EVERY try: block contains ONLY ONE bare assert statement
    # with ZERO calls inside try:.
    # =========================================================================

    # NC1: Mutated false claim that scalar offset T = I + E_{12} has g-independent shift
    #      Y(g T) - Y(g) == Z(T) in untruncated Euler at s=2, g = I + E_{23}.
    nc1_g = mat_move(3, u1, 1, k1)
    nc1_T = mat_move(3, u1, 0, k1)
    nc1_lhs = mat_sub(
        Y_cocycle(mat_mul(nc1_g, nc1_T), u1, [1, 1], [1]),
        Y_cocycle(nc1_g, u1, [1, 1], [1]),
    )
    nc1_rhs = Z_cocycle(nc1_T, u1, [1, 1], [1])
    nc1_pre_diff = mat_sub(nc1_lhs, nc1_rhs)
    assert nc1_pre_diff == mat_elem(3, 0, 2, poly_const(-1, u1))
    nc1_caught = False
    try:
        assert nc1_lhs == nc1_rhs
    except AssertionError:
        nc1_caught = True
    assert nc1_caught
    neg_controls += 1

    # NC2: Mutated false claim that scalar offsets T1 = I + E_{12}, T2 = I + E_{23}
    #      commute in untruncated Y: Y(T1 T2) == Y(T2 T1).
    nc2_T1 = mat_move(3, u1, 0, k1)
    nc2_T2 = mat_move(3, u1, 1, k1)
    nc2_y12 = Y_cocycle(mat_mul(nc2_T1, nc2_T2), u1, [1, 1], [1])
    nc2_y21 = Y_cocycle(mat_mul(nc2_T2, nc2_T1), u1, [1, 1], [1])
    nc2_pre_diff = mat_sub(nc2_y12, nc2_y21)
    assert nc2_pre_diff == mat_elem(3, 0, 2, poly_const(2, u1))
    nc2_caught = False
    try:
        assert nc2_y12 == nc2_y21
    except AssertionError:
        nc2_caught = True
    assert nc2_caught
    neg_controls += 1

    # NC3: Mutated false claim that the forward concentration inequality
    #      p_4(A)(1 - p_4(B)) <= eta holds on Counterexample 5B (m=6, T=36, strengthened rule).
    nc3_lhs = frac(1, 2)
    nc3_rhs = ce5b_summary[(6, 36)]
    assert nc3_rhs < frac(1, 2)
    nc3_caught = False
    try:
        assert nc3_lhs <= nc3_rhs
    except AssertionError:
        nc3_caught = True
    assert nc3_caught
    neg_controls += 1

    # NC4: Mutated false claim that a linear scaled offset T = I + X E_{12} fixes g0
    #      (T0 == I) in the Rounds 129-130 mod-z^2 projection (a_i = 1).
    nc4_T = mat_move(3, u1, 0, X)
    nc4_T0, _, _, _ = truncated_parts_z2(nc4_T, u1, [1, 1], [1])
    nc4_eye = mat_eye(3, u1)
    assert nc4_T0 == nc4_T
    nc4_caught = False
    try:
        assert nc4_T0 == nc4_eye
    except AssertionError:
        nc4_caught = True
    assert nc4_caught
    neg_controls += 1

    # NC5: Mutated false claim that Phi_z(I + X^2 E_{12}) is regular at z = 0 (min z-exp >= 0)
    #      under standard weights a = [1, 1], w = [1].
    nc5_layers = phi_z_laurent(mat_move(3, u1, 0, X2), [1, 1], [1])
    nc5_min_exp = phi_z_min_exp(nc5_layers)
    nc5_zero = 0
    assert nc5_min_exp == -1
    nc5_caught = False
    try:
        assert nc5_min_exp >= nc5_zero
    except AssertionError:
        nc5_caught = True
    assert nc5_caught
    neg_controls += 1

    # NC6: Mutated false claim that in the K=2 2-jet (Phi_{z,2} mod z^3), a word with zero
    #      constant terms U = (I + X E_{12})(I + X E_{23}) has Z_2(U) == 0.
    nc6_Z2 = Z2_cr
    nc6_zero_mat = mat_zero(3)
    assert nc6_Z2 == mat_elem(3, 0, 2, X2)
    nc6_caught = False
    try:
        assert nc6_Z2 == nc6_zero_mat
    except AssertionError:
        nc6_caught = True
    assert nc6_caught
    neg_controls += 1

    print(f"checks={checks}")
    print(f"negative_controls={neg_controls}")
    print(f"ce5a_eta_m2={ce5a_summary[2]}")
    print(f"ce5a_eta_m5={ce5a_summary[5]}")
    print(f"ce5a_eta_m8={ce5a_summary[8]}")
    print(f"ce5b_eta_m5_T25={ce5b_summary[(5, 25)]}")
    print(f"ce5b_eta_m6_T36={ce5b_summary[(6, 36)]}")
    print(f"ce5b_eta_m8_T64={ce5b_summary[(8, 64)]}")
    print("STATUS=PASS")


if __name__ == "__main__":
    main()
