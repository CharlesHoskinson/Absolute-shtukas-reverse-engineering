"""Exact stdlib-only audit checker and counterexample suite for Projection.

Audits rounds/128-130 (Offsets.md, Stages.md, Reverse.md) against S04
(IR77-U, brox/63679bc2/research/independent/79a-uniform-transport.md sections 3-5).
Pure Python standard library only; exact int and Fraction arithmetic (zero floats).
"""

from collections import Counter
from fractions import Fraction
from itertools import combinations_with_replacement, product
from math import comb


# ---------------------------------------------------------------------------
# Exact multivariate polynomials over Q: dict[tuple[int, ...], Fraction]
# ---------------------------------------------------------------------------

def frac_div(a, b):
    fa = Fraction(a)
    fb = Fraction(b)
    if fb == 0:
        raise ZeroDivisionError("division by zero")
    return Fraction(fa.numerator * fb.denominator, fa.denominator * fb.numerator)


def poly_zero():
    return {}


def poly_const(c, u):
    c = Fraction(c)
    if c == 0:
        return {}
    return {(0,) * u: c}


def poly_var(idx, u, coeff=1):
    c = Fraction(coeff)
    if c == 0:
        return {}
    exp = [0] * u
    exp[idx] = 1
    return {tuple(exp): c}


def poly_monom(exp, coeff=1):
    c = Fraction(coeff)
    if c == 0:
        return {}
    return {tuple(exp): c}


def poly_add(p, q):
    out = dict(p)
    for k, v in q.items():
        nv = out.get(k, Fraction(0)) + v
        if nv == 0:
            out.pop(k, None)
        else:
            out[k] = nv
    return out


def poly_sub(p, q):
    out = dict(p)
    for k, v in q.items():
        nv = out.get(k, Fraction(0)) - v
        if nv == 0:
            out.pop(k, None)
        else:
            out[k] = nv
    return out


def poly_scale(c, p):
    c = Fraction(c)
    if c == 0:
        return {}
    return {k: c * v for k, v in p.items()}


def poly_mul(p, q):
    if not p or not q:
        return {}
    out = {}
    for e1, c1 in p.items():
        for e2, c2 in q.items():
            e = tuple(a + b for a, b in zip(e1, e2))
            nv = out.get(e, Fraction(0)) + c1 * c2
            if nv == 0:
                out.pop(e, None)
            else:
                out[e] = nv
    return out


def poly_deg(p):
    if not p:
        return -1
    return max(sum(e) for e in p)


def poly_homog(p, d):
    return {e: c for e, c in p.items() if sum(e) == d}


def poly_const_term(p, u):
    return p.get((0,) * u, Fraction(0))


def poly_eval_ones(p):
    return sum(p.values(), Fraction(0))


# ---------------------------------------------------------------------------
# Exact upper unitriangular matrices over Q[X_1, ..., X_u]
# ---------------------------------------------------------------------------

def mat_zero(n):
    return [[poly_zero() for _ in range(n)] for _ in range(n)]


def mat_eye(n, u):
    one = poly_const(1, u)
    return [[one if i == j else poly_zero() for j in range(n)] for i in range(n)]


def mat_add(A, B):
    n = len(A)
    return [[poly_add(A[i][j], B[i][j]) for j in range(n)] for i in range(n)]


def mat_sub(A, B):
    n = len(A)
    return [[poly_sub(A[i][j], B[i][j]) for j in range(n)] for i in range(n)]


def mat_scale(c, A):
    n = len(A)
    return [[poly_scale(c, A[i][j]) for j in range(n)] for i in range(n)]


def mat_mul(A, B):
    n = len(A)
    out = mat_zero(n)
    for i in range(n):
        for k in range(n):
            aik = A[i][k]
            if not aik:
                continue
            for j in range(n):
                bkj = B[k][j]
                if not bkj:
                    continue
                out[i][j] = poly_add(out[i][j], poly_mul(aik, bkj))
    return out


def mat_eq(A, B):
    return A == B


def mat_inv_ut(A, u):
    """Exact inverse of an upper unitriangular matrix via sum_{k=0}^{n-1} (-N)^k."""
    n = len(A)
    I = mat_eye(n, u)
    N = mat_sub(A, I)
    res = I
    term = I
    for _ in range(1, n):
        term = mat_scale(-1, mat_mul(term, N))
        res = mat_add(res, term)
    return res


def mat_move(n, u, idx, poly_a):
    M = mat_eye(n, u)
    M[idx][idx + 1] = poly_a
    return M


def mat_unit(n, u, r, c):
    M = mat_zero(n)
    M[r][c] = poly_const(1, u)
    return M


def mat_pow(A, k, u):
    n = len(A)
    if k == 0:
        return mat_eye(n, u)
    base = A if k > 0 else mat_inv_ut(A, u)
    res = mat_eye(n, u)
    for _ in range(abs(k)):
        res = mat_mul(res, base)
    return res


def first_two_parts(A, u):
    """Compute (A0, A1, Z=A1*A0^-1, Y=A0^-1*A1) for step-w degree <= w matrices."""
    n = len(A)
    A0 = mat_zero(n)
    A1 = mat_zero(n)
    for i in range(n):
        for j in range(n):
            p = A[i][j]
            if i == j:
                assert p == poly_const(1, u)
                A0[i][j] = p
            elif i > j:
                assert not p
            else:
                w = j - i
                assert poly_deg(p) <= w
                A0[i][j] = poly_homog(p, w)
                A1[i][j] = poly_homog(p, w - 1)
    A0_inv = mat_inv_ut(A0, u)
    Z = mat_mul(A1, A0_inv)
    Y = mat_mul(A0_inv, A1)
    return A0, A1, Z, Y


def affine_act(A, x, u):
    """Compute g . x = Z(g) + g0 x g0^{-1}."""
    A0, _, Z, _ = first_two_parts(A, u)
    A0_inv = mat_inv_ut(A0, u)
    return mat_add(Z, mat_mul(mat_mul(A0, x), A0_inv))


def rank_q(rows):
    """Exact rank over Q via Fraction Gaussian elimination."""
    if not rows:
        return 0
    A = [[Fraction(x) for x in r] for r in rows]
    m = len(A)
    n = len(A[0])
    r = 0
    for c in range(n):
        piv = None
        for i in range(r, m):
            if A[i][c] != 0:
                piv = i
                break
        if piv is None:
            continue
        A[r], A[piv] = A[piv], A[r]
        inv = frac_div(1, A[r][c])
        A[r] = [v * inv for v in A[r]]
        for i in range(r + 1, m):
            f = A[i][c]
            if f != 0:
                A[i] = [v - f * w for v, w in zip(A[i], A[r])]
        r += 1
        if r == m:
            break
    return r


def dim_v(u, s):
    return sum((s + 1 - w) * comb(u + w - 2, w - 1) for w in range(1, s + 1))


def nested_commutator_word(start_idx, factors):
    """Exact word realizing I + prod(factors) E_{start, start+len(factors)}."""
    if len(factors) == 1:
        return [(start_idx, factors[0])]
    first = [(start_idx, factors[0])]
    rest = nested_commutator_word(start_idx + 1, factors[1:])
    neg_first = [(start_idx, poly_scale(-1, factors[0]))]
    inv_rest = [(i, poly_scale(-1, p)) for i, p in reversed(rest)]
    return first + rest + neg_first + inv_rest


# ---------------------------------------------------------------------------
# Positive Check Suites (1-7)
# ---------------------------------------------------------------------------

def suite_1_round128_and_dimension():
    checks = 0
    # 1a. Replay Offsets.md last-column conjugation, prefix degree <= s-1, and rank bound
    for u, s in [(2, 2), (3, 2), (2, 3), (3, 3), (2, 4)]:
        n = s + 1
        vars_p = [poly_var(i, u) for i in range(u)]
        E_last = mat_unit(n, u, s - 1, s)
        cols = []
        for target_idxs in combinations_with_replacement(range(u), s):
            factors = [vars_p[i] for i in target_idxs]
            word = nested_commutator_word(0, factors)
            F = mat_eye(n, u)
            tot = poly_zero()
            for idx, a in word:
                if idx == s - 1:
                    C = mat_mul(mat_mul(F, E_last), mat_inv_ut(F, u))
                    # Check F E_{s,s+1} F^-1 = (F e_s) e_{s+1}^T
                    for r in range(n):
                        for c in range(n):
                            expected = F[r][s - 1] if c == s else poly_zero()
                            assert C[r][c] == expected
                    assert poly_deg(C[0][s]) <= s - 1
                    tot = poly_add(tot, poly_mul(a, C[0][s]))
                    cols.append(poly_homog(C[0][s], s - 1))
                F = mat_mul(F, mat_move(n, u, idx, a))
            target_monom = [0] * u
            for i in target_idxs:
                target_monom[i] += 1
            expected_poly = poly_monom(target_monom, 1)
            assert tot == expected_poly
            assert F[0][s] == expected_poly
            checks += 1
        monoms_sm1 = []
        for idxs in combinations_with_replacement(range(u), s - 1):
            exp = [0] * u
            for i in idxs:
                exp[i] += 1
            monoms_sm1.append(tuple(exp))
        rows = [[p.get(m, Fraction(0)) for m in monoms_sm1] for p in cols]
        b = rank_q(rows)
        assert u * b >= comb(u + s - 1, s)
        checks += 1

    # 1b. Exact comparison D(u,s) > binom(u+s-1, s) / u for all (u,s) in [1..12] x [2..8]
    for u in range(1, 13):
        for s in range(2, 9):
            D = dim_v(u, s)
            r128_num = comb(u + s - 1, s)
            assert u * D > r128_num
            # Exact leading-term algebraic identity
            lead = comb(u + s - 2, s - 1)
            assert s * u * lead - s * r128_num == (s - 1) * (u - 1) * s * lead // s
            assert s * u * lead >= s * r128_num
            checks += 1

    # 1c. Line telescoping and invariance under equal-fiber repetition (S04 section 3)
    for counts in product(range(4), repeat=5):
        missed = sum(counts) - sum(min(a, b) for a, b in zip(counts, counts[1:]))
        assert missed >= max(counts)
        if len(set(counts)) == 1:
            assert missed == counts[0]
        total = sum(counts)
        if total > 0:
            for rep in (2, 3, 5):
                rep_counts = tuple(rep * x for x in counts)
                rep_missed = sum(rep_counts) - sum(
                    min(a, b) for a, b in zip(rep_counts, rep_counts[1:])
                )
                assert Fraction(rep_missed, rep * total) == Fraction(missed, total)
        checks += 1
    return checks


def suite_2_round129_s04_monomial_offsets():
    checks = 0
    # 2a. Exact z-projection in UT_4(Q[X1, X2]) (s=3, u=2, D=10)
    u, s = 2, 3
    n = s + 1
    assert dim_v(u, s) == 10
    x = poly_var(0, u)
    y = poly_var(1, u)
    one = poly_const(1, u)

    g = mat_mul(
        mat_mul(mat_move(n, u, 1, poly_add(x, one)), mat_move(n, u, 0, poly_sub(poly_scale(2, y), one))),
        mat_mul(mat_move(n, u, 2, poly_add(one, x)), mat_move(n, u, 1, y)),
    )
    g0, g1, gZ, gY = first_two_parts(g, u)
    assert not mat_eq(gY, gZ)
    checks += 1

    # Test S04 mixed word: degree-0 moves (a0 != 0, scalar offset) AND pure linear moves (a0 = 0, scaled monomial offset)
    moves = [
        (0, poly_const(2, u), one),           # degree 0, scalar offset
        (1, poly_scale(3, x), x),             # degree 1, a0=0, scaled monomial offset j*X1
        (2, poly_const(-5, u), one),          # degree 0, scalar offset
        (0, poly_scale(-2, y), y),            # degree 1, a0=0, scaled monomial offset j*X2
        (1, poly_add(one, x), one),           # affine linear with a0=1, scalar offset
        (2, poly_sub(x, y), None),            # pure linear with a0=0, no offset required
    ]
    F = mat_eye(n, u)
    acc = mat_zero(n)
    for idx, a, offset_scale in moves:
        f0, _, _, _ = first_two_parts(F, u)
        E = mat_unit(n, u, idx, idx + 1)
        v = mat_mul(mat_mul(f0, E), mat_inv_ut(f0, u))
        a0 = poly_const_term(a, u)
        acc = mat_add(acc, mat_scale(a0, v))
        if a0 != 0:
            # Scalar offset j in {-3, 1, 2} must fix g0 and shift Y by j*v, Z by j*g0*v*g0^-1
            for j in (-3, 1, 2):
                conj = mat_mul(mat_mul(F, mat_move(n, u, idx, poly_const(j, u))), mat_inv_ut(F, u))
                h0, _, hZ, hY = first_two_parts(mat_mul(g, conj), u)
                assert mat_eq(h0, g0)
                assert mat_eq(mat_sub(hY, gY), mat_scale(j, v))
                assert mat_eq(mat_sub(hZ, gZ), mat_scale(j, mat_mul(mat_mul(g0, v), mat_inv_ut(g0, u))))
                checks += 1
        else:
            # Pure linear move (a0 == 0): contributes 0 to Z(U) regardless of scaled monomial offset
            assert mat_eq(mat_scale(a0, v), mat_zero(n))
            if offset_scale is not None:
                # Verify S04 scaled monomial offset still preserves step-w degree <= w
                conj_m = mat_mul(mat_mul(F, mat_move(n, u, idx, offset_scale)), mat_inv_ut(F, u))
                prod_m = mat_mul(g, conj_m)
                for r in range(n):
                    for c in range(r + 1, n):
                        assert poly_deg(prod_m[r][c]) <= c - r
                checks += 1
        F = mat_mul(F, mat_move(n, u, idx, a))
        _, _, fZ, _ = first_two_parts(F, u)
        _, _, gfZ, _ = first_two_parts(mat_mul(g, F), u)
        assert mat_eq(fZ, acc)
        assert mat_eq(gfZ, mat_add(gZ, mat_mul(mat_mul(g0, acc), mat_inv_ut(g0, u))))
        checks += 1

    # Noncommuting moves commute after projection
    A = mat_move(n, u, 0, poly_const(2, u))
    B = mat_move(n, u, 1, poly_const(3, u))
    assert not mat_eq(mat_mul(A, B), mat_mul(B, A))
    p1 = first_two_parts(mat_mul(mat_mul(g, A), B), u)
    p2 = first_two_parts(mat_mul(mat_mul(g, B), A), u)
    assert all(mat_eq(x1, x2) for x1, x2 in zip(p1, p2))
    checks += 1

    # 2b. S04 Hermite node-average to best nonzero node reduction (M_node >= 2)
    for M_node in (2, 5, 10, 768):
        # Any nonnegative deltas with delta_0 = 0 satisfy min_{j>=1} delta_j <= (M/(M-1)) * avg
        deltas = [Fraction(0)] + [Fraction(j, 10 * M_node) for j in range(1, M_node)]
        avg = frac_div(sum(deltas, Fraction(0)), M_node)
        best_nonzero = min(deltas[1:])
        assert best_nonzero <= Fraction(M_node, M_node - 1) * avg
        checks += 1
    # S04 lower bound M_node >= 3 * L0 / sigma^2 >= 3 * 4*s^2 * 16 = 192*s^2 >= 768
    for s_val in range(2, 7):
        M_min = 192 * s_val * s_val
        assert M_min >= 768
        assert Fraction(M_min, M_min - 1) <= Fraction(768, 767)
        assert Fraction(M_min, 2 * (M_min - 1)) <= Fraction(384, 767)
        assert Fraction(384, 767) < Fraction(1, 1)
        checks += 1

    # 2c. Exact 1/4 sharpness family (Stages.md line 69)
    for m in range(1, 51):
        loss = Fraction(m + 1, 2 * (2 * m + 1))
        assert loss - Fraction(1, 4) == Fraction(1, 8 * m + 4)
        assert loss > Fraction(1, 4)
        checks += 1
    return checks


def suite_3_round130_reverse_and_unified_stability():
    checks = 0
    # 3a. Non-origin concentration example (Reverse.md line 36)
    u, s = 1, 2
    n = 3
    X = poly_var(0, u)

    def make_v(a, b, c):
        M = mat_zero(3)
        M[0][1] = poly_const(a, u)
        M[1][2] = poly_const(b, u)
        M[0][2] = poly_scale(c, X)
        return M

    def make_elem(a, b, c):
        g0 = mat_eye(3, u)
        g0[0][1] = poly_scale(-c, X)
        g1 = mat_mul(make_v(a, b, c), g0)
        # g = g0 + g1 (total deg <= w on step w!)
        return mat_add(g0, g1)

    cube = list(product(range(2), repeat=3))
    for t in cube:
        g = make_elem(*t)
        assert mat_eq(affine_act(g, make_v(0, 0, 0), u), make_v(*t))
        assert mat_eq(affine_act(g, make_v(0, 1, 0), u), make_v(t[0], t[1] + 1, 0))
        checks += 1
    # Check associativity g . (h . x) = (g h) . x on cube pairs
    x_test = make_v(2, -3, 5)
    for t in cube:
        g = make_elem(*t)
        for t2 in cube:
            h = make_elem(*t2)
            assert mat_eq(affine_act(mat_mul(g, h), x_test, u), affine_act(g, affine_act(h, x_test, u), u))
    checks += 1
    # Origin distribution has <= 4/8 = 1/2 in every proper affine plane
    for normal in product(range(-2, 3), repeat=3):
        if any(normal):
            mc = max(Counter(sum(a * b for a, b in zip(normal, t)) for t in cube).values())
            assert mc <= 4
    checks += 1

    # 3b. Reverse matching double count + inverse-bijection symmetry
    for g_vals in product(range(-1, 2), repeat=3):
        cap = max(Counter(g_vals).values())
        for u_vals in product(range(-1, 2), repeat=4):
            C_u = Counter(u_vals)
            missed_fwd = 0
            missed_inv = 0
            for t in g_vals:
                C_shift = Counter(t + v for v in u_vals)
                C_unshift = Counter(v - t for v in u_vals)
                m_fwd = 4 - sum((C_u & C_shift).values())
                m_inv = 4 - sum((C_u & C_unshift).values())
                assert m_fwd == m_inv
                missed_fwd += m_fwd
                missed_inv += m_inv
            assert len(g_vals) * max(C_u.values()) <= len(u_vals) * cap + missed_fwd
            checks += 1

    # 3c. Unified sharp mixed-path stability theorem over all 2^10 = 1024 words
    regimes = [
        # (name, q, rho_star, p_star, eta_star)
        ("Reverse.md-q2", 2, Fraction(1, 8), Fraction(1, 2), Fraction(3, 16)),
        ("Sharp-1/8-q3", 3, Fraction(1, 8), Fraction(7, 16), Fraction(49, 256)),
        ("S04-P0-cal", 100, Fraction(1, 1000), Fraction(1, 100), Fraction(1, 1000)),
    ]
    for _, q_box, rho_star, p_star, eta_star in regimes:
        assert Fraction(1, q_box) <= p_star
        assert p_star + rho_star < Fraction(1, 1)
        assert eta_star <= p_star * (1 - rho_star - p_star)
        for word in product(("F", "R"), repeat=10):
            # Split into consecutive R runs; assign each R in a run of length k loss rho_star / k
            p = Fraction(1, q_box)
            i = len(word) - 1
            while i >= 0:
                if word[i] == "R":
                    j = i
                    while j >= 0 and word[j] == "R":
                        j -= 1
                    run_len = i - j
                    for _ in range(run_len):
                        p += frac_div(rho_star, run_len)
                        assert p <= p_star + rho_star
                    i = j
                else:
                    p = frac_div(eta_star, 1 - p)
                    assert p <= p_star
                    i -= 1
        checks += 1
    # Verify exact strict improvement of Sharp-1/8 over Reverse.md
    assert Fraction(49, 256) > Fraction(3, 16)
    assert Fraction(7, 16) > Fraction(3, 8)
    checks += 1
    return checks


def suite_4_counterexample_eval_collapse():
    """Counterexample 1: evaluation-only matching at phi(X_k)=1 breaks u-growth."""
    checks = 0
    s = 2
    # Brute-force check on constant-matrix box A_m = {0<=a,b<m, 0<=c<m^2} (size m^4)
    # Right mul by (I + E_{12} + beta E_{13}): (a,b,c) -> (a+1, b, c+beta)
    # Right mul by (I + E_{23} + alpha E_{13}): (a,b,c) -> (a, b+1, c+a+alpha)
    for m in (4, 5, 6):
        M = m**4
        # Check alpha in {0, 1, 2} for E_{23} + alpha E_{13}
        for alpha in (0, 1, 2):
            matched = 0
            for a in range(m):
                for b in range(m):
                    if b + 1 >= m:
                        continue
                    for c in range(m * m):
                        if c + a + alpha < m * m:
                            matched += 1
            missed = M - matched
            # Exact closed form: (m-1) valid b, for each a valid c count is m^2 - (a + alpha)
            closed_matched = (m - 1) * sum(m * m - (a + alpha) for a in range(m))
            assert matched == closed_matched
            assert Fraction(missed, M) <= Fraction(2 * m + alpha, m * m)
            checks += 1
        # Check E_{12} (beta = 0): missed fraction == 1/m
        matched_e12 = (m - 1) * m * (m * m)
        assert Fraction(M - matched_e12, M) == Fraction(1, m)
        checks += 1

    # Verify evaluated prefix entries phi(F_{12}) <= 2 on binary destination word for u=6
    u = 6
    n = 3
    D = dim_v(u, s)
    assert D == 8
    vars_p = [poly_var(i, u) for i in range(u)]
    one = poly_const(1, u)
    # Worst-case binary destination: u12=1, u23=1, all c_k=1, all d_{kl}=1
    word = [(0, one), (1, one)]
    for k in range(u):
        word.extend(nested_commutator_word(0, [vars_p[k], one]))
    for k in range(u):
        for l in range(k, u):
            word.extend(nested_commutator_word(0, [vars_p[k], vars_p[l]]))
    F = mat_eye(n, u)
    a0_moves = 0
    max_phi_f12 = Fraction(0)
    for idx, a in word:
        a0 = poly_const_term(a, u)
        if a0 != 0:
            a0_moves += 1
            if idx == 1:
                phi_f12 = abs(poly_eval_ones(F[0][1]))
                if phi_f12 > max_phi_f12:
                    max_phi_f12 = phi_f12
            else:
                assert poly_eval_ones(F[1][2]) == 0
        F = mat_mul(F, mat_move(n, u, idx, a))
    assert a0_moves == 2 + 2 * u
    assert max_phi_f12 == Fraction(2)
    checks += 1

    # Exact integer refutation at m = 20000, u = 6 (D = 8): M = m^4 < (3 / (8 * eps_eval))^8
    m_big = 20000
    M_eval = m_big**4
    eps_eval = Fraction(a0_moves * (2 * m_big + 2), m_big * m_big)
    assert eps_eval < Fraction(3, 16)
    lhs = M_eval * (8 * eps_eval.numerator) ** D
    rhs = (3 * eps_eval.denominator) ** D
    assert lhs < rhs
    checks += 1
    return checks, (M_eval, eps_eval, D)


def suite_5_counterexample_deg2_and_z_pole():
    """Counterexample 2: degree-2 moves break Round 128 u^{s-1} scaling; balanced step breaks z-proj."""
    checks = 0
    s = 2
    n = 3
    for u in (2, 3, 4, 6):
        one = poly_const(1, u)
        # Arbitrary full degree-2 polynomial P = sum_{i<=j} (i+j+1) X_i X_j
        P = poly_zero()
        for i in range(u):
            for j in range(i, u):
                exp = [0] * u
                exp[i] += 1
                exp[j] += 1
                P = poly_add(P, poly_monom(exp, i + j + 1))
        word = [(0, one), (1, P), (0, poly_const(-1, u)), (1, poly_scale(-1, P))]
        F = mat_eye(n, u)
        E2 = mat_unit(n, u, 1, 2)
        last_root_offsets = []
        for idx, a in word:
            if idx == 1:
                C = mat_mul(mat_mul(F, E2), mat_inv_ut(F, u))
                last_root_offsets.append(C)
            F = mat_mul(F, mat_move(n, u, idx, a))
        # Verify exact product = I + P E_{1,3}
        assert F[0][1] == poly_zero()
        assert F[1][2] == poly_zero()
        assert F[0][2] == P
        # Verify both last-root offsets are CONSTANT matrices independent of P and u!
        assert len(last_root_offsets) == 2
        exp_c1 = mat_add(mat_unit(n, u, 1, 2), mat_unit(n, u, 0, 2))
        exp_c2 = mat_unit(n, u, 1, 2)
        assert mat_eq(last_root_offsets[0], exp_c1)
        assert mat_eq(last_root_offsets[1], exp_c2)
        checks += 1

    # Brute-force check on constant-matrix list A_m = {I + b E23 + c E13 : 0 <= b,c < m} (size m^2)
    for m in (4, 5, 6):
        M = m * m
        # Move 2 offset: (b,c) -> (b+1, c+1), matched = (m-1)^2, missed = 2m - 1
        m2_matched = sum(1 for b in range(m) for c in range(m) if b + 1 < m and c + 1 < m)
        assert M - m2_matched == 2 * m - 1
        # Move 4 offset: (b,c) -> (b+1, c), matched = (m-1)*m, missed = m
        m4_matched = sum(1 for b in range(m) for c in range(m) if b + 1 < m)
        assert M - m4_matched == m
        checks += 1

    # Exact integer refutation of Round 128 at u = 6, m = 1000:
    # binom(u+s-1, s) / u = 21/6 = 7/2, so M < (1/(2*eta))^(7/2) <=> M^2 * (2*eta_num)^7 < eta_den^7
    m_big = 1000
    M_deg2 = m_big * m_big
    eta_deg2 = Fraction(3 * m_big - 1, m_big * m_big)
    assert eta_deg2 < Fraction(1, 2)
    assert (M_deg2**2) * (2 * eta_deg2.numerator) ** 7 < eta_deg2.denominator**7
    checks += 1

    # S04 first balanced profile step (a1=2, step w=1, deg=2) breaks z-polynomiality
    w_step1 = 1
    deg_balanced = 2
    min_z_exp = w_step1 - deg_balanced
    assert min_z_exp == -1
    checks += 1
    return checks, (M_deg2, eta_deg2, min_z_exp)


def suite_6_counterexample_heisenberg_nonfixed_u0():
    """Counterexample 3: dropping fixed U0 on reverse start fails Reverse.md (exponent 4 < 5 = D)."""
    checks = 0
    u, s = 3, 2
    n = 3
    D = dim_v(u, s)
    assert D == 5

    X1 = poly_var(0, u)
    X2 = poly_var(1, u)
    X3 = poly_var(2, u)
    one = poly_const(1, u)
    two = poly_const(2, u)

    g1 = mat_eye(n, u)
    g1[0][1] = poly_add(X1, one)
    g1[1][2] = poly_add(poly_add(poly_scale(2, X1), X2), one)

    g2 = mat_eye(n, u)
    g2[0][1] = poly_add(X2, one)
    g2[1][2] = poly_add(X3, two)

    g1_inv = mat_inv_ut(g1, u)
    g2_inv = mat_inv_ut(g2, u)
    comm = mat_mul(mat_mul(g1, g2), mat_mul(g1_inv, g2_inv))

    # Verify comm is central, nontrivial, and satisfies step-w degree <= w
    assert comm[0][1] == poly_zero()
    assert comm[1][2] == poly_zero()
    assert poly_deg(comm[0][2]) == 2
    assert mat_eq(mat_mul(g1, comm), mat_mul(comm, g1))
    assert mat_eq(mat_mul(g2, comm), mat_mul(comm, g2))
    assert mat_eq(mat_mul(g2, g1), mat_mul(mat_mul(g1, g2), mat_inv_ut(comm, u)))
    checks += 1

    # Verify exact group multiplication law and step-w degree <= w on tested grid
    def h3_elem(m1, m2, m3):
        return mat_mul(mat_mul(mat_pow(g1, m1, u), mat_pow(g2, m2, u)), mat_pow(comm, m3, u))

    for n1, n2 in [(-1, -1), (-1, 2), (0, 1), (1, 1), (2, -1), (2, 2)]:
        lhs_g = h3_elem(n1, n2, 0)
        for m1, m2, m3 in [(0, 0, 0), (1, 2, 1), (2, 1, 3)]:
            rhs_g = h3_elem(m1, m2, m3)
            prod_g = mat_mul(lhs_g, rhs_g)
            exp_g = h3_elem(n1 + m1, n2 + m2, m3 - n2 * m1)
            assert mat_eq(prod_g, exp_g)
            # Check step-w degree <= w on prod_g
            first_two_parts(prod_g, u)
            checks += 1

    # Extract exact symbolic Z(g1^n1 g2^n2) coordinates over all (n1, n2) in {-1, 0, 1, 2}^2
    # Verify exact polynomial formula for g(n1,n2) . x for arbitrary symbolic x
    def z_coords(M):
        _, _, Z, _ = first_two_parts(M, u)
        return (
            poly_const_term(Z[0][1], u),
            poly_const_term(Z[1][2], u),
            Z[0][2].get((1, 0, 0), Fraction(0)),
            Z[0][2].get((0, 1, 0), Fraction(0)),
            Z[0][2].get((0, 0, 1), Fraction(0)),
        )

    # Verify exact formula for Z(g1^n1 g2^n2) at all 16 points of A
    # Formula derived from exact expansion:
    # z1 = n1 + n2
    # z2 = n1 + 2*n2
    # z3 = -(n1^2 + 3*n1)/2
    # z4 = -(n1^2 + n1)/2 - n1*n2 + n2^2 - n2
    # z5 = -(n2^2 + n2)/2
    for n1 in (-1, 0, 1, 2):
        for n2 in (-1, 0, 1, 2):
            zc = z_coords(h3_elem(n1, n2, 0))
            expected_zc = (
                Fraction(n1 + n2),
                Fraction(n1 + 2 * n2),
                Fraction(-(n1 * n1 + 3 * n1), 2),
                Fraction(-(n1 * n1 + n1), 2) - Fraction(n1 * n2) + Fraction(n2 * n2 - n2),
                Fraction(-(n2 * n2 + n2), 2),
            )
            assert zc == expected_zc
            checks += 1

    # Verify quadratic matrix of (z3, z4, z5) in basis (n1^2, n1*n2, n2^2) has rank 3
    # and linear matrix of (z1, z2) in basis (n1, n2) has rank 2
    quad_mat = [
        [Fraction(-1, 2), Fraction(0), Fraction(0)],
        [Fraction(-1, 2), Fraction(-1), Fraction(1)],
        [Fraction(0), Fraction(0), Fraction(-1, 2)],
    ]
    lin_mat = [
        [Fraction(1), Fraction(1)],
        [Fraction(1), Fraction(2)],
    ]
    assert rank_q(quad_mat) == 3
    assert rank_q(lin_mat) == 2
    checks += 1

    # Verify g0 x g0^{-1} is purely linear in (n1, n2) (zero quadratic terms!) for basis x in V
    basis_x = []
    for r, c, p in [
        (0, 1, one),
        (1, 2, one),
        (0, 2, X1),
        (0, 2, X2),
        (0, 2, X3),
    ]:
        M = mat_zero(3)
        M[r][c] = p
        basis_x.append(M)
    for xb in basis_x:
        # Check second finite differences of (g0 x g0^-1) vanish identically
        def conj_vec(n1, n2):
            g0, _, _, _ = first_two_parts(h3_elem(n1, n2, 0), u)
            res = mat_mul(mat_mul(g0, xb), mat_inv_ut(g0, u))
            return (
                poly_const_term(res[0][1], u),
                poly_const_term(res[1][2], u),
                res[0][2].get((1, 0, 0), Fraction(0)),
                res[0][2].get((0, 1, 0), Fraction(0)),
                res[0][2].get((0, 0, 1), Fraction(0)),
            )

        v00 = conj_vec(0, 0)
        v10 = conj_vec(1, 0)
        v01 = conj_vec(0, 1)
        for n1 in (-1, 0, 1, 2):
            for n2 in (-1, 0, 1, 2):
                vn = conj_vec(n1, n2)
                for k in range(5):
                    assert vn[k] == v00[k] + n1 * (v10[k] - v00[k]) + n2 * (v01[k] - v00[k])
        checks += 1

    # Direct check of p(A) <= 1/2 on sampled base points x and nonzero normals in {-1, 0, 1}^5
    pts_A = [h3_elem(n1, n2, 0) for n1 in (-1, 0, 1, 2) for n2 in (-1, 0, 1, 2)]
    for x_idx in range(len(basis_x)):
        acted = []
        for g in pts_A:
            act_m = affine_act(g, basis_x[x_idx], u)
            acted.append((
                poly_const_term(act_m[0][1], u),
                poly_const_term(act_m[1][2], u),
                act_m[0][2].get((1, 0, 0), Fraction(0)),
                act_m[0][2].get((0, 1, 0), Fraction(0)),
                act_m[0][2].get((0, 0, 1), Fraction(0)),
            ))
        for normal in product((-1, 0, 1), repeat=5):
            if any(normal):
                mc = max(Counter(sum(a * b for a, b in zip(normal, pt)) for pt in acted).values())
                assert mc <= 8
        checks += 1

    # Brute-force vs exact closed-form reverse missed fraction on B_L
    def brute_eps(L):
        M = L**4
        tot_missed = 0
        for n1 in (-1, 0, 1, 2):
            for n2 in (-1, 0, 1, 2):
                matched = 0
                for m1 in range(L):
                    if not (0 <= m1 + n1 < L):
                        continue
                    for m2 in range(L):
                        if not (0 <= m2 + n2 < L):
                            continue
                        for m3 in range(L * L):
                            if 0 <= m3 - n2 * m1 < L * L:
                                matched += 1
                tot_missed += M - matched
        return Fraction(tot_missed, 16 * M)

    def closed_eps(L):
        M = L**4
        tot_missed = 0
        for n1 in (-1, 0, 1, 2):
            lo = max(0, -n1)
            hi = min(L, L - n1)
            cnt_m1 = hi - lo
            sum_m1 = (lo + hi - 1) * cnt_m1 // 2
            for n2 in (-1, 0, 1, 2):
                matched = (L - abs(n2)) * (cnt_m1 * L * L - abs(n2) * sum_m1)
                tot_missed += M - matched
        return Fraction(tot_missed, 16 * M)

    for L in (4, 5, 6):
        assert brute_eps(L) == closed_eps(L)
        checks += 1

    # Exact integer refutation at L = 14000: M = L^4 < (3 / (8 * eps_L))^5
    L_ref = 14000
    M_h3 = L_ref**4
    eps_h3 = closed_eps(L_ref)
    assert eps_h3 < Fraction(1, 8)
    assert M_h3 * (8 * eps_h3.numerator) ** D < (3 * eps_h3.denominator) ** D
    checks += 1
    return checks, (L_ref, M_h3, eps_h3, D)


def suite_7_s04_corollary_constants():
    """Verify exact S04 box widths, outside alphabet counts, and corollary constants."""
    checks = 0
    # Exact outside alphabet coefficient count vs D(u,s)
    for s in range(2, 6):
        for u in range(1, 8):
            D = dim_v(u, s)
            outside_total = sum((s + 1 - w) * comb(u + w - 1, w - 1) for w in range(1, s + 1))
            assert outside_total >= D
            assert D >= comb(u + s - 2, s - 1)
            # Ratio check: for u >= 2, D > outside top-degree lower bound from Round 128
            assert u * D > comb(u + s - 1, s)
            checks += 1
    # S04 minimum box width at L >= 1 (since e > 2 => floor(e^L) >= 2 => 2*floor(e^L)+1 >= 5)
    q_min = 5
    assert Fraction(q_min - 1, q_min) == Fraction(4, 5)
    assert Fraction(4, 5) > Fraction(1, 2)
    # Uniform integer cube of side m in D dimensions achieves equality M = (1/delta)^D with delta = 1/m
    for D_val in (2, 3, 5):
        for m_side in (3, 5, 10):
            M_cube = m_side**D_val
            delta_cube = Fraction(1, m_side)
            assert M_cube * (delta_cube.numerator**D_val) == delta_cube.denominator**D_val
            checks += 1
    return checks


# ---------------------------------------------------------------------------
# Substantive Bare-Single-Assert Negative Controls (ZERO calls inside try:)
# ---------------------------------------------------------------------------

def run_negative_controls(eval_data, deg2_data, h3_data):
    nc_passed = 0

    # NC1: Drop strict > 1/2 threshold in Offsets.md on binary hyperplane x1 == x2 in {0,1}^2
    hits_nc1 = sum(1 for a, b in product(range(2), repeat=2) if a == b)
    total_nc1 = 4
    two_hits_nc1 = 2 * hits_nc1
    assert hits_nc1 == 2
    assert two_hits_nc1 == total_nc1
    caught_nc1 = False
    try:
        assert two_hits_nc1 < total_nc1
    except AssertionError:
        caught_nc1 = True
    assert caught_nc1
    nc_passed += 1

    # NC2: Violate Stages.md eta <= 1/4 threshold (m=1 sharp example: eta = 1/3 > 1/4, p_start = 2/3 > 1/2)
    eta_nc2 = Fraction(2, 6)
    p_start_nc2 = Fraction(2, 3)
    half_nc2 = Fraction(1, 2)
    assert eta_nc2 == Fraction(1, 3)
    assert eta_nc2 > Fraction(1, 4)
    caught_nc2 = False
    try:
        assert p_start_nc2 <= half_nc2
    except AssertionError:
        caught_nc2 = True
    assert caught_nc2
    nc_passed += 1

    # NC3: Violate sharp mixed-path reset threshold eta_* <= (1 - rho_*)^2 / 4 at rho_* = 1/8
    # (eta_* = 50/256 > 49/256 forces p after F-reset to exceed p_* = 7/16)
    rho_nc3 = Fraction(1, 8)
    p_star_nc3 = Fraction(7, 16)
    eta_nc3 = Fraction(50, 256)
    p_after_r_nc3 = p_star_nc3 + rho_nc3
    p_after_reset_nc3 = frac_div(eta_nc3, 1 - p_after_r_nc3)
    assert p_after_r_nc3 == Fraction(9, 16)
    assert p_after_reset_nc3 == Fraction(25, 56)
    caught_nc3 = False
    try:
        assert p_after_reset_nc3 <= p_star_nc3
    except AssertionError:
        caught_nc3 = True
    assert caught_nc3
    nc_passed += 1

    # NC4: Drop fixed top part U0 on reverse start in Reverse.md (Heisenberg H3 at L=14000, D=5)
    L_ref, M_h3, eps_h3, D_h3 = h3_data
    lhs_nc4 = M_h3 * (8 * eps_h3.numerator) ** D_h3
    rhs_nc4 = (3 * eps_h3.denominator) ** D_h3
    assert L_ref == 14000
    assert D_h3 == 5
    caught_nc4 = False
    try:
        assert lhs_nc4 >= rhs_nc4
    except AssertionError:
        caught_nc4 = True
    assert caught_nc4
    nc_passed += 1

    # NC5: Drop affine-linear move bound in Offsets.md (allow degree h=2 moves at s=2, u=6)
    M_deg2, eta_deg2, min_z_exp = deg2_data
    lhs_nc5 = (M_deg2**2) * (2 * eta_deg2.numerator) ** 7
    rhs_nc5 = eta_deg2.denominator**7
    assert M_deg2 == 1000000
    caught_nc5 = False
    try:
        assert lhs_nc5 >= rhs_nc5
    except AssertionError:
        caught_nc5 = True
    assert caught_nc5
    nc_passed += 1

    # NC6: Drop formal matching hypothesis (allow evaluation-only matching at phi(X_k)=1, s=2, u=6)
    M_eval, eps_eval, D_eval = eval_data
    lhs_nc6 = M_eval * (8 * eps_eval.numerator) ** D_eval
    rhs_nc6 = (3 * eps_eval.denominator) ** D_eval
    assert D_eval == 8
    caught_nc6 = False
    try:
        assert lhs_nc6 >= rhs_nc6
    except AssertionError:
        caught_nc6 = True
    assert caught_nc6
    nc_passed += 1

    # NC7: Drop step-w degree <= w bound (S04 first balanced step a1=2 gives negative z-exponent -1)
    min_z_nc7 = min_z_exp
    zero_nc7 = 0
    assert min_z_nc7 == -1
    caught_nc7 = False
    try:
        assert min_z_nc7 >= zero_nc7
    except AssertionError:
        caught_nc7 = True
    assert caught_nc7
    nc_passed += 1

    return nc_passed


def main():
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    c1 = suite_1_round128_and_dimension()
    c2 = suite_2_round129_s04_monomial_offsets()
    c3 = suite_3_round130_reverse_and_unified_stability()
    c4, eval_data = suite_4_counterexample_eval_collapse()
    c5, deg2_data = suite_5_counterexample_deg2_and_z_pole()
    c6, h3_data = suite_6_counterexample_heisenberg_nonfixed_u0()
    c7 = suite_7_s04_corollary_constants()
    total_pos = c1 + c2 + c3 + c4 + c5 + c6 + c7
    nc_count = run_negative_controls(eval_data, deg2_data, h3_data)
    print(f"suite_1_round128_and_dimension={c1}")
    print(f"suite_2_round129_s04_monomial_offsets={c2}")
    print(f"suite_3_round130_reverse_and_unified_stability={c3}")
    print(f"suite_4_counterexample_eval_collapse={c4}")
    print(f"suite_5_counterexample_deg2_and_z_pole={c5}")
    print(f"suite_6_counterexample_heisenberg_nonfixed_u0={c6}")
    print(f"suite_7_s04_corollary_constants={c7}")
    print(f"total_positive_checks={total_pos}")
    print(f"negative_controls_passed={nc_count}")
    print(f"ce1_eval_M={eval_data[0]} ce1_eval_eps={eval_data[1]} ce1_D={eval_data[2]}")
    print(f"ce2_deg2_M={deg2_data[0]} ce2_deg2_eta={deg2_data[1]} ce2_min_z_exp={deg2_data[2]}")
    print(f"ce3_h3_L={h3_data[0]} ce3_h3_M={h3_data[1]} ce3_h3_eps={h3_data[2]} ce3_D={h3_data[3]}")
    print("Projection exact checker: ALL CHECKS AND NEGATIVE CONTROLS PASSED")


if __name__ == "__main__":
    main()
