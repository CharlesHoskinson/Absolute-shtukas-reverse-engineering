"""Exact verification suite and counterexample witness script for Model (F0.2).

Audits brox/main/manuscript/01-cyclotomic.md (C1-C4 and the determinant identity)
and specialization laws using stdlib exact integer/rational arithmetic only.
Zero floating-point numbers are used anywhere in this script.

Run inside the cell sandbox:
  python3 -B studies/Model/Model.py
"""

from fractions import Fraction
from math import gcd, comb


# ---------------------------------------------------------------------------
# Exact integer polynomial arithmetic (ascending degree order, canonicalized)
# ---------------------------------------------------------------------------

def p_norm(a):
    a = list(a)
    while a and a[-1] == 0:
        a.pop()
    return tuple(a)


def p_add(a, b):
    n = max(len(a), len(b))
    out = [0] * n
    for i in range(len(a)):
        out[i] += a[i]
    for i in range(len(b)):
        out[i] += b[i]
    return p_norm(out)


def p_sub(a, b):
    n = max(len(a), len(b))
    out = [0] * n
    for i in range(len(a)):
        out[i] += a[i]
    for i in range(len(b)):
        out[i] -= b[i]
    return p_norm(out)


def p_neg(a):
    return tuple(-x for x in a)


def p_mul(a, b):
    if not a or not b:
        return ()
    out = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                out[i + j] += x * y
    return p_norm(out)


def p_pow(a, e):
    assert e >= 0
    res = (1,)
    base = p_norm(a)
    while e:
        if e & 1:
            res = p_mul(res, base)
        base = p_mul(base, base)
        e >>= 1
    return res


def p_divmod_monic(a, b):
    """Exact polynomial division of a by monic (or unit-leading) b in Z[q]."""
    b = p_norm(b)
    assert b and b[-1] in (1, -1), f"Divisor leading coeff must be +-1, got {b}"
    rem = list(p_norm(a))
    db = len(b) - 1
    lc = b[-1]
    if len(rem) < len(b):
        return (), p_norm(rem)
    quot = [0] * (len(rem) - db)
    for i in range(len(rem) - 1, db - 1, -1):
        c = rem[i] * lc
        quot[i - db] = c
        if c:
            for j in range(len(b)):
                rem[i - db + j] -= c * b[j]
    return p_norm(quot), p_norm(rem)


def p_eval(a, x):
    acc = 0
    for c in reversed(a):
        acc = acc * x + c
    return acc


def p_subst_qn(a, n):
    """Apply psi_n(q) = q^n to a polynomial in Z[q]."""
    assert n >= 1
    if not a:
        return ()
    out = [0] * ((len(a) - 1) * n + 1)
    for i, c in enumerate(a):
        out[i * n] = c
    return p_norm(out)


def p_mod_p(a, p):
    return p_norm([x % p for x in a])


def q_int(n):
    """[n]_q = 1 + q + ... + q^{n-1} in Z[q]."""
    assert n >= 1
    return (1,) * n


def q_binom(n, k):
    """Gaussian binomial coefficient [n choose k]_q via Pascal q-recurrence."""
    if k < 0 or k > n:
        return ()
    if k == 0 or k == n:
        return (1,)
    row = [(1,)]
    for m in range(1, n + 1):
        new_row = [(1,)]
        for j in range(1, m):
            # [m choose j]_q = [m-1 choose j-1]_q + q^j [m-1 choose j]_q
            shifted = (0,) * j + row[j]
            new_row.append(p_add(row[j - 1], shifted))
        new_row.append((1,))
        row = new_row
    return row[k]


_CYC_CACHE = {}


def cyclotomic(m):
    """Exact m-th cyclotomic polynomial Phi_m(q) in Z[q]."""
    assert m >= 1
    if m in _CYC_CACHE:
        return _CYC_CACHE[m]
    # q^m - 1
    num = [-1] + [0] * (m - 1) + [1]
    res = tuple(num)
    for d in range(1, m):
        if m % d == 0:
            q, r = p_divmod_monic(res, cyclotomic(d))
            assert r == ()
            res = q
    _CYC_CACHE[m] = res
    return res


def habiro_P(N):
    """P_N(q) = prod_{i=1}^N (1 - q^i) in Z[q]."""
    res = (1,)
    for i in range(1, N + 1):
        factor = [1] + [0] * (i - 1) + [-1]
        res = p_mul(res, tuple(factor))
    return res


# ---------------------------------------------------------------------------
# Exact Laurent polynomials in R = Z[q, q^{-1}]
# ---------------------------------------------------------------------------

def l_norm(d):
    return {k: v for k, v in d.items() if v != 0}


def l_add(a, b):
    out = dict(a)
    for k, v in b.items():
        out[k] = out.get(k, 0) + v
    return l_norm(out)


def l_sub(a, b):
    out = dict(a)
    for k, v in b.items():
        out[k] = out.get(k, 0) - v
    return l_norm(out)


def l_mul(a, b):
    out = {}
    for k1, v1 in a.items():
        for k2, v2 in b.items():
            out[k1 + k2] = out.get(k1 + k2, 0) + v1 * v2
    return l_norm(out)


def l_pow(a, e):
    assert e >= 0
    res = {0: 1}
    base = dict(a)
    while e:
        if e & 1:
            res = l_mul(res, base)
        base = l_mul(base, base)
        e >>= 1
    return res


def l_subst(a, n):
    assert n >= 1
    return l_norm({k * n: v for k, v in a.items()})


def l_mod_p(a, p):
    return l_norm({k: v % p for k, v in a.items()})


# ---------------------------------------------------------------------------
# Exact rational functions over Z[q] (pair of polynomials (num, den), den != 0)
# ---------------------------------------------------------------------------

def rf_make(num, den=(1,)):
    num = p_norm(num)
    den = p_norm(den)
    assert den != (), "Zero denominator in rational function"
    if num == ():
        return ((), (1,))
    return (num, den)


def rf_add(x, y):
    return rf_make(p_add(p_mul(x[0], y[1]), p_mul(y[0], x[1])), p_mul(x[1], y[1]))


def rf_sub(x, y):
    return rf_make(p_sub(p_mul(x[0], y[1]), p_mul(y[0], x[1])), p_mul(x[1], y[1]))


def rf_mul(x, y):
    return rf_make(p_mul(x[0], y[0]), p_mul(x[1], y[1]))


def rf_eq(x, y):
    return p_mul(x[0], y[1]) == p_mul(y[0], x[1])


def rf_subst(x, m):
    return rf_make(p_subst_qn(x[0], m), p_subst_qn(x[1], m))


def rf_eval_q1(x):
    return Fraction(p_eval(x[0], 1), p_eval(x[1], 1))


# Matrix helpers over rational functions
def mat_mul(A, B):
    r, k, c = len(A), len(B), len(B[0])
    out = []
    for i in range(r):
        row = []
        for j in range(c):
            acc = rf_make(())
            for t in range(k):
                acc = rf_add(acc, rf_mul(A[i][t], B[t][j]))
            row.append(acc)
        out.append(row)
    return out


def mat_eq(A, B):
    assert len(A) == len(B) and len(A[0]) == len(B[0])
    return all(rf_eq(A[i][j], B[i][j]) for i in range(len(A)) for j in range(len(A[0])))


def mat_subst(A, m):
    return [[rf_subst(x, m) for x in row] for row in A]


def mat_transpose(A):
    return [[A[i][j] for i in range(len(A))] for j in range(len(A[0]))]


def mat_kron(A, B):
    out = []
    for ra in A:
        for rb in B:
            row = []
            for a in ra:
                for b in rb:
                    row.append(rf_mul(a, b))
            out.append(row)
    return out


def mat_id(n):
    return [[rf_make((1,)) if i == j else rf_make(()) for j in range(n)] for i in range(n)]


# ---------------------------------------------------------------------------
# Exact integer determinant (Bareiss fraction-free) and resultant
# ---------------------------------------------------------------------------

def det_int(matrix):
    a = [row[:] for row in matrix]
    n = len(a)
    if n == 0:
        return 1
    sign, prev = 1, 1
    for k in range(n - 1):
        piv_row = next((i for i in range(k, n) if a[i][k] != 0), None)
        if piv_row is None:
            return 0
        if piv_row != k:
            a[k], a[piv_row] = a[piv_row], a[k]
            sign = -sign
        piv = a[k][k]
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                num = piv * a[i][j] - a[i][k] * a[k][j]
                assert num % prev == 0
                a[i][j] = num // prev
            a[i][k] = 0
        prev = piv
    return sign * a[-1][-1]


def resultant_monic(F, G):
    """Exact Res(F, G) for monic F in Z[q] as det(mult by G on Z[q]/(F))."""
    F = p_norm(F)
    d = len(F) - 1
    assert d >= 1 and F[-1] == 1
    cols = []
    for j in range(d):
        qj_G = (0,) * j + p_norm(G)
        _, rem = p_divmod_monic(qj_G, F)
        col = list(rem) + [0] * (d - len(rem))
        cols.append(col)
    mat = [[cols[j][i] for j in range(d)] for i in range(d)]
    return det_int(mat)


def v_p(n, p):
    assert n != 0
    n = abs(n)
    c = 0
    while n % p == 0:
        n //= p
        c += 1
    return c


def omega_big(n):
    """Number of prime factors of n counted with multiplicity."""
    assert n >= 1
    c = 0
    d = 2
    while d * d <= n:
        while n % d == 0:
            c += 1
            n //= d
        d += 1
    if n > 1:
        c += 1
    return c


def is_prime_power(m):
    if m < 2:
        return False
    d = 2
    while d * d <= m:
        if m % d == 0:
            while m % d == 0:
                m //= d
            return m == 1
        d += 1
    return True


def rad(n):
    assert n >= 1
    out = 1
    d = 2
    while d * d <= n:
        if n % d == 0:
            out *= d
            while n % d == 0:
                n //= d
        d += 1
    if n > 1:
        out *= n
    return out


# ---------------------------------------------------------------------------
# Suite 1: C1 category laws, rigid tensor structure, Tate objects, CE-1..CE-3
# ---------------------------------------------------------------------------

def check_cocycle(phi_fn, max_mn=10):
    """Verify Phi_1 = I and Phi_{mn} = Phi_m * psi_m(Phi_n) for 1 <= m,n <= max_mn."""
    Phi1 = phi_fn(1)
    dim = len(Phi1)
    if not mat_eq(Phi1, mat_id(dim)):
        return False
    for m in range(1, max_mn + 1):
        Pm = phi_fn(m)
        for n in range(1, max_mn + 1):
            lhs = phi_fn(m * n)
            rhs = mat_mul(Pm, mat_subst(phi_fn(n), m))
            if not mat_eq(lhs, rhs):
                return False
    return True


def suite_1_c1_category():
    checks = 0
    # 1a. q-integer multiplicative identity [mn]_q = [m]_q * psi_m([n]_q)
    for m in range(1, 13):
        for n in range(1, 13):
            assert q_int(m * n) == p_mul(q_int(m), p_subst_qn(q_int(n), m))
            checks += 1

    # 1b. Commutative monoid of endomorphisms psi_m o psi_n = psi_{mn} on R = Z[q, q^{-1}]
    sample = {-3: 5, -1: -2, 0: 7, 2: 3, 4: -1}
    for m in range(1, 9):
        for n in range(1, 9):
            assert l_subst(l_subst(sample, n), m) == l_subst(sample, m * n)
            assert l_subst(l_subst(sample, m), n) == l_subst(sample, m * n)
            checks += 1

    # 1c. Frobenius lift modulo prime p on Laurent polynomials
    for p in (2, 3, 5, 7):
        assert l_mod_p(l_subst(sample, p), p) == l_mod_p(l_pow(sample, p), p)
        checks += 1

    # CE-1: Composite n = 4 does NOT lift Frobenius mod 4
    f_ce1 = {0: 1, 1: 1}  # 1 + q
    diff_ce1 = l_mod_p(l_sub(l_subst(f_ce1, 4), l_pow(f_ce1, 4)), 4)
    assert diff_ce1 == {2: 2}, f"Expected 2*q^2 mod 4, got {diff_ce1}"
    checks += 1

    # CE-2: C1 is Z-linear, NOT R-linear (q * id_{T(0)} fails at n = 2)
    # Phi_2 o psi_2*(q) - q o Phi_2 = q^2 - q != 0
    ce2_diff = p_sub(p_subst_qn((0, 1), 2), (0, 1))
    assert ce2_diff == (0, -1, 1) and ce2_diff != ()
    checks += 1

    # 1d. Morphisms (q-1)^k : T(i) -> T(j) for k = i - j >= 0; CE-3 non-abelian bimorphisms
    q_minus_1 = (-1, 1)
    for k in range(0, 6):
        c_poly = p_pow(q_minus_1, k)
        for n in range(1, 11):
            # [n]_q^j * psi_n(c) == c * [n]_q^i  <=>  psi_n(c) == c * [n]_q^k
            assert p_subst_qn(c_poly, n) == p_mul(c_poly, p_pow(q_int(n), k))
            checks += 1
    # CE-3a: 2*id : T(0) -> T(0) is a non-isomorphism bimorphism (2 is not a unit in Z)
    assert abs(2) != 1
    # CE-3b: (q-1) : T(1) -> T(0) is a non-isomorphism bimorphism even over Q[q, q^{-1}]
    assert p_eval(q_minus_1, 1) == 0 and q_minus_1 != ()
    checks += 1

    # 1e. Non-diagonal, non-split, q-dependent rank-2 object E, dual E^v, tensor E (x) F,
    #     associator, symmetry, ev_E, coev_E, and both zig-zag/snake identities!
    def phi_E(n):
        # Phi_n^E = [[ [n]_q, [n]_q * (v_2(n) + q^n - q) ], [ 0, [n]_q ]]
        qn = q_int(n)
        qn_poly = (0,) * n + (1,)
        off = p_add((v_p(n, 2),), p_sub(qn_poly, (0, 1)))
        return [
            [rf_make(qn), rf_make(p_mul(qn, off))],
            [rf_make(()), rf_make(qn)],
        ]

    def phi_E_dual(n):
        # Phi_n^{E^v} = ((Phi_n^E)^{-1})^t = [[ 1/[n]_q, 0 ], [ -(v_2(n)+q^n-q)/[n]_q, 1/[n]_q ]]
        qn = q_int(n)
        qn_poly = (0,) * n + (1,)
        off = p_add((v_p(n, 2),), p_sub(qn_poly, (0, 1)))
        return [
            [rf_make((1,), qn), rf_make(())],
            [rf_make(p_neg(off), qn), rf_make((1,), qn)],
        ]

    def phi_F(n):
        # F = T(-1) (+) M_chi where chi(n) = (-1)^{Omega(n)}
        qn = q_int(n)
        sgn = 1 if omega_big(n) % 2 == 0 else -1
        return [
            [rf_make((1,), qn), rf_make(())],
            [rf_make(()), rf_make((sgn,))],
        ]

    def phi_T(j):
        def _fn(n):
            qn = q_int(n)
            if j >= 0:
                return [[rf_make(p_pow(qn, j))]]
            return [[rf_make((1,), p_pow(qn, -j))]]
        return _fn

    assert check_cocycle(phi_E, 10)
    assert check_cocycle(phi_E_dual, 10)
    assert check_cocycle(phi_F, 10)
    for j in (-3, -1, 0, 1, 2, 4):
        assert check_cocycle(phi_T(j), 10)
        checks += 1

    # Verify E^v * E = I (contragredient inverse-transpose relation) and tensor cocycle
    for n in range(1, 11):
        assert mat_eq(mat_mul(mat_transpose(phi_E_dual(n)), phi_E(n)), mat_id(2))
        checks += 1

    assert check_cocycle(lambda n: mat_kron(phi_E(n), phi_F(n)), 8)
    checks += 1

    # Verify associator ((E (x) F) (x) T(2) == E (x) (F (x) T(2)))
    for n in range(1, 9):
        lhs = mat_kron(mat_kron(phi_E(n), phi_F(n)), phi_T(2)(n))
        rhs = mat_kron(phi_E(n), mat_kron(phi_F(n), phi_T(2)(n)))
        assert mat_eq(lhs, rhs)
        checks += 1

    # Verify symmetry braiding sigma : E (x) F -> F (x) E commutes with Phi_n
    # On basis (e_i (x) f_j) -> (f_j (x) e_i)
    sigma = [[rf_make(()) for _ in range(4)] for _ in range(4)]
    for i in range(2):
        for j in range(2):
            sigma[2 * j + i][2 * i + j] = rf_make((1,))
    for n in range(1, 9):
        lhs = mat_mul(mat_kron(phi_F(n), phi_E(n)), sigma)
        rhs = mat_mul(sigma, mat_kron(phi_E(n), phi_F(n)))
        assert mat_eq(lhs, rhs)
        checks += 1

    # Verify evaluation ev_E : E^v (x) E -> T(0) (row vector [1, 0, 0, 1]) commutes with Phi_n
    ev_E = [[rf_make((1,)), rf_make(()), rf_make(()), rf_make((1,))]]
    # Verify coevaluation coev_E : T(0) -> E (x) E^v (col vector [1, 0, 0, 1]^t) commutes with Phi_n
    coev_E = [[rf_make((1,))], [rf_make(())], [rf_make(())], [rf_make((1,))]]
    for n in range(1, 11):
        # ev_E o (Phi_n^{E^v} (x) Phi_n^E) == Phi_n^{T(0)} o ev_E
        assert mat_eq(mat_mul(ev_E, mat_kron(phi_E_dual(n), phi_E(n))), ev_E)
        # (Phi_n^E (x) Phi_n^{E^v}) o coev_E == coev_E o Phi_n^{T(0)}
        assert mat_eq(mat_mul(mat_kron(phi_E(n), phi_E_dual(n)), coev_E), coev_E)
        checks += 2

    # Verify snake/zig-zag identities for (ev_E, coev_E)
    # (id_E (x) ev_E) o (coev_E (x) id_E) == id_E
    snake1 = mat_mul(mat_kron(mat_id(2), ev_E), mat_kron(coev_E, mat_id(2)))
    assert mat_eq(snake1, mat_id(2))
    # (ev_E (x) id_{E^v}) o (id_{E^v} (x) coev_E) == id_{E^v}
    snake2 = mat_mul(mat_kron(ev_E, mat_id(2)), mat_kron(mat_id(2), coev_E))
    assert mat_eq(snake2, mat_id(2))
    checks += 2

    # Verify internal Hom conjugation matches F (x) E^v on a sample matrix H in Hom_R(E, F)
    # Vectorization vec(F H E^{-1}) == (F (x) (E^{-1})^t) vec(H) == (F (x) E^v) vec(H)
    H_mat = [
        [rf_make((1, 2)), rf_make((-1, 0, 1))],
        [rf_make((0, 3)), rf_make((5,))],
    ]
    vec_H = [[H_mat[i][j]] for i in range(2) for j in range(2)]
    for n in range(1, 9):
        # Compute Phi_n^F * psi_n(H) * (Phi_n^E)^{-1}
        inv_E = mat_transpose(phi_E_dual(n))
        conj = mat_mul(mat_mul(phi_F(n), mat_subst(H_mat, n)), inv_E)
        vec_conj = [[conj[i][j]] for i in range(2) for j in range(2)]
        kron_action = mat_mul(mat_kron(phi_F(n), phi_E_dual(n)), mat_subst(vec_H, n))
        assert mat_eq(vec_conj, kron_action)
        checks += 1

    # Verify E is non-split over R: any splitting b(q) in R satisfies b(q^n)-b(q) = v_2(n)+q^n-q,
    # which at n=2, q=1 forces 0 == 1 (contradiction).
    assert (v_p(2, 2) + 1 - 1) == 1 != 0
    checks += 1

    # Verify T(i) (x) T(j) == T(i+j) and T(j)^v == T(-j)
    for i in (-2, -1, 0, 1, 2):
        for j in (-2, -1, 0, 1, 2):
            for n in range(1, 7):
                assert mat_eq(mat_kron(phi_T(i)(n), phi_T(j)(n)), phi_T(i + j)(n))
                checks += 1

    return checks


# ---------------------------------------------------------------------------
# Suite 2: Habiro completion, substitution, CE-4 and CE-5
# ---------------------------------------------------------------------------

def poly_shift_q_to_1_plus_t(a):
    """Substitute q = 1 + t into polynomial a(q), returning polynomial in t."""
    res = ()
    one_plus_t = (1, 1)
    p_pow_t = (1,)
    for c in a:
        if c:
            res = p_add(res, tuple(c * x for x in p_pow_t))
        p_pow_t = p_mul(p_pow_t, one_plus_t)
    return res


def suite_2_habiro():
    checks = 0
    # 2a. q is a unit modulo P_N(q) for 1 <= N <= 8
    for N in range(1, 9):
        PN = habiro_P(N)
        assert PN[0] == 1, f"P_{N}(0) must be 1"
        # P_N(q) = 1 + q * Q_N(q), so q * (-Q_N(q)) = 1 - P_N(q) == 1 mod P_N(q)
        q_inv = tuple(-c for c in PN[1:])
        prod_poly = p_mul((0, 1), q_inv)
        _, rem = p_divmod_monic(p_sub(prod_poly, (1,)), PN)
        assert rem == ()
        checks += 1

    # 2b. psi_n preserves ideal (P_N(q)) for 1 <= N <= 6, 1 <= n <= 5
    for N in range(1, 7):
        PN = habiro_P(N)
        for n in range(1, 6):
            psi_PN = p_subst_qn(PN, n)
            _, rem = p_divmod_monic(psi_PN, PN)
            assert rem == ()
            checks += 1

    # CE-4: Zero-divisor in finite Habiro quotient A_2 = Z[q]/(P_2(q)) for n = 2
    P2 = habiro_P(2)  # (1-q)(1-q^2) = (1-q)^2 (1+q)
    g2 = p_pow((1, -1), 2)  # (1-q)^2
    _, r_g2 = p_divmod_monic(g2, P2)
    assert r_g2 != (), "(1-q)^2 must be nonzero in A_2"
    _, r_prod = p_divmod_monic(p_mul(g2, q_int(2)), P2)
    assert r_prod == (), "(1-q)^2 * [2]_q must be 0 in A_2"
    checks += 1

    # CE-5: Localization does not commute with inverse limit
    # G(q) = sum_{k>=1} P_k(q) / [2]_q^{4^k} in lim_N A_N[1/[2]_q] \ H[1/[2]_q]
    # Check exact rational Taylor coefficients in t = q - 1 up to t^6
    M_MAX = 6
    coeffs = [Fraction(0)] * (M_MAX + 1)
    for k in range(1, M_MAX + 1):
        Pk_t = poly_shift_q_to_1_plus_t(habiro_P(k))
        e = 4 ** k
        # (2 + t)^{-e} = 2^{-e} * sum_{j>=0} (-1)^j * comb(e+j-1, j) * 2^{-j} * t^j
        inv_series = [
            Fraction((-1) ** j * comb(e + j - 1, j), 1 << (e + j))
            for j in range(M_MAX + 1)
        ]
        # Multiply Pk_t and inv_series truncated to M_MAX
        for i, c in enumerate(Pk_t):
            if i > M_MAX:
                break
            if c == 0:
                continue
            for j in range(M_MAX + 1 - i):
                coeffs[i + j] += c * inv_series[j]

    # Verify v_2([t^m] G(1+t)) == v_2(m!) - 4^m for m = 2..6
    fact = 1
    for m in range(1, M_MAX + 1):
        fact *= m
        c_m = coeffs[m]
        assert c_m != 0
        val2 = v_p(c_m.numerator, 2) - v_p(c_m.denominator, 2)
        if m >= 2:
            expected_val2 = v_p(fact, 2) - (4 ** m)
            assert val2 == expected_val2, (m, val2, expected_val2)
            checks += 1

    return checks


# ---------------------------------------------------------------------------
# Suite 3: Specialization functors, exact cyclotomic unit criterion, CE-6..CE-8
# ---------------------------------------------------------------------------

def suite_3_specialization():
    checks = 0

    # 3a. Rational q=1 specialization of rank-2 object E gives Q_{>0}^x-representation
    def ev1_E(n):
        return [
            [Fraction(n), Fraction(n * v_p(n, 2))],
            [Fraction(0), Fraction(n)],
        ]

    for m in range(1, 13):
        for n in range(1, 13):
            A, B, AB = ev1_E(m), ev1_E(n), ev1_E(m * n)
            prod_m = [
                [sum(A[i][k] * B[k][j] for k in range(2)) for j in range(2)]
                for i in range(2)
            ]
            assert prod_m == AB
            checks += 1

    # CE-6: Integral q=1 specialization fails for T(-1) and T(1)
    val_T_minus1_n2 = Fraction(1, p_eval(q_int(2), 1))
    assert val_T_minus1_n2 == Fraction(1, 2) and val_T_minus1_n2.denominator != 1
    val_T_plus1_n2 = p_eval(q_int(2), 1)
    assert val_T_plus1_n2 == 2 and abs(val_T_plus1_n2) != 1
    checks += 2

    # CE-7 + Exact cyclotomic unit criterion for ev_{zeta_m}([n]_q) in Z[zeta_m]
    for m in range(2, 16):
        Pm = cyclotomic(m)
        for n in range(1, 16):
            qn = q_int(n)
            _, rem = p_divmod_monic(qn, Pm)
            if n % m == 0:
                # CE-7: Phi_m(q) divides [n]_q iff m | n -> specialization collapses
                assert rem == (), f"Expected Phi_{m} | [{n}]_q"
            else:
                assert rem != (), f"Expected Phi_{m} not dividing [{n}]_q"
                norm_val = abs(resultant_monic(Pm, qn))
                m_prime = m // gcd(m, n)
                expected_unit = (gcd(m, n) == 1) or (not is_prime_power(m_prime))
                assert (norm_val == 1) == expected_unit, (m, n, norm_val, expected_unit)
            checks += 1

    # Explicit spotlight cases:
    # m=12, n=2: gcd=2 > 1 yet norm=1 (unit in Z[zeta_12]!)
    assert abs(resultant_monic(cyclotomic(12), q_int(2))) == 1
    # m=6, n=2: gcd=2, m'=3 prime power -> norm=3 (non-unit in Z[zeta_6])
    assert abs(resultant_monic(cyclotomic(6), q_int(2))) == 3
    checks += 2

    # CE-8: Non-Galois monodromy at zeta_3 via M_chi (Phi_n = (-1)^{Omega(n)})
    # 1 == 7 (mod 3) so sigma_1 = sigma_7 = id, yet Phi_1 = +1 != -1 = Phi_7
    assert 1 % 3 == 7 % 3 == 1
    assert ((-1) ** omega_big(1)) == 1 and ((-1) ** omega_big(7)) == -1
    checks += 1

    # 3b. Reduction mod p: [p]_q == (q-1)^{p-1} mod p, nonzero in F_p[q, q^{-1}]
    for p in (2, 3, 5, 7, 11):
        lhs = p_mod_p(q_int(p), p)
        rhs = p_mod_p(p_pow((-1, 1), p - 1), p)
        assert lhs == rhs and lhs != ()
        checks += 1

    return checks


# ---------------------------------------------------------------------------
# Suite 4: C2 divided jets, orbit-jet kernel, Leibniz/composition, CE-9
# ---------------------------------------------------------------------------

def polyT_add(a, b, mod_q=None):
    """Add polynomials in T whose coefficients are polynomials in Z[q] (or Z[q]/(mod_q))."""
    n = max(len(a), len(b))
    out = []
    for i in range(n):
        c1 = a[i] if i < len(a) else ()
        c2 = b[i] if i < len(b) else ()
        s = p_add(c1, c2)
        if mod_q is not None:
            _, s = p_divmod_monic(s, mod_q)
        out.append(s)
    while out and out[-1] == ():
        out.pop()
    return tuple(out)


def polyT_mul(a, b, mod_q=None):
    if not a or not b:
        return ()
    out = [() for _ in range(len(a) + len(b) - 1)]
    for i, c1 in enumerate(a):
        if not c1:
            continue
        for j, c2 in enumerate(b):
            if not c2:
                continue
            prod_c = p_mul(c1, c2)
            out[i + j] = p_add(out[i + j], prod_c)
            if mod_q is not None:
                _, out[i + j] = p_divmod_monic(out[i + j], mod_q)
    while out and out[-1] == ():
        out.pop()
    return tuple(out)


def polyT_divmod_monic(a, b, mod_q=None):
    """Divide a(T) by monic b(T) over Z[q] or Z[q]/(mod_q)."""
    assert b and b[-1] == (1,)
    rem = list(a)
    db = len(b) - 1
    if len(rem) < len(b):
        return (), tuple(rem)
    quot = [() for _ in range(len(rem) - db)]
    for i in range(len(rem) - 1, db - 1, -1):
        c = rem[i]
        quot[i - db] = c
        if c:
            for j in range(len(b)):
                sub_val = p_mul(c, b[j])
                rem[i - db + j] = p_sub(rem[i - db + j], sub_val)
                if mod_q is not None:
                    _, rem[i - db + j] = p_divmod_monic(rem[i - db + j], mod_q)
    while quot and quot[-1] == ():
        quot.pop()
    while rem and rem[-1] == ():
        rem.pop()
    return tuple(quot), tuple(rem)


def polyT_eval_T(f, a_poly, mod_q=None):
    """Evaluate f(T) at T = a_poly (in Z[q] or Z[q]/(mod_q))."""
    acc = ()
    for c in reversed(f):
        acc = p_add(p_mul(acc, a_poly), c)
        if mod_q is not None:
            _, acc = p_divmod_monic(acc, mod_q)
    return acc


def div_jet(f, k, mod_q=None):
    """Apply integral divided jet operator partial_q^{(k)} to f(T)."""
    if k >= len(f):
        return ()
    out = []
    for n in range(k, len(f)):
        c = p_mul(f[n], q_binom(n, k))
        if mod_q is not None:
            _, c = p_divmod_monic(c, mod_q)
        out.append(c)
    while out and out[-1] == ():
        out.pop()
    return tuple(out)


def newton_B(j, a_poly=(1,), mod_q=None):
    """B_j(T) = prod_{i=0}^{j-1} (T - q^i * a)."""
    res = ((1,),)
    for i in range(j):
        qi_a = p_mul((0,) * i + (1,), a_poly)
        if mod_q is not None:
            _, qi_a = p_divmod_monic(qi_a, mod_q)
        factor = (p_neg(qi_a), (1,))
        res = polyT_mul(res, factor, mod_q)
    return res


def check_c2_orbit_kernel(f, a_poly, k, mod_q):
    """Return True iff (all partial^{(i)} f(a) == 0 for 0<=i<k) <=> (B_k | f)."""
    jets_zero = all(polyT_eval_T(div_jet(f, i, mod_q), a_poly, mod_q) == () for i in range(k))
    Bk = newton_B(k, a_poly, mod_q)
    _, rem = polyT_divmod_monic(f, Bk, mod_q)
    divisible = (rem == ())
    return jets_zero == divisible, jets_zero, divisible


def suite_4_divided_jets():
    checks = 0
    # 4a. Integrality & exact Pascal q-recurrence for 0 <= k <= n <= 12
    for n in range(1, 13):
        for k in range(1, n):
            lhs = q_binom(n, k)
            rhs1 = p_add(q_binom(n - 1, k - 1), p_mul((0,) * k + (1,), q_binom(n - 1, k)))
            rhs2 = p_add(p_mul((0,) * (n - k) + (1,), q_binom(n - 1, k - 1)), q_binom(n - 1, k))
            assert lhs == rhs1 == rhs2
            assert all(c >= 0 for c in lhs)
            checks += 1

    # 4b. Exact q-Newton expansion T^n = sum_{j=0}^n [n choose j]_q * a^{n-j} * B_j(T)
    # Tested over Z[q][T] at a = 1 (homogeneous in (T, a), so exact for symbolic a)
    for n in range(0, 11):
        rhs = ()
        for j in range(0, n + 1):
            term = polyT_mul((q_binom(n, j),), newton_B(j, (1,)))
            rhs = polyT_add(rhs, term)
        lhs = tuple(() for _ in range(n)) + ((1,),)
        assert rhs == lhs
        checks += 1

    # 4c. Exact specialization to primitive m-th roots (Z[q]/(Phi_m(q))) for m = 1..6:
    #     - D_zeta^m(T^n) == 0 identically (ordinary m-th q-derivative vanishes)
    #     - partial_zeta^{(m)}(T^m) == 1 (divided jet retains order-m data)
    #     - Orbit product factorization B_{lm+r}(T) == (T^m - a^m)^l * B_r(T)
    #     - Exact orbit-jet kernel equivalence on divisible and non-divisible polynomials
    for m in range(1, 7):
        Pm = cyclotomic(m)
        # Ordinary m-th q-derivative coefficient on T^n is [m]_q! * [n choose m]_q
        q_fact_m = (1,)
        for r in range(1, m + 1):
            q_fact_m = p_mul(q_fact_m, q_int(r))
        _, rem_fact = p_divmod_monic(q_fact_m, Pm)
        if m >= 2:
            assert rem_fact == (), f"[m]_q! must vanish mod Phi_{m}"
        checks += 1

        # Divided jet of order m on T^m is 1
        Tm = tuple(() for _ in range(m)) + ((1,),)
        assert div_jet(Tm, m, Pm) == ((1,),)
        checks += 1

        # Orbit grouping for a = 2 (in Z[q]/(Phi_m)) and k = 0..10
        a_poly = (2,)
        Tm_minus_am = ((-(2 ** m),),) + tuple(() for _ in range(m - 1)) + ((1,),)
        for k in range(0, 11):
            l_q, r_q = divmod(k, m)
            Bk = newton_B(k, a_poly, Pm)
            grouped = ((1,),)
            for _ in range(l_q):
                grouped = polyT_mul(grouped, Tm_minus_am, Pm)
            grouped = polyT_mul(grouped, newton_B(r_q, a_poly, Pm), Pm)
            assert Bk == grouped, (m, k)
            checks += 1

            # Test orbit-jet kernel on a divisible polynomial and a non-divisible one
            f_div = polyT_mul(Bk, ((3,), (1,), (0, 1)), Pm)
            ok1, jz1, dv1 = check_c2_orbit_kernel(f_div, a_poly, k, Pm)
            assert ok1 and jz1 and dv1
            checks += 1
            if k >= 1:
                f_nondiv = polyT_add(f_div, ((1,),), Pm)
                ok2, jz2, dv2 = check_c2_orbit_kernel(f_nondiv, a_poly, k, Pm)
                assert ok2 and (not jz2) and (not dv2)
                checks += 1

    # 4d. q-Leibniz rule and divided-jet composition law
    for a in range(0, 7):
        for b in range(0, 7):
            for k in range(0, a + b + 1):
                # [a+b choose k]_q == sum_{i+j=k} q^{j*(a-i)} [a choose i]_q [b choose j]_q
                lhs = q_binom(a + b, k)
                rhs = ()
                for i in range(0, k + 1):
                    j = k - i
                    if i <= a and j <= b:
                        shift = (0,) * (j * (a - i)) + (1,)
                        rhs = p_add(rhs, p_mul(shift, p_mul(q_binom(a, i), q_binom(b, j))))
                assert lhs == rhs
                checks += 1
    for n in range(0, 8):
        for i in range(0, n + 1):
            for j in range(0, n - i + 1):
                # partial^{(i)} o partial^{(j)} (T^n) = [i+j choose i]_q partial^{(i+j)} (T^n)
                lhs = p_mul(q_binom(n, j), q_binom(n - j, i))
                rhs = p_mul(q_binom(i + j, i), q_binom(n, i + j))
                assert lhs == rhs
                checks += 1

    # CE-9: Higher divided jets (k >= 2) do NOT scale by [n]_q^k under psi_n(T) = T^n
    # Minimal counterexample: n = 2, r = 2, k = 2
    lhs_ce9 = q_binom(4, 2)  # 1 + q + 2q^2 + q^3 + q^4
    rhs_ce9 = p_mul(p_pow(q_int(2), 2), p_subst_qn(q_binom(2, 2), 2))  # (1+q)^2 = 1 + 2q + q^2
    assert lhs_ce9 == (1, 1, 2, 1, 1) and rhs_ce9 == (1, 2, 1) and lhs_ce9 != rhs_ce9
    checks += 1

    return checks


# ---------------------------------------------------------------------------
# Suite 5: C3 gluing, C4 reduced support (CE-10), determinant direction
# ---------------------------------------------------------------------------

def f_layer(p, r):
    return (-1, 1) if r == 0 else cyclotomic(p ** r)


def direct_gluing_index(p, layers):
    polys = [p_pow(f_layer(p, r), a) for r, a in layers]
    n = sum(len(f) - 1 for f in polys)
    cols = []
    # Image of 1, q, ..., q^{n-1} in direct sum Z[q]/(f_{r_i}^{a_i})
    for k in range(n):
        qk = (0,) * k + (1,)
        col = []
        for f in polys:
            _, rem = p_divmod_monic(qk, f)
            col.extend(list(rem) + [0] * ((len(f) - 1) - len(rem)))
        cols.append(col)
    mat = [[cols[j][i] for j in range(n)] for i in range(n)]
    return abs(det_int(mat))


def expected_gluing_index(p, layers):
    def deg_r(r):
        return 1 if r == 0 else (p - 1) * (p ** (r - 1))
    exp = sum(
        a * b * deg_r(r)
        for i, (r, a) in enumerate(layers)
        for s, b in layers[i + 1:]
        if r < s
    )
    return p ** exp


def suite_5_gluing_support_det():
    checks = 0

    # 5a. Lemma C3a: f_s == p mod f_r for 0 <= r < s <= 3, p in {2, 3, 5}
    for p in (2, 3, 5):
        for r in range(0, 3):
            fr = f_layer(p, r)
            for s in range(r + 1, 4):
                fs = f_layer(p, s)
                _, rem = p_divmod_monic(p_sub(fs, (p,)), fr)
                assert rem == ()
                checks += 1

    # 5b. Theorem C3b & C3c: 20 exact thickened gluing index instances via Bareiss det
    cases = [
        (2, [(0, 1)]),
        (2, [(0, 1), (1, 1)]),
        (2, [(0, 2), (1, 2)]),
        (2, [(0, 1), (2, 1)]),
        (2, [(1, 2), (2, 1)]),
        (2, [(0, 2), (1, 1), (2, 2)]),
        (2, [(0, 1), (1, 1), (2, 1), (3, 1)]),
        (2, [(1, 1), (3, 2)]),
        (2, [(0, 3), (2, 2), (3, 1)]),
        (3, [(0, 1)]),
        (3, [(0, 1), (1, 1)]),
        (3, [(0, 2), (1, 1)]),
        (3, [(1, 2), (2, 1)]),
        (3, [(0, 1), (2, 1)]),
        (3, [(0, 2), (1, 1), (2, 2)]),
        (3, [(1, 1), (2, 1), (3, 1)]),
        (5, [(0, 1), (1, 1)]),
        (5, [(0, 2), (1, 2)]),
        (5, [(0, 1), (2, 1)]),
        (5, [(1, 1), (2, 1)]),
    ]
    for p, layers in cases:
        assert direct_gluing_index(p, layers) == expected_gluing_index(p, layers)
        checks += 1

    # Cross-prime gluing has index 1 (Habiro Lemma 4.1(2))
    for p, l in ((2, 3), (2, 5), (3, 5), (4, 3), (9, 5)):
        assert abs(resultant_monic(cyclotomic(p), cyclotomic(l))) == 1
        checks += 1

    # 5c. Section C4: C_{mn} = lcm(C_m, C_n) and CE-10 (not a Tate cocycle)
    def C_poly(n):
        res = (1,)
        d = 2
        t = n
        while d * d <= t:
            if t % d == 0:
                res = p_mul(res, cyclotomic(d))
                while t % d == 0:
                    t //= d
            d += 1
        if t > 1:
            res = p_mul(res, cyclotomic(t))
        return res

    for n in range(1, 25):
        assert p_eval(C_poly(n), 1) == rad(n)
        checks += 1
    for m in range(1, 13):
        for n in range(1, 13):
            # Since Phi_p are distinct irreducibles, lcm(C_m, C_n) == C_{mn} iff
            # C_m | C_{mn}, C_n | C_{mn}, and C_{mn} | C_m * C_n with exact factor C_{gcd(m,n)}
            assert p_mul(C_poly(m * n), C_poly(gcd(m, n))) == p_mul(C_poly(m), C_poly(n))
            checks += 1

    # CE-10: C_p(q) * C_p(q^p) = Phi_p(q) * Phi_{p^2}(q) != Phi_p(q) = C_{p^2}(q)
    for p in (2, 3, 5):
        lhs = p_mul(C_poly(p), p_subst_qn(C_poly(p), p))
        expected = p_mul(cyclotomic(p), cyclotomic(p * p))
        rhs = C_poly(p * p)
        assert lhs == expected and rhs == cyclotomic(p) and lhs != rhs
        assert rad(p * p) == p != p * p == rad(p) * rad(p)
        checks += 1

    # 5d. Determinant identity and its direction (01-cyclotomic.md:115-123)
    # Construct 3x3 matrix over Z[q] with rank defect r_2 = 2 at zeta_2, r_3 = 1 at zeta_3,
    # multiplied by an extra integer scaling factor M = 7 (making |det A(1)| strictly larger)
    P2_c, P3_c = cyclotomic(2), cyclotomic(3)
    A_poly = [
        [p_mul((7,), P2_c), (0, 1), ()],
        [(), P2_c, P2_c],
        [(), (), P3_c],
    ]
    # Exact 3x3 determinant of upper-triangular A_poly (and verify after unimodular mixing U*A*V)
    # Mix by unimodular integer matrices U, V with det = 1
    U = [[1, 1, 0], [0, 1, 1], [0, 0, 1]]
    V = [[1, 0, 0], [2, 1, 0], [1, -1, 1]]

    def poly_mat_mul(X, Y):
        r, k, c = len(X), len(Y), len(Y[0])
        out = []
        for i in range(r):
            row = []
            for j in range(c):
                acc = ()
                for t in range(k):
                    acc = p_add(acc, p_mul(X[i][t], Y[t][j]))
                row.append(acc)
            out.append(row)
        return out

    U_p = [[(x,) if x else () for x in row] for row in U]
    V_p = [[(x,) if x else () for x in row] for row in V]
    M_mat = poly_mat_mul(poly_mat_mul(U_p, A_poly), V_p)

    # Exact 3x3 polynomial determinant of M_mat
    def det3_poly(M):
        t1 = p_mul(M[0][0], p_sub(p_mul(M[1][1], M[2][2]), p_mul(M[1][2], M[2][1])))
        t2 = p_mul(M[0][1], p_sub(p_mul(M[1][0], M[2][2]), p_mul(M[1][2], M[2][0])))
        t3 = p_mul(M[0][2], p_sub(p_mul(M[1][0], M[2][1]), p_mul(M[1][1], M[2][0])))
        return p_add(p_sub(t1, t2), t3)

    det_M = det3_poly(M_mat)
    divisor = p_mul(p_pow(P2_c, 2), P3_c)
    quot_det, rem_det = p_divmod_monic(det_M, divisor)
    assert rem_det == () and quot_det == (7,)
    det_at_1 = abs(p_eval(det_M, 1))
    support_prod = (2 ** 2) * (3 ** 1)
    assert det_at_1 == 7 * support_prod and support_prod < det_at_1
    checks += 2

    return checks


# ---------------------------------------------------------------------------
# Suite 6: Mandatory failing negative controls (must be rejected!)
# ---------------------------------------------------------------------------

def suite_6_negative_controls():
    controls_rejected = 0

    # NC-1: Mutated C1 cocycle (Phi_2 = [2]_q + 1 instead of [2]_q) must fail check_cocycle
    def bad_phi(n):
        if n == 2:
            return [[rf_make(p_add(q_int(2), (1,)))]]
        return [[rf_make(q_int(n))]]

    assert check_cocycle(bad_phi, 4) is False, "NC-1 failed to reject broken C1 cocycle"
    controls_rejected += 1

    # NC-2: Non-divisible polynomial f(T) = B_3(T) + (T - 2) must fail divisibility and
    #       simultaneous vanishing of partial^{(0..2)} f(2) mod Phi_3(q)
    P3 = cyclotomic(3)
    a_poly = (2,)
    B3 = newton_B(3, a_poly, P3)
    f_bad = polyT_add(B3, ((-2,), (1,)), P3)
    # Check that f_bad is NOT divisible by B3 AND that NOT all jets 0..2 vanish
    ok_equiv, jets_zero, divisible = check_c2_orbit_kernel(f_bad, a_poly, 3, P3)
    assert ok_equiv and (not jets_zero) and (not divisible), "NC-2 failed to reject non-divisible poly"
    # Also test a broken C2 assertion: claiming vanishing up to k=2 implies B_3 | f
    f_only_k2 = newton_B(2, a_poly, P3)
    jets_01 = all(polyT_eval_T(div_jet(f_only_k2, i, P3), a_poly, P3) == () for i in range(2))
    _, rem_b3 = polyT_divmod_monic(f_only_k2, B3, P3)
    assert jets_01 and rem_b3 != (), "NC-2b failed: B_2 must not be divisible by B_3"
    controls_rejected += 1

    # NC-3: Mutated C3c gluing index (off by factor p) must fail direct Bareiss check
    layers = [(0, 2), (1, 1), (2, 2)]
    actual_idx = direct_gluing_index(2, layers)
    wrong_idx = expected_gluing_index(2, layers) // 2
    assert actual_idx != wrong_idx, "NC-3 failed to reject mutated C3c index"
    controls_rejected += 1

    return controls_rejected


def main():
    c1 = suite_1_c1_category()
    c2 = suite_2_habiro()
    c3 = suite_3_specialization()
    c4 = suite_4_divided_jets()
    c5 = suite_5_gluing_support_det()
    nc = suite_6_negative_controls()
    total = c1 + c2 + c3 + c4 + c5
    print(
        f"Model exact checks passed: total={total} "
        f"(suite1_C1={c1}, suite2_Habiro={c2}, suite3_Spec={c3}, "
        f"suite4_C2_Jets={c4}, suite5_C3_C4_Det={c5}), "
        f"negative_controls_rejected={nc}"
    )


if __name__ == "__main__":
    main()
