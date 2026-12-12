"""Exact Smith Normal Form (Z and Z_p) vs kernel-lift verification for f : G -> L.

Standalone stdlib-only exact arithmetic (int, fractions.Fraction, math.gcd).
No arithmetic realization is assumed; this verifies the algebraic equivalences of
rounds/025/Result.md, rounds/025/Finite.md, formal/StrictBoundary.lean, and
rounds/026/Reduction.md across rectangular localization matrices f : Z^r -> Z^s.

Core identities verified with zero disagreements across p in {2, 3, 5}:
  Given F in M_{s x r}(Z) representing f : G -> L (G = Z_p^r, L = Z_p^s),
  H = ker(f), U = (f(G) tensor Q_p) intersect L, and primitive z0 in G with
  f(z0) = p^j * w (j >= 1):
    1. m_snf_Z       = log_p ord(w mod f(G)) via global Z-SNF (U F V = D).
    2. m_snf_Zp      = log_p ord(w mod f(G)) via local Z_(p)-SNF over Fraction,
                       with explicit preimage y in Z_(p)^r (F y = p^m w) and
                       (when m > 0) explicit dual obstruction phi proving p^{m-1} w not in f(G).
    3. m_kernel_lift = min {b >= 0 : p^b z0 in H + p^j G} = max(0, j - kappa(z0, H))
                       computed independently via rational RREF + integer Row-HNF
                       saturation of ker_Z(F), with explicit integer witnesses
                       h in ker_Z(F), y_lift in Z^r satisfying h + p^j y_lift = p^m z0
                       and F y_lift = p^m w.
    4. m_dual_tors   = log_p |ev_{z0}(K'_tors)| in R/p^j R for K' = coker(f* : L* -> G*),
                       plus brute-force enumeration of K'_tors when |K'_tors| <= 729.
    5. Exact F_p reduction equivalence:
         red_p(ker f) <= ker(f mod p), (z0 mod p) in ker(f mod p),
         and (m < j) <=> ((z0 mod p) in red_p(ker f))
         [for j = 1: (m == 0) <=> ((z0 mod p) in red_p(ker f))].
    6. Brute-force subgroup membership in red_{p^j}(ker f) <= (Z/p^j Z)^r
       whenever p^(j * nullity) <= 512.
"""

from __future__ import annotations

from collections import Counter
from fractions import Fraction
from itertools import product
from math import gcd
import random
import time


# ============================================================================
# 1. Exact arithmetic and matrix utilities
# ============================================================================

def vp_int(n: int, p: int) -> int:
    """Exact p-adic valuation of a nonzero integer n."""
    assert n != 0, "vp_int called on zero"
    n = abs(n)
    v = 0
    while n % p == 0:
        n //= p
        v += 1
    return v


def vp_vec(v: list[int], p: int) -> int | None:
    """Minimum p-adic valuation over entries of integer vector v, or None if v == 0."""
    best: int | None = None
    for x in v:
        if x != 0:
            vx = vp_int(x, p)
            if best is None or vx < best:
                best = vx
                if best == 0:
                    return 0
    return best


def vp_frac(x: Fraction, p: int) -> int | None:
    """Exact p-adic valuation of Fraction x, or None if x == 0."""
    if x == 0:
        return None
    return vp_int(x.numerator, p) - vp_int(x.denominator, p)


def xgcd(a: int, b: int) -> tuple[int, int, int]:
    """Extended Euclidean algorithm returning (g, x, y) with g > 0 and a*x + b*y == g."""
    old_r, r = a, b
    old_s, s = 1, 0
    old_t, t = 0, 1
    while r != 0:
        q = old_r // r
        old_r, r = r, old_r - q * r
        old_s, s = s, old_s - q * s
        old_t, t = t, old_t - q * t
    if old_r < 0:
        old_r, old_s, old_t = -old_r, -old_s, -old_t
    assert old_r > 0 and a * old_s + b * old_t == old_r
    return old_r, old_s, old_t


def vec_gcd(v: list[int]) -> int:
    g = 0
    for x in v:
        g = gcd(g, abs(x))
    return g


def primitivize_Z(v: list[int]) -> list[int]:
    """Divide a nonzero integer vector by its gcd and normalize leading sign > 0."""
    g = vec_gcd(v)
    assert g > 0
    out = [x // g for x in v]
    for x in out:
        if x != 0:
            if x < 0:
                out = [-y for y in out]
            break
    return out


def eye_int(n: int) -> list[list[int]]:
    return [[1 if i == j else 0 for j in range(n)] for i in range(n)]


def eye_frac(n: int) -> list[list[Fraction]]:
    z = Fraction(0)
    o = Fraction(1)
    return [[o if i == j else z for j in range(n)] for i in range(n)]


def mat_mul_int(A: list[list[int]], B: list[list[int]]) -> list[list[int]]:
    m = len(A)
    k = len(B)
    n = len(B[0]) if k > 0 else 0
    if m == 0 or n == 0:
        return [[] for _ in range(m)]
    assert len(A[0]) == k
    return [
        [sum(A[i][t] * B[t][j] for t in range(k)) for j in range(n)]
        for i in range(m)
    ]


def mat_vec_int(A: list[list[int]], x: list[int]) -> list[int]:
    return [sum(row[j] * x[j] for j in range(len(x))) for row in A]


def mat_mul_frac(A: list[list[Fraction]], B: list[list[Fraction]]) -> list[list[Fraction]]:
    m = len(A)
    k = len(B)
    n = len(B[0]) if k > 0 else 0
    if m == 0 or n == 0:
        return [[] for _ in range(m)]
    assert len(A[0]) == k
    return [
        [sum((A[i][t] * B[t][j] for t in range(k)), Fraction(0)) for j in range(n)]
        for i in range(m)
    ]


def mat_vec_frac(A: list[list[Fraction]], x: list[Fraction]) -> list[Fraction]:
    return [sum((row[j] * x[j] for j in range(len(x))), Fraction(0)) for row in A]


def mat_transpose_int(A: list[list[int]]) -> list[list[int]]:
    if not A or not A[0]:
        return []
    m, n = len(A), len(A[0])
    return [[A[i][j] for i in range(m)] for j in range(n)]


def is_diagonal_matrix(F: list[list[int]]) -> bool:
    for i, row in enumerate(F):
        for j, val in enumerate(row):
            if i != j and val != 0:
                return False
    return True


# ============================================================================
# 2. Exact integer Smith Normal Form over Z (Method 1)
# ============================================================================

def smith_normal_form_Z(
    F: list[list[int]],
) -> tuple[list[list[int]], list[list[int]], list[list[int]], list[list[int]], list[list[int]], list[int]]:
    """Compute exact Z-SNF: U * F * V = D with U in GL_s(Z), V in GL_r(Z).

    Returns (D, U, V, U_inv, V_inv, inv_factors) and asserts all SNF invariants.
    """
    s = len(F)
    r = len(F[0])
    D = [row[:] for row in F]
    U = eye_int(s)
    U_inv = eye_int(s)
    V = eye_int(r)
    V_inv = eye_int(r)

    def swap_rows(i1: int, i2: int) -> None:
        if i1 == i2:
            return
        D[i1], D[i2] = D[i2], D[i1]
        U[i1], U[i2] = U[i2], U[i1]
        for row in U_inv:
            row[i1], row[i2] = row[i2], row[i1]

    def swap_cols(j1: int, j2: int) -> None:
        if j1 == j2:
            return
        for row in D:
            row[j1], row[j2] = row[j2], row[j1]
        for row in V:
            row[j1], row[j2] = row[j2], row[j1]
        V_inv[j1], V_inv[j2] = V_inv[j2], V_inv[j1]

    def negate_row(i: int) -> None:
        D[i] = [-x for x in D[i]]
        U[i] = [-x for x in U[i]]
        for row in U_inv:
            row[i] = -row[i]

    def add_row(dst: int, src: int, coeff: int) -> None:
        """row[dst] += coeff * row[src]."""
        if coeff == 0:
            return
        D_dst, D_src = D[dst], D[src]
        for j in range(r):
            D_dst[j] += coeff * D_src[j]
        U_dst, U_src = U[dst], U[src]
        for j in range(s):
            U_dst[j] += coeff * U_src[j]
        for row in U_inv:
            row[src] -= coeff * row[dst]

    def add_col(dst: int, src: int, coeff: int) -> None:
        """col[dst] += coeff * col[src]."""
        if coeff == 0:
            return
        for row in D:
            row[dst] += coeff * row[src]
        for row in V:
            row[dst] += coeff * row[src]
        Vi_src, Vi_dst = V_inv[src], V_inv[dst]
        for j in range(r):
            Vi_src[j] -= coeff * Vi_dst[j]

    def bezout_rows(t: int, i: int) -> None:
        """Unimodular 2x2 row op on (t, i) reducing D[t][t] to gcd and zeroing D[i][t]."""
        g, a, b = xgcd(D[t][t], D[i][t])
        alpha = D[t][t] // g
        beta = D[i][t] // g
        # M = [[a, b], [-beta, alpha]], M^-1 = [[alpha, -b], [beta, a]]
        for j in range(r):
            x, y = D[t][j], D[i][j]
            D[t][j] = a * x + b * y
            D[i][j] = -beta * x + alpha * y
        for j in range(s):
            x, y = U[t][j], U[i][j]
            U[t][j] = a * x + b * y
            U[i][j] = -beta * x + alpha * y
        for row in U_inv:
            x, y = row[t], row[i]
            row[t] = alpha * x + beta * y
            row[i] = -b * x + a * y

    def bezout_cols(t: int, j: int) -> None:
        """Unimodular 2x2 col op on (t, j) reducing D[t][t] to gcd and zeroing D[t][j]."""
        g, a, b = xgcd(D[t][t], D[t][j])
        alpha = D[t][t] // g
        beta = D[t][j] // g
        # Right multiply by M = [[a, -beta], [b, alpha]], M^-1 = [[alpha, beta], [-b, a]]
        for row in D:
            x, y = row[t], row[j]
            row[t] = a * x + b * y
            row[j] = -beta * x + alpha * y
        for row in V:
            x, y = row[t], row[j]
            row[t] = a * x + b * y
            row[j] = -beta * x + alpha * y
        Vt, Vj = V_inv[t], V_inv[j]
        for c in range(r):
            x, y = Vt[c], Vj[c]
            Vt[c] = alpha * x + beta * y
            Vj[c] = -b * x + a * y

    limit = min(s, r)
    inv_factors: list[int] = []

    for t in range(limit):
        # Find minimum nonzero |D[i][j]| in remaining submatrix
        best_val: int | None = None
        best_pos: tuple[int, int] | None = None
        for i in range(t, s):
            row = D[i]
            for j in range(t, r):
                val = abs(row[j])
                if val > 0 and (best_val is None or val < best_val):
                    best_val = val
                    best_pos = (i, j)
        if best_pos is None:
            break
        swap_rows(t, best_pos[0])
        swap_cols(t, best_pos[1])

        while True:
            # Clear column t below t
            for i in range(t + 1, s):
                if D[i][t] != 0:
                    if D[i][t] % D[t][t] == 0:
                        add_row(i, t, -(D[i][t] // D[t][t]))
                    else:
                        bezout_rows(t, i)

            # Clear row t right of t
            col_dirty = False
            for j in range(t + 1, r):
                if D[t][j] != 0:
                    if D[t][j] % D[t][t] == 0:
                        add_col(j, t, -(D[t][j] // D[t][t]))
                    else:
                        bezout_cols(t, j)
                        col_dirty = True

            if col_dirty or any(D[i][t] != 0 for i in range(t + 1, s)):
                continue

            if D[t][t] < 0:
                negate_row(t)

            # Ensure D[t][t] divides every entry in the lower-right submatrix
            bad_row: int | None = None
            piv = D[t][t]
            for i in range(t + 1, s):
                row = D[i]
                for j in range(t + 1, r):
                    if row[j] % piv != 0:
                        bad_row = i
                        break
                if bad_row is not None:
                    break
            if bad_row is not None:
                add_row(t, bad_row, 1)
                continue
            break

        inv_factors.append(D[t][t])

    # Verify all exact Z-SNF invariants
    assert mat_mul_int(U, U_inv) == eye_int(s), "U not unimodular over Z"
    assert mat_mul_int(V, V_inv) == eye_int(r), "V not unimodular over Z"
    assert mat_mul_int(U, mat_mul_int(F, V)) == D, "U * F * V != D"
    rank = len(inv_factors)
    for i in range(s):
        for j in range(r):
            if i == j and i < rank:
                assert D[i][j] == inv_factors[i] and D[i][j] > 0
            else:
                assert D[i][j] == 0
    for i in range(rank - 1):
        assert inv_factors[i + 1] % inv_factors[i] == 0, "SNF divisibility failed"

    return D, U, V, U_inv, V_inv, inv_factors


# ============================================================================
# 3. Independent local Smith Normal Form over DVR Z_(p) using Fraction (Method 2)
# ============================================================================

def smith_normal_form_Zp(
    F: list[list[int]],
    p: int,
) -> tuple[list[int], list[list[Fraction]], list[list[Fraction]], list[list[Fraction]], list[list[Fraction]]]:
    """Single-pass DVR Smith Normal Form over Z_(p) using exact Fraction arithmetic.

    Produces U_p * F * V_p = diag(p^{e_1}, ..., p^{e_k}, 0, ..., 0) with
    U_p in GL_s(Z_(p)) and V_p in GL_r(Z_(p)).
    """
    s = len(F)
    r = len(F[0])
    A = [[Fraction(x) for x in row] for row in F]
    U_p = eye_frac(s)
    U_p_inv = eye_frac(s)
    V_p = eye_frac(r)
    V_p_inv = eye_frac(r)
    exps: list[int] = []

    limit = min(s, r)
    for t in range(limit):
        # Pick entry with minimum p-adic valuation in remaining submatrix
        best_v: int | None = None
        best_pos: tuple[int, int] | None = None
        for i in range(t, s):
            for j in range(t, r):
                val = A[i][j]
                if val != 0:
                    v = vp_frac(val, p)
                    assert v is not None
                    if best_v is None or v < best_v:
                        best_v = v
                        best_pos = (i, j)
        if best_pos is None:
            break

        i0, j0 = best_pos
        if i0 != t:
            A[t], A[i0] = A[i0], A[t]
            U_p[t], U_p[i0] = U_p[i0], U_p[t]
            for row in U_p_inv:
                row[t], row[i0] = row[i0], row[t]
        if j0 != t:
            for row in A:
                row[t], row[j0] = row[j0], row[t]
            for row in V_p:
                row[t], row[j0] = row[j0], row[t]
            V_p_inv[t], V_p_inv[j0] = V_p_inv[j0], V_p_inv[t]

        assert best_v is not None and best_v >= 0
        pe = Fraction(p ** best_v)
        unit = A[t][t] / pe  # unit in Z_(p)^*
        assert vp_frac(unit, p) == 0
        inv_unit = Fraction(1) / unit
        A[t] = [x * inv_unit for x in A[t]]
        U_p[t] = [x * inv_unit for x in U_p[t]]
        for row in U_p_inv:
            row[t] *= unit
        assert A[t][t] == pe

        # Eliminate col t below t (multipliers lie in Z_(p))
        for i in range(t + 1, s):
            if A[i][t] != 0:
                c = A[i][t] / pe
                vc = vp_frac(c, p)
                assert vc is not None and vc >= 0
                for j in range(t, r):
                    A[i][j] -= c * A[t][j]
                for j in range(s):
                    U_p[i][j] -= c * U_p[t][j]
                for row in U_p_inv:
                    row[t] += c * row[i]

        # Eliminate row t right of t (multipliers lie in Z_(p))
        for j in range(t + 1, r):
            if A[t][j] != 0:
                c = A[t][j] / pe
                vc = vp_frac(c, p)
                assert vc is not None and vc >= 0
                A[t][j] = Fraction(0)
                for row in V_p:
                    row[j] -= c * row[t]
                for col in range(r):
                    V_p_inv[t][col] += c * V_p_inv[j][col]

        exps.append(best_v)

    # Verify exact Z_(p)-SNF invariants
    for M in (U_p, U_p_inv, V_p, V_p_inv):
        for row in M:
            for val in row:
                assert val.denominator % p != 0, "Entry outside Z_(p)"
    assert mat_mul_frac(U_p, U_p_inv) == eye_frac(s), "U_p not invertible in Z_(p)"
    assert mat_mul_frac(V_p, V_p_inv) == eye_frac(r), "V_p not invertible in Z_(p)"
    F_frac = [[Fraction(x) for x in row] for row in F]
    D_check = mat_mul_frac(U_p, mat_mul_frac(F_frac, V_p))
    rank = len(exps)
    for i in range(s):
        for j in range(r):
            expected = Fraction(p ** exps[i]) if (i == j and i < rank) else Fraction(0)
            assert D_check[i][j] == expected, "U_p * F * V_p != D_p"
    for i in range(rank - 1):
        assert exps[i] <= exps[i + 1], "Z_(p) exponents not non-decreasing"

    return exps, U_p, V_p, U_p_inv, V_p_inv


# ============================================================================
# 4. Independent saturated kernel H = ker_Z(F) via Rational RREF + Row-HNF (Method 3)
# ============================================================================

def rational_kernel_basis(F: list[list[int]]) -> tuple[int, list[list[int]]]:
    """Compute rank k and an integer (not necessarily saturated) basis of ker_Q(F) via RREF."""
    s = len(F)
    r = len(F[0])
    A = [[Fraction(x) for x in row] for row in F]
    piv_cols: list[int] = []
    row_idx = 0
    for col in range(r):
        if row_idx >= s:
            break
        piv = None
        for i in range(row_idx, s):
            if A[i][col] != 0:
                piv = i
                break
        if piv is None:
            continue
        A[row_idx], A[piv] = A[piv], A[row_idx]
        pv = A[row_idx][col]
        A[row_idx] = [x / pv for x in A[row_idx]]
        for i in range(s):
            if i != row_idx and A[i][col] != 0:
                factor = A[i][col]
                A[i] = [A[i][j] - factor * A[row_idx][j] for j in range(r)]
        piv_cols.append(col)
        row_idx += 1

    piv_set = set(piv_cols)
    free_cols = [c for c in range(r) if c not in piv_set]
    basis: list[list[int]] = []
    for fc in free_cols:
        vec = [Fraction(0)] * r
        vec[fc] = Fraction(1)
        for i, pc in enumerate(piv_cols):
            vec[pc] = -A[i][fc]
        # Clear denominators
        lcm_den = 1
        for x in vec:
            d = x.denominator
            lcm_den = lcm_den // gcd(lcm_den, d) * d
        int_vec = [int(x * lcm_den) for x in vec]
        int_vec = primitivize_Z(int_vec)
        assert all(v == 0 for v in mat_vec_int(F, int_vec))
        basis.append(int_vec)

    return len(piv_cols), basis


def row_hnf_unimodular(M: list[list[int]]) -> tuple[list[list[int]], list[list[int]], list[list[int]]]:
    """Compute W in GL_r(Z) and W_inv such that W * M = [T; 0] with T upper-triangular.

    M has shape r x d of full column rank d (d >= 1).
    """
    r = len(M)
    d = len(M[0])
    A = [row[:] for row in M]
    W = eye_int(r)
    W_inv = eye_int(r)

    def swap_rows(i1: int, i2: int) -> None:
        if i1 == i2:
            return
        A[i1], A[i2] = A[i2], A[i1]
        W[i1], W[i2] = W[i2], W[i1]
        for row in W_inv:
            row[i1], row[i2] = row[i2], row[i1]

    def negate_row(i: int) -> None:
        A[i] = [-x for x in A[i]]
        W[i] = [-x for x in W[i]]
        for row in W_inv:
            row[i] = -row[i]

    def add_row(dst: int, src: int, coeff: int) -> None:
        if coeff == 0:
            return
        for j in range(d):
            A[dst][j] += coeff * A[src][j]
        for j in range(r):
            W[dst][j] += coeff * W[src][j]
        for row in W_inv:
            row[src] -= coeff * row[dst]

    def bezout_rows(t: int, i: int) -> None:
        g, a, b = xgcd(A[t][t], A[i][t])
        alpha = A[t][t] // g
        beta = A[i][t] // g
        for j in range(d):
            x, y = A[t][j], A[i][j]
            A[t][j] = a * x + b * y
            A[i][j] = -beta * x + alpha * y
        for j in range(r):
            x, y = W[t][j], W[i][j]
            W[t][j] = a * x + b * y
            W[i][j] = -beta * x + alpha * y
        for row in W_inv:
            x, y = row[t], row[i]
            row[t] = alpha * x + beta * y
            row[i] = -b * x + a * y

    for c in range(d):
        # Find minimum nonzero |A[i][c]| for i >= c
        best_val: int | None = None
        best_i: int | None = None
        for i in range(c, r):
            val = abs(A[i][c])
            if val > 0 and (best_val is None or val < best_val):
                best_val = val
                best_i = i
        assert best_i is not None, "Input columns not full rank"
        swap_rows(c, best_i)
        while any(A[i][c] != 0 for i in range(c + 1, r)):
            for i in range(c + 1, r):
                if A[i][c] != 0:
                    if A[i][c] % A[c][c] == 0:
                        add_row(i, c, -(A[i][c] // A[c][c]))
                    else:
                        bezout_rows(c, i)
        if A[c][c] < 0:
            negate_row(c)
        # Reduce above diagonal to keep coefficients small
        piv = A[c][c]
        for i in range(c):
            if A[i][c] != 0:
                q = A[i][c] // piv
                add_row(i, c, -q)

    assert mat_mul_int(W, W_inv) == eye_int(r), "W not unimodular in HNF"
    assert mat_mul_int(W, M) == A, "W * M != HNF"
    for i in range(d, r):
        assert all(x == 0 for x in A[i])
    return A, W, W_inv


def saturated_kernel_decomposition(
    F: list[list[int]],
) -> tuple[int, list[list[int]], list[list[int]], list[list[int]], list[list[int]]]:
    """Independently compute saturated H = ker_Z(F) and splitting Z^r = H + C.

    Returns (rank, K, C, P, Q) where:
      - K (r x d): saturated Z-basis of H = ker_Z(F), d = r - rank
      - C (r x rank): complementary basis
      - P (d x r), Q (rank x r): W = [P; Q] = [K | C]^{-1} in GL_r(Z),
        so P K = I_d, Q K = 0, Q C = I_rank, and Q rows form a saturated Z-basis of H^perp.
    """
    r = len(F[0])
    rank, raw_basis = rational_kernel_basis(F)
    d = r - rank
    assert len(raw_basis) == d

    if d == 0:
        K = [[] for _ in range(r)]
        C = eye_int(r)
        P: list[list[int]] = []
        Q = eye_int(r)
        return rank, K, C, P, Q

    M = mat_transpose_int(raw_basis)  # r x d
    _, W, W_inv = row_hnf_unimodular(M)
    K = [row[:d] for row in W_inv]
    C = [row[d:] for row in W_inv]
    P = W[:d]
    Q = W[d:]

    # Independent verification of kernel and saturation properties
    FK = mat_mul_int(F, K)
    assert all(all(x == 0 for x in row) for row in FK), "K not inside ker(F)"
    PK = mat_mul_int(P, K)
    assert PK == eye_int(d), "P * K != I_d (K not saturated!)"
    if rank > 0:
        QK = mat_mul_int(Q, K)
        assert all(all(x == 0 for x in row) for row in QK), "Q * K != 0"
        QC = mat_mul_int(Q, C)
        assert QC == eye_int(rank), "Q * C != I_rank"
        # Since K P + C Q = I_r and F K = 0, F must factor exactly through Q: F = (F C) Q
        assert mat_mul_int(mat_mul_int(F, C), Q) == F, "F != (F C) Q (Q does not span H^perp)"

    return rank, K, C, P, Q


# ============================================================================
# 5. Exact F_p linear algebra for red_p(ker f) vs ker(f mod p)
# ============================================================================

def fp_rref(rows: list[list[int]], p: int) -> tuple[list[list[int]], list[int]]:
    """Exact RREF over F_p. Returns (rref_rows, pivot_cols)."""
    if not rows:
        return [], []
    m = len(rows)
    n = len(rows[0])
    A = [[x % p for x in row] for row in rows]
    piv_cols: list[int] = []
    r_idx = 0
    for col in range(n):
        if r_idx >= m:
            break
        piv = None
        for i in range(r_idx, m):
            if A[i][col] != 0:
                piv = i
                break
        if piv is None:
            continue
        A[r_idx], A[piv] = A[piv], A[r_idx]
        inv_pv = pow(A[r_idx][col], -1, p)
        A[r_idx] = [(x * inv_pv) % p for x in A[r_idx]]
        for i in range(m):
            if i != r_idx and A[i][col] != 0:
                fac = A[i][col]
                A[i] = [(A[i][j] - fac * A[r_idx][j]) % p for j in range(n)]
        piv_cols.append(col)
        r_idx += 1
    return A[:len(piv_cols)], piv_cols


def fp_kernel_basis(F: list[list[int]], p: int) -> list[list[int]]:
    """Exact basis of ker_{F_p}(F mod p) <= F_p^r."""
    r = len(F[0])
    rref_rows, piv_cols = fp_rref(F, p)
    piv_set = set(piv_cols)
    free_cols = [c for c in range(r) if c not in piv_set]
    basis: list[list[int]] = []
    for fc in free_cols:
        vec = [0] * r
        vec[fc] = 1
        for i, pc in enumerate(piv_cols):
            vec[pc] = (-rref_rows[i][fc]) % p
        basis.append(vec)
    return basis


def fp_in_rowspan(basis_rref: list[list[int]], piv_cols: list[int], v: list[int], p: int) -> bool:
    """Test whether (v mod p) lies in the F_p-rowspan of an already RREF-reduced basis."""
    rem = [x % p for x in v]
    for row, pc in zip(basis_rref, piv_cols):
        c = rem[pc]
        if c != 0:
            for j in range(len(rem)):
                rem[j] = (rem[j] - c * row[j]) % p
    return all(x == 0 for x in rem)


def fp_subspace_contained(
    sub_vecs: list[list[int]],
    super_rref: list[list[int]],
    super_pivs: list[int],
    p: int,
) -> bool:
    return all(fp_in_rowspan(super_rref, super_pivs, v, p) for v in sub_vecs)


# ============================================================================
# 6. Precomputed bundle per (F, p) and 4-way + brute-force case checker
# ============================================================================

class MatrixPrimeContext:
    """Holds all independent decompositions for a fixed matrix F and prime p."""

    def __init__(self, F: list[list[int]], p: int):
        self.F = F
        self.p = p
        self.s = len(F)
        self.r = len(F[0])

        # Method 1: Global Z-SNF
        self.D, self.U, self.V, self.U_inv, self.V_inv, self.inv_factors = smith_normal_form_Z(F)
        self.rank = len(self.inv_factors)
        self.nullity = self.r - self.rank
        self.exps_Z = [vp_int(d, p) for d in self.inv_factors]

        # Method 2: Local Z_(p)-SNF
        self.exps_Zp, self.U_p, self.V_p, self.U_p_inv, self.V_p_inv = smith_normal_form_Zp(F, p)
        assert self.exps_Z == self.exps_Zp, "Z-SNF and Z_(p)-SNF invariant exponents disagree"

        # Method 3: Independent saturated kernel via Rational RREF + Row-HNF
        rank_ker, self.K, self.C, self.P, self.Q = saturated_kernel_decomposition(F)
        assert rank_ker == self.rank, "SNF rank and RREF rank disagree"

        # F_p subspaces: red_p(ker f) vs ker(f mod p)
        self.K_cols = [[self.K[i][c] for i in range(self.r)] for c in range(self.nullity)]
        self.red_rref, self.red_pivs = fp_rref(self.K_cols, p)
        self.ker_mod_p_basis = fp_kernel_basis(F, p)
        self.ker_mod_p_rref, self.ker_mod_p_pivs = fp_rref(self.ker_mod_p_basis, p)

        # Fundamental dimension & containment assertions over F_p
        assert len(self.red_pivs) == self.nullity, "Saturated kernel dropped rank mod p!"
        expected_ker_mod_p_dim = self.nullity + sum(1 for e in self.exps_Z if e >= 1)
        assert len(self.ker_mod_p_pivs) == expected_ker_mod_p_dim
        assert fp_subspace_contained(self.K_cols, self.ker_mod_p_rref, self.ker_mod_p_pivs, p)

        # Dual H^perp basis from SNF V_inv (first k rows)
        self.G_perp_snf = self.V_inv[:self.rank]
        if self.rank > 0 and self.nullity > 0:
            GK = mat_mul_int(self.G_perp_snf, self.K)
            assert all(all(x == 0 for x in row) for row in GK), "SNF H^perp does not annihilate HNF ker(F)"

        # Cache for brute-force red_{p^j}(ker f) sets
        self._brute_red_cache: dict[int, set[tuple[int, ...]]] = {}

    def has_strict_mod_p_gap(self) -> bool:
        return len(self.ker_mod_p_pivs) > len(self.red_pivs)

    def get_brute_red_pj(self, j: int) -> set[tuple[int, ...]] | None:
        """Exact finite set red_{p^j}(ker f) <= (Z/p^j Z)^r when p^(j*nullity) <= 512."""
        pj = self.p ** j
        if pj ** self.nullity > 512:
            return None
        if j not in self._brute_red_cache:
            if self.nullity == 0:
                self._brute_red_cache[j] = {tuple([0] * self.r)}
            else:
                pts: set[tuple[int, ...]] = set()
                K = self.K
                r = self.r
                d = self.nullity
                for coeffs in product(range(pj), repeat=d):
                    vec = tuple(
                        sum(K[i][c] * coeffs[c] for c in range(d)) % pj
                        for i in range(r)
                    )
                    pts.add(vec)
                self._brute_red_cache[j] = pts
        return self._brute_red_cache[j]


def verify_case(
    ctx: MatrixPrimeContext,
    z0: list[int],
    j: int,
    stats: dict[str, int],
    *,
    expect_primitive_w: bool = True,
) -> dict[str, object]:
    """Run all independent computations of m on (F, p, z0, j) and assert zero disagreement."""
    F = ctx.F
    p = ctx.p
    r = ctx.r
    s = ctx.s
    k = ctx.rank
    pj = p ** j

    # Preconditions on z0 and f(z0) = p^j * w
    assert j >= 1
    assert vp_vec(z0, p) == 0, "z0 must be primitive in Z_p^r"
    fz0 = mat_vec_int(F, z0)
    assert any(x != 0 for x in fz0), "f(z0) must be nonzero"
    assert all(x % pj == 0 for x in fz0), "p^j must divide f(z0)"
    w = [x // pj for x in fz0]
    w_prim = (vp_vec(w, p) == 0)
    if expect_primitive_w:
        assert w_prim, "w must be primitive in Z_p^s when expect_primitive_w=True"

    # ------------------------------------------------------------------
    # Method 1: Direct Z-SNF computation of m = log_p ord(w mod f(G))
    # ------------------------------------------------------------------
    y_Z = mat_vec_int(ctx.U, w)
    assert all(y_Z[i] == 0 for i in range(k, s)), "w not in (f(G) tensor Q_p) intersect L"
    m_snf_Z = 0
    for i in range(k):
        if y_Z[i] != 0:
            diff = ctx.exps_Z[i] - vp_int(y_Z[i], p)
            if diff > m_snf_Z:
                m_snf_Z = diff
    assert 0 <= m_snf_Z <= j

    # ------------------------------------------------------------------
    # Method 2: Local Z_(p)-SNF + explicit preimage & dual obstruction witnesses
    # ------------------------------------------------------------------
    w_frac = [Fraction(x) for x in w]
    y_Zp = mat_vec_frac(ctx.U_p, w_frac)
    assert all(y_Zp[i] == 0 for i in range(k, s))
    m_snf_Zp = 0
    argmax_i: int | None = None
    for i in range(k):
        if y_Zp[i] != 0:
            vy = vp_frac(y_Zp[i], p)
            assert vy is not None
            diff = ctx.exps_Zp[i] - vy
            if diff > m_snf_Zp:
                m_snf_Zp = diff
                argmax_i = i

    # Construct explicit Z_(p) preimage y_sol with F * y_sol == p^{m_snf_Zp} * w
    pm_Zp = Fraction(p ** m_snf_Zp)
    c_sol = [Fraction(0)] * r
    for i in range(k):
        c_sol[i] = (pm_Zp * y_Zp[i]) / Fraction(p ** ctx.exps_Zp[i])
        vc = vp_frac(c_sol[i], p)
        assert vc is None or vc >= 0
    y_sol = mat_vec_frac(ctx.V_p, c_sol)
    for val in y_sol:
        assert val.denominator % p != 0, "Preimage y_sol outside Z_(p)^r"
    if any(val.denominator != 1 for val in y_sol):
        stats["fractional_Zp_preimages"] += 1
    F_frac = [[Fraction(x) for x in row] for row in F]
    assert mat_vec_frac(F_frac, y_sol) == [pm_Zp * x for x in w_frac], "F * y_sol != p^m * w"

    # If m_snf_Zp > 0, verify explicit integer obstruction functional phi_Z in L*
    if m_snf_Zp > 0:
        assert argmax_i is not None
        e_star = ctx.exps_Zp[argmax_i]
        row_u = ctx.U_p[argmax_i]
        lcm_den = 1
        for x in row_u:
            d = x.denominator
            assert d % p != 0
            lcm_den = lcm_den // gcd(lcm_den, d) * d
        phi_Z = [int(x * lcm_den) for x in row_u]
        pe_star = p ** e_star
        # phi_Z vanishes on f(G) mod p^{e_star}
        for col in range(r):
            dot_col = sum(phi_Z[row_i] * F[row_i][col] for row_i in range(s))
            assert dot_col % pe_star == 0, "Obstruction functional not zero on f(G) mod p^e*"
        # Yet phi_Z(p^{m-1} w) has valuation exactly e* - 1 < e*
        obs_val = sum(phi_Z[row_i] * ((p ** (m_snf_Zp - 1)) * w[row_i]) for row_i in range(s))
        assert obs_val != 0 and vp_int(obs_val, p) == e_star - 1, "Obstruction certificate failed"

    # ------------------------------------------------------------------
    # Method 3: Independent kernel-lift / reduction-of-ker-f characterization
    # ------------------------------------------------------------------
    qz = mat_vec_int(ctx.Q, z0)
    kappa = vp_vec(qz, p)
    assert kappa is not None, "z0 in ker(f) contradicts f(z0) != 0"
    if w_prim:
        assert kappa <= j, "For primitive w, kappa(z0, H) cannot exceed j"
    m_ker = max(0, j - kappa)

    # Construct explicit integer kernel-lift witnesses h in ker_Z(F), y_lift in Z^r
    # satisfying h + p^j * y_lift == p^{m_ker} * z0 and F * y_lift == p^{m_ker} * w
    pm_ker = p ** m_ker
    if ctx.nullity > 0:
        pz = mat_vec_int(ctx.P, z0)
        h_vec = mat_vec_int(ctx.K, [pm_ker * x for x in pz])
    else:
        h_vec = [0] * r
    assert all(x == 0 for x in mat_vec_int(F, h_vec)), "Lift h not in ker_Z(F)"
    scaled_qz = [pm_ker * x for x in qz]
    assert all(x % pj == 0 for x in scaled_qz)
    q_div = [x // pj for x in scaled_qz]
    y_lift = mat_vec_int(ctx.C, q_div)
    assert [h_vec[i] + pj * y_lift[i] for i in range(r)] == [pm_ker * z0[i] for i in range(r)]
    assert mat_vec_int(F, y_lift) == [pm_ker * w[i] for i in range(s)]

    # Lower bound certificate for kernel-lift when m_ker > 0: p^{m-1} z0 not in H + p^j G
    if m_ker > 0:
        prev_qz = [(p ** (m_ker - 1)) * x for x in qz]
        v_prev = vp_vec(prev_qz, p)
        assert v_prev is not None and v_prev < j, "Lower bound on kernel lift failed"

    # Direct F_p subspace checks: red_p(ker f) vs ker(f mod p)
    in_ker_mod_p = fp_in_rowspan(ctx.ker_mod_p_rref, ctx.ker_mod_p_pivs, z0, p)
    assert in_ker_mod_p, "z0 mod p must lie in ker(f mod p) whenever j >= 1"
    in_red_ker_f = fp_in_rowspan(ctx.red_rref, ctx.red_pivs, z0, p)
    assert in_red_ker_f == (kappa >= 1), "red_p(ker f) membership disagrees with kappa >= 1"
    assert (m_ker < j) == in_red_ker_f, "Equivalence (m < j) <=> (z0 mod p in red_p(ker f)) failed"
    if j == 1:
        assert (m_ker == 0) == in_red_ker_f, "j=1 kernel reduction equivalence failed"

    # ------------------------------------------------------------------
    # Method 4: Dual cokernel K' = coker(f*) torsion image
    # ------------------------------------------------------------------
    gz = mat_vec_int(ctx.G_perp_snf, z0)
    kappa_dual = vp_vec(gz, p)
    assert kappa_dual == kappa, "Dual H^perp valuation disagrees with HNF kappa"
    m_dual = max(0, j - kappa_dual)

    # Brute-force finite torsion group enumeration of K'_tors -> R/p^j R (Result.md line 11)
    tors_size = p ** sum(ctx.exps_Z)
    if w_prim and tors_size <= 729:
        mods = [p ** e for e in ctx.exps_Z]
        dots = [x % pj for x in gz]
        img_set: set[int] = set()
        for coeffs in product(*(range(m_i) for m_i in mods)):
            val = sum(a * d for a, d in zip(coeffs, dots)) % pj
            img_set.add(val)
        step = p ** (j - m_dual)
        expected_img = {(step * t) % pj for t in range(p ** m_dual)}
        assert img_set == expected_img, "Direct K'_tors evaluation image disagrees with p^{j-m}R/p^j"
        stats["dual_torsion_bruteforce_checks"] += 1

    # ------------------------------------------------------------------
    # Method 5 (when small): Brute-force subgroup red_{p^j}(ker f) <= (Z/p^j Z)^r
    # ------------------------------------------------------------------
    brute_set = ctx.get_brute_red_pj(j)
    if brute_set is not None:
        m_brute = None
        for b in range(j + 1):
            pb = p ** b
            pt = tuple((pb * c) % pj for c in z0)
            if pt in brute_set:
                m_brute = b
                break
        assert m_brute == m_snf_Z, f"Brute-force red_pj(ker f) m={m_brute} != SNF m={m_snf_Z}"
        stats["brute_red_pj_checks"] += 1

    # ------------------------------------------------------------------
    # Master cross-method equality assertion (ZERO disagreements allowed)
    # ------------------------------------------------------------------
    assert m_snf_Z == m_snf_Zp == m_ker == m_dual, (
        f"DISAGREEMENT: SNF_Z={m_snf_Z}, SNF_Zp={m_snf_Zp}, ker={m_ker}, dual={m_dual}"
    )

    # Record rich diagnostic counters
    m = m_snf_Z
    stats["total_checks"] += 1
    stats[f"prime_p_{p}"] += 1
    if w_prim:
        stats["primitive_w_cases"] += 1
        if not is_diagonal_matrix(F) and (r >= 2 or s >= 2):
            stats["nontrivial_rect_primitive_w"] += 1
    else:
        stats["sublevel_cases"] += 1
    if r < s:
        stats["shape_r_lt_s"] += 1
    elif r == s:
        stats["shape_r_eq_s"] += 1
    else:
        stats["shape_r_gt_s"] += 1
    if not is_diagonal_matrix(F):
        stats["nondiagonal_cases"] += 1
    if k < min(r, s):
        stats["rank_deficient_cases"] += 1
    if any(e >= 1 for e in ctx.exps_Z):
        stats["nontrivial_p_inv_cases"] += 1
    if any(d // (p ** vp_int(d, p)) > 1 for d in ctx.inv_factors):
        stats["coprime_off_p_factor_cases"] += 1
    if j == 1:
        stats["j_eq_1_cases"] += 1
    else:
        stats["j_ge_2_cases"] += 1
    if m == 0:
        stats["m_eq_0_cases"] += 1
    elif m == j:
        stats["m_eq_j_cases"] += 1
    else:
        stats["m_strict_mid_cases"] += 1
    if in_ker_mod_p and not in_red_ker_f:
        stats["in_ker_mod_p_not_red_ker_f"] += 1
        assert m == j and m > 0

    return {
        "m": m,
        "j": j,
        "kappa": kappa,
        "w": w,
        "w_prim": w_prim,
        "in_ker_mod_p": in_ker_mod_p,
        "in_red_ker_f": in_red_ker_f,
        "h": h_vec,
        "y_lift": y_lift,
    }


def check_z0_and_sublevels(
    ctx: MatrixPrimeContext,
    z0: list[int],
    stats: dict[str, int],
    *,
    test_sublevels: bool = True,
) -> dict[str, object] | None:
    """If z0 is primitive over Z_p and f(z0) != 0 with v_p(f(z0)) >= 1, verify j_max and sublevels."""
    if vp_vec(z0, ctx.p) != 0:
        return None
    fz0 = mat_vec_int(ctx.F, z0)
    j_max = vp_vec(fz0, ctx.p)
    if j_max is None or j_max < 1:
        return None
    res_max = verify_case(ctx, z0, j_max, stats, expect_primitive_w=True)
    if test_sublevels and j_max >= 2:
        m_max = int(res_max["m"])  # type: ignore[arg-type]
        for j_sub in range(1, j_max):
            res_sub = verify_case(ctx, z0, j_sub, stats, expect_primitive_w=False)
            assert res_sub["m"] == max(0, m_max - (j_max - j_sub))
    return res_max


# ============================================================================
# 7. Candidate z0 generators (unbiased brute-force + kernel-mod-p + SNF-coord lifts)
# ============================================================================

def candidate_z0s_for_context(ctx: MatrixPrimeContext, max_vectors: int = 8) -> list[list[int]]:
    """Generate distinct primitive z0 vectors with v_p(F z0) >= 1, covering j=1 and j>=2."""
    p = ctx.p
    r = ctx.r
    k = ctx.rank
    seen: set[tuple[int, ...]] = set()
    out: list[list[int]] = []

    def try_add(vec: list[int]) -> None:
        if len(out) >= max_vectors:
            return
        if not any(x != 0 for x in vec):
            return
        v = primitivize_Z(vec)
        if vp_vec(v, p) != 0:
            return
        key = tuple(v)
        if key in seen:
            return
        fz = mat_vec_int(ctx.F, v)
        j_val = vp_vec(fz, p)
        if j_val is not None and j_val >= 1:
            seen.add(key)
            out.append(v)

    # Source 1: Basis vectors and combinations of ker(F mod p) lifted to Z^r
    kb = ctx.ker_mod_p_basis
    for v in kb:
        try_add(v)
    if len(kb) >= 2:
        for i in range(min(len(kb), 3)):
            for j in range(i + 1, min(len(kb), 3)):
                try_add([kb[i][c] + kb[j][c] for c in range(r)])
                try_add([kb[i][c] - kb[j][c] for c in range(r)])

    # Source 2: Constructive lifts z0 = h + p^t * u (hits m=0 and 0 < m < j for j >= 2!)
    if ctx.nullity > 0 and k > 0:
        h0 = [ctx.K[i][0] for i in range(r)]
        # Pick a column of V in the non-kernel part (first k columns of V)
        for col_idx in range(min(k, 2)):
            v_col = [ctx.V[i][col_idx] for i in range(r)]
            e_col = ctx.exps_Z[col_idx]
            # t = 1 gives kappa = 1, j = 1 + e_col, m = e_col!
            try_add([h0[i] + p * v_col[i] for i in range(r)])
            # t = 2 gives kappa = 2, j = 2 + e_col, m = e_col!
            try_add([h0[i] + (p ** 2) * v_col[i] for i in range(r)])
            # Pure non-kernel column when e_col >= 1 gives kappa = 0, j = e_col, m = e_col!
            if e_col >= 1:
                try_add(v_col)
            # Mix two non-kernel columns if available
            if col_idx + 1 < k and ctx.exps_Z[col_idx + 1] >= 1:
                v_col2 = [ctx.V[i][col_idx + 1] for i in range(r)]
                try_add([p * v_col[i] + v_col2[i] for i in range(r)])
    elif k > 0:
        # Injective F (nullity = 0): try columns of V with e_col >= 1, and combinations
        for col_idx in range(k):
            if ctx.exps_Z[col_idx] >= 1:
                try_add([ctx.V[i][col_idx] for i in range(r)])
        if k >= 2 and ctx.exps_Z[k - 1] >= 1:
            v_last = [ctx.V[i][k - 1] for i in range(r)]
            v_first = [ctx.V[i][0] for i in range(r)]
            try_add([p * v_first[i] + v_last[i] for i in range(r)])

    return out


# ============================================================================
# 8. Unimodular matrix generator for structured non-diagonal families
# ============================================================================

def random_unimodular(n: int, rng: random.Random, steps: int = 5) -> list[list[int]]:
    """Build a nontrivial matrix in GL_n(Z) via elementary shears, swaps, and sign flips."""
    M = eye_int(n)
    if n <= 1:
        return M
    for _ in range(steps):
        i, j = rng.sample(range(n), 2)
        c = rng.choice([-2, -1, 1, 2])
        for col in range(n):
            M[i][col] += c * M[j][col]
    if rng.random() < 0.5:
        i = rng.randrange(n)
        M[i] = [-x for x in M[i]]
    return M


# ============================================================================
# 9. Explicit concrete witnesses and mandatory negative controls
# ============================================================================

def run_explicit_witnesses_and_benchmarks(stats: dict[str, int]) -> list[dict[str, object]]:
    """Verify Result.md line 23 family + exhibit concrete witnesses across all regimes."""
    # (a) Result.md line 23 parametric family: f(x, y) = p^j * x + p^a * y, z0 = (1, 0) => m = a
    for p in (2, 3, 5):
        for j in range(1, 6):
            for a in range(j + 1):
                F = [[p ** j, p ** a]]
                ctx = MatrixPrimeContext(F, p)
                res = verify_case(ctx, [1, 0], j, stats, expect_primitive_w=True)
                assert res["m"] == a, f"Result.md family failed: p={p}, j={j}, a={a}, m={res['m']}"

    # (b) Zero-matrix edge cases for SNF and saturated kernel (no valid w, just structural checks)
    for r, s in ((1, 1), (2, 3), (3, 2), (2, 2)):
        F0 = [[0] * r for _ in range(s)]
        ctx0 = MatrixPrimeContext(F0, 2)
        assert ctx0.rank == 0 and ctx0.nullity == r
        assert len(ctx0.red_pivs) == r and len(ctx0.ker_mod_p_pivs) == r

    # (c) Explicit concrete witnesses exhibiting every regime
    witness_specs: list[tuple[str, int, list[list[int]], list[int], int]] = [
        (
            "W1 [r>s, j=1, in ker(f mod p) \\ red_p(ker f) => m=1]",
            2,
            [[2, 2, 4], [0, 1, 2]],
            [1, 0, 0],
            1,
        ),
        (
            "W2 [r=s, j=1, rank-deficient, in ker(f mod p) \\ red_p(ker f) => m=1]",
            3,
            [[3, 3, 6], [6, 6, 12], [0, 1, 2]],
            [1, 0, 0],
            1,
        ),
        (
            "W3 [r<s, j=1, rank-deficient (r=3, s=4, rank=2), in ker(f mod p) \\ red_p(ker f) => m=1]",
            5,
            [[5, 5, 10], [0, 1, 2], [5, 6, 12], [10, 11, 22]],
            [1, 0, 0],
            1,
        ),
        (
            "W4 [r>s, j=1, in red_p(ker f) => m=0]",
            2,
            [[2, 2, 4], [0, 1, 2]],
            [0, 0, 1],
            0,
        ),
        (
            "W5 [r>s, j=3, in red_p(ker f) yet 0 < m < j (m=2, kappa=1)]",
            2,
            [[8, 4, 2], [0, 0, 1]],
            [1, 0, 0],
            2,
        ),
        (
            "W6 [r=s, j=2, injective full-rank, in ker(f mod p) \\ red_p(ker f) => m=j=2]",
            3,
            [[9, 3], [0, 1]],
            [1, 0],
            2,
        ),
        (
            "W7 [r>s, j=2, mixed coprime off-p factors inv=(3, 12) at p=2, in ker(f mod p) \\ red_p(ker f) => m=2]",
            2,
            [[12, 3, 6], [0, 3, 6]],
            [1, 0, 0],
            2,
        ),
        (
            "W8 [r>s, j=3, full kernel lift z0 in H + p^3 G => m=0 despite j=3]",
            5,
            [[125, 1, 0], [0, 2, 1]],
            [1, 0, 0],
            0,
        ),
    ]

    witness_records: list[dict[str, object]] = []
    for label, p, F, z0, expected_m in witness_specs:
        ctx = MatrixPrimeContext(F, p)
        res = check_z0_and_sublevels(ctx, z0, stats, test_sublevels=True)
        assert res is not None
        assert res["m"] == expected_m, f"{label}: expected m={expected_m}, got {res['m']}"
        witness_records.append({
            "label": label,
            "p": p,
            "r": ctx.r,
            "s": ctx.s,
            "rank": ctx.rank,
            "inv_factors_Z": ctx.inv_factors,
            "exps_Zp": ctx.exps_Z,
            "dim_red_ker_f": len(ctx.red_pivs),
            "dim_ker_mod_p": len(ctx.ker_mod_p_pivs),
            "F": F,
            "K_cols": ctx.K_cols,
            "z0": z0,
            "j": res["j"],
            "w": res["w"],
            "m": res["m"],
            "kappa": res["kappa"],
            "in_ker_mod_p": res["in_ker_mod_p"],
            "in_red_ker_f": res["in_red_ker_f"],
            "h": res["h"],
            "y_lift": res["y_lift"],
        })

    return witness_records


def run_negative_controls() -> list[tuple[str, str]]:
    """Deliberately broken checks asserted to raise AssertionError on witnessed matrices."""
    nc_results: list[tuple[str, str]] = []

    # ------------------------------------------------------------------
    # NC1: Substitute ker(f mod p) for red_p(ker f) at j = 1
    # ------------------------------------------------------------------
    F1 = [[2, 2, 4], [0, 1, 2]]
    p1 = 2
    z0_1 = [1, 0, 0]
    ctx1 = MatrixPrimeContext(F1, p1)
    tmp_stats: Counter[str] = Counter()
    res1 = verify_case(ctx1, z0_1, 1, tmp_stats, expect_primitive_w=True)
    assert res1["m"] == 1
    assert res1["in_ker_mod_p"] is True and res1["in_red_ker_f"] is False

    nc1_caught = False
    try:
        # BROKEN CHECK: claims m == 0 iff (z0 mod p) in ker(f mod p)
        assert (res1["m"] == 0) == res1["in_ker_mod_p"]
    except AssertionError:
        nc1_caught = True
    assert nc1_caught, "NC1 FAILED: broken ker(f mod p) check did not raise AssertionError!"
    nc_results.append((
        "NC1 (ker(f mod p) substituted for red_p(ker f) at j=1)",
        f"caught AssertionError on F={F1}, p={p1}, z0={z0_1}: m=1, in_ker_mod_p=True, in_red_ker_f=False",
    ))

    # ------------------------------------------------------------------
    # NC2: Assume red_p(ker f) membership implies m = 0 when j >= 2
    # ------------------------------------------------------------------
    F2 = [[8, 4, 2], [0, 0, 1]]
    p2 = 2
    z0_2 = [1, 0, 0]
    ctx2 = MatrixPrimeContext(F2, p2)
    res2 = verify_case(ctx2, z0_2, 3, tmp_stats, expect_primitive_w=True)
    assert res2["m"] == 2 and res2["kappa"] == 1
    assert res2["in_red_ker_f"] is True

    nc2_caught = False
    try:
        # BROKEN CHECK: claims (z0 mod p) in red_p(ker f) implies m == 0 for j >= 2
        assert (res2["m"] == 0) == res2["in_red_ker_f"]
    except AssertionError:
        nc2_caught = True
    assert nc2_caught, "NC2 FAILED: broken mod-p-only check at j=3 did not raise AssertionError!"
    nc_results.append((
        "NC2 (red_p(ker f) alone assumed to give m=0 at j=3)",
        f"caught AssertionError on F={F2}, p={p2}, z0={z0_2}: j=3, m=2, kappa=1, in_red_ker_f=True",
    ))

    # ------------------------------------------------------------------
    # NC3: Unsaturated integer basis of ker_Q(F) reduced mod p instead of saturated ker_Z(F)
    # ------------------------------------------------------------------
    F3 = [[1, 1, -1]]
    p3 = 2
    z0_3 = [1, 0, -1]  # F3 * z0_3 = [2], j=1, w=[1], f(G)=Z_2 => m=0
    ctx3 = MatrixPrimeContext(F3, p3)
    res3 = verify_case(ctx3, z0_3, 1, tmp_stats, expect_primitive_w=True)
    assert res3["m"] == 0 and res3["in_red_ker_f"] is True

    # Construct a genuinely valid Q-basis of ker_Q(F3) with index 2 inside ker_Z(F3):
    # b1 = (1, -1, 0), b2 = (1, 1, 2); (b1 + b2)/2 = (1, 0, 1) is missing over Z!
    unsat_basis = [[1, -1, 0], [1, 1, 2]]
    assert all(all(x == 0 for x in mat_vec_int(F3, b)) for b in unsat_basis)
    unsat_rref, unsat_pivs = fp_rref(unsat_basis, p3)
    assert len(unsat_pivs) == 1  # rank dropped from 2 to 1 mod 2 due to lack of saturation!
    in_unsat_red = fp_in_rowspan(unsat_rref, unsat_pivs, z0_3, p3)
    assert in_unsat_red is False

    nc3_caught = False
    try:
        # BROKEN CHECK: tests membership in reduction of an unsaturated ker_Q(F) lattice
        assert (res3["m"] == 0) == in_unsat_red
    except AssertionError:
        nc3_caught = True
    assert nc3_caught, "NC3 FAILED: unsaturated kernel basis check did not raise AssertionError!"
    nc_results.append((
        "NC3 (unsaturated Q-basis of ker(f) reduced mod p)",
        f"caught AssertionError on F={F3}, p={p3}, z0={z0_3}: m=0, true in_red_ker_f=True, unsat_red=False",
    ))

    return nc_results


# ============================================================================
# 10. Systematic enumeration families (exhaustive + structured + deterministic random)
# ============================================================================

def run_exhaustive_small_families(stats: dict[str, int]) -> int:
    """Exhaustive small rectangular matrices across r < s, r = s, r > s."""
    matrices_tested = 0

    # Family A1: Exhaustive 1x2 (r=2, s=1) and 2x1 (r=1, s=2) over {-3, ..., 3}
    vals_1d = (-3, -2, -1, 0, 1, 2, 3)
    for a, b in product(vals_1d, repeat=2):
        if a == 0 and b == 0:
            continue
        for F in ([[a, b]], [[a], [b]]):
            for p in (2, 3, 5):
                # Quick skip if F has no mod-p kernel at all (saves wasted context builds)
                if len(F[0]) == 1 and (a % p != 0 or b % p != 0):
                    continue
                ctx = MatrixPrimeContext(F, p)
                matrices_tested += 1
                for z0 in candidate_z0s_for_context(ctx, max_vectors=4):
                    check_z0_and_sublevels(ctx, z0, stats)

    # Family A2: Exhaustive 2x2 (r=2, s=2) over {-2, -1, 0, 1, 2} (624 nonzero matrices)
    # Plus unbiased brute-force search over primitive z0 in {-2..2}^2 for p=2,3,5
    vals_2x2 = (-2, -1, 0, 1, 2)
    brute_z0_r2: list[list[int]] = []
    seen_z2: set[tuple[int, int]] = set()
    for x, y in product((-2, -1, 0, 1, 2), repeat=2):
        if x == 0 and y == 0:
            continue
        v = primitivize_Z([x, y])
        key = (v[0], v[1])
        if key not in seen_z2:
            seen_z2.add(key)
            brute_z0_r2.append(v)

    for a, b, c, d in product(vals_2x2, repeat=4):
        if a == b == c == d == 0:
            continue
        F = [[a, b], [c, d]]
        det = a * d - b * c
        for p in (2, 3, 5):
            # A 2x2 matrix has a primitive z0 with p | F z0 iff p | det(F)
            if det % p != 0:
                continue
            ctx = MatrixPrimeContext(F, p)
            matrices_tested += 1
            # Test both unbiased brute-force primitive z0 and constructive z0
            tested_keys: set[tuple[int, ...]] = set()
            for z0 in brute_z0_r2:
                if check_z0_and_sublevels(ctx, z0, stats) is not None:
                    tested_keys.add(tuple(z0))
                    if len(tested_keys) >= 4:
                        break
            for z0 in candidate_z0s_for_context(ctx, max_vectors=3):
                k_z = tuple(z0)
                if k_z not in tested_keys:
                    check_z0_and_sublevels(ctx, z0, stats)
                    tested_keys.add(k_z)

    # Family A3: Exhaustive 2x3 (r=3, s=2) and 3x2 (r=2, s=3) over {-1, 0, 1, 2}
    # (filtering to matrices with a nontrivial p-divisible column/kernel so every build is productive)
    vals_rect = (-1, 0, 1, 2)
    # 2x3 (r=3, s=2): 4^6 = 4096 matrices; take every 4th deterministically -> 1024 matrices across p=2,3
    idx = 0
    for entries in product(vals_rect, repeat=6):
        idx += 1
        if idx % 4 != 0:
            continue
        if not any(entries):
            continue
        F_wide = [list(entries[:3]), list(entries[3:])]
        for p in (2, 3):
            ctx = MatrixPrimeContext(F_wide, p)
            matrices_tested += 1
            for z0 in candidate_z0s_for_context(ctx, max_vectors=3):
                check_z0_and_sublevels(ctx, z0, stats)

    # 3x2 (r=2, s=3, r < s): all entries in {-2, -1, 0, 1, 2} where dets mod p vanish
    # Exhaustive over {-1, 0, 1, 2} (4096 matrices), filtered to p | all 2x2 minors
    for entries in product(vals_rect, repeat=6):
        if not any(entries):
            continue
        a, b, c, d, e, f_val = entries
        m1 = a * d - b * c
        m2 = a * f_val - b * e
        m3 = c * f_val - d * e
        F_tall = [[a, b], [c, d], [e, f_val]]
        for p in (2, 3, 5):
            if m1 % p != 0 or m2 % p != 0 or m3 % p != 0:
                continue
            ctx = MatrixPrimeContext(F_tall, p)
            matrices_tested += 1
            for z0 in candidate_z0s_for_context(ctx, max_vectors=3):
                check_z0_and_sublevels(ctx, z0, stats)

    return matrices_tested


def run_structured_invariant_factor_family(stats: dict[str, int]) -> int:
    """Constructed dense non-diagonal matrices U0 * D * V0 across all shapes, ranks, and invariant chains."""
    rng = random.Random(20261212)
    matrices_tested = 0

    shapes = [
        # r < s
        (1, 2), (2, 3), (2, 4), (3, 4), (3, 5),
        # r = s
        (1, 1), (2, 2), (3, 3), (4, 4),
        # r > s
        (2, 1), (3, 1), (3, 2), (4, 2), (4, 3), (5, 3),
    ]

    # Off-p coprime multipliers to stress-test Z -> Z_p localization
    coprime_for_p = {2: (1, 3, 5), 3: (1, 2, 5), 5: (1, 2, 3)}

    for p in (2, 3, 5):
        coprimes = coprime_for_p[p]
        for r, s in shapes:
            max_k = min(r, s)
            for k in range(1, max_k + 1):
                # Build diverse valid divisibility chains (d_1 | d_2 | ... | d_k)
                exp_patterns: list[tuple[int, ...]] = []
                if k == 1:
                    exp_patterns = [(0,), (1,), (2,), (3,)]
                elif k == 2:
                    exp_patterns = [(0, 1), (0, 2), (1, 1), (1, 2), (1, 3), (2, 3)]
                elif k == 3:
                    exp_patterns = [(0, 0, 1), (0, 1, 2), (0, 1, 3), (1, 1, 2), (1, 2, 3)]
                else:
                    exp_patterns = [(0, 0, 1, 2), (0, 1, 1, 3), (1, 1, 2, 3)]

                for pat in exp_patterns:
                    # Pick coprime chain c_1 | c_2 | ... | c_k
                    c_base = rng.choice(coprimes)
                    c_extra = rng.choice(coprimes)
                    inv_chain: list[int] = []
                    cur_c = c_base
                    for idx_k, e in enumerate(pat):
                        if idx_k == k - 1:
                            cur_c *= c_extra
                        inv_chain.append(cur_c * (p ** e))

                    D0 = [[0] * r for _ in range(s)]
                    for idx_k, d_val in enumerate(inv_chain):
                        D0[idx_k][idx_k] = d_val

                    U0 = random_unimodular(s, rng, steps=4)
                    V0 = random_unimodular(r, rng, steps=4)
                    F = mat_mul_int(U0, mat_mul_int(D0, V0))

                    ctx = MatrixPrimeContext(F, p)
                    assert ctx.rank == k
                    assert ctx.inv_factors == inv_chain, "SNF failed to recover exact invariant chain!"
                    matrices_tested += 1

                    for z0 in candidate_z0s_for_context(ctx, max_vectors=6):
                        check_z0_and_sublevels(ctx, z0, stats)

    return matrices_tested


def run_seeded_random_rectangular_family(stats: dict[str, int]) -> int:
    """Deterministic seeded pseudo-random full-rank & rank-deficient matrices up to 5x5."""
    rng = random.Random(2026121201)
    matrices_tested = 0

    shapes = [
        (2, 3), (3, 4), (3, 5), (4, 5),  # r < s
        (2, 2), (3, 3), (4, 4),          # r = s
        (3, 2), (4, 2), (4, 3), (5, 3), (5, 4),  # r > s
    ]

    for p in (2, 3, 5):
        for r, s in shapes:
            # 12 general dense matrices + 12 explicitly rank-deficient products A * B
            for trial in range(24):
                if trial < 12:
                    # Scale one row or column by p to enrich nontrivial mod-p kernels
                    F = [[rng.randint(-4, 4) for _ in range(r)] for _ in range(s)]
                    if trial % 2 == 0:
                        row_i = rng.randrange(s)
                        F[row_i] = [p * x for x in F[row_i]]
                    else:
                        col_j = rng.randrange(r)
                        for row_i in range(s):
                            F[row_i][col_j] *= p
                else:
                    # Explicit rank-deficient product A (s x k_eff) * B (k_eff x r)
                    k_eff = rng.randint(1, max(1, min(r, s) - 1))
                    A = [[rng.randint(-3, 3) for _ in range(k_eff)] for _ in range(s)]
                    B = [[rng.randint(-3, 3) for _ in range(r)] for _ in range(k_eff)]
                    if trial % 3 == 0:
                        A[0] = [p * x for x in A[0]]
                    F = mat_mul_int(A, B)

                if not any(any(x != 0 for x in row) for row in F):
                    continue
                ctx = MatrixPrimeContext(F, p)
                matrices_tested += 1
                for z0 in candidate_z0s_for_context(ctx, max_vectors=5):
                    check_z0_and_sublevels(ctx, z0, stats)

    return matrices_tested


# ============================================================================
# 11. Main driver
# ============================================================================

def main() -> None:
    t0 = time.perf_counter()
    stats: Counter[str] = Counter()

    print("=== Smith: Exact Z / Z_p SNF vs Kernel-Lift Enumeration ===")

    # 1. Explicit witnesses & Result.md parametric benchmark
    witnesses = run_explicit_witnesses_and_benchmarks(stats)
    print(f"\n[1] Explicit witnesses & Result.md family passed ({stats['total_checks']} checks):")
    for wrec in witnesses:
        print(
            f"  {wrec['label']}: p={wrec['p']} ({wrec['r']}->{wrec['s']}, rank={wrec['rank']}, "
            f"inv_Z={wrec['inv_factors_Z']}, exps_Zp={wrec['exps_Zp']}, "
            f"dim_red={wrec['dim_red_ker_f']}, dim_ker_mod_p={wrec['dim_ker_mod_p']}) | "
            f"z0={wrec['z0']} j={wrec['j']} w={wrec['w']} => m={wrec['m']} kappa={wrec['kappa']} "
            f"in_ker_mod_p={wrec['in_ker_mod_p']} in_red_ker_f={wrec['in_red_ker_f']} | "
            f"lift h={wrec['h']} y={wrec['y_lift']}"
        )

    # 2. Negative controls
    nc_results = run_negative_controls()
    print(f"\n[2] Negative controls passed ({len(nc_results)}/3 deliberate failures caught):")
    for name, detail in nc_results:
        print(f"  PASS {name}: {detail}")

    # 3. Systematic enumeration families
    m_exh = run_exhaustive_small_families(stats)
    m_str = run_structured_invariant_factor_family(stats)
    m_rnd = run_seeded_random_rectangular_family(stats)
    total_matrices = m_exh + m_str + m_rnd

    elapsed = time.perf_counter() - t0

    # Coverage assertions ensuring all required regimes were thoroughly exercised
    assert stats["primitive_w_cases"] >= 5000, f"Too few primitive-w cases: {stats['primitive_w_cases']}"
    assert stats["nontrivial_rect_primitive_w"] >= 5000
    assert stats["prime_p_2"] >= 1000 and stats["prime_p_3"] >= 1000 and stats["prime_p_5"] >= 1000
    assert stats["shape_r_lt_s"] >= 500
    assert stats["shape_r_eq_s"] >= 500
    assert stats["shape_r_gt_s"] >= 500
    assert stats["nondiagonal_cases"] >= 4000
    assert stats["rank_deficient_cases"] >= 500
    assert stats["nontrivial_p_inv_cases"] >= 1000
    assert stats["coprime_off_p_factor_cases"] >= 500
    assert stats["fractional_Zp_preimages"] >= 100
    assert stats["j_eq_1_cases"] >= 2000
    assert stats["j_ge_2_cases"] >= 1000
    assert stats["m_eq_0_cases"] >= 1000
    assert stats["m_strict_mid_cases"] >= 200
    assert stats["m_eq_j_cases"] >= 1000
    assert stats["in_ker_mod_p_not_red_ker_f"] >= 1000
    assert stats["dual_torsion_bruteforce_checks"] >= 2000
    assert stats["brute_red_pj_checks"] >= 2000
    assert elapsed < 30.0, f"Runtime {elapsed:.2f}s exceeded 30s target"

    print("\n[3] Enumeration summary (ZERO disagreements across all 4+1 independent methods):")
    print(f"  matrices_decomposed         = {total_matrices} (exhaustive={m_exh}, structured={m_str}, random={m_rnd})")
    print(f"  total_checks                = {stats['total_checks']}")
    print(f"  primitive_w_cases           = {stats['primitive_w_cases']} (nontrivial_rect={stats['nontrivial_rect_primitive_w']})")
    print(f"  sublevel_cases              = {stats['sublevel_cases']}")
    print(f"  primes                      = p=2:{stats['prime_p_2']}, p=3:{stats['prime_p_3']}, p=5:{stats['prime_p_5']}")
    print(f"  shapes                      = r<s:{stats['shape_r_lt_s']}, r=s:{stats['shape_r_eq_s']}, r>s:{stats['shape_r_gt_s']}")
    print(f"  nondiagonal_cases           = {stats['nondiagonal_cases']}")
    print(f"  rank_deficient_cases        = {stats['rank_deficient_cases']}")
    print(f"  nontrivial_p_inv_cases      = {stats['nontrivial_p_inv_cases']}")
    print(f"  coprime_off_p_factor_cases  = {stats['coprime_off_p_factor_cases']}")
    print(f"  fractional_Zp_preimages     = {stats['fractional_Zp_preimages']}")
    print(f"  j_regimes                   = j=1:{stats['j_eq_1_cases']}, j>=2:{stats['j_ge_2_cases']}")
    print(f"  m_regimes                   = m=0:{stats['m_eq_0_cases']}, 0<m<j:{stats['m_strict_mid_cases']}, m=j:{stats['m_eq_j_cases']}")
    print(f"  ker_mod_p_minus_red_ker_f   = {stats['in_ker_mod_p_not_red_ker_f']} (all confirmed m=j>0)")
    print(f"  dual_torsion_bruteforce     = {stats['dual_torsion_bruteforce_checks']}")
    print(f"  brute_red_pj_checks         = {stats['brute_red_pj_checks']}")
    print(f"  negative_controls_caught    = {len(nc_results)}")
    print(f"  disagreements               = 0")
    print(f"  elapsed_seconds             = {elapsed:.2f}")
    print("VERDICT: passed")


if __name__ == "__main__":
    main()
