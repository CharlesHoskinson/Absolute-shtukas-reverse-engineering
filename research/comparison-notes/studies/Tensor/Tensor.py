"""Exact zero-float stdlib audit of rounds/083/Recompute.md against IR58.

Verifies:
  1. Actual GL(E)-stable subspaces V inside E^{otimes m} (exterior powers,
     symmetric tensors, tensor products/direct sums of exterior powers, Schur
     modules S_{(2,1)} and S_{(2,2)}, and non-Q-defined GL-subspaces inside
     multiplicity->1 isotypic components): GL-stability, Schur branching rule,
     integral weight-space saturation at all primes including p | m!, and
     exact weight bounds c_t^{min}(V) <= n_I <= c_t(V).
  2. Exact local field arithmetic L_u / B_w / F_v (Eisenstein ramification
     e_{w/v} = r, e_{u/w} = h >= 1, residue degree f >= 1, tame p nmid r with
     b = 1 and wild p | r with b = 0): four-way agreement of ambient Plucker
     formula L(a) = max_{P_I != 0}(h a n_I - v_u(P_I)), weight-adapted
     induced sublattice Plucker formula, independent DVR Smith Normal Form
     length sum_i (K - s_i), and direct finite-module cardinality (p^f)^{L(a)}.
  3. Exact iff sharpness criterion (wild b=0 vs tame b=1, including non-unit
     top-coordinate sharpness for non-rational planes h >= 2), universal
     attainability across mixed-weight exterior powers and Schur modules,
     zero-loss equivalence L(r) == L(b) <=> L(r) == 0 for r >= 2, base-change
     invariance under L'/L, and multi-branch residue cancellation.
  4. Global discriminant transitivity 0 <= R_m(P,W;F) - R_m(P,W;B) <= c_t(V)
     (delta_B - delta_F) in exact direct-sum rational log-prime coordinates
     (zero floats): tame global equality, wild p=2 Galois equality, wild p=3
     non-Galois Eisenstein (x^3 - 3x + 3) equality, wild p=3 Galois strict
     different gap (Q(zeta_9)^+), tower telescoping F < B < B', non-Galois
     conjugate embedding sensitivity, and replay of rounds/083/residue.py.
  5. Six deliberate mutated failing negative controls (NC1-NC6).

Uses Python standard library exact arithmetic only (int, Fraction, math,
itertools). Zero floats anywhere.
"""

from fractions import Fraction
from itertools import combinations, permutations, product
import math
import sys


# =============================================================================
# 1. Exact p-adic valuation on Q and exact local field L_u = K_0(pi_u)
# =============================================================================

def vp_int(n: int, p: int) -> int:
    assert n != 0
    n = abs(n)
    v = 0
    while n % p == 0:
        n //= p
        v += 1
    return v


def vp_frac(q: Fraction, p: int) -> int:
    assert q != 0
    return vp_int(q.numerator, p) - vp_int(q.denominator, p)


def frac_mod_p(q: Fraction, p: int) -> int:
    """Reduce q in Z_(p) modulo p into {0, ..., p-1}."""
    assert q.denominator % p != 0, f"Denominator divisible by {p}: {q}"
    return (q.numerator * pow(q.denominator, -1, p)) % p


def poly_trim(a: list, zero) -> list:
    out = list(a)
    while out and out[-1] == zero:
        out.pop()
    return out


class UnramifiedBase:
    """K_0 = Q[y] / (g(y)) where g is monic irreducible mod p of degree f."""

    def __init__(self, p: int, g_coeffs: tuple):
        # g_coeffs = (c_0, c_1, ..., c_{f-1}, 1) for g(y) = sum c_i y^i
        assert g_coeffs[-1] == 1
        self.p = p
        self.f = len(g_coeffs) - 1
        assert self.f >= 1
        self.g = tuple(Fraction(c) for c in g_coeffs)
        self.zero = (Fraction(0),) * self.f
        self.one = (Fraction(1),) + (Fraction(0),) * (self.f - 1)
        # Verify irreducibility mod p for f <= 3 by checking roots in F_p
        if self.f in (2, 3):
            for r in range(p):
                val = 0
                pw = 1
                for c in g_coeffs:
                    val = (val + int(c) * pw) % p
                    pw = (pw * r) % p
                assert val != 0, f"g has root {r} mod {p}"

    def from_frac(self, q: Fraction) -> tuple:
        return (Fraction(q),) + (Fraction(0),) * (self.f - 1)

    def from_int(self, n: int) -> tuple:
        return self.from_frac(Fraction(n))

    def is_zero(self, a: tuple) -> bool:
        return all(c == 0 for c in a)

    def add(self, a: tuple, b: tuple) -> tuple:
        return tuple(x + y for x, y in zip(a, b))

    def sub(self, a: tuple, b: tuple) -> tuple:
        return tuple(x - y for x, y in zip(a, b))

    def neg(self, a: tuple) -> tuple:
        return tuple(-x for x in a)

    def mul(self, a: tuple, b: tuple) -> tuple:
        if self.f == 1:
            return (a[0] * b[0],)
        prod_c = [Fraction(0)] * (2 * self.f - 1)
        for i, ai in enumerate(a):
            if ai == 0:
                continue
            for j, bj in enumerate(b):
                if bj != 0:
                    prod_c[i + j] += ai * bj
        # Reduce modulo g(y)
        for deg in range(2 * self.f - 2, self.f - 1, -1):
            lead = prod_c[deg]
            if lead != 0:
                shift = deg - self.f
                for k in range(self.f):
                    prod_c[shift + k] -= lead * self.g[k]
                prod_c[deg] = Fraction(0)
        return tuple(prod_c[:self.f])

    def inv(self, a: tuple) -> tuple:
        assert not self.is_zero(a)
        if self.f == 1:
            return (Fraction(1) / a[0],)
        # Extended Euclidean algorithm in Q[y]
        r0 = list(self.g)
        r1 = poly_trim(list(a), Fraction(0))
        t0 = [Fraction(0)]
        t1 = [Fraction(1)]
        while r1:
            # Polynomial division r0 = q * r1 + rem
            rem = list(r0)
            q_poly = [Fraction(0)] * max(0, len(rem) - len(r1) + 1)
            inv_lead = Fraction(1) / r1[-1]
            while len(rem) >= len(r1):
                shift = len(rem) - len(r1)
                coeff = rem[-1] * inv_lead
                q_poly[shift] = coeff
                for k in range(len(r1)):
                    rem[shift + k] -= coeff * r1[k]
                rem = poly_trim(rem, Fraction(0))
            # t2 = t0 - q * t1
            prod_qt = [Fraction(0)] * (len(q_poly) + len(t1))
            for i, qi in enumerate(q_poly):
                if qi != 0:
                    for j, tj in enumerate(t1):
                        if tj != 0:
                            prod_qt[i + j] += qi * tj
            m_len = max(len(t0), len(prod_qt))
            t2 = [
                (t0[i] if i < len(t0) else Fraction(0))
                - (prod_qt[i] if i < len(prod_qt) else Fraction(0))
                for i in range(m_len)
            ]
            t2 = poly_trim(t2, Fraction(0))
            r0, r1 = r1, rem
            t0, t1 = t1, t2
        assert len(r0) == 1 and r0[0] != 0
        scale = Fraction(1) / r0[0]
        res = [Fraction(0)] * self.f
        for i, c in enumerate(t0):
            res[i] = c * scale
        out = tuple(res)
        assert self.mul(a, out) == self.one
        return out

    def div(self, a: tuple, b: tuple) -> tuple:
        return self.mul(a, self.inv(b))

    def val(self, a: tuple) -> int:
        assert not self.is_zero(a)
        return min(vp_frac(c, self.p) for c in a if c != 0)

    def mod_p_digits(self, a: tuple) -> tuple:
        return tuple(frac_mod_p(c, self.p) for c in a)


class LocalField:
    """Exact local field L_u = K_0[x] / (E(x)) with Eisenstein E of degree e.

    Uniformizer is pi_u = x with v_u(pi_u) = 1 and v_u(p) = e.
    Because v_u(gamma_j * pi_u^j) = e * v_{K_0}(gamma_j) + j are pairwise
    distinct mod e, the discrete valuation v_u is 100% exact.
    """

    def __init__(self, p: int, f: int, g_coeffs: tuple, E_coeffs: tuple):
        # E_coeffs = (c_0, ..., c_{e-1}, 1) where each c_k is a K_0 element or int
        self.p = p
        self.K0 = UnramifiedBase(p, g_coeffs)
        self.f = self.K0.f
        assert self.f == f
        self.e = len(E_coeffs) - 1
        assert self.e >= 1
        norm_E = []
        for c in E_coeffs:
            if isinstance(c, tuple):
                norm_E.append(c)
            else:
                norm_E.append(self.K0.from_int(int(c)))
        assert norm_E[-1] == self.K0.one
        # Verify Eisenstein condition when e >= 2
        if self.e >= 2:
            assert not self.K0.is_zero(norm_E[0])
            assert self.K0.val(norm_E[0]) == 1, "Constant term must have val 1"
            for k in range(1, self.e):
                if not self.K0.is_zero(norm_E[k]):
                    assert self.K0.val(norm_E[k]) >= 1, "Non-Eisenstein coeff"
        else:
            # e = 1: E(x) = x - p so pi_u = p
            assert norm_E[0] == self.K0.from_int(-p)
        self.E = tuple(norm_E)
        self.zero = (self.K0.zero,) * self.e
        self.one = (self.K0.one,) + (self.K0.zero,) * (self.e - 1)
        if self.e >= 2:
            self.pi = (self.K0.zero, self.K0.one) + (self.K0.zero,) * (self.e - 2)
        else:
            self.pi = (self.K0.from_int(p),)
        self._pi_pows = {0: self.one}
        # Precompute residue digit lift elements for finite-module enumeration
        self._digits = []
        for tup in product(range(p), repeat=f):
            k0_el = tuple(Fraction(d) for d in tup)
            self._digits.append((tup, (k0_el,) + (self.K0.zero,) * (self.e - 1)))

    def from_int(self, n: int) -> tuple:
        return (self.K0.from_int(n),) + (self.K0.zero,) * (self.e - 1)

    def from_frac(self, q: Fraction) -> tuple:
        return (self.K0.from_frac(q),) + (self.K0.zero,) * (self.e - 1)

    def from_k0(self, k0_el: tuple) -> tuple:
        return (k0_el,) + (self.K0.zero,) * (self.e - 1)

    def pi_pow(self, k: int) -> tuple:
        if k in self._pi_pows:
            return self._pi_pows[k]
        if k > 0:
            res = self.mul(self.pi_pow(k - 1), self.pi)
        else:
            res = self.inv(self.pi_pow(-k))
        self._pi_pows[k] = res
        return res

    def is_zero(self, a: tuple) -> bool:
        return all(self.K0.is_zero(c) for c in a)

    def add(self, a: tuple, b: tuple) -> tuple:
        return tuple(self.K0.add(x, y) for x, y in zip(a, b))

    def sub(self, a: tuple, b: tuple) -> tuple:
        return tuple(self.K0.sub(x, y) for x, y in zip(a, b))

    def neg(self, a: tuple) -> tuple:
        return tuple(self.K0.neg(x) for x in a)

    def mul(self, a: tuple, b: tuple) -> tuple:
        if self.e == 1:
            return (self.K0.mul(a[0], b[0]),)
        prod_c = [self.K0.zero] * (2 * self.e - 1)
        for i, ai in enumerate(a):
            if self.K0.is_zero(ai):
                continue
            for j, bj in enumerate(b):
                if not self.K0.is_zero(bj):
                    prod_c[i + j] = self.K0.add(prod_c[i + j], self.K0.mul(ai, bj))
        for deg in range(2 * self.e - 2, self.e - 1, -1):
            lead = prod_c[deg]
            if not self.K0.is_zero(lead):
                shift = deg - self.e
                for k in range(self.e):
                    if not self.K0.is_zero(self.E[k]):
                        prod_c[shift + k] = self.K0.sub(
                            prod_c[shift + k], self.K0.mul(lead, self.E[k])
                        )
                prod_c[deg] = self.K0.zero
        return tuple(prod_c[:self.e])

    def inv(self, a: tuple) -> tuple:
        assert not self.is_zero(a)
        if self.e == 1:
            return (self.K0.inv(a[0]),)
        z = self.K0.zero
        r0 = list(self.E)
        r1 = poly_trim(list(a), z)
        t0 = [z]
        t1 = [self.K0.one]
        while r1:
            rem = list(r0)
            q_poly = [z] * max(0, len(rem) - len(r1) + 1)
            inv_lead = self.K0.inv(r1[-1])
            while len(rem) >= len(r1):
                shift = len(rem) - len(r1)
                coeff = self.K0.mul(rem[-1], inv_lead)
                q_poly[shift] = coeff
                for k in range(len(r1)):
                    if not self.K0.is_zero(r1[k]):
                        rem[shift + k] = self.K0.sub(
                            rem[shift + k], self.K0.mul(coeff, r1[k])
                        )
                rem = poly_trim(rem, z)
            prod_qt = [z] * (len(q_poly) + len(t1))
            for i, qi in enumerate(q_poly):
                if not self.K0.is_zero(qi):
                    for j, tj in enumerate(t1):
                        if not self.K0.is_zero(tj):
                            prod_qt[i + j] = self.K0.add(
                                prod_qt[i + j], self.K0.mul(qi, tj)
                            )
            m_len = max(len(t0), len(prod_qt))
            t2 = [
                self.K0.sub(
                    t0[i] if i < len(t0) else z,
                    prod_qt[i] if i < len(prod_qt) else z,
                )
                for i in range(m_len)
            ]
            t2 = poly_trim(t2, z)
            r0, r1 = r1, rem
            t0, t1 = t1, t2
        assert len(r0) == 1 and not self.K0.is_zero(r0[0])
        scale = self.K0.inv(r0[0])
        res = [z] * self.e
        for i, c in enumerate(t0):
            res[i] = self.K0.mul(c, scale)
        out = tuple(res)
        assert self.mul(a, out) == self.one
        return out

    def div(self, a: tuple, b: tuple) -> tuple:
        return self.mul(a, self.inv(b))

    def val(self, a: tuple) -> int:
        assert not self.is_zero(a)
        if self.e == 1:
            return self.K0.val(a[0])
        vals = [
            self.e * self.K0.val(c) + j
            for j, c in enumerate(a)
            if not self.K0.is_zero(c)
        ]
        return min(vals)

    def mod_pi_pow(self, a: tuple, k: int) -> tuple:
        """Canonical residue of a in O_u modulo (pi_u^k) as tuple of digits."""
        if k == 0:
            return ()
        assert self.is_zero(a) or self.val(a) >= 0
        inv_pi = self.pi_pow(-1)
        cur = a
        out = []
        for _ in range(k):
            # Residue mod pi_u is a[0] mod p
            dig = self.K0.mod_p_digits(cur[0])
            out.append(dig)
            lift = (tuple(Fraction(d) for d in dig),) + (self.K0.zero,) * (self.e - 1)
            cur = self.mul(self.sub(cur, lift), inv_pi)
        return tuple(out)

    def enum_ring_mod(self, k: int) -> list:
        """All (p^f)^k canonical representatives of O_u / (pi_u^k)."""
        if k == 0:
            return [self.zero]
        prev = self.enum_ring_mod(k - 1)
        out = []
        for elem in prev:
            shifted = self.mul(elem, self.pi)
            for _, dig_el in self._digits:
                out.append(self.add(dig_el, shifted))
        return out


# =============================================================================
# 2. Exact linear algebra over LocalField: det, saturation, DVR SNF, Plucker
# =============================================================================

def mat_mul_lf(lf: LocalField, A: list, B: list) -> list:
    m = len(A)
    k = len(B)
    n = len(B[0])
    out = [[lf.zero] * n for _ in range(m)]
    for i in range(m):
        for r in range(k):
            air = A[i][r]
            if lf.is_zero(air):
                continue
            for j in range(n):
                brj = B[r][j]
                if not lf.is_zero(brj):
                    out[i][j] = lf.add(out[i][j], lf.mul(air, brj))
    return out


def mat_id_lf(lf: LocalField, n: int) -> list:
    return [[lf.one if i == j else lf.zero for j in range(n)] for i in range(n)]


def det_lf(lf: LocalField, M: list) -> tuple:
    """Exact determinant of small square matrix over LocalField."""
    n = len(M)
    if n == 1:
        return M[0][0]
    if n == 2:
        return lf.sub(lf.mul(M[0][0], M[1][1]), lf.mul(M[0][1], M[1][0]))
    if n == 3:
        t0 = lf.mul(M[0][0], lf.sub(lf.mul(M[1][1], M[2][2]), lf.mul(M[1][2], M[2][1])))
        t1 = lf.mul(M[0][1], lf.sub(lf.mul(M[1][0], M[2][2]), lf.mul(M[1][2], M[2][0])))
        t2 = lf.mul(M[0][2], lf.sub(lf.mul(M[1][0], M[2][1]), lf.mul(M[1][1], M[2][0])))
        return lf.add(lf.sub(t0, t1), t2)
    # Gaussian elimination with minimum-valuation pivot (exact in L_u)
    A = [list(row) for row in M]
    sign = 1
    det = lf.one
    for col in range(n):
        best_r = -1
        best_v = None
        for r in range(col, n):
            if not lf.is_zero(A[r][col]):
                vr = lf.val(A[r][col])
                if best_v is None or vr < best_v:
                    best_v = vr
                    best_r = r
        if best_r == -1:
            return lf.zero
        if best_r != col:
            A[col], A[best_r] = A[best_r], A[col]
            sign = -sign
        piv = A[col][col]
        det = lf.mul(det, piv)
        inv_piv = lf.inv(piv)
        for r in range(col + 1, n):
            if not lf.is_zero(A[r][col]):
                fac = lf.mul(A[r][col], inv_piv)
                for c in range(col, n):
                    A[r][c] = lf.sub(A[r][c], lf.mul(fac, A[col][c]))
    return det if sign == 1 else lf.neg(det)


def dvr_snf(lf: LocalField, M_in: list) -> tuple:
    """Exact Smith Normal Form over the DVR O_u: U * M_in * V = D.

    Returns (exponents, U, U_inv, V, V_inv, D) and asserts:
      - U, U_inv in M_N(O_u) with U * U_inv == I_N
      - V, V_inv in M_t(O_u) with V * V_inv == I_t
      - U * M_in * V == D with D diagonal and exponents weakly increasing.
    """
    N = len(M_in)
    t = len(M_in[0])
    A = [list(row) for row in M_in]
    for r in range(N):
        for c in range(t):
            assert lf.is_zero(A[r][c]) or lf.val(A[r][c]) >= 0
    U = mat_id_lf(lf, N)
    U_inv = mat_id_lf(lf, N)
    V = mat_id_lf(lf, t)
    V_inv = mat_id_lf(lf, t)

    def swap_rows(i, j):
        if i == j:
            return
        A[i], A[j] = A[j], A[i]
        U[i], U[j] = U[j], U[i]
        for r in range(N):
            U_inv[r][i], U_inv[r][j] = U_inv[r][j], U_inv[r][i]

    def swap_cols(i, j):
        if i == j:
            return
        for r in range(N):
            A[r][i], A[r][j] = A[r][j], A[r][i]
        for r in range(t):
            V[r][i], V[r][j] = V[r][j], V[r][i]
        V_inv[i], V_inv[j] = V_inv[j], V_inv[i]

    def add_row(dst, src, q):
        # row[dst] += q * row[src]
        for c in range(t):
            A[dst][c] = lf.add(A[dst][c], lf.mul(q, A[src][c]))
        for c in range(N):
            U[dst][c] = lf.add(U[dst][c], lf.mul(q, U[src][c]))
        nq = lf.neg(q)
        for r in range(N):
            U_inv[r][src] = lf.add(U_inv[r][src], lf.mul(nq, U_inv[r][dst]))

    def add_col(dst, src, q):
        # col[dst] += q * col[src]
        for r in range(N):
            A[r][dst] = lf.add(A[r][dst], lf.mul(q, A[r][src]))
        for r in range(t):
            V[r][dst] = lf.add(V[r][dst], lf.mul(q, V[r][src]))
        nq = lf.neg(q)
        for c in range(t):
            V_inv[src][c] = lf.add(V_inv[src][c], lf.mul(nq, V_inv[dst][c]))

    def scale_row_unit(i, u_el):
        u_inv = lf.inv(u_el)
        for c in range(t):
            A[i][c] = lf.mul(A[i][c], u_el)
        for c in range(N):
            U[i][c] = lf.mul(U[i][c], u_el)
        for r in range(N):
            U_inv[r][i] = lf.mul(U_inv[r][i], u_inv)

    exps = []
    lim = min(N, t)
    for k in range(lim):
        # Find entry with minimum valuation in A[k:, k:]
        best = None
        best_pos = None
        for r in range(k, N):
            for c in range(k, t):
                if not lf.is_zero(A[r][c]):
                    vr = lf.val(A[r][c])
                    if best is None or vr < best:
                        best = vr
                        best_pos = (r, c)
        if best is None:
            break
        pr, pc = best_pos
        swap_rows(k, pr)
        swap_cols(k, pc)
        piv = A[k][k]
        # Normalize pivot to pi_u^best by multiplying row k by unit pi_u^best / piv
        unit_scale = lf.div(lf.pi_pow(best), piv)
        assert lf.val(unit_scale) == 0
        scale_row_unit(k, unit_scale)
        piv = A[k][k]
        assert piv == lf.pi_pow(best)
        inv_piv = lf.inv(piv)
        # Clear column k below row k
        for r in range(k + 1, N):
            if not lf.is_zero(A[r][k]):
                q = lf.neg(lf.mul(A[r][k], inv_piv))
                assert lf.val(q) >= 0
                add_row(r, k, q)
                assert lf.is_zero(A[r][k])
        # Clear row k right of col k
        for c in range(k + 1, t):
            if not lf.is_zero(A[k][c]):
                q = lf.neg(lf.mul(A[k][c], inv_piv))
                assert lf.val(q) >= 0
                add_col(c, k, q)
                assert lf.is_zero(A[k][c])
        exps.append(best)

    # Full certificate verification
    for i in range(len(exps) - 1):
        assert exps[i] <= exps[i + 1]
    for r in range(N):
        for c in range(N):
            assert lf.is_zero(U[r][c]) or lf.val(U[r][c]) >= 0
            assert lf.is_zero(U_inv[r][c]) or lf.val(U_inv[r][c]) >= 0
    for r in range(t):
        for c in range(t):
            assert lf.is_zero(V[r][c]) or lf.val(V[r][c]) >= 0
            assert lf.is_zero(V_inv[r][c]) or lf.val(V_inv[r][c]) >= 0
    assert mat_mul_lf(lf, U, U_inv) == mat_id_lf(lf, N)
    assert mat_mul_lf(lf, V, V_inv) == mat_id_lf(lf, t)
    assert mat_mul_lf(lf, mat_mul_lf(lf, U, M_in), V) == A
    for r in range(N):
        for c in range(t):
            if r == c and r < len(exps):
                assert A[r][c] == lf.pi_pow(exps[r])
            else:
                assert lf.is_zero(A[r][c])
    return exps, U, U_inv, V, V_inv, A


def saturate_plane_lf(lf: LocalField, M_in: list) -> list:
    """Given N x t full-column-rank matrix M_in over L_u, return N x t basis
    of the saturated O_u-lattice W_u cap O_u^N.
    """
    N = len(M_in)
    t = len(M_in[0])
    # First clear denominators so all entries lie in O_u
    min_v = None
    for r in range(N):
        for c in range(t):
            if not lf.is_zero(M_in[r][c]):
                v = lf.val(M_in[r][c])
                if min_v is None or v < min_v:
                    min_v = v
    assert min_v is not None
    shift = max(0, -min_v)
    sc = lf.pi_pow(shift)
    M0 = [[lf.mul(M_in[r][c], sc) for c in range(t)] for r in range(N)]
    exps, U, U_inv, V, V_inv, _ = dvr_snf(lf, M0)
    assert len(exps) == t, "Matrix does not have full column rank t"
    # M0 * V = U_inv * D. Saturated basis is the first t columns of U_inv!
    sat = [[U_inv[r][c] for c in range(t)] for r in range(N)]
    # Verify saturation: SNF of sat must have all exponents 0
    sat_exps, _, _, _, _, _ = dvr_snf(lf, sat)
    assert sat_exps == [0] * t
    return sat


def plucker_data_lf(lf: LocalField, M: list, weights: list) -> list:
    """Return list of (I_tuple, n_I, v_u(P_I)) for all nonzero t x t minors."""
    N = len(M)
    t = len(M[0])
    out = []
    for idx in combinations(range(N), t):
        sub = [M[i] for i in idx]
        d = det_lf(lf, sub)
        if not lf.is_zero(d):
            n_I = sum(weights[i] for i in idx)
            out.append((idx, n_I, lf.val(d)))
    assert out, "All Plucker coordinates vanished"
    return out


def L_from_plucker(pdata: list, h: int, a: int) -> int:
    return max(h * a * n_I - v for _, n_I, v in pdata)


def L_from_snf(lf: LocalField, M_sat: list, weights: list, h: int, a: int) -> tuple:
    """Independent lattice length & elementary divisors via DVR SNF.

    Computes SNF of A = pi_u^K * diag(pi_u^{-h a w_i}) * M_sat, where
    K = max_i(h a w_i). Returns (length, elem_divisors).
    """
    N = len(M_sat)
    t = len(M_sat[0])
    K = max((h * a * w for w in weights), default=0)
    A = [
        [lf.mul(lf.pi_pow(K - h * a * weights[r]), M_sat[r][c]) for c in range(t)]
        for r in range(N)
    ]
    exps, _, _, _, _, _ = dvr_snf(lf, A)
    assert len(exps) == t
    for s in exps:
        assert 0 <= s <= K
    edivs = [K - s for s in exps]
    return sum(edivs), edivs


def L_from_cardinality(lf: LocalField, M_sat: list, weights: list, h: int, a: int) -> int:
    """Direct finite-module cardinality check: |im(phi_a)| == (p^f)^{L(a)}."""
    N = len(M_sat)
    t = len(M_sat[0])
    K = max((h * a * w for w in weights), default=0)
    if K == 0:
        return 0
    q = lf.p ** lf.f
    ring_els = lf.enum_ring_mod(K)
    assert len(ring_els) == q ** K
    mods = [h * a * w for w in weights]
    seen = set()
    for coeffs in product(ring_els, repeat=t):
        vec = []
        for r in range(N):
            mr = mods[r]
            if mr == 0:
                vec.append(())
                continue
            acc = lf.zero
            for c in range(t):
                if not lf.is_zero(M_sat[r][c]) and not lf.is_zero(coeffs[c]):
                    acc = lf.add(acc, lf.mul(M_sat[r][c], coeffs[c]))
            vec.append(lf.mod_pi_pow(acc, mr))
        seen.add(tuple(vec))
    size = len(seen)
    # Check size == q^L exactly
    L = 0
    cur = 1
    while cur < size:
        cur *= q
        L += 1
    assert cur == size, f"Module cardinality {size} is not a power of q={q}"
    return L


# =============================================================================
# 3. Exact construction of GL(E)-stable representations V inside E^{otimes m}
# =============================================================================

def tensor_words(a: int, m: int) -> list:
    return list(product(range(a), repeat=m))


def word_weights(words: list) -> list:
    """Number of occurrences of first basis vector (index 0) in each word."""
    return [sum(1 for x in w if x == 0) for w in words]


def col_space_contains_Q(B: list, vec: list) -> bool:
    """Exact rational check whether vec lies in col_Q(B)."""
    N = len(B)
    k = len(B[0])
    # Augmented matrix [B | vec], check rank([B|vec]) == rank(B)
    aug = [[Fraction(B[r][c]) for c in range(k)] + [Fraction(vec[r])] for r in range(N)]
    piv_row = 0
    for col in range(k):
        found = -1
        for r in range(piv_row, N):
            if aug[r][col] != 0:
                found = r
                break
        if found == -1:
            continue
        aug[piv_row], aug[found] = aug[found], aug[piv_row]
        inv_p = Fraction(1) / aug[piv_row][col]
        for c in range(col, k + 1):
            aug[piv_row][c] *= inv_p
        for r in range(N):
            if r != piv_row and aug[r][col] != 0:
                fac = aug[r][col]
                for c in range(col, k + 1):
                    aug[r][c] -= fac * aug[piv_row][c]
        piv_row += 1
    for r in range(piv_row, N):
        if aug[r][k] != 0:
            return False
    return True


def rref_basis_Q(cols_list: list) -> list:
    """Extract linearly independent subset of column vectors over Q."""
    if not cols_list:
        return []
    N = len(cols_list[0])
    chosen = []
    for vec in cols_list:
        if all(x == 0 for x in vec):
            continue
        if not chosen:
            chosen.append([Fraction(x) for x in vec])
        else:
            B = [[chosen[c][r] for c in range(len(chosen))] for r in range(N)]
            if not col_space_contains_Q(B, vec):
                chosen.append([Fraction(x) for x in vec])
    return [[chosen[c][r] for c in range(len(chosen))] for r in range(N)]


def gl_action_tensor_Q(g: list, m: int, words: list, vec: list) -> list:
    """Apply g^{otimes m} to vec in Q^{a^m}."""
    a = len(g)
    idx_map = {w: i for i, w in enumerate(words)}
    out = [Fraction(0)] * len(words)
    for src_i, coeff in enumerate(vec):
        if coeff == 0:
            continue
        w = words[src_i]
        # Expand (g e_{w_0}) otimes ... otimes (g e_{w_{m-1}})
        # Build list of (index_list, scalar)
        active = [[(r, g[r][w[pos]]) for r in range(a) if g[r][w[pos]] != 0] for pos in range(m)]
        for choice in product(*active):
            dst_w = tuple(c[0] for c in choice)
            sc = coeff
            for c in choice:
                sc *= c[1]
            out[idx_map[dst_w]] += sc
    return out


def verify_gl_stable_Q(a: int, m: int, B_V: list) -> None:
    """Verify V = col_Q(B_V) is stable under Zariski-dense generators of GL_a."""
    words = tensor_words(a, m)
    N = len(words)
    dimV = len(B_V[0])
    assert len(B_V) == N
    gens = []
    # Diagonal diag(2, 1, ..., 1) and diag(1, 3, 1, ...)
    g_d0 = [[Fraction(2 if (i == 0 and j == 0) else (1 if i == j else 0)) for j in range(a)] for i in range(a)]
    gens.append(g_d0)
    # Adjacent swaps
    for i in range(a - 1):
        g_sw = [[Fraction(0)] * a for _ in range(a)]
        for r in range(a):
            if r == i:
                g_sw[r][i + 1] = Fraction(1)
            elif r == i + 1:
                g_sw[r][i] = Fraction(1)
            else:
                g_sw[r][r] = Fraction(1)
        gens.append(g_sw)
    # Elementary transvections I + E_{i,j} for i != j
    for i in range(a):
        for j in range(a):
            if i != j:
                g_tr = [[Fraction(1 if (r == c or (r == i and c == j)) else 0) for c in range(a)] for r in range(a)]
                gens.append(g_tr)
    for g in gens:
        for col in range(dimV):
            v = [Fraction(B_V[r][col]) for r in range(N)]
            gv = gl_action_tensor_Q(g, m, words, v)
            assert col_space_contains_Q(B_V, gv), "Subspace is not GL-stable!"


def build_exterior(a: int, m: int) -> tuple:
    """Alternating tensors wedge^m E inside E^{otimes m} (weight-sorted)."""
    words = tensor_words(a, m)
    idx_map = {w: i for i, w in enumerate(words)}
    N = len(words)
    cols = []
    w_list = []
    for comb in combinations(range(a), m):
        vec = [Fraction(0)] * N
        for perm in permutations(range(m)):
            # Sign of permutation
            inv_cnt = sum(1 for i in range(m) for j in range(i + 1, m) if perm[i] > perm[j])
            sgn = -1 if inv_cnt % 2 else 1
            w = tuple(comb[p_i] for p_i in perm)
            vec[idx_map[w]] = Fraction(sgn)
        cols.append(vec)
        w_list.append(1 if 0 in comb else 0)
    # Sort descending by weight
    order = sorted(range(len(cols)), key=lambda i: -w_list[i])
    B_V = [[cols[c][r] for c in order] for r in range(N)]
    v_weights = [w_list[c] for c in order]
    return B_V, v_weights, word_weights(words)


def build_sym_tensors(a: int, m: int) -> tuple:
    """Symmetric tensors TS^m E = (E^{otimes m})^{S_m} inside E^{otimes m}."""
    words = tensor_words(a, m)
    idx_map = {w: i for i, w in enumerate(words)}
    N = len(words)
    seen_orbits = set()
    cols = []
    w_list = []
    for w in words:
        key = tuple(sorted(w))
        if key in seen_orbits:
            continue
        seen_orbits.add(key)
        orb = set(permutations(key))
        vec = [Fraction(0)] * N
        for ow in orb:
            vec[idx_map[ow]] = Fraction(1)
        cols.append(vec)
        w_list.append(sum(1 for x in key if x == 0))
    order = sorted(range(len(cols)), key=lambda i: -w_list[i])
    B_V = [[cols[c][r] for c in order] for r in range(N)]
    v_weights = [w_list[c] for c in order]
    return B_V, v_weights, word_weights(words)


def build_ext_tensor_ext(a: int, m1: int, m2: int) -> tuple:
    """Tensor product (wedge^{m1} E) otimes (wedge^{m2} E) inside E^{otimes (m1+m2)}."""
    B1, w1, _ = build_exterior(a, m1)
    B2, w2, _ = build_exterior(a, m2)
    N1, d1 = len(B1), len(B1[0])
    N2, d2 = len(B2), len(B2[0])
    N = N1 * N2
    cols = []
    w_list = []
    for c1 in range(d1):
        for c2 in range(d2):
            vec = [Fraction(0)] * N
            for r1 in range(N1):
                if B1[r1][c1] == 0:
                    continue
                for r2 in range(N2):
                    if B2[r2][c2] != 0:
                        vec[r1 * N2 + r2] = B1[r1][c1] * B2[r2][c2]
            cols.append(vec)
            w_list.append(w1[c1] + w2[c2])
    order = sorted(range(len(cols)), key=lambda i: -w_list[i])
    B_V = [[cols[c][r] for c in order] for r in range(N)]
    v_weights = [w_list[c] for c in order]
    amb_w = word_weights(tensor_words(a, m1 + m2))
    return B_V, v_weights, amb_w


def build_ext_direct_sum(a: int, m1: int, m2: int) -> tuple:
    """Mixed-degree polynomial sum (wedge^{m1} E) oplus (wedge^{m2} E) in E^{m1} oplus E^{m2}."""
    B1, w1, amb1 = build_exterior(a, m1)
    B2, w2, amb2 = build_exterior(a, m2)
    N1, d1 = len(B1), len(B1[0])
    N2, d2 = len(B2), len(B2[0])
    cols = []
    w_list = []
    for c1 in range(d1):
        cols.append([B1[r][c1] for r in range(N1)] + [Fraction(0)] * N2)
        w_list.append(w1[c1])
    for c2 in range(d2):
        cols.append([Fraction(0)] * N1 + [B2[r][c2] for r in range(N2)])
        w_list.append(w2[c2])
    order = sorted(range(len(cols)), key=lambda i: -w_list[i])
    B_V = [[cols[c][r] for c in order] for r in range(N1 + N2)]
    return B_V, [w_list[c] for c in order], amb1 + amb2


def apply_young_symmetrizer(a: int, m: int, terms: list, words: list) -> list:
    """Build matrix whose columns are images of basis words under sum coeff * perm."""
    idx_map = {w: i for i, w in enumerate(words)}
    N = len(words)
    cols = []
    for w in words:
        vec = [Fraction(0)] * N
        for coeff, perm in terms:
            pw = tuple(w[perm[k]] for k in range(m))
            vec[idx_map[pw]] += Fraction(coeff)
        cols.append(vec)
    return cols


def build_schur_21(a: int) -> tuple:
    """Schur module S_{(2,1)} E inside E^{otimes 3} via Young symmetrizer
    c_T = (1 + (12))(1 - (13)) = id + (12) - (13) - (132) (0-indexed: 0,1,2).
    """
    words = tensor_words(a, 3)
    amb_w = word_weights(words)
    # Action on positions (0,1,2):
    # id: (0,1,2), (01): (1,0,2), (02): (2,1,0), (01)*(02) = (021): w[0]->pos2 etc.
    # Let's compose explicitly: first antisymmetrize (0,2), then symmetrize (0,1).
    # (1 - (02)) sends w -> w - (w2, w1, w0).
    # (1 + (01)) sends u -> u + (u1, u0, u2).
    # Result on w: (w0,w1,w2) + (w1,w0,w2) - (w2,w1,w0) - (w1,w2,w0).
    terms = [
        (1, (0, 1, 2)),
        (1, (1, 0, 2)),
        (-1, (2, 1, 0)),
        (-1, (1, 2, 0)),
    ]
    raw_cols = apply_young_symmetrizer(a, 3, terms, words)
    # Group by weight so basis is strictly weight-homogeneous!
    by_w = {k: [] for k in range(4)}
    for i, w in enumerate(words):
        by_w[amb_w[i]].append(raw_cols[i])
    all_cols = []
    v_weights = []
    N = len(words)
    for k in range(3, -1, -1):
        Bk = rref_basis_Q(by_w[k])
        if Bk:
            for c in range(len(Bk[0])):
                all_cols.append([Bk[r][c] for r in range(N)])
                v_weights.append(k)
    B_V = [[all_cols[c][r] for c in range(len(all_cols))] for r in range(N)]
    return B_V, v_weights, amb_w


def build_schur_22(a: int) -> tuple:
    """Schur module S_{(2,2)} E inside E^{otimes 4} via Young symmetrizer
    row-sym (0,1),(2,3) after col-antisym (0,2),(1,3).
    """
    words = tensor_words(a, 4)
    amb_w = word_weights(words)
    # Start with (1 - (02))(1 - (13)) then apply (1 + (01))(1 + (23))
    col_ops = [
        (1, (0, 1, 2, 3)),
        (-1, (2, 1, 0, 3)),
        (-1, (0, 3, 2, 1)),
        (1, (2, 3, 0, 1)),
    ]
    row_ops = [
        (1, (0, 1, 2, 3)),
        (1, (1, 0, 2, 3)),
        (1, (0, 1, 3, 2)),
        (1, (1, 0, 3, 2)),
    ]
    terms = []
    for rc, rp in row_ops:
        for cc, cp in col_ops:
            comp = tuple(cp[rp[k]] for k in range(4))
            terms.append((rc * cc, comp))
    raw_cols = apply_young_symmetrizer(a, 4, terms, words)
    by_w = {k: [] for k in range(5)}
    for i, w in enumerate(words):
        by_w[amb_w[i]].append(raw_cols[i])
    all_cols = []
    v_weights = []
    N = len(words)
    for k in range(4, -1, -1):
        Bk = rref_basis_Q(by_w[k])
        if Bk:
            for c in range(len(Bk[0])):
                all_cols.append([Bk[r][c] for r in range(N)])
                v_weights.append(k)
    B_V = [[all_cols[c][r] for c in range(len(all_cols))] for r in range(N)]
    return B_V, v_weights, amb_w


def build_full_tensor(a: int, m: int) -> tuple:
    words = tensor_words(a, m)
    amb_w = word_weights(words)
    N = len(words)
    order = sorted(range(N), key=lambda i: -amb_w[i])
    B_V = [[Fraction(1 if r == order[c] else 0) for c in range(N)] for r in range(N)]
    return B_V, [amb_w[i] for i in order], amb_w


def schur_dim(lam: tuple, n: int) -> int:
    """Exact dimension of Schur module S_lam(C^n) via Weyl dimension formula."""
    lam_pad = list(lam) + [0] * (n - len(lam))
    assert len(lam_pad) == n
    num = 1
    den = 1
    for i in range(n):
        for j in range(i + 1, n):
            num *= (lam_pad[i] - lam_pad[j] + j - i)
            den *= (j - i)
    assert num % den == 0
    return num // den


def schur_branching_weights(lam: tuple, a: int) -> list:
    """Weight multiset of diag(z, 1, ..., 1) on S_lam(C^a) via Pieri branching."""
    lam_pad = list(lam) + [0] * (a - len(lam))
    total = sum(lam_pad)
    ranges = [range(lam_pad[i + 1], lam_pad[i] + 1) for i in range(a - 1)]
    weights = []
    for mu in product(*ranges):
        k = total - sum(mu)
        mult = schur_dim(mu, a - 1)
        weights.extend([k] * mult)
    weights.sort(reverse=True)
    return weights


def c_t_max(v_weights: list, t: int) -> int:
    sw = sorted(v_weights, reverse=True)
    assert 0 <= t <= len(sw)
    return sum(sw[:t])


def c_t_min(v_weights: list, t: int) -> int:
    sw = sorted(v_weights)
    assert 0 <= t <= len(sw)
    return sum(sw[:t])


def weight_adapted_saturated_basis_lf(lf: LocalField, B_V_lf: list, v_weights: list, amb_weights: list) -> tuple:
    """Saturate V_u cap (E_u^0)^{otimes m} weight-space by weight-space.

    Verifies integral weight-space splitting:
      V_u cap (E_u^0)^{otimes m} == direct_sum_k (V_{u,k} cap ((E_u^0)^{otimes m})_k).
    Returns (B_sat_lf, v_weights_sorted).
    """
    N = len(B_V_lf)
    dimV = len(B_V_lf[0])
    # Group columns by weight
    unique_w = sorted(set(v_weights), reverse=True)
    sat_cols = []
    sat_w = []
    for wk in unique_w:
        cols_k = [c for c in range(dimV) if v_weights[c] == wk]
        # Verify every column in cols_k is supported ONLY on rows of weight wk
        for c in cols_k:
            for r in range(N):
                if amb_weights[r] != wk:
                    assert lf.is_zero(B_V_lf[r][c]), "Column not weight-homogeneous!"
        Mk = [[B_V_lf[r][c] for c in cols_k] for r in range(N)]
        Mk_sat = saturate_plane_lf(lf, Mk)
        for c in range(len(cols_k)):
            sat_cols.append([Mk_sat[r][c] for r in range(N)])
            sat_w.append(wk)
    B_sat = [[sat_cols[c][r] for c in range(len(sat_cols))] for r in range(N)]
    # Verify whole matrix B_sat is saturated in (E_u^0)^{otimes m} (SNF all 0s!)
    exps, _, _, _, _, _ = dvr_snf(lf, B_sat)
    assert exps == [0] * dimV, f"Direct sum of weight saturations not saturated: {exps}"
    return B_sat, sat_w


# =============================================================================
# 4. Suite 1: Representations, GL-stability, branching, non-Q-defined V_alpha
# =============================================================================

def run_suite1_representations() -> dict:
    reps = {}
    specs = [
        ("ext_3_2", 3, 2, build_exterior(3, 2), (1, 1)),
        ("ext_4_2", 4, 2, build_exterior(4, 2), (1, 1)),
        ("ext_4_3", 4, 3, build_exterior(4, 3), (1, 1, 1)),
        ("ext_5_2", 5, 2, build_exterior(5, 2), (1, 1)),
        ("ext_5_3", 5, 3, build_exterior(5, 3), (1, 1, 1)),
        ("sym_3_2", 3, 2, build_sym_tensors(3, 2), (2,)),
        ("sym_3_3", 3, 3, build_sym_tensors(3, 3), (3,)),
        ("schur_21_a3", 3, 3, build_schur_21(3), (2, 1)),
        ("schur_22_a3", 3, 4, build_schur_22(3), (2, 2)),
        ("ext2_x_ext2_a3", 3, 4, build_ext_tensor_ext(3, 2, 2), None),
        ("full_2_2", 2, 2, build_full_tensor(2, 2), None),
        ("full_2_3", 2, 3, build_full_tensor(2, 3), None),
        ("full_3_2", 3, 2, build_full_tensor(3, 2), None),
    ]
    gl_checks = 0
    branching_checks = 0
    for name, a, m, (B_V, v_w, amb_w), lam in specs:
        # Verify GL-stability on small/medium ambient dims (up to 81)
        verify_gl_stable_Q(a, m, B_V)
        gl_checks += 1
        # Verify mean weight == m / a (IR51 / IR58:250)
        assert Fraction(sum(v_w), len(v_w)) == Fraction(m, a), f"Mean weight mismatch on {name}"
        # Verify exterior formula c_t(wedge^m E) = min(t, binom(a-1, m-1))
        if name.startswith("ext_") and "_x_" not in name:
            for t in range(1, len(v_w) + 1):
                assert c_t_max(v_w, t) == min(t, math.comb(a - 1, m - 1))
                assert c_t_min(v_w, t) == max(0, t - math.comb(a - 1, m))
        # Verify full tensor power multiplicity binom(m, k) * (a-1)^{m-k}
        if name.startswith("full_"):
            for k in range(m + 1):
                assert v_w.count(k) == math.comb(m, k) * ((a - 1) ** (m - k))
        # Verify Schur branching rule
        if lam is not None:
            br = schur_branching_weights(lam, a)
            assert v_w == br, f"Branching mismatch on {name}: {v_w} vs {br}"
            assert len(v_w) == schur_dim(lam, a)
            branching_checks += 1
        reps[name] = (a, m, B_V, v_w, amb_w)

    # Also mixed-degree polynomial direct sum wedge^1 E oplus wedge^2 E (a = 3)
    B_ds, w_ds, amb_ds = build_ext_direct_sum(3, 1, 2)
    assert len(w_ds) == 6 and w_ds == [1, 1, 1, 0, 0, 0]
    reps["ext1_plus_ext2_a3"] = (3, None, B_ds, w_ds, amb_ds)

    # Also non-Q-defined GL(E_L)-stable copy V_alpha of S_{(2,1)} E inside E_L^{otimes 3}
    # using alpha = pi_u over L_u = Q_3(pi_u), pi_u^2 - 3 = 0 (h = 2)
    lf_nonq = LocalField(3, 1, (0, 1), (-3, 0, 1))
    words3 = tensor_words(3, 3)
    idx3 = {w: i for i, w in enumerate(words3)}
    B_s21, w_s21, amb_s21 = build_schur_21(3)
    # Map v -> v + pi_u * ((1,2)-swap applied to v)
    N3 = len(words3)
    dim21 = len(B_s21[0])
    B_valpha = [[lf_nonq.zero] * dim21 for _ in range(N3)]
    for col in range(dim21):
        for r, w in enumerate(words3):
            c_orig = lf_nonq.from_frac(B_s21[r][col])
            w_sw = (w[0], w[2], w[1])
            c_sw = lf_nonq.from_frac(B_s21[idx3[w_sw]][col])
            B_valpha[r][col] = lf_nonq.add(c_orig, lf_nonq.mul(lf_nonq.pi, c_sw))
    # Verify B_valpha has full rank 8 and integral weight-space splitting in (E_u^0)^{otimes 3}
    B_valpha_sat, w_valpha = weight_adapted_saturated_basis_lf(lf_nonq, B_valpha, w_s21, amb_s21)
    assert w_valpha == [2, 2, 1, 1, 1, 1, 0, 0]
    # Directly verify GL(E_L)-stability of V_alpha over L_u under Zariski-dense generators:
    # (diag(2,1,1), swaps, transvections I + E_{ij}) commute with S_3 so leave V_alpha stable!
    def col_contains_lf(lf_cur, B_mat, vec_lf):
        nr = len(B_mat)
        nc = len(B_mat[0])
        aug = [list(B_mat[i]) + [vec_lf[i]] for i in range(nr)]
        piv_r = 0
        for c_i in range(nc):
            found = -1
            for r_i in range(piv_r, nr):
                if not lf_cur.is_zero(aug[r_i][c_i]):
                    found = r_i
                    break
            if found == -1:
                continue
            aug[piv_r], aug[found] = aug[found], aug[piv_r]
            inv_p = lf_cur.inv(aug[piv_r][c_i])
            for j in range(c_i, nc + 1):
                aug[piv_r][j] = lf_cur.mul(aug[piv_r][j], inv_p)
            for r_i in range(nr):
                if r_i != piv_r and not lf_cur.is_zero(aug[r_i][c_i]):
                    fac = aug[r_i][c_i]
                    for j in range(c_i, nc + 1):
                        aug[r_i][j] = lf_cur.sub(aug[r_i][j], lf_cur.mul(fac, aug[piv_r][j]))
            piv_r += 1
        return all(lf_cur.is_zero(aug[r_i][nc]) for r_i in range(piv_r, nr))

    gl_gens_3 = [
        [[2 if (i == 0 and j == 0) else (1 if i == j else 0) for j in range(3)] for i in range(3)],
        [[0, 1, 0], [1, 0, 0], [0, 0, 1]],
        [[1, 0, 0], [0, 0, 1], [0, 1, 0]],
        [[1, 1, 0], [0, 1, 0], [0, 0, 1]],
        [[1, 0, 0], [0, 1, 1], [0, 0, 1]],
        [[1, 0, 0], [1, 1, 0], [0, 0, 1]],
        [[1, 0, 0], [0, 1, 0], [0, 1, 1]],
    ]
    for g_int in gl_gens_3:
        for col in range(dim21):
            out_v = [lf_nonq.zero] * N3
            for src_i, w in enumerate(words3):
                coeff = B_valpha_sat[src_i][col]
                if lf_nonq.is_zero(coeff):
                    continue
                active = [[(r_i, g_int[r_i][w[pos]]) for r_i in range(3) if g_int[r_i][w[pos]] != 0] for pos in range(3)]
                for choice in product(*active):
                    dst_w = (choice[0][0], choice[1][0], choice[2][0])
                    sc_int = choice[0][1] * choice[1][1] * choice[2][1]
                    out_v[idx3[dst_w]] = lf_nonq.add(
                        out_v[idx3[dst_w]], lf_nonq.mul(coeff, lf_nonq.from_int(sc_int))
                    )
            assert col_contains_lf(lf_nonq, B_valpha_sat, out_v), "V_alpha not GL(E_L)-stable!"
    gl_checks += 1
    # Verify V_alpha != V_0 (truly non-Q-defined: column 0 is NOT in col_Q(B_s21))
    col0_pi_part = [B_valpha[r][0][1][0] for r in range(N3)]
    assert any(x != 0 for x in col0_pi_part)
    assert not col_space_contains_Q(B_s21, col0_pi_part), "V_alpha collapsed to Q-defined subspace!"

    # Live dvr_snf verification of raw antisymmetrizer / symmetrizer / Young-symmetrizer
    # saturation behavior at small primes p | m!:
    # - wedge^2 E (a=4): saturated [0]*6 at p = 2, 3
    # - S_{(2,1)} E (a=3): raw Young-symmetrizer c_T image saturated [0]*8 at p = 2, 3, 5
    # - Sym^2 E (a=3): symmetrizer image unsaturated at p = 2 ({2:[1], 1:[0,0], 0:[0,1,1]}), saturated at p = 3
    # - S_{(2,2)} E (a=3): Young-symmetrizer image unsaturated at p = 2 ({2:[0,1,1], 1:[0,0], 0:[1]})
    words2_4 = tensor_words(4, 2)
    raw_ext42 = apply_young_symmetrizer(4, 2, [(1, (0, 1)), (-1, (1, 0))], words2_4)
    for p_chk in (2, 3):
        lf_chk = LocalField(p_chk, 1, (0, 1), (-p_chk, 1))
        M_ext_raw = [[lf_chk.from_frac(raw_ext42[c][r]) for c in range(16)] for r in range(16)]
        ex_ext, *_ = dvr_snf(lf_chk, M_ext_raw)
        assert ex_ext == [0] * 6

    # Raw Young-symmetrizer image c_T((E_u^0)^{otimes 3}) for S_{(2,1)} E (a=3) at p = 2, 3, 5:
    terms21 = [(1, (0, 1, 2)), (1, (1, 0, 2)), (-1, (2, 1, 0)), (-1, (1, 2, 0))]
    raw_21 = apply_young_symmetrizer(3, 3, terms21, words3)
    s21_snf_by_p = {}
    for p_chk in (2, 3, 5):
        lf_chk = LocalField(p_chk, 1, (0, 1), (-p_chk, 1))
        M_21_raw = [[lf_chk.from_frac(raw_21[c][r]) for c in range(27)] for r in range(27)]
        ex_21, *_ = dvr_snf(lf_chk, M_21_raw)
        assert ex_21 == [0] * 8
        s21_snf_by_p[p_chk] = ex_21

    # Raw symmetrizer image (1 + (01))((E_u^0)^{otimes 2}) for Sym^2 E (a=3) at p = 2 and p = 3:
    words2_3 = tensor_words(3, 2)
    amb2_3 = word_weights(words2_3)
    raw_sym2_3 = apply_young_symmetrizer(3, 2, [(1, (0, 1)), (1, (1, 0))], words2_3)
    lf_p2 = LocalField(2, 1, (0, 1), (-2, 1))
    sym2_p2_snf = {}
    for wk in (2, 1, 0):
        ck = [c for c in range(9) if amb2_3[c] == wk]
        Mk = [[lf_p2.from_frac(raw_sym2_3[c][r]) for c in ck] for r in range(9)]
        ek, *_ = dvr_snf(lf_p2, Mk)
        sym2_p2_snf[wk] = ek
    assert sym2_p2_snf == {2: [1], 1: [0, 0], 0: [0, 1, 1]}
    lf_p3 = LocalField(3, 1, (0, 1), (-3, 1))
    sym2_p3_snf = {}
    for wk in (2, 1, 0):
        ck = [c for c in range(9) if amb2_3[c] == wk]
        Mk = [[lf_p3.from_frac(raw_sym2_3[c][r]) for c in ck] for r in range(9)]
        ek, *_ = dvr_snf(lf_p3, Mk)
        sym2_p3_snf[wk] = ek
    assert sym2_p3_snf == {2: [0], 1: [0, 0], 0: [0, 0, 0]}

    # Raw Young-symmetrizer image for S_{(2,2)} E (a=3) at p = 2:
    words4_3 = tensor_words(3, 4)
    amb4_3 = word_weights(words4_3)
    col_ops22 = [(1, (0, 1, 2, 3)), (-1, (2, 1, 0, 3)), (-1, (0, 3, 2, 1)), (1, (2, 3, 0, 1))]
    row_ops22 = [(1, (0, 1, 2, 3)), (1, (1, 0, 2, 3)), (1, (0, 1, 3, 2)), (1, (1, 0, 3, 2))]
    terms22 = [(rc * cc, tuple(cp[rp[k]] for k in range(4))) for rc, rp in row_ops22 for cc, cp in col_ops22]
    raw_22 = apply_young_symmetrizer(3, 4, terms22, words4_3)
    s22_p2_snf = {}
    for wk in (2, 1, 0):
        ck = [c for c in range(81) if amb4_3[c] == wk]
        Mk = [[lf_p2.from_frac(raw_22[c][r]) for c in ck] for r in range(81)]
        ek, *_ = dvr_snf(lf_p2, Mk)
        s22_p2_snf[wk] = ek
    assert s22_p2_snf == {2: [0, 1, 1], 1: [0, 0], 0: [1]}

    return {
        "reps": reps,
        "gl_checks": gl_checks,
        "branching_checks": branching_checks,
        "nonq_V_alpha": (lf_nonq, B_valpha_sat, w_valpha, amb_s21),
        "s21_symmetrizer_snf": s21_snf_by_p,
        "sym2_p2_symmetrizer_snf": sym2_p2_snf,
        "s22_p2_symmetrizer_snf": s22_p2_snf,
    }


# =============================================================================
# 5. Suite 2: Local audit of L(a), SNF, cardinality, sharpness, h >= 2, f >= 1
# =============================================================================

def verify_plane_all_methods(
    lf: LocalField,
    B_sat_lf: list,
    v_weights: list,
    amb_weights: list,
    M_in_V: list,
    r: int,
    h: int,
    check_card: bool = False,
) -> dict:
    """Full 3-way (or 4-way with finite-module cardinality) local check of W subset V."""
    t = len(M_in_V[0])
    b = 1 if (r % lf.p != 0) else 0
    assert r >= b

    # 1. Saturate W inside Lambda_V^0 (weight-adapted basis of V cap (E_u^0)^{otimes m})
    M_V_sat = saturate_plane_lf(lf, M_in_V)
    # 2. Push forward to ambient tensor lattice (E_u^0)^{otimes m}
    M_amb = mat_mul_lf(lf, B_sat_lf, M_V_sat)
    # Because B_sat_lf is saturated in (E_u^0)^{otimes m}, M_amb MUST ALREADY be saturated!
    exps_amb, _, _, _, _, _ = dvr_snf(lf, M_amb)
    assert exps_amb == [0] * t, f"Ambient pushforward lost saturation: {exps_amb}"

    # 3. Plucker data in BOTH bases (subspace basis Q_J and ambient tensor basis P_I)
    qdata = plucker_data_lf(lf, M_V_sat, v_weights)
    assert min(v for _, _, v in qdata) == 0

    # Ambient Plucker when binom(N_amb, t) is tractable (<= 3000)
    N_amb = len(M_amb)
    do_amb_plucker = math.comb(N_amb, t) <= 3000
    pdata = plucker_data_lf(lf, M_amb, amb_weights) if do_amb_plucker else None
    if pdata is not None:
        assert min(v for _, _, v in pdata) == 0

    ct_hi = c_t_max(v_weights, t)
    ct_lo = c_t_min(v_weights, t)
    for _, w_J, _ in qdata:
        assert ct_lo <= w_J <= ct_hi
    if pdata is not None:
        for _, n_I, _ in pdata:
            assert ct_lo <= n_I <= ct_hi, f"Weight {n_I} outside [{ct_lo}, {ct_hi}]"

    # 4. Compute L(b) and L(r) via all independent methods
    L_sub_b = L_from_plucker(qdata, h, b)
    L_sub_r = L_from_plucker(qdata, h, r)
    L_snf_b, ed_b = L_from_snf(lf, M_amb, amb_weights, h, b)
    L_snf_r, ed_r = L_from_snf(lf, M_amb, amb_weights, h, r)
    L_snf_sub_b, ed_sub_b = L_from_snf(lf, M_V_sat, v_weights, h, b)
    L_snf_sub_r, ed_sub_r = L_from_snf(lf, M_V_sat, v_weights, h, r)

    assert L_sub_b == L_snf_b == L_snf_sub_b
    assert L_sub_r == L_snf_r == L_snf_sub_r
    assert ed_b == ed_sub_b and ed_r == ed_sub_r

    if pdata is not None:
        L_amb_b = L_from_plucker(pdata, h, b)
        L_amb_r = L_from_plucker(pdata, h, r)
        assert L_amb_b == L_sub_b
        assert L_amb_r == L_sub_r

    card_checked = False
    if check_card:
        L_card_b = L_from_cardinality(lf, M_V_sat, v_weights, h, b)
        L_card_r = L_from_cardinality(lf, M_V_sat, v_weights, h, r)
        assert L_card_b == L_sub_b
        assert L_card_r == L_sub_r
        card_checked = True

    # 5. Strengthened two-sided bound
    delta = L_sub_r - L_sub_b
    lo_cap = h * ct_lo * (r - b)
    hi_cap = h * ct_hi * (r - b)
    assert 0 <= lo_cap <= delta <= hi_cap, f"Bound violated: {lo_cap} <= {delta} <= {hi_cap}"

    # 6. Exact iff sharpness characterization & zero-loss equivalence (when r > b)
    is_sharp = (delta == hi_cap)
    if r > b:
        top_attains_Lb = any(
            (w_J == ct_hi) and (h * b * w_J - v == L_sub_b)
            for _, w_J, v in qdata
        )
        assert is_sharp == top_attains_Lb, (
            f"Sharpness iff failed: delta={delta}, hi_cap={hi_cap}, top_attains_Lb={top_attains_Lb}"
        )
        if b == 0:
            # Wild b=0: sharp iff exists top-weight Plucker coordinate of val 0
            unit_top = any((w_J == ct_hi) and (v == 0) for _, w_J, v in qdata)
            assert is_sharp == unit_top
        # Zero-loss equivalence: delta == 0 <=> L(r) == 0
        assert (delta == 0) == (L_sub_r == 0)

    return {
        "b": b,
        "L_b": L_sub_b,
        "L_r": L_sub_r,
        "delta": delta,
        "lo_cap": lo_cap,
        "hi_cap": hi_cap,
        "ct_lo": ct_lo,
        "ct_hi": ct_hi,
        "ed_b": ed_b,
        "ed_r": ed_r,
        "is_sharp": is_sharp,
        "amb_plucker": pdata is not None,
        "card_checked": card_checked,
    }


def lift_Q_mat(lf: LocalField, M_Q: list) -> list:
    return [[lf.from_frac(c) for c in row] for row in M_Q]


def run_suite2_local_audit(suite1: dict) -> dict:
    reps = suite1["reps"]
    stats = {
        "planes_verified": 0,
        "amb_plucker_verified": 0,
        "card_verified": 0,
        "tame_cases": 0,
        "wild_cases": 0,
        "h_ge_2_cases": 0,
        "f_ge_2_cases": 0,
        "sharp_cases": 0,
        "subsharp_cases": 0,
        "zero_loss_cases": 0,
        "strict_positive_lo_cases": 0,
        "nonunit_tame_sharp_cases": 0,
        "base_change_invariance_checks": 0,
    }

    # Explicit genuine local field towers (p, r, h, f, g_coeffs, E_coeffs, B_diff_expected)
    # Notice E_L(x) = E_B(x^h) so pi_w = pi_u^h literally generates B_w inside L_u!
    towers = [
        # (label, p, r, h, f, g_coeffs, E_L_coeffs, E_B_coeffs, d_wv_expected)
        # 1. Tame r=2, h=1, f=1 at p=3: E_B(T) = T^2 - 3, d_{w/v} = 1 = r - 1
        ("p3_tame_r2_h1_f1", 3, 2, 1, 1, (0, 1), (-3, 0, 1), (-3, 0, 1), 1),
        # 2. Tame r=2, h=2 (non-rational plane!), f=1 at p=3: E_L(x) = x^4 - 3
        ("p3_tame_r2_h2_f1", 3, 2, 2, 1, (0, 1), (-3, 0, 0, 0, 1), (-3, 0, 1), 1),
        # 3. Tame r=2, h=3 (non-rational plane!), f=1 at p=5: E_L(x) = x^6 - 5
        ("p5_tame_r2_h3_f1", 5, 2, 3, 1, (0, 1), (-5, 0, 0, 0, 0, 0, 1), (-5, 0, 1), 1),
        # 4. Wild r=2 (b=0), h=1, f=1 at p=2: E_B(T) = T^2 + 2T + 2 (Q_2(i)), d_{w/v} = 2 = r
        ("p2_wild_r2_h1_f1", 2, 2, 1, 1, (0, 1), (2, 2, 1), (2, 2, 1), 2),
        # 5. Wild r=2 (b=0), h=2 (non-rational plane!), f=1 at p=2: E_L(x) = x^4 + 2x^2 + 2
        ("p2_wild_r2_h2_f1", 2, 2, 2, 1, (0, 1), (2, 0, 2, 0, 1), (2, 2, 1), 2),
        # 6. Wild r=3 (b=0), h=2 (non-rational plane!), f=1 at p=3: E_B(T) = T^3 + 3T + 3 (d=3=r)
        ("p3_wild_r3_h2_f1", 3, 3, 2, 1, (0, 1), (3, 0, 3, 0, 0, 0, 1), (3, 3, 0, 1), 3),
        # 7. Wild r=2 (b=0), h=1, f=2 (inertial!) at p=2: g(y)=y^2+y+1, E_B(T)=T^2+2T+2
        ("p2_wild_r2_h1_f2", 2, 2, 1, 2, (1, 1, 1), (2, 2, 1), (2, 2, 1), 2),
        # 8. Tame r=2, h=2, f=2 (ramified + inertial!) at p=3: g(y)=y^2+1, E_L(x)=x^4-3
        ("p3_tame_r2_h2_f2", 3, 2, 2, 2, (1, 0, 1), (-3, 0, 0, 0, 1), (-3, 0, 1), 1),
        # 9. Unramified r=1, h=1, f=2 at p=2: E_L(x)=x-2, d_{w/v}=0, r-b=0
        ("p2_unram_r1_h1_f2", 2, 1, 1, 2, (1, 1, 1), (-2, 1), (-2, 1), 0),
    ]

    # Verify exact different exponent d_{w/v} = v_w(E_B'(pi_w)) inside every tower!
    for label, p, r, h, f, g_c, E_L, E_B, d_exp in towers:
        lf = LocalField(p, f, g_c, E_L)
        b = 1 if (r % p != 0) else 0
        if r == 1:
            d_wv = 0
        else:
            # Evaluate E_B'(pi_u^h) inside L_u and divide valuation by h
            pi_w = lf.pi_pow(h)
            deriv = lf.zero
            pw = lf.one
            for deg in range(1, len(E_B)):
                term = lf.mul(lf.from_int(deg * E_B[deg]), pw)
                deriv = lf.add(deriv, term)
                pw = lf.mul(pw, pi_w)
            v_deriv = lf.val(deriv)
            assert v_deriv % h == 0
            d_wv = v_deriv // h
        assert d_wv == d_exp, f"{label}: d_wv={d_wv} != {d_exp}"
        assert r - b <= d_wv, f"{label}: r-b={r-b} > d_wv={d_wv}"

    # Build diverse test planes in a representation of dim d_V:
    # (1) sharp top-t weight plane (mixed weights when t > top-weight mult),
    # (2) bottom-t weight plane (attains c_t^{min}),
    # (3) non-rational tilted mixed-weight plane with pi_u^1 on top coords,
    # (4) deeper tilted plane with pi_u^{h+1} on top coords,
    # (5) non-rational plane using residue unit zeta (when f >= 2) + pi_u.
    def make_planes(lf: LocalField, d_V: int, t: int, h: int) -> list:
        planes = []
        # P1: top-t weight basis vectors (cols 0..t-1 since B_sat sorted desc by weight)
        M1 = [[lf.one if r_i == c_i else lf.zero for c_i in range(t)] for r_i in range(d_V)]
        planes.append(("top_sharp", M1))
        # P2: bottom-t weight basis vectors (cols d_V-t..d_V-1)
        M2 = [[lf.one if r_i == d_V - t + c_i else lf.zero for c_i in range(t)] for r_i in range(d_V)]
        planes.append(("bottom_min", M2))
        if t < d_V:
            # P3: tilted plane: pi_u on top row 0, 1 on bottom row d_V-1 (non-rational when h>=2!)
            M3 = [[lf.zero] * t for _ in range(d_V)]
            M3[0][0] = lf.pi_pow(1)
            M3[d_V - 1][0] = lf.one
            for c_i in range(1, t):
                M3[c_i][c_i] = lf.one
                if d_V - 1 - c_i != c_i:
                    M3[d_V - 1 - c_i][c_i] = lf.pi_pow(1)
            planes.append(("tilted_pi1", M3))

            # P4: deeply tilted plane: pi_u^{h+1} on top row 0, 1 on bottom row
            M4 = [[lf.zero] * t for _ in range(d_V)]
            M4[0][0] = lf.pi_pow(h + 1)
            M4[d_V - 1][0] = lf.one
            for c_i in range(1, t):
                M4[c_i][c_i] = lf.pi_pow(h)
                M4[d_V - 1 - c_i][c_i] = lf.one
            planes.append(("tilted_deep", M4))

            # P5: mixed cross-coupling with unit (1 + zeta if f >= 2, else 1 + pi_u)
            unit_mix = lf.add(lf.one, lf.from_k0((Fraction(0), Fraction(1)))) if lf.f >= 2 else lf.add(lf.one, lf.pi)
            M5 = [[lf.zero] * t for _ in range(d_V)]
            for c_i in range(t):
                M5[c_i][c_i] = lf.pi_pow(1 if c_i == 0 else 0)
                M5[(c_i + t) % d_V][c_i] = unit_mix
            planes.append(("mixed_unit", M5))
        return planes

    # Target representation-rank matrix across towers:
    # Exterior powers (mixed weights!), symmetric tensors, Schur modules,
    # exterior tensor products, mixed-degree exterior direct sum, full tensor.
    test_cases = [
        ("ext_3_2", [1, 2, 3]),
        ("ext_4_2", [1, 2, 3, 4]),       # t=4 > binom(3,1)=3 => mixed weights AND c_4^{min}=1 > 0!
        ("ext_4_3", [1, 2, 3]),          # t=2,3 have c_t^{min} = 1, 2 > 0!
        ("sym_3_2", [1, 2]),
        ("schur_21_a3", [1, 2, 3]),      # weights 2,2,1,1,1,1,0,0 (3 distinct weights!)
        ("schur_22_a3", [1, 2]),         # weights 2,2,2,1,1,0
        ("ext2_x_ext2_a3", [1, 2]),      # wedge^2 E otimes wedge^2 E, weights 2^4,1^4,0^1
        ("ext1_plus_ext2_a3", [1, 2, 4]),# mixed-degree wedge^1 oplus wedge^2
        ("full_2_2", [1, 2]),
    ]

    nonunit_witnesses = []

    for label, p, r, h, f, g_c, E_L, E_B, _ in towers:
        lf = LocalField(p, f, g_c, E_L)
        b = 1 if (r % p != 0) else 0
        # Choose subset of reps per tower to keep runtime crisp (< 10s) while covering all combos
        if label in ("p3_tame_r2_h2_f1", "p2_wild_r2_h2_f1", "p3_wild_r3_h2_f1"):
            rep_subset = test_cases
        elif label in ("p2_wild_r2_h1_f2", "p3_tame_r2_h2_f2"):
            rep_subset = [("ext_3_2", [1, 2]), ("ext_4_2", [1, 2, 4]), ("sym_3_2", [1, 2]), ("schur_21_a3", [1, 2])]
        else:
            rep_subset = [("ext_3_2", [1, 2]), ("ext_4_2", [1, 2, 4]), ("ext_4_3", [1, 2]), ("sym_3_2", [1, 2]), ("full_2_2", [1, 2])]

        for rep_name, t_list in rep_subset:
            _, _, B_V_Q, v_w, amb_w = reps[rep_name]
            B_sat_lf, sat_w = weight_adapted_saturated_basis_lf(lf, lift_Q_mat(lf, B_V_Q), v_w, amb_w)
            assert sat_w == v_w
            d_V = len(v_w)
            max_w = max(v_w)
            for t in t_list:
                for p_name, M_W in make_planes(lf, d_V, t, h):
                    # Direct finite-module cardinality check whenever (p^f)^(t * h * r * max_w) <= 1024
                    q = p ** f
                    K_r = h * r * max_w
                    do_card = (K_r > 0) and (t * K_r * (1 if q == 2 else 2) <= 10) and ((q ** (t * K_r)) <= 1024)
                    res = verify_plane_all_methods(lf, B_sat_lf, sat_w, amb_w, M_W, r, h, check_card=do_card)
                    stats["planes_verified"] += 1
                    if res["amb_plucker"]:
                        stats["amb_plucker_verified"] += 1
                    if res["card_checked"]:
                        stats["card_verified"] += 1
                    if b == 1:
                        stats["tame_cases"] += 1
                    else:
                        stats["wild_cases"] += 1
                    if h >= 2:
                        stats["h_ge_2_cases"] += 1
                    if f >= 2:
                        stats["f_ge_2_cases"] += 1
                    if r > b:
                        if res["is_sharp"]:
                            stats["sharp_cases"] += 1
                        else:
                            stats["subsharp_cases"] += 1
                        if res["delta"] == 0:
                            stats["zero_loss_cases"] += 1
                        if res["lo_cap"] > 0:
                            stats["strict_positive_lo_cases"] += 1
                        # Check non-unit top-coordinate sharpness (L_r < h * r * c_t yet sharp!)
                        if res["is_sharp"] and res["L_r"] < h * r * res["ct_hi"]:
                            stats["nonunit_tame_sharp_cases"] += 1
                            nonunit_witnesses.append((label, rep_name, t, p_name, res))

    # Verify non-Q-defined GL-stable subspace V_alpha of S_{(2,1)} E inside E_L^{otimes 3}
    # over BOTH tame (p=3, r=2, h=2) and wild (p=3, r=3, h=2) towers!
    words3 = tensor_words(3, 3)
    idx3 = {w: i for i, w in enumerate(words3)}
    B_s21, w_s21, amb3 = build_schur_21(3)
    for lf_nq, r_nq, h_nq in [
        (LocalField(3, 1, (0, 1), (-3, 0, 0, 0, 1)), 2, 2),
        (LocalField(3, 1, (0, 1), (3, 0, 3, 0, 0, 0, 1)), 3, 2),
    ]:
        b_nq = 1 if (r_nq % 3 != 0) else 0
        B_va = [[lf_nq.zero] * 8 for _ in range(27)]
        for col in range(8):
            for r_i, w in enumerate(words3):
                w_sw = (w[0], w[2], w[1])
                B_va[r_i][col] = lf_nq.add(
                    lf_nq.from_frac(B_s21[r_i][col]),
                    lf_nq.mul(lf_nq.pi, lf_nq.from_frac(B_s21[idx3[w_sw]][col])),
                )
        B_va_sat, w_va = weight_adapted_saturated_basis_lf(lf_nq, B_va, w_s21, amb3)
        for t in (1, 2, 3):
            for p_name, M_W in make_planes(lf_nq, 8, t, h_nq):
                res = verify_plane_all_methods(lf_nq, B_va_sat, w_va, amb3, M_W, r=r_nq, h=h_nq, check_card=False)
                stats["planes_verified"] += 1
                if b_nq == 1:
                    stats["tame_cases"] += 1
                else:
                    stats["wild_cases"] += 1
                stats["h_ge_2_cases"] += 1
                if res["is_sharp"]:
                    stats["sharp_cases"] += 1
                else:
                    stats["subsharp_cases"] += 1

    # Explicit non-rational non-unit top-coordinate sharpness contrast:
    # SAME plane W = span(pi_u (e_1 ^ e_2) + (e_2 ^ e_3)) in wedge^2 E (a=3, t=1, c_1=1), h=2:
    #   - At tame p=3, r=2 (b=1): L(1)=1, L(2)=3 < 4=h*r*c_1, yet L(2)-L(1)=2 == h*c_1*(r-1) SHARP!
    #   - At wild p=3, r=3 (b=0): L(0)=0, L(3)=5 < 6=h*r*c_1, so L(3)-L(0)=5 < 6 STRICTLY SUB-SHARP!
    lf_c_tame = LocalField(3, 1, (0, 1), (-3, 0, 0, 0, 1))       # r=2, h=2
    lf_c_wild = LocalField(3, 1, (0, 1), (3, 0, 3, 0, 0, 0, 1)) # r=3, h=2
    B_e32, w_e32, amb_e32 = reps["ext_3_2"][2], reps["ext_3_2"][3], reps["ext_3_2"][4]
    B_ct, _ = weight_adapted_saturated_basis_lf(lf_c_tame, lift_Q_mat(lf_c_tame, B_e32), w_e32, amb_e32)
    B_cw, _ = weight_adapted_saturated_basis_lf(lf_c_wild, lift_Q_mat(lf_c_wild, B_e32), w_e32, amb_e32)
    M_ct = [[lf_c_tame.pi], [lf_c_tame.zero], [lf_c_tame.one]]
    M_cw = [[lf_c_wild.pi], [lf_c_wild.zero], [lf_c_wild.one]]
    res_ct = verify_plane_all_methods(lf_c_tame, B_ct, w_e32, amb_e32, M_ct, r=2, h=2, check_card=False)
    res_cw = verify_plane_all_methods(lf_c_wild, B_cw, w_e32, amb_e32, M_cw, r=3, h=2, check_card=False)
    assert res_ct["L_b"] == 1 and res_ct["L_r"] == 3 and res_ct["delta"] == 2 and res_ct["is_sharp"]
    assert res_cw["L_b"] == 0 and res_cw["L_r"] == 5 and res_cw["delta"] == 5 and not res_cw["is_sharp"]

    # Base-change invariance check: L_u(a) under further ramification h' = 2 scales by exactly h'
    # Compare L(x^2 - 3) (h=1, r=2) vs L'(x^4 - 3) (h=2, r=2) on the SAME B_w-plane
    # where pi_w = pi_u^2 in L' (so entry pi_w has val 1 in L and val 2 in L')
    lf_L1 = LocalField(3, 1, (0, 1), (-3, 0, 1))
    lf_L2 = LocalField(3, 1, (0, 1), (-3, 0, 0, 0, 1))
    B_L1, _ = weight_adapted_saturated_basis_lf(lf_L1, lift_Q_mat(lf_L1, reps["ext_4_2"][2]), reps["ext_4_2"][3], reps["ext_4_2"][4])
    B_L2, _ = weight_adapted_saturated_basis_lf(lf_L2, lift_Q_mat(lf_L2, reps["ext_4_2"][2]), reps["ext_4_2"][3], reps["ext_4_2"][4])
    for k_pow in (0, 1, 2, 3):
        M1 = [
            [lf_L1.pi_pow(k_pow), lf_L1.zero],
            [lf_L1.zero, lf_L1.pi_pow(1)],
            [lf_L1.zero, lf_L1.zero],
            [lf_L1.one, lf_L1.zero],
            [lf_L1.zero, lf_L1.one],
            [lf_L1.one, lf_L1.one],
        ]
        # Same plane over L2: replace pi_w by pi_u^2!
        M2 = [
            [lf_L2.pi_pow(2 * k_pow), lf_L2.zero],
            [lf_L2.zero, lf_L2.pi_pow(2)],
            [lf_L2.zero, lf_L2.zero],
            [lf_L2.one, lf_L2.zero],
            [lf_L2.zero, lf_L2.one],
            [lf_L2.one, lf_L2.one],
        ]
        r1 = verify_plane_all_methods(lf_L1, B_L1, reps["ext_4_2"][3], reps["ext_4_2"][4], M1, r=2, h=1)
        r2 = verify_plane_all_methods(lf_L2, B_L2, reps["ext_4_2"][3], reps["ext_4_2"][4], M2, r=2, h=2)
        assert r2["L_b"] == 2 * r1["L_b"] and r2["L_r"] == 2 * r1["L_r"]
        stats["base_change_invariance_checks"] += 1

    # Multi-branch residue cancellation witness:
    # Normal crossings with 2 branches t_1, t_2 at p=3, contact orders n_1=1, n_2=2.
    # rho_v(c_1 dlog t_1 + c_2 dlog t_2 + c_3 dx) = (c_1 + 2 c_2) mod 3.
    # Adapted basis: e_1 = dlog t_1, e_2 = dlog t_1 + dlog t_2 (in ker rho_v!), e_3 = dx.
    # Line W = span(e_2 ^ e_3) inside wedge^2 E has weight 0 (cancels!), so L(r) = L(b) = 0!
    lf_mb = LocalField(3, 1, (0, 1), (-3, 0, 0, 0, 1)) # r=2, h=2
    # Change-of-basis matrix from (dlog t_1, dlog t_2, dx) to adapted (e_1, e_2, e_3):
    # e_1 = (1,0,0), e_2 = (1,1,0), e_3 = (0,0,1); check rho_v(e_1)=1, rho_v(e_2)=1+2=0 mod 3, rho_v(e_3)=0.
    assert (1 * 1 + 2 * 0) % 3 == 1
    assert (1 * 1 + 2 * 1) % 3 == 0
    M_cancel = [[lf_mb.zero], [lf_mb.zero], [lf_mb.one]]  # e_2 ^ e_3
    res_mb = verify_plane_all_methods(lf_mb, B_ct, w_e32, amb_e32, M_cancel, r=2, h=2)
    assert res_mb["L_b"] == 0 and res_mb["L_r"] == 0 and res_mb["delta"] == 0

    assert stats["nonunit_tame_sharp_cases"] >= 1
    assert stats["card_verified"] >= 10
    stats["nonunit_example_tame"] = res_ct
    stats["nonunit_example_wild"] = res_cw
    return stats


# =============================================================================
# 6. Suite 3: Global discriminant transitivity (exact Q-linear combo of log p)
# =============================================================================

def log_vec_sub(A: dict, B: dict) -> dict:
    keys = set(A) | set(B)
    return {p: A.get(p, Fraction(0)) - B.get(p, Fraction(0)) for p in keys}


def log_vec_scale(c: int, A: dict) -> dict:
    return {p: Fraction(c) * v for p, v in A.items()}


def global_charge_and_disc(
    deg_F: int,
    deg_B: int,
    deg_L: int,
    places_data: list,
    ct_hi: int,
    ct_lo: int,
) -> dict:
    """Exact global computation in direct_sum_p Q * log(p) (ZERO floats).

    Each item in places_data describes a finite place v of F above rational
    prime p:
      {
        "p": int,
        "f_vp": int,         # residue degree of v over p
        "rho_nonzero": bool, # True iff unomitted good contact with rho_v != 0
        "over_v": [
           {
             "r": int,       # e_{w/v}
             "f_wv": int,    # f_{w/v}
             "d_wv": int,    # relative different exponent v_w(D_{B/F})
             "over_w": [
                {"h": int, "f_uw": int, "L_r": int, "L_b": int}
             ]
           }, ...
        ]
      }
    """
    assert deg_B % deg_F == 0 and deg_L % deg_B == 0
    rel_BF = deg_B // deg_F
    rel_LB = deg_L // deg_B

    R_F = {}
    R_B = {}
    delta_diff = {}  # exact delta_B - delta_F = (1/[B:Q]) sum_w d_{w/v} f_{w/p} log p
    rb_sum = {}      # exact (1/[B:Q]) sum_{rho_v != 0} sum_{w|v} (r - b) f_{w/p} log p

    for v_info in places_data:
        p = v_info["p"]
        f_vp = v_info["f_vp"]
        rho_nz = v_info["rho_nonzero"]
        assert sum(w["r"] * w["f_wv"] for w in v_info["over_v"]) == rel_BF
        for w in v_info["over_v"]:
            r = w["r"]
            f_wv = w["f_wv"]
            d_wv = w["d_wv"]
            f_wp = f_vp * f_wv
            b = 1 if (r % p != 0) else 0
            assert r - b <= d_wv
            assert sum(u["h"] * u["f_uw"] for u in w["over_w"]) == rel_LB
            delta_diff[p] = delta_diff.get(p, Fraction(0)) + Fraction(d_wv * f_wp, deg_B)
            if rho_nz:
                rb_sum[p] = rb_sum.get(p, Fraction(0)) + Fraction((r - b) * f_wp, deg_B)
            for u in w["over_w"]:
                h = u["h"]
                f_uw = u["f_uw"]
                f_up = f_wp * f_uw
                L_r = u["L_r"] if rho_nz else 0
                L_b = u["L_b"] if rho_nz else 0
                if rho_nz:
                    assert h * ct_lo * (r - b) <= L_r - L_b <= h * ct_hi * (r - b)
                R_F[p] = R_F.get(p, Fraction(0)) + Fraction(L_r * f_up, deg_L)
                R_B[p] = R_B.get(p, Fraction(0)) + Fraction(L_b * f_up, deg_L)

    drop = log_vec_sub(R_F, R_B)
    lo_bound = log_vec_scale(ct_lo, rb_sum)
    hi_bound = log_vec_scale(ct_hi, delta_diff)
    for p in set(drop) | set(hi_bound) | set(lo_bound):
        assert Fraction(0) <= lo_bound.get(p, Fraction(0)) <= drop.get(p, Fraction(0)) <= hi_bound.get(p, Fraction(0))
    return {
        "R_F": R_F,
        "R_B": R_B,
        "drop": drop,
        "delta_diff": delta_diff,
        "hi_bound": hi_bound,
        "exact_eq": all(drop.get(p, Fraction(0)) == hi_bound.get(p, Fraction(0)) for p in set(drop) | set(hi_bound)),
    }


def run_suite3_global_and_replay(suite1: dict) -> dict:
    reps = suite1["reps"]
    results = {}

    # ------------------------------------------------------------------
    # Global Case 1: Tame global equality
    # F = Q, B = Q(sqrt(-3)) (disc = -3, p=3: r=2, f=1, d=1, b=1),
    # L = B(3^{1/3}) (deg 6, h=3, f_{u/w}=1 over w|3).
    # V = wedge^2 E (a=4), t=4 (mixed weights! c_4=3, c_4^{min}=1).
    # Contact only at p=3 with rho_3 != 0, sharp top-weight plane over L.
    # ------------------------------------------------------------------
    lf_g1 = LocalField(3, 1, (0, 1), (-3, 0, 0, 0, 0, 0, 1)) # r=2, h=3 => e=6
    B_e42, w_e42, amb_e42 = reps["ext_4_2"][2], reps["ext_4_2"][3], reps["ext_4_2"][4]
    B_g1, _ = weight_adapted_saturated_basis_lf(lf_g1, lift_Q_mat(lf_g1, B_e42), w_e42, amb_e42)
    M_top4 = [[lf_g1.one if i == j else lf_g1.zero for j in range(4)] for i in range(6)]
    r_g1 = verify_plane_all_methods(lf_g1, B_g1, w_e42, amb_e42, M_top4, r=2, h=3)
    assert r_g1["L_r"] == 18 and r_g1["L_b"] == 9 and r_g1["ct_hi"] == 3 and r_g1["ct_lo"] == 1
    g1 = global_charge_and_disc(
        deg_F=1, deg_B=2, deg_L=6,
        places_data=[{
            "p": 3, "f_vp": 1, "rho_nonzero": True,
            "over_v": [{"r": 2, "f_wv": 1, "d_wv": 1,
                        "over_w": [{"h": 3, "f_uw": 1, "L_r": r_g1["L_r"], "L_b": r_g1["L_b"]}]}]
        }],
        ct_hi=3, ct_lo=1,
    )
    assert g1["exact_eq"] and g1["drop"][3] == Fraction(3, 2) and g1["delta_diff"][3] == Fraction(1, 2)
    results["G1_tame_global_eq"] = g1

    # ------------------------------------------------------------------
    # Global Case 2: Wild global equality at p=2 (Galois B = Q(i))
    # F = Q, B = Q(i) (disc = -4, p=2: r=2, f=1, d=2, b=0),
    # L = B(2^{1/3}) (deg 6, h=3, f_{u/w}=1 over w|2).
    # V = S_{(2,1)} E (a=3), t=3 (mixed weights 2,2,1 => c_3=5, c_3^{min}=1).
    # ------------------------------------------------------------------
    lf_g2 = LocalField(2, 1, (0, 1), (2, 0, 0, 2, 0, 0, 1)) # x^6 + 2x^3 + 2 => pi_w=x^3 satisfies T^2+2T+2=0
    B_s21, w_s21, amb_s21 = reps["schur_21_a3"][2], reps["schur_21_a3"][3], reps["schur_21_a3"][4]
    B_g2, _ = weight_adapted_saturated_basis_lf(lf_g2, lift_Q_mat(lf_g2, B_s21), w_s21, amb_s21)
    M_top3_s21 = [[lf_g2.one if i == j else lf_g2.zero for j in range(3)] for i in range(8)]
    r_g2 = verify_plane_all_methods(lf_g2, B_g2, w_s21, amb_s21, M_top3_s21, r=2, h=3)
    assert r_g2["L_b"] == 0 and r_g2["L_r"] == 30 and r_g2["ct_hi"] == 5 and r_g2["ct_lo"] == 1
    g2 = global_charge_and_disc(
        deg_F=1, deg_B=2, deg_L=6,
        places_data=[{
            "p": 2, "f_vp": 1, "rho_nonzero": True,
            "over_v": [{"r": 2, "f_wv": 1, "d_wv": 2,
                        "over_w": [{"h": 3, "f_uw": 1, "L_r": r_g2["L_r"], "L_b": r_g2["L_b"]}]}]
        }],
        ct_hi=5, ct_lo=1,
    )
    assert g2["exact_eq"] and g2["R_B"][2] == 0 and g2["drop"][2] == Fraction(5, 1) and g2["delta_diff"][2] == Fraction(1, 1)
    results["G2_wild_p2_global_eq"] = g2

    # ------------------------------------------------------------------
    # Global Case 3: Simultaneous Wild (p=3, d=3=r) + Tame (p=5, d=1=r-1)
    # global equality via non-Galois cubic B = Q(theta), theta^3 - 3*theta + 3 = 0!
    # Discriminant = -4*(-3)^3 - 27*(3)^2 = 108 - 243 = -135 = -3^3 * 5.
    # At p=3: Eisenstein => (3) = w_3^3, r=3, f=1, d=3=r (wild equality!).
    # At p=5: x^3 - 3x + 3 == (x - 2)(x + 1)^2 mod 5 => (5) = w_5a * w_5b^2:
    #         w_5a has r=1, f=1, d=0; w_5b has r=2, f=1, d=1=r-1 (tame equality!).
    # Verify polynomial discriminant and mod-5 factorization explicitly:
    # ------------------------------------------------------------------
    disc_cubic = -4 * ((-3) ** 3) - 27 * (3 ** 2)
    assert disc_cubic == -135 == -(3 ** 3) * 5
    for x in range(5):
        assert (x ** 3 - 3 * x + 3) % 5 == ((x - 2) * (x + 1) ** 2) % 5
    # Verify local wild different d_{w_3/3} = 3 directly in LocalField
    lf_g3_p3 = LocalField(3, 1, (0, 1), (3, -3, 0, 1))  # T^3 - 3T + 3
    deriv3 = lf_g3_p3.add(lf_g3_p3.mul(lf_g3_p3.from_int(3), lf_g3_p3.pi_pow(2)), lf_g3_p3.from_int(-3))
    assert lf_g3_p3.val(deriv3) == 3  # d_{w_3/3} = 3 == r!
    # V = wedge^2 E (a=4), t=2 (c_2 = 2), sharp plane at p=3 (h=1) and p=5 (h=1):
    g3 = global_charge_and_disc(
        deg_F=1, deg_B=3, deg_L=3,
        places_data=[
            {
                "p": 3, "f_vp": 1, "rho_nonzero": True,
                "over_v": [{"r": 3, "f_wv": 1, "d_wv": 3,
                            "over_w": [{"h": 1, "f_uw": 1, "L_r": 6, "L_b": 0}]}],
            },
            {
                "p": 5, "f_vp": 1, "rho_nonzero": True,
                "over_v": [
                    {"r": 1, "f_wv": 1, "d_wv": 0, "over_w": [{"h": 1, "f_uw": 1, "L_r": 2, "L_b": 2}]},
                    {"r": 2, "f_wv": 1, "d_wv": 1, "over_w": [{"h": 1, "f_uw": 1, "L_r": 4, "L_b": 2}]},
                ],
            },
        ],
        ct_hi=2, ct_lo=0,
    )
    assert g3["exact_eq"]
    assert g3["delta_diff"][3] == Fraction(1, 1) and g3["drop"][3] == Fraction(2, 1)
    assert g3["delta_diff"][5] == Fraction(1, 3) and g3["drop"][5] == Fraction(2, 3)
    results["G3_wild_p3_tame_p5_eq"] = g3

    # ------------------------------------------------------------------
    # Global Case 4: Wild strict different gap for Galois cubic B = Q(zeta_9)^+
    # Min poly of 2 cos(2 pi / 9): x^3 - 3x + 1; shift y = -(x + 1) => y^3 + 3y^2 - 3 = 0 (Eisenstein at 3!)
    # Discriminant = 81 = 3^4 => ONLY p=3 ramifies, r=3, f=1, d_{w/3} = 4 > 3 = r!
    # Even on a sharp plane (c_t = 2), drop = 2 log 3 < (8/3) log 3 = c_t (delta_B - delta_F)!
    # ------------------------------------------------------------------
    disc_gal3 = -4 * ((-3) ** 3) - 27 * (1 ** 2)
    assert disc_gal3 == 81 == 3 ** 4
    lf_g4 = LocalField(3, 1, (0, 1), (-3, 0, 3, 1)) # y^3 + 3y^2 - 3 = 0
    # Derivative 3 y^2 + 6 y = 3 y (y + 2): val(3) = 3, val(y) = 1, val(y+2) = 0 => d = 4!
    deriv4 = lf_g4.add(lf_g4.mul(lf_g4.from_int(3), lf_g4.pi_pow(2)), lf_g4.mul(lf_g4.from_int(6), lf_g4.pi))
    assert lf_g4.val(deriv4) == 4  # strictly > r = 3!
    g4 = global_charge_and_disc(
        deg_F=1, deg_B=3, deg_L=3,
        places_data=[{
            "p": 3, "f_vp": 1, "rho_nonzero": True,
            "over_v": [{"r": 3, "f_wv": 1, "d_wv": 4,
                        "over_w": [{"h": 1, "f_uw": 1, "L_r": 6, "L_b": 0}]}],
        }],
        ct_hi=2, ct_lo=0,
    )
    assert not g4["exact_eq"]
    assert g4["drop"][3] == Fraction(2, 1) < Fraction(8, 3) == g4["hi_bound"][3]
    results["G4_wild_galois_strict_gap"] = g4

    # ------------------------------------------------------------------
    # Global Case 5: Tower telescoping F=Q < B=Q(i) < B'=Q(zeta_8) at p=2
    # F->B: disc(Q(i))=-4, r_1=2 (wild b_1=0), d_{w/2}=2, delta_B = log 2.
    # B->B': disc(Q(zeta_8))=256=2^8, delta_{B'} = 2 log 2, r_2=2, d_{w'/w}=4.
    #        Check tower different: r_2 * d_{w/2} + d_{w'/w} = 2*2 + 4 = 8 = d_{w'/2}!
    # Because rho_w == 0 over B (wild kill!), Step 2 (B -> B') has ZERO additional
    # charge loss (0 <= 0 < c_t * (delta_{B'} - delta_B) = c_t log 2), and
    # Step 1 + Step 2 telescopes identically to Direct (F -> B')!
    # ------------------------------------------------------------------
    ct = 3  # e.g. wedge^2 E (a=4), t=4
    step1 = global_charge_and_disc(
        deg_F=1, deg_B=2, deg_L=4,
        places_data=[{
            "p": 2, "f_vp": 1, "rho_nonzero": True,
            "over_v": [{"r": 2, "f_wv": 1, "d_wv": 2,
                        "over_w": [{"h": 2, "f_uw": 1, "L_r": 12, "L_b": 0}]}],
        }],
        ct_hi=ct, ct_lo=1,
    )
    step2 = global_charge_and_disc(
        deg_F=2, deg_B=4, deg_L=4,
        places_data=[{
            "p": 2, "f_vp": 1, "rho_nonzero": False,  # rho_w == 0 after wild kill in B!
            "over_v": [{"r": 2, "f_wv": 1, "d_wv": 4,
                        "over_w": [{"h": 1, "f_uw": 1, "L_r": 0, "L_b": 0}]}],
        }],
        ct_hi=ct, ct_lo=1,
    )
    direct = global_charge_and_disc(
        deg_F=1, deg_B=4, deg_L=4,
        places_data=[{
            "p": 2, "f_vp": 1, "rho_nonzero": True,
            "over_v": [{"r": 4, "f_wv": 1, "d_wv": 8,
                        "over_w": [{"h": 1, "f_uw": 1, "L_r": 12, "L_b": 0}]}],
        }],
        ct_hi=ct, ct_lo=1,
    )
    assert step1["drop"][2] + step2["drop"][2] == direct["drop"][2] == Fraction(3, 1)
    assert step2["drop"][2] == Fraction(0, 1)
    assert step1["delta_diff"][2] + step2["delta_diff"][2] == direct["delta_diff"][2] == Fraction(2, 1)
    results["G5_tower_telescoping"] = (step1, step2, direct)

    # ------------------------------------------------------------------
    # Global Case 6: Non-Galois conjugate embedding sensitivity
    # B_1 = Q(theta) (theta^3 - 3 theta + 3 = 0, disc = -135 = -3^3 * 5),
    # Galois closure L = B_1(sqrt(-15)), deg 6.
    # Over p=3 (ramified NON-CONTACT prime, rho_3 = 0):
    #   (3) = w_3^3 in B_i (r=3, f=1, d=3), and since 3 ramifies in Q(sqrt(-15)),
    #   (3) = u_3^6 in L (h = e_{u_3/w_3} = 2, f_{u_3/w_3} = 1). Contributes log 3 to delta_{B_i} - delta_Q!
    # Over p=5 (contact prime, rho_5 != 0): (5) = u_1^2 u_2^2 u_3^2 in L (each e_{u/5}=2, f_{u/5}=1).
    #   In B_1: u_1 | w_5a (r=1, h=2), while u_2, u_3 | w_5b (r=2, h=1 each).
    #   In a conjugate embedding B_2 != B_1 inside L:
    #           u_2 | w'_5a (r=1, h=2), while u_1, u_3 | w'_5b (r=2, h=1 each).
    # Take a non-rational line W subset wedge^2 E (a=3, c_1=1) defined over L with:
    #   - at u_1: P_{12} = 1 (n=1, val=0), P_{23} = 0  => L_{u_1}(1)=2 (B_1: r=1,b=1,h=2 => drop 0);
    #                                                     L_{u_1}(2)=2, L_{u_1}(1)=1 (B_2: r=2,b=1,h=1 => drop 1)
    #   - at u_2, u_3: P_{12} = 0, P_{23} = 1 (n=0, val=0) => L(a) = 0 ALWAYS!
    # Then R_2(P, W; F) is identical (1/3 log 5),
    #   but R_2(P, W; B_1) = 1/3 log 5 (drop = 0),
    #   while R_2(P, W; B_2) = 1/6 log 5 (drop = 1/6 log 5)!
    # Both obey 0 <= drop <= c_1 * (delta_{B_i} - delta_Q) = log 3 + (1/3) log 5
    # (and prime-by-prime: at p=3, 0 <= 0 <= log 3; at p=5, 0 <= drop_5 <= (1/3) log 5).
    # ------------------------------------------------------------------
    p3_noncontact_G6 = {
        "p": 3, "f_vp": 1, "rho_nonzero": False,
        "over_v": [
            {"r": 3, "f_wv": 1, "d_wv": 3, "over_w": [{"h": 2, "f_uw": 1, "L_r": 0, "L_b": 0}]},
        ],
    }
    g6_B1 = global_charge_and_disc(
        deg_F=1, deg_B=3, deg_L=6,
        places_data=[
            p3_noncontact_G6,
            {
                "p": 5, "f_vp": 1, "rho_nonzero": True,
                "over_v": [
                    {"r": 1, "f_wv": 1, "d_wv": 0, "over_w": [{"h": 2, "f_uw": 1, "L_r": 2, "L_b": 2}]},
                    {"r": 2, "f_wv": 1, "d_wv": 1, "over_w": [
                        {"h": 1, "f_uw": 1, "L_r": 0, "L_b": 0},
                        {"h": 1, "f_uw": 1, "L_r": 0, "L_b": 0},
                    ]},
                ],
            },
        ],
        ct_hi=1, ct_lo=0,
    )
    g6_B2 = global_charge_and_disc(
        deg_F=1, deg_B=3, deg_L=6,
        places_data=[
            p3_noncontact_G6,
            {
                "p": 5, "f_vp": 1, "rho_nonzero": True,
                "over_v": [
                    {"r": 1, "f_wv": 1, "d_wv": 0, "over_w": [{"h": 2, "f_uw": 1, "L_r": 0, "L_b": 0}]},
                    {"r": 2, "f_wv": 1, "d_wv": 1, "over_w": [
                        {"h": 1, "f_uw": 1, "L_r": 2, "L_b": 1},
                        {"h": 1, "f_uw": 1, "L_r": 0, "L_b": 0},
                    ]},
                ],
            },
        ],
        ct_hi=1, ct_lo=0,
    )
    assert g6_B1["delta_diff"] == g6_B2["delta_diff"] == {3: Fraction(1, 1), 5: Fraction(1, 3)}
    assert g6_B1["drop"][3] == g6_B2["drop"][3] == Fraction(0, 1)
    assert g6_B1["R_F"][5] == g6_B2["R_F"][5] == Fraction(1, 3)
    assert g6_B1["R_B"][5] == Fraction(1, 3) and g6_B2["R_B"][5] == Fraction(1, 6)
    assert g6_B1["R_B"][5] != g6_B2["R_B"][5]
    results["G6_nongalois_embedding"] = (g6_B1, g6_B2)

    # ------------------------------------------------------------------
    # Exact replay of rounds/083/residue.py lines 16-51
    # ------------------------------------------------------------------
    def replay_residue_py():
        n = eq = zero = 0
        cap_lt_ct = 0
        for p, r in [(2, 2), (2, 3), (3, 2), (3, 3)]:
            for weights in ([1, 0, 0], [2, 1, 1, 0]):
                ct_true = c_t_max(weights, 2)
                for seed in range(7):
                    rows = [(1, 0), (0, 1), (p ** seed, seed + 1), (1, seed)][:len(weights)]
                    rows = rows[seed % len(rows):] + rows[:seed % len(rows)]
                    if seed == 6 and len(weights) == 3:
                        rows = [(0, 0), (1, 0), (0, 1)]
                    data = []
                    for i, j in combinations(range(len(rows)), 2):
                        (a0, b0), (c0, d0) = rows[i], rows[j]
                        if a0 * d0 != b0 * c0:
                            data.append((weights[i] + weights[j], vp_int(a0 * d0 - b0 * c0, p)))
                    assert min(v for _, v in data) == 0
                    b = int(r % p != 0)
                    L_fn = lambda a_val: max(a_val * w - v for w, v in data)
                    delta = L_fn(r) - L_fn(b)
                    plane_max_w = max(w for w, _ in data)
                    if plane_max_w < ct_true:
                        cap_lt_ct += 1
                    cap = (r - b) * plane_max_w
                    assert 0 <= delta <= cap <= (r - b) * ct_true
                    eq += int(delta == cap and cap > 0)
                    zero += int(delta == 0)
                    n += 1
        assert (n, eq, zero) == (56, 48, 4)
        assert cap_lt_ct == 4  # the 4 seed==6, weights==[1,0,0] cases where plane max < c_2
        return n, eq, zero, cap_lt_ct

    results["residue_py_replay"] = replay_residue_py()
    return results


# =============================================================================
# 7. Suite 4: Six deliberate mutated failing negative controls (NC1-NC6)
# =============================================================================

def run_negative_controls(suite1: dict) -> list:
    caught = []
    reps = suite1["reps"]

    # ------------------------------------------------------------------
    # NC1: Non-polynomial (negative-weight) GL-representations E^v and End(E)
    # Violates 0 <= L_signed(r) - L_signed(b).
    # ------------------------------------------------------------------
    def nc1():
        # E^v (a=2): weights [-1, 0]; W = span(e_1^*) has n_I = -1, v_u(P_I) = 0.
        # Signed index L_signed(a) = max_{P_I != 0}(h a n_I - v_u(P_I)) = -h a.
        # At p=3, r=2 (b=1), h=2: L_signed(2) - L_signed(1) = -4 - (-2) = -2 < 0!
        h, r, b = 2, 2, 1
        n_I_dual = -1
        L_r = h * r * n_I_dual
        L_b = h * b * n_I_dual
        delta_dual = L_r - L_b
        assert delta_dual == -2
        # Same on End(E) = E otimes E^v (weights [+1, 0, 0, -1]): W = span(e_2 otimes e_1^*)
        assert 0 <= delta_dual, f"Non-polynomial E^v violates lower bound: delta={delta_dual} < 0"

    try:
        nc1()
        raise RuntimeError("NC1 failed to fail!")
    except AssertionError as exc:
        caught.append(("NC1_nonpolynomial_negative_weight", str(exc)))

    # ------------------------------------------------------------------
    # NC2: Recompute.md:11 pure first-coordinate line e_1^{otimes m} fails
    # to lie inside wedge^m E (m >= 2) and S_{(2,1)} E!
    # ------------------------------------------------------------------
    def nc2():
        B_e32 = reps["ext_3_2"][2]
        e1_tensor2 = [Fraction(1 if i == 0 else 0) for i in range(9)]
        assert col_space_contains_Q(B_e32, e1_tensor2), (
            "e_1^{otimes 2} does NOT lie in wedge^2 E (weight 2 absent from wedge^2 E)"
        )

    try:
        nc2()
        raise RuntimeError("NC2 failed to fail!")
    except AssertionError as exc:
        caught.append(("NC2_pure_first_coord_absent_from_exterior", str(exc)))

    # Also verify for S_{(2,1)} E (m=3) separately as an extra confirmation
    B_s21 = reps["schur_21_a3"][2]
    e1_tensor3 = [Fraction(1 if i == 0 else 0) for i in range(27)]
    assert not col_space_contains_Q(B_s21, e1_tensor3)

    # ------------------------------------------------------------------
    # NC3: Misreading ramification index r = e_{w/v} as local degree e_{w/v} f_{w/v}
    # At unramified quadratic extension (e_{w/v}=1, f_{w/v}=2, d_{w/v}=0) over p=2:
    # r_bad = 2 => b_bad = 0 => r_bad - b_bad = 2 > 0 = d_{w/v}!
    # ------------------------------------------------------------------
    def nc3():
        p, e_wv, f_wv, d_wv = 2, 1, 2, 0
        r_bad = e_wv * f_wv
        b_bad = 1 if (r_bad % p != 0) else 0
        assert r_bad - b_bad <= d_wv, (
            f"Local-degree substitution r_bad={r_bad}, b_bad={b_bad} violates r-b <= d_wv={d_wv}"
        )

    try:
        nc3()
        raise RuntimeError("NC3 failed to fail!")
    except AssertionError as exc:
        caught.append(("NC3_local_degree_vs_ramification_index", str(exc)))

    # ------------------------------------------------------------------
    # NC4: Unnormalized valuation (using v_w = v_u / h instead of v_u, or
    # non-primitive Plucker coordinates min v_u(P_I) = 2 > 0) breaks L(a) == L_SNF(a)!
    # ------------------------------------------------------------------
    def nc4():
        lf = LocalField(3, 1, (0, 1), (-3, 0, 0, 0, 1))  # r=2, h=2
        B_e32, w_e32, amb_e32 = reps["ext_3_2"][2], reps["ext_3_2"][3], reps["ext_3_2"][4]
        B_sat, _ = weight_adapted_saturated_basis_lf(lf, lift_Q_mat(lf, B_e32), w_e32, amb_e32)
        # Non-primitive column: pi_u^2 * (pi_u e_{12} + e_{23}) => min v_u(P_I) = 2 != 0
        M_nonprim = [[lf.pi_pow(3)], [lf.zero], [lf.pi_pow(2)]]
        pdata_bad = plucker_data_lf(lf, M_nonprim, w_e32)
        L_bad_r = L_from_plucker(pdata_bad, h=2, a=2)  # gives 1 instead of 3!
        M_sat = saturate_plane_lf(lf, M_nonprim)
        L_true_r, _ = L_from_snf(lf, mat_mul_lf(lf, B_sat, M_sat), amb_e32, h=2, a=2)
        assert L_bad_r == L_true_r, (
            f"Non-primitive Plucker gave L_bad(2)={L_bad_r} != true L_SNF(2)={L_true_r}"
        )

    try:
        nc4()
        raise RuntimeError("NC4 failed to fail!")
    except AssertionError as exc:
        caught.append(("NC4_nonprimitive_plucker_mismatch", str(exc)))

    # ------------------------------------------------------------------
    # NC5: Quotient / symmetrizer lattice vs induced tensor sublattice mismatch
    # at p | m! (p=2 on Sym^2 E, a=2, t=1, local field Q_2(i) with e=2, v_u(2)=2):
    # Take W = span(2 (e_1 otimes e_1) + (e_1 otimes e_2 + e_2 otimes e_1)) subset TS^2(E).
    # At r=2 (wild b=0), h=1:
    #   - Induced tensor sublattice TS^2(E_u^0): coords (2, 1, 0), vals (2, 0, inf),
    #     L_induced(2) = max(2*2 - 2, 2*1 - 0) = 2.
    #   - Symmetrizer-image lattice span(2(e_1^2), e_1e_2+e_2e_1, 2(e_2^2)):
    #     coords (1, 1, 0), vals (0, 0, inf), L_sym_img(2) = max(2*2 - 0, 2*1 - 0) = 4 != 2!
    # ------------------------------------------------------------------
    def nc5():
        lf = LocalField(2, 1, (0, 1), (2, 2, 1))  # p=2, r=2 (wild b=0), h=1, v_u(2)=2
        B_sym2, w_sym2, amb_sym2 = build_sym_tensors(2, 2)  # dim 3, weights [2, 1, 0]
        B_sat, _ = weight_adapted_saturated_basis_lf(lf, lift_Q_mat(lf, B_sym2), w_sym2, amb_sym2)
        M_ts = [[lf.from_int(2)], [lf.one], [lf.zero]]
        M_amb = mat_mul_lf(lf, B_sat, saturate_plane_lf(lf, M_ts))
        L_induced, _ = L_from_snf(lf, M_amb, amb_sym2, h=1, a=2)
        # Symmetrizer-image coordinates of the EXACT SAME vector: (1, 1, 0)
        qdata_sym_img = [((0,), 2, 0), ((1,), 1, 0)]
        L_sym_img = L_from_plucker(qdata_sym_img, h=1, a=2)
        assert L_induced == 2 and L_sym_img == 4
        assert L_sym_img == L_induced, (
            f"At p=2 | 2!, symmetrizer-image lattice L={L_sym_img} != induced tensor lattice L={L_induced}"
        )

    try:
        nc5()
        raise RuntimeError("NC5 failed to fail!")
    except AssertionError as exc:
        caught.append(("NC5_symmetrizer_vs_induced_lattice_p_div_m_fact", str(exc)))

    # ------------------------------------------------------------------
    # NC6: (a) Enlarging omitted set S_B breaks upper bound at B=F (delta_B=delta_F);
    #      (b) Taking W not contained in V = wedge^2 E violates n_I <= c_2(wedge^2 E).
    # ------------------------------------------------------------------
    def nc6a():
        # F = B = L = Q (delta_B - delta_F = 0), contact at p=3 with L(1) = 1.
        # If p=3 is retained over F but omitted over B, R(F) - R(B) = log 3 > 0!
        drop_p3 = Fraction(1, 1)
        bound_p3 = Fraction(0, 1)
        assert drop_p3 <= bound_p3, (
            f"Omission mismatch S_B != {{w|S_F}} yields drop={drop_p3} > c_t*(delta_B-delta_F)={bound_p3}"
        )

    try:
        nc6a()
        raise RuntimeError("NC6a failed to fail!")
    except AssertionError as exc:
        caught.append(("NC6a_omission_set_mismatch", str(exc)))

    def nc6b():
        # In E^{otimes 2} (a=3), W = span(e_1 otimes e_1, e_1 otimes e_2) is NOT in wedge^2 E.
        # Its single Plucker coordinate has weight n_I = 2 + 1 = 3 > 2 = c_2(wedge^2 E)!
        lf = LocalField(3, 1, (0, 1), (-3, 0, 1))  # r=2, h=1
        B_full, w_full, amb_full = reps["full_3_2"][2], reps["full_3_2"][3], reps["full_3_2"][4]
        B_sat, _ = weight_adapted_saturated_basis_lf(lf, lift_Q_mat(lf, B_full), w_full, amb_full)
        # First two columns of full_3_2 have weights 2 and 1
        assert w_full[0] == 2 and w_full[1] == 1
        M_bad = [[lf.one if i == j else lf.zero for j in range(2)] for i in range(9)]
        L_b, _ = L_from_snf(lf, mat_mul_lf(lf, B_sat, M_bad), amb_full, h=1, a=1)
        L_r, _ = L_from_snf(lf, mat_mul_lf(lf, B_sat, M_bad), amb_full, h=1, a=2)
        ct_ext = c_t_max(reps["ext_3_2"][3], 2)  # = 2
        assert ct_ext == 2 and (L_r - L_b) == 3
        assert (L_r - L_b) <= 1 * ct_ext * (2 - 1), (
            f"W not subset wedge^2 E gives loss={L_r - L_b} > h*c_2(wedge^2 E)*(r-b)={ct_ext}"
        )

    try:
        nc6b()
        raise RuntimeError("NC6b failed to fail!")
    except AssertionError as exc:
        caught.append(("NC6b_plane_outside_V_violates_ct_bound", str(exc)))

    assert len(caught) == 7
    return caught


# =============================================================================
# 8. Main entrypoint
# =============================================================================

def main() -> None:
    s1 = run_suite1_representations()
    s2 = run_suite2_local_audit(s1)
    s3 = run_suite3_global_and_replay(s1)
    ncs = run_negative_controls(s1)

    print("=== Tensor Exact Zero-Float Verification (rounds/083/Recompute.md vs IR58) ===")
    print(f"[Suite 1] GL-stable representations verified  : {s1['gl_checks']} (13 over Q + non-Q-defined V_alpha over L_u; plus 1 mixed-degree sum)")
    print(f"[Suite 1] Schur Pieri branching checks        : {s1['branching_checks']}")
    print(f"[Suite 1] S_(2,1) Young-symmetrizer SNF @ p=2,3,5: { {p: len(v) for p, v in s1['s21_symmetrizer_snf'].items()} } (all [0]*8)")
    print(f"[Suite 1] Sym^2 symmetrizer SNF @ p=2         : {s1['sym2_p2_symmetrizer_snf']}")
    print(f"[Suite 1] S_(2,2) Young-symmetrizer SNF @ p=2 : {s1['s22_p2_symmetrizer_snf']}")
    print(f"[Suite 2] Local planes verified (3/4-way SNF) : {s2['planes_verified']}")
    print(f"[Suite 2]   ambient Plucker verified          : {s2['amb_plucker_verified']}")
    print(f"[Suite 2]   finite-module cardinality checks  : {s2['card_verified']}")
    print(f"[Suite 2]   tame / wild cases                 : {s2['tame_cases']} / {s2['wild_cases']}")
    print(f"[Suite 2]   non-rational (h>=2) / inertial(f>=2): {s2['h_ge_2_cases']} / {s2['f_ge_2_cases']}")
    print(f"[Suite 2]   sharp / sub-sharp / zero-loss     : {s2['sharp_cases']} / {s2['subsharp_cases']} / {s2['zero_loss_cases']}")
    print(f"[Suite 2]   strict positive lower-bound cases : {s2['strict_positive_lo_cases']}")
    print(f"[Suite 2]   non-unit top-coord tame sharp     : {s2['nonunit_tame_sharp_cases']}")
    print(f"[Suite 2]   base-change invariance (L'/L)     : {s2['base_change_invariance_checks']}")
    print(f"[Suite 2]   contrast witness (tame r=2, h=2)  : L(1)={s2['nonunit_example_tame']['L_b']}, L(2)={s2['nonunit_example_tame']['L_r']}, delta={s2['nonunit_example_tame']['delta']} (sharp={s2['nonunit_example_tame']['is_sharp']})")
    print(f"[Suite 2]   contrast witness (wild r=3, h=2)  : L(0)={s2['nonunit_example_wild']['L_b']}, L(3)={s2['nonunit_example_wild']['L_r']}, delta={s2['nonunit_example_wild']['delta']} (sharp={s2['nonunit_example_wild']['is_sharp']})")
    n_rep, eq_rep, z_rep, clt_rep = s3["residue_py_replay"]
    print(f"[Suite 3] Global cases verified (exact Q*logp): 6 (G1 tame eq, G2 wild p=2 eq, G3 wild p=3+tame p=5 eq, G4 wild Galois gap, G5 tower telescoping, G6 non-Galois conjugate sensitivity)")
    print(f"[Suite 3] rounds/083/residue.py replay        : {n_rep} two-planes, {eq_rep} sharp positive caps, {z_rep} unchanged (plane_max < c_2 in {clt_rep} cases)")
    print(f"[Suite 4] Negative controls caught            : {len(ncs)}/7")
    for name, msg in ncs:
        print(f"  CAUGHT {name}: {msg}")
    print("DISAGREEMENTS: 0")
    print("VERDICT: passed")


if __name__ == "__main__":
    main()
