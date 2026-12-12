"""Exact stdlib-only zero-float verification of rounds/082/Visibility.md (A)
directly from IR56 Theorem 2 trace lattices, HQ1 graph intersections, and
IR55 §4.2 residue-field subspace recurrences.

Covers:
  - Nontrivial residue fields f >= 2 (up to f = 3) as well as f = 1;
  - Unramified (e = 1), tame ramified (e >= 2, p nmid e), and wildly ramified
    (p | e) local traits, including non-monomial Eisenstein polynomials with
    nontrivial unramified coefficients c_i in U \\ Z_p;
  - Marked (eps = 1) and unmarked (eps = 0) trace duals D_k^{tr}(eps);
  - All C-submodules J = pi^{-ell} C / C <= S_0(eps) for 0 <= ell <= d_C + eps,
    including ell > e where J tensor O_k has higher p-power torsion;
  - Three independent exact pipelines (direct trace-lattice quotient/kernel,
    direct HQ1 graph map restriction, and IR55 §4.2 kappa-subspace recurrence);
  - Dyadic p = 2 exact visibility threshold (t_k = 0 iff 2^k * ell <= e),
    quantitative lower bound (B), quadratic upper bound, sharp e = 2^s
    obstruction, odd-p bound, and truncated Comparison subtraction;
  - Six deliberate mutated negative controls that must raise AssertionError.

Zero floating-point numbers are used anywhere in this script.
"""

from collections import Counter
from fractions import Fraction
from functools import lru_cache
import itertools
import math


# ---------------------------------------------------------------------------
# Basic exact integer and p-adic helpers
# ---------------------------------------------------------------------------

def phi(p, j):
    """Euler totient phi(p^j) with convention phi(1) = 1."""
    assert j >= 0
    return 1 if j == 0 else p**(j - 1) * (p - 1)


def vp_int(p, n):
    """Exact p-adic valuation of a nonzero integer n."""
    assert isinstance(n, int) and n != 0
    v = 0
    n = abs(n)
    while n % p == 0:
        n //= p
        v += 1
    return v


def vp_frac(p, x):
    """Exact p-adic valuation of a nonzero Fraction x."""
    assert isinstance(x, Fraction) and x != 0
    return vp_int(p, x.numerator) - vp_int(p, x.denominator)


def frac_mod_pk(p, pk, x):
    """Reduce a p-integral Fraction x modulo p^k (pk = p**k)."""
    if isinstance(x, int):
        return x % pk
    assert isinstance(x, Fraction)
    assert x.denominator % p != 0, f"Non p-integral fraction {x} at p={p}"
    return (x.numerator * pow(x.denominator, -1, pk)) % pk


def ramanujan(p, i, m):
    """Trace_{O_i[1/p] / Q_p}(zeta_{p^i}^m) = Ramanujan sum c_{p^i}(m)."""
    if i == 0:
        return 1
    pi = p**i
    if m % pi == 0:
        return pi - p**(i - 1)
    if m % (p**(i - 1)) == 0:
        return -p**(i - 1)
    return 0


@lru_cache(maxsize=None)
def q_power_mod_phi(p, i, a):
    """Exact sparse integer coordinates of q^a in O_i = Z_p[q]/Phi_{p^i}(q).

    Basis of O_i is 1, q, ..., q^{phi(p^i) - 1}.
    """
    if i == 0:
        return ((0, 1),)
    pi = p**i
    a %= pi
    deg = phi(p, i)
    if a < deg:
        return ((a, 1),)
    step = p**(i - 1)
    return tuple((a - t * step, -1) for t in range(1, p))


def fp_rank(p, rows, ncols):
    """Exact F_p rank of a list of row vectors of length ncols."""
    pivots = {}
    for row in rows:
        v = [x % p for x in row]
        for c in range(ncols):
            w = v[c]
            if w:
                if c in pivots:
                    pv = pivots[c]
                    for j in range(c, ncols):
                        v[j] = (v[j] - w * pv[j]) % p
                else:
                    inv = pow(w, -1, p)
                    pivots[c] = [(x * inv) % p for x in v]
                    break
    return len(pivots)


def mat_mul_frac(A, B):
    """Exact matrix multiplication over Fraction."""
    m = len(A)
    k = len(B)
    n = len(B[0]) if B else 0
    out = [[Fraction(0)] * n for _ in range(m)]
    for i in range(m):
        Ai = A[i]
        Oi = out[i]
        for t in range(k):
            a = Ai[t]
            if a:
                Bt = B[t]
                for j in range(n):
                    b = Bt[j]
                    if b:
                        Oi[j] += a * b
    return out


def mat_inv_frac(A):
    """Exact matrix inverse over Fraction (Gauss-Jordan)."""
    n = len(A)
    aug = [
        [Fraction(A[i][j]) for j in range(n)]
        + [Fraction(1 if i == j else 0) for j in range(n)]
        for i in range(n)
    ]
    for col in range(n):
        piv = None
        for r in range(col, n):
            if aug[r][col] != 0:
                piv = r
                break
        assert piv is not None, "Singular matrix in mat_inv_frac"
        if piv != col:
            aug[col], aug[piv] = aug[piv], aug[col]
        inv_p = Fraction(1) / aug[col][col]
        row_c = aug[col]
        for j in range(col, 2 * n):
            row_c[j] *= inv_p
        for r in range(n):
            if r != col and aug[r][col] != 0:
                f = aug[r][col]
                row_r = aug[r]
                for j in range(col, 2 * n):
                    row_r[j] -= f * row_c[j]
    return [row[n:] for row in aug]


def bareiss_det_int(mat):
    """Exact integer determinant via Bareiss algorithm (cross-check for small N)."""
    n = len(mat)
    if n == 0:
        return 1
    if n == 1:
        return mat[0][0]
    a = [list(row) for row in mat]
    d = 1
    sign = 1
    for i in range(n - 1):
        piv = next((r for r in range(i, n) if a[r][i] != 0), None)
        if piv is None:
            return 0
        if piv != i:
            a[i], a[piv] = a[piv], a[i]
            sign = -sign
        top = a[i][i]
        for j in range(i + 1, n):
            aj = a[j]
            aji = aj[i]
            ai = a[i]
            for k in range(i + 1, n):
                num = top * aj[k] - aji * ai[k]
                q, rem = divmod(num, d)
                assert rem == 0
                aj[k] = q
        d = top
    return sign * a[-1][-1]


def p_local_snf_mod_pk(p, s, mat_int):
    """Exact p-local Smith Normal Form valuations (< s) over Z / p^s Z.

    Given an R x C integer matrix mat_int (already reduced or arbitrary ints),
    computes the exact multiset of p-adic valuations v_i in {0, ..., s-1}
    of its elementary divisors modulo p^s, plus the unimodular column transform
    V in GL_C(Z / p^s Z) (when requested via separate helper).
    """
    assert s >= 1
    pk = p**s
    R = len(mat_int)
    C = len(mat_int[0]) if R else 0
    A = [[x % pk for x in row] for row in mat_int]
    vals = []
    r0 = 0
    c0 = 0
    while r0 < R and c0 < C:
        # Find entry with minimum p-adic valuation (< s)
        best_v = s
        best_pos = None
        for r in range(r0, R):
            Ar = A[r]
            for c in range(c0, C):
                x = Ar[c]
                if x:
                    v = vp_int(p, x)
                    if v < best_v:
                        best_v = v
                        best_pos = (r, c)
                        if v == 0:
                            break
            if best_v == 0:
                break
        if best_pos is None:
            break
        pr, pc = best_pos
        if pr != r0:
            A[r0], A[pr] = A[pr], A[r0]
        if pc != c0:
            for r in range(r0, R):
                A[r][c0], A[r][pc] = A[r][pc], A[r][c0]
        piv = A[r0][c0]
        pv = p**best_v
        unit = piv // pv
        inv_u = pow(unit, -1, pk)
        Ar0 = A[r0]
        for c in range(c0, C):
            Ar0[c] = (Ar0[c] * inv_u) % pk
        assert Ar0[c0] == pv
        # Eliminate column c0 below r0
        for r in range(r0 + 1, R):
            x = A[r][c0]
            if x:
                assert x % pv == 0
                q = x // pv
                Ar = A[r]
                for c in range(c0, C):
                    Ar[c] = (Ar[c] - q * Ar0[c]) % pk
        # Eliminate row r0 to the right of c0
        for c in range(c0 + 1, C):
            x = Ar0[c]
            if x:
                assert x % pv == 0
                Ar0[c] = 0
        vals.append(best_v)
        r0 += 1
        c0 += 1
    return vals


def p_local_det_val(p, mat_frac):
    """Exact p-adic valuation of det(mat_frac) for a nonsingular p-integral matrix."""
    n = len(mat_frac)
    s = 16
    while True:
        pk = p**s
        mat_int = [[frac_mod_pk(p, pk, x) for x in row] for row in mat_frac]
        vals = p_local_snf_mod_pk(p, s, mat_int)
        if len(vals) == n and all(v < s for v in vals):
            return sum(vals)
        s *= 2
        assert s <= 2048, "Matrix appears singular in p_local_det_val"


def p_local_snf_with_col_ops(p, s, mat_int):
    """Exact p-local SNF over Z / p^s Z returning (vals, V) with U * A * V = D mod p^s.

    V is C x C unimodular over Z / p^s Z. Columns j of V satisfy:
      - for j < len(vals): A * V[:, j] has exact p-adic valuation vals[j] (< s);
      - for j >= len(vals): A * V[:, j] == 0 mod p^s.
    Consequently, the kernel of A: (Z/p^s Z)^C -> (Z/p^s Z)^R is generated by:
      - p^{s - vals[j]} * V[:, j]  for j < len(vals),
      - V[:, j]                    for j >= len(vals).
    """
    assert s >= 1
    pk = p**s
    R = len(mat_int)
    C = len(mat_int[0]) if R else 0
    A = [[x % pk for x in row] for row in mat_int]
    # Store V as list of columns for fast column operations
    V_cols = [[1 if i == j else 0 for i in range(C)] for j in range(C)]
    vals = []
    r0 = 0
    c0 = 0
    while r0 < R and c0 < C:
        best_v = s
        best_pos = None
        for r in range(r0, R):
            Ar = A[r]
            for c in range(c0, C):
                x = Ar[c]
                if x:
                    v = vp_int(p, x)
                    if v < best_v:
                        best_v = v
                        best_pos = (r, c)
                        if v == 0:
                            break
            if best_v == 0:
                break
        if best_pos is None:
            break
        pr, pc = best_pos
        if pr != r0:
            A[r0], A[pr] = A[pr], A[r0]
        if pc != c0:
            for r in range(r0, R):
                A[r][c0], A[r][pc] = A[r][pc], A[r][c0]
            V_cols[c0], V_cols[pc] = V_cols[pc], V_cols[c0]
        piv = A[r0][c0]
        pv = p**best_v
        unit = piv // pv
        inv_u = pow(unit, -1, pk)
        Ar0 = A[r0]
        for c in range(c0, C):
            Ar0[c] = (Ar0[c] * inv_u) % pk
        assert Ar0[c0] == pv
        # Eliminate column c0 below r0 (row operations, do not touch V)
        for r in range(r0 + 1, R):
            x = A[r][c0]
            if x:
                assert x % pv == 0
                q = x // pv
                Ar = A[r]
                for c in range(c0, C):
                    Ar[c] = (Ar[c] - q * Ar0[c]) % pk
        # Eliminate row r0 to the right of c0 (column operations, update V_cols!)
        for c in range(c0 + 1, C):
            x = Ar0[c]
            if x:
                assert x % pv == 0
                q = x // pv
                Ar0[c] = 0
                Vc0 = V_cols[c0]
                Vc = V_cols[c]
                for i in range(C):
                    Vc[i] = (Vc[i] - q * Vc0[i]) % pk
        vals.append(best_v)
        r0 += 1
        c0 += 1
    return vals, V_cols


# ---------------------------------------------------------------------------
# Exact local field trait C = U[pi]/(pi^e - p * sum c_i pi^i), U = Z_p[w]/(P(w))
# ---------------------------------------------------------------------------

def is_irreducible_mod_p(p, coeffs_low_to_high):
    """Check irreducibility of monic polynomial of degree f <= 3 over F_p.

    coeffs_low_to_high = [a_0, ..., a_{f-1}] represents T^f + sum_{i<f} a_i T^i.
    """
    f = len(coeffs_low_to_high)
    assert 1 <= f <= 3
    if f == 1:
        return True
    for x in range(p):
        val = pow(x, f, p)
        for i, a in enumerate(coeffs_low_to_high):
            val = (val + a * pow(x, i, p)) % p
        if val == 0:
            return False
    return True


class LocalTrait:
    """Exact local integer ring C over Z_p of residue degree f and ramification e.

    U = Z_p[w] / (w^f + sum_{s=0}^{f-1} p_u[s] w^s)
    C = U[pi] / (pi^e - p * sum_{b=0}^{e-1} c_b pi^b)
    Basis of C over Z_p: w^s * pi^b at index b*f + s (0 <= b < e, 0 <= s < f).
    """

    def __init__(self, p, u_poly, e, eis_coeffs, label):
        self.p = p
        self.u_poly = tuple(u_poly)  # [a_0, ..., a_{f-1}] for w^f + sum a_s w^s = 0
        self.f = len(u_poly)
        self.e = e
        self.d = e * self.f
        self.label = label
        assert is_irreducible_mod_p(p, self.u_poly), f"u_poly reducible mod {p}"
        assert len(eis_coeffs) == e
        # Each eis_coeffs[b] is a length-f integer tuple in U
        self.eis_coeffs = tuple(tuple(c) for c in eis_coeffs)
        for c in self.eis_coeffs:
            assert len(c) == self.f
        assert any(x % p != 0 for x in self.eis_coeffs[0]), "Not Eisenstein: p | c_0"

        # Precompute U multiplication table (length-f integer tuples)
        self.u_mul_mats = []
        for s in range(self.f):
            # Matrix of multiplication by w^s on U
            mat = [[0] * self.f for _ in range(self.f)]
            for t in range(self.f):
                vec = self._mul_u_basis_power(s + t)
                for r in range(self.f):
                    mat[r][t] = vec[r]
            self.u_mul_mats.append(mat)

        # Multiplication by w and by pi on C (exact integer d x d matrices)
        self.mat_w = self._build_mat_w()
        self.mat_pi = self._build_mat_pi()
        self.mat_pi_inv = mat_inv_frac(self.mat_pi)

        # Verify mat_pi * mat_pi_inv == I_d
        prod_check = mat_mul_frac(
            [[Fraction(x) for x in row] for row in self.mat_pi],
            self.mat_pi_inv,
        )
        for i in range(self.d):
            for j in range(self.d):
                assert prod_check[i][j] == (1 if i == j else 0)

        # Basis multiplication matrices on C: M_basis[idx] is mult by w^s pi^b
        self.mat_basis = [None] * self.d
        cur_pi = [[1 if i == j else 0 for j in range(self.d)] for i in range(self.d)]
        for b in range(self.e):
            cur = cur_pi
            for s in range(self.f):
                self.mat_basis[b * self.f + s] = cur
                if s + 1 < self.f:
                    cur = self._mat_mul_int(self.mat_w, cur)
            if b + 1 < self.e:
                cur_pi = self._mat_mul_int(self.mat_pi, cur_pi)

        # Exact field trace vector Tr(e_idx) and Gram matrix T_C[i][j] = Tr(e_i e_j)
        self.trace_basis = [
            sum(self.mat_basis[idx][r][r] for r in range(self.d))
            for idx in range(self.d)
        ]
        self.trace_gram = [[0] * self.d for _ in range(self.d)]
        for i in range(self.d):
            Mi = self.mat_basis[i]
            for j in range(self.d):
                # e_i * e_j is column j of Mi
                val = 0
                for r in range(self.d):
                    if Mi[r][j]:
                        val += Mi[r][j] * self.trace_basis[r]
                self.trace_gram[i][j] = val

        # Compute exact different exponent d_C from E'(pi) = e*pi^{e-1} - p*sum_{b>=1} b c_b pi^{b-1}
        eprime = [0] * self.d
        eprime[(self.e - 1) * self.f + 0] += self.e
        for b in range(1, self.e):
            for s in range(self.f):
                eprime[(b - 1) * self.f + s] -= self.p * b * self.eis_coeffs[b][s]
        self.d_C = self.val_pi_C(eprime)

        # Cross-check discriminant-different identity: v_p(det T_C) == f * d_C
        det_val_T = p_local_det_val(
            self.p, [[Fraction(x) for x in row] for row in self.trace_gram]
        )
        assert det_val_T == self.f * self.d_C, (
            f"Discriminant mismatch on {self.label}: v_p(det T_C)={det_val_T}, "
            f"f*d_C={self.f * self.d_C}"
        )
        if self.d <= 12:
            bdet = bareiss_det_int(self.trace_gram)
            assert vp_int(self.p, bdet) == det_val_T

        # Precompute residue field kappa = F_p[w]/(u_poly) operations
        self._init_kappa()

    def _mul_u_basis_power(self, k):
        """Return integer coordinates of w^k in basis 1, w, ..., w^{f-1}."""
        vec = [0] * self.f
        vec[0] = 1
        for _ in range(k):
            top = vec[-1]
            nxt = [0] + vec[:-1]
            if top:
                for s in range(self.f):
                    nxt[s] -= top * self.u_poly[s]
            vec = nxt
        return vec

    def _mat_mul_int(self, A, B):
        d = self.d
        out = [[0] * d for _ in range(d)]
        for i in range(d):
            Ai = A[i]
            Oi = out[i]
            for t in range(d):
                a = Ai[t]
                if a:
                    Bt = B[t]
                    for j in range(d):
                        b = Bt[j]
                        if b:
                            Oi[j] += a * b
        return out

    def _build_mat_w(self):
        d = self.d
        f = self.f
        M = [[0] * d for _ in range(d)]
        # w acts block-diagonally on each pi^b block
        Mw_u = self.u_mul_mats[1] if f > 1 else [[-self.u_poly[0]]]
        for b in range(self.e):
            off = b * f
            for r in range(f):
                for c in range(f):
                    M[off + r][off + c] = Mw_u[r][c]
        return M

    def _build_mat_pi(self):
        d = self.d
        f = self.f
        M = [[0] * d for _ in range(d)]
        for b in range(self.e - 1):
            for s in range(f):
                M[(b + 1) * f + s][b * f + s] = 1
        # pi * (w^s * pi^{e-1}) = p * sum_{b=0}^{e-1} (c_b * w^s) * pi^b
        for s in range(f):
            col = (self.e - 1) * f + s
            for b in range(self.e):
                cb = self.eis_coeffs[b]
                # multiply cb by w^s in U
                prod = [0] * f
                for t in range(f):
                    if cb[t]:
                        wt = self.u_mul_mats[s]
                        for r in range(f):
                            prod[r] += cb[t] * wt[r][t]
                for r in range(f):
                    M[b * f + r][col] += self.p * prod[r]
        return M

    def mul_C(self, x, y):
        """Multiply two integer vectors x, y in C."""
        out = [0] * self.d
        for i, xi in enumerate(x):
            if xi:
                Mi = self.mat_basis[i]
                for j, yj in enumerate(y):
                    if yj:
                        xy = xi * yj
                        for r in range(self.d):
                            if Mi[r][j]:
                                out[r] += xy * Mi[r][j]
        return out

    def pow_C(self, x, n):
        """Compute x^n in C (integer vector) via binary exponentiation."""
        res = [0] * self.d
        res[0] = 1
        base = list(x)
        while n > 0:
            if n & 1:
                res = self.mul_C(res, base)
            n >>= 1
            if n:
                base = self.mul_C(base, base)
        return res

    def pow_C_mod(self, x, n, mod):
        """Compute x^n mod `mod` in C/mod*C."""
        res = [0] * self.d
        res[0] = 1 % mod
        base = [c % mod for c in x]
        while n > 0:
            if n & 1:
                res = [c % mod for c in self.mul_C(res, base)]
            n >>= 1
            if n:
                base = [c % mod for c in self.mul_C(base, base)]
        return res

    def val_pi_C(self, x):
        """Exact pi-adic valuation of a nonzero integer vector x in C."""
        v = [Fraction(c) for c in x]
        assert any(c != 0 for c in v), "Zero element has infinite valuation"
        val = 0
        while True:
            # Check if v is p-integral and divisible by pi (i.e., pi^{-1} * v is p-integral)
            # First check if b=0 slice is divisible by p
            if all(v[s].numerator % self.p == 0 for s in range(self.f)):
                # Apply pi^{-1}
                nxt = [Fraction(0)] * self.d
                for r in range(self.d):
                    row = self.mat_pi_inv[r]
                    acc = Fraction(0)
                    for c in range(self.d):
                        if v[c] and row[c]:
                            acc += row[c] * v[c]
                    nxt[r] = acc
                assert all(c.denominator % self.p != 0 for c in nxt)
                v = nxt
                val += 1
            else:
                return val

    def mult_pi_pow_mat(self, m):
        """Exact Fraction d x d matrix of multiplication by pi^m (m in Z)."""
        res = [[Fraction(1 if i == j else 0) for j in range(self.d)] for i in range(self.d)]
        if m == 0:
            return res
        step = (
            [[Fraction(x) for x in row] for row in self.mat_pi]
            if m > 0
            else self.mat_pi_inv
        )
        k = abs(m)
        while k > 0:
            if k & 1:
                res = mat_mul_frac(res, step)
            k >>= 1
            if k:
                step = mat_mul_frac(step, step)
        return res

    # --- Exact residue field kappa = F_p[w]/(u_poly) and S = kappa[pi]/(pi^e) ---

    def _init_kappa(self):
        p = self.p
        f = self.f
        self.kappa_zero = (0,) * f
        self.kappa_one = (1,) + (0,) * (f - 1)
        # Enumerate all nonzero elements of kappa (f <= 3, p <= 5 => <= 125 elems)
        self.kappa_elems = list(itertools.product(range(p), repeat=f))

    def kappa_add(self, a, b):
        p = self.p
        return tuple((x + y) % p for x, y in zip(a, b))

    def kappa_sub(self, a, b):
        p = self.p
        return tuple((x - y) % p for x, y in zip(a, b))

    def kappa_mul(self, a, b):
        p = self.p
        f = self.f
        out = [0] * f
        for s in range(f):
            if a[s]:
                Ms = self.u_mul_mats[s]
                for t in range(f):
                    if b[t]:
                        ab = a[s] * b[t]
                        for r in range(f):
                            out[r] = (out[r] + ab * Ms[r][t]) % p
        return tuple(out)

    def kappa_pow(self, a, n):
        res = self.kappa_one
        base = a
        while n > 0:
            if n & 1:
                res = self.kappa_mul(res, base)
            n >>= 1
            if n:
                base = self.kappa_mul(base, base)
        return res

    def kappa_inv(self, a):
        assert any(a), "Division by zero in kappa"
        # a^{p^f - 2}
        inv = self.kappa_pow(a, self.p**self.f - 2)
        assert self.kappa_mul(a, inv) == self.kappa_one
        return inv

    def kappa_frob(self, a):
        return self.kappa_pow(a, self.p)

    def phi_S(self, y):
        """Frobenius y -> y^p on S = kappa[pi]/(pi^e), y is length-e tuple in kappa."""
        p = self.p
        e = self.e
        out = [self.kappa_zero] * e
        for b in range(e):
            if b * p < e and any(y[b]):
                out[b * p] = self.kappa_frob(y[b])
        return tuple(out)

    def rho_S(self, y):
        """Divided p-th power rho(y) = lift(y)^p / p mod p on ker(phi_S).

        Using pi^e = p * sum_{k=0}^{e-1} c_k pi^k:
        for y = sum y_b pi^b with p*b >= e whenever y_b != 0,
        rho(y) = sum_b y_b^p * pi^{p*b - e} * (sum_k bar(c_k) pi^k) mod pi^e.
        (Cross terms vanish mod p because v_pi(y_a^r y_b^{p-r}) >= e.)
        """
        p = self.p
        e = self.e
        assert self.phi_S(y) == (self.kappa_zero,) * e
        out = [self.kappa_zero] * e
        bar_c = [tuple(x % p for x in c) for c in self.eis_coeffs]
        for b in range(e):
            yb = y[b]
            if any(yb):
                assert b * p >= e
                yp = self.kappa_frob(yb)
                base_deg = b * p - e
                for k in range(e):
                    deg = base_deg + k
                    if deg < e and any(bar_c[k]):
                        out[deg] = self.kappa_add(
                            out[deg], self.kappa_mul(yp, bar_c[k])
                        )
        return tuple(out)

    def kappa_echelon(self, vecs):
        """Echelonize a list of length-e vectors over kappa in valuation order."""
        pivots = {}
        for v in vecs:
            cur = list(v)
            for b in range(self.e):
                if any(cur[b]):
                    if b in pivots:
                        pv = pivots[b]
                        coeff = cur[b]
                        for k in range(b, self.e):
                            cur[k] = self.kappa_sub(
                                cur[k], self.kappa_mul(coeff, pv[k])
                            )
                    else:
                        inv = self.kappa_inv(cur[b])
                        pivots[b] = tuple(
                            self.kappa_mul(inv, cur[k]) for k in range(self.e)
                        )
                        break
        return [pivots[b] for b in sorted(pivots)]

    def ir55_recurrence(self, j, m, drop_rho=False):
        """Pipeline 3: IR55 §4.2 kappa-subspace recurrence for R_j(m).

        Returns (R_j(m), A_list) where R_j(m) = f * sum_{i=0}^j phi(p^{j-i}) A_i.
        If drop_rho=True (negative control), omits rho(Y_i cap ker phi).
        """
        assert 0 <= m <= self.e
        # Y_0 = pi^{e-m} C / pC, kappa-basis: pi^{e-m}, ..., pi^{e-1}
        basis = []
        for b in range(self.e - m, self.e):
            v = [self.kappa_zero] * self.e
            v[b] = self.kappa_one
            basis.append(tuple(v))
        A_list = []
        rank_over_kappa = 0
        for i in range(j + 1):
            # Basis is already in valuation-order kappa-echelon form, so
            # basis elements with pivot < ceil(e/p) have nonzero phi,
            # and those with pivot >= ceil(e/p) span Y_i cap ker(phi).
            active = []
            ker_vecs = []
            for v in basis:
                pv = self.phi_S(v)
                if any(any(c) for c in pv):
                    active.append(pv)
                else:
                    ker_vecs.append(v)
            # Double-check kernel decomposition independently:
            # no nontrivial kappa-combination of active elements can vanish
            active_ech = self.kappa_echelon(active)
            A_i = len(active_ech)
            assert A_i == len(active), "Valuation-echelon basis split invariant failed"
            A_list.append(A_i)
            rank_over_kappa += phi(self.p, j - i) * A_i
            nxt = list(active_ech)
            if not drop_rho:
                for kv in ker_vecs:
                    nxt.append(self.rho_S(kv))
            basis = self.kappa_echelon(nxt)
        return self.f * rank_over_kappa, A_list


# ---------------------------------------------------------------------------
# Direct ghost-space q-Witt lattice engine (Pipelines 1 and 2)
# ---------------------------------------------------------------------------

class QWittTraceStage:
    """Exact rational ghost-space representation of W_k(C), J_k(eps), D_k^{tr}(eps).

    Ambient space V_k = prod_{i=0}^k (L tensor O_i[1/p]) of dim N_k = e * f * p^k.
    Block i has size d * phi(p^i) indexed by (a, idx) with 0 <= a < phi(p^i),
    0 <= idx < d = e * f.
    """

    def __init__(self, trait, k, eps):
        self.trait = trait
        self.p = trait.p
        self.e = trait.e
        self.f = trait.f
        self.d = trait.d
        self.k = k
        self.j = k - 1
        self.n = self.p**self.j
        self.eps = eps
        assert k >= 1 and eps in (0, 1)

        # Layer offsets in V_k
        self.layer_sizes = [self.d * phi(self.p, i) for i in range(k + 1)]
        self.layer_offsets = []
        off = 0
        for sz in self.layer_sizes:
            self.layer_offsets.append(off)
            off += sz
        self.N = off
        assert self.N == self.d * (self.p**k)
        self.M_top = self.layer_sizes[k]  # d * phi(p^k)

        # Precompute C powers needed for ghosts of basis elements w^s pi^b (b < e + eps)
        # Max exponent is p^k for tau_k(w^s pi^b) at layer i=0.
        self._build_basis_powers()

        # Build exact block-upper-triangular basis columns of M_k = W_k(C) and J_k(eps)
        self.M_cols = self._build_witt_basis(mark=0)
        self.J_cols = self._build_witt_basis(mark=eps)

        # Verify HQ1 index: v_p(det M_k) == e * f * sum_{r=0}^{k-1} p^r
        # Since M_cols is block upper triangular with diagonal blocks p^{k-r} I:
        expected_M_idx = self.d * sum(self.p**r for r in range(k))
        diag_val = sum((k - r) * self.layer_sizes[r] for r in range(k + 1))
        assert diag_val == expected_M_idx
        self._verify_block_upper_triangular()

        # Verify M_k and J_k(eps) are closed under multiplication by q (R_k-module closure!)
        self._verify_q_closure()
        # For small stages (N <= 24), verify full ring closure M_k * M_k <= M_k on all basis pairs
        self.ring_closure_checked = False
        if self.N <= 24:
            self._verify_ring_closure()
            self.ring_closure_checked = True

        # Build exact top multiplication matrix by theta_k = q^{p^{k-1}} - 1 on O_k
        self.theta_O_mat = self._build_theta_O_mat()

    def _build_basis_powers(self):
        """Cache (w^s pi^b)^{p^t} in C for 0 <= s < f, 0 <= b < e + eps, 0 <= t <= k."""
        self.elem_pow = {}
        for b in range(self.e + self.eps):
            for s in range(self.f):
                # Construct vector w^s * pi^b in C
                v = [0] * self.d
                v[0] = 1
                for _ in range(s):
                    # multiply by w
                    v = [
                        sum(self.trait.mat_w[r][c] * v[c] for c in range(self.d))
                        for r in range(self.d)
                    ]
                for _ in range(b):
                    v = [
                        sum(self.trait.mat_pi[r][c] * v[c] for c in range(self.d))
                        for r in range(self.d)
                    ]
                cur = v
                self.elem_pow[(b, s, 0)] = cur
                for t in range(1, self.k + 1):
                    cur = self.trait.pow_C(cur, self.p)
                    self.elem_pow[(b, s, t)] = cur

    def _witt_col_sparse(self, r, a, b, s, level=None):
        """Ghost coordinates of q^a V_p^{level-r} tau_r(w^s pi^b) as dict index -> int."""
        if level is None:
            level = self.k
        scale = self.p**(level - r)
        col = {}
        for i in range(r + 1):
            base_off = self.layer_offsets[i]
            c_vec = self.elem_pow[(b, s, r - i)]
            for qa, qsign in q_power_mod_phi(self.p, i, a):
                qs = scale * qsign
                idx0 = base_off + qa * self.d
                for idx, val in enumerate(c_vec):
                    if val:
                        pos = idx0 + idx
                        nv = col.get(pos, 0) + qs * val
                        if nv:
                            col[pos] = nv
                        elif pos in col:
                            del col[pos]
        return col

    def _build_witt_basis(self, mark):
        """Ordered basis columns matching ghost-block ordering (r, a, b_rel, s)."""
        cols = []
        for r in range(self.k + 1):
            for a in range(phi(self.p, r)):
                for b_rel in range(self.e):
                    b = b_rel + mark
                    for s in range(self.f):
                        cols.append(self._witt_col_sparse(r, a, b, s, level=self.k))
        assert len(cols) == self.N
        return cols

    def _verify_block_upper_triangular(self):
        """Verify M_cols is strictly block upper triangular with p^{k-r} I diagonal."""
        col_idx = 0
        for r in range(self.k + 1):
            off_r = self.layer_offsets[r]
            sz_r = self.layer_sizes[r]
            scale = self.p**(self.k - r)
            for local_i in range(sz_r):
                col = self.M_cols[col_idx]
                for pos, val in col.items():
                    assert pos < off_r + sz_r, "Non-upper-triangular entry in M_k"
                    if pos >= off_r:
                        assert pos == off_r + local_i and val == scale
                assert col.get(off_r + local_i, 0) == scale
                col_idx += 1

    def solve_in_M(self, vec_frac):
        """Exact back-substitution solving M_k * c = vec_frac over Fraction.

        Because M_k is block upper triangular with diagonal blocks p^{k-r} I,
        this is O(k * N) exact rational arithmetic with zero matrix inversion.
        """
        rem = [Fraction(x) for x in vec_frac]
        sol = [Fraction(0)] * self.N
        for r in range(self.k, -1, -1):
            off_r = self.layer_offsets[r]
            sz_r = self.layer_sizes[r]
            scale = Fraction(self.p**(self.k - r))
            for local_i in range(sz_r):
                pos = off_r + local_i
                val = rem[pos]
                if val != 0:
                    c = val / scale
                    sol[pos] = c
                    for p_idx, m_val in self.M_cols[pos].items():
                        rem[p_idx] -= c * m_val
            for local_i in range(sz_r):
                assert rem[off_r + local_i] == 0
        return sol

    def _verify_q_closure(self):
        """Verify q * M_k <= M_k and q * J_k(eps) <= J_k(eps) (R_k-module closure)."""
        for r in range(self.k + 1):
            a = phi(self.p, r) - 1
            for b in range(self.e):
                for s in range(self.f):
                    qcol = [Fraction(0)] * self.N
                    scale = self.p**(self.k - r)
                    for i in range(r + 1):
                        off_i = self.layer_offsets[i]
                        c_vec = self.elem_pow[(b, s, r - i)]
                        for qa, qsign in q_power_mod_phi(self.p, i, a + 1):
                            qs = scale * qsign
                            idx0 = off_i + qa * self.d
                            for idx, val in enumerate(c_vec):
                                if val:
                                    qcol[idx0 + idx] += qs * val
                    coords = self.solve_in_M(qcol)
                    assert all(c.denominator == 1 for c in coords), (
                        "M_k failed exact Z-closure under multiplication by q"
                    )
        if self.eps == 1:
            # Also verify q * J_k(1) <= J_k(1) via descending solution in J_cols
            pi_inv = self.trait.mat_pi_inv
            for r in range(self.k + 1):
                a = phi(self.p, r) - 1
                for b_rel in range(self.e):
                    b = b_rel + 1
                    for s in range(self.f):
                        rem = [Fraction(0)] * self.N
                        scale = self.p**(self.k - r)
                        for i in range(r + 1):
                            off_i = self.layer_offsets[i]
                            c_vec = self.elem_pow[(b, s, r - i)]
                            for qa, qsign in q_power_mod_phi(self.p, i, a + 1):
                                qs = scale * qsign
                                idx0 = off_i + qa * self.d
                                for idx, val in enumerate(c_vec):
                                    if val:
                                        rem[idx0 + idx] += qs * val
                        # Solve J_k(1) * c = rem from layer k down to 0
                        for lay in range(self.k, -1, -1):
                            off_l = self.layer_offsets[lay]
                            deg_l = phi(self.p, lay)
                            sc_l = Fraction(self.p**(self.k - lay))
                            for qa in range(deg_l):
                                base = off_l + qa * self.d
                                # rem[base : base+d] must lie in sc_l * pi * C
                                slice_v = [rem[base + idx] / sc_l for idx in range(self.d)]
                                # Multiply by pi^{-1} to recover C-coordinates
                                c_coords = []
                                for row_i in range(self.d):
                                    acc = Fraction(0)
                                    for col_j in range(self.d):
                                        if slice_v[col_j] and pi_inv[row_i][col_j]:
                                            acc += pi_inv[row_i][col_j] * slice_v[col_j]
                                    assert acc.denominator % self.p != 0, (
                                        "J_k(1) failed p-integral closure under multiplication by q"
                                    )
                                    c_coords.append(acc)
                                for idx, coeff in enumerate(c_coords):
                                    if coeff != 0:
                                        j_idx = base + idx
                                        for pos, jv in self.J_cols[j_idx].items():
                                            rem[pos] -= coeff * jv
                            for idx in range(self.layer_sizes[lay]):
                                assert rem[off_l + idx] == 0

    def _verify_ring_closure(self):
        """Verify M_k * M_k <= M_k by multiplying every pair of basis elements in ghost space."""
        d = self.d
        for c1 in range(self.N):
            col1 = self.M_cols[c1]
            # Split col1 into layer -> qa -> length-d vector
            by1 = [{} for _ in range(self.k + 1)]
            for pos, val in col1.items():
                for i in range(self.k, -1, -1):
                    if pos >= self.layer_offsets[i]:
                        qa, idx = divmod(pos - self.layer_offsets[i], d)
                        by1[i].setdefault(qa, [0] * d)[idx] += val
                        break
            for c2 in range(c1, self.N):
                col2 = self.M_cols[c2]
                by2 = [{} for _ in range(self.k + 1)]
                for pos, val in col2.items():
                    for i in range(self.k, -1, -1):
                        if pos >= self.layer_offsets[i]:
                            qa, idx = divmod(pos - self.layer_offsets[i], d)
                            by2[i].setdefault(qa, [0] * d)[idx] += val
                            break
                prod = [Fraction(0)] * self.N
                for i in range(self.k + 1):
                    if not by1[i] or not by2[i]:
                        continue
                    off_i = self.layer_offsets[i]
                    for qa1, v1 in by1[i].items():
                        for qa2, v2 in by2[i].items():
                            cv = self.trait.mul_C(v1, v2)
                            if any(cv):
                                for qa_out, qsign in q_power_mod_phi(self.p, i, qa1 + qa2):
                                    base = off_i + qa_out * d
                                    for idx, val in enumerate(cv):
                                        if val:
                                            prod[base + idx] += qsign * val
                coords = self.solve_in_M(prod)
                assert all(x.denominator == 1 for x in coords), (
                    f"M_k failed exact ring multiplication closure at ({c1}, {c2})"
                )

    def direct_cofiber_length(self):
        """Directly compute length_{Z_p}(Q_{k, k-1}) = length_{Z_p}(M_{k-1} / F(M_k)).

        Projects every basis vector of M_k to layers 0..k-1, expresses in M_{k-1} basis,
        and computes the exact p-local SNF index [M_{k-1} : F(M_k)].
        """
        N_low = self.d * self.n
        low_offsets = self.layer_offsets[:self.k]
        low_sizes = self.layer_sizes[:self.k]
        M_low_cols = []
        for r in range(self.k):
            for a in range(phi(self.p, r)):
                for b in range(self.e):
                    for s in range(self.f):
                        M_low_cols.append(
                            self._witt_col_sparse(r, a, b, s, level=self.j)
                        )

        def solve_low(vec_int):
            rem = [Fraction(x) for x in vec_int]
            sol = [0] * N_low
            for r in range(self.j, -1, -1):
                off_r = low_offsets[r]
                sz_r = low_sizes[r]
                scale = Fraction(self.p**(self.j - r))
                for local_i in range(sz_r):
                    pos = off_r + local_i
                    val = rem[pos]
                    if val != 0:
                        c = val / scale
                        assert c.denominator == 1, "F(M_k) not contained in M_{k-1}!"
                        ci = int(c)
                        sol[pos] = ci
                        for p_idx, m_val in M_low_cols[pos].items():
                            rem[p_idx] -= ci * m_val
                for local_i in range(sz_r):
                    assert rem[off_r + local_i] == 0
            return sol

        # Since V_p(M_{k-1}) <= M_k projects to p * M_{k-1}, F(M_k) contains p * M_{k-1}.
        # Thus Q_{k, k-1} = M_{k-1} / F(M_k) is killed by p and its length equals
        # N_low - rank_{F_p}(F(M_k) mod p M_{k-1}).
        # We verify this BOTH over Z / p^2 Z (confirming no p^2-torsion in Q_{k,k-1})
        # and via exact F_p rank!
        img_cols_mod_p2 = []
        p2 = self.p * self.p
        for col in self.M_cols:
            low_vec = [0] * N_low
            for pos, val in col.items():
                if pos < N_low:
                    low_vec[pos] = val
            c_low = solve_low(low_vec)
            img_cols_mod_p2.append([x % p2 for x in c_low])
        # Transpose to N_low x N matrix over Z / p^2 Z
        mat_p2 = [
            [img_cols_mod_p2[c][r] for c in range(self.N)]
            for r in range(N_low)
        ]
        snf_vals = p_local_snf_mod_pk(self.p, 2, mat_p2)
        assert len(snf_vals) == N_low and all(v in (0, 1) for v in snf_vals), (
            f"Q_{{k,k-1}} not killed by p! SNF vals={snf_vals}"
        )
        return sum(snf_vals)

    def _build_theta_O_mat(self):
        """Exact phi(p^k) x phi(p^k) integer matrix of mult by theta_k = q^{p^{k-1}} - 1 on O_k."""
        deg = phi(self.p, self.k)
        step = self.p**(self.k - 1)
        mat = [[0] * deg for _ in range(deg)]
        for a in range(deg):
            # theta_k * q^a = q^{a + p^{k-1}} - q^a mod Phi_{p^k}(q)
            mat[a][a] -= 1
            for qa, qsign in q_power_mod_phi(self.p, self.k, a + step):
                mat[qa][a] += qsign
        return mat

    # --- Pipeline 1: Direct trace pairing, D_k^{tr}(eps), and lattice quotients ---

    def _apply_G_to_sparse(self, sparse_vec):
        """Apply block-diagonal Gram matrix G of <x, y>_k = t_k Tr_k(x y) to a vector.

        On layer i, G^{(i)} = (1 / p^k) * (R^{(i)} tensor T_C).
        Returns dense integer vector representing p^k * (G * sparse_vec).
        """
        out = [0] * self.N
        TC = self.trait.trace_gram
        d = self.d
        # Group nonzero entries by layer i and q-index a
        by_layer = [{} for _ in range(self.k + 1)]
        for pos, val in sparse_vec.items():
            # Find layer
            for i in range(self.k, -1, -1):
                off_i = self.layer_offsets[i]
                if pos >= off_i:
                    qa, idx = divmod(pos - off_i, d)
                    by_layer[i].setdefault(qa, []).append((idx, val))
                    break
        for i in range(self.k + 1):
            if not by_layer[i]:
                continue
            off_i = self.layer_offsets[i]
            deg_i = phi(self.p, i)
            # First apply T_C to each nonzero qa slice
            tc_slices = {}
            for qa, pairs in by_layer[i].items():
                vec_tc = [0] * d
                for r in range(d):
                    Tr = TC[r]
                    acc = 0
                    for idx, val in pairs:
                        if Tr[idx]:
                            acc += Tr[idx] * val
                    vec_tc[r] = acc
                tc_slices[qa] = vec_tc
            # Now apply Ramanujan matrix R^{(i)}_{a', a} = c_{p^i}(a' + a)
            for a_out in range(deg_i):
                base_out = off_i + a_out * d
                for a_in, vec_tc in tc_slices.items():
                    ram = ramanujan(self.p, i, a_out + a_in)
                    if ram:
                        for r in range(d):
                            if vec_tc[r]:
                                out[base_out + r] += ram * vec_tc[r]
        return out

    def verify_ir56_trace_dual(self):
        """Directly verify IR56 Theorem 1 and Theorem 2 trace-dual lattice equalities.

        1. Check B_pair = J^T * G * M is p-integral (M_k <= D_k^{tr}(eps)) and
           v_p(det B_pair) == f * p^k * (d_C + eps) (IR56 Thm 1).
        2. Check ker(F: D_k^{tr}(eps) -> D_{k-1}^{tr}(eps)) == 0 x theta_k (D_0^{tr}(eps) tensor O_k)
           as an exact Z_p-lattice equality (IR56 Thm 2).
        3. Check 0 x theta_k (C tensor O_k) <= M_k (well-definedness of alpha).
        """
        pk = self.p**self.k
        # 1. Compute B_pair = J^T * G * M (N x N)
        GM_scaled = [self._apply_G_to_sparse(col) for col in self.M_cols]  # cols of p^k * G * M
        B_pair = [[Fraction(0)] * self.N for _ in range(self.N)]
        for row_i, jcol in enumerate(self.J_cols):
            for col_j in range(self.N):
                gm = GM_scaled[col_j]
                acc = 0
                for pos, jv in jcol.items():
                    if gm[pos]:
                        acc += jv * gm[pos]
                assert acc % pk == 0, "Trace pairing not integral on M_k x J_k(eps)!"
                B_pair[row_i][col_j] = Fraction(acc // pk)
        v_det = p_local_det_val(self.p, B_pair)
        expected_len = self.f * pk * (self.trait.d_C + self.eps)
        assert v_det == expected_len, (
            f"IR56 Thm 1 length mismatch: got {v_det}, expected {expected_len}"
        )
        if self.N <= 16:
            int_B = [[int(x) for x in row] for row in B_pair]
            assert vp_int(self.p, bareiss_det_int(int_B)) == v_det

        # 2. Directly build W_top = bottom M_top x M_top block of J^T * G
        # and verify top (N - M_top) rows of (J^T * G)[:, top_block] vanish identically.
        off_top = self.layer_offsets[self.k]
        M_top = self.M_top
        W_top = [[Fraction(0)] * M_top for _ in range(M_top)]
        for col_local in range(M_top):
            g_col = self._apply_G_to_sparse({off_top + col_local: 1})
            for row_i in range(self.N - M_top):
                acc = 0
                for pos, jv in self.J_cols[row_i].items():
                    acc += jv * g_col[pos]
                assert acc == 0
            for row_local in range(M_top):
                row_i = off_top + row_local
                acc = 0
                for pos, jv in self.J_cols[row_i].items():
                    acc += jv * g_col[pos]
                W_top[row_local][col_local] = Fraction(acc, pk)

        # Build U_dual = basis of theta_k * (pi^{-(d_C + eps)} C tensor O_k) in top block
        U_dual = self._build_top_sublattice_cols(
            ell=self.trait.d_C + self.eps, mult_mat_O=self.theta_O_mat
        )
        # Check P_dual = W_top * U_dual is in GL_{M_top}(Z_p)
        P_dual = mat_mul_frac(W_top, U_dual)
        for row in P_dual:
            for x in row:
                assert x.denominator % self.p != 0, (
                    "theta_k * D^{>} failed integrality against J_k(eps)!"
                )
        v_dual = p_local_det_val(self.p, P_dual)
        assert v_dual == 0, f"ker(F: D_k -> D_{{k-1}}) != theta_k D^>: index {v_dual}"

        # 3. Check 0 x theta_k (C tensor O_k) <= M_k
        U_0 = self._build_top_sublattice_cols(ell=0, mult_mat_O=self.theta_O_mat)
        for col_j in range(M_top):
            full_v = [Fraction(0)] * off_top + [U_0[r][col_j] for r in range(M_top)]
            coords = self.solve_in_M(full_v)
            assert all(c.denominator % self.p != 0 for c in coords), (
                "theta_k (C tensor O_k) not contained in M_k!"
            )

        return v_det, M_top

    def _build_top_sublattice_cols(self, ell, mult_mat_O):
        """M_top x M_top Fraction matrix of columns for (mult_mat_O) * (pi^{-ell} C tensor O_k).

        Column (a, idx) is (mult_mat_O * q^a) tensor (pi^{-ell} * e_idx) in top block.
        """
        deg = phi(self.p, self.k)
        d = self.d
        M_top = self.M_top
        pi_neg_ell = self.trait.mult_pi_pow_mat(-ell)
        cols = [[Fraction(0)] * M_top for _ in range(M_top)]
        for a in range(deg):
            for idx in range(d):
                col_i = a * d + idx
                for qa in range(deg):
                    om = mult_mat_O[qa][a]
                    if om:
                        base_r = qa * d
                        for r in range(d):
                            val = pi_neg_ell[r][idx]
                            if val:
                                cols[base_r + r][col_i] += om * val
        return cols

    def direct_image_and_kernel(self, ell, mult_mat_O=None):
        """Pipeline 1: Direct trace-lattice computation of alpha(J tensor O_k) and K cap (J tensor O_k).

        Computes directly on lattices in V_k (NO HQ1 shortcut, NO Visibility shortcut):
          1. C_ell = M_k^{-1} * (0 x mult_mat_O(pi^{-ell} C tensor O_k))
          2. Exact p-local invariant factors and Z_p-length of
             alpha(J tensor O_k) = (M_k + U_ell) / M_k
          3. Exact p-local kernel K_direct(ell) = {x in pi^{-ell} D / D : mult_mat_O(x) in M_k}
             together with direct verification of its invariant factors and length.
        """
        if mult_mat_O is None:
            mult_mat_O = self.theta_O_mat
        off_top = self.layer_offsets[self.k]
        M_top = self.M_top
        U_ell = self._build_top_sublattice_cols(ell=ell, mult_mat_O=mult_mat_O)

        # Solve M_k * C_ell = [0; U_ell]
        C_cols = []
        max_neg_v = 0
        for col_j in range(M_top):
            full_v = [Fraction(0)] * off_top + [U_ell[r][col_j] for r in range(M_top)]
            c = self.solve_in_M(full_v)
            C_cols.append(c)
            for x in c:
                if x != 0:
                    vx = vp_frac(self.p, x)
                    if -vx > max_neg_v:
                        max_neg_v = -vx

        # Exponent bound for J tensor O_k = (pi^{-ell} C / C) tensor O_k is ceil(ell / e)
        exp_J = (ell + self.e - 1) // self.e if ell > 0 else 0
        s = max(max_neg_v, exp_J, 1)
        ps = self.p**s

        # Build integer matrix A_mod = (p^s * C_ell) mod p^s (size N x M_top)
        A_mod = [[0] * M_top for _ in range(self.N)]
        for col_j in range(M_top):
            c = C_cols[col_j]
            for r in range(self.N):
                if c[r] != 0:
                    A_mod[r][col_j] = frac_mod_pk(self.p, ps, c[r] * ps)

        # Exact p-local SNF with column transforms V_cols
        vals, V_cols = p_local_snf_with_col_ops(self.p, s, A_mod)

        # Image invariant factors of (Z_p^N + C_ell Z_p^{M_top}) / Z_p^N are p^{s - v}
        img_exps = sorted([s - v for v in vals if v < s], reverse=True)
        img_len = sum(img_exps)

        # Direct kernel computation inside J tensor O_k = Z_p^{M_top} / T_{pi^ell} Z_p^{M_top}:
        # Kernel of C_ell mod Z_p^N is spanned over Z_p by:
        #   - p^{s - vals[j]} * V_cols[j]   for j < len(vals)
        #   - V_cols[j]                     for j >= len(vals)
        #   - p^s * e_i                     (automatic since s >= exp_J => p^s Z_p^{M_top} <= T_{pi^ell} Z_p^{M_top})
        ker_gens = []
        for idx_c in range(M_top):
            scale = self.p**(s - vals[idx_c]) if idx_c < len(vals) else 1
            gen = [(scale * x) % ps for x in V_cols[idx_c]]
            ker_gens.append(gen)

        # Express ker_gens in the basis of D = C tensor O_k via T_{pi^{-ell}}:
        # Note: a vector u in Z_p^{M_top} represents sum u_{a,i} (q^a tensor pi^{-ell} e_i)
        # in pi^{-ell} D. It lies in D iff T_{pi^{-ell}} u is p-integral!
        # Equivalently, its image in (pi^{-ell} D) / D is represented by T_{pi^{-ell}} u mod Z_p^{M_top}.
        pi_neg_ell = self.trait.mult_pi_pow_mat(-ell)
        deg = phi(self.p, self.k)
        d = self.d
        K_mat = [[0] * len(ker_gens) for _ in range(M_top)]
        for g_idx, gen in enumerate(ker_gens):
            for a in range(deg):
                base = a * d
                for r in range(d):
                    acc = Fraction(0)
                    for c in range(d):
                        if gen[base + c] and pi_neg_ell[r][c]:
                            acc += pi_neg_ell[r][c] * gen[base + c]
                    if acc != 0:
                        K_mat[base + r][g_idx] = frac_mod_pk(self.p, ps, acc * ps)
        ker_snf = p_local_snf_mod_pk(self.p, s, K_mat)
        ker_exps = sorted([s - v for v in ker_snf if v < s], reverse=True)
        ker_len = sum(ker_exps)

        # Fundamental exactness check: length(img) + length(ker) == length(J tensor O_k)
        expected_dom_len = self.f * ell * deg
        assert img_len + ker_len == expected_dom_len, (
            f"Domain exactness failed at ell={ell}: img={img_len}, ker={ker_len}, dom={expected_dom_len}"
        )

        t_k = Fraction(img_len, self.f * deg)
        return {
            "img_len": img_len,
            "img_exps": img_exps,
            "ker_len": ker_len,
            "ker_exps": ker_exps,
            "t_k": t_k,
        }

    def direct_truncation_quotient(self, c_len, ell_len):
        """Directly compute length_Zp((M_k + U_ell) / (M_k + U_c)) / (f * phi(p^k))."""
        assert 0 <= c_len <= ell_len
        off_top = self.layer_offsets[self.k]
        M_top = self.M_top
        U_c = self._build_top_sublattice_cols(ell=c_len, mult_mat_O=self.theta_O_mat)
        U_ell = self._build_top_sublattice_cols(ell=ell_len, mult_mat_O=self.theta_O_mat)

        # Work in coordinates of M_k: L_c = Z_p^N + C_c Z_p^{M_top}, L_ell = Z_p^N + C_ell Z_p^{M_top}.
        # Check L_c <= L_ell and compute index directly via Z_p-lengths mod M_k,
        # AND independently via a combined generator matrix for L_c and L_ell.
        C_c = []
        C_ell = []
        max_neg = 1
        for col_j in range(M_top):
            vc = self.solve_in_M(
                [Fraction(0)] * off_top + [U_c[r][col_j] for r in range(M_top)]
            )
            vl = self.solve_in_M(
                [Fraction(0)] * off_top + [U_ell[r][col_j] for r in range(M_top)]
            )
            C_c.append(vc)
            C_ell.append(vl)
            for x in vc + vl:
                if x != 0:
                    max_neg = max(max_neg, -vp_frac(self.p, x))
        s = max(max_neg, 1)
        ps = self.p**s
        # Check L_c <= L_ell by verifying span(C_c, C_ell) has same length mod M_k as span(C_ell)
        A_ell = [
            [frac_mod_pk(self.p, ps, C_ell[j][r] * ps) for j in range(M_top)]
            for r in range(self.N)
        ]
        A_c = [
            [frac_mod_pk(self.p, ps, C_c[j][r] * ps) for j in range(M_top)]
            for r in range(self.N)
        ]
        A_both = [A_ell[r] + A_c[r] for r in range(self.N)]
        len_ell = sum(s - v for v in p_local_snf_mod_pk(self.p, s, A_ell) if v < s)
        len_c = sum(s - v for v in p_local_snf_mod_pk(self.p, s, A_c) if v < s)
        len_both = sum(s - v for v in p_local_snf_mod_pk(self.p, s, A_both) if v < s)
        assert len_both == len_ell, "Nesting M_k + U_c <= M_k + U_ell failed!"
        return Fraction(len_ell - len_c, self.f * phi(self.p, self.k))

    # --- Pipeline 2: Direct HQ1 graph map gamma_k: E_k -> B_k = W_{k-1}(C) / p ---

    def hq1_restricted_ranks(self):
        """Pipeline 2: Directly build gamma_k: E_k -> W_{k-1}(C)/p from HQ1 formula
        gamma_k(q^a * w^s pi^b) = q^a tau_{k-1}((w^s pi^b)^p) mod p W_{k-1}(C).

        Returns list R_j_hq1[0..e] for Y = pi^{e-m} C / pC (0 <= m <= e).
        """
        # Lower stage W_{k-1}(C) has dimension N_low = d * p^{k-1} = d * n
        N_low = self.d * self.n
        low_offsets = self.layer_offsets[:self.k]
        low_sizes = self.layer_sizes[:self.k]
        assert sum(low_sizes) == N_low

        # Build basis columns of W_{k-1}(C) (same ghost formulas at level j = k-1)
        M_low_cols = []
        for r in range(self.k):
            for a in range(phi(self.p, r)):
                for b in range(self.e):
                    for s in range(self.f):
                        M_low_cols.append(
                            self._witt_col_sparse(r, a, b, s, level=self.j)
                        )
        assert len(M_low_cols) == N_low

        def solve_in_M_low_mod_p(vec_int):
            rem = [Fraction(x) for x in vec_int]
            sol = [0] * N_low
            for r in range(self.j, -1, -1):
                off_r = low_offsets[r]
                sz_r = low_sizes[r]
                scale = Fraction(self.p**(self.j - r))
                for local_i in range(sz_r):
                    pos = off_r + local_i
                    val = rem[pos]
                    if val != 0:
                        c = val / scale
                        assert c.denominator == 1, "gamma_k image not in W_{k-1}(C)!"
                        ci = int(c)
                        sol[pos] = ci % self.p
                        for p_idx, m_val in M_low_cols[pos].items():
                            rem[p_idx] -= ci * m_val
                for local_i in range(sz_r):
                    assert rem[off_r + local_i] == 0
            return sol

        # Compute image vector in W_{k-1}(C)/p for each basis element (b, s, a) of E_k
        # where 0 <= b < e, 0 <= s < f, 0 <= a < n = p^{k-1}.
        cols_by_b = [[] for _ in range(self.e)]
        for b in range(self.e):
            for s in range(self.f):
                for a in range(self.n):
                    # Ghost of q^a * tau_{k-1}((w^s pi^b)^p) at layer i (0 <= i <= j)
                    # is q^a * (w^s pi^b)^{p^{j - i + 1}} = q^a * (w^s pi^b)^{p^{k - i}}
                    vec = [0] * N_low
                    for i in range(self.k):
                        off_i = low_offsets[i]
                        c_vec = self.elem_pow[(b, s, self.k - i)]
                        for qa, qsign in q_power_mod_phi(self.p, i, a):
                            idx0 = off_i + qa * self.d
                            for idx, val in enumerate(c_vec):
                                if val:
                                    vec[idx0 + idx] += qsign * val
                    cols_by_b[b].append(solve_in_M_low_mod_p(vec))

        # Accumulate pivots in descending uniformizer exponent b = e-1, e-2, ..., 0
        # so after adding b = e-m we have the exact F_p-rank on Y = pi^{e-m} C / pC!
        pivots = {}
        ranks = [0]
        for b in range(self.e - 1, -1, -1):
            for col in cols_by_b[b]:
                v = list(col)
                for c in range(N_low):
                    w = v[c]
                    if w:
                        if c in pivots:
                            pv = pivots[c]
                            for idx in range(c, N_low):
                                v[idx] = (v[idx] - w * pv[idx]) % self.p
                        else:
                            inv = pow(w, -1, self.p)
                            pivots[c] = [(x * inv) % self.p for x in v]
                            break
            ranks.append(len(pivots))
        assert len(ranks) == self.e + 1
        return ranks


# ---------------------------------------------------------------------------
# Suite builder and verification runner
# ---------------------------------------------------------------------------

def build_trait_suite():
    """Construct diverse local traits covering f=1,2,3; unramified, tame, wild;
    monomial and non-monomial Eisenstein polynomials with nontrivial U-coeffs.
    """
    traits = []

    # --- p = 2, f = 1 ---
    traits.append(LocalTrait(2, [0], 1, [[1]], "p2_f1_e1_unram"))
    traits.append(LocalTrait(2, [0], 2, [[1], [0]], "p2_f1_e2_wild_mono"))
    traits.append(LocalTrait(2, [0], 2, [[1], [1]], "p2_f1_e2_wild_nonmono"))
    traits.append(LocalTrait(2, [0], 3, [[1], [0], [0]], "p2_f1_e3_tame_mono"))
    traits.append(LocalTrait(2, [0], 3, [[1], [1], [0]], "p2_f1_e3_tame_nonmono"))
    traits.append(LocalTrait(2, [0], 4, [[1], [0], [0], [0]], "p2_f1_e4_wild_mono"))
    traits.append(LocalTrait(2, [0], 4, [[1], [1], [0], [0]], "p2_f1_e4_wild_nonmono"))
    traits.append(LocalTrait(2, [0], 6, [[1], [0], [1], [0], [0], [0]], "p2_f1_e6_wild_mixed"))
    traits.append(LocalTrait(2, [0], 8, [[1], [0], [0], [0], [0], [0], [0], [0]], "p2_f1_e8_wild_sharp"))

    # --- p = 2, f = 2 (U = Z_2[w]/(w^2 + w + 1)) ---
    traits.append(LocalTrait(2, [1, 1], 1, [[1, 0]], "p2_f2_e1_unram"))
    traits.append(LocalTrait(2, [1, 1], 2, [[0, 1], [0, 0]], "p2_f2_e2_wild_c0w"))
    traits.append(LocalTrait(2, [1, 1], 2, [[1, 1], [0, 1]], "p2_f2_e2_wild_nonmono_U"))
    traits.append(LocalTrait(2, [1, 1], 3, [[0, 1], [1, 1], [0, 0]], "p2_f2_e3_tame_U"))
    traits.append(LocalTrait(2, [1, 1], 4, [[0, 1], [0, 0], [0, 0], [0, 0]], "p2_f2_e4_wild_mono_U"))
    traits.append(LocalTrait(2, [1, 1], 4, [[1, 0], [0, 1], [0, 0], [0, 0]], "p2_f2_e4_wild_nonmono_U"))

    # --- p = 2, f = 3 (U = Z_2[w]/(w^3 + w + 1)) ---
    traits.append(LocalTrait(2, [1, 1, 0], 2, [[0, 1, 0], [1, 0, 1]], "p2_f3_e2_wild_U"))
    traits.append(LocalTrait(2, [1, 1, 0], 3, [[0, 0, 1], [0, 1, 0], [0, 0, 0]], "p2_f3_e3_tame_U"))

    # --- p = 3, f = 1 ---
    traits.append(LocalTrait(3, [0], 1, [[1]], "p3_f1_e1_unram"))
    traits.append(LocalTrait(3, [0], 2, [[1], [0]], "p3_f1_e2_tame"))
    traits.append(LocalTrait(3, [0], 3, [[1], [0], [0]], "p3_f1_e3_wild_mono"))
    traits.append(LocalTrait(3, [0], 3, [[1], [1], [0]], "p3_f1_e3_wild_nonmono"))
    traits.append(LocalTrait(3, [0], 4, [[1], [1], [0], [0]], "p3_f1_e4_tame_nonmono"))

    # --- p = 3, f = 2 (U = Z_3[w]/(w^2 + 1)) ---
    traits.append(LocalTrait(3, [1, 0], 1, [[1, 0]], "p3_f2_e1_unram"))
    traits.append(LocalTrait(3, [1, 0], 2, [[1, 1], [0, 1]], "p3_f2_e2_tame_U"))
    traits.append(LocalTrait(3, [1, 0], 3, [[0, 1], [0, 0], [0, 0]], "p3_f2_e3_wild_mono_U"))
    traits.append(LocalTrait(3, [1, 0], 3, [[1, 1], [0, 1], [0, 0]], "p3_f2_e3_wild_nonmono_U"))

    # --- p = 3, f = 3 (U = Z_3[w]/(w^3 - w + 1)) ---
    traits.append(LocalTrait(3, [1, -1, 0], 2, [[0, 1, 0], [1, 0, 1]], "p3_f3_e2_tame_U"))

    # --- p = 5, f = 1 and f = 2 (U = Z_5[w]/(w^2 - 2)) ---
    traits.append(LocalTrait(5, [0], 2, [[1], [0]], "p5_f1_e2_tame"))
    traits.append(LocalTrait(5, [0], 5, [[1], [1], [0], [0], [0]], "p5_f1_e5_wild_nonmono"))
    traits.append(LocalTrait(5, [-2, 0], 2, [[1, 2], [0, 1]], "p5_f2_e2_tame_U"))

    return traits


def max_k_for_trait(trait):
    """Choose max cyclotomic level k keeping exact N_k = e * f * p^k fast."""
    if trait.p == 2:
        if trait.d <= 4:
            return 4  # N_k <= 64
        if trait.d <= 8:
            return 4 if trait.e == 8 else 3  # e=8,f=1 reaches k=4 (N=128) for 2^4*1>8!
        return 3
    if trait.p == 3:
        if trait.d <= 4:
            return 2  # N_k <= 36
        if trait.d <= 6:
            return 2  # N_k <= 54
        return 1
    # p = 5
    return 1


def run_positive_suite():
    traits = build_trait_suite()
    stats = Counter()
    witness_records = []

    for trait in traits:
        k_max = max_k_for_trait(trait)
        for k in range(1, k_max + 1):
            j = k - 1
            n = trait.p**j
            for eps in (0, 1):
                # Skip duplicate trace-dual stage check only if huge? No, run both eps=0,1!
                # For N_k = 128 (p2_f1_e8_wild_sharp, k=4), run eps=1 (and eps=0) directly!
                stage = QWittTraceStage(trait, k, eps)
                stats["stages_verified"] += 1
                if trait.f >= 2:
                    stats["stages_f_ge_2"] += 1
                if trait.e >= 2 and trait.e % trait.p != 0:
                    stats["stages_tame"] += 1
                if trait.e % trait.p == 0:
                    stats["stages_wild"] += 1

                if stage.ring_closure_checked:
                    stats["ring_closure_stages"] += 1

                # Verify IR56 Theorem 1 & Theorem 2 trace-dual lattice equalities
                stage.verify_ir56_trace_dual()
                stats["ir56_trace_dual_checks"] += 1

                # Directly compute outer cofiber length Q_{k, k-1} = M_{k-1} / F(M_k)
                q_cofib_len = stage.direct_cofiber_length()
                stats["cofiber_checks"] += 1

                # Pipeline 2: HQ1 restricted ranks R_j^{HQ1}(0..e)
                R_hq1 = stage.hq1_restricted_ranks()

                # Verify IR56 Theorem 2 equality of outer Tor lengths:
                # length(Q_{k,k-1}) == f*n*e - R_j(e)
                assert q_cofib_len == trait.f * n * trait.e - R_hq1[trait.e], (
                    f"IR56 Thm 2 outer length mismatch on {trait.label} k={k}: "
                    f"Q={q_cofib_len} vs ker_gamma={trait.f * n * trait.e - R_hq1[trait.e]}"
                )

                # Pipeline 3: IR55 §4.2 recurrence R_j^{rec}(0..e)
                R_rec = []
                A_table = []
                for m in range(trait.e + 1):
                    r_val, a_list = trait.ir55_recurrence(j, m)
                    R_rec.append(r_val)
                    A_table.append(a_list)
                    assert r_val == R_hq1[m], (
                        f"HQ1 vs IR55 mismatch on {trait.label} k={k} m={m}: "
                        f"HQ1={R_hq1[m]} vs rec={r_val}"
                    )

                # Test EVERY C-submodule J = pi^{-ell} C / C <= S_0(eps)
                t_by_ell = {}
                for ell in range(trait.d_C + eps + 1):
                    m = min(trait.e, ell)
                    direct = stage.direct_image_and_kernel(ell)
                    stats["ell_cases"] += 1
                    if trait.f >= 2:
                        stats["ell_cases_f_ge_2"] += 1
                    if ell > trait.e:
                        stats["ell_gt_e_cases"] += 1

                    # Expected kernel dimension and t_k from Visibility.md (A)
                    expected_ker_dim = trait.f * n * m - R_rec[m]
                    expected_t_k = Fraction(ell) - Fraction(
                        expected_ker_dim, trait.f * n * (trait.p - 1)
                    )
                    t_hq1 = Fraction(ell) - Fraction(
                        trait.f * n * m - R_hq1[m], trait.f * n * (trait.p - 1)
                    )

                    # Assert 3-way exact equality!
                    assert direct["t_k"] == expected_t_k == t_hq1, (
                        f"(A) MISMATCH on {trait.label} k={k} eps={eps} ell={ell}: "
                        f"direct={direct['t_k']}, rec={expected_t_k}, hq1={t_hq1}"
                    )
                    # Assert kernel is an F_p-vector space (every invariant factor == 1!)
                    assert all(ex == 1 for ex in direct["ker_exps"]), (
                        f"Kernel not killed by p on {trait.label} k={k} ell={ell}: {direct['ker_exps']}"
                    )
                    assert direct["ker_len"] == expected_ker_dim

                    t_by_ell[ell] = direct["t_k"]

                    # Check odd-p estimate (holds for all p, strictly positive for odd p, ell >= 1)
                    assert direct["t_k"] >= Fraction(ell) - Fraction(m, trait.p - 1)
                    if trait.p >= 3 and ell >= 1:
                        assert direct["t_k"] > 0

                    # Check dyadic p = 2 threshold, quantitative bound (B), and quadratic upper bound
                    if trait.p == 2:
                        stats["dyadic_cases"] += 1
                        threshold_vanish = (2**k) * ell <= trait.e
                        assert (direct["t_k"] == 0) == threshold_vanish, (
                            f"Dyadic threshold failed on {trait.label} k={k} ell={ell}"
                        )
                        if (2**k) * ell == trait.e:
                            stats["dyadic_boundary_eq"] += 1
                        if (2**k) * ell > trait.e and (2**(k - 1)) * ell <= trait.e:
                            stats["dyadic_first_survival"] += 1
                        b_cut = trait.e // (2**k)
                        bound_B = Fraction(ell - m) + Fraction(
                            max(0, m * (m + 1) - b_cut * (b_cut + 1)), 4 * trait.e
                        )
                        assert direct["t_k"] >= bound_B, (
                            f"Bound (B) failed on {trait.label} k={k} ell={ell}: "
                            f"{direct['t_k']} < {bound_B}"
                        )
                        if 1 <= ell <= trait.e:
                            i0 = 0
                            while (2**(i0 + 1)) * m <= trait.e:
                                i0 += 1
                            upper_q = Fraction(m, 2**i0)
                            assert direct["t_k"] <= upper_q
                            assert upper_q < Fraction(2 * m * m, trait.e)

                # Check truncated Comparison subtraction for sample nested pairs (c < ell)
                if trait.d_C + eps >= 2:
                    sample_pairs = [(1, trait.d_C + eps)]
                    if trait.e < trait.d_C + eps:
                        sample_pairs.append((min(trait.e, 2), trait.d_C + eps))
                    for c_len, ell_len in sample_pairs:
                        if c_len < ell_len:
                            q_val = stage.direct_truncation_quotient(c_len, ell_len)
                            assert q_val == t_by_ell[ell_len] - t_by_ell[c_len]
                            stats["truncation_checks"] += 1

                # Record key witness table entries (eps = 1)
                if eps == 1 and trait.label in (
                    "p2_f1_e8_wild_sharp",
                    "p2_f2_e4_wild_mono_U",
                    "p2_f2_e4_wild_nonmono_U",
                    "p2_f3_e2_wild_U",
                    "p3_f2_e3_wild_mono_U",
                    "p3_f2_e3_wild_nonmono_U",
                    "p5_f2_e2_tame_U",
                ):
                    witness_records.append(
                        (
                            trait.label,
                            trait.p,
                            trait.f,
                            trait.e,
                            trait.d_C,
                            k,
                            R_rec,
                            {ell: t_by_ell[ell] for ell in range(min(4, trait.d_C + 2))},
                        )
                    )

    # Extra explicit sharp wild dyadic check: e = 8, f = 1, ell = 1 gives t_1=t_2=t_3=0, t_4=1/8
    tr_e8 = LocalTrait(2, [0], 8, [[1], [0], [0], [0], [0], [0], [0], [0]], "sharp_e8")
    for k_test, exp_t in [(1, Fraction(0)), (2, Fraction(0)), (3, Fraction(0)), (4, Fraction(1, 8))]:
        st = QWittTraceStage(tr_e8, k_test, 1)
        res = st.direct_image_and_kernel(1)
        assert res["t_k"] == exp_t, f"Sharp e=8 mismatch at k={k_test}: {res['t_k']} != {exp_t}"
    stats["sharp_e8_checks"] += 4

    # Extra explicit sharp wild dyadic check with nontrivial residue field f = 2, e = 4, ell = 1:
    # t_1 = t_2 = 0, t_3 = t_4 = 1/4 (quadratic obstruction persists identically for f >= 2!)
    tr_e4_f2 = LocalTrait(2, [1, 1], 4, [[0, 1], [0, 0], [0, 0], [0, 0]], "sharp_e4_f2")
    for k_test, exp_t in [(1, Fraction(0)), (2, Fraction(0)), (3, Fraction(1, 4))]:
        st = QWittTraceStage(tr_e4_f2, k_test, 1)
        res = st.direct_image_and_kernel(1)
        assert res["t_k"] == exp_t
    # Also verify via IR55 recurrence up to k = 6 that t_k stays 1/4 for all k >= 3
    for k_test in range(3, 7):
        r_val, a_list = tr_e4_f2.ir55_recurrence(k_test - 1, 1)
        t_rec = Fraction(r_val, tr_e4_f2.f * (2**(k_test - 1)))
        assert t_rec == Fraction(1, 4) and a_list[:2] == [0, 0] and all(a == 1 for a in a_list[2:])
    stats["sharp_e4_f2_checks"] += 7

    # Check wild Eisenstein dependence at SAME (p=2, f=2, e=4, k=3, ell=2):
    # pi^4 = 2*w (mono) vs pi^4 = 2*(1 + w*pi) (nonmono)
    tr_m = LocalTrait(2, [1, 1], 4, [[0, 1], [0, 0], [0, 0], [0, 0]], "e4_f2_m")
    tr_nm = LocalTrait(2, [1, 1], 4, [[1, 0], [0, 1], [0, 0], [0, 0]], "e4_f2_nm")
    res_m = QWittTraceStage(tr_m, 3, 1).direct_image_and_kernel(2)
    res_nm = QWittTraceStage(tr_nm, 3, 1).direct_image_and_kernel(2)
    # Check at k=4 via recurrence too (and k=3 direct):
    r4_m, _ = tr_m.ir55_recurrence(3, 2)
    r4_nm, _ = tr_nm.ir55_recurrence(3, 2)
    assert r4_m != r4_nm, "Expected wild Eisenstein divergence at e=4, f=2, j=3, m=2"
    stats["wild_divergence_checks"] += 1

    # Exact rational global dyadic Jensen check (Visibility.md:34-40) on concrete multi-place
    # completions above 2 (mix of f=1,2,3, tame, wild, ell <= e and ell > e, varying k_v >= K).
    global_places = [
        # (trait, k_v, ell_v)
        (LocalTrait(2, [1, 1], 4, [[0, 1], [0, 0], [0, 0], [0, 0]], "g1"), 2, 1),
        (LocalTrait(2, [1, 1], 3, [[0, 1], [1, 1], [0, 0]], "g2"), 3, 2),
        (LocalTrait(2, [0], 2, [[1], [1]], "g3"), 2, 3),
        (LocalTrait(2, [1, 1, 0], 2, [[0, 1, 0], [1, 0, 1]], "g4"), 3, 1),
    ]
    d_global = sum(tr.f * tr.e for tr, _, _ in global_places)
    K_min = min(kv for _, kv, _ in global_places)
    X_global = Fraction(sum(tr.f * lv for tr, _, lv in global_places), d_global)
    Z_global = Fraction(0)
    for tr, kv, lv in global_places:
        st = QWittTraceStage(tr, kv, 1)
        tk = st.direct_image_and_kernel(lv)["t_k"]
        Z_global += Fraction(tr.f, d_global) * tk
    min_X_1 = min(X_global, Fraction(1))
    max_X_m1 = max(X_global - Fraction(1), Fraction(0))
    rhs_global = min_X_1 * min_X_1 + 4 * max_X_m1 - Fraction(1, 4**K_min)
    assert 4 * Z_global >= rhs_global, (
        f"Global dyadic Jensen bound failed: 4Z={4*Z_global} < {rhs_global}"
    )
    # Also test K >= 1 + floor(log_2 d_global) (error term removed!)
    K_no_err = d_global.bit_length()  # 1 + floor(log_2 d_global)
    Z_no_err = Fraction(0)
    for tr, _, lv in global_places:
        r_v, _ = tr.ir55_recurrence(K_no_err - 1, min(tr.e, lv))
        tk = Fraction(lv - min(tr.e, lv)) + Fraction(r_v, tr.f * (2**(K_no_err - 1)))
        Z_no_err += Fraction(tr.f, d_global) * tk
    rhs_no_err = min_X_1 * min_X_1 + 4 * max_X_m1
    assert 4 * Z_no_err >= rhs_no_err
    stats["global_dyadic_jensen_checks"] += 2

    return stats, witness_records, (res_m["t_k"], res_nm["t_k"], r4_m, r4_nm)


# ---------------------------------------------------------------------------
# Six deliberate failing negative controls (each MUST raise AssertionError)
# ---------------------------------------------------------------------------

def expect_failure(name, fn):
    try:
        fn()
    except AssertionError as exc:
        return (name, str(exc))
    raise RuntimeError(f"Negative control {name} unexpectedly PASSED!")


def run_negative_controls():
    results = []

    # NC1: Non-C-submodule Z_p-subspace J' <= S_0 (breaks cyclic J = pi^{-ell} C / C).
    # Take p=2, f=2, e=2 (pi^2 = 2*w, d_C = 3), eps=0, k=1.
    # Let J' = span_{Z_2}(pi^{-2}, pi^{-1}) <= S_0: Z_2-length = 2 = f * 1 (same Z_2-length as ell=1).
    # Formula (A) for ell=1 predicts t_1 = 0 (since 2^1 * 1 <= 2).
    # Direct trace-lattice map sends pi^{-2} to theta_1 * pi^{-2} = -2 * pi^{-2} = -w^{-1} in C,
    # whose residue square is nonzero, so (0, -w^{-1}) is NOT in M_1 => direct image is NONZERO!
    def nc1_non_C_submodule():
        tr = LocalTrait(2, [1, 1], 2, [[0, 1], [0, 0]], "nc1_p2_f2_e2")
        st = QWittTraceStage(tr, 1, 0)
        # Build top vectors for theta_1 * (pi^{-2} * 1) and theta_1 * (pi^{-1} * 1) in top block (deg=1)
        pi_m2 = tr.mult_pi_pow_mat(-2)
        pi_m1 = tr.mult_pi_pow_mat(-1)
        # Basis vector 0 is 1 in C; theta_1 = -2 on O_1 (phi(2) = 1)
        cols = []
        for mat_p in (pi_m2, pi_m1):
            v = [Fraction(0)] * st.layer_offsets[1] + [-2 * mat_p[r][0] for r in range(tr.d)]
            cols.append(st.solve_in_M(v))
        # Compute exact Z_2-length of (M_1 + span(cols)) / M_1
        s = 2
        ps = 2**s
        A_mod = [[frac_mod_pk(2, ps, cols[j][r] * ps) for j in range(2)] for r in range(st.N)]
        img_len = sum(s - v for v in p_local_snf_mod_pk(2, s, A_mod) if v < s)
        t_actual = Fraction(img_len, tr.f * phi(2, 1))
        # Mutated claim: apply (A) with ell = length_{Z_2}(J') / f = 1 without J being a C-module
        r0, _ = tr.ir55_recurrence(0, 1)
        t_formula_A = Fraction(1) - Fraction(tr.f * 1 * 1 - r0, tr.f * 1)
        assert t_actual == t_formula_A, (
            f"Non-C-submodule J' gives t_actual={t_actual} != t_(A)(ell=1)={t_formula_A}"
        )

    results.append(expect_failure("NC1_non_C_submodule_breaks_A", nc1_non_C_submodule))

    # NC2: Replacing theta_k = q^{p^{k-1}} - 1 with p at odd p = 3 (confusing theta_k D with p D).
    # At p=3, f=2, e=2 (tame), k=1, ell=1: true t_1 = 1/2 > 0, whereas multiplying by p=3
    # instead of theta_1 = q - 1 lands all of pi^{-1} D into H = ker(gamma_1), giving t_1_bad = 0!
    def nc2_replace_theta_by_p_odd():
        tr = LocalTrait(3, [1, 0], 2, [[1, 1], [0, 1]], "nc2_p3_f2_e2")
        st = QWittTraceStage(tr, 1, 0)
        deg = phi(3, 1)
        p_mat = [[3 if i == j else 0 for j in range(deg)] for i in range(deg)]
        res_true = st.direct_image_and_kernel(1)
        res_bad = st.direct_image_and_kernel(1, mult_mat_O=p_mat)
        assert res_bad["t_k"] == res_true["t_k"], (
            f"Replacing theta_1 by p=3 gives t_bad={res_bad['t_k']} != t_true={res_true['t_k']}"
        )

    results.append(expect_failure("NC2_replace_theta_by_p_at_odd_p", nc2_replace_theta_by_p_odd))

    # NC3: Omitting nilpotent recovery rho(Y_i cap ker phi) in IR55 §4.2 recurrence.
    # At p=2, f=2, e=2, k=2, ell=1: 2^2 * 1 = 4 > 2 so true t_2 = 1/2,
    # whereas naive Frobenius iteration Y_{i+1} = phi(Y_i) gives R_1_bad = 0 and t_2_bad = 0.
    def nc3_drop_nilpotent_rho():
        tr = LocalTrait(2, [1, 1], 2, [[0, 1], [0, 0]], "nc3_p2_f2_e2")
        st = QWittTraceStage(tr, 2, 1)
        direct = st.direct_image_and_kernel(1)
        r_bad, _ = tr.ir55_recurrence(1, 1, drop_rho=True)
        t_bad = Fraction(r_bad, tr.f * 2)
        assert t_bad == direct["t_k"], (
            f"Dropping rho gives t_bad={t_bad} != direct t_2={direct['t_k']}"
        )

    results.append(expect_failure("NC3_drop_nilpotent_recovery_rho", nc3_drop_nilpotent_rho))

    # NC4: Omitting residue degree f in (A) when f = 2 (using n*m - R_j(m) instead of f*n*m - R_j(m)).
    def nc4_omit_residue_degree_f():
        tr = LocalTrait(2, [1, 1], 3, [[0, 1], [1, 1], [0, 0]], "nc4_p2_f2_e3")
        st = QWittTraceStage(tr, 1, 1)
        direct = st.direct_image_and_kernel(2)
        r_val, _ = tr.ir55_recurrence(0, 2)
        # Mutated formula drops f in f*n*m and denominator f*n*(p-1):
        t_bad = Fraction(2) - Fraction(1 * 2 - r_val, 1)
        assert t_bad == direct["t_k"], (
            f"Omitting f in (A) gives t_bad={t_bad} != direct t_1={direct['t_k']}"
        )

    results.append(expect_failure("NC4_omit_residue_degree_f", nc4_omit_residue_degree_f))

    # NC5: Strict-inequality dyadic threshold mutation (2^k * ell < e instead of 2^k * ell <= e).
    # At boundary p=2, f=2, e=4, k=2, ell=1: 2^2 * 1 == 4 == e, direct t_2 == 0!
    def nc5_strict_dyadic_boundary():
        tr = LocalTrait(2, [1, 1], 4, [[0, 1], [0, 0], [0, 0], [0, 0]], "nc5_p2_f2_e4")
        st = QWittTraceStage(tr, 2, 1)
        direct = st.direct_image_and_kernel(1)
        mutated_vanish = (2**2) * 1 < 4  # False at boundary!
        assert (direct["t_k"] == 0) == mutated_vanish, (
            f"Boundary 2^2*1 == 4 has direct t_2={direct['t_k']}, falsifying strict 2^k*ell < e"
        )

    results.append(expect_failure("NC5_strict_dyadic_boundary_mutation", nc5_strict_dyadic_boundary))

    # NC6: Applying monomial wild Eisenstein recurrence (pi^4 = 2*w) to non-monomial wild trait
    # (pi^4 = 2*(1 + w*pi)) with identical (p=2, f=2, e=4) at k=4, ell=2!
    def nc6_wrong_wild_eisenstein_rho():
        tr_mono = LocalTrait(2, [1, 1], 4, [[0, 1], [0, 0], [0, 0], [0, 0]], "nc6_mono")
        tr_nonmono = LocalTrait(2, [1, 1], 4, [[1, 0], [0, 1], [0, 0], [0, 0]], "nc6_nonmono")
        # Compute direct trace-lattice t_4 for tr_nonmono at ell=2? N_4 = 4*2*16 = 128!
        st_nm = QWittTraceStage(tr_nonmono, 4, 1)
        direct_nm = st_nm.direct_image_and_kernel(2)
        r_wrong, _ = tr_mono.ir55_recurrence(3, 2)
        t_wrong = Fraction(r_wrong, tr_nonmono.f * 8)
        assert t_wrong == direct_nm["t_k"], (
            f"Monomial rho predicts t_4={t_wrong} != direct non-monomial wild t_4={direct_nm['t_k']}"
        )

    results.append(expect_failure("NC6_wrong_wild_eisenstein_rho", nc6_wrong_wild_eisenstein_rho))

    return results


def main():
    stats, witnesses, wild_div = run_positive_suite()
    nc_results = run_negative_controls()

    print("VERDICT: passed")
    print("SUMMARY_COUNTS:")
    for key in sorted(stats):
        print(f"  {key}={stats[key]}")
    print(f"  negative_controls_failed_as_expected={len(nc_results)}")
    print("WITNESSES:")
    for label, p, f, e, d_C, k, r_list, t_map in witnesses:
        t_str = ", ".join(f"ell={ell}:{val}" for ell, val in sorted(t_map.items()))
        print(f"  {label} (p={p},f={f},e={e},d_C={d_C},k={k}): R={r_list} | {t_str}")
    print(
        f"WILD_DIVERGENCE_p2_f2_e4_ell2: k=3 mono={wild_div[0]} nonmono={wild_div[1]} "
        f"| k=4 R_mono={wild_div[2]} R_nonmono={wild_div[3]}"
    )
    print("NEGATIVE_CONTROLS:")
    for name, msg in nc_results:
        print(f"  [CAUGHT] {name}: {msg}")


if __name__ == "__main__":
    main()
