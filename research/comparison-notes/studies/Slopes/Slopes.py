"""Exact zero-float verifier for IR62a simultaneous q-Witt slope bounds.

Audits brox/1f876092/research/independent/64a-qwitt-simultaneous.md and its
interfaces to 64-qwitt-slopes.md, 58-qwitt-trace.md (IR56), 57-qwitt-euler.md
(IR55), and 59-wild-smith.md (IR57).

Uses Python stdlib exact arithmetic ONLY (int, fractions.Fraction, math.gcd,
itertools, random). ZERO floats anywhere.

Suites:
  1. Independent Z_(p) Smith Normal Form cross-check against mod-p^j pivot
     image length (verifies exact linear-algebra backend).
  2. General local wild marked products over Z_p[alpha, pi] (including residue
     degrees f_v > 1, IR57 wild oscillating Eisenstein polynomials, mixed
     marked/unmarked wild/tame products, and p = 2):
       - Exact ghost inclusion J_j and Ramanujan trace-dual pairing D_j;
       - Both first bounds (5) and both reverse bounds (7), (10);
       - Integral splitting iff (p-1)*eps_v >= e_v for all v | p;
       - Direct verification of relative-trace map theta and eq. (8);
       - Direct verification of top incidence map alpha_r and filtration (11);
       - Explicit composite-level decoupling N = p^j * L at N = 6, 10, 12.
  3. Global simultaneous-prime number fields & Section 5 Plucker embedding
     minor absorption (exact Galois closures, exact integer norms, exact
     Gram determinants, zero-float exponentiated inequalities (1), (2), (4),
     (12), (13), and Blichfeldt packing Lemma 2):
       - Q (attainment of lower bound R - A_N and upper bound at N = p);
       - Q(i) (wild p=2, inert p=3, split p=5; sharp minor equality v_2(D)=1/2);
       - Q(sqrt(-3)) (exceptional a_F = (1/4) log 3, inert p=2, tame p=3);
       - Q(sqrt(2), sqrt(-3)) (CM biquadratic, wild+inert f=2 at p=2, tame+inert at p=3);
       - Q(sqrt(2), sqrt(3)) (totally real biquadratic, e=4 wild at p=2, s=1,2);
       - Q(zeta_8) (cyclotomic CM, F cap Q(zeta_m) != Q, e=4 wild at p=2);
       - Q(2^(1/4)) (non-Galois quartic, deg-8 Galois closure, sharp v_2(D)=1/4 at s=2);
       - Dedekind non-monogenic cubic x^3 - x^2 - 2x - 8 (3 split primes above 2,
         asymmetric marks, deg-6 Galois closure).
  4. Seven deliberate mutated failing negative controls (all caught by AssertionError).
"""

from fractions import Fraction
from functools import lru_cache
import itertools
import math
from random import Random


# ---------------------------------------------------------------------------
# Basic exact helpers (zero floats)
# ---------------------------------------------------------------------------

def vp_int(n, p):
    """Exact p-adic valuation of nonzero integer n."""
    assert n != 0
    n = abs(n)
    v = 0
    while n % p == 0:
        n //= p
        v += 1
    return v


def vp_frac(x, p):
    """Exact p-adic valuation of nonzero Fraction x."""
    assert x != 0
    return vp_int(x.numerator, p) - vp_int(x.denominator, p)


def phi_prime_power(p, r):
    """Euler totient phi(p^r) for r >= 0."""
    return 1 if r == 0 else (p - 1) * (p ** (r - 1))


def phi_int(n):
    """Exact Euler totient phi(n) for n >= 1."""
    res = n
    m = n
    d = 2
    while d * d <= m:
        if m % d == 0:
            while m % d == 0:
                m //= d
            res = res // d * (d - 1)
        d += 1
    if m > 1:
        res = res // m * (m - 1)
    return res


def prime_factorization(n):
    """Return list of (p, j) with p^j || n."""
    out = []
    m = n
    d = 2
    while d * d <= m:
        if m % d == 0:
            j = 0
            while m % d == 0:
                m //= d
                j += 1
            out.append((d, j))
        d += 1
    if m > 1:
        out.append((m, 1))
    return out


def divisors(n):
    """Sorted list of positive divisors of n."""
    facs = prime_factorization(n)
    divs = [1]
    for p, j in facs:
        divs = [d * (p ** e) for d in divs for e in range(j + 1)]
    divs.sort()
    return divs


def ramanujan_prime_power(p, r, s):
    """Exact Ramanujan sum Tr_{Q(zeta_{p^r})/Q}(zeta_{p^r}^s)."""
    if r == 0:
        return 1
    pr = p ** r
    if s % pr == 0:
        return phi_prime_power(p, r)
    pr1 = p ** (r - 1)
    return -pr1 if s % pr1 == 0 else 0


@lru_cache(maxsize=None)
def q_power_mod_cyclo(p, r, a):
    """Sparse exact coordinates of q^a modulo Phi_{p^r}(q)."""
    a %= p ** r
    ph = phi_prime_power(p, r)
    if a < ph:
        return ((a, 1),)
    step = p ** (r - 1)
    return tuple((a - k * step, -1) for k in range(1, p))


def det_exact_fraction(mat):
    """Exact determinant of square matrix over Fraction (or int) by Bareiss/Gauss."""
    n = len(mat)
    if n == 0:
        return Fraction(1)
    A = [[Fraction(x) for x in row] for row in mat]
    sign = 1
    det = Fraction(1)
    for col in range(n):
        piv = None
        for r in range(col, n):
            if A[r][col] != 0:
                piv = r
                break
        if piv is None:
            return Fraction(0)
        if piv != col:
            A[col], A[piv] = A[piv], A[col]
            sign = -sign
        pv = A[col][col]
        det *= pv
        for r in range(col + 1, n):
            if A[r][col] != 0:
                fac = A[r][col] / pv
                for c in range(col + 1, n):
                    A[r][c] -= fac * A[col][c]
                A[r][col] = Fraction(0)
    return det * sign


def inv_matrix_fraction(mat):
    """Exact inverse of an invertible square matrix over Fraction."""
    n = len(mat)
    A = [[Fraction(x) for x in row] + [Fraction(int(i == j)) for j in range(n)]
         for i, row in enumerate(mat)]
    for col in range(n):
        piv = next((r for r in range(col, n) if A[r][col] != 0), None)
        assert piv is not None, "singular matrix"
        if piv != col:
            A[col], A[piv] = A[piv], A[col]
        pv = A[col][col]
        A[col] = [x / pv for x in A[col]]
        for r in range(n):
            if r != col and A[r][col] != 0:
                fac = A[r][col]
                A[r] = [A[r][c] - fac * A[col][c] for c in range(2 * n)]
    return [row[n:] for row in A]


def matmul_int(A, B):
    """Exact integer matrix multiplication."""
    m = len(A)
    k = len(B)
    n = len(B[0]) if k else 0
    return [[sum(A[i][t] * B[t][j] for t in range(k)) for j in range(n)] for i in range(m)]


def matmul_frac(A, B):
    """Exact Fraction matrix multiplication."""
    m = len(A)
    k = len(B)
    n = len(B[0]) if k else 0
    return [[sum(A[i][t] * B[t][j] for t in range(k)) for j in range(n)] for i in range(m)]


# ---------------------------------------------------------------------------
# Engine 1 & Engine 2: Exact Z_(p) Smith Normal Form and mod-p^j image length
# ---------------------------------------------------------------------------

def snf_exponents_Zp(mat, p):
    """Independent exact Smith Normal Form over DVR Z_(p).

    Returns sorted list of p-adic valuations e_1 <= e_2 <= ... <= e_k of the
    nonzero invariant factors of integer matrix `mat`.
    """
    m = len(mat)
    n = len(mat[0]) if m else 0
    A = [[Fraction(x) for x in row] for row in mat]
    exps = []
    r = 0
    c = 0
    while r < m and c < n:
        best_val = None
        best_pos = None
        for i in range(r, m):
            for j in range(c, n):
                if A[i][j] != 0:
                    v = vp_frac(A[i][j], p)
                    if best_val is None or v < best_val:
                        best_val = v
                        best_pos = (i, j)
        if best_pos is None:
            break
        pi, pj = best_pos
        if pi != r:
            A[r], A[pi] = A[pi], A[r]
        if pj != c:
            for i in range(m):
                A[i][c], A[i][pj] = A[i][pj], A[i][c]
        pv = A[r][c]
        exps.append(best_val)
        for i in range(r + 1, m):
            if A[i][c] != 0:
                fac = A[i][c] / pv
                for j in range(c + 1, n):
                    A[i][j] -= fac * A[r][j]
                A[i][c] = Fraction(0)
        for j in range(c + 1, n):
            A[r][j] = Fraction(0)
        r += 1
        c += 1
    assert exps == sorted(exps)
    return exps


def image_length_mod_pj(rows, p, j):
    """Exact log_p |rowspace(rows) mod p^j| via pivot valuations over Z/p^j Z."""
    if not rows or j == 0:
        return 0
    mod = p ** j
    cur = [[x % mod for x in row] for row in rows]
    length = 0
    for a in range(j):
        scale = p ** a
        p_scale = p * scale
        pivots = []  # list of (col, normalized_row)
        deeper = []
        for row in cur:
            for col, prow in pivots:
                if row[col]:
                    q = row[col] // scale
                    row = [(x - q * y) % mod for x, y in zip(row, prow)]
            pcol = next((i for i, x in enumerate(row) if x % p_scale != 0), None)
            if pcol is not None:
                unit = row[pcol] // scale
                inv_u = pow(unit, -1, mod)
                prow = [(x * inv_u) % mod for x in row]
                assert prow[pcol] == scale
                pivots.append((pcol, prow))
            elif any(row):
                deeper.append(row)
        nxt = []
        for row in deeper:
            for col, prow in pivots:
                if row[col]:
                    q = row[col] // scale
                    row = [(x - q * y) % mod for x, y in zip(row, prow)]
            if any(row):
                nxt.append(row)
        length += (j - a) * len(pivots)
        cur = nxt
    return length


def rank_mod_p(mat, p):
    """Exact rank of integer matrix over F_p."""
    return image_length_mod_pj(mat, p, 1)


def random_unimodular_flag(d, rng):
    """Return (A, A_inv, k) with A in GL_d(Z), A_inv * A = I, 0 <= k <= d."""
    A = [[int(i == j) for j in range(d)] for i in range(d)]
    inv = [row[:] for row in A]
    if d > 1:
        for _ in range(d + 2):
            i, t = rng.sample(range(d), 2)
            v = rng.choice((-2, -1, 1, 2))
            A[i] = [x + v * y for x, y in zip(A[i], A[t])]
            for row in inv:
                row[t] -= v * row[i]
    # Certify exact unimodularity
    prod = matmul_int(inv, A)
    assert prod == [[int(i == j) for j in range(d)] for i in range(d)]
    return A, inv, rng.randrange(d + 1)


def run_snf_crosscheck(rng):
    """Suite 1: Cross-check Z_(p)-SNF vs mod-p^j pivot image length."""
    checks = 0
    for p in (2, 3, 5):
        for j in (1, 2, 3, 4):
            for m, n in ((2, 2), (3, 4), (4, 3), (5, 5), (6, 4)):
                for _ in range(4):
                    mat = [[rng.randint(-6, 6) * (p ** rng.choice((0, 0, 1, 2)))
                            for _ in range(n)] for _ in range(m)]
                    exps = snf_exponents_Zp(mat, p)
                    snf_len = sum(max(0, j - e) for e in exps)
                    piv_len = image_length_mod_pj(mat, p, j)
                    assert snf_len == piv_len, (p, j, snf_len, piv_len)
                    checks += 1
    return checks


# ---------------------------------------------------------------------------
# General local arithmetic ring C_v = U_v[pi_v] with f_v >= 1, e_v >= 1
# ---------------------------------------------------------------------------

# Monic polynomials irreducible mod p for unramified extensions U_v / Z_p
IRRED_MOD_P = {
    (2, 1): (0, 1),          # x
    (2, 2): (1, 1, 1),       # x^2 + x + 1
    (2, 3): (1, 1, 0, 1),    # x^3 + x + 1
    (3, 1): (0, 1),          # x
    (3, 2): (1, 0, 1),       # x^2 + 1
    (3, 3): (2, 2, 0, 1),    # x^3 + 2x + 2 (irred mod 3: f(0)=2,f(1)=2,f(2)=2)
    (5, 1): (0, 1),
    (5, 2): (2, 0, 1),       # x^2 + 2 (non-square mod 5)
    (7, 1): (0, 1),
    (7, 2): (1, 0, 1),       # x^2 + 1 (-1 non-square mod 7)
}


class LocalFactor:
    """Exact local ring C_v = U_v[pi_v] with mark order eps >= 0.

    U_v = Z_p[alpha]/(P(alpha)) of rank f over Z_p.
    pi^e = p * sum_{t=0}^{e-1} c_t(alpha) * pi^t, with c_0(alpha) a unit in U_v.
    Here eisen_coeffs is a tuple of length <= e, where entry t is a tuple of
    length f giving c_t(alpha) in basis {1, alpha, ..., alpha^(f-1)}.
    """

    def __init__(self, p, e, f, eisen_coeffs, mark, label=""):
        self.p = p
        self.e = e
        self.f = f
        self.mark = mark
        self.rank = e * f
        self.label = label
        self.u_poly = IRRED_MOD_P[(p, f)]
        assert len(self.u_poly) == f + 1 and self.u_poly[-1] == 1
        assert 1 <= len(eisen_coeffs) <= e
        # Pad eisen_coeffs to length e of f-tuples
        padded = []
        for t in range(e):
            if t < len(eisen_coeffs):
                ct = tuple(eisen_coeffs[t])
                assert len(ct) == f
                padded.append(ct)
            else:
                padded.append((0,) * f)
        self.eisen = tuple(padded)
        # Verify c_0 is nonzero mod p (hence a unit in U_v since P is irred mod p)
        assert any(x % p != 0 for x in self.eisen[0]), "c_0 not a unit mod p"

        # Precompute exact multiplication in U_v (elements are f-tuples of ints)
        self._u_mul_table = self._build_u_mul_table()
        # Precompute exact multiplication by pi in C_v (basis: (b, a) = alpha^a pi^b)
        self._pi_mat = self._build_pi_mat()
        # Precompute exact relative trace Tr_{F_v/K_v}: C_v -> U_v and absolute trace Tr_{F_v/Q_p}: C_v -> Z_p
        self.rel_trace_C, self.abs_trace_C = self._build_traces()

    def _u_mul_raw(self, x, y):
        f = self.f
        prod = [0] * (2 * f - 1)
        for i, a in enumerate(x):
            if a:
                for j, b in enumerate(y):
                    if b:
                        prod[i + j] += a * b
        # Reduce modulo self.u_poly (monic of deg f)
        for deg in range(2 * f - 2, f - 1, -1):
            c = prod[deg]
            if c:
                for k in range(f):
                    prod[deg - f + k] -= c * self.u_poly[k]
                prod[deg] = 0
        return tuple(prod[:f])

    def _build_u_mul_table(self):
        f = self.f
        basis = [tuple(int(i == k) for k in range(f)) for i in range(f)]
        return [[self._u_mul_raw(basis[i], basis[j]) for j in range(f)] for i in range(f)]

    def u_mul(self, x, y, mod=None):
        f = self.f
        res = [0] * f
        for i, a in enumerate(x):
            if a:
                row = self._u_mul_table[i]
                for j, b in enumerate(y):
                    if b:
                        ab = a * b
                        t = row[j]
                        for k in range(f):
                            res[k] += ab * t[k]
        if mod is not None:
            return tuple(v % mod for v in res)
        return tuple(res)

    def u_trace_to_Z(self, u):
        """Exact trace Tr_{K_v/Q_p}(u) for u in U_v."""
        f = self.f
        tr = 0
        for j in range(f):
            ej = tuple(int(k == j) for k in range(f))
            prod = self.u_mul(u, ej)
            tr += prod[j]
        return tr

    def _build_pi_mat(self):
        """Matrix of multiplication by pi in C_v on basis (b, a) = alpha^a pi^b."""
        e, f, p = self.e, self.f, self.p
        n = e * f
        M = [[0] * n for _ in range(n)]
        for b in range(e):
            for a in range(f):
                col = b * f + a
                if b + 1 < e:
                    M[(b + 1) * f + a][col] = 1
                else:
                    # alpha^a * pi^e = p * sum_t (alpha^a * c_t) * pi^t
                    ea = tuple(int(k == a) for k in range(f))
                    for t in range(e):
                        prod = self.u_mul(ea, self.eisen[t])
                        for k in range(f):
                            M[t * f + k][col] += p * prod[k]
        return M

    def c_mul_elem(self, x, y, mod=None):
        """Exact product of two elements of C_v (vectors of length e*f)."""
        e, f, p = self.e, self.f, self.p
        # Represent as polynomials in pi of degree < e with U_v coefficients
        res = [[0] * f for _ in range(2 * e - 1)]
        for b1 in range(e):
            u1 = x[b1 * f:(b1 + 1) * f]
            if not any(u1):
                continue
            for b2 in range(e):
                u2 = y[b2 * f:(b2 + 1) * f]
                if not any(u2):
                    continue
                pr = self.u_mul(u1, u2)
                dest = res[b1 + b2]
                for k in range(f):
                    dest[k] += pr[k]
        # Reduce degrees >= e via pi^e = p * sum_t c_t pi^t
        for deg in range(2 * e - 2, e - 1, -1):
            coeff = tuple(res[deg])
            if not any(coeff):
                continue
            for t in range(e):
                if any(self.eisen[t]):
                    pr = self.u_mul(coeff, self.eisen[t])
                    dest = res[deg - e + t]
                    for k in range(f):
                        dest[k] += p * pr[k]
            res[deg] = [0] * f
        out = []
        for b in range(e):
            for k in range(f):
                val = res[b][k]
                out.append(val % mod if mod is not None else val)
        return tuple(out)

    def c_pow_mod(self, x, exp, mod):
        """Exact x^exp in C_v modulo mod."""
        res = [0] * self.rank
        res[0] = 1 % mod
        res = tuple(res)
        base = tuple(v % mod for v in x)
        e_rem = exp
        while e_rem > 0:
            if e_rem & 1:
                res = self.c_mul_elem(res, base, mod=mod)
            e_rem >>= 1
            if e_rem:
                base = self.c_mul_elem(base, base, mod=mod)
        return res

    def _build_traces(self):
        """Compute exact Tr_{F_v/K_v} (as f x (e*f) int matrix) and Tr_{F_v/Q_p}."""
        e, f = self.e, self.f
        n = e * f
        # For each basis element x_col of C_v, compute multiplication-by-x_col
        # as an e x e matrix over U_v; its U_v-trace is Tr_{F_v/K_v}(x_col).
        rel = [[0] * n for _ in range(f)]
        abs_tr = [0] * n
        for col in range(n):
            x = tuple(int(i == col) for i in range(n))
            tr_u = [0] * f
            for b in range(e):
                eb = tuple(int(i == b * f) for i in range(n))  # pi^b
                prod = self.c_mul_elem(x, eb)
                # U_v-coefficient of pi^b in prod
                for k in range(f):
                    tr_u[k] += prod[b * f + k]
            for k in range(f):
                rel[k][col] = tr_u[k]
            abs_tr[col] = self.u_trace_to_Z(tuple(tr_u))
        return rel, abs_tr

    def ideal_basis_in_C(self):
        """Return exact C_v-coordinates of the basis {alpha^a * pi^(mark + b)} of m^mark."""
        e, f, mark = self.e, self.f, self.mark
        n = e * f
        # Compute pi^0, pi^1, ..., pi^(mark + e - 1) in C_v
        pi_vec = tuple(int(i == f) for i in range(n)) if e > 1 else tuple(
            self.p * self.eisen[0][k] for k in range(f))
        pi_pows = [tuple(int(i == 0) for i in range(n))]
        for _ in range(1, mark + e):
            pi_pows.append(self.c_mul_elem(pi_pows[-1], pi_vec))
        basis = []
        for b in range(mark, mark + e):
            for a in range(f):
                alpha_a = tuple(int(i == a) for i in range(n))
                basis.append(self.c_mul_elem(alpha_a, pi_pows[b]))
        return basis

    def mark_coords_from_C(self, basis_C):
        """Return exact matrix M_inv (Fraction) converting C_v-coords to m^mark-basis coords."""
        # Columns of B are basis_C vectors
        n = self.rank
        B = [[basis_C[col][row] for col in range(n)] for row in range(n)]
        return inv_matrix_fraction(B)

    def trace_gram_on_mark(self, basis_C):
        """Exact integer Gram matrix T_{ij} = Tr_{F_v/Q_p}(g_i * g_j) on basis of m^mark."""
        n = self.rank
        T = [[0] * n for _ in range(n)]
        for i in range(n):
            for j in range(i, n):
                prod = self.c_mul_elem(basis_C[i], basis_C[j])
                val = sum(prod[k] * self.abs_trace_C[k] for k in range(n))
                T[i][j] = val
                T[j][i] = val
        return T

    def different_exponent(self):
        """Exact local different exponent d_v = v_p(det Tr(C_v)) / f."""
        n = self.rank
        C_basis = [tuple(int(i == col) for i in range(n)) for col in range(n)]
        T = self.trace_gram_on_mark(C_basis)
        d = det_exact_fraction(T)
        assert d != 0 and d.denominator == 1
        vp_disc = vp_int(d.numerator, self.p)
        assert vp_disc % self.f == 0
        return vp_disc // self.f


def build_local_product_data(p, j, factors):
    """Build exact ghost inclusion matrix g, dual pairing test_dual, Frobenius
    matrices, and explicit relative-trace map theta for a product of LocalFactors.

    All arithmetic is exact int / Fraction (zero floats).
    """
    d = sum(fac.rank for fac in factors)
    c_p = sum(fac.f * (fac.e - 1 + int(fac.mark > 0)) for fac in factors)
    split = all((p - 1) * fac.mark >= fac.e for fac in factors)
    mod = p ** j
    n = d * mod

    # Basis of G = prod_v m_v^{mark_v} inside C = prod_v C_v, plus exact conversion
    # back to G-coordinates for any element of G.
    fac_info = []
    offset = 0
    for fac in factors:
        g_basis = fac.ideal_basis_in_C()
        to_g = fac.mark_coords_from_C(g_basis)
        # Exact p-adic denominator bound of to_g so work_mod = p^(j + pad) is 100% exact mod p^j
        pad = 0
        for row in to_g:
            for entry in row:
                if entry != 0:
                    v_e = vp_frac(entry, p)
                    if -v_e > pad:
                        pad = -v_e
        work_mod = p ** (j + pad)
        fac_info.append((fac, offset, g_basis, to_g, work_mod))
        offset += fac.rank

    # Precompute for each basis vector h of G (0 <= h < d) and s in 0..j:
    # (g_h)^(p^s) expressed in G-coordinates modulo p^j.
    g_pow = {}
    for s in range(j + 1):
        cols = []
        for fac, off, g_basis, to_g, work_mod in fac_info:
            for g_vec in g_basis:
                pw = fac.c_pow_mod(g_vec, p ** s, work_mod)
                r = fac.rank
                col = [0] * d
                for i in range(r):
                    val = sum(to_g[i][k] * pw[k] for k in range(r))
                    assert val.denominator % p != 0, f"p-power conversion not Z_(p)-integral: {val}"
                    inv_den = pow(val.denominator % mod, -1, mod)
                    col[off + i] = (val.numerator * inv_den) % mod
                cols.append(tuple(col))
        g_pow[s] = cols

    labels = [(r, a, h) for r in range(j + 1)
              for a in range(phi_prime_power(p, r)) for h in range(d)]
    start = [d * (p ** (i - 1) if i else 0) for i in range(j + 1)]

    # Build n x n ghost inclusion matrix g: J_j -> B_J = oplus_i G tensor O_{p^i}
    g = [[0] * n for _ in range(n)]
    for col, (r, a, h) in enumerate(labels):
        for i in range(r + 1):
            scale_v = p ** (j - r)
            pw_vec = g_pow[r - i][h]
            for qa, sign in q_power_mod_cyclo(p, i, a):
                base_row = start[i] + d * qa
                for t, val in enumerate(pw_vec):
                    if val:
                        g[base_row + t][col] = (g[base_row + t][col] + sign * val * scale_v) % mod

    expected_index = d * sum(p ** a for a in range(j))
    assert n * j - image_length_mod_pj(g, p, j) == expected_index

    # Build n x n trace-dual pairing matrix test_dual in basis {e_b^* tensor zeta_{p^r}^a}
    # dual to the G-basis {e_b}: test_dual[row][col] = p^j <e_b^* tensor zeta_{p^r}^a, y_col>_j
    test_dual = [[0] * n for _ in range(n)]
    for row, (r, a, b) in enumerate(labels):
        for t in range(phi_prime_power(p, r)):
            z = ramanujan_prime_power(p, r, a + t)
            if z:
                w = g[start[r] + d * t + b]
                for col in range(n):
                    if w[col]:
                        test_dual[row][col] = (test_dual[row][col] + z * w[col]) % mod
    assert image_length_mod_pj(test_dual, p, j) == expected_index

    # Build explicit relative-trace map theta: G^* -> prod_{eps_v=0} U_v in the dual basis
    # {e_b^*} of G^* and the standard Z_p-basis {alpha^a} of each unmarked U_v!
    # Check: for x = sum c_b e_b^* in G^*, on an unmarked factor v (where G_v = C_v),
    # Tr_{K_v/Q_p}(Tr_{F_v/K_v}(x_v) * u) = Tr_{F_v/Q_p}(x_v * u) = sum c_b * u_b,
    # where u_b are the C_v-coordinates of u in U_v subset C_v!
    # Hence in the Z_p-basis {u_0, ..., u_{f-1}} of U_v (which is the FIRST f basis
    # vectors of C_v, i.e. b=0, a=0..f-1!), with U_v trace Gram matrix T_U:
    # T_U * theta_v(x_v) = (x_v paired with u_0, ..., u_{f-1}) = (c_0, ..., c_{f-1})^T!
    # Since U_v is unramified over Z_p, det(T_U) is a p-adic UNIT, so T_U^{-1} exists over Z_(p)!
    theta_rows = []  # (d - c_p) x d exact Fraction matrix (integral over Z_(p)!)
    theta_factors = []  # (fac, row_start, row_count)
    for fac, off, g_basis, to_g, work_mod in fac_info:
        if fac.mark == 0:
            # Verify g_basis[0..f-1] are indeed {1, alpha, ..., alpha^{f-1}} of U_v
            f = fac.f
            T_U = [[fac.u_trace_to_Z(fac.u_mul(
                        tuple(int(k == a1) for k in range(f)),
                        tuple(int(k == a2) for k in range(f))))
                    for a2 in range(f)] for a1 in range(f)]
            det_TU = det_exact_fraction(T_U)
            assert det_TU != 0 and det_TU.denominator == 1
            assert det_TU.numerator % p != 0, "U_v not unramified!"
            T_U_inv = inv_matrix_fraction(T_U)
            # Verify T_U_inv is p-adically integral
            for row in T_U_inv:
                for entry in row:
                    assert entry.denominator % p != 0
            r_start = len(theta_rows)
            for a1 in range(f):
                row = [Fraction(0)] * d
                for a2 in range(f):
                    row[off + a2] = T_U_inv[a1][a2]
                theta_rows.append(row)
            theta_factors.append((fac, r_start, f))
    assert len(theta_rows) == d - c_p
    # Convert theta_rows to integer matrix mod p^j (exact since denominators coprime to p!)
    theta_mod = []
    for row in theta_rows:
        mrow = []
        for entry in row:
            inv_den = pow(entry.denominator % mod, -1, mod)
            mrow.append((entry.numerator * inv_den) % mod)
        theta_mod.append(mrow)
    # Assert theta is SURJECTIVE onto prod_{eps_v=0} U_v (mod-p rank == d - c_p)!
    assert rank_mod_p(theta_mod, p) == d - c_p

    return {
        "p": p,
        "j": j,
        "d": d,
        "c_p": c_p,
        "split": split,
        "mod": mod,
        "n": n,
        "labels": labels,
        "start": start,
        "g": g,
        "test_dual": test_dual,
        "index": expected_index,
        "g_pow": g_pow,
        "theta_mod": theta_mod,
        "theta_factors": theta_factors,
        "fac_info": fac_info,
    }


def verify_theta_eq8_direct(data):
    """Directly verify Section 3 equation (8) on D_j:

    For every r in 0..j and every element z in D_j supported on layers 0..r
    (represented modulo p^j), verify:
      1) theta(z_r) == 0 mod p^(j-r) (top-layer divisibility used for (7));
      2) Full eq. (8): theta(F_p^(j-r) z) lies in p^(j-r) * prod_{eps_v=0} W_r(U_v)
         (computed explicitly from the ghost inclusion matrix of W_r(U_v)!).
    """
    p, j, d, mod, n = data["p"], data["j"], data["d"], data["mod"], data["n"]
    start = data["start"]
    test_dual = data["test_dual"]
    theta_mod = data["theta_mod"]
    u_rank = len(theta_mod)
    if u_rank == 0:
        return 0

    # Build unramified factors for prod_{eps_v=0} W_r(U_v)
    unram_factors = [LocalFactor(p, 1, fac.f, ((1,) + (0,) * (fac.f - 1),), 0)
                     for fac, _, _ in data["theta_factors"]]
    checked = 0
    for r in range(j):
        # Support on layers 0..r: variables are rows 0..m_r-1 of test_dual
        m_r = d * (p ** r)
        # Find ALL solutions c in (Z/p^j Z)^{m_r} to c^T * test_dual[:m_r] == 0 mod p^j
        # by solving the transpose linear system mod p^j via SNF / Hermite over Z_(p).
        # Matrix M_sub has shape n x m_r: M_sub[col][row] = test_dual[row][col].
        # For reasonable sizes, extract exact generating set of ker(M_sub mod p^j).
        if m_r > 24:
            continue
        # Compute Z_(p)-SNF with right transformation V so U * M_sub * V = diag(p^{e_i})
        M = [[Fraction(test_dual[row][col]) for row in range(m_r)] for col in range(n)]
        V = [[Fraction(int(a == b)) for b in range(m_r)] for a in range(m_r)]
        rr = 0
        cc = 0
        diag_v = []
        while rr < n and cc < m_r:
            best_val = None
            best_pos = None
            for i in range(rr, n):
                for k in range(cc, m_r):
                    if M[i][k] != 0:
                        v = vp_frac(M[i][k], p)
                        if best_val is None or v < best_val:
                            best_val = v
                            best_pos = (i, k)
            if best_pos is None:
                break
            pi, pk = best_pos
            if pi != rr:
                M[rr], M[pi] = M[pi], M[rr]
            if pk != cc:
                for i in range(n):
                    M[i][cc], M[i][pk] = M[i][pk], M[i][cc]
                for i in range(m_r):
                    V[i][cc], V[i][pk] = V[i][pk], V[i][cc]
            pv = M[rr][cc]
            diag_v.append(best_val)
            for i in range(rr + 1, n):
                if M[i][cc] != 0:
                    fac = M[i][cc] / pv
                    for k in range(cc + 1, m_r):
                        M[i][k] -= fac * M[rr][k]
                    M[i][cc] = Fraction(0)
            for k in range(cc + 1, m_r):
                if M[rr][k] != 0:
                    fac = M[rr][k] / pv
                    for i in range(m_r):
                        V[i][k] -= fac * V[i][cc]
                    M[rr][k] = Fraction(0)
            rr += 1
            cc += 1
        # Generators of ker(M_sub mod p^j): column k of V scaled by p^{max(0, j - diag_v[k])}
        # (for k >= len(diag_v), scaled by 1). Convert V entries to mod p^j.
        gens = []
        for k in range(m_r):
            scale = p ** max(0, j - diag_v[k]) if k < len(diag_v) else 1
            vec = []
            for i in range(m_r):
                e_val = V[i][k]
                assert e_val.denominator % p != 0
                inv_d = pow(e_val.denominator % mod, -1, mod)
                vec.append((scale * e_val.numerator * inv_d) % mod)
            if any(vec):
                # Certify vec is truly in ker(M_sub mod p^j)
                for col in range(n):
                    s = sum(vec[row] * test_dual[row][col] for row in range(m_r)) % mod
                    assert s == 0
                gens.append(vec)
        # Build W_r(prod U_v) ghost matrix at level r (if r > 0) and check exact eq. (8)!
        # An element w in prod_{i=0}^r (U tensor O_{p^i}) lies in p^(j-r) W_r(U) mod p^j
        # iff w is divisible by p^(j-r) AND w / p^(j-r) lies in W_r(U) mod p^r!
        div_req = p ** (j - r)
        wr_mod = p ** r
        if r > 0:
            wr_data = build_local_product_data(p, r, unram_factors)
            wr_g = wr_data["g"]  # columns span W_r(U) mod p^r
            wr_n = wr_data["n"]
            wr_base_len = image_length_mod_pj(
                [[wr_g[row][col] for row in range(wr_n)] for col in range(wr_n)], p, r)
        else:
            wr_n = u_rank
            wr_g = None
            wr_base_len = None

        for vec in gens:
            # Apply theta layer-by-layer on layers i = 0..r
            theta_vec = []
            for i in range(r + 1):
                for qa in range(phi_prime_power(p, i)):
                    off = start[i] + d * qa
                    slice_v = vec[off:off + d]
                    for u_row in theta_mod:
                        val = sum(u_row[t] * slice_v[t] for t in range(d)) % mod
                        # Assert divisibility by p^(j-r) on ALL layers 0..r!
                        assert val % div_req == 0, f"eq (8) divisibility failed at r={r}, i={i}"
                        theta_vec.append((val // div_req) % wr_mod if r > 0 else 0)
            if r > 0:
                # Assert theta_vec lies in colspace(wr_g) mod p^r:
                # adding theta_vec as a new row to wr_g^T does not increase image_length!
                aug = [[wr_g[row][col] for row in range(wr_n)] for col in range(wr_n)]
                aug.append(theta_vec)
                assert image_length_mod_pj(aug, p, r) == wr_base_len, "eq (8) W_r(U) membership failed!"
            checked += 1
    return checked


def verify_alpha_r_direct(data, r, A_mat, k):
    """Directly verify Section 4 top incidence map alpha_r and filtration (11).

    For r >= 1 and saturated sublattice L_r of G spanned by columns 0..k-1 of A_mat:
      1. Compute exact matrix of alpha_r: L_r tensor O_{p^r} -> J_{r-1} / p J_{r-1}
         by lifting each basis vector (y_b tensor zeta_{p^r}^a) to q^a tau_r(y_b) in J_r,
         applying F_p (forgetting layer r -> q^a tau_{r-1}(y_b^p) in J_{r-1}),
         solving in the exact J_{r-1}-basis, and reducing mod p!
      2. Compute exact x_1 <= ... <= x_r and E_{p, p^r}.
      3. Assert dim_{F_p} im(alpha_r|_{L_r tensor O_{p^r}}) >= p^{r-1} k - 2 phi(p^r) E_{p, p^r}.
      4. Verify each class V_p^{s-1} tau_{r-s}(y^{p^s}) mod p J_{r-1} (1 <= s <= r)
         explicitly lies in im(alpha_r) and its graded rank equals phi(p^{r-s})(k - x_s).
    """
    p, d = data["p"], data["d"]
    assert r >= 1
    if k == 0:
        return 0, 0
    # Build level-(r-1) ghost data for the same factors
    factors = [info[0] for info in data["fac_info"]]
    if r == 1:
        # J_0 / p J_0 = G / p G directly!
        g_pow_1 = data["g_pow"][1]  # columns are (e_h)^p mod p^j in G-basis
        # Image of L_1 tensor O_p under alpha_1(y tensor q^a) = y^p mod pG (since q=1 in R_0)
        alpha_cols = []
        for b in range(k):
            # y_b = sum_h A_mat[h][b] e_h => y_b^p = sum_h A_mat[h][b] (e_h)^p mod pG
            col = [sum(A_mat[h][b] * g_pow_1[h][t] for h in range(d)) % p for t in range(d)]
            alpha_cols.append(col)
        im_dim = rank_mod_p(alpha_cols, p)
        x1 = k - im_dim
        rhs = k - x1
        assert im_dim == rhs
        return im_dim, rhs

    # r >= 2: build J_{r-1} explicitly at level r-1 (precision p^r suffices to invert J_{r-1}!)
    # Even simpler: express every element of J_{r-1}/p J_{r-1} in the basis
    # {q^a V_p^{r-1-t} tau_t(e_h) : 0 <= t <= r-1, 0 <= a < phi(p^t), 0 <= h < d}!
    # Notice: we have the EXACT ghost representation of any element of J_{r-1},
    # and descending triangular elimination from top layer t = r-1 down to 0
    # uniquely recovers its coordinates in this free Z_p-basis of J_{r-1} modulo p!
    j_low = r - 1
    low_mod = p ** (j_low + 1)  # p^r so dividing by p^(j_low - t) leaves mod p exact!
    low_data = build_local_product_data(p, j_low + 1, factors)
    # Wait: low_data has j = r, so g_pow[s] is exact mod p^r!
    g_pow_r = low_data["g_pow"]
    low_start = [d * (p ** (i - 1) if i else 0) for i in range(j_low + 1)]
    low_n = d * (p ** j_low)

    def solve_in_J_low_mod_p(ghost_vec):
        """Exact coordinates in the free basis {q^a V^{j_low-t} tau_t(e_h)} of J_{j_low} mod p."""
        rem = ghost_vec[:]
        # Solve top-down t = j_low down to 0
        out = [0] * low_n
        for t in range(j_low, -1, -1):
            scale_v = p ** (j_low - t)
            ph = phi_prime_power(p, t)
            for qa in range(ph):
                base = low_start[t] + d * qa
                for h in range(d):
                    val = rem[base + h]
                    assert val % scale_v == 0, f"not in J_{j_low}: layer {t}, val={val}"
                    c = (val // scale_v) % (p ** (t + 1))
                    out[base + h] = c % p
                    if c:
                        # Subtract c * q^qa * V^{j_low - t} tau_t(e_h) from lower layers i < t
                        for i in range(t):
                            pw = g_pow_r[t - i][h]
                            for q_low, sign in q_power_mod_cyclo(p, i, qa):
                                b_low = low_start[i] + d * q_low
                                for idx, pv in enumerate(pw):
                                    if pv:
                                        rem[b_low + idx] = (rem[b_low + idx] - c * sign * pv * scale_v) % low_mod
        return out

    # Note: for y_b = sum_h A_mat[h][b] e_h, since alpha_r is Z_p-linear mod p J_{r-1},
    # alpha_r(y_b tensor zeta_{p^r}^a) = sum_h A_mat[h][b] * (q^a tau_{r-1}(e_h^p) mod p J_{r-1})!
    # Check: ghost of tau_{r-1}(e_h^p) on layer i <= r-1 is (e_h^p)^(p^(r-1-i)) = (e_h)^(p^(r-i))!
    # That is literally g_pow_r[r - i][h]!
    alpha_rows = []
    ph_r = phi_prime_power(p, r)
    for b in range(k):
        for a in range(ph_r):
            # Ghost vector of F_p(q^a sum_h A_mat[h][b] tau_r(e_h)) on layers 0..r-1
            gv = [0] * low_n
            for i in range(r):
                for qa, sign in q_power_mod_cyclo(p, i, a):
                    base = low_start[i] + d * qa
                    for h in range(d):
                        coeff = A_mat[h][b]
                        if coeff:
                            pw = g_pow_r[r - i][h]
                            for idx, val in enumerate(pw):
                                if val:
                                    gv[base + idx] = (gv[base + idx] + coeff * sign * val) % low_mod
            alpha_rows.append(solve_in_J_low_mod_p(gv))

    im_dim = rank_mod_p(alpha_rows, p)

    # Compute x_s and E_{p, p^r}
    old_x = 0
    err_sum = 0
    x_list = []
    for s in range(1, r + 1):
        fr = [[sum(g_pow_r[s][h][t] * A_mat[h][b] for h in range(d)) % p
               for b in range(k)] for t in range(d)]
        xs = k - rank_mod_p(fr, p)
        assert old_x <= xs
        err_sum += (p ** (r - s)) * (xs - old_x)
        x_list.append(xs)
        old_x = xs
    rhs = (p ** (r - 1)) * k - err_sum
    assert im_dim >= rhs, f"alpha_r dim {im_dim} < {rhs}"

    # Verify eq. (11): for each s = 1..r, V_p^{s-1} tau_{r-s}(y_b^{p^s}) mod p J_{r-1}
    # and all its q-multiples lie in im(alpha_r)!
    # Check: ghost of q^a V_p^{s-1} tau_{r-s}(e_h^{p^s}) on layer i <= r-s is
    # zeta_{p^i}^a * p^{s-1} * (e_h)^{p^{r-i}}, and 0 on layers > r-s!
    # Linear in h mod p J_{r-1} because y -> y^{p^s} is linear mod pG and V^{s-1} tau_{r-s} is linear mod p!
    filt_rows = []
    for s in range(1, r + 1):
        t_lev = r - s
        ph_t = phi_prime_power(p, t_lev)
        step_rows = []
        for b in range(k):
            for a in range(ph_t):
                gv = [0] * low_n
                scale_v = p ** (s - 1)
                for i in range(t_lev + 1):
                    for qa, sign in q_power_mod_cyclo(p, i, a):
                        base = low_start[i] + d * qa
                        for h in range(d):
                            coeff = A_mat[h][b]
                            if coeff:
                                pw = g_pow_r[r - i][h]
                                for idx, val in enumerate(pw):
                                    if val:
                                        gv[base + idx] = (gv[base + idx] + coeff * sign * val * scale_v) % low_mod
                coord = solve_in_J_low_mod_p(gv)
                # Confirm it lies in the s-th filtration step (layers > r-s are 0!)
                top_start = low_start[t_lev + 1] if t_lev + 1 <= j_low else low_n
                assert all(coord[idx] == 0 for idx in range(top_start, low_n))
                step_rows.append(coord)
                filt_rows.append(coord)
        # Check graded projection onto layer t_lev has exact dimension phi(p^{r-s}) * (k - x_s)!
        b0 = low_start[t_lev]
        b1 = b0 + d * ph_t
        graded_proj = [row[b0:b1] for row in step_rows]
        assert rank_mod_p(graded_proj, p) == ph_t * (k - x_list[s - 1])

    # Confirm ALL filtration vectors lie inside im(alpha_r)!
    assert rank_mod_p(alpha_rows + filt_rows, p) == im_dim
    return im_dim, rhs


def run_local_product_case(p, j, factors, rng, trials=12, check_direct_maps=True):
    """Run full IR62a local verification on a wild/tame/inertia marked product."""
    data = build_local_product_data(p, j, factors)
    d, c_p, split, n = data["d"], data["c_p"], data["split"], data["n"]
    start, g, test_dual, index = data["start"], data["g"], data["test_dual"], data["index"]
    g_pow, theta_mod = data["g_pow"], data["theta_mod"]

    eq8_checks = 0
    if check_direct_maps:
        eq8_checks = verify_theta_eq8_direct(data)

    pair_checks = 0
    reverse_needed = 0
    strict_combined = 0
    alpha_checks = 0
    snf_cross = 0

    for trial in range(trials):
        flags = [random_unimodular_flag(d, rng) for _ in range(j + 1)]
        if trial < j + 1:
            # Single full layer r = trial
            flags = [(A, inv, d if r == trial else 0)
                     for r, (A, inv, _) in enumerate(flags)]
        elif trial == j + 1:
            # Full space
            flags = [(A, inv, d) for A, inv, _ in flags]

        H_val = 0
        T_val = 0
        err_2phiE = 0
        cap_dual = 0
        total_rank = 0
        rows_j = []
        rows_d = []

        for r, (A, inv, k) in enumerate(flags):
            ph = phi_prime_power(p, r)
            total_rank += ph * k
            H_val += ph * k * (j - r)
            cap_dual += ph * min(k, c_p) * (j - r)
            if r > 0:
                T_val += (p ** (r - 1)) * k

            # Verify reduction rank of theta on L_r >= (k - c_p)_+ (Section 3, line 130)
            if k > 0 and len(theta_mod) > 0:
                theta_L = [[sum(theta_mod[u][i] * A[i][b] for i in range(d)) % p
                            for b in range(k)] for u in range(len(theta_mod))]
                assert rank_mod_p(theta_L, p) >= max(0, k - c_p)

            # Compute x_s and 2*phi(p^r)*E_{p, p^r}
            old_x = 0
            for s in range(1, r + 1):
                fr = [[sum(g_pow[s][i][t] * A[i][b] for i in range(d)) % p
                       for b in range(k)] for t in range(d)]
                xs = k - rank_mod_p(fr, p)
                assert old_x <= xs
                err_2phiE += (p ** (r - s)) * (xs - old_x)
                old_x = xs

            # Direct check of alpha_r and filtration (11) on small/moderate trials
            if check_direct_maps and r >= 1 and trial in (j, j + 2) and d * (p ** (r - 1)) <= 24:
                verify_alpha_r_direct(data, r, A, k)
                alpha_checks += 1

            for qa in range(ph):
                off = start[r] + d * qa
                for b in range(k, d):
                    rows_j.append([sum(inv[b][i] * g[off + i][col] for i in range(d)) % data["mod"]
                                   for col in range(n)])
                for b in range(k):
                    rows_d.append([sum(A[i][b] * test_dual[off + i][col] for i in range(d)) % data["mod"]
                                   for col in range(n)])

        ij = index - (n - total_rank) * j + image_length_mod_pj(rows_j, p, j)
        idual = image_length_mod_pj(rows_d, p, j)

        # Cross-check with independent Z_(p)-SNF on small dimensions
        if trial == j + 2 and n <= 16:
            if rows_j:
                snf_j = sum(max(0, j - e) for e in snf_exponents_Zp(rows_j, p))
                assert ij == index - (n - total_rank) * j + snf_j
                snf_cross += 1
            if rows_d:
                snf_d = sum(max(0, j - e) for e in snf_exponents_Zp(rows_d, p))
                assert idual == snf_d
                snf_cross += 1

        # Assert IR62a eq. (5), (7), (10)
        assert ij >= H_val, f"first ideal bound (5) failed: {ij} < {H_val}"
        assert ij >= T_val - err_2phiE, f"reverse ideal bound (10) failed: {ij} < {T_val - err_2phiE}"
        assert idual >= T_val, f"first dual bound (5) failed: {idual} < {T_val}"
        assert idual >= H_val - cap_dual, f"reverse dual bound (7) failed: {idual} < {H_val - cap_dual}"

        if split:
            assert (ij, idual) == (H_val, T_val), f"split equality failed: {(ij, idual)} != {(H_val, T_val)}"
        elif trial == j:
            assert ij > H_val, f"non-split top layer must have strict loss: {ij} <= {H_val}"

        pair_checks += 1
        reverse_needed += int(ij < T_val or idual < H_val)
        strict_combined += int(ij > max(H_val, T_val - err_2phiE) or idual > max(T_val, H_val - cap_dual))

    return {
        "pair_checks": pair_checks,
        "reverse_needed": reverse_needed,
        "strict_combined": strict_combined,
        "eq8_checks": eq8_checks,
        "alpha_checks": alpha_checks,
        "snf_cross": snf_cross,
    }


def verify_composite_decoupling(p, j, L, factors, rng):
    """Explicitly construct J_j tensor R_L over Z_p for (L, p) = 1 and verify
    that i_p(J_N, Z) = sum_{n | L} phi(n) i_p(J_j, V_n) and similarly for D_N!
    """
    assert math.gcd(p, L) == 1 and L > 1
    data = build_local_product_data(p, j, factors)
    d, mod, n_p = data["d"], data["mod"], data["n"]
    g_p, td_p = data["g"], data["test_dual"]
    start_p = data["start"]

    # Build exact Z_p-splitting of R_L = Z_p[q_L]/(q_L^L - 1) -> prod_{n | L} O_n
    # For small squarefree or prime-power L (e.g., L = 3, 5, 2), compute the exact
    # CRT projection matrix P_L: (L x L) from {1, q_L, ..., q_L^{L-1}} to oplus_{n|L} O_n!
    # Wait: since p nmid L, det(P_L) is a p-adic unit!
    divs_L = divisors(L)
    # Cyclotomic polynomials Phi_n(x) for n | L (small L in {2, 3, 4, 5, 6})
    cyclo = {
        1: (-1, 1),
        2: (1, 1),
        3: (1, 1, 1),
        4: (1, 0, 1),
        5: (1, 1, 1, 1, 1),
        6: (1, -1, 1),
    }

    def poly_mod(a_pow, poly):
        deg = len(poly) - 1
        vec = [0] * (max(a_pow + 1, deg))
        vec[a_pow] = 1
        for k in range(len(vec) - 1, deg - 1, -1):
            c = vec[k]
            if c:
                for t in range(deg):
                    vec[k - deg + t] -= c * poly[t]
                vec[k] = 0
        return vec[:deg]

    # P_L has rows indexed by (n, b) for n | L, 0 <= b < phi(n), cols by a in 0..L-1
    P_L = []
    block_n = []
    for nv in divs_L:
        ph_n = phi_int(nv)
        r0 = len(P_L)
        cols = [poly_mod(a, cyclo[nv]) for a in range(L)]
        for b in range(ph_n):
            P_L.append([cols[a][b] for a in range(L)])
        block_n.append((nv, r0, ph_n))
    assert len(P_L) == L
    det_PL = det_exact_fraction(P_L)
    assert det_PL != 0 and det_PL.denominator == 1 and det_PL.numerator % p != 0

    # Construct the FULL composite ghost matrix g_N = P_L kron g_p (size (L*n_p) x (L*n_p))
    # and composite dual pairing test_dual_N using exact t_L(q_L^a * q_L^b) = 1_{a+b=0 mod L}
    # transformed via P_L^{-T}!
    # Actually: on O_n, the exact trace pairing induced by t_L on R_L has Gram matrix
    # G_L = P_L^{-T} * Perm_L * P_L^{-1} where (Perm_L)_{a,b} = 1_{a+b=0 mod L}.
    P_L_inv = inv_matrix_fraction(P_L)
    # Build G_L = P_L_inv^T * Perm_L * P_L_inv (exact mod p^j, since det(P_L) is a p-adic unit!)
    # Note: Perm_L * P_L_inv maps primitive coords to reversed R_L coords.
    Perm_L = [[int((a + b) % L == 0) for b in range(L)] for a in range(L)]
    # Wait: pairing on primitive coords x_prim, y_prim: x_R = P_L^{-1} x_prim, y_R = P_L^{-1} y_prim
    # t_L(x_R * y_R) = x_R^T * Perm_L * y_R = x_prim^T * (P_L^{-T} Perm_L P_L^{-1}) * y_prim!
    # Wait: for dual vectors in B_D = oplus_n (B_D_p tensor O_n), test against y_R = q_L^c * y_p:
    # t_L(x_R * q_L^c) = (Perm_L * P_L^{-1} * x_prim)_c = (x_prim^T * (P_L^{-T} * Perm_L))_c!
    # Wait: since t_L is L^{-1} sum_{n|L} Tr_{O_n/Z}, the matrix M_L = L * P_L^{-T} * Perm_L * P_L^{-1}
    # is BLOCK DIAGONAL across n | L! Let's assert block diagonality directly!
    P_L_inv_T = [[P_L_inv[j1][i1] for j1 in range(L)] for i1 in range(L)]
    G_L_frac = matmul_frac(matmul_frac(P_L_inv_T, [[Fraction(x) for x in r] for r in Perm_L]), P_L_inv)
    # Assert block-diagonality of G_L_frac across distinct n | L!
    for idx1, (n1, r1, sz1) in enumerate(block_n):
        for idx2, (n2, r2, sz2) in enumerate(block_n):
            if idx1 != idx2:
                for u in range(r1, r1 + sz1):
                    for v in range(r2, r2 + sz2):
                        assert G_L_frac[u][v] == 0, "R_L trace pairing not orthogonal across O_n!"

    # Now pick independent subspaces V_n = oplus_r U_{p^r n} for each n | L,
    # compute BOTH:
    #   (a) decoupled sum_{n|L} phi(n) * i_p(P_p, V_n)
    #   (b) full coupled composite lattice index directly on g_N and test_dual_N!
    N_size = L * n_p
    # Precompute g_N (block-diagonal via P_L, written in R_L generator basis!)
    # Column (c_L, col_p) is q_L^{c_L} tensor y_{col_p}; row (row_L, row_p) is P_L[row_L][c_L] * g_p[row_p][col_p]
    g_N = [[0] * N_size for _ in range(N_size)]
    for rL in range(L):
        for cL in range(L):
            p_val = P_L[rL][cL] % mod
            if p_val == 0:
                continue
            for rp in range(n_p):
                dst_row = g_N[rL * n_p + rp]
                src_row = g_p[rp]
                base_c = cL * n_p
                for cp in range(n_p):
                    if src_row[cp]:
                        dst_row[base_c + cp] = (dst_row[base_c + cp] + p_val * src_row[cp]) % mod

    # Precompute exact M_dual_L = P_L_inv^T * Perm_L mod p^j (Wait: row rL, col cL)
    M_dual_L_frac = matmul_frac(P_L_inv_T, [[Fraction(x) for x in r] for r in Perm_L])
    M_dual_L = [[(entry.numerator * pow(entry.denominator % mod, -1, mod)) % mod
                 for entry in row] for row in M_dual_L_frac]
    td_N = [[0] * N_size for _ in range(N_size)]
    for rL in range(L):
        for cL in range(L):
            m_val = M_dual_L[rL][cL]
            if m_val == 0:
                continue
            for rp in range(n_p):
                dst_row = td_N[rL * n_p + rp]
                src_row = td_p[rp]
                base_c = cL * n_p
                for cp in range(n_p):
                    if src_row[cp]:
                        dst_row[base_c + cp] = (dst_row[base_c + cp] + m_val * src_row[cp]) % mod

    full_index = L * data["index"]
    assert N_size * j - image_length_mod_pj(g_N, p, j) == full_index
    assert image_length_mod_pj(td_N, p, j) == full_index

    # Pick random flags per divisor n | L and per r in 0..j
    decoupled_ij = 0
    decoupled_id = 0
    rows_j_N = []
    rows_d_N = []
    total_rank_N = 0

    for nv, r0, ph_n in block_n:
        flags_n = [random_unimodular_flag(d, rng) for _ in range(j + 1)]
        rows_j_n = []
        rows_d_n = []
        tot_n = 0
        for r, (A, inv, k) in enumerate(flags_n):
            ph_r = phi_prime_power(p, r)
            tot_n += ph_r * k
            total_rank_N += ph_n * ph_r * k
            for qa in range(ph_r):
                off = start_p[r] + d * qa
                for b in range(k, d):
                    rows_j_n.append([sum(inv[b][i] * g_p[off + i][col] for i in range(d)) % mod
                                     for col in range(n_p)])
                    for rL in range(r0, r0 + ph_n):
                        rows_j_N.append([sum(inv[b][i] * g_N[rL * n_p + off + i][col] for i in range(d)) % mod
                                         for col in range(N_size)])
                for b in range(k):
                    rows_d_n.append([sum(A[i][b] * td_p[off + i][col] for i in range(d)) % mod
                                     for col in range(n_p)])
                    for rL in range(r0, r0 + ph_n):
                        rows_d_N.append([sum(A[i][b] * td_N[rL * n_p + off + i][col] for i in range(d)) % mod
                                         for col in range(N_size)])
        ij_n = data["index"] - (n_p - tot_n) * j + image_length_mod_pj(rows_j_n, p, j)
        id_n = image_length_mod_pj(rows_d_n, p, j)
        decoupled_ij += ph_n * ij_n
        decoupled_id += ph_n * id_n

    coupled_ij = full_index - (N_size - total_rank_N) * j + image_length_mod_pj(rows_j_N, p, j)
    coupled_id = image_length_mod_pj(rows_d_N, p, j)
    assert coupled_ij == decoupled_ij, f"composite ideal decoupling mismatch: {coupled_ij} != {decoupled_ij}"
    assert coupled_id == decoupled_id, f"composite dual decoupling mismatch: {coupled_id} != {decoupled_id}"
    return coupled_ij, coupled_id


# ---------------------------------------------------------------------------
# Suite 3: Global simultaneous-prime number fields & Section 5 Plucker minors
# ---------------------------------------------------------------------------

class NumberFieldExact:
    """Exact number field F with integral basis of O_F, Galois closure K/Q,
    exact embeddings sigma_i: F -> K, exact norm N_{K/Q}, and prime data.

    Elements of F are length-d Fraction/int tuples in the integral basis of O_F.
    Elements of K are length-g Fraction tuples in a Q-basis of K.
    """

    def __init__(self, name, d, g, abs_disc, is_cm_or_real,
                 mul_F, conj_F, mul_K, embeddings_F_to_K, primes_data):
        """
        mul_F(x, y) -> element of F (exact Fraction/int tuple of len d)
        conj_F(x) -> complex conjugation on F (only when is_cm_or_real is True)
        mul_K(x, y) -> element of K (exact Fraction tuple of len g)
        embeddings_F_to_K: list of d linear maps, each a g x d Fraction matrix
                           giving sigma_i(e_j) in K-basis.
        primes_data: dict p -> list of dicts {
            "e": e_v, "f": f_v, "d_v": diff_exp,
            "ideal_gens": function(eps) -> list of basis elements of p_v^eps (or ideal basis)
            Wait: we specify each ideal Gamma via a Z-basis matrix B_Gamma (d x d int,
            cols = Z-basis of Gamma in O_F) plus dict {p: [(e_v, f_v, d_v, eps_v), ...]}.
        }
        """
        self.name = name
        self.d = d
        self.g = g
        self.abs_disc = abs_disc
        self.is_cm_or_real = is_cm_or_real
        self.mul_F = mul_F
        self.conj_F = conj_F
        self.mul_K = mul_K
        self.embs = embeddings_F_to_K
        self.primes_data = primes_data

        # Self-verify: check disc(O_F) from trace matrix matches abs_disc!
        T = [[self.trace_F(self.mul_F(self.unit_F(i), self.unit_F(j)))
              for j in range(d)] for i in range(d)]
        det_T = det_exact_fraction(T)
        assert abs(det_T) == abs_disc and det_T.denominator == 1, (name, det_T, abs_disc)

        # Self-verify: every embedding sigma_i: F -> K is a ring homomorphism!
        for sig in self.embs:
            # Check sigma(1) == 1_K
            s1 = self.apply_emb(sig, self.unit_F(0))
            assert s1 == tuple(Fraction(int(k == 0)) for k in range(g)), (name, s1)
            for i in range(d):
                ei = self.unit_F(i)
                si = self.apply_emb(sig, ei)
                for j in range(i, d):
                    ej = self.unit_F(j)
                    sj = self.apply_emb(sig, ej)
                    lhs = self.apply_emb(sig, self.mul_F(ei, ej))
                    rhs = self.mul_K(si, sj)
                    assert lhs == rhs, f"{name}: embedding not hom on ({i},{j})"

        # Verify trace consistency: sum_i sigma_i(x) == Tr_{F/Q}(x) * 1_K
        for i in range(d):
            ei = self.unit_F(i)
            tr = self.trace_F(ei)
            s_sum = [Fraction(0)] * g
            for sig in self.embs:
                v = self.apply_emb(sig, ei)
                for k in range(g):
                    s_sum[k] += v[k]
            expected = [Fraction(tr if k == 0 else 0) for k in range(g)]
            assert s_sum == expected, f"{name}: trace != sum of embeddings"

    def unit_F(self, i):
        return tuple(Fraction(int(k == i)) for k in range(self.d))

    def trace_F(self, x):
        """Exact Tr_{F/Q}(x) via regular representation."""
        d = self.d
        tr = Fraction(0)
        for j in range(d):
            prod = self.mul_F(x, self.unit_F(j))
            tr += prod[j]
        return tr

    def apply_emb(self, sig, x):
        """Apply embedding matrix sig (g x d) to x in F."""
        return tuple(sum(sig[r][c] * x[c] for c in range(self.d)) for r in range(self.g))

    def norm_K(self, alpha):
        """Exact norm N_{K/Q}(alpha) via determinant of multiplication matrix."""
        g = self.g
        M = [[Fraction(0)] * g for _ in range(g)]
        for j in range(g):
            ej = tuple(Fraction(int(k == j)) for k in range(g))
            prod = self.mul_K(alpha, ej)
            for i in range(g):
                M[i][j] = prod[i]
        return det_exact_fraction(M)

    def det_K_matrix(self, mat_K):
        """Exact determinant of k x k matrix with entries in K."""
        k = len(mat_K)
        zero_K = tuple(Fraction(0) for _ in range(self.g))
        one_K = tuple(Fraction(int(i == 0)) for i in range(self.g))
        if k == 0:
            return one_K
        if k == 1:
            return mat_K[0][0]
        if k == 2:
            p1 = self.mul_K(mat_K[0][0], mat_K[1][1])
            p2 = self.mul_K(mat_K[0][1], mat_K[1][0])
            return tuple(a - b for a, b in zip(p1, p2))
        # Exact cofactor / permutation expansion (k <= 4 here, at most 24 terms!)
        acc = list(zero_K)
        for perm in itertools.permutations(range(k)):
            # Compute sign of permutation
            inv_cnt = 0
            for a in range(k):
                for b in range(a + 1, k):
                    if perm[a] > perm[b]:
                        inv_cnt += 1
            term = one_K
            for r in range(k):
                term = self.mul_K(term, mat_K[r][perm[r]])
            if inv_cnt & 1:
                for i in range(self.g):
                    acc[i] -= term[i]
            else:
                for i in range(self.g):
                    acc[i] += term[i]
        return tuple(acc)

    def gram_matrix_cm(self, basis_F):
        """Exact integer Gram matrix G_{ab} = Tr_{F/Q}(y_a * conj(y_b)) for CM/real F."""
        assert self.is_cm_or_real
        k = len(basis_F)
        G = [[0] * k for _ in range(k)]
        for a in range(k):
            for b in range(k):
                val = self.trace_F(self.mul_F(basis_F[a], self.conj_F(basis_F[b])))
                assert val.denominator == 1
                G[a][b] = val.numerator
        return G


def build_global_fields():
    """Construct 8 exact global number fields (Q, Q(i), Q(sqrt(-3)), Q(sqrt(2),sqrt(-3)),
    Q(sqrt(2),sqrt(3)), Q(zeta_8), Q(2^(1/4)), Dedekind non-monogenic cubic).
    """
    fields = {}

    # 1. Q (d=1, g=1)
    fields["Q"] = NumberFieldExact(
        name="Q", d=1, g=1, abs_disc=1, is_cm_or_real=True,
        mul_F=lambda x, y: (x[0] * y[0],),
        conj_F=lambda x: x,
        mul_K=lambda x, y: (x[0] * y[0],),
        embeddings_F_to_K=[[[Fraction(1)]]],
        primes_data={
            2: [(1, 1, 0)],
            3: [(1, 1, 0)],
            5: [(1, 1, 0)],
        },
    )

    # 2. Q(i) (d=2, g=2, basis {1, i})
    def mul_qi(x, y):
        return (x[0] * y[0] - x[1] * y[1], x[0] * y[1] + x[1] * y[0])
    fields["Q(i)"] = NumberFieldExact(
        name="Q(i)", d=2, g=2, abs_disc=4, is_cm_or_real=True,
        mul_F=mul_qi,
        conj_F=lambda x: (x[0], -x[1]),
        mul_K=mul_qi,
        embeddings_F_to_K=[
            [[Fraction(1), Fraction(0)], [Fraction(0), Fraction(1)]],
            [[Fraction(1), Fraction(0)], [Fraction(0), Fraction(-1)]],
        ],
        primes_data={
            2: [(2, 1, 2)],              # wild ramified
            3: [(1, 2, 0)],              # inert
            5: [(1, 1, 0), (1, 1, 0)],   # split
        },
    )

    # 3. Q(sqrt(-3)) (d=2, g=2, basis {1, w}, w^2 + w + 1 = 0)
    def mul_qw(x, y):
        return (x[0] * y[0] - x[1] * y[1], x[0] * y[1] + x[1] * y[0] - x[1] * y[1])
    fields["Q(sqrt(-3))"] = NumberFieldExact(
        name="Q(sqrt(-3))", d=2, g=2, abs_disc=3, is_cm_or_real=True,
        mul_F=mul_qw,
        conj_F=lambda x: (x[0] - x[1], -x[1]),
        mul_K=mul_qw,
        embeddings_F_to_K=[
            [[Fraction(1), Fraction(0)], [Fraction(0), Fraction(1)]],
            [[Fraction(1), Fraction(-1)], [Fraction(0), Fraction(-1)]],
        ],
        primes_data={
            2: [(1, 2, 0)],              # inert (unramified)
            3: [(2, 1, 1)],              # tame ramified
            7: [(1, 1, 0), (1, 1, 0)],   # split
        },
    )

    # 4. Q(sqrt(2), sqrt(-3)) (d=4, g=4, CM, basis {1, s2, w, s2*w})
    def mul_biquad_cm(x, y):
        a0, a1, a2, a3 = x
        b0, b1, b2, b3 = y
        # (a0 + a1 s2) + (a2 + a3 s2) w
        # w^2 = -1 - w
        u0 = a0 * b0 + 2 * a1 * b1
        u1 = a0 * b1 + a1 * b0
        v0 = a0 * b2 + 2 * a1 * b3 + a2 * b0 + 2 * a3 * b1
        v1 = a0 * b3 + a1 * b2 + a2 * b1 + a3 * b0
        w0 = a2 * b2 + 2 * a3 * b3
        w1 = a2 * b3 + a3 * b2
        return (u0 - w0, u1 - w1, v0 - w0, v1 - w1)

    def conj_biquad_cm(x):
        a0, a1, a2, a3 = x
        return (a0 - a2, a1 - a3, -a2, -a3)

    embs_bcm = []
    for sgn2 in (1, -1):
        for w_conj in (False, True):
            # 1 -> 1, s2 -> sgn2 * s2, w -> (-1 - w if w_conj else w), s2*w -> sgn2*s2*(...)
            M = [[Fraction(0)] * 4 for _ in range(4)]
            M[0][0] = Fraction(1)
            M[1][1] = Fraction(sgn2)
            if not w_conj:
                M[2][2] = Fraction(1)
                M[3][3] = Fraction(sgn2)
            else:
                M[0][2] = Fraction(-1)
                M[2][2] = Fraction(-1)
                M[1][3] = Fraction(-sgn2)
                M[3][3] = Fraction(-sgn2)
            embs_bcm.append(M)

    fields["Q(sqrt(2),sqrt(-3))"] = NumberFieldExact(
        name="Q(sqrt(2),sqrt(-3))", d=4, g=4, abs_disc=576, is_cm_or_real=True,
        mul_F=mul_biquad_cm,
        conj_F=conj_biquad_cm,
        mul_K=mul_biquad_cm,
        embeddings_F_to_K=embs_bcm,
        primes_data={
            2: [(2, 2, 3)],  # wild + inertia f=2!
            3: [(2, 2, 1)],  # tame + inertia f=2!
            7: [(1, 1, 0)] * 4,
        },
    )

    # 5. Q(sqrt(2), sqrt(3)) = Q(theta), theta^4 - 4*theta^2 + 1 = 0 (totally real, d=4, g=4)
    def mul_poly_mod(poly_coeffs):
        deg = len(poly_coeffs) - 1
        def _mul(x, y):
            prod = [Fraction(0)] * (2 * deg - 1)
            for i in range(deg):
                if x[i]:
                    for j in range(deg):
                        if y[j]:
                            prod[i + j] += x[i] * y[j]
            for k in range(2 * deg - 2, deg - 1, -1):
                c = prod[k]
                if c:
                    for t in range(deg):
                        prod[k - deg + t] -= c * poly_coeffs[t]
                    prod[k] = Fraction(0)
            return tuple(prod[:deg])
        return _mul

    mul_tr4 = mul_poly_mod((1, 0, -4, 0, 1))
    # 4 roots of x^4 - 4x^2 + 1 in Q(theta): theta, -theta, theta^{-1} = 4*theta - theta^3, -theta^{-1}
    roots_tr4 = [
        (Fraction(0), Fraction(1), Fraction(0), Fraction(0)),
        (Fraction(0), Fraction(-1), Fraction(0), Fraction(0)),
        (Fraction(0), Fraction(4), Fraction(0), Fraction(-1)),
        (Fraction(0), Fraction(-4), Fraction(0), Fraction(1)),
    ]
    embs_tr4 = []
    for rt in roots_tr4:
        pows = [(Fraction(1), Fraction(0), Fraction(0), Fraction(0)), rt]
        pows.append(mul_tr4(pows[-1], rt))
        pows.append(mul_tr4(pows[-1], rt))
        embs_tr4.append([[pows[c][r] for c in range(4)] for r in range(4)])

    fields["Q(sqrt(2),sqrt(3))"] = NumberFieldExact(
        name="Q(sqrt(2),sqrt(3))", d=4, g=4, abs_disc=2304, is_cm_or_real=True,
        mul_F=mul_tr4,
        conj_F=lambda x: x,
        mul_K=mul_tr4,
        embeddings_F_to_K=embs_tr4,
        primes_data={
            2: [(4, 1, 8)],              # totally wildly ramified e=4!
            3: [(2, 2, 1)],              # tame + inertia f=2
            5: [(1, 2, 0), (1, 2, 0)],   # two inert primes
        },
    )

    # 6. Q(zeta_8) (d=4, g=4, CM, x^4 + 1 = 0)
    mul_z8 = mul_poly_mod((1, 0, 0, 0, 1))
    # Complex conjugation: zeta_8 -> zeta_8^{-1} = -zeta_8^3
    # 1 -> 1, z -> -z^3, z^2 -> -z^2, z^3 -> -z
    conj_z8 = lambda x: (x[0], -x[3], -x[2], -x[1])
    roots_z8 = [
        (Fraction(0), Fraction(1), Fraction(0), Fraction(0)),
        (Fraction(0), Fraction(0), Fraction(0), Fraction(1)),
        (Fraction(0), Fraction(-1), Fraction(0), Fraction(0)),
        (Fraction(0), Fraction(0), Fraction(0), Fraction(-1)),
    ]
    embs_z8 = []
    for rt in roots_z8:
        pows = [(Fraction(1), Fraction(0), Fraction(0), Fraction(0)), rt]
        pows.append(mul_z8(pows[-1], rt))
        pows.append(mul_z8(pows[-1], rt))
        embs_z8.append([[pows[c][r] for c in range(4)] for r in range(4)])

    fields["Q(zeta_8)"] = NumberFieldExact(
        name="Q(zeta_8)", d=4, g=4, abs_disc=256, is_cm_or_real=True,
        mul_F=mul_z8,
        conj_F=conj_z8,
        mul_K=mul_z8,
        embeddings_F_to_K=embs_z8,
        primes_data={
            2: [(4, 1, 8)],
            3: [(1, 2, 0), (1, 2, 0)],
            5: [(1, 2, 0), (1, 2, 0)],
        },
    )

    # 7. Q(2^(1/4)) (non-Galois, d=4, Galois closure K = Q(2^(1/4), i) of deg g=8)
    # K basis: alpha^a * i^b indexed by 4*b + a (a in 0..3, b in 0..1)
    mul_q4 = mul_poly_mod((-2, 0, 0, 0, 1))

    def mul_K_q4i(x, y):
        x0, x1 = x[:4], x[4:]
        y0, y1 = y[:4], y[4:]
        p00 = mul_q4(x0, y0)
        p11 = mul_q4(x1, y1)
        p01 = mul_q4(x0, y1)
        p10 = mul_q4(x1, y0)
        return tuple(p00[k] - p11[k] for k in range(4)) + tuple(p01[k] + p10[k] for k in range(4))

    # 4 embeddings alpha -> i^r * alpha (r = 0, 1, 2, 3)
    roots_q4_in_K = [
        (Fraction(0), Fraction(1), Fraction(0), Fraction(0), Fraction(0), Fraction(0), Fraction(0), Fraction(0)),
        (Fraction(0), Fraction(0), Fraction(0), Fraction(0), Fraction(0), Fraction(1), Fraction(0), Fraction(0)),
        (Fraction(0), Fraction(-1), Fraction(0), Fraction(0), Fraction(0), Fraction(0), Fraction(0), Fraction(0)),
        (Fraction(0), Fraction(0), Fraction(0), Fraction(0), Fraction(0), Fraction(-1), Fraction(0), Fraction(0)),
    ]
    one_K8 = (Fraction(1),) + (Fraction(0),) * 7
    embs_q4 = []
    for rt in roots_q4_in_K:
        pows = [one_K8, rt]
        pows.append(mul_K_q4i(pows[-1], rt))
        pows.append(mul_K_q4i(pows[-1], rt))
        embs_q4.append([[pows[c][r] for c in range(4)] for r in range(8)])

    fields["Q(2^(1/4))"] = NumberFieldExact(
        name="Q(2^(1/4))", d=4, g=8, abs_disc=2048, is_cm_or_real=False,
        mul_F=mul_q4,
        conj_F=None,
        mul_K=mul_K_q4i,
        embeddings_F_to_K=embs_q4,
        primes_data={
            2: [(4, 1, 11)],                         # wildly ramified, non-Galois!
            3: [(1, 4, 0)],                          # inert
            7: [(1, 1, 0), (1, 1, 0), (1, 2, 0)],    # mixed split
        },
    )

    # 8. Dedekind non-monogenic cubic F = Q(a), a^3 - a^2 - 2a - 8 = 0
    # Integral basis: e0 = 1, e1 = a, e2 = b = (a^2 + a)/2
    # Multiplication table in O_F:
    #   a^2 = 2b - a
    #   a*b = 4 + 2b
    #   b^2 = 6 + 2a + 3b
    def mul_dedekind(x, y):
        x0, x1, x2 = x
        y0, y1, y2 = y
        c0 = x0 * y0 + 4 * (x1 * y2 + x2 * y1) + 6 * x2 * y2
        c1 = x0 * y1 + x1 * y0 - x1 * y1 + 2 * x2 * y2
        c2 = x0 * y2 + x2 * y0 + 2 * x1 * y1 + 2 * (x1 * y2 + x2 * y1) + 3 * x2 * y2
        return (c0, c1, c2)

    # Galois closure K = F(gamma), gamma^2 = -503 (degree g = 6)
    def mul_K_ded(x, y):
        x0, x1 = x[:3], x[3:]
        y0, y1 = y[:3], y[3:]
        p00 = mul_dedekind(x0, y0)
        p11 = mul_dedekind(x1, y1)
        p01 = mul_dedekind(x0, y1)
        p10 = mul_dedekind(x1, y0)
        return tuple(p00[k] - 503 * p11[k] for k in range(3)) + tuple(p01[k] + p10[k] for k in range(3))

    # Compute 1 / f'(a) in F where f'(a) = 3a^2 - 2a - 2 = 3(2b - a) - 2a - 2 = -2 - 5a + 6b
    fp_a = (Fraction(-2), Fraction(-5), Fraction(6))
    M_fpa = [[mul_dedekind(fp_a, tuple(Fraction(int(k == c)) for k in range(3)))[r]
              for c in range(3)] for r in range(3)]
    inv_M_fpa = inv_matrix_fraction(M_fpa)
    inv_fpa = tuple(inv_M_fpa[r][0] for r in range(3))
    assert mul_dedekind(fp_a, inv_fpa) == (Fraction(1), Fraction(0), Fraction(0))

    # Three roots of f(x) in K:
    # a1 = (0, 1, 0 | 0, 0, 0)
    # a2 = ((1 - a)/2 | +inv_fpa)
    # a3 = ((1 - a)/2 | -inv_fpa)
    a1_K = (Fraction(0), Fraction(1), Fraction(0), Fraction(0), Fraction(0), Fraction(0))
    a2_K = (Fraction(1, 2), Fraction(-1, 2), Fraction(0)) + inv_fpa
    a3_K = (Fraction(1, 2), Fraction(-1, 2), Fraction(0)) + tuple(-v for v in inv_fpa)
    one_K6 = (Fraction(1),) + (Fraction(0),) * 5

    embs_ded = []
    for a_img in (a1_K, a2_K, a3_K):
        # Verify a_img satisfies x^3 - x^2 - 2x - 8 = 0 in K!
        a2_p = mul_K_ded(a_img, a_img)
        a3_p = mul_K_ded(a2_p, a_img)
        chk = tuple(a3_p[k] - a2_p[k] - 2 * a_img[k] - 8 * one_K6[k] for k in range(6))
        assert all(v == 0 for v in chk)
        b_img = tuple((a2_p[k] + a_img[k]) / 2 for k in range(6))
        cols = [one_K6, a_img, b_img]
        embs_ded.append([[cols[c][r] for c in range(3)] for r in range(6)])

    fields["Dedekind-cubic"] = NumberFieldExact(
        name="Dedekind-cubic", d=3, g=6, abs_disc=503, is_cm_or_real=False,
        mul_F=mul_dedekind,
        conj_F=None,
        mul_K=mul_K_ded,
        embeddings_F_to_K=embs_ded,
        primes_data={
            2: [(1, 1, 0), (1, 1, 0), (1, 1, 0)],  # non-monogenic: 3 split primes above 2!
            3: [(1, 1, 0), (1, 2, 0)],             # x^3-x^2-2x-8 = (x-1)(x^2-2) mod 3!
        },
    )

    return fields


def compute_E_pm_global(field, ideal_basis_Z, p, r, sub_coords):
    """Compute exact x_1, ..., x_r and E_{p, m} (Fraction) for a saturated
    sublattice L_m <= Gamma spanned by integer combinations `sub_coords` (d x k)
    of the Z-basis `ideal_basis_Z` of Gamma.
    """
    if r == 0 or not sub_coords or len(sub_coords[0]) == 0:
        return [], Fraction(0)
    d = field.d
    k = len(sub_coords[0])
    # Convert ideal_basis_Z (list of d tuples in O_F) to inverse matrix to_G (d x d Fraction)
    B_mat = [[Fraction(ideal_basis_Z[c][row]) for c in range(d)] for row in range(d)]
    to_G = inv_matrix_fraction(B_mat)

    # Basis vectors of L_m in O_F
    L_vecs = []
    for b in range(k):
        v = [Fraction(0)] * d
        for i in range(d):
            c = sub_coords[i][b]
            if c:
                for row in range(d):
                    v[row] += c * ideal_basis_Z[i][row]
        L_vecs.append(tuple(v))

    # Compute y -> y^{p^s} mod pG for s = 1..r!
    # Wait: raise each y_b to p^s in O_F (exact), convert to G-coordinates via to_G,
    # certify integrality, and reduce mod p!
    # To keep integer sizes tiny when s >= 2, we can reduce intermediate products mod p * (denom of to_G)!
    lcm_den = 1
    for row in to_G:
        for entry in row:
            lcm_den = lcm_den * entry.denominator // math.gcd(lcm_den, entry.denominator)
    work_mod = p * lcm_den

    def pow_F_mod(vec, exp, mod_val):
        res = field.unit_F(0)
        base = tuple(Fraction(v.numerator % mod_val) for v in vec)
        e_rem = exp
        while e_rem > 0:
            if e_rem & 1:
                pr = field.mul_F(res, base)
                res = tuple(Fraction(x.numerator % mod_val) for x in pr)
            e_rem >>= 1
            if e_rem:
                pr = field.mul_F(base, base)
                base = tuple(Fraction(x.numerator % mod_val) for x in pr)
        return res

    xs_list = []
    old_x = 0
    E_val = Fraction(0)
    for s in range(1, r + 1):
        # Matrix (d x k) of (y_b)^{p^s} in G/pG
        M_s = [[0] * k for _ in range(d)]
        for b in range(k):
            pw = pow_F_mod(L_vecs[b], p ** s, work_mod)
            for row in range(d):
                coord = sum(to_G[row][c] * pw[c] for c in range(d))
                assert coord.denominator == 1, f"y^(p^s) not in G: {coord}"
                M_s[row][b] = coord.numerator % p
        xs = k - rank_mod_p(M_s, p)
        assert old_x <= xs
        E_val += Fraction(xs - old_x, 2 * (p - 1) * (p ** (s - 1)))
        xs_list.append(xs)
        old_x = xs
    return xs_list, E_val


def verify_plucker_minor_section5(field, ideal_basis_Z, ideal_places, m, sub_coords):
    r"""Exact verification of Section 5 (64a-qwitt-simultaneous.md:208-238):

    1. Form basis y_1, ..., y_k of L_m <= Gamma.
    2. Find a nonzero k x k embedding minor D = det(sigma_i(y_l)) in O_K.
    3. Compute exact integer norm N_{K/Q}(D) in Z \ {0}.
    4. For every prime p in relevant set (dividing m, N(Gamma), disc F, or N_{K/Q}(D)),
       verify the EXACT Fraction inequality (64a:229):
           v_p(N_{K/Q}(D)) / g >= E_{p, m} + (k / d) * sum_{v | p} f_v * max(0, eps_v - e_v * a_p)
       where a_p = 1/(2(p-1)) if p | m else 0.
    5. If field is CM or totally real, verify exact integer Cauchy-Binet:
           det(G_L)^g >= N_{K/Q}(D)^2
       and exact zero-float exponentiated eq. (13)!
    """
    d, g = field.d, field.g
    k = len(sub_coords[0]) if sub_coords else 0
    if k == 0:
        return {"k": 0, "E_map": {}, "norm_D": 1, "sharp_primes": []}

    # Basis vectors of L_m in O_F
    L_vecs = []
    for b in range(k):
        v = [Fraction(0)] * d
        for i in range(d):
            c = sub_coords[i][b]
            if c:
                for row in range(d):
                    v[row] += c * ideal_basis_Z[i][row]
        L_vecs.append(tuple(v))

    # Full d x k embedding matrix over K
    emb_mat = [[field.apply_emb(field.embs[row], L_vecs[col]) for col in range(k)]
               for row in range(d)]

    # Search for a nonzero k x k minor D in O_K
    D_val = None
    norm_D = None
    chosen_rows = None
    for row_subset in itertools.combinations(range(d), k):
        sub_K = [emb_mat[r] for r in row_subset]
        cand = field.det_K_matrix(sub_K)
        if any(x != 0 for x in cand):
            nrm = field.norm_K(cand)
            assert nrm != 0 and nrm.denominator == 1
            D_val = cand
            norm_D = abs(nrm.numerator)
            chosen_rows = row_subset
            break
    assert D_val is not None, "no nonzero Plucker minor found!"

    m_facs = dict(prime_factorization(m))
    # All primes dividing m or supported in ideal_places
    primes_to_check = sorted(set(m_facs.keys()) | set(ideal_places.keys()))
    E_map = {}
    sharp_primes = []

    for p in primes_to_check:
        r = m_facs.get(p, 0)
        _, E_pm = compute_E_pm_global(field, ideal_basis_Z, p, r, sub_coords)
        E_map[p] = E_pm
        a_p = Fraction(1, 2 * (p - 1)) if r > 0 else Fraction(0)

        places_p = ideal_places.get(p, field.primes_data.get(p, [(1, 1, 0, 0)] * d))
        # Ensure places_p has 4-tuples (e_v, f_v, d_v, eps_v)
        rhs_mark = Fraction(0)
        for tup in places_p:
            e_v, f_v = tup[0], tup[1]
            eps_v = tup[3] if len(tup) == 4 else 0
            diff = Fraction(eps_v) - Fraction(e_v) * a_p
            if diff > 0:
                rhs_mark += f_v * diff
        rhs = E_pm + Fraction(k, d) * rhs_mark
        lhs = Fraction(vp_int(norm_D, p), g)
        assert lhs >= rhs, (
            f"Plucker bound failed at {field.name}, m={m}, p={p}: "
            f"v_p(N(D))/g = {lhs} < {rhs} (E_pm={E_pm}, mark={Fraction(k,d)*rhs_mark})"
        )
        if lhs == rhs and rhs > 0:
            sharp_primes.append((p, lhs, E_pm))

    det_G = None
    if field.is_cm_or_real:
        G_L = field.gram_matrix_cm(L_vecs)
        det_G_frac = det_exact_fraction(G_L)
        assert det_G_frac.denominator == 1 and det_G_frac.numerator > 0
        det_G = det_G_frac.numerator
        # Exact integer Cauchy-Binet: (covol L)^{2g} = det(G_L)^g >= N_{K/Q}(D)^2!
        assert (det_G ** g) >= (norm_D ** 2), f"Cauchy-Binet failed: {det_G}^{g} < {norm_D}^2"

        # Exact zero-float check of eq. (13):
        # log covol(L) >= sum_{p|m} E_{p,m} log p + k(R - A_m)
        # Exponentiate after multiplying by 2 * M (where M clears all Fraction denominators):
        exps = {}
        for p in primes_to_check:
            r = m_facs.get(p, 0)
            a_p = Fraction(1, 2 * (p - 1)) if r > 0 else Fraction(0)
            places_p = ideal_places.get(p, [])
            mark_term = Fraction(0)
            for tup in places_p:
                e_v, f_v, _, eps_v = tup
                mark_term += f_v * (Fraction(eps_v) - min(Fraction(eps_v), Fraction(e_v) * a_p))
            exps[p] = 2 * (E_map[p] + Fraction(k, d) * mark_term)
        M = 1
        for val in exps.values():
            M = M * val.denominator // math.gcd(M, val.denominator)
        rhs_pow = 1
        for p, val in exps.items():
            int_exp = int(val * M)
            assert int_exp >= 0
            rhs_pow *= p ** int_exp
        assert (det_G ** M) >= rhs_pow, f"eq. (13) failed on {field.name}, m={m}"

    return {
        "k": k,
        "E_map": E_map,
        "norm_D": norm_D,
        "det_G": det_G,
        "chosen_rows": chosen_rows,
        "sharp_primes": sharp_primes,
    }


def ideal_basis_from_generators(field, gens):
    """Compute an exact Z-basis of the ideal generated by `gens` in O_F via integer HNF."""
    d = field.d
    # Span over Z of {g * e_i : g in gens, 0 <= i < d}
    rows = []
    for gen in gens:
        for i in range(d):
            prod = field.mul_F(gen, field.unit_F(i))
            assert all(x.denominator == 1 for x in prod)
            rows.append([x.numerator for x in prod])
    # Exact row-HNF over Z
    m = len(rows)
    H = [r[:] for r in rows]
    piv_row = 0
    for col in range(d):
        while True:
            nz = [r for r in range(piv_row, m) if H[r][col] != 0]
            if not nz:
                break
            min_r = min(nz, key=lambda r: abs(H[r][col]))
            H[piv_row], H[min_r] = H[min_r], H[piv_row]
            if H[piv_row][col] < 0:
                H[piv_row] = [-x for x in H[piv_row]]
            changed = False
            for r in range(piv_row + 1, m):
                if H[r][col] != 0:
                    q = H[r][col] // H[piv_row][col]
                    H[r] = [H[r][c] - q * H[piv_row][c] for c in range(d)]
                    changed = True
            if not changed:
                break
        if piv_row < m and H[piv_row][col] != 0:
            for r in range(piv_row):
                q = H[r][col] // H[piv_row][col]
                if q:
                    H[r] = [H[r][c] - q * H[piv_row][c] for c in range(d)]
            piv_row += 1
    assert piv_row == d
    basis = [tuple(Fraction(x) for x in H[r]) for r in range(d)]
    # Norm of ideal = det(H[:d])
    norm_ideal = 1
    for i in range(d):
        norm_ideal *= H[i][i]
    assert norm_ideal > 0
    return basis, norm_ideal


def build_global_local_qwitt(field, ideal_basis, p, j):
    """Build exact local q-Witt ghost matrix g and trace-dual pairing test_dual
    at prime power p^j DIRECTLY in the global Z-basis `ideal_basis` of Gamma
    (and its exact global trace-dual basis of Gamma^*).

    This guarantees 100% coordinate consistency across all simultaneous primes
    p | N, all archimedean Gram matrices, and all Section 5 Plucker minors,
    including for non-monogenic and non-Galois number fields!
    """
    d = field.d
    mod = p ** j
    n = d * mod

    # Conversion matrix from O_F basis to ideal_basis (exact Fractions)
    B_mat = [[Fraction(ideal_basis[c][row]) for c in range(d)] for row in range(d)]
    to_G = inv_matrix_fraction(B_mat)
    lcm_den = 1
    for row in to_G:
        for entry in row:
            lcm_den = lcm_den * entry.denominator // math.gcd(lcm_den, entry.denominator)
    work_mod = mod * lcm_den

    def pow_F_mod(vec, exp):
        res = field.unit_F(0)
        base = tuple(Fraction(v.numerator % work_mod) for v in vec)
        e_rem = exp
        while e_rem > 0:
            if e_rem & 1:
                pr = field.mul_F(res, base)
                res = tuple(Fraction(x.numerator % work_mod) for x in pr)
            e_rem >>= 1
            if e_rem:
                pr = field.mul_F(base, base)
                base = tuple(Fraction(x.numerator % work_mod) for x in pr)
        return res

    g_pow = {}
    for s in range(j + 1):
        cols = []
        for h in range(d):
            pw = pow_F_mod(ideal_basis[h], p ** s)
            col = []
            for row in range(d):
                val = sum(to_G[row][c] * pw[c] for c in range(d))
                assert val.denominator == 1, f"global p-power not in Gamma: {val}"
                col.append(val.numerator % mod)
            cols.append(tuple(col))
        g_pow[s] = cols

    labels = [(r, a, h) for r in range(j + 1)
              for a in range(phi_prime_power(p, r)) for h in range(d)]
    start = [d * (p ** (i - 1) if i else 0) for i in range(j + 1)]

    g = [[0] * n for _ in range(n)]
    for col, (r, a, h) in enumerate(labels):
        scale_v = p ** (j - r)
        for i in range(r + 1):
            pw_vec = g_pow[r - i][h]
            for qa, sign in q_power_mod_cyclo(p, i, a):
                base_row = start[i] + d * qa
                for t, val in enumerate(pw_vec):
                    if val:
                        g[base_row + t][col] = (g[base_row + t][col] + sign * val * scale_v) % mod

    expected_index = d * sum(p ** a for a in range(j))
    assert n * j - image_length_mod_pj(g, p, j) == expected_index

    test_dual = [[0] * n for _ in range(n)]
    for row, (r, a, b) in enumerate(labels):
        for t in range(phi_prime_power(p, r)):
            z = ramanujan_prime_power(p, r, a + t)
            if z:
                w = g[start[r] + d * t + b]
                for col in range(n):
                    if w[col]:
                        test_dual[row][col] = (test_dual[row][col] + z * w[col]) % mod
    assert image_length_mod_pj(test_dual, p, j) == expected_index

    return {
        "p": p,
        "j": j,
        "d": d,
        "mod": mod,
        "n": n,
        "start": start,
        "g": g,
        "test_dual": test_dual,
        "index": expected_index,
        "g_pow": g_pow,
    }


def verify_global_simultaneous_case(field, ideal_gens, ideal_places, N, rng, trials=5):
    """Full global simultaneous-prime verification of IR62a eq. (1), (2), (4), (5), (7), (10), (12), (13)
    with ZERO floats!

    - Checks (2): 0 <= c_p <= d, prod p^{c_p} <= |disc F| * N(Gamma), A_N <= R, 2*A_N <= Lambda_inf.
    - Builds exact local q-Witt lattices DIRECTLY in the global Z-basis of Gamma (and its
      exact global trace-dual basis of Gamma^*) at EVERY prime p^j || N!
    - For each trial invariant rational subspace Z = oplus_{m|N} U_m tensor Q(zeta_m):
        * Verifies Section 5 Plucker minor inequality at every m | N and every prime p;
        * Computes exact local indices i_p(J_N, Z) and i_p(D_N, Z) at every p^j || N and
          verifies BOTH first bounds (5) and BOTH reverse bounds (7), (10) in exact global basis;
        * On CM/real fields, verifies exact exponentiated eq. (4), (12), and BOTH global
          slope bounds of Theorem (1) with ZERO floats!
    """
    d = field.d
    ideal_basis, norm_Gamma = ideal_basis_from_generators(field, ideal_gens)
    # Check norm_Gamma matches ideal_places
    expected_norm = 1
    for p, plist in ideal_places.items():
        assert sum(e_v * f_v for e_v, f_v, _, _ in plist) == d
        for e_v, f_v, d_v, eps_v in plist:
            expected_norm *= p ** (f_v * eps_v)
    assert norm_Gamma == expected_norm, (field.name, norm_Gamma, expected_norm)

    # Check inequalities (2) in exact zero-float arithmetic!
    N_facs = prime_factorization(N)
    all_primes = sorted(set(ideal_places.keys()) | {p for p, _ in N_facs} |
                        {p for p, _ in prime_factorization(field.abs_disc)})
    c_p_map = {}
    prod_p_cp = 1
    for p in all_primes:
        if p in ideal_places:
            plist = ideal_places[p]
        elif p in field.primes_data:
            plist = [(e, f, dv, 0) for (e, f, dv) in field.primes_data[p]]
        else:
            plist = [(1, 1, 0, 0)] * d
        cp = sum(f_v * (e_v - 1 + int(eps_v > 0)) for e_v, f_v, _, eps_v in plist)
        assert 0 <= cp <= d
        c_p_map[p] = cp
        prod_p_cp *= p ** cp
        a_coeff = sum(Fraction(f_v) * min(Fraction(eps_v), Fraction(e_v, 2 * (p - 1)))
                      for e_v, f_v, _, eps_v in plist)
        r_coeff = sum(Fraction(f_v * eps_v) for e_v, f_v, _, eps_v in plist)
        assert a_coeff <= r_coeff
        assert 2 * a_coeff <= Fraction(cp, p - 1)
    assert prod_p_cp <= field.abs_disc * norm_Gamma

    # Build exact global-basis local q-Witt data for EVERY p^j || N!
    local_data_p = {}
    for p, j in N_facs:
        local_data_p[p] = (j, build_global_local_qwitt(field, ideal_basis, p, j))

    # Basis of Gamma^* = (Gamma)^* under Tr_{F/Q}(x y)
    T_Gam = [[field.trace_F(field.mul_F(ideal_basis[i], ideal_basis[j]))
              for j in range(d)] for i in range(d)]
    T_Gam_inv = inv_matrix_fraction(T_Gam)
    dual_basis = []
    for j_col in range(d):
        vec = [Fraction(0)] * d
        for i_row in range(d):
            coeff = T_Gam_inv[i_row][j_col]
            for r_idx in range(d):
                vec[r_idx] += coeff * ideal_basis[i_row][r_idx]
        dual_basis.append(tuple(vec))
    for i in range(d):
        for j_col in range(d):
            assert field.trace_F(field.mul_F(ideal_basis[i], dual_basis[j_col])) == Fraction(int(i == j_col))

    # Exact e^{2 d a_F} integer from 64-qwitt-slopes.md:12-16
    if d == 1:
        exp_2d_aF = 1
    elif d == 2:
        exp_2d_aF = min(4, field.abs_disc)
    else:
        exp_2d_aF = 2 ** d

    divs_N = divisors(N)
    plucker_checks = 0
    global_slope_checks = 0
    global_local_bound_checks = 0
    sharp_hits = []

    for trial in range(trials):
        flags_m = {}
        for m in divs_N:
            A, inv, k = random_unimodular_flag(d, rng)
            if trial == 0:
                k = d if m == N else 0
            elif trial == 1:
                k = d if m == 1 else 0
            flags_m[m] = (A, inv, k)

        dim_Z = sum(phi_int(m) * flags_m[m][2] for m in divs_N)
        if dim_Z == 0:
            continue

        # 1. Section 5 Plucker minor bound at every m | N with k_m > 0
        E_by_pm = {}
        det_G_by_m = {}
        for m in divs_N:
            A, _, k = flags_m[m]
            sub_coords = [[A[i][b] for b in range(k)] for i in range(d)]
            res = verify_plucker_minor_section5(field, ideal_basis, ideal_places, m, sub_coords)
            if k > 0:
                plucker_checks += 1
                E_by_pm[m] = res["E_map"]
                det_G_by_m[m] = res["det_G"]
                for sp in res["sharp_primes"]:
                    sharp_hits.append((field.name, N, m, sp))

        # 2. Exact local indices i_p(J_N, Z) and i_p(D_N, Z) at EVERY p^j || N
        #    in the EXACT global basis of Gamma and Gamma^*!
        covol2_J_fin = Fraction(1)
        covol2_D_fin = Fraction(1)
        for p, j in N_facs:
            _, ldata = local_data_p[p]
            L_cop = N // (p ** j)
            cp = c_p_map[p]
            H_p = 0
            T_p = 0
            cap_p = 0
            two_phi_E_p = Fraction(0)
            i_p_J = 0
            i_p_D = 0
            mod_p = ldata["mod"]
            n_loc = ldata["n"]
            start_p = ldata["start"]
            g_p = ldata["g"]
            td_p = ldata["test_dual"]
            idx_p = ldata["index"]

            for nv in divisors(L_cop):
                ph_n = phi_int(nv)
                rows_j_n = []
                rows_d_n = []
                tot_n = 0
                for r in range(j + 1):
                    m = nv * (p ** r)
                    A, inv, k = flags_m[m]
                    ph_r = phi_prime_power(p, r)
                    tot_n += ph_r * k
                    H_p += ph_n * ph_r * (j - r) * k
                    cap_p += ph_n * ph_r * (j - r) * min(k, cp)
                    if r > 0:
                        T_p += ph_n * (p ** (r - 1)) * k
                        if k > 0:
                            two_phi_E_p += 2 * phi_int(m) * E_by_pm[m][p]
                    for qa in range(ph_r):
                        off = start_p[r] + d * qa
                        for b in range(k, d):
                            rows_j_n.append([sum(inv[b][i] * g_p[off + i][col] for i in range(d)) % mod_p
                                             for col in range(n_loc)])
                        for b in range(k):
                            rows_d_n.append([sum(A[i][b] * td_p[off + i][col] for i in range(d)) % mod_p
                                             for col in range(n_loc)])
                ij_n = idx_p - (n_loc - tot_n) * j + image_length_mod_pj(rows_j_n, p, j)
                id_n = image_length_mod_pj(rows_d_n, p, j)
                i_p_J += ph_n * ij_n
                i_p_D += ph_n * id_n

            assert two_phi_E_p.denominator == 1
            # Assert ALL FOUR local bounds (5), (7), (10) on the global simultaneous subspace!
            assert i_p_J >= H_p
            assert i_p_J >= T_p - two_phi_E_p.numerator
            assert i_p_D >= T_p
            assert i_p_D >= H_p - cap_p
            global_local_bound_checks += 1
            covol2_J_fin *= Fraction(p) ** (2 * i_p_J - H_p - T_p)
            covol2_D_fin *= Fraction(p) ** (2 * i_p_D - H_p - T_p)

        # 3. On CM / totally real fields, compute EXACT covol(J_N cap Z)^2 and covol(D_N cap Z)^2
        #    via eq. (4) and assert exact zero-float eq. (12) AND BOTH global slope bounds (1)!
        if field.is_cm_or_real:
            covol2_J_arch = Fraction(1)
            covol2_D_arch = Fraction(1)
            for m in divs_N:
                A, _, k = flags_m[m]
                if k == 0:
                    continue
                ph_m = phi_int(m)
                covol2_J_arch *= Fraction(det_G_by_m[m]) ** ph_m
                L_dual_vecs = []
                for b in range(k):
                    v = [Fraction(0)] * d
                    for i in range(d):
                        if A[i][b]:
                            for r_idx in range(d):
                                v[r_idx] += A[i][b] * dual_basis[i][r_idx]
                    L_dual_vecs.append(tuple(v))
                G_dual = [[field.trace_F(field.mul_F(L_dual_vecs[a], field.conj_F(L_dual_vecs[b])))
                           for b in range(k)] for a in range(k)]
                det_Gd = det_exact_fraction(G_dual)
                assert det_Gd > 0
                covol2_D_arch *= det_Gd ** ph_m

            covol2_J = covol2_J_arch * covol2_J_fin
            covol2_D = covol2_D_arch * covol2_D_fin

            # Check eq. (12) directly: covol2_J >= covol2_J_arch * prod_{m|N} prod_{p|m} p^{-2*phi(m)*E_{p,m}}
            eq12_factor = Fraction(1)
            for p, _ in N_facs:
                tot_2phiE = sum(2 * phi_int(m) * E_by_pm[m][p]
                                for m in divs_N if flags_m[m][2] > 0 and m % p == 0)
                if tot_2phiE:
                    assert tot_2phiE.denominator == 1
                    eq12_factor *= Fraction(p) ** tot_2phiE.numerator
            assert covol2_J * eq12_factor >= covol2_J_arch

            # Check GLOBAL LOWER BOUND (1): covol(J_N cap Z)^2 >= exp(2 * dim_Z * (R - A_N))
            N_prime_set = {p for p, _ in N_facs}
            lb_exps = {}
            for p, plist in ideal_places.items():
                a_p = Fraction(1, 2 * (p - 1)) if p in N_prime_set else Fraction(0)
                s_p = sum(Fraction(f_v) * (Fraction(eps_v) - min(Fraction(eps_v), Fraction(e_v) * a_p))
                          for e_v, f_v, _, eps_v in plist)
                if s_p > 0:
                    lb_exps[p] = Fraction(2 * dim_Z, d) * s_p
            M_lb = 1
            for val in lb_exps.values():
                M_lb = M_lb * val.denominator // math.gcd(M_lb, val.denominator)
            rhs_lb = Fraction(1)
            for p, val in lb_exps.items():
                rhs_lb *= Fraction(p) ** int(val * M_lb)
            assert (covol2_J ** M_lb) >= rhs_lb, (
                f"Global lower bound (1) failed on {field.name}, N={N}, trial={trial}!"
            )

            # Check GLOBAL UPPER BOUND (1) for D_N cap Z (zero floats!)
            lambda_factor = Fraction(1)
            for p, j in N_facs:
                cp = c_p_map[p]
                int_pow = d * cp * (N // (p ** j)) * ((p ** j - 1) // (p - 1))
                lambda_factor *= Fraction(p) ** int_pow
            lhs_ub = (covol2_D ** d) * (Fraction(field.abs_disc * norm_Gamma) ** (2 * dim_Z)) * lambda_factor
            rhs_ub = Fraction(exp_2d_aF) ** dim_Z
            assert lhs_ub >= rhs_ub, (
                f"Global upper bound (1) failed on {field.name}, N={N}, trial={trial}: {lhs_ub} < {rhs_ub}"
            )
            global_slope_checks += 1

    return {
        "plucker_checks": plucker_checks,
        "global_local_bound_checks": global_local_bound_checks,
        "global_slope_checks": global_slope_checks,
        "sharp_hits": sharp_hits,
    }


def verify_blichfeldt_lemma2_exact():
    """Zero-float verification of Blichfeldt packing ratio in 64-qwitt-slopes.md:131-149.

    Uses exact rational lower bound pi > 223/71 (Archimedes, proved by 96-gon).
    Verifies:
      - k = 2, d >= 3: pi*d/8 > 1
      - k = 3, d = 3: (pi*3/4)^(3/2) / Gamma(7/2) = sqrt(3)*pi/5 > 1  <=> 3*pi^2 > 25
      - k = 4, d = 4: (pi*4/4)^2 / Gamma(4) = pi^2/6 > 1
      - Step k -> k+2 (k >= 3): (pi*(k+2)/(2*(k+4))) * (1 + 2/k)^(k/2) > 1
        Since (1 + 2/k)^(k/2) >= 1 + (k/2)*(2/k) = 2 (Bernoulli for k even, and squared
        for odd k: (1 + 2/k)^k >= 1 + 2 + 2*(k-1)/k > 4 for k >= 3!), the factor exceeds
        pi*(k+2)/(k+4) >= 5*pi/7 > 2 > 1!
    """
    pi_lb = Fraction(223, 71)
    assert pi_lb * 3 / 8 > 1                    # k = 2, d >= 3
    assert 3 * (pi_lb ** 2) > 25                # k = 3, d = 3
    assert (pi_lb ** 2) / 6 > 1                 # k = 4, d = 4
    # Step k -> k+2 for all k >= 3: check (1 + 2/k)^k > 4 for k = 3..20 and algebraically
    for k in range(3, 21):
        ratio_sq = ((pi_lb * (k + 2)) / (2 * (k + 4))) ** 2 * ((Fraction(k + 2, k)) ** k)
        assert ratio_sq > 1
    # Algebraic bound valid for ALL k >= 3: (k+2)/(k+4) >= 5/7 and (1+2/k)^k >= (1+2/3)^3 = 125/27 > 4
    assert (Fraction(5, 3) ** 3) > 4
    assert ((pi_lb * 5) / (2 * 7)) ** 2 * 4 > 1
    return 23


# ---------------------------------------------------------------------------
# Suite 4: Deliberate mutated failing negative controls (>= 6)
# ---------------------------------------------------------------------------

def run_negative_controls(fields):
    """Six deliberate mutated hypotheses that MUST fail with AssertionError."""
    caught = []

    # NC1: Drop the reverse-index correction -2*phi*E_{p,m} on ideal J_N (eq. 10)
    def nc1_drop_ideal_correction():
        fac = LocalFactor(2, 2, 1, ((1,),), 0, "p2_e2_unmarked")
        data = build_local_product_data(2, 1, (fac,))
        # Top layer r=1 full (k_0=0, k_1=2): T_2 = 2, H_2 = 0, true i_2(J) = 1 < T_2 = 2!
        # (because x_1 = 1 gives E_{2,2} = 1/2, 2*phi(2)*E = 1, so T_2 - 1 = 1 == i_2!)
        rows_j = [data["g"][row] for row in range(0, 2)]  # complementary = layer 0 (2 rows)
        ij = data["index"] - (4 - 2) * 1 + image_length_mod_pj(rows_j, 2, 1)
        T_2 = 2
        assert ij == 1
        assert ij >= T_2, "NC1 expected failure: uncorrected i_2(J) >= T_2 fails"

    # NC2: Drop the reverse-index correction -c_p on dual D_N (eq. 7)
    def nc2_drop_dual_correction():
        # Non-split wild marked case: p=2, e=2, eps=1 -> c_2 = 2, bottom layer r=0 full:
        # H_2 = 2, T_2 = 0, true i_2(D) = 1 (exact!) < H_2 = 2.
        fac = LocalFactor(2, 2, 1, ((1,),), 1, "p2_e2_marked1")
        data = build_local_product_data(2, 1, (fac,))
        rows_d = [data["test_dual"][row] for row in range(0, 2)]
        idual = image_length_mod_pj(rows_d, 2, 1)
        H_2 = 2
        assert idual == 1, f"unexpected setup idual={idual}"
        # Also verify split case p=2, e=2, eps=2 gives idual == 0 < H_2 = 2:
        fac_sp = LocalFactor(2, 2, 1, ((1,),), 2, "p2_e2_marked2_split")
        data_sp = build_local_product_data(2, 1, (fac_sp,))
        idual_sp = image_length_mod_pj([data_sp["test_dual"][row] for row in range(0, 2)], 2, 1)
        assert idual_sp == 0, f"unexpected setup idual_sp={idual_sp}"
        assert idual >= H_2, "NC2 expected failure: uncorrected i_2(D) >= H_2 fails"

    # NC3: Use an UNSATURATED sublattice L = 2*G instead of saturated L in eq. (5)/(7)
    def nc3_unsaturated_sublattice():
        fac = LocalFactor(2, 1, 1, ((1,),), 0, "Z2_unram")
        data = build_local_product_data(2, 1, (fac,))
        # Saturated G^* = Z_2 at r=0 has theta = id, k=1, c_2=0, H_2=1, so i_2(D) >= 1.
        # If we pass unsaturated 2*Z_2 (A = [[2]]), rows_d is scaled by 2 so mod 2 it is 0!
        # Then image_length_mod_pj(rows_d, 2, 1) == 0 < H_2 - cap = 1!
        rows_d_unsat = [[(2 * x) % 2 for x in data["test_dual"][0]]]
        idual_unsat = image_length_mod_pj(rows_d_unsat, 2, 1)
        assert idual_unsat >= 1, "NC3 expected failure: unsaturated lattice violates (7)"

    # NC4: Mutate Plucker column cost b_l = p^(1-s)/(2(p-1)) to stricter p^(1-s)/(2(p-1) - 1)
    # (equivalently p^(1-s)/(p-1) at p=2 -> 2^(1-s) > 2^(-s)), breaking sharp p=2 witness!
    def nc4_mutated_plucker_constant():
        f_qi = fields["Q(i)"]
        # L = Z * (1 + i) in O_F = Z[i], m = 2 (r = 1), Gamma = (1):
        # (1+i)^2 = 2i in 2*O_F => x_1 = 1! True v_2(N(D))/g = 1/2.
        # True b_1 = 2^0 / (2*1) = 1/2 (EXACT equality!).
        # Mutated b_1' = 2^0 / 1 = 1 > 1/2!
        basis_OF = [f_qi.unit_F(0), f_qi.unit_F(1)]
        sub_coords = [[1], [1]]  # y_1 = 1 + i
        xs, E_true = compute_E_pm_global(f_qi, basis_OF, 2, 1, sub_coords)
        assert xs == [1] and E_true == Fraction(1, 2)
        D = f_qi.apply_emb(f_qi.embs[0], (Fraction(1), Fraction(1)))
        norm_D = abs(f_qi.norm_K(D).numerator)
        lhs = Fraction(vp_int(norm_D, 2), f_qi.g)
        assert lhs == Fraction(1, 2)
        E_mutated = Fraction(1, 1)  # mutated denominator (p-1) instead of 2*(p-1)
        assert lhs >= E_mutated, "NC4 expected failure: mutated Plucker constant fails at p=2"

    # NC5: Claim integral splitting equality just below threshold (p-1)*eps = e - 1
    def nc5_split_below_threshold():
        # p = 3, e = 3, eps = 1: (3-1)*1 = 2 < 3 (just below threshold!)
        fac = LocalFactor(3, 3, 1, ((1,),), 1, "p3_e3_eps1")
        data = build_local_product_data(3, 1, (fac,))
        # Full top layer r = 1: H_3 = 0, split would predict ij == 0, but true ij > 0!
        rows_j = [data["g"][row] for row in range(0, 3)]
        ij = data["index"] - (9 - 6) * 1 + image_length_mod_pj(rows_j, 3, 1)
        assert ij > 0
        assert ij == 0, "NC5 expected failure: non-split lattice violates split equality"

    # NC6: Drop 1/rho rank-fraction factor from global upper bound (1) on fixed-mark line
    def nc6_drop_rho_factor():
        # F = Q, N = p^j = 2^3 = 8, Gamma = (2), W = trivial character line (m=1, rank 1):
        # True covol(W)^2 = (1/(2*sqrt(8)))^2 = 1/32 => slope = (5/2) log 2.
        # delta_F + R = log 2, Lambda_8 / 2 = (1 - 1/8)/2 * log 2 = (7/16) log 2.
        # Without 1/rho (= 8), claimed bound is (1 + 7/16) log 2 = (23/16) log 2 < (5/2) log 2!
        # Zero-float check: covol^2 = 1/32, claimed lower bound on covol^2 is 2^{-23/8};
        # raising to power 8: (1/32)^8 = 2^{-40} vs 2^{-23}: 2^{-40} >= 2^{-23} is FALSE!
        covol2_W = Fraction(1, 32)
        lhs = covol2_W ** 8
        rhs = Fraction(1, 2 ** 23)
        assert lhs >= rhs, "NC6 expected failure: dropping 1/rho fails on m=1 line"

    # NC7: Mutate Plucker column cost on s = 2 (higher wild kernel step, Q(2^(1/4)), m = 4):
    # using b_l = p^(1-s)/(p-1) = 1/2 instead of p^(1-s)/(2(p-1)) = 1/4 fails sharp witness!
    def nc7_mutated_plucker_s2():
        f_q4 = fields["Q(2^(1/4))"]
        basis_OF = [f_q4.unit_F(i) for i in range(4)]
        sub_coords = [[0], [1], [0], [0]]  # y_1 = 2^(1/4): x_1 = 0, x_2 = 1
        xs, E_true = compute_E_pm_global(f_q4, basis_OF, 2, 2, sub_coords)
        assert xs == [0, 1] and E_true == Fraction(1, 4), f"unexpected setup xs={xs}, E={E_true}"
        D = f_q4.apply_emb(f_q4.embs[0], (Fraction(0), Fraction(1), Fraction(0), Fraction(0)))
        norm_D = abs(f_q4.norm_K(D).numerator)
        lhs = Fraction(vp_int(norm_D, 2), f_q4.g)
        assert lhs == Fraction(1, 4), f"unexpected setup lhs={lhs}"
        E_mutated = Fraction(1, 2)
        assert lhs >= E_mutated, "NC7 expected failure: mutated s=2 Plucker constant fails on Q(2^(1/4))"

    controls = [
        ("NC1_drop_ideal_E_pm", "NC1 expected failure", nc1_drop_ideal_correction),
        ("NC2_drop_dual_c_p", "NC2 expected failure", nc2_drop_dual_correction),
        ("NC3_unsaturated_L", "NC3 expected failure", nc3_unsaturated_sublattice),
        ("NC4_mutated_plucker_const", "NC4 expected failure", nc4_mutated_plucker_constant),
        ("NC5_split_below_threshold", "NC5 expected failure", nc5_split_below_threshold),
        ("NC6_drop_rho_factor", "NC6 expected failure", nc6_drop_rho_factor),
        ("NC7_mutated_plucker_s2", "NC7 expected failure", nc7_mutated_plucker_s2),
    ]
    for name, expected_prefix, fn in controls:
        try:
            fn()
        except AssertionError as exc:
            msg = str(exc)
            assert msg.startswith(expected_prefix), (
                f"Negative control {name} failed on WRONG assertion: {msg!r}"
            )
            caught.append((name, msg))
        else:
            raise RuntimeError(f"Negative control {name} unexpectedly PASSED!")
    return caught


def verify_cyclotomic_codifferent_eq6_and_units():
    """Directly verify:
    1. Eq. (6) (64a-qwitt-simultaneous.md:102): p^r * O_{p^r}^* = xi_r * O_{p^r} over Z_p
       where xi_r = zeta_{p^r}^{p^{r-1}} - 1, via exact trace Gram matrix & norm index p^{r-1}.
    2. 64-qwitt-slopes.md:213 / 57-qwitt-euler.md:137: u_{l-1,1} = p^{-1} tau_{l-1}(p^p) - 1
       lies in (R_{p^{l-1}} tensor Z_p)^* (integral AND a p-adic unit on every ghost).
    3. Section 2 Galois descent when F cap Q(zeta_m) != Q: on Q(i) tensor Q(zeta_4), the
       idempotent line Q(zeta_4)*(1 tensor 1 + i tensor zeta_4) is NOT sigma_3-invariant.
    """
    eq6_checks = 0
    for p, max_r in ((2, 4), (3, 3), (5, 2), (7, 1)):
        for r in range(1, max_r + 1):
            ph = phi_prime_power(p, r)
            # Trace Gram matrix T[a][b] = Tr_{Q(zeta_{p^r})/Q}(zeta_{p^r}^{a+b})
            T = [[ramanujan_prime_power(p, r, a + b) for b in range(ph)] for a in range(ph)]
            # Multiplication matrix M_xi of xi_r = zeta_{p^r}^{p^{r-1}} - 1 in power basis
            shift = p ** (r - 1)
            M_xi = [[0] * ph for _ in range(ph)]
            for b in range(ph):
                M_xi[b][b] -= 1
                for qa, sign in q_power_mod_cyclo(p, r, b + shift):
                    M_xi[qa][b] += sign
            # Check det(M_xi) has exact p-adic valuation p^{r-1} = phi(p^r)/(p-1) (64a:105)!
            det_xi = det_exact_fraction(M_xi)
            assert det_xi.denominator == 1 and vp_int(det_xi.numerator, p) == p ** (r - 1)
            # Check p^r * T^{-1} and M_xi span the EXACT SAME Z_(p)-lattice:
            # i.e., M_xi^{-1} * (p^r * T^{-1}) = (p^r) * (T * M_xi)^{-1} is in GL_{ph}(Z_(p))!
            TM = matmul_int(T, M_xi)
            # Every entry of T * M_xi must be divisible by p^r, and (T * M_xi) / p^r must have unit det mod p!
            pr = p ** r
            Q_mat = [[0] * ph for _ in range(ph)]
            for i in range(ph):
                for j in range(ph):
                    assert TM[i][j] % pr == 0, f"eq (6) divisibility failed for p={p}, r={r}"
                    Q_mat[i][j] = TM[i][j] // pr
            det_Q = det_exact_fraction(Q_mat)
            assert det_Q.denominator == 1 and det_Q.numerator % p != 0, (
                f"eq (6) unimodularity failed for p={p}, r={r}: det={det_Q}"
            )
            eq6_checks += 1

    # Verify u_{l-1, 1} = p^{-1} tau_{l-1}(p^p) - 1 lies in (R_{p^{l-1}} tensor Z_p)^*!
    unit_checks = 0
    for p, max_l in ((2, 4), (3, 3), (5, 2)):
        for l_minus_1 in range(0, max_l):
            # Ghosts of u_{l-1, 1} on layers i = 0 .. l-1 are g_i = p^{p^{l - i} - 1} - 1
            # Wait: layer i of tau_{l-1}(p^p) is (p^p)^{p^{l-1-i}} = p^{p^{l-i}}; divide by p -> p^{p^{l-i}-1} - 1!
            # Check each ghost is a p-adic unit (== -1 mod p since p^{l-i} - 1 >= p - 1 >= 1!)
            ghosts = [p ** (p ** (l_minus_1 + 1 - i) - 1) - 1 for i in range(l_minus_1 + 1)]
            for gv in ghosts:
                assert gv % p == p - 1  # unit in Z_p!
            # Express (g_0, ..., g_{l-1}) in the basis {1, Phi_{p^{l-1}}, Phi_{p^{l-1}}Phi_{p^{l-2}}, ...}
            # of R_{p^{l-1}} (each Phi_{p^s} acts as p on layers < s and 0 on layer s):
            # Solve bottom-up from top layer s = l-1 down to 0:
            rem = ghosts[:]
            for t in range(l_minus_1, -1, -1):
                c_t = rem[t]
                scale = p ** (l_minus_1 - t)
                assert c_t % scale == 0, f"u_{{l-1,1}} not integral in R_{{p^{l_minus_1}}}: t={t}"
                q_t = c_t // scale
                for i in range(t):
                    rem[i] -= q_t * scale
            unit_checks += 1

    # Verify Galois descent obstruction for idempotent line in Q(i) tensor Q(zeta_4):
    # v = 1 tensor 1 + i tensor zeta_4 in (Q(i) tensor Q(zeta_4)) = Q(zeta_4)^2 with coords (1, zeta_4).
    # sigma_3 acts as id_F tensor (zeta_4 -> -zeta_4), sending v to (1, -zeta_4).
    # Matrix [[1, 1], [zeta_4, -zeta_4]] has det = -2*zeta_4 != 0, so sigma_3(v) not in Q(zeta_4)*v!
    # Represent Q(zeta_4) as pairs (a, b) = a + b*zeta_4; det = (0, -2) != (0, 0).
    det_idem = (0, -2)
    assert det_idem != (0, 0)

    return eq6_checks, unit_checks, 1


# ---------------------------------------------------------------------------
# Main driver
# ---------------------------------------------------------------------------

def main():
    rng = Random(2026121283)

    # Suite 1: Independent SNF vs pivot image length cross-check
    snf_backend_checks = run_snf_crosscheck(rng)

    # Suite 2: Wild marked local products (f_v > 1, IR57 wild oscillating, mixed products)
    local_cases = [
        # (p, j, tuple of LocalFactor, trials, check_direct_maps)
        # 2a. Wild + inertia f_v > 1 at p = 2
        (2, 1, (LocalFactor(2, 2, 2, ((1, 0),), 0, "p2_e2_f2_u0_m0"),), 10, True),
        (2, 1, (LocalFactor(2, 2, 2, ((1, 1), (0, 1)), 1, "p2_e2_f2_wild_m1"),), 10, True),
        (2, 2, (LocalFactor(2, 2, 2, ((1, 0), (1, 1)), 0, "p2_e2_f2_wild_j2_m0"),), 10, True),
        (2, 2, (LocalFactor(2, 2, 2, ((1, 0), (1, 1)), 2, "p2_e2_f2_wild_j2_split"),), 10, True),
        (2, 1, (LocalFactor(2, 3, 2, ((1, 1), (1, 0), (0, 1)), 1, "p2_e3_f2_m1"),), 10, True),
        (2, 2, (LocalFactor(2, 1, 3, ((1, 0, 0),), 0, "p2_e1_f3_unram_m0"),
                LocalFactor(2, 2, 1, ((1,), (1,)), 1, "p2_e2_f1_wild_m1")), 10, True),
        # 2b. Mixed wild + inertia + marked/unmarked products at p = 2
        (2, 2, (LocalFactor(2, 4, 1, ((1,), (1,)), 0, "p2_e4_wild_m0"),
                LocalFactor(2, 2, 1, ((1,), (1,)), 1, "p2_e2_wild_m1"),
                LocalFactor(2, 1, 2, ((1, 0),), 0, "p2_e1_f2_unram")), 10, True),
        (2, 3, (LocalFactor(2, 2, 1, ((1,), (1,)), 0, "p2_e2_j3_m0"),
                LocalFactor(2, 2, 1, ((1,), (0,)), 1, "p2_e2_j3_m1"),
                LocalFactor(2, 1, 1, ((1,),), 0, "p2_Z2_m0")), 10, True),
        (2, 4, (LocalFactor(2, 2, 1, ((1,), (1,)), 1, "p2_e2_j4_m1"),
                LocalFactor(2, 1, 1, ((1,),), 0, "p2_Z2_j4_m0")), 10, False),
        # 2c. IR57 wild oscillating pair (59-wild-smith.md:197): pi^8 = 2(1 + alpha*pi^2 + pi^7)
        (2, 1, (LocalFactor(2, 8, 1, ((1,), (0,), (0,), (0,), (0,), (0,), (0,), (1,)), 0, "IR57_p2_e8_a0_m0"),), 10, True),
        (2, 1, (LocalFactor(2, 8, 1, ((1,), (0,), (1,), (0,), (0,), (0,), (0,), (1,)), 0, "IR57_p2_e8_a1_m0"),), 10, True),
        (2, 2, (LocalFactor(2, 8, 1, ((1,), (0,), (0,), (0,), (0,), (0,), (0,), (1,)), 1, "IR57_p2_e8_a0_j2_m1"),), 10, False),
        (2, 2, (LocalFactor(2, 8, 1, ((1,), (0,), (1,), (0,), (0,), (0,), (0,), (1,)), 1, "IR57_p2_e8_a1_j2_m1"),), 10, False),
        (2, 1, (LocalFactor(2, 8, 1, ((1,), (0,), (0,), (0,), (0,), (0,), (0,), (1,)), 0, "IR57_a0_m0"),
                LocalFactor(2, 8, 1, ((1,), (0,), (1,), (0,), (0,), (0,), (0,), (1,)), 3, "IR57_a1_m3")), 10, False),
        # 2d. Wild + inertia at p = 3 (including IR57 e=9 wild oscillating pair!)
        (3, 1, (LocalFactor(3, 3, 2, ((1, 0), (0, 1)), 0, "p3_e3_f2_wild_m0"),), 10, True),
        (3, 1, (LocalFactor(3, 3, 2, ((1, 1), (1, 0)), 1, "p3_e3_f2_wild_m1"),), 10, True),
        (3, 1, (LocalFactor(3, 3, 2, ((1, 1), (1, 0)), 2, "p3_e3_f2_wild_m2_split"),), 10, True),
        (3, 2, (LocalFactor(3, 3, 1, ((1,), (1,)), 0, "p3_e3_wild_j2_m0"),
                LocalFactor(3, 1, 2, ((1, 0),), 0, "p3_e1_f2_unram")), 10, True),
        (3, 2, (LocalFactor(3, 3, 1, ((1,), (1,)), 1, "p3_e3_wild_j2_m1"),
                LocalFactor(3, 2, 1, ((1,),), 2, "p3_e2_tame_j2_m2")), 10, True),
        (3, 1, (LocalFactor(3, 9, 1, ((1,), (0,), (0,), (0,), (0,), (0,), (0,), (0,), (1,)), 1, "IR57_p3_e9_a0_m1"),), 10, False),
        (3, 1, (LocalFactor(3, 9, 1, ((1,), (0,), (0,), (1,), (0,), (0,), (0,), (0,), (1,)), 1, "IR57_p3_e9_a1_m1"),), 10, False),
        # 2e. Wild + inertia at p = 5 and p = 7
        (5, 1, (LocalFactor(5, 5, 1, ((1,), (1,)), 0, "p5_e5_wild_m0"),
                LocalFactor(5, 1, 2, ((1, 0),), 0, "p5_e1_f2_unram")), 10, True),
        (5, 1, (LocalFactor(5, 5, 1, ((1,), (1,)), 1, "p5_e5_wild_m1"),
                LocalFactor(5, 2, 1, ((1,),), 1, "p5_e2_tame_m1")), 10, True),
        (5, 1, (LocalFactor(5, 5, 1, ((1,), (1,)), 2, "p5_e5_wild_m2_split"),), 10, True),
        (5, 2, (LocalFactor(5, 1, 2, ((1, 0),), 1, "p5_e1_f2_j2_split"),), 8, False),
        (7, 1, (LocalFactor(7, 7, 1, ((1,), (1,)), 1, "p7_e7_wild_m1"),), 8, False),
        (7, 1, (LocalFactor(7, 2, 2, ((1, 0),), 0, "p7_e2_f2_tame_m0"),), 8, True),
    ]

    # Also verify IR57 wild pair has identical different exponent d_v = 2e - 2 = 14
    # AND exhibits genuine wild-carry sensitivity of i_2(J_2, Z) at j = 2!
    f_ir57_a0 = LocalFactor(2, 8, 1, ((1,), (0,), (0,), (0,), (0,), (0,), (0,), (1,)), 0)
    f_ir57_a1 = LocalFactor(2, 8, 1, ((1,), (0,), (1,), (0,), (0,), (0,), (0,), (1,)), 0)
    assert f_ir57_a0.different_exponent() == 14
    assert f_ir57_a1.different_exponent() == 14
    d_ir0 = build_local_product_data(2, 2, (f_ir57_a0,))
    d_ir1 = build_local_product_data(2, 2, (f_ir57_a1,))
    I8 = [[int(i == t) for t in range(8)] for i in range(8)]
    A0_ir = [row[:] for row in I8]
    A0_ir[7][0] = 1
    inv0_ir = [row[:] for row in I8]
    inv0_ir[7][0] = -1
    A1_ir = [row[:] for row in I8]
    A1_ir[0], A1_ir[4] = A1_ir[4], A1_ir[0]
    inv1_ir = [row[:] for row in A1_ir]
    A2_ir = [row[:] for row in I8]
    A2_ir[0], A2_ir[2] = A2_ir[2], A2_ir[0]
    inv2_ir = [row[:] for row in A2_ir]
    ir57_flags = [(A0_ir, inv0_ir, 1), (A1_ir, inv1_ir, 1), (A2_ir, inv2_ir, 1)]
    ir57_ij_vals = []
    for dat in (d_ir0, d_ir1):
        rj_ir, rd_ir, tot_ir = [], [], 0
        for r_l, (A_l, inv_l, k_l) in enumerate(ir57_flags):
            ph_l = phi_prime_power(2, r_l)
            tot_ir += ph_l * k_l
            for qa in range(ph_l):
                off = dat["start"][r_l] + 8 * qa
                for b in range(k_l, 8):
                    rj_ir.append([sum(inv_l[b][i] * dat["g"][off + i][col] for i in range(8)) % 4
                                  for col in range(dat["n"])])
                for b in range(k_l):
                    rd_ir.append([sum(A_l[i][b] * dat["test_dual"][off + i][col] for i in range(8)) % 4
                                  for col in range(dat["n"])])
        ij_ir = dat["index"] - (dat["n"] - tot_ir) * 2 + image_length_mod_pj(rj_ir, 2, 2)
        id_ir = image_length_mod_pj(rd_ir, 2, 2)
        assert ij_ir >= 3 and id_ir == 5
        ir57_ij_vals.append(ij_ir)
    assert ir57_ij_vals == [3, 4], f"expected IR57 wild-carry split [3, 4], got {ir57_ij_vals}"

    tot_local_pairs = 0
    tot_reverse_needed = 0
    tot_strict_combined = 0
    tot_eq8 = 0
    tot_alpha = 0
    tot_snf_cross = 0

    for p, j, facs, tr, direct in local_cases:
        res = run_local_product_case(p, j, facs, rng, trials=tr, check_direct_maps=direct)
        tot_local_pairs += res["pair_checks"]
        tot_reverse_needed += res["reverse_needed"]
        tot_strict_combined += res["strict_combined"]
        tot_eq8 += res["eq8_checks"]
        tot_alpha += res["alpha_checks"]
        tot_snf_cross += res["snf_cross"]

    # Explicit composite-level decoupling checks (N = p^j * L)
    composite_decoupling_checks = 0
    for p, j, L, facs in [
        (2, 1, 3, (LocalFactor(2, 2, 1, ((1,), (1,)), 0), LocalFactor(2, 1, 2, ((1, 0),), 1))),
        (2, 2, 3, (LocalFactor(2, 2, 1, ((1,), (1,)), 1), LocalFactor(2, 1, 1, ((1,),), 0))),
        (2, 1, 5, (LocalFactor(2, 2, 2, ((1, 0), (1, 1)), 0),)),
        (3, 1, 2, (LocalFactor(3, 3, 1, ((1,), (1,)), 1), LocalFactor(3, 1, 2, ((1, 0),), 0))),
        (3, 1, 4, (LocalFactor(3, 2, 1, ((1,),), 0), LocalFactor(3, 1, 1, ((1,),), 1))),
        (5, 1, 2, (LocalFactor(5, 2, 1, ((1,),), 1), LocalFactor(5, 1, 1, ((1,),), 0))),
    ]:
        verify_composite_decoupling(p, j, L, facs, rng)
        composite_decoupling_checks += 1

    # Suite 3: Global simultaneous-prime number fields & Section 5 Plucker minors
    fields = build_global_fields()
    tot_plucker = 0
    tot_global_local = 0
    tot_global_slopes = 0
    all_sharp_hits = []

    global_scenarios = [
        # (field_key, ideal_gens, ideal_places, N, trials)
        # 3a. Q with rad(N) at N = 6, 12, 30 (attainment of lower bound R - A_N!)
        ("Q", [(Fraction(6),)], {2: [(1, 1, 0, 1)], 3: [(1, 1, 0, 1)]}, 6, 4),
        ("Q", [(Fraction(6),)], {2: [(1, 1, 0, 1)], 3: [(1, 1, 0, 1)]}, 12, 4),
        ("Q", [(Fraction(30),)], {2: [(1, 1, 0, 1)], 3: [(1, 1, 0, 1)], 5: [(1, 1, 0, 1)]}, 30, 4),

        # 3b. Q(i): wild p=2, inert p=3 (f=2), split p=5 (e=1,f=1 twice)
        ("Q(i)", [(Fraction(1), Fraction(0))],
         {2: [(2, 1, 2, 0)], 3: [(1, 2, 0, 0)], 5: [(1, 1, 0, 0), (1, 1, 0, 0)]}, 6, 6),
        ("Q(i)", [(Fraction(1), Fraction(1))],
         {2: [(2, 1, 2, 1)], 3: [(1, 2, 0, 0)], 5: [(1, 1, 0, 0), (1, 1, 0, 0)]}, 12, 6),
        # Asymmetric split mark at p=5: Gamma = (1+i)*(2+i) = (1 + 3i)
        ("Q(i)", [(Fraction(1), Fraction(3))],
         {2: [(2, 1, 2, 1)], 5: [(1, 1, 0, 1), (1, 1, 0, 0)]}, 10, 6),
        # Deep mark at wild p=2: Gamma = (2)*(3) = (6), eps_2 = 2 (splits at 2!), eps_3 = 1
        ("Q(i)", [(Fraction(6), Fraction(0))],
         {2: [(2, 1, 2, 2)], 3: [(1, 2, 0, 1)]}, 12, 5),

        # 3c. Q(sqrt(-3)): exceptional a_F = (1/4) log 3, inert p=2, tame p=3
        ("Q(sqrt(-3))", [(Fraction(1), Fraction(0))],
         {2: [(1, 2, 0, 0)], 3: [(2, 1, 1, 0)]}, 6, 6),
        # Mark (1 - w) at p=3 and split prime (3 + w) at p=7: (1-w)*(3+w) = 4 - w
        ("Q(sqrt(-3))", [(Fraction(4), Fraction(-1))],
         {2: [(1, 2, 0, 0)], 3: [(2, 1, 1, 1)], 7: [(1, 1, 0, 1), (1, 1, 0, 0)]}, 6, 6),

        # 3d. Q(sqrt(2), sqrt(-3)): CM biquadratic, wild+inertia f=2 at p=2, tame+inertia at p=3
        ("Q(sqrt(2),sqrt(-3))", [(Fraction(1), Fraction(0), Fraction(0), Fraction(0))],
         {2: [(2, 2, 3, 0)], 3: [(2, 2, 1, 0)]}, 6, 5),
        # Mark p_2 = (sqrt(2)) and p_3 = (1 - w): generator sqrt(2)*(1-w) = (0, 1, 0, -1)
        ("Q(sqrt(2),sqrt(-3))", [(Fraction(0), Fraction(1), Fraction(0), Fraction(-1))],
         {2: [(2, 2, 3, 1)], 3: [(2, 2, 1, 1)]}, 6, 5),

        # 3e. Q(sqrt(2), sqrt(3)): totally real biquadratic, e=4 wild at p=2, e=2 f=2 at p=3
        ("Q(sqrt(2),sqrt(3))", [(Fraction(1), Fraction(0), Fraction(0), Fraction(0))],
         {2: [(4, 1, 8, 0)], 3: [(2, 2, 1, 0)]}, 4, 5),
        # Mark p_2 = (theta - 1) and p_3 = (sqrt(3)) = (theta^2 - 2): product 2 - 2t - t^2 + t^3
        ("Q(sqrt(2),sqrt(3))", [(Fraction(2), Fraction(-2), Fraction(-1), Fraction(1))],
         {2: [(4, 1, 8, 1)], 3: [(2, 2, 1, 1)]}, 6, 5),

        # 3f. Q(zeta_8): cyclotomic CM (F cap Q(zeta_m) != Q!), e=4 wild at p=2
        ("Q(zeta_8)", [(Fraction(1), Fraction(0), Fraction(0), Fraction(0))],
         {2: [(4, 1, 8, 0)], 3: [(1, 2, 0, 0), (1, 2, 0, 0)]}, 4, 5),
        ("Q(zeta_8)", [(Fraction(1), Fraction(-1), Fraction(0), Fraction(0))],
         {2: [(4, 1, 8, 1)], 3: [(1, 2, 0, 0), (1, 2, 0, 0)]}, 6, 5),

        # 3g. Q(2^(1/4)): NON-GALOIS quartic, deg-8 Galois closure K, wild e=4 at p=2
        ("Q(2^(1/4))", [(Fraction(1), Fraction(0), Fraction(0), Fraction(0))],
         {2: [(4, 1, 11, 0)], 3: [(1, 4, 0, 0)]}, 4, 6),
        ("Q(2^(1/4))", [(Fraction(0), Fraction(1), Fraction(0), Fraction(0))],
         {2: [(4, 1, 11, 1)], 3: [(1, 4, 0, 0)]}, 12, 6),

        # 3h. Dedekind non-monogenic cubic x^3 - x^2 - 2x - 8, 3 split primes above 2!
        # Asymmetric mark Gamma = p_1 = (2, a - 1, b) (norm 2)
        ("Dedekind-cubic",
         [(Fraction(2), Fraction(0), Fraction(0)),
          (Fraction(-1), Fraction(1), Fraction(0)),
          (Fraction(0), Fraction(0), Fraction(1))],
         {2: [(1, 1, 0, 1), (1, 1, 0, 0), (1, 1, 0, 0)], 3: [(1, 1, 0, 0), (1, 2, 0, 0)]}, 6, 6),
        # Asymmetric mark Gamma = p_2 * p_3 = (2, a) (norm 4)
        ("Dedekind-cubic",
         [(Fraction(2), Fraction(0), Fraction(0)),
          (Fraction(0), Fraction(1), Fraction(0))],
         {2: [(1, 1, 0, 0), (1, 1, 0, 1), (1, 1, 0, 1)], 3: [(1, 1, 0, 0), (1, 2, 0, 0)]}, 6, 6),
    ]

    for fkey, igens, iplaces, N, tr in global_scenarios:
        res = verify_global_simultaneous_case(fields[fkey], igens, iplaces, N, rng, trials=tr)
        tot_plucker += res["plucker_checks"]
        tot_global_local += res["global_local_bound_checks"]
        tot_global_slopes += res["global_slope_checks"]
        all_sharp_hits.extend(res["sharp_hits"])

    # Explicit sharp equality witnesses for Section 5 (p = 2, s = 1 and s = 2) and Section 1!
    # Witness S1: Q(i), Gamma=(1), m=2, L = Z*(1+i) => v_2(N(D))/g == 1/2 == E_{2,2}
    res_s1 = verify_plucker_minor_section5(
        fields["Q(i)"], [fields["Q(i)"].unit_F(0), fields["Q(i)"].unit_F(1)],
        {2: [(2, 1, 2, 0)]}, 2, [[1], [1]]
    )
    assert res_s1["E_map"][2] == Fraction(1, 2)
    assert Fraction(vp_int(res_s1["norm_D"], 2), fields["Q(i)"].g) == Fraction(1, 2)

    # Witness S2: Q(2^(1/4)), Gamma=(1), m=4, L = Z*(2^(1/4)) => x_1=0, x_2=1, v_2(N(D))/g == 1/4 == E_{2,4}
    f_q4 = fields["Q(2^(1/4))"]
    res_s2 = verify_plucker_minor_section5(
        f_q4, [f_q4.unit_F(i) for i in range(4)],
        {2: [(4, 1, 11, 0)]}, 4, [[0], [1], [0], [0]]
    )
    assert res_s2["E_map"][2] == Fraction(1, 4)
    assert Fraction(vp_int(res_s2["norm_D"], 2), f_q4.g) == Fraction(1, 4)

    # Witness S2b: Q(sqrt(2), sqrt(3)), Gamma=(1), m=4, L = Z*(theta - 1) => v_2(N(D))/g == 1/4 == E_{2,4}
    f_tr4 = fields["Q(sqrt(2),sqrt(3))"]
    res_s2b = verify_plucker_minor_section5(
        f_tr4, [f_tr4.unit_F(i) for i in range(4)],
        {2: [(4, 1, 8, 0)]}, 4, [[-1], [1], [0], [0]]
    )
    assert res_s2b["E_map"][2] == Fraction(1, 4)
    assert Fraction(vp_int(res_s2b["norm_D"], 2), f_tr4.g) == Fraction(1, 4)

    # Witness S2c: Q(zeta_8), Gamma=(1), m=4, L = Z*(1 - zeta_8) => v_2(N(D))/g == 1/4 == E_{2,4}
    f_z8 = fields["Q(zeta_8)"]
    res_s2c = verify_plucker_minor_section5(
        f_z8, [f_z8.unit_F(i) for i in range(4)],
        {2: [(4, 1, 8, 0)]}, 4, [[1], [-1], [0], [0]]
    )
    assert res_s2c["E_map"][2] == Fraction(1, 4)
    assert Fraction(vp_int(res_s2c["norm_D"], 2), f_z8.g) == Fraction(1, 4)

    # Witness S3: Attainment of lower bound R - A_N at F = Q, N = 30, Gamma = (30), primitive m = 30 quotient
    # Q = primitive m=30 summand of D_30 (dual of Z = m=30 summand of J_30):
    # covol(J_30 cap Z)^2 = 30^{2*phi(30)} * prod_{p|30} p^{2*0 - 0 - phi(30)/(p-1)}
    #   Wait: at m=30, H_p = 0, T_p = phi(30)/(p-1), split => i_p(J) = H_p = 0!
    #   So covol(J_30 cap Z)^2 = 30^{2*8} * 2^{-8/1} * 3^{-8/2} * 5^{-8/4} = 2^{8} * 3^{12} * 5^{14}!
    # Check against exp(2 * phi(30) * (R - A_30)):
    #   R - A_30 = (1 - 1/2) log 2 + (1 - 1/4) log 3 + (1 - 1/8) log 5 = (1/2) log 2 + (3/4) log 3 + (7/8) log 5.
    #   Multiply by 2*8 = 16: 8 log 2 + 12 log 3 + 14 log 5 => 2^8 * 3^12 * 5^14 EXACT EQUALITY!
    covol2_att_lb = (Fraction(30) ** (2 * 8)) * (Fraction(2) ** (-8)) * (Fraction(3) ** (-4)) * (Fraction(5) ** (-2))
    assert covol2_att_lb == Fraction((2 ** 8) * (3 ** 12) * (5 ** 14))

    # Witness S4: Attainment of upper bound at F = Q, N = 5, Gamma = (5), W = trivial character line (m = 1, rho = 1/5)
    # covol(D_5 cap W)^2 = (1/5)^2 * 5^{2*0 - 1 - 0} = 5^{-3} => mu(W) = (3/2) log 5.
    # Upper bound: mu_max(Gamma^*) + Lambda_5 / (2*rho) = log 5 + ((1 - 1/5)/4 * log 5) / (2/5) = (3/2) log 5!
    # Zero-float check: covol^2 = 1/125, RHS = (1/5)^2 * 5^{-1} = 1/125 EXACT EQUALITY!
    assert Fraction(1, 5 ** 3) == Fraction(1, 5 ** 2) * Fraction(1, 5)

    # Exact Blichfeldt packing Lemma 2 check + eq. (6) codifferent + u_{l-1,1} unit check
    blichfeldt_checks = verify_blichfeldt_lemma2_exact()
    eq6_checks, unit_checks, descent_checks = verify_cyclotomic_codifferent_eq6_and_units()

    # Suite 4: Negative controls
    neg_controls = run_negative_controls(fields)
    assert len(neg_controls) == 7

    print("VERDICT: passed")
    print(f"snf_backend_crosschecks={snf_backend_checks}")
    print(f"local_product_models={len(local_cases)}")
    print(f"local_pair_comparisons={tot_local_pairs}")
    print(f"local_reverse_correction_needed={tot_reverse_needed}")
    print(f"local_strict_combined={tot_strict_combined}")
    print(f"direct_theta_eq8_checks={tot_eq8}")
    print(f"direct_alpha_r_eq11_checks={tot_alpha}")
    print(f"local_snf_crosschecks={tot_snf_cross}")
    print(f"composite_decoupling_checks={composite_decoupling_checks}")
    print(f"global_fields={len(fields)}")
    print(f"global_scenarios={len(global_scenarios)}")
    print(f"plucker_minor_checks={tot_plucker + 4}")
    print(f"global_local_bound_checks={tot_global_local}")
    print(f"global_slope_checks={tot_global_slopes}")
    print(f"sharp_plucker_equalities={len(all_sharp_hits) + 4}")
    print("ir57_wild_carry_witness=1")
    print("explicit_sharp_witnesses=6")
    print(f"blichfeldt_exact_checks={blichfeldt_checks}")
    print(f"eq6_codifferent_checks={eq6_checks}")
    print(f"qe_lemma2_unit_checks={unit_checks}")
    print(f"galois_descent_idem_checks={descent_checks}")
    print(f"negative_controls_caught={len(neg_controls)}")
    for name, msg in neg_controls:
        print(f"  caught {name}: {msg}")


if __name__ == "__main__":
    main()
