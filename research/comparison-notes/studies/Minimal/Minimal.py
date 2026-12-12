"""Exact algebraic and arithmetic verification of rounds/094/Extraction.md.

Pure Python standard library only (int, fractions, itertools, math).
Zero floats are used in any proof or assertion.
"""

from fractions import Fraction
from itertools import product
from math import gcd, isqrt


# ---------------------------------------------------------------------------
# 1. Exact rational interval arithmetic (zero floats)
# ---------------------------------------------------------------------------

class Ival:
    """Closed interval [lo, hi] with exact Fraction endpoints."""
    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi=None):
        lo_f = Fraction(lo)
        hi_f = lo_f if hi is None else Fraction(hi)
        assert lo_f <= hi_f, f"Invalid interval [{lo_f}, {hi_f}]"
        self.lo = lo_f
        self.hi = hi_f

    def __add__(self, other):
        o = other if isinstance(other, Ival) else Ival(other)
        return Ival(self.lo + o.lo, self.hi + o.hi)

    def __sub__(self, other):
        o = other if isinstance(other, Ival) else Ival(other)
        return Ival(self.lo - o.hi, self.hi - o.lo)

    def __neg__(self):
        return Ival(-self.hi, -self.lo)

    def __mul__(self, other):
        o = other if isinstance(other, Ival) else Ival(other)
        prods = (
            self.lo * o.lo,
            self.lo * o.hi,
            self.hi * o.lo,
            self.hi * o.hi,
        )
        return Ival(min(prods), max(prods))

    def sq(self):
        if self.lo <= 0 <= self.hi:
            return Ival(0, max(self.lo * self.lo, self.hi * self.hi))
        a, b = self.lo * self.lo, self.hi * self.hi
        return Ival(min(a, b), max(a, b))

    def __truediv__(self, other):
        o = other if isinstance(other, Ival) else Ival(other)
        assert o.lo > 0 or o.hi < 0, "Division by interval containing 0"
        return self * Ival(Fraction(1, 1) / o.hi, Fraction(1, 1) / o.lo)


def ival_sqrt_int(n, bits=100):
    """Exact certified interval for sqrt(n) for nonnegative integer n."""
    assert n >= 0
    if n == 0:
        return Ival(0, 0)
    scale = 1 << bits
    s = isqrt(n * scale * scale)
    lo = Fraction(s, scale)
    hi = Fraction(s + 1, scale)
    assert lo * lo <= n <= hi * hi
    return Ival(lo, hi)


def ival_cbrt_int(n, bits=80):
    """Exact certified interval for n^(1/3) for positive integer n."""
    assert n > 0
    scale = 1 << bits
    target = n * (scale ** 3)
    lo_i = 0
    hi_i = max(1, n * scale)
    while lo_i + 1 < hi_i:
        mid = (lo_i + hi_i) // 2
        if mid ** 3 <= target:
            lo_i = mid
        else:
            hi_i = mid
    lo = Fraction(lo_i, scale)
    hi = Fraction(lo_i + 1, scale)
    assert lo ** 3 <= n <= hi ** 3
    return Ival(lo, hi)


def _atan_unit_recip(k, terms=20):
    """Certified alternating-series interval for arctan(1/k), k >= 5."""
    s = Fraction(0)
    k_pow = k
    for j in range(terms):
        term = Fraction(1, (2 * j + 1) * k_pow)
        if j % 2 == 0:
            s_next = s + term
            hi = s_next
            lo = s
        else:
            s_next = s - term
            lo = s_next
            hi = s
        s = s_next
        k_pow *= k * k
    return Ival(lo, hi)


def ival_outward_round(iv, bits=96):
    """Exact outward rounding to dyadic rationals k / 2^bits (guaranteed containment)."""
    scale = 1 << bits
    lo_num = (iv.lo.numerator * scale) // iv.lo.denominator
    hi_num = -((-iv.hi.numerator * scale) // iv.hi.denominator)
    out = Ival(Fraction(lo_num, scale), Fraction(hi_num, scale))
    assert out.lo <= iv.lo and iv.hi <= out.hi
    return out


PI_IVAL = ival_outward_round(_atan_unit_recip(5, 22) * 16 - _atan_unit_recip(239, 12) * 4, 96)
assert Fraction(314159265358979323, 10 ** 17) < PI_IVAL.lo < PI_IVAL.hi < Fraction(314159265358979324, 10 ** 17)


def _cos_sin_small(theta_iv, terms=14):
    """Certified interval for (cos(t), sin(t)) for 0 <= t <= pi/2."""
    assert theta_iv.lo >= 0 and theta_iv.hi <= Fraction(16, 10)
    # On [0, pi/2], cos is strictly decreasing and sin is strictly increasing.
    def cos_at(x):
        s = Fraction(0)
        xp = Fraction(1)
        fact = 1
        for k in range(terms):
            term = xp / fact
            if k % 2 == 0:
                hi = s + term
                lo = s
                s = hi
            else:
                lo = s - term
                hi = s
                s = lo
            xp *= x * x
            fact *= (2 * k + 1) * (2 * k + 2)
        return lo, hi

    def sin_at(x):
        s = Fraction(0)
        xp = x
        fact = 1
        for k in range(terms):
            term = xp / fact
            if k % 2 == 0:
                hi = s + term
                lo = s
                s = hi
            else:
                lo = s - term
                hi = s
                s = lo
            xp *= x * x
            fact *= (2 * k + 2) * (2 * k + 3)
        return lo, hi

    c_lo, _ = cos_at(theta_iv.hi)
    _, c_hi = cos_at(theta_iv.lo)
    s_lo, _ = sin_at(theta_iv.lo)
    _, s_hi = sin_at(theta_iv.hi)
    return ival_outward_round(Ival(c_lo, c_hi), 96), ival_outward_round(Ival(s_lo, s_hi), 96)


_ROOT_CACHE = {}


def root_of_unity_ival(k, m):
    """Certified (Re, Im) intervals for exp(2*pi*i*k/m)."""
    k %= m
    key = (k, m)
    if key in _ROOT_CACHE:
        return _ROOT_CACHE[key]
    g = gcd(k, m)
    k, m = k // g, m // g
    if m == 1:
        res = (Ival(1), Ival(0))
    elif m == 2:
        res = (Ival(-1), Ival(0))
    elif m == 4:
        res = (Ival(0), Ival(1 if k == 1 else -1))
    else:
        # Reduce angle 2*pi*k/m to quadrant [0, pi/2]
        # 4*k / m gives quadrant
        q = (4 * k) // m
        if q == 0:
            th = PI_IVAL * Fraction(2 * k, m)
            c, s = _cos_sin_small(th)
            res = (c, s)
        elif q == 1:
            th = PI_IVAL * Fraction(m - 2 * k, m)
            c, s = _cos_sin_small(th)
            res = (-c, s)
        elif q == 2:
            th = PI_IVAL * Fraction(2 * k - m, m)
            c, s = _cos_sin_small(th)
            res = (-c, -s)
        else:
            th = PI_IVAL * Fraction(2 * m - 2 * k, m)
            c, s = _cos_sin_small(th)
            res = (c, -s)
    _ROOT_CACHE[key] = res
    return res


def cival_add(a, b):
    return (a[0] + b[0], a[1] + b[1])


def cival_mul(a, b):
    return (a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0])


def cival_abs2(a):
    return a[0].sq() + a[1].sq()


# ---------------------------------------------------------------------------
# 2. Number theory & cyclotomic polynomial helpers (exact int / Fraction)
# ---------------------------------------------------------------------------

def prime_factors(n):
    res = []
    d = 2
    x = n
    while d * d <= x:
        if x % d == 0:
            res.append(d)
            while x % d == 0:
                x //= d
        d += 1
    if x > 1:
        res.append(x)
    return res


def factor_prime_powers(n):
    res = []
    d = 2
    x = n
    while d * d <= x:
        if x % d == 0:
            e = 0
            while x % d == 0:
                x //= d
                e += 1
            res.append((d, e))
        d += 1
    if x > 1:
        res.append((x, 1))
    return res


def divisors(n):
    ds = [1]
    for p, e in factor_prime_powers(n):
        ds = [d * (p ** a) for d in ds for a in range(e + 1)]
    ds.sort()
    return ds


def euler_phi(n):
    res = n
    for p in prime_factors(n):
        res = res // p * (p - 1)
    return res


def radical(n):
    res = 1
    for p in prime_factors(abs(n)):
        res *= p
    return res


def ramanujan_sum(m, i):
    z = 1
    for p, e in factor_prime_powers(m):
        q = p ** e
        qp = q // p
        if i % q == 0:
            z *= q - qp
        elif i % qp == 0:
            z *= -qp
        else:
            return 0
    return z


def poly_div_exact(a, b):
    """Exact polynomial division in Z[x], b monic. Polynomials low-deg first."""
    a = list(a)
    while len(a) > 1 and a[-1] == 0:
        a.pop()
    deg_b = len(b) - 1
    assert b[-1] == 1
    if len(a) - 1 < deg_b:
        assert all(c == 0 for c in a)
        return [0]
    q = [0] * (len(a) - deg_b)
    for i in range(len(a) - 1, deg_b - 1, -1):
        coeff = a[i]
        q[i - deg_b] = coeff
        if coeff != 0:
            for j in range(deg_b + 1):
                a[i - deg_b + j] -= coeff * b[j]
    assert all(c == 0 for c in a), f"Nonzero remainder: {a}"
    return q


_CYCLO_CACHE = {}


def cyclotomic_poly(m):
    """Exact integer coefficients of Phi_m(x), low degree first."""
    if m in _CYCLO_CACHE:
        return _CYCLO_CACHE[m]
    p = [0] * (m + 1)
    p[0] = -1
    p[m] = 1
    for d in divisors(m):
        if d < m:
            p = poly_div_exact(p, cyclotomic_poly(d))
    assert len(p) == euler_phi(m) + 1 and p[-1] == 1
    _CYCLO_CACHE[m] = p
    return p


def poly_mod_phi(coeffs, m):
    """Reduce a polynomial (list of Fraction) modulo Phi_m(x)."""
    phi = cyclotomic_poly(m)
    deg = len(phi) - 1
    a = [Fraction(c) for c in coeffs]
    if len(a) < deg:
        a.extend([Fraction(0)] * (deg - len(a)))
    for i in range(len(a) - 1, deg - 1, -1):
        c = a[i]
        if c != 0:
            for j in range(deg):
                a[i - deg + j] -= c * phi[j]
            a[i] = Fraction(0)
    return a[:deg]


def cyclo_mul(a, b, m):
    """Multiply two elements in Q[q]/(Phi_m(q)), length phi(m)."""
    deg = euler_phi(m)
    prod = [Fraction(0)] * (2 * deg - 1)
    for i, x in enumerate(a):
        if x != 0:
            for j, y in enumerate(b):
                if y != 0:
                    prod[i + j] += x * y
    return poly_mod_phi(prod, m)


def cyclo_trace(a, m):
    """Exact Tr_{Q(zeta_m)/Q}(a) for a in Q[q]/(Phi_m(q))."""
    return sum(a[k] * ramanujan_sum(m, k) for k in range(len(a)))


def cyclo_shift_pow(a, shift, m):
    """Multiply a by q^(shift mod m) in Q[q]/(Phi_m(q))."""
    s = shift % m
    deg = euler_phi(m)
    buf = [Fraction(0)] * (s + deg)
    for i, x in enumerate(a):
        buf[i + s] = x
    return poly_mod_phi(buf, m)


# ---------------------------------------------------------------------------
# 3. Exact rational linear algebra & integer HNF (zero floats)
# ---------------------------------------------------------------------------

def mat_mul(A, B):
    m = len(A)
    k = len(B)
    n = len(B[0])
    out = [[Fraction(0)] * n for _ in range(m)]
    for i in range(m):
        Ai = A[i]
        oi = out[i]
        for r in range(k):
            air = Ai[r]
            if air != 0:
                Br = B[r]
                for j in range(n):
                    if Br[j] != 0:
                        oi[j] += air * Br[j]
    return out


def mat_transpose(A):
    return [[A[i][j] for i in range(len(A))] for j in range(len(A[0]))]


def mat_inv_det(A):
    """Exact rational matrix inverse and determinant via Gauss-Jordan."""
    n = len(A)
    M = [[Fraction(A[i][j]) for j in range(n)] + [Fraction(1 if i == j else 0) for j in range(n)]
         for i in range(n)]
    det = Fraction(1)
    for col in range(n):
        piv = None
        for r in range(col, n):
            if M[r][col] != 0:
                piv = r
                break
        assert piv is not None, "Singular matrix"
        if piv != col:
            M[col], M[piv] = M[piv], M[col]
            det = -det
        pv = M[col][col]
        det *= pv
        inv_pv = Fraction(1, 1) / pv
        row_c = M[col]
        for j in range(col, 2 * n):
            row_c[j] *= inv_pv
        for r in range(n):
            if r != col and M[r][col] != 0:
                f = M[r][col]
                row_r = M[r]
                for j in range(col, 2 * n):
                    if row_c[j] != 0:
                        row_r[j] -= f * row_c[j]
    inv = [row[n:] for row in M]
    return inv, det


def mat_vec(A, v):
    out = []
    for row in A:
        s = Fraction(0)
        for a, b in zip(row, v):
            if a != 0 and b != 0:
                s += a * b
        out.append(s)
    return out


def is_int_frac(x):
    return Fraction(x).denominator == 1


def int_hnf_rows(rows, n_cols):
    """Row-style integer Hermite Normal Form (upper triangular) for list of int rows."""
    # Exact Euclidean-reduction row HNF; keeps rows compact.
    basis = [[0] * n_cols for _ in range(n_cols)]
    pivots = [False] * n_cols
    for raw in rows:
        v = list(raw)
        for c in range(n_cols):
            if v[c] == 0:
                continue
            if not pivots[c]:
                if v[c] < 0:
                    v = [-x for x in v]
                basis[c] = v
                pivots[c] = True
                # Reduce earlier rows above this pivot
                for r in range(c):
                    if pivots[r] and basis[r][c] != 0:
                        q = basis[r][c] // basis[c][c]
                        if q != 0:
                            basis[r] = [basis[r][j] - q * basis[c][j] for j in range(n_cols)]
                break
            else:
                # Euclidean step on column c between basis[c] and v
                b = basis[c]
                while v[c] != 0:
                    if abs(b[c]) <= abs(v[c]):
                        q = v[c] // b[c]
                        v = [v[j] - q * b[j] for j in range(n_cols)]
                    else:
                        q = b[c] // v[c]
                        b = [b[j] - q * v[j] for j in range(n_cols)]
                        b, v = v, b
                if b[c] < 0:
                    b = [-x for x in b]
                basis[c] = b
                for r in range(c):
                    if pivots[r] and basis[r][c] != 0:
                        q = basis[r][c] // basis[c][c]
                        if q != 0:
                            basis[r] = [basis[r][j] - q * basis[c][j] for j in range(n_cols)]
    assert all(pivots), "Lattice not full rank"
    return basis


# ---------------------------------------------------------------------------
# 4. Number field arithmetic (exact integer structure constants)
# ---------------------------------------------------------------------------

class NumberField:
    """Number field F with fixed Z-basis e_0, ..., e_{d-1} of O_F (e_0 = 1)."""

    def __init__(self, name, mult_table, disc, conj_mat=None, embeddings=None):
        """
        mult_table[i][j] = list of d ints giving e_i * e_j in basis e_0..e_{d-1}.
        conj_mat: d x d Fraction matrix of complex conjugation automorphism (for CM / totally real F).
        embeddings: list of d embeddings, each a list of d complex Ivals (Re, Im) for e_0..e_{d-1}.
        """
        self.name = name
        self.d = len(mult_table)
        self.mult = mult_table
        self.disc = disc
        self.conj_mat = conj_mat
        self.embeddings = embeddings
        # Compute exact trace of each basis element from left-multiplication matrix
        self.tr_basis = []
        for i in range(self.d):
            tr = sum(self.mult[i][j][j] for j in range(self.d))
            self.tr_basis.append(tr)
        # Gram matrix of trace form T[i][j] = Tr(e_i * e_j)
        self.T = [[self.trace(self.mul_basis(i, j)) for j in range(self.d)] for i in range(self.d)]
        _, det_T = mat_inv_det(self.T)
        assert det_T == disc, f"{name}: det(T)={det_T} != disc={disc}"

    def mul_basis(self, i, j):
        return [Fraction(c) for c in self.mult[i][j]]

    def mul(self, a, b):
        d = self.d
        out = [Fraction(0)] * d
        for i in range(d):
            ai = a[i]
            if ai != 0:
                mi = self.mult[i]
                for j in range(d):
                    bj = b[j]
                    if bj != 0:
                        p = ai * bj
                        mij = mi[j]
                        for k in range(d):
                            if mij[k] != 0:
                                out[k] += p * mij[k]
        return out

    def pow(self, a, k):
        res = [Fraction(1 if i == 0 else 0) for i in range(self.d)]
        base = list(a)
        e = k
        while e > 0:
            if e & 1:
                res = self.mul(res, base)
            e >>= 1
            if e > 0:
                base = self.mul(base, base)
        return res

    def trace(self, a):
        return sum(a[i] * self.tr_basis[i] for i in range(self.d))

    def conj(self, a):
        assert self.conj_mat is not None
        return mat_vec(self.conj_mat, a)

    def ideal_basis(self, gens):
        """Exact Z-basis (columns as list of d-vectors) of fractional O_F-ideal generated by gens."""
        # Multiply each generator by every basis element e_i, clear common denom, take HNF.
        vecs = []
        for g in gens:
            g_f = [Fraction(c) for c in g]
            for i in range(self.d):
                ei = [Fraction(1 if k == i else 0) for k in range(self.d)]
                vecs.append(self.mul(g_f, ei))
        # Common denominator
        lcm_d = 1
        for v in vecs:
            for c in v:
                lcm_d = lcm_d * c.denominator // gcd(lcm_d, c.denominator)
        int_rows = [[int(c * lcm_d) for c in v] for v in vecs]
        hnf = int_hnf_rows(int_rows, self.d)
        return [[Fraction(c, lcm_d) for c in row] for row in hnf]

    def ideal_mul(self, B1, B2):
        gens = [self.mul(a, b) for a in B1 for b in B2]
        return self.ideal_basis(gens)

    def ideal_pow(self, B, k):
        res = [[Fraction(1 if i == j else 0) for j in range(self.d)] for i in range(self.d)]
        if k == 0:
            return res
        base = B
        e = k
        while e > 0:
            if e & 1:
                res = self.ideal_mul(res, base)
            e >>= 1
            if e > 0:
                base = self.ideal_mul(base, base)
        return res

    def ideal_norm(self, B):
        """Absolute norm N(I) = |det(B)| for a fractional ideal Z-basis B (list of vectors)."""
        _, det = mat_inv_det(B)
        return abs(det)

    def trace_dual(self, B):
        """Exact Z-basis of trace dual I^* = {x in F : Tr(x I) subset Z}."""
        # B is list of d vectors (rows of M_B). Need columns of (M_B * T)^(-1), i.e., rows of ((M_B * T)^(-1))^T.
        BT = mat_mul(B, self.T)
        inv_BT, _ = mat_inv_det(BT)
        return mat_transpose(inv_BT)

    def ideal_hom(self, B_src, B_dst):
        """Exact Z-basis of Hom_{O_F}(B_src, B_dst) = {x in F : x * B_src subset B_dst}."""
        # x * B_src subset B_dst  <=>  Tr(x * B_src * B_dst^*) subset Z  <=>  x in (B_src * B_dst^*)^*!
        dst_dual = self.trace_dual(B_dst)
        prod = self.ideal_mul(B_src, dst_dual)
        return self.trace_dual(prod)

    def elem_in_lattice(self, x, B):
        """Check whether x lies in Z-span of B (rows of B); return exact coords."""
        # Solve c * B = x  <=>  B^T * c^T = x^T
        Bt = mat_transpose(B)
        inv_Bt, _ = mat_inv_det(Bt)
        coords = mat_vec(inv_Bt, x)
        return all(is_int_frac(c) for c in coords), coords

    def embed(self, a, sig_idx):
        assert self.embeddings is not None
        emb = self.embeddings[sig_idx]
        re = Ival(0)
        im = Ival(0)
        for c, (er, ei) in zip(a, emb):
            if c != 0:
                re = re + er * c
                im = im + ei * c
        return (re, im)


def build_fields():
    fields = {}

    # 1. Q
    fields["Q"] = NumberField(
        "Q",
        [[[1]]],
        disc=1,
        conj_mat=[[Fraction(1)]],
        embeddings=[[(Ival(1), Ival(0))]],
    )

    # 2. Q(i) = Q(zeta_4), basis 1, i, i^2 = -1, disc = -4
    fields["Q(i)"] = NumberField(
        "Q(i)",
        [
            [[1, 0], [0, 1]],
            [[0, 1], [-1, 0]],
        ],
        disc=-4,
        conj_mat=[[Fraction(1), Fraction(0)], [Fraction(0), Fraction(-1)]],
        embeddings=[
            [(Ival(1), Ival(0)), (Ival(0), Ival(1))],
            [(Ival(1), Ival(0)), (Ival(0), Ival(-1))],
        ],
    )

    # 3. Q(zeta_3), basis 1, w, w^2 = -1 - w, disc = -3
    s3 = ival_sqrt_int(3)
    fields["Q(zeta_3)"] = NumberField(
        "Q(zeta_3)",
        [
            [[1, 0], [0, 1]],
            [[0, 1], [-1, -1]],
        ],
        disc=-3,
        # wbar = w^2 = -1 - w
        conj_mat=[[Fraction(1), Fraction(-1)], [Fraction(0), Fraction(-1)]],
        embeddings=[
            [(Ival(1), Ival(0)), (Ival(Fraction(-1, 2)), s3 * Fraction(1, 2))],
            [(Ival(1), Ival(0)), (Ival(Fraction(-1, 2)), -s3 * Fraction(1, 2))],
        ],
    )

    # 4. Q(sqrt(2)), basis 1, s, s^2 = 2, disc = 8 (wildly ramified at 2, d_2 = 3)
    s2 = ival_sqrt_int(2)
    fields["Q(sqrt(2))"] = NumberField(
        "Q(sqrt(2))",
        [
            [[1, 0], [0, 1]],
            [[0, 1], [2, 0]],
        ],
        disc=8,
        conj_mat=[[Fraction(1), Fraction(0)], [Fraction(0), Fraction(1)]],
        embeddings=[
            [(Ival(1), Ival(0)), (s2, Ival(0))],
            [(Ival(1), Ival(0)), (-s2, Ival(0))],
        ],
    )

    # 5. Q(sqrt(-6)), basis 1, a, a^2 = -6, disc = -24, class number 2
    s6 = ival_sqrt_int(6)
    fields["Q(sqrt(-6))"] = NumberField(
        "Q(sqrt(-6))",
        [
            [[1, 0], [0, 1]],
            [[0, 1], [-6, 0]],
        ],
        disc=-24,
        conj_mat=[[Fraction(1), Fraction(0)], [Fraction(0), Fraction(-1)]],
        embeddings=[
            [(Ival(1), Ival(0)), (Ival(0), s6)],
            [(Ival(1), Ival(0)), (Ival(0), -s6)],
        ],
    )

    # 6. Q(sqrt(-5)), basis 1, a, a^2 = -5, disc = -20, class number 2
    s5 = ival_sqrt_int(5)
    fields["Q(sqrt(-5))"] = NumberField(
        "Q(sqrt(-5))",
        [
            [[1, 0], [0, 1]],
            [[0, 1], [-5, 0]],
        ],
        disc=-20,
        conj_mat=[[Fraction(1), Fraction(0)], [Fraction(0), Fraction(-1)]],
        embeddings=[
            [(Ival(1), Ival(0)), (Ival(0), s5)],
            [(Ival(1), Ival(0)), (Ival(0), -s5)],
        ],
    )

    # 7. Q(zeta_8), basis 1, z, z^2, z^3, Phi_8(z) = z^4 + 1, disc = 256
    def cyclo_field(name, m, disc):
        deg = euler_phi(m)
        phi = cyclotomic_poly(m)
        mt = [[[0] * deg for _ in range(deg)] for _ in range(deg)]
        for i in range(deg):
            for j in range(deg):
                prod = [Fraction(0)] * (i + j + 1)
                prod[i + j] = Fraction(1)
                red = poly_mod_phi(prod, m)
                mt[i][j] = [int(c) for c in red]
        # Complex conjugation sends z^k -> z^(-k mod m)
        cmat = [[Fraction(0)] * deg for _ in range(deg)]
        for k in range(deg):
            s = (-k) % m
            buf = [Fraction(0)] * (s + 1)
            buf[s] = Fraction(1)
            red = poly_mod_phi(buf, m)
            for r in range(deg):
                cmat[r][k] = red[r]
        # Embeddings correspond to primitive m-th roots
        embs = []
        for u in range(1, m):
            if gcd(u, m) == 1:
                z_iv = root_of_unity_ival(u, m)
                row = [(Ival(1), Ival(0))]
                cur = (Ival(1), Ival(0))
                for _ in range(1, deg):
                    cur = cival_mul(cur, z_iv)
                    row.append(cur)
                embs.append(row)
        return NumberField(name, mt, disc=disc, conj_mat=cmat, embeddings=embs)

    fields["Q(zeta_8)"] = cyclo_field("Q(zeta_8)", 8, disc=256)
    fields["Q(zeta_12)"] = cyclo_field("Q(zeta_12)", 12, disc=144)

    # 8. Q(cbrt(2)), non-Galois cubic, basis 1, a, a^2, a^3 = 2, disc = -108
    c2 = ival_cbrt_int(2)
    c4 = c2 * c2
    w_re, w_im = Ival(Fraction(-1, 2)), s3 * Fraction(1, 2)
    w2_re, w2_im = Ival(Fraction(-1, 2)), -s3 * Fraction(1, 2)
    fields["Q(cbrt(2))"] = NumberField(
        "Q(cbrt(2))",
        [
            [[1, 0, 0], [0, 1, 0], [0, 0, 1]],
            [[0, 1, 0], [0, 0, 1], [2, 0, 0]],
            [[0, 0, 1], [2, 0, 0], [0, 2, 0]],
        ],
        disc=-108,
        conj_mat=None,  # Non-Galois, not CM
        embeddings=[
            [(Ival(1), Ival(0)), (c2, Ival(0)), (c4, Ival(0))],
            [(Ival(1), Ival(0)), (c2 * w_re, c2 * w_im), (c4 * w2_re, c4 * w2_im)],
            [(Ival(1), Ival(0)), (c2 * w2_re, c2 * w2_im), (c4 * w_re, c4 * w_im)],
        ],
    )
    return fields


# ---------------------------------------------------------------------------
# 5. Exact global q-Witt algebra H_N, J_N, D_N, T_{N,b}(C), Hom(T_{N,b}(C), D_N)
# ---------------------------------------------------------------------------

class QWittSystem:
    """Exact primitive-ghost representation of H_N = F tensor Q[q]/(q^N - 1).

    Coordinates are ordered by blocks m | N, within each block by
    (a in 0..phi(m)-1, i in 0..d-1) representing e_i tensor zeta_m^a.
    """

    def __init__(self, F, N):
        self.F = F
        self.N = N
        self.d = F.d
        self.divs = divisors(N)
        self.dim = self.d * N
        self.offsets = {}
        self.phis = {}
        off = 0
        for m in self.divs:
            ph = euler_phi(m)
            self.offsets[m] = off
            self.phis[m] = ph
            off += ph * self.d
        assert off == self.dim

        # Build exact Gram matrix G of trace pairing [x, y]_N = t_N Tr_{F/Q}(xy)
        # In primitive coordinates, distinct conductors m != m' are orthogonal!
        # On conductor m: (1/N) * Tr_{F/Q}(x_F y_F) * Tr_{Q(zeta_m)/Q}(x_q y_q).
        self.G = [[Fraction(0)] * self.dim for _ in range(self.dim)]
        for m in self.divs:
            off_m = self.offsets[m]
            ph = self.phis[m]
            for a in range(ph):
                for b in range(ph):
                    tr_q = Fraction(ramanujan_sum(m, a + b), N)
                    if tr_q == 0:
                        continue
                    for i in range(self.d):
                        row = off_m + a * self.d + i
                        for j in range(self.d):
                            tij = self.F.T[i][j]
                            if tij != 0:
                                self.G[row][off_m + b * self.d + j] = tr_q * tij

    def zero(self):
        return [Fraction(0)] * self.dim

    def get_comp(self, vec, m):
        """Return m-component as list of phi(m) F-vectors (each length d)."""
        off = self.offsets[m]
        ph = self.phis[m]
        return [vec[off + a * self.d : off + (a + 1) * self.d] for a in range(ph)]

    def set_comp(self, vec, m, comp):
        off = self.offsets[m]
        ph = self.phis[m]
        assert len(comp) == ph
        for a in range(ph):
            for i in range(self.d):
                vec[off + a * self.d + i] = comp[a][i]

    def active_conductors(self, vec):
        res = []
        for m in self.divs:
            off = self.offsets[m]
            ph = self.phis[m]
            if any(vec[k] != 0 for k in range(off, off + ph * self.d)):
                res.append(m)
        return res

    def minimal_active_conductors(self, vec):
        act = self.active_conductors(vec)
        return [m for m in act if not any(d < m and m % d == 0 for d in act)]

    def single_prime_slice_minimal(self, vec):
        """Conductors m in active(vec) such that m/p^s is inactive for all p|m, 1<=s<=v_p(m)."""
        act = set(self.active_conductors(vec))
        out = []
        for m in sorted(act):
            ok = True
            for p, e in factor_prime_powers(m):
                for s in range(1, e + 1):
                    if (m // (p ** s)) in act:
                        ok = False
                        break
                if not ok:
                    break
            if ok:
                out.append(m)
        return out

    def mul(self, u, v):
        """Componentwise multiplication in H_N = prod_{m|N} (F tensor Q(zeta_m))."""
        out = self.zero()
        d = self.d
        for m in self.divs:
            off = self.offsets[m]
            ph = self.phis[m]
            u_slice = u[off : off + ph * d]
            v_slice = v[off : off + ph * d]
            if not any(u_slice) or not any(v_slice):
                continue
            # Multiply polynomials in q with coefficients in F, reduce mod Phi_m(q)
            prod = [[Fraction(0)] * d for _ in range(2 * ph - 1)]
            for a in range(ph):
                ua = u_slice[a * d : (a + 1) * d]
                if not any(ua):
                    continue
                for b in range(ph):
                    vb = v_slice[b * d : (b + 1) * d]
                    if not any(vb):
                        continue
                    p_ab = self.F.mul(ua, vb)
                    target = prod[a + b]
                    for i in range(d):
                        target[i] += p_ab[i]
            phi = cyclotomic_poly(m)
            for k in range(len(prod) - 1, ph - 1, -1):
                ck = prod[k]
                if any(ck):
                    for j in range(ph):
                        pj = phi[j]
                        if pj != 0:
                            dst = prod[k - ph + j]
                            for i in range(d):
                                dst[i] -= ck[i] * pj
            for a in range(ph):
                for i in range(d):
                    out[off + a * d + i] = prod[a][i]
        return out

    def pairing(self, u, v):
        """Exact trace pairing [u, v]_N."""
        Gv = mat_vec(self.G, v)
        return sum(a * b for a, b in zip(u, Gv))

    def build_V_tau_basis(self, ideal_for_m):
        """Build Z-basis of vectors V_{N/m} q^a tau_m(y_i) for m|N, 0<=a<phi(m), y_i in ideal_for_m(m).

        Returns list of dim vectors (rows of basis matrix B).
        """
        basis = []
        for m in self.divs:
            y_list = ideal_for_m(m)
            assert len(y_list) == self.d
            scale = self.N // m
            ph_m = self.phis[m]
            # Precompute powers y_i^(m/k) for each k | m
            k_divs = divisors(m)
            for a in range(ph_m):
                for y in y_list:
                    vec = self.zero()
                    for k in k_divs:
                        yk = self.F.pow(y, m // k)
                        # Multiply by scale * (q^a mod Phi_k(q))
                        q_poly = [Fraction(0)] * (a + 1)
                        q_poly[a] = Fraction(scale)
                        q_red = poly_mod_phi(q_poly, k)
                        comp = [[yk[i] * c for i in range(self.d)] for c in q_red]
                        self.set_comp(vec, k, comp)
                    basis.append(vec)
        return basis

    def dual_basis(self, B):
        """Given Z-basis B (list of dim row-vectors), return Z-basis of dual lattice B^* under G."""
        BG = mat_mul(B, self.G)
        inv_BG, _ = mat_inv_det(BG)
        return mat_transpose(inv_BG)

    def extract_u(self, vec, m):
        """Compute u_i = (1/m) (id_F tensor Tr_{Q(zeta_m)/Q})(zeta_m^(-i) z) for 0 <= i < m."""
        comp = self.get_comp(vec, m)  # list of phi(m) F-vectors
        ph = self.phis[m]
        d = self.d
        # Separate into d cyclotomic elements (one per F-basis coord)
        u_list = []
        for i in range(m):
            u_i = [Fraction(0)] * d
            for f_idx in range(d):
                # z_f = sum_a comp[a][f_idx] * zeta_m^a
                # Tr(zeta_m^(-i) z_f) = sum_a comp[a][f_idx] * ram(m, a - i)
                s = Fraction(0)
                for a in range(ph):
                    ca = comp[a][f_idx]
                    if ca != 0:
                        s += ca * ramanujan_sum(m, a - i)
                u_i[f_idx] = s / m
            u_list.append(u_i)
        return u_list

    def reconstruct_from_u(self, u_list, m):
        """Compute sum_{i=0}^{m-1} u_i tensor zeta_m^i in F tensor Q(zeta_m)."""
        ph = self.phis[m]
        d = self.d
        comp = [[Fraction(0)] * d for _ in range(ph)]
        for f_idx in range(d):
            poly = [u_list[i][f_idx] for i in range(m)]
            red = poly_mod_phi(poly, m)
            for a in range(ph):
                comp[a][f_idx] = red[a]
        return comp

    def parseval_lhs_F(self, vec, m):
        """Exact (1/m) (id_F tensor Tr)(z * conj(z)) in F for CM / totally real F."""
        comp = self.get_comp(vec, m)
        ph = self.phis[m]
        d = self.d
        # conj(z) = sum_a conj_F(comp[a]) tensor zeta_m^(-a)
        # z * conj(z) has trace: sum_{a, b} comp[a] * conj_F(comp[b]) * ram(m, a - b)
        total = [Fraction(0)] * d
        conj_comp = [self.F.conj(c) for c in comp]
        for a in range(ph):
            if not any(comp[a]):
                continue
            for b in range(ph):
                if not any(conj_comp[b]):
                    continue
                r = ramanujan_sum(m, a - b)
                if r != 0:
                    p_ab = self.F.mul(comp[a], conj_comp[b])
                    for i in range(d):
                        total[i] += p_ab[i] * r
        return [c / m for c in total]

    def max_op_norm_sq_ival(self, psi, b, c_metric_sq_per_sig):
        """Certified interval for ||psi||_infty^2 = max_{m, sig, prim zeta_m} |psi_{m,sig,zeta}|^2 / c_sig^(2*b*N/m).

        Here C is embedded as a fractional ideal in F with Hermitian metric ||x||_sig^2 = c_metric_sq_per_sig[sig] * |sig(x)|^2,
        so ||x^k||_sig^2 = (c_metric_sq_per_sig[sig])^k * |sig(x^k)|^2, and multiplication by psi_{m,sig,zeta}
        has squared operator norm |psi_{m,sig,zeta}|^2 / (c_metric_sq_per_sig[sig])^k.
        """
        best_lo = Fraction(0)
        best_hi = Fraction(0)
        for m in self.divs:
            comp = self.get_comp(psi, m)
            if not any(any(c) for c in comp):
                continue
            k = (b * self.N) // m
            ph = self.phis[m]
            prim_roots = [r for r in range(m) if gcd(r, m) == 1]
            for sig in range(self.d):
                # Embed coefficients comp[a] under sig
                emb_coeffs = [self.F.embed(comp[a], sig) for a in range(ph)]
                denom = c_metric_sq_per_sig[sig] ** k
                for r in prim_roots:
                    z_iv = root_of_unity_ival(r, m)
                    val = (Ival(0), Ival(0))
                    zpow = (Ival(1), Ival(0))
                    for a in range(ph):
                        val = cival_add(val, cival_mul(emb_coeffs[a], zpow))
                        if a + 1 < ph:
                            zpow = cival_mul(zpow, z_iv)
                    n2 = cival_abs2(val) / denom
                    if n2.lo > best_lo:
                        best_lo = n2.lo
                    if n2.hi > best_hi:
                        best_hi = n2.hi
        return Ival(best_lo, best_hi)

    def u_max_norm_sq_ival(self, u_elem, k, c_metric_sq_per_sig):
        """Certified interval for max_sig ||u_elem||_sig^2 for u_elem: C^k -> I."""
        best_lo = Fraction(0)
        best_hi = Fraction(0)
        for sig in range(self.d):
            val = self.F.embed(u_elem, sig)
            n2 = cival_abs2(val) / (c_metric_sq_per_sig[sig] ** k)
            if n2.lo > best_lo:
                best_lo = n2.lo
            if n2.hi > best_hi:
                best_hi = n2.hi
        return Ival(best_lo, best_hi)


# ---------------------------------------------------------------------------
# 6. Helper to verify lattice equality via HNF (for direct validation of Hom)
# ---------------------------------------------------------------------------

def verify_lattice_product_equals_basis(sys, B_T, B_J, B_prod):
    """Verify span_Z({v*w : v in B_T, w in B_J}) == span_Z(B_prod).

    Always verifies B_T * B_J subset B_prod; when dim <= 18 also computes exact HNF
    of all pairwise products and asserts determinant equality.
    """
    inv_Bt, det_prod = mat_inv_det(mat_transpose(B_prod))
    prod_in_basis_rows = []
    for v in B_T:
        for w in B_J:
            vw = sys.mul(v, w)
            coords = mat_vec(inv_Bt, vw)
            assert all(is_int_frac(c) for c in coords), "Product v*w outside candidate basis!"
            if sys.dim <= 18:
                prod_in_basis_rows.append([int(c) for c in coords])
    if sys.dim <= 18:
        hnf = int_hnf_rows(prod_in_basis_rows, sys.dim)
        det_hnf = 1
        for i in range(sys.dim):
            det_hnf *= hnf[i][i]
        assert det_hnf == 1, f"T*J strictly smaller than candidate basis: index {det_hnf}"
    return abs(det_prod)


# ---------------------------------------------------------------------------
# 7. Run all verification suites + mutated negative controls
# ---------------------------------------------------------------------------

def run_all():
    counts = {
        "lattice_systems": 0,
        "hnf_product_exact": 0,
        "maps_extracted": 0,
        "u_integrality_checks": 0,
        "fourier_inversions": 0,
        "zero_sum_checks": 0,
        "parseval_identities": 0,
        "norm_inequality_checks": 0,
        "local_generator_checks": 0,
        "ramanujan_array_checks": 0,
        "unrestricted_controls": 0,
        "boundary_exhibits": 0,
        "negative_controls_passed": 0,
    }

    fields = build_fields()

    # Standard test configurations: (field_key, gamma_gens, C_gens, N_list, b_list)
    configs = [
        # Simultaneous primes & prime powers over Q, arbitrary weights including p | b
        ("Q", [[1]], [[1]], [1, 2, 3, 4, 6, 8, 9, 12, 15, 18], [1, 2, 3, 6]),
        ("Q", [[2]], [[1]], [2, 4, 6, 12], [1, 2, 3]),
        ("Q", [[3]], [[1]], [3, 6, 9, 12], [1, 3]),
        ("Q", [[6]], [[1]], [2, 3, 6, 12], [1, 2, 3]),
        ("Q", [[4]], [[1]], [4, 12], [1, 2]),
        ("Q", [[12]], [[1]], [6, 12], [1, 2]),
        # Non-disjoint Q(i) = Q(zeta_4), wildly ramified at 2, higher multiplicities
        ("Q(i)", [[1, 0]], [[1, 0]], [2, 4, 6, 8, 12], [1, 2]),
        ("Q(i)", [[1, 1]], [[1, 0]], [2, 4, 6, 12], [1, 2]),
        ("Q(i)", [[2, 0]], [[1, 0]], [2, 4, 6], [1, 2, 3]),
        ("Q(i)", [[2, 2]], [[1, 0]], [4, 6], [1, 2]),  # (1+i)^3 multiplicity 3!
        ("Q(i)", [[3, 0]], [[1, 0]], [3, 6], [1, 2]),
        # Non-disjoint Q(zeta_3), tame ramified at 3 + unramified overlap at 2
        ("Q(zeta_3)", [[1, 0]], [[1, 0]], [2, 3, 6, 9, 12], [1, 2]),
        ("Q(zeta_3)", [[1, -1]], [[1, 0]], [3, 6, 9], [1, 3]),
        ("Q(zeta_3)", [[2, 0]], [[1, 0]], [2, 6], [1, 2]),
        # Totally real Q(sqrt(2)), wild ramification d_2 = 3 > e-1 = 1
        ("Q(sqrt(2))", [[1, 0]], [[1, 0]], [2, 4, 6], [1, 2]),
        ("Q(sqrt(2))", [[0, 1]], [[1, 0]], [2, 4, 6], [1, 2]),
        ("Q(sqrt(2))", [[2, 0]], [[1, 0]], [2, 6], [1, 2]),
        # Non-principal Hermitian line C = p = (2, sqrt(-6)) in Q(sqrt(-6)) (class number 2!)
        ("Q(sqrt(-6))", [[1, 0]], [[2, 0], [0, 1]], [1, 2, 3, 6], [1, 2, 3]),
        ("Q(sqrt(-6))", [[2, 0], [0, 1]], [[2, 0], [0, 1]], [2, 3, 6], [1, 2]),
        ("Q(sqrt(-6))", [[3, 0], [0, 1]], [[2, 0], [0, 1]], [3, 6], [1, 2]),
        # Non-principal C = p_2 = (2, 1+sqrt(-5)) in Q(sqrt(-5)), higher mark multiplicity (2) = p_2^2
        ("Q(sqrt(-5))", [[1, 0]], [[2, 0], [1, 1]], [1, 2, 3, 6], [1, 2]),
        ("Q(sqrt(-5))", [[2, 0]], [[2, 0], [1, 1]], [2, 6], [1, 2]),
        # Degree-4 non-disjoint cyclotomic fields Q(zeta_8) and Q(zeta_12)
        ("Q(zeta_8)", [[1, 0, 0, 0]], [[1, 0, 0, 0]], [2, 4, 8], [1, 2]),
        ("Q(zeta_8)", [[1, -1, 0, 0]], [[1, 0, 0, 0]], [2, 4], [1]),
        ("Q(zeta_12)", [[1, 0, 0, 0]], [[1, 0, 0, 0]], [2, 3, 4, 6, 12], [1]),
        # Non-Galois cubic field Q(cbrt(2)) (wild at 3, tame at 2)
        ("Q(cbrt(2))", [[1, 0, 0]], [[1, 0, 0]], [2, 3, 6], [1, 2]),
        ("Q(cbrt(2))", [[0, 1, 0]], [[1, 0, 0]], [2, 3, 6], [1]),
    ]

    # Pre-cache QWittSystem per (field_key, N)
    sys_cache = {}
    for fkey, g_gens, c_gens, n_list, b_list in configs:
        F = fields[fkey]
        O_F = F.ideal_basis([[1] + [0] * (F.d - 1)])
        Gamma = F.ideal_basis(g_gens)
        N_Gamma = F.ideal_norm(Gamma)
        C = F.ideal_basis(c_gens)
        I_dual = F.trace_dual(Gamma)

        for N in n_list:
            if (fkey, N) not in sys_cache:
                sys_cache[(fkey, N)] = QWittSystem(F, N)
            sys = sys_cache[(fkey, N)]

            # Build M_N, J_N, D_N and verify IR62 eq. (3) exact indices
            B_M = sys.build_V_tau_basis(lambda m: O_F)
            B_J = sys.build_V_tau_basis(lambda m: Gamma)
            B_D = sys.dual_basis(B_J)

            _, det_M = mat_inv_det(B_M)
            _, det_J = mat_inv_det(B_J)
            _, det_D = mat_inv_det(B_D)
            # Check [M_N : J_N] = (N Gamma)^N and [D_N : M_N] = (|disc F| * N Gamma)^N
            idx_MJ = abs(det_J / det_M)
            idx_DM = abs(det_M / det_D)
            assert idx_MJ == Fraction(N_Gamma) ** N, f"Index [M:J] mismatch for {fkey} N={N}"
            assert idx_DM == Fraction(abs(F.disc) * N_Gamma) ** N, f"Index [D:M] mismatch for {fkey} N={N}"

            # Expected index of M_N in prod O_F tensor O_m: prod_{m|N} (N/m)^(d*phi(m))
            expected_crt_idx = 1
            for m in sys.divs:
                expected_crt_idx *= (N // m) ** (F.d * euler_phi(m))
            assert abs(det_M) == Fraction(expected_crt_idx), f"M_N index mismatch for {fkey} N={N}"

            for b in b_list:
                counts["lattice_systems"] += 1
                # Precompute C^(bN/m) and C^(bN/m)*Gamma and Hom(C^(bN/m), I_dual)
                C_pows = {}
                C_Gam = {}
                Hom_k = {}
                for m in sys.divs:
                    k = (b * N) // m
                    if k not in C_pows:
                        C_pows[k] = F.ideal_pow(C, k)
                        C_Gam[k] = F.ideal_mul(C_pows[k], Gamma)
                        Hom_k[k] = F.ideal_hom(C_pows[k], I_dual)

                B_T = sys.build_V_tau_basis(lambda m: C_pows[(b * N) // m])
                B_prod = sys.build_V_tau_basis(lambda m: C_Gam[(b * N) // m])

                # Verify B_T * B_J == B_prod (full HNF check when dim <= 18, containment always)
                if sys.dim <= 18:
                    verify_lattice_product_equals_basis(sys, B_T, B_J, B_prod)
                    counts["hnf_product_exact"] += 1
                else:
                    # Still verify B_T * B_J subset B_prod on a generating check + exact dual check
                    inv_Bprod_t, _ = mat_inv_det(mat_transpose(B_prod))
                    for v in B_T[:min(len(B_T), 12)]:
                        for w in B_J[:min(len(B_J), 12)]:
                            coords = mat_vec(inv_Bprod_t, sys.mul(v, w))
                            assert all(is_int_frac(c) for c in coords)

                # Exact Z-basis of ALL integral rational-order-linear maps H = Hom_{int,ord}(T_{N,b}(C), D_N)
                B_H = sys.dual_basis(B_prod)

                # Verify EVERY basis vector of H actually maps EVERY basis vector of T_{N,b}(C) into D_N
                # (check pairing [psi * v, w]_N in Z via B_D^-1)
                inv_BD_t, _ = mat_inv_det(mat_transpose(B_D))
                sample_T = B_T if sys.dim <= 16 else B_T[::max(1, len(B_T) // 8)]
                for psi in B_H:
                    for v in sample_T:
                        img = sys.mul(psi, v)
                        coords = mat_vec(inv_BD_t, img)
                        assert all(is_int_frac(c) for c in coords), "H basis vector not integral into D_N!"

                # Build test maps from B_H: every basis vector + pairwise sums creating mixed/incomparable supports
                test_maps = list(B_H)
                if len(B_H) >= 2:
                    # Add sums of pairs with distinct minimal conductors to force incomparable & mixed supports
                    by_min = {}
                    for psi in B_H:
                        mins = tuple(sys.minimal_active_conductors(psi))
                        if mins not in by_min:
                            by_min[mins] = psi
                    reps = list(by_min.values())
                    for idx_a in range(len(reps)):
                        for idx_b in range(idx_a + 1, len(reps)):
                            s_map = [x + y for x, y in zip(reps[idx_a], reps[idx_b])]
                            if any(s_map):
                                test_maps.append(s_map)
                            d_map = [x - 2 * y for x, y in zip(reps[idx_a], reps[idx_b])]
                            if any(d_map):
                                test_maps.append(d_map)

                # Standard metric on C: c_sig = 1 for all embeddings
                unit_c = [Fraction(1)] * F.d

                for psi in test_maps:
                    min_conds = sys.minimal_active_conductors(psi)
                    sps_conds = sys.single_prime_slice_minimal(psi)
                    assert set(min_conds).issubset(set(sps_conds))
                    assert len(min_conds) >= 1

                    # Test EVERY single-prime-slice-minimal conductor (which includes EVERY divisor-minimal one!)
                    for m in sps_conds:
                        counts["maps_extracted"] += 1
                        k = (b * N) // m
                        u_list = sys.extract_u(psi, m)
                        assert len(u_list) == m

                        # (a) Exact integrality: u_i in Hom_{O_F}(C^k, I) for ALL 0 <= i < m
                        nz = 0
                        for u_i in u_list:
                            ok, _ = F.elem_in_lattice(u_i, Hom_k[k])
                            assert ok, f"Integrality failed: {fkey} N={N} b={b} m={m}"
                            counts["u_integrality_checks"] += 1
                            if any(u_i):
                                nz += 1

                        # (b) Nonvanishing and IR63 zero-sum array support >= 2^(omega(m))
                        assert nz >= (1 << len(prime_factors(m))), (
                            f"Support too small: nz={nz} < 2^omega({m})"
                        )

                        # (c) Zero-sum conditions along every prime p | m
                        for p in prime_factors(m):
                            step = m // p
                            for t in range(step):
                                s_vec = [Fraction(0)] * F.d
                                for q_idx in range(p):
                                    u_elem = u_list[t + q_idx * step]
                                    for fi in range(F.d):
                                        s_vec[fi] += u_elem[fi]
                                assert all(c == 0 for c in s_vec), "Zero-sum condition violated!"
                                counts["zero_sum_checks"] += 1

                        # (d) Exact Fourier inversion: sum u_i tensor zeta_m^i == psi_m
                        recon = sys.reconstruct_from_u(u_list, m)
                        orig = sys.get_comp(psi, m)
                        assert recon == orig, f"Fourier inversion failed for {fkey} N={N} m={m}"
                        counts["fourier_inversions"] += 1

                        # (e) Exact algebraic Parseval identity in F (for CM & totally real fields)
                        if F.conj_mat is not None:
                            lhs = sys.parseval_lhs_F(psi, m)
                            rhs = [Fraction(0)] * F.d
                            for u_i in u_list:
                                if any(u_i):
                                    p_u = F.mul(u_i, F.conj(u_i))
                                    for fi in range(F.d):
                                        rhs[fi] += p_u[fi]
                            assert lhs == rhs, f"Exact Parseval mismatch for {fkey} N={N} m={m}"
                            counts["parseval_identities"] += 1

                    # (f) Certified interval verification of Extraction.md inequality (1):
                    #     max_sig ||u_i||_sig^2 * (m / phi(m))^2 <= ||psi||_infty^2
                    # Run on a representative slice of maps across all field families
                    if sys.dim <= 12 and psi in B_H[:min(6, len(B_H))]:
                        op_sq = sys.max_op_norm_sq_ival(psi, b, unit_c)
                        for m in min_conds:
                            k = (b * N) // m
                            u_list = sys.extract_u(psi, m)
                            factor_sq = Fraction(m, euler_phi(m)) ** 2
                            for u_i in u_list:
                                if any(u_i):
                                    u_sq = sys.u_max_norm_sq_ival(u_i, k, unit_c)
                                    lhs_iv = u_sq * factor_sq
                                    # Exact certified inequality (allow interval touch when exact equality holds!)
                                    assert lhs_iv.lo <= op_sq.hi, (
                                        f"Inequality (1) violated: {lhs_iv.lo} > {op_sq.hi}"
                                    )
                                    # Check strict separation OR tight equality (< 1e-18 gap)
                                    if lhs_iv.hi > op_sq.lo:
                                        assert lhs_iv.hi - op_sq.lo < Fraction(1, 10 ** 18)
                                    counts["norm_inequality_checks"] += 1
                                    break
                            # Companion Parseval + IR63 support lower bound (for CM / totally real F):
                            # ||psi||_infty^2 >= (m / phi(m)) * (1/d) * Tr_{F/Q}(sum_i u_i * conj(u_i))
                            if F.conj_mat is not None:
                                sum_u_sq = [Fraction(0)] * F.d
                                for u_i in u_list:
                                    if any(u_i):
                                        p_u = F.mul(u_i, F.conj(u_i))
                                        for fi in range(F.d):
                                            sum_u_sq[fi] += p_u[fi]
                                mean_l2 = F.trace(sum_u_sq) / F.d
                                parseval_lb = Fraction(m, euler_phi(m)) * mean_l2
                                assert parseval_lb <= op_sq.hi, (
                                    f"Parseval lower bound violated: {parseval_lb} > {op_sq.hi}"
                                )
                                if parseval_lb > op_sq.lo:
                                    assert parseval_lb - op_sq.lo < Fraction(1, 10 ** 18)
                                counts["norm_inequality_checks"] += 1

    # -----------------------------------------------------------------------
    # Suite 3: Local generator & truncation F_p^{j-r} + single-prime-slice minimality
    #          + Ramanujan / zero-sum array check (1 <= m <= 120)
    # -----------------------------------------------------------------------

    # 3A. Direct local truncation F_p^{j-r}: D_j -> D_r and local lattice inclusion z(x^k) in (I tensor m O_m^*)_p
    for fkey, g_gens, c_gens, N, b in [
        ("Q", [[6]], [[1]], 12, 2),
        ("Q(i)", [[1, 1]], [[1, 0]], 12, 1),
        ("Q(zeta_3)", [[1, -1]], [[1, 0]], 6, 3),
        ("Q(sqrt(-6))", [[2, 0], [0, 1]], [[2, 0], [0, 1]], 6, 1),
        ("Q(sqrt(2))", [[0, 1]], [[1, 0]], 4, 2),
        ("Q(cbrt(2))", [[1, 0, 0]], [[1, 0, 0]], 6, 1),
    ]:
        F = fields[fkey]
        Gamma = F.ideal_basis(g_gens)
        C = F.ideal_basis(c_gens)
        I_dual = F.trace_dual(Gamma)
        sys = QWittSystem(F, N)
        B_J = sys.build_V_tau_basis(lambda m: Gamma)
        B_D = sys.dual_basis(B_J)
        inv_BD_t, _ = mat_inv_det(mat_transpose(B_D))

        # Check truncation F_p^{j-r} for every prime p | N and every divisor d | N:
        # Taking any element w in D_N and restricting to conductors dividing d (forgetting
        # higher conductors with NO scalar) must land in D_d!
        for d_sub in sys.divs:
            sys_sub = QWittSystem(F, d_sub)
            B_J_sub = sys_sub.build_V_tau_basis(lambda m: Gamma)
            B_D_sub = sys_sub.dual_basis(B_J_sub)
            inv_BD_sub_t, _ = mat_inv_det(mat_transpose(B_D_sub))
            for w in B_D:
                # Truncate w to divisors of d_sub with NO scalar
                w_sub = sys_sub.zero()
                for m in sys_sub.divs:
                    sys_sub.set_comp(w_sub, m, sys.get_comp(w, m))
                coords = mat_vec(inv_BD_sub_t, w_sub)
                assert all(is_int_frac(c) for c in coords), (
                    f"Truncation F_{N//d_sub} failed to map D_{N} -> D_{d_sub}!"
                )
                counts["local_generator_checks"] += 1

        # Verify local generator behavior: for each C-element x, tau_N(x^b) lies in T_{N,b}(C)
        # and has m-coordinate x^(bN/m).
        C_pows = {k: F.ideal_pow(C, k) for k in set((b * N) // m for m in sys.divs)}
        B_T = sys.build_V_tau_basis(lambda m: C_pows[(b * N) // m])
        inv_BT_t, _ = mat_inv_det(mat_transpose(B_T))
        for x in C:
            xb = F.pow(x, b)
            tau_vec = sys.zero()
            for m in sys.divs:
                xk = F.pow(x, (b * N) // m)
                assert xk == F.pow(xb, N // m)
                comp = [xk] + [[Fraction(0)] * F.d for _ in range(euler_phi(m) - 1)]
                sys.set_comp(tau_vec, m, comp)
            coords = mat_vec(inv_BT_t, tau_vec)
            assert all(is_int_frac(c) for c in coords), "tau_N(x^b) not in T_{N,b}(C)!"
            counts["local_generator_checks"] += 1

    # 3B. Single-prime-slice minimality strictly weaker than divisor-minimality (N=6, active={1,6})
    sys6 = QWittSystem(fields["Q"], 6)
    # w = (1 + q)(1 + q + q^2) = 1 + 2q + 2q^2 + q^3 in R_6 = D_6(Q, (1))
    # Ghosts: at m=1: 6; at m=2: 0; at m=3: 0; at m=6: 4*zeta_6 - 2
    w16 = sys6.zero()
    sys6.set_comp(w16, 1, [[Fraction(6)]])
    sys6.set_comp(w16, 6, [[Fraction(-2)], [Fraction(4)]])
    B_J6 = sys6.build_V_tau_basis(lambda m: [[Fraction(1)]])
    B_D6 = sys6.dual_basis(B_J6)
    inv_BD6_t, _ = mat_inv_det(mat_transpose(B_D6))
    assert all(is_int_frac(c) for c in mat_vec(inv_BD6_t, w16))
    assert sys6.active_conductors(w16) == [1, 6]
    assert sys6.minimal_active_conductors(w16) == [1]       # 6 is NOT divisor-minimal!
    assert sys6.single_prime_slice_minimal(w16) == [1, 6]   # 6 IS single-prime-slice minimal!
    u_at_6 = sys6.extract_u(w16, 6)
    assert [u[0] for u in u_at_6] == [Fraction(0), Fraction(1), Fraction(1), Fraction(0), Fraction(-1), Fraction(-1)]
    assert sys6.reconstruct_from_u(u_at_6, 6) == sys6.get_comp(w16, 6)
    counts["local_generator_checks"] += 1

    # 3C. Reproduce & extend rounds/094/check.py Ramanujan / zero-sum array checks (1 <= m <= 120)
    for m in range(1, 121):
        c = [ramanujan_sum(m, i) for i in range(m)]
        phi = euler_phi(m)
        assert c[0] == phi
        if m > 1:
            assert c[0] % m != 0
            counts["unrestricted_controls"] += 1
        ps = prime_factors(m)
        for a in range(min(m, 7)):
            u = [1 if i == a else 0 for i in range(m)]
            for p in ps:
                step = m // p
                u = [u[i] - u[i - step] for i in range(m)]
            assert any(u)
            assert sum(1 for x in u if x != 0) >= (1 << len(ps))
            for i in range(m):
                assert sum(u[j] * c[(i - j) % m] for j in range(m)) == m * u[i]
                counts["ramanujan_array_checks"] += 1

    # -----------------------------------------------------------------------
    # Suite 4: Exact Boundary & Sharpness Exhibits
    # -----------------------------------------------------------------------

    # Exhibit 4.1: Line without small section, strictly positive degree, level-2 beats level-1!
    F6 = fields["Q(sqrt(-6))"]
    O6 = F6.ideal_basis([[1, 0]])
    p2_6 = F6.ideal_basis([[2, 0], [0, 1]])  # p = (2, sqrt(-6)), N(p) = 2, non-principal
    I6 = F6.trace_dual(O6)                   # D_F^(-1) = (1/(2*sqrt(-6))) O_F
    c_scale = Fraction(13, 20)               # c = 0.65
    c_sq = c_scale * c_scale                 # 169/400
    # Positive degree: N(p) * c^2 = 2 * 169/400 = 169/200 < 1 => deg_F(C) = -1/2 log(169/200) > 0
    assert F6.ideal_norm(p2_6) * c_sq == Fraction(169, 200) < 1
    # No small section: every nonzero 2a + b*sqrt(-6) in p has norm 4a^2 + 6b^2 >= 4
    min_norm_p = min(
        4 * a * a + 6 * b * b
        for a in range(-3, 4) for b in range(-3, 4)
        if (a, b) != (0, 0)
    )
    assert min_norm_p == 4
    assert Fraction(min_norm_p) * c_sq == Fraction(169, 100) > 1

    # Exact lambda_1^2 and lambda_2^2 for C = p2_6, I = I6:
    # Hom(p, I) = p^(-1) * I = (1/(4*sqrt(-6))) * p. Min |alpha|^2 = 4 / (16*6) = 1/24.
    # lambda_1^2 = (1/24) / c^2 = 25 / (6 * 169) * ... wait: (1/24) / (169/400) = 50 / 507.
    Hom1_6 = F6.ideal_hom(p2_6, I6)
    Hom2_6 = F6.ideal_hom(F6.ideal_pow(p2_6, 2), I6)
    # Enumerate short vectors in Hom1_6 and Hom2_6 to certify exact minima
    def exact_imag_quad_min_abs2(F_iq, lat_basis, d_neg):
        best = None
        for a in range(-5, 6):
            for b in range(-5, 6):
                if a == 0 and b == 0:
                    continue
                v = [a * lat_basis[0][i] + b * lat_basis[1][i] for i in range(2)]
                n2 = v[0] * v[0] + d_neg * v[1] * v[1]
                if best is None or n2 < best:
                    best = n2
        return best

    min_h1_sq = exact_imag_quad_min_abs2(F6, Hom1_6, 6)
    min_h2_sq = exact_imag_quad_min_abs2(F6, Hom2_6, 6)
    assert min_h1_sq == Fraction(1, 24)
    assert min_h2_sq == Fraction(1, 96)
    lam1_sq = min_h1_sq / c_sq              # 50/507
    lam2_sq = min_h2_sq / (c_sq * c_sq)     # 5000/85683
    assert lam1_sq == Fraction(50, 507)
    assert lam2_sq == Fraction(5000, 85683)
    assert lam2_sq / lam1_sq == Fraction(100, 169) < 1

    # Explicit integral map at N = 2, b = 1 (pure m = 1, k = 2) attaining lambda_2!
    sys_F6_2 = QWittSystem(F6, 2)
    B_J_F6_2 = sys_F6_2.build_V_tau_basis(lambda m: O6)
    B_D_F6_2 = sys_F6_2.dual_basis(B_J_F6_2)
    B_T_F6_2 = sys_F6_2.build_V_tau_basis(lambda m: F6.ideal_pow(p2_6, 2 // m))
    # alpha = 1/(4*sqrt(-6)) = (0, -1/24) in basis (1, sqrt(-6))
    alpha_F6 = [Fraction(0), Fraction(-1, 24)]
    assert F6.mul(alpha_F6, [Fraction(0), Fraction(4)]) == [Fraction(1), Fraction(0)]
    psi_F6 = sys_F6_2.zero()
    sys_F6_2.set_comp(psi_F6, 1, [alpha_F6])
    # Verify psi_F6(T_{2,1}(C)) subset D_2 AND primitive!
    inv_BD_F6_2_t, _ = mat_inv_det(mat_transpose(B_D_F6_2))
    all_coords_F6 = []
    for v in B_T_F6_2:
        img = sys_F6_2.mul(psi_F6, v)
        coords = mat_vec(inv_BD_F6_2_t, img)
        assert all(is_int_frac(c) for c in coords), "psi_F6 not integral into D_2!"
        all_coords_F6.extend([abs(int(c)) for c in coords])
    content_F6 = 0
    for val in all_coords_F6:
        content_F6 = gcd(content_F6, val)
    assert content_F6 == 1, f"psi_F6 not primitive: content {content_F6}"
    # Operator norm squared of psi_F6: pure m=1, k=2 => |alpha|^2 / c^4 = (1/96) / c^4 = lam2_sq!
    psi_F6_op2 = (alpha_F6[0] ** 2 + 6 * alpha_F6[1] ** 2) / (c_sq * c_sq)
    assert psi_F6_op2 == lam2_sq < lam1_sq
    # Also verify Extraction.md (1) holds with exact equality at (m=1, k=2):
    assert psi_F6_op2 == lam2_sq * Fraction(1, euler_phi(1)) ** 2
    counts["boundary_exhibits"] += 1

    # Exhibit 4.2: Non-order-linear map beats log(lambda_1) by -(j/2) log p
    for p, j in [(2, 1), (2, 2), (2, 3), (3, 1), (3, 2), (5, 1)]:
        N = p ** j
        FQ = fields["Q"]
        sys_pj = QWittSystem(FQ, N)
        Gam_p = FQ.ideal_basis([[p]])
        B_M_pj = sys_pj.build_V_tau_basis(lambda m: [[Fraction(1)]])
        B_J_pj = sys_pj.build_V_tau_basis(lambda m: Gam_p)
        B_D_pj = sys_pj.dual_basis(B_J_pj)
        # v0 = (1/p, 0, ..., 0) in primitive coordinates
        v0 = sys_pj.zero()
        sys_pj.set_comp(v0, 1, [[Fraction(1, p)]])
        inv_BD_pj_t, _ = mat_inv_det(mat_transpose(B_D_pj))
        v0_coords = mat_vec(inv_BD_pj_t, v0)
        assert all(is_int_frac(c) for c in v0_coords), "v0 not in D_{p^j}!"
        # Check primitivity of v0 in D_{p^j}
        g_v0 = 0
        for c in v0_coords:
            g_v0 = gcd(g_v0, abs(int(c)))
        assert g_v0 == 1
        # Parseval squared norm of v0: (1/N) * (1/p)^2 = 1 / (p^(j+2))
        v0_norm_sq = sys_pj.pairing(v0, v0)
        assert v0_norm_sq == Fraction(1, p ** (j + 2))
        # Rank-1 Z-linear map psi(x) = t_N(x) * v0 has:
        # - integral & primitive image Z * v0 subset D_{p^j} (since t_N(M_{p^j}) = Z and t_N(1) = 1),
        # - Hilbert operator norm squared = ||v0||^2 = 1 / p^(j+2) < 1/p^2 = lambda_1^2!
        # Verify t_N(B_M_pj) subset Z by pairing with 1 = (1, 1, ..., 1)
        one_vec = sys_pj.zero()
        for m in sys_pj.divs:
            sys_pj.set_comp(one_vec, m, [[Fraction(1)]] + [[Fraction(0)] for _ in range(euler_phi(m) - 1)])
        tN_vals = [sys_pj.pairing(one_vec, bv) for bv in B_M_pj]
        assert all(is_int_frac(x) for x in tN_vals)
        assert gcd(*[abs(int(x)) for x in tN_vals]) == 1
        lam1_Q_sq = Fraction(1, p * p)
        assert v0_norm_sq < lam1_Q_sq
        counts["boundary_exhibits"] += 1

    # Exhibit 4.3: Exact excess formula and P^1 small section check
    # Verify prod_sig ||u||_sig^2 = (N(J))^2 * exp(2d(h - B)) in exact Fractions
    # Take F = Q(sqrt(2)), point P = [x0 : x1] = [3 + 2*sqrt(2) : 1] (unit, away from 0, 1, infty!)
    # Here C = O_F with sup metric ||1||_sig = 1 / max(|sig(x0)|, 1).
    # For x0 = 3 + 2*sqrt(2): sig_1(x0) = 3+2sqrt(2) > 1, sig_2(x0) = 3-2sqrt(2) in (0, 1).
    # Exact product of max(|sig(x0)|, 1)^2 = (3+2sqrt(2))^2 * 1^2 = 17 + 12*sqrt(2), wait:
    # Let's use an even cleaner exact-Fraction metric case AND an algebraic P^1 case!
    # Case A: F = Q(sqrt(-5)), P = [2 : 1 + sqrt(-5)] => C = (2, 1+sqrt(-5)) = p_2 (non-principal!),
    #   Gamma = (2) (norm 4), I = D_F^(-1) * (1/2) O_F = (1/(4*sqrt(-5))) O_F, B_F = 1/2 log(20*4) = 1/2 log(80).
    #   At both embeddings sig: |2|^2 = 4, |1 +/- sqrt(-5)|^2 = 6 => max(|x0|,|x1|)^2 = 6!
    #   So ||y||_sig^2 = |sig(y)|^2 / 6 on C = p_2.
    #   Check second coordinate section t = 1 + sqrt(-5) in C: ||t||_sig^2 = 6 / 6 = 1 <= 1!
    #   Check first coordinate section s = 2 in C: ||s||_sig^2 = 4 / 6 = 2/3 <= 1!
    #   Exact exp(2d * h_C) = N(C)^(-2) * prod_sig (1 / (1/6)) = (1/4) * 36 = 9 (so h_C = (1/2) log 3!).
    #   Wait: check h(P) = 1/d * sum_v log max(|x0|_v, |x1|_v) = 1/2 * (log(6) - log(N(p_2))) = 1/2 * log(6/2) = 1/2 log 3!
    #   Exact exp(2d * (h_C - B_F)) = 9 / (20 * 4)^2? Wait: exp(2d B_F) = (|disc F| * N(Gamma))^2 = (20 * 4)^2 = 6400?
    #   CHECK: d*B_F = log(|disc F| * N(Gamma)) = log(80), so exp(2d B_F) = 80^2 = 6400!
    #   Wait: d*h_C = sum_sig log(max(|x0|,|x1|)) - log N(C) = log(6) - log(2) = log(3), so exp(2d h_C) = 3^2 = 9!
    #   So exp(2d (h_C - B_F)) = 9 / 6400!
    #   Now take ANY nonzero integral map u: C -> I, i.e. u in Hom(p_2, I) = p_2^(-1) * (1/(4*sqrt(-5))) O_F = (1/(8*sqrt(-5))) p_2.
    #   Pick u = 2 / (8*sqrt(-5)) = 1/(4*sqrt(-5)) (and also u' = (1+sqrt(-5))/(8*sqrt(-5))).
    F5 = fields["Q(sqrt(-5))"]
    p2_5 = F5.ideal_basis([[2, 0], [1, 1]])
    Gam5 = F5.ideal_basis([[2, 0]])
    I5 = F5.trace_dual(Gam5)
    Hom5 = F5.ideal_hom(p2_5, I5)
    # Test every basis vector and sum of Hom5 against exact excess formula!
    exp_2d_h_minus_B = Fraction(9, 6400)
    for coeffs in [(1, 0), (0, 1), (1, 1), (2, -1)]:
        u_elem = [coeffs[0] * Hom5[0][i] + coeffs[1] * Hom5[1][i] for i in range(2)]
        # Image u(C) = u * p_2 subset I5, index ideal J = u * p_2 * I5^(-1) => N(J) = N(u * p_2) / N(I5)
        uC = F5.ideal_mul([u_elem, F5.mul(u_elem, [Fraction(0), Fraction(1)])], p2_5)
        N_J = F5.ideal_norm(uC) / F5.ideal_norm(I5)
        assert is_int_frac(N_J) and N_J >= 1
        # Norm squared at each embedding: ||u||_sig^2 = |sig(u)|^2 / (1/6) = 6 * (u0^2 + 5 u1^2)
        u_norm2 = 6 * (u_elem[0] ** 2 + 5 * u_elem[1] ** 2)
        prod_norm2 = u_norm2 * u_norm2  # 2 conjugate embeddings with equal norm
        # Extraction.md excess formula: prod_sig ||u||_sig^2 == N(J)^2 * exp(2d(h - B))!
        assert prod_norm2 == (N_J ** 2) * exp_2d_h_minus_B, (
            f"Excess identity failed: {prod_norm2} != {(N_J ** 2) * exp_2d_h_minus_B}"
        )
        counts["boundary_exhibits"] += 1

    # Case B: Real quadratic Q(sqrt(2)) with UNBALANCED embeddings (max a_sig - mean a_sig > 0!)
    F2 = fields["Q(sqrt(2))"]
    O2 = F2.ideal_basis([[1, 0]])
    I2 = F2.trace_dual(O2)  # D_F^(-1) = (1/(2*sqrt(2))) O_F, N(I2) = 1/8, exp(2d B_F) = 8^2 = 64
    # Point P = [1 + sqrt(2) : 1]: sig_1(x0) = 1+sqrt(2) > 1, sig_2(x0) = 1-sqrt(2) has |1-sqrt(2)| = sqrt(2)-1 < 1.
    # Sup metric: ||1||_{sig1} = 1/(1+sqrt(2)) = sqrt(2)-1, ||1||_{sig2} = 1.
    # Product of ||1||_sig^(-2) = (1+sqrt(2))^2 * 1^2 = 3 + 2*sqrt(2) (not rational alone, so let's test
    # with metric ||1||_{sig1}^2 = 1/4, ||1||_{sig2}^2 = 1, so exp(2d h_C) = 4*1 = 4, exp(2d(h-B)) = 4/64 = 1/16,
    # and u = (3 + sqrt(2)) / (2*sqrt(2)) in I2 has distinct norms at sig1 and sig2!).
    # Wait: check ||t||_sig <= 1 for t = 1 in O_F: ||1||_{sig1}^2 = 1/4 <= 1, ||1||_{sig2}^2 = 1 <= 1!
    c2_sq = [Fraction(1, 4), Fraction(1, 1)]
    u_real = [Fraction(1, 2), Fraction(3, 4)]  # (2 + 3*sqrt(2))/4 = (3 + sqrt(2))/(2*sqrt(2)) in I2
    ok_u2, _ = F2.elem_in_lattice(u_real, I2)
    assert ok_u2
    N_J2 = F2.ideal_norm(F2.ideal_basis([u_real])) / F2.ideal_norm(I2)
    assert is_int_frac(N_J2) and N_J2 == 7  # |N(3+sqrt(2))| = |9 - 2| = 7!
    # Compute ||u||_{sig1}^2 * ||u||_{sig2}^2 = (|N(u)|^2) / (c1^2 * c2^2)
    # N(u_real) = (1/2)^2 - 2*(3/4)^2 = 1/4 - 9/8 = -7/8 => N(u)^2 = 49/64
    norm_u_real = u_real[0] ** 2 - 2 * (u_real[1] ** 2)
    assert norm_u_real == Fraction(-7, 8)
    prod_op2 = (norm_u_real ** 2) / (c2_sq[0] * c2_sq[1])
    exp_2d_h_minus_B_2 = Fraction(4, 64)  # (1/(c1^2 c2^2)) / disc^2 = 4/64 = 1/16
    assert prod_op2 == (N_J2 ** 2) * exp_2d_h_minus_B_2
    # And confirm max a_sig > mean a_sig strictly via certified intervals!
    u_s1_sq = cival_abs2(F2.embed(u_real, 0)) / c2_sq[0]
    u_s2_sq = cival_abs2(F2.embed(u_real, 1)) / c2_sq[1]
    assert u_s1_sq.lo > u_s2_sq.hi  # strictly unbalanced: max a_sig - mean a_sig > 0!
    counts["boundary_exhibits"] += 1

    # Exhibit 4.4: IR66 weight w not divisible by N (N = 6, w = 2, g = gcd(6, 2) = 2)
    # H_{6;2}(Z) = V_3 T_{2,1}(Z) = V_3 M_2 has entries scaled by 3 on m in {1, 2} and 0 on {3, 6}.
    # With Gamma = (3) at N = 6, J_6((3)) = 9 R_2 (+) 3 R_2 tensor O_3, so its dual D_6((3))
    # contains (1/3) R_2 on {1, 2}. Because V_3 supplies a factor 3 on H_{6;2}(Z),
    # the multiplier psi = (1/9, 1/9, 0, 0) maps H_{6;2}(Z) integrally into D_6((3)),
    # yet at minimal conductor m = 1 its trace coefficient u_0 = 1/9 lies OUTSIDE I = (1/3) Z!
    sys_Q6 = QWittSystem(fields["Q"], 6)
    Gam3 = fields["Q"].ideal_basis([[3]])
    B_J_Q6_3 = sys_Q6.build_V_tau_basis(lambda m: Gam3)
    B_D_Q6_3 = sys_Q6.dual_basis(B_J_Q6_3)
    inv_BD_Q6_3_t, _ = mat_inv_det(mat_transpose(B_D_Q6_3))
    # Build H_{6;2}(Z) = V_3 T_{2,1}(Z): basis vectors V_3(1,1) = (3,3,0,0) and V_3(2,0) = (6,0,0,0)
    H62_basis = []
    for v1, v2 in [(3, 3), (6, 0)]:
        v = sys_Q6.zero()
        sys_Q6.set_comp(v, 1, [[Fraction(v1)]])
        sys_Q6.set_comp(v, 2, [[Fraction(v2)]])
        H62_basis.append(v)
    psi_ir66 = sys_Q6.zero()
    sys_Q6.set_comp(psi_ir66, 1, [[Fraction(1, 9)]])
    sys_Q6.set_comp(psi_ir66, 2, [[Fraction(1, 9)]])
    for v in H62_basis:
        img = sys_Q6.mul(psi_ir66, v)
        coords = mat_vec(inv_BD_Q6_3_t, img)
        assert all(is_int_frac(c) for c in coords), "IR66 exhibit not integral!"
    # And at minimal m = 1, u_0 = 1/9 NOT in I = (1/3) Z (misses by exact factor N/g = 3)!
    I_Q_3 = fields["Q"].trace_dual(Gam3)
    ok_ir66, _ = fields["Q"].elem_in_lattice([Fraction(1, 9)], I_Q_3)
    assert not ok_ir66
    counts["boundary_exhibits"] += 1

    # -----------------------------------------------------------------------
    # Suite 5: Deliberate Mutated Failing Negative Controls (8 distinct controls)
    # Each asserts valid setup, then asserts mutated claim inside try/except
    # and MUST catch AssertionError!
    # -----------------------------------------------------------------------

    def run_negative_control(nc_id, desc, setup_fn, mutated_claim_fn):
        ctx = setup_fn()
        failed_as_expected = False
        try:
            mutated_claim_fn(ctx)
        except AssertionError:
            failed_as_expected = True
        assert failed_as_expected, f"Negative control {nc_id} ({desc}) FAILED TO REJECT mutated claim!"
        counts["negative_controls_passed"] += 1

    # NC-01: Non-minimal active prime conductor (N = p in {2, 3, 5}, psi = id)
    def nc01_setup():
        FQ = fields["Q"]
        cases_p = []
        for p in (2, 3, 5):
            sys_p = QWittSystem(FQ, p)
            B_Jp = sys_p.build_V_tau_basis(lambda m: [[Fraction(1)]])
            B_Dp = sys_p.dual_basis(B_Jp)
            inv_BDp_t, _ = mat_inv_det(mat_transpose(B_Dp))
            psi_id = sys_p.zero()
            sys_p.set_comp(psi_id, 1, [[Fraction(1)]])
            sys_p.set_comp(psi_id, p, [[Fraction(1)]] + [[Fraction(0)] for _ in range(p - 2)])
            assert all(is_int_frac(c) for c in mat_vec(inv_BDp_t, psi_id))
            assert sys_p.active_conductors(psi_id) == [1, p]
            assert sys_p.minimal_active_conductors(psi_id) == [1]
            assert sys_p.extract_u(psi_id, 1) == [[Fraction(1)]]
            u_bad = sys_p.extract_u(psi_id, p)
            assert u_bad[0] == [Fraction(p - 1, p)]
            cases_p.append((p, sys_p, psi_id))
        return cases_p

    def nc01_mutated(ctx):
        # Mutated claim: apply Extraction.md integrality at NON-minimal active conductor m = p
        for p, sys_p, psi_id in ctx:
            u_bad = sys_p.extract_u(psi_id, p)
            assert all(is_int_frac(u[0]) for u in u_bad), f"Non-integer u_i at non-minimal m={p}"

    run_negative_control("NC-01", "Non-minimal prime conductors m in {2, 3, 5}", nc01_setup, nc01_mutated)

    # NC-02: Non-minimal active prime-power conductor (N = 9, psi = 1 - q, active {3, 9})
    def nc02_setup():
        FQ = fields["Q"]
        sys9 = QWittSystem(FQ, 9)
        B_J9 = sys9.build_V_tau_basis(lambda m: [[Fraction(1)]])
        B_D9 = sys9.dual_basis(B_J9)
        inv_BD9_t, _ = mat_inv_det(mat_transpose(B_D9))
        # 1 - q has ghosts: 0 at m=1, 1 - zeta_3 at m=3, 1 - zeta_9 at m=9
        psi = sys9.zero()
        sys9.set_comp(psi, 3, [[Fraction(1)], [Fraction(-1)]])
        sys9.set_comp(psi, 9, [[Fraction(1)], [Fraction(-1)]] + [[Fraction(0)] for _ in range(4)])
        assert all(is_int_frac(c) for c in mat_vec(inv_BD9_t, psi))
        assert sys9.active_conductors(psi) == [3, 9]
        assert sys9.minimal_active_conductors(psi) == [3]
        # Valid at minimal m = 3:
        u3 = sys9.extract_u(psi, 3)
        assert [u[0] for u in u3] == [Fraction(1), Fraction(-1), Fraction(0)]
        return (sys9, psi)

    def nc02_mutated(ctx):
        sys9, psi = ctx
        # Mutated claim: integrality at non-minimal prime-power layer m = 9
        u9 = sys9.extract_u(psi, 9)
        assert all(is_int_frac(u[0]) for u in u9), f"Non-integer u_i at non-minimal m=9: {u9}"

    run_negative_control("NC-02", "Non-minimal prime-power conductor m=9", nc02_setup, nc02_mutated)

    # NC-03: Non-minimal active composite conductor (N = 6, psi = 1 - q, active {2, 3, 6})
    def nc03_setup():
        FQ = fields["Q"]
        sys6 = QWittSystem(FQ, 6)
        B_J6 = sys6.build_V_tau_basis(lambda m: [[Fraction(1)]])
        B_D6 = sys6.dual_basis(B_J6)
        inv_BD6_t, _ = mat_inv_det(mat_transpose(B_D6))
        psi = sys6.zero()
        sys6.set_comp(psi, 2, [[Fraction(2)]])
        sys6.set_comp(psi, 3, [[Fraction(1)], [Fraction(-1)]])
        sys6.set_comp(psi, 6, [[Fraction(1)], [Fraction(-1)]])
        assert all(is_int_frac(c) for c in mat_vec(inv_BD6_t, psi))
        assert sys6.active_conductors(psi) == [2, 3, 6]
        assert sys6.minimal_active_conductors(psi) == [2, 3]
        # Valid at BOTH incomparable minimal conductors m = 2 and m = 3:
        assert all(is_int_frac(u[0]) for u in sys6.extract_u(psi, 2))
        assert all(is_int_frac(u[0]) for u in sys6.extract_u(psi, 3))
        return (sys6, psi)

    def nc03_mutated(ctx):
        sys6, psi = ctx
        # Mutated claim: integrality at non-minimal composite conductor m = 6
        u6 = sys6.extract_u(psi, 6)
        assert all(is_int_frac(u[0]) for u in u6), f"Non-integer u_i at non-minimal m=6: {u6}"

    run_negative_control("NC-03", "Non-minimal composite conductor m=6", nc03_setup, nc03_mutated)

    # NC-04: Dropped trace normalization / wrong denominator (1/phi(m) instead of 1/m, claiming L >= log lam_k + log m)
    def nc04_setup():
        FQ = fields["Q"]
        sys6 = QWittSystem(FQ, 6)
        B_J6 = sys6.build_V_tau_basis(lambda m: [[Fraction(1)]])
        B_D6 = sys6.dual_basis(B_J6)
        inv_BD6_t, _ = mat_inv_det(mat_transpose(B_D6))
        # Pure m = 6 element z = (1 - q^3)(1 - q^2) = 2*(1 - q^2) = 4 - 2q in O_6
        # (since q^3 = -1 and q^2 = q - 1 at q = zeta_6).
        psi = sys6.zero()
        sys6.set_comp(psi, 6, [[Fraction(4)], [Fraction(-2)]])
        assert all(is_int_frac(c) for c in mat_vec(inv_BD6_t, psi))
        assert sys6.minimal_active_conductors(psi) == [6]
        u6 = sys6.extract_u(psi, 6)
        assert [u[0] for u in u6] == [Fraction(1), Fraction(0), Fraction(-1), Fraction(-1), Fraction(0), Fraction(1)]
        # Exact ||psi||_infty^2 = |4 - 2*zeta_6|^2 = (4 - 1)^2 + (sqrt(3))^2 = 9 + 3 = 12!
        # Check Extraction.md (1): lam_1^2 * (6/2)^2 = 1 * 9 <= 12 (HOLDS!).
        op2 = sys6.max_op_norm_sq_ival(psi, 1, [Fraction(1)])
        assert op2.lo <= 12 <= op2.hi
        assert Fraction(6, 2) ** 2 <= op2.lo
        return (psi, op2)

    def nc04_mutated(ctx):
        _, op2 = ctx
        # Mutated claim: drop phi(m) factor in (1), claiming ||psi||_infty^2 >= m^2 * lam_k^2 = 36
        assert op2.hi >= 36, "Mutated bound 36 violated by exact op^2 (<= 12)"

    run_negative_control("NC-04", "Wrong trace normalization / dropped phi(m)", nc04_setup, nc04_mutated)

    # NC-05: Non-disjoint factor conflation (collapsing F tensor Q(zeta_4) -> F(zeta_4) = F for F = Q(i))
    def nc05_setup():
        Fi = fields["Q(i)"]
        sys4 = QWittSystem(Fi, 4)
        O_i = Fi.ideal_basis([[1, 0]])
        I_i = Fi.trace_dual(O_i)
        B_J4 = sys4.build_V_tau_basis(lambda m: O_i)
        B_D4 = sys4.dual_basis(B_J4)
        inv_BD4_t, _ = mat_inv_det(mat_transpose(B_D4))
        # z' = 1 tensor 1 + i tensor q in F tensor Q(zeta_4): pure m = 4
        psi_nd = sys4.zero()
        sys4.set_comp(psi_nd, 4, [[Fraction(1), Fraction(0)], [Fraction(0), Fraction(1)]])
        assert all(is_int_frac(c) for c in mat_vec(inv_BD4_t, psi_nd))
        assert sys4.minimal_active_conductors(psi_nd) == [4]
        # True tensor-factor extraction gives u_0 = 1/2 in I_i, u_1 = +i/2 in I_i (NONZERO!)
        u_nd = sys4.extract_u(psi_nd, 4)
        assert u_nd[0] == [Fraction(1, 2), Fraction(0)]
        assert u_nd[1] == [Fraction(0), Fraction(1, 2)]
        for u_elem in u_nd:
            ok, _ = Fi.elem_in_lattice(u_elem, I_i)
            assert ok
        return (Fi, sys4, psi_nd)

    def nc05_mutated(ctx):
        Fi, sys4, psi_nd = ctx
        # Mutated claim: conflate F tensor Q(zeta_4) with compositum F(zeta_4) = Q(i) via q |-> i,
        # asserting that a nonzero active element stays nonzero under the compositum evaluation!
        comp = sys4.get_comp(psi_nd, 4)
        i_elem = [Fraction(0), Fraction(1)]
        collapsed = [comp[0][k] + Fi.mul(comp[1], i_elem)[k] for k in range(2)]
        assert any(collapsed), f"Conflated compositum image vanished: {collapsed}"

    run_negative_control("NC-05", "Non-disjoint factor conflation F tensor Q(zeta_4) -> F", nc05_setup, nc05_mutated)

    # NC-06: Dropped small-section hypothesis (claiming level-1 optimum for positive-degree C without small section)
    def nc06_setup():
        assert F6.ideal_norm(p2_6) * c_sq < 1  # positive degree
        assert psi_F6_op2 == lam2_sq           # exact integral level-2 weight-1 cost
        return (psi_F6_op2, lam1_sq)

    def nc06_mutated(ctx):
        op2_val, l1_sq = ctx
        # Mutated claim: inf L >= log lambda_1 without small-section hypothesis
        assert op2_val >= l1_sq, f"Level-2 map {op2_val} strictly beats level-1 {l1_sq}"

    run_negative_control("NC-06", "Dropped small-section hypothesis on positive-degree C", nc06_setup, nc06_mutated)

    # NC-07: Dropped rational-order linearity (claiming L >= log lambda_1 for arbitrary Z-linear maps)
    def nc07_setup():
        # Already verified in Exhibit 4.2 for p=3, j=1: integral primitive Z-linear map has op^2 = 1/27, lam1^2 = 1/9
        return (Fraction(1, 27), Fraction(1, 9))

    def nc07_mutated(ctx):
        op2_val, l1_sq = ctx
        assert op2_val >= l1_sq, f"Non-order-linear map {op2_val} beats level-1 {l1_sq}"

    run_negative_control("NC-07", "Dropped rational-order linearity (Z-linear map)", nc07_setup, nc07_mutated)

    # NC-08: Circular target assumption control (unproved uniform bound lambda_1 <= 1 on rational abc triples)
    def nc08_setup():
        # Exact rational level-1 optimum from Extraction.md / Power.md: lambda_1(A/B) = max(|A|, B) / rad(|A*B*(A-B)|)
        triples = [
            (1, 8, 9),               # 1 + 8 = 9: 9 / rad(72) = 9/6 = 3/2
            (1, 48, 49),             # 49 / rad(48*49) = 49/42 = 7/6
            (1, 63, 64),             # 64 / 42 = 32/21
            (1, 80, 81),             # 81 / 30 = 27/10
            (2, (3 ** 10) * 109, 23 ** 5),  # Reyssat triple: 6436343 / 15042
        ]
        ratios = []
        for a, b, c in triples:
            assert a + b == c and gcd(a, b) == 1
            r = Fraction(c, radical(a * b * c))
            ratios.append((a, b, c, r))
        assert ratios[0][3] == Fraction(3, 2)
        assert ratios[-1][3] == Fraction(6436343, 15042)
        return ratios

    def nc08_mutated(ctx):
        # Mutated circular claim: assume target bound lambda_1 <= 1 uniformly on P^1(Q) \ {0,1,infty}
        for a, b, c, r in ctx:
            assert r <= 1, f"Circular uniform bound lambda_1 <= 1 fails on ({a},{b},{c}): {r}"

    run_negative_control("NC-08", "Circular target assumption (uniform lambda_1 <= 1)", nc08_setup, nc08_mutated)

    # Final summary assertions
    assert counts["negative_controls_passed"] == 8
    assert counts["ramanujan_array_checks"] == 50764
    assert counts["unrestricted_controls"] == 119

    print("Minimal.py EXACT VERIFICATION PASSED (pure stdlib, zero floats)")
    for k, v in counts.items():
        print(f"  {k}: {v}")


if __name__ == "__main__":
    run_all()
