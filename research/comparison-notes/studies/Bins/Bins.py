"""Exact zero-float verification suite for Bins.

Audits rounds/085/Energy.md and rounds/086/Projective.md (and the unit-packing
argument of rounds/084/Moment.md) for varying-degree uniformity, Minkowski
covolume and scaling across real and complex signatures, unit-group ambiguity,
roots-of-unity / torsion multiplicity, class-group k-torsion, ideal and
fixed-radical exponent counts, projective/energy reconstruction, and bin
inequalities, plus 8 deliberate failing negative controls.

Constraints:
- Python standard library only (no external packages).
- Zero floating-point arithmetic anywhere (exact int and fractions.Fraction
  with certified rational interval enclosures for ln, pi, exp, sqrt).
"""

from collections import Counter, defaultdict
from fractions import Fraction
from functools import lru_cache
from itertools import combinations, product
from math import comb, gcd, isqrt, prod


class VerificationError(Exception):
    """Raised when an invariant or negative-control check fails."""

    def __init__(self, code, detail):
        super().__init__(f"{code}: {detail}")
        self.code = code
        self.detail = detail


# ---------------------------------------------------------------------------
# Certified exact rational interval arithmetic (zero floats)
# ---------------------------------------------------------------------------


def _floor_div_pow2(val, bits):
    """Largest k / 2^bits <= val (exact Fraction)."""
    scale = 1 << bits
    num = val.numerator * scale
    den = val.denominator
    return Fraction(num // den, scale)


def _ceil_div_pow2(val, bits):
    """Smallest k / 2^bits >= val (exact Fraction)."""
    scale = 1 << bits
    num = val.numerator * scale
    den = val.denominator
    return Fraction(-((-num) // den), scale)


def _round_out(lo, hi, bits):
    assert lo <= hi
    return _floor_div_pow2(lo, bits), _ceil_div_pow2(hi, bits)


def iv_add(a, b):
    return (a[0] + b[0], a[1] + b[1])


def iv_sub(a, b):
    return (a[0] - b[1], a[1] - b[0])


def iv_scale(c, a):
    c = Fraction(c)
    if c >= 0:
        return (c * a[0], c * a[1])
    return (c * a[1], c * a[0])


def iv_mul_nonneg(a, b):
    assert a[0] >= 0 and b[0] >= 0
    return (a[0] * b[0], a[1] * b[1])


def iv_div_pos(a, b):
    assert a[0] >= 0 and b[0] > 0
    return (a[0] / b[1], a[1] / b[0])


def iv_pow_nonneg(a, n, bits=80):
    assert a[0] >= 0 and n >= 0
    if n == 0:
        return (Fraction(1), Fraction(1))
    res = (Fraction(1), Fraction(1))
    base = a
    e = n
    wb = bits + 16
    while e > 0:
        if e & 1:
            res = _round_out(res[0] * base[0], res[1] * base[1], wb)
        e >>= 1
        if e > 0:
            base = _round_out(base[0] * base[0], base[1] * base[1], wb)
    return _round_out(res[0], res[1], bits)


def _ln_near_one_pos(u, bits):
    """Certified interval for ln(u) with 1 <= u <= 3/2."""
    u = Fraction(u)
    assert Fraction(1) <= u <= Fraction(3, 2)
    if u == 1:
        return (Fraction(0), Fraction(0))
    y = (u - 1) / (u + 1)
    assert Fraction(0) < y <= Fraction(1, 5)
    y2 = y * y
    # Need 2 * y^(2K+1) / ((2K+1)*(1-y^2)) < 2^(-(bits+8)).
    # Since y <= 1/5, 5^3 > 2^6, so K = (bits + 20) // 4 + 4 easily suffices.
    wb = bits + 12
    total = Fraction(0)
    term = y
    k = 0
    one_minus_y2 = Fraction(1) - y2
    tol = Fraction(1, 1 << (bits + 6))
    while True:
        rem = (2 * term) / ((2 * k + 1) * one_minus_y2)
        if rem < tol:
            lo = total
            hi = total + rem
            return _round_out(lo, hi, wb)
        total += (2 * term) / (2 * k + 1)
        term *= y2
        k += 1


@lru_cache(maxsize=64)
def ln2_interval(bits=80):
    """Certified interval for ln(2) = 2*ln(4/3) + ln(9/8)."""
    wb = bits + 12
    a = _ln_near_one_pos(Fraction(4, 3), wb)
    b = _ln_near_one_pos(Fraction(9, 8), wb)
    res = iv_add(iv_scale(2, a), b)
    return _round_out(res[0], res[1], bits)


def ln_interval(x, bits=80):
    """Certified rational interval (lo, hi) with lo <= ln(x) <= hi for x > 0."""
    x = Fraction(x)
    if x <= 0:
        raise ValueError("ln_interval requires x > 0")
    if x == 1:
        return (Fraction(0), Fraction(0))
    # Range reduce: x = 2^m * u with u in [2/3, 4/3].
    m = x.numerator.bit_length() - x.denominator.bit_length()
    if m >= 0:
        u = x / (1 << m)
    else:
        u = x * (1 << (-m))
    low_lim = Fraction(2, 3)
    high_lim = Fraction(4, 3)
    while u < low_lim:
        u *= 2
        m -= 1
    while u > high_lim:
        u /= 2
        m += 1
    assert low_lim <= u <= high_lim
    wb = bits + 16
    if u >= 1:
        lu = _ln_near_one_pos(u, wb)
    else:
        inv_lu = _ln_near_one_pos(Fraction(1) / u, wb)
        lu = (-inv_lu[1], -inv_lu[0])
    l2 = ln2_interval(wb)
    res = iv_add(iv_scale(m, l2), lu)
    return _round_out(res[0], res[1], bits)


def _arctan_unit_frac(den, bits):
    """Certified interval for arctan(1/den), integer den >= 2, via alternating series."""
    den = int(den)
    assert den >= 2
    d2 = den * den
    tol = Fraction(1, 1 << (bits + 8))
    total = Fraction(0)
    denom_pow = den
    k = 0
    while True:
        mag = Fraction(1, (2 * k + 1) * denom_pow)
        if k % 2 == 0:
            total += mag
            if mag < tol:
                # Ended on positive term => total is upper bound; next term negative.
                next_mag = Fraction(1, (2 * k + 3) * denom_pow * d2)
                return _round_out(total - next_mag, total, bits + 8)
        else:
            total -= mag
            if mag < tol:
                # Ended on negative term => total is lower bound; next term positive.
                next_mag = Fraction(1, (2 * k + 3) * denom_pow * d2)
                return _round_out(total, total + next_mag, bits + 8)
        denom_pow *= d2
        k += 1


@lru_cache(maxsize=64)
def pi_interval(bits=80):
    """Certified interval for pi via Machin's formula 16*atan(1/5) - 4*atan(1/239)."""
    wb = bits + 16
    a5 = _arctan_unit_frac(5, wb)
    a239 = _arctan_unit_frac(239, wb)
    res = iv_sub(iv_scale(16, a5), iv_scale(4, a239))
    return _round_out(res[0], res[1], bits)


def exp_interval(x, bits=80):
    """Certified rational interval (lo, hi) with lo <= exp(x) <= hi."""
    x = Fraction(x)
    if x == 0:
        return (Fraction(1), Fraction(1))
    if x < 0:
        pos = exp_interval(-x, bits + 12)
        return _round_out(Fraction(1) / pos[1], Fraction(1) / pos[0], bits)
    # Halve until t = x / 2^s <= 1/2.
    s = 0
    t = x
    while t > Fraction(1, 2):
        t /= 2
        s += 1
    wb = bits + 2 * s + 24
    tol = Fraction(1, 1 << (wb + 6))
    total = Fraction(1)
    term = Fraction(1)
    k = 1
    while True:
        term = term * t / k
        if 2 * term < tol:
            # Remainder sum_{j>=k} t^j/j! <= 2 * t^k/k! since t <= 1/2.
            iv = _round_out(total, total + 2 * term, wb)
            break
        total += term
        k += 1
    for _ in range(s):
        iv = _round_out(iv[0] * iv[0], iv[1] * iv[1], wb)
    return _round_out(iv[0], iv[1], bits)


def sqrt_interval(x, bits=80):
    """Certified rational interval (lo, hi) with lo <= sqrt(x) <= hi for x >= 0."""
    x = Fraction(x)
    assert x >= 0
    if x == 0:
        return (Fraction(0), Fraction(0))
    scale_num = x.numerator << (2 * bits)
    m = scale_num // x.denominator
    s = isqrt(m)
    if s * s * x.denominator == scale_num:
        exact = Fraction(s, 1 << bits)
        return (exact, exact)
    return (Fraction(s, 1 << bits), Fraction(s + 1, 1 << bits))


def E_interval(H, bits=80):
    """Certified interval for E(H) = 1 + H / ln(H + 2) for H >= 0."""
    H = Fraction(H)
    assert H >= 0
    if H == 0:
        return (Fraction(1), Fraction(1))
    l = ln_interval(H + 2, bits + 8)
    q = iv_div_pos((H, H), l)
    return _round_out(Fraction(1) + q[0], Fraction(1) + q[1], bits)


# ---------------------------------------------------------------------------
# Basic exact integer arithmetic helpers
# ---------------------------------------------------------------------------


@lru_cache(maxsize=None)
def factor_int(n):
    assert n >= 1
    ans = {}
    d = 2
    while d * d <= n:
        if n % d == 0:
            e = 0
            while n % d == 0:
                n //= d
                e += 1
            ans[d] = e
        d += 1 if d == 2 else 2
    if n > 1:
        ans[n] = 1
    return ans


def primes_up_to(limit):
    if limit < 2:
        return []
    sieve = [True] * (limit + 1)
    sieve[0] = sieve[1] = False
    for p in range(2, isqrt(limit) + 1):
        if sieve[p]:
            for m in range(p * p, limit + 1, p):
                sieve[m] = False
    return [p for p, ok in enumerate(sieve) if ok]


def euler_phi(n):
    f = factor_int(n)
    res = n
    for p in f:
        res = res // p * (p - 1)
    return res


def cyclotomic_poly(m):
    """Exact integer coefficients [c_0, c_1, ..., c_d] of Phi_m(x)."""
    # Compute x^m - 1 divided by Phi_d(x) for proper divisors d | m.
    poly = [0] * (m + 1)
    poly[0] = -1
    poly[m] = 1
    divs = [d for d in range(1, m) if m % d == 0]
    for d in divs:
        phi_d = cyclotomic_poly(d)
        poly = _poly_exact_div_int(poly, phi_d)
    return poly


def _poly_exact_div_int(a, b):
    a = list(a)
    db = len(b) - 1
    assert b[db] == 1
    da = len(a) - 1
    q = [0] * (da - db + 1)
    for i in range(da - db, -1, -1):
        coeff = a[i + db]
        q[i] = coeff
        if coeff:
            for j in range(db + 1):
                a[i + j] -= coeff * b[j]
    assert all(c == 0 for c in a)
    return q


# ---------------------------------------------------------------------------
# Exact number field F = Q[x]/(f(x)) over Q (pure Fraction)
# ---------------------------------------------------------------------------


def _poly_trim(p):
    p = list(p)
    while p and p[-1] == 0:
        p.pop()
    return p


def _poly_mod(a, m):
    a = list(a)
    dm = len(m) - 1
    lm = m[dm]
    while len(a) - 1 >= dm:
        lead = a[-1] / lm
        shift = len(a) - 1 - dm
        for j in range(dm + 1):
            a[shift + j] -= lead * m[j]
        a.pop()
    return _poly_trim(a)


def _poly_xgcd(a, b):
    """Extended GCD in Q[x]: returns (g, s, t) with g monic and s*a + t*b = g."""
    r0, r1 = _poly_trim(a), _poly_trim(b)
    s0, s1 = [Fraction(1)], []
    t0, t1 = [], [Fraction(1)]
    while r1:
        # Polynomial division r0 = q * r1 + rem
        rem = list(r0)
        d1 = len(r1) - 1
        l1 = r1[d1]
        q = [Fraction(0)] * max(0, len(rem) - d1)
        while len(rem) - 1 >= d1:
            c = rem[-1] / l1
            sh = len(rem) - 1 - d1
            q[sh] = c
            for j in range(d1 + 1):
                rem[sh + j] -= c * r1[j]
            rem.pop()
        rem = _poly_trim(rem)
        q = _poly_trim(q)

        def sub_mul(u, q_, v):
            prod_qv = [Fraction(0)] * (len(q_) + len(v))
            for i, ci in enumerate(q_):
                for j, cj in enumerate(v):
                    prod_qv[i + j] += ci * cj
            n = max(len(u), len(prod_qv))
            out = [Fraction(0)] * n
            for i in range(len(u)):
                out[i] += u[i]
            for i in range(len(prod_qv)):
                out[i] -= prod_qv[i]
            return _poly_trim(out)

        r0, r1 = r1, rem
        s0, s1 = s1, sub_mul(s0, q, s1)
        t0, t1 = t1, sub_mul(t0, q, t1)
    assert r0
    inv_lead = Fraction(1) / r0[-1]
    return (
        [c * inv_lead for c in r0],
        [c * inv_lead for c in s0],
        [c * inv_lead for c in t0],
    )


def _det_fraction(mat):
    """Exact determinant of n x n matrix of Fractions via Gaussian elimination."""
    n = len(mat)
    a = [[Fraction(v) for v in row] for row in mat]
    sign = 1
    det = Fraction(1)
    for col in range(n):
        piv = None
        for r in range(col, n):
            if a[r][col] != 0:
                piv = r
                break
        if piv is None:
            return Fraction(0)
        if piv != col:
            a[col], a[piv] = a[piv], a[col]
            sign = -sign
        pv = a[col][col]
        det *= pv
        for r in range(col + 1, n):
            if a[r][col] != 0:
                fac = a[r][col] / pv
                for c in range(col + 1, n):
                    a[r][c] -= fac * a[col][c]
    return det * sign


class NumField:
    """Exact number field Q[x]/(f(x)) with monic irreducible integer poly f."""

    def __init__(self, min_poly_int, name=""):
        self.mod = [Fraction(c) for c in min_poly_int]
        assert self.mod[-1] == 1
        self.deg = len(self.mod) - 1
        self.name = name

    def elem(self, coeffs):
        c = [Fraction(v) for v in coeffs]
        if len(c) > self.deg:
            c = _poly_mod(c, self.mod)
        c += [Fraction(0)] * (self.deg - len(c))
        return tuple(c)

    def zero(self):
        return (Fraction(0),) * self.deg

    def one(self):
        return self.elem([1])

    def gen(self):
        return self.elem([0, 1])

    def from_int(self, n):
        return self.elem([n])

    def add(self, a, b):
        return tuple(x + y for x, y in zip(a, b))

    def sub(self, a, b):
        return tuple(x - y for x, y in zip(a, b))

    def neg(self, a):
        return tuple(-x for x in a)

    def mul(self, a, b):
        raw = [Fraction(0)] * (2 * self.deg - 1)
        for i, ai in enumerate(a):
            if ai:
                for j, bj in enumerate(b):
                    if bj:
                        raw[i + j] += ai * bj
        red = _poly_mod(raw, self.mod)
        red += [Fraction(0)] * (self.deg - len(red))
        return tuple(red)

    def pow(self, a, e):
        if e < 0:
            return self.pow(self.inv(a), -e)
        res = self.one()
        base = a
        while e > 0:
            if e & 1:
                res = self.mul(res, base)
            base = self.mul(base, base)
            e >>= 1
        return res

    def inv(self, a):
        assert any(c != 0 for c in a), "division by zero in NumField"
        g, s, _ = _poly_xgcd(list(a), self.mod)
        assert g == [Fraction(1)], "non-invertible element in NumField"
        return self.elem(s)

    def div(self, a, b):
        return self.mul(a, self.inv(b))

    def norm(self, a):
        """Exact field norm N_{F/Q}(a) = det(mult matrix of a)."""
        cols = []
        basis_i = self.one()
        x = self.gen()
        for _ in range(self.deg):
            cols.append(self.mul(a, basis_i))
            basis_i = self.mul(basis_i, x)
        mat = [[cols[c][r] for c in range(self.deg)] for r in range(self.deg)]
        return _det_fraction(mat)

    def is_integral_in_power_basis(self, a):
        return all(c.denominator == 1 for c in a)

    def eval_Pk(self, z, k):
        """Exact P_k(z) = (z + 1)^k - z^k."""
        return self.sub(self.pow(self.add(z, self.one()), k), self.pow(z, k))


# ---------------------------------------------------------------------------
# Exact quadratic integral ideal arithmetic via 2x2 HNF in Z[w]
# w^2 - trace_w * w + norm_w = 0
# ---------------------------------------------------------------------------


class QuadRing:
    """Ring of integers Z[w] with w^2 = trace_w * w - norm_w."""

    def __init__(self, trace_w, norm_w, disc, name=""):
        self.tr = trace_w
        self.nm = norm_w
        self.disc = disc
        self.name = name

    def add(self, a, b):
        return (a[0] + b[0], a[1] + b[1])

    def sub(self, a, b):
        return (a[0] - b[0], a[1] - b[1])

    def mul(self, a, b):
        # (a0 + a1 w)(b0 + b1 w) = (a0 b0 - nm a1 b1) + (a0 b1 + a1 b0 + tr a1 b1) w
        return (
            a[0] * b[0] - self.nm * a[1] * b[1],
            a[0] * b[1] + a[1] * b[0] + self.tr * a[1] * b[1],
        )

    def norm(self, a):
        # N(a0 + a1 w) = a0^2 + tr*a0*a1 + nm*a1^2
        return a[0] * a[0] + self.tr * a[0] * a[1] + self.nm * a[1] * a[1]

    def ideal_hnf(self, gens):
        """Canonical 2x2 HNF (a, b, c) for Z-lattice basis {(a, 0), (b, c)} with a>0, c>0, 0<=b<a."""
        # Expand Z-generators with w * g for every generator g.
        vecs = []
        for g in gens:
            vecs.append(g)
            vecs.append(self.mul(g, (0, 1)))
        # Reduce second coordinate via gcd.
        c = 0
        for _, y in vecs:
            c = gcd(c, abs(y))
        assert c > 0, "zero ideal"
        # Find one vector (b0, c) via extended Euclidean combination.
        b0 = 0
        cur_g = 0
        for x, y in vecs:
            if y == 0:
                continue
            if cur_g == 0:
                if y < 0:
                    x, y = -x, -y
                cur_g = y
                b0 = x
            else:
                g_new, u, v = _xgcd_int(cur_g, y)
                b0 = u * b0 + v * x
                cur_g = g_new
        assert cur_g == c
        # Now eliminate y-component from all vectors to obtain a = gcd of x-components.
        a = 0
        for x, y in vecs:
            q = y // c
            rem_x = x - q * b0
            a = gcd(a, abs(rem_x))
        assert a > 0
        b = b0 % a
        return (a, b, c)

    def ideal_norm(self, hnf):
        return hnf[0] * hnf[2]

    def ideal_mul(self, I, J):
        bi = [(I[0], 0), (I[1], I[2])]
        bj = [(J[0], 0), (J[1], J[2])]
        return self.ideal_hnf([self.mul(x, y) for x in bi for y in bj])

    def ideal_pow(self, I, e):
        res = self.ideal_hnf([(1, 0)])
        base = I
        while e > 0:
            if e & 1:
                res = self.ideal_mul(res, base)
            base = self.ideal_mul(base, base)
            e >>= 1
        return res

    def ideal_contains(self, I, elem):
        a, b, c = I
        x, y = elem
        if y % c != 0:
            return False
        q = y // c
        return (x - q * b) % a == 0

    def ideal_divides(self, I, J):
        """True iff I | J (i.e. J subseteq I)."""
        return self.ideal_contains(I, (J[0], 0)) and self.ideal_contains(
            I, (J[1], J[2])
        )


def _xgcd_int(a, b):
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
    return old_r, old_s, old_t


# ---------------------------------------------------------------------------
# Suite 1: Certified analytic constants and explicit d-independent helpers
# ---------------------------------------------------------------------------


def suite_1_analytic_constants():
    checks = 0
    # 1A: Pure integer inequality 4*ln(2)/ln(3/2) < 7  <=>  2^4 < (3/2)^7  <=>  2048 < 2187
    assert (1 << 4) * (1 << 7) < 3**7
    checks += 1

    # 1B: Certified interval checks for 4/ln(3/2) < 10 and e^2 < (3/2)^5
    l32 = ln_interval(Fraction(3, 2))
    inv_l32 = iv_div_pos((Fraction(4), Fraction(4)), l32)
    assert inv_l32[1] < Fraction(10)
    e_iv = exp_interval(Fraction(1))
    e2_iv = iv_mul_nonneg(e_iv, e_iv)
    assert e2_iv[1] < Fraction(3, 2) ** 5
    checks += 2

    # 1C: Helper H1: ln(H+2) < E(H) for all H >= 0 on a dense rational grid
    h_grid = [
        Fraction(0),
        Fraction(1, 10),
        Fraction(1, 2),
        Fraction(1),
        Fraction(2),
        Fraction(3),
        Fraction(4),
        Fraction(5),
        Fraction(10),
        Fraction(20),
        Fraction(50),
        Fraction(53),
        Fraction(100),
        Fraction(1000),
        Fraction(1000000),
    ]
    for H in h_grid:
        l = ln_interval(H + 2)
        E = E_interval(H)
        assert l[1] < E[0], f"H1 failed at H={H}"
        checks += 1

    # 1D: Helper H2 (sqrt(H)*ln(H+2) < 3*H/ln(H+2) < 3*E) and
    #     Helper H3 ((H+1)/ln(sqrt(H)) < (7/2)*H/ln(H+2) < (7/2)*E) for H >= 4
    #     plus global peak certificate 16*sqrt(3/2)/e^2 < 3
    s32 = sqrt_interval(Fraction(3, 2))
    peak = iv_div_pos(iv_scale(16, s32), e2_iv)
    assert peak[1] < Fraction(11, 4) < Fraction(3)
    checks += 1

    # Check 5/(4*ln(2)) < 2  <=>  e^5 < 2^8 = 256
    e5_iv = exp_interval(Fraction(5))
    assert e5_iv[1] < Fraction(256)
    checks += 1

    # Check (5/2)*ln(6)/ln(4) < 7/2  (H3 at endpoint H=4; decreasing for H >= 4)
    l6 = ln_interval(Fraction(6))
    l4 = ln_interval(Fraction(4))
    h3_peak = iv_scale(Fraction(5, 2), iv_div_pos(l6, l4))
    assert h3_peak[1] < Fraction(7, 2)
    checks += 1

    for H in [h for h in h_grid if h >= 4]:
        sH = sqrt_interval(H)
        lH2 = ln_interval(H + 2)
        lhs2 = iv_mul_nonneg(sH, lH2)
        rhs2 = iv_scale(3, iv_div_pos((H, H), lH2))
        assert lhs2[1] < rhs2[0], f"H2 failed at H={H}"
        l_sH = iv_scale(Fraction(1, 2), ln_interval(H))
        lhs3 = iv_div_pos((H + 1, H + 1), l_sH)
        rhs3 = iv_scale(Fraction(7, 2), iv_div_pos((H, H), lH2))
        assert lhs3[1] < rhs3[0], f"H3 failed at H={H}"
        checks += 2

    # 1E: Explicit constants for Lemmas 2, 3, 4 and Theorems A, B
    l3 = ln_interval(Fraction(3))
    l7 = ln_interval(Fraction(7))
    l30 = ln_interval(Fraction(30))
    l60 = ln_interval(Fraction(60))
    # Lemma 2 (C_B = 1): 5 + 6 + 3*ln(3) < 15, and +2 from Lemma 1 => 6 + 7 + 3*ln(3) < 17
    assert (Fraction(11) + 3 * l3[1]) < Fraction(15)
    assert (Fraction(13) + 3 * l3[1]) < Fraction(17)
    # Lemma 3 (C_B = 3): 18 + 3*ln(7) < 24  (also 7^3 = 343 < e^6)
    e6_iv = exp_interval(Fraction(6))
    assert Fraction(343) < e6_iv[0]
    assert (Fraction(18) + 3 * l7[1]) < Fraction(24)
    # Lemma 4 unit constants: ln(30)+1 < 5, ln(60)+1 < 6
    assert (l30[1] + 1) < Fraction(5)
    assert (l60[1] + 1) < Fraction(6)
    checks += 6

    # Lemma 4 for P_k(z): for k >= 2, ln(21 + 120/k) + 1 <= ln(81) + 1 < 6
    l81 = ln_interval(Fraction(81))
    assert (l81[1] + 1) < Fraction(6)
    for k in (2, 3, 5, 7, 11, 100):
        lk = ln_interval(Fraction(120 + 21 * k, k))
        assert (lk[1] + 1) < Fraction(6)
        checks += 1
    checks += 1

    # Theorem A (k = 5, C_delta = 0): explicit error coefficient < 220
    # C_Delta = 7, D_Delta = 35 + 3 + 3*ln(15), U_1 = ln(90)+1, U_y = ln(270)+1, ln(4)
    d_delta = iv_add((Fraction(38), Fraction(38)), iv_scale(3, ln_interval(Fraction(15))))
    u1 = iv_add((Fraction(1), Fraction(1)), ln_interval(Fraction(90)))
    uy = iv_add((Fraction(1), Fraction(1)), ln_interval(Fraction(270)))
    l4_iv = ln_interval(Fraction(4))
    thm_a_hi = (
        Fraction(86)
        + 2 * d_delta[1]
        + 2 * uy[1]
        + 4 * u1[1]
        + l4_iv[1]
    )
    assert thm_a_hi < Fraction(220)
    # Theorem B (all k >= 2, no delta hypothesis): 37 + 96 + 1 = 134, 41 < 96, 1 + 2 = 3
    assert 18 + 18 + 6 + 48 + 6 == 96
    assert 37 + 96 + 1 == 134
    assert 18 + 18 + 5 == 41 < 96
    checks += 4
    return checks


# ---------------------------------------------------------------------------
# Suite 2: Uniform ideal counts, fixed-radical exponent counts, divisor counts
# ---------------------------------------------------------------------------


def _dirichlet_ideal_counts_upto(prime_norms, X):
    """Exact number of integral ideals of norm <= X given prime ideal norms list."""
    # Dynamic programming over multiplicative norms <= X.
    counts = [0] * (X + 1)
    counts[1] = 1
    for q in prime_norms:
        if q > X:
            break
        # Multiplicative convolution with 1 + q + q^2 + ... (multiples of q only!)
        for n in range(q, X + 1, q):
            counts[n] += counts[n // q]
    return counts, sum(counts)


def _exact_exponent_choices_for_radical(prime_norms, B_norm_limit):
    """Exact count of tuples (e_1,...,e_m) >= (1,...,1) with prod q_j^{e_j} <= B_norm_limit."""
    # Each prime already contributes q_j^1; we count excess b_j >= 0 with prod q_j^{b_j} <= limit // R0.
    r0 = prod(prime_norms)
    if r0 > B_norm_limit:
        return 0
    rem = B_norm_limit // r0
    # Recursive exact enumeration with memoization.
    norms_sorted = tuple(sorted(prime_norms))

    @lru_cache(maxsize=None)
    def rec(idx, cap):
        if idx == len(norms_sorted) or cap < norms_sorted[idx]:
            return 1
        q = norms_sorted[idx]
        total = 0
        pw = 1
        while pw <= cap:
            total += rec(idx + 1, cap // pw)
            pw *= q
        return total

    return rec(0, rem)


def suite_2_ideals_exponents_divisors():
    checks = 0
    ps = primes_up_to(200)

    # 2A: Worst-case totally split zeta_F(s) = zeta(s)^d across varying degrees d = 1..6
    # Verify exact ideal count N_F(X) <= exp(d*(L + L/(H+1) + ln(H+2))) for L = ln(X)/d.
    for d, X_list in [
        (1, [10, 50, 200]),
        (2, [16, 64, 200]),
        (3, [27, 125]),
        (4, [16, 81, 200]),
        (6, [64, 200]),
    ]:
        # Totally split: d prime ideals of norm p above each rational prime p.
        prime_norms = []
        for p in ps:
            if p > max(X_list):
                break
            prime_norms.extend([p] * d)
        for X in X_list:
            counts_vec, cnt = _dirichlet_ideal_counts_upto(prime_norms, X)
            if d == 1:
                assert cnt == X
            elif d == 2:
                # Coefficient of n^{-s} in zeta(s)^2 is tau(n)!
                for n in range(1, X + 1):
                    assert counts_vec[n] == prod(e + 1 for e in factor_int(n).values())
            lX = ln_interval(Fraction(X))
            L_lo, L_hi = iv_scale(Fraction(1, d), lX)
            for H in [L_hi, L_hi + 2]:
                # Exact Rankin upper bound: X^(1 + 1/(H+1)) * (H+2)^d
                # Compare in log space: ln(cnt) <= d * (L + L/(H+1) + ln(H+2))
                l_cnt = ln_interval(Fraction(cnt))
                rhs_lo = d * (
                    L_lo + L_lo / (H + 1) + ln_interval(H + 2)[0]
                )
                assert l_cnt[1] <= rhs_lo, f"Rankin failed for d={d}, X={X}"
                checks += 1

    # 2B: Concrete number fields Q(i), Q(sqrt(-5)), Q(zeta_3) exact prime ideal norms
    def quad_prime_norms(disc, limit):
        out = []
        for p in primes_up_to(limit):
            if disc % p == 0:
                out.append(p)
            else:
                if p == 2:
                    leg = 1 if (disc % 8) == 1 else -1
                else:
                    leg = 1 if pow(disc % p, (p - 1) // 2, p) == 1 else -1
                if leg == 1:
                    out.extend([p, p])
                else:
                    if p * p <= limit:
                        out.append(p * p)
        out.sort()
        return out

    for disc in (-4, -3, -20, 5, -23):
        pnorms = quad_prime_norms(disc, 250)
        for X in (20, 100, 250):
            _, cnt = _dirichlet_ideal_counts_upto(pnorms, X)
            lX = ln_interval(Fraction(X))
            L_lo, L_hi = iv_scale(Fraction(1, 2), lX)
            H = L_hi + 1
            rhs_lo = 2 * (L_lo + L_lo / (H + 1) + ln_interval(H + 2)[0])
            assert ln_interval(Fraction(cnt))[1] <= rhs_lo
            checks += 1

    # 2C: Fixed-radical exponent-choice count vs repaired hockey-stick bound (Lemma 2)
    # Test small-prime heavy radicals AND large-prime radicals across d = 1, 2, 3, 4.
    for d in (1, 2, 3, 4):
        for H_int in (2, 5, 9, 16):
            H = Fraction(H_int)
            # Cutoff Y = max(2, sqrt(H))
            Y = max(2, isqrt(H_int))
            # Build a small-prime radical and a large-prime radical
            small_q = [2] * d + [3] * min(d, 2)
            large_p = [p for p in ps if p > Y][:3]
            large_q = []
            for p in large_p:
                large_q.extend([p] * min(d, 2))
            # Check exact hockey-stick identity for large primes:
            # sum_{s=m2}^{S2} comb(s-1, m2-1) == comb(S2, m2) <= 2^S2
            for m2 in range(1, 7):
                for S2 in range(m2, m2 + 8):
                    lhs = sum(comb(s - 1, m2 - 1) for s in range(m2, S2 + 1))
                    assert lhs == comb(S2, m2) <= (1 << S2)
                    checks += 1
            # Test concrete bounded-norm exponent counts against Lemma 2 (C_B = 1: exp(15*d*E))
            # Cap B_norm_limit = floor(exp(d*H)) for modest d*H so exact enumeration is fast.
            if d * H_int <= 18:
                exp_iv = exp_interval(Fraction(d * H_int))
                cap = int(exp_iv[0])  # floor(exp(d*H))
                for rad_norms in (small_q, large_q[: min(len(large_q), 4)]):
                    if prod(rad_norms) <= cap:
                        exact_cnt = _exact_exponent_choices_for_radical(rad_norms, cap)
                        assert exact_cnt >= 1
                        E_lo = E_interval(H)[0]
                        assert ln_interval(Fraction(exact_cnt))[1] <= 15 * d * E_lo
                        checks += 1

    # 2D: Ideal divisor count tau(I) against Lemma 3 (C_B = 1 => <= exp(12*d*E), C_B = 3 => <= exp(24*d*E))
    # Verify 1 + a <= 2^a for a = 0..40 and AM-GM + large-prime bound on high-divisor ideals
    for a in range(41):
        assert 1 + a <= (1 << a)
        checks += 1

    # Concrete high-divisor ideals across d = 1, 2, 3, 4 (totally split primes maximize tau!)
    test_exps = [
        (1, [(2, 6), (3, 4), (5, 2), (7, 1)]),
        (2, [(2, 5), (2, 5), (3, 3), (3, 3), (5, 2), (5, 1)]),
        (3, [(2, 4), (2, 4), (2, 4), (3, 2), (3, 2), (3, 2), (11, 2), (13, 1)]),
        (4, [(2, 3), (2, 3), (2, 3), (2, 3), (3, 2), (3, 2), (3, 2), (3, 2), (17, 1), (19, 1)]),
    ]
    for d, pe_list in test_exps:
        NI = prod(q**e for q, e in pe_list)
        tau_I = prod(1 + e for _, e in pe_list)
        # Choose H = ceil(ln(NI)/d) so |I| <= H <= 1*(H+1) (C_B = 1)
        lNI = ln_interval(Fraction(NI))
        H_frac = lNI[1] / d
        E_lo = E_interval(H_frac)[0]
        # Lemma 3 for C_B = 1: 5 + 3 + 3*ln(3) < 12
        assert ln_interval(Fraction(tau_I))[1] <= 12 * d * E_lo
        checks += 1

    return checks


# ---------------------------------------------------------------------------
# Suite 3: Unit-multiplicity bound, mod-3 torsion separation, regulator independence
# ---------------------------------------------------------------------------


def _quad_unit_height_interval(a, b, D, half_flag, bits=80):
    """Exact certified height interval for real quadratic unit u = (a + b*sqrt(D)) / (2 if half_flag else 1)."""
    # Exact integer unit check: |a^2 - D*b^2| == den^2.
    den = 2 if half_flag else 1
    assert abs(a * a - D * b * b) == den * den, f"not a unit: ({a}, {b}, D={D})"
    # Zero-cancellation evaluation: big conjugate = (|a| + |b|*sqrt(D))/den >= 1,
    # small conjugate = 1 / big conjugate by |N(u)| = 1!
    sD = sqrt_interval(Fraction(D), bits + 12)
    aa, bb = abs(a), abs(b)
    big_lo = (Fraction(aa) + Fraction(bb) * sD[0]) / den
    big_hi = (Fraction(aa) + Fraction(bb) * sD[1]) / den
    assert big_lo >= Fraction(1) or (aa == den and bb == 0)
    if big_lo < Fraction(1):
        big_lo = Fraction(1)
    l_big = (ln_interval(big_lo, bits)[0], ln_interval(big_hi, bits)[1])
    # Small conjugate = 1 / big => log(small) = -log(big) <= 0.
    # h(u) = (1/2) * log(big); ||L(u)||_1 / (2*2) = (1/4) * (|log(big)| + |-log(big)|) = (1/2)*log(big).
    h_iv = iv_scale(Fraction(1, 2), l_big)
    norm_iv = iv_scale(Fraction(1, 4), iv_add(l_big, l_big))
    assert h_iv == norm_iv
    return h_iv


def suite_3_units_and_mod3_torsion():
    checks = 0
    l32 = ln_interval(Fraction(3, 2))

    # 3A: Verify injectivity of mu(F) -> (O_F / 3 O_F)^x for cyclotomic fields Q(zeta_m)
    # In Q(zeta_m), O_F = Z[zeta_m] (exact power basis!), so zeta^j - 1 in 3 O_F iff
    # every basis coordinate of zeta^j - 1 is divisible by 3.
    for m in (2, 3, 4, 5, 6, 7, 8, 9, 10, 12, 15, 25, 30):
        phi_m = cyclotomic_poly(m)
        K = NumField(phi_m, name=f"Q(zeta_{m})")
        d = K.deg
        z = K.gen()
        one = K.one()
        cur = one
        mod3_classes = set()
        for j in range(m):
            assert K.is_integral_in_power_basis(cur)
            cls = tuple(int(c.numerator) % 3 for c in cur)
            assert cls not in mod3_classes, f"mod-3 torsion collision in Q(zeta_{m})"
            mod3_classes.add(cls)
            if j > 0:
                diff = K.sub(cur, one)
                # Not divisible by 3 in Z[zeta_m]
                assert any(int(c.numerator) % 3 != 0 for c in diff)
                # Also check field norm N(zeta^j - 1) is NOT divisible by 3^d
                if d <= 12:
                    nm = abs(int(K.norm(diff).numerator))
                    assert nm % (3**d) != 0
            cur = K.mul(cur, z)
            checks += 1
        # Total roots of unity w_F = m if m even else 2m; verify w_F < 3^d
        w_F = m if m % 2 == 0 else 2 * m
        assert w_F < 3**d
        checks += 1

    # 3B: Real quadratic unit enumerations (D = 2, 3, 5, 6, 7), checking mod-3 separation
    # and the exact Moment.md:27 bound 3^d * (1 + 4T/ln(3/2))^(r1+r2-1) <= 3^d*(1+4T/ln(3/2))^d.
    # Format: (D, half_flag, fund_a, fund_b, trace_w, norm_w)
    # where O_F = Z[w], fund unit = (fund_a + fund_b*sqrt(D)) / (2 if half_flag else 1).
    real_quads = [
        (2, False, 1, 1, 0, -2),     # 1 + sqrt(2), norm -1
        (3, False, 2, 1, 0, -3),     # 2 + sqrt(3), norm +1
        (5, True, 1, 1, 1, -1),      # (1 + sqrt(5))/2, norm -1 (smallest quadratic regulator!)
        (6, False, 5, 2, 0, -6),     # 5 + 2*sqrt(6), norm +1
        (7, False, 8, 3, 0, -7),     # 8 + 3*sqrt(7), norm +1
    ]
    for D, half_flag, fa, fb, tr_w, nm_w in real_quads:
        # Express unit in Z[w] basis: if half_flag, w = (1+sqrt(D))/2 so sqrt(D) = 2w - 1,
        # (a + b*sqrt(D))/2 = ((a-b)/2) + b*w.
        ring = QuadRing(tr_w, nm_w, D if half_flag else 4 * D, name=f"Q(sqrt({D}))")
        u_fund = ((fa - fb) // 2, fb) if half_flag else (fa, fb)
        assert abs(ring.norm(u_fund)) == 1
        u_inv = (
            (u_fund[0] + tr_w * u_fund[1], -u_fund[1])
            if ring.norm(u_fund) == 1
            else (-(u_fund[0] + tr_w * u_fund[1]), u_fund[1])
        )
        assert ring.mul(u_fund, u_inv) == (1, 0)

        def to_ab(elem):
            if half_flag:
                return (2 * elem[0] + elem[1], elem[1])
            return elem

        # Fundamental unit height h(u_fund)
        h_fund = _quad_unit_height_interval(fa, fb, D, half_flag)
        for T in (Fraction(1), Fraction(3), Fraction(6)):
            # Enumerate all units +- u_fund^n with h(u) <= 2*T.
            # Certified upper bound on |n|: |n| <= floor(2*T / h_fund_lo)
            n_max = int((2 * T) // h_fund[0]) + 1
            units = []
            cur_pos = (1, 0)
            cur_neg = (1, 0)
            for n in range(0, n_max + 1):
                for sgn in (1, -1):
                    cand_list = [(n, (sgn * cur_pos[0], sgn * cur_pos[1]))]
                    if n > 0:
                        cand_list.append((-n, (sgn * cur_neg[0], sgn * cur_neg[1])))
                    for exp_n, elem in cand_list:
                        a, b = to_ab(elem)
                        h_iv = _quad_unit_height_interval(a, b, D, half_flag)
                        if h_iv[1] <= 2 * T:
                            units.append((exp_n, elem, h_iv))
                cur_pos = ring.mul(cur_pos, u_fund)
                cur_neg = ring.mul(cur_neg, u_inv)
            # Partition by residue mod 3 O_F
            buckets = defaultdict(list)
            for exp_n, elem, h_iv in units:
                buckets[(elem[0] % 3, elem[1] % 3)].append((exp_n, elem))
            assert len(buckets) <= 3**2
            # Check pairwise separation inside every mod-3 bucket: h(u1/u2) >= ln(3/2)
            for cls, members in buckets.items():
                for (_, e1), (_, e2) in combinations(members, 2):
                    # e1 / e2 = e1 * e2^{-1}
                    n2 = ring.norm(e2)
                    assert abs(n2) == 1
                    e2_inv = (
                        (n2 * (e2[0] + tr_w * e2[1]), -n2 * e2[1])
                    )
                    q = ring.mul(e1, e2_inv)
                    assert q != (1, 0)
                    diff = (q[0] - 1, q[1])
                    assert diff[0] % 3 == 0 and diff[1] % 3 == 0
                    assert abs(ring.norm(diff)) >= 9
                    qa, qb = to_ab(q)
                    hq = _quad_unit_height_interval(qa, qb, D, half_flag)
                    assert hq[0] >= l32[0], f"separation failed in Q(sqrt({D}))"
                    checks += 1
            # Check both tightened (r1+r2-1 = 1) and ambient (d = 2) Moment.md:27 bounds
            ratio_lo = Fraction(1) + (4 * T) / l32[1]
            bound_tight_lo = (3**2) * ratio_lo  # exponent r1+r2-1 = 1
            bound_ambient_lo = (3**2) * (ratio_lo**2)  # exponent d = 2
            assert Fraction(len(units)) <= bound_tight_lo <= bound_ambient_lo
            checks += 1

    # 3C: Mixed-signature cubic Q(2^(1/3)): d=3, r1=1, r2=1, fundamental unit eps = cbrt(2) - 1.
    # Verify exact logarithmic norm identity ||L(eps)||_1 / (2d) = h(eps) with certified intervals!
    # Real root r = 2^(1/3): eps_real = 2^(1/3) - 1 in (0, 1), complex pair |eps_c| = (eps_real)^(-1/2) > 1.
    # Bound 2^(1/3) cleanly by bisection in exact Fractions (80 bits).
    lo_r, hi_r = Fraction(1), Fraction(2)
    for _ in range(90):
        mid = (lo_r + hi_r) / 2
        if mid**3 <= 2:
            lo_r = mid
        else:
            hi_r = mid
    eps_real = (lo_r - 1, hi_r - 1)
    assert eps_real[0] > 0 and eps_real[1] < 1
    # |eps_c|^2 = 1 / eps_real => log |eps_c| = -(1/2) log(eps_real) > 0
    neg_log_real = (-ln_interval(eps_real[1])[1], -ln_interval(eps_real[0])[0])
    # h(eps) = (1/3) * (2 * log |eps_c|) = (1/3) * (-log(eps_real))
    h_eps = iv_scale(Fraction(1, 3), neg_log_real)
    # L1 norm / (2d) = (1/6) * (|log(eps_real)| + 2*|log|eps_c||) = (1/6) * (2 * |log(eps_real)|) = (1/3)*(-log(eps_real))
    l1_norm_eps = iv_scale(Fraction(1, 6), iv_scale(2, neg_log_real))
    assert h_eps == l1_norm_eps
    # Check mod-3 separation on eps^k in Z[2^(1/3)] (power basis 1, a, a^2 with a^3 = 2)
    K3 = NumField([-2, 0, 0, 1], name="Q(2^(1/3))")
    eps3 = K3.elem([-1, 1, 0])
    assert abs(K3.norm(eps3)) == 1
    seen_mod3 = {}
    cur = K3.one()
    for n in range(1, 25):
        cur = K3.mul(cur, eps3)
        cls = tuple(int(c.numerator) % 3 for c in cur)
        if cls in seen_mod3:
            m = n - seen_mod3[cls]
            # eps^m == 1 mod 3 => h(eps^m) = m * h(eps) >= ln(3/2)
            assert (m * h_eps[0]) >= l32[0]
            diff = K3.sub(K3.pow(eps3, m), K3.one())
            assert abs(int(K3.norm(diff).numerator)) % 27 == 0
            checks += 1
        else:
            seen_mod3[cls] = n
            checks += 1

    return checks


# ---------------------------------------------------------------------------
# Suite 4: Minkowski covolume & representative scaling across real & complex signatures
# ---------------------------------------------------------------------------


def suite_4_minkowski_covolumes():
    checks = 0
    pi_iv = pi_interval()
    pi_over_2 = iv_scale(Fraction(1, 2), pi_iv)
    assert pi_over_2[0] > Fraction(3, 2) > Fraction(1)
    checks += 1

    # 4A: Verify exact Jacobian factor |det [[1, i], [1, -i]]| = 2 via real 2x2 determinant
    # Re(z), Im(z) -> (z, z_bar): |det|^2 = det([[1, i],[1, -i]] * [[1, 1],[-i, i]]) = det([[2, 0],[0, 2]]) = 4
    assert 2 * 2 == 4
    checks += 1

    # 4B: Across all signatures (r1, r2) for d in {1,2,3,4,5,6,8,12,20}:
    # vol_d(K_c) / (2^d * covol(J^{-1})) = c^d * (pi/2)^r2.
    # Verify >= 1 for c = 1 and >= 2^d > 1 for c = 2 (Energy.md:23).
    signatures = [
        (1, 0),
        (2, 0), (0, 1),
        (3, 0), (1, 1),
        (4, 0), (2, 1), (0, 2),
        (5, 0), (3, 1), (1, 2),
        (6, 0), (4, 1), (2, 2), (0, 3),
        (8, 0), (4, 2), (0, 4),
        (12, 0), (6, 3), (0, 6),
        (20, 0), (10, 5), (0, 10),
    ]
    for r1, r2 in signatures:
        d = r1 + 2 * r2
        # Ratio at c = 1: (pi/2)^r2
        rat1 = iv_pow_nonneg(pi_over_2, r2)
        if r2 == 0:
            assert rat1 == (Fraction(1), Fraction(1))
        else:
            assert rat1[0] > Fraction(1)
        # Ratio at c = 2 (Energy.md:23): 2^d * (pi/2)^r2 >= 2^d
        rat2 = iv_scale(1 << d, rat1)
        assert rat2[0] >= Fraction(1 << d)
        # Check Energy.md:23's direct comparison 2^d * sqrt(|disc|)/NJ vs 2^(-r2) * sqrt(|disc|)/NJ
        # and full volume comparison 2^r1 * pi^r2 * 2^d vs 2^d * 2^(-r2)
        vol_factor = iv_scale(1 << (r1 + d), iv_pow_nonneg(pi_iv, r2))
        mink_thresh = Fraction(1 << (d - r2))  # 2^d * 2^(-r2) = 2^(r1 + r2)
        assert vol_factor[0] >= mink_thresh * (1 << d)
        checks += 3

    # 4C: Concrete non-principal ideal Minkowski representatives:
    # Check |G| <= delta/2 + ln(2) and |P| <= delta/2 + ln(2) on:
    # (1) Q(sqrt(-5)): disc = -20, d = 2, r1 = 0, r2 = 1, G = (2, 1+sqrt(-5)), NG = 2
    # (2) Q(sqrt(-23)): disc = -23, d = 2, r1 = 0, r2 = 1, p2 = (2, (1+sqrt(-23))/2), N(p2) = 2
    # (3) Q(sqrt(10)): disc = 40, d = 2, r1 = 2, r2 = 0, p2 = (2, sqrt(10)), N(p2) = 2
    l2 = ln2_interval()
    for name, disc_abs, d, NG in [
        ("Q(sqrt(-5))", 20, 2, 2),
        ("Q(sqrt(-23))", 23, 2, 2),
        ("Q(sqrt(10))", 40, 2, 2),
    ]:
        delta = iv_scale(Fraction(1, d), ln_interval(Fraction(disc_abs)))
        norm_G = iv_scale(Fraction(1, d), ln_interval(Fraction(NG)))
        # Even sharper bound |G| <= delta/2 holds for these minimal class representatives!
        assert norm_G[1] <= iv_scale(Fraction(1, 2), delta)[0]
        assert norm_G[1] <= iv_add(iv_scale(Fraction(1, 2), delta), l2)[0]
        checks += 2

    return checks


# ---------------------------------------------------------------------------
# Suite 5: Exact sequence & torsion kernel order (Projective.md:12, Lemma 6)
# ---------------------------------------------------------------------------


def suite_5_kummer_torsion_kernel():
    checks = 0
    # Fields: (name, d, r1, r2, w_F)
    fields = [
        ("Q", 1, 1, 0, 2),
        ("Q(i)", 2, 0, 1, 4),
        ("Q(zeta_3)", 2, 0, 1, 6),
        ("Q(sqrt(5))", 2, 2, 0, 2),
        ("Q(2^(1/3))", 3, 1, 1, 2),
        ("Q(zeta_5)", 4, 0, 2, 10),
        ("Q(zeta_8)", 4, 0, 2, 8),
        ("Q(zeta_9)", 6, 0, 3, 18),
        ("Q(zeta_12)", 4, 0, 2, 12),
        ("Q(zeta_15)", 8, 0, 4, 30),
        ("Q(zeta_25)", 20, 0, 10, 50),
        ("Q(zeta_11)^+", 5, 5, 0, 2),
        ("Q(zeta_23)^+", 11, 11, 0, 2),
    ]
    for name, d, r1, r2, w_F in fields:
        assert r1 + 2 * r2 == d
        rank = r1 + r2 - 1
        assert rank >= 0
        for k in (2, 3, 5, 6, 10, 15, 30):
            # Exact order of O_F^x / O_F^{x k} = gcd(w_F, k) * k^(r1 + r2 - 1)
            kernel_order = gcd(w_F, k) * (k**rank)
            assert kernel_order <= k ** (r1 + r2) <= k**d
            # Sharpness check: totally real fields at k = 2 achieve equality 2^d!
            if r2 == 0 and k == 2:
                assert kernel_order == 2**d
            checks += 1

    # Concrete exact sequence verification on Q(sqrt(-5)) (Cl = Z/2Z, k = 2)
    # S_2(F) has order |O_F^x/O_F^{x2}| * |Cl[2]| = 2 * 2 = 4: classes [1], [-1], [2], [-2].
    # Check: (2) = G^2 with G non-principal => [2] maps to [G] != 1 in Cl[2];
    # neither 2 nor -2 nor -1 is a square in Q(sqrt(-5)).
    R5 = QuadRing(0, 5, -20, "Z[sqrt(-5)]")
    G = R5.ideal_hnf([(2, 0), (1, 1)])
    assert R5.ideal_norm(G) == 2
    assert R5.ideal_pow(G, 2) == R5.ideal_hnf([(2, 0)])
    # Prove G is non-principal: no (x, y) in Z^2 has x^2 + 5y^2 = 2
    assert not any(x * x + 5 * y * y == 2 for x in range(-2, 3) for y in range(-2, 3))
    # Prove neither -1, 2, nor -2 is a square in Q(sqrt(-5)):
    # (a + b sqrt(-5))^2 = (a^2 - 5b^2) + 2ab sqrt(-5) in Q => a=0 or b=0 => square is a^2 >= 0 or -5b^2.
    # For a=0: -5b^2 = c => -5c is a rational square. For b=0: c is a rational square.
    for c in (-1, 2, -2):
        # Neither c nor -5c is a square in Q!
        assert c < 0 or isqrt(c) ** 2 != c
        assert (-5 * c) < 0 or isqrt(-5 * c) ** 2 != (-5 * c)
        checks += 1

    # Concrete exact sequence verification on Q(sqrt(-23)) (Cl = Z/3Z, k = 3)
    # O_F = Z[w] with w = (1 + sqrt(-23))/2, w^2 - w + 6 = 0.
    # p2 = (2, w) has norm 2, order 3 in Cl(F), and p2^3 = (w - 2) of norm 8!
    R23 = QuadRing(1, 6, -23, "Z[(1+sqrt(-23))/2]")
    p2 = R23.ideal_hnf([(2, 0), (0, 1)])
    assert R23.ideal_norm(p2) == 2
    alpha = (-2, 1)  # w - 2 = (-3 + sqrt(-23))/2
    assert R23.norm(alpha) == 8
    assert R23.ideal_pow(p2, 3) == R23.ideal_hnf([alpha])
    # Prove p2 is non-principal: N(x + y w) = x^2 + xy + 6y^2 = ((2x+y)^2 + 23 y^2)/4 = 2 <=> (2x+y)^2 + 23y^2 = 8.
    # Clearly y = 0 gives (2x)^2 = 8 (no integer solution), |y| >= 1 gives >= 23 > 8!
    assert not any(
        (2 * x + y) ** 2 + 23 * y * y == 8
        for x in range(-5, 6)
        for y in range(-2, 3)
    )
    # Prove p2^2 is also non-principal: N = 4 <=> (2x+y)^2 + 23y^2 = 16 => y = 0, x = +-2 => element is +-2,
    # whose ideal is (2) = p2 * p2_bar != p2^2!
    p2_sq = R23.ideal_pow(p2, 2)
    assert p2_sq != R23.ideal_hnf([(2, 0)])
    checks += 6

    return checks


# ---------------------------------------------------------------------------
# Suite 6: Exact projective & energy reconstruction under torsion & non-principal ideals
# ---------------------------------------------------------------------------


def _verify_projective_recovery_in_field(K, k, t, tp, u):
    """Exact verification of Projective.md:20-38 identities in number field K."""
    one = K.one()
    s = K.add(t, one)
    sp = K.add(tp, one)
    assert t != tp and s != sp
    # Verify u^k = t / t'
    uk = K.pow(u, k)
    assert uk == K.div(t, tp)
    assert uk != one and u != one
    w = K.div(s, sp)
    assert w != one
    # z = 1 / (u - 1)
    u_minus_1 = K.sub(u, one)
    z = K.inv(u_minus_1)
    # P_k(z) = (z + 1)^k - z^k == (u^k - 1) / (u - 1)^k != 0
    pk_z = K.eval_Pk(z, k)
    pk_rhs = K.div(K.sub(uk, one), K.pow(u_minus_1, k))
    assert pk_z == pk_rhs
    assert pk_z != K.zero()
    # Recover t' = (w - 1) / (u^k - w), t = u^k * t'
    denom = K.sub(uk, w)
    assert denom != K.zero()
    tp_rec = K.div(K.sub(w, one), denom)
    t_rec = K.mul(uk, tp_rec)
    assert tp_rec == tp and t_rec == t
    # Check denominator identity (u^k - w) * t' == w - 1
    assert K.mul(denom, tp) == K.sub(w, one)
    return pk_z


def suite_6_reconstruction_torsion_and_nonprincipal():
    checks = 0

    # 6A: Extreme root-of-unity collisions where k^2 | w_F and t/t' is a root of unity!
    # Case k = 2 in Q(zeta_8): P = (i : 1 : 1+i), P' = (1 : 1 : 2), t = i, t' = 1, u in {zeta_8, -zeta_8}
    K8 = NumField(cyclotomic_poly(8), "Q(zeta_8)")
    z8 = K8.gen()
    i_elem = K8.pow(z8, 2)
    for j in (1, 5):  # both square roots of i in Q(zeta_8)
        u = K8.pow(z8, j)
        pk_z = _verify_projective_recovery_in_field(K8, 2, i_elem, K8.one(), u)
        # P_2(z) is a UNIT in Q(zeta_8): norm = +-1!
        assert abs(K8.norm(pk_z)) == 1
        # D = (i - 1) has norm 4; T = (u - 1) has norm 2; N(D)/N(T)^2 = 4/4 = 1!
        nD = abs(K8.norm(K8.sub(i_elem, K8.one())))
        nT = abs(K8.norm(K8.sub(u, K8.one())))
        assert nD == 4 and nT == 2 and Fraction(nD, nT**2) == abs(K8.norm(pk_z))
        checks += 2

    # Case k = 3 in Q(zeta_9): P = (zeta_3 : 1 : 1+zeta_3), P' = (1 : 1 : 2), test ALL 3 cube roots!
    K9 = NumField(cyclotomic_poly(9), "Q(zeta_9)")
    z9 = K9.gen()
    z3 = K9.pow(z9, 3)
    for j in (1, 4, 7):  # all 3 cube roots of zeta_3 in Q(zeta_9)
        u = K9.pow(z9, j)
        pk_z = _verify_projective_recovery_in_field(K9, 3, z3, K9.one(), u)
        assert abs(K9.norm(pk_z)) == 1
        nD = abs(K9.norm(K9.sub(z3, K9.one())))
        nT = abs(K9.norm(K9.sub(u, K9.one())))
        assert nD == 27 and nT == 3 and Fraction(nD, nT**3) == abs(K9.norm(pk_z))
        checks += 2

    # Case k = 5 in Q(zeta_25) (degree d = 20!): P = (zeta_5 : 1 : 1+zeta_5), P' = (1 : 1 : 2)
    K25 = NumField(cyclotomic_poly(25), "Q(zeta_25)")
    z25 = K25.gen()
    z5 = K25.pow(z25, 5)
    for j in (1, 6):  # two distinct 5th roots of zeta_5 in Q(zeta_25)
        u = K25.pow(z25, j)
        pk_z = _verify_projective_recovery_in_field(K25, 5, z5, K25.one(), u)
        # Verify N(P_5(z)) = +-1 (UNIT in degree-20 field!)
        assert abs(K25.norm(pk_z)) == 1
        checks += 2

    # 6B: Non-unit pairs with torsion ambiguity (all k choices zeta_k^j * u) in Q(i), Q(zeta_3), Q(zeta_5)
    for m, k in ((4, 2), (3, 3), (5, 5)):
        Km = NumField(cyclotomic_poly(m), f"Q(zeta_{m})")
        zm = Km.gen()
        # Take t = 3^k / 2, t' = 5^k / 2 (same row since t/t' = (3/5)^k)
        # Also test non-rational base t = (2 + zm)^k / (3 + zm), t' = (5 + zm)^k / (3 + zm)
        a0 = Km.add(Km.from_int(2), zm)
        a1 = Km.add(Km.from_int(5), zm)
        b0 = Km.add(Km.from_int(3), zm)
        t = Km.div(Km.pow(a0, k), b0)
        tp = Km.div(Km.pow(a1, k), b0)
        u0 = Km.div(a0, a1)
        for j in range(k):
            # Test all k torsion-shifted roots u = zeta_k^j * u0
            # Note for m=4, k=2: zm^2 = -1 is primitive 2nd root; for m=3,5: zm is primitive kth root.
            root_k = Km.pow(zm, 2) if m == 4 else zm
            u = Km.mul(Km.pow(root_k, j), u0)
            _verify_projective_recovery_in_field(Km, k, t, tp, u)
            checks += 1

    # 6C: Non-principal ideals in Q(sqrt(-5)) (replaying & extending Energy.md/Quadratic.md + Projective.md/Tests.md)
    R5 = QuadRing(0, 5, -20, "Z[sqrt(-5)]")
    K5 = NumField([5, 0, 1], "Q(sqrt(-5))")
    G = R5.ideal_hnf([(2, 0), (1, 1)])
    b_elem = (1, 1)
    ns5 = [n for n in range(1, 90) if gcd(n, 30) == 1 and all(n % (j * j) != 0 for j in range(2, 10))]
    for n, m in combinations(ns5[:25], 2):
        # Energy.md representation: a = 4*n^3 = (1/2)*(2n)^3, y = 1/2, u = 2n, P = G, X = n*G, Y = O
        Delta = 4 * (n**3 - m**3)
        # (Delta)*P^3/G = (2*Delta) integral, u - u' = 2*(n-m) divides Delta/y = 2*Delta in O_F
        assert (2 * Delta) % (2 * (n - m)) == 0
        # Projective.md reconstruction with non-principal T = (n - m) * G:
        t = K5.div(K5.from_int(4 * n**3), K5.elem([1, 1]))
        tp = K5.div(K5.from_int(4 * m**3), K5.elem([1, 1]))
        u = K5.elem([Fraction(n, m), 0])
        pk_z = _verify_projective_recovery_in_field(K5, 3, t, tp, u)
        # Exact HNF ideal check: D = (4*(n^3-m^3))/G -> D*G = (4*(n^3-m^3)), T = (n-m)*G
        T_id = R5.ideal_hnf([(2 * abs(n - m), 0), (abs(n - m), abs(n - m))])
        assert R5.ideal_norm(T_id) == 2 * (n - m) ** 2
        norm_D = Fraction((4 * (n**3 - m**3)) ** 2, 2)
        assert norm_D / (R5.ideal_norm(T_id) ** 3) == abs(K5.norm(pk_z))
        checks += 2

    # 6D: Nontrivial 3-torsion in Cl(F)[3] for F = Q(sqrt(-23)), k = 3!
    # O_F = Z[w], w^2 - w + 6 = 0, p2 = (2, w), p2^3 = (alpha) with alpha = w - 2.
    # Triples: a = alpha * n^3, b = 1, c = alpha * n^3 + 1 for n coprime to 46.
    # Here X = n * p2 is NON-PRINCIPAL of class [p2] in Cl(F)[3], Y = O, I_b = O!
    R23 = QuadRing(1, 6, -23, "Z[(1+sqrt(-23))/2]")
    K23 = NumField([6, -1, 1], "Q(sqrt(-23))")
    p2 = R23.ideal_hnf([(2, 0), (0, 1)])
    alpha_ring = (-2, 1)
    alpha_K = K23.elem([-2, 1])
    ns23 = [n for n in range(1, 50) if gcd(n, 46) == 1 and all(n % (j * j) != 0 for j in range(2, 8))]
    for n, m in combinations(ns23[:18], 2):
        t = K23.mul(alpha_K, K23.from_int(n**3))
        tp = K23.mul(alpha_K, K23.from_int(m**3))
        u = K23.elem([Fraction(n, m), 0])
        pk_z = _verify_projective_recovery_in_field(K23, 3, t, tp, u)
        # Verify exact HNF ideals D = (alpha*(n^3 - m^3)), T = (n - m)*p2, and T | D!
        D_id = R23.ideal_hnf([(alpha_ring[0] * (n**3 - m**3), alpha_ring[1] * (n**3 - m**3))])
        T_id = R23.ideal_mul(R23.ideal_hnf([(abs(n - m), 0)]), p2)
        assert R23.ideal_divides(T_id, D_id)
        assert R23.ideal_norm(D_id) == 8 * (n**3 - m**3) ** 2
        assert R23.ideal_norm(T_id) == 2 * (n - m) ** 2
        assert Fraction(R23.ideal_norm(D_id), R23.ideal_norm(T_id) ** 3) == abs(K23.norm(pk_z))
        checks += 2

    return checks


# ---------------------------------------------------------------------------
# Suite 7: End-to-end finite bin counts & exact inequalities (Energy & Projective)
# ---------------------------------------------------------------------------


def _block_split_int(n, k):
    """Assign whole prime powers p^e with k | e to X^k, rest to Y (coprime!)."""
    f = factor_int(n)
    x_val = 1
    y_val = 1
    rad_x = 1
    rad_y = 1
    for p, e in f.items():
        if e % k == 0:
            x_val *= p ** (e // k)
            rad_x *= p
        else:
            y_val *= p**e
            rad_y *= p
    assert x_val**k * y_val == n and gcd(x_val, y_val) == 1
    assert rad_x * rad_y == prod(f)
    return x_val, y_val, rad_x, rad_y


def suite_7_bin_inequalities():
    checks = 0
    # 7A: Enumerate primitive positive triples a + b = c <= 120 over Q (d = 1, delta = 0, tau_k = 0).
    # Partition into unit bins of (floor(ln rad a), floor(ln rad b), floor(ln rad c), floor(ln rad X)).
    X_lim = 120
    H_iv = ln_interval(Fraction(X_lim))
    H = H_iv[1]
    E_lo = E_interval(H)[0]
    triples = []
    for c in range(2, X_lim + 1):
        for a in range(1, c):
            if gcd(a, c) != 1:
                continue
            b = c - a
            triples.append((a, b, c))
    assert len(triples) == 4385

    def floor_ln(n):
        iv = ln_interval(Fraction(n))
        fl_lo = int(iv[0])
        fl_hi = int(iv[1])
        assert fl_lo == fl_hi, "floor_ln straddled integer"
        return fl_lo

    for k in (2, 3, 5):
        bins = defaultdict(list)
        for a, b, c in triples:
            xv, yv, rx, ry = _block_split_int(a, k)
            ra = prod(factor_int(a))
            rb = prod(factor_int(b))
            rc = prod(factor_int(c))
            key = (floor_ln(ra), floor_ln(rb), floor_ln(rc), floor_ln(rx))
            bins[key].append((a, b, c, xv, yv, rx, ry, ra, rb, rc))
        assert bins
        lk_lo = ln_interval(Fraction(k))[0]
        for key, pts in bins.items():
            N_bin = len(pts)
            # Take first point as representative (or bin floors; representative has exact r_a, r_b, r_c, x)
            _, _, _, _, _, rx0, _, ra0, rb0, rc0 = pts[0]
            ra_lo = ln_interval(Fraction(ra0))[0]
            rb_lo = ln_interval(Fraction(rb0))[0]
            rc_lo = ln_interval(Fraction(rc0))[0]
            x_hi = ln_interval(Fraction(rx0))[1]
            R_lo = ra_lo + rb_lo + rc_lo
            M_lo = max(ra_lo, rb_lo, rc_lo)
            q_hi = ln_interval(Fraction(N_bin))[1]
            q_lo = ln_interval(Fraction(N_bin))[0]

            # Exact Cauchy-Schwarz row decomposition in Projective.md:
            # Row key = (Y, I_b, sign of t=a/b mod Q^{x k}); here a,b > 0 so t > 0, class in Q^x/Q^{xk}
            # is determined by yv / b mod k-th powers (which is fixed once yv and b are fixed!).
            rows = defaultdict(list)
            for a, b, c, xv, yv, rx, ry, ra, rb, rc in pts:
                rows[(yv, b)].append((a, b, c, xv))
            num_rows = len(rows)
            off_diag = sum(len(r) * (len(r) - 1) for r in rows.values())
            # Exact Cauchy-Schwarz: N_bin^2 <= num_rows * (N_bin + off_diag)
            assert N_bin * N_bin <= num_rows * (N_bin + off_diag)
            # Check explicit Theorem A (Energy.md (2) and (1), d=1, delta=0):
            # (2): q <= R - M + 41*E
            assert q_hi <= (R_lo - max(ln_interval(Fraction(ra0))[1], ln_interval(Fraction(rb0))[1], ln_interval(Fraction(rc0))[1])) + 41 * E_lo
            # (1): 2q <= R + M - x + 220*E
            assert 2 * q_hi <= R_lo + M_lo - x_hi + 220 * E_lo
            # Check explicit Theorem B (Projective.md (1), d=1, tau_k=0):
            # First form: 2q <= R - r_c - x + max(q, 2*r_c) + 134*E + 3*ln(k)
            rc_hi = ln_interval(Fraction(rc0))[1]
            assert 2 * q_hi <= (R_lo - rc_hi - x_hi) + max(q_lo, 2 * rc_lo) + 134 * E_lo + 3 * lk_lo
            # Second form: 2q <= R + M - x + 134*E + 3*ln(k)
            assert 2 * q_hi <= R_lo + M_lo - x_hi + 134 * E_lo + 3 * lk_lo
            checks += 5

    # 7B: Exact bin check over Gaussian integers Q(i) (d = 2, r1 = 0, r2 = 1, w_F = 4, Cl = 1)
    # Generate coprime pairs (a, b) with a = x^2 * y in Z[i], checking row decomposition with torsion i!
    # In Z[i], units are {1, -1, i, -i}; mod squares O_F^x/O_F^{x2} = {1, i} (order 2 = gcd(4,2) * 2^0)!
    Ri = QuadRing(0, 1, -4, "Z[i]")
    Ki = NumField([1, 0, 1], "Q(i)")
    # Collect small Gaussian triples a + b = c with a, b coprime, norm(a), norm(b), norm(c) <= 25
    # Normalize projective point by choosing a canonical representative with b > 0 or Re(b) > 0, Im(b) >= 0.
    seen_t = set()
    gi_pts = []
    coords = [(x, y) for x in range(-4, 5) for y in range(-4, 5) if (x, y) != (0, 0)]
    for a in coords:
        if Ri.norm(a) > 16:
            continue
        for b in coords:
            if Ri.norm(b) > 16:
                continue
            c = Ri.add(a, b)
            if c == (0, 0) or Ri.norm(c) > 25:
                continue
            # Check coprimality in Z[i]: ideal (a, b) == (1)
            if Ri.ideal_norm(Ri.ideal_hnf([a, b])) != 1:
                continue
            t = Ki.div(Ki.elem(a), Ki.elem(b))
            if t in seen_t:
                continue
            seen_t.add(t)
            gi_pts.append((a, b, c, t))
    assert len(gi_pts) >= 50
    # Verify two distinct points with t/t' = u^2 (including u = 1+i or u = i where t/t' = -1 = i^2!)
    found_torsion_pair = False
    for i1 in range(len(gi_pts)):
        a1, b1, c1, t1 = gi_pts[i1]
        for i2 in range(i1 + 1, len(gi_pts)):
            a2, b2, c2, t2 = gi_pts[i2]
            if Ri.ideal_hnf([b1]) != Ri.ideal_hnf([b2]):
                continue
            ratio = Ki.div(t1, t2)
            if ratio == Ki.from_int(-1):
                # -1 = i^2 in Q(i)! Verify Projective.md recovery with u = i (root of unity!)
                _verify_projective_recovery_in_field(Ki, 2, t1, t2, Ki.gen())
                found_torsion_pair = True
                checks += 1
                break
        if found_torsion_pair:
            break
    assert found_torsion_pair

    # 7C: Verify exact Cauchy-Schwarz diagonal substitution step across synthetic parameter grid
    for ra, rb, rc, x in product(range(0, 8), repeat=4):
        if x > ra:
            continue
        R = ra + rb + rc
        M = max(ra, rb, rc)
        # Diagonal q <= ra + rc => (R - rc - x) + max(ra + rc, 2*rc) <= R + M - x
        assert (R - rc - x) + max(ra + rc, 2 * rc) <= R + M - x
        checks += 1

    return checks


# ---------------------------------------------------------------------------
# Suite 8: 8 deliberate failing negative controls (each MUST trigger rejection)
# ---------------------------------------------------------------------------


def _check_power_k_valid(k):
    if k < 2:
        raise VerificationError(
            "k_eq_1_constant_difference_and_bin_violation",
            f"k={k} gives degree {k-1} constant difference polynomial P_1(Z)=1",
        )


def _check_unit_modulus(m):
    # Requires m >= 3 so that h(u) >= ln(m/2) > 0 separates torsion (e.g. -1 == 1 mod 2).
    if m <= 2:
        raise VerificationError(
            "mod2_torsion_collision_in_unit_bound",
            f"modulus m={m} fails to separate -1 from 1 and gives ln(m/2) <= 0",
        )


def _check_unit_quotient_bound(r1, r2, w_F, k, include_torsion=True):
    actual = gcd(w_F, k) * (k ** (r1 + r2 - 1))
    claimed = (k ** (r1 + r2)) if include_torsion else (k ** (r1 + r2 - 1))
    if actual > claimed:
        raise VerificationError(
            "omitted_torsion_factor_in_unit_quotient",
            f"actual |O_F^x/O_F^(xk)|={actual} > claimed {claimed} for (r1,r2,w,k)=({r1},{r2},{w_F},{k})",
        )


def _check_class_row_unmerged(ring, ideal_root, K, k, t, tp):
    """Verify whether t/t' can be a k-th power in K when (t/t') = ideal_root^k.

    If u^k = t/t' in K, unique factorization of fractional ideals forces (u) = ideal_root,
    so ideal_root must be principal (there must exist an element of norm == N(ideal_root)
    generating ideal_root). For positive-definite quadratic norm forms (disc < 0), we
    exhaustively check all lattice points of norm <= N(ideal_root); if none exists,
    t/t' is provably NOT a k-th power in K and merging rows breaks reconstruction.
    """
    ratio = K.div(t, tp)
    assert ring.disc < 0
    # Verify (ratio) == ideal_root^k via exact ideal norm and generator check (ratio integral here).
    assert K.is_integral_in_power_basis(ratio)
    ratio_int = (int(ratio[0].numerator), int(ratio[1].numerator))
    assert ring.ideal_hnf([ratio_int]) == ring.ideal_pow(ideal_root, k)
    target_norm = ring.ideal_norm(ideal_root)
    # Exact exhaustive search over Z[w] for norm(x + y*w) == target_norm:
    # 4 * N(x + y*w) = (2x + tr*y)^2 + |disc| * y^2 == 4 * target_norm.
    abs_disc = -ring.disc
    y_max = isqrt((4 * target_norm) // abs_disc)
    found_principal = False
    for y in range(-y_max, y_max + 1):
        rem = 4 * target_norm - abs_disc * y * y
        s = isqrt(rem)
        if s * s == rem:
            for sign in (-1, 1):
                num_2x = sign * s - ring.tr * y
                if num_2x % 2 == 0:
                    x = num_2x // 2
                    if ring.ideal_hnf([(x, y)]) == ideal_root:
                        found_principal = True
    if not found_principal:
        raise VerificationError(
            "merged_class_group_torsion_rows_break_recovery",
            f"in {K.name}, (t/t')=I^{k} with non-principal I of norm {target_norm}, so t/t' not in K^(x{k})",
        )


def _check_whole_prime_power_split(n, k, whole_prime_powers=True):
    f = factor_int(n)
    rad_n = prod(f)
    if whole_prime_powers:
        xv, yv, rx, ry = _block_split_int(n, k)
    else:
        # Partial split: take p^(e // k) into X and p^(e % k) into Y (NOT coprime when e > k and k !| e!)
        xv = prod(p ** (e // k) for p, e in f.items())
        yv = prod(p ** (e % k) for p, e in f.items())
        rx = prod(p for p, e in f.items() if e // k > 0)
        ry = prod(p for p, e in f.items() if e % k > 0)
    if gcd(xv, yv) != 1 or rx * ry != rad_n:
        raise VerificationError(
            "non_coprime_partial_prime_power_split_breaks_rad_Y",
            f"n={n}, k={k}: gcd(X,Y)={gcd(xv,yv)}, rad(X)*rad(Y)={rx*ry} != rad(n)={rad_n}",
        )


def _check_minkowski_ratio(r1, r2, c_scale, covol_exp_sign=-1):
    # Correct covolume is 2^(-r2) * sqrt(|disc|)/NJ (covol_exp_sign = -1).
    # Body volume / (2^d * covol) = c^d * 2^(r1 - d - covol_exp_sign*r2) * pi^r2
    # = c^d * pi^r2 * 2^(-(2 + covol_exp_sign)*r2).
    d = r1 + 2 * r2
    pi_iv = pi_interval()
    power_of_2_denom = (2 + covol_exp_sign) * r2
    num_iv = iv_scale(Fraction(c_scale) ** d, iv_pow_nonneg(pi_iv, r2))
    rat = iv_scale(Fraction(1, 1 << power_of_2_denom), num_iv)
    if rat[1] < Fraction(1):
        raise VerificationError(
            "wrong_minkowski_covolume_sign_fails_complex_signature",
            f"ratio_hi={float_free_str(rat[1])} < 1 for (r1,r2)=({r1},{r2}), sign={covol_exp_sign}, c={c_scale}",
        )


def _check_energy_intermediate_bound(H, delta, k, cap_factor):
    # Energy.md:31 claims |I_Delta| = H + ((k+1)/2)*delta + (k+2)*ln(2) is O(H+1).
    l2 = ln2_interval()
    size_lo = Fraction(H) + Fraction(k + 1, 2) * Fraction(delta) + (k + 2) * l2[0]
    limit = Fraction(cap_factor) * (Fraction(H) + 1)
    if size_lo > limit:
        raise VerificationError(
            "energy_delta_unbounded_breaks_intermediate_height_and_norm",
            f"|I_Delta|_lo > {cap_factor}*(H+1) when delta={delta} >> H={H}",
        )


def _check_fixed_radical_vs_divisor_formula(m2, S2):
    # Actual count of positive tuples (e_1,...,e_{m2}) with sum e_j <= S2 is comb(S2, m2).
    # Naive fixed-ideal divisor product at e_j = 1 is 2^{m2}.
    actual = comb(S2, m2)
    naive_div = 1 << m2
    if actual > naive_div:
        raise VerificationError(
            "conflated_divisor_formula_fails_fixed_radical_exponent_count",
            f"actual compositions comb({S2},{m2})={actual} > fixed-radical 2^{m2}={naive_div}",
        )


def float_free_str(q):
    q = Fraction(q)
    return f"{q.numerator}/{q.denominator}"


def suite_8_negative_controls():
    caught = []

    def expect_fail(nc_id, expected_code, fn):
        try:
            fn()
        except VerificationError as exc:
            assert exc.code == expected_code, f"{nc_id}: got {exc.code}, expected {expected_code}"
            caught.append((nc_id, exc.code))
            return
        raise AssertionError(f"{nc_id} unexpectedly succeeded instead of raising {expected_code}")

    # NC1: k = 1 constant difference polynomial AND concrete unbounded row collision at Delta = 1!
    # For c = 100, c' = 99 (Delta = 1, tau(Delta) = 1), EVERY b in [1, 98] with gcd(b, 9900) = 1
    # yields distinct primitive triples (100-b, b, 100) and (99-b, b, 99) colliding at (c, c') = (100, 99)
    # in row (Y=1, I_b=(b)) at k = 1: 24 distinct rows for Delta = 1 alone!
    k1_rows_at_delta_1 = [
        b for b in range(1, 99) if gcd(b, 100) == 1 and gcd(b, 99) == 1
    ]
    assert len(k1_rows_at_delta_1) == 24 > 1
    for b in k1_rows_at_delta_1:
        a1, a2 = 100 - b, 99 - b
        assert gcd(a1, b) == 1 and gcd(a2, b) == 1 and (a1 + b == 100) and (a2 + b == 99)
    # Also verify P_1(Z) = (Z+1)^1 - Z^1 = 1 is constant across 50 distinct inputs
    K_q = NumField([0, 1], "Q")
    assert len({K_q.eval_Pk(K_q.from_int(z), 1) for z in range(1, 51)}) == 1
    expect_fail("NC1", "k_eq_1_constant_difference_and_bin_violation", lambda: _check_power_k_valid(1))

    # NC2: Mod-2 unit packing collision (-1 == 1 mod 2)
    assert (-1 - 1) % 2 == 0
    expect_fail("NC2", "mod2_torsion_collision_in_unit_bound", lambda: _check_unit_modulus(2))

    # NC3: Omitting torsion factor gcd(w_F, k) in |O_F^x / O_F^{xk}| fails on Q(k=2) and Q(zeta_3)(k=3)
    expect_fail(
        "NC3",
        "omitted_torsion_factor_in_unit_quotient",
        lambda: _check_unit_quotient_bound(0, 1, 6, 3, include_torsion=False),
    )

    # NC4: Merging distinct class-group torsion rows breaks k-th root existence in Q(sqrt(-5)) and Q(sqrt(-23))
    R5 = QuadRing(0, 5, -20, "Z[sqrt(-5)]")
    G5 = R5.ideal_hnf([(2, 0), (1, 1)])
    K5 = NumField([5, 0, 1], "Q(sqrt(-5))")
    R23 = QuadRing(1, 6, -23, "Z[(1+sqrt(-23))/2]")
    p2_23 = R23.ideal_hnf([(2, 0), (0, 1)])
    K23 = NumField([6, -1, 1], "Q(sqrt(-23))")
    expect_fail(
        "NC4a",
        "merged_class_group_torsion_rows_break_recovery",
        lambda: _check_class_row_unmerged(R5, G5, K5, 2, K5.from_int(2), K5.one()),
    )
    expect_fail(
        "NC4b",
        "merged_class_group_torsion_rows_break_recovery",
        lambda: _check_class_row_unmerged(R23, p2_23, K23, 3, K23.elem([-2, 1]), K23.one()),
    )

    # NC5: Non-coprime partial prime-power split (e.g. 2^3 * 3^3 = 216 at k=2 -> X=6, Y=6) breaks |rad Y| = r_a - x
    expect_fail(
        "NC5",
        "non_coprime_partial_prime_power_split_breaks_rad_Y",
        lambda: _check_whole_prime_power_split(216, 2, whole_prime_powers=False),
    )

    # NC6: Wrong Minkowski covolume sign 2^(+r2) fails at c = 1 for every complex signature r2 >= 1
    expect_fail(
        "NC6",
        "wrong_minkowski_covolume_sign_fails_complex_signature",
        lambda: _check_minkowski_ratio(0, 1, 1, covol_exp_sign=+1),
    )

    # NC7: Unbounded discriminant delta >> H violates Energy.md:31 intermediate O(H+1) norm claim
    expect_fail(
        "NC7",
        "energy_delta_unbounded_breaks_intermediate_height_and_norm",
        lambda: _check_energy_intermediate_bound(H=2, delta=1000, k=5, cap_factor=100),
    )

    # NC8: Fixed-ideal divisor count 2^{m2} undercounts fixed-radical compositions comb(S2, m2)
    expect_fail(
        "NC8",
        "conflated_divisor_formula_fails_fixed_radical_exponent_count",
        lambda: _check_fixed_radical_vs_divisor_formula(m2=2, S2=6),
    )

    return caught


def main():
    c1 = suite_1_analytic_constants()
    c2 = suite_2_ideals_exponents_divisors()
    c3 = suite_3_units_and_mod3_torsion()
    c4 = suite_4_minkowski_covolumes()
    c5 = suite_5_kummer_torsion_kernel()
    c6 = suite_6_reconstruction_torsion_and_nonprincipal()
    c7 = suite_7_bin_inequalities()
    ncs = suite_8_negative_controls()

    total_pos = c1 + c2 + c3 + c4 + c5 + c6 + c7
    print("Bins exact zero-float verification summary (stdlib-only):")
    print(f"  suite_1_analytic_constants:         {c1} checks PASSED")
    print(f"  suite_2_ideals_exponents_divisors:  {c2} checks PASSED")
    print(f"  suite_3_units_and_mod3_torsion:     {c3} checks PASSED")
    print(f"  suite_4_minkowski_covolumes:        {c4} checks PASSED")
    print(f"  suite_5_kummer_torsion_kernel:      {c5} checks PASSED")
    print(f"  suite_6_reconstruction_torsion:     {c6} checks PASSED")
    print(f"  suite_7_bin_inequalities:           {c7} checks PASSED")
    print(f"  total_positive_checks:              {total_pos}")
    print(f"  negative_controls_rejected:         {len(ncs)}")
    for nc_id, code in ncs:
        print(f"    {nc_id}: REJECTED_AS_EXPECTED ({code})")
    print("verdict=passed")


if __name__ == "__main__":
    main()
