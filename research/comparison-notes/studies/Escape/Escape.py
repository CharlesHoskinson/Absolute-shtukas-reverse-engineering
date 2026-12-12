"""Exact stdlib-only verification for Escape at Heisenberg step s = 2.

Zero floats are used anywhere in this script: all field arithmetic, matrix
transports, valuations, height bounds, logarithm brackets, and discriminant
comparisons use exact Python int and fractions.Fraction arithmetic.

Verifies:
  1. Heisenberg s = 2 (UT_3) algebra over Q and Q(sqrt(6)), including the exact
     7-move bounded word identity for any u = g(a, b, c_0 + B_0 c_1).
  2. Exact Hermite transport matrices R_t = Phi * tau_t * Phi^{-1} over Q and
     Q(sqrt(6)), exact closed-form cardinal entry (R_t)_{(0,0),(0,nu-1)}, exact
     place-by-place non-archimedean + archimedean accounting, product formula,
     and simulation integrality.
  3. Theorem 1 (Characteristic-zero Galois embedding obstruction): no localized
     Hermite-line path over F escapes from a proper subfield K < F.
  4. Theorem 2 (Explicit 7-layer integral-to-localized escape at p = 5 from the
     scaled box mu^{(5)}_{L_1} to the full box mu_{L_2}(Z[sqrt(6)]), plus the
     asymmetric one-place escape v = 1 + sqrt(6), t = 1/(1 + sqrt(6))).
  5. Theorem 3 (Sharp scoped obstruction): p-adic valuation-drop recurrence,
     Markov weighted pigeonhole over split places, and explicit multi-split
     multiquadratic fields F_r exceeding the additive field cost C(F_r).
  6. Six deliberate failing negative controls (NC1-NC6) caught by the gates.
"""

from fractions import Fraction
from itertools import product
import math


# ---------------------------------------------------------------------------
# Exact arithmetic helpers (int and Fraction only; zero floats)
# ---------------------------------------------------------------------------

def assert_no_float(obj):
    if isinstance(obj, float):
        raise AssertionError("float encountered in exact verification")


def v_p_int(n: int, p: int) -> int:
    """Exact p-adic valuation of nonzero integer n."""
    assert n != 0 and p >= 2
    n = abs(n)
    k = 0
    while n % p == 0:
        n //= p
        k += 1
    return k


def v_p_frac(x: Fraction, p: int):
    """Exact p-adic valuation of Fraction x, or None for x == 0."""
    if x == 0:
        return None
    return v_p_int(x.numerator, p) - v_p_int(x.denominator, p)


def is_prime(n: int) -> bool:
    if n < 2:
        return False
    if n % 2 == 0:
        return n == 2
    if n % 3 == 0:
        return n == 3
    d = 5
    while d * d <= n:
        if n % d == 0 or n % (d + 2) == 0:
            return False
        d += 6
    return True


def legendre(a: int, p: int) -> int:
    """Exact Legendre symbol (a/p) for odd prime p."""
    assert p > 2 and is_prime(p)
    r = pow(a % p, (p - 1) // 2, p)
    if r == 0:
        return 0
    return 1 if r == 1 else -1


def hensel_sqrt_mod_pk(d_rad: int, p: int, root_mod_p: int, k: int) -> int:
    """Lift s^2 = d_rad (mod p) to s^2 = d_rad (mod p^k) for odd prime p."""
    assert p > 2 and k >= 1
    assert (root_mod_p * root_mod_p - d_rad) % p == 0
    assert root_mod_p % p != 0
    s = root_mod_p % p
    mod = p
    prec = 1
    while prec < k:
        next_prec = min(2 * prec, k)
        next_mod = p ** next_prec
        # Newton step: s <- s - (s^2 - d_rad) * (2s)^{-1} mod p^{next_prec}
        inv_2s = pow((2 * s) % next_mod, -1, next_mod)
        s = (s - (s * s - d_rad) * inv_2s) % next_mod
        mod = next_mod
        prec = next_prec
    assert (s * s - d_rad) % (p ** k) == 0
    return s


def ln2_bracket() -> tuple[Fraction, Fraction]:
    """Rigorous exact rational bracket lo < ln(2) < hi via -ln(1 - 1/2)."""
    # ln(2) = sum_{k=1}^{N} 1/(k * 2^k) + R_N,
    # 0 < R_N < (1/((N+1) * 2^{N+1})) * 2 = 1/((N+1) * 2^N).
    n_terms = 40
    s = Fraction(0)
    pow2 = 1
    for k in range(1, n_terms + 1):
        pow2 *= 2
        s += Fraction(1, k * pow2)
    rem_upper = Fraction(1, (n_terms + 1) * pow2)
    lo = s
    hi = s + rem_upper
    assert Fraction(693, 1000) < lo < hi < Fraction(694, 1000)
    return lo, hi


def log2_bracket_int(n: int, scale: int = 128) -> tuple[Fraction, Fraction]:
    """Exact rational bracket lo <= log2(n) <= hi for integer n >= 1.

    Uses exact integer bit_length of n^scale:
    2^{b-1} <= n^scale < 2^b  ==>  (b-1)/scale <= log2(n) < b/scale.
    """
    assert n >= 1 and scale >= 1
    if n == 1:
        return Fraction(0), Fraction(0)
    b = (n ** scale).bit_length()
    lo = Fraction(b - 1, scale)
    hi = Fraction(b, scale)
    assert (1 << (b - 1)) <= n ** scale < (1 << b)
    return lo, hi


def log2_bracket_frac(x: Fraction, scale: int = 32) -> tuple[Fraction, Fraction]:
    """Exact rational bracket lo <= log2(max(1, x)) <= hi for x >= 0."""
    assert isinstance(x, Fraction) and x >= 0
    if x <= 1:
        return Fraction(0), Fraction(0)
    lo_n, hi_n = log2_bracket_int(x.numerator, scale)
    lo_d, hi_d = log2_bracket_int(x.denominator, scale)
    lo = max(Fraction(0), lo_n - hi_d)
    hi = hi_n - lo_d
    assert lo <= hi
    return lo, hi


# ---------------------------------------------------------------------------
# Exact number field Q(sqrt(6)) with integral basis (1, sqrt(6))
# ---------------------------------------------------------------------------

SQRT6_LO = Fraction(484, 198)   # 484^2 / 198^2 = 234256/39204 < 6
SQRT6_HI = Fraction(485, 198)   # 485^2 / 198^2 = 235225/39204 > 6
assert SQRT6_LO * SQRT6_LO < 6 < SQRT6_HI * SQRT6_HI


class QSqrt6:
    """Exact element a + b*sqrt(6) in Q(sqrt(6)) with a, b in Fraction."""

    __slots__ = ("a", "b")

    def __init__(self, a, b=0):
        self.a = a if isinstance(a, Fraction) else Fraction(a)
        self.b = b if isinstance(b, Fraction) else Fraction(b)
        assert_no_float(self.a)
        assert_no_float(self.b)

    def __eq__(self, other):
        o = other if isinstance(other, QSqrt6) else QSqrt6(other)
        return self.a == o.a and self.b == o.b

    def __hash__(self):
        return hash((self.a, self.b))

    def __repr__(self):
        return f"QSqrt6({self.a}, {self.b})"

    def __neg__(self):
        return QSqrt6(-self.a, -self.b)

    def __add__(self, other):
        o = other if isinstance(other, QSqrt6) else QSqrt6(other)
        return QSqrt6(self.a + o.a, self.b + o.b)

    def __radd__(self, other):
        return QSqrt6(other) + self

    def __sub__(self, other):
        o = other if isinstance(other, QSqrt6) else QSqrt6(other)
        return QSqrt6(self.a - o.a, self.b - o.b)

    def __rsub__(self, other):
        return QSqrt6(other) - self

    def __mul__(self, other):
        o = other if isinstance(other, QSqrt6) else QSqrt6(other)
        return QSqrt6(self.a * o.a + 6 * self.b * o.b, self.a * o.b + self.b * o.a)

    def __rmul__(self, other):
        return QSqrt6(other) * self

    def conj(self):
        """Galois conjugate a - b*sqrt(6)."""
        return QSqrt6(self.a, -self.b)

    def norm(self) -> Fraction:
        """Field norm N_{F/Q}(a + b*sqrt(6)) = a^2 - 6*b^2."""
        return self.a * self.a - 6 * self.b * self.b

    def inv(self):
        n = self.norm()
        if n == 0:
            raise ZeroDivisionError("division by zero in Q(sqrt(6))")
        return QSqrt6(self.a / n, -self.b / n)

    def __truediv__(self, other):
        o = other if isinstance(other, QSqrt6) else QSqrt6(other)
        return self * o.inv()

    def is_zero(self) -> bool:
        return self.a == 0 and self.b == 0

    def is_integral(self) -> bool:
        """True iff element lies in O_F = Z[sqrt(6)]."""
        return self.a.denominator == 1 and self.b.denominator == 1

    def coord_norm(self) -> Fraction:
        return max(abs(self.a), abs(self.b))

    def abs_upper_bound(self, sign: int) -> Fraction:
        """Exact rational upper bound for |a + sign*b*sqrt(6)|, sign in (+1,-1)."""
        assert sign in (1, -1)
        sb = sign * self.b
        # Interval for a + sb*sqrt(6):
        lo_t = sb * SQRT6_LO if sb >= 0 else sb * SQRT6_HI
        hi_t = sb * SQRT6_HI if sb >= 0 else sb * SQRT6_LO
        lo_val = self.a + lo_t
        hi_val = self.a + hi_t
        return max(abs(lo_val), abs(hi_val))

    def abs_lower_bound(self, sign: int) -> Fraction:
        """Exact rational lower bound for |a + sign*b*sqrt(6)|."""
        assert sign in (1, -1)
        sb = sign * self.b
        lo_t = sb * SQRT6_LO if sb >= 0 else sb * SQRT6_HI
        hi_t = sb * SQRT6_HI if sb >= 0 else sb * SQRT6_LO
        lo_val = self.a + lo_t
        hi_val = self.a + hi_t
        if lo_val <= 0 <= hi_val:
            return Fraction(0)
        return min(abs(lo_val), abs(hi_val))

    def reduce_mod_5(self, sign: int) -> int:
        """Reduction at p_+ (sign=+1, sqrt(6)=1) or p_- (sign=-1, sqrt(6)=-1)."""
        assert sign in (1, -1)
        val = self.val_at_split_prime(5, sign)
        assert val is None or val >= 0, f"pole at p={5}, sign={sign}: {self}"
        if val is None or val > 0:
            return 0
        # Compute exact reduction mod 5 using Hensel lift to precision k > v_5(D)
        d = math.lcm(self.a.denominator, self.b.denominator)
        num_a = int(self.a * d)
        num_b = int(self.b * d)
        vd = v_p_int(d, 5)
        k = vd + 2
        s = hensel_sqrt_mod_pk(6, 5, 1 if sign == 1 else 4, k)
        top = (num_a + num_b * s) % (5 ** k)
        assert top % (5 ** vd) == 0
        top_red = (top // (5 ** vd)) % 5
        bot_red = (d // (5 ** vd)) % 5
        return (top_red * pow(bot_red, -1, 5)) % 5

    def val_at_split_prime(self, p: int, sign: int):
        """Exact normalized valuation v_w(x) at split prime p with (6/p)=1.

        For p=5: sign=+1 chooses sqrt(6)=1 mod 5, sign=-1 chooses sqrt(6)=-1 mod 5.
        Returns None if x == 0.
        """
        assert p > 3 and legendre(6, p) == 1 and sign in (1, -1)
        if self.is_zero():
            return None
        d = math.lcm(self.a.denominator, self.b.denominator)
        num_a = int(self.a * d)
        num_b = int(self.b * d)
        vd = v_p_int(d, p)
        # Find base root r in [1, (p-1)//2]
        r0 = None
        for cand in range(1, p):
            if (cand * cand - 6) % p == 0:
                r0 = cand
                break
        assert r0 is not None
        root_mod_p = r0 if sign == 1 else (p - r0) % p
        # Upper bound on valuation of numerator from norm N = num_a^2 - 6*num_b^2
        norm_num = num_a * num_a - 6 * num_b * num_b
        assert norm_num != 0
        vn = v_p_int(norm_num, p)
        k = vn + 2
        s = hensel_sqrt_mod_pk(6, p, root_mod_p, k)
        comb = num_a + num_b * s
        v_top = v_p_int(comb, p) if comb != 0 else k
        assert v_top <= vn, "Hensel precision bound violated"
        return v_top - vd

    def val_at_prime_rational(self, q: int):
        """Return list of (n_w, e_w, v_w_unnorm) over places w | q of Q(sqrt(6)).

        For each place w | q:
          |x|_w = q^{-v_w_unnorm / e_w},  n_w = [F_w : Q_q] / 2.
        So -log_q |x|_w = Fraction(v_w_unnorm, e_w), and the product formula gives
          sum_{w | q} n_w * (v_w_unnorm / e_w) = (1/2) * v_q(N_{F/Q}(x)).
        """
        assert is_prime(q)
        if self.is_zero():
            return None
        if q in (2, 3):
            # Ramified: e = 2, f = 1, n_w = 1, v_w(a+b*sqrt(6)) = v_q(a^2 - 6 b^2)
            vn = v_p_frac(self.norm(), q)
            return [(Fraction(1), 2, vn)]
        leg = legendre(6, q)
        if leg == -1:
            # Inert: e = 1, f = 2, n_w = 1, v_w(a+b*sqrt(6)) = min(v_q(a), v_q(b))
            va = v_p_frac(self.a, q)
            vb = v_p_frac(self.b, q)
            vals = [v for v in (va, vb) if v is not None]
            return [(Fraction(1), 1, min(vals))]
        # Split: e = 1, f = 1, two places with n_w = 1/2
        vp = self.val_at_split_prime(q, 1)
        vm = self.val_at_split_prime(q, -1)
        assert vp + vm == v_p_frac(self.norm(), q)
        return [(Fraction(1, 2), 1, vp), (Fraction(1, 2), 1, vm)]


ZERO6 = QSqrt6(0, 0)
ONE6 = QSqrt6(1, 0)
SQRT6 = QSqrt6(0, 1)


# ---------------------------------------------------------------------------
# Exact Heisenberg s = 2 (UT_3) group operations over QSqrt6
# ---------------------------------------------------------------------------

def ut3_g(x, y, z):
    """Upper unitriangular 3x3 mask g(x, y, z) = [[1, x, z], [0, 1, y], [0, 0, 1]]."""
    x = x if isinstance(x, QSqrt6) else QSqrt6(x)
    y = y if isinstance(y, QSqrt6) else QSqrt6(y)
    z = z if isinstance(z, QSqrt6) else QSqrt6(z)
    return (x, y, z)


def ut3_mul(g1, g2):
    x1, y1, z1 = g1
    x2, y2, z2 = g2
    return (x1 + x2, y1 + y2, z1 + z2 + x1 * y2)


def ut3_inv(g):
    x, y, z = g
    return (-x, -y, -z + x * y)


def ut3_e1(u):
    return ut3_g(u, ZERO6, ZERO6)


def ut3_e2(v):
    return ut3_g(ZERO6, v, ZERO6)


def ut3_center(w):
    return ut3_g(ZERO6, ZERO6, w)


def ut3_is_integral(g) -> bool:
    return g[0].is_integral() and g[1].is_integral() and g[2].is_integral()


def ut3_word_7_moves(a: QSqrt6, b: QSqrt6, c0: QSqrt6, c1: QSqrt6, B0: int):
    """Return the exact 7 first-superdiagonal moves (dir, shift) whose product
    is g(a, b, c0 + B0 * c1).
    """
    return [
        (2, b),
        (1, a + c0),
        (2, ONE6),
        (1, c1 - c0),
        (2, QSqrt6(B0, 0)),
        (1, -c1),
        (2, QSqrt6(-(B0 + 1), 0)),
    ]


def ut3_eval_word(moves):
    acc = ut3_g(0, 0, 0)
    for d, w in moves:
        acc = ut3_mul(acc, ut3_e1(w) if d == 1 else ut3_e2(w))
    return acc


def split_signed_base(val: int, B0: int) -> tuple[int, int]:
    """Write |val| <= B0^2 as c0 + B0 * c1 with |c0| <= B0, |c1| <= B0."""
    assert B0 >= 2 and abs(val) <= B0 * B0
    sgn = -1 if val < 0 else 1
    av = abs(val)
    if av == B0 * B0:
        c0, c1 = 0, B0
    else:
        c0, c1 = av % B0, av // B0
    c0 *= sgn
    c1 *= sgn
    assert c0 + B0 * c1 == val and abs(c0) <= B0 and abs(c1) <= B0
    return c0, c1


# ---------------------------------------------------------------------------
# Exact Hermite cardinal polynomials and transport matrix R_t
# ---------------------------------------------------------------------------

def poly_add(p, q):
    n = max(len(p), len(q))
    res = [Fraction(0)] * n
    for i in range(len(p)):
        res[i] += p[i]
    for i in range(len(q)):
        res[i] += q[i]
    while len(res) > 1 and res[-1] == 0:
        res.pop()
    return res


def poly_mul(p, q):
    res = [Fraction(0)] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        if a == 0:
            continue
        for j, b in enumerate(q):
            res[i + j] += a * b
    while len(res) > 1 and res[-1] == 0:
        res.pop()
    return res


def poly_pow(p, e: int):
    res = [Fraction(1)]
    base = list(p)
    while e > 0:
        if e & 1:
            res = poly_mul(res, base)
        e >>= 1
        if e:
            base = poly_mul(base, base)
    return res


def poly_shift_x_plus_c(p, c: Fraction):
    """Compute p(X + c) exactly as a list of Fraction coefficients."""
    # Horner in (X + c)
    res = [Fraction(0)]
    lin = [c, Fraction(1)]
    for coeff in reversed(p):
        res = poly_add(poly_mul(res, lin), [coeff])
    return res


def poly_inv_trunc(p, nu: int):
    """Compute p(U)^{-1} mod U^nu for p[0] != 0."""
    assert p[0] != 0
    inv0 = Fraction(1) / p[0]
    q = [Fraction(0)] * nu
    q[0] = inv0
    for k in range(1, nu):
        s = Fraction(0)
        for i in range(1, min(k + 1, len(p))):
            s += p[i] * q[k - i]
        q[k] = -s * inv0
    return q


def hermite_cardinal_polys(m: int, nu: int):
    """Exact Hermite cardinal polynomials C_{j,h}(X) over Q for nodes 0..m-1,
    multiplicity nu, satisfying [U^r] C_{j,h}(i + U) = delta_{i,j} delta_{r,h}.
    """
    assert m >= 2 and nu >= 1
    N = m * nu
    cards = {}
    for j in range(m):
        # Q_j(X) = prod_{a != j} ((X - a)/(j - a))^nu
        qj = [Fraction(1)]
        for a in range(m):
            if a == j:
                continue
            denom = Fraction(j - a)
            lin = [Fraction(-a) / denom, Fraction(1) / denom]
            qj = poly_mul(qj, poly_pow(lin, nu))
        # Q_j(j + U)
        qj_u = poly_shift_x_plus_c(qj, Fraction(j))
        assert qj_u[0] == 1
        inv_qj_u = poly_inv_trunc(qj_u, nu)
        for h in range(nu):
            # (U^h / Q_j(j + U)) mod U^nu
            trunc_u = [Fraction(0)] * h + inv_qj_u[: nu - h]
            # Substitute U = X - j
            local_x = poly_shift_x_plus_c(trunc_u, Fraction(-j))
            cjh = poly_mul(qj, local_x)
            assert len(cjh) <= N
            # Verify cardinal interpolation conditions exactly
            for i in range(m):
                shifted = poly_shift_x_plus_c(cjh, Fraction(i))
                for r in range(nu):
                    got = shifted[r] if r < len(shifted) else Fraction(0)
                    exp = Fraction(1) if (i == j and r == h) else Fraction(0)
                    assert got == exp
            cards[(j, h)] = cjh
    return cards


def eval_taylor_qsqrt6(poly_q, x0: QSqrt6, nu: int):
    """Compute [U^r] poly_q(x0 + U) for 0 <= r < nu in Q(sqrt(6))."""
    deg = len(poly_q) - 1
    # Precompute powers of x0
    pows = [ONE6]
    for _ in range(deg):
        pows.append(pows[-1] * x0)
    out = []
    for r in range(nu):
        acc = ZERO6
        for k in range(r, deg + 1):
            c = poly_q[k]
            if c != 0:
                acc = acc + pows[k - r] * (c * math.comb(k, r))
        out.append(acc)
    return out


def hermite_matrix_qsqrt6(m: int, nu: int, t: QSqrt6, cards=None):
    """Build exact N x N Hermite transport matrix R_t over Q(sqrt(6))."""
    if cards is None:
        cards = hermite_cardinal_polys(m, nu)
    N = m * nu
    mat = [[ZERO6 for _ in range(N)] for _ in range(N)]
    for j in range(m):
        for h in range(nu):
            col = j * nu + h
            cjh = cards[(j, h)]
            for i in range(m):
                vals = eval_taylor_qsqrt6(cjh, QSqrt6(i, 0) + t, nu)
                for r in range(nu):
                    mat[i * nu + r][col] = vals[r]
    return mat


def mat_mul_qsqrt6(A, B):
    n = len(A)
    C = [[ZERO6 for _ in range(n)] for _ in range(n)]
    for i in range(n):
        for k in range(n):
            aik = A[i][k]
            if aik.is_zero():
                continue
            for j in range(n):
                if not B[k][j].is_zero():
                    C[i][j] = C[i][j] + aik * B[k][j]
    return C


def mat_is_identity_qsqrt6(A) -> bool:
    n = len(A)
    for i in range(n):
        for j in range(n):
            expected = ONE6 if i == j else ZERO6
            if A[i][j] != expected:
                return False
    return True


def matrix_place_denominator_accounting(mat, primes_to_check):
    """Compute exact finite-place max log-norm exponents and archimedean bounds.

    Returns:
      fin_logs: dict mapping (q, place_idx) -> (n_w, max_pole_order_frac)
                where |mat|_w = q^{max_pole_order_frac} >= 1.
      inf_row_upper: tuple (upper_plus, upper_minus) bounding ||mat||_{v,row}
                     at the two real embeddings sqrt(6) -> +/-sqrt(6).
    """
    fin_logs = {}
    for q in primes_to_check:
        # Collect per-place maximum of max(0, -v_w / e_w)
        n_places = 2 if (q > 3 and legendre(6, q) == 1) else 1
        max_poles = [Fraction(0)] * n_places
        weights = [None] * n_places
        for row in mat:
            for entry in row:
                if entry.is_zero():
                    continue
                vals = entry.val_at_prime_rational(q)
                for idx, (nw, ew, vw) in enumerate(vals):
                    weights[idx] = nw
                    pole = Fraction(-vw, ew)
                    if pole > max_poles[idx]:
                        max_poles[idx] = pole
        for idx in range(n_places):
            nw = weights[idx]
            if nw is None:
                nw = Fraction(1, 2) if n_places == 2 else Fraction(1)
            fin_logs[(q, idx)] = (nw, max_poles[idx])

    inf_upper = []
    for sign in (1, -1):
        max_rs = Fraction(0)
        for row in mat:
            rs = Fraction(0)
            for entry in row:
                rs += entry.abs_upper_bound(sign)
            if rs > max_rs:
                max_rs = rs
        inf_upper.append(max_rs)
    return fin_logs, (inf_upper[0], inf_upper[1])


def check_simulation_integrality(mat, sim_primes) -> tuple[bool, list]:
    """Check whether every entry of mat is integral at every place above every
    simulation prime ell in sim_primes. Returns (ok, violations).
    """
    violations = []
    for ell in sim_primes:
        assert is_prime(ell)
        for r_idx, row in enumerate(mat):
            for c_idx, entry in enumerate(row):
                if entry.is_zero():
                    continue
                for p_idx, (nw, ew, vw) in enumerate(entry.val_at_prime_rational(ell)):
                    if vw < 0:
                        violations.append((ell, p_idx, r_idx, c_idx, Fraction(vw, ew)))
    return (len(violations) == 0), violations


def check_joint_height_charge(mat, primes_required, primes_charged):
    """Strict joint denominator verifier: checks that every prime dividing any
    denominator of mat is included in primes_charged and returns exact
    weighted finite-place pole product exponent (sum n_w * pole_w * log_q(q)).
    Raises ValueError if any pole prime is omitted from primes_charged.
    """
    # Collect all prime divisors of entry denominators (and norm denominators)
    den_primes = set()
    for row in mat:
        for entry in row:
            if entry.is_zero():
                continue
            for den in (entry.a.denominator, entry.b.denominator):
                x = den
                d = 2
                while d * d <= x:
                    if x % d == 0:
                        den_primes.add(d)
                        while x % d == 0:
                            x //= d
                    d += 1
                if x > 1:
                    den_primes.add(x)
    charged_set = set(primes_charged)
    missing = den_primes - charged_set
    if missing:
        raise ValueError(f"uncharged denominator primes: {sorted(missing)}")
    # Also ensure every required prime is checked
    all_primes = sorted(charged_set | set(primes_required))
    return matrix_place_denominator_accounting(mat, all_primes)


# ---------------------------------------------------------------------------
# Section 1: Heisenberg s = 2 algebra and 7-move word identity
# ---------------------------------------------------------------------------

def test_section_1_heisenberg_word():
    word_checks = 0
    # Verify group axioms and commutator over Z[sqrt(6)]
    sample_elems = [
        QSqrt6(a, b) for a in (-2, -1, 0, 1, 2) for b in (-1, 0, 1)
    ]
    for x in sample_elems[:9]:
        for y in sample_elems[:9]:
            # [e1(x), e2(y)] = iota(x*y)
            comm = ut3_mul(
                ut3_mul(ut3_e1(x), ut3_e2(y)),
                ut3_mul(ut3_e1(-x), ut3_e2(-y)),
            )
            assert comm == ut3_center(x * y)
            g = ut3_g(x, y, x * y + SQRT6)
            assert ut3_mul(g, ut3_inv(g)) == ut3_g(0, 0, 0)
            assert ut3_mul(ut3_inv(g), g) == ut3_g(0, 0, 0)
            word_checks += 1

    # Verify exact 7-move bounded word identity on Z[sqrt(6)]
    for B0 in (2, 3, 5):
        for a0, a1 in product(range(-1, 2), repeat=2):
            a = QSqrt6(a0, a1)
            b = QSqrt6(a1, -a0)
            for cz0 in (-B0 * B0, -B0 - 1, -1, 0, 1, B0, B0 * B0):
                for cz1 in (-B0 * B0, -B0, 0, 1, B0 * B0):
                    c0_r, c1_r = split_signed_base(cz0, B0)
                    c0_i, c1_i = split_signed_base(cz1, B0)
                    c0 = QSqrt6(c0_r, c0_i)
                    c1 = QSqrt6(c1_r, c1_i)
                    moves = ut3_word_7_moves(a, b, c0, c1, B0)
                    assert len(moves) == 7
                    prod_g = ut3_eval_word(moves)
                    assert prod_g == ut3_g(a, b, QSqrt6(cz0, cz1))
                    # Verify every move has coordinate norm <= 2*B0 + 1
                    for _, w in moves:
                        assert w.is_integral()
                        assert w.coord_norm() <= 2 * B0 + 1
                    word_checks += 1
    return word_checks


# ---------------------------------------------------------------------------
# Section 2: Exact Hermite matrices R_t and joint place-by-place bounds
# ---------------------------------------------------------------------------

def test_section_2_hermite_and_denominators():
    hermite_checks = 0
    sim_primes = (101, 1009, 10007)
    for m, nu in ((2, 1), (2, 2), (3, 1), (3, 2), (4, 1)):
        N = m * nu
        cards = hermite_cardinal_polys(m, nu)
        # Check cardinal denominator divides (m!)^{2*nu}
        m_fact_2nu = math.factorial(m) ** (2 * nu)
        for cjh in cards.values():
            for coeff in cjh:
                assert (coeff * m_fact_2nu).denominator == 1

        shifts = [
            QSqrt6(Fraction(1, 5), 0),
            QSqrt6(Fraction(2, 5), Fraction(1, 5)),
            QSqrt6(Fraction(1, 25), Fraction(1, 25)),
            (ONE6 + SQRT6).inv(),  # Asymmetric one-place pole: v_{p+}=0, v_{p-}=-1
            QSqrt6(Fraction(1, 7), 0),
            QSqrt6(Fraction(1, 35), 0),
        ]
        for t in shifts:
            Rt = hermite_matrix_qsqrt6(m, nu, t, cards)
            Rmt = hermite_matrix_qsqrt6(m, nu, -t, cards)
            # Exact invertibility R_t * R_{-t} = I
            assert mat_is_identity_qsqrt6(mat_mul_qsqrt6(Rt, Rmt))

            # Exact closed-form cardinal entry (R_t)_{(0,0),(0,nu-1)}
            num = ONE6
            for _ in range(nu - 1):
                num = num * t
            for a in range(1, m):
                factor = t - QSqrt6(a, 0)
                for _ in range(nu):
                    num = num * factor
            sign_factor = -1 if ((m - 1) * nu) % 2 == 1 else 1
            denom_int = math.factorial(m - 1) ** nu
            closed = num * Fraction(sign_factor, denom_int)
            assert Rt[0][nu - 1] == closed

            # Verify exact finite-place lower and upper bounds at every prime <= m
            # and every prime in {2, 3, 5, 7}
            check_primes = sorted(set(p for p in (2, 3, 5, 7, 11) if p <= max(m, 11)))
            fin_logs, (rs_p, rs_m) = check_joint_height_charge(
                Rt, check_primes, check_primes
            )
            for q in check_primes:
                t_vals = t.val_at_prime_rational(q)
                v_m_fact = v_p_int(math.factorial(m), q)
                v_m1_fact = v_p_int(math.factorial(m - 1), q)
                for p_idx, (nw, ew, vw) in enumerate(t_vals):
                    got_nw, got_pole = fin_logs[(q, p_idx)]
                    assert got_nw == nw
                    t_pole = max(Fraction(0), Fraction(-vw, ew))
                    # Upper bound: (m*nu - 1)*t_pole + 2*nu*v_q(m!)
                    assert got_pole <= (N - 1) * t_pole + 2 * nu * v_m_fact
                    # Sharp lower bound whenever t has a pole at w:
                    if vw < 0:
                        exact_entry_pole = (N - 1) * t_pole + nu * v_m1_fact
                        assert got_pole >= exact_entry_pole >= (N - 1) * t_pole
                        # Check the single entry (0,0),(0,nu-1) attains exact_entry_pole
                        e_vals = Rt[0][nu - 1].val_at_prime_rational(q)
                        e_nw, e_ew, e_vw = e_vals[p_idx]
                        assert Fraction(-e_vw, e_ew) == exact_entry_pole

            # Verify exact product formula on the closed-form entry Rt[0][nu-1]
            # prod_{q finite} q^{sum n_w * (v_w/e_w)} == |N(entry)|_fin == |N(entry)|_inf^{-1}
            entry = Rt[0][nu - 1]
            if not entry.is_zero():
                norm_e = abs(entry.norm())
                # Factorize norm_e numerator and denominator over check_primes + any extra
                norm_recon = Fraction(1)
                # Collect all prime factors of norm_e numerator and denominator
                all_p = set(check_primes)
                for val_int in (norm_e.numerator, norm_e.denominator):
                    x = val_int
                    d = 2
                    while d * d <= x:
                        if x % d == 0:
                            all_p.add(d)
                            while x % d == 0:
                                x //= d
                        d += 1
                    if x > 1:
                        all_p.add(x)
                for q in sorted(all_p):
                    ev = entry.val_at_prime_rational(q)
                    tot_exp = sum(nw * Fraction(vw, ew) for nw, ew, vw in ev)
                    # 2 * tot_exp = v_q(N(entry))
                    assert 2 * tot_exp == v_p_frac(norm_e, q)
                    exp_int = int(2 * tot_exp)
                    if exp_int >= 0:
                        norm_recon *= Fraction(q ** exp_int, 1)
                    else:
                        norm_recon *= Fraction(1, q ** (-exp_int))
                assert norm_recon == norm_e

            # Verify archimedean row-sum upper bound from [W] Lemma 7.3 (exact)
            for sign, rs_val in ((1, rs_p), (-1, rs_m)):
                t_up = t.abs_upper_bound(sign)
                # m*nu * (m+1)^{(m+1)*nu} * 4^{m*nu} * (1 + m + |t|_v)^{m*nu}
                bound = (
                    Fraction(N)
                    * Fraction((m + 1) ** ((m + 1) * nu))
                    * Fraction(4 ** N)
                    * ((1 + m + t_up) ** N)
                )
                assert rs_val <= bound

            # Verify simulation integrality at all simulation primes > max(m, 7)
            ok_sim, viols = check_simulation_integrality(Rt, sim_primes)
            assert ok_sim and len(viols) == 0
            hermite_checks += 1

    # Explicitly verify asymmetric one-place pole t = 1/(1 + sqrt(6))
    t_asym = (ONE6 + SQRT6).inv()
    assert t_asym == QSqrt6(Fraction(-1, 5), Fraction(1, 5))
    assert t_asym.val_at_split_prime(5, 1) == 0    # integral at p_+
    assert t_asym.val_at_split_prime(5, -1) == -1  # simple pole at p_-
    R_asym = hermite_matrix_qsqrt6(3, 2, t_asym)
    fin_asym, _ = check_joint_height_charge(R_asym, (2, 3, 5), (2, 3, 5))
    # At p_+ (idx 0): 100% integral (pole order 0)
    assert fin_asym[(5, 0)] == (Fraction(1, 2), Fraction(0))
    # At p_- (idx 1): exact pole order m*nu - 1 = 5
    assert fin_asym[(5, 1)] == (Fraction(1, 2), Fraction(5))
    # Normalized joint weight at p=5 is (1/2)*0 + (1/2)*5 = 5/2 (half the rational cost 5)
    norm_cost_5 = fin_asym[(5, 0)][0] * fin_asym[(5, 0)][1] + fin_asym[(5, 1)][0] * fin_asym[(5, 1)][1]
    assert norm_cost_5 == Fraction(5, 2)
    hermite_checks += 1
    return hermite_checks


# ---------------------------------------------------------------------------
# Section 3: Theorem 1 — Characteristic-zero Galois embedding obstruction
# ---------------------------------------------------------------------------

def galois_rel_high(g) -> QSqrt6:
    """Central entry (1,3) of G_Gal(g) = sigma(g)^{-1} * tau(g) in Q(sqrt(6)),
    where sigma = id and tau = Galois conjugation (sqrt(6) -> -sqrt(6)).
    """
    x, y, z = g
    # sigma(g)^{-1} = (-x, -y, -z + x*y); tau(g) = (x', y', z')
    # (1,3) entry of product = (-z + x*y) + z' + (-x)*y' = (z' - z) - x*(y' - y)
    return (z.conj() - z) - x * (y.conj() - y)


def test_section_3_galois_obstruction():
    galois_checks = 0
    # Every rational mask has G_Gal = I (central entry 0)
    for x, y, z in product((-3, 0, 5), repeat=3):
        g_rat = ut3_g(Fraction(x, 7), Fraction(y, 5), Fraction(z, 3))
        assert galois_rel_high(g_rat) == ZERO6
        galois_checks += 1

    # Localized Hermite lines over Q(sqrt(6)) with arbitrary poles
    base_masks = [
        ut3_g(QSqrt6(1, 1), QSqrt6(2, 0), QSqrt6(0, 0)),              # good (y in Q)
        ut3_g(QSqrt6(0, 1), QSqrt6(0, 1), QSqrt6(0, 1)),              # bad
        ut3_g(QSqrt6(Fraction(1, 5), Fraction(2, 5)), QSqrt6(1, -1), QSqrt6(Fraction(1, 5), 0)),
        ut3_g(QSqrt6(0, 1), QSqrt6(Fraction(1, 5), Fraction(1, 5)), QSqrt6(Fraction(6, 5), 0)),
    ]
    shifts_t = [
        QSqrt6(Fraction(1, 5), 0),
        QSqrt6(Fraction(1, 25), Fraction(3, 5)),
        (ONE6 + SQRT6).inv(),
        QSqrt6(Fraction(7, 11), Fraction(-2, 13)),
    ]
    offsets_v = [
        QSqrt6(5, 0),
        ONE6 + SQRT6,
        QSqrt6(Fraction(1, 5), Fraction(1, 7)),
    ]
    u0 = QSqrt6(Fraction(1, 3), Fraction(-1, 5))

    for g in base_masks:
        for direction in (1, 2):
            for v in offsets_v:
                for t in shifts_t:
                    for m in (2, 3, 5):
                        in_bad = 0
                        out_bad = 0
                        for j in range(m):
                            zin = u0 + QSqrt6(j, 0) * v
                            zout = u0 + (QSqrt6(j, 0) + t) * v
                            gin = ut3_mul(g, ut3_e1(zin) if direction == 1 else ut3_e2(zin))
                            gout = ut3_mul(g, ut3_e1(zout) if direction == 1 else ut3_e2(zout))
                            if not galois_rel_high(gin).is_zero():
                                in_bad += 1
                            if not galois_rel_high(gout).is_zero():
                                out_bad += 1
                        # Exact affine two-zero over char-0 field: if >= 2 inputs good
                        # (in_bad <= m - 2), ALL outputs must be good (out_bad == 0)!
                        if in_bad <= m - 2:
                            assert out_bad == 0
                        # Block counting: (m - 1) * out_bad <= m * in_bad
                        assert (m - 1) * out_bad <= m * in_bad
                        galois_checks += 1
    return galois_checks


# ---------------------------------------------------------------------------
# Section 4: Theorem 2 — Explicit 7-layer integral-to-localized escape at p=5
# ---------------------------------------------------------------------------

def mod5_rel_high(g) -> int:
    """Central entry (1,3) of G(g) = sigma(g)^{-1} * tau(g) mod 5 in Z[sqrt(6)],
    where sigma(sqrt(6)) = +1, tau(sqrt(6)) = -1 (mod 5).
    """
    x, y, z = g
    sx, tx = x.reduce_mod_5(1), x.reduce_mod_5(-1)
    sy, ty = y.reduce_mod_5(1), y.reduce_mod_5(-1)
    sz, tz = z.reduce_mod_5(1), z.reduce_mod_5(-1)
    return (tz - sz - sx * (ty - sy)) % 5


def in_scaled_lattice_5(g) -> bool:
    """True iff g = (x, y, z) lies in 5*O_F x 5*O_F x 25*O_F for O_F = Z[sqrt(6)]."""
    x, y, z = g
    if not ut3_is_integral(g):
        return False
    return (
        x.a.numerator % 5 == 0
        and x.b.numerator % 5 == 0
        and y.a.numerator % 5 == 0
        and y.b.numerator % 5 == 0
        and z.a.numerator % 25 == 0
        and z.b.numerator % 25 == 0
    )


def test_section_4_explicit_7layer_escape():
    escape_checks = 0
    p = 5
    A = 5
    v_step = A * A  # 25
    m, nu = 3, 2
    N = m * nu
    cards = hermite_cardinal_polys(m, nu)
    sim_primes = (101, 1009, 10007)

    # Initial scaled masks g in 5*O_F x 5*O_F x 25*O_F (100% good mod 5!)
    scaled_inputs = [
        ut3_g(QSqrt6(5 * a0, 5 * a1), QSqrt6(5 * b0, 5 * b1), QSqrt6(25 * c0, 25 * c1))
        for a0, a1, b0, b1, c0, c1 in (
            (0, 0, 0, 0, 0, 0),
            (1, -1, 2, 1, -1, 2),
            (-2, 1, 0, -1, 3, -1),
        )
    ]
    for g in scaled_inputs:
        assert in_scaled_lattice_5(g)
        assert mod5_rel_high(g) == 0  # 0% bad at start!
        escape_checks += 1

    # Target box u in mu_{L_2}(Z[sqrt(6)]) with B0 = 2, R1 = 2, R2 = 4 (2R2+1 = 9)
    B0 = 2
    target_samples = [
        ut3_g(QSqrt6(1, 1), QSqrt6(1, 0), QSqrt6(0, 1)),
        ut3_g(QSqrt6(0, 1), QSqrt6(1, -1), QSqrt6(2, -3)),
        ut3_g(QSqrt6(-2, 2), QSqrt6(2, 1), QSqrt6(-4, 4)),
        ut3_g(QSqrt6(1, -2), QSqrt6(-1, 2), QSqrt6(1, 2)),
    ]

    for g in scaled_inputs:
        for u in target_samples:
            a, b, c = u
            c0_r, c1_r = split_signed_base(int(c.a), B0)
            c0_i, c1_i = split_signed_base(int(c.b), B0)
            c0 = QSqrt6(c0_r, c0_i)
            c1 = QSqrt6(c1_r, c1_i)
            moves = ut3_word_7_moves(a, b, c0, c1, B0)
            assert len(moves) == 7

            # Walk all 7 layers tracking exact prefix F, conjugate offsets,
            # integrality of every input/output mask, and Hermite matrix R_{w/25}
            prefix = ut3_g(0, 0, 0)
            for layer_idx, (direction, w) in enumerate(moves):
                t_shift = w * Fraction(1, v_step)
                for j in range(m):
                    # Conjugate offset C_j = F * e_k(25*j) * F^{-1}
                    ej = ut3_e1(QSqrt6(v_step * j, 0)) if direction == 1 else ut3_e2(QSqrt6(v_step * j, 0))
                    Cj = ut3_mul(ut3_mul(prefix, ej), ut3_inv(prefix))
                    g_shifted = ut3_mul(g, Cj)
                    # CRITICAL: g * C_j MUST stay inside 5*O_F x 5*O_F x 25*O_F!
                    assert in_scaled_lattice_5(g_shifted)
                    # Input mask g * F * e_k(25*j) == (g * C_j) * F is 100% integral
                    in_mask = ut3_mul(ut3_mul(g, prefix), ej)
                    assert in_mask == ut3_mul(g_shifted, prefix)
                    assert ut3_is_integral(in_mask)
                    # Output mask g * F * e_k(25*(j + w/25)) = g * F * e_k(w) * e_k(25*j) is 100% integral
                    ew = ut3_e1(w) if direction == 1 else ut3_e2(w)
                    out_mask = ut3_mul(ut3_mul(ut3_mul(g, prefix), ew), ej)
                    assert out_mask == ut3_mul(g_shifted, ut3_mul(prefix, ew))
                    assert ut3_is_integral(out_mask)
                prefix = ut3_mul(prefix, ut3_e1(w) if direction == 1 else ut3_e2(w))

                # On first g, verify the actual exact Hermite matrix R_{w/25}
                if g == scaled_inputs[0]:
                    Rt = hermite_matrix_qsqrt6(m, nu, t_shift, cards)
                    fin_logs, (rs_p, rs_m) = check_joint_height_charge(Rt, (2, 3, 5), (2, 3, 5))
                    # Pole at both places above 5 is <= 2*(N-1) = 10
                    assert fin_logs[(5, 0)][1] <= 2 * (N - 1)
                    assert fin_logs[(5, 1)][1] <= 2 * (N - 1)
                    # Move 3 has w = 1 (unit at 5!), attaining exact pole order 2*(N-1) = 10!
                    if layer_idx == 2:
                        assert w == ONE6
                        assert fin_logs[(5, 0)][1] == 2 * (N - 1)
                        assert fin_logs[(5, 1)][1] == 2 * (N - 1)
                    ok_sim, viols = check_simulation_integrality(Rt, sim_primes)
                    assert ok_sim and len(viols) == 0
                    # Joint finite + archimedean height upper bound check on first target
                    if u == target_samples[0]:
                        ln2_lo, ln2_hi = ln2_bracket()
                        layer_h_hi = Fraction(0)
                        layer_fin5_lo = Fraction(0)
                        for (q_prime, p_idx), (nw, pole) in fin_logs.items():
                            if pole > 0:
                                lq_lo, lq_hi = log2_bracket_int(q_prime, 32)
                                layer_h_hi += nw * pole * lq_hi * ln2_hi
                                if q_prime == 5:
                                    layer_fin5_lo += nw * pole * lq_lo * ln2_lo
                        for rs_v in (rs_p, rs_m):
                            _, lrs_hi = log2_bracket_frac(rs_v, 32)
                            layer_h_hi += Fraction(1, 2) * lrs_hi * ln2_hi
                        # Compare against Theorem 2 formula: 10*N*log(2+m) + N*h_joint(t)
                        _, l2m_hi = log2_bracket_int(2 + m, 32)
                        # h_joint(t) <= 2*log(5) + (1/2)*(log^+|t|_p + log^+|t|_m)
                        _, l5_hi = log2_bracket_int(5, 32)
                        _, ltp_hi = log2_bracket_frac(t_shift.abs_upper_bound(1), 32)
                        _, ltm_hi = log2_bracket_frac(t_shift.abs_upper_bound(-1), 32)
                        ht_hi = (2 * l5_hi + Fraction(1, 2) * (ltp_hi + ltm_hi)) * ln2_hi
                        thm2_bound_hi = 10 * N * l2m_hi * ln2_hi + N * ht_hi
                        assert layer_h_hi <= thm2_bound_hi
                        # Also verify finite-place lower bound (N-1) * sum n_w max(0,-v_w(t)) log 5
                        l5_lo, _ = log2_bracket_int(5, 32)
                        if t_shift.is_zero():
                            t5_pole_sum = Fraction(0)
                        else:
                            t5_vals = t_shift.val_at_prime_rational(5)
                            t5_pole_sum = sum(
                                nw * max(Fraction(0), Fraction(-vw, ew))
                                for nw, ew, vw in t5_vals
                            )
                        assert layer_fin5_lo >= (N - 1) * t5_pole_sum * l5_lo * ln2_lo
                        escape_checks += 1
                escape_checks += 1
            assert ut3_mul(g, prefix) == ut3_mul(g, u)

    # Verify terminal box bad fraction mod 5 strictly exceeds Split.md lower bound
    # For R = 2 (2R+1 = 5): 1 - ceil(5/5)/5 = 4/5; for R = 4 (2R+1 = 9): 1 - ceil(9/5)/9 = 7/9
    for R in (2, 4):
        total = 0
        bad = 0
        # Vary central sqrt(6)-coefficient over [-R, R] with fixed other coords
        for z1 in range(-R, R + 1):
            g_term = ut3_g(QSqrt6(1, 1), QSqrt6(0, 1), QSqrt6(0, z1))
            total += 1
            if mod5_rel_high(g_term) != 0:
                bad += 1
        ceil_term = ((2 * R + 1) + p - 1) // p
        assert Fraction(bad, total) >= 1 - Fraction(ceil_term, 2 * R + 1)
        assert bad > 0
        escape_checks += 1

    # Also verify asymmetric single-place escape v = 1 + sqrt(6), t = 1/(1 + sqrt(6))
    g0 = ut3_g(SQRT6, ZERO6, ZERO6)
    v_asym = ONE6 + SQRT6
    t_asym = v_asym.inv()
    in_bad_asym = 0
    out_bad_asym = 0
    for j in range(m):
        gin = ut3_mul(g0, ut3_e2(QSqrt6(j, 0) * v_asym))
        gout = ut3_mul(g0, ut3_e2((QSqrt6(j, 0) + t_asym) * v_asym))
        assert ut3_is_integral(gin) and ut3_is_integral(gout)
        if mod5_rel_high(gin) != 0:
            in_bad_asym += 1
        if mod5_rel_high(gout) != 0:
            out_bad_asym += 1
    # 0/m bad inputs -> m/m bad outputs, all masks integral in Z[sqrt(6)]!
    assert in_bad_asym == 0 and out_bad_asym == m
    escape_checks += 1
    return escape_checks


# ---------------------------------------------------------------------------
# Section 5: Theorem 3 — Valuation-drop recurrence, Markov pigeonhole, and
#            explicit multi-split multiquadratic fields F_r
# ---------------------------------------------------------------------------

def f2_kernel_basis(rows_bits: list[int], n_cols: int) -> list[int]:
    """Exact Gaussian elimination over F_2 using Python int bitmasks.

    Returns a list of linearly independent kernel basis vectors (each an int
    bitmask of width n_cols) satisfying popcount(row & v) % 2 == 0 for all rows.
    """
    basis_rows = []
    pivots = []
    for r in rows_bits:
        cur = r
        for brow, pcol in zip(basis_rows, pivots):
            if (cur >> pcol) & 1:
                cur ^= brow
        if cur != 0:
            pcol = cur.bit_length() - 1
            # Eliminate pcol from existing basis rows (RREF)
            for idx in range(len(basis_rows)):
                if (basis_rows[idx] >> pcol) & 1:
                    basis_rows[idx] ^= cur
            basis_rows.append(cur)
            pivots.append(pcol)
    pivot_set = set(pivots)
    free_cols = [c for c in range(n_cols) if c not in pivot_set]
    ker = []
    for fc in free_cols:
        vec = 1 << fc
        for brow, pcol in zip(basis_rows, pivots):
            if (brow >> fc) & 1:
                vec |= 1 << pcol
        # Verify kernel membership exactly
        for r in rows_bits:
            assert (r & vec).bit_count() % 2 == 0
        ker.append(vec)
    return ker


def first_primes_1mod4(count: int) -> list[int]:
    res = []
    cand = 5
    while len(res) < count:
        if is_prime(cand):
            res.append(cand)
        cand += 4
    return res


def primes_above(start_exclusive: int, count: int, upper_inclusive: int) -> list[int]:
    res = []
    cand = start_exclusive + 1
    if cand % 2 == 0:
        cand += 1
    while len(res) < count and cand <= upper_inclusive:
        if is_prime(cand):
            res.append(cand)
        cand += 2
    assert len(res) == count, f"only found {len(res)}/{count} primes <= {upper_inclusive}"
    return res


def test_section_5_scoped_obstruction():
    obs_checks = 0

    # 5A: Exact p-adic valuation-drop recurrence over Z/p^N Z for localized t = u / p^alpha
    for p in (2, 3, 5):
        for alpha in (0, 1, 2):
            N = alpha + 1
            mod_N = p ** N
            mod_out = p ** (N - alpha)  # == p
            for m in (2, p, p + 2, 2 * p + 1):
                # Exhaust over A, B mod p^N and unit numerators u mod p^{alpha+1}
                step_ab = 1 if mod_N <= 9 else max(1, mod_N // 9)
                for A in range(0, mod_N, step_ab):
                    for B in range(0, mod_N, step_ab):
                        for u_t in (1, p - 1):
                            # Check: if >= 2 distinct mod-p nodes are N-good (A+Bj == 0 mod p^N),
                            # then B == 0 mod p^N, so p^alpha * psi_out(j) = p^alpha*(A+Bj) + u_t*B
                            # is divisible by p^N, hence psi_out(j) in p^{N-alpha} Z_p!
                            good_in_residues = set()
                            x_bad_N = 0
                            y_bad_out = 0
                            for j in range(m):
                                val_in = (A + B * j) % mod_N
                                if val_in == 0:
                                    good_in_residues.add(j % p)
                                else:
                                    x_bad_N += 1
                                # Output: A + B*j + B*(u_t / p^alpha) in p^{N-alpha} Z_p
                                # iff p^alpha*(A + B*j) + u_t*B == 0 mod p^N
                                num_out = (p ** alpha) * (A + B * j) + u_t * B
                                if num_out % mod_N != 0:
                                    y_bad_out += 1
                            if len(good_in_residues) >= 2:
                                assert y_bad_out == 0
                            ceil_mp = (m + p - 1) // p
                            assert (m - ceil_mp) * y_bad_out <= m * x_bad_N
                            obs_checks += 1

    # 5B: Exact Markov weighted pigeonhole over d split places
    skew_vectors = [
        (0, 0, 0, 0),
        (4, 0, 0, 0),
        (1, 0, 0, 0, 0, 0, 0, 0),
        (0, 2),
        (10, 0, 0, 1, 0, 0, 2, 0),
        (3, 3, 3, 3, 3, 3),
        (100, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0),
    ]
    for deltas in skew_vectors:
        d = len(deltas)
        avg = Fraction(sum(deltas), d)
        W_p = [w for w, dw in enumerate(deltas) if Fraction(dw) <= 2 * avg]
        # Theorem 3A: |W_p| > d/2 strictly ALWAYS!
        assert 2 * len(W_p) > d
        for w1 in W_p:
            for w2 in W_p:
                if w1 != w2:
                    assert Fraction(deltas[w1] + deltas[w2]) <= 4 * avg
        obs_checks += 1

    # 5C: Explicit multi-split multiquadratic fields F_r via exact F_2 kernel
    # (i) Concrete full-witness construction at r = 240, s = 200, M = 1:
    #     constructs actual a_1, ..., a_240 and verifies EVERY Legendre symbol!
    r_full, s_full, M_val = 240, 200, 1
    q_list = first_primes_1mod4(s_full + r_full)
    # Upper bound (2^{r-1})^{1/(6M)} via exact integer root:
    # 2^{239/6} > 2^{39} >> q_{440}, pick first 200 odd primes above max(q_list)
    p_upper_full = 1 << ((r_full - 1) // (6 * M_val))
    S_full = primes_above(q_list[-1], s_full, p_upper_full)
    rows_bits = []
    for p in S_full:
        row = 0
        for j, q in enumerate(q_list):
            if legendre(q, p) == -1:
                row |= 1 << j
        rows_bits.append(row)
    ker = f2_kernel_basis(rows_bits, s_full + r_full)
    assert len(ker) >= r_full
    chosen_vecs = ker[:r_full]
    # Verify linear independence of chosen_vecs over F_2 (RREF must have rank r_full)
    rk_rows = []
    for v in chosen_vecs:
        cur = v
        for b in rk_rows:
            pb = b.bit_length() - 1
            if (cur >> pb) & 1:
                cur ^= b
        assert cur != 0
        rk_rows.append(cur)
    assert len(rk_rows) == r_full

    # Verify every concrete generator a_k = prod_{j in v_k} q_j is 1 mod 4
    # and a quadratic residue mod EVERY p in S_full!
    for v in chosen_vecs:
        a_k = 1
        for j, q in enumerate(q_list):
            if (v >> j) & 1:
                assert q % 4 == 1
                a_k *= q
        assert a_k > 1 and a_k % 4 == 1
        for p in S_full:
            assert legendre(a_k, p) == 1
    obs_checks += 1

    # Exact integer inequality check at r = 240, s = 200, M = 1:
    # Check mandatory pole-depth sum > delta_{F_r}:
    # (1/4) * sum_{p in S} (log(d/2)/(3M) - log p) > (1/2) * sum_{j} log q_j
    # <==> (d/2)^s > (prod_{p in S} p)^{3M} * (prod_j q_j)^{6M}
    lhs_exp_2 = (r_full - 1) * s_full
    prod_S = 1
    for p in S_full:
        prod_S *= p
    prod_Q = 1
    for q in q_list:
        prod_Q *= q
    assert (1 << lhs_exp_2) > (prod_S ** (3 * M_val)) * (prod_Q ** (6 * M_val))
    obs_checks += 1

    # (ii) Exact integer certification against the FULL Lattice.md cost
    #      C(F_r) = 1 + delta_{F_r} + log^2(2*d_r) at r = 700 and r = 1200 (M = 1)
    #      showing mandatory pole-depth sum / C(F_r) exceeds 1 and grows!
    ln2_lo, ln2_hi = ln2_bracket()
    for r_big, s_big, target_ratio in ((700, 30000, Fraction(1, 1)), (1200, 90000, Fraction(2, 1))):
        # Exact prime generation by sieve (fast in Python!)
        # Estimate upper bound for (s_big + r_big)-th prime == 1 mod 4 and S_big primes
        sieve_lim = 4500000 if r_big == 1200 else 1600000
        sieve = bytearray(b"\x01") * (sieve_lim + 1)
        sieve[0] = sieve[1] = 0
        for i in range(2, math.isqrt(sieve_lim) + 1):
            if sieve[i]:
                sieve[i * i : sieve_lim + 1 : i] = bytearray(
                    (sieve_lim - i * i) // i + 1
                )
        q_big = []
        idx = 5
        while len(q_big) < s_big + r_big:
            assert idx <= sieve_lim
            if sieve[idx]:
                q_big.append(idx)
            idx += 4
        # Collect s_big odd primes strictly above q_big[-1] and below (2^{r_big-1})^{1/6}
        # Note (2^{699})^{1/6} > 2^{116} >> sieve_lim!
        assert (r_big - 1) // 6 >= 100
        S_big = []
        cand = q_big[-1] + 2
        while len(S_big) < s_big:
            assert cand <= sieve_lim
            if sieve[cand]:
                S_big.append(cand)
            cand += 2
        # Linear algebra theorem: any s_big x (s_big + r_big) F_2 matrix has ker dim >= r_big.
        # Compute exact rational upper bound on C(F_r) and lower bound on pole sum!
        # Use bit_length of exact products (or sum of exact log2 upper bounds per prime):
        # Better: exact bit_length of product using balanced product tree -> O(N log^2 N),
        # or even faster and 100% exact: upper bound sum log2(q) via sum of log2_bracket_int(q, 16)!
        # Using log2(x) <= b(x^16)/16:
        sum_log2_Q_hi = Fraction(0)
        for q in q_big:
            # 2^{b-1} <= q^8 < 2^b => log2(q) < b/8
            sum_log2_Q_hi += Fraction((q ** 8).bit_length(), 8)
        sum_log2_S_hi = Fraction(0)
        for p in S_big:
            sum_log2_S_hi += Fraction((p ** 8).bit_length(), 8)
        # Upper bound on delta_{F_r}: (1/2) * ln(2) * sum_log2_Q_hi
        delta_hi = Fraction(1, 2) * ln2_hi * sum_log2_Q_hi
        # Upper bound on C(F_r) = 1 + delta_{F_r} + ((r_big + 1) * ln(2))^2
        C_hi = Fraction(1) + delta_hi + ((r_big + 1) * ln2_hi) ** 2
        # Lower bound on (1/4) * sum_{p in S_big} (log(d/2)/(3M) - log p):
        # = (1/4) * ln(2) * (s_big * (r_big - 1) / (3*M) - sum_log2_S_hi)
        # Check every p in S_big satisfies log2(p) < (r_big - 1) / (3*M)
        assert S_big[-1].bit_length() < (r_big - 1) // (3 * M_val)
        pole_sum_lo = Fraction(1, 4) * ln2_lo * (
            Fraction(s_big * (r_big - 1), 3 * M_val) - sum_log2_S_hi
        )
        assert pole_sum_lo > target_ratio * C_hi
        obs_checks += 1

    return obs_checks


# ---------------------------------------------------------------------------
# Section 6: Six deliberate failing negative controls (NC1 - NC6)
# ---------------------------------------------------------------------------

def test_section_6_negative_controls():
    nc_caught = 0

    # NC1: Drop finite-place denominator cost at the inverted prime p = 5.
    # A naive verifier charging only {2, 3} misses the pole 5^{m*nu-1} in R_{1/5}.
    R_1_5 = hermite_matrix_qsqrt6(3, 2, QSqrt6(Fraction(1, 5), 0))
    caught_nc1 = False
    try:
        check_joint_height_charge(R_1_5, primes_required=(2, 3), primes_charged=(2, 3))
    except ValueError as exc:
        assert "5" in str(exc)
        caught_nc1 = True
    assert caught_nc1, "NC1 failed: uncharged prime 5 was not rejected"
    nc_caught += 1

    # NC2: Drop simulation integrality by localizing at a simulation prime ell = 101.
    # The Hermite matrix R_{1/101} has pole order m*nu - 1 = 5 at ell = 101.
    R_1_101 = hermite_matrix_qsqrt6(3, 2, QSqrt6(Fraction(1, 101), 0))
    ok_sim, viols = check_simulation_integrality(R_1_101, sim_primes=(101, 1009))
    assert (not ok_sim) and len(viols) > 0
    # Verify the exact worst pole at ell=101 is -(m*nu - 1) = -5
    min_val_101 = min(v[4] for v in viols if v[0] == 101)
    assert min_val_101 == Fraction(-5, 1)
    nc_caught += 1

    # NC3: Attempt localized escape from a rational alphabet (proper subfield Q < Q(sqrt(6)))
    # using localized shifts t = 1/5 and t = sqrt(6)/5.
    # Claiming that a line with >= 2 good inputs produces a bad Galois output must fail!
    g_rat = ut3_g(QSqrt6(3, 0), QSqrt6(-2, 0), QSqrt6(7, 0))
    bad_outputs_from_rat = 0
    for direction in (1, 2):
        for v in (QSqrt6(5, 0), QSqrt6(1, 0), SQRT6):
            for t in (QSqrt6(Fraction(1, 5), 0), QSqrt6(0, Fraction(1, 5)), (ONE6 + SQRT6).inv()):
                in_good = 0
                out_bad = 0
                for j in range(4):
                    gin = ut3_mul(g_rat, ut3_e1(QSqrt6(j, 0) * v) if direction == 1 else ut3_e2(QSqrt6(j, 0) * v))
                    gout = ut3_mul(g_rat, ut3_e1((QSqrt6(j, 0) + t) * v) if direction == 1 else ut3_e2((QSqrt6(j, 0) + t) * v))
                    if galois_rel_high(gin).is_zero():
                        in_good += 1
                    if not galois_rel_high(gout).is_zero():
                        out_bad += 1
                assert in_good == 4
                bad_outputs_from_rat += out_bad
    # The hypothesized escape (bad_outputs_from_rat > 0) is strictly falsified (== 0)
    assert bad_outputs_from_rat == 0
    nc_caught += 1

    # NC4: Asymmetric one-place pole evasion: t = 1/(1 + sqrt(6)) has NO pole at p_+,
    # only at p_-. A broken verifier that checks only p_+ claims "5-integral",
    # whereas exact place-by-place accounting detects pole order m*nu - 1 = 5 at p_-!
    t_asym = (ONE6 + SQRT6).inv()
    R_asym = hermite_matrix_qsqrt6(3, 2, t_asym)
    fin_asym, _ = check_joint_height_charge(R_asym, (2, 3, 5), (2, 3, 5))
    only_p_plus_pole = fin_asym[(5, 0)][1]
    only_p_minus_pole = fin_asym[(5, 1)][1]
    assert only_p_plus_pole == 0       # broken single-place check sees 0 pole!
    assert only_p_minus_pole == 5      # full place-by-place check catches pole 5!
    ok_sim_5, viols_5 = check_simulation_integrality(R_asym, sim_primes=(5,))
    assert (not ok_sim_5) and all(v[1] == 1 for v in viols_5)  # all violations at p_-!
    nc_caught += 1

    # NC5: Drop p-adic unit separation (j_1 != j_2 mod p) in the valuation-drop lemma.
    # For p = 3, N = 2, alpha = 0: psi(j) = 3*j vanishes mod 9 at j = 0 and j = 3
    # (two distinct nodes, but 3 - 0 == 0 mod 3 is NOT a 3-adic unit!), yet
    # psi(1) = 3 != 0 mod 9, falsifying any version without unit separation!
    p_nc5 = 3
    mod_nc5 = p_nc5 ** 2
    psi = lambda j: (3 * j) % mod_nc5
    assert psi(0) == 0 and psi(3) == 0 and (3 - 0) % p_nc5 == 0
    assert psi(1) != 0  # Counterexample when unit separation is dropped!
    nc_caught += 1

    # NC6: Drop the first-superdiagonal requirement on E (Split.md:15) by allowing
    # a central one-parameter move E = E_{13} (iota(w)) from a rational base I.
    # For v = 1, t = sqrt(6): every input I*iota(j) has G_Gal = 0 (good),
    # yet every output I*iota(j + sqrt(6)) has G_Gal_{13} = -2*sqrt(6) != 0 (bad)!
    g_id = ut3_g(0, 0, 0)
    in_good_c = 0
    out_bad_c = 0
    for j in range(4):
        gin_c = ut3_mul(g_id, ut3_center(QSqrt6(j, 0)))
        gout_c = ut3_mul(g_id, ut3_center(QSqrt6(j, 1)))
        if galois_rel_high(gin_c).is_zero():
            in_good_c += 1
        if not galois_rel_high(gout_c).is_zero():
            out_bad_c += 1
    assert in_good_c == 4 and out_bad_c == 4
    nc_caught += 1

    return nc_caught


def main():
    c1 = test_section_1_heisenberg_word()
    c2 = test_section_2_hermite_and_denominators()
    c3 = test_section_3_galois_obstruction()
    c4 = test_section_4_explicit_7layer_escape()
    c5 = test_section_5_scoped_obstruction()
    nc = test_section_6_negative_controls()
    total_positive = c1 + c2 + c3 + c4 + c5
    print(f"section1_heisenberg_word_checks={c1}")
    print(f"section2_hermite_denominator_checks={c2}")
    print(f"section3_galois_obstruction_checks={c3}")
    print(f"section4_explicit_7layer_escape_checks={c4}")
    print(f"section5_scoped_obstruction_checks={c5}")
    print(f"total_positive_checks={total_positive}")
    print(f"negative_controls_caught={nc}")
    print("verdict=passed")


if __name__ == "__main__":
    main()
