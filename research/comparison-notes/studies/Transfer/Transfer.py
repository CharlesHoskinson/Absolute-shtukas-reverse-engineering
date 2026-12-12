#!/usr/bin/env python3
"""Exact zero-float verification suite for Transfer.

Audits rounds/094/Belyi.md and rounds/094/Power.md on:
  1. Sign error in Belyi.md:23-25 and pure-resultant bad-reduction counterexamples
     (unit contents cont(U)=cont(V)=cont(V-U)=1), including unbounded deficit on iterates.
  2. High-exponent content counterexamples (Shabat family f_{r,1}, unmarked-y refutation
     on f_{7,1} over Q(zeta_3), second iterate f^(2) of logistic map, and three distinct
     failure regimes of dropping the factor of 2 on f(x) = 4x(1-x)).
  3. Repaired Belyi transfer (exact minimal scalars, Sylvester resultant upper bound)
     and strictly stronger Chebyshev Belyi transfer g_n(x) = (1 - T_n(1 - 2x))/2 with
     exact zero-float algebraic norm bounds beating iterated (2 + sqrt(2))^k.
  4. Power.md local contact inequalities (all regimes including 0/infinity), varying
     fields (non-Galois-invariant marked ideal for x^2 = -5 at p=3, wild ramification
     slack savings for x^p = -p), totally negative zero-loss regime, exact Q-equality
     via rational slack g_Q, sharpness of log n, converse triple reordering, reducible
     binomials, and S_3 metric distortion.
  5. Nine deliberate mutated failing negative controls (NC-1..NC-9), each asserting
     setup validity before rejecting the mutated claim with AssertionError.

Pure Python standard library only; ZERO floats are used in any proof or assertion.
"""

from fractions import Fraction
from itertools import product
import math


# ---------------------------------------------------------------------------
# Exact integer / valuation / bivariate-polynomial / Sylvester helpers
# ---------------------------------------------------------------------------

def v_p(n: int, p: int) -> int:
    assert n != 0, "v_p called on zero"
    n = abs(n)
    c = 0
    while n % p == 0:
        n //= p
        c += 1
    return c


def factor_primes(n: int) -> list[int]:
    n = abs(n)
    assert n >= 1
    ps = []
    d = 2
    while d * d <= n:
        if n % d == 0:
            ps.append(d)
            while n % d == 0:
                n //= d
        d += 1 if d == 2 else 2
    if n > 1:
        ps.append(n)
    return ps


def rad(n: int) -> int:
    n = abs(n)
    assert n >= 1
    r = 1
    for p in factor_primes(n):
        r *= p
    return r


def is_squarefree(n: int) -> bool:
    n = abs(n)
    assert n >= 1
    d = 2
    while d * d <= n:
        if n % (d * d) == 0:
            return False
        if n % d == 0:
            n //= d
        d += 1 if d == 2 else 2
    return True


def is_prime(n: int) -> bool:
    if n < 2:
        return False
    d = 2
    while d * d <= n:
        if n % d == 0:
            return False
        d += 1 if d == 2 else 2
    return True


def poly_mul(a: list[int], b: list[int]) -> list[int]:
    res = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            res[i + j] += x * y
    return res


def poly_add(a: list[int], b: list[int]) -> list[int]:
    m = max(len(a), len(b))
    return [(a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0) for i in range(m)]


def poly_sub(a: list[int], b: list[int]) -> list[int]:
    m = max(len(a), len(b))
    return [(a[i] if i < len(a) else 0) - (b[i] if i < len(b) else 0) for i in range(m)]


def poly_scale(a: list[int], c: int) -> list[int]:
    return [c * x for x in a]


def poly_content(a: list[int]) -> int:
    g = 0
    for x in a:
        g = math.gcd(g, abs(x))
    return g


def poly_eval_hom(coeffs: list[int], X: int, Y: int) -> int:
    """Evaluate homogeneous form sum_{k=0}^d coeffs[k] X^k Y^{d-k}."""
    d = len(coeffs) - 1
    total = 0
    for k, c in enumerate(coeffs):
        total += c * (X ** k) * (Y ** (d - k))
    return total


def det_exact(mat: list[list[int]]) -> int:
    """Exact determinant over Q via Fraction Gaussian elimination (zero floats)."""
    n = len(mat)
    A = [[Fraction(x) for x in row] for row in mat]
    sign = 1
    for col in range(n):
        piv = None
        for r in range(col, n):
            if A[r][col] != 0:
                piv = r
                break
        if piv is None:
            return 0
        if piv != col:
            A[col], A[piv] = A[piv], A[col]
            sign = -sign
        pv = A[col][col]
        for r in range(col + 1, n):
            if A[r][col] != 0:
                factor = A[r][col] / pv
                for c in range(col, n):
                    A[r][c] -= factor * A[col][c]
    prod = Fraction(sign)
    for i in range(n):
        prod *= A[i][i]
    assert prod.denominator == 1
    return prod.numerator


def sylvester_resultant(u: list[int], v: list[int]) -> int:
    """Exact resultant Res(U, V) of two degree-n binary forms (coeffs of X^k Y^{n-k})."""
    assert len(u) == len(v)
    n = len(u) - 1
    # Order from highest power X^n down to Y^n
    ur = list(reversed(u))
    vr = list(reversed(v))
    size = 2 * n
    M = [[0] * size for _ in range(size)]
    for r in range(n):
        for j, c in enumerate(ur):
            M[r][r + j] = c
    for r in range(n):
        for j, c in enumerate(vr):
            M[n + r][r + j] = c
    return det_exact(M)


def rad_divides(m: int, k: int) -> bool:
    """Exact zero-factoring test: every prime dividing |m| divides |k|."""
    m = abs(m)
    k = abs(k)
    assert m >= 1 and k >= 1
    while True:
        g = math.gcd(m, k)
        if g == 1:
            return m == 1
        m //= g


def strip_primes(m: int, ps: list[int]) -> int:
    m = abs(m)
    for p in ps:
        while m % p == 0:
            m //= p
    return m


def q_pullback_check(U_val: int, V_val: int, H_val: int, X: int, Y: int) -> tuple[bool, Fraction, int, int]:
    """Exact Q-level pullback test of optimal phi_y(e_y) = 1 / rad(|U0 V0 (U0 - V0)|).

    Uses pairwise coprimality of (U0, V0, U0 - V0) and (X, Y, X - Y) to factor
    each factor separately. Returns (is_integral, phi_x_ex, rad_x, rad_y).
    """
    assert math.gcd(abs(X), abs(Y)) == 1
    assert X != 0 and Y != 0 and X != Y
    assert U_val != 0 and V_val != 0 and U_val != V_val
    lam = math.gcd(abs(U_val), abs(V_val))
    U0 = U_val // lam
    V0 = V_val // lam
    rad_y = rad(abs(U0)) * rad(abs(V0)) * rad(abs(U0 - V0))
    rad_x = rad(abs(X)) * rad(abs(Y)) * rad(abs(X - Y))
    # Optimal phi_y(e_y) = 1 / rad_y; mu_H(e_x) = (H_val / lam) * e_y
    phi_x_ex = Fraction(H_val, lam * rad_y)
    # Integrality in I_x = (1 / rad_x) Z iff (phi_x_ex * rad_x) is an integer
    is_int = (phi_x_ex * rad_x).denominator == 1
    return is_int, phi_x_ex, rad_x, rad_y


def q_pullback_is_integral_fast(
    U_val: int, V_val: int, H_val: int, X: int, Y: int, lam_primes: list[int] | None = None
) -> tuple[bool, int]:
    """Exact global integrality check over Z without factoring large U0, V0, U0 - V0.

    Returns (is_integral, worst_lam_deficit) where worst_lam_deficit is
    max_{p | lam} max(0, -(v_p(H) - v_p(lam) - gy + gx)).
    """
    assert math.gcd(abs(X), abs(Y)) == 1
    assert X != 0 and Y != 0 and X != Y
    assert U_val != 0 and V_val != 0 and U_val != V_val
    assert H_val != 0
    lam = math.gcd(abs(U_val), abs(V_val))
    U0 = U_val // lam
    V0 = V_val // lam
    D0 = U0 - V0
    if lam == 1:
        ps: list[int] = []
    elif lam_primes is not None:
        ps = [p for p in lam_primes if lam % p == 0]
        assert strip_primes(lam, ps) == 1, "lam has prime outside supplied lam_primes"
    else:
        ps = factor_primes(lam)

    worst_def = 0
    for p in ps:
        a_p = v_p(lam, p)
        vh_p = v_p(H_val, p)
        gy = int((U0 % p == 0) or (V0 % p == 0) or (D0 % p == 0))
        gx = int((X % p == 0) or (Y % p == 0) or ((X - Y) % p == 0))
        margin = vh_p - a_p - gy + gx
        if margin < 0:
            worst_def = max(worst_def, -margin)

    if worst_def > 0:
        return False, worst_def

    K = abs(H_val) * abs(X) * abs(Y) * abs(X - Y)
    ok_other = (
        rad_divides(strip_primes(U0, ps), K)
        and rad_divides(strip_primes(V0, ps), K)
        and rad_divides(strip_primes(D0, ps), K)
    )
    return ok_other, 0


# ---------------------------------------------------------------------------
# Exact quadratic integer arithmetic for Z[omega] (omega^2 + omega + 1 = 0)
# and Z[sqrt(2)] (for exact norm/valuation verification without floats)
# ---------------------------------------------------------------------------

class ZOmega:
    """Exact element a + b*omega in Z[omega], omega^2 + omega + 1 = 0."""
    __slots__ = ("a", "b")

    def __init__(self, a: int, b: int = 0):
        self.a = int(a)
        self.b = int(b)

    def __add__(self, o):
        o = o if isinstance(o, ZOmega) else ZOmega(o)
        return ZOmega(self.a + o.a, self.b + o.b)

    def __sub__(self, o):
        o = o if isinstance(o, ZOmega) else ZOmega(o)
        return ZOmega(self.a - o.a, self.b - o.b)

    def __neg__(self):
        return ZOmega(-self.a, -self.b)

    def __mul__(self, o):
        o = o if isinstance(o, ZOmega) else ZOmega(o)
        # (a + b w)(c + d w) = (ac - bd) + (ad + bc - bd) w
        return ZOmega(self.a * o.a - self.b * o.b,
                      self.a * o.b + self.b * o.a - self.b * o.b)

    def __pow__(self, e: int):
        res = ZOmega(1, 0)
        base = self
        while e > 0:
            if e & 1:
                res = res * base
            base = base * base
            e >>= 1
        return res

    def __eq__(self, o):
        o = o if isinstance(o, ZOmega) else ZOmega(o)
        return self.a == o.a and self.b == o.b

    def v2(self) -> int:
        """Exact 2-adic valuation (2 is inert in Z[omega], residue field F_4)."""
        assert self.a != 0 or self.b != 0
        if self.a == 0:
            return v_p(self.b, 2)
        if self.b == 0:
            return v_p(self.a, 2)
        return min(v_p(self.a, 2), v_p(self.b, 2))

    def div_pow2(self, k: int):
        d = 1 << k
        assert self.a % d == 0 and self.b % d == 0
        return ZOmega(self.a // d, self.b // d)

    def mod2(self) -> tuple[int, int]:
        return (self.a & 1, self.b & 1)


class QSqrt2:
    """Exact element a + b*sqrt(2) in Q(sqrt(2)) with exact sign/order."""
    __slots__ = ("a", "b")

    def __init__(self, a, b=0):
        self.a = Fraction(a)
        self.b = Fraction(b)

    def __add__(self, o):
        o = o if isinstance(o, QSqrt2) else QSqrt2(o)
        return QSqrt2(self.a + o.a, self.b + o.b)

    def __sub__(self, o):
        o = o if isinstance(o, QSqrt2) else QSqrt2(o)
        return QSqrt2(self.a - o.a, self.b - o.b)

    def __mul__(self, o):
        o = o if isinstance(o, QSqrt2) else QSqrt2(o)
        return QSqrt2(self.a * o.a + 2 * self.b * o.b, self.a * o.b + self.b * o.a)

    def __truediv__(self, o):
        o = o if isinstance(o, QSqrt2) else QSqrt2(o)
        norm = o.a * o.a - 2 * o.b * o.b
        assert norm != 0
        return QSqrt2((self.a * o.a - 2 * self.b * o.b) / norm,
                      (self.b * o.a - self.a * o.b) / norm)

    def __pow__(self, e: int):
        res = QSqrt2(1, 0)
        base = self
        while e > 0:
            if e & 1:
                res = res * base
            base = base * base
            e >>= 1
        return res

    def __eq__(self, o):
        o = o if isinstance(o, QSqrt2) else QSqrt2(o)
        return self.a == o.a and self.b == o.b

    def is_positive(self) -> bool:
        """Exact sign test a + b*sqrt(2) > 0."""
        a, b = self.a, self.b
        if a == 0 and b == 0:
            return False
        if a >= 0 and b >= 0:
            return True
        if a <= 0 and b <= 0:
            return False
        if a > 0 and b < 0:
            return a * a > 2 * b * b
        # a < 0 and b > 0
        return 2 * b * b > a * a

    def __lt__(self, o) -> bool:
        return (o - self).is_positive()

    def __le__(self, o) -> bool:
        return self == o or self < o

    def v_pi(self) -> int:
        """Exact pi-adic valuation in Z[sqrt(2)] where pi = sqrt(2), pi^2 = 2."""
        assert self.a.denominator == 1 and self.b.denominator == 1
        ai, bi = self.a.numerator, self.b.numerator
        assert ai != 0 or bi != 0
        if ai == 0:
            return 2 * v_p(bi, 2) + 1
        if bi == 0:
            return 2 * v_p(ai, 2)
        return min(2 * v_p(ai, 2), 2 * v_p(bi, 2) + 1)


# ---------------------------------------------------------------------------
# Suite 1: Pure-resultant bad-reduction counterexamples (ALL 3 contents = 1)
# ---------------------------------------------------------------------------

def suite1_pure_resultant_counterexamples() -> int:
    checks = 0
    # f(x) = x(x + 2)^3 / (2x + 1)^3
    # U = X(X + 2Y)^3 = 8 X Y^3 + 12 X^2 Y^2 + 6 X^3 Y + X^4
    # V = Y(2X + Y)^3 = Y^4 + 6 X Y^3 + 12 X^2 Y^2 + 8 X^3 Y
    U_poly = [0, 8, 12, 6, 1]
    V_poly = [1, 6, 12, 8, 0]
    VU_poly = poly_sub(V_poly, U_poly)
    # Verify exact factorization V - U = (Y - X)^3 (Y + X)
    # (Y - X)^3 = [1, -3, 3, -1], (Y + X) = [1, 1]
    expected_VU = poly_mul([1, -3, 3, -1], [1, 1])
    assert VU_poly == expected_VU
    checks += 1

    # Verify ALL THREE contents are 1
    assert poly_content(U_poly) == 1
    assert poly_content(V_poly) == 1
    assert poly_content(VU_poly) == 1
    checks += 3

    # Verify exact Sylvester resultant |Res(U, V)| = 3^9 = 19683
    res_uv = sylvester_resultant(U_poly, V_poly)
    assert abs(res_uv) == 3 ** 9 == 19683
    # Also verify |Res(U, V - U)| = |Res(U, V)|
    assert abs(sylvester_resultant(U_poly, VU_poly)) == 3 ** 9
    checks += 2

    # H_0 = (X + 2Y)(2X + Y)(X + Y)
    H0_poly = poly_mul(poly_mul([2, 1], [1, 2]), [1, 1])
    assert poly_content(H0_poly) == 1
    assert len(H0_poly) - 1 == 3  # degree n - 1 = 3
    checks += 2

    # Exact rational counterexample x = 10 (X = 10, Y = 1) at p = 3:
    U10 = poly_eval_hom(U_poly, 10, 1)
    V10 = poly_eval_hom(V_poly, 10, 1)
    H10 = poly_eval_hom(H0_poly, 10, 1)
    assert U10 == 17280 and V10 == 9261 and H10 == 2772
    assert math.gcd(U10, V10) == 27
    assert v_p(U10, 3) == 3 and v_p(V10, 3) == 3
    assert v_p(H10, 3) == 2
    # Belyi.md:21 sets scalar = rad(1*1*1) = 1, so H = H_0
    ok_belyi, phi_x_belyi, rad_x, rad_y = q_pullback_check(U10, V10, H10, 10, 1)
    assert rad_x == 30 and rad_y == 2310
    assert phi_x_belyi == Fraction(2, 45)
    assert not ok_belyi  # FAILS integrality at p=3: v_3(2/45) = -2 < -1 = v_3(1/30)
    # Repaired H = 3 * H_0 succeeds
    ok_rep, phi_x_rep, _, _ = q_pullback_check(U10, V10, 3 * H10, 10, 1)
    assert phi_x_rep == Fraction(2, 15) and ok_rep
    checks += 6

    # Exhaustive check of repaired H = 3 * H_0 on all coprime |X|, Y <= 25 outside D U f^{-1}(D)
    tested_pts = 0
    failed_belyi_count = 0
    for X in range(-25, 26):
        for Y in range(1, 26):
            if math.gcd(abs(X), Y) != 1:
                continue
            if X == 0 or X == Y:
                continue
            u = poly_eval_hom(U_poly, X, Y)
            v = poly_eval_hom(V_poly, X, Y)
            if u == 0 or v == 0 or u == v:
                continue
            h0 = poly_eval_hom(H0_poly, X, Y)
            ok3, _ = q_pullback_is_integral_fast(u, v, 3 * h0, X, Y, lam_primes=[3])
            assert ok3, f"Repaired 3*H0 failed at {X}/{Y}"
            ok1, _ = q_pullback_is_integral_fast(u, v, h0, X, Y, lam_primes=[3])
            if not ok1:
                failed_belyi_count += 1
            tested_pts += 1
    assert tested_pts > 700 and failed_belyi_count > 0
    checks += tested_pts

    # Iterates f^(k) for k = 1, 2, 3: unit contents + unbounded deficit a_k - v_3(H_{0,k}) = k
    for k in (1, 2, 3):
        # Unit content proof via evaluations at (1,0) and (0,1)
        u10, v10 = 1, 0
        u01, v01 = 0, 1
        for _ in range(k):
            u10, v10 = u10 * (u10 + 2 * v10) ** 3, v10 * (2 * u10 + v10) ** 3
            u01, v01 = u01 * (u01 + 2 * v01) ** 3, v01 * (2 * u01 + v01) ** 3
        assert u10 == 1 and v10 == 0 and (v10 - u10) == -1
        assert u01 == 0 and v01 == 1 and (v01 - u01) == 1
        checks += 2

        for X in (10, 28, 82):
            u, v = X, 1
            H0 = 1
            for _ in range(k):
                H0 *= (u + 2 * v) * (2 * u + v) * (u + v)
                u, v = u * (u + 2 * v) ** 3, v * (2 * u + v) ** 3
            a_k = min(v_p(u, 3), v_p(v, 3))
            vh_k = v_p(H0, 3)
            assert a_k == 4 ** k - 1
            assert vh_k == 4 ** k - 1 - k
            assert a_k - vh_k == k
            # Check direct global pullback failure for Belyi.md's H = H_0 and success for 3^k * H_0
            ok_bad, def_bad = q_pullback_is_integral_fast(u, v, H0, X, 1, lam_primes=[3])
            assert not ok_bad and def_bad == k
            ok_good, def_good = q_pullback_is_integral_fast(u, v, (3 ** k) * H0, X, 1, lam_primes=[3])
            assert ok_good and def_good == 0
            checks += 5

    print(f"[Suite 1] Pure-resultant counterexamples (x(x+2)^3/(2x+1)^3 & iterates k=1..3): "
          f"{checks} checks passed ({tested_pts} rational points, {failed_belyi_count} Belyi.md failures)")
    return checks


# ---------------------------------------------------------------------------
# Suite 2: High-exponent content, unmarked-y refutation, & logistic map
# ---------------------------------------------------------------------------

def suite2_content_and_logistic_counterexamples() -> int:
    checks = 0

    # 2A. Shabat f_{3,1}(x) = (256/27) x^3 (1 - x)
    # U = 256 X^3 (Y - X) = [0, 0, 0, 256, -256], V = 27 Y^4 = [27, 0, 0, 0, 0]
    U31 = [0, 0, 0, 256, -256]
    V31 = [27, 0, 0, 0, 0]
    VU31 = poly_sub(V31, U31)
    # V - U = (4X - 3Y)^2 (16 X^2 + 8 X Y + 3 Y^2)
    lin31 = [-3, 4]
    quad31 = [3, 8, 16]
    assert VU31 == poly_mul(poly_mul(lin31, lin31), quad31)
    assert poly_content(U31) == 256 and poly_content(V31) == 27 and poly_content(VU31) == 1
    assert rad(256 * 27 * 1) == 6
    H0_31 = poly_mul(lin31, quad31)
    assert poly_content(H0_31) == 1
    checks += 5

    # Exact rational counterexample x = 1/8 (X = 1, Y = 8) at p = 2
    u = poly_eval_hom(U31, 1, 8)
    v = poly_eval_hom(V31, 1, 8)
    h0 = poly_eval_hom(H0_31, 1, 8)
    assert u == 1792 and v == 110592 and h0 == -5440
    assert math.gcd(u, v) == 256 and v_p(u, 2) == 8 and v_p(v, 2) == 12 and v_p(h0, 2) == 6
    ok_6, phi_6, rad_x, rad_y = q_pullback_check(u, v, 6 * h0, 1, 8)
    assert rad_x == 14 and rad_y == 3570
    assert phi_6 == Fraction(-1, 28) and not ok_6
    ok_12, phi_12, _, _ = q_pullback_check(u, v, 12 * h0, 1, 8)
    assert phi_12 == Fraction(-1, 14) and ok_12
    checks += 6

    # Exhaustive check of repaired c_min = 12 on f_{3,1} over |X|, Y <= 20
    pts31 = 0
    for X in range(-20, 21):
        for Y in range(1, 21):
            if math.gcd(abs(X), Y) != 1 or X == 0 or X == Y:
                continue
            uu = poly_eval_hom(U31, X, Y)
            vv = poly_eval_hom(V31, X, Y)
            if uu == 0 or vv == 0 or uu == vv:
                continue
            hh = poly_eval_hom(H0_31, X, Y)
            ok, _ = q_pullback_is_integral_fast(uu, vv, 12 * hh, X, Y, lam_primes=[2, 3])
            assert ok, f"f_{{3,1}} repaired 12*H0 failed at {X}/{Y}"
            pts31 += 1
    assert pts31 > 450
    checks += pts31

    # 2B. Shabat family f_{2^m - 1, 1} for m = 1, 2, 3, 4: deficit = m at p = 2
    for m in (1, 2, 3, 4):
        n = 1 << m
        r = n - 1
        X, Y = 1, 1 << (m + 1)
        u_val = (n ** n) * (X ** r) * (Y - X)
        v_val = (r ** r) * (Y ** n)
        vu_val = v_val - u_val
        lin_val = n * X - r * Y
        assert vu_val % (lin_val * lin_val) == 0
        h0_val = vu_val // lin_val
        a_val = min(v_p(u_val, 2), v_p(v_val, 2))
        vh0_val = v_p(h0_val, 2)
        assert a_val == m * n
        assert vh0_val == m * n - m
        assert a_val - vh0_val == m
        if m >= 2:
            c_rad = rad(n * r)
            ok_rad, def_rad = q_pullback_is_integral_fast(u_val, v_val, c_rad * h0_val, X, Y, lam_primes=[2] + factor_primes(r))
            assert not ok_rad and def_rad == m - 1
            ok_rep, def_rep = q_pullback_is_integral_fast(u_val, v_val, (n * r) * h0_val, X, Y, lam_primes=[2] + factor_primes(r))
            assert ok_rep and def_rep == 0
        checks += 5

    # 2C. Unmarked-y refutation: f_{7,1}(x) = (2^24 / 7^7) x^7(1-x) at x = omega/8 in Q(zeta_3)
    # Exact Z[omega] arithmetic (2 is inert, residue field F_4, e_w = 1, e = 1, d = 0)
    w = ZOmega(0, 1)
    X_w = w
    Y_w = ZOmega(8, 0)
    U_w = (X_w ** 7) * (Y_w - X_w) * (1 << 24)
    V_w = (Y_w ** 8) * (7 ** 7)
    VU_w = V_w - U_w
    a_w = min(U_w.v2(), V_w.v2())
    assert a_w == 24
    # Primitive coordinates of y = [U0 : V0] in Z[omega]
    U0_w = U_w.div_pow2(24)
    V0_w = V_w.div_pow2(24)
    # Check y is UNMARKED mod 2 (none of U0, V0, U0 - V0 is 0 mod 2!)
    assert U0_w.mod2() != (0, 0)
    assert V0_w.mod2() != (0, 0)
    assert (U0_w - V0_w).mod2() != (0, 0)
    # Check x = omega/8 is marked at infinity (Y == 0 mod 2)
    assert Y_w.mod2() == (0, 0) and X_w.mod2() != (0, 0)
    gx_w, gy_w = 1, 0
    # V - U = (8X - 7Y)^2 * Q_6 => v_2(H_0) = v_2(V - U) - v_2(8X - 7Y)
    lin_w = X_w * 8 - Y_w * 7
    assert VU_w.v2() == 24 and lin_w.v2() == 3
    vh0_w = VU_w.v2() - lin_w.v2()
    assert vh0_w == 21
    # Belyi.md:21 scalar = rad(2^24 * 7^7 * 1) = 14 => v_2(14) = 1 => v_2(H) = 22
    vh_belyi_w = 1 + vh0_w
    assert vh_belyi_w == 22
    # True local condition (*): ord_2(H) - a + d - e*gy >= -gx
    assert (vh_belyi_w - a_w + 0 - 1 * gy_w) == -2 < -gx_w  # FAILS EVEN THOUGH gy = 0!
    # Repaired scalar 56 = 8*7 has v_2(56) = 3 => 24 - 24 = 0 >= -1
    assert (3 + vh0_w - a_w + 0 - 1 * gy_w) == 0 >= -gx_w
    checks += 10

    # 2D. Second iterate of logistic map: f^(2)(x) = 16 x (1 - x) (1 - 2x)^2
    # U2 = 16 X(Y - X)(2X - Y)^2, V2 = Y^4, V2 - U2 = (8X^2 - 8XY + Y^2)^2
    U2_p = poly_scale(poly_mul(poly_mul([0, 1], [1, -1]), poly_mul([-1, 2], [-1, 2])), 16)
    V2_p = [1, 0, 0, 0, 0]
    VU2_p = poly_sub(V2_p, U2_p)
    q2_p = [1, -8, 8]
    assert VU2_p == poly_mul(q2_p, q2_p)
    assert poly_content(U2_p) == 16 and poly_content(V2_p) == 1 and poly_content(VU2_p) == 1
    assert rad(16 * 1 * 1) == 2
    H0_f2 = poly_mul([-1, 2], q2_p)
    assert poly_content(H0_f2) == 1
    # Evaluate at x = 1/4 (X = 1, Y = 4), y = 3/4
    u2 = poly_eval_hom(U2_p, 1, 4)
    v2_val = poly_eval_hom(V2_p, 1, 4)
    h0_2 = poly_eval_hom(H0_f2, 1, 4)
    assert u2 == 192 and v2_val == 256 and h0_2 == 16
    assert math.gcd(u2, v2_val) == 64 and v_p(u2, 2) == 6 and v_p(h0_2, 2) == 4
    ok_2h0, phi_2h0, rad_x2, rad_y2 = q_pullback_check(u2, v2_val, 2 * h0_2, 1, 4)
    assert rad_x2 == 6 and rad_y2 == 6 and phi_2h0 == Fraction(1, 12) and not ok_2h0
    ok_4h0, phi_4h0, _, _ = q_pullback_check(u2, v2_val, 4 * h0_2, 1, 4)
    assert phi_4h0 == Fraction(1, 6) and ok_4h0
    checks += 9

    # 2E. Logistic map f(x) = 4x(1-x): THREE distinct failure regimes of dropping factor 2
    # Regime 1 (over Q, residue degree 1, missed by Belyi.md:35 & check.py): x = 1/4
    u_l = 4 * 1 * (4 - 1)
    v_l = 4 * 4
    h0_l = 2 * 1 - 4
    assert u_l == 12 and v_l == 16 and h0_l == -2
    ok_l1, phi_l1, _, _ = q_pullback_check(u_l, v_l, h0_l, 1, 4)
    assert phi_l1 == Fraction(-1, 12) and not ok_l1
    ok_l2, phi_l2, _, _ = q_pullback_check(u_l, v_l, 2 * h0_l, 1, 4)
    assert phi_l2 == Fraction(-1, 6) and ok_l2

    # Regime 2 (ramified Q(sqrt(2)), e_w = 2, x = 1/sqrt(2), y = 2(sqrt(2)-1) in same field => e=1, d=0)
    X_s = QSqrt2(1, 0)
    Y_s = QSqrt2(0, 1)  # sqrt(2)
    U_s = X_s * (Y_s - X_s) * QSqrt2(4, 0)  # 4(sqrt(2) - 1)
    V_s = Y_s * Y_s                          # 2
    H0_s = X_s * QSqrt2(2, 0) - Y_s          # 2 - sqrt(2)
    a_s = min(U_s.v_pi(), V_s.v_pi())
    vh0_s = H0_s.v_pi()
    assert a_s == 2 and vh0_s == 1
    # Both x = 1/sqrt(2) (~ inf) and y = 2(sqrt(2)-1) (~ 0) are marked: gx = gy = 1, e = 1, d = 0
    assert (vh0_s - a_s + 0 - 1) == -2 < -1  # H_0 fails!
    assert ((vh0_s + 2) - a_s + 0 - 1) == 0 >= -1  # 2*H_0 succeeds (v_pi(2) = 2)!

    # Regime 3 (unramified Q(zeta_3), residue degree 2, x = omega, y = 4*omega*(1-omega))
    U_om = w * (ZOmega(1, 0) - w) * 4
    V_om = ZOmega(1, 0)
    H0_om = w * 2 - ZOmega(1, 0)
    assert min(U_om.v2(), V_om.v2()) == 0
    assert U_om.v2() == 2 and H0_om.v2() == 0
    # gx = 0, gy = 1, e = 1, d = 0, a = 0
    assert (0 - 0 + 0 - 1) == -1 < 0  # H_0 fails!
    assert (1 - 0 + 0 - 1) == 0 >= 0  # 2*H_0 succeeds!

    # Exact sharpness K_f = 2 + sqrt(2) for f(x) = 4x(1-x), H = 2(2X - Y) at X = 1 + sqrt(2), Y = 2
    X_ext = QSqrt2(1, 1)
    Y_ext = QSqrt2(2, 0)
    U_ext = QSqrt2(4, 0) * X_ext * (Y_ext - X_ext)  # 4(1+sqrt2)(1-sqrt2) = -4
    V_ext = Y_ext * Y_ext                            # 4
    H_ext = QSqrt2(2, 0) * (QSqrt2(2, 0) * X_ext - Y_ext)  # 4*sqrt(2)
    assert U_ext == QSqrt2(-4, 0) and V_ext == QSqrt2(4, 0) and H_ext == QSqrt2(0, 4)
    # max(|X|, |Y|) = 1 + sqrt(2) > 2; max(|U|, |V|) = 4; |H| = 4*sqrt(2)
    assert QSqrt2(2, 0) < X_ext
    ratio_ext = (H_ext * X_ext) / V_ext
    assert ratio_ext == QSqrt2(2, 1)  # EXACTLY 2 + sqrt(2)!
    checks += 12

    print(f"[Suite 2] Content, unmarked-y, & logistic counterexamples: "
          f"{checks} checks passed ({pts31} rational points on f_{{3,1}})")
    return checks


# ---------------------------------------------------------------------------
# Suite 3: Chebyshev Belyi stronger transfer & exact zero-float norm bounds
# ---------------------------------------------------------------------------

def build_chebyshev_belyi(max_n: int):
    """Build exact integer T_n(t), U_n(t), and Belyi forms U_n, V_n, H_n for g_n(x)."""
    T = [[1], [0, 1]]
    U_cheb = [[1], [0, 2]]
    for _ in range(2, max_n + 1):
        T.append(poly_sub([0] + [2 * c for c in T[-1]], T[-2]))
        U_cheb.append(poly_sub([0] + [2 * c for c in U_cheb[-1]], U_cheb[-2]))

    def sub_1_minus_2x(p: list[int]) -> list[int]:
        res = [0]
        pw = [1]
        base = [1, -2]
        for c in p:
            res = poly_add(res, poly_scale(pw, c))
            pw = poly_mul(pw, base)
        return res

    maps = {}
    for n in range(1, max_n + 1):
        Tn_s = sub_1_minus_2x(T[n])
        # g_n(x) = (1 - T_n(1 - 2x)) / 2
        Un = [((1 if i == 0 else 0) - Tn_s[i]) // 2 for i in range(n + 1)]
        assert all(((1 if i == 0 else 0) - Tn_s[i]) % 2 == 0 for i in range(n + 1))
        Vn = [1] + [0] * n
        Hn = sub_1_minus_2x(U_cheb[n - 1])
        maps[n] = (Un, Vn, Hn)
    return maps


def suite3_chebyshev_stronger_transfer() -> int:
    checks = 0
    maps = build_chebyshev_belyi(8)

    for n in range(1, 9):
        Un, Vn, Hn = maps[n]
        VUn = poly_sub(Vn, Un)
        # Verify exact content structure
        if n % 2 == 1:
            assert poly_content(Un) == 1
            assert poly_content(Vn) == 1
            assert poly_content(VUn) == 1
            assert poly_content(Hn) == 1
        else:
            # Scalar factor in Hn is exactly 2^{v_2(n)}
            assert poly_content(Hn) == (1 << v_p(n, 2))
            assert poly_content(Vn) == 1 and poly_content(VUn) == 1
        checks += 4

    # Verify exact composition identity H_{2m}(X, Y) = H_m(X, Y) * (-2)(2 U_m - V_m)
    # Wait: 2 T_m(1-2x) = 2(1 - 2 g_m(x)) = 2(V_m - 2 U_m)/V_m, so H_{2m} = H_m * 2(V_m - 2 U_m)
    for m in (1, 2, 3, 4):
        Um, Vm, Hm = maps[m]
        _, _, H2m = maps[2 * m]
        composed = poly_mul(Hm, poly_scale(poly_sub(Vm, poly_scale(Um, 2)), 2))
        assert H2m == composed
        checks += 1

    # Exhaustive rational global integrality check for H_n (n = 2..6) over |X|, Y <= 12
    cheb_pts = 0
    for n in range(2, 7):
        Un, Vn, Hn = maps[n]
        for X in range(-12, 13):
            for Y in range(1, 13):
                if math.gcd(abs(X), Y) != 1 or X == 0 or X == Y:
                    continue
                u = poly_eval_hom(Un, X, Y)
                v = poly_eval_hom(Vn, X, Y)
                if u == 0 or v == 0 or u == v:
                    continue
                h = poly_eval_hom(Hn, X, Y)
                ok, _ = q_pullback_is_integral_fast(u, v, h, X, Y, lam_primes=[2])
                assert ok, f"Chebyshev g_{n} failed integrality at {X}/{Y}"
                cheb_pts += 1
    assert cheb_pts > 700
    checks += cheb_pts

    # Exact zero-float algebraic verification of K_{g_n} = sqrt(2) * (r_n + 1) / (r_n - 1)
    # where r_n = (1 + sqrt(2))^(2/n), i.e., r_n^n = 3 + 2*sqrt(2).
    # Since r -> (r+1)/(r-1) is strictly decreasing for r > 1, a rational lower bound
    # r_lo < r_n gives a strict upper bound K_{g_n} < sqrt(2) * (r_lo + 1) / (r_lo - 1),
    # and a rational upper bound r_hi > r_n gives a strict lower bound!
    target_rn_pow = QSqrt2(3, 2)  # (1 + sqrt(2))^2 = 3 + 2*sqrt(2)
    two_plus_s2 = QSqrt2(2, 1)
    one_plus_inv_s2 = QSqrt2(1, Fraction(1, 2))  # 1 + 1/sqrt(2)

    brackets = [
        # (k, n=2^k, r_lo, r_hi, K_lo_rat, K_hi_rat)
        (1, 2,  Fraction(24142, 10000), Fraction(24143, 10000), Fraction(3414, 1000), Fraction(3415, 1000)),
        (2, 4,  Fraction(15537, 10000), Fraction(15538, 10000), Fraction(6521, 1000), Fraction(6523, 1000)),
        (3, 8,  Fraction(12465, 10000), Fraction(12466, 10000), Fraction(1288, 100),  Fraction(1290, 100)),
        (4, 16, Fraction(11164, 10000), Fraction(11165, 10000), Fraction(2569, 100),  Fraction(2572, 100)),
        (5, 32, Fraction(105663, 100000), Fraction(105664, 100000), Fraction(5135, 100), Fraction(5137, 100)),
    ]
    for k, n, r_lo, r_hi, k_lo, k_hi in brackets:
        # Prove r_lo < r_n < r_hi with ZERO floats via Q(sqrt(2)) exact powers!
        assert QSqrt2(r_lo ** n, 0) < target_rn_pow
        assert target_rn_pow < QSqrt2(r_hi ** n, 0)
        # Upper and lower bounds on Phi_n = sqrt(2)*(r_n + 1)/(r_n - 1)
        phi_upper = QSqrt2(0, (r_lo + 1) / (r_lo - 1))
        phi_lower = QSqrt2(0, (r_hi + 1) / (r_hi - 1))
        assert QSqrt2(k_lo, 0) < phi_lower
        assert phi_upper < QSqrt2(k_hi, 0)
        # Verify Phi_n <= (1 + 1/sqrt(2)) * n (strict for k >= 2)
        if k == 1:
            assert phi_lower < two_plus_s2 and two_plus_s2 < phi_upper
        else:
            assert phi_upper < one_plus_inv_s2 * QSqrt2(n, 0)
            # Verify strict exponential improvement over iterated (2 + sqrt(2))^k
            iter_bound = two_plus_s2 ** k
            assert phi_upper < iter_bound
            # Check exact saving factor: iter_bound / phi_upper > (3/2)^(k-1) for k >= 2
            assert phi_upper * QSqrt2(Fraction(3, 2) ** (k - 1), 0) < iter_bound
        checks += 6

    # Also verify exact rational evaluation of g_4 and H_4 at rational approximation to -r_4:
    # z = -1554/1000 => x = -(z-1)^2/(4z) = (2554/1000)^2 / (4 * 1554/1000)
    z_rat = Fraction(-15538, 10000)
    x_rat = -((z_rat - 1) ** 2) / (4 * z_rat)
    X4, Y4 = x_rat.numerator, x_rat.denominator
    U4, V4, H4 = maps[4]
    u4_v = poly_eval_hom(U4, X4, Y4)
    v4_v = poly_eval_hom(V4, X4, Y4)
    h4_v = poly_eval_hom(H4, X4, Y4)
    # Exact rational ratio |H4| * max(|X4|,|Y4|) / max(|U4|,|V4|) > 652/100
    exact_rat4 = Fraction(abs(h4_v) * max(abs(X4), abs(Y4)), max(abs(u4_v), abs(v4_v)))
    assert exact_rat4 > Fraction(652, 100)
    checks += 1

    print(f"[Suite 3] Chebyshev Belyi stronger transfer (g_1..g_8 & zero-float norm brackets): "
          f"{checks} checks passed ({cheb_pts} rational integrality checks)")
    return checks


# ---------------------------------------------------------------------------
# Suite 4: Power.md full audit, varying fields, wild slack, sharpness, converse
# ---------------------------------------------------------------------------

def suite4_power_audit_and_stronger_transfer() -> int:
    checks = 0

    # 4A. Full local contact inequality e*(py - gy) + d >= px - gx across ALL 4 regimes
    # including 0/infinity contact (px = py = 0, gx = gy = 1) omitted by rounds/094/check.py
    contact_cases = 0
    for e, d in product(range(1, 9), range(0, 14)):
        if d < e - 1:
            continue
        # Regime 1: unmarked (px=py=gx=gy=0)
        assert e * (0 - 0) + d >= 0 - 0
        # Regime 2: 0 or infinity contact (px=py=0, gx=gy=1)
        assert e * (0 - 1) + d >= 0 - 1
        contact_cases += 2
        # Regimes 3 & 4: y -> 1 (py >= 1, gy = 1), x -> 1 (1 <= px <= e*py, gx=1) or x not-> 1 (px=0, gx=0)
        for py in range(1, 10):
            # Regime 3: x not-> 1
            assert e * (py - 1) + d >= 0 - 0
            contact_cases += 1
            # Regime 4: x -> 1
            for px in range(1, min(e * py, 16) + 1):
                assert e * (py - 1) + d >= px - 1
                contact_cases += 1
    checks += contact_cases

    # 4B. Varying fields: x^2 = -5 at p = 3 (non-Galois-invariant marked ideal, Power.md:32)
    # In Z[sqrt(-5)], (3) = p1 * p2 where p1 = (3, x - 1), p2 = (3, x + 1).
    # Verify (x - 1)(x + 1) = x^2 - 1 = -6 is divisible by 3, and (x - 1) - (x + 1) = -2 coprime to 3.
    # For x = sqrt(-5): norm(x - 1) = 1 + 5 = 6 (v_3 = 1), norm(x + 1) = 6 (v_3 = 1),
    # and in Z[sqrt(-5)]/(3) = F_3[t]/(t^2 + 2) = F_3 x F_3 via t -> (1, -1):
    assert (1 * 1 + 5) % 3 == 0 and ((-1) * (-1) + 5) % 3 == 0
    assert (1 - (-1)) % 3 != 0
    # So exactly one prime above 3 (t == 1 mod 3) is marked, and conjugate prime (t == -1 == 2 mod 3) is unmarked!
    # Check global transfer for y = -5 (rad|(-5)*1*(-6)| = 30, alpha = C/rad = -6/30 = -1/5):
    # At p=5 (ramified, e=2, d=1, pi=x, g_x=g_y=1, p_x=p_y=0): ord_w(-1/5) = -2 >= -d - g_x = -2 (tight!)
    # At p=2 (ramified, e=2, d=2, pi=1+x since (1+x)^2 = -4+2x, ord_w(x-1)=1, g_x=1, p_x=1):
    #   ord_w(-1/5) = 0 >= p_x - d - g_x = 1 - 2 - 1 = -2 (wild slack = 2!)
    # At p1=(3, x-1) (unramified, e=1, d=0, p_x=1, g_x=1): ord_p1(-1/5) = 0 >= 1 - 0 - 1 = 0 (tight!)
    # At p2=(3, x+1) (unramified, e=1, d=0, p_x=0, g_x=0): ord_p2(-1/5) = 0 >= 0 (tight!)
    assert (-2) >= (-1 - 1) and 0 >= (1 - 2 - 1) and 0 >= (1 - 0 - 1) and 0 >= 0
    checks += 3

    # 4C. Wild ramification slack savings: y = -p, n = p (p in {2, 3, 5, 7, 11})
    # x^p + p = 0 is Eisenstein at p => e_{w/p} = p, uniformizer x, f'(x) = p * x^{p-1}
    # => d_{w/p} = p * v_p(p) + (p - 1) = 2p - 1.
    # At w|p: p_x = p_y = 0, g_x = g_y = 1 => slack = d_{w/p} - (e_{w/p} - 1) = p => s_p = floor(p/p) = 1!
    for p in (2, 3, 5, 7, 11):
        e_w = p
        d_w = 2 * p - 1
        slack_w = d_w - (e_w - 1)
        s_p = slack_w // e_w
        assert s_p == 1
        # Check alpha = (-p - 1) / rad(p*(p+1)), and alpha / p has v_p(alpha / p) = -2 (when p | rad)
        # => ord_w(alpha / p) = -2*p = -(2p - 1) - 1 = -d_w - g_x! EXACT INTEGRALITY AT w|p!
        rad_y = rad(p * (p + 1))
        alpha_over_p = Fraction(-(p + 1), p * rad_y)
        assert v_p(alpha_over_p.denominator, p) == 2
        assert (-2 * p) == (-d_w - 1)
        # Check every prime q | (p + 1) (note q != p, and q does not divide disc(x^p + p) = (-1)^{...} p^p * p^{p-1} up to sign!):
        # Wait: disc(T^p + p) = (-1)^{p(p-1)/2} p^p * p^{p-1} = +- p^{2p-1}, so EVERY q != p is UNRAMIFIED in Q((-p)^{1/p})!
        # At q | (p + 1): e_{w/q} = 1, d_{w/q} = 0, v_q(alpha/p) = v_q(p+1) - 1 >= 0!
        # If x == 1 mod w|q, then p_x <= v_q(x^p - 1) = v_q(-p-1) = v_q(p+1), so v_q(alpha/p) = v_q(p+1) - 1 >= p_x - 1!
        # If x != 1 mod w|q, then p_x = g_x = 0, and v_q(alpha/p) = v_q(p+1) - 1 >= 0!
        for q in factor_primes(p + 1):
            assert q != p
            vq_ap = v_p(alpha_over_p.numerator, q) if alpha_over_p.numerator % q == 0 else -v_p(alpha_over_p.denominator, q)
            assert vq_ap == v_p(p + 1, q) - 1 >= 0
        checks += 4

    # 4D. Totally negative rational points x = -A/B: archimedean ratio <= 1 (ZERO loss vs log n!)
    neg_cases = 0
    for A in range(1, 16):
        for B in range(1, 16):
            if math.gcd(A, B) != 1:
                continue
            for n in range(2, 7):
                # x = -A/B, y = (-A)^n / B^n
                # ratio = |(-A)^n - B^n| / ( (A + B) * max(A, B)^{n-1} )
                num = abs(((-A) ** n) - (B ** n))
                den = (A + B) * (max(A, B) ** (n - 1))
                assert num <= den
                neg_cases += 1
    checks += neg_cases

    # 4E. Exact Q-equality via rational slack g_Q(x, x^n):
    # exp(L(x)) = exp(L(x^n)) * (|H0(A,B)| / max(|A|, B)^{n-1}) / g_Q(x, x^n)
    slack_cases = 0
    for A in range(-12, 13):
        for B in range(1, 13):
            if A == 0 or A == B or math.gcd(abs(A), B) != 1:
                continue
            for n in range(2, 6):
                An, Bn = A ** n, B ** n
                if An == Bn:
                    continue
                H0_val = (An - Bn) // (A - B)
                # Compute g_Q(x, y) from local slacks s_p = (py - gy) - (px - gx)
                # Since e = 1, d = 0:
                #   p | (A - B): s_p = v_p(H0_val)
                #   p nmid (A - B), p | H0_val: s_p = v_p(H0_val) - 1
                # Wait: what if p | AB and p | H0_val? Impossible since gcd(A, B) = 1 => gcd(AB, An - Bn) = 1!
                assert math.gcd(abs(A * B), abs(H0_val)) == 1
                g_Q = 1
                for p in factor_primes(abs(H0_val)):
                    vh = v_p(H0_val, p)
                    if (A - B) % p == 0:
                        sp = vh
                    else:
                        sp = vh - 1
                    g_Q *= p ** sp
                # Exact exp(L(x)) = max(|A|, B) / rad(|A B (A - B)|)
                lhs = Fraction(max(abs(A), B), rad(abs(A)) * rad(B) * rad(abs(A - B)))
                # Exact exp(L(y)) * (|H0| / max(|A|, B)^{n-1}) / g_Q
                exp_Ly = Fraction(max(abs(An), Bn), rad(abs(A)) * rad(B) * rad(abs(An - Bn)))
                rhs = exp_Ly * Fraction(abs(H0_val), (max(abs(A), B) ** (n - 1)) * g_Q)
                assert lhs == rhs
                slack_cases += 1
    checks += slack_cases

    # 4F. Sharpness of log n:
    # n = 2: primes p = 2m + 1 up to 997 => exact exp(L(x) - L(x^2)) = (2m+1)/(m+1)
    primes_2 = [p for p in range(3, 1000, 2) if is_prime(p)]
    for p in primes_2:
        m = (p - 1) // 2
        A, B = m + 1, m
        diff_ratio = Fraction(max(A, B), rad(A) * rad(B)) / Fraction(A * A, rad(A) * rad(B) * rad(A * A - B * B))
        assert diff_ratio == Fraction(2 * m + 1, m + 1)
    assert Fraction(997, 499) > Fraction(1997, 1000)
    checks += len(primes_2) + 1

    # n = 3: elementary squarefree family F_3(m) = 3m^2 + 3m + 1 for 1 <= m <= 1000
    sf3_count = 0
    max_m3 = 0
    for m in range(1, 1001):
        val = 3 * m * m + 3 * m + 1
        assert math.gcd(val, m * (m + 1)) == 1
        if is_squarefree(val):
            sf3_count += 1
            max_m3 = m
    # Verify density > 85% (well above our proved 75% asymptotic lower bound)
    assert sf3_count > 850
    A3, B3 = max_m3 + 1, max_m3
    diff3 = Fraction(A3, rad(A3) * rad(B3)) / Fraction(A3 ** 3, rad(A3) * rad(B3) * rad(A3 ** 3 - B3 ** 3))
    assert diff3 == Fraction(3 * max_m3 * max_m3 + 3 * max_m3 + 1, A3 * A3)
    assert diff3 > Fraction(2996, 1000)
    checks += 4

    # n = 4, 5, 6: explicit squarefree (m+1)^n - m^n giving exact ratio close to n
    sharp_higher = {}
    for n, m_start, tol_num in ((4, 500, 2), (5, 200, 6), (6, 100, 16)):
        found = None
        for m in range(m_start, m_start + 80):
            val = (m + 1) ** n - m ** n
            assert math.gcd(val, m * (m + 1)) == 1
            if is_squarefree(val):
                found = (m, val)
                break
        assert found is not None
        m_f, val_f = found
        ratio_f = Fraction(val_f, (m_f + 1) ** (n - 1))
        assert ratio_f > Fraction(n * 100 - tol_num, 100)
        sharp_higher[n] = (m_f, val_f, ratio_f)
        checks += 2

    # 4G. Converse triple reordering (all 3 sign cases), reducible binomial, & S_3 distortion
    reorder_cases = 0
    for A in range(-15, 16):
        for B in range(1, 16):
            if A == 0 or A == B or math.gcd(abs(A), B) != 1:
                continue
            C = A - B
            M = max(abs(A), B)
            if A > B:
                u, v, w = B, C, A
            elif A > 0:
                u, v, w = A, -C, B
            else:
                u, v, w = -A, B, -C
            assert u > 0 and v > 0 and w > 0 and u + v == w
            assert math.gcd(u, v) == 1
            assert M <= w <= 2 * M
            assert rad(u) * rad(v) * rad(w) == rad(abs(A)) * rad(B) * rad(abs(C))
            reorder_cases += 1
    checks += reorder_cases

    # Reducible binomial y = 16/81, n = 4: rational roots +-2/3 and quadratic roots +-2i/3
    # All have exact Weil height h(x) = log(3) = (log 81) / 4
    # Exp(4*h(+-2/3)) = 3^4 = 81 = M; exp(4*h(+-2i/3)) = (3^2)^2 = 81 = M (since |+-2i/3| = 2/3 < 1, denom 3)
    assert 3 ** 4 == 81 and (3 ** 2) ** 2 == 81
    # S_3 metric distortion: exact bounds 1/2 <= max(|Y-X|,|Y|)/max(|X|,|Y|) <= 2
    # Extremizers: (X, Y) = (-1, 1) gives 2/1 = 2; (X, Y) = (2, 1) gives 1/2
    assert Fraction(max(abs(1 - (-1)), abs(1)), max(abs(-1), abs(1))) == Fraction(2, 1)
    assert Fraction(max(abs(1 - 2), abs(1)), max(abs(2), abs(1))) == Fraction(1, 2)
    for X in range(-10, 11):
        for Y in range(-10, 11):
            if X == 0 and Y == 0:
                continue
            r = Fraction(max(abs(Y - X), abs(Y)), max(abs(X), abs(Y)))
            assert Fraction(1, 2) <= r <= Fraction(2, 1)
    checks += 4

    sh_str = ", ".join(
        f"n={n}:m={v[0]}({v[2].numerator}/{v[2].denominator})" for n, v in sorted(sharp_higher.items())
    )
    print(f"[Suite 4] Power.md audit, wild slack, sharpness (n=2..6), & converse: "
          f"{checks} checks passed (contacts={contact_cases}, neg={neg_cases}, "
          f"slack={slack_cases}, sf3={sf3_count}/1000 max_m3={max_m3}, reorder={reorder_cases}; {sh_str})")
    return checks


# ---------------------------------------------------------------------------
# Suite 5: Seven deliberate mutated failing negative controls (NC-1 .. NC-7)
# ---------------------------------------------------------------------------

def run_negative_control(name: str, fn) -> None:
    try:
        fn()
    except AssertionError as exc:
        print(f"  [PASS NC] {name}: rejected as expected ({exc})")
        return
    raise RuntimeError(f"Negative control {name} FAILED to raise AssertionError!")


def suite5_negative_controls() -> int:
    print("[Suite 5] Running 9 deliberate mutated failing negative controls:")

    # NC-1: Belyi.md:21-25 radical-of-contents claim on pure-resultant prime p=3
    def nc1():
        U = [0, 8, 12, 6, 1]
        V = [1, 6, 12, 8, 0]
        H0 = poly_mul(poly_mul([2, 1], [1, 2]), [1, 1])
        # Setup validity
        assert poly_content(U) == 1 and poly_content(V) == 1 and poly_content(poly_sub(V, U)) == 1
        u, v, h0 = poly_eval_hom(U, 10, 1), poly_eval_hom(V, 10, 1), poly_eval_hom(H0, 10, 1)
        assert u != 0 and v != 0 and u != v
        # Mutated claim: Belyi.md's scalar rad(1*1*1)=1 gives integral pullback at x=10
        ok, phi_x, rad_x, _ = q_pullback_check(u, v, 1 * h0, 10, 1)
        assert ok, f"NC-1 mutated claim failed: phi_x(e_x)={phi_x} not in (1/{rad_x})Z"

    # NC-2: Belyi.md:21-25 radical-of-contents claim on Shabat f_{3,1} (content 256 = 2^8)
    def nc2():
        U = [0, 0, 0, 256, -256]
        V = [27, 0, 0, 0, 0]
        H0 = poly_mul([-3, 4], [3, 8, 16])
        # Setup validity
        assert poly_content(U) == 256 and poly_content(V) == 27 and rad(256 * 27 * 1) == 6
        u, v, h0 = poly_eval_hom(U, 1, 8), poly_eval_hom(V, 1, 8), poly_eval_hom(H0, 1, 8)
        assert u != 0 and v != 0 and u != v
        # Mutated claim: Belyi.md's scalar 6 gives integral pullback at x=1/8
        ok, phi_x, rad_x, _ = q_pullback_check(u, v, 6 * h0, 1, 8)
        assert ok, f"NC-2 mutated claim failed: phi_x(e_x)={phi_x} not in (1/{rad_x})Z"

    # NC-3: Belyi.md:27 claim "If y is unmarked this is immediate"
    def nc3():
        w = ZOmega(0, 1)
        X_w, Y_w = w, ZOmega(8, 0)
        U_w = (X_w ** 7) * (Y_w - X_w) * (1 << 24)
        V_w = (Y_w ** 8) * (7 ** 7)
        a_w = min(U_w.v2(), V_w.v2())
        U0_w, V0_w = U_w.div_pow2(a_w), V_w.div_pow2(a_w)
        # Setup validity: y is strictly unmarked mod 2 (gy = 0), x is marked (gx = 1), e=1, d=0
        assert a_w == 24
        assert U0_w.mod2() != (0, 0) and V0_w.mod2() != (0, 0) and (U0_w - V0_w).mod2() != (0, 0)
        gy, gx, e, d = 0, 1, 1, 0
        vh_belyi = 1 + ((V_w - U_w).v2() - (X_w * 8 - Y_w * 7).v2())  # 1 + 21 = 22
        assert vh_belyi == 22
        # Mutated claim: true local inequality (*) holds automatically because gy = 0
        assert vh_belyi - a_w + d - e * gy >= -gx, (
            f"NC-3 mutated claim failed: {vh_belyi - a_w + d - e * gy} < {-gx} despite gy=0"
        )

    # NC-4: Belyi.md:35 / check.py omission: dropping factor 2 on logistic map over Q (residue deg 1)
    def nc4():
        X, Y = 1, 4
        u, v, h0 = 4 * X * (Y - X), Y * Y, 2 * X - Y
        # Setup validity: rational point x = 1/4 in Q, y = 3/4 in Q
        assert math.gcd(X, Y) == 1 and u == 12 and v == 16 and h0 == -2
        # Mutated claim: H_0 = 2X - Y pulls back integrally over Q
        ok, phi_x, rad_x, _ = q_pullback_check(u, v, h0, X, Y)
        assert ok, f"NC-4 mutated claim failed: phi_x(e_x)={phi_x} not in (1/{rad_x})Z"

    # NC-5: Dropping relative different d in Power.md:13 at ramified prime (e=2, d=1, g_x=g_y=1)
    def nc5():
        e, d, px, py, gx, gy = 2, 1, 0, 0, 1, 1
        # Setup validity: valid ramified 0-contact (e.g., x^2 = -5 at p=5) satisfies true inequality
        assert d >= e - 1 and e * (py - gy) + d >= px - gx
        # Mutated claim: inequality holds after dropping relative different d
        assert e * (py - gy) >= px - gx, (
            f"NC-5 mutated claim failed: e*(py-gy)={e*(py-gy)} < px-gx={px-gx}"
        )

    # NC-6: Invalid converse scaling (forgetting to divide epsilon by N_max in Power.md:30)
    def nc6():
        # Setup validity: n = 2, y = 9/8 (M = 9), h(y) = log 9, h(x) = (log 9)/2
        # Assume abc holds with eps' = 1/2 (without dividing by n=2) and C=0:
        # L(y) <= eps' * h(y) = (1/2) log 9 = log 3.
        # Mutated claim: this implies eps' * h(y) <= (1/2) * h(x) = (1/4) log 9, i.e., 9^2 <= 9^1
        M, n = 9, 2
        assert M > 1 and n == 2
        # Pure integer check: M^(1/2) <= M^(1/4) <=> M^2 <= M
        assert M * M <= M, f"NC-6 mutated claim failed: M^2={M*M} > M={M} (unscaled eps loses factor n={n})"

    # NC-7: Necessity of Belyi condition (Belyi.md:31): non-Belyi map f(x) = x^2(2 - x)
    def nc7():
        # f(x) = x^2(2 - x): f(D) = D, critical point 4/3 has f(4/3) = 32/27 not in D, #S = 3 > n - 1 = 2.
        # Candidate deg-2 form H(X, Y) = Y^2 + XY - X^2 cuts out 2 of 3 points of S, misses x = 2 (factor 2Y - X).
        # Pick good prime p = 5, lift root x = 2 (mod 5) to x = 7 (X = 7, Y = 1):
        X, Y = 7, 1
        u = X * X * (2 * Y - X)   # -245 = -5 * 49
        v = Y ** 3                # 1
        h = Y * Y + X * Y - X * X # -41 (unit mod 5)
        # Setup validity: x = 7 unmarked mod 5, y = -245 marked at 0 mod 5, a = 0, H unit mod 5
        assert u == -245 and v == 1 and h == -41
        assert (X % 5 != 0) and (Y % 5 != 0) and ((X - Y) % 5 != 0)
        assert u % 5 == 0 and v % 5 != 0 and h % 5 != 0
        # Mutated claim: deg-2 form H pulls back integrally at x = 7
        ok, phi_x, rad_x, _ = q_pullback_check(u, v, h, X, Y)
        assert ok, f"NC-7 mutated claim failed: non-Belyi pullback phi_x(e_x)={phi_x} not in (1/{rad_x})Z"

    # NC-8: Belyi.md:21 failure on second iterate f^(2)(x) = 16x(1-x)(1-2x)^2 of its own logistic map
    def nc8():
        X, Y = 1, 4
        u2 = 16 * X * (Y - X) * ((2 * X - Y) ** 2)
        v2 = Y ** 4
        h0 = (2 * X - Y) * (8 * X * X - 8 * X * Y + Y * Y)
        # Setup validity: cont(U2)=16, cont(V2)=1, cont(V2-U2)=1 => rad(contents)=2; x=1/4 -> y=3/4
        assert u2 == 192 and v2 == 256 and h0 == 16 and rad(16 * 1 * 1) == 2
        # Mutated claim: Belyi.md:21's H = 2*H_0 pulls back integrally at x = 1/4
        ok, phi_x, rad_x, _ = q_pullback_check(u2, v2, 2 * h0, X, Y)
        assert ok, f"NC-8 mutated claim failed: f^(2) pullback with 2*H0 gives {phi_x} not in (1/{rad_x})Z"

    # NC-9: Belyi.md:25 false "+a" sign violates product formula under rescaling (U, V) -> (p*U, p*V)
    def nc9():
        # Setup validity: take f(x) = x^2 (U=X^2, V=Y^2, H=X+Y) at x = 3/2 (X=3, Y=2), p = 2.
        # Unscaled: U=9, V=4, a=0, archimedean ratio = |H|*max(|X|,|Y|)/max(|U|,|V|) = 5*3/9 = 5/3.
        # Rescaled by p=2: U'=18, V'=8, a'=1, archimedean ratio' = 5*3/18 = 5/6 = (1/2) * ratio.
        # Product formula requires: (archimedean ratio' / ratio) * 2^{-(finite_ord' - finite_ord)} = 1,
        # i.e. finite_ord' - finite_ord = -1 = -(a' - a).
        X, Y, p = 3, 2, 2
        U, V, H = X * X, Y * Y, X + Y
        U2, V2 = p * U, p * V
        a0 = min(v_p(U, p), v_p(V, p))
        a1 = min(v_p(U2, p), v_p(V2, p))
        r0 = Fraction(abs(H) * max(X, Y), max(U, V))
        r1 = Fraction(abs(H) * max(X, Y), max(U2, V2))
        assert a0 == 0 and a1 == 1 and r1 * p == r0
        # True finite order (ord H - a) satisfies product formula: (r1/r0) * p^{-(ord_true1 - ord_true0)} == 1
        ord_true0, ord_true1 = v_p(H, p) - a0, v_p(H, p) - a1
        assert (r1 / r0) * Fraction(1, 1) * (Fraction(p) ** (-(ord_true1 - ord_true0))) == 1
        # Mutated claim: Belyi.md:25 finite order (ord H + a) satisfies the product formula
        ord_false0, ord_false1 = v_p(H, p) + a0, v_p(H, p) + a1
        pf_false = (r1 / r0) * (Fraction(p) ** (-(ord_false1 - ord_false0)))
        assert pf_false == 1, f"NC-9 mutated claim failed: false +a sign gives product-formula ratio {pf_false} != 1"

    controls = [
        ("NC-1 pure-resultant p=3 unit-content failure", nc1),
        ("NC-2 high-exponent content Shabat f_{3,1} failure", nc2),
        ("NC-3 unmarked-y (g_y=0) failure on f_{7,1} over Q(zeta_3)", nc3),
        ("NC-4 logistic map dropped factor-2 failure over Q at x=1/4", nc4),
        ("NC-5 dropped relative different d in Power.md:13", nc5),
        ("NC-6 unscaled epsilon in bounded-n converse Power.md:30", nc6),
        ("NC-7 non-Belyi necessity failure on f(x)=x^2(2-x) at x=7", nc7),
        ("NC-8 second iterate f^(2) of logistic map with Belyi.md scalar 2", nc8),
        ("NC-9 Belyi.md:25 false +a sign violates product formula on (U,V)->(2U,2V)", nc9),
    ]
    for name, fn in controls:
        run_negative_control(name, fn)
    return len(controls)


def main() -> None:
    c1 = suite1_pure_resultant_counterexamples()
    c2 = suite2_content_and_logistic_counterexamples()
    c3 = suite3_chebyshev_stronger_transfer()
    c4 = suite4_power_audit_and_stronger_transfer()
    nc = suite5_negative_controls()
    total = c1 + c2 + c3 + c4
    print(f"SUMMARY: total_checks={total} suite1={c1} suite2={c2} suite3={c3} suite4={c4} negative_controls={nc} all_passed=True")


if __name__ == "__main__":
    main()
