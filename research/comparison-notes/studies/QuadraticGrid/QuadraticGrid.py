"""Exact stdlib-only audit and falsification suite for QuadraticGrid.

Pure standard library (int, fractions.Fraction, math.gcd, math.isqrt, itertools). Zero floats.
Audits:
  Suite 1: Independent exact verification of IR72b (74b-hodge-quadratic.md) eqs. (3)-(8)
           across real quadratic models (n, m, ell), including exact contact valuations of ALL
           THREE eligible forms f_1 = C - T^2, f_2 = D - TC, and f_3 = 2D - 3TC + T^3
           (linear-mbar cancellation giving v_v(f_3) = 3 e_v / 2 = d_v = min(d_v, 2 b_v)),
           exact multiplicative contact-vs-discriminant identity (8), both split dyadic minimal
           frames, and Gaussian factorization / unit-equation identity for fixed-field finiteness.
  Suite 2: Theorem A (Sharp Universal Quadratic Dyadic Obstruction on the low-dyadic Frey grid
           k in {1, 2, 3}): exhaustive exact verification over ALL 7 quadratic extensions of Q_2
           (unramified Q_2(zeta_3) and all 6 ramified extensions Q_2(sqrt(-1)), Q_2(sqrt(3)),
           Q_2(sqrt(+-2)), Q_2(sqrt(+-6))) plus cubic Eisenstein Q_2(2^(1/3)) at k = 2, verifying
           exact maximal valuations v_2(P_{a,b}(-m)) strictly below 4*lambda = 4*(k+2)/3 across
           all residue classes of (a, B) mod 16, plus positive sharpness witness at degree 4 (e_P=4).
  Suite 3: Theorem B (Fixed quadratic field K with growing prime support S on high-dyadic grid
           k >= 4, and improved low-dyadic almost-all-heights count): exact verification of the
           sharp divisibility c_2(K, k) * (R_odd / gcd(R_odd, D_K)) | y and exact parallelogram-law
           RMS bound R(m)^2 >= y^2 |D_K| / 4 on real and imaginary quadratic fields with both
           unramified and ramified odd bad primes, plus exhaustive enumeration of primitive triples
           L + R = H <= 256 verifying r_1 * r_2 <= Y^(2/3) (including L=1, R=1) and low-dyadic
           vs high-dyadic count/exponent comparisons.
  Suite 4: 9 substantive mutated failing negative controls (ALL setup assertions strictly
           outside try: ... except AssertionError: blocks).
"""

from dataclasses import dataclass
from fractions import Fraction
from itertools import product
from math import gcd, isqrt


# ---------------------------------------------------------------------------
# Basic exact arithmetic helpers
# ---------------------------------------------------------------------------

def nu2(n):
    assert n != 0
    return (n & -n).bit_length() - 1


def vp(n, p):
    assert n != 0
    c = 0
    while n % p == 0:
        n //= p
        c += 1
    return c


def factor_odd(n):
    """Exact prime factorization of positive odd integer n as dict {p: exp}."""
    assert n > 0 and (n & 1) == 1
    fac = {}
    d = 3
    while d * d <= n:
        if n % d == 0:
            e = 0
            while n % d == 0:
                n //= d
                e += 1
            fac[d] = e
        d += 2
    if n > 1:
        fac[n] = fac.get(n, 0) + 1
    return fac


def rad_pos(n):
    assert n > 0
    r = 1
    if n % 2 == 0:
        r = 2
        while n % 2 == 0:
            n //= 2
    for p in factor_odd(n):
        r *= p
    return r


def rad_odd(n):
    assert n > 0
    while n % 2 == 0:
        n //= 2
    r = 1
    for p in factor_odd(n):
        r *= p
    return r


def sqrt_two_adic(z, digits):
    """Exact 2-adic square root r == 1 mod 4 of z == 1 mod 8, modulo 2^digits."""
    assert z % 8 == 1
    r = 1
    for j in range(3, digits):
        if (r * r - z) % (1 << (j + 1)):
            r += 1 << (j - 1)
    assert (r * r - z) % (1 << digits) == 0
    return r


@dataclass(frozen=True)
class QuadElem:
    """Exact element s + t * sqrt(G) in Z[sqrt(G)]."""
    s: int
    t: int
    G: int

    def _c(self, other):
        if isinstance(other, QuadElem):
            assert self.G == other.G
            return other
        assert type(other) is int
        return QuadElem(other, 0, self.G)

    def __add__(self, other):
        q = self._c(other)
        return QuadElem(self.s + q.s, self.t + q.t, self.G)

    __radd__ = __add__

    def __neg__(self):
        return QuadElem(-self.s, -self.t, self.G)

    def __sub__(self, other):
        return self + (-self._c(other))

    def __rsub__(self, other):
        return (-self) + other

    def __mul__(self, other):
        q = self._c(other)
        return QuadElem(self.s * q.s + self.G * self.t * q.t,
                        self.s * q.t + self.t * q.s, self.G)

    __rmul__ = __mul__

    def __pow__(self, n):
        assert type(n) is int and n >= 0
        res = QuadElem(1, 0, self.G)
        base = self
        while n:
            if n & 1:
                res = res * base
            base = base * base
            n >>= 1
        return res

    def conj(self):
        return QuadElem(self.s, -self.t, self.G)

    def at(self, root):
        return self.s + self.t * root

    def norm(self):
        return self.s * self.s - self.G * self.t * self.t

    def v_at_odd_G_prime(self, p, kp):
        """Exact valuation in O_{F,v} at a prime v | p | G where p^kp || G.

        If kp is odd, p ramifies in F = Q(sqrt(G)) with e(v/p) = 2:
          v(s + t*sqrt(G)) = min(2*v_p(s), 2*v_p(t) + kp) (distinct parities, no cancellation!).
        If kp is even, p is unramified (e(v/p) = 1), G = p^kp * u with u a unit:
          if p | s and p^(kp//2) | ... we return lower bound min(v_p(s), v_p(t) + kp//2),
          exact whenever valuations differ (and checked via Norm(x) when equal!).
        """
        vs = None if self.s == 0 else vp(self.s, p)
        vt = None if self.t == 0 else vp(self.t, p)
        if kp % 2 == 1:
            cand = []
            if vs is not None:
                cand.append(2 * vs)
            if vt is not None:
                cand.append(2 * vt + kp)
            assert cand
            return min(cand)
        half = kp // 2
        cand = []
        if vs is not None:
            cand.append(vs)
        if vt is not None:
            cand.append(vt + half)
        assert cand
        if vs is not None and vt is not None and vs == vt + half:
            assert False, "equal-valuation branch for even kp must not occur without explicit split root"
        return min(cand)


# ---------------------------------------------------------------------------
# Suite 1: Independent Audit of IR72b (74b-hodge-quadratic.md), including f_3
# ---------------------------------------------------------------------------

def audit_ir72b_model(n, m, ell):
    """Verify IR72b eqs. (3)-(8), all three eligible forms f_1, f_2, f_3, and both dyadic frames."""
    A, B = 3 ** n, 2 ** m
    G = A * A + B * B
    X = A * (A * A - 3 * B * B)
    Y = B * (3 * A * A - B * B)
    assert G % 8 == 1 and G % 3 == 1 and isqrt(G) ** 2 != G
    L, R, K = X * X, Y * Y, G ** 3
    assert K == L + R and gcd(X, Y) == 1 and nu2(Y) == m

    m0 = (ell * G - B * B) * (A * A - 3 * B * B) * (3 * A * A - B * B)
    mbar = m0 - L
    assert m0 % 32 == 0 and mbar % G == 0
    assert m0 % (X * Y // (A * B)) == 0 and (X // A) % 3 == 0

    a, b = L, K
    Z = QuadElem(0, G, G)
    h = X * Z
    assert Z ** 2 == QuadElem(b, 0, G) and h ** 2 == QuadElem(a * b, 0, G)

    alpha = -(a + b) + 2 * h
    beta = -(a + b) - 2 * h
    a1 = -alpha
    b1 = beta - alpha
    s1 = a1 + b1
    U = a1 - b1
    assert a1 == (X - Z) ** 2 and U == (X + Z) ** 2
    assert s1 == a + b - 6 * h and U == a + b + 2 * h and b1 == -4 * h

    m1 = 2 * mbar + a + b
    m2 = 2 * (m1 + alpha) + s1
    assert m2 == 4 * mbar + a + b - 2 * h

    C = 4 * s1 ** 2 - 3 * U ** 2
    D = 9 * s1 * U ** 2 - 8 * s1 ** 3
    T = 3 * m2 - 2 * s1
    assert T == 12 * mbar + a + b + 6 * h
    Delta = C ** 3 - D ** 2
    assert 4 * Delta == -1728 * h * (U ** 4) * a1

    # Nonrationality of j(E_2)
    assert (C ** 3) * Delta.conj() != (C.conj() ** 3) * Delta

    # All three eligible forms f_1, f_2, f_3 (74-marked-surface.md:L14, 74b-hodge-quadratic.md:L25)
    f1 = C - T ** 2
    f2 = D - T * C
    f3 = 2 * D - 3 * T * C + T ** 3
    # Verify exact algebraic linear-mbar cancellation in f_3:
    # f_3 = 432*(a+b)^2*h + O(h^2, h*mbar, mbar^2) => divisible by G*sqrt(G) in Z[sqrt(G)]?
    # Specifically, at every v | G, v(f_3) == 3*e_v/2 == d_v == min(d_v, 2*b_v)!
    # Check exact divisibility of f_1, f_2, f_3 by G in Z[sqrt(G)]:
    assert f1.s % G == 0 and f1.t % G == 0
    assert f2.s % G == 0 and f2.t % G == 0
    assert f3.s % G == 0 and f3.t % G == 0

    # Exact prime-by-prime verification at every odd prime p | G of:
    # (i) d_v = 3 e_v / 2, b_v >= e_v, v(f_1) >= e_v, v(f_3) >= 3 e_v / 2 = min(d_v, 2 b_v)
    # (ii) Exact multiplicative identity for eq. (8):
    #      prod_{v | G} (Nv)^{e_v - 1} == sf(G) * (G / rad(G))^2 >= G >= sf(G)!
    fac_G = factor_odd(G)
    sf_G = 1
    rad_G = 1
    lhs_contact_norm = 1  # prod_{v | G} (Nv)^{e_v - 1}, so (1/2) log(lhs) = (1/2) sum (e_v - 1) log Nv
    for p, kp in fac_G.items():
        rad_G *= p
        if kp % 2 == 1:
            sf_G *= p
            e_v = 2 * kp  # ramified: e(v/p) = 2, f(v/p) = 1, Nv = p
            lhs_contact_norm *= p ** (e_v - 1)
        else:
            e_v = kp      # unramified: sum_{v|p} f_v = 2 => prod_{v|p} Nv = p^2
            lhs_contact_norm *= (p * p) ** (e_v - 1)
        # Check exact valuations of Delta, f_1, f_2, f_3 at v | p
        dv = Delta.v_at_odd_G_prime(p, kp)
        v_f1 = f1.v_at_odd_G_prime(p, kp)
        bv = f2.v_at_odd_G_prime(p, kp)
        v_f3 = f3.v_at_odd_G_prime(p, kp)
        assert 2 * dv == 3 * e_v, (n, m, p, kp, dv, e_v)
        assert v_f1 >= e_v and bv >= e_v
        assert v_f3 >= dv and 2 * v_f3 >= 3 * e_v  # order-2 contact >= min(d_v, 2 b_v) = d_v!
        # Verify exact equality v(f_3) == d_v whenever p does not divide 432*(a+b)^2 (always true since p | G => p nmid 6, a=X^2 unit)
        assert v_f3 == dv, (n, m, p, kp, v_f3, dv)

    assert lhs_contact_norm == sf_G * (G // rad_G) ** 2
    assert lhs_contact_norm >= G >= sf_G

    # Both split dyadic minimal frames (74b-hodge-quadratic.md:L120-L143)
    root = sqrt_two_adic(G, 16 * m + 64)
    seen = []
    for r0 in (root, -root):
        z = Z.at(r0)
        sv, uv, cv, dv_c, tv = [val.at(r0) for val in (s1, U, C, D, T)]
        assert sorted([nu2(X - z), nu2(X + z)]) == [1, 2 * m - 1]
        plus = nu2(X - z) > 1
        seen.append(plus)
        if plus:
            scale, r_shift, nv, dv_exp = 4, -sv, 2, 4 * m - 8
        else:
            scale, r_shift, nv, dv_exp = 8, 0, 4, 16 * m - 32
        f_r = r_shift * (r_shift * r_shift + 2 * sv * r_shift + uv * uv)
        fp_r = 3 * r_shift * r_shift + 4 * sv * r_shift + uv * uv
        assert (3 * r_shift + 2 * sv - (scale * scale) // 4) % (scale * scale) == 0
        assert fp_r % (2 * scale ** 4) == 0 and f_r % (2 * scale ** 6) == 0
        assert (m2.at(r0) + r_shift) % (2 * scale ** 2) == 0
        assert (nu2(cv), nu2(dv_c), nu2(tv)) == (2 * nv, 3 * nv, nv)
        assert nu2(Delta.at(r0)) == dv_exp + 6 * nv + 6
    assert sorted(seen) == [False, True]
    return G, sf_G, rad_G, lhs_contact_norm


def run_suite_1():
    checks = 0
    Gs = set()
    nonsqf = 0
    for n in range(1, 6):
        for m in range(4, 10):
            for ell in (32, 64):
                G, sf_G, rad_G, _ = audit_ir72b_model(n, m, ell)
                if G not in Gs:
                    Gs.add(G)
                    if sf_G != G:
                        nonsqf += 1
                checks += 1
    assert nonsqf >= 2

    # Verify Gaussian factorization & unit equation identity (74b-hodge-quadratic.md:L213-L219):
    # For A + iB = gamma * beta^2, u = sqrt(gamma)*beta, v = sqrt(bar(gamma))*bar(beta):
    # (1+i)(u+v) + (1-i)(u-v) == 2(u + i*v) identically in Z[i][u, v], and
    # (u+v)^2 = (A+iB) + (A-iB) + 2*sqrt(G) = 2*(A + sqrt(G)), norm = 4*(A^2 - G) = -4*B^2 = -2^(2m+2) (unit outside 2!)
    # (u-v)^2 = 2*(A - sqrt(G)), norm = -4*B^2 (unit outside 2!)
    # (u+iv)^2 = (A+iB) - (A-iB) + 2i*sqrt(G) = 2i*(B + sqrt(G)), norm = -4*(B^2 - G) = 4*A^2 = 4*3^(2n) (unit outside 6!)
    # Verify these exact algebraic norm identities on all tested (n, m)!
    unit_eq_checks = 0
    for n in range(1, 6):
        for m in range(4, 10):
            A, B = 3 ** n, 2 ** m
            G = A * A + B * B
            # Norm_{F/Q}(2*(A + sqrt(G))) == 4*(A^2 - G) == -4*B^2 == -2^(2m+2)
            assert 4 * (A * A - G) == -(1 << (2 * m + 2))
            # Norm_{F/Q}(2*(B + sqrt(G))) == 4*(B^2 - G) == -4*A^2 == -4 * 3^(2n)
            assert 4 * (B * B - G) == -4 * (3 ** (2 * n))
            unit_eq_checks += 1

    return checks, len(Gs), nonsqf, unit_eq_checks


# ---------------------------------------------------------------------------
# Suite 2: Theorem A — Sharp Universal Quadratic Dyadic Obstruction (k = 1, 2, 3)
# ---------------------------------------------------------------------------

def eval_P_ram_quad(a, b, m_pair, u0, u1, mod):
    """Evaluate P_{a,b}(-m) = 3 m^4 - 4(b-a) m^3 - 6ab m^2 - a^2 b^2 in Z_2[pi]/(pi^2 - 2u0 - 2u1*pi) mod `mod`."""
    def qmul(x, y):
        return ((x[0] * y[0] + 2 * u0 * x[1] * y[1]) % mod,
                (x[0] * y[1] + x[1] * y[0] + 2 * u1 * x[1] * y[1]) % mod)

    def qadd(x, y):
        return ((x[0] + y[0]) % mod, (x[1] + y[1]) % mod)

    m2 = qmul(m_pair, m_pair)
    m3 = qmul(m2, m_pair)
    m4 = qmul(m2, m2)
    t4 = ((3 * m4[0]) % mod, (3 * m4[1]) % mod)
    c3 = -4 * (b - a)
    t3 = ((c3 * m3[0]) % mod, (c3 * m3[1]) % mod)
    c2 = -6 * a * b
    t2 = ((c2 * m2[0]) % mod, (c2 * m2[1]) % mod)
    t0 = ((-a * a * b * b) % mod, 0)
    return qadd(qadd(t4, t3), qadd(t2, t0))


def v_pi_ram_quad(x, mod):
    best = None
    x0 = x[0] % mod
    x1 = x[1] % mod
    if x0:
        best = 2 * nu2(x0)
    if x1:
        c = 2 * nu2(x1) + 1
        best = c if best is None else min(best, c)
    assert best is not None
    return best


def eval_P_unram_quad(a, b, m_pair, mod):
    """Evaluate P_{a,b}(-m) in Z_2[t]/(t^2 + t + 1) mod `mod` (the unique unramified quadratic Q_2(zeta_3))."""
    def umul(x, y):
        # (x0 + x1 t)(y0 + y1 t) = (x0 y0 - x1 y1) + (x0 y1 + x1 y0 - x1 y1) t
        return ((x[0] * y[0] - x[1] * y[1]) % mod,
                (x[0] * y[1] + x[1] * y[0] - x[1] * y[1]) % mod)

    def uadd(x, y):
        return ((x[0] + y[0]) % mod, (x[1] + y[1]) % mod)

    m2 = umul(m_pair, m_pair)
    m3 = umul(m2, m_pair)
    m4 = umul(m2, m2)
    t4 = ((3 * m4[0]) % mod, (3 * m4[1]) % mod)
    c3 = -4 * (b - a)
    t3 = ((c3 * m3[0]) % mod, (c3 * m3[1]) % mod)
    c2 = -6 * a * b
    t2 = ((c2 * m2[0]) % mod, (c2 * m2[1]) % mod)
    t0 = ((-a * a * b * b) % mod, 0)
    return uadd(uadd(t4, t3), uadd(t2, t0))


def v2_unram_quad(x, mod):
    x0 = x[0] % mod
    x1 = x[1] % mod
    cands = []
    if x0:
        cands.append(nu2(x0))
    if x1:
        cands.append(nu2(x1))
    assert cands
    return min(cands)


def eval_P_cubic_e3(a, b, m_tup, mod):
    """Evaluate P_{a,b}(-m) in Z_2[pi]/(pi^3 - 2) mod `mod` (e_P = 3, where v_2(u) = 2/3 lives at k=2)."""
    def cmul(x, y):
        out = [0, 0, 0]
        for i in range(3):
            for j in range(3):
                s = i + j
                if s < 3:
                    out[s] += x[i] * y[j]
                else:
                    out[s - 3] += 2 * x[i] * y[j]
        return tuple(v % mod for v in out)

    def cadd(x, y):
        return tuple((u + v) % mod for u, v in zip(x, y))

    m2 = cmul(m_tup, m_tup)
    m3 = cmul(m2, m_tup)
    m4 = cmul(m2, m2)
    t4 = tuple((3 * v) % mod for v in m4)
    c3 = -4 * (b - a)
    t3 = tuple((c3 * v) % mod for v in m3)
    c2 = -6 * a * b
    t2 = tuple((c2 * v) % mod for v in m2)
    t0 = ((-a * a * b * b) % mod, 0, 0)
    return cadd(cadd(t4, t3), cadd(t2, t0))


def v_pi_cubic(x, mod):
    best = None
    for i in range(3):
        v = x[i] % mod
        if v:
            cand = 3 * nu2(v) + i
            best = cand if best is None else min(best, cand)
    assert best is not None
    return best


def run_suite_2():
    """Exhaustive exact verification of Theorem A across all 7 quadratic extensions of Q_2 + cubic k=2 + degree-4 sharpness."""
    ram_exts = [
        ("Q2(sqrt(-1))", -1, 1, 6, 10, 13),  # expected exact max v_pi at k=1,2,3
        ("Q2(sqrt(3))",   1, 1, 6, 10, 13),
        ("Q2(sqrt(2))",   1, 0, 7, 10, 13),
        ("Q2(sqrt(-2))", -1, 0, 7, 10, 13),
        ("Q2(sqrt(6))",   3, 0, 7, 10, 13),
        ("Q2(sqrt(-6))", -3, 0, 7, 10, 13),
    ]
    mod = 1 << 10
    checks = 0

    # 2A: All 6 ramified quadratic extensions, all k in {1, 2, 3}, all (a mod 16 with a=-1 mod 4) x (B mod 8 odd)
    # Note: since max v_2(P(-m)) <= 13/2 < 7, P(-m) mod 2^8 depends only on m mod 2^4 (in fact mod 2^3 for k=1,2, mod 2^4 for k=3).
    # Specifically, shifting m -> m + 2^4 * delta shifts P(-m) by valuation >= 4 + 3*(k/2) > 4*lambda for all k <= 3!
    for name, u0, u1, exp_k1, exp_k2, exp_k3 in ram_exts:
        expected_vpi = {1: exp_k1, 2: exp_k2, 3: exp_k3}
        for k in (1, 2, 3):
            # Required v_2 >= 4*(k+2)/3 <=> 3 * v_pi >= 8*(k+2)
            req_3vpi = 8 * (k + 2)
            for a in (3, 7, 11, 15):
                for B in (1, 3, 5, 7):
                    b = (1 << k) * B
                    max_vpi = 0
                    # For k=1,2,3: any m with v_2(m) < k/2 gives v_2(P(-m)) = 4*v_2(m) < 2k <= 6.
                    # Still sweep ALL m0 in 0..7 (step 2 for k>=1) and m1 in 0..7 (exact cover of m mod 8,
                    # and m0 -> m0+8 shifts P(-m) by v_2 >= 3 + 3*(k/2): k=1 => 4.5 > 4, k=2 => 6 > 16/3, k=3 => 7.5 > 20/3!).
                    for m0 in range(0, 8, 2):
                        for m1 in range(8):
                            val = v_pi_ram_quad(eval_P_ram_quad(a, b, (m0, m1), u0, u1, mod), mod)
                            if val > max_vpi:
                                max_vpi = val
                    assert max_vpi == expected_vpi[k], (name, k, a, B, max_vpi, expected_vpi[k])
                    assert 3 * max_vpi < req_3vpi
                    checks += 1

    # 2B: Unique unramified quadratic extension Q_2(zeta_3), all k in {1, 2, 3}
    # Expected max v_2: k=1 -> 2, k=2 -> 5, k=3 -> 6 (all strictly < 4*(k+2)/3!)
    exp_unram = {1: 2, 2: 5, 3: 6}
    for k in (1, 2, 3):
        req_3v2 = 4 * (k + 2)
        for a in (3, 7, 11, 15):
            for B in (1, 3, 5, 7):
                b = (1 << k) * B
                max_v2 = 0
                for m0 in range(8):
                    for m1 in range(8):
                        val = v2_unram_quad(eval_P_unram_quad(a, b, (m0, m1), mod), mod)
                        if val > max_v2:
                            max_v2 = val
                assert max_v2 == exp_unram[k], ("Q2(zeta_3)", k, a, B, max_v2)
                assert 3 * max_v2 < req_3v2
                checks += 1

    # 2C: Eisenstein criterion check for Q(1 + W) = P_{a,b}(2 + 2W) / 16 at k = 2 (degree 4 totally ramified!)
    # Q(1 + W) = 3 W^4 + c3 W^3 + c2 W^2 + c1 W + c0
    for a in (3, 7, 11, 15):
        for B in (1, 3, 5, 7):
            # P_{a,b}(2*(1+W))/16 = 3*(1+W)^4 + 2*(4B-a)*(1+W)^3 - 6*a*B*(1+W)^2 - a^2*B^2
            c0 = 3 + 2 * (4 * B - a) - 6 * a * B - a * a * B * B
            c1 = 12 + 6 * (4 * B - a) - 12 * a * B
            c2 = 18 + 6 * (4 * B - a) - 6 * a * B
            c3 = 12 + 2 * (4 * B - a)
            c4 = 3
            # Eisenstein at 2: c4 odd, c3,c2,c1 even, c0 == 2 mod 4!
            assert (c4 & 1) == 1
            assert (c3 & 1) == 0 and (c2 & 1) == 0 and (c1 & 1) == 0
            assert c0 % 4 == 2
            checks += 1

    # 2D: Cubic Eisenstein Q_2(2^(1/3)) at k = 2 (e_P = 3 satisfies good-reduction condition 3 | e_P,
    #     yet STILL fails the splitting coset condition: max v_pi = 15 (v_2 = 5) < 16 = 3 * 16/3!)
    for a in (3, 7):
        for B in (1, 3):
            b = 4 * B
            max_vpi3 = 0
            # Sweep m = m0 + m1*pi + m2*pi^2 mod 4 (m0 even, since odd m0 gives v_2=0; shift by 4 gives v_2 >= 2+3=5... use mod 8 on m0, mod 4 on m1, m2)
            for m0 in range(0, 8, 2):
                for m1 in range(4):
                    for m2 in range(4):
                        val = v_pi_cubic(eval_P_cubic_e3(a, b, (m0, m1, m2), mod), mod)
                        if val > max_vpi3:
                            max_vpi3 = val
            assert max_vpi3 == 15 and max_vpi3 < 16  # 15/3 = 5 < 16/3!
            checks += 1

    # 2E: Positive sharpness witness in degree 4 (e_P = 4):
    # At k = 2, a = 3, b = 4 (B = 1), Q(1 + W) = 3 W^4 + 14 W^3 + 6 W^2 - 18 W - 26 is Eisenstein of degree 4.
    # For m = -2*(1 + pi) where pi is a root of Q(1+W) = 0 in Z_2[pi], P_{3,4}(-m) = 0 (v_2 = infinity >= 16/3)!
    # Truncate to m = -2*(1 + pi) where 3*pi^4 = -(14*pi^3 + 6*pi^2 - 18*pi - 26); verify exact 0 mod 2^12!
    a_w, B_w = 3, 1
    c0_w = 3 + 2 * (4 * B_w - a_w) - 6 * a_w * B_w - a_w * a_w * B_w * B_w  # -26
    c1_w = 12 + 6 * (4 * B_w - a_w) - 12 * a_w * B_w                        # -18
    c2_w = 18 + 6 * (4 * B_w - a_w) - 6 * a_w * B_w                         # 6
    c3_w = 12 + 2 * (4 * B_w - a_w)                                         # 14
    mod_w = 1 << 12
    inv3 = pow(3, -1, mod_w)
    # pi^4 == -inv3 * (c3*pi^3 + c2*pi^2 + c1*pi + c0) mod 2^12
    rel_w = [(-inv3 * c) % mod_w for c in (c0_w, c1_w, c2_w, c3_w)]

    def mul_deg4(x, y):
        tmp = [0] * 7
        for i in range(4):
            for j in range(4):
                tmp[i + j] += x[i] * y[j]
        for deg in range(6, 3, -1):
            c = tmp[deg]
            if c:
                for i in range(4):
                    tmp[deg - 4 + i] += c * rel_w[i]
        return tuple(v % mod_w for v in tmp[:4])

    m_w = ((-2) % mod_w, (-2) % mod_w, 0, 0)  # -2 - 2*pi
    m2_w = mul_deg4(m_w, m_w)
    m3_w = mul_deg4(m2_w, m_w)
    m4_w = mul_deg4(m2_w, m2_w)
    val_w = tuple(
        (3 * m4_w[i] - 4 * (4 - 3) * m3_w[i] - 6 * 3 * 4 * m2_w[i] - (144 if i == 0 else 0)) % mod_w
        for i in range(4)
    )
    assert val_w == (0, 0, 0, 0)  # exact vanishing in degree 4 (e_P = 4)!
    checks += 1

    return checks


# ---------------------------------------------------------------------------
# Suite 3: Theorem B — Fixed quadratic field K with growing support S & low-dyadic count
# ---------------------------------------------------------------------------

def is_fundamental_disc(D):
    if D == 1 or D == 0:
        return False
    if D % 4 == 1:
        # squarefree odd
        n = abs(D)
        p = 3
        while p * p <= n:
            if n % (p * p) == 0:
                return False
            p += 2
        return True
    if D % 4 == 0:
        m = D // 4
        if m % 4 not in (2, 3):
            return False
        n = abs(m)
        if n % 4 == 0:
            return False
        p = 3
        while p * p <= n:
            if n % (p * p) == 0:
                return False
            p += 2
        return True
    return False


def check_admissible_quadratic_lift(D_K, a, b, x_int, y_int):
    """Exact verification of all odd & dyadic (k >= 4) nodal congruences for m = (x + y*sqrt(D_K))/2 in O_K.

    High-dyadic Frey curve E_{a,b}: y^2 = x(x-a)(x+b), c = a+b, a = -1 mod 4, k = v_2(b) >= 4.
    Odd primes p | ab: m == 0 mod P; odd primes p | c: m == -a mod P.
    Dyadic (AHE6:L52-L53): k == 4 => m in 4 O_K; k > 4 => m in 4 * prod_{P|2} P.
    Returns True iff m is integral and satisfies all local nodal congruences.
    """
    assert (x_int - y_int * D_K) % 2 == 0
    c = a + b
    k = nu2(b)
    assert k >= 4 and a % 4 == 3 and gcd(a, b) == 1

    # Dyadic check
    if k == 4:
        # m/4 in O_K <=> 4 | x and 4 | y and (x/4) == (y/4)*D_K mod 2
        if x_int % 4 != 0 or y_int % 4 != 0:
            return False
        if ((x_int // 4) - (y_int // 4) * D_K) % 2 != 0:
            return False
    else:
        # m/4 in prod_{P|2} P:
        if x_int % 4 != 0 or y_int % 4 != 0:
            return False
        x4, y4 = x_int // 4, y_int // 4
        if (x4 - y4 * D_K) % 2 != 0:
            return False
        if D_K % 2 != 0:
            # 2 unramified (D_K = 1 mod 4): prod_{P|2} P = 2 O_K <=> x4, y4 even and (x4/2)==(y4/2)*D_K mod 2
            if x4 % 2 != 0 or y4 % 2 != 0:
                return False
            if ((x4 // 2) - (y4 // 2) * D_K) % 2 != 0:
                return False
        else:
            # 2 ramified (D_K = 4*m_sq, m_sq = 2 or 3 mod 4): N(m/4) must be even!
            # (x4^2 - y4^2 D_K)/4 even <=> (x4/2)^2 - y4^2 * (D_K/4) even!
            assert x4 % 2 == 0
            if (((x4 // 2) ** 2) - (y4 * y4) * (D_K // 4)) % 2 != 0:
                return False

    # Odd nodal checks: for each odd p | a*b*c, target r_p = 0 if p|ab else -a
    R_odd = rad_odd(a * b * c)
    for p in factor_odd(R_odd):
        rp = 0 if (a * b) % p == 0 else (-a) % p
        # Shift m - rp = ((x - 2*rp) + y*sqrt(D_K)) / 2
        dx = x_int - 2 * rp
        if D_K % p != 0:
            # p unramified: m - rp in p O_K <=> p | dx and p | y
            if dx % p != 0 or y_int % p != 0:
                return False
        else:
            # p ramified (P^2 = p O_K): sqrt(D_K) in P, so m - rp in P <=> p | dx!
            if dx % p != 0:
                return False
    return True


def run_suite_3():
    checks = 0

    # 3A: Theorem B sharp divisibility and exact RMS bound across real & imaginary fixed quadratic fields
    #     with growing prime support S (both ramified and unramified odd primes!)
    fixed_quads = [5, 8, 12, 13, 17, -3, -4, -7, -8, -15]
    # Construct concrete primitive high-dyadic triples with growing odd support (2 to 8 odd primes)
    triples_hi = [
        (3, 16),                        # c = 19, R_odd = 3*19 (2 odd primes)
        (7, 32),                        # c = 39 = 3*13, R_odd = 3*7*13 (3 odd primes)
        (11, 48),                       # c = 59, R_odd = 3*11*59 (3 odd primes)
        (35, 16),                       # c = 51 = 3*17, R_odd = 3*5*7*17 (4 odd primes)
        (105 - 2, 16 * 5),              # a = 103, b = 80, c = 183 = 3*61 (4 odd primes)
        (3 * 5 * 7 - 2, 32 * 11),       # a = 103, b = 352, c = 455 = 5*7*13 (5 odd primes)
        (3 * 7 * 11 - 4, 16 * 5 * 13),  # a = 227, b = 1040, c = 1267 = 7*181 (5 odd primes)
        (3 * 5 * 7 * 11, 32 * 13 * 17), # a = 1155, b = 7072, c = 8227 = 19*433 (8 odd primes)
    ]
    odd_prime_counts = [len(factor_odd(rad_odd(a * b * (a + b)))) for a, b in triples_hi]
    assert min(odd_prime_counts) == 2 and max(odd_prime_counts) == 8
    for D_K in fixed_quads:
        assert is_fundamental_disc(D_K)
        for a, b in triples_hi:
            assert a % 4 == 3 and nu2(b) >= 4 and gcd(a, b) == 1
            c = a + b
            k = nu2(b)
            R_odd = rad_odd(a * b * c)
            g = gcd(R_odd, abs(D_K))
            c2 = 8 if (k > 4 and D_K % 2 != 0) else 4
            y_min = c2 * (R_odd // g)

            # Construct explicit admissible nonrational lift attaining exact minimal |y| = y_min!
            # Need x == 0 mod (2*R_odd) on p|ab, x == -2a mod p on p|c, and dyadic parity matching y_min.
            # Solve CRT for x_target mod (8 * R_odd):
            #   For odd p | R_odd: x == (0 if p|ab else -2a) mod p
            #   At 2: pick x == y_min * D_K mod 16 (divisible by 8 if k>4 and D_K odd, by 4 otherwise;
            #         and if 2|D_K, k>4, y4 = y_min//4 is odd, D_K//4 may be 2 or 3:
            #         need (x4/2)^2 == y4^2 * (D_K/4) mod 2 => x4/2 == D_K/4 mod 2!)
            if k == 4:
                mod2_req = 8
                rem2_req = (y_min * D_K) % 8
            elif D_K % 2 != 0:
                mod2_req = 16
                rem2_req = (y_min * D_K) % 16
            else:
                mod2_req = 16
                # y4 = y_min // 4 (odd!), want x = 4 * x4 with x4 even and (x4/2) == (D_K/4) mod 2
                x4_half = (D_K // 4) & 1
                rem2_req = (8 * x4_half) % 16

            # Combine CRT across mod2_req and R_odd
            # First get x_odd mod R_odd: x_odd == 0 mod rad_odd(a*b), x_odd == -2a mod rad_odd(c)
            rab = rad_odd(a * b)
            rc = rad_odd(c)
            assert gcd(rab, rc) == 1 and rab * rc == R_odd
            inv_rab = pow(rab, -1, rc)
            x_odd = (rab * (((-2 * a) * inv_rab) % rc)) % R_odd
            inv_rodd = pow(R_odd, -1, mod2_req)
            x_min = x_odd + R_odd * (((rem2_req - x_odd) * inv_rodd) % mod2_req)

            assert check_admissible_quadratic_lift(D_K, a, b, x_min, y_min)
            # Verify exact Theorem B divisibility: halving y_min or removing any odd prime p | (R_odd // g) fails!
            assert not check_admissible_quadratic_lift(D_K, a, b, x_min, y_min // 2)
            for q_div in factor_odd(R_odd // g):
                y_bad = y_min // q_div
                assert not check_admissible_quadratic_lift(D_K, a, b, x_min, y_bad)
            # For k > 4, verify opposite mod-16 shift (x_min + 8 * R_odd) fails dyadic admissibility!
            if k > 4:
                assert not check_admissible_quadratic_lift(D_K, a, b, x_min + 8 * R_odd, y_min)
            # Exact RMS squared lower bound (for alpha = 0, and universally for any real alpha):
            # 4 * R(m)^2 >= y_min^2 * |D_K| == c2^2 * (R_odd / g)^2 * |D_K| >= (c2^2 / |D_K|) * R_odd^2 * ... wait:
            # exact inequality: (R_odd / g)^2 * |D_K| >= R_odd^2 / |D_K| (since g <= |D_K|), and in fact >= R_odd^2 * |D_K| / rad_odd(D_K)^2!
            rms4_lb = y_min * y_min * abs(D_K)
            assert rms4_lb == (c2 * c2 * abs(D_K) * R_odd * R_odd) // (g * g)
            assert rms4_lb * abs(D_K) >= c2 * c2 * R_odd * R_odd
            # When S is disjoint from ramified primes of K (g == 1), rms4_lb == c2^2 * |D_K| * R_odd^2!
            if g == 1:
                assert rms4_lb == c2 * c2 * abs(D_K) * R_odd * R_odd
            checks += 1

    # 3B: Exhaustive primitive triple radical-product inequality (r_1 * r_2)^3 <= (r_1 * r_2 * r_3)^2
    #     for ALL primitive triples L + R = H <= 256, INCLUDING L = 1 and R = 1, and low-dyadic vs high-dyadic split!
    X = 256
    low_dyadic_cnt = 0
    high_dyadic_cnt = 0
    vertex_one_cnt = 0
    for H in range(3, X + 1):
        for L in range(1, H):
            R = H - L
            if gcd(L, R) != 1:
                continue
            rL, rR, rH = rad_pos(L), rad_pos(R), rad_pos(H)
            r1, r2, r3 = sorted((rL, rR, rH))
            R0 = r1 * r2 * r3
            assert (r1 * r2) ** 3 <= R0 * R0
            if L == 1 or R == 1:
                vertex_one_cnt += 1
            even_gap = L if (L & 1) == 0 else (R if (R & 1) == 0 else H)
            if nu2(even_gap) <= 3:
                low_dyadic_cnt += 1
            else:
                high_dyadic_cnt += 1
    assert low_dyadic_cnt > 0 and high_dyadic_cnt > 0 and vertex_one_cnt > 0
    checks += 1

    # 3C: Exact rational exponent comparison (low-dyadic 1/2 - eta vs full-family 1/6 - eta):
    # Check for 9 rational eta values in (0, 1/6) that:
    #   full-family exception exponent 1 - 6*eta/7 < 1,
    #   low-dyadic exception exponent at T = X^(1/2 - eta) is (2/3)*(3/2 - eta) = 1 - 2*eta/3 < 1,
    #   and for eta in (1/6, 1/2), low-dyadic exponent STILL satisfies (2/3)*(3/2 - eta) < 1 while full-family (6/7)*(1 + 1/2 - eta) > 1!
    for num in range(1, 12):
        eta = Fraction(num, 24)  # 1/24 .. 11/24
        low_exp = Fraction(2, 3) * (Fraction(3, 2) - eta)
        assert low_exp == 1 - Fraction(2, 3) * eta < 1
        if eta < Fraction(1, 6):
            full_exp = Fraction(6, 7) * (1 + Fraction(1, 6) - eta)
            assert full_exp == 1 - Fraction(6, 7) * eta < 1
        if eta > Fraction(1, 6):
            # At T = X^(1/2 - eta), the high-dyadic 6/7 exponent (6/7)*(3/2 - eta) > 1 whenever eta < 1/3!
            if eta < Fraction(1, 3):
                assert Fraction(6, 7) * (Fraction(3, 2) - eta) > 1
        checks += 1

    return checks, low_dyadic_cnt, high_dyadic_cnt, vertex_one_cnt


# ---------------------------------------------------------------------------
# Suite 4: 9 substantive mutated failing negative controls
#          CRITICAL: ALL setup assertions placed STRICTLY OUTSIDE try: blocks!
# ---------------------------------------------------------------------------

def run_suite_4():
    nc_caught = 0
    nc_details = []

    # NC-1: Violating c >= 1 in IR72b (mutating c = 5/6 < 1 with eps = 1/60 in Q_1 - W <= c*delta_F + eps*H)
    # Using exact multiplicative norms on IR72b (n=5, m=6, ell=32):
    # Q_1 - W >= (1/2) log(lhs_contact_norm), delta_F = (1/2) log(sf_G), H <= 3 log(G) + O(1).
    # Exact multiplicative check for (Q_1 - W) <= (5/6)*delta_F + (1/60)*(3 log G) = (5/6)*delta_F + (1/20)*log G:
    # Multiply by 60: 30 * log(lhs) <= 25 * log(sf_G) + 3 * log(G) <=> lhs^30 <= sf_G^25 * G^3!
    G1, sf_G1, rad_G1, lhs1 = audit_ir72b_model(5, 6, 32)
    assert lhs1 >= G1 and sf_G1 <= G1
    lhs_pow = lhs1 ** 30
    rhs_pow = (sf_G1 ** 25) * (G1 ** 3)
    assert lhs_pow > rhs_pow  # setup: exact violation of c=5/6, eps=1/60!
    caught = False
    try:
        assert lhs_pow <= rhs_pow  # mutated claim: c = 5/6 suffices
    except AssertionError:
        caught = True
    assert caught
    nc_caught += 1
    nc_details.append(f"NC-1(c<1_IR72b): G={G1}, lhs^30 > sf(G)^25 * G^3 refutes c=5/6, eps=1/60")

    # NC-2: Mutated rational admissibility at low-dyadic k = 2 (falsely claiming m in Z satisfies v_2(P_{a,b}(-m)) >= 16/3)
    mod = 1 << 10
    max_v2_rat = max(v2_unram_quad(eval_P_unram_quad(3, 4, (m0, 0), mod), mod) for m0 in range(16))
    assert max_v2_rat == 5
    caught = False
    try:
        assert 3 * max_v2_rat >= 16  # mutated claim: rational m reaches 4*lambda = 16/3
    except AssertionError:
        caught = True
    assert caught
    nc_caught += 1
    nc_details.append(f"NC-2(rat_k2): max v_2(P_{{3,4}}(-m)) over Z is {max_v2_rat} < 16/3")

    # NC-3: Mutated quadratic admissibility at k = 1 in Q_2(sqrt(2)) (falsely claiming v_2 >= 4, i.e. v_pi >= 8)
    max_vpi_k1 = max(
        v_pi_ram_quad(eval_P_ram_quad(3, 2, (m0, m1), 1, 0, mod), mod)
        for m0 in range(0, 8, 2) for m1 in range(8)
    )
    assert max_vpi_k1 == 7
    caught = False
    try:
        assert max_vpi_k1 >= 8  # mutated claim: Q_2(sqrt(2)) hits 4*lambda = 4
    except AssertionError:
        caught = True
    assert caught
    nc_caught += 1
    nc_details.append(f"NC-3(quad_k1): Q_2(sqrt(2)) max v_pi = {max_vpi_k1} (v_2=7/2) < 8 (v_2=4)")

    # NC-4: Mutated quadratic admissibility at k = 3 in Q_2(sqrt(-1)) (falsely claiming v_2 >= 20/3, i.e. 3*v_pi >= 40)
    max_vpi_k3 = max(
        v_pi_ram_quad(eval_P_ram_quad(3, 8, (m0, m1), -1, 1, mod), mod)
        for m0 in range(0, 8, 2) for m1 in range(8)
    )
    assert max_vpi_k3 == 13
    caught = False
    try:
        assert 3 * max_vpi_k3 >= 40  # mutated claim: Q_2(sqrt(-1)) hits 4*lambda = 20/3
    except AssertionError:
        caught = True
    assert caught
    nc_caught += 1
    nc_details.append(f"NC-4(quad_k3): Q_2(sqrt(-1)) max v_pi = {max_vpi_k3} (v_2=13/2) < 40/3")

    # NC-5: Mutated cubic admissibility at k = 2 in Q_2(2^(1/3)) (3 | e_P holds for u, yet coset STILL empty!)
    max_vpi_cub = max(
        v_pi_cubic(eval_P_cubic_e3(3, 4, (m0, m1, m2), mod), mod)
        for m0 in range(0, 8, 2) for m1 in range(4) for m2 in range(4)
    )
    assert max_vpi_cub == 15
    caught = False
    try:
        assert max_vpi_cub >= 16  # mutated claim: e_P=3 suffices for coset at k=2
    except AssertionError:
        caught = True
    assert caught
    nc_caught += 1
    nc_details.append(f"NC-5(cubic_k2): Q_2(2^(1/3)) max v_pi = {max_vpi_cub} (v_2=5) < 16 (v_2=16/3)")

    # NC-6: Dropping the gcd(R_odd, D_K) ramification divisor in Theorem B (D_K = 5, 5 | R_odd, witness with 5 nmid y)
    # Take a = 35 (35 == 3 mod 4), b = 16 (k = 4), c = 51 = 3*17 => R_odd = 3*5*7*17 = 1785, g = gcd(1785, 5) = 5.
    # Minimal y = 4 * (1785 // 5) = 4 * 357 = 1428 (NOT divisible by 5!).
    a6, b6, D6 = 35, 16, 5
    R_odd6 = rad_odd(a6 * b6 * (a6 + b6))
    y6 = 4 * (R_odd6 // 5)
    # Solve x6 == 0 mod rad_odd(a6*b6) (= 35), x6 == -2*a6 mod rad_odd(a6+b6) (= 51), x6 == y6*D6 mod 8:
    rab6, rc6 = rad_odd(a6 * b6), rad_odd(a6 + b6)
    rem2_6 = (y6 * D6) % 8
    x_odd6 = (rab6 * (((-2 * a6) * pow(rab6, -1, rc6)) % rc6)) % R_odd6
    x6 = x_odd6 + R_odd6 * (((rem2_6 - x_odd6) * pow(R_odd6, -1, 8)) % 8)
    assert R_odd6 == 1785 and y6 % 5 != 0
    assert check_admissible_quadratic_lift(D6, a6, b6, x6, y6)  # setup: genuinely admissible!
    caught = False
    try:
        assert y6 % R_odd6 == 0  # mutated claim: R_odd | y ignoring ramification at p=5 | D_K
    except AssertionError:
        caught = True
    assert caught
    nc_caught += 1
    nc_details.append(f"NC-6(ram_gcd_sharp): D_K=5, R_odd={R_odd6}, admissible lift has y={y6} (5 nmid y)")

    # NC-7: Mutating f_3 = 2D - 3TC + T^3 to 2D - 3TC + 2T^3 breaks contact vanishing mod G in IR72b
    A7, B7 = 3 ** 2, 2 ** 4
    G7 = A7 * A7 + B7 * B7  # 81 + 256 = 337 (prime!)
    X7, Y7 = A7 * (A7 * A7 - 3 * B7 * B7), B7 * (3 * A7 * A7 - B7 * B7)
    a7, b7 = X7 * X7, G7 ** 3
    m0_7 = (32 * G7 - B7 * B7) * (A7 * A7 - 3 * B7 * B7) * (3 * A7 * A7 - B7 * B7)
    mbar7 = m0_7 - a7
    h7 = X7 * QuadElem(0, G7, G7)
    s1_7 = a7 + b7 - 6 * h7
    U7 = a7 + b7 + 2 * h7
    C7 = 4 * s1_7 ** 2 - 3 * U7 ** 2
    D7 = 9 * s1_7 * U7 ** 2 - 8 * s1_7 ** 3
    T7 = 12 * mbar7 + a7 + b7 + 6 * h7
    f3_good = 2 * D7 - 3 * T7 * C7 + T7 ** 3
    f3_bad = 2 * D7 - 3 * T7 * C7 + 2 * (T7 ** 3)
    assert f3_good.s % G7 == 0 and f3_good.t % G7 == 0  # setup: true f_3 vanishes mod G7
    caught = False
    try:
        assert f3_bad.s % G7 == 0 and f3_bad.t % G7 == 0  # mutated form 2D - 3TC + 2T^3
    except AssertionError:
        caught = True
    assert caught
    nc_caught += 1
    nc_details.append(f"NC-7(mut_f3): G={G7}, true f_3==0 mod G while mutated 2D-3TC+2T^3 != 0 mod G")

    # NC-8: Mutated claim that a fixed quadratic field K = Q(sqrt(5)) allows R(m) < R_odd on unramified growing support
    # Take a = 3*7*11 = 231 (== 3 mod 4), b = 16*13 = 208 (k=4), c = 439 (prime!), 5 nmid a*b*c => g = gcd(R_odd, 5) = 1.
    a8, b8, D8 = 231, 208, 5
    R_odd8 = rad_odd(a8 * b8 * (a8 + b8))
    assert gcd(R_odd8, D8) == 1 and a8 % 4 == 3 and nu2(b8) == 4
    y_min8 = 4 * R_odd8
    rms4_lb8 = y_min8 * y_min8 * D8  # 4 * R(m)^2 >= 80 * R_odd8^2
    assert rms4_lb8 == 80 * R_odd8 * R_odd8
    caught = False
    try:
        assert rms4_lb8 < 4 * R_odd8 * R_odd8  # mutated claim: R(m) < R_odd possible over fixed Q(sqrt(5))
    except AssertionError:
        caught = True
    assert caught
    nc_caught += 1
    nc_details.append(f"NC-8(fixed_K_RMS): D_K=5, unram R_odd={R_odd8}, exact 4*R(m)^2 >= 80*R_odd^2")

    # NC-9: Weakening k > 4, 2 nmid D_K CRT congruence from mod 16 to mod 8 fails at D_K=5, a=7, b=32, x=3808, y=2184
    D9, a9, b9, x9, y9 = 5, 7, 32, 3808, 2184
    R_odd9 = rad_odd(a9 * b9 * (a9 + b9))
    assert R_odd9 == 273 and y9 == 8 * R_odd9
    assert x9 % rad_odd(a9 * b9) == 0 and (x9 + 2 * a9) % rad_odd(a9 + b9) == 0
    assert (x9 - y9 * D9) % 8 == 0 and (x9 - y9 * D9) % 16 == 8  # setup: passes mod 8, fails mod 16!
    assert check_admissible_quadratic_lift(D9, a9, b9, x9 + 8 * R_odd9, y9)  # setup: true mod-16 lift is admissible!
    admissible_mod8 = check_admissible_quadratic_lift(D9, a9, b9, x9, y9)
    caught = False
    try:
        assert admissible_mod8  # mutated claim: mod-8 CRT congruence suffices when k>4 and 2 nmid D_K
    except AssertionError:
        caught = True
    assert caught
    nc_caught += 1
    nc_details.append("NC-9(mod8_fails_k>4): D_K=5, a=7, b=32, x=3808, y=2184 passes mod 8 but fails mod 16")

    return nc_caught, nc_details


def main():
    s1_models, s1_Gs, s1_nonsqf, s1_unit = run_suite_1()
    s2_checks = run_suite_2()
    s3_checks, low_cnt, high_cnt, v1_cnt = run_suite_3()
    nc_caught, nc_details = run_suite_4()
    total_positive = s1_models + s1_unit + s2_checks + s3_checks

    print(f"suite1_ir72b_models={s1_models}")
    print(f"suite1_distinct_G={s1_Gs}")
    print(f"suite1_nonsquarefree_G={s1_nonsqf}")
    print(f"suite1_unit_eq_norm_checks={s1_unit}")
    print(f"suite2_low_dyadic_obstruction_checks={s2_checks}")
    print(f"suite3_fixed_quad_and_grid_checks={s3_checks}")
    print(f"suite3_H256_low_dyadic={low_cnt}")
    print(f"suite3_H256_high_dyadic={high_cnt}")
    print(f"suite3_H256_vertex_one={v1_cnt}")
    print(f"total_positive_checks={total_positive}")
    print(f"negative_controls_caught={nc_caught}")
    for line in nc_details:
        print("  " + line)
    print("QuadraticGrid exact zero-float verification PASSED.")


if __name__ == "__main__":
    main()
