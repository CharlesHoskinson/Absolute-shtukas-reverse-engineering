#!/usr/bin/env python3
"""
Reciprocal: Exact zero-float verification of
rounds/091/Reciprocal.md, rounds/091/Equivalence.md, rounds/091/Separation.md,
and cross-checks with rounds/092/Barrier.md and IR62/IR64/IR65.

Pure Python standard library ONLY. Zero floats used in any proof or assertion.
"""

from fractions import Fraction as Q
from functools import cache
from math import gcd, isqrt, prod


# =============================================================================
# 1. Exact integer arithmetic & prime factorization
# =============================================================================

@cache
def factorize(n: int) -> tuple[tuple[int, int], ...]:
    """Exact prime factorization of positive integer n as sorted (p, e) tuples."""
    assert isinstance(n, int) and n > 0
    res = []
    d = 2
    while d * d <= n:
        if n % d == 0:
            e = 0
            while n % d == 0:
                n //= d
                e += 1
            res.append((d, e))
        d = 3 if d == 2 else d + 2
    if n > 1:
        res.append((n, 1))
    return tuple(res)


def factor_dict(n: int) -> dict[int, int]:
    return dict(factorize(abs(n)))


def rad(n: int) -> int:
    assert n != 0
    return prod(p for p, _ in factorize(abs(n)))


def sf(n: int) -> int:
    assert n != 0
    return prod(p for p, e in factorize(abs(n)) if e % 2 == 1)


def v_p(n: int, p: int) -> int:
    assert n != 0 and p >= 2
    n = abs(n)
    e = 0
    while n % p == 0:
        n //= p
        e += 1
    return e


def is_square(n: int) -> bool:
    if n < 0:
        return False
    r = isqrt(n)
    return r * r == n


def squarefree_kernel(n: int) -> int:
    """Signed squarefree kernel D_sf of nonzero integer n such that n / D_sf is a square."""
    assert n != 0
    s = sf(n)
    return -s if n < 0 else s


def fundamental_discriminant(D_sf: int) -> int:
    """Fundamental discriminant Delta of Q(sqrt(D_sf)) for squarefree D_sf != 0, 1."""
    assert D_sf != 0 and D_sf != 1 and sf(D_sf) == abs(D_sf)
    return D_sf if D_sf % 4 == 1 else 4 * D_sf


def ramification_index(Delta: int, p: int) -> int:
    """Ramification index e_p in quadratic field of fundamental discriminant Delta."""
    return 2 if Delta % p == 0 else 1


def kronecker_symbol(Delta: int, p: int) -> int:
    """Kronecker symbol (Delta / p) for fundamental discriminant Delta and prime p."""
    if p == 2:
        if Delta % 2 == 0:
            return 0
        r = Delta % 8
        assert r in (1, 5)
        return 1 if r == 1 else -1
    if Delta % p == 0:
        return 0
    leg = pow(Delta % p, (p - 1) // 2, p)
    return 1 if leg == 1 else -1


# =============================================================================
# 2. Exact Quadratic Field F = Q(sqrt(D_sf)) and 2D Fractional Ideal HNF Engine
# =============================================================================

class QuadElem:
    """Exact element u + v*sqrt(D_sf) in Q(sqrt(D_sf)) with u, v in Q."""
    __slots__ = ("u", "v", "D")

    def __init__(self, u, v, D: int):
        self.u = Q(u)
        self.v = Q(v)
        self.D = D

    def __add__(self, o: "QuadElem") -> "QuadElem":
        assert self.D == o.D
        return QuadElem(self.u + o.u, self.v + o.v, self.D)

    def __sub__(self, o: "QuadElem") -> "QuadElem":
        assert self.D == o.D
        return QuadElem(self.u - o.u, self.v - o.v, self.D)

    def __mul__(self, o: "QuadElem") -> "QuadElem":
        assert self.D == o.D
        return QuadElem(
            self.u * o.u + self.D * self.v * o.v,
            self.u * o.v + self.v * o.u,
            self.D,
        )

    def scale(self, q: Q) -> "QuadElem":
        return QuadElem(self.u * q, self.v * q, self.D)

    def conj(self) -> "QuadElem":
        return QuadElem(self.u, -self.v, self.D)

    def trace(self) -> Q:
        return 2 * self.u

    def norm(self) -> Q:
        return self.u * self.u - self.D * self.v * self.v

    def inv(self) -> "QuadElem":
        n = self.norm()
        assert n != 0
        return QuadElem(self.u / n, -self.v / n, self.D)

    def sum_sq_norm(self) -> Q:
        """
        Exact sum of squared moduli over both embeddings: |sigma_1(z)|^2 + |sigma_2(z)|^2.
        - Real quadratic (D > 0): (u + v*sqrt(D))^2 + (u - v*sqrt(D))^2 = 2*(u^2 + D*v^2).
        - Imaginary quadratic (D < 0): 2*(u^2 + |D|*v^2).
        In BOTH cases: 2 * (u^2 + |D| * v^2)!
        """
        return 2 * (self.u * self.u + abs(self.D) * self.v * self.v)

    def sum_inner(self, o: "QuadElem") -> Q:
        """
        Exact real inner product Re(sigma_1(z) conj(sigma_1(w)) + sigma_2(z) conj(sigma_2(w))).
        In both real and imaginary quadratic cases: 2 * (u1*u2 + |D| * v1*v2).
        """
        assert self.D == o.D
        return 2 * (self.u * o.u + abs(self.D) * self.v * o.v)

    def is_integral(self) -> bool:
        """Exact membership in maximal order O_F."""
        if self.D % 4 == 1:
            two_u = 2 * self.u
            two_v = 2 * self.v
            return (
                two_u.denominator == 1
                and two_v.denominator == 1
                and (two_u.numerator - two_v.numerator) % 2 == 0
            )
        return self.u.denominator == 1 and self.v.denominator == 1

    def __eq__(self, o: object) -> bool:
        return isinstance(o, QuadElem) and self.D == o.D and self.u == o.u and self.v == o.v

    def __repr__(self) -> str:
        return f"QuadElem({self.u}, {self.v}, D={self.D})"


def _lcm(a: int, b: int) -> int:
    return abs(a * b) // gcd(a, b)


def hnf_2d_lattice(gens: list[QuadElem], D: int) -> tuple[QuadElem, QuadElem]:
    """
    Compute canonical upper-triangular Hermite Normal Form Z-basis (b1, b2) of
    the rank-2 Z-lattice generated by `gens` in Q(sqrt(D)) = Q + Q*sqrt(D).
    Canonical form: b1 = (a/den, 0), b2 = (c/den, d/den) with a > 0, d > 0, 0 <= c < a.
    """
    den = 1
    for g in gens:
        assert g.D == D
        den = _lcm(den, g.u.denominator)
        den = _lcm(den, g.v.denominator)
    rows = []
    for g in gens:
        x = (g.u * den).numerator
        y = (g.v * den).numerator
        if x != 0 or y != 0:
            rows.append([x, y])
    assert len(rows) >= 2

    # Reduce column 1 (y-coordinate) to find smallest positive y-pivot
    while True:
        nz = [i for i, r in enumerate(rows) if r[1] != 0]
        assert len(nz) >= 1
        piv = min(nz, key=lambda i: abs(rows[i][1]))
        if rows[piv][1] < 0:
            rows[piv] = [-rows[piv][0], -rows[piv][1]]
        changed = False
        for i in nz:
            if i == piv:
                continue
            q = rows[i][1] // rows[piv][1]
            rows[i] = [rows[i][0] - q * rows[piv][0], rows[i][1] - q * rows[piv][1]]
            changed = True
        if not changed:
            break

    nz = [i for i, r in enumerate(rows) if r[1] != 0]
    assert len(nz) == 1
    piv_row = rows[nz[0]]
    x_only = [abs(r[0]) for i, r in enumerate(rows) if i != nz[0] and r[0] != 0]
    assert len(x_only) >= 1
    a = 0
    for x in x_only:
        a = gcd(a, x)
    assert a > 0
    d = piv_row[1]
    assert d > 0
    c = piv_row[0] % a
    return (QuadElem(Q(a, den), Q(0), D), QuadElem(Q(c, den), Q(d, den), D))


class QuadLattice:
    """Exact rank-2 Z-lattice (fractional ideal or order) in Q(sqrt(D))."""
    __slots__ = ("D", "b1", "b2")

    def __init__(self, gens: list[QuadElem], D: int):
        self.D = D
        self.b1, self.b2 = hnf_2d_lattice(gens, D)

    @classmethod
    def maximal_order(cls, D: int) -> "QuadLattice":
        if D % 4 == 1:
            return cls([QuadElem(1, 0, D), QuadElem(Q(1, 2), Q(1, 2), D)], D)
        return cls([QuadElem(1, 0, D), QuadElem(0, 1, D)], D)

    @classmethod
    def principal(cls, alpha: QuadElem) -> "QuadLattice":
        O = cls.maximal_order(alpha.D)
        return cls([alpha * O.b1, alpha * O.b2], alpha.D)

    def det_uv(self) -> Q:
        """Determinant in the {1, sqrt(D)} basis: b1.u * b2.v > 0."""
        val = self.b1.u * self.b2.v - self.b1.v * self.b2.u
        assert val > 0
        return val

    def norm(self) -> Q:
        """Exact fractional ideal norm N(I) = det(I) / det(O_F)."""
        O = QuadLattice.maximal_order(self.D)
        return self.det_uv() / O.det_uv()

    def contains_elem(self, z: QuadElem) -> bool:
        assert z.D == self.D
        c2 = z.v / self.b2.v
        if c2.denominator != 1:
            return False
        rem_u = z.u - c2 * self.b2.u
        c1 = rem_u / self.b1.u
        return c1.denominator == 1

    def contains_lattice(self, other: "QuadLattice") -> bool:
        return self.contains_elem(other.b1) and self.contains_elem(other.b2)

    def index_of(self, sub: "QuadLattice") -> int:
        assert self.contains_lattice(sub)
        idx = sub.det_uv() / self.det_uv()
        assert idx.denominator == 1 and idx.numerator >= 1
        return idx.numerator

    def scale(self, q: Q) -> "QuadLattice":
        assert q != 0
        return QuadLattice([self.b1.scale(q), self.b2.scale(q)], self.D)

    def mul_elem(self, z: QuadElem) -> "QuadLattice":
        assert z.norm() != 0
        return QuadLattice([self.b1 * z, self.b2 * z], self.D)

    def conj(self) -> "QuadLattice":
        return QuadLattice([self.b1.conj(), self.b2.conj()], self.D)

    def __mul__(self, o: "QuadLattice") -> "QuadLattice":
        assert self.D == o.D
        gens = [self.b1 * o.b1, self.b1 * o.b2, self.b2 * o.b1, self.b2 * o.b2]
        return QuadLattice(gens, self.D)

    def __add__(self, o: "QuadLattice") -> "QuadLattice":
        assert self.D == o.D
        return QuadLattice([self.b1, self.b2, o.b1, o.b2], self.D)

    def inv(self) -> "QuadLattice":
        """Exact fractional ideal inverse I^{-1} = conj(I) / N(I) (valid for O_F-ideals)."""
        n = self.norm()
        return self.conj().scale(Q(1) / n)

    def trace_dual(self) -> "QuadLattice":
        """
        Exact trace dual L^* = {z in F : Tr_{F/Q}(z * L) subset Z}
        computed directly by inverting the 2x2 trace Gram matrix.
        """
        t11 = (self.b1 * self.b1).trace()
        t12 = (self.b1 * self.b2).trace()
        t22 = (self.b2 * self.b2).trace()
        det = t11 * t22 - t12 * t12
        assert det != 0
        # Dual basis d1, d2 in span(b1, b2): [d1, d2]^T = T^{-1} [b1, b2]^T
        d1 = self.b1.scale(t22 / det) + self.b2.scale(-t12 / det)
        d2 = self.b1.scale(-t12 / det) + self.b2.scale(t11 / det)
        # Verify exact Kronecker delta trace pairing
        assert (d1 * self.b1).trace() == 1
        assert (d1 * self.b2).trace() == 0
        assert (d2 * self.b1).trace() == 0
        assert (d2 * self.b2).trace() == 1
        return QuadLattice([d1, d2], self.D)

    def gram_sum_metric(self) -> tuple[Q, Q, Q]:
        """Exact Gram matrix (g11, g12, g22) in the sum-of-embeddings metric."""
        g11 = self.b1.sum_sq_norm()
        g12 = self.b1.sum_inner(self.b2)
        g22 = self.b2.sum_sq_norm()
        return (g11, g12, g22)

    def covol_sq(self) -> Q:
        """Exact squared covolume det(Gram) in the sum-of-embeddings metric."""
        g11, g12, g22 = self.gram_sum_metric()
        val = g11 * g22 - g12 * g12
        assert val > 0
        return val

    def __eq__(self, o: object) -> bool:
        return isinstance(o, QuadLattice) and self.D == o.D and self.b1 == o.b1 and self.b2 == o.b2


def exact_gauss_reduce_2d(g11: Q, g12: Q, g22: Q) -> tuple[Q, Q, Q, tuple[int, int], tuple[int, int]]:
    """
    Exact zero-float Gauss 2D lattice reduction on Gram matrix [[g11, g12], [g12, g22]].
    Returns reduced (r11, r12, r22, v1_coords, v2_coords) with:
      r11 <= r22 and 2*|r12| <= r11,
    guaranteeing r11 = lambda_1^2 EXACTLY and det unchanged.
    """
    det0 = g11 * g22 - g12 * g12
    assert g11 > 0 and g22 > 0 and det0 > 0
    v1 = (1, 0)
    v2 = (0, 1)
    while True:
        if g22 < g11:
            g11, g22 = g22, g11
            v1, v2 = v2, v1
        # Exact nearest integer to g12 / g11: floor(g12/g11 + 1/2)
        ratio = g12 / g11 + Q(1, 2)
        mu = ratio.numerator // ratio.denominator
        if mu == 0:
            break
        # v2 <- v2 - mu * v1
        g22 = g22 - 2 * mu * g12 + mu * mu * g11
        g12 = g12 - mu * g11
        v2 = (v2[0] - mu * v1[0], v2[1] - mu * v1[1])
    assert g11 <= g22
    assert 2 * abs(g12) <= g11
    assert g11 * g22 - g12 * g12 == det0
    # Hermite bound for rank-2 lattices: det >= (3/4) * lambda_1^4
    assert 4 * det0 >= 3 * g11 * g11
    return (g11, g12, g22, v1, v2)


def lattice_lambda1_sq(L: QuadLattice) -> tuple[Q, QuadElem]:
    """Return exact (lambda_1(L)^2, shortest_vector) via zero-float Gauss reduction."""
    g11, g12, g22 = L.gram_sum_metric()
    r11, _, _, v1, _ = exact_gauss_reduce_2d(g11, g12, g22)
    vec = L.b1.scale(Q(v1[0])) + L.b2.scale(Q(v1[1]))
    assert vec.sum_sq_norm() == r11
    assert L.contains_elem(vec)
    return (r11, vec)


def prime_ideals_above(D: int, p: int) -> list[QuadLattice]:
    """
    Exact prime ideals of O_F above rational prime p via Dedekind-Kummer
    on the monogenic generator omega of O_F = Z[omega].
    """
    O = QuadLattice.maximal_order(D)
    Delta = fundamental_discriminant(D)
    # Minimal polynomial X^2 + b_poly*X + c_poly of omega:
    # if D % 4 == 1: omega = (1 + sqrt(D))/2, X^2 - X + (1 - D)/4
    # else: omega = sqrt(D), X^2 - D
    if D % 4 == 1:
        omega = QuadElem(Q(1, 2), Q(1, 2), D)
        b_poly, c_poly = -1, (1 - D) // 4
    else:
        omega = QuadElem(0, 1, D)
        b_poly, c_poly = 0, -D

    roots = [r for r in range(p) if (r * r + b_poly * r + c_poly) % p == 0]
    kron = kronecker_symbol(Delta, p)
    if kron == -1:
        assert len(roots) == 0
        P = O.scale(Q(p))
        assert P.norm() == p * p
        return [P]
    elif kron == 0:
        assert len(roots) == 1
        r = roots[0]
        P = QuadLattice([QuadElem(p, 0, D), omega - QuadElem(r, 0, D)], D)
        assert P * P == O.scale(Q(p))
        assert P.norm() == p
        return [P]
    else:
        assert len(roots) == 2
        P1 = QuadLattice([QuadElem(p, 0, D), omega - QuadElem(roots[0], 0, D)], D)
        P2 = QuadLattice([QuadElem(p, 0, D), omega - QuadElem(roots[1], 0, D)], D)
        assert P1 != P2
        assert P1 * P2 == O.scale(Q(p))
        assert P1.norm() == p and P2.norm() == p
        return [P1, P2]


def radical_ideal(D: int, n: int) -> QuadLattice:
    """Exact radical ideal rad_{O_F}((n)) = prod_{p | n} prod_{P | p} P."""
    res = QuadLattice.maximal_order(D)
    for p, _ in factorize(abs(n)):
        for P in prime_ideals_above(D, p):
            res = res * P
    return res


def sqrt_delta_elem(D: int) -> QuadElem:
    """Element sqrt(Delta) in F = Q(sqrt(D)): sqrt(D) if D%4==1 else 2*sqrt(D)."""
    return QuadElem(0, 1, D) if D % 4 == 1 else QuadElem(0, 2, D)


# =============================================================================
# 3. Exact 2-adic classifier & Mahler measure check for Reciprocal.md
# =============================================================================

def classify_reciprocal_2adic(a: int, b: int, c: int, D_sf: int) -> tuple[str, int, int]:
    """
    Exact exhaustive 9-subcase 2-adic classification of Reciprocal.md:
    Returns (subcase_label, expected_rho2, expected_index_J_r).
    Here rho2 = N(Gamma)*|Delta| / (rad(|ab|)^2 * sf(c)) is ALWAYS in {1, 2, 4},
    and [J : (r)] is ALWAYS in {1, 2}.
    """
    if b % 2 == 0:
        assert a % 2 != 0 and c % 2 != 0 and D_sf % 8 == 1
        return ("A", 1, 1)
    if a % 2 != 0:
        assert c % 2 != 0 and D_sf % 8 == 5
        return ("B", 1, 1)
    va = v_p(a, 2)
    vc = v_p(c, 2)
    if va == 1:
        assert vc == 1 and D_sf % 4 == 3
        return ("C", 1, 1)
    if va == 2:
        assert vc >= 3
        if vc % 2 == 1:
            assert D_sf % 2 == 0
            return ("D1", 2, 2)
        if D_sf % 4 == 1:
            return ("D2a", 1, 1)
        assert D_sf % 4 == 3
        return ("D2b", 2, 2)
    assert va >= 3 and vc == 2
    if va % 2 == 1:
        assert D_sf % 2 == 0
        return ("E1", 4, 1)
    if D_sf % 4 == 1:
        return ("E2a", 1, 1)
    assert D_sf % 4 == 3
    return ("E2b", 2, 2)


def assert_mahler_measure_bounds(a: int, b: int, c: int) -> None:
    """
    Exact zero-float proof of M/4 < M(P_x) <= ((3 + sqrt(5))/2) * M
    for P_x(X) = b*X^2 - (a + 2b)*X + b, where M = max(|a|, b).
    """
    M = max(abs(a), b)
    ac = a * c
    if ac < 0:
        # Imaginary quadratic: |x| = |x^-1| = 1, so M(P_x) = b.
        # Since -4b < a < 0, M < 4b and b <= M.
        assert 4 * b > M and b <= M
    elif a > 0:
        # Real quadratic, a > 0: 2*M(P_x) = a + 2b + sqrt(a*c) > 2*M,
        # and 2*M(P_x) <= (3 + sqrt(5))*M.
        # Lower bound: a + 2b + sqrt(ac) > 2M:
        # If a + 2b >= 2M, trivially true since sqrt(ac) > 0.
        # Otherwise 2M - (a + 2b) > 0, check ac > (2M - a - 2b)^2.
        if a + 2 * b < 2 * M:
            assert ac > (2 * M - a - 2 * b) ** 2
        # Upper bound: a + 2b + sqrt(ac) <= (3 + sqrt(5))*M
        # iff sqrt(ac) - sqrt(5)*M <= 3M - a - 2b.
        # Note a <= M and b <= M => 3M - a - 2b >= 0!
        rhs = 3 * M - a - 2 * b
        assert rhs >= 0
        # Check sqrt(ac) <= rhs + sqrt(5)*M:
        # Equivalent (since both sides > 0) to ac <= rhs^2 + 5M^2 + 2*rhs*M*sqrt(5).
        diff = ac - (rhs * rhs + 5 * M * M)
        if diff > 0:
            assert diff * diff <= 20 * rhs * rhs * M * M
        # Also verify exact equality when a == b (i.e. a=1, b=1, c=5):
        if a == b:
            assert ac == 5 * M * M and rhs == 0
    else:
        # Real quadratic, c < 0 (so a < -4b < 0, M = -a > 4b):
        # 2*M(P_x) = M - 2b + sqrt(M*(M - 4b)).
        assert a < -4 * b and M == -a
        # Lower bound: 2*M(P_x) > M/2 iff 2*(M - 2b) + 2*sqrt(M*(M-4b)) > M
        # iff M - 4b + 2*sqrt(M*(M-4b)) > 0, ALWAYS true since M > 4b!
        assert M - 4 * b > 0
        # Upper bound: 2*M(P_x) < 2*M iff sqrt(M*(M-4b)) < M + 2b,
        # iff M*(M-4b) < (M+2b)^2 = M^2 + 4Mb + 4b^2, always true!
        assert M * (M - 4 * b) < (M + 2 * b) ** 2


def verify_full_ideal_lattice(a: int, b: int) -> dict:
    """
    Construct the ACTUAL fractional ideals u, v, C, P, Gamma, Gamma*, J, (r)
    as exact 2D Z-lattices in F = Q(sqrt(D_sf)) and assert every identity
    in rounds/091/Reciprocal.md directly at the lattice level!
    """
    assert b > 0 and gcd(a, b) == 1
    c = a + 4 * b
    ac = a * c
    assert ac != 0 and not is_square(ac)

    D = squarefree_kernel(ac)
    Delta = fundamental_discriminant(D)
    assert ac % Delta == 0
    f_sq = ac // Delta
    assert is_square(f_sq)
    f_eq = isqrt(f_sq)

    # Exact root x = (a + 2b + sqrt(ac)) / (2b) in Q(sqrt(D))
    k_ac = isqrt(ac // D)
    assert k_ac * k_ac * D == ac
    x = QuadElem(Q(a + 2 * b, 2 * b), Q(k_ac, 2 * b), D)
    x_inv = x.conj()
    # Verify x * conj(x) = 1 and x + x^-1 - 2 = a/b and x + x^-1 + 2 = c/b
    assert x * x_inv == QuadElem(1, 0, D)
    assert x + x_inv - QuadElem(2, 0, D) == QuadElem(Q(a, b), 0, D)
    assert x + x_inv + QuadElem(2, 0, D) == QuadElem(Q(c, b), 0, D)

    O = QuadLattice.maximal_order(D)
    # C = O_F + O_F * x = v^{-1}, where v is denominator ideal of x
    C_lat = QuadLattice([O.b1, O.b2, x * O.b1, x * O.b2], D)
    v_ideal = C_lat.inv()
    u_ideal = v_ideal.mul_elem(x)
    assert O.contains_lattice(u_ideal) and O.contains_lattice(v_ideal)
    assert u_ideal + v_ideal == O  # coprime
    assert u_ideal.conj() == v_ideal
    assert u_ideal * v_ideal == O.scale(Q(b))
    assert u_ideal.norm() == b and v_ideal.norm() == b

    # Zero ideal P of f = (x - 1)e in C = v^{-1} e: P = (x - 1) * v
    xm1 = x - QuadElem(1, 0, D)
    P_ideal = v_ideal.mul_elem(xm1)
    assert O.contains_lattice(P_ideal)
    assert P_ideal * P_ideal == O.scale(Q(abs(a)))
    assert P_ideal.norm() == abs(a)
    # C = P^{-1} * (x - 1)
    assert P_ideal.inv().mul_elem(xm1) == C_lat

    # Reduced contact ideal Gamma = rad_{O_F}((ab)) = rad(u * v * P)
    Gamma = radical_ideal(D, a * b)
    # Confirm Gamma is supported on exact same primes as u*v*P = (b)*P
    nG_formula = prod(p ** (2 // ramification_index(Delta, p)) for p in set(factor_dict(a)) | set(factor_dict(b)))
    assert Gamma.norm() == nG_formula

    # Trace dual Gamma* = {z : Tr(z Gamma) subset Z} == (1/sqrt(Delta)) * Gamma^{-1}
    Gamma_star = Gamma.trace_dual()
    sDelta = sqrt_delta_elem(D)
    Gamma_star_formula = Gamma.inv().mul_elem(sDelta.inv())
    assert Gamma_star == Gamma_star_formula
    assert Gamma_star.index_of(O) == abs(Delta) * nG_formula
    # Exact covolume squared in sum-of-embeddings metric: 1 / (N(Gamma)^2 * |Delta|)
    assert Gamma_star.covol_sq() == Q(1, nG_formula * nG_formula * abs(Delta))

    # J = P * Gamma^{-1} and rational r
    J = P_ideal * Gamma.inv()
    r = Q(1)
    for p in set(factor_dict(a)) | set(factor_dict(b)):
        e = ramification_index(Delta, p)
        pa = factor_dict(a).get(p, 0)
        assert (pa * e) % 2 == 0
        j_val = (pa * e) // 2 - 1
        if j_val % e != 0:
            assert p == 2
        r *= Q(p) ** (-((-j_val) // e))

    r_ideal = O.scale(r)
    assert J.contains_lattice(r_ideal)
    idx_J_r = J.index_of(r_ideal)
    assert idx_J_r in (1, 2)
    assert Q(idx_J_r) == r * r * nG_formula / abs(a)

    # Integrality AND primitivity of psi: C -> Gamma* sending f=(x-1)e to r/sqrt(Delta)
    # Under psi, C = P^{-1} f maps to P^{-1} * (r / sqrt(Delta))
    psi_C = P_ideal.inv().mul_elem(sDelta.inv().scale(r))
    assert Gamma_star.contains_lattice(psi_C)
    assert Gamma_star.index_of(psi_C) == idx_J_r
    # Verify primitivity at every prime dividing 2*|a|*b*|Delta|: psi(C) not subset p*Gamma*
    check_primes = {2} | set(factor_dict(a)) | set(factor_dict(b)) | set(factor_dict(Delta))
    for p in check_primes:
        assert not Gamma_star.scale(Q(p)).contains_lattice(psi_C)

    # Exact 2-adic classification check
    subcase, exp_rho2, exp_idx = classify_reciprocal_2adic(a, b, c, D)
    rho2 = Q(nG_formula * abs(Delta), rad(a * b) ** 2 * sf(c))
    assert rho2 == exp_rho2 and idx_J_r == exp_idx

    return {
        "a": a, "b": b, "c": c, "D": D, "Delta": Delta, "f_eq": f_eq,
        "nG": nG_formula, "r": r, "idx": idx_J_r, "rho2": rho2, "subcase": subcase,
        "O": O, "P": P_ideal, "Gamma": Gamma, "Gamma_star": Gamma_star, "J": J,
    }


# =============================================================================
# 4. Exact Cyclotomic Codifferent Verification for Dyadic Levels N = 2^j
# =============================================================================

def verify_dyadic_cyclotomic_codifferent() -> int:
    """
    For N = 2^j (j = 1, 2, 3, 4), verify directly via exact trace-matrix inversion
    on O_{2^j} = Z[zeta_{2^j}] = Z[X]/(X^{2^{j-1}} + 1) that:
      2^j * O_{2^j}^* = 2 * O_{2^j} = (1 - zeta_2) * O_{2^j}.
    """
    checked = 0
    for j in range(1, 5):
        N = 1 << j
        phi = N >> 1
        # In O_{2^j} = Z[X]/(X^phi + 1), for 0 <= r, s < phi:
        # Tr(zeta^(r+s)) = phi if r+s == 0, -phi if r+s == phi, else 0.
        # Hence T is the symmetric matrix with T[0,0] = phi and T[r, phi-r] = -phi (r >= 1).
        T = [[Q(0) for _ in range(phi)] for _ in range(phi)]
        T[0][0] = Q(phi)
        for r in range(1, phi):
            T[r][phi - r] = Q(-phi)
        # Verify exact inverse T_inv = (1/phi) * diag-antidiag sign matrix
        T_inv = [[Q(0) for _ in range(phi)] for _ in range(phi)]
        T_inv[0][0] = Q(1, phi)
        for r in range(1, phi):
            T_inv[r][phi - r] = Q(-1, phi)
        for r in range(phi):
            for c_idx in range(phi):
                entry = sum(T[r][k] * T_inv[k][c_idx] for k in range(phi))
                assert entry == (1 if r == c_idx else 0)
        # Dual basis vectors are +/- (1/phi) * zeta^k, so O_{2^j}^* = (1/phi) * O_{2^j}
        # Hence N * O_{2^j}^* = (N / phi) * O_{2^j} = 2 * O_{2^j}!
        assert Q(N, phi) == 2
        checked += 1
    return checked


# =============================================================================
# 5. Audit Suite A: rounds/091/Reciprocal.md
# =============================================================================

def audit_reciprocal() -> dict:
    # A1. Full replay of rounds/091/check.py:19-45 plus sharpened assertions
    counts = [0, 0, 0, 0]
    subcase_counts = {}
    rho2_set = set()
    max_f_eq = 0
    total_grid = 0
    converse_abc_checked = 0
    trivial_112_witnesses = []
    hit_lower_C_bound = False
    hit_upper_C_bound = False

    for b in range(1, 151):
        for a in range(-150, 151):
            c = a + 4 * b
            if a == 0 or c == 0 or gcd(a, b) > 1:
                continue
            ac = a * c
            if is_square(ac):
                continue
            D = squarefree_kernel(ac)
            assert D != 1
            Delta = fundamental_discriminant(D)
            assert ac % Delta == 0 and is_square(ac // Delta)
            f_eq = isqrt(ac // Delta)
            if f_eq > max_f_eq:
                max_f_eq = f_eq

            nG = 1
            r = Q(1)
            for p in set(factor_dict(a)) | set(factor_dict(b)):
                e = ramification_index(Delta, p)
                nG *= p ** (2 // e)
                pa = factor_dict(a).get(p, 0)
                assert (pa * e) % 2 == 0
                j_val = (pa * e) // 2 - 1
                if j_val % e != 0:
                    assert p == 2
                r *= Q(p) ** (-((-j_val) // e))
            idx = r * r * nG / abs(a)
            assert idx in (1, 2)
            rho2 = Q(nG * abs(Delta), rad(a * b) ** 2 * sf(c))
            # Sharpened theorem: rho2 in {1, 2, 4} ALWAYS (vs check.py:42's 2^-2..2^3)
            assert rho2 in (1, 2, 4)
            rho2_set.add(rho2)

            subcase, exp_rho2, exp_idx = classify_reciprocal_2adic(a, b, c, D)
            assert rho2 == exp_rho2 and idx == exp_idx
            subcase_counts[subcase] = subcase_counts.get(subcase, 0) + 1

            # Exact zero-float Mahler measure bounds
            assert_mahler_measure_bounds(a, b, c)

            # Converse abc reduction (Equivalence.md:26-32) exact verification on ALL grid points
            g0 = gcd(abs(a), 4 * b)
            assert g0 == gcd(abs(a), 4) and g0 in (1, 2, 4)
            u, v, w = a // g0, (4 * b) // g0, c // g0
            assert u + v == w and gcd(abs(u), abs(v)) == 1 and gcd(abs(u), abs(w)) == 1
            if a > 0:
                A, B, C_abc = u, v, w
            elif -4 * b < a < 0:
                A, B, C_abc = -u, w, v
            else:
                A, B, C_abc = v, -w, -u
            assert A > 0 and B > 0 and C_abc > 0 and A + B == C_abc and gcd(A, B) == 1
            M = max(abs(a), b)
            assert 4 * C_abc >= M and C_abc <= 5 * M
            if 4 * C_abc == M:
                hit_lower_C_bound = True
            if C_abc == 5 * M:
                hit_upper_C_bound = True
            assert abs(c) <= 5 * M
            assert rad(c) ** 2 <= abs(c) * sf(c)
            assert rad(A * B * C_abc) ** 2 <= 20 * (rad(a * b) ** 2) * M * sf(c)
            if (A, B, C_abc) == (1, 1, 2):
                trivial_112_witnesses.append((a, b, c))
            converse_abc_checked += 1

            counts[(2 if D < 0 else 0) + (1 if idx == 2 else 0)] += 1
            total_grid += 1

    # Exact reproduction of rounds/091/check.txt:1
    assert counts == [14036, 1300, 10993, 1007]
    assert total_grid == 27336
    assert rho2_set == {Q(1), Q(2), Q(4)}
    assert set(subcase_counts.keys()) == {"A", "B", "C", "D1", "D2a", "D2b", "E1", "E2a", "E2b"}
    assert sorted(trivial_112_witnesses) == [(-8, 1, -4), (-2, 1, 2), (4, 1, 8)]
    assert hit_lower_C_bound and hit_upper_C_bound

    # A2. Deep actual 2D lattice verification on b in [1, 40], a in [-40, 40]
    lattice_grid_count = 0
    for b in range(1, 41):
        for a in range(-40, 41):
            c = a + 4 * b
            if a == 0 or c == 0 or gcd(a, b) > 1 or is_square(a * c):
                continue
            verify_full_ideal_lattice(a, b)
            lattice_grid_count += 1

    # A3. Non-principal class group & sharpness witnesses (imaginary & real quadratic)
    # W1: Delta = -15 (h_F = 2), [J:(r)] = 1, P and Gamma non-principal
    w_m15 = verify_full_ideal_lattice(-3, 2)
    assert w_m15["Delta"] == -15 and w_m15["idx"] == 1
    # Prove P (norm 3) is non-principal: no (s,t) with s^2 + 15*t^2 = 12
    assert not any(s * s + 15 * t * t == 12 for t in range(-2, 3) for s in range(-4, 5))

    # W2: Delta = -24 (h_F = 2), [J:(r)] = 2, J non-principal, level-1 +1/2 log 2 SHARP
    w_m24 = verify_full_ideal_lattice(-4, 7)
    assert w_m24["Delta"] == -24 and w_m24["idx"] == 2 and w_m24["r"] == Q(2, 7)
    # Prove J is non-principal & min_{lambda in J\{0}} [J:(lambda)] = 2 via exact Gauss reduction
    l1_J_m24, _ = lattice_lambda1_sq(w_m24["J"])
    # For imaginary quadratic, ||lambda||^2 = 2 * N(lambda), so [J:(lambda)] = N(lambda)/N(J) = ||lambda||^2 / (2*N(J))
    min_idx_m24 = l1_J_m24 / (2 * w_m24["J"].norm())
    assert min_idx_m24 == 2  # Strictly > 1, proving +1/2 log 2 is UNIMPROVABLE by ANY F-linear map!

    # W3: Delta = -56 (h_F = 4), [J:(r)] = 2, P and J BOTH non-principal
    w_m56 = verify_full_ideal_lattice(-28, 9)
    assert w_m56["Delta"] == -56 and w_m56["idx"] == 2 and w_m56["r"] == Q(2, 3)
    assert not any(x * x + 14 * y * y == 7 for y in range(-2, 3) for x in range(-3, 4))
    l1_J_m56, _ = lattice_lambda1_sq(w_m56["J"])
    assert l1_J_m56 / (2 * w_m56["J"].norm()) == 2

    # W4: Delta = -8 (h_F = 1), [J:(r)] = 2, yet p_2 = (sqrt(-2)) principal achieves index 1
    w_m8 = verify_full_ideal_lattice(-4, 3)
    assert w_m8["Delta"] == -8 and w_m8["idx"] == 2 and w_m8["r"] == Q(2, 3)
    lam_m8 = QuadElem(0, Q(1, 3), -2)  # sqrt(-2)/3
    assert QuadLattice.principal(lam_m8) == w_m8["J"]
    l1_J_m8, _ = lattice_lambda1_sq(w_m8["J"])
    assert l1_J_m8 / (2 * w_m8["J"].norm()) == 1

    # W5: Delta = -23 (h_F = 3, odd class number > 1): split primes p_2, p_3 non-principal
    w_m23 = verify_full_ideal_lattice(-1, 6)
    assert w_m23["Delta"] == -23 and w_m23["idx"] == 1
    # Neither 2 nor 3 is a norm in O_F: s^2 + 23*t^2 in {8, 12} has no integer solution
    assert not any(s * s + 23 * t * t in (8, 12) for t in range(-2, 3) for s in range(-4, 5))

    # W6: Real quadratic Delta = 40 (h_F = 2), [J:(r)] = 2, J non-principal (p_2 non-principal mod 5)
    w_40 = verify_full_ideal_lattice(4, 9)
    assert w_40["Delta"] == 40 and w_40["idx"] == 2 and w_40["r"] == Q(2, 3)
    assert not any((x * x - 10 * y * y) % 5 in (2, 3) for x in range(5) for y in range(5))

    # W7: Real quadratic Delta = 60 (h_F = 2), [J:(r)] = 1, P = p_2 and Gamma = p_2*(7) non-principal (mod 5)
    w_60 = verify_full_ideal_lattice(2, 7)
    assert w_60["Delta"] == 60 and w_60["idx"] == 1 and w_60["r"] == Q(1, 7)
    assert not any((x * x - 15 * y * y) % 5 in (2, 3) for x in range(5) for y in range(5))

    # W8: Real quadratic Delta = 12 (h_F = 1), [J:(r)] = 2, p_2 = (1+sqrt(3)) principal,
    # YET rational r=2 has strictly smaller max-embedding norm than EVERY generator of p_2!
    w_12 = verify_full_ideal_lattice(12, 1)
    assert w_12["Delta"] == 12 and w_12["idx"] == 2 and w_12["r"] == 2
    # Any unit-shifted generator of p_2 = (1+sqrt(3)) has norm +/-2 and min max(|sigma_1|,|sigma_2|) = 1+sqrt(3) > 2
    # Check exact inequality: (1 + sqrt(3)) > 2 iff sqrt(3) > 1 iff 3 > 1!
    # And next smaller conjugate |(1+sqrt(3))*(2-sqrt(3))| = |sqrt(3)-1| < 1, whose conjugate is 1+sqrt(3) > 2!
    gen_p2 = QuadElem(1, 1, 3)
    eps_3 = QuadElem(2, 1, 3)
    assert gen_p2.norm() == -2 and eps_3.norm() == 1
    assert QuadLattice.principal(gen_p2) == prime_ideals_above(3, 2)[0]
    assert QuadLattice.principal(gen_p2) == w_12["J"]
    # For k=0: |1+sqrt(3)| > 2; for k=-1: |(1+sqrt(3))(2-sqrt(3))| = sqrt(3)-1, conj = 1+sqrt(3) > 2;
    # for all k != 0, -1: one embedding exceeds (1+sqrt(3))*(2+sqrt(3)) > 2.
    assert (gen_p2 * eps_3.inv()) == QuadElem(-1, 1, 3)

    # W9: Real quadratic Delta = 8 (h_F = 1), [J:(r)] = 2, p_2 = (sqrt(2)) achieves balanced norm sqrt(2) < 2
    w_8 = verify_full_ideal_lattice(4, 1)
    assert w_8["Delta"] == 8 and w_8["idx"] == 2 and w_8["r"] == 2
    assert QuadLattice.principal(QuadElem(0, 1, 2)) == w_8["J"]

    # A4. Dyadic cyclotomic codifferent & pure-top integrality/primitivity checks
    dyadic_checked = verify_dyadic_cyclotomic_codifferent()
    for w_dy in (w_m15, w_m24):
        sDelta_dy = sqrt_delta_elem(w_dy["D"])
        psi1_C = w_dy["P"].inv().mul_elem(sDelta_dy.inv().scale(w_dy["r"]))
        # Pure-top map at N = 2^j (j >= 1) multiplies by (1 - zeta_2) = 2 into Gamma* tensor 2*O_{2^j}
        psi2j_C = psi1_C.scale(Q(2))
        target_2j = w_dy["Gamma_star"].scale(Q(2))
        assert target_2j.contains_lattice(psi2j_C)
        assert not target_2j.scale(Q(2)).contains_lattice(psi2j_C)  # primitive at 2!

    # A5. Non-maximal vs maximal order discriminant & trace-dual checks
    # (i) D = -15 == 1 (mod 4): Z[sqrt(-15)] has index 2 in O_F, disc -60 = 4*Delta, dual index 2 larger
    O_m15 = w_m15["O"]
    O_nonmax_m15 = QuadLattice([QuadElem(1, 0, -15), QuadElem(0, 1, -15)], -15)
    assert O_m15.index_of(O_nonmax_m15) == 2
    assert O_nonmax_m15.trace_dual().index_of(O_m15.trace_dual()) == 2
    # (ii) Equation order Z[b*x] on (a,b,c) = (-28, 9, 8) (f_eq = 4, ac = -224, Delta = -56):
    # b*x = (a + 2b + sqrt(ac))/2 = (-10 + 4*sqrt(-14))/2 = -5 + 2*sqrt(-14)
    # Note: wait, check trace-matrix determinant of {1, b*x} equals ac = -224!
    bx_m56 = QuadElem(-5, 2, -14)
    O_eq_m56 = QuadLattice([QuadElem(1, 0, -14), bx_m56], -14)
    assert w_m56["O"].index_of(O_eq_m56) == 2  # Wait: check! Z[b*x] = Z[2*sqrt(-14)] has disc 4*(-14)*4 = -224 = ac!
    t11 = (O_eq_m56.b1 * O_eq_m56.b1).trace()
    t12 = (O_eq_m56.b1 * O_eq_m56.b2).trace()
    t22 = (O_eq_m56.b2 * O_eq_m56.b2).trace()
    assert t11 * t22 - t12 * t12 == -224
    assert w_m56["f_eq"] == 2  # sqrt((-224)/(-56)) = sqrt(4) = 2!
    # (iii) On abc triple (A,B,C) = (1, 8, 9): a=-128, b=81, c=196, ac=-25088, D=-2, Delta=-8, f_eq=56
    w_abc_189 = verify_full_ideal_lattice(-128, 81)
    assert w_abc_189["Delta"] == -8 and w_abc_189["f_eq"] == 56
    bx_189 = QuadElem(Q(-128 + 162, 2), Q(56, 1), -2)  # (a+2b + sqrt(ac))/2 = 17 + 56*sqrt(-2)
    O_eq_189 = QuadLattice([QuadElem(1, 0, -2), bx_189], -2)
    assert w_abc_189["O"].index_of(O_eq_189) == 56
    t11_e = (O_eq_189.b1 * O_eq_189.b1).trace()
    t12_e = (O_eq_189.b1 * O_eq_189.b2).trace()
    t22_e = (O_eq_189.b2 * O_eq_189.b2).trace()
    assert t11_e * t22_e - t12_e * t12_e == -128 * 196  # disc(Z[bx]) = ac = f_eq^2 * Delta!

    return {
        "grid_points": total_grid,
        "counts_real_imag_idx": counts,
        "subcase_counts": subcase_counts,
        "max_f_eq": max_f_eq,
        "converse_abc_checked": converse_abc_checked,
        "lattice_grid_count": lattice_grid_count,
        "class_group_witnesses": 9,
        "dyadic_levels_checked": dyadic_checked,
    }


# =============================================================================
# 6. Audit Suite B: rounds/091/Equivalence.md
# =============================================================================

def classify_triple_2adic(A: int, B: int, C: int, d: int) -> tuple[str, int, Q, int, Q]:
    """
    Exact exhaustive 6-subcase 2-adic classification of Equivalence.md triples A+B=C:
    Returns (subcase, g, ratio2, T2_twice_exp, c2_rational_vec) where:
      - ratio2 = N(Gamma)*|Delta| / rad(ABC)^2 in {1/4, 1, 2, 4}
      - T2 = (T2_twice_exp / 2) * log 2 is the 2-adic part of R + delta (in {0, 2, 3, 4}, i.e. T2 <= 2 log 2!)
      - z = c2_rational_vec / rad(ABC) is the exact minimal-denominator positive element of Gamma* cap Q!
    """
    if C % 2 == 0:
        vc = v_p(C, 2)
        if vc == 1:
            assert d % 4 == 1
            return ("1a", 4, Q(2), 3, Q(1))
        assert d % 4 == 3
        if vc == 2:
            return ("1b(i)", 16, Q(1, 4), 0, Q(2))
        return ("1b(ii)", 16, Q(1), 2, Q(1))
    # C odd: exactly one of A, B is even
    vab = v_p(A * B, 2)
    assert vab >= 1
    if vab % 2 == 1:
        assert d % 2 == 0
        return ("2a", 1, Q(4), 4, Q(1, 2))
    if d % 4 == 1:
        return ("2b-1mod4", 1, Q(2), 3, Q(1))
    assert d % 4 == 3
    return ("2b-3mod4", 1, Q(1), 2, Q(1))


def audit_equivalence() -> dict:
    # B1. Exhaustive replay of rounds/091/check.py:90-107 (3 <= C <= 500) + strengthened checks
    gains = {}
    subcase_counts = {}
    shift_sq_set = set()
    z_norm_ratio_set = set()
    t2_twice_set = set()
    lattice_triples_checked = 0

    for C in range(3, 501):
        for A in range(1, C):
            B = C - A
            if gcd(A, B) > 1:
                continue
            assert A != B  # C >= 3 and gcd(A,B) = 1 forces A != B
            g = gcd(16, C * C)
            assert g in (1, 4, 16)
            a = -16 * A * B // g
            b = (C * C) // g
            c = a + 4 * b
            assert gcd(a, b) == 1
            assert c > 0 and is_square(c) and c * g == 4 * (A - B) ** 2
            assert (A - B) ** 2 + 4 * A * B == C * C
            d = sf(A) * sf(B)
            assert d == sf(A * B) and d == sf(abs(a))
            D = -d
            Delta = fundamental_discriminant(D)
            assert Delta == (-d if -d % 4 == 1 else -4 * d)

            # Exact N(Gamma)
            nG = prod(
                p ** (2 // ramification_index(Delta, p))
                for p in set(factor_dict(a)) | set(factor_dict(b))
            )
            radABC = rad(A) * rad(B) * rad(C)
            assert radABC == rad(A * B * C)
            ratio2 = Q(nG * abs(Delta), radABC * radABC)
            assert ratio2 in (Q(1, 4), Q(1), Q(2), Q(4))
            gains[(g, ratio2)] = gains.get((g, ratio2), 0) + 1

            # Verify our 6-subcase classification
            sub, exp_g, exp_ratio2, exp_t2_twice, c2 = classify_triple_2adic(A, B, C, d)
            assert g == exp_g and ratio2 == exp_ratio2
            subcase_counts[sub] = subcase_counts.get(sub, 0) + 1

            # Exact 2-adic contribution T2 = (t2_twice / 2) * log 2 <= 2 log 2 (sharper than 5/2 log 2!)
            t2_twice = v_p(nG, 2) + v_p(Delta, 2)
            assert t2_twice == exp_t2_twice and t2_twice <= 4
            t2_twice_set.add(t2_twice)

            # Exact shift exp(2*((h - R - delta) - (log C - log rad(ABC)))) = (1/g) / ratio2
            # Because exp(2h) = b = C^2/g and exp(2(R+delta)) = nG*|Delta| = ratio2 * rad(ABC)^2
            shift_sq = Q(1, g) / ratio2
            assert shift_sq in (Q(1, 16), Q(1, 8), Q(1, 4), Q(1, 2), Q(1))
            shift_sq_set.add(shift_sq)

            # Exact rational element z = c2 / rad(ABC) in Gamma* cap Q (Equivalence.md:36-40)
            # Check membership z in Gamma* = (1/sqrt(Delta)) * Gamma^{-1}
            # iff z * sqrt(Delta) * Gamma subset O_F, checked at every prime dividing 2*A*B*C:
            z = c2 / radABC
            # At p=2: v_{p2}(z*sqrt(Delta)*Gamma) = e_2*v_2(z) + e_2*v_2(Delta)/2 + (1 if 2|ab else 0)
            e2 = ramification_index(Delta, 2)
            vz2 = v_p(z.numerator, 2) - v_p(z.denominator, 2)
            v_prod_2 = e2 * vz2 + (e2 * v_p(Delta, 2)) // 2 + (1 if (a * b) % 2 == 0 else 0)
            assert v_prod_2 in (0, 1)  # >= 0 means integral; < e_2 means z/2 NOT in Gamma*!
            assert v_prod_2 < e2
            # Exact norm ratio ||z||_1^2 / exp(-2(R+delta)) = 2 * z^2 * nG * |Delta| in {2, 4}
            z_ratio_sq = 2 * z * z * nG * abs(Delta)
            assert z_ratio_sq in (Q(2), Q(4))
            z_norm_ratio_set.add(z_ratio_sq)

            # Full 2D HNF lattice + Gauss reduction check for 3 <= C <= 55
            if C <= 55:
                info = verify_full_ideal_lattice(a, b)
                z_elem = QuadElem(z, 0, D)
                assert info["Gamma_star"].contains_elem(z_elem)
                assert not info["Gamma_star"].contains_elem(z_elem.scale(Q(1, 2)))
                l1_sq, _ = lattice_lambda1_sq(info["Gamma_star"])
                assert l1_sq <= z_elem.sum_sq_norm()
                # Exact Minkowski/AM-GM lower bound: lambda_1(Gamma*)^2 >= 2 / (nG * |Delta|)
                assert l1_sq >= Q(2, nG * abs(Delta))
                lattice_triples_checked += 1

    # Exact match with rounds/091/check.txt:5
    expected_gains = {
        (1, Q(4, 1)): 33764,
        (16, Q(1, 4)): 6402,
        (1, Q(2, 1)): 8458,
        (4, Q(2, 1)): 12632,
        (1, Q(1, 1)): 8478,
        (16, Q(1, 1)): 6380,
    }
    assert gains == expected_gains
    assert sum(gains.values()) == 76114
    assert t2_twice_set == {0, 2, 3, 4}
    assert shift_sq_set == {Q(1, 16), Q(1, 8), Q(1, 4), Q(1, 2), Q(1)}
    assert z_norm_ratio_set == {Q(2), Q(4)}

    # B2. High-quality abc triple witnesses (exact arithmetic, no floats)
    high_q_triples = [
        (1, 8, 9),                  # 1 + 2^3 = 3^2
        (5, 27, 32),                # 5 + 3^3 = 2^5
        (1, 48, 49),                # 1 + 2^4*3 = 7^2
        (1, 63, 64),                # 1 + 3^2*7 = 2^6
        (1, 80, 81),                # 1 + 2^4*5 = 3^4
        (32, 49, 81),               # 2^5 + 7^2 = 3^4
        (1, 242, 243),              # 1 + 2*11^2 = 3^5
        (1, 2 * 3 ** 7, 5 ** 4 * 7),          # de Weger: 1 + 4374 = 4375 (q ~ 1.568)
        (2, 3 ** 10 * 109, 23 ** 5),          # Reyssat:  2 + 6436341 = 6436343 (q ~ 1.630)
    ]
    for A, B, C in high_q_triples:
        assert A + B == C and gcd(A, B) == 1 and A != B
        g = gcd(16, C * C)
        a, b = -16 * A * B // g, (C * C) // g
        info = verify_full_ideal_lattice(a, b)
        radABC = rad(A * B * C)
        # Verify exp(2(h - R - delta)) = b / (nG * |Delta|) tracks (C / radABC)^2 within [1/16, 1]
        exp2_diff = Q(b, info["nG"] * abs(info["Delta"]))
        abc_sq = Q(C * C, radABC * radABC)
        assert exp2_diff / abc_sq in (Q(1, 16), Q(1, 8), Q(1, 4), Q(1, 2), Q(1))
        # For Reyssat and de Weger, confirm strictly positive cost h - R - delta > 0 (exp2_diff > 1)
        if C >= 4375:
            assert exp2_diff > 1

    return {
        "triples_checked": sum(gains.values()),
        "gains": gains,
        "subcase_counts": subcase_counts,
        "lattice_triples_checked": lattice_triples_checked,
        "high_q_triples_checked": len(high_q_triples),
    }


# =============================================================================
# 7. Audit Suite C: rounds/091/Separation.md & rounds/092/Barrier.md cross-check
# =============================================================================

def audit_separation_and_barrier() -> dict:
    # C1. Exhaustive replay of Separation.md family for odd 3 <= n < 3000 with n, n+2 squarefree
    pairs = 0
    for n in range(3, 3000, 2):
        if sf(n) != n or sf(n + 2) != n + 2:
            continue
        assert gcd(n, n + 2) == 1
        a = -n
        b = (n + 1) // 2
        c = n + 2
        assert c == a + 4 * b and gcd(a, b) == 1
        D = -n * (n + 2)
        assert D % 4 == 1
        Delta = D
        rad_b = rad(b)

        # Exact shortest vector in P via Gauss reduction on the actual ideal P!
        # Construct P = { (s + t*sqrt(Delta))/2 : n | s, s == t (mod 2) }
        # Z-basis of P: b1 = (n, 0), b2 = (n/2, 1/2) (since n is odd, s=n, t=1 has s == t mod 2!)
        P_lat = QuadLattice([QuadElem(n, 0, D), QuadElem(Q(n, 2), Q(1, 2), D)], D)
        assert P_lat.norm() == n
        assert P_lat * P_lat == QuadLattice.maximal_order(D).scale(Q(n))
        l1_P_sq, shortest_P = lattice_lambda1_sq(P_lat)
        assert l1_P_sq == n * (n + 1)

        # Exact Gamma* = P / (n * rad(b) * sqrt(Delta))
        lam_sq = Q(n + 1, n * rad_b * rad_b * abs(Delta))
        # Verify on full HNF lattice for all n < 500
        if n < 500:
            info = verify_full_ideal_lattice(a, b)
            assert info["P"] == P_lat
            assert info["idx"] == 1 and info["r"] == Q(1, rad_b)
            l1_Gs_sq, _ = lattice_lambda1_sq(info["Gamma_star"])
            assert l1_Gs_sq == lam_sq

        # Exact squared gap ratio: lambda^2 / exp(-2(R+delta)) = n + 1
        nG = n * rad_b * rad_b
        assert lam_sq * nG * abs(Delta) == n + 1
        # Exact lower bound on exp(4*(L_IR64_full - L_IR65_1)):
        # ((n+1) * sqrt(3)/2)^2 = 3 * (n+1)^2 / 4 = 3 * b^2 = 3 * exp(4h)
        assert 3 * (n + 1) * (n + 1) == 12 * b * b
        # Confirm signed cost L_IR64_1 = h + log(lambda) < 0, i.e., b * lam_sq < 1
        assert b * lam_sq < 1
        pairs += 1

    # Exact match with rounds/091/check.txt:2
    assert pairs == 963

    # C2. Exact sieve bound verification (Separation.md:24)
    # Verify exact rational sum bound: 1/9 + sum_{k=2}^{K} 1/(2k+1)^2 < 1/9 + 1/6 = 5/18
    partial_odd_sq = Q(1, 9) + sum(Q(1, (2 * k + 1) ** 2) for k in range(2, 201))
    assert partial_odd_sq < Q(1, 9) + Q(1, 6)
    assert Q(1, 2) - (Q(1, 9) + Q(1, 6)) == Q(2, 9)

    sieve_checks = {}
    for X in (100, 1000, 3000, 10000, 50000):
        # Fast exact sieve for squarefree odd pairs (n, n+2) with 3 <= n <= X
        lim = X + 2
        sqf = bytearray([1]) * (lim + 1)
        sqf[0] = 0
        for p in range(3, isqrt(lim) + 1, 2):
            p2 = p * p
            if p2 > lim:
                break
            for m in range(p2, lim + 1, p2):
                sqf[m] = 0
        count_X = sum(1 for n in range(3, X + 1, 2) if sqf[n] and sqf[n + 2])
        # Exact explicit lower bound from Separation.md:24:
        # #odd in [3, X] = (X - 1)//2; eliminated <= X*(5/18) + 2*pi_odd(sqrt(X+2)) <= (5/18)X + 2*isqrt(X+2)
        odd_candidates = (X - 1) // 2
        # Check count_X >= (2/9)*X - 2*isqrt(X+2) - 2
        assert 9 * count_X >= 2 * X - 18 * isqrt(X + 2) - 18
        assert odd_candidates >= count_X
        sieve_checks[X] = count_X
    assert sieve_checks[3000] == 963

    # C3. Cross-check with rounds/092/Barrier.md (50 odd s in [1, 99])
    barrier_checked = 0
    for s in range(1, 100, 2):
        G = (36 * s ** 3 + 9 * s + 1) // 2
        assert 2 * G == 36 * s ** 3 + 9 * s + 1
        n_val = G ** 3
        # Exact polynomial factorization (Barrier.md:9)
        assert 4 * (n_val + 1) == 3 * (G + 1) * (1 + 3 * s * s) * (12 * s * s + 1) ** 2
        # Squarefree part C = sf(n+1) divides 3*(G+1)*(1+3s^2) <= 288*s^5 (for s >= 1)
        # Wait: check 3*(G+1)*(1+3s^2) / 4? Note 4 | 3*(G+1)*(1+3s^2) since G is odd => G+1 even, 1+3s^2 even!
        cofac = 3 * (G + 1) * (1 + 3 * s * s)
        assert cofac % 4 == 0
        assert cofac // 4 <= 288 * (s ** 5)
        A_b = sf(G)
        assert rad(G) ** 2 <= G * A_b
        if s in (1, 3):
            # Full exact lattice & Gauss reduction check for Barrier.md real quadratic family
            a_b, b_b = 4 * n_val, 1
            info = verify_full_ideal_lattice(a_b, b_b)
            C_b = sf(n_val + 1)
            assert C_b <= 288 * (s ** 5)
            D_b = A_b * C_b
            assert info["D"] == D_b and gcd(A_b, C_b) == 1
            r_b = rad(2 * G)
            l1_sq_b, _ = lattice_lambda1_sq(info["Gamma_star"])
            lower_b = Q(min(A_b * A_b, D_b), 8 * r_b * r_b * info["Delta"])
            assert l1_sq_b >= lower_b
            # Verify positive growth: M(P_x) = (a_b + 2 + sqrt(a_b*(a_b+4)))/2 > 4*n_val
            # Compare (4*n_val) * l1_sq_b > 1 (so h + log lambda_1 > 0 for s=3; check exact bound!)
            if s == 3:
                assert 4 * n_val * l1_sq_b > 1
        barrier_checked += 1

    return {
        "separation_pairs": pairs,
        "sieve_checks": sieve_checks,
        "barrier_checked": barrier_checked,
    }


# =============================================================================
# 8. Deliberate Mutated Failing Negative Controls (NC1 - NC6)
# =============================================================================

def run_negative_controls() -> list[str]:
    caught = []

    def expect_assertion_error(name: str, fn):
        try:
            fn()
        except AssertionError as exc:
            caught.append(f"{name}: caught AssertionError ({exc})")
            return
        raise RuntimeError(f"Negative control {name} FAILED to raise AssertionError!")

    # NC1: Dropping fractional ideal denominator Gamma^{-1} (in target Gamma* and in J = P*Gamma^{-1})
    def nc1_drop_denominator():
        # Setup validity on (-3, 2, 5), Delta = -15
        info = verify_full_ideal_lattice(-3, 2)
        assert info["b"] == 2 and info["r"] == Q(1, 2) and info["idx"] == 1
        # Mutated claim 1a: drop Gamma^{-1} from target, asserting psi(C) subset O_F^vee
        O_vee = info["O"].trace_dual()
        sDelta = sqrt_delta_elem(info["D"])
        psi_C = info["P"].inv().mul_elem(sDelta.inv().scale(info["r"]))
        assert info["Gamma_star"].contains_lattice(psi_C)  # unmutated holds
        assert O_vee.contains_lattice(psi_C), "psi(C) not in O_F^vee when Gamma^{-1} is dropped"

    expect_assertion_error("NC1a-drop-Gamma-inv-target", nc1_drop_denominator)

    def nc1b_drop_denominator_from_J():
        # Setup validity on (-3, 2, 5): J = P*Gamma^{-1} gives r = 1/2, [J:(r)] = 1
        info = verify_full_ideal_lattice(-3, 2)
        assert info["idx"] == 1
        # Mutated claim 1b: drop Gamma^{-1} from J, setting J_mut = P => r_mut = 3
        r_mut = Q(3)
        assert info["P"].contains_lattice(info["O"].scale(r_mut))
        idx_mut = info["J"].index_of(info["O"].scale(r_mut))
        assert idx_mut in (1, 2), f"mutated [J:(r_mut)] = {idx_mut} violates <= 2"

    expect_assertion_error("NC1b-drop-Gamma-inv-J", nc1b_drop_denominator_from_J)

    # NC2: Wrong discriminant factor at 2 (both directions!)
    def nc2a_wrong_disc_2_extra_factor():
        # Setup validity: D = -15 == 1 (mod 4), true Delta = -15
        info = verify_full_ideal_lattice(-3, 2)
        assert info["D"] == -15 and info["Delta"] == -15
        # Mutated claim: wrongly use Delta_mut = 4*D = -60 (non-maximal order Z[sqrt(-15)])
        sDelta_mut = QuadElem(0, 2, -15)  # sqrt(-60) = 2*sqrt(-15)
        O_vee_true = info["O"].trace_dual()
        O_vee_mut = info["O"].mul_elem(sDelta_mut.inv())
        assert O_vee_mut == O_vee_true, "wrong 4*D codifferent strictly larger than O_F^vee (index 2)"

    expect_assertion_error("NC2a-wrong-disc-at-2-extra-4", nc2a_wrong_disc_2_extra_factor)

    def nc2b_wrong_disc_2_missing_factor():
        # Setup validity: D = -6 == 2 (mod 4), true Delta = -24 = 4*D
        info = verify_full_ideal_lattice(-4, 7)
        assert info["D"] == -6 and info["Delta"] == -24
        # Mutated claim: drop factor 4 at 2, using Delta_mut = -6
        sDelta_mut = QuadElem(0, 1, -6)  # sqrt(-6)
        O_vee_true = info["O"].trace_dual()
        O_vee_mut = info["O"].mul_elem(sDelta_mut.inv())
        assert O_vee_mut == O_vee_true, "missing factor 4 at 2 misses 1/2 in O_F^vee"

    expect_assertion_error("NC2b-wrong-disc-at-2-missing-4", nc2b_wrong_disc_2_missing_factor)

    # NC3: Reversing quantifier direction & field-dependent constant in rational abc equivalence
    def nc3a_reverse_abc_quantifier():
        # Setup validity: infinite family A=1, B=3^(2^k)-1, C=3^(2^k) has gcd(A,B)=1 and 2^(k+2) | B
        k = 12
        C = 3 ** (1 << k)
        B = C - 1
        A = 1
        assert A + B == C and gcd(A, B) == 1
        assert B % (1 << (k + 2)) == 0  # LTE exact divisibility
        # Exact upper bound on rad(ABC): rad(C)=3, rad(B) <= 2*(B / 2^(k+2)) = B / 2^(k+1)
        rad_upper = 3 * (B // (1 << (k + 1)))
        # Mutated claim (reversed quantifier: exists K for all eps>0 => eps=0, C <= K*rad(ABC) for K=1000)
        K_mut = 1000
        assert C <= K_mut * rad_upper, "C / rad(ABC) > 2^(k+1)/3 = 8192/3 > 1000 violates eps=0 bound"

    expect_assertion_error("NC3a-reverse-abc-quantifier-eps0", nc3a_reverse_abc_quantifier)

    def nc3b_field_dependent_constant_collapse():
        # Setup validity: Reyssat triple (2, 3^10 * 109, 23^5) has quality > 3/2
        A, B, C = 2, (3 ** 10) * 109, 23 ** 5
        assert A + B == C and gcd(A, B) == 1
        radABC = rad(A * B * C)
        assert C ** 2 > radABC ** 3  # quality > 3/2 (actual q ~ 1.630)
        # With field-dependent allowance K(F) = 2*delta_F = log |Delta|, check h - R - delta <= 2*delta_F holds
        g = gcd(16, C * C)
        a, b = -16 * A * B // g, (C * C) // g
        info = verify_full_ideal_lattice(a, b)
        # exp(2(h - R - delta)) <= |Delta|^2 holds trivially here:
        assert Q(b, info["nG"] * abs(info["Delta"])) <= abs(info["Delta"]) ** 2
        # Mutated claim: field-dependent bound h - R - delta <= 2*delta_F implies C <= rad(ABC)^(3/2)
        assert C ** 2 <= radABC ** 3, "field-dependent K(F) allows C^2 > rad(ABC)^3"

    expect_assertion_error("NC3b-field-dependent-constant", nc3b_field_dependent_constant_collapse)

    # NC4: Erroneous factor 4 instead of 16 in Equivalence.md triple parameterization
    def nc4_wrong_factor_4():
        A, B, C = 1, 2, 3
        assert A + B == C and gcd(A, B) == 1 and A != B
        g_mut = gcd(4, C * C)
        a_mut = -4 * A * B // g_mut
        b_mut = (C * C) // g_mut
        c_mut = a_mut + 4 * b_mut
        assert c_mut == 28
        assert is_square(c_mut), f"c_mut = {c_mut} is not a square under factor 4"

    expect_assertion_error("NC4-wrong-factor-4-triples", nc4_wrong_factor_4)

    # NC5: Rounding DOWN instead of UP at 2 in Reciprocal.md:26
    def nc5_round_down_at_2():
        # Setup validity: (-4, 7, 24), Delta = -24, e_2 = 2, v_2(a) = 2 => j_2 = 1, r = 2/7, [J:(r)] = 2
        info = verify_full_ideal_lattice(-4, 7)
        assert info["idx"] == 2 and info["r"] == Q(2, 7)
        # Mutated claim: round DOWN at 2 => r_down = 1/7 still maps C integrally into Gamma*
        r_down = Q(1, 7)
        sDelta = sqrt_delta_elem(info["D"])
        psi_C_down = info["P"].inv().mul_elem(sDelta.inv().scale(r_down))
        assert info["Gamma_star"].contains_lattice(psi_C_down), "rounding down at 2 breaks integrality"

    expect_assertion_error("NC5-round-down-at-2", nc5_round_down_at_2)

    # NC6: Mutated bounded-gap IR64 vs IR65 claim & false z tensor 1 in D_p claim
    def nc6a_bounded_ir64_ir65_gap():
        # Setup validity: Separation.md at n = 11 (a=-11, b=6, c=13, Delta=-143)
        info = verify_full_ideal_lattice(-11, 6)
        assert info["Delta"] == -143 and info["idx"] == 1
        l1_sq, _ = lattice_lambda1_sq(info["Gamma_star"])
        gap_sq = l1_sq * info["nG"] * abs(info["Delta"])
        assert gap_sq == 12  # exact n + 1 = 12
        # Mutated claim: IR64 optimal vector stays within factor 2 (squared <= 4) of exp(-R-delta)
        assert gap_sq <= 4, f"exact squared gap is {gap_sq} = n+1 > 4"

    expect_assertion_error("NC6a-ir64-vs-ir65-bounded-gap", nc6a_bounded_ir64_ir65_gap)

    def nc6b_z_tensor_1_not_in_Dp():
        # Setup validity: F = Q, Gamma = (3), N = 3; ghost of tau_1(3) is (3^3, 3) = (27, 3)
        p = 3
        ghost_q1 = p ** p
        ghost_prim = p
        # Constant term t_p(tau_1(p)) = (ghost_q1 + (p - 1) * ghost_prim) / p
        num = ghost_q1 + (p - 1) * ghost_prim
        assert num % p == 0
        t_p_val = num // p
        assert t_p_val == 11
        # Mutated claim: z tensor 1 = (1/p) * q^0 pairs integrally with tau_1(p)
        pairing = Q(t_p_val, p)
        assert pairing.denominator == 1, f"pairing = {pairing} not in Z, so z tensor 1 not in D_p"

    expect_assertion_error("NC6b-z-tensor-1-not-in-Dp", nc6b_z_tensor_1_not_in_Dp)

    return caught


# =============================================================================
# 9. Main entry point
# =============================================================================

def main() -> None:
    res_rec = audit_reciprocal()
    res_eq = audit_equivalence()
    res_sep = audit_separation_and_barrier()
    ncs = run_negative_controls()

    assert len(ncs) == 10

    print("=== Reciprocal Exact Zero-Float Verification ===")
    print(f"Reciprocal grid points verified: {res_rec['grid_points']}")
    print(f"  real/imag index 1,2 counts:    {res_rec['counts_real_imag_idx']}")
    print(f"  all 9 2-adic subcases:         {dict(sorted(res_rec['subcase_counts'].items()))}")
    print(f"  max equation-order conductor:  {res_rec['max_f_eq']}")
    print(f"  converse abc checks:           {res_rec['converse_abc_checked']}")
    print(f"  full 2D HNF lattice grid:      {res_rec['lattice_grid_count']}")
    print(f"  class-group/sharpness cases:   {res_rec['class_group_witnesses']}")
    print(f"  dyadic cyclotomic levels:      {res_rec['dyadic_levels_checked']}")
    print(f"Equivalence triples verified:    {res_eq['triples_checked']}")
    print(f"  gains table (g, ratio2):       {res_eq['gains']}")
    print(f"  all 6 2-adic triple subcases:  {dict(sorted(res_eq['subcase_counts'].items()))}")
    print(f"  full 2D HNF + Gauss triples:   {res_eq['lattice_triples_checked']}")
    print(f"  high-quality abc witnesses:    {res_eq['high_q_triples_checked']}")
    print(f"Separation pairs verified:       {res_sep['separation_pairs']}")
    print(f"  sieve survivor counts:         {res_sep['sieve_checks']}")
    print(f"  Barrier.md odd s cross-checks: {res_sep['barrier_checked']}")
    print(f"Negative controls caught:        {len(ncs)} / 10")
    for line in ncs:
        print(f"  [PASS-NC] {line}")
    print("VERDICT: passed")


if __name__ == "__main__":
    main()
