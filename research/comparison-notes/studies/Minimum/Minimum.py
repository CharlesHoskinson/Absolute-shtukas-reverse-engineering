#!/usr/bin/env python3
"""
Minimum: Exact zero-float investigation of the level-one
homogeneous minimum in rounds/094/Extraction.md on nonreciprocal quadratic points,
exact distinction from ordinary scalar extension (IR64 / Separation.md / Barrier.md),
and calibration/perturbation audit of rounds/095/Gap.md.

Pure Python standard library ONLY. Zero floats used in any proof or assertion.
"""

from fractions import Fraction as Q
from functools import cache
from math import gcd, isqrt, prod


# =============================================================================
# 1. Exact integer & quadratic field arithmetic (ZERO floats)
# =============================================================================

@cache
def factorize(n: int) -> tuple[tuple[int, int], ...]:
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


def verify_prime_lucas(p: int, a: int) -> bool:
    """Unconditional deterministic primality certificate via Lucas's theorem (1876)."""
    assert p >= 2 and 1 < a < p
    if pow(a, p - 1, p) != 1:
        return False
    for q, _ in factorize(p - 1):
        if pow(a, (p - 1) // q, p) == 1:
            return False
    return True


def is_squarefree(n: int) -> bool:
    assert n > 0
    return sf(n) == n


def is_square(n: int) -> bool:
    if n < 0:
        return False
    r = isqrt(n)
    return r * r == n


def squarefree_kernel(n: int) -> int:
    assert n != 0
    s = sf(n)
    return -s if n < 0 else s


def fundamental_discriminant(D_sf: int) -> int:
    assert D_sf != 0 and D_sf != 1 and sf(D_sf) == abs(D_sf)
    return D_sf if D_sf % 4 == 1 else 4 * D_sf


def kronecker_symbol(Delta: int, p: int) -> int:
    if p == 2:
        if Delta % 2 == 0:
            return 0
        r = Delta % 8
        assert r in (1, 5)
        return 1 if r == 1 else -1
    if Delta % p == 0:
        return 0
    return 1 if pow(Delta % p, (p - 1) // 2, p) == 1 else -1


def sign_quad(a: Q, b: Q, D: int) -> int:
    """Exact sign (-1, 0, +1) of a + b*sqrt(D) for non-square D > 0."""
    assert D > 0 and not is_square(D)
    if a == 0 and b == 0:
        return 0
    if a >= 0 and b >= 0:
        return 1
    if a <= 0 and b <= 0:
        return -1
    lhs = a * a
    rhs = D * b * b
    assert lhs != rhs
    if a > 0:
        return 1 if lhs > rhs else -1
    return 1 if rhs > lhs else -1


def abs_quad(a: Q, b: Q, D: int) -> tuple[Q, Q]:
    return (a, b) if sign_quad(a, b, D) >= 0 else (-a, -b)


def cmp_quad(p1: tuple[Q, Q], p2: tuple[Q, Q], D: int) -> int:
    return sign_quad(p1[0] - p2[0], p1[1] - p2[1], D)


def mul_quad_pair(p1: tuple[Q, Q], p2: tuple[Q, Q], D: int) -> tuple[Q, Q]:
    return (p1[0] * p2[0] + D * p1[1] * p2[1], p1[0] * p2[1] + p1[1] * p2[0])


def exact_sqrt_rat(D: int, bits: int = 192) -> Q:
    """Exact rational lower approximation to sqrt(D) with error < 2^{-bits} (used only to choose unimodular basis)."""
    assert D > 0
    sc = 1 << bits
    return Q(isqrt(D * sc * sc), sc)


class QuadElem:
    """Exact element u + v*sqrt(D_sf) in Q(sqrt(D_sf))."""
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
        """Exact |sigma_1(z)|^2 + |sigma_2(z)|^2 = 2*(u^2 + |D|*v^2)."""
        return 2 * (self.u * self.u + abs(self.D) * self.v * self.v)

    def sum_inner(self, o: "QuadElem") -> Q:
        assert self.D == o.D
        return 2 * (self.u * o.u + abs(self.D) * self.v * o.v)

    def __eq__(self, o: object) -> bool:
        return isinstance(o, QuadElem) and self.D == o.D and self.u == o.u and self.v == o.v

    def __repr__(self) -> str:
        return f"QuadElem({self.u}, {self.v}, D={self.D})"


def _lcm(a: int, b: int) -> int:
    return abs(a * b) // gcd(a, b)


def hnf_2d_lattice(gens: list[QuadElem], D: int) -> tuple[QuadElem, QuadElem]:
    """Canonical upper-triangular HNF Z-basis of rank-2 Z-lattice in Q(sqrt(D))."""
    den = 1
    for g in gens:
        assert g.D == D
        den = _lcm(den, g.u.denominator)
        den = _lcm(den, g.v.denominator)
    rows = [[(g.u * den).numerator, (g.v * den).numerator] for g in gens if g.u != 0 or g.v != 0]
    assert len(rows) >= 2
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
    a = 0
    for i, r in enumerate(rows):
        if i != nz[0] and r[0] != 0:
            a = gcd(a, abs(r[0]))
    assert a > 0 and piv_row[1] > 0
    return (QuadElem(Q(a, den), Q(0), D), QuadElem(Q(piv_row[0] % a, den), Q(piv_row[1], den), D))


class QuadLattice:
    """Exact rank-2 Z-lattice (fractional ideal) in Q(sqrt(D))."""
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
        val = self.b1.u * self.b2.v - self.b1.v * self.b2.u
        assert val > 0
        return val

    def norm(self) -> Q:
        return self.det_uv() / QuadLattice.maximal_order(self.D).det_uv()

    def contains_elem(self, z: QuadElem) -> bool:
        assert z.D == self.D
        c2 = z.v / self.b2.v
        if c2.denominator != 1:
            return False
        c1 = (z.u - c2 * self.b2.u) / self.b1.u
        return c1.denominator == 1

    def contains_lattice(self, other: "QuadLattice") -> bool:
        return self.contains_elem(other.b1) and self.contains_elem(other.b2)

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
        return QuadLattice([self.b1 * o.b1, self.b1 * o.b2, self.b2 * o.b1, self.b2 * o.b2], self.D)

    def inv(self) -> "QuadLattice":
        return self.conj().scale(Q(1) / self.norm())

    def trace_dual(self) -> "QuadLattice":
        t11 = (self.b1 * self.b1).trace()
        t12 = (self.b1 * self.b2).trace()
        t22 = (self.b2 * self.b2).trace()
        det = t11 * t22 - t12 * t12
        assert det != 0
        d1 = self.b1.scale(t22 / det) + self.b2.scale(-t12 / det)
        d2 = self.b1.scale(-t12 / det) + self.b2.scale(t11 / det)
        assert (d1 * self.b1).trace() == 1 and (d1 * self.b2).trace() == 0
        assert (d2 * self.b1).trace() == 0 and (d2 * self.b2).trace() == 1
        return QuadLattice([d1, d2], self.D)

    def gram_sum_metric(self) -> tuple[Q, Q, Q]:
        return (self.b1.sum_sq_norm(), self.b1.sum_inner(self.b2), self.b2.sum_sq_norm())

    def __eq__(self, o: object) -> bool:
        return isinstance(o, QuadLattice) and self.D == o.D and self.b1 == o.b1 and self.b2 == o.b2


def exact_gauss_reduce_2d(g11: Q, g12: Q, g22: Q) -> tuple[Q, Q, Q, tuple[int, int], tuple[int, int]]:
    """Exact zero-float Gauss 2D lattice reduction on rational Gram matrix."""
    det0 = g11 * g22 - g12 * g12
    assert g11 > 0 and g22 > 0 and det0 > 0
    v1, v2 = (1, 0), (0, 1)
    while True:
        if g22 < g11:
            g11, g22 = g22, g11
            v1, v2 = v2, v1
        ratio = g12 / g11 + Q(1, 2)
        mu = ratio.numerator // ratio.denominator
        if mu == 0:
            break
        g22 = g22 - 2 * mu * g12 + mu * mu * g11
        g12 = g12 - mu * g11
        v2 = (v2[0] - mu * v1[0], v2[1] - mu * v1[1])
    assert g11 <= g22 and 2 * abs(g12) <= g11
    assert g11 * g22 - g12 * g12 == det0
    assert 4 * det0 >= 3 * g11 * g11
    return (g11, g12, g22, v1, v2)


def lattice_lambda1_sum_sq(L: QuadLattice) -> tuple[Q, QuadElem]:
    """Exact shortest squared Euclidean length in sum-of-embeddings metric."""
    g11, g12, g22 = L.gram_sum_metric()
    r11, _, _, v1, _ = exact_gauss_reduce_2d(g11, g12, g22)
    vec = L.b1.scale(Q(v1[0])) + L.b2.scale(Q(v1[1]))
    assert vec.sum_sq_norm() == r11 and L.contains_elem(vec)
    return (r11, vec)


def prime_ideals_above(D: int, p: int) -> list[QuadLattice]:
    """Exact prime ideals above p in O_{Q(sqrt(D))} via Dedekind-Kummer."""
    O = QuadLattice.maximal_order(D)
    Delta = fundamental_discriminant(D)
    if D % 4 == 1:
        om, bp, cp = QuadElem(Q(1, 2), Q(1, 2), D), -1, (1 - D) // 4
    else:
        om, bp, cp = QuadElem(0, 1, D), 0, -D
    roots = [r for r in range(p) if (r * r + bp * r + cp) % p == 0]
    k = kronecker_symbol(Delta, p)
    if k == -1:
        assert len(roots) == 0
        return [O.scale(Q(p))]
    if k == 0:
        assert len(roots) == 1
        P = QuadLattice([QuadElem(p, 0, D), om - QuadElem(roots[0], 0, D)], D)
        assert P * P == O.scale(Q(p))
        return [P]
    assert len(roots) == 2
    P1 = QuadLattice([QuadElem(p, 0, D), om - QuadElem(roots[0], 0, D)], D)
    P2 = QuadLattice([QuadElem(p, 0, D), om - QuadElem(roots[1], 0, D)], D)
    assert P1 != P2 and P1 * P2 == O.scale(Q(p))
    return [P1, P2]


def exact_linf_min_real(M_lat: QuadLattice, x: QuadElem) -> dict:
    r"""
    100% EXACT zero-float computation of the real quadratic weighted L_inf minimum:
      lambda_1(x) = min_{z in M_lat \ {0}} max(w1 * |sigma_1(z)|, w2 * |sigma_2(z)|)
    where w_i = max(1, |sigma_i(x)|) in Q(sqrt(D)).
    Certifies exact L2-Gauss reducedness of the unimodular basis (z1, z2) in Q(sqrt(D)),
    which provably restricts the exact L_inf minimizer to |i|, |j| <= 1 (checked on |i|,|j| <= 2).
    """
    D = M_lat.D
    assert D > 0
    ax1 = abs_quad(x.u, x.v, D)
    ax2 = abs_quad(x.u, -x.v, D)
    w1 = ax1 if cmp_quad(ax1, (Q(1), Q(0)), D) >= 0 else (Q(1), Q(0))
    w2 = ax2 if cmp_quad(ax2, (Q(1), Q(0)), D) >= 0 else (Q(1), Q(0))

    # Exact weighted L2 Gram inner product in Q(sqrt(D)):
    # <z, y>_W = w1^2 * s1(z)*s1(y) + w2^2 * s2(z)*s2(y)
    w1_sq = mul_quad_pair(w1, w1, D)
    w2_sq = mul_quad_pair(w2, w2, D)

    def exact_w_inner(z: QuadElem, y: QuadElem) -> tuple[Q, Q]:
        p1 = mul_quad_pair(w1_sq, mul_quad_pair((z.u, z.v), (y.u, y.v), D), D)
        p2 = mul_quad_pair(w2_sq, mul_quad_pair((z.u, -z.v), (y.u, -y.v), D), D)
        return (p1[0] + p2[0], p1[1] + p2[1])

    # Use high-precision rational sqrt(D) strictly to drive unimodular basis updates
    sd = exact_sqrt_rat(D, 256)
    rw1 = w1[0] + w1[1] * sd
    rw2 = w2[0] + w2[1] * sd

    def r_emb(z: QuadElem) -> tuple[Q, Q]:
        return (rw1 * (z.u + z.v * sd), rw2 * (z.u - z.v * sd))

    z1, z2 = M_lat.b1, M_lat.b2
    c1, c2 = (1, 0), (0, 1)
    e1, e2 = r_emb(z1), r_emb(z2)
    while True:
        n1 = e1[0] * e1[0] + e1[1] * e1[1]
        n2 = e2[0] * e2[0] + e2[1] * e2[1]
        if n2 < n1:
            z1, z2 = z2, z1
            c1, c2 = c2, c1
            e1, e2 = e2, e1
            n1, n2 = n2, n1
        ratio = (e1[0] * e2[0] + e1[1] * e2[1]) / n1 + Q(1, 2)
        mu = ratio.numerator // ratio.denominator
        if mu == 0:
            break
        z2 = z2 - z1.scale(Q(mu))
        c2 = (c2[0] - mu * c1[0], c2[1] - mu * c1[1])
        e2 = (e2[0] - mu * e1[0], e2[1] - mu * e1[1])

    # Verify exact unimodularity and exact Q(sqrt(D)) L2-Gauss reducedness!
    assert abs(c1[0] * c2[1] - c1[1] * c2[0]) == 1
    assert M_lat.contains_elem(z1) and M_lat.contains_elem(z2)
    g11 = exact_w_inner(z1, z1)
    g12 = exact_w_inner(z1, z2)
    g22 = exact_w_inner(z2, z2)
    # Handle boundary exact-comparison refinement if rational approximation sat within 2^{-256}
    while True:
        if cmp_quad(g22, g11, D) < 0:
            z1, z2 = z2, z1
            g11, g22 = g22, g11
        ag12 = abs_quad(g12[0], g12[1], D)
        if cmp_quad((2 * ag12[0], 2 * ag12[1]), g11, D) <= 0:
            break
        step = 1 if sign_quad(g12[0], g12[1], D) > 0 else -1
        z2 = z2 - z1.scale(Q(step))
        g12 = exact_w_inner(z1, z2)
        g22 = exact_w_inner(z2, z2)

    assert cmp_quad(g11, g22, D) <= 0
    ag12 = abs_quad(g12[0], g12[1], D)
    assert cmp_quad((2 * ag12[0], 2 * ag12[1]), g11, D) <= 0

    # Exact L_inf evaluation over provably exhaustive box |i|, |j| <= 2
    best_val = None
    best_z = None
    for i in range(-2, 3):
        for j in range(-2, 3):
            if i == 0 and j == 0:
                continue
            z = z1.scale(Q(i)) + z2.scale(Q(j))
            v1 = abs_quad(*mul_quad_pair(w1, (z.u, z.v), D), D)
            v2 = abs_quad(*mul_quad_pair(w2, (z.u, -z.v), D), D)
            val = v1 if cmp_quad(v1, v2, D) >= 0 else v2
            if best_val is None or cmp_quad(val, best_val, D) < 0:
                best_val = val
                best_z = z

    assert best_val is not None and best_z is not None
    # Exact Mahler product w1 * w2 in Q(sqrt(D))
    w1w2 = mul_quad_pair(w1, w2, D)
    return {"lam1_quad": best_val, "shortest": best_z, "w1": w1, "w2": w2, "w1w2": w1w2}


def analyze_quadratic_point(V: int, B: int, U: int, known_primes: set[int] | None = None,
                            D_override: int | None = None) -> dict:
    """
    Complete exact zero-float analysis of a quadratic point x defined by primitive
    V*X^2 + B*X + U = 0 (V > 0, gcd(V, B, U) = 1, U != 0, W = V + B + U != 0).
    Verifies:
      - N(v) == V, N(u) == |U|, N(P) == |W|
      - Exact Gamma = rad(u * v * P), trace dual Gamma*, twisted lattice M = v * Gamma*
      - Exact zero-error Minkowski ceiling identity
      - Exact IR65 level-1 homogeneous minimum (Extraction.md) AND exact IR64 ordinary level-1 minimum!
    """
    assert V > 0 and gcd(gcd(V, abs(B)), abs(U)) == 1
    W = V + B + U
    assert U != 0 and W != 0
    disc = B * B - 4 * U * V
    assert disc != 0 and not is_square(disc)

    D = squarefree_kernel(disc) if D_override is None else D_override
    Delta = fundamental_discriminant(D)
    assert disc % Delta == 0 and is_square(disc // Delta)
    f_eq = isqrt(disc // Delta)
    k = isqrt(disc // D)
    assert k * k * D == disc

    x = QuadElem(Q(-B, 2 * V), Q(k, 2 * V), D)
    O = QuadLattice.maximal_order(D)
    C_lat = QuadLattice([O.b1, O.b2, x * O.b1, x * O.b2], D)
    v_id = C_lat.inv()
    u_id = v_id.mul_elem(x)
    P_id = v_id.mul_elem(x - QuadElem(1, 0, D))
    assert v_id.norm() == V
    assert u_id.norm() == abs(U)
    assert P_id.norm() == abs(W)

    prod_id = u_id * v_id * P_id
    n_prod = prod_id.norm()
    assert n_prod.denominator == 1
    prime_candidates = known_primes if known_primes is not None else set(factor_dict(n_prod.numerator))
    Gamma = O
    for p in prime_candidates:
        if n_prod.numerator % p == 0:
            for pr in prime_ideals_above(D, p):
                if pr.contains_lattice(prod_id):
                    Gamma = Gamma * pr
    nG = Gamma.norm()
    assert nG.denominator == 1
    nG_int = nG.numerator

    Gamma_star = Gamma.trace_dual()
    M_lat = v_id * Gamma_star
    l1_ord_sq, shortest_ord = lattice_lambda1_sum_sq(Gamma_star)

    if D < 0:
        l1_hom_sum_sq, shortest_hom = lattice_lambda1_sum_sq(M_lat)
        mx2 = x.norm()
        w2 = mx2 if mx2 > 1 else Q(1)
        mahler = Q(V) * w2  # exact exp(2h)
        assert mahler == max(V, abs(U))
        lam1_hom_sq = w2 * l1_hom_sum_sq / 2  # exact lambda_1(x)^2
        # Exact integer ideal-class minima M0_hom and M0_ord
        M0_hom = (l1_hom_sum_sq / 2) / M_lat.norm()
        M0_ord = (l1_ord_sq / 2) / Gamma_star.norm()
        assert M0_hom.denominator == 1 and M0_ord.denominator == 1
        # Exact canonical identity: lambda_1(x)^2 = (M(P_x) / (N(Gamma)*|Delta|)) * M0_hom
        assert lam1_hom_sq == mahler * M0_hom / (nG_int * abs(Delta))
        # Exact Minkowski/Hermite bound: M0_hom^2 <= |Delta| / 3
        assert 3 * M0_hom * M0_hom <= abs(Delta)
        # Exact zero-error Minkowski ceiling identity:
        # exp(4*(h - R - delta/2)) = (mahler^2) / (nG^2 * |Delta|)
        #                          = f_eq^2 * (w2)^2 / (nG^2 * |x - x_bar|^2)
        diff_sq = Q(abs(disc), V * V)  # |sigma_1(x) - sigma_2(x)|^2
        assert Q(mahler * mahler, nG_int * nG_int * abs(Delta)) == Q(f_eq * f_eq, nG_int * nG_int) * (w2 * w2) / diff_sq
        # Exact IR64 upper bound squared: exp(2*L_ir64_u) = mahler * l1_ord_sq = 2 * mahler * M0_ord / (nG * |Delta|)
        ir64_u_sq = mahler * l1_ord_sq
        assert ir64_u_sq == 2 * mahler * M0_ord / (nG_int * abs(Delta))
        return {
            "D": D, "Delta": Delta, "f_eq": f_eq, "V": V, "B": B, "U": U, "W": W,
            "nG": nG_int, "mahler": mahler, "lam1_hom_sq": lam1_hom_sq,
            "ir64_u_sq": ir64_u_sq, "M0_hom": M0_hom.numerator, "M0_ord": M0_ord.numerator,
            "vojta_ratio_sq": mahler / (nG_int * abs(Delta)),
            "mink_ceiling_4th": (mahler * mahler) / (nG_int * nG_int * abs(Delta)),
            "O": O, "v_id": v_id, "u_id": u_id, "P_id": P_id,
            "Gamma": Gamma, "Gamma_star": Gamma_star, "M_lat": M_lat,
            "shortest_hom": shortest_hom, "shortest_ord": shortest_ord,
        }
    else:
        res_r = exact_linf_min_real(M_lat, x)
        lam1_q = res_r["lam1_quad"]
        lam1_sq_q = mul_quad_pair(lam1_q, lam1_q, D)
        mahler_q = (Q(V) * res_r["w1w2"][0], Q(V) * res_r["w1w2"][1])  # exact exp(2h) in Q(sqrt(D))
        # Exact weighted Minkowski bound: lambda_1(x)^2 <= covol(L_x) = exp(2h) / (nG * sqrt(Delta))
        # Equivalently: nG * sqrt(Delta) * lam1^2 <= mahler_q (exact comparison in Q(sqrt(D))!)
        sDelta_coeff = Q(1) if D % 4 == 1 else Q(2)
        lhs_mink = mul_quad_pair((Q(0), Q(nG_int) * sDelta_coeff), lam1_sq_q, D)
        assert cmp_quad(lhs_mink, mahler_q, D) <= 0
        # Exact IR65 lower bound (15): lambda_1(x)^2 >= exp(2h) / (nG * Delta)
        lhs_low = (Q(nG_int * Delta) * lam1_sq_q[0], Q(nG_int * Delta) * lam1_sq_q[1])
        assert cmp_quad(lhs_low, mahler_q, D) >= 0
        # Exact zero-error Minkowski ceiling identity:
        # covol^2 = mahler^2 / (nG^2 * Delta) == f_eq^2 * (w1*w2)^2 / (nG^2 * (disc / V^2))
        mahler_sq = mul_quad_pair(mahler_q, mahler_q, D)
        w1w2_sq = mul_quad_pair(res_r["w1w2"], res_r["w1w2"], D)
        lhs_id = (mahler_sq[0] / (nG_int * nG_int * Delta), mahler_sq[1] / (nG_int * nG_int * Delta))
        rhs_id = (
            w1w2_sq[0] * Q(f_eq * f_eq * V * V, nG_int * nG_int * disc),
            w1w2_sq[1] * Q(f_eq * f_eq * V * V, nG_int * nG_int * disc),
        )
        assert lhs_id == rhs_id
        # Exact IR64 upper bound squared in Q(sqrt(D)): mahler_q * l1_ord_sq
        ir64_u_sq_q = (mahler_q[0] * l1_ord_sq, mahler_q[1] * l1_ord_sq)
        return {
            "D": D, "Delta": Delta, "f_eq": f_eq, "V": V, "B": B, "U": U, "W": W,
            "nG": nG_int, "mahler_q": mahler_q, "lam1_q": lam1_q, "lam1_sq_q": lam1_sq_q,
            "ir64_u_sq_q": ir64_u_sq_q,
            "vojta_gt1": cmp_quad(mahler_q, (Q(nG_int * Delta), Q(0)), D) > 0,
            "mink_gt1": cmp_quad(mahler_sq, (Q(nG_int * nG_int * Delta), Q(0)), D) > 0,
            "lam1_gt1": cmp_quad(lam1_q, (Q(1), Q(0)), D) > 0,
            "ir64_u_lt1": cmp_quad(ir64_u_sq_q, (Q(1), Q(0)), D) < 0,
            "O": O, "v_id": v_id, "u_id": u_id, "P_id": P_id,
            "Gamma": Gamma, "Gamma_star": Gamma_star, "M_lat": M_lat,
            "shortest_hom": res_r["shortest"], "shortest_ord": shortest_ord,
        }


# =============================================================================
# 2. Suite 1: Calibration & Perturbation Audit of rounds/095/Gap.md
# =============================================================================

def audit_gap_calibration() -> dict:
    # 2a. Full replay of rounds/095/check.py (1259 triples for t in [6, 10000], t == 2 mod 4)
    #     PLUS exact biquadratic unramified extension E = Q(sqrt(t-1), sqrt(-t-1)) algebra!
    triple_count = 0
    full_lattice_gap = 0
    for t in range(6, 10001, 4):
        if not (is_squarefree(t - 1) and is_squarefree(t) and is_squarefree(t + 1)):
            continue
        u = t // 2
        D = t * t - 1
        assert D % 8 == 3 and gcd(t - 1, t + 1) == 1
        assert is_squarefree(D)
        # Unramifiedness of E = Q(sqrt(t-1), sqrt(-t-1)) over F = Q(sqrt(-D)):
        # Both t-1 and -(t+1) are odd, squarefree, coprime, and == 1 (mod 4),
        # so disc(Q(sqrt(t-1))) = t-1 and disc(Q(sqrt(-t-1))) = -(t+1) are coprime!
        assert (t - 1) % 4 == 1 and (-(t + 1)) % 4 == 1
        assert gcd(t - 1, t + 1) == 1
        assert 4 * u * u == D + 1

        # Exact biquadratic algebra for beta = (sqrt(t-1) + sqrt(-t-1))/2 in E:
        # Basis of E over Q: {1, a, b, ab} where a^2 = t-1, b^2 = -(t+1), ab = sqrt(-D) = x.
        # Compute beta^2 = (a^2 + b^2 + 2ab)/4 = (-2 + 2x)/4 = (x - 1)/2:
        b2_const = Q((t - 1) + (-(t + 1)), 4)
        b2_x = Q(2, 4)
        assert b2_const == Q(-1, 2) and b2_x == Q(1, 2)
        # Minimal polynomial of beta: (beta^2 + 1/2)^2 = x^2/4 = -D/4 => beta^4 + beta^2 + (1+D)/4 = 0
        # i.e. beta^4 + beta^2 + u^2 = 0 (monic over Z => beta in O_E, norm u^2, all 4 conjugates |beta|^2 = u!)
        assert (1 + D) == 4 * u * u
        # Exact degree-cost realization over E: (|beta|^2 / D^2) / (||f||^2 = t^2 / D) = u / (D * t^2) = 1 / (4*D*u)
        assert Q(u, D * t * t) == Q(1, 4 * D * u)
        # Exact level-1 cost over F: (u^2 / D^2) / (t^2 / D) = 1 / (4*D)
        assert Q(u * u, D * t * t) == Q(1, 4 * D)
        # Even tensor power of Hom(C, I): (P*Gamma*)^2 = H^2/D^2 = ((x-1)/(2*D^2)) has squared norm:
        # |(x-1)/(2*D^2)|^2 / (t^2/D)^2 = (u^2 / D^4) / (t^4 / D^2) = u^2 / (16 * u^4 * D^2) = 1 / (4*D*u)^2!
        assert Q(u * u, D * D * t ** 4) == Q(1, (4 * D * u) ** 2)

        # Full 2D HNF ideal lattice + exact Gauss reduction on all 126 triples (t <= 1000)
        if t <= 1000:
            res = analyze_quadratic_point(1, 0, D)  # X^2 + D = 0, x = sqrt(-D)
            assert res["D"] == -D and res["Delta"] == -D
            assert res["f_eq"] == 2  # Disc_poly = -4*D = 2^2 * Delta => F(x) = (1/2)*log 2
            assert res["nG"] == 4 * D * u
            assert res["mink_ceiling_4th"] == Q(1, 16 * u * u * D)  # h - R - d/2 = -(1/2)*log(4*u*sqrt(D))
            assert res["lam1_hom_sq"] == Q(1, 4 * D)
            assert res["lam1_hom_sq"] < 1  # negative signed cost!
            assert res["M0_hom"] == u and res["M0_ord"] == u
            # Verify exact rounds/094/Power.md:25-27 bound for y = x^2 = -D (A=-D, B=1, C=-t^2, M=D, n=2):
            # rad|ABC| = D*t (squarefree and coprime), so (2*M/rad|ABC|)^2 = (2/t)^2 = 4/t^2
            assert res["lam1_hom_sq"] <= Q(4, t * t)
            # Verify exact H = <u, (x-1)/2> matches P = (2)*H^2 and P*Gamma* = H/D
            alpha_H = QuadElem(Q(-1, 2), Q(1, 2), -D)
            H_lat = QuadLattice([QuadElem(u, 0, -D), alpha_H], -D)
            assert H_lat.norm() == u
            assert H_lat * H_lat == QuadLattice.principal(alpha_H)
            assert res["P_id"] == (H_lat * H_lat).scale(Q(2))
            assert res["P_id"] * res["Gamma_star"] == H_lat.scale(Q(1, D))
            # Verify BOTH u and (x-1)/2 attain the exact shortest squared norm 2*u^2 in sum metric!
            l1_H_sq, _ = lattice_lambda1_sum_sq(H_lat)
            assert l1_H_sq == 2 * u * u
            assert QuadElem(u, 0, -D).sum_sq_norm() == 2 * u * u
            assert alpha_H.sum_sq_norm() == 2 * u * u
            full_lattice_gap += 1

        triple_count += 1

    # Exact match with rounds/095/check.txt:1
    assert triple_count == 1259

    # 2b. Perturbation P1: t == 0 (mod 4) (D = t^2 - 1 == 7 mod 8, 2 splits, ramified at 2 in E)
    pert_mod4 = []
    for t in range(4, 100, 4):
        D = t * t - 1
        if not is_squarefree(D):
            continue
        assert D % 8 == 7
        assert (t - 1) % 4 == 3 and (-(t + 1)) % 4 == 3  # BOTH ramify at 2!
        assert kronecker_symbol(-D, 2) == 1  # 2 SPLITS instead of inert!
        res = analyze_quadratic_point(1, 0, D)
        assert res["lam1_hom_sq"] < 1
        assert res["M0_hom"] < t // 2
        if t in (4, 16, 32):
            assert res["M0_hom"] == 1  # COMPLETE gap collapse on squarefree powers of 2!
        pert_mod4.append((t, D, res["M0_hom"]))
    assert len(pert_mod4) == 16

    # 2c. Perturbation P2: shifts x = m + sqrt(-D) (breaks trace-zero & Belyi)
    shift_results = []
    for t in (6, 10, 14):
        D = t * t - 1
        for m in (0, 1, 2, 3, t // 2):
            res = analyze_quadratic_point(1, -2 * m, m * m + D)
            assert res["lam1_hom_sq"] < 1  # still strictly negative signed cost!
            shift_results.append((t, m, res["M0_hom"]))
    # At t=14 (D=195, u=7): m=0,1,2 keep M0=7 while m=3,7 collapse M0 to 1!
    t14_map = {m: m0 for tt, m, m0 in shift_results if tt == 14}
    assert t14_map == {0: 7, 1: 7, 2: 7, 3: 1, 7: 1}

    return {
        "gap_triples": triple_count,
        "gap_full_lattice": full_lattice_gap,
        "pert_mod4": pert_mod4,
        "shift_checks": len(shift_results),
    }


# =============================================================================
# 3. Suite 2: Nonreciprocal Attack on Extraction.md (Ceiling Breach vs Obstructions)
# =============================================================================

def audit_nonreciprocal_families() -> dict:
    # 3a. Family I (Real quadratic non-Belyi): V = t^3, U = (t+1)^3, W = 1
    #     Disc_poly = t^2 * (9*t^2 + 14*t + 9)
    fam1_pow2 = []
    for n in range(2, 12):
        t = 1 << n
        V, U, W = t ** 3, (t + 1) ** 3, 1
        B = W - U - V
        res = analyze_quadratic_point(V, B, U)
        assert not res["vojta_gt1"]  # Vojta-safe: h - R - delta < 0!
        if n >= 3:
            assert res["mink_gt1"]  # Strictly breaches Minkowski ceiling: h - R - delta/2 > 0!
        if n in (4, 5, 6, 7, 8, 11):
            assert is_squarefree(t + 1)
            assert not res["lam1_gt1"]  # Yet L(x) < 0 due to built-in short vector!
        if n in (9, 10):
            assert not is_squarefree(t + 1)  # 513 = 3^3*19, 1025 = 5^2*41
            assert res["lam1_gt1"]  # Positive L(x) > 0 ONLY via power factor in t+1!
        fam1_pow2.append((n, res["mink_gt1"], res["lam1_gt1"]))

    fam1_cubes = []
    for s in range(2, 14):
        t = s ** 3
        V, U, W = t ** 3, (t + 1) ** 3, 1
        res = analyze_quadratic_point(V, W - U - V, U)
        assert not res["vojta_gt1"]
        assert res["mink_gt1"]  # ALL s >= 2 breach Minkowski ceiling!
        fam1_cubes.append((s, res["lam1_gt1"]))

    # Verify exact closed-form Family I short vector z1 = (sqrt(D0) - (t+3))/2, N(z1) = -2*t*(t+1)
    # Exact iff membership across all 150 even integers t in [2, 300] plus t = 2048:
    # alpha_1 in v*Gamma*  <==>  3 does not divide gcd(t, Delta); when 3 | gcd(t, Delta), 3*alpha_1 in v*Gamma*.
    sv_pass_count = 0
    sv_3ram_count = 0
    for t in list(range(2, 301, 2)) + [2048]:
        D0 = 9 * t * t + 14 * t + 9
        assert ((t + 3) ** 2 - D0) == -8 * t * (t + 1)  # exact 4*N(z1) = -8*t*(t+1)
        r_t = rad(t)
        r_t1 = rad(t + 1)
        res = analyze_quadratic_point(t ** 3, 1 - (t + 1) ** 3 - t ** 3, (t + 1) ** 3)
        f0 = res["f_eq"] // t
        assert res["D"] * f0 * f0 == D0
        # Since t is even, D0 == 1 (mod 8), Delta = D, sqrt(D0) = f0*sqrt(D),
        # so alpha_1 = (t / (r_t * r_t1)) * (z1 / sqrt(D)) = scale*(f0/2 - ((t+3)/(2*D))*sqrt(D)).
        scale = Q(t, r_t * r_t1)
        alpha_1 = QuadElem(scale * Q(f0, 2), -scale * Q(t + 3, 2 * res["D"]), res["D"])
        ram_3 = (gcd(t, res["Delta"]) % 3 == 0)
        if ram_3:
            assert not res["M_lat"].contains_elem(alpha_1)
            assert res["M_lat"].contains_elem(QuadElem(3 * alpha_1.u, 3 * alpha_1.v, res["D"]))
            sv_3ram_count += 1
        else:
            assert res["M_lat"].contains_elem(alpha_1)
            sv_pass_count += 1
    assert sv_pass_count == 113 and sv_3ram_count == 38  # 112 in [2,300] + t=2048; 38 ramified-3 in [2,300] (e.g. t=6)

    # Barrier.md t = G^3 (G = (36*s^3 + 9*s + 1)/2) fed into Family I for s in {1, 3, 5, 7, 9}:
    # First certify every large prime factor of D0 = 9*t^2 + 14*t + 9 unconditionally via Lucas's theorem.
    lucas_certs = [
        (333123337, 10),
        (12784091068181819, 2),
        (13549716547, 2),
        (17354563, 2),
        (55418538121, 31),
        (33428856313, 5),
    ]
    for p_cert, a_wit in lucas_certs:
        assert verify_prime_lucas(p_cert, a_wit)

    barrier_cases = [
        (1, [333123337], True),
        (3, [11, 12784091068181819], True),
        (5, [2, 5051, 566737, 13549716547], False),
        (7, [43, 12433, 17354563, 55418538121], False),
        (9, [41, 131, 137, 3011, 158017, 33428856313], False),
    ]
    for s_b, d_factors, expect_pos in barrier_cases:
        assert len(d_factors) == len(set(d_factors))  # strictly distinct primes => squarefree!
        for pf in d_factors:
            if pf < 10 ** 6:
                assert len(factorize(pf)) == 1 and factorize(pf)[0][1] == 1
        D_ov = prod(d_factors)
        G_b = (36 * (s_b ** 3) + 9 * s_b + 1) // 2
        t_b = G_b ** 3
        D0_b = 9 * t_b * t_b + 14 * t_b + 9
        assert D0_b % D_ov == 0 and is_square(D0_b // D_ov)
        # Verify Barrier.md identity: 4*(G^3 + 1) = 3*(G + 1)*(1 + 3*s^2)*(12*s^2 + 1)^2
        assert 4 * (t_b + 1) == 3 * (G_b + 1) * (1 + 3 * s_b * s_b) * ((12 * s_b * s_b + 1) ** 2)
        ps_b = (
            set(factor_dict(G_b))
            | set(factor_dict(G_b + 1))
            | set(factor_dict(1 + 3 * s_b * s_b))
            | set(factor_dict(12 * s_b * s_b + 1))
            | {2, 3}
        )
        res_b = analyze_quadratic_point(
            t_b ** 3, 1 - (t_b + 1) ** 3 - t_b ** 3, (t_b + 1) ** 3,
            known_primes=ps_b, D_override=D_ov,
        )
        assert (not res_b["vojta_gt1"]) and res_b["mink_gt1"]
        assert res_b["lam1_gt1"] is expect_pos

    # 3b. Family II (Imaginary quadratic non-Belyi): V = t^4, U = 4*t^2, W = (t-1)^4
    fam2_pow2 = []
    for n in range(2, 13):
        t = 1 << n
        V, U, W = t ** 4, 4 * t * t, (t - 1) ** 4
        res = analyze_quadratic_point(V, W - U - V, U)
        assert res["D"] < 0
        assert res["vojta_ratio_sq"] < 1  # Deeply Vojta-safe!
        assert res["lam1_hom_sq"] < 1  # ALL 11 points stay L(x) < 0!
        if n in (4, 6, 7, 8, 9, 10, 11, 12):
            assert res["mink_ceiling_4th"] > 1  # Strictly breaches Minkowski ceiling!
        if n in (3, 5, 6, 7, 9, 11, 12):
            assert res["M0_hom"] == 4 * t * t + 4 * t - 2  # Exact equation-order short vector norm!
        fam2_pow2.append((n, res["f_eq"], res["M0_hom"], res["mink_ceiling_4th"] > 1))

    # Family IIb: (t, b) = (2^10, 3^4) vs (2^11, 3^4) isolating unmarked conductor 17^2 | cof!
    def check_fam2b(t: int, b: int) -> dict:
        V, U, W = t ** 4, 4 * b * b * t * t, (t - b) ** 4
        B = W - U - V
        disc = B * B - 4 * U * V
        assert disc < 0 and disc % (b ** 3) == 0
        cof = disc // (b ** 3)
        d_cof = squarefree_kernel(cof)
        d_b = squarefree_kernel(b ** 3)
        g_d = gcd(abs(d_cof), abs(d_b))
        D_ov = (d_cof * d_b) // (g_d * g_d)
        ps = set(factor_dict(t)) | set(factor_dict(b)) | set(factor_dict(abs(t - b))) | {2}
        return analyze_quadratic_point(V, B, U, known_primes=ps, D_override=D_ov)

    res_2b_10 = check_fam2b(1 << 10, 81)
    res_2b_11 = check_fam2b(1 << 11, 81)
    assert res_2b_10["f_eq"] == 729 and res_2b_10["lam1_hom_sq"] < 1
    assert res_2b_11["f_eq"] == 17 * 729  # unmarked prime 17^2!
    assert res_2b_11["M0_hom"] == 4 * (2048 ** 2) + 4 * 81 * 2048 - 2 * (81 ** 2)
    assert res_2b_11["vojta_ratio_sq"] < 1  # Vojta-safe (h - R - delta < 0)!
    assert res_2b_11["lam1_hom_sq"] > 1  # Strictly POSITIVE L(x) > 0 via unmarked 17^2!

    # 3c. Exhaustive small imaginary quadratic box 1 <= V, U <= 12 (0 positive L(x))
    small_box_checked = 0
    for V in range(1, 13):
        for U in range(1, 13):
            limB = isqrt(4 * U * V - 1)
            for B in range(-limB, limB + 1):
                if gcd(gcd(V, abs(B)), U) > 1:
                    continue
                if V + B + U <= 0:
                    continue
                res = analyze_quadratic_point(V, B, U)
                assert res["lam1_hom_sq"] <= 1
                small_box_checked += 1

    # 3d. Concrete Vojta-safe positive-L(x) smooth witnesses (both imaginary and real!)
    # Imaginary: (V, U, W) = (19683, 256, 16384) and (8192, 2048, 2187)
    w_im1 = analyze_quadratic_point(19683, 16384 - 256 - 19683, 256)
    assert w_im1["Delta"] == -767 and w_im1["f_eq"] == 99 and w_im1["M0_hom"] == 12
    assert w_im1["vojta_ratio_sq"] < 1  # h - R - delta < 0!
    assert w_im1["lam1_hom_sq"] == Q(6561, 767) and w_im1["lam1_hom_sq"] > 8  # L(x) > +1.07 > 0!

    w_im2 = analyze_quadratic_point(8192, 2187 - 2048 - 8192, 2048)
    assert w_im2["Delta"] == -695 and w_im2["f_eq"] == 57 and w_im2["M0_hom"] == 10
    assert w_im2["vojta_ratio_sq"] < 1 and w_im2["lam1_hom_sq"] > 3

    # Real: (V, U, W) = (729, 384, 1) and (1944, 1024, 27) in Q(sqrt(73)) (regulator imbalance!)
    w_re1 = analyze_quadratic_point(729, 1 - 384 - 729, 384)
    assert w_re1["Delta"] == 73 and w_re1["f_eq"] == 40
    assert (not w_re1["vojta_gt1"]) and w_re1["lam1_gt1"] and w_re1["ir64_u_lt1"]  # SIGN FLIP!

    w_re2 = analyze_quadratic_point(1944, 27 - 1024 - 1944, 1024)
    assert w_re2["Delta"] == 73 and w_re2["f_eq"] == 97
    assert (not w_re2["vojta_gt1"]) and w_re2["lam1_gt1"]

    # 3e. Genus-2 non-Belyi generic-ceiling family (m_inf = 2): V = 1, U = s^8, W = (s+1)^8
    # Disc_poly = (4*s*(s+1)*(s^2+s+1))^2 * D0(s), where D0(s) = (2s^2+3s+2)(s^2+s+2)(2s^2+s+1) has deg 6 (g = 2).
    # Refutes any unconditional g >= 4 ceiling barrier when m_inf = 2 (h - R - d/2 >= (1/2) log s - O(1) -> +inf),
    # yet generic squarefree pairs s in {14, 22, 29} still drop back to L(x) < 0!
    g2_params = [12, 13, 14, 15, 16, 17, 20, 22, 23, 29]
    g2_gen_neg_count = 0
    for s_g2 in g2_params:
        V_g2, U_g2, W_g2 = 1, s_g2 ** 8, (s_g2 + 1) ** 8
        B_g2 = W_g2 - U_g2 - V_g2
        q1 = 2 * s_g2 * s_g2 + 3 * s_g2 + 2
        q2 = s_g2 * s_g2 + s_g2 + 2
        q3 = 2 * s_g2 * s_g2 + s_g2 + 1
        D0_g2 = q1 * q2 * q3
        assert B_g2 * B_g2 - 4 * U_g2 * V_g2 == ((4 * s_g2 * (s_g2 + 1) * (s_g2 * s_g2 + s_g2 + 1)) ** 2) * D0_g2
        d_fac: dict[int, int] = {}
        for q_part in (q1, q2, q3):
            for p_q, e_q in factorize(q_part):
                d_fac[p_q] = d_fac.get(p_q, 0) + e_q
        D_ov_g2 = prod(p_q for p_q, e_q in d_fac.items() if e_q % 2 == 1)
        ps_g2 = set(factor_dict(s_g2)) | set(factor_dict(s_g2 + 1)) | set(d_fac) | {2}
        res_g2 = analyze_quadratic_point(V_g2, B_g2, U_g2, known_primes=ps_g2, D_override=D_ov_g2)
        assert res_g2["mink_gt1"]  # ALL s >= 12 strictly breach the Minkowski ceiling at genus g = 2!
        if s_g2 in (14, 22, 29):
            assert is_squarefree(s_g2) and is_squarefree(s_g2 + 1)
            assert (not res_g2["vojta_gt1"]) and (not res_g2["lam1_gt1"])  # Still L(x) < 0 at generic sqf s!
            g2_gen_neg_count += 1
    assert g2_gen_neg_count == 3

    return {
        "fam1_pow2_count": len(fam1_pow2),
        "fam1_cubes_count": len(fam1_cubes),
        "fam1_sv_pass_count": sv_pass_count,
        "fam1_sv_3ram_count": sv_3ram_count,
        "fam1_barrier_count": len(barrier_cases),
        "fam2_pow2_count": len(fam2_pow2),
        "g2_checked_count": len(g2_params),
        "g2_gen_neg_count": g2_gen_neg_count,
        "small_box_checked": small_box_checked,
        "vojta_safe_pos_witnesses": 7,  # w_im1, w_im2, res_2b_11, w_re1, w_re2, Barrier s=1, Barrier s=3
    }


# =============================================================================
# 4. Suite 3: Exact Reverse Separation (L_IR65 - L_IR64 -> +infinity)
# =============================================================================

def audit_reverse_separation() -> dict:
    # 4a. Family A (Yamamoto cubic class-group family): D = 4*u^3 - 1, x = 2 + (1 - sqrt(-D))/(2*u)
    rev_a_count = 0
    for u in range(3, 120, 2):
        D = 4 * (u ** 3) - 1
        nu = u * u + 4 * u + 2
        nP = u * u + u + 1
        if not (is_squarefree(u) and is_squarefree(D) and is_squarefree(nu) and is_squarefree(nP)):
            continue
        if gcd(u, nu) > 1 or gcd(u, nP) > 1 or gcd(nu, nP) > 1:
            continue
        # Minimal polynomial of x = (4u + 1 - sqrt(-D))/(2u):
        # (2u*x - (4u+1))^2 = -D => 4u^2 x^2 - 4u(4u+1)x + ((4u+1)^2 + 4u^3 - 1) = 0
        # Divide by 4u: u*x^2 - (4u+1)*x + (u^2 + 4u + 2) = 0
        V, B, U = u, -(4 * u + 1), nu
        assert V + B + U == nP
        ps = set(factor_dict(u)) | set(factor_dict(nu)) | set(factor_dict(nP))
        res = analyze_quadratic_point(V, B, U, known_primes=ps, D_override=-D)
        assert res["M0_hom"] == u and res["M0_ord"] == 1  # Gamma PRINCIPAL, [Gamma*v^{-1}] has M0 = u!
        # Exact squared separation ratio: lambda_1_hom^2 / ir64_u^2 = u / 2!
        assert res["lam1_hom_sq"] / res["ir64_u_sq"] == Q(u, 2)
        assert res["lam1_hom_sq"] > res["ir64_u_sq"]  # IR65 STRICTLY WORSE than IR64!
        rev_a_count += 1

    # 4b. Family B (inside Gap.md's OWN quadratic field D = 4*u^2 - 1): x = -u - ((u-1)*omega_0)/u
    rev_b_count = 0
    for t in range(6, 250, 4):
        if not (is_squarefree(t - 1) and is_squarefree(t) and is_squarefree(t + 1)):
            continue
        u = t // 2
        D = t * t - 1
        nP = 2 * (u ** 3) + (u ** 2) + 2 * u - 1
        # Since u is odd and 2 is inert in Q(sqrt(-D)), 4 || nP and (2) divides P to exponent 1!
        assert nP % 4 == 0 and (nP // 4) % 2 == 1
        if not is_squarefree(nP // 4):
            continue
        # x = (-2u^2 - u + 1 - (u-1)*sqrt(-D)) / (2u) = -u - (u-1)*omega_0 / u
        # Minimal poly: u*x^2 + (2u^2 + u - 1)*x + u^2*(2u - 1) = 0
        # Exact ideal factorization: (u - omega_0) = H * R_{2u-1}, (omega_0) = H^2, (u) = H * bar(H),
        # so v = bar(H), u = H^2 * R_{2u-1}, rad(u)*rad(v) = (u)*R_{2u-1}, [R_{2u-1}] = [H] = [bar(H)],
        # and P = bar(H)*(1 - x) = (2)*P_odd is squarefree in O_F with [P] = [bar(H)] = [H],
        # hence [Gamma] = [H]^2 = [1] (principal!) while [Gamma * v^{-1}] = [H] has exact M_0([H]) = u.
        V = u
        B = 2 * u * u + u - 1
        U = u * u * (2 * u - 1)
        assert V + B + U == nP
        assert gcd(gcd(V, abs(B)), U) == 1
        assert B * B - 4 * U * V == -(u - 1) * (u - 1) * D
        ps = set(factor_dict(u)) | set(factor_dict(2 * u - 1)) | set(factor_dict(nP // 4)) | {2}
        res = analyze_quadratic_point(V, B, U, known_primes=ps, D_override=-D)
        assert res["M0_hom"] == u and res["M0_ord"] == 1
        assert res["lam1_hom_sq"] / res["ir64_u_sq"] == Q(u, 2)
        assert res["lam1_hom_sq"] > res["ir64_u_sq"]
        rev_b_count += 1

    assert rev_a_count == 36 and rev_b_count == 32
    return {"rev_a_count": rev_a_count, "rev_b_count": rev_b_count}


# =============================================================================
# 5. Suite 4: Nine Deliberate Mutated Failing Negative Controls (NC1 - NC9)
# =============================================================================

def run_negative_controls() -> list[str]:
    caught = []

    def expect_assertion_error(name: str, setup_fn, mutated_fn):
        # All setup calls and setup asserts run strictly OUTSIDE try:
        ctx = setup_fn()
        # ONLY the single mutated mathematical claim executes inside try:
        try:
            mutated_fn(ctx)
        except AssertionError as exc:
            caught.append(f"{name}: caught AssertionError ({exc})")
            return
        raise RuntimeError(f"Negative control {name} FAILED to raise AssertionError!")

    # NC1: Conflating IR64 ordinary extension with IR65 homogeneous minimum (imaginary reverse separation)
    def nc1_setup():
        u = 11
        D = 4 * (u ** 3) - 1
        res = analyze_quadratic_point(u, -(4 * u + 1), u * u + 4 * u + 2, D_override=-D)
        assert res["M0_ord"] == 1 and res["M0_hom"] == 11
        return res

    def nc1_mutated(res):
        assert res["lam1_hom_sq"] <= res["ir64_u_sq"], f"IR65/IR64 ratio is {res['lam1_hom_sq']/res['ir64_u_sq']} = 11/2 > 1"

    expect_assertion_error("NC1-conflate-ir64-ir65-imag", nc1_setup, nc1_mutated)

    # NC2: Conflating IR64 with IR65 on real quadratic sign flip (D=73)
    def nc2_setup():
        res = analyze_quadratic_point(729, 1 - 384 - 729, 384)
        assert res["Delta"] == 73 and res["ir64_u_lt1"]  # IR64 level-1 cost < 0!
        return res

    def nc2_mutated(res):
        assert not res["lam1_gt1"], "real quadratic D=73 has IR64 < 0 yet IR65 > 0"

    expect_assertion_error("NC2-conflate-ir64-ir65-real-sign-flip", nc2_setup, nc2_mutated)

    # NC3: Dropping the fractional-ideal twist v from v*Gamma* in Extraction.md
    def nc3_setup():
        u, D = 11, 483
        nP = 2 * (u ** 3) + (u ** 2) + 2 * u - 1
        ps = set(factor_dict(u)) | set(factor_dict(2 * u - 1)) | set(factor_dict(nP // 4)) | {2}
        res = analyze_quadratic_point(u, 2 * u * u + u - 1, u * u * (2 * u - 1), known_primes=ps, D_override=-D)
        assert res["M0_ord"] == 1 and res["M0_hom"] == 11
        # Unmutated: shortest vector of M = v*Gamma* maps C = v^{-1} into Gamma*
        assert res["Gamma_star"].contains_lattice(res["v_id"].inv().mul_elem(res["shortest_hom"]))
        # Compute mutated image (dropping v-twist) outside try:
        bad_image = res["v_id"].inv().mul_elem(res["shortest_ord"])
        return res["Gamma_star"], bad_image

    def nc3_mutated(ctx):
        gamma_star, bad_image = ctx
        assert gamma_star.contains_lattice(bad_image), "dropping v-twist breaks integrality C -> Gamma*"

    expect_assertion_error("NC3-drop-v-twist-in-Extraction", nc3_setup, nc3_mutated)

    # NC4: Dropping t == 2 (mod 4) hypothesis in Gap.md
    def nc4_setup():
        t = 16
        D = t * t - 1  # 255 == 7 (mod 8), squarefree!
        assert is_squarefree(D) and t % 4 == 0
        res = analyze_quadratic_point(1, 0, D)
        assert res["M0_hom"] == 1
        return t, res

    def nc4_mutated(ctx):
        t, res = ctx
        assert res["M0_hom"] == t // 2, f"t=16 (0 mod 4) collapses M0 from {t//2} to {res['M0_hom']}"

    expect_assertion_error("NC4-drop-Gap-mod4-hypothesis", nc4_setup, nc4_mutated)

    # NC5: Invalid finite-sample extrapolation from Family I (n=9,10 positive -> n=11 positive)
    def nc5_setup():
        for n in (9, 10):
            t = 1 << n
            r = analyze_quadratic_point(t ** 3, 1 - (t + 1) ** 3 - t ** 3, (t + 1) ** 3)
            assert r["lam1_gt1"]
        t11 = 1 << 11
        return analyze_quadratic_point(t11 ** 3, 1 - (t11 + 1) ** 3 - t11 ** 3, (t11 + 1) ** 3)

    def nc5_mutated(r11):
        assert r11["lam1_gt1"], "n=11 returns to L(x) < 0 because 2049 is squarefree"

    expect_assertion_error("NC5-invalid-finite-extrapolation", nc5_setup, nc5_mutated)

    # NC6: False claim that Vojta-safe (h - R - delta < 0) forces L(x) <= 0
    def nc6_setup():
        res = analyze_quadratic_point(19683, 16384 - 256 - 19683, 256)
        assert res["Delta"] == -767 and res["vojta_ratio_sq"] < 1  # h - R - delta < 0
        return res

    def nc6_mutated(res):
        assert res["lam1_hom_sq"] <= 1, f"Vojta-safe point has lambda_1^2 = {res['lam1_hom_sq']} > 8"

    expect_assertion_error("NC6-vojta-safe-does-not-force-neg-L", nc6_setup, nc6_mutated)

    # NC7: False claim that positive Minkowski ceiling (h - R - delta/2 > 0) forces L(x) > 0
    def nc7_setup():
        t = 1 << 10
        res = analyze_quadratic_point(t ** 4, (t - 1) ** 4 - 4 * t * t - t ** 4, 4 * t * t)
        assert res["mink_ceiling_4th"] > 1  # h - R - delta/2 > 0!
        return res

    def nc7_mutated(res):
        assert res["lam1_hom_sq"] > 1, "Family II n=10 breaches ceiling yet lambda_1^2 < 1"

    expect_assertion_error("NC7-minkowski-ceiling-does-not-force-pos-L", nc7_setup, nc7_mutated)

    # NC8: Using unreduced HNF basis instead of Gauss-reduced basis for real quadratic L_inf minimum
    def nc8_setup():
        res = analyze_quadratic_point(729, 1 - 384 - 729, 384)
        D = res["D"]
        M = res["M_lat"]
        x = QuadElem(Q(-(1 - 384 - 729), 2 * 729), Q(res["f_eq"], 2 * 729), D)
        ax1, ax2 = abs_quad(x.u, x.v, D), abs_quad(x.u, -x.v, D)
        w1 = ax1 if cmp_quad(ax1, (Q(1), Q(0)), D) >= 0 else (Q(1), Q(0))
        w2 = ax2 if cmp_quad(ax2, (Q(1), Q(0)), D) >= 0 else (Q(1), Q(0))

        def linf_of(z: QuadElem) -> tuple[Q, Q]:
            v1 = abs_quad(*mul_quad_pair(w1, (z.u, z.v), D), D)
            v2 = abs_quad(*mul_quad_pair(w2, (z.u, -z.v), D), D)
            return v1 if cmp_quad(v1, v2, D) >= 0 else v2

        hb1, hb2 = linf_of(M.b1), linf_of(M.b2)
        unred = hb1 if cmp_quad(hb1, hb2, D) <= 0 else hb2
        assert cmp_quad(res["lam1_q"], unred, D) < 0  # Gauss strictly improves on raw HNF
        return unred, res["lam1_q"]

    def nc8_mutated(ctx):
        unred, exact_min = ctx
        assert unred == exact_min, "unreduced HNF basis strictly overestimates real quadratic lambda_1"

    expect_assertion_error("NC8-unreduced-hnf-overestimates-real-Linf", nc8_setup, nc8_mutated)

    # NC9: Invalid finite-sample extrapolation from Barrier.md t = G^3 at s=1,3 (positive) to s=5 (negative)
    def nc9_setup():
        for s_b, D_ov in [(1, 333123337), (3, 11 * 12784091068181819)]:
            G_b = (36 * (s_b ** 3) + 9 * s_b + 1) // 2
            t_b = G_b ** 3
            ps_b = (
                set(factor_dict(G_b))
                | set(factor_dict(G_b + 1))
                | set(factor_dict(1 + 3 * s_b * s_b))
                | set(factor_dict(12 * s_b * s_b + 1))
                | {2, 3}
            )
            r = analyze_quadratic_point(
                t_b ** 3, 1 - (t_b + 1) ** 3 - t_b ** 3, (t_b + 1) ** 3,
                known_primes=ps_b, D_override=D_ov,
            )
            assert r["lam1_gt1"]
        s5, D5 = 5, 2 * 5051 * 566737 * 13549716547
        G5 = (36 * (s5 ** 3) + 9 * s5 + 1) // 2
        t5 = G5 ** 3
        ps5 = (
            set(factor_dict(G5))
            | set(factor_dict(G5 + 1))
            | set(factor_dict(1 + 3 * s5 * s5))
            | set(factor_dict(12 * s5 * s5 + 1))
            | {2, 3}
        )
        return analyze_quadratic_point(
            t5 ** 3, 1 - (t5 + 1) ** 3 - t5 ** 3, (t5 + 1) ** 3,
            known_primes=ps5, D_override=D5,
        )

    def nc9_mutated(r5):
        assert r5["lam1_gt1"], "Barrier.md s=5 (G=2273 prime) returns to L(x) < 0"

    expect_assertion_error("NC9-invalid-barrier-s13-extrapolation", nc9_setup, nc9_mutated)

    return caught


# =============================================================================
# 6. Main entry point
# =============================================================================

def main() -> None:
    res_gap = audit_gap_calibration()
    res_fam = audit_nonreciprocal_families()
    res_rev = audit_reverse_separation()
    ncs = run_negative_controls()

    assert len(ncs) == 9

    print("=== Minimum Exact Zero-Float Verification ===")
    print(f"Gap.md triples verified (t<=10000):        {res_gap['gap_triples']}")
    print(f"  Gap.md full 2D HNF + Gauss (t<=1000):    {res_gap['gap_full_lattice']}")
    print(f"  Gap.md mod-4 perturbations (t==0 mod 4): {len(res_gap['pert_mod4'])} {res_gap['pert_mod4']}")
    print(f"  Gap.md shift perturbations (m+sqrt(-D)): {res_gap['shift_checks']}")
    print(f"Family I (real, V=t^3, U=(t+1)^3, W=1):    pow2={res_fam['fam1_pow2_count']}, cubes={res_fam['fam1_cubes_count']}, sv_iff=({res_fam['fam1_sv_pass_count']} pass / {res_fam['fam1_sv_3ram_count']} 3-ram), Barrier(s=1,3,5,7,9)={res_fam['fam1_barrier_count']}")
    print(f"Family II (imag, V=t^4, U=4t^2, W=(t-1)^4): pow2={res_fam['fam2_pow2_count']}, IIb(17^2)=2")
    print(f"Genus-2 ceiling family (V=1,U=s^8,W=(s+1)^8): checked={res_fam['g2_checked_count']} (all mink>0; generic sqf L<0={res_fam['g2_gen_neg_count']})")
    print(f"Exhaustive small imag box (V,U<=12):       {res_fam['small_box_checked']} (0 with lam1 > 1)")
    print(f"Vojta-safe positive-L(x) witnesses:        {res_fam['vojta_safe_pos_witnesses']}")
    print(f"Reverse separation Family A (4u^3-1):      {res_rev['rev_a_count']} (M0_ord=1, M0_hom=u)")
    print(f"Reverse separation Family B (4u^2-1):      {res_rev['rev_b_count']} (M0_ord=1, M0_hom=u)")
    print(f"Negative controls caught:                  {len(ncs)} / 9")
    for line in ncs:
        print(f"  [PASS-NC] {line}")
    print("VERDICT: passed")


if __name__ == "__main__":
    main()
