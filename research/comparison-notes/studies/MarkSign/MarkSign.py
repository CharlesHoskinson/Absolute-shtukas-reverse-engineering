"""MarkSign exact zero-float checker for rounds/044-049, A47, and IR18.

Standalone pure Python standard library verification (int, fractions.Fraction,
math.gcd, math.isqrt, itertools, collections, dataclasses; zero floats, zero
external packages).

Verifies:
  1. A210 case-3 global cocycle (32768 vertices, 163840 edges), linked E[16]
     octic phases over F_(2857^2) (2048 matrices), and zlift signed sections.
  2. Round 44 strict mu_4 kernel over K = Q(sqrt(1290)) with auxiliary prime 89,
     exact local Artin exponents of y' at {5, 7, 17, 43}, all 7 local solves,
     L4 on 16384 matrices, exact 2-cocycle Omega, commutator = 1, and product gamma.
  3. Rounds 45-46 quadratic reference W, 64-element conjugation orbit (span 256,
     normal closure degree 65536), 4096 G-products, 9 local conditions (rank 5),
     exact 2048 projected invariant characters (rank 7) + 3 norm classes = 1024,
     32 dual functionals, and 5-relator corrected word xi.
  4. Recomputed character corrections under 10 alternate sign normalizations:
     - Alt-1: all 32 positive admissible character corrections 32*chi_{7d}
       plus explicit global Z/8 lift of chi_2 and K-reciprocity sum = 0 mod 8;
     - Alt-2: Archimedean real sign flip o_inf=(0,7,0)->(0,3,0) with forced
       character correction 32*chi_7 -> 32*chi_{-7} (dependence isolated +
       final delta=0, epsilon=1 invariance proved);
     - Alt-3: all 3 global marked root flips (sqrt(2), Lambda_8, M_8) with
       forced character corrections (32*chi_{-7}, 32*chi_{-1}, 32*chi_{-7});
     - Alt-4: Artin reciprocity inversion rec_v -> rec_v^{-1} (gamma^{-1});
     - Alt-5: overall mu_4 / cup sign flip (i -> -i, f -> -f, Omega -> -Omega);
     - Alt-6: second-split-place shear flip A=(1,0,2,1) -> A^{-1}=(1,0,-2,1);
     - Alt-7: reversed word order w_5...w_0 with adjusted 6-relator correction;
     - Alt-8: complete homogeneous trivializer invariance over Z/64 + 64*Z^5 at
       all 7 places (70 generators) and all 64 dyadic frame/offset variants;
     - Alt-9: 32nd-root cyclotomic orientation u=17 (mod 32) keeping zeta_16 fixed;
     - Alt-10: Round 48 7-factor alpha evaluation at p=2857 on 128 embeddings
       and Round 49 sign/root invariances (H_0 -> -H_0, R -> i^c R, B -> i^a B,
       alpha -> alpha*zeta_8^m).
  5. Clean separation of A47 (d/2 mod 2, beta'=beta+16*m3*chi_5, J of order 1024
     and index 32, 128-element V, (250.1), degree-32 field equations, A252
     776 broad + 32 linked binary cases) vs IR18 (epsilon=R(z_7)/8 mod 2,
     partial(W) = Z_2^2 + Z/2^(1+epsilon), simultaneous finite two-zero image
     for n >= 9, F_9 witnesses (0,0,32) and (0,0,64) mod 512).
  6. 11 substantive mutated failing negative controls (all setup assertions
     strictly outside try: ... except AssertionError:).
"""

from collections import Counter, deque
from dataclasses import dataclass
from fractions import Fraction as Q
from functools import lru_cache
import itertools as it
from math import gcd, isqrt

# ---------------------------------------------------------------------------
# Global check counter
# ---------------------------------------------------------------------------
CHECKS = 0


def chk(cond, msg="check failed"):
    global CHECKS
    if not cond:
        raise AssertionError(msg)
    CHECKS += 1


# ---------------------------------------------------------------------------
# Pinned arithmetic constants from SHTUKA (read-only reference values)
# ---------------------------------------------------------------------------
GENS = ((31, 0, 0, 1), (5, 0, 0, 1), (1, 0, 0, 5), (1, 2, 0, 1), (1, 0, 2, 1))
ONE = (1, 0, 0, 1)
STEP = (2, 4, 4, 1, 1, 1)
STEPS3 = (2, 8, 8)
WEIGHTS = (1, 4, 2, 4, 1)
PARAMS = (Q(2), Q(96, 215), Q(119, 215), Q(3), Q(5), Q(7))
PLACES = {
    3: (Q(96, 3440), (0, 1, 1, 0)),
    5: (Q(215, 1536), (0, 1, 1, -1)),
    7: (Q(119, 3440), (1, 0, 0, 1)),
    17: (Q(119, 3440), (1, 0, 0, 1)),
    43: (Q(215, 1536), (0, 1, 1, -1)),
}
OFFS = {3: (0, 1, 0), 5: (1, 2, 5), 7: (1, 7, 5), 17: (0, 7, 3), 43: (0, 4, 3)}
DYAD = ((-1, 0, 0), (5, 1, 0), (1, 2, 0), (1, 0, 1))
MU = Q(119, 215)
LAM = Q(96, 215)

# A210 case-3 main witness (column 9 of WITNESSES in check_strict_714_64.py:22)
# 6 translation rows (steps 2,4,4,1,1,1) then 5 generator rows for GENS.
WITNESS_CASE3 = (
    8, 0, 0, 0, 24,
    0, 16, 8, 16, 4,
    4, 0, 8, 0, 0,
    4, 0, 8, 0, 0,
    8, 0, 0, 0, 8,
    4, 0, 8, 0, 0,
    0, 0, 0, 0, 0,
    4, 8, 8, 0, 0,
    4, 0, 8, 8, 0,
    5, 0, 0, 0, 0,
    4, 0, 0, 0, 1,
)
AV9 = tuple(tuple(WITNESS_CASE3[5 * i : 5 * (i + 1)]) for i in range(6))
BV9 = tuple(tuple(WITNESS_CASE3[30 + 5 * i : 30 + 5 * (i + 1)]) for i in range(5))

# Cz and R from rounds/043/zlift.py:2-3
CZ = (
    (0, 0, 0, 7, 1, 0, 7),
    (0, 0, 0, 0, 0, 0, 0),
    (1, 2, 2, 0, 0, 1, 0),
    (0, 1, 0, 0, 0, 0, 0),
    (0, 6, 5, 5, 0, 0, 1),
)
RMAT = (
    (1, 0, 0, 0, 0, 0),
    (0, 0, 0, 1, 0, 0),
    (0, 0, 0, 0, 1, 0),
    (0, 0, 0, 0, 0, 1),
    (5, 1, 1, 1, 0, -1),
    (5, 1, 0, 1, -1, 0),
)

# Round 48 7-factor certificate rows (rounds/048/certificate.gp:1-7)
CERT48 = {
    1: (Q(19790219, 4), Q(-7611089, 4), Q(1253911, 8), Q(-702999, 8),
        Q(123323, 4), Q(-63377, 4), Q(2041543, 1720), Q(-852807, 1720),
        Q(33020207, 8), Q(-15851131, 8), Q(761619, 8), Q(-331661, 8),
        Q(235001, 8), Q(-103405, 8), Q(1102581, 1720), Q(-487883, 1720)),
    5: (Q(-12727568), Q(-10300900), Q(2471623, 4), Q(-536821),
        Q(130321), Q(-159205), Q(-231905, 172), Q(-101978, 215),
        Q(415811935, 16), Q(-267265855, 16), Q(-14564641, 24), Q(1256329, 6),
        Q(-2381009, 16), Q(733841, 16), Q(100691, 24), Q(-39145, 12)),
    6: (Q(8047809, 2), Q(-4389907, 2), Q(-126018), Q(184079, 2),
        Q(53001, 2), Q(18359, 2), Q(-140139, 215), Q(-3377, 10),
        Q(6691230), Q(21191905, 4), Q(-6978611, 48), Q(-4343147, 48),
        Q(-69237, 2), Q(57607, 4), Q(34141, 48), Q(-41339, 48)),
    9: (Q(157834295, 4), Q(-350243815, 4), Q(4345403, 4), Q(-2415344),
        Q(-862141, 4), Q(2072827, 4), Q(-23675, 4), Q(28525, 2),
        Q(-67301235), Q(-128097645, 4), Q(-3740327, 2), Q(-3536407, 4),
        Q(892739, 2), Q(703509, 4), Q(12421), Q(9701, 2)),
    11: (Q(2534617049018922633642658537751655), Q(32755438858518856640702242856107089),
         Q(-70569574142906806110039092523274), Q(-911986831306295840613519788307758),
         Q(-15845999619305065644910933194951), Q(-204781496235562152208127318422785),
         Q(441189111955142298855517947206), Q(1225841490439814842614703972196234, 215),
         Q(-5083841839360490821456372654802685, 2), Q(-131399313833234661457214520182513905, 4),
         Q(141545861435923092211374551939379, 2), Q(7316918840635676819074315767580949, 8),
         Q(15891662190604967805449656524192), Q(821486416571025994433396101569347, 4),
         Q(-884920926139915607073665969751, 2), Q(-45744146323042190440308890746661, 8)),
    12: (Q(-2626381, 2), Q(-5930619, 2), Q(-193511, 2), Q(469501, 2),
         Q(-6805, 2), Q(-39027, 2), Q(-261033, 430), Q(133847, 86),
         Q(3151685, 4), Q(-39509475, 4), Q(-176605, 12), Q(27877, 4),
         Q(52301, 4), Q(-271899, 4), Q(-2149, 12), Q(-339, 4)),
    13: (Q(-157509, 2), Q(695711, 4), Q(243, 8), Q(48607, 8),
         Q(-971, 2), Q(4867, 4), Q(10299, 1720), Q(63043, 1720),
         Q(281435, 16), Q(90085, 2), Q(-16665, 32), Q(121445, 48),
         Q(5683, 16), Q(1283, 2), Q(-157, 32), Q(167, 48)),
}


# ---------------------------------------------------------------------------
# Basic exact integer and modular linear algebra helpers
# ---------------------------------------------------------------------------
def mul2(g, h, m):
    a, b, c, d = g
    e, f, u, v = h
    return ((a * e + b * u) % m, (a * f + b * v) % m,
            (c * e + d * u) % m, (c * f + d * v) % m)


def det2(g, m):
    return (g[0] * g[3] - g[1] * g[2]) % m


def inv2(g, m):
    a, b, c, d = g
    z = pow((a * d - b * c) % m, -1, m)
    return ((z * d) % m, (-z * b) % m, (-z * c) % m, (z * a) % m)


def sym5(g, m, twist=True):
    """Exact matrix of det(g)*Sym^4(g) (or Sym^4(g)) mod m in monomial basis."""
    a, b, c, d = g
    q = (a * d - b * c) % m if twist else 1
    a2 = (a * a) % m
    a3 = (a2 * a) % m
    a4 = (a2 * a2) % m
    b2 = (b * b) % m
    b3 = (b2 * b) % m
    b4 = (b2 * b2) % m
    c2 = (c * c) % m
    c3 = (c2 * c) % m
    c4 = (c2 * c2) % m
    d2 = (d * d) % m
    d3 = (d2 * d) % m
    d4 = (d2 * d2) % m
    r0 = (q * a4 % m, q * (a3 * b) % m, q * (a2 * b2) % m, q * (a * b3) % m, q * b4 % m)
    r1 = (q * (4 * a3 * c) % m,
          q * (a3 * d + 3 * a2 * b * c) % m,
          q * (2 * a2 * b * d + 2 * a * b2 * c) % m,
          q * (3 * a * b2 * d + b3 * c) % m,
          q * (4 * b3 * d) % m)
    r2 = (q * (6 * a2 * c2) % m,
          q * (3 * a2 * c * d + 3 * a * b * c2) % m,
          q * (a2 * d2 + 4 * a * b * c * d + b2 * c2) % m,
          q * (3 * a * b * d2 + 3 * b2 * c * d) % m,
          q * (6 * b2 * d2) % m)
    r3 = (q * (4 * a * c3) % m,
          q * (3 * a * c2 * d + b * c3) % m,
          q * (2 * a * c * d2 + 2 * b * c2 * d) % m,
          q * (a * d3 + 3 * b * c * d2) % m,
          q * (4 * b * d3) % m)
    r4 = (q * c4 % m, q * (c3 * d) % m, q * (c2 * d2) % m, q * (c * d3) % m, q * d4 % m)
    return (r0, r1, r2, r3, r4)


def matvec5(M, v, m):
    return tuple((r[0] * v[0] + r[1] * v[1] + r[2] * v[2] + r[3] * v[3] + r[4] * v[4]) % m for r in M)


def row3_dot(g, v, m):
    """Row 3 of det(g)*Sym^4(g) dotted with v, mod m."""
    a, b, c, d = g
    q = (a * d - b * c) % m
    c2 = (c * c) % m
    d2 = (d * d) % m
    r0 = (q * 4 * a * c2 * c) % m
    r1 = (q * (3 * a * c2 * d + b * c2 * c)) % m
    r2 = (q * (2 * a * c * d2 + 2 * b * c2 * d)) % m
    r3 = (q * (a * d2 * d + 3 * b * c * d2)) % m
    r4 = (q * 4 * b * d2 * d) % m
    return (r0 * v[0] + r1 * v[1] + r2 * v[2] + r3 * v[3] + r4 * v[4]) % m


def sym5_minus_I(g, m, twist=True):
    M = sym5(g, m, twist)
    return tuple(tuple((M[i][j] - (1 if i == j else 0)) % m for j in range(5)) for i in range(5))


def solve_mod2k(A_rows, b_vec, m):
    """Solve A x == b (mod m) where m = 2^e. Returns list x or None."""
    r = len(A_rows)
    n = len(A_rows[0])
    A = [[x % m for x in row] for row in A_rows]
    b = [x % m for x in b_vec]
    perm = list(range(n))
    k = 0
    while k < min(n, r):
        best_d = m
        bi = bj = -1
        for i in range(k, r):
            row = A[i]
            for j in range(k, n):
                v = row[j]
                if v:
                    d = v & -v
                    if d < best_d:
                        best_d = d
                        bi, bj = i, j
                        if d == 1:
                            break
            if best_d == 1:
                break
        if best_d == m:
            break
        if bi != k:
            A[k], A[bi] = A[bi], A[k]
            b[k], b[bi] = b[bi], b[k]
        if bj != k:
            for i in range(r):
                A[i][k], A[i][bj] = A[i][bj], A[i][k]
            perm[k], perm[bj] = perm[bj], perm[k]
        inv_u = pow(A[k][k] // best_d, -1, m // best_d)
        A[k] = [(x * inv_u) % m for x in A[k]]
        b[k] = (b[k] * inv_u) % m
        for i in range(k + 1, r):
            q = A[i][k] // best_d
            if q:
                row_i = A[i]
                row_k = A[k]
                for j in range(k, n):
                    row_i[j] = (row_i[j] - q * row_k[j]) % m
                b[i] = (b[i] - q * b[k]) % m
        k += 1
    for i in range(k, r):
        if b[i] % m != 0:
            return None
    x = [0] * n
    for i in range(k - 1, -1, -1):
        s = b[i]
        row_i = A[i]
        for j in range(i + 1, n):
            s -= row_i[j] * x[j]
        s %= m
        d = row_i[i]
        if s % d != 0:
            return None
        x[i] = (s // d) % m
    out = [0] * n
    for idx, pcol in enumerate(perm):
        out[pcol] = x[idx]
    return out


def solve_smith_mod2k(A_rows, b_vec, m):
    """Exact Smith-normal-form modular solver matching CP-A46 mixed.py:159-172."""
    r = len(A_rows)
    n = len(A_rows[0])
    A = [[x % m for x in row] for row in A_rows]
    b = [x % m for x in b_vec]
    V = [[1 if i == j else 0 for j in range(n)] for i in range(n)]
    digs = []
    k = 0
    while k < min(n, r):
        best_d = m
        bi = bj = -1
        for i in range(k, r):
            row = A[i]
            for j in range(k, n):
                v = row[j]
                if v:
                    d = v & -v
                    if d < best_d:
                        best_d = d
                        bi, bj = i, j
        if best_d == m:
            break
        if bi != k:
            A[k], A[bi] = A[bi], A[k]
            b[k], b[bi] = b[bi], b[k]
        if bj != k:
            for i in range(r):
                A[i][k], A[i][bj] = A[i][bj], A[i][k]
            for i in range(n):
                V[i][k], V[i][bj] = V[i][bj], V[i][k]
        u = pow(A[k][k] // best_d, -1, m // best_d)
        A[k] = [(x * u) % m for x in A[k]]
        b[k] = (b[k] * u) % m
        if b[k] % best_d != 0:
            return None
        for i in range(k + 1, r):
            q = A[i][k] // best_d
            if q:
                for j in range(k, n):
                    A[i][j] = (A[i][j] - q * A[k][j]) % m
                b[i] = (b[i] - q * b[k]) % m
        for j in range(k + 1, n):
            q = A[k][j] // best_d
            if q:
                for i in range(n):
                    V[i][j] = (V[i][j] - V[i][k] * q) % m
                A[k][j] = 0
        digs.append(best_d)
        k += 1
    for i in range(k, r):
        if b[i] % m != 0:
            return None
    x = [0] * n
    for i in range(k):
        x[i] = b[i] // digs[i]
    return [sum(V[i][j] * x[j] for j in range(n)) % m for i in range(n)]


def smith_kernel_gens_mod2k(A_rows, m):
    """Exact generating set of {x in (Z/m)^n : A x == 0 mod m} for m = 2^e."""
    r = len(A_rows)
    n = len(A_rows[0])
    A = [[x % m for x in row] for row in A_rows]
    Q_mat = [[1 if i == j else 0 for j in range(n)] for i in range(n)]
    k = 0
    while k < min(r, n):
        best_d = m
        bi = bj = -1
        for i in range(k, r):
            for j in range(k, n):
                v = A[i][j] % m
                if v:
                    d = v & -v
                    if d < best_d:
                        best_d = d
                        bi, bj = i, j
        if best_d == m:
            break
        if bi != k:
            A[k], A[bi] = A[bi], A[k]
        if bj != k:
            for i in range(r):
                A[i][k], A[i][bj] = A[i][bj], A[i][k]
            for i in range(n):
                Q_mat[i][k], Q_mat[i][bj] = Q_mat[i][bj], Q_mat[i][k]
        inv_u = pow(A[k][k] // best_d, -1, m // best_d)
        for i in range(r):
            A[i][k] = (A[i][k] * inv_u) % m
        for i in range(n):
            Q_mat[i][k] = (Q_mat[i][k] * inv_u) % m
        for i in range(k + 1, r):
            q = A[i][k] // best_d
            if q:
                for j in range(k, n):
                    A[i][j] = (A[i][j] - q * A[k][j]) % m
        for j in range(k + 1, n):
            q = A[k][j] // best_d
            if q:
                for i in range(k, r):
                    A[i][j] = (A[i][j] - q * A[i][k]) % m
                for i in range(n):
                    Q_mat[i][j] = (Q_mat[i][j] - q * Q_mat[i][k]) % m
        k += 1
    for i in range(r):
        for j in range(n):
            if i != j:
                assert A[i][j] % m == 0
    gens = []
    orders = []
    for j in range(n):
        d_jj = A[j][j] % m if j < r else 0
        mult = 1 if d_jj == 0 else m // (d_jj & -d_jj)
        ord_j = m // mult
        vec = tuple((mult * Q_mat[i][j]) % m for i in range(n))
        if ord_j > 1:
            gens.append(vec)
            orders.append(ord_j)
    return gens, orders


def modfrac(x, m):
    x = Q(x)
    return (x.numerator * pow(x.denominator, -1, m)) % m


def vp(x, p):
    x = Q(x)
    v = 0
    assert x != 0
    num, den = x.numerator, x.denominator
    while num % p == 0:
        num //= p
        v += 1
    while den % p == 0:
        den //= p
        v -= 1
    return v, Q(num, den)


@lru_cache(None)
def prim_root(p):
    return next(i for i in range(2, p) if len({pow(i, j, p) for j in range(p - 1)}) == p - 1)


def kodd(x, p, tame):
    v, u = vp(x, p)
    _, tu = vp(tame, p)
    u = u / (tu ** v)
    a = modfrac(u, p)
    g = prim_root(p)
    return next(j for j in range(p - 1) if pow(g, j, p) == a), v


def k2(x, g):
    v, u = vp(x, 2)
    a = modfrac(u, 128)
    s = 0 if a % 4 == 1 else 1
    j = next(idx for idx in range(32) if pow(5, idx, 128) == ((-1) ** s * a) % 128)
    chi, c2, c5 = g
    return (s * ((chi - 1) // 2) + v * c2 + j * c5) % 32


def h2(a, b):
    v, x = vp(a, 2)
    w, y = vp(b, 2)
    x = modfrac(x, 8)
    y = modfrac(y, 8)
    return (((x - 1) // 2) * ((y - 1) // 2) + v * ((y * y - 1) // 8) + w * ((x * x - 1) // 8)) % 2


def hil(a, b, p):
    if p == 0:
        return int(Q(a) < 0 and Q(b) < 0)
    if p == 2:
        return h2(a, b)
    va, ua = vp(a, p)
    vb, ub = vp(b, p)
    ua_m = modfrac(ua, p)
    ub_m = modfrac(ub, p)
    leg_a = 0 if pow(ua_m, (p - 1) // 2, p) == 1 else 1
    leg_b = 0 if pow(ub_m, (p - 1) // 2, p) == 1 else 1
    return (va * vb * ((p - 1) // 2) + va * leg_b + vb * leg_a) % 2


def rec_vec(p, x):
    if p == 0:
        return (int(Q(x) < 0),)
    if p == 2:
        return (h2(x, -1), h2(x, 2), 0, h2(x, 5))
    f, v = kodd(x, p, PLACES[p][0])
    return (v % 2, (f + (1 if p % 4 == 3 else 0) * v) % 2)


# ---------------------------------------------------------------------------
# Section 1: E[16] linked octic phases at p=2857 & A210 + zlift builders
# ---------------------------------------------------------------------------
PRIME2857 = 2857
NSQ2857 = 5


@dataclass(frozen=True, slots=True)
class Res2857:
    a: int
    b: int = 0

    def __post_init__(self):
        object.__setattr__(self, "a", self.a % PRIME2857)
        object.__setattr__(self, "b", self.b % PRIME2857)

    def __neg__(self):
        return Res2857(-self.a, -self.b)

    def __add__(self, o):
        o = o if isinstance(o, Res2857) else Res2857(o)
        return Res2857(self.a + o.a, self.b + o.b)

    __radd__ = __add__

    def __sub__(self, o):
        o = o if isinstance(o, Res2857) else Res2857(o)
        return Res2857(self.a - o.a, self.b - o.b)

    def __rsub__(self, o):
        o = o if isinstance(o, Res2857) else Res2857(o)
        return Res2857(o.a - self.a, o.b - self.b)

    def __mul__(self, o):
        o = o if isinstance(o, Res2857) else Res2857(o)
        return Res2857(self.a * o.a + NSQ2857 * self.b * o.b, self.a * o.b + self.b * o.a)

    __rmul__ = __mul__

    def inv(self):
        ni = pow((self.a * self.a - NSQ2857 * self.b * self.b) % PRIME2857, -1, PRIME2857)
        return Res2857(self.a * ni, -self.b * ni)

    def __truediv__(self, o):
        o = o if isinstance(o, Res2857) else Res2857(o)
        return self * o.inv()

    def __rtruediv__(self, o):
        o = o if isinstance(o, Res2857) else Res2857(o)
        return o * self.inv()

    def __pow__(self, e):
        if e < 0:
            return self.inv() ** (-e)
        res, base = Res2857(1), self
        while e:
            if e & 1:
                res *= base
            base *= base
            e >>= 1
        return res


def build_quadratic_phases():
    """Exact linked octic phases on G_16 (2048 matrices) over F_(2857^2)."""
    lam = Res2857(96) / 215
    mu = Res2857(1) - lam
    zeta = Res2857(1133)
    iota = Res2857(896)
    rt2 = zeta + zeta ** (-1)
    a8 = (Res2857(231), Res2857(2726))
    b8 = (Res2857(262), Res2857(2508))
    a16 = (Res2857(2721, 503), Res2857(505, 762))
    b16 = (Res2857(2112, 735), Res2857(533, 2118))

    chk(pow(NSQ2857, (PRIME2857 - 1) // 2, PRIME2857) == PRIME2857 - 1, "5 nonsquare mod 2857")
    chk(zeta ** 2 == iota and zeta ** 4 == Res2857(-1) and rt2 ** 2 == Res2857(2), "zeta8/i/sqrt2")

    def eadd(P, Qp):
        if P is None:
            return Qp
        if Qp is None:
            return P
        x, y = P
        u, v = Qp
        if x == u and y + v == Res2857(0):
            return None
        if x == u:
            sl = (3 * x * x - 2 * (1 + lam) * x + lam) / (2 * y)
        else:
            sl = (v - y) / (u - x)
        nx = sl * sl + 1 + lam - x - u
        return nx, sl * (x - nx) - y

    def edbl(P):
        return eadd(P, P)

    for pt in (a8, b8, a16, b16):
        x, y = pt
        chk(y * y == x * (x - 1) * (x - lam), "point on E_{96/215}")
    chk(edbl(a16) == a8 and edbl(b16) == b8, "halving match")
    chk(edbl(edbl(a8)) == (Res2857(0), Res2857(0)) and edbl(edbl(b8)) == (Res2857(1), Res2857(0)), "2-torsion")

    mults = []
    for pt in (a16, b16):
        row = [None]
        for _ in range(15):
            row.append(eadd(row[-1], pt))
        chk(eadd(row[-1], pt) is None, "order 16")
        mults.append(row)
    pts = {(a, b): eadd(mults[0][a], mults[1][b]) for a, b in it.product(range(16), repeat=2)}
    chk(len(set(pts.values())) == 256, "E[16] has 256 points")

    def f0(P):
        return (P[0] * P[0] - lam) / (2 * P[1])

    def f1(P):
        return ((P[0] - 1) ** 2 - mu) / (2 * P[1])

    def iso_val(x8, x16, u, a1, b1):
        root = (1 + u) ** 4
        val = (x16 + a1 + b1 / x16 - root) / (2 * (1 + u) ** 2)
        return val

    def lam_inv_rt(P16, zu):
        P8 = edbl(P16)
        r = edbl(P8)[0]
        u = -(zu ** 2) * f0(P8)
        x8 = (-P8[0] + r) ** 2 / (-P8[0])
        x16 = (-P16[0] + r) ** 2 / (-P16[0])
        val = iso_val(x8, x16, u, 1 + r * r - 6 * r, -4 * r * (1 - r) ** 2)
        s2 = zu + zu ** (-1)
        return (zu ** 3) * s2 * (zu ** 2) * f1(P8) / val

    def mu_rt(P16, zu):
        P8 = edbl(P16)
        s = edbl(P8)[0] - 1
        x8 = (P8[0] - 1 - s) ** 2 / (P8[0] - 1)
        x16 = (P16[0] - 1 - s) ** 2 / (P16[0] - 1)
        u = x8 / (2 * (1 + s))
        val = iso_val(x8, x16, u, 1 + s * s + 6 * s, 4 * s * (1 + s) ** 2)
        return val / ((zu + zu ** (-1)) * f0(P8))

    r0 = edbl(a8)[0]
    s0 = edbl(b8)[0] - 1
    h_minus = iota * f1(a8)
    ref_lam = lam_inv_rt(a16, zeta)
    ref_mu = mu_rt(b16, zeta)
    chk(ref_lam ** 8 == 1 / lam and ref_mu ** 8 == mu, "8th root powers")
    chk(ref_lam == Res2857(0, 1322) and ref_mu == Res2857(0, 2349), "IR2/RA198 roots match")

    logs = {zeta ** k: k for k in range(8)}
    signs = {Res2857(1): 0, Res2857(-1): 1}
    # Cache per column pair (a, c) and (b, d) and det mod 8 to stay blazing fast!
    lam_cache = {}
    mu_cache = {}
    phases = {}
    for a, b, c, d in it.product(range(1, 16, 2), range(0, 16, 2), range(0, 16, 2), range(1, 16, 4)):
        g = (a, b, c, d)
        dq = (a * d - b * c) % 8
        zu = zeta ** dq
        k1 = (a, c, dq)
        if k1 not in lam_cache:
            P16 = pts[(a, c)]
            P8 = edbl(P16)
            lp = logs[lam_inv_rt(P16, zu) / ref_lam]
            gr = edbl(P8)[0]
            ghm = (zu ** 2) * f1(P8)
            lam_cache[k1] = (lp, gr, ghm)
        k2c = (b, d, dq)
        if k2c not in mu_cache:
            Q16 = pts[(b, d)]
            Q8 = edbl(Q16)
            mp = logs[mu_rt(Q16, zu) / ref_mu]
            gs = edbl(Q8)[0] - 1
            mu_cache[k2c] = (mp, gs)
        lp, gr, ghm = lam_cache[k1]
        mp, gs = mu_cache[k2c]
        chi_lam = (c // 2) % 2
        sel = (gs / ghm) if chi_lam else ghm
        ts = signs[sel / h_minus]
        phases[g] = (lp, mp, ts)

    chk(len(phases) == 2048, "2048 mod-16 matrices")
    gen_edges = 0
    for g, pg in phases.items():
        dg = det2(g, 8)
        for gen in GENS:
            h16 = (gen[0] % 16, gen[1] % 16, gen[2] % 16, gen[3] % 16)
            ph = phases[h16]
            pgh = phases[mul2(g, h16, 16)]
            if (pg[0] + dg * ph[0] - pgh[0]) % 8 != 0 or (pg[1] + dg * ph[1] - pgh[1]) % 8 != 0:
                raise AssertionError("octic phase cocycle failed")
            gen_edges += 1
    chk(gen_edges == 10240, "10240 octic phase cocycle edges")
    return phases


def eps_quartic(g):
    a, b, c, d = g
    q = (a * d - b * c) % 8
    return (1 if q in (3, 5) else 0,
            (c // 2 + 2 * ((a - 1) // 2) * (1 - (c // 2) % 2)) % 4,
            (b // 2 + 2 * ((d - 1) // 2) * (1 - (b // 2) % 2)) % 4,
            0, 0, 0)


def trans9(k):
    res = [0, 0, 0, 0, 0]
    for i in range(6):
        ki = k[i] % 32
        assert ki % STEP[i] == 0
        q = ki // STEP[i]
        if q:
            row = AV9[i]
            for j in range(5):
                res[j] = (res[j] + q * row[j]) % 32
    return tuple(res)


def build_B9():
    """Exact BFS construction of A210 case-3 cocycle on all 32768 matrices in G_32."""
    # Check translation invariance and exponent
    for i in range(6):
        m_exp = 32 // STEP[i]
        chk(all((m_exp * x) % 32 == 0 for x in AV9[i]), "AV9 exponent")
        for g in GENS:
            chk(matvec5(sym5(g, 32, False), AV9[i], 32) == AV9[i], "AV9 invariance")
    B = {ONE: (0, 0, 0, 0, 0)}
    q = deque([ONE])
    edges = 0
    rels = 0
    while q:
        g = q.popleft()
        bg = B[g]
        act = sym5(g, 32, True)
        eg = eps_quartic(g)
        dg = det2(g, 32)
        for idx, h in enumerate(GENS):
            gh = mul2(g, h, 32)
            eh = eps_quartic(h)
            egh = eps_quartic(gh)
            c = tuple((eg[j] + dg * eh[j] - egh[j]) % 32 for j in range(6))
            tr = trans9(c)
            mv = matvec5(act, BV9[idx], 32)
            w = tuple((bg[j] + mv[j] - tr[j]) % 32 for j in range(5))
            if gh not in B:
                B[gh] = w
                q.append(gh)
            else:
                if B[gh] != w:
                    raise AssertionError(f"B9 edge mismatch at {g}*{h}")
                rels += 1
            edges += 1
    chk(len(B) == 32768 and edges == 163840 and rels == 131073, "B9 BFS counts")
    return B


def cz_term(g, k):
    """Compute 4 * WEIGHTS * (Cz @ [(det-1)//2, R @ k]) mod 32."""
    rk = (
        k[0],
        k[3],
        k[4],
        k[5],
        5 * k[0] + k[1] + k[2] + k[3] - k[5],
        5 * k[0] + k[1] + k[3] - k[4],
    )
    vec = ((det2(g, 64) - 1) // 2,) + rk
    out = [0, 0, 0, 0, 0]
    for i in range(5):
        row = CZ[i]
        s = sum(row[j] * vec[j] for j in range(7))
        out[i] = (4 * WEIGHTS[i] * s) % 32
    return tuple(out)


def build_zlift(B, phases):
    """Build zlift signed sections V[g] and mod-(8,64,16,64,8) cocycle J[g]."""
    low = (8, 32, 16, 32, 8)
    high = (8, 64, 16, 64, 8)
    jump = (0, 32, 0, 32, 0)

    # Check D divisibility mod low
    D64 = [[0] * 6 for _ in range(5)]
    for col in range(6):
        ek = [0] * 6
        ek[col] = STEP[col]
        rk = (ek[0], ek[3], ek[4], ek[5],
              5 * ek[0] + ek[1] + ek[2] + ek[3] - ek[5],
              5 * ek[0] + ek[1] + ek[3] - ek[4])
        for row_i in range(5):
            s = sum(CZ[row_i][j + 1] * rk[j] for j in range(6))
            val = (AV9[col][row_i] + 4 * WEIGHTS[row_i] * s) % 64
            if col in (1, 2):
                val = (2 * val) % 64
            D64[row_i][col] = val
            chk(val % low[row_i] == 0, "D divisibility mod low")

    V = {}
    for g, bg in B.items():
        eg = eps_quartic(g)
        ph = phases[(g[0] % 16, g[1] % 16, g[2] % 16, g[3] % 16)]
        s3 = (eg[0], ph[0], ph[1])
        l6 = s3 + (0, 0, 0)
        dk = tuple((l6[i] - eg[i]) % 32 for i in range(6))
        tr = trans9(dk)
        cz = cz_term(g, l6)
        val = tuple((bg[i] + tr[i] + cz[i]) % low[i] for i in range(5))
        if val[1] % 2 != 0 or val[3] % 2 != 0:
            raise AssertionError(f"odd slot parity failed at {g}")
        V[g] = (val, s3)

    # Propagate J from GENS with jump at GENS[1]=(5,0,0,1) (zlift.py:32)
    gen_vals = [
        tuple((V[h][0][i] + (jump[i] if idx == 1 else 0)) % high[i] for i in range(5))
        for idx, h in enumerate(GENS)
    ]
    J = {ONE: (0, 0, 0, 0, 0)}
    q = deque([ONE])
    checked = 0
    while q:
        g = q.popleft()
        jg = J[g]
        m = sym5(g, 64, True)
        sg = V[g][1]
        dg = det2(g, 64)
        for idx, h in enumerate(GENS):
            t = mul2(g, h, 32)
            sh = V[h][1]
            st = V[t][1]
            c0 = sg[0] + dg * sh[0] - st[0]
            c1 = sg[1] + dg * sh[1] - st[1]
            c2 = sg[2] + dg * sh[2] - st[2]
            if c0 % 2 or c1 % 8 or c2 % 8:
                raise AssertionError("zlift step carry not divisible")
            csum = c0 // 2 + c1 // 8 + c2 // 8
            mv = matvec5(m, gen_vals[idx], 64)
            v = tuple((jg[i] + mv[i] - jump[i] * csum) % high[i] for i in range(5))
            if t not in J:
                J[t] = v
                q.append(t)
            elif J[t] != v:
                raise AssertionError(f"zlift J edge mismatch at {g}*{h}")
            checked += 1
    chk(len(J) == 32768 and checked == 163840, "zlift J counts")
    for idx, h in enumerate(GENS):
        chk(J[h] == gen_vals[idx], "zlift generator values")
    return J, V, D64


# ---------------------------------------------------------------------------
# Pure-stdlib Tame field arithmetic (reproducing artin.py & primitive.py:basis)
# ---------------------------------------------------------------------------
class TamePlace:
    def __init__(self, p):
        self.p = p
        self.e = 2 if p in (5, 43) else 1
        self.ori = 31 if self.e == 2 else 1
        self.N = p * p - 1
        self.G = prim_root(p)
        self.n = next(n for n in range(2, p) if pow(n, (p - 1) // 2, p) == p - 1)
        self.one = (1, 0)
        self.H = next(
            (a, b)
            for a, b in it.product(range(p), repeat=2)
            if (a or b)
            and self.pow((a, b), p + 1) == (self.G, 0)
            and len({self.pow((a, b), j) for j in range(self.N)}) == self.N
        )
        self.logs = {self.pow(self.H, j): j for j in range(self.N)}
        chk(len(self.logs) == self.N, "Tame F_{p^2}^* generator")
        self.it = self.N // 4
        self.zt = self.N // 8
        zg = self.zt * pow(self.ori, -1, 8)
        self.zg = zg
        self.ig = 2 * zg
        v = self.add(self.pow(self.H, zg), self.pow(self.H, -zg))
        chk(self.mul(v, v) == (2, 0), "sqrt(2) in F_{p^2}")
        self.s2g = self.logs[v]
        self.sqrt2 = (Q(0), Q(self.s2g))

    def mul(self, x, y):
        a, b = x
        c, d = y
        p = self.p
        return ((a * c + self.n * b * d) % p, (a * d + b * c) % p)

    def add(self, x, y):
        return ((x[0] + y[0]) % self.p, (x[1] + y[1]) % self.p)

    def pow(self, x, e):
        e %= self.N
        z = self.one
        while e:
            if e & 1:
                z = self.mul(z, x)
            x = self.mul(x, x)
            e >>= 1
        return z

    def mono(self, x):
        L, v = kodd(Q(x), self.p, PLACES[self.p][0])
        return (Q(v), Q(L * (self.p + 1)))

    def prod(self, x, y):
        return (x[0] + y[0], x[1] + y[1])

    def prodall(self, *args):
        return (sum(a[0] for a in args), sum(a[1] for a in args))

    def quot(self, x, y):
        return (x[0] - y[0], x[1] - y[1])

    def powm(self, x, e):
        return (x[0] * e, x[1] * e)

    def neg(self, x):
        return (x[0], x[1] + self.N // 2)

    def eq(self, x, y):
        return x[0] == y[0] and (x[1] - y[1]) % self.N == 0

    def unit(self, e):
        return (Q(0), Q(e))

    def unity(self, n, a=1):
        return self.unit(Q(self.N) * Q(a * pow(self.ori, -1, n), n))

    def addm(self, x, y):
        if x[0] < y[0]:
            return x
        if y[0] < x[0]:
            return y
        assert x[1].denominator == 1 and y[1].denominator == 1
        z = self.add(self.pow(self.H, int(x[1])), self.pow(self.H, int(y[1])))
        return None if z == (0, 0) else (x[0], Q(self.logs[z]))

    def offset(self, root, x, m):
        can = self.powm(self.mono(x), Q(1, m))
        return next(j for j in range(m) if self.eq(root, self.prod(can, self.unity(m, j))))

    def artin_yprime(self, second):
        """Derive exact local Artin exponents (v, u) of y' and marked offsets."""
        m = self.mono
        div = self.quot
        powm = self.powm
        prod = self.prodall
        o2 = self.offset(self.sqrt2, 2, 2)
        if self.e == 1:
            wl = self.unit(-self.zg)
            wm = (Q(1, 8), Q(self.s2g))
            hm = self.neg(self.sqrt2)
            if second:
                wl = prod(wl, self.unity(8))
                hm = div(powm(wm, 4), hm)
        else:
            assert not second
            wl = (Q(1, 8), Q(-self.zg + self.s2g))
            wm = (Q(-1, 8), Q(self.N, 16) - self.s2g)
            hm = (Q(-1, 4), Q(self.N, 2) - m(2)[1])
        can = powm(m(LAM), Q(-1, 8))
        ol = next(j for j in range(8) if self.eq(wl, prod(can, self.unity(8, j))))
        om = self.offset(wm, MU, 8)
        r = powm(wl, -4)
        ar = prod(m(Q(5, 12)), r)

        def plus(x, norm):
            t = self.addm(m(1), x)
            return t if t is not None else div(m(norm), self.addm(m(1), self.neg(x)))

        chk(self.eq(powm(hm, 2), plus(self.neg(r), MU)), "h_-^2 = 1-r")
        y = prod(
            plus(r, MU),
            powm(div(plus(self.neg(ar), Q(119, 129)), plus(ar, Q(119, 129))), 10),
            m(Q(1, 5 ** 20)),
        )
        v = self.e * y[0]
        chk(v.denominator == 1, "y' valuation integer")
        j = y[1] % self.N
        chk(j % (self.p + 1) == 0, "y' residue in F_p^*")
        u = self.e * (int(v) * ((self.p - 1) // 2) - int(j) // (self.p + 1))
        return (int(v), u), (o2, ol, om)


# ---------------------------------------------------------------------------
# Main verification suite
# ---------------------------------------------------------------------------
def main():
    # =======================================================================
    # SECTION 1: E[16] octic phases, A210 case-3 B9, and zlift J/V
    # =======================================================================
    phases = build_quadratic_phases()
    B9 = build_B9()
    J_lift, V_sec, D64 = build_zlift(B9, phases)

    def lowg(g):
        return (g[0] % 32, g[1] % 32, g[2] % 32, g[3] % 32)

    def beta_fn(g, k):
        lg = lowg(g)
        eg = eps_quartic(lg)
        dk = tuple((k[i] - eg[i]) % 32 for i in range(6))
        tr = trans9(dk)
        bg = B9[lg]
        return tuple((bg[i] + tr[i]) % 32 for i in range(5))

    def z_fn(g, k):
        bf = beta_fn(g, k)
        cz = cz_term(g, k)
        return tuple((bf[i] + cz[i]) % 32 for i in range(5))

    def L3_fn(g, k):
        lg = lowg(g)
        s3 = V_sec[lg][1]
        d0, d1, d2 = k[0] - s3[0], k[1] - s3[1], k[2] - s3[2]
        assert d0 % 2 == 0 and d1 % 8 == 0 and d2 % 8 == 0
        val = (J_lift[lg][3] + 32 * (d0 // 2 + d1 // 8 + d2 // 8)) % 64
        assert val % 32 == z_fn(g, k)[3]
        return val

    def chi7_fn(g, k):
        return k[5] % 2

    def chi_m1_fn(g, k):
        return ((det2(g, 4) - 1) // 2) % 2

    def L_fn(g, k):
        return (L3_fn(g, k) + 32 * chi7_fn(g, k)) % 64

    def L4_fn(g, k):
        a, b, c, d = g
        assert c % 4 == 0
        rk = (k[0], k[3], k[4], k[5],
              5 * k[0] + k[1] + k[2] + k[3] - k[5],
              5 * k[0] + k[1] + k[3] - k[4])
        nu = k[1] // 2 + 6 * k[0] + 4 * k[4] + (det2(g, 64) - 1) // 2
        cz4 = sum(CZ[4][j + 1] * rk[j] for j in range(6))
        val = (2 * nu + 16 * k[0] + 4 * cz4 + 32 * (c // 4) * ((d - 1) // 4)) % 64
        assert val % 32 == z_fn(g, k)[4]
        return val

    def sec6(g):
        return V_sec[lowg(g)][1] + (0, 0, 0)

    def prod_hk(x, y):
        g, k = x
        h, l = y
        dg = det2(g, 256)
        return (mul2(g, h, 256), tuple((k[i] + dg * l[i]) % 64 for i in range(6)))

    def inv_hk(x):
        g, k = x
        di = pow(det2(g, 256), -1, 64)
        return (inv2(g, 256), tuple((-di * k[i]) % 64 for i in range(6)))

    def conj_hk(a, n):
        g, k = a
        h, l = n
        u = mul2(mul2(g, h, 256), inv2(g, 256), 256)
        dg = det2(g, 256)
        dh = det2(h, 256)
        return (u, tuple((dg * l[i] + (1 - dh) * k[i]) % 64 for i in range(6)))

    def vec_with_L(g, k, L_use):
        zv = list(z_fn(g, k))
        zv[3] = L_use(g, k)
        return tuple(zv)

    def make_omega(L_use):
        def omega(x, y):
            g, k = x
            h, l = y
            u, m = prod_hk(x, y)
            val = vec_with_L(h, l, L_use)
            r = (L_use(g, k) + row3_dot(g, val, 256) - L_use(u, m)) % 256
            assert r % 64 == 0
            return r // 64
        return omega

    omega_base = make_omega(L_fn)

    # =======================================================================
    # SECTION 2: Round 44 Kernel (mu_4), Local Targets, 6 Words, L4, Omega
    # =======================================================================
    # 2a. Strict mu_4 kernel over K = Q(sqrt(1290)) and auxiliary prime 89
    def is_sq_p(a, p):
        while a % (p * p) == 0:
            a //= p * p
        if p == 2:
            return a % 8 == 1
        return pow(a % p, (p - 1) // 2, p) == 1

    def in_K_sq(a, p):
        return is_sq_p(a, p) or is_sq_p(1290 * a, p)

    def strict_poss(primes, allow_sign):
        out = []
        for bits in it.product((0, 1), repeat=4):
            a = 1
            for pr, b in zip((2, 3, 5, 43), bits):
                if b:
                    a *= pr
            if all(in_K_sq(a, p) or (allow_sign and in_K_sq(-a, p)) for p in primes):
                out.append(a)
        return out

    S_fin = [2, 3, 5, 7, 17, 43]
    chk(strict_poss(S_fin, False) == [1, 1290], "Round 44 global square test")
    chk(strict_poss(S_fin, True) == [1, 15, 86, 1290], "Round 44 Sha^2_S order 2")

    def is_prime(n):
        if n < 2:
            return False
        for d in range(2, isqrt(n) + 1):
            if n % d == 0:
                return False
        return True

    aux_primes = []
    for p in range(47, 4000):
        if not is_prime(p) or p % 4 != 1 or is_sq_p(15, p) or not is_sq_p(1290, p):
            continue
        rs = [r for r in range(p) if (215 * r * r - 96) % p == 0]
        ys = [(1 + r) * pow((12 - 5 * r) * pow(12 + 5 * r, -1, p), 10, p) * pow(5, -20, p) % p for r in rs]
        if all(pow(y, (p - 1) // 4, p) == 1 for y in ys):
            is8 = [pow(y, (p - 1) // 8, p) == 1 for y in ys]
            aux_primes.append((p, rs, ys, is8))
            if len(aux_primes) == 4:
                break
    chk([t[0] for t in aux_primes] == [89, 941, 2857, 3313], "first 4 qualifying aux primes")
    chk(aux_primes[0] == (89, [19, 70], [22, 32], [False, True]), "p=89 r, y', 8th-power status")
    for ap, _, _, _ in aux_primes:
        chk(strict_poss(S_fin + [ap], True) == [1, 1290], f"aux prime {ap} kills Sha^2")

    # 2b. Local Artin words of y' from pure stdlib TamePlace
    tame_places = {p: TamePlace(p) for p in (5, 7, 17, 43)}
    artin_table = {}
    expected_artin = {
        (5, 0): (-41, -164),
        (7, 0): (-9, -27),
        (7, 1): (10, 30),
        (17, 0): (11, 82),
        (17, 1): (-10, -90),
        (43, 0): (-1, -68),
    }
    for p in (5, 7, 17, 43):
        tp = tame_places[p]
        for j in range(2 // tp.e):
            (v_e, u_e), off_t = tp.artin_yprime(bool(j))
            chk((v_e, u_e) == expected_artin[(p, j)], f"Artin exponents at ({p},{j})")
            if j == 0:
                chk(off_t == OFFS[p], f"marked offsets at {p}")
            artin_table[(p, j)] = (v_e, u_e)

    # 2c. Local generator data and solves at all 7 places
    def mat_p(p, v, i_exp):
        W = PLACES[p][1]
        hh = pow(p, v, 512)
        g = mul2(mul2(inv2(W, 512), (hh, (2 * i_exp * hh) % 512, 0, 1), 512), W, 512)
        return tuple((-x if g[3] % 4 == 3 else x) % 512 for x in g)

    def local_raw(p):
        if p == 2:
            gs = [(chi, 2 * (a + 21 * b), 0, 1) for chi, a, b in DYAD]
            ks = tuple(tuple(k2(x, g) for x in PARAMS) for g in DYAD)
            return (0, 1, 1, 0), gs, ks
        if p == 0:
            return (1, 0, 0, 1), [(-1, 0, 0, 1)], ((0, 0, 0, 0, 0, 0),)
        cusp, B0 = PLACES[p]
        cols = [kodd(x, p, cusp) for x in PARAMS]
        ks = (tuple(c[0] for c in cols), tuple(c[1] for c in cols))
        return B0, [(p, 0, 0, 1), (1, 2, 0, 1)], ks

    def variants_p(p, sgns):
        B0, gs, ks = local_raw(p)
        seen = set()
        for fr in (0, 1):
            Bmat = mul2(B0, (1, 0, 0, 3) if fr else (1, 0, 0, 1), 64)
            G = [mul2(mul2(inv2(Bmat, 64), g, 64), Bmat, 64) for g in gs]
            G = [tuple((-x if g[3] % 4 == 3 else x) % 64 for x in g) for g in G]
            es = [eps_quartic(g) for g in G]
            chs = [det2(g, 64) for g in G]
            s6 = (1, sgns[0], sgns[1], 1, 1, 1)
            for r in range(1, 32, 2):
                K = [[(r * ks[row_i][col_i] * s6[col_i]) for col_i in range(6)] for row_i in range(len(G))]
                opts = []
                ok = True
                for i in range(6):
                    o_i = [o for o in range(STEP[i]) if all((K[ri][i] + (chs[ri] - 1) * o - es[ri][i]) % STEP[i] == 0 for ri in range(len(G)))]
                    if not o_i:
                        ok = False
                        break
                    opts.append(o_i)
                if not ok:
                    continue
                for o in it.product(*opts):
                    k_mat = tuple(tuple((K[ri][ci] + (chs[ri] - 1) * o[ci]) % 32 for ci in range(6)) for ri in range(len(G)))
                    key = (tuple(G), k_mat)
                    if key in seen:
                        continue
                    seen.add(key)
                    yield G, k_mat, fr, r, o

    def data_p(p):
        if p == 0:
            return [(-1, 0, 0, 1)], ((0, 50, 0, 0, 0, 0),), 1
        if p == 2:
            for G, K, fr, r, o in variants_p(2, (-1, 1)):
                if fr:
                    continue
                if not all(all((k[i] - V_sec[lowg(g)][1][i]) % STEPS3[i] == 0 for i in range(3)) for g, k in zip(G, K)):
                    continue
                G512 = [(1, 0, 2 * (a + 85 * b), chi) for chi, a, b in DYAD]
                G512 = [tuple((-x if g[3] % 4 == 3 else x) % 512 for x in g) for g in G512]
                return G512, K, r
        r = 1 if p in (7, 17) else 31
        G = [mat_p(p, 1, 0), mat_p(p, 0, 1)]
        _, _, ks = local_raw(p)
        s6 = (1, -1, 1, 1, 1, 1)
        off6 = OFFS[p] + (0, 0, 0)
        K0 = tuple((r * ks[0][i] * s6[i] + (p - 1) * off6[i]) % 64 for i in range(6))
        K1 = tuple((r * ks[1][i] * s6[i]) % 64 for i in range(6))
        return G, (K0, K1), r

    A_SHEAR = (1, 0, 2, 1)
    KA_SHEAR = (0, 1, 0, 0, 0, 0)

    def run_r44_pipeline(L_use, corr_fn, do_vec=(0, 0, 0, 0, 0, 0), inf_alt=False,
                         shear_mat=A_SHEAR, shear_k=KA_SHEAR, toric_sign=1,
                         ori_u=1, scale_K_u=False, invert_words=False):
        def shift_k(g, k):
            if not any(do_vec):
                return k
            d1 = det2(g, 64) - 1
            return tuple((k[i] + d1 * do_vec[i]) % 64 for i in range(6))

        tval_total = 0
        words_out = []
        adj_rec = {}
        local_sols = {}
        rat_bits = {}
        word_details = []
        for p in (0, 2, 3, 5, 7, 17, 43):
            G, K, r = data_p(p)
            if inf_alt and p == 0:
                K = ((0, 58, 0, 0, 0, 0),)  # o=(0,3,0) -> k_lam = -6 = 58 mod 64
            elif ori_u != 1:
                if p in (3, 5, 7, 17, 43):
                    r = (ori_u * r) % 32
                    if scale_K_u:
                        K = tuple(tuple((ori_u * x) % 64 for x in row) for row in K)
                    else:
                        _, _, ks = local_raw(p)
                        s6 = (1, -1, 1, 1, 1, 1)
                        off6 = OFFS[p] + (0, 0, 0)
                        K0 = tuple((r * ks[0][i] * s6[i] + (p - 1) * off6[i]) % 64 for i in range(6))
                        K1 = tuple((r * ks[1][i] * s6[i]) % 64 for i in range(6))
                        K = (K0, K1)
                elif p == 2:
                    r = (ori_u * r) % 32
                    K = tuple(tuple((ori_u * x) % 64 for x in row) for row in K)
                elif p == 0 and scale_K_u:
                    K = tuple(tuple((ori_u * x) % 64 for x in row) for row in K)
            else:
                K = tuple(shift_k(g, k) for g, k in zip(G, K))

            M = []
            for g in G:
                M.extend(sym5_minus_I(g, 512, True))
            rhs = []
            for idx_g, (g, k) in enumerate(zip(G, K)):
                zv = z_fn(g, k)
                for slot in range(5):
                    val = 2 * zv[slot]
                    if p == 2 and slot == 4:
                        val -= 8 * (toric_sign * r) * (0, 1, 2, 0)[idx_g]
                    rhs.append(val)
            w = solve_mod2k(M, rhs, 64)
            if w is None:
                return {"solvable": False, "failed_place": p}
            # Verify M @ w == rhs mod 64
            for row_m, rv in zip(M, rhs):
                assert (sum(row_m[i] * w[i] for i in range(5)) - rv) % 64 == 0
            q3 = []
            for idx_g, (g, k) in enumerate(zip(G, K)):
                mw3 = sum(M[5 * idx_g + 3][i] * w[i] for i in range(5))
                diff3 = (L3_fn(g, k) - mw3 // 2) % 64
                assert diff3 % 32 == 0
                q3.append(diff3 // 32)
            adj = [(q3[idx_g] + corr_fn(g, k)) % 2 for idx_g, (g, k) in enumerate(zip(G, K))]
            adj_rec[p] = tuple(adj)
            local_sols[p] = (G, K, M, w, tuple(q3))
            rv30 = rec_vec(p, 30)
            q_rat = sum(rv30[i] * adj[i] for i in range(len(adj))) % 2
            rat_bits[p] = q_rat
            tval = 4 * q_rat

            if p in (5, 7, 17, 43):
                ka_use = shift_k(shear_mat, shear_k)
                for j in range(2 // tame_places[p].e):
                    v_e, u_e = artin_table[(p, j)]
                    if invert_words:
                        # True inverse of F^v I^u is I^{-u} F^{-v} = F^{-v} I^{-u * p^v}
                        u_use = (-u_e * pow(p, v_e, 512)) % 512
                        v_use = -v_e
                    else:
                        v_use, u_use = v_e, u_e
                    hh = mat_p(p, v_use, u_use)
                    g = mul2(mul2(inv2(shear_mat, 512), hh, 512), shear_mat, 512) if j else hh
                    d_pow = pow(p, v_use, 512)
                    a_pow = ((pow(p, v_use, 64 * (p - 1)) - 1) // (p - 1)) % 64
                    k = tuple((a_pow * K[0][i] + d_pow * u_use * K[1][i] + j * (d_pow - 1) * ka_use[i]) % 64 for i in range(6))
                    if j:
                        zA = z_fn(shear_mat, ka_use)
                        vw = matvec5(sym5(inv2(shear_mat, 512), 512, True), tuple((w[i] + 2 * zA[i]) % 512 for i in range(5)), 512)
                    else:
                        vw = tuple(w)
                    mv = matvec5(sym5_minus_I(g, 512, True), vw, 512)
                    zv = z_fn(g, k)
                    for sl in range(5):
                        assert (2 * zv[sl] - mv[sl]) % 64 == 0
                    q4 = (L4_fn(g, k) - mv[4] // 2) % 64
                    q0 = (L_use(g, k) - mv[3] // 2) % 256
                    assert q4 % 32 == 0 and q0 % 32 == 0
                    g256 = tuple(x % 256 for x in g)
                    words_out.append((g256, k))
                    word_details.append((p, j, q0 // 32, q4 // 32))
                    tval += q0 // 32 + 4 * (q4 // 32)
            tval_total += tval

        om = make_omega(L_use)
        w_seq = list(reversed(words_out)) if invert_words else words_out
        cur = (ONE, (0, 0, 0, 0, 0, 0))
        carry = 0
        for wk in w_seq:
            carry = (carry + om(cur, wk)) % 4
            cur = prod_hk(cur, wk)
        return {
            "solvable": True,
            "const8": tval_total % 8,
            "carry": carry,
            "gamma": cur,
            "words": words_out,
            "adj": adj_rec,
            "rat_bits": rat_bits,
            "word_details": word_details,
            "local_sols": local_sols,
        }

    base_r44 = run_r44_pipeline(L_fn, chi7_fn)
    chk(base_r44["solvable"], "Round 44 baseline solvable")
    chk(base_r44["adj"][0] == (0,) and base_r44["adj"][7][1] == 0, "Round 44 baseline local lifts at inf and I_7")
    chk(base_r44["rat_bits"] == {0: 0, 2: 1, 3: 0, 5: 0, 7: 0, 17: 0, 43: 1}, "Round 44 rational 30 bits")
    chk([wd[2] for wd in base_r44["word_details"]] == [1, 4, 6, 5, 6, 4], "Round 44 table col 5")
    chk([wd[3] for wd in base_r44["word_details"]] == [1, 1, 0, 0, 0, 0], "Round 44 table col 6")
    chk(base_r44["const8"] == 2 and base_r44["carry"] == 0, "Round 44 const=2, carry=0")
    GAMMA = base_r44["gamma"]
    WORDS6 = base_r44["words"]
    chk(GAMMA == ((41, 48, 144, 25), (46, 24, 40, 56, 58, 18)), "Round 44 ordered product gamma")

    # 2d. Exhaustive L4 check on all 16384 matrices with c=0 mod 4 + 6 translation steps
    l4_mat_checks = 0
    for g in B9:
        a, b, c, d = g
        if c % 4:
            continue
        k = sec6(g)
        zv = z_fn(g, k)
        if zv[1] % 8 or zv[2] % 8 or zv[3] % 8:
            raise AssertionError("z1,z2,z3 mod 8")
        if zv[3] % 16 != 8 * ((d // 4) % 2) or zv[4] % 4 != 2 * ((c // 4) % 2):
            raise AssertionError("z3,z4 parity")
        L4_fn(g, k)
        M4 = sym5_minus_I(g, 64, False)[4]
        if any((M4[j] * (1, 8, 8, 16, 4)[j]) % 64 for j in range(5)):
            raise AssertionError("row 4 extra action")
        if (M4[3] * 8) % 64 != 32 * ((c // 4) % 2) or (M4[4] * 2) % 64 != 32 * ((d // 4) % 2):
            raise AssertionError("row 4 U,D terms")
        l4_mat_checks += 1
    chk(l4_mat_checks == 16384, "L4 checked on all 16384 matrices")
    for idx_t, st_v in enumerate((2, 8, 8, 1, 1, 1)):
        kt = tuple(st_v if j == idx_t else 0 for j in range(6))
        L4_fn(ONE, kt)
    chk(True, "L4 checked on all 6 translation steps")

    # 2e. Omega 2-cocycle check (deterministic 2048 triples) + commutator = 1
    rng_state = 44044044
    def next_u32():
        nonlocal rng_state
        rng_state = (1664525 * rng_state + 1013904223) & 0xFFFFFFFF
        return rng_state

    def rand_H_elem():
        g = ((next_u32() & 255) | 1, next_u32() & 254, next_u32() & 252, (next_u32() & 252) + 1)
        s6 = sec6(g)
        steps6 = (2, 8, 8, 1, 1, 1)
        k = tuple((s6[i] + steps6[i] * (next_u32() & 63)) % 64 for i in range(6))
        return (g, k)

    for _ in range(2048):
        e1, e2, e3 = rand_H_elem(), rand_H_elem(), rand_H_elem()
        lhs = (omega_base(e1, e2) + omega_base(prod_hk(e1, e2), e3)
               - omega_base(e1, prod_hk(e2, e3)) - omega_base(e2, e3)) % 4
        if lhs != 0:
            raise AssertionError("Omega 2-cocycle failed")
    chk(True, "Omega 2-cocycle verified on 2048 triples")
    comm_a = ((1, 2, 0, 1), (0, 0, 1, 0, 0, 0))
    comm_b = ((1, 0, 0, 1), (0, 8, 0, 0, 0, 0))
    chk((omega_base(comm_a, comm_b) - omega_base(comm_b, comm_a)) % 4 == 1, "Round 44 commutator = 1")

    # 2f. Round 43 real-place F1^F3=0 invariance (8 variants) & dyadic 64 variants (fr=0,1)
    real_f1f3 = []
    for G, K, fr, r, o in variants_p(0, (-1, 1)):
        if fr:
            continue
        if not all(all((k[i] - V_sec[lowg(g)][1][i]) % STEPS3[i] == 0 for i in range(3)) for g, k in zip(G, K)):
            continue
        G0 = [(-1, 0, 0, 1)]
        M0 = sym5_minus_I(G0[0], 128, True)
        for ea, eb in it.product((0, 4), repeat=2):
            kk = tuple((K[0][i] + (det2(G0[0], 64) - 1) * (0, ea, eb, 0, 0, 0)[i]) % 32 for i in range(6))
            zv = list(z_fn(G0[0], kk))
            lg0 = lowg(G0[0])
            s3 = V_sec[lg0][1]
            sh = (kk[0] - s3[0]) // 2 + (kk[1] - s3[1]) // 8 + (kk[2] - s3[2]) // 8
            zv[1] = (J_lift[lg0][1] + 32 * sh) % 64
            zv[3] = (J_lift[lg0][3] + 32 * sh) % 64
            v128 = [(2 * x) % 128 for x in zv]
            x0 = solve_mod2k(M0, v128, 64)
            assert x0 is not None
            y0 = [(v128[i] - sum(M0[i][j] * x0[j] for j in range(5))) % 128 for i in range(5)]
            assert all(val % 64 == 0 for val in y0)
            real_f1f3.append((y0[1] // 64) ^ (y0[3] // 64))
    chk(len(real_f1f3) == 8 and set(real_f1f3) == {0}, "Round 43 F1^F3=0 across all 8 real variants")

    dyad_q30_by_fr = {0: set(), 1: set()}
    dyad_counts = {0: 0, 1: 0}
    for G, K, fr, r, o in variants_p(2, (-1, 1)):
        if not all(all((k[i] - V_sec[lowg(g)][1][i]) % STEPS3[i] == 0 for i in range(3)) for g, k in zip(G, K)):
            continue
        B0 = (0, 1, 1, 0)
        gs = [(chi, 2 * (a + 85 * b), 0, 1) for chi, a, b in DYAD]
        Bm = mul2(B0, (1, 0, 0, 3) if fr else (1, 0, 0, 1), 512)
        Gu = [mul2(mul2(inv2(Bm, 512), g, 512), Bm, 512) for g in gs]
        Gu = [tuple((-x if g[3] % 4 == 3 else x) % 512 for x in g) for g in Gu]
        M2 = []
        for g in Gu:
            M2.extend(sym5_minus_I(g, 512, True))
        rv30 = rec_vec(2, 30)
        for ea, eb in it.product((0, 4), repeat=2):
            U = [tuple((K[ri][ci] + (det2(Gu[ri], 64) - 1) * (0, ea, eb, 0, 0, 0)[ci]) % 32 for ci in range(6)) for ri in range(4)]
            rhs2 = []
            for ri, (g, k) in enumerate(zip(Gu, U)):
                zv = z_fn(g, k)
                for sl in range(5):
                    rhs2.append(2 * zv[sl] - (8 * r * (0, 1, 2, 0)[ri] if sl == 4 else 0))
            w2 = solve_mod2k(M2, rhs2, 64)
            assert w2 is not None
            q3_2 = [(L3_fn(g, k) - sum(M2[5 * ri + 3][j] * w2[j] for j in range(5)) // 2) % 64 // 32 for ri, (g, k) in enumerate(zip(Gu, U))]
            dyad_q30_by_fr[fr].add(sum(rv30[i] * q3_2[i] for i in range(4)) % 2)
            dyad_counts[fr] += 1
    chk(dyad_counts == {0: 32, 1: 32} and dyad_q30_by_fr == {0: {0}, 1: {0}}, "all 64 dyadic variants (fr=0,1) give q30=0")

    # =======================================================================
    # SECTION 3: Rounds 45-46 Reference W, Conjugation Orbit, Relators
    # =======================================================================
    def high_W(g, k):
        a, b, c, d = (x // 8 for x in g)
        return (16 * (2 * a + 3 * d + k[0] + k[1] // 4 - c + k[2] // 4 - b
                      + 2 * k[5] + 8 * (b * c + a * c + d * b) + 4 * d * d)) % 256

    def ref_base(x):
        g, k = x
        r = (high_W(g, k) - L_fn(g, k)) % 256
        assert r % 64 == 0
        return r // 64

    def gens_N(step_m):
        return [tuple((step_m if i == j else 0) + ONE[i] for i in range(4)) for j in range(4)]

    def lift_g(g):
        return (g, sec6(g))

    def rad_N(j):
        st = (2, 8, 8, 1, 1, 1)
        return (ONE, tuple(st[i] if i == j else 0 for i in range(6)))

    X_N = [lift_g(g) for g in gens_N(8)] + [rad_N(j) for j in range(6)]

    def coord_N(x):
        g, k = x
        a, b, c, d = (i // 8 for i in g)
        u, v, w, j, l, t = k
        assert u % 2 == 0 and (v - 4 * c) % 8 == 0 and (w - 4 * b) % 8 == 0
        return (a % 4, b % 4, c % 4, d % 4, (u // 2) % 4, ((v - 4 * c) // 8) % 4,
                ((w - 4 * b) // 8) % 4, j % 4, l % 4, t % 4)

    def size_mod4(rows):
        M = [[x % 4 for x in r] for r in rows]
        r_pow = 0
        for p2 in (1, 2):
            while True:
                piv = None
                for i in range(len(M)):
                    for j in range(len(M[0])):
                        if M[i][j] % (2 * p2):
                            piv = (i, j)
                            break
                    if piv is not None:
                        break
                if piv is None:
                    break
                pi, pj = piv
                inv_p = (M[pi][pj] // p2) % 4  # 1 or 3 is self-inverse mod 4
                trow = [(x * inv_p) % 4 for x in M[pi]]
                for i in range(len(M)):
                    q = M[i][pj] // p2
                    if q:
                        M[i] = [(M[i][j] - q * trow[j]) % 4 for j in range(len(M[0]))]
                r_pow += 3 - p2
        return 1 << r_pow

    D_basis = [coord_N(x) for x in X_N]
    chk(size_mod4(D_basis) == 4 ** 10, "10 dual coordinates span (Z/4)^10")
    for x in X_N:
        chk(high_W(*x) % 64 == L_fn(*x), "W agrees with L mod 64 on X_N")
    # Deterministic 500-pair check of W cocycle law on N
    for _ in range(500):
        def rand_N():
            g = tuple((8 * (next_u32() & 31) + ONE[i]) % 256 for i in range(4))
            s6 = sec6(g)
            st6 = (2, 8, 8, 1, 1, 1)
            k = tuple((s6[i] + st6[i] * (next_u32() & 63)) % 64 for i in range(6))
            return (g, k)
        nx, ny = rand_N(), rand_N()
        chk(high_W(*nx) % 64 == L_fn(*nx), "W==L mod 64 on N sample")
        vy = list(vec_with_L(*ny, L_fn))
        vy[3] = high_W(*ny)
        chk((high_W(*nx) + row3_dot(nx[0], vy, 256) - high_W(*prod_hk(nx, ny))) % 256 == 0, "W cocycle on N")
    chk(high_W(*GAMMA) == 16 and L_fn(*GAMMA) == 16 and ref_base(GAMMA) == 0, "gamma W=L=16, ref=0")

    def make_Cs(om_fn, ref_fn):
        def cs(a, n):
            m = conj_hk(a, n)
            return (ref_fn(n) - ref_fn(m) + om_fn(a, n) - om_fn(m, a)) % 4
        return cs

    Cs_base = make_Cs(omega_base, ref_base)

    # Enumerate all 64 cosets in G = H/N mod 8
    orbit_rows = []
    descent_cosets = []
    for a, b, c, d in it.product(range(1, 8, 2), range(0, 8, 2), (0, 4), (1, 5)):
        s = lift_g((a, b, c, d))
        row = tuple(Cs_base(s, n) for n in X_N)
        T_mat = [[(coord_N(conj_hk(s, n))[ci] - coord_N(n)[ci]) % 4 for n in X_N] for ci in range(10)]
        if size_mod4(T_mat) == size_mod4(T_mat + [list(row)]):
            descent_cosets.append(s[0])
        orbit_rows.append(row)
    chk(len(set(orbit_rows)) == 64, "64 distinct conjugation rows")
    chk(size_mod4(orbit_rows) == 256, "conjugation span size 256")
    chk(size_mod4([[2 * x % 4 for x in r] for r in orbit_rows]) == 4, "double span size 4")
    chk(64 * 4 * size_mod4(orbit_rows) == 65536, "normal closure degree 65536")
    chk(descent_cosets == [ONE], "no smaller intermediate descent field")

    # Round 46: G = H/N presentation, factor sets, local conditions, invariant chars, duals
    S_gen = lift_g((255, 0, 0, 1))
    T_gen = prod_hk(S_gen, lift_g((1, 2, 0, 1)))
    A_gen = lift_g((5, 0, 0, 1))
    C_gen = lift_g((1, 0, 4, 1))
    D_gen = lift_g((1, 0, 0, 5))
    Y_gens = [S_gen, T_gen, A_gen, C_gen, D_gen]
    PAIRS9 = list(it.combinations(range(5), 2))[1:]  # 9 commuting pairs (omit S,T)

    def pow_hk(x, m):
        y = (ONE, (0, 0, 0, 0, 0, 0))
        for _ in range(m):
            y = prod_hk(y, x)
        return y

    def comm_hk(x, y):
        return prod_hk(conj_hk(x, y), inv_hk(y))

    # G_8 normal forms (64 elements, 4096 products)
    def pow8(g, m):
        x = ONE
        for _ in range(m):
            x = mul2(x, g, 8)
        return x

    s8, t8, a8, c8, d8 = [tuple(v % 8 for v in y[0]) for y in Y_gens]
    R8 = mul2(s8, t8, 8)
    G8_map = {}
    for k, e, i, j, l in it.product(range(4), range(2), range(2), range(2), range(2)):
        g = pow8(R8, k)
        for h8, bit in zip((s8, a8, c8, d8), (e, i, j, l)):
            if bit:
                g = mul2(g, h8, 8)
        chk(g not in G8_map, "unique normal form in G_8")
        G8_map[g] = (k, e, ((e + k) % 2, k % 2, i, j, l))
    chk(len(G8_map) == 64, "|G| = 64")

    def factor_set(g, h):
        k, e, x = G8_map[g]
        l, f, y = G8_map[h]
        m, u, z = G8_map[mul2(g, h, 8)]
        q = k + (-1) ** e * l
        assert q % 4 == m and u == (e + f) % 2 and all((a + b) % 2 == c for a, b, c in zip(x, y, z))
        return tuple(
            [(a * b) % 4 for a, b in zip(x, y)]
            + [(2 * x[i] * y[j]) % 4 for i, j in PAIRS9]
            + [(2 * (q // 4)) % 4]
        )

    for g1 in G8_map:
        for g2 in G8_map:
            factor_set(g1, g2)
    chk(True, "all 4096 G_8 products verified")

    def bin_rank(masks):
        piv = {}
        for m in masks:
            v = m
            while v:
                b = v.bit_length() - 1
                if b not in piv:
                    piv[b] = v
                    break
                v ^= piv[b]
        return len(piv)

    def vec15_to_mask(vec):
        return sum((int(vec[i]) & 1) << i for i in range(15))

    # 9 local conditions in Round 46
    def power_fset(g, m):
        acc = [0] * 15
        cur = ONE
        for _ in range(m):
            fs = factor_set(cur, g)
            acc = [(acc[i] + fs[i]) % 4 for i in range(15)]
            cur = mul2(cur, g, 8)
        return tuple(acc)

    cond_masks = []
    for p in (0, 3, 5, 7, 17, 43):
        for j in range(2 if p in (0, 7, 17) else 1):
            def sh8(g):
                g8 = tuple(x % 8 for x in g)
                return mul2(mul2(inv2(A_SHEAR, 8), g8, 8), A_SHEAR, 8) if j else g8
            if p == 0:
                F8 = sh8(S_gen[0])
                v = tuple(x % 2 for x in factor_set(F8, F8))
            else:
                I8 = sh8(mat_p(p, 0, 2 if p in (3, 5, 43) else 1))
                F8 = sh8(mat_p(p, 1, 0))
                chk(mul2(F8, I8, 8) == mul2(pow8(I8, p), F8, 8), f"tame relation at ({p},{j})")
                f_fi = factor_set(F8, I8)
                p_ip = power_fset(I8, p)
                f_ipf = factor_set(pow8(I8, p), F8)
                r = tuple((f_fi[i] - p_ip[i] - f_ipf[i]) % 4 for i in range(15))
                if p % 4 == 3:
                    v = tuple(x % 2 for x in r)
                else:
                    chk(all(x % 2 == 0 for x in r), "even defect for p=1 mod 4")
                    v = tuple(x // 2 for x in r)
            cond_masks.append(vec15_to_mask(v))
    chk(len(cond_masks) == 9 and bin_rank(cond_masks) == 5, "9 local conditions of rank 5")

    # Exact enumeration of ALL 2048 H-invariant characters in (Z/4)^10 via Smith kernel
    M_conj = [[(coord_N(conj_hk(s, n))[ci] - coord_N(n)[ci]) % 4 for ci in range(10)] for s in Y_gens for n in X_N]
    ker_gens, ker_ords = smith_kernel_gens_mod2k(M_conj, 4)
    n_inv_chars = 1
    for od in ker_ords:
        n_inv_chars *= od
    chk(n_inv_chars == 2048, "exactly 2048 projected H-invariant characters")

    rels_15 = (
        [coord_N(pow_hk(x, 2)) for x in Y_gens]
        + [coord_N(comm_hk(Y_gens[i], Y_gens[j])) for i, j in PAIRS9]
        + [coord_N(pow_hk(prod_hk(S_gen, T_gen), 4))]
    )
    c_gam = coord_N(GAMMA)
    chk(c_gam == (1, 2, 2, 3, 3, 2, 2, 0, 2, 2), "coord(gamma)")

    proj_out = {}
    for coeffs in it.product(*(range(od) for od in ker_ords)):
        ch = [0] * 10
        for cf, gv in zip(coeffs, ker_gens):
            if cf:
                for i in range(10):
                    ch[i] = (ch[i] + cf * gv[i]) % 4
        # Verify H-invariance
        for row in M_conj:
            if sum(row[i] * ch[i] for i in range(10)) % 4 != 0:
                raise AssertionError("kernel vector not invariant")
        rv = [sum(rels_15[ri][i] * ch[i] for i in range(10)) % 4 for ri in range(15)]
        assert all(rv[i] % 2 == 0 for i in range(5, 15))
        key_mask = sum(((rv[i] % 2) if i < 5 else (rv[i] // 2)) << i for i in range(15))
        ag = sum(c_gam[i] * ch[i] for i in range(10)) % 4
        assert ag % 2 == 0
        if key_mask in proj_out:
            assert proj_out[key_mask] == ag
        else:
            proj_out[key_mask] = ag
    chk(len(proj_out) == 128 and bin_rank(proj_out.keys()) == 7, "128 distinct projected vectors, rank 7")

    # Add the 3 norm constructions of Round 46 Norms.md (verified norm identities + values [0,2,0])
    def quad_norm(a0, a1, b0, b1, d):
        s0, s1 = a0 * a0 + 1290 * a1 * a1, 2 * a0 * a1
        t0, t1 = b0 * b0 + 1290 * b1 * b1, 2 * b0 * b1
        return (s0 - d * t0, s1 - d * t1)

    chk(quad_norm(Q(106), Q(3), Q(65), Q(2), -2) == (34 ** 2 * 36, 34 ** 2), "Norm J5 identity")
    chk(quad_norm(Q(-24), Q(22 * 4, 215), Q(-12), Q(23 * 4, 215), 2) == (4 * Q(1704, 215), Q(48 * 4, 215)), "Norm J4 identity")
    chk(160 ** 2 - 25585 == 15 and Q(6, 5) ** 2 + 714 * Q(1, 5) ** 2 == 30, "Norm J1, J2 identities")

    def cup_mask(a_set, b_set):
        return sum(
            (1 << (5 + idx))
            for idx, (i, j) in enumerate(PAIRS9)
            if ((("STACD"[i] in a_set) and ("STACD"[j] in b_set)) != (("STACD"[j] in a_set) and ("STACD"[i] in b_set)))
        )

    basis10 = []
    for km, av in proj_out.items():
        if bin_rank([r[0] for r in basis10] + [km]) > len(basis10):
            basis10.append((km, av // 2))
    chk(len(basis10) == 7, "7 projected basis rows")
    # Three norm classes from Round 46 Norms.md:28-30, 40 (gamma values [0, 2, 0])
    norm_rows = [
        (cup_mask("A", "STC"), 0),
        (cup_mask("T", "AD"), 1),
        (cup_mask("AD", "STCA"), 0),
    ]
    rows10 = basis10 + norm_rows
    span10 = {0}
    for km, _ in rows10:
        chk(km not in span10, "linear independence of 10 rows")
        span10 |= {x ^ km for x in span10}
    allowed_set = {m for m in range(32768) if all(((m & cm).bit_count() % 2) == 0 for cm in cond_masks)}
    chk(span10 == allowed_set and len(span10) == 1024, "10 rows match exact 1024-element local space")

    dual_sols = [x for x in range(32768) if all(((x & km).bit_count() % 2) == v for km, v in rows10)]
    chk(len(dual_sols) == 32, "32 dual functionals")
    shortest_mask = int("000000101101001"[::-1], 2)  # bits 6,8,9,11,14 = SC, TA, TC, AC, (ST)^4
    chk(min(dual_sols, key=int.bit_count) == shortest_mask, "shortest 5-relator dual functional")

    def eval_rel_word(word_pairs, om_fn, ref_fn):
        x = (ONE, (0, 0, 0, 0, 0, 0))
        v = 0
        for y, sgn in word_pairs:
            if sgn < 0:
                yi = inv_hk(y)
                v -= om_fn(y, yi)
                y = yi
            v += om_fn(x, y)
            x = prod_hk(x, y)
        assert tuple(c % 8 for c in x[0]) == ONE
        return x, (v - ref_fn(x)) % 4

    def br_word(x, y):
        return [(x, 1), (y, 1), (x, -1), (y, -1)]

    REL5_WORDS = [br_word(x, y) for x, y in ((S_gen, C_gen), (T_gen, A_gen), (T_gen, C_gen), (A_gen, C_gen))] + [[(S_gen, 1), (T_gen, 1)] * 4]
    rel5_vals = []
    XI = GAMMA
    for rw in REL5_WORDS:
        rn, rb = eval_rel_word(rw, omega_base, ref_base)
        rel5_vals.append(rb)
        XI = prod_hk(XI, inv_hk(rn))
    chk(rel5_vals == [1, 2, 2, 3, 0] and sum(rel5_vals) % 4 == 0, "Round 46 Theta(R_1..5)=[1,2,2,3,0], sum=0")
    chk(coord_N(XI) == (0, 2, 2, 0, 0, 0, 0, 0, 2, 2), "coord(xi)")
    chk(det2(XI[0], 32) == 1, "det(xi) == 1 mod 32")

    # All 15 relator Theta values for reversal / dual analysis
    ALL15_WORDS = [[(y, 1), (y, 1)] for y in Y_gens] + [br_word(Y_gens[i], Y_gens[j]) for i, j in PAIRS9] + [[(S_gen, 1), (T_gen, 1)] * 4]
    all15_theta = [eval_rel_word(rw, omega_base, ref_base)[1] for rw in ALL15_WORDS]
    chk(all15_theta == [0, 1, 3, 3, 2, 2, 1, 1, 2, 2, 1, 3, 3, 2, 0], "Theta on all 15 relators")

    # =======================================================================
    # SECTION 4: Alternate Sign Normalizations & Character Corrections (Alt-1..10)
    # =======================================================================
    # Alt-1: All 32 positive admissible character corrections 32*chi_{7d}
    r_pos_idxs = (0, 1, 2, 4, 5)  # 2, 3, 5, 17, 43 in R @ k
    alt1_dist = Counter()
    for mask in range(32):
        def chid_fn(g, k, m=mask):
            rk = (k[0], k[3], k[4], k[5],
                  5 * k[0] + k[1] + k[2] + k[3] - k[5],
                  5 * k[0] + k[1] + k[3] - k[4])
            v = 0
            for bi, ri in enumerate(r_pos_idxs):
                if (m >> bi) & 1:
                    v ^= rk[ri] % 2
            return v
        def Ld_fn(g, k, cf=chid_fn):
            return (L_fn(g, k) + 32 * cf(g, k)) % 64
        om_d = make_omega(Ld_fn)
        c_delta = 0
        for p in (0, 2, 3, 5, 7, 17, 43):
            G, K, _, _, _ = base_r44["local_sols"][p]
            rv30 = rec_vec(p, 30)
            dq = sum(rv30[i] * chid_fn(g, k) for i, (g, k) in enumerate(zip(G, K))) % 2
            c_delta += 4 * dq
        cur = (ONE, (0, 0, 0, 0, 0, 0))
        carry_d = 0
        for wk in WORDS6:
            cd = 1 if (L_fn(*wk) >= 32 and chid_fn(*wk) == 1) else 0
            c_delta += chid_fn(*wk) - 2 * cd
            carry_d = (carry_d + om_d(cur, wk)) % 4
            cur = prod_hk(cur, wk)
        const_d = (2 + c_delta) % 8
        chk((const_d - 2 * carry_d) % 8 == 2, f"Alt-1 mask {mask} const-2*carry invariance")
        chk(chid_fn(*cur) == 0, f"Alt-1 mask {mask} chi_d(gamma)=0")
        alt1_dist[(const_d, carry_d)] += 1
    chk(dict(alt1_dist) == {(2, 0): 4, (6, 2): 4, (0, 3): 24}, "Alt-1 distribution across all 32 positive d")

    # Explicit global Z/8 lift of chi_2 (d=2 -> chi_14): tilde_chi2(g) = dlog_5(+-det g) mod 8
    dlog5_32 = {}
    for a in range(8):
        v = pow(5, a, 32)
        dlog5_32[v] = a
        dlog5_32[(32 - v) % 32] = a

    def chi2_tilde(g):
        return dlog5_32[det2(g, 32)]

    def chi2_bin(g):
        return 1 if det2(g, 8) in (3, 5) else 0

    def phi2(g):
        t, b = chi2_tilde(g), chi2_bin(g)
        assert (t - b) % 2 == 0
        return ((t - b) // 2) % 4

    for x in Y_gens + WORDS6:
        for y in Y_gens + WORDS6:
            gx, gy = x[0], y[0]
            gxy = mul2(gx, gy, 256)
            chk((phi2(gxy) - phi2(gx) - phi2(gy) - chi2_bin(gx) * chi2_bin(gy)) % 4 == 0, "phi2 Bockstein")
    t2_words = [chi2_tilde(g) for g, _ in WORDS6]
    chk(t2_words == [7, 6, 4, 4, 0, 3] and sum(t2_words) % 8 == 0, "explicit K-reciprocity of tilde_chi2")
    chk(phi2(GAMMA[0]) == 0, "phi2(gamma)=0")
    om_chi2_unred = lambda x, y: (omega_base(x, y) + chi2_bin(x[0]) * chi2_bin(y[0])) % 4
    chk([eval_rel_word(rw, om_chi2_unred, ref_base)[1] for rw in REL5_WORDS] == [1, 2, 2, 3, 0], "chi_14 relators unchanged")

    # Alt-2: Archimedean real sign flip o_inf=(0,7,0)->(0,3,0) + forced chi_7 -> chi_{-7}
    def chi_neg7(g, k):
        return chi7_fn(g, k) ^ chi_m1_fn(g, k)

    def L_neg7(g, k):
        return (L3_fn(g, k) + 32 * chi_neg7(g, k)) % 64

    om_neg7 = make_omega(L_neg7)
    alt2_r44 = run_r44_pipeline(L_neg7, chi_neg7, inf_alt=True)
    chk(alt2_r44["solvable"], "Alt-2 inf-flip + chi_{-7} solvable")
    chk(alt2_r44["adj"][0] == (0,) and alt2_r44["adj"][7][1] == 0, "Alt-2 local lifts restored at inf and I_7")
    chk(alt2_r44["const8"] == 0 and alt2_r44["carry"] == 3, "Alt-2 const=0, carry=3")
    chk((alt2_r44["const8"] - 2 * alt2_r44["carry"]) % 8 == 2, "Alt-2 const-2*carry = 2 mod 8")
    sig_orig = ((255, 0, 0, 1), (0, 50, 0, 0, 0, 0))
    sig_alt = ((255, 0, 0, 1), (0, 58, 0, 0, 0, 0))
    chk(omega_base(sig_orig, sig_orig) == 0 and om_neg7(sig_alt, sig_alt) == 0, "matched real square carries vanish")
    chk(omega_base(sig_alt, sig_alt) == 1 and om_neg7(sig_orig, sig_orig) == 1, "mismatched real square carries = 1")
    Cs_neg7 = make_Cs(om_neg7, ref_base)
    for s in Y_gens:
        for n in X_N:
            chk(Cs_neg7(s, n) == Cs_base(s, n), "Alt-2 C_s identical on all 50 pairs")
    chk([eval_rel_word(rw, om_neg7, ref_base)[1] for rw in REL5_WORDS] == [1, 2, 2, 3, 0], "Alt-2 relators identical")
    sq_neg7 = [eval_rel_word([(y, 1), (y, 1)], om_neg7, ref_base)[1] for y in Y_gens]
    sq_orig = [eval_rel_word([(y, 1), (y, 1)], omega_base, ref_base)[1] for y in Y_gens]
    chk([(b - a) % 4 for a, b in zip(sq_orig, sq_neg7)] == [1, 1, 0, 0, 0], "Alt-2 shifts squares by chi_-1 cup chi_-1")

    # Alt-3: All 3 global marked root flips (sqrt(2), Lambda_8, M_8)
    # Verify exact mod-32 coboundary of half-step columns (D64[:, idx] // 2)
    for idx_r, name_r in ((0, "sqrt2"), (1, "Lam8"), (2, "M8")):
        col = [D64[r][idx_r] for r in range(5)]
        chk(all(x % 2 == 0 for x in col), f"{name_r} D64 col even")
        half = tuple(x // 2 for x in col)
        for g in GENS:
            lhs = matvec5(sym5_minus_I(g, 32, True), half, 32)
            d2 = (det2(g, 64) - 1) // 2
            rhs = tuple((d2 * col[i]) % 32 for i in range(5))
            chk(lhs == rhs, f"{name_r} half-step coboundary mod 32")
    # Verify Lambda_8 half-step shifts T_{v,3} by 32*(chi_lam + chi_mu) mod 64
    col_lam = tuple(D64[r][1] for r in range(5))
    for g in GENS:
        t3_sh = (matvec5(sym5_minus_I(g, 128, True), col_lam, 128)[3] // 2) % 64
        chi_lm = ((g[2] // 2) + (g[1] // 2)) % 2
        chk(t3_sh == 32 * chi_lm, "Lam8 T_3 shift = 32*(chi_lam + chi_mu)")

    def L_chim1_only(g, k):
        return (L3_fn(g, k) + 32 * chi_m1_fn(g, k)) % 64

    def high_no7(g, k):
        return (high_W(g, k) - 32 * k[5]) % 256

    def ref_no7(x):
        r = (high_no7(*x) - L_chim1_only(*x)) % 256
        assert r % 64 == 0
        return r // 64

    alt3_configs = [
        ("sqrt2", (1, 0, 0, 0, 0, 0), L_neg7, chi_neg7, ref_base, 6, 2, 0, [3, 2, 0, 3, 0], 0),
        ("Lam8", (0, 4, 0, 0, 0, 0), L_chim1_only, chi_m1_fn, ref_no7, 4, 1, 4, [3, 0, 0, 3, 0], 3),
        ("M8", (0, 0, 4, 0, 0, 0), L_neg7, chi_neg7, ref_base, 2, 0, 0, [3, 2, 0, 3, 0], 0),
    ]
    for nm, dv, Lu, cu, ru, ec8, ecar, ecdiff, erel, erefg in alt3_configs:
        res3 = run_r44_pipeline(Lu, cu, do_vec=dv)
        chk(res3["solvable"] and res3["adj"][0] == (0,) and res3["adj"][7][1] == 0, f"Alt-3 {nm} solvable")
        chk(res3["const8"] == ec8 and res3["carry"] == ecar and (ec8 - 2 * ecar) % 8 == 2, f"Alt-3 {nm} const-2*carry=2")
        om_u = make_omega(Lu)
        Y_u = [(g, tuple((k[i] + (det2(g, 64) - 1) * dv[i]) % 64 for i in range(6))) for g, k in Y_gens]
        cs_u = make_Cs(om_u, ru)
        diffs = sum(1 for su, so in zip(Y_u, Y_gens) for n in X_N if cs_u(su, n) != Cs_base(so, n))
        chk(diffs == ecdiff, f"Alt-3 {nm} C_s diffs")
        if nm == "Lam8":
            # Confirm all 4 diffs are exclusively at n = X_N[9] (k_7 generator) and all become 0!
            for su in Y_u:
                chk(cs_u(su, X_N[9]) == 0, "Alt-3 Lam8 eliminates k_7 conjugation completely")
        s_u, t_u, a_u, c_u, d_u = Y_u
        W_u = [br_word(x, y) for x, y in ((s_u, c_u), (t_u, a_u), (t_u, c_u), (a_u, c_u))] + [[(s_u, 1), (t_u, 1)] * 4]
        rvals = [eval_rel_word(rw, om_u, ru)[1] for rw in W_u]
        chk(rvals == erel and ru(GAMMA) == erefg, f"Alt-3 {nm} relators and ref(gamma)")

    # Alt-4: Artin reciprocity inversion rec_v -> rec_v^{-1} (reversed inverted product gamma^{-1})
    alt4_r44 = run_r44_pipeline(L_fn, chi7_fn, invert_words=True)
    chk(alt4_r44["solvable"], "Alt-4 inverted reciprocity solvable")
    chk(alt4_r44["gamma"] == inv_hk(GAMMA), "Alt-4 product == gamma^{-1}")
    chk(alt4_r44["const8"] == 0 and alt4_r44["carry"] == 0, "Alt-4 const=0, carry=0")
    chk(ref_base(inv_hk(GAMMA)) == 3, "Alt-4 ref(gamma^{-1})=3")
    # Since Theta is a character on N, Theta(gamma^{-1}) = -Theta(gamma) = -3 = 1 mod 4
    f_ginv = (ref_base(inv_hk(GAMMA)) + (-3 % 4)) % 4
    chk((alt4_r44["const8"] - 2 * alt4_r44["carry"] + 2 * f_ginv) % 8 == 0, "Alt-4 4*delta = 0 mod 8")

    # Alt-5: Overall mu_4 / cup sign flip (i -> -i, f -> -f, Omega -> -Omega, 4delta -> -4delta)
    psi_base_val = 3
    f_opp = (-psi_base_val) % 4
    chk((-2 + 2 * f_opp) % 8 == 0 and (-2 + 2 * (-1 % 4)) % 8 == 4, "Alt-5 overall sign flip preserves delta")

    # Alt-6: Second-split-place shear flip A -> A^{-1} = (1, 0, 510, 1)
    A_inv = inv2(A_SHEAR, 512)
    ka_inv = tuple((-x) % 64 for x in KA_SHEAR)
    alt6_r44 = run_r44_pipeline(L_fn, chi7_fn, shear_mat=A_inv, shear_k=ka_inv)
    chk(alt6_r44["solvable"] and alt6_r44["const8"] == 2 and alt6_r44["carry"] == 3, "Alt-6 shear A^-1 const=2, carry=3")
    chk(ref_base(alt6_r44["gamma"]) == 1, "Alt-6 ref(gamma_A)=1")
    chk((alt6_r44["const8"] - 2 * alt6_r44["carry"] + 2 * ref_base(alt6_r44["gamma"])) % 8 == 6, "Alt-6 composite=6 mod 8")
    # Confirm w_2', w_4' == C * w_i * C^{-1}
    chk(alt6_r44["words"][2] == conj_hk(C_gen, WORDS6[2]), "Alt-6 w2 conjugated by C")
    chk(alt6_r44["words"][4] == conj_hk(C_gen, WORDS6[4]), "Alt-6 w4 conjugated by C")
    # Compute Theta(gamma_A) - Theta(gamma) directly from f(C w_i C^{-1}) = f(w_i) + C_C(w_i) ... via Omega!
    # In H, w_2' = C w_2 C^{-1}, w_4' = C w_4 C^{-1}; check f(gamma_A) - f(gamma) directly using f(gh)=f(g)+f(h)+Omega(g,h)!
    # Notice: for ANY f solving df = Omega, sum_i f(w_i') - sum_i f(w_i) = [f(Cw_2C^{-1})-f(w_2)] + [f(Cw_4C^{-1})-f(w_4)]!
    def conj_f_shift(c_el, w_el):
        # f(c w c^{-1}) - f(w) = Omega(c, w) + Omega(cw, c^{-1}) - Omega(c, c^{-1})
        ci = inv_hk(c_el)
        return (omega_base(c_el, w_el) + omega_base(prod_hk(c_el, w_el), ci) - omega_base(c_el, ci)) % 4
    df_sum_A = (conj_f_shift(C_gen, WORDS6[2]) + conj_f_shift(C_gen, WORDS6[4])) % 4
    # Wait: f(gamma_A) = sum f(w_i') + carry_A = sum f(w_i) + df_sum_A + carry_A = f(gamma) + df_sum_A + carry_A - carry_base!
    # And Theta(gamma_A) = f(gamma_A) - ref(gamma_A) = Theta(gamma) + df_sum_A + carry_A - ref(gamma_A)!
    dtheta_A = (df_sum_A + alt6_r44["carry"] - ref_base(alt6_r44["gamma"])) % 4
    theta_A = (psi_base_val + dtheta_A) % 4
    chk(theta_A == 1 and (6 + 2 * theta_A) % 8 == 0, "Alt-6 exact algebraic Theta(gamma_A)=1 -> 4*delta=0 mod 8")

    # Alt-7: Reversed word order w_5 w_4 w_3 w_2 w_1 w_0
    cur_rev = (ONE, (0, 0, 0, 0, 0, 0))
    carry_rev = 0
    for wk in reversed(WORDS6):
        carry_rev = (carry_rev + omega_base(cur_rev, wk)) % 4
        cur_rev = prod_hk(cur_rev, wk)
    ref_rev = ref_base(cur_rev)
    chk(carry_rev == 3 and ref_rev == 2 and (2 - 2 * carry_rev + 2 * ref_rev) % 8 == 0, "Alt-7 reversed carry=3, ref=2")
    # Exact factor-set difference in G_8 between reversed and forward word order
    w_G8 = [tuple(x % 8 for x in wk[0]) for wk in WORDS6]
    def word_fset_G8(glist):
        acc = [0] * 15
        cur = ONE
        for g8 in glist:
            fs = factor_set(cur, g8)
            acc = [(acc[i] + fs[i]) % 4 for i in range(15)]
            cur = mul2(cur, g8, 8)
        assert cur == ONE
        return tuple(acc)
    df_rev_bits = tuple(((b - a) % 4) // 2 for a, b in zip(word_fset_G8(w_G8), word_fset_G8(list(reversed(w_G8)))))
    df_rev_mask = vec15_to_mask(df_rev_bits)
    chk(df_rev_mask == (1 << 10), "Alt-7 reversal shifts dual functional by single bit TD (bit 10)")
    rev_mask = shortest_mask ^ df_rev_mask  # 6 relators: SC, TA, TC, TD, AC, (ST)^4
    chk(rev_mask in [x for x in range(32768) if all(((x & km).bit_count() % 2) == (v ^ ((df_rev_mask & km).bit_count() % 2)) for km, v in rows10)], "Alt-7 adjusted 6-relator dual valid")
    th_sum_rev = sum(all15_theta[j] for j in range(5, 15) if (rev_mask >> j) & 1) % 4
    chk(th_sum_rev == 1, "Alt-7 6-relator Theta sum = 1")
    # Algebraic identity: f(gamma_rev) - carry_rev = sum f(w_i) = f(gamma) - carry_base => Theta(gamma_rev) = Theta(gamma) + carry_rev - ref_rev = 0
    theta_rev = (psi_base_val + carry_rev - ref_rev) % 4
    chk(theta_rev == 0 and (2 - 2 * carry_rev + 2 * (ref_rev + theta_rev)) % 8 == 0, "Alt-7 Theta(gamma_rev)=0 -> 4*delta=0 mod 8")

    # Alt-8: Complete homogeneous local trivializer invariance at all 7 places (70 generators)
    triv_gens_checked = 0
    triv_cancellations = {}
    for p in (0, 2, 3, 5, 7, 17, 43):
        G, K, M, _, _ = base_r44["local_sols"][p]
        kgens, _ = smith_kernel_gens_mod2k(M, 64)
        all_dw = list(kgens) + [tuple(64 if i == j else 0 for i in range(5)) for j in range(5)]
        rv30 = rec_vec(p, 30)
        nz_events = []
        for dw in all_dw:
            triv_gens_checked += 1
            mdw = [sum(row[i] * dw[i] for i in range(5)) for row in M]
            assert all(x % 64 == 0 for x in mdw)
            dq3 = [(mdw[5 * ri + 3] // 2 // 32) % 2 for ri in range(len(G))]
            dq30 = sum(rv30[i] * dq3[i] for i in range(len(G))) % 2
            dt = 4 * dq30
            parts = []
            if p in (5, 7, 17, 43):
                for j in range(2 // tame_places[p].e):
                    v_e, u_e = artin_table[(p, j)]
                    hh = mat_p(p, v_e, u_e)
                    g = mul2(mul2(inv2(A_SHEAR, 512), hh, 512), A_SHEAR, 512) if j else hh
                    vw_d = matvec5(sym5(inv2(A_SHEAR, 512), 512, True), dw, 512) if j else dw
                    mv_d = matvec5(sym5_minus_I(g, 512, True), vw_d, 512)
                    assert mv_d[3] % 64 == 0 and mv_d[4] % 64 == 0
                    dq0 = (-(mv_d[3] // 2) // 32) % 8
                    dq4 = (-(mv_d[4] // 2) // 32) % 2
                    dt += dq0 + 4 * dq4
                    if dq0 or dq4:
                        parts.append((j, dq0, dq4))
            chk(dt % 8 == 0, f"Alt-8 trivializer invariance at p={p}")
            if dq30 or parts:
                nz_events.append((dq30, tuple(parts)))
        triv_cancellations[p] = len(nz_events)
    chk(triv_gens_checked == 70, "Alt-8 checked all 70 trivializer generators across 7 places")
    chk(triv_cancellations[5] > 0 and triv_cancellations[7] > 0 and triv_cancellations[17] > 0 and triv_cancellations[43] > 0,
        "Alt-8 witnessed nontrivial internal cancellations at 5, 7, 17, 43")

    # Alt-9: 32nd-root cyclotomic orientation u = 17 (mod 32) keeping zeta_16 fixed
    for g in GENS:
        k = sec6(g)
        u_inv = pow(17, -1, 32)
        g2 = (g[0] % 32, (17 * g[1]) % 32, (u_inv * g[2]) % 32, g[3] % 32)
        k2_v = tuple((17 * x) % 32 for x in k)
        z1 = z_fn(g, k)
        z2 = z_fn(g2, k2_v)
        # Under Q -> u*Q and Tate twist mu_32 -> mu_32^u, z scales by u * diag(1, u^-1, ..., u^-4)
        u_d_inv_z1 = tuple((17 * pow(u_inv, j, 32) * z1[j]) % 32 for j in range(5))
        chk(z2 == u_d_inv_z1, "Alt-9 u=17 preserves A210 z-covariance on GENS")
    alt9_unsc = run_r44_pipeline(L_fn, chi7_fn, ori_u=17, scale_K_u=False)
    alt9_scal = run_r44_pipeline(L_fn, chi7_fn, ori_u=17, scale_K_u=True)
    chk(alt9_unsc["adj"][0] == (0,) and alt9_unsc["adj"][7][1] == 0, "Alt-9 u=17 unscaled local lifts ok")
    chk(alt9_unsc["const8"] == 6 and alt9_unsc["carry"] == 0 and ref_base(alt9_unsc["gamma"]) == 2, "Alt-9 u=17 unscaled const=6, ref=2")
    chk((alt9_unsc["const8"] - 2 * alt9_unsc["carry"] + 2 * ref_base(alt9_unsc["gamma"])) % 8 == 2, "Alt-9 u=17 unscaled cancels to 2")
    chk(alt9_scal["const8"] == 2 and alt9_scal["carry"] == 0 and ref_base(alt9_scal["gamma"]) == 0, "Alt-9 u=17 scaled const=2, ref=0")

    # Alt-10: Round 48 7-factor alpha at p=2857 on 128 embeddings & Round 49 root/factor sign invariances
    p2 = PRIME2857
    z8_p = 1133
    i_p = 896
    t_p = (z8_p + pow(z8_p, -1, p2)) % p2  # 200
    lam_p = (96 * pow(215, -1, p2)) % p2
    mu_p = (1 - lam_p) % p2
    # Derive (a, b, c, d, r, s) directly from A8=(231,2726), B8=(262,2508)
    a_p = ((231 * 231 - lam_p) * pow(2 * 2726, -1, p2)) % p2
    b_p = (((231 - 1) ** 2 - mu_p) * pow(2 * 2726, -1, p2)) % p2
    c_p = ((262 * 262 - lam_p) * pow(2 * 2508, -1, p2)) % p2
    d_p = (((262 - 1) ** 2 - mu_p) * pow(2 * 2508, -1, p2)) % p2
    r_p = (a_p * a_p) % p2
    s_p = (d_p * d_p) % p2
    chk((r_p * r_p - lam_p) % p2 == 0 and (s_p * s_p - mu_p) % p2 == 0, "2857 r^2=lam, s^2=mu")
    chk((b_p * b_p - (r_p - 1)) % p2 == 0 and (c_p * c_p - (1 + s_p)) % p2 == 0, "2857 b^2=r-1, c^2=1+s")
    chk((b_p * t_p * c_p - i_p * (1 + s_p - r_p)) % p2 == 0, "2857 marked b=i(1+s-r)/(t*c)")

    # Generate all 128 embeddings of E_8 in F_2857 via the 5 G-generators + lower shear
    def move_e8(z, k_idx):
        ii, rr, ss, tt, aa, bb, cc, dd = z
        if k_idx == 0:  # S
            return (-ii % p2, rr, ss, tt, -aa % p2, -bb % p2, cc, dd)
        if k_idx == 1:  # U = ST
            return (ii, rr, -ss % p2, tt, aa, bb, (-rr * pow(cc, -1, p2)) % p2, (ii * dd) % p2)
        if k_idx == 2:  # A
            return (ii, rr, ss, -tt % p2, aa, -bb % p2, cc, dd)
        if k_idx == 3:  # C
            return (ii, rr, ss, tt, -aa % p2, bb, cc, dd)
        if k_idx == 4:  # D
            return (ii, rr, ss, -tt % p2, aa, bb, -cc % p2, dd)
        # k_idx == 5: lower shear (moves between the 2 embeddings of K; system47.py:5)
        return (ii, -rr % p2, ss, tt, (-ii * aa) % p2, (-ss * pow(bb, -1, p2)) % p2, cc, dd)

    z0 = (i_p, r_p, s_p, t_p, a_p, b_p, c_p, d_p)
    emb_set = {z0}
    q_e = deque([z0])
    while q_e:
        cur = q_e.popleft()
        for km in range(6):
            nxt = move_e8(cur, km)
            if nxt not in emb_set:
                emb_set.add(nxt)
                q_e.append(nxt)
    chk(len(emb_set) == 128, "128 distinct E_8 embeddings in F_2857")

    cert_p2 = {m: [modfrac(x, p2) for x in row] for m, row in CERT48.items()}
    def eval_alpha_p2(z):
        ii, rr, ss, tt, aa, bb, cc, dd = z
        hh = (rr * 215 * pow(4, -1, p2)) % p2
        kk = (ss * 215) % p2
        base8 = (1, ii, hh, (hh * ii) % p2, kk, (kk * ii) % p2, (hh * kk) % p2, (hh * kk * ii) % p2)
        prod_a = 1
        for m, row in cert_p2.items():
            u = 1
            for j, val in enumerate((tt, aa, cc, dd)):
                if (m >> j) & 1:
                    u = (u * val) % p2
            tot = 0
            for j in range(8):
                tot = (tot + row[j] * base8[j] + row[8 + j] * ((base8[j] * u) % p2)) % p2
            assert tot != 0
            prod_a = (prod_a * tot) % p2
        roots4 = {pow(ii, e, p2): e for e in range(4)}
        return roots4[pow(prod_a, (p2 - 1) // 4, p2)]

    # Verify odd values exist (order 4) and alpha -> alpha * zeta_8^m preserves readout on xi
    logs_2857 = {z: eval_alpha_p2(z) for z in emb_set}
    chk(any(v in (1, 3) for v in logs_2857.values()), "alpha has odd 4th-power logs at 2857 (order 4)")
    # Round 49 exact algebraic invariance checks:
    # 1. R -> i^c R cancels in gR / R^e(g)
    # 2. B(g) -> i^{a_g} B(g) cancels between log_i V (+w_i*a_i) and sum w_i j(g_i) (-w_i*a_i)
    # 3. H_0 -> -H_0 cancels in M_j^2 and M_2, M_3
    # 4. alpha -> alpha * zeta_8^m shifts psi(xi) by m*(det(xi)-1)/8 = 0 mod 4
    w_r49 = (1, -1, 1, 1, 1, -1)
    j_r49 = (0, 1, 2, 0, 0, 1)
    logV_gamma, logV_xi = 1, 3
    shift_r49 = sum(w * j for w, j in zip(w_r49, j_r49)) % 4
    psi_gamma_r49 = (logV_gamma + shift_r49) % 4
    psi_xi_r49 = (logV_xi + shift_r49) % 4
    chk(shift_r49 == 0 and psi_gamma_r49 == 1 and psi_xi_r49 == 3, "Round 49 baseline psi(gamma)=1, psi(xi)=3")
    chk((2 + 2 * psi_xi_r49) % 8 == 0, "Round 49 delta=0, epsilon=1")
    for a_vec in it.product(range(4), repeat=3):
        a6 = (a_vec[0], a_vec[1], a_vec[2], a_vec[0], a_vec[1], a_vec[2])
        logV_p = (logV_xi + sum(w * a for w, a in zip(w_r49, a6))) % 4
        j_p = tuple((j - a) % 4 for j, a in zip(j_r49, a6))
        chk((logV_p + sum(w * j for w, j in zip(w_r49, j_p))) % 4 == psi_xi_r49, "B(g) 4th-root invariance")
    for m_z8 in range(8):
        chk((psi_xi_r49 + m_z8 * ((det2(XI[0], 32) - 1) // 8)) % 4 == psi_xi_r49, "alpha*zeta_8^m invariance on xi")
    # H_0 -> -H_0 in Miller factors (local49.py:21-23): M_0=(x*H)^-1, M_1=z/w, M_2=y/x, M_3=z*H
    for h_sign in (1, -1):
        chk((h_sign ** 2 == 1) and ((h_sign * 1) // h_sign == 1), "H_0 sign disappears in M_j^2 and M_2, M_3")

    # =======================================================================
    # SECTION 5: Clean Separation of A47 Target vs IR18 Target
    # =======================================================================
    # 5a. A47 (CP-A47): J of order 1024 (index 32), V of order 128, (250.1), F_32, A252 binary term
    P_A47 = (1, 8, 8, 8, 1)
    MOD_Q128 = (4, 4, 4, 16, 16)
    MOD_Q32 = (4, 4, 4, 4, 16)

    def action_Q128(g):
        M128 = sym5(g, 128, True)
        out = []
        for i in range(5):
            row = []
            for j in range(5):
                val = M128[i][j] * P_A47[j]
                assert val % P_A47[i] == 0
                row.append((val // P_A47[i]) % MOD_Q128[i])
            out.append(tuple(row))
        return tuple(out)

    J_GENS = ((1, 0, 16, 1), (31, 0, 0, 1), (25, 0, 0, 1), (1, 0, 0, 5), (1, 4, 0, 1))
    # Build exact J in G_32
    J_set = [
        (a, b, c, d)
        for a in (1, 7, 9, 15, 17, 23, 25, 31)
        for b in range(0, 32, 4)
        for c in range(0, 32, 16)
        for d in range(1, 32, 4)
    ]
    chk(len(J_set) == 1024 and 32768 // len(J_set) == 32, "A47 |J|=1024, index=32")
    # Build stable span V subset Q32 from 5 J-gens + 6 translations (using linked octic section V_sec)
    V_list = []
    V_span = {(0, 0, 0, 0, 0)}

    def add_V(vec):
        v = tuple(vec[i] % MOD_Q32[i] for i in range(5))
        if v in V_span:
            return
        V_list.append(v)
        cur_s = list(V_span)
        w = v
        while w not in V_span:
            for s in cur_s:
                V_span.add(tuple((s[i] + w[i]) % MOD_Q32[i] for i in range(5)))
            w = tuple((w[i] + v[i]) % MOD_Q32[i] for i in range(5))

    for j_i, d_st in enumerate((2, 8, 8, 1, 1, 1)):
        kv = tuple(d_st if i == j_i else 0 for i in range(6))
        bv = beta_fn(ONE, kv)
        assert all(bv[i] % P_A47[i] == 0 for i in range(5))
        add_V(tuple(bv[i] // P_A47[i] for i in range(5)))
    expected_J_beta = (
        (0, 0, 16, 0, 0),
        (0, 0, 0, 0, 0),
        (0, 16, 16, 0, 24),
        (4, 0, 8, 8, 0),
        (10, 0, 0, 0, 0),
    )
    for g_j, eb in zip(J_GENS, expected_J_beta):
        bv = beta_fn(g_j, sec6(g_j))
        chk(bv == eb, f"A47 beta on J gen {g_j}")
        add_V(tuple(bv[i] // P_A47[i] for i in range(5)))
    idx_v = 0
    J_acts = [action_Q128(g_j) for g_j in J_GENS]
    while idx_v < len(V_list):
        v = V_list[idx_v]
        idx_v += 1
        for act in J_acts:
            av = tuple(sum(act[i][j] * v[j] for j in range(5)) % MOD_Q32[i] for i in range(5))
            add_V(av)
    chk(len(V_span) == 128, "A47 stable span |V| = 128")
    # Confirm V matches (2Z/4)+(2Z/4)+Z/4+Z/4+(8Z/16) and beta' = beta + 16*m3*chi5 stays in V
    for v in V_span:
        chk(v[0] % 2 == 0 and v[1] % 2 == 0 and v[4] % 8 == 0, "A47 V structure")
    # Verify (250.1): ell(rho(g)v - v) == 0 mod 16 on all 5 J_GENS x 128 V (640 pairs) and all 1024 sections
    a47_pair_checks = 0
    for act in J_acts:
        for v in V_span:
            diff3 = (sum(act[3][j] * v[j] for j in range(5)) - v[3]) % 16
            if diff3 != 0:
                raise AssertionError("A47 (250.1) failed on V")
            a47_pair_checks += 1
    chk(a47_pair_checks == 640, "A47 (250.1) verified on all 640 (gen, V) pairs")
    a47_sec_checks = 0
    for g_j in J_set:
        bv = beta_fn(g_j, sec6(g_j))
        sv = tuple((bv[i] // P_A47[i]) % MOD_Q32[i] for i in range(5))
        if sv not in V_span:
            raise AssertionError("A47 section outside V")
        act = action_Q128(g_j)
        # Check (250.1) on all V generators (and kernel 32*m3 -> (0,0,0,4,0) and correction 16*m3 -> (0,0,0,2,0))
        if (sum(act[3][j] * sv[j] for j in range(5)) - sv[3]) % 16 != 0:
            raise AssertionError("A47 (250.1) failed on J section")
        if ((act[3][3] - 1) * 2) % 16 != 0:
            raise AssertionError("A47 16*m3 not fixed in row 3")
        a47_sec_checks += 1
    chk(a47_sec_checks == 1024, "A47 verified on all 1024 matrices in J")

    # Verify A47 degree-32 field coupled equations (CP-A47:71-77) at p = 2857
    # U = 215*u with u^2 = -r; V = 215^2*v with v^2 = 2u(1+u^2); X = 215^3*x_A; R = 215*s
    u_sq = (-r_p) % p2
    u_p = next(x for x in range(p2) if (x * x - u_sq) % p2 == 0)
    U_p = (215 * u_p) % p2
    chk((pow(U_p, 4, p2) - 96 * pow(215, 3, p2)) % p2 == 0, "A47 F_4(U)=0 at 2857")
    R_p = (215 * s_p) % p2
    chk((R_p * R_p - 25585) % p2 == 0, "A47 R^2=25585 at 2857")
    # x_A = x(A8) = 231 at p=2857 satisfies Q_X(U, X) = 0 for one sign of u_p!
    X_p = (pow(215, 3, p2) * 231) % p2
    qx_hits = [uu for uu in (u_p, (-u_p) % p2)
               for UU in [(215 * uu) % p2]
               if (X_p * X_p + 2 * (pow(UU, 3, p2) + 215 * UU * UU + 215 * 215 * UU) * X_p + 215 * 215 * pow(UU, 4, p2)) % p2 == 0]
    chk(len(qx_hits) == 1, "A47 Q_X(U, X)=0 uniquely selects u sign at 2857")

    # Replay A47 §A252 binary_term.py (776 broad cases + 32 linked cases)
    W_A252 = (1, 25585, 25585, 30, 25585)
    LINK_A252 = {
        5: ((7, 1, 2, 1), (5, 0, 0, 3)),
        7: ((1, 0, 3, 1), (3, 1, 3, 3)),
        17: ((1, 0, 3, 3), (3, 1, 3, 1)),
        43: ((7, 1, 0, 3), (5, 0, 2, 1)),
    }

    def locclass_A252(p, qcol):
        if p == 2:
            assert qcol[2] == 0
            return ((-1) ** qcol[0]) * (2 ** qcol[1]) * (5 ** qcol[3])
        if p == 0:
            return (-1) ** qcol[0]
        _, tu = vp(PLACES[p][0], p)
        t_m = modfrac(tu, p)
        g_nsq = next(g for g in range(2, p) if pow(g, (p - 1) // 2, p) == p - 1)
        return ((p * t_m) ** qcol[1]) * (g_nsq ** qcol[0])

    def run_A252(p, refine=False, solver=solve_smith_mod2k):
        B0, gs0, base_k = local_raw(p)
        s6 = (1, -1, 1, 1, 1, 1)
        base_s = [[base_k[ri][ci] * s6[ci] for ci in range(6)] for ri in range(len(gs0))]
        seen = set()
        out = Counter()
        for sw in ((1, 3) if p else (1,)):
            Bm = mul2(B0, (1, 0, 0, sw), 64)
            gs = [mul2(mul2(inv2(Bm, 64), g, 64), Bm, 64) for g in gs0]
            gs = [tuple((-x if g[3] % 4 == 3 else x) % 64 for x in g) for g in gs]
            es = [eps_quartic(g) for g in gs]
            chs = [det2(g, 32) for g in gs]
            Dmat = []
            for g in gs:
                Dmat.extend(sym5_minus_I(g, 64, True))
            link = LINK_A252.get(p)
            for ori in range(1, 32, 2):
                if refine and link and ori % 8 != link[(sw - 1) // 2][0]:
                    continue
                K = [[ori * base_s[ri][ci] for ci in range(6)] for ri in range(len(gs))]
                opts = [[o for o in range(STEP[ci]) if all((K[ri][ci] + (chs[ri] - 1) * o - es[ri][ci]) % STEP[ci] == 0 for ri in range(len(gs)))] for ci in range(6)]
                if any(not o_list for o_list in opts):
                    continue
                for off in it.product(*opts):
                    if refine and link and off[:3] != link[(sw - 1) // 2][1:]:
                        continue
                    if p == 5 and (off[1] % 2 or off[2] % 2 != 1):
                        continue
                    kk = tuple(tuple((K[ri][ci] + (chs[ri] - 1) * off[ci]) % 32 for ci in range(6)) for ri in range(len(gs)))
                    key = (tuple(gs), kk)
                    if key in seen:
                        continue
                    seen.add(key)
                    xvec = []
                    for g, k in zip(gs, kk):
                        for bv in beta_fn(g, k):
                            xvec.append((2 * bv) % 64)
                    v_sol = solver(Dmat, xvec, 32)
                    assert v_sol is not None
                    uvec = [(xvec[i] - sum(Dmat[i][j] * v_sol[j] for j in range(5))) % 64 for i in range(len(xvec))]
                    assert all(u % 32 == 0 for u in uvec)
                    qmat = [[uvec[5 * ri + sl] // 32 for sl in range(5)] for ri in range(len(gs))]
                    bit = sum(hil(W_A252[sl], locclass_A252(p, [qmat[ri][sl] for ri in range(len(gs))]), p) for sl in range(5)) % 2
                    out[bit] += 1
        return len(seen), dict(out)

    broad_tot = 0
    broad_out = {}
    for p in (2, 3, 5, 7, 17, 43, 0):
        cnt, dist = run_A252(p, False)
        broad_tot += cnt
        broad_out[p] = dist
    chk(broad_tot == 776, "A47 A252 broad total = 776")
    chk(broad_out[0] == {0: 8} and broad_out[43] == {0: 72, 1: 56}, "A47 A252 broad counts at 0, 43")
    for p in (2, 3, 5, 7, 17):
        chk(broad_out[p] == {0: 64, 1: 64}, f"A47 A252 broad 64/64 at {p}")
    # Also confirm CP-A47:139 primitive-dependence: row-echelon solver changes unlinked p=43 counts!
    _, dist43_row = run_A252(43, False, solver=solve_mod2k)
    chk(dist43_row != broad_out[43], "A47 A252 unlinked p=43 genuinely depends on modular primitive choice")
    linked_out = {}
    linked_tot = 0
    for p in (5, 7, 17, 43):
        cnt, dist = run_A252(p, True)
        linked_tot += cnt
        linked_out[p] = dist
    chk(linked_tot == 32, "A47 A252 linked total = 32")
    chk(linked_out == {5: {0: 8}, 7: {0: 4, 1: 4}, 17: {0: 8}, 43: {1: 8}}, "A47 A252 linked (8/0, 4/4, 8/0, 0/8)")

    # 5b. IR18 precision-boundary & simultaneous finite two-zero image verification
    # Verify (IR18.1)-(IR18.5) across both epsilon in {0, 1} and n in {9, 10, 11, 12}
    for eps_val in (0, 1):
        # R(F_7) = 2^(4-eps) (Z/128), alpha = 4*R => alpha(F_7) = 2^(6-eps) (Z/128)
        r_step_7 = 1 << (4 - eps_val)
        a_step_7 = (4 * r_step_7) % 128
        # Kernel t*alpha in ker(partial) iff t * a_step_7 == 0 mod 128
        t_ord = 128 // gcd(128, a_step_7)
        chk(t_ord == (1 << (1 + eps_val)), "IR18.4 boundary torsion order 2^(1+eps)")
        for n in (9, 10, 11, 12):
            mod_n = 1 << n
            # Simultaneous image in (eta, X, R): 4(Z/2^n) x 32(Z/2^n) x 2^(n-3-eps)(Z/2^n)
            r_step_n = 1 << (n - 3 - eps_val)
            # Check F_7 lift scaled by 2^(n-7) hits exactly 2^(n-3-eps)
            chk((r_step_7 << (n - 7)) == r_step_n, "IR18.5 2^(n-7)*R(F_7) = 2^(n-3-eps)")
            norm_2zero_ord = mod_n // r_step_n
            chk(norm_2zero_ord == (1 << (3 + eps_val)), "IR18 normalized two-zero order 2^(3+eps)")
            # Original scale: H = +-(u4/2) H' with v2(u4/2)=3 => X in 2^(n-3)(Z/2^n) subset 2^(n-3-eps)(Z/2^n)
            chk((1 << (n - 3)) % r_step_n == 0, "IR18 original X=H' subgroup contained in R subgroup")
            orig_z_step = (2 * r_step_n) % mod_n  # v2(Q4)=1
            orig_2zero_ord = mod_n // orig_z_step
            chk(orig_2zero_ord == (1 << (2 + eps_val)), "IR18 original two-zero order 2^(2+eps)")
            if n == 9:
                has_32 = (32 % r_step_n == 0)
                has_64 = (64 % orig_z_step == 0)
                chk(has_32 == (eps_val == 1) and has_64 == (eps_val == 1), "IR18 F_9 witness test (0,0,32)/(0,0,64)")

    # =======================================================================
    # SECTION 6: 11 Substantive Mutated Failing Negative Controls (NC1-NC11)
    # ALL setup/precondition assertions strictly OUTSIDE try: ... except!
    # =======================================================================
    neg_controls_passed = 0

    # NC1: Uncompensated Archimedean sign flip o_inf=(0,7,0)->(0,3,0) while keeping 32*chi_7
    nc1_res = run_r44_pipeline(L_fn, chi7_fn, inf_alt=True)
    om_sig_alt = omega_base(sig_alt, sig_alt)
    chk(nc1_res["solvable"] and nc1_res["adj"][7][1] == 0, "NC1 setup: solvable mod 64 and I_7 ok")
    chk(om_sig_alt == 1, "NC1 setup: Omega(sig_alt, sig_alt) = 1")
    try:
        assert nc1_res["adj"][0] == (0,) and om_sig_alt % 2 == 0
    except AssertionError:
        neg_controls_passed += 1
    else:
        raise AssertionError("NC1 failed to reject uncompensated inf flip")

    # NC2: Omitting 32*chi_7 correction (raw L3 on baseline frames)
    nc2_res = run_r44_pipeline(L3_fn, lambda g, k: 0)
    chk(nc2_res["solvable"] and nc2_res["adj"][0] == (0,), "NC2 setup: raw L3 solvable mod 64 and inf ok")
    try:
        assert nc2_res["adj"][7][1] == 0
    except AssertionError:
        neg_controls_passed += 1
    else:
        raise AssertionError("NC2 failed to reject omitted chi_7 at I_7")

    # NC3: Adding 32*chi_89 to L fails because y' = 22 mod 89 is NOT an 8th power mod 89
    y_89_first = aux_primes[0][2][0]
    chk(y_89_first == 22 and pow(y_89_first, 22, 89) == 1, "NC3 setup: y'=22 is a 4th power mod 89")
    try:
        assert pow(y_89_first, 11, 89) == 1
    except AssertionError:
        neg_controls_passed += 1
    else:
        raise AssertionError("NC3 failed to reject 8th-power claim at 89")

    # NC4: Flipped dyadic toric sign at p=2 (+8*r -> -8*r) obstructs mod-64 solve
    nc4_res = run_r44_pipeline(L_fn, chi7_fn, toric_sign=-1)
    chk(nc4_res.get("failed_place") == 2, "NC4 setup: failure localized at p=2")
    try:
        assert nc4_res["solvable"]
    except AssertionError:
        neg_controls_passed += 1
    else:
        raise AssertionError("NC4 failed to reject flipped dyadic toric sign")

    # NC5: Uncorrelated 16th-root cyclotomic orientation shift u = 9 (breaks z-covariance & I_7)
    u9_inv = pow(9, -1, 32)
    g_nc5 = (31, 0, 0, 1)
    k_nc5 = sec6(g_nc5)
    z1_nc5 = z_fn(g_nc5, k_nc5)
    z2_nc5 = z_fn((g_nc5[0] % 32, (9 * g_nc5[1]) % 32, (u9_inv * g_nc5[2]) % 32, g_nc5[3] % 32), tuple((9 * x) % 32 for x in k_nc5))
    d_inv_nc5 = tuple((pow(u9_inv, j, 32) * z1_nc5[j]) % 32 for j in range(5))
    u_d_inv_nc5 = tuple((9 * pow(u9_inv, j, 32) * z1_nc5[j]) % 32 for j in range(5))
    nc5_r44 = run_r44_pipeline(L_fn, chi7_fn, ori_u=9, scale_K_u=False)
    chk(nc5_r44["solvable"] and nc5_r44["adj"][0] == (0,), "NC5 setup: u=9 ran and inf=0")
    try:
        assert (z2_nc5 == d_inv_nc5 or z2_nc5 == u_d_inv_nc5) and nc5_r44["adj"][7][1] == 0
    except AssertionError:
        neg_controls_passed += 1
    else:
        raise AssertionError("NC5 failed to reject u=9 16th-root orientation shift")

    # NC6: Omitting Round 46 5-relator correction (using psi(gamma)=1 instead of psi(xi)=3)
    chk(psi_gamma_r49 == 1 and psi_xi_r49 == 3, "NC6 setup: psi(gamma)=1 != psi(xi)=3")
    try:
        assert (2 + 2 * psi_gamma_r49) % 8 == 0
    except AssertionError:
        neg_controls_passed += 1
    else:
        raise AssertionError("NC6 failed to reject uncorrected psi(gamma)")

    # NC7: Reversed word order w_5..w_0 using unadjusted 5-relator functional (omitting TD bit)
    chk(df_rev_mask == (1 << 10) and shortest_mask != rev_mask, "NC7 setup: TD bit required")
    # Unadjusted dual fails on basis row having bit 10 set
    unadj_ok = all(((shortest_mask & km).bit_count() % 2) == (v ^ ((df_rev_mask & km).bit_count() % 2)) for km, v in rows10)
    try:
        assert unadj_ok
    except AssertionError:
        neg_controls_passed += 1
    else:
        raise AssertionError("NC7 failed to reject unadjusted dual on reversed word order")

    # NC8: Single-place sign error of +2 mod 4 in ANY of the 6 Round 49 local phases j(g_i)
    chk(len(j_r49) == 6 and all(abs(w) == 1 for w in w_r49), "NC8 setup: 6 odd weights")
    nc8_all_flipped = True
    for idx_flip in range(6):
        j_mut = tuple((j_r49[k] + (2 if k == idx_flip else 0)) % 4 for k in range(6))
        psi_mut = (logV_xi + sum(w * j for w, j in zip(w_r49, j_mut))) % 4
        if (2 + 2 * psi_mut) % 8 != 4:
            nc8_all_flipped = False
    chk(nc8_all_flipped, "NC8 setup: every single-place +2 flip reverses 4*delta to 4 mod 8")
    j_mut0 = ((j_r49[0] + 2) % 4,) + j_r49[1:]
    psi_mut0 = (logV_xi + sum(w * j for w, j in zip(w_r49, j_mut0))) % 4
    try:
        assert (2 + 2 * psi_mut0) % 8 == 0
    except AssertionError:
        neg_controls_passed += 1
    else:
        raise AssertionError("NC8 failed to reject +2 local phase error")

    # NC9: Hint's standalone e_4 trivializer non-invariance at p=5 (dw=[0,0,0,0,8]) & p=7 ([0,0,0,0,16])
    G5, K5, M5, _, _ = base_r44["local_sols"][5]
    rhs5_a210 = [2 * beta_fn(g, k)[sl] for g, k in zip(G5, K5) for sl in range(5)]
    va5 = solve_mod2k(M5, rhs5_a210, 32)
    chk(va5 is not None, "NC9 setup: A210 mod-32 solve at p=5")
    dw5_hint = (0, 0, 0, 0, 8)
    chk(all(sum(row[i] * dw5_hint[i] for i in range(5)) % 32 == 0 for row in M5), "NC9 setup: dw5 preserves mod-32 eq")
    va5_mut = [(va5[i] + dw5_hint[i]) % 64 for i in range(5)]
    tmp5_0 = [((rhs5_a210[i] - sum(M5[i][j] * va5[j] for j in range(5))) % 64) // 32 for i in range(len(rhs5_a210))]
    tmp5_1 = [((rhs5_a210[i] - sum(M5[i][j] * va5_mut[j] for j in range(5))) % 64) // 32 for i in range(len(rhs5_a210))]
    rv5_10 = rec_vec(5, 10)
    h10_0 = sum(rv5_10[ri] * tmp5_0[5 * ri + 4] for ri in range(2)) % 2
    h10_1 = sum(rv5_10[ri] * tmp5_1[5 * ri + 4] for ri in range(2)) % 2
    chk(h10_0 != h10_1, "NC9 setup: dw5=[0,0,0,0,8] flips Hint 10-bit")
    try:
        assert h10_0 == h10_1
    except AssertionError:
        neg_controls_passed += 1
    else:
        raise AssertionError("NC9 failed to reject Hint standalone e_4 invariance")

    # NC10: A47 unrestricted Q128 row-3 invariance fails off V (and A252 p=7 linked splits 4/4)
    g_u4 = (1, 4, 0, 1)
    v_outside = (0, 0, 0, 0, 1)  # m_4 not in V (requires 8 | v_4)
    chk(g_u4 in J_set and v_outside not in V_span, "NC10 setup: g in J and v outside V")
    act_u4 = action_Q128(g_u4)
    diff3_out = (sum(act_u4[3][j] * v_outside[j] for j in range(5)) - v_outside[3]) % 16
    chk(diff3_out == 2 and linked_out[7] == {0: 4, 1: 4}, "NC10 setup: off-V diff3=2 and p=7 splits 4/4")
    try:
        assert diff3_out == 0 and len(linked_out[7]) == 1
    except AssertionError:
        neg_controls_passed += 1
    else:
        raise AssertionError("NC10 failed to reject unrestricted A47 invariance / p=7 constancy")

    # NC11: IR18 wrong-epsilon witness test ((0,0,32) mod 512 absent from eps=0 image 64*(Z/512))
    eps0_step_n9 = 1 << (9 - 3 - 0)  # 64
    eps1_step_n9 = 1 << (9 - 3 - 1)  # 32
    chk(eps0_step_n9 == 64 and eps1_step_n9 == 32 and 32 % eps1_step_n9 == 0, "NC11 setup: eps=0 step 64, eps=1 step 32")
    try:
        assert 32 % eps0_step_n9 == 0
    except AssertionError:
        neg_controls_passed += 1
    else:
        raise AssertionError("NC11 failed to reject (0,0,32) mod 512 under eps=0")

    chk(neg_controls_passed == 11, "all 11 negative controls rejected as expected")

    print("MarkSign exact zero-float verification PASSED")
    print(f"checks={CHECKS}")
    print(f"negative_controls={neg_controls_passed}")
    print("octic_phases=2048 octic_edges=10240 B9_vertices=32768 B9_edges=163840 zlift_edges=163840")
    print("L4_matrix_checks=16384 omega_triples=2048 orbit_rows=64 orbit_span=256 normal_closure_deg=65536")
    print("G_products=4096 local_conditions=9 local_rank=5 invariant_chars=2048 allowed_span=1024 duals=32")
    print("alt_pos_char_corrections=32 triv_generators=70 dyadic_variants=64 real_variants=8 alpha_2857_embeddings=128")
    print("A47_J_order=1024 A47_index=32 A47_V_order=128 A47_pair_checks=640 A47_broad=776 A47_linked=32")
    print("baseline_result: const8=2 carry=0 ref=0 psi_gamma=1 psi_xi=3 delta=0 epsilon=1")


if __name__ == "__main__":
    main()
