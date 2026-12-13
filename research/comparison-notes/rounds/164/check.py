"""Real and ternary carries. Supply CP-IR01, CP-IR02 and CP-IR03 in that order."""

from itertools import product
from mpmath import iv
import sys

assert len(sys.argv) == 4
sys.path[:0] = sys.argv[1:]
import check_quadratic as e
import check_primitive as ct
import check_artin as ir
from tame import TameField, Q, multiply, power, LAMBDA, MU

n = e.witness_normal_forms()
ph = e.quadratic_phases()


def miller(P, Q, L):
    u, v = Q
    f = 1
    for _ in range(2):
        x, y = P
        m = (3 * x * x - 2 * (1 + L) * x + L) / (2 * y)
        z = m * m + 1 + L - 2 * x
        f = f * f * (v - y - m * (u - x)) / (u - z)
        P = z, m * (x - z) - y
    return f * f * (u - P[0])


def pairing(P, Q, L):
    return miller(P, Q, L) / miller(Q, P, L)


assert pairing(e.A8, e.B8, e.LAMBDA) == e.ZETA
x4, y4 = e.doubled(e.B8)
assert y4 == x4 * (x4 - 1)
iv.dps = 45
L = iv.mpf(96) / 215
R, S = iv.sqrt(L), iv.sqrt(1 - L)


def outer_half(X, sign):
    a, b, c = [iv.sqrt(sign * (X - u)) for u in (0, 1, L)]
    return X + sign * (a * b + b * c + a * c)


X = outer_half(-R, -1)
A = X, iv.mpc(0, iv.sqrt(-X * (X - 1) * (X - L)))
Y = outer_half(1 + S, 1)
B = Y, iv.sqrt(Y * (Y - 1) * (Y - L))
slope = (3 * Y * Y - 2 * (1 + L) * Y + L) / (2 * B[1])
assert slope * (Y - 1 - S) - B[1] > 0
assert X < -R and Y > 1 + S
assert ((Y - 1) ** 2 - (1 - L)) / (2 * B[1]) > 0
omega = pairing(A, B, L)
assert omega.real > 0 and omega.imag < 0
assert X**2 > L and (X - 1) ** 2 > 1 - L
X16 = outer_half(X, -1)
assert X16 < X


def chain(x):
    return (-x - R) ** 2 / (-x)


assert chain(X16) > chain(X) > 0
print("Marked eighth root in quadrant IV. Both radical signs fixed.")


def scalar(g, b):
    R = e.primal_rows(g)
    return (e.dot(R[3], b) - b[3] + 4 * (e.dot(R[4], b) - b[4])) // 8


def stein(a, b):
    j = -a // 2 if b % 2 else 0
    return j - a * (b // 2) + a * b


def real(kl, km, k2, k3, k5, k7, z):
    u = 1 - kl // 2
    k = [-1, k2, k3, k5, k7, km - 2 * u - k7 + 5 * k2 + k3, 0, u, z]
    val = sum(4 * c * k[i] * k[j] for i, j, c in ct.X_TERMS)
    val -= sum(2 * c * k[i] for i, c in ct.M_TERMS)

    def ev(v):
        return e.dot(k, v)

    for arg, cs in ct.STEINBERG_TERMS:
        if arg == "u":
            a, b = u, km - z
        elif arg == "r":
            a, b = u - 1, z
        else:
            a, b = ev(ct.rational_vector(arg)), ev(ct.rational_vector(1 - arg))
        val += 4 * sum(
            c * stein(-l, -m)
            for c, (l, m) in zip(cs, [(a, b), (-a, -1 + b - a), (-b, -1 + a - b)])
        )
    return val % 32


def real_residue(g, k, z):
    k2, kl, km, k3, k5, k7 = k
    b = e.beta_value(tuple(x % 32 for x in g), k, n)
    return (real(kl, km, k2, k3, k5, k7, z) + b[4] + scalar(g, b)) % 32


for g, kl in [((-1, 0, 0, 1), 2), ((-1, 0, 4, 1), 0)]:
    assert ph[tuple(x % 16 for x in g)] == (kl, 0, 0)
    for k2, l, m, k3, k5, k7, z in product(
        [0, 4],
        [kl, kl + 16],
        [0, 8, 16, 24],
        range(0, 8, 2),
        range(0, 8, 2),
        range(0, 8, 2),
        range(2, 16, 4),
    ):
        assert real_residue(g, (k2, l, m, k3, k5, k7), z) == 0
# Deliberately reverse h at the positive embedding.
assert real_residue((-1, 0, 4, 1), (0,) * 6, 0) == 16
print("Both real carries vanish. Reversing the positive-place sign changes the bit.")


def tame_scalar(g, beta):
    rows = e.primal_rows(g)
    v = (0, 0, 0, 1, 4)
    r = [i + 4 * j - k for i, j, k in zip(rows[3], rows[4], v)]
    assert e.dot(r, beta) % 16 == 0
    return e.dot(r, beta) // 8 % 32


class Inertia(TameField):
    def artin(self, monomial):
        # Ask IR3 for the inertia generator of K, independent of its old argument.
        return 0, 1 if self.p in (7, 17) else 2


def defect(field, gs, offs, o, z, ks, sw):
    p = field.p
    f, i = gs
    k, l = ks
    if p in (3, 5, 43):
        i = ir.matrix_power(i, 2)
        l = [2 * v % 32 for v in l]
    assert f[2] % 4 == i[2] % 4 == 0
    origin = (0,) * 5
    if sw:
        f, i = ir.conjugate(f, tau), ir.conjugate(i, tau)
        k = list(k)
        k[1] += p - 1
        # IR3 subtracts a transported local vector. Arrange that it is zero.
        origin = tuple(-2 * x for x in e.MATRIX_BETA[0])
        assert ir.split_transfer(gs[1], origin, n)[1] == (0,) * 5
    bf, bi = [
        e.beta_value(tuple(x % 32 for x in g), v, n) for g, v in zip((f, i), (k, l))
    ]
    c = (
        tame_scalar(f, bi)
        - tame_scalar(ir.matrix_power(i, p), bf)
        - sum(tame_scalar(ir.matrix_power(i, j), bi) for j in range(p))
    )
    value = ir.aligned_term(field, gs, offs, origin, o, sw, z, n)[0]
    assert (value + bi[4]) % 2 == 0
    G = (value + bi[4]) // 2
    residue = (c - (p - 1) * G) % 32
    assert residue in (0, 16)
    return residue // 16


class Three(Inertia):
    def marked_leads(self, o):
        lam = multiply(
            self.rational(Q(-1, 2)),
            power(self.zeta(8, o), 3),
            self.sqrt_two(o),
            (Q(-1, 8), Q(0)),
        )
        return power(lam, -4), (Q(0), Q(0)), lam


field = Three(3)
for o in (7, 15, 23, 31):
    r, s, lam = field.marked_leads(o)

    ol = -field.exact_offset(power(lam, -1), LAMBDA, 8, o) % 8
    om = field.exact_offset(s, MU, 8, o)
    o2 = field.exact_offset(field.sqrt_two(o), 2, 2, o)
    gs = ir.marked_generators(3, 1)
    for l in (ol, ol + 8):
        offs = (o2, l, om, 0, 0, 0)
        ks = ir.apply_offsets(gs, ir.base_phases(3), o, offs, ph)
        roots = ir.unaligned_primitive(field, r, o)[4]
        z = field.offset(field.rational(-1), power(roots[8], 4), 2, o)
        assert ks is not None and z == 1
        assert defect(field, gs, offs, o, z, ks, 0) == 0
        assert defect(field, gs, offs, o, 1 - z, ks, 0) == 1
print("The carry at three vanishes. Reversing the sign of h changes the bit.")
