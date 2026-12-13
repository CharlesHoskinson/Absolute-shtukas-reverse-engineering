"""Pass the pinned CP-IR01, CP-IR02 and CP-IR03 directories, in that order."""

import sys
from itertools import product

assert len(sys.argv) == 4
sys.path[:0] = sys.argv[1:]
import check_artin as ir
from tame import TameField, Q, multiply, power, LAMBDA, MU

e = ir.ell
n = e.witness_normal_forms()
ph = e.quadratic_phases()
tau = e.GENERATORS[0]
assert e.MATRIX_BETA[0] == (4, 0, 0, 0, 1)


def scalar(g, beta):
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
    if p in (5, 43):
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
        scalar(f, bi)
        - scalar(ir.matrix_power(i, p), bf)
        - sum(scalar(ir.matrix_power(i, j), bi) for j in range(p))
    )
    value = ir.aligned_term(field, gs, offs, origin, o, sw, z, n)[0]
    assert (value + bi[4]) % 2 == 0
    G = (value + bi[4]) // 2
    residue = (c - (p - 1) * G) % 32
    assert residue in (0, 16)
    return residue // 16


def total(p):
    field = Inertia(p)
    seen = set()
    for scale, o in product((1, 3), range(1, 32, 2)):
        gs = ir.marked_generators(p, scale)
        r, s, lam = field.marked_leads(o)
        if p in (7, 17):
            assert field.equal(r, field.rational(-1))
        ol0 = -field.exact_offset(power(lam, -1), LAMBDA, 8, o) % 8
        om0 = field.exact_offset(s, MU, 2, o)
        o2 = field.exact_offset(field.sqrt_two(o), 2, 2, o)
        for om, ol, z in product(range(om0, 8, 2), (ol0, ol0 + 8), range(2)):
            offs = (o2, ol, om, 0, 0, 0)
            ks = ir.apply_offsets(gs, ir.base_phases(p), o, offs, ph)
            if ks is None:
                continue
            if p in (5, 43):
                mu4 = multiply(
                    power(field.rational(MU), Q(1, 4)), power(field.zeta(4, o), om)
                )
                f = multiply(power(lam, -2), power(field.zeta(8, 1), -1))
                if scale == 1:
                    f = field.negate(f)
                if not field.equal(mu4, f):
                    continue
            seen.add(
                tuple(
                    defect(field, gs, offs, o, z, ks, sw)
                    for sw in range(1 + int(p in (7, 17)))
                )
            )
    assert seen == {{5: (0,), 7: (0, 1), 17: (1, 1), 43: (0,)}[p]}, seen
    print(p, seen.pop())


for p in (5, 7, 17, 43):
    total(p)
