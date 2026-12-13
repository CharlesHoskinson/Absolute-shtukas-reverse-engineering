"""Use Brox CP-IR01, CP-IR02, CP-IR03 in order."""

from functools import cache
from itertools import product
import sys

assert len(sys.argv) == 4
sys.path[:0] = sys.argv[1:]
import check_artin as ir
from tame import Q, MU, LAMBDA, TameField, multiply, power

ir.MATRIX_MODULUS = 512
e = ir.ell
n = e.witness_normal_forms()
ph = e.quadratic_phases()
tau = e.GENERATORS[0]


def act(g, b):
    return tuple(e.dot(row, b) % 32 for row in e.primal_rows(g))


def c(g, b):
    r = ir.difference_rows(g)
    a = e.dot(r[3], b) + 4 * e.dot(r[4], b)
    assert a % 16 == 0
    return a // 8 % 32


def mul(x, y):
    g, b, h = x
    k, d, t = y
    return (
        ir.matrix_product(g, k),
        tuple((i + j) % 32 for i, j in zip(b, act(g, d))),
        (h + t - c(g, d)) % 32,
    )


one = (e.IDENTITY, (0,) * 5, 0)


def inv(x):
    g, b, h = x
    k = ir.inverse(g, 512)
    d = tuple(-j % 32 for j in act(k, b))
    y = k, d, (c(g, d) - h) % 32
    assert mul(x, y) == mul(y, x) == one
    return y


def exp(x, m):
    if m < 0:
        return exp(inv(x), -m)
    if not m:
        return one
    a = exp(x, m // 2)
    b = mul(a, a)
    return b if m % 2 == 0 else mul(b, x)


class Field(TameField):
    def artin(self, arg):
        return self.pair


@cache
def field(p, a=0, j=0):
    z = Field(p)
    z.pair = (a, j)
    return z


def frames(p):
    for scale, o in product((1, 3), range(1, 32, 2)):
        gs = ir.marked_generators(p, scale)
        field = TameField(p)
        r, s, lam = field.marked_leads(o)
        if p in (7, 17):
            assert field.equal(r, field.rational(-1))
        ol0 = -field.exact_offset(power(lam, -1), LAMBDA, 8, o) % 8
        om0 = field.exact_offset(s, MU, 2, o)
        o2 = field.exact_offset(field.sqrt_two(o), 2, 2, o)
        for om, ol in product(range(om0, 8, 2), (ol0, ol0 + 8)):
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
            yield scale, o, gs, ks, offs


from carry import value


def evaluate(p, sw, o, gs, ks, offs, z):
    T = field(p)
    r = T.marked_leads(o)[0]
    sign = 2 * sw - 1 if p in (7, 17) else 0
    v, k = TameField.artin(T, T.argument(T.negate(r) if sw else r)[1])
    ram = 2 if not sign else 1
    assert k % ram == 0
    origin = tuple(-2 * x for x in e.MATRIX_BETA[0]) if sw else (0,) * 5

    def state(a, j):
        T = field(p, a, j)
        F = ir.aligned_term(T, gs, offs, origin, o, sw, z, n)[0]
        g = ir.matrix_product(ir.matrix_power(gs[0], a), ir.matrix_power(gs[1], j))
        if sw:
            g = ir.conjugate(g, tau)
        chi = pow(p, a, 32)
        m = [
            (
                (a1 + sw * (p - 1) * int(h == 1))
                * ((pow(p, a, 32 * (p - 1)) - 1) // (p - 1))
                + chi * j * a2
            )
            % 32
            for h, (a1, a2) in enumerate(zip(*ks))
        ]
        b = e.beta_value(tuple(x % 32 for x in g), m, n)
        assert (F + b[4]) % 2 == 0
        G = (F + b[4]) // 2 % 16
        return g, b, value(p, sign, a, j) - G

    f = state(1, 0)
    i = state(0, ram)

    def test(a, j):
        x = mul(exp(f, a), exp(i, j // ram))
        ideal = state(a, j)
        assert x[:2] == ideal[:2]
        d = (x[2] - ideal[2]) % 32
        assert d in (0, 16), (p, a, j, d)
        return d // 16

    assert mul(f, i) == mul(exp(i, p), f)
    reduced = (v % 2, k % (2 * ram))
    d = test(v, k) ^ test(*reduced)
    # Directly change both generator lifts by 16.
    f = f[0], f[1], f[2] + 16
    i = i[0], i[1], i[2] + 16
    assert test(v, k) ^ test(*reduced) == d
    return d


def signbit(p, scale, o, sw):
    T = field(p)
    r, s, _ = T.marked_leads(o)
    sigma = 1 if scale == 1 else -1
    # f1(A8) has leading term sigma*i_t*sqrt(2)_t.
    h = multiply(T.rational(sigma), T.zeta(4, o), T.zeta(4, 1), T.sqrt_two(1))
    assert T.equal(h, T.negate(T.sqrt_two(1)))
    actual = multiply(s, power(h, -1)) if sw else h
    z = T.argument(T.negate(r) if sw else r)[0]
    assert T.equal(power(actual, 2), z)
    return T.offset(actual, power(z, Q(1, 2)), 2, o)


for p in (5, 43, 7, 17):
    seen = set()
    for scale, o, gs, ks, offs in frames(p):
        l, m = offs[1:3]
        u = scale // 2
        h = scale * o // 8 % 2
        ds = []
        for sw in range(1 + int(p in (7, 17))):
            z = signbit(p, scale, o, sw) if p in (7, 17) else 0
            d = evaluate(p, sw, o, gs, ks, offs, z)
            if p in (7, 17):
                assert z == sw ^ int(p == 17)
                flipped = evaluate(p, sw, o, gs, ks, offs, 1 - z)
                assert d ^ flipped == int(p == 7 and sw == 1)
            ds.append(d)
        expected = {
            5: [1 + m // 4 + h],
            43: [1],
            7: [u, 1 + u],
            17: [l // 4 + l // 8, 1 + h + l // 8],
        }[p]
        assert ds == [x % 2 for x in expected]
        if p == 17:
            assert ds[0] ^ ds[1] == o // 8 % 2
        seen.add((scale, scale * o % 32))
    assert seen == set(product((1, 3), range(7 if p in (5, 43) else 1, 32, 8)))
    print(p, "verified local reductions and lift variation")

for J in (7, 15, 23, 31):
    L = J // 8 % 2
    o43 = J * pow(3, -1, 32) % 32
    split = (-J) % 32
    for l, m, n, r in product(range(2), repeat=4):
        bits = (
            l + m + L,
            1 + L,
            J // 16,
            split // 8,
            split // 8,
            o43 // 16 + r + o43 // 8,
        )
        delta = (1 + n + L, 1, 1, split // 8)
        assert (L + sum(bits) + sum(delta)) % 2 == (l + m + n + r) % 2
print("All four common orientations give the four-offset expression.")
