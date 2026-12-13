"""Supply the pinned CP-IR01, CP-IR02, and CP-IR03 directories."""

from itertools import product
from functools import cache
import sys

assert len(sys.argv) == 4
sys.path[:0] = sys.argv[1:]
import check_artin as ir
from tame import Q, LAMBDA, MU, TameField, power, multiply

e = ir.ell
ph = e.quadratic_phases()
n = e.witness_normal_forms()


@cache
def matrix(gs, p):
    rows = []
    weights = []
    for h, g in enumerate(gs):
        for j, row in enumerate(ir.difference_rows(g)):
            # Ordinary strictness uses 32. Prescribe the residual error via 64.
            s = 1 if j >= 2 and (h == 0 or p not in (3, 5, 43)) else 2
            rows.append(tuple(s * x % 64 for x in row))
            weights.append(s)
    return rows, weights, ir.diagonalize([list(r) for r in rows], 64)


def choose(gs, beta, p):
    rows, weights, (L, D, R) = matrix(gs, p)
    target = []
    for h, b in enumerate(beta):
        for j, x in enumerate(b):
            res = (
                (p == 2 and h == 3 and j == 3)
                or (p == 3 and h == 0 and j == 3)
                or (p == 17 and h == 0 and j in (2, 4))
            )
            target.append(weights[len(target)] * (2 * x - 32 * res))
    y = [e.dot(row, target) % 64 for row in L]
    assert all(x % d == 0 for x, d in zip(y, D))
    coeff = [x // d for x, d in zip(y, D)]
    V = tuple(e.dot(row, coeff) % 64 for row in R)
    assert all((e.dot(row, V) - x) % 64 == 0 for row, x in zip(rows, target))
    if p in (2, 3):
        assert tuple(x % 2 for x in V) == (0, 0, 0, 1, 0)
    return V


ir.MATRIX_MODULUS = 512
tau = e.GENERATORS[0]
shift = e.beta_value(tau, (0, 1, 0, 0, 0, 0), n)
assert shift == (4, 0, 0, 0, 1)
args = (Q(119, 43), 2, -1190, -6020)


def word(gs, pair):
    return ir.matrix_product(*(ir.matrix_power(g, k) for g, k in zip(gs, pair)))


def dyadic(x):
    v, u = ir.valuation_unit(x, 2)
    chi = pow(ir.residue(u, 128), -1, 128)
    c2 = ir.hilbert_two(x, 2)
    c5 = v % 2
    d = int(chi % 4 == 3)
    k = next(i for i in range(32) if (-1) ** d * pow(5, i, 128) % 128 == chi)
    assert k % 2 == c2
    return d, k, 0, c5


def row(g, j, d, V):
    r = ir.difference_rows(g)[j]
    assert all(x % d == 0 for x in r)
    return e.dot(r, V) // d


TameField = cache(TameField)


def F0(g):
    a = g[0] % 32
    return next(i for i in range(8) if pow(5, i, 32) == (-1) ** (a % 4 == 3) * a % 32)


def terms(p, scale, o, gs, beta, V, offs, z, full):
    ps = []
    for g, b in zip(gs, beta):
        errors = [2 * x - e.dot(r, V) for x, r in zip(b, ir.difference_rows(g))]
        assert all(x % 32 == 0 for x in errors)
        ps.append([(x // 32) % 2 for x in errors])
    rec = lambda a: dyadic(a) if p == 2 else ir.tame_word(a, p)
    B = sum(e.dot(rec(a), col) for a, col in zip(args, list(zip(*ps))[1:])) % 2
    U = sum(a * row(h, 3, 4, V) for a, h in zip(rec(30), gs))
    T = 0
    G = 0
    if p > 3:
        field = TameField(p)
        r = field.marked_leads(o)[0]
        for sw in range(1 + int(p in (7, 17))):
            root = field.negate(r) if sw else r
            pair = field.artin(field.argument(root)[1])
            g = word(gs, pair)
            W = V
            if sw:
                g = ir.conjugate(g, tau)
                W = [
                    e.dot(r, [x + 2 * y for x, y in zip(V, shift)]) % 64
                    for r in e.primal_rows(ir.inverse(tau, 512))
                ]
            T += row(g, 3, 8, W) + row(g, 4, 2, W)
            if full:
                origin = tuple(-2 * x for x in shift) if sw else (0,) * 5
                F = ir.aligned_term(field, gs, offs, origin, o, sw, z, n)[0]
                b4 = (row(g, 4, 2, W) + 16 * e.dot(pair, [v[4] for v in ps])) % 32
                assert (F + b4) % 2 == 0
                G += (F + b4) % 32
    log = sum(a * F0(h) for a, h in zip(rec(30), gs))
    C = (-T - 2 * U + 32 * (B + int(p == 17 and scale == 3))) % 64
    return C, (C + G + 8 * log) % 64


def frames(p):
    for scale, o in product((1, 3), range(1, 32, 2)):
        gs = ir.marked_generators(p, scale)
        if p <= 3:
            if p == 3 and (scale != 1 or o % 8 != 7):
                continue
            for offs in (
                product(range(2), range(16), range(8))
                if p == 2
                else [(0, 1, 0), (0, 9, 0)]
            ):
                ks = ir.apply_offsets(gs, ir.base_phases(p), o, (*offs, 0, 0, 0), ph)
                if ks is not None:
                    yield scale, o, gs, ks, offs
            continue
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


for p in (2, 3, 5, 7, 17, 43):
    seen = set()
    for scale, o, gs, ks, offs in frames(p):
        beta, _, _ = ir.local_witness(gs, ks, n)
        V = choose(gs, beta, p)
        C, A = terms(p, scale, o, gs, beta, V, offs, 0, True)
        if p in (7, 17):
            assert (C, A) == terms(p, scale, o, gs, beta, V, offs, 1, True)
        rows, w, (L, D, R) = matrix(gs, p)
        test = set()
        for d, col in zip(list(D) + [64] * (5 - len(D)), zip(*R)):
            W = [v + 64 // d * x for v, x in zip(V, col)]
            test.add((terms(p, scale, o, gs, beta, W, offs, 0, False)[0] - C) % 64)
        assert test == {0}
        l, m = offs[1:3]
        s = scale // 2
        h = scale * o // 8 % 2
        label = h if p in (5, 43) else 0
        base = {2: 16, 3: 24, 5: 18, 7: 28, 17: 16, 43: 26}[p] - 16 * label
        bit = {
            2: l // 4 + m // 4 + h,
            3: 1 + o // 8,
            5: s + o // 16,
            7: o // 8 + s * (l // 8),
            17: h,
            43: o // 16 + m // 4 + (1 - s) * (l // 8) + s * (o // 8),
        }[p] % 2
        assert A == base + 32 * bit, (p, scale, o, offs, A, base, bit)
        seen.add((label, bit))
    assert seen == set(product(range(2 if p in (5, 43) else 1), range(2)))
    print(p, "offset formula and vector variation checked")

assert dyadic(30) == (1, 28, 0, 1)
for x, expected in [(15, "1010100"), (2, "0101011"), (30, "1111111")]:
    a, b, c, d = dyadic(x)
    assert b % 2 == c == 0
    assert all(k % 2 == 0 for p in (7, 17) for k in ir.tame_word(x, p))
    assert ir.tame_word(x, 43)[0] == 0
    vector = [a, d, *ir.tame_word(x, 3), *ir.tame_word(x, 5), ir.tame_word(x, 43)[1]]
    assert "".join(str(k % 2) for k in vector) == expected
    print(x, expected)
span = {(0,) * 7}
for x in (-1, 2, 3, 5, 7, 17, 43):
    v = (
        ir.hilbert_two(x, -1),
        ir.hilbert_two(x, 2),
        *[a % 2 for p in (3, 5) for a in ir.tame_log(x, p)],
        ir.tame_word(x, 43)[0] % 2,
    )
    span |= {tuple(a ^ b for a, b in zip(v, w)) for w in span}
assert span == {
    v
    for v in product(range(2), repeat=7)
    if (v[0] ^ v[2] ^ v[4]) == (v[1] ^ v[3] ^ v[5] ^ v[6]) == 0
}
print("The two parity conditions characterize the character shifts.")
