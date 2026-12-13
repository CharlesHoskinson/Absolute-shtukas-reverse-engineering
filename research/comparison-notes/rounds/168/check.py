"""Pass the pinned CP-IR01, CP-IR02 and CP-IR03 directories."""

from fractions import Fraction as Q
from itertools import product
from math import prod, isqrt
from functools import cache
import sys

assert len(sys.argv) == 4
sys.path[:0] = sys.argv[1:]
import check_artin as ir
from tame import MU, LAMBDA, TameField, multiply as mul, divide as div, power

e = ir.ell
ph = e.quadratic_phases()
normal = e.witness_normal_forms()
M = 2**24
pars = (-1, 2, 1 / LAMBDA, MU, 3, 5, 7)


@cache
def decompose(x):
    for b in product(range(2), repeat=7):
        y = Q(x) / prod(Q(u) ** v for u, v in zip(pars, b))
        if y <= 0:
            continue
        r = Q(isqrt(y.numerator), isqrt(y.denominator))
        if r * r == y:
            return r, b
    raise ValueError(x)


@cache
def logs(x):
    v, y = ir.valuation_unit(x, 2)
    y = ir.residue(y, M * 4)
    a = int(y % 4 == 3)
    y = (-1) ** a * y % (4 * M)
    j = 0
    for k in range(24):
        if (pow(5, j, 4 * M) - y) % (8 << k):
            j += 1 << k
    assert pow(5, j, 4 * M) == y
    return a, v, j


def root(x, offs):
    r, b = decompose(x)
    sign = sum(i * j for i, j in zip(b, offs))
    a, v, j = [sum(i * logs(y)[k] for i, y in zip(b, pars)) for k in range(3)]
    z = (-1) ** (sign + a // 2) * r * Q(2) ** (v // 2) * pow(5, j // 2, M)
    u = ir.residue(z, M)
    assert (
        u * u * (-1) ** (a % 2) * 2 ** (v % 2) * 5 ** (j % 2) - ir.residue(Q(x), M)
    ) % M == 0
    return u, (a % 2, v % 2, j % 2)


units = (-1, 2, 3, 5, 7, 17, 43)
swaps = ((0, 2), (0, 4), (1, 2), (1, 3), (1, 5), (1, 6), (2, 5), (4, 5))


def evaluate(scale, o, l, m, beta, flip=False):
    # For the norm cochain use the cyclotomic root regardless of the
    # independent translation convention in the witness.
    t = int(o % 8 in (3, 5))
    assert t == scale // 2
    i = o // 2 % 2
    offs = (i, t, l, m, 0, 0, 0)
    A, sa = root(-1505, offs)
    B, sb = root(21, offs)
    C, sc = root(10965, offs)
    H, sh = root(34, offs)
    assert sa == (1, 0, 0) and sb == sc == (0, 0, 1) and sh == (0, 1, 0)
    H = H * (-1) ** t % M
    A = A * (-1) ** i % M
    R = 10 + 2 * H
    S = C * ((7 - 85 * B + 4 * A) // 2)
    assert R % (M // 16) and S % (M // 16)
    s, sbits = root(MU, offs)
    assert sbits == (0, 0, 0) and s % 128 == 49
    # u0=2*u, determine u mod 64 from its square mod 128.
    (u,) = [j for j in range(1, 64, 4) if (j * j - s * ((1 + s) // 2)) % 128 == 0]
    J = 2 * (1 + s + (-1) ** flip * 2 * u)
    assert J % 32 != 0
    out = []
    for x, h in ((-1, 0), (2, 3)):
        c = [ir.hilbert_two(x, y) for y in units]
        swap = sum(c[i] * c[j] for i, j in swaps) % 2
        xi = ir.hilbert_two(x, R) ^ ir.hilbert_two(x, S) ^ swap ^ int(x == 2)
        assert ir.hilbert_two(x, -1) * ir.hilbert_two(x, 5) == 0
        assert xi == (0 if h == 0 else 1 - t)
        theta = ir.hilbert_two(x, J) ^ ((h == 0) * Z(beta[h]))
        out.append(theta ^ xi)
    return tuple(out)


def sqrt(x):
    return power(x, Q(1, 2))


def Z(b):
    assert b[1] % 8 == b[2] % 8 == 0
    return (b[0] + b[1] // 8 + b[2] // 8) % 2


def tame(p, o, scale, beta, flip=False):
    f = field(p)
    rat = f.rational
    ig = f.zeta(4, o)
    it = f.zeta(4, 1)
    two = f.sqrt_two(o)
    if p == 3:
        lam = mul(rat(Q(-1, 2)), power(f.zeta(8, o), 3), two, (Q(-1, 8), Q(0)))
        r, s = power(lam, -4), rat(1)
        row = rat(2)
    else:
        r, s, _ = f.marked_leads(o)
        col = mul(r, two, ig, it)
        # B8 has Tate parameter omega^scale t^(-scale/4).
        x = mul(rat(Q(-1, 4)), power(f.zeta(8, 1), -scale), (Q(scale, 4) - 1, Q(0)))
        square = power(x, 2)
        fprod = (
            div(square, mul(rat(-4), rat(LAMBDA)))
            if scale == 1
            else div(rat(LAMBDA), mul(rat(-4), square))
        )
        assert f.equal(fprod, s)
        row = mul(two, fprod)
    if flip:
        row = f.negate(row)
    roots = [ig, two, power(r, -1), s, *[sqrt(rat(x)) for x in (3, 5, 7)]]

    def root(x):
        a, b = decompose(x)
        y = mul(rat(a), *[v for v, j in zip(roots, b) if j])
        assert f.equal(power(y, 2), rat(x))
        return y

    delta = f.add(f.add(rat(1), s), r)
    w = sqrt(delta)
    assert f.equal(power(row, 2), mul(delta, f.add(f.add(rat(1), s), f.negate(r))))
    if p != 3:
        assert f.equal(power(col, 2), mul(delta, f.add(f.add(rat(1), f.negate(s)), r)))
    out = []
    for h in [0, 1] if p != 43 else [1]:

        def sign(source, target):
            y = f.action(source, 1 - h, h)
            if f.equal(y, target):
                return 0
            assert f.equal(y, f.negate(target)), (p, source, target, y)
            return 1

        def ch(x):
            return sign(x, x)

        def norm(a, b, x, y, z):
            sa = root(a)
            term = mul(rat(y), sa)
            d = f.add(rat(x), term) if x else term
            if d is None:
                d = div(rat(z * z * b), f.add(rat(x), f.negate(term)))
            u = sqrt(d)
            return sign(div(mul(rat(z), root(b)), u) if ch(sa) else u, u)

        chars = [ch(root(x)) for x in units]
        xi = sum(chars[i] * chars[j] for i, j in swaps) % 2
        for term in [(2, 34, 6, 1, 1), (-1505, 21, 7, 2, 17), (10965, -10965, 0, 1, 1)]:
            xi ^= norm(*term)
        A, B = ch(r), ch(s)
        assert (A, B) == (h, h * int(p != 3))
        theta = sign(div(col, w) if B else w, div(row, w) if A else w) ^ (
            (1 - A) * Z(beta[h])
        )
        out.append(theta ^ xi)
    return tuple(out)


field = cache(TameField)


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
        ol0 = -field.exact_offset(power(lam, -1), LAMBDA, 8, o) % 8
        om0 = field.exact_offset(s, MU, 2, o)
        o2 = field.exact_offset(field.sqrt_two(o), 2, 2, o)
        for om, ol in product(range(om0, 8, 2), (ol0, ol0 + 8)):
            offs = (o2, ol, om, 0, 0, 0)
            ks = ir.apply_offsets(gs, ir.base_phases(p), o, offs, ph)
            if ks is None:
                continue
            if p in (5, 43):
                mu4 = mul(
                    power(field.rational(MU), Q(1, 4)), power(field.zeta(4, o), om)
                )
                f = mul(power(lam, -2), power(field.zeta(8, 1), -1))
                if scale == 1:
                    f = field.negate(f)
                if not field.equal(mu4, f):
                    continue
            yield scale, o, gs, ks, offs


for p in (2, 3, 5, 43):
    seen = set()
    for scale, o, gs, ks, offs in frames(p):
        beta, _, _ = ir.local_witness(gs, ks, normal)

        def pair(flip):
            if p == 2:
                return evaluate(scale, o, *offs[1:3], beta, flip)
            return tame(p, o, scale, beta, flip)

        result = pair(False)
        assert result == {2: (1, scale // 2), 3: (1, 0), 5: (0, 1), 43: (1,)}[p]
        assert pair(True) == (*result[:-1], 1 - result[-1])
        seen.add((scale, result))
    assert {s for s, _ in seen} == ({1} if p == 3 else {1, 3})
    print(p, sorted(seen))
print("Reversing the row sign changes the last entry at every prime.")
