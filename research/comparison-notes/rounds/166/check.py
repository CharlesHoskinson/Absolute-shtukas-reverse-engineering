"""Supply the pinned CP-IR01, CP-IR02, CP-IR03 and CP-IR16 directories."""

from itertools import product
from functools import cache
import sys

assert len(sys.argv) == 5
sys.path[:0] = sys.argv[1:]
import check_artin as ir
import check_projected as cp
from tame import TameField, power, multiply, Q, LAMBDA, MU

e = ir.ell
ph = e.quadratic_phases()
n = e.witness_normal_forms()
S8 = cp.marked_steinberg(ph)


@cache
def matrix(gs):
    rows = []
    weights = []
    for h, g in enumerate(gs):
        for j, row in enumerate(ir.difference_rows(g)):
            # Ordinary strictness uses 32. Prescribe the residual error via 64.
            s = 1 if j >= 1 else 2
            rows.append(tuple(s * x % 64 for x in row))
            weights.append(s)
    return rows, weights, ir.diagonalize([list(r) for r in rows], 64)


ir.MATRIX_MODULUS = 512


def offset(p, gs, V, bits, arg):
    args = [Q(119, 43), arg, -1190, -6020]
    words = [ir.tame_word(a, p) for a in args]
    B = (words[0][0] + sum(w[1] * b for w, b in zip(words, bits))) % 2
    m, k = {5: (-41, -124), 43: (-1, 520)}[p]
    g = ir.matrix_product(ir.matrix_power(gs[0], m), ir.matrix_power(gs[1], k))

    def row(g, j, d):
        x = e.dot(ir.difference_rows(g)[j], V)
        assert x % d == 0
        return x // d

    T = row(g, 3, 8) + row(g, 4, 2)
    U = sum(a * row(h, 3, 4) for a, h in zip(ir.tame_word(30, p), gs))
    return (-T - 2 * U + 32 * B) % 64


def total(p):
    field = TameField(p)
    seen = set()
    for scale, o in product((1, 3), range(1, 32, 2)):
        gs = ir.marked_generators(p, scale)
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
            beta, _, _ = ir.local_witness(gs, ks, n)
            rows, weights, (L, D, R) = matrix(gs)
            possible = []
            offsets = set()
            old = set()
            for bits in product(range(2), repeat=4):
                targets = [0, 1, 0, 0, 0, 0, *bits]
                target = [
                    w * (2 * x - 32 * t)
                    for w, x, t in zip(weights, sum(map(list, beta), []), targets)
                ]
                y = [e.dot(row, target) % 64 for row in L]
                if any(x % d for x, d in zip(y, D)) or any(y[len(D) :]):
                    continue
                V = [e.dot(row, [x // d for x, d in zip(y, D)]) % 64 for row in R]
                assert all(
                    (e.dot(row, V) - x) % 64 == 0 for row, x in zip(rows, target)
                )
                offsets.add(offset(p, gs, V, bits, 2))
                old.add(offset(p, gs, V, bits, 15))
                assert len(R) == 5
                for d, col in zip(list(D) + [64] * (5 - len(D)), zip(*R)):
                    V2 = [v + 64 // d * x for v, x in zip(V, col)]
                    assert all(
                        (e.dot(row, V2) - x) % 64 == 0 for row, x in zip(rows, target)
                    )
                    offsets.add(offset(p, gs, V2, bits, 2))
                possible.append("".join(map(str, bits)))
            assert possible == ["1000", "1001", "1100", "1101"]
            assert len(offsets) == 1 and len(old) == 2 and max(old) - min(old) == 32
            seen.add(scale * o % 16)
    assert seen == {7, 15}
    print(
        p,
        "Inertia 1000,1001,1100,1101. Corrected offsets agree within each frame. Old offsets differ by 32.",
    )


# IR16.5, .12 and .15. Test all quartic values against the marked phases.
for g, (ell, m, j) in ph.items():
    S = S8[g]
    B = g[1] // 2 % 2
    for J in range(4):
        r = 2 * m * m - m + S + J
        if r % 2:
            continue
        z = -4 * J + 8 * (r // 2)
        for a in range(4):
            y3 = m + 4 * a + 8 * j * B
            target = 8 * ((3 * m * m - m) // 2 + S) + 4 * m * m + 16 * J - 4 * y3
            assert (6 * (z + 8 * a) - target) % 32 == 0
            assert (6 * z - target) % 32 == 16 * (a % 2)
print("The old second coordinate fails precisely on odd quartic exponents.")
for p in (5, 43):
    total(p)
