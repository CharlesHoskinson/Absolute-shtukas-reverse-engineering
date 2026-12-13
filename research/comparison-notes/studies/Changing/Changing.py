"""Changing: Exact stdlib verifier for two-cycle alternating q-Witt planes.

Pure Python standard library only (int, fractions.Fraction, math.gcd, itertools).
Zero floating-point arithmetic is used in any computation or assertion.
"""

from fractions import Fraction
from functools import lru_cache
import math
import time


# =============================================================================
# Core exact q-Witt, cyclotomic, and local-ring primitives
# =============================================================================

def phi_pk(p, i):
    """Rank of O_i = Z_p[q] / Phi_{p^i}(q), with phi_pk(p, 0) = 1."""
    return 1 if i == 0 else (p - 1) * (p ** (i - 1))


def phi_ell(ell, depth):
    """Degree f = phi(ell^depth) of the unramified ring U = Z_p[zeta_{ell^depth}]."""
    if depth == 0:
        return 1
    return (ell - 1) * (ell ** (depth - 1))


@lru_cache(maxsize=None)
def q_power(p, i, exp):
    """Sparse representation of q^exp mod Phi_{p^i}(q) as [(idx, sign), ...]."""
    if i == 0:
        return ((0, 1),)
    period = p ** i
    r = exp % period
    m = p ** (i - 1)
    deg = (p - 1) * m
    if r < deg:
        return ((r, 1),)
    t = r - deg
    return tuple((s * m + t, -1) for s in range(p - 1))


def image_length(rows, p, prec):
    """Z_p-length of (span(rows) + p^prec Z_p^N) / p^prec Z_p^N via exact pivots."""
    if not rows:
        return 0
    mod = p ** prec
    mat = [[x % mod for x in row] for row in rows]
    ncols = len(mat[0])
    r = 0
    total = 0
    for level in range(prec):
        div = p ** level
        pdiv = p * div
        while r < len(mat):
            piv = None
            for i in range(r, len(mat)):
                row_i = mat[i]
                for c in range(ncols):
                    if row_i[c] % pdiv != 0:
                        piv = (i, c)
                        break
                if piv is not None:
                    break
            if piv is None:
                break
            i, c = piv
            mat[r], mat[i] = mat[i], mat[r]
            inv = pow((mat[r][c] // div) % mod, -1, mod)
            mat[r] = [(x * inv) % mod for x in mat[r]]
            piv_row = mat[r]
            for k in range(r + 1, len(mat)):
                t = mat[k][c] // div
                if t:
                    rk = mat[k]
                    mat[k] = [(a - t * b) % mod for a, b in zip(rk, piv_row)]
            total += prec - level
            r += 1
    return total


def eliminate(rows, images, p, height, modulus):
    """Simultaneously eliminate generators and images through p^(height-1)."""
    rows = [list(row) for row in rows]
    images = [list(row) for row in images]
    start = 0
    for level in range(height):
        divisor = p ** level
        pdiv = p * divisor
        while start < len(rows):
            pivot = None
            for i in range(start, len(rows)):
                im_i = images[i]
                for a, x in enumerate(im_i):
                    if x % pdiv:
                        pivot = (i, a)
                        break
                if pivot is not None:
                    break
            if pivot is None:
                break
            i, a = pivot
            rows[start], rows[i] = rows[i], rows[start]
            images[start], images[i] = images[i], images[start]
            z = pow((images[start][a] // divisor) % modulus, -1, modulus)
            rows[start] = [(x * z) % modulus for x in rows[start]]
            images[start] = [(x * z) % modulus for x in images[start]]
            rs, is_ = rows[start], images[start]
            for k in range(start + 1, len(rows)):
                t = images[k][a] // divisor
                if t:
                    rows[k] = [(x - t * y) % modulus for x, y in zip(rows[k], rs)]
                    images[k] = [(x - t * y) % modulus for x, y in zip(images[k], is_)]
            start += 1
    return rows[:start], rows[start:]


def power_ring_table(p, e, u_coeffs, max_exp, mod):
    """Precompute pi^k in C = U[pi] / (pi^e - p * sum u_b pi^b) mod p^prec."""
    assert len(u_coeffs) == e and u_coeffs[0] % p != 0
    tab = [(1,) + (0,) * (e - 1)]
    for _ in range(max_exp):
        prev = tab[-1]
        nxt = [0] + list(prev[:-1])
        top = prev[-1]
        if top:
            for k, uk in enumerate(u_coeffs):
                if uk:
                    nxt[k] += top * p * uk
        tab.append(tuple(x % mod for x in nxt))
    return tab


def eisenstein_different(p, e, u_coeffs):
    """Exact pi-valuation d of the relative different of pi^e = p * sum u_b pi^b."""
    assert len(u_coeffs) == e and u_coeffs[0] % p != 0
    def nu_p(x):
        assert x != 0
        c = 0
        while x % p == 0:
            x //= p
            c += 1
        return c
    terms = [e - 1 + e * nu_p(e)]
    for b in range(1, e):
        if u_coeffs[b] != 0:
            terms.append(e + b - 1 + e * nu_p(b * u_coeffs[b]))
    return min(terms)


def extend_elem(x, deg, f):
    """Embed element of C (length e*f) into C' = C[pi'] with pi'^deg = pi."""
    out = []
    for b in range(0, len(x), f):
        out.extend(x[b:b + f])
        out.extend([0] * (f * (deg - 1)))
    return tuple(out)


def extend_chart(ch, deg, f):
    """Embed an (n-r) x r integral Grassmann chart along pi'^deg = pi."""
    return [[extend_elem(x, deg, f) for x in row] for row in ch]


def direct_two_cycle(p, ell, depth, e, u_coeffs, n, r, j, chart0, chart1):
    """Compute E_j(W; K) directly from q-Witt ghost generators M_j(C)^n -> prod Pi_{W_h}.

    Bottom-anchored two-cycle: ghost h has plane chart_{h % 2}.
    """
    f = phi_ell(ell, depth)
    assert f == 1 or len({pow(p, a, ell ** depth) for a in range(f)}) == f
    prec = j + 3
    mod = p ** prec
    max_exp = (e - 1) * (p ** j) + e
    ptab = power_ring_table(p, e, u_coeffs, max_exp, mod)
    d = n - r
    qcoeffs = []
    for ch in (chart0, chart1):
        qc = [
            [
                tuple(-x for x in ch[t][s]) if s < r else
                (int(s - r == t),) + (0,) * (f * e - 1)
                for s in range(n)
            ]
            for t in range(d)
        ]
        qcoeffs.append(qc)

    @lru_cache(maxsize=None)
    def basis(ph, s, a, b):
        out = [0] * (f * e * d)
        qc = qcoeffs[ph]
        for t in range(d):
            for idx, x in enumerate(qc[t][s]):
                if not x:
                    continue
                ib, ia = divmod(idx, f)
                for z, sign in q_power(ell, depth, ia + a):
                    for y, v in enumerate(ptab[ib + b]):
                        out[(t * e + y) * f + z] += sign * v * x
        return tuple(v % mod for v in out)

    full = d * e * f * (p ** j)
    rows = []
    for i in range(j + 1):
        p_ji = p ** (j - i)
        for q_idx in range(phi_pk(p, i)):
            for s in range(n):
                for a in range(f):
                    for b in range(e):
                        row = [0] * full
                        for h in range(i + 1):
                            shift = (p ** (h - 1)) if h else 0
                            v = p ** (i - h)
                            coeff = basis(h % 2, s, a * v, b * v)
                            for z, sign in q_power(p, h, q_idx):
                                off = (shift + z) * d * e * f
                                sc = sign * p_ji
                                for pos, x in enumerate(coeff):
                                    if x:
                                        row[off + pos] += sc * x
                        rows.append(row)
    c_j = (p ** j - 1) // (p - 1)
    return d * e * f * c_j - j * full + image_length(rows, p, j)


def recursion_two_cycle(p, ell, depth, e, u_coeffs, n, r, j, chart0, chart1, top_phase):
    """Exact two-phase descending elimination computing delta_a^(top_phase) for 0 <= a <= j."""
    f = phi_ell(ell, depth)
    assert f == 1 or len({pow(p, a, ell ** depth) for a in range(f)}) == f
    c = int(e > 1)
    while e > 1 and (p ** c) * (p - 1) < e * (c * (p - 1) + 1):
        c += 1
    precision = j + c + 3
    mod = p ** precision
    max_exp = (e - 1) * (p ** max(c, 1)) + e
    ptab = power_ring_table(p, e, u_coeffs, max_exp, mod)
    d = n - r
    qcoeffs = []
    for ch in (chart0, chart1):
        qc = [
            [
                tuple(-x for x in ch[t][s]) if s < r else
                (int(s - r == t),) + (0,) * (f * e - 1)
                for s in range(n)
            ]
            for t in range(d)
        ]
        qcoeffs.append(qc)

    def basis(ph, s, a, b):
        out = [0] * (f * e * d)
        qc = qcoeffs[ph]
        for t in range(d):
            for idx, x in enumerate(qc[t][s]):
                if not x:
                    continue
                ib, ia = divmod(idx, f)
                for z, sign in q_power(ell, depth, ia + a):
                    for y, v in enumerate(ptab[ib + b]):
                        out[(t * e + y) * f + z] += sign * v * x
        return tuple(v % mod for v in out)

    positions = [(-1, 0, s, a) for s in range(n) for a in range(f)]
    positions += [
        (l, b, s, a)
        for l in range(c) for b in range(1, e) for s in range(n) for a in range(f)
    ]
    size = len(positions)
    index = {x: i for i, x in enumerate(positions)}
    projections = [[], []]
    shifts = []
    for l, b, s, a in positions:
        k = max(0, l)
        pk = p ** k
        pck = p ** (c - k)
        for ph in (0, 1):
            projections[ph].append([
                (pck * x) % mod for x in basis(ph, s, a * pk, b * pk)
            ])
        if l < 0:
            shifts.append([(index[-1, 0, s, z], sign) for z, sign in q_power(ell, depth, p * a)])
        elif l + 1 < c:
            shifts.append([(index[l + 1, b, s, a], p)])
        else:
            shifts.append([])

    def fresh(level):
        pl = p ** level
        return [
            [pl if i == t else 0 for t in range(size)]
            for i, key in enumerate(positions) if key[0] <= 0
        ]

    def project(ph, x):
        row = [0] * (f * e * d)
        proj_ph = projections[ph]
        for i, v in enumerate(x):
            if v:
                for t, y in enumerate(proj_ph[i]):
                    row[t] += v * y
        return [v % mod for v in row]

    def shifted(x):
        row = [0] * size
        for i, v in enumerate(x):
            if v:
                for t, y in shifts[i]:
                    row[t] += v * y
        return [v % mod for v in row]

    rows = fresh(0)
    deltas = []
    for level in range(j + 1):
        ph = (top_phase - level) % 2
        ims = [project(ph, x) for x in rows]
        deltas.append(image_length(ims, p, level + c))
        if level == j:
            break
        pivots, others = eliminate(rows, ims, p, level + c + 1, mod)
        nxt = fresh(level + 1)
        nxt.extend(shifted(x) for x in others)
        nxt.extend(shifted([p * y for y in x]) for x in pivots)
        rows, _ = eliminate(nxt, nxt, p, precision, mod)
    return deltas


def E_and_Delta_from_deltas(p, d0, d1, jmax):
    """Compute E_1..E_jmax and Delta_1..Delta_jmax from two-phase delta sequences."""
    Es = []
    for j in range(1, jmax + 1):
        ds = d0 if (j % 2 == 0) else d1
        E = sum(phi_pk(p, j - a) * ds[a] for a in range(j + 1))
        Es.append(E)
    Deltas = [Es[0]] + [Es[k] - Es[k - 1] for k in range(1, jmax)]
    # Verify exact cross-coupled top-defect formula for every j
    for j in range(1, jmax + 1):
        top_ds = d0 if (j % 2 == 0) else d1
        opp_ds = d1 if (j % 2 == 0) else d0
        cross = sum(phi_pk(p, j - a) * (top_ds[a] - opp_ds[a - 1]) for a in range(1, j + 1))
        assert Deltas[j - 1] == cross
    return Es, Deltas


# =============================================================================
# Exact DVR ring arithmetic over C = U[pi] / (pi^e = p * u(pi)) for IR71 recursion
# =============================================================================

def make_ring_ops(p, ell, depth, e, u_coeffs, prec):
    f = phi_ell(ell, depth)
    dim = e * f
    mod = p ** prec
    ptab = power_ring_table(p, e, u_coeffs, 2 * e, mod)
    zero = (0,) * dim
    one = (1,) + (0,) * (dim - 1)

    def add(a, b):
        return tuple((x + y) % mod for x, y in zip(a, b))

    def sub(a, b):
        return tuple((x - y) % mod for x, y in zip(a, b))

    def scale(c, a):
        return tuple((c * x) % mod for x in a)

    def mul(a, b):
        out = [0] * dim
        for i, x in enumerate(a):
            if not x:
                continue
            bi, ai = divmod(i, f)
            for j, y in enumerate(b):
                if not y:
                    continue
                bj, aj = divmod(j, f)
                for y_deg, pv in enumerate(ptab[bi + bj]):
                    if pv:
                        for z, s in q_power(ell, depth, ai + aj):
                            out[y_deg * f + z] += x * y * pv * s
        return tuple(v % mod for v in out)

    def power(a, exp):
        res, base = one, a
        while exp:
            if exp & 1:
                res = mul(res, base)
            base = mul(base, base)
            exp >>= 1
        return res

    def val_pi(a):
        best = e * prec
        for i, x in enumerate(a):
            if x:
                b = i // f
                v = b
                t = x
                while t % p == 0:
                    t //= p
                    v += e
                if v < best:
                    best = v
        return best

    def mul_pi_inv(a):
        """Divide a (with val_pi(a) >= 1) by pi, using pi^e = p * u(pi)."""
        # a = a_0 + pi * a_rest; since val_pi(a) >= 1, p | a_0.
        # Note 1/pi = pi^{e-1} / (p * u(pi)), so a_0 / pi = (a_0 / p) * pi^{e-1} * u(pi)^{-1}.
        # Easier: shift positive pi powers down by 1, and handle constant block via u_inv!
        a0 = tuple(a[i] if i < f else 0 for i in range(dim))
        for i in range(f):
            assert a0[i] % p == 0
        a0_div_p = tuple((a0[i] // p) if i < f else 0 for i in range(dim))
        shifted = list(a[f:]) + [0] * f
        if any(a0_div_p):
            term = mul(mul(a0_div_p, pi_em1), u_inv)
            return add(tuple(shifted), term)
        return tuple(shifted)

    # Precompute u(pi)^{-1} and pi^{e-1}
    pi_em1 = tuple(int(i == (e - 1) * f) for i in range(dim))
    u_elem = tuple(u_coeffs[i // f] if (i % f == 0) else 0 for i in range(dim))

    def inv_unit(w):
        assert val_pi(w) == 0
        # w^{p^f - 2} is inverse of w mod pi
        b = power(w, (p ** f) - 2)
        step = 1
        while step < prec * e:
            b = mul(b, sub(scale(2, one), mul(w, b)))
            step *= 2
        return b

    u_inv = inv_unit(u_elem)

    def shift_pi(a, k):
        res = a
        for _ in range(k):
            res = mul_pi_inv(res)
        return res

    def divide(x, y):
        k = val_pi(y)
        assert val_pi(x) >= k
        return mul(shift_pi(x, k), inv_unit(shift_pi(y, k)))

    return zero, one, add, sub, scale, mul, power, val_pi, divide


def ir71_two_cycle_binary_digits(p, ell, depth, e, u_coeffs, y0, y1, j):
    """Exact cross-coupled IR71 binary digits d_a^(0), d_a^(1) and valuations q_a^(0), q_a^(1)."""
    prec = j + 5 + j * (j + 1) // 2
    zero, one, add, sub, scale, mul, power, val_pi, divide = make_ring_ops(
        p, ell, depth, e, u_coeffs, prec
    )
    ys = [y0, y1]
    qs = [[0], [0]]
    for sigma in (0, 1):
        rows = [(scale(-1, ys[(sigma - h) % 2]), one) for h in range(j + 1)]
        for a in range(1, j + 1):
            x0, z0 = rows[0]
            if val_pi(z0) <= val_pi(x0):
                ratio = scale(-1, divide(x0, z0))
                nxt = [
                    (add(xh, mul(zh, power(ratio, p ** (h + 1)))), scale(p, zh))
                    for h, (xh, zh) in enumerate(rows[1:])
                ]
            else:
                ratio = scale(-1, divide(z0, x0))
                nxt = [
                    (add(zh, mul(xh, power(ratio, p ** (h + 1)))), scale(p, xh))
                    for h, (xh, zh) in enumerate(rows[1:])
                ]
            rows = nxt
            qs[sigma].append(min(val_pi(rows[0][0]), val_pi(rows[0][1])))
    # Cross-coupled digits: d_a^(sigma) = 1 + (q_{a-1}^(1-sigma) - q_a^(sigma)) / e
    ds = [
        [Fraction(e + qs[1 - sigma][a - 1] - qs[sigma][a], e) for a in range(1, j + 1)]
        for sigma in (0, 1)
    ]
    for sigma in (0, 1):
        for val in ds[sigma]:
            assert 0 <= val <= 1
    return qs, ds


def min_Delta_and_E_from_digits(p, d0, d1, jmax):
    """Exact minimum normalized Delta_i/(ef) and E_j/(ef*p^j) over K-bar from cross-coupled digits."""
    min_Deltas = []
    min_Es = []
    running = Fraction(0)
    for i in range(1, jmax + 1):
        ds = d0 if (i % 2 == 0) else d1
        di = sum(phi_pk(p, i - a) * ds[a - 1] / (p ** a) for a in range(1, i + 1))
        min_Deltas.append(di)
        running += di
        min_Es.append(running / (p ** i))
    return min_Deltas, min_Es


# =============================================================================
# F_2-rank helper for repaired Degree.md layer-indexed subspaces V_{h, a}
# =============================================================================

def gf2_rank(rows):
    piv = {}
    for row in rows:
        x = 0
        for idx, bit in enumerate(row):
            if bit & 1:
                x |= 1 << idx
        while x:
            bl = x.bit_length()
            if bl not in piv:
                piv[bl] = x
                break
            x ^= piv[bl]
    return len(piv)


def layer_indexed_G_proj(ell, depth, chart0, chart1, j):
    """Compute layer-indexed d_{h, j-h}, g_{h, a}, G_proj, and dim(W_0 cap phi(V_{1, j-1}))."""
    f = phi_ell(ell, depth)
    charts = [chart0, chart1]
    m = len(chart0)
    r = len(chart0[0])

    def span_dim(layer_list):
        """F_2-dim divided by f of sum_{(a_pow, ph)} phi^{a_pow}(bar W_ph)."""
        vecs = []
        for a_pow, ph in layer_list:
            ch = charts[ph]
            for col_idx in range(r):
                top = [[1 if col_idx == t else 0] + [0] * (f - 1) for t in range(r)]
                col = top + [list(row[col_idx]) for row in ch]
                for s in range(f):
                    vec = []
                    for entry in col:
                        v = [0] * f
                        for t, coeff in enumerate(entry):
                            if coeff & 1:
                                for u_idx, sign in q_power(ell, depth, t * (2 ** a_pow) + s):
                                    v[u_idx] ^= (sign & 1)
                        vec.extend(v)
                    vecs.append(vec)
        rk = gf2_rank(vecs)
        assert rk % f == 0
        return rk // f

    d_h = {}
    for h in range(j + 1):
        # V_{h, j-h} = bar W_h + phi(bar W_{h+1}) + ... + phi^{j-h}(bar W_j)
        layers = [(t, (h + t) % 2) for t in range(j - h + 1)]
        d_h[h] = span_dim(layers)
    assert d_h[j] == r
    G_proj = sum(phi_pk(2, h) * (d_h[h] - r) for h in range(j))
    slack = r - (d_h[0] - d_h[1])
    assert slack >= 0
    # Also compute bottom-layer-only g_{0, a} for naive comparison
    d_0_steps = [span_dim([(t, t % 2) for t in range(a + 1)]) for a in range(j + 1)]
    g_0 = [d_0_steps[a] - d_0_steps[a - 1] for a in range(1, j + 1)]
    G_naive0 = sum((2 ** (j - a)) * g_0[a - 1] for a in range(1, j + 1))
    return G_proj, slack, d_h, G_naive0


# =============================================================================
# Main verification suite
# =============================================================================

def main():
    t0_ns = time.monotonic_ns()
    counts = {
        "module1_direct_vs_recursion": 0,
        "module1_telescoping_checks": 0,
        "module2_depth1_checks": 0,
        "module2_tame_equality_checks": 0,
        "module3_gauge_matrix_checks": 0,
        "module3_u2_closed_form_checks": 0,
        "module3_eisenstein_cost_checks": 0,
        "module4_ir71_direct_attainment": 0,
        "module4_fractional_sep_checks": 0,
        "module5_period4_checks": 0,
        "module6_degree_repaired_checks": 0,
        "module6_ir71_trace_checks": 0,
        "negative_controls_caught": 0,
    }

    # -------------------------------------------------------------------------
    # MODULE 1: Direct ghost matrix vs two-phase descending elimination
    # -------------------------------------------------------------------------
    m1_cases = [
        # (p, ell, depth, e, u_coeffs, n, r, j, chart0, chart1)
        (2, 2, 0, 1, [1], 2, 1, 4, [[(0,)]], [[(1,)]]),
        (2, 2, 0, 1, [1], 2, 1, 4, [[(0,)]], [[(2,)]]),
        (2, 2, 0, 1, [1], 2, 1, 4, [[(1,)]], [[(5,)]]),
        (2, 2, 0, 2, [1, 0], 2, 1, 3, [[(0, 0)]], [[(1, 0)]]),
        (2, 2, 0, 2, [1, 1], 2, 1, 3, [[(0, 0)]], [[(0, 1)]]),
        (2, 2, 0, 2, [1, 0], 2, 1, 3, [[(0, 1)]], [[(0, 0)]]),
        (2, 2, 0, 3, [1, 0, 0], 2, 1, 3, [[(0, 0, 0)]], [[(0, 1, 0)]]),
        (2, 2, 0, 4, [1, 0, 0, 0], 2, 1, 3, [[(0, 0, 0, 0)]], [[(1, 0, 0, 0)]]),
        (2, 2, 0, 4, [1, 1, 0, 0], 2, 1, 3, [[(0, 0, 0, 0)]], [[(2, 0, 0, 0)]]),
        (2, 3, 1, 1, [1], 2, 1, 3, [[(0, 1)]], [[(-1, -1)]]),
        (2, 3, 1, 1, [1], 2, 1, 3, [[(0, 1)]], [[(1, -1)]]),
        (2, 3, 1, 1, [1], 2, 1, 3, [[(0, 0)]], [[(0, 1)]]),
        (2, 3, 1, 2, [1, 0], 2, 1, 3, [[(0, 0, 0, 0)]], [[(0, 1, 0, 0)]]),
        (2, 3, 1, 3, [1, 0, 0], 2, 1, 2, [[(0, 1, 0, 0, 0, 0)]], [[(2, 1, 0, 0, 0, 0)]]),
        (2, 5, 1, 1, [1], 2, 1, 4, [[(0, 1, 0, 0)]], [[(0, 0, 1, 0)]]),
        (2, 5, 1, 1, [1], 2, 1, 4, [[(0, 1, 0, 0)]], [[(0, 0, 0, 1)]]),
        (2, 5, 1, 3, [1, 0, 0], 2, 1, 3, [[(0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0)]], [[(0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0)]]),
        (2, 5, 1, 4, [1, 0, 0, 0], 2, 1, 3, [[(0, 1) + (0,) * 14]], [[(0, 0, 0, 1) + (0,) * 12]]),
        (2, 3, 1, 1, [1], 3, 1, 3, [[(0, 1)], [(1, 0)]], [[(0, 0)], [(0, 1)]]),
        (2, 3, 1, 1, [1], 3, 2, 3, [[(0, 1), (1, 0)]], [[(1, 0), (0, 1)]]),
        (3, 2, 0, 1, [1], 2, 1, 2, [[(0,)]], [[(1,)]]),
        (3, 2, 0, 2, [1, 0], 2, 1, 2, [[(0, 0)]], [[(0, 1)]]),
        (3, 2, 2, 1, [1], 2, 1, 2, [[(0, 1)]], [[(0, -1)]]),
    ]
    for p, ell, depth, e, u_coeffs, n, r, jmax, ch0, ch1 in m1_cases:
        f = phi_ell(ell, depth)
        d0 = recursion_two_cycle(p, ell, depth, e, u_coeffs, n, r, jmax, ch0, ch1, 0)
        d1 = recursion_two_cycle(p, ell, depth, e, u_coeffs, n, r, jmax, ch0, ch1, 1)
        Es_rec, Deltas_rec = E_and_Delta_from_deltas(p, d0, d1, jmax)
        for j in range(1, jmax + 1):
            E_dir = direct_two_cycle(p, ell, depth, e, u_coeffs, n, r, j, ch0, ch1)
            assert E_dir == Es_rec[j - 1]
            c_j = (p ** j - 1) // (p - 1)
            assert 0 <= E_dir <= e * f * min(r, n - r) * c_j
            assert (E_dir == 0) == (Deltas_rec[j - 1] == 0)
            counts["module1_direct_vs_recursion"] += 1
            counts["module1_telescoping_checks"] += 1

    # -------------------------------------------------------------------------
    # MODULE 2: Exact depth-1 closed form, chart normalization, and field cost
    # -------------------------------------------------------------------------
    # Verify Binary Chart Normalization over P^1(F_4): GL_2(Z_2) places every pair
    # of distinct lines in a single integral binary chart <(1, y_0)>, <(1, y_1)>.
    # Representative points of P^1(F_4) = {(1, y) : y in F_4} U {(0, 1)}:
    # 3 elements of GL_2(F_2) moving [0:1], [1:0], [1:1] to infinity [0:1]:
    gl2_f2_charts = [
        ((1, 0), (0, 1)),  # infinity stays [0:1]
        ((0, 1), (1, 0)),  # swaps [1:0] <-> [0:1]
        ((1, 1), (0, 1)),  # sends [1:1] -> [0:1]
    ]
    f4_pts = [(1, a) for a in range(4)] + [(0, 1)]  # a in {0,1,2,3} encodes F_4
    for idx_a in range(len(f4_pts)):
        for idx_b in range(idx_a + 1, len(f4_pts)):
            pa, pb = f4_pts[idx_a], f4_pts[idx_b]
            placed = False
            for (g00, g01), (g10, g11) in gl2_f2_charts:
                # first coord of g * (u, v)^T in F_4: g00*u XOR g01*v (since g_ij in {0,1})
                fa = (g00 * pa[0]) ^ (g01 * pa[1])
                fb = (g00 * pb[0]) ^ (g01 * pb[1])
                if fa != 0 and fb != 0:
                    placed = True
                    break
            assert placed
            counts["module2_depth1_checks"] += 1

    # Delta_1(P_0, P_1; K) = f_K * ceil(e_K * (1 - mu_1) / p), mu_1 = min(1, v_p(y_1^p - y_0))
    depth1_specs = [
        # (p, ell, depth, e, u_coeffs, y0, y1)
        (2, 2, 0, 1, [1], (0,), (1,)),
        (2, 2, 0, 1, [1], (0,), (2,)),
        (2, 2, 0, 2, [1, 0], (0, 0), (0, 1)),
        (2, 2, 0, 2, [1, 0], (0, 1), (0, 0)),
        (2, 2, 0, 2, [1, 1], (0, 1), (0, 0)),
        (2, 2, 0, 3, [1, 0, 0], (0, 0, 0), (0, 1, 0)),
        (2, 2, 0, 3, [1, 0, 0], (0, 1, 0), (0, 0, 0)),
        (2, 2, 0, 3, [1, 0, 0], (0, 0, 0), (0, 0, 1)),
        (2, 2, 0, 3, [1, 0, 0], (0, 0, 1), (0, 0, 0)),
        (2, 2, 0, 4, [1, 1, 0, 0], (0, 1, 0, 0), (0, 0, 1, 0)),
        (2, 3, 1, 1, [1], (0, 1), (-1, -1)),
        (2, 3, 1, 1, [1], (0, 1), (0, 0)),
        (2, 3, 1, 2, [1, 0], (0, 1, 0, 0), (0, 0, 1, 0)),
        (2, 5, 1, 1, [1], (0, 1, 0, 0), (0, 0, 0, 1)),
        (2, 5, 1, 1, [1], (0, 0, 0, 1), (0, 1, 0, 0)),
        (3, 2, 0, 2, [1, 0], (0, 0), (0, 1)),
        (3, 2, 0, 2, [1, 0], (0, 1), (0, 0)),
        (3, 2, 0, 3, [1, 0, 0], (0, 1, 0), (0, 0, 0)),
        (3, 2, 0, 4, [1, 0, 0, 0], (0, 1, 0, 0), (0, 0, 0, 0)),
    ]
    for p, ell, depth, e, u_coeffs, y0, y1 in depth1_specs:
        f = phi_ell(ell, depth)
        _, _, _, sub, _, _, power, val_pi, _ = make_ring_ops(p, ell, depth, e, u_coeffs, 4)
        w = min(e, val_pi(sub(power(y1, p), y0)))
        m1 = e - w
        expected = f * ((m1 + p - 1) // p)
        actual = direct_two_cycle(p, ell, depth, e, u_coeffs, 2, 1, 1, [[y0]], [[y1]])
        assert actual == expected
        counts["module2_depth1_checks"] += 1
        # Check tame extension (e_rel = b coprime to p) at p = 2
        if p == 2 and e <= 3 and f <= 2:
            for b in (3, 5):
                u_ext = [0] * (e * b)
                for idx, val in enumerate(u_coeffs):
                    u_ext[idx * b] = val
                y0_ext = extend_elem(y0, b, f)
                y1_ext = extend_elem(y1, b, f)
                actual_ext = direct_two_cycle(2, ell, depth, e * b, u_ext, 2, 1, 1, [[y0_ext]], [[y1_ext]])
                expected_ext = f * ((b * m1 + 1) // 2)
                assert actual_ext == expected_ext
                gain = Fraction(actual, 2 * e * f) - Fraction(actual_ext, 2 * e * b * f)
                v2_rel_diff = Fraction(b - 1, e * b)
                if m1 % 2 == 1:
                    assert gain == v2_rel_diff / 4
                else:
                    assert gain == 0
                counts["module2_tame_equality_checks"] += 1

    # -------------------------------------------------------------------------
    # MODULE 3: Explicit GL_2(M_j(U_2)) gauge isomorphism & U_2 closed forms
    # -------------------------------------------------------------------------
    # Work in U_2 = Z_2[zeta_3] (ell=3, depth=1, f=2, zeta_3^2 + zeta_3 + 1 = 0).
    # phi(a + b*zeta_3) = (a - b) - b*zeta_3; theta = 1 + 2*zeta_3 satisfies phi(theta) = -theta.
    def u2_phi(x, mod):
        a, b = x
        return ((a - b) % mod, (-b) % mod)

    def u2_mul(x, y, mod):
        a, b = x
        c, d = y
        return ((a * c - b * d) % mod, (a * d + b * c - b * d) % mod)

    def u2_add(x, y, mod):
        return ((x[0] + y[0]) % mod, (x[1] + y[1]) % mod)

    def u2_sub(x, y, mod):
        return ((x[0] - y[0]) % mod, (x[1] - y[1]) % mod)

    def u2_inv(x, mod):
        # Norm = a^2 - ab + b^2 in Z_2^times
        a, b = x
        nm = (a * a - a * b + b * b) % mod
        assert nm % 2 == 1
        inv_nm = pow(nm, -1, mod)
        pa, pb = u2_phi(x, mod)
        return ((pa * inv_nm) % mod, (pb * inv_nm) % mod)

    def u2_val2(x):
        if x == (0, 0):
            return None
        g = math.gcd(abs(x[0]), abs(x[1]))
        v = 0
        while g % 2 == 0:
            g //= 2
            v += 1
        return v

    mod_g = 2 ** 12
    theta = (1, 2)  # 1 + 2*zeta_3 = sqrt(-3)
    assert u2_phi(theta, mod_g) == ((-theta[0]) % mod_g, (-theta[1]) % mod_g)
    assert u2_mul(theta, theta, mod_g) == ((-3) % mod_g, 0)

    u2_pairs = [
        # (y0, y1, expected_k)
        ((0, 0), (1, 0), 0),        # rational s=0
        ((0, 0), (2, 0), 1),        # rational s=1
        ((0, 0), (4, 0), 2),        # rational s=2
        ((0, 0), (8, 0), 3),        # rational s=3
        ((1, 0), (3, 0), 1),        # rational s=1 shifted
        ((0, 1), (-1, -1), None),   # exact Frobenius 2-cycle k=inf
        ((0, 1), (1, -1), 1),       # Frobenius 2-cycle + 2, k=1
        ((0, 1), (3, -1), 2),       # Frobenius 2-cycle + 4, k=2
        ((0, 1), (1, 0), 0),        # distinct nonrational vs rational, k=0
        ((0, 1), (2, 1), 0),        # same reduction nonrational, k=0
        ((0, 0), (0, 1), 0),        # rational vs nonrational, k=0
        ((0, 0), (0, 2), 1),        # rational vs 2*zeta_3, k=1
        ((1, 1), (1, -1), 0),       # general distinct U_2 pair, k=0
        ((1, 1), (0, 1), 1),        # phi(1+z) = -z = (0,-1); (0,1)-(0,-1) = (0,2), k=1
    ]
    for y0, y1, exp_k in u2_pairs:
        phi_y0 = (y0[0] - y0[1], -y0[1])
        delta = (y1[0] - phi_y0[0], y1[1] - phi_y0[1])
        k = u2_val2(delta)
        assert k == exp_k
        if k is None:
            # Exact Frobenius two-cycle: E_j = 0 for all j and all extensions
            d0 = recursion_two_cycle(2, 3, 1, 1, [1], 2, 1, 6, [[y0]], [[y1]], 0)
            d1 = recursion_two_cycle(2, 3, 1, 1, [1], 2, 1, 6, [[y0]], [[y1]], 1)
            Es, Ds = E_and_Delta_from_deltas(2, d0, d1, 6)
            assert all(x == 0 for x in Es) and all(x == 0 for x in Ds)
            counts["module3_u2_closed_form_checks"] += 6
            continue

        # Construct explicit gauge matrix M in GL_2(U_2) and 1-cocycle g
        delta0 = (delta[0] >> k, delta[1] >> k)
        phi_delta = u2_phi(delta, mod_g)
        phi_delta0 = u2_phi(delta0, mod_g)
        u_rat = u2_mul(phi_delta0, u2_inv(delta0, mod_g), mod_g)
        neg_u_rat = ((-u_rat[0]) % mod_g, (-u_rat[1]) % mod_g)
        # g = [[1, 0], [phi(delta), -phi(delta)/delta]]
        g_21, g_22 = phi_delta, neg_u_rat
        # Check g * phi(g) == I_2
        pg_21, pg_22 = u2_phi(g_21, mod_g), u2_phi(g_22, mod_g)
        assert u2_add(g_21, u2_mul(g_22, pg_21, mod_g), mod_g) == (0, 0)
        assert u2_mul(g_22, pg_22, mod_g) == (1, 0)
        # Check g * (1, delta)^T == (1, 0)^T
        assert u2_add(g_21, u2_mul(g_22, (delta[0] % mod_g, delta[1] % mod_g), mod_g), mod_g) == (0, 0)
        # M = [[1, 0], [c, beta]], beta = theta * delta0, c = -2^k * N(delta0) * zeta_3
        beta = u2_mul(theta, delta0, mod_g)
        norm_d0 = u2_mul(delta0, phi_delta0, mod_g)
        assert norm_d0[1] == 0 and norm_d0[0] % 2 == 1
        c_elem = (0, (-(2 ** k) * norm_d0[0]) % mod_g)
        # Verify phi(M) == M * g
        assert u2_phi(c_elem, mod_g) == u2_add(c_elem, u2_mul(beta, g_21, mod_g), mod_g)
        assert u2_phi(beta, mod_g) == u2_mul(beta, g_22, mod_g)
        # Verify det(M) = beta is a unit in U_2
        assert u2_val2(beta) == 0
        counts["module3_gauge_matrix_checks"] += 1

        # Verify exact equality of E_j, Delta_j between (y0, y1) and fixed line W_fix(k) = <(1, c)>
        # over U_2 (e=1) AND over ramified extensions (e=2, 3)
        c_small = (0, -(2 ** k) * norm_d0[0])
        jmax = 5
        d0_tc = recursion_two_cycle(2, 3, 1, 1, [1], 2, 1, jmax, [[y0]], [[y1]], 0)
        d1_tc = recursion_two_cycle(2, 3, 1, 1, [1], 2, 1, jmax, [[y0]], [[y1]], 1)
        Es_tc, Ds_tc = E_and_Delta_from_deltas(2, d0_tc, d1_tc, jmax)

        d0_fx = recursion_two_cycle(2, 3, 1, 1, [1], 2, 1, jmax, [[c_small]], [[c_small]], 0)
        d1_fx = recursion_two_cycle(2, 3, 1, 1, [1], 2, 1, jmax, [[c_small]], [[c_small]], 1)
        Es_fx, Ds_fx = E_and_Delta_from_deltas(2, d0_fx, d1_fx, jmax)
        assert Es_tc == Es_fx and Ds_tc == Ds_fx

        # Check closed-form unramified formulas
        for i in range(1, jmax + 1):
            exp_Delta_f = 0 if i <= k else ((2 ** (i - k)) - ((-1) ** (i - k))) // 3
            assert Ds_tc[i - 1] == 2 * exp_Delta_f
            exp_E_norm = sum(Fraction(1, 2 ** h) for h in range(k + 1, i + 1) if (h - k) % 2 == 1)
            assert Fraction(Es_tc[i - 1], 2 * (2 ** i)) == exp_E_norm
            counts["module3_u2_closed_form_checks"] += 1

        # Check absolute minimum digits d_a^(0) = d_a^(1) = 1_{a > k, a-k odd}
        _, ir_ds = ir71_two_cycle_binary_digits(2, 3, 1, 1, [1], y0, y1, jmax)
        exp_ir = [Fraction(1 if (a > k and (a - k) % 2 == 1) else 0) for a in range(1, jmax + 1)]
        assert ir_ds[0] == exp_ir and ir_ds[1] == exp_ir
        counts["module3_u2_closed_form_checks"] += 1

        # Also check ramified extension e=3 agrees between two-cycle and fixed W_fix(k)
        if k <= 1:
            d0_tc3 = recursion_two_cycle(2, 3, 1, 3, [1, 0, 0], 2, 1, 3, [[extend_elem(y0, 3, 2)]], [[extend_elem(y1, 3, 2)]], 0)
            d1_tc3 = recursion_two_cycle(2, 3, 1, 3, [1, 0, 0], 2, 1, 3, [[extend_elem(y0, 3, 2)]], [[extend_elem(y1, 3, 2)]], 1)
            Es_tc3, _ = E_and_Delta_from_deltas(2, d0_tc3, d1_tc3, 3)
            d0_fx3 = recursion_two_cycle(2, 3, 1, 3, [1, 0, 0], 2, 1, 3, [[extend_elem(c_small, 3, 2)]], [[extend_elem(c_small, 3, 2)]], 0)
            d1_fx3 = recursion_two_cycle(2, 3, 1, 3, [1, 0, 0], 2, 1, 3, [[extend_elem(c_small, 3, 2)]], [[extend_elem(c_small, 3, 2)]], 1)
            Es_fx3, _ = E_and_Delta_from_deltas(2, d0_fx3, d1_fx3, 3)
            assert Es_tc3 == Es_fx3
            counts["module3_gauge_matrix_checks"] += 1

    # Eisenstein minimal different cost checks over Q_2 for rational two-cycles (0, 2^k)
    # 1) k = 0, j = 3 (J_0 = 3, min E_3/(e*2^3) = 1/4 + 1/64 = 17/64, IR71a min different = 2 at e = 8)
    eisenstein_k0_j3 = [
        # (e, u, attains_min, expected_diff_v2)
        (4, [1, 0, 0, 0], False, Fraction(11, 4)),
        (4, [1, 1, 0, 0], False, Fraction(1, 1)),
        (8, [1, 0, 0, 0, 0, 0, 0, 0], True, Fraction(31, 8)),
        (8, [1, 1, 0, 0, 0, 0, 0, 0], False, Fraction(1, 1)),
        (8, [1, 2, 0, 0, 0, 0, 0, 0], True, Fraction(2, 1)),  # IR71a sharp minimal different = 2!
    ]
    for e_val, u_val, should_attain, exp_diff in eisenstein_k0_j3:
        d_pi = eisenstein_different(2, e_val, u_val)
        assert Fraction(d_pi, e_val) == exp_diff
        y0_e = (0,) * e_val
        y1_e = (1,) + (0,) * (e_val - 1)
        d0_e = recursion_two_cycle(2, 2, 0, e_val, u_val, 2, 1, 3, [[y0_e]], [[y1_e]], 0)
        d1_e = recursion_two_cycle(2, 2, 0, e_val, u_val, 2, 1, 3, [[y0_e]], [[y1_e]], 1)
        Es_e, _ = E_and_Delta_from_deltas(2, d0_e, d1_e, 3)
        norm3 = Fraction(Es_e[2], e_val * 8)
        assert (norm3 == Fraction(17, 64)) == should_attain
        assert norm3 >= Fraction(17, 64)
        counts["module3_eisenstein_cost_checks"] += 1

    # 2) k = 1, j = 2 and j = 3 (J_1 = 2, min E_2/(e*4) = min E_3/(e*8) = 1/16)
    eisenstein_k1 = [
        # (e, u, attains_j2, attains_j3, expected_diff_v2)
        (2, [1, 0], False, False, Fraction(3, 2)),
        (4, [1, 0, 0, 0], True, True, Fraction(11, 4)),
        (4, [1, 1, 0, 0], True, False, Fraction(1, 1)),   # attains j=2 (diff=1), fails j=3 (3/32 > 1/16)!
        (4, [1, 0, 0, 1], True, True, Fraction(3, 2)),    # attains both j=2 and j=3 (diff=3/2)!
        (4, [1, 2, 0, 0], True, True, Fraction(2, 1)),
    ]
    for e_val, u_val, att2, att3, exp_diff in eisenstein_k1:
        d_pi = eisenstein_different(2, e_val, u_val)
        assert Fraction(d_pi, e_val) == exp_diff
        y0_e = (0,) * e_val
        y1_e = (2,) + (0,) * (e_val - 1)
        d0_e = recursion_two_cycle(2, 2, 0, e_val, u_val, 2, 1, 3, [[y0_e]], [[y1_e]], 0)
        d1_e = recursion_two_cycle(2, 2, 0, e_val, u_val, 2, 1, 3, [[y0_e]], [[y1_e]], 1)
        Es_e, _ = E_and_Delta_from_deltas(2, d0_e, d1_e, 3)
        norm2 = Fraction(Es_e[1], e_val * 4)
        norm3 = Fraction(Es_e[2], e_val * 8)
        assert (norm2 == Fraction(1, 16)) == att2
        assert (norm3 == Fraction(1, 16)) == att3
        counts["module3_eisenstein_cost_checks"] += 1

    # -------------------------------------------------------------------------
    # MODULE 4: Cross-coupled IR71 attainment & fractional-separation closed forms
    # -------------------------------------------------------------------------
    # 4a) Verify IR71 §3 attainment over C[pi^{1/2^j}] directly against cross-coupled digits!
    attainment_cases = [
        # (ell, depth, e_base, y0, y1, jmax)
        (2, 0, 1, (0,), (1,), 3),
        (2, 0, 1, (0,), (2,), 3),
        (2, 0, 2, (0, 0), (0, 1), 3),       # s = 1/2
        (2, 0, 2, (0, 1), (0, 0), 3),       # swapped s = 1/2
        (2, 0, 2, (0, 0), (0, 2), 3),       # s = 3/2
        (2, 0, 2, (0, 1), (0, -1), 3),      # (pi, -pi)
        (2, 0, 3, (0, 0, 0), (0, 1, 0), 2), # s = 1/3
        (2, 0, 3, (0, 0, 0), (0, 0, 1), 2), # s = 2/3
        (5, 1, 1, (0, 1, 0, 0), (0, 0, 0, 1), 3),  # (z5, z5^3) period-4!
        (5, 1, 1, (0, 1, 0, 0), (0, 0, 1, 0), 3),  # (z5, z5^2) period-4!
    ]
    for ell, depth, e_b, y0, y1, jmax in attainment_cases:
        f = phi_ell(ell, depth)
        u_b = [1] + [0] * (e_b - 1)
        _, ds = ir71_two_cycle_binary_digits(2, ell, depth, e_b, u_b, y0, y1, jmax)
        min_Ds, min_Es = min_Delta_and_E_from_digits(2, ds[0], ds[1], jmax)
        # Attain simultaneously up to jmax in C[pi^{1/2^jmax}] (pure Eisenstein pi'^{e_b * 2^jmax} = 2)
        deg = 2 ** jmax
        e_up = e_b * deg
        u_up = [1] + [0] * (e_up - 1)
        y0_up = extend_elem(y0, deg, f)
        y1_up = extend_elem(y1, deg, f)
        d0_up = recursion_two_cycle(2, ell, depth, e_up, u_up, 2, 1, jmax, [[y0_up]], [[y1_up]], 0)
        d1_up = recursion_two_cycle(2, ell, depth, e_up, u_up, 2, 1, jmax, [[y0_up]], [[y1_up]], 1)
        Es_up, Ds_up = E_and_Delta_from_deltas(2, d0_up, d1_up, jmax)
        for j in range(1, jmax + 1):
            assert Fraction(Ds_up[j - 1], e_up * f) == min_Ds[j - 1]
            assert Fraction(Es_up[j - 1], e_up * f * (2 ** j)) == min_Es[j - 1]
            counts["module4_ir71_direct_attainment"] += 1

    # 4b) Verify closed forms for fractional separation P_0 = <(1,0)>, P_1 = <(1, 2^k * pi^m)>
    # Regime A: theta = m/e in [1/2, 1) -> d_a = 0 (a<=k), d_{k+1} = (1-theta or 0), d_{a>=k+2} = 1_{a-k even}
    for e_b in (2, 3, 4, 5, 6):
        u_b = [1] + [0] * (e_b - 1)
        for m in range(1, e_b):
            theta_f = Fraction(m, e_b)
            for k in (0, 1):
                y0 = (0,) * e_b
                y1 = tuple((2 ** k) if i == m else 0 for i in range(e_b))
                jtest = 7
                _, ds = ir71_two_cycle_binary_digits(2, 2, 0, e_b, u_b, y0, y1, jtest)
                # Leading zeros for a <= k
                for a in range(1, k + 1):
                    assert ds[0][a - 1] == 0 and ds[1][a - 1] == 0
                # Transition at a = k + 1
                sig_same = k % 2
                sig_opp = 1 - sig_same
                assert ds[sig_same][k] == 1 - theta_f
                assert ds[sig_opp][k] == max(Fraction(0), 1 - 2 * theta_f)
                if theta_f >= Fraction(1, 2):
                    for a in range(k + 2, jtest + 1):
                        exp_v = Fraction(1 if (a - k) % 2 == 0 else 0)
                        assert ds[0][a - 1] == exp_v and ds[1][a - 1] == exp_v
                elif theta_f <= Fraction(1, 4):
                    for a in range(k + 1, jtest + 1):
                        step = a - k
                        if step % 2 == 1:
                            assert ds[sig_same][a - 1] == 1 - theta_f
                            assert ds[sig_opp][a - 1] == 1 - 2 * theta_f
                        else:
                            assert ds[sig_same][a - 1] == 2 * theta_f
                            assert ds[sig_opp][a - 1] == theta_f
                counts["module4_fractional_sep_checks"] += 1

    # Verify (pi, -pi) at e = 2, 3, 4 has s = 1 + 1/e yet digits equal to fixed line <(1, pi)>
    for e_b in (2, 3, 4):
        u_b = [1] + [0] * (e_b - 1)
        theta_f = Fraction(1, e_b)
        y0 = tuple(int(i == 1) for i in range(e_b))
        y1 = tuple(-int(i == 1) for i in range(e_b))
        _, ds = ir71_two_cycle_binary_digits(2, 2, 0, e_b, u_b, y0, y1, 6)
        exp_fix = [1 - theta_f if a % 2 == 1 else theta_f for a in range(1, 7)]
        assert ds[0] == exp_fix and ds[1] == exp_fix
        counts["module4_fractional_sep_checks"] += 1

    # -------------------------------------------------------------------------
    # MODULE 5: Non-U_2 period-4 witness (z5, z5^3) and (z5, z5^2) over Z_2[zeta_5]
    # -------------------------------------------------------------------------
    z5 = (0, 1, 0, 0)
    z5_2 = (0, 0, 1, 0)
    z5_3 = (0, 0, 0, 1)
    jmax5 = 8
    d0_p4 = recursion_two_cycle(2, 5, 1, 1, [1], 2, 1, jmax5, [[z5]], [[z5_3]], 0)
    d1_p4 = recursion_two_cycle(2, 5, 1, 1, [1], 2, 1, jmax5, [[z5]], [[z5_3]], 1)
    Es_p4, Ds_p4 = E_and_Delta_from_deltas(2, d0_p4, d1_p4, jmax5)
    for a in range(jmax5 + 1):
        assert d0_p4[a] == 4 * ((a + 1) // 2)
        assert d1_p4[a] == 4 * (2 * ((a + 2) // 4))
        counts["module5_period4_checks"] += 1

    # Exact closed forms and non-monotonicity for E_j / (f * 2^j)
    for j in range(1, jmax5 + 1):
        norm_j = Fraction(Es_p4[j - 1], 4 * (2 ** j))
        if j % 2 == 0:
            m = j // 2
            assert norm_j == Fraction(2, 3) * (1 - Fraction(1, 4 ** m))
        else:
            q = (j + 2) // 4
            assert norm_j == Fraction(8, 15) * (1 - Fraction(1, 16 ** q))
        counts["module5_period4_checks"] += 1
    # Strict decrease at 2m -> 2m+1 for all m >= 2 (j=4->5, j=6->7)
    assert Fraction(Es_p4[3], 4 * 16) == Fraction(5, 8)
    assert Fraction(Es_p4[4], 4 * 32) == Fraction(1, 2)
    assert Fraction(Es_p4[5], 4 * 64) == Fraction(21, 32)
    assert Fraction(Es_p4[6], 4 * 128) == Fraction(17, 32)
    assert Fraction(Es_p4[3], 4 * 16) > Fraction(Es_p4[4], 4 * 32)
    assert Fraction(Es_p4[5], 4 * 64) > Fraction(Es_p4[6], 4 * 128)
    counts["module5_period4_checks"] += 2

    # Exact period-4 IR71 digits and oscillating minimum
    _, ir_p4 = ir71_two_cycle_binary_digits(2, 5, 1, 1, [1], z5, z5_3, jmax5)
    assert ir_p4[0] == [Fraction(1 if (a % 4 in (1, 2)) else 0) for a in range(1, jmax5 + 1)]
    assert ir_p4[1] == [Fraction(1 if (a % 4 in (2, 3)) else 0) for a in range(1, jmax5 + 1)]
    min_Ds_p4, min_Es_p4 = min_Delta_and_E_from_digits(2, ir_p4[0], ir_p4[1], jmax5)
    assert min_Es_p4[1] == Fraction(3, 16)
    assert min_Es_p4[2] == Fraction(9, 64)
    # Strict decrease of absolute minimum from j=2 (3/16) to j=3 (9/64)!
    assert min_Es_p4[1] > min_Es_p4[2]
    assert min_Es_p4[3] > min_Es_p4[4]
    counts["module5_period4_checks"] += 4

    # Exact non-monotone delta_a^(0) at e = 4, u = [1, 0, 0, 0] for (z5, z5^3)
    d0_e4 = recursion_two_cycle(
        2, 5, 1, 4, [1, 0, 0, 0], 2, 1, 6,
        [[extend_elem(z5, 4, 4)]], [[extend_elem(z5_3, 4, 4)]], 0
    )
    assert [x // 4 for x in d0_e4] == [0, 2, 1, 3, 2, 4, 3]
    assert d0_e4[1] > d0_e4[2] and d0_e4[3] > d0_e4[4] and d0_e4[5] > d0_e4[6]
    counts["module5_period4_checks"] += 1

    # Direct lattice non-containment witness: B_1^(1) not subset of B_2^(1) for (z5, z5^3)
    # Over F_16 = F_2[z5]/(z5^4+z5^3+z5^2+z5+1):
    # B_1^(1) = U^2 + 2^{-1} U(1, z5), B_2^(1) = U^2 + 2^{-2} U(1, z5^2).
    # 2^{-1}(1, z5) in B_2^(1) iff (1, z5) in F_16*(1, z5^2) iff z5 == z5^2 in F_16, FALSE!
    # Check by exact F_2 linear algebra over F_16^2:
    # Span of (1, z5^2) over F_16 has F_2-dim 4; adding (1, z5) gives F_2-dim 8 > 4!
    def f16_line_vecs(y_tuple):
        vecs = []
        for s in range(4):
            v1 = [0] * 4
            for u_i, sg in q_power(5, 1, s):
                v1[u_i] ^= (sg & 1)
            v2 = [0] * 4
            for t, c in enumerate(y_tuple):
                if c & 1:
                    for u_i, sg in q_power(5, 1, t + s):
                        v2[u_i] ^= (sg & 1)
            vecs.append(v1 + v2)
        return vecs
    rk_b2_dir = gf2_rank(f16_line_vecs(z5_2))
    rk_b1_b2 = gf2_rank(f16_line_vecs(z5_2) + f16_line_vecs(z5))
    assert rk_b2_dir == 4 and rk_b1_b2 == 8
    counts["module5_period4_checks"] += 1

    # -------------------------------------------------------------------------
    # MODULE 6: Survival of repaired Degree.md theorem & IR71 Thm 3 trace bound
    # -------------------------------------------------------------------------
    deg_test_configs = [
        # (ell, depth, n, r, jmax, chart0, chart1)
        (2, 0, 2, 1, 4, [[(0,)]], [[(1,)]]),
        (2, 0, 2, 1, 4, [[(0,)]], [[(2,)]]),
        (3, 1, 2, 1, 4, [[(0, 1)]], [[(0, 0)]]),
        (3, 1, 2, 1, 4, [[(0, 1)]], [[(1, -1)]]),
        (5, 1, 2, 1, 4, [[z5]], [[z5_3]]),
        (5, 1, 2, 1, 4, [[z5]], [[z5_2]]),
        (5, 1, 2, 1, 4, [[(0, 0, 0, 0)]], [[z5]]),
        (5, 1, 3, 1, 3, [[z5], [z5_2]], [[(0, 0, 0, 0)], [(0, 0, 0, 0)]]),
        (5, 1, 3, 1, 3, [[z5], [(0, 0, 0, 0)]], [[(0, 0, 0, 0)], [z5]]),
        (3, 1, 3, 2, 3, [[(0, 1), (1, 0)]], [[(1, 0), (0, 1)]]),
        (3, 1, 4, 2, 2, [[(0, 1), (0, 0)], [(0, 0), (1, 0)]], [[(1, 0), (0, 1)], [(0, 1), (0, 0)]]),
    ]
    extensions_deg = [
        (2, [1, 1]),         # wild, d = 2 (d/(2e) = 1/2)
        (2, [1, 0]),         # wild, d = 3 (d/(2e) = 3/4)
        (3, [1, 0, 0]),      # tame, d = 2 (d/(2e) = 1/3)
        (4, [1, 1, 0, 0]),   # wild, d = 4 (d/(2e) = 1/2)
        (4, [1, 0, 0, 0]),   # wild, d = 8 (d/(2e) = 1)
        (5, [1, 0, 0, 0, 0]),# tame, d = 4 (d/(2e) = 2/5)
    ]
    sharp_n3_witness_seen = False
    for ell, depth, n, r, jmax, ch0, ch1 in deg_test_configs:
        f = phi_ell(ell, depth)
        d0_b = recursion_two_cycle(2, ell, depth, 1, [1], n, r, jmax, ch0, ch1, 0)
        d1_b = recursion_two_cycle(2, ell, depth, 1, [1], n, r, jmax, ch0, ch1, 1)
        Es_b, _ = E_and_Delta_from_deltas(2, d0_b, d1_b, jmax)

        # Precompute layer-indexed G_proj for each j <= jmax
        G_projs = {}
        for j in range(1, jmax + 1):
            Gp, sl, _, _ = layer_indexed_G_proj(ell, depth, ch0, ch1, j)
            B = Fraction(Es_b[j - 1], f)
            assert B.denominator == 1
            B = int(B)
            P = (2 ** j) - 1
            assert B <= r * P
            assert Gp >= 2 * B - r * P
            G_projs[j] = (Gp, B, P)

        for e_ext, u_ext in extensions_deg:
            if e_ext * f * (n - r) > 36 and jmax >= 3:
                continue
            d_diff = eisenstein_different(2, e_ext, u_ext)
            c_ceil = (e_ext + 1) // 2
            ch0_e = extend_chart(ch0, e_ext, f)
            ch1_e = extend_chart(ch1, e_ext, f)
            d0_e = recursion_two_cycle(2, ell, depth, e_ext, u_ext, n, r, jmax, ch0_e, ch1_e, 0)
            d1_e = recursion_two_cycle(2, ell, depth, e_ext, u_ext, n, r, jmax, ch0_e, ch1_e, 1)
            Es_e, _ = E_and_Delta_from_deltas(2, d0_e, d1_e, jmax)

            for j in range(1, jmax + 1):
                Gp, B, P = G_projs[j]
                H = Fraction(Es_e[j - 1], f)
                assert H.denominator == 1
                H = int(H)
                # Repaired Degree.md (4): H >= B + (c - 1) * G_proj - r * (c - e + d/2) * P
                rhs4 = B + (c_ceil - 1) * Gp - r * (Fraction(c_ceil - e_ext) + Fraction(d_diff, 2)) * P
                assert H >= rhs4
                # Repaired Degree.md (1): 0 <= e*B - H <= r * d * P / 2
                gain_num = e_ext * B - H
                assert 0 <= gain_num <= Fraction(r * d_diff * P, 2)
                # Also verify IR71 (18) trace bound
                assert gain_num <= r * d_diff * P
                if ell == 5 and n == 3 and r == 1 and e_ext == 3 and j == 2 and gain_num == Fraction(r * d_diff * P, 2):
                    sharp_n3_witness_seen = True
                counts["module6_degree_repaired_checks"] += 1
                counts["module6_ir71_trace_checks"] += 1
    assert sharp_n3_witness_seen

    # Also verify IR71 Theorem 3 trace bound (18) over RAMIFIED bases K -> K'
    ram_trace_cases = [
        # (e_K, b_tame, y0, y1, jmax)
        (2, 3, (0, 0), (0, 1), 4),
        (2, 3, (0, 1), (0, 0), 4),
        (2, 3, (0, 1), (0, -1), 4),
        (2, 5, (0, 1), (0, 0), 4),
        (3, 3, (0, 0, 0), (0, 1, 0), 4),
        (3, 3, (0, 1, 0), (0, 0, 0), 4),
        (4, 3, (0, 1, 0, 0), (0, 0, 0, 0), 4),
    ]
    for e_K, b_tame, y0, y1, jmax in ram_trace_cases:
        u_K = [1] + [0] * (e_K - 1)
        u_Kp = [1] + [0] * (e_K * b_tame - 1)
        v2_rel_diff = Fraction(b_tame - 1, e_K * b_tame)
        d0_K = recursion_two_cycle(2, 2, 0, e_K, u_K, 2, 1, jmax, [[y0]], [[y1]], 0)
        d1_K = recursion_two_cycle(2, 2, 0, e_K, u_K, 2, 1, jmax, [[y0]], [[y1]], 1)
        Es_K, _ = E_and_Delta_from_deltas(2, d0_K, d1_K, jmax)

        d0_Kp = recursion_two_cycle(2, 2, 0, e_K * b_tame, u_Kp, 2, 1, jmax, [[extend_elem(y0, b_tame, 1)]], [[extend_elem(y1, b_tame, 1)]], 0)
        d1_Kp = recursion_two_cycle(2, 2, 0, e_K * b_tame, u_Kp, 2, 1, jmax, [[extend_elem(y0, b_tame, 1)]], [[extend_elem(y1, b_tame, 1)]], 1)
        Es_Kp, _ = E_and_Delta_from_deltas(2, d0_Kp, d1_Kp, jmax)

        for j in range(1, jmax + 1):
            gain = Fraction(Es_K[j - 1], e_K * (2 ** j)) - Fraction(Es_Kp[j - 1], e_K * b_tame * (2 ** j))
            bnd_ir71 = Fraction((2 ** j) - 1, 2 ** j) * v2_rel_diff
            assert 0 <= gain <= bnd_ir71
            counts["module6_ir71_trace_checks"] += 1

    # -------------------------------------------------------------------------
    # MODULE 7: 7 Substantive Mutated Negative Controls
    # CRITICAL DISCIPLINE: ALL setup and precondition assertions are STRICTLY
    # OUTSIDE try: ... except AssertionError: blocks!
    # -------------------------------------------------------------------------

    # NC1: IR70 Thm 1(3) constant-tuple criterion fails on two-cycle
    # Setup strictly outside try:
    E_frob_cycle = direct_two_cycle(2, 3, 1, 1, [1], 2, 1, 2, [[(0, 1)]], [[(-1, -1)]])
    assert E_frob_cycle == 0  # precondition: Frobenius two-cycle actually has E_2 = 0
    frob_coords_rational_mod4 = (1 % 4 == 0) and ((-1) % 4 == 0)  # nonrational coeff of zeta_3
    assert not frob_coords_rational_mod4
    E_rat_pair = direct_two_cycle(2, 2, 0, 1, [1], 2, 1, 1, [[(0,)]], [[(1,)]])
    assert E_rat_pair == 1  # precondition: rational distinct pair has E_1 = 1 > 0
    nc1_caught = False
    try:
        # Mutated claim: IR70 Thm 1(3) holds for two-cycles (E_j == 0 iff coords in Z_2 + 2^j C)
        assert (E_frob_cycle == 0) == frob_coords_rational_mod4
    except AssertionError:
        nc1_caught = True
    assert nc1_caught
    counts["negative_controls_caught"] += 1

    # NC2: IR70 Lemma 4 / Degree.md §1 monotonicity of B_a and delta_a fails on two-cycle
    # Setup strictly outside try:
    assert rk_b2_dir == 4 and rk_b1_b2 == 8  # precondition from Module 5
    d0_e4_norm = [x // 4 for x in d0_e4]
    assert d0_e4_norm == [0, 2, 1, 3, 2, 4, 3]
    nc2_caught = False
    try:
        # Mutated claim: delta_a^(0) is nondecreasing in a (as in fixed-plane IR70 Lemma 4)
        assert all(x <= y for x, y in zip(d0_e4_norm, d0_e4_norm[1:]))
    except AssertionError:
        nc2_caught = True
    assert nc2_caught
    counts["negative_controls_caught"] += 1

    # NC3: IR70a (6) monotonicity of E_j / (ef * 2^j) in j fails on two-cycle
    # Setup strictly outside try:
    E3_z5 = direct_two_cycle(2, 5, 1, 1, [1], 2, 1, 3, [[z5]], [[z5_2]])
    E4_z5 = direct_two_cycle(2, 5, 1, 1, [1], 2, 1, 4, [[z5]], [[z5_2]])
    norm3_z5 = Fraction(E3_z5, 4 * 8)
    norm4_z5 = Fraction(E4_z5, 4 * 16)
    assert norm3_z5 == Fraction(5, 8) and norm4_z5 == Fraction(1, 2)
    nc3_caught = False
    try:
        # Mutated claim: normalized extra index E_j / (ef * 2^j) is nondecreasing in j
        assert norm3_z5 <= norm4_z5
    except AssertionError:
        nc3_caught = True
    assert nc3_caught
    counts["negative_controls_caught"] += 1

    # NC4: Uncoupled same-phase IR71 digit formula 1 + q_{a-1}^(sigma) - q_a^(sigma) fails
    # Setup strictly outside try:
    qs_nc4, ds_nc4 = ir71_two_cycle_binary_digits(2, 5, 1, 1, [1], z5, z5_3, 3)
    assert qs_nc4[0] == [0, 0, 1, 1] and qs_nc4[1] == [0, 1, 0, 1]
    assert ds_nc4[1] == [Fraction(0), Fraction(1), Fraction(1)]
    uncoupled_d2_phase1 = Fraction(1 + qs_nc4[1][1] - qs_nc4[1][2])
    assert uncoupled_d2_phase1 == Fraction(2)
    nc4_caught = False
    try:
        # Mutated claim: same-phase uncoupled digit lies in [0, 1] and matches true d_2^(1)
        assert 0 <= uncoupled_d2_phase1 <= 1 and uncoupled_d2_phase1 == ds_nc4[1][1]
    except AssertionError:
        nc4_caught = True
    assert nc4_caught
    counts["negative_controls_caught"] += 1

    # NC5: Fixed-plane IR71 (15) binary formula fails on fractional-separation two-cycle
    # Setup strictly outside try:
    # For P_0 = <(1, 0)>, P_1 = <(1, pi)> over Q_2(sqrt(2)), separation s = 1/2 (k = 0, theta = 1/2).
    # True two-cycle minimum: E_1^min/(ef*2) = 0, E_2^min/(ef*4) = 1/8.
    _, ds_s12 = ir71_two_cycle_binary_digits(2, 2, 0, 2, [1, 0], (0, 0), (0, 1), 2)
    _, min_Es_s12 = min_Delta_and_E_from_digits(2, ds_s12[0], ds_s12[1], 2)
    assert min_Es_s12[0] == Fraction(0) and min_Es_s12[1] == Fraction(1, 8)
    # IR71 (15) prediction at k = 0, theta = 1/2, j = 1: (1 - 1/2) * D_1(0) + (1/2) * D_1(1) = 1/8
    ir71_eq15_j1 = Fraction(1, 2) * Fraction(1, 4)
    assert ir71_eq15_j1 == Fraction(1, 8)
    nc5_caught = False
    try:
        # Mutated claim: fixed-plane IR71 (15) with t = s = 1/2 matches two-cycle min E_1/(ef*2)
        assert ir71_eq15_j1 == min_Es_s12[0]
    except AssertionError:
        nc5_caught = True
    assert nc5_caught
    counts["negative_controls_caught"] += 1

    # NC6: Un-repaired Degree.md §1 single-layer G_naive0 >= 2B - rP fails on (z5, z5^3) at j = 4
    # Setup strictly outside try:
    G_proj_j4, slack_j4, _, G_naive0_j4 = layer_indexed_G_proj(5, 1, [[z5]], [[z5_3]], 4)
    B_j4 = Es_p4[3] // 4
    P_j4 = 15
    assert B_j4 == 10 and G_proj_j4 == 8 and G_naive0_j4 == 4 and slack_j4 == 1
    assert G_proj_j4 >= 2 * B_j4 - P_j4  # repaired inequality holds (8 >= 5)
    nc6_caught = False
    try:
        # Mutated claim: fixed-plane single-layer G_naive0 satisfies G_naive0 >= 2*B - r*P
        assert G_naive0_j4 >= 2 * B_j4 - P_j4
    except AssertionError:
        nc6_caught = True
    assert nc6_caught
    counts["negative_controls_caught"] += 1

    # NC7: Orbit.md §1 individual independence fails under two-cycle alternation
    # Setup strictly outside try:
    # Over Z_2[zeta_5], P_0 = <(1, z5, z5^2)>, P_1 = phi(P_0) = <(1, z5^2, z5^4)>.
    # Each fixed plane independently satisfies Orbit.md independence at j = 2 (E_2/(4f) = 3/4),
    # yet the two-cycle (P_0, P_1, P_0) collides (W_2 = phi^{-1} W_1) and drops to E_2/(4f) = 1/2.
    z5_4 = (-1, -1, -1, -1)
    ch_orb0 = [[z5], [z5_2]]
    ch_orb1 = [[z5_2], [z5_4]]
    d0_fix0 = recursion_two_cycle(2, 5, 1, 1, [1], 3, 1, 2, ch_orb0, ch_orb0, 0)
    d1_fix0 = recursion_two_cycle(2, 5, 1, 1, [1], 3, 1, 2, ch_orb0, ch_orb0, 1)
    Es_fix0, _ = E_and_Delta_from_deltas(2, d0_fix0, d1_fix0, 2)
    d0_fix1 = recursion_two_cycle(2, 5, 1, 1, [1], 3, 1, 2, ch_orb1, ch_orb1, 0)
    d1_fix1 = recursion_two_cycle(2, 5, 1, 1, [1], 3, 1, 2, ch_orb1, ch_orb1, 1)
    Es_fix1, _ = E_and_Delta_from_deltas(2, d0_fix1, d1_fix1, 2)
    d0_alt = recursion_two_cycle(2, 5, 1, 1, [1], 3, 1, 2, ch_orb0, ch_orb1, 0)
    d1_alt = recursion_two_cycle(2, 5, 1, 1, [1], 3, 1, 2, ch_orb0, ch_orb1, 1)
    Es_alt, _ = E_and_Delta_from_deltas(2, d0_alt, d1_alt, 2)
    assert Fraction(Es_fix0[1], 16) == Fraction(3, 4)
    assert Fraction(Es_fix1[1], 16) == Fraction(3, 4)
    assert Fraction(Es_alt[1], 16) == Fraction(1, 2)
    nc7_caught = False
    try:
        # Mutated claim: Orbit.md (1) independent-orbit value 3/4 survives alternation of P_0, P_1
        assert Fraction(Es_alt[1], 16) == Fraction(3, 4)
    except AssertionError:
        nc7_caught = True
    assert nc7_caught
    counts["negative_controls_caught"] += 1

    elapsed_ms = (time.monotonic_ns() - t0_ns) // 1_000_000
    total_checks = sum(v for k, v in counts.items() if k != "negative_controls_caught")
    print("VERDICT: passed")
    print(f"total_checks={total_checks}")
    for key, val in counts.items():
        print(f"{key}={val}")
    print(f"elapsed_ms={elapsed_ms}")


if __name__ == "__main__":
    main()
