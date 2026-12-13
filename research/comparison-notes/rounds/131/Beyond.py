"""Prime-square tails for p < e < 2p. See Beyond.md for assumptions."""

from fractions import Fraction
from functools import lru_cache
from itertools import product
from math import gcd
from random import Random


# ---------------------------------------------------------------------------
# Exact unramified ring U = Z_p[t]/(g(t)) with Teichmuller generator t
# ---------------------------------------------------------------------------

def poly_mul_mod(a, b, mod_poly, mod):
    d = len(mod_poly) - 1
    res = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                if y:
                    res[i + j] = (res[i + j] + x * y) % mod
    for i in range(len(res) - 1, d - 1, -1):
        c = res[i] % mod
        if c:
            for j in range(d):
                res[i - d + j] = (res[i - d + j] - c * mod_poly[j]) % mod
    return [x % mod for x in res[:d]]


def poly_pow_mod(base, exp, mod_poly, mod):
    d = len(mod_poly) - 1
    res = [1] + [0] * (d - 1)
    b = list(base)
    while exp > 0:
        if exp & 1:
            res = poly_mul_mod(res, b, mod_poly, mod)
        b = poly_mul_mod(b, b, mod_poly, mod)
        exp >>= 1
    return res


@lru_cache(maxsize=None)
def teichmuller_unram_poly(p, f, mod):
    """Monic degree-f polynomial g(t) over Z/mod Z dividing t^(p^f - 1) - 1,
    irreducible mod p, so t is a Teichmuller lift and phi(t) = t^p exactly."""
    if f == 1:
        return (0, 1)
    known = {
        (2, 2): [1, 1, 1],
        (2, 3): [1, 1, 0, 1],
        (2, 4): [1, 1, 0, 0, 1],
        (3, 2): [2, 1, 1],
        (3, 3): [1, 2, 0, 1],
        (5, 2): [2, 1, 1],
        (5, 3): [2, 3, 0, 1],
        (7, 2): [3, 1, 1],
    }
    g = known[(p, f)][:]
    cur_mod = p
    while cur_mod < mod:
        nxt_mod = min(mod, cur_mod * p)
        x = [0, 1] + [0] * (f - 2)
        y = poly_pow_mod(x, p**f, g, nxt_mod)
        pows = [[1] + [0] * (f - 1)]
        for _ in range(f):
            pows.append(poly_mul_mod(pows[-1], y, g, nxt_mod))
        mat = [[pows[j][i] for j in range(f)] + [(-pows[f][i]) % nxt_mod] for i in range(f)]
        for col in range(f):
            inv = pow(mat[col][col], -1, nxt_mod)
            mat[col] = [(v * inv) % nxt_mod for v in mat[col]]
            for row in range(f):
                if row != col and mat[row][col]:
                    fac = mat[row][col]
                    mat[row] = [(mat[row][k] - fac * mat[col][k]) % nxt_mod for k in range(f + 1)]
        g = [mat[i][f] for i in range(f)] + [1]
        cur_mod = nxt_mod
    x = [0, 1] + [0] * (f - 2)
    assert poly_pow_mod(x, p**f, g, mod) == x
    return tuple(g)


# ---------------------------------------------------------------------------
# Exact Z/p^h Z lattice length and simultaneous elimination
# ---------------------------------------------------------------------------

def image_length(rows, p, height):
    """Exact Z_p-length of (span(rows) + p^height Z_p^m) / p^height Z_p^m."""
    mod = p**height
    if not rows:
        return 0
    piv = {}
    for raw in rows:
        row = [x % mod for x in raw]
        for level in range(height):
            div = p**level
            while True:
                idx = next((i for i, x in enumerate(row) if x and (x % (p * div) != 0)), None)
                if idx is None:
                    break
                if idx not in piv:
                    u = pow((row[idx] // div) % (mod // div), -1, mod // div)
                    piv[idx] = (level, [(x * u) % mod for x in row])
                    row = None
                    break
                plevel, prow = piv[idx]
                if plevel > level:
                    u = pow((row[idx] // div) % (mod // div), -1, mod // div)
                    piv[idx] = (level, [(x * u) % mod for x in row])
                    row = prow
                else:
                    fac = (row[idx] // (p**plevel)) % mod
                    row = [(a - fac * b) % mod for a, b in zip(row, prow)]
            if row is None:
                break
    return sum(height - lvl for lvl, _ in piv.values())


def eliminate(rows, images, p, height, modulus):
    """Simultaneous invertible row elimination on (rows, images) through p^(height-1)."""
    rows = [list(row) for row in rows]
    images = [list(row) for row in images]
    start = 0
    for level in range(height):
        divisor = p**level
        while start < len(rows):
            pivot = next(
                ((i, a) for i in range(start, len(rows))
                 for a, x in enumerate(images[i]) if x % (p * divisor)),
                None,
            )
            if pivot is None:
                break
            i, a = pivot
            for arr in (rows, images):
                arr[start], arr[i] = arr[i], arr[start]
            z = pow(images[start][a] // divisor, -1, modulus)
            for arr in (rows, images):
                arr[start] = [x * z % modulus for x in arr[start]]
            for i in range(start + 1, len(rows)):
                t = images[i][a] // divisor
                if t:
                    for arr in (rows, images):
                        arr[i] = [(x - t * y) % modulus for x, y in zip(arr[i], arr[start])]
            start += 1
    return rows[:start], rows[start:]


def q_power(p, h, m):
    """Express q^m in the standard Z_p-basis of O_h = Z_p[q]/Phi_{p^h}(q)."""
    if h == 0:
        return [(0, 1)]
    ph = p**h
    ph1 = p**(h - 1)
    m %= ph
    if m < (p - 1) * ph1:
        return [(m, 1)]
    rem = m - (p - 1) * ph1
    return [(rem + k * ph1, -1) for k in range(p - 1)]


def phi_p(p, i):
    return 1 if i == 0 else (p - 1) * p**(i - 1)


# ---------------------------------------------------------------------------
# Local ring C = U[pi] / (pi^e - p * sum_{i=0}^{e-1} alpha_i pi^i)
# ---------------------------------------------------------------------------

class LocalRing:
    """Exact arithmetic in C = U[pi]/(pi^e - p * alpha(pi)) mod p^prec."""

    def __init__(self, p, f, e, alpha_coeffs, prec=7):
        assert p < e < 2 * p, f"Expected p < e < 2p, got p={p}, e={e}"
        assert gcd(p, e) == 1
        assert len(alpha_coeffs) == e
        assert any(x % p != 0 for x in alpha_coeffs[0]), "alpha_0 must be a unit in U"
        self.p, self.f, self.e, self.prec = p, f, e, prec
        self.mod = p**prec
        self.alpha = [[x % self.mod for x in row] for row in alpha_coeffs]
        self.g = teichmuller_unram_poly(p, f, self.mod)
        self._t_cache = {}
        self._pi_cache = {}

    def t_pow(self, k):
        if self.f == 1:
            return (1,)
        k %= (self.p**self.f - 1)
        if k not in self._t_cache:
            x = [0, 1] + [0] * (self.f - 2)
            self._t_cache[k] = tuple(poly_pow_mod(x, k, self.g, self.mod))
        return self._t_cache[k]

    def u_mul(self, u1, u2):
        if self.f == 1:
            return ((u1[0] * u2[0]) % self.mod,)
        return tuple(poly_mul_mod(u1, u2, self.g, self.mod))

    def sigma_u(self, u):
        out = [0] * self.f
        for a, val in enumerate(u):
            if val:
                tp = self.t_pow(a * self.p)
                for z in range(self.f):
                    out[z] = (out[z] + val * tp[z]) % self.mod
        return tuple(out)

    def pi_pow(self, k):
        if k not in self._pi_cache:
            e, f, p, mod = self.e, self.f, self.p, self.mod
            if k < e:
                out = [0] * (e * f)
                out[k * f] = 1
                self._pi_cache[k] = tuple(out)
            else:
                prev = self.pi_pow(k - 1)
                out = [0] * (e * f)
                for b in range(e - 1):
                    for a in range(f):
                        out[(b + 1) * f + a] = (out[(b + 1) * f + a] + prev[b * f + a]) % mod
                top = prev[(e - 1) * f : e * f]
                if any(top):
                    for b in range(e):
                        prod = self.u_mul(top, self.alpha[b])
                        for a in range(f):
                            out[b * f + a] = (out[b * f + a] + p * prod[a]) % mod
                self._pi_cache[k] = tuple(out)
        return self._pi_cache[k]

    def c_mul(self, x, y):
        e, f, mod = self.e, self.f, self.mod
        out = [0] * (e * f)
        for bx in range(e):
            ux = x[bx * f : (bx + 1) * f]
            if not any(ux):
                continue
            for by in range(e):
                uy = y[by * f : (by + 1) * f]
                if not any(uy):
                    continue
                uprod = self.u_mul(ux, uy)
                pp = self.pi_pow(bx + by)
                for b in range(e):
                    pbu = pp[b * f : (b + 1) * f]
                    if not any(pbu):
                        continue
                    term = self.u_mul(uprod, pbu)
                    for a in range(f):
                        out[b * f + a] = (out[b * f + a] + term[a]) % mod
        return tuple(out)

    def c_add(self, x, y):
        return tuple((a + b) % self.mod for a, b in zip(x, y))

    def c_sub(self, x, y):
        return tuple((a - b) % self.mod for a, b in zip(x, y))

    def c_scale_u(self, u, x):
        e, f = self.e, self.f
        out = [0] * (e * f)
        for b in range(e):
            prod = self.u_mul(u, x[b * f : (b + 1) * f])
            for a in range(f):
                out[b * f + a] = prod[a]
        return tuple(out)

    def u_to_c(self, u):
        return tuple(u) + (0,) * ((self.e - 1) * self.f)

    def _basis_proj(self, Y_chart):
        e, f, mod = self.e, self.f, self.mod
        c = len(Y_chart)
        r = len(Y_chart[0])
        n = r + c
        one_c = (1,) + (0,) * (e * f - 1)
        qcoeff = [
            [
                tuple((-x) % mod for x in Y_chart[t][s])
                if s < r
                else (one_c if s - r == t else (0,) * (e * f))
                for s in range(n)
            ]
            for t in range(c)
        ]

        @lru_cache(maxsize=None)
        def basis(s, a, b):
            ta = self.t_pow(a)
            pb = self.pi_pow(b)
            elem = [0] * (e * f)
            for bb in range(e):
                pbu = pb[bb * f : (bb + 1) * f]
                if any(pbu):
                    term = self.u_mul(ta, pbu)
                    for aa in range(f):
                        elem[bb * f + aa] = term[aa]
            out = []
            for t in range(c):
                out.extend(self.c_mul(qcoeff[t][s], elem))
            return tuple(out)

        return basis

    def deltas_direct_qwitt(self, Y_chart):
        """Engine 1: Direct q-Witt ghost lattice index (IR70 lines 17-29)."""
        p, f, e = self.p, self.f, self.e
        c = len(Y_chart)
        r = len(Y_chart[0])
        n = r + c
        basis = self._basis_proj(Y_chart)

        def direct_E(jj):
            full = c * e * f * p**jj
            pj = p**jj
            rows = []
            for i in range(jj + 1):
                for qm in range(phi_p(p, i)):
                    for s in range(n):
                        for a in range(f):
                            for b in range(e):
                                row = [0] * full
                                for h in range(i + 1):
                                    shift = p**(h - 1) if h else 0
                                    v = p**(i - h)
                                    coeff = basis(s, a * v, b * v)
                                    for z, sign in q_power(p, h, qm):
                                        off = (shift + z) * c * e * f
                                        scale = sign * p**(jj - i)
                                        for pos, x in enumerate(coeff):
                                            if x:
                                                row[off + pos] = (row[off + pos] + scale * x) % pj
                                rows.append(row)
            return c * e * f * (p**jj - 1) // (p - 1) - jj * full + image_length(rows, p, jj)

        E1 = direct_E(1)
        E2 = direct_E(2)
        d1 = E1
        d2 = E2 - (p - 1) * d1
        return [0, d1, d2]

    def deltas_ir70(self, Y_chart):
        """Engine 2: IR70 lattice recursion (9) with c_tr = 3 (exact for j <= 2)."""
        p, f, e, mod = self.p, self.f, self.e, self.mod
        c_tr = 3
        assert self.prec >= 2 + c_tr + 2
        c = len(Y_chart)
        r = len(Y_chart[0])
        n = r + c
        basis = self._basis_proj(Y_chart)

        positions = [(-1, 0, s, a) for s in range(n) for a in range(f)]
        positions += [
            (l, b, s, a)
            for l in range(c_tr)
            for b in range(1, e)
            for s in range(n)
            for a in range(f)
        ]
        size = len(positions)
        index = {x: i for i, x in enumerate(positions)}
        projection = []
        shifts = []
        for l, b, s, a in positions:
            k = max(0, l)
            projection.append([p**(c_tr - k) * x % mod for x in basis(s, a * p**k, b * p**k)])
            if l < 0:
                tp = self.t_pow(a * p)
                shifts.append([(index[-1, 0, s, z], tp[z]) for z in range(f) if tp[z]])
            elif l + 1 < c_tr:
                shifts.append([(index[l + 1, b, s, a], p)])
            else:
                shifts.append([])

        def fresh(level):
            return [
                [p**level * int(i == t) for t in range(size)]
                for i, key in enumerate(positions)
                if key[0] <= 0
            ]

        def project(x):
            row = [0] * (f * e * c)
            for i, v in enumerate(x):
                if v:
                    for t, y in enumerate(projection[i]):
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
        ds = []
        for level in range(3):
            ims = [project(x) for x in rows]
            ds.append(image_length(ims, p, level + c_tr))
            if level == 2:
                break
            pivots, others = eliminate(rows, ims, p, level + c_tr + 1, mod)
            nxt = fresh(level + 1)
            nxt.extend(shifted(x) for x in others)
            nxt.extend(shifted([p * y for y in x]) for x in pivots)
            rows, _ = eliminate(nxt, nxt, p, self.prec, mod)
        return ds

    def deltas_decomp(self, Y_chart):
        """Engine 3: Exact Theorem A decomposition of Pi(Y_1)/C^c and Pi(Y_2)/C^c."""
        p, f, e, mod = self.p, self.f, self.e, self.mod
        c = len(Y_chart)
        r = len(Y_chart[0])

        def sigma_c_comp(vec, b):
            return self.sigma_u(vec[b * f : (b + 1) * f])

        p_pi_psi, w0_free, w0_dep, w1_free, w1_dep = [], [], [], [], []
        for col in range(r):
            for jj in range(e):
                for aa in range(f):
                    s_el = [0] * (e * f)
                    s_el[jj * f + aa] = 1
                    s_el = tuple(s_el)
                    y_vec = [self.c_mul(Y_chart[t][col], s_el) for t in range(c)]
                    res = [[0] * (e * f) for _ in range(c)]
                    for b in range(e):
                        sb = sigma_c_comp(s_el, b)
                        pbp = self.pi_pow(b * p)
                        for t in range(c):
                            yb_t = sigma_c_comp(y_vec[t], b)
                            diff = self.c_sub(self.u_to_c(yb_t), self.c_scale_u(sb, Y_chart[t][col]))
                            res[t] = list(self.c_add(res[t], self.c_mul(pbp, diff)))
                    p_pi_psi.append([x for row in res for x in row])
                    w0_free.append((col, s_el[0:f]))
                    w0_dep.append([y_vec[t][0:f] for t in range(c)])
                    w1_free.append((col, s_el[f : 2 * f]))
                    w1_dep.append([y_vec[t][f : 2 * f] for t in range(c)])

        d1 = image_length(p_pi_psi, p, 1)
        num_b = len(p_pi_psi)
        id_rows = [[int(i == k) for k in range(num_b)] for i in range(num_b)]
        _, ker_combos = eliminate(id_rows, p_pi_psi, p, 1, mod)

        p2 = p * p
        y2_rows = [[(p * x) % p2 for x in flat] for flat in p_pi_psi]
        for idx in range(num_b):
            col, s0 = w0_free[idx]
            s0_2 = self.sigma_u(self.sigma_u(s0))
            flat = []
            for t in range(c):
                y0_2 = self.sigma_u(self.sigma_u(w0_dep[idx][t]))
                diff = self.c_sub(self.u_to_c(y0_2), self.c_scale_u(s0_2, Y_chart[t][col]))
                flat.extend([(p * x) % p2 for x in diff])
            y2_rows.append(flat)

        pip = self.pi_pow(p)
        pip2 = self.pi_pow(p * p)
        for combo in ker_combos:
            comb_psi = [0] * (c * e * f)
            comb_s0 = [[0] * f for _ in range(r)]
            comb_y0 = [[0] * f for _ in range(c)]
            comb_s1 = [[0] * f for _ in range(r)]
            comb_y1 = [[0] * f for _ in range(c)]
            for idx, coeff in enumerate(combo):
                if not coeff:
                    continue
                for k, val in enumerate(p_pi_psi[idx]):
                    comb_psi[k] = (comb_psi[k] + coeff * val) % mod
                col, s0 = w0_free[idx]
                for a in range(f):
                    comb_s0[col][a] = (comb_s0[col][a] + coeff * s0[a]) % mod
                for t in range(c):
                    for a in range(f):
                        comb_y0[t][a] = (comb_y0[t][a] + coeff * w0_dep[idx][t][a]) % mod
                col1, s1 = w1_free[idx]
                for a in range(f):
                    comb_s1[col1][a] = (comb_s1[col1][a] + coeff * s1[a]) % mod
                for t in range(c):
                    for a in range(f):
                        comb_y1[t][a] = (comb_y1[t][a] + coeff * w1_dep[idx][t][a]) % mod
            assert all(x % p == 0 for x in comb_psi)
            dw = [((-x) % mod) // p for x in comb_psi]
            s0_2 = [self.sigma_u(self.sigma_u(v)) for v in comb_s0]
            s1_2 = [self.sigma_u(self.sigma_u(v)) for v in comb_s1]
            flat = []
            for t in range(c):
                term0 = self.u_to_c(self.sigma_u(self.sigma_u(comb_y0[t])))
                for col in range(r):
                    term0 = self.c_sub(term0, self.c_scale_u(s0_2[col], Y_chart[t][col]))
                term1_inner = self.u_to_c(self.sigma_u(self.sigma_u(comb_y1[t])))
                for col in range(r):
                    term1_inner = self.c_sub(term1_inner, self.c_scale_u(s1_2[col], Y_chart[t][col]))
                term1 = self.c_mul(pip2, term1_inner)
                dt = dw[t * e * f : (t + 1) * e * f]
                term2 = [(p * x) % mod for x in self.u_to_c(self.sigma_u(dt[0:f]))]
                term3 = [(p * x) % mod for x in self.c_mul(pip, self.u_to_c(self.sigma_u(dt[f : 2 * f])))]
                flat.extend([(term0[k] + term1[k] + term2[k] + term3[k]) % p2 for k in range(e * f)])
            y2_rows.append(flat)
        d2 = image_length(y2_rows, p, 2)
        return [0, d1, d2]

    def change_uniformizer(self, pi_new_in_base, Y_base):
        """Exact change of uniformizer pi -> pi' = pi_new_in_base in C.
        Returns (alpha_new, Y_new) expressing (pi')^e = p * alpha_new(pi') and Y_base in pi'-basis."""
        e, f, p, mod = self.e, self.f, self.p, self.mod
        one = (1,) + (0,) * (e * f - 1)
        pows = [one]
        for _ in range(e):
            pows.append(self.c_mul(pows[-1], pi_new_in_base))
        cols = []
        for b in range(e):
            for a in range(f):
                ta = self.u_to_c(self.t_pow(a))
                cols.append(self.c_mul(ta, pows[b]))
        N = e * f
        aug = [[cols[col][row] % mod for col in range(N)] + [int(row == k) for k in range(N)] for row in range(N)]
        for col in range(N):
            piv_row = next(row for row in range(col, N) if aug[row][col] % p != 0)
            aug[col], aug[piv_row] = aug[piv_row], aug[col]
            inv = pow(aug[col][col], -1, mod)
            aug[col] = [(v * inv) % mod for v in aug[col]]
            for row in range(N):
                if row != col and aug[row][col]:
                    fac = aug[row][col]
                    aug[row] = [(aug[row][k] - fac * aug[col][k]) % mod for k in range(2 * N)]
        Minv = [row[N:] for row in aug]

        def to_new(vec):
            return tuple(sum(Minv[i][k] * vec[k] for k in range(N)) % mod for i in range(N))

        pie_new = to_new(pows[e])
        assert all(x % p == 0 for x in pie_new)
        alpha_new = [[(pie_new[b * f + a] // p) % (mod // p) for a in range(f)] for b in range(e)]
        assert any(x % p != 0 for x in alpha_new[0])
        Y_new = [[to_new(entry) for entry in row] for row in Y_base]
        return alpha_new, Y_new

    def phi2_single(self, Y_chart, s_vec):
        """Compute p^2 * Pi(Phi_2(w)) mod p^2 C^c directly for a single w=(s, Ys) in L_ker."""
        p, f, e, mod = self.p, self.f, self.e, self.mod
        c = len(Y_chart)
        r = len(Y_chart[0])
        y_vec = []
        for t in range(c):
            acc = (0,) * (e * f)
            for col in range(r):
                acc = self.c_add(acc, self.c_mul(Y_chart[t][col], s_vec[col]))
            y_vec.append(acc)
        p_pi_psi = []
        for t in range(c):
            acc = (0,) * (e * f)
            for b in range(e):
                pbp = self.pi_pow(b * p)
                yb = self.sigma_u(y_vec[t][b * f : (b + 1) * f])
                diff = self.u_to_c(yb)
                for col in range(r):
                    sb = self.sigma_u(s_vec[col][b * f : (b + 1) * f])
                    diff = self.c_sub(diff, self.c_scale_u(sb, Y_chart[t][col]))
                acc = self.c_add(acc, self.c_mul(pbp, diff))
            p_pi_psi.append(acc)
        assert all(x % p == 0 for row in p_pi_psi for x in row), "w not in L_ker"
        dw = [[((-x) % mod) // p for x in row] for row in p_pi_psi]
        s0_2 = [self.sigma_u(self.sigma_u(s_vec[col][0:f])) for col in range(r)]
        s1_2 = [self.sigma_u(self.sigma_u(s_vec[col][f : 2 * f])) for col in range(r)]
        pip = self.pi_pow(p)
        pip2 = self.pi_pow(p * p)
        p2 = p * p
        out = []
        for t in range(c):
            term0 = self.u_to_c(self.sigma_u(self.sigma_u(y_vec[t][0:f])))
            for col in range(r):
                term0 = self.c_sub(term0, self.c_scale_u(s0_2[col], Y_chart[t][col]))
            term1_in = self.u_to_c(self.sigma_u(self.sigma_u(y_vec[t][f : 2 * f])))
            for col in range(r):
                term1_in = self.c_sub(term1_in, self.c_scale_u(s1_2[col], Y_chart[t][col]))
            term1 = self.c_mul(pip2, term1_in)
            term2 = [(p * x) % mod for x in self.u_to_c(self.sigma_u(dw[t][0:f]))]
            term3 = [(p * x) % mod for x in self.c_mul(pip, self.u_to_c(self.sigma_u(dw[t][f : 2 * f])))]
            out.append(tuple((term0[k] + term1[k] + term2[k] + term3[k]) % p2 for k in range(e * f)))
        return out

    def w1_closed_form(self, Y_chart, s1_list, use_sigma1=False, old_delta_23=False, drop_alpha1_t2=False):
        """Evaluate p^2 * w_1(s_1) mod p^2 C^c directly from the Theorem A(4) closed form.
        Optional boolean flags enable isolated negative-control mutations (D1a/D1b/D1c)."""
        p, f, e, mod = self.p, self.f, self.e, self.mod
        c = len(Y_chart)
        r = len(Y_chart[0])
        p2 = p * p

        def B(i, row, col):
            return Y_chart[row][col][i * f : (i + 1) * f]

        def D_mat(row, col):
            b0 = B(0, row, col)
            sb0 = self.sigma_u(b0)
            return tuple((a - b) % mod for a, b in zip(sb0, b0))

        def u_add(u1, u2):
            return tuple((a + b) % mod for a, b in zip(u1, u2))

        def u_sub(u1, u2):
            return tuple((a - b) % mod for a, b in zip(u1, u2))

        def u_zero():
            return (0,) * f

        a0 = tuple(self.alpha[0])
        a1 = tuple(self.alpha[1])
        sa0 = self.sigma_u(a0)
        sa1 = self.sigma_u(a1)
        z1 = [self.sigma_u(v) for v in s1_list]
        sz1 = [self.sigma_u(v) for v in z1]
        s_pow = z1 if use_sigma1 else sz1
        b2_flag = ((p, e) == (2, 3)) if old_delta_23 else (e == 2 * p - 1)

        def mv(mat_fn, vec_list, row):
            acc = u_zero()
            for col in range(r):
                acc = u_add(acc, self.u_mul(mat_fn(row, col), vec_list[col]))
            return acc

        out = []
        for row in range(c):
            assert all(x % p == 0 for x in mv(D_mat, z1, row))
            for i in range(1, e - p):
                assert all(x % p == 0 for x in mv(lambda rw, cl, ii=i: B(ii, rw, cl), z1, row))
            sB_ep = mv(lambda rw, cl: self.sigma_u(B(e - p, rw, cl)), s_pow, row)
            slot0 = self.u_mul(sa0, sB_ep)
            sB_ep1 = mv(lambda rw, cl: self.sigma_u(B(e - p + 1, rw, cl)), s_pow, row)
            slotp = u_add(self.u_mul(sa1, sB_ep), self.u_mul(sa0, sB_ep1))
            if b2_flag:
                s2B1 = mv(lambda rw, cl: self.sigma_u(self.sigma_u(B(1, rw, cl))), sz1, row)
                slotp = u_sub(slotp, self.u_mul(sa0, s2B1))
            vec = [0] * (e * f)
            for a in range(f):
                vec[0 * f + a] = (vec[0 * f + a] + p * slot0[a]) % p2
                vec[p * f + a] = (vec[p * f + a] + p * slotp[a]) % p2
            D_sz1 = mv(D_mat, sz1, row)
            if (p, e) == (3, 5):
                t2_4 = self.u_mul(a0, D_sz1)
                for a in range(f):
                    vec[4 * f + a] = (vec[4 * f + a] + p * t2_4[a]) % p2
            elif (p, e) == (2, 3):
                B1_sz1 = mv(lambda rw, cl: B(1, rw, cl), sz1, row)
                t2_1 = self.u_mul(a0, D_sz1)
                t2_2 = u_sub(u_zero() if drop_alpha1_t2 else self.u_mul(a1, D_sz1), self.u_mul(a0, B1_sz1))
                for a in range(f):
                    vec[1 * f + a] = (vec[1 * f + a] + p * t2_1[a]) % p2
                    vec[2 * f + a] = (vec[2 * f + a] + p * t2_2[a]) % p2
            out.append(tuple(vec))
        return out


# ---------------------------------------------------------------------------
# Exact formulas & explicit witnesses (Theorems B and C)
# ---------------------------------------------------------------------------

def rank1_exact_uv(p, e, f, c):
    """Exact Theorem B (u_1, v_1) for r = 1, p < e < 2p, f >= 1, c >= 1."""
    assert p < e < 2 * p and f >= 1 and c >= 1
    u1 = 1 if (f == 1 and e == p + 1) else 2
    if e == 2 * p - 1 and f >= 2 and not (p == 2 and (f == 2 or c == 1)):
        v1 = 4
    else:
        v1 = 3
    return u1, v1


def rank1_witness(p, e, f, c):
    """Explicit rank-1 attaining chart Y (c x 1) for Theorem B."""
    zero = (0,) * (e * f)
    Y = [[zero] for _ in range(c)]
    if f == 1:
        # Y = (pi, 0, ..., 0)^T attains (1, 3) for e = p+1 and (2, 3) for e >= p+2.
        v = [0] * (e * f)
        v[1 * f] = 1
        Y[0][0] = tuple(v)
    elif p == 2 and e == 3 and f >= 3 and c >= 2:
        # Y = (t, t^2, 0, ..., 0)^T: D = (t^2+t, t^4+t^2) is k-independent of sigma(D)!
        v0 = [0] * (e * f)
        v0[1] = 1
        v1 = [0] * (e * f)
        v1[2] = 1
        Y[0][0] = tuple(v0)
        Y[1][0] = tuple(v1)
    else:
        # Y = (t + pi, 0, ..., 0)^T attains (2, 3) for e <= 2p-2 or (2,3,f=2/c=1),
        # and (2, 4) for e = 2p-1, p >= 3, f >= 2!
        v = [0] * (e * f)
        v[1] = 1        # t (non-prime-field Teichmuller unit, sigma(t) - t != 0)
        v[1 * f] = 1    # pi
        Y[0][0] = tuple(v)
    return Y


def general_u(p, e, f, r, c):
    """Exact depth-1 maximum u = max(delta_1 / f) from FixedRanks.md for p < e < 2p."""
    sf = int(f == 1)
    return min(r, p * c) + min(r, (e - sf - p) * c)


def second_pole_cap(p, e, f, c):
    """Exact second-pole capacity t(p, e, f, c) for p < e < 2p."""
    if f == 1:
        return (e - p - 1) * c
    if f == 2:
        return (e - 1) * c
    return e * c


def general_upper_E2_over_f(p, e, f, r, c):
    """Proved universal upper bound on E_2(W)/f (Theorems B & C) for all r >= 1, p < e < 2p."""
    if r == 1:
        u1, v1 = rank1_exact_uv(p, e, f, c)
        return (p - 1) * u1 + v1
    u = general_u(p, e, f, r, c)
    t = second_pole_cap(p, e, f, c)
    if r >= p * c:
        return (p - 1) * u + e * c + min(r - p * c, t)
    sf = int(f == 1)
    s_ext = (2 + int((p, e) in ((2, 3), (3, 5)) and f >= 3)) * c
    b1 = e * c
    b2 = u + s_ext
    b3 = 2 * r + min(r, (2 - sf) * c) + int(e == 2 * p - 1 and f >= 2) * min(r, c)
    return (p - 1) * u + min(b1, b2, b3)


def large_rank_witness(p, e, f, r, c):
    """Explicit attaining chart Y (c x r) for Theorem C when r >= p*c."""
    assert r >= p * c
    zero = (0,) * (e * f)
    Y = [[zero for _ in range(r)] for _ in range(c)]

    def elem(b, a):
        v = [0] * (e * f)
        v[b * f + a] = 1
        return tuple(v)

    col = 0
    if f == 1:
        # First p*c columns: pi^i * e_j for 1 <= i <= p, 1 <= j <= c
        for i in range(1, p + 1):
            for j in range(c):
                Y[j][col] = elem(i, 0)
                col += 1
        # Extra columns (up to (e - p - 1)*c): pi^(p + i) * e_j for 1 <= i <= e - p - 1
        for i in range(1, e - p):
            for j in range(c):
                if col >= r:
                    return Y
                Y[j][col] = elem(p + i, 0)
                col += 1
        return Y

    # f >= 2:
    # First p*c columns: t * e_j (c cols) and pi^i * e_j for 1 <= i <= p-1 ((p-1)*c cols)
    for j in range(c):
        Y[j][col] = elem(0, 1)
        col += 1
    for i in range(1, p):
        for j in range(c):
            Y[j][col] = elem(i, 0)
            col += 1
    # Kind A: pi^(p + i) * e_j for 0 <= i <= e - p - 1  ((e - p)*c cols)
    for i in range(0, e - p):
        for j in range(c):
            if col >= r:
                return Y
            Y[j][col] = elem(p + i, 0)
            col += 1
    # Kind B: t * pi^i * e_j for 1 <= i <= p - 1  ((p - 1)*c cols)
    for i in range(1, p):
        for j in range(c):
            if col >= r:
                return Y
            Y[j][col] = elem(i, 1)
            col += 1
    # Kind C (only f >= 3): t^2 * e_j for 1 <= j <= c (c cols)
    if f >= 3:
        for j in range(c):
            if col >= r:
                return Y
            Y[j][col] = elem(0, 2)
            col += 1
    return Y


# ---------------------------------------------------------------------------
# Verification suite
# ---------------------------------------------------------------------------

def run_all_checks():
    counts = {
        "valuation_tails": 0,
        "three_way_direct": 0,
        "two_way_ir70_decomp": 0,
        "rank1_witnesses": 0,
        "rank1_exhaustive_charts": 0,
        "rank1_random_upper": 0,
        "large_rank_witnesses": 0,
        "middle_rank_witnesses": 0,
        "general_rank_upper": 0,
        "uniformizer_invariance": 0,
        "w1_formula_checks": 0,
        "f1_second_pole_checks": 0,
        "negative_controls": 0,
    }

    # --- CHECK 1: Exact Fraction classification of all valuation tails (l=0,1,2) ---
    for p in (2, 3, 5, 7, 11):
        for e in range(p + 1, 2 * p):
            assert gcd(p, e) == 1
            for l in (0, 1, 2):
                for b in range(1, e):
                    v_pi = b * p**l - l * e
                    v_p = Fraction(v_pi, e)
                    if l == 0:
                        assert v_p > 0
                    elif l == 1 and b == 1:
                        assert Fraction(-1, 1) < v_p < 0
                    elif l == 1 and b >= 2:
                        assert v_p > 0
                        if b == 2:
                            assert (v_pi == 1) == (e == 2 * p - 1)
                    elif l == 2 and b == 1:
                        assert (v_p < 0) == ((p, e) in ((2, 3), (3, 5)))
                        assert v_p > Fraction(-1, 1)  # NEVER reaches -1 (no 1/p^2 pole!)
                        assert v_p + 1 > 0            # p * (pi^(p^2)/p^2) is ALWAYS integral!
                    else:
                        assert v_pi >= 2 and v_p > 0
                    counts["valuation_tails"] += 1

    # --- CHECK 2: Three-way verification (Direct q-Witt == IR70 == Theorem A decomp) ---
    rng = Random(20261213)
    for p, f, e in ((2, 1, 3), (2, 2, 3), (3, 1, 4), (3, 1, 5)):
        alphas = [
            [[1] + [0] * (f - 1)] + [[0] * f] * (e - 1),
            [[1] + [0] * (f - 1), [1] + [0] * (f - 1)] + [[0] * f] * (e - 2),
        ]
        if f >= 2:
            alphas.append([[0, 1] + [0] * (f - 2)] + [[0] * f] * (e - 1))
        for alpha in alphas:
            R = LocalRing(p, f, e, alpha, prec=7)
            for r, c in ((1, 1), (2, 1)):
                if c * e * f * p * p > 36:
                    continue
                for trial in range(2):
                    Y = [
                        [tuple(rng.randrange(p * p) for _ in range(e * f)) for _ in range(r)]
                        for _ in range(c)
                    ]
                    d_dir = R.deltas_direct_qwitt(Y)
                    d_ir = R.deltas_ir70(Y)
                    d_dec = R.deltas_decomp(Y)
                    assert d_dir == d_ir == d_dec, (p, f, e, r, c, d_dir, d_ir, d_dec)
                    counts["three_way_direct"] += 1

    for p, f, e in (
        (2, 3, 3), (3, 2, 4), (3, 2, 5), (3, 3, 5),
        (5, 1, 6), (5, 1, 9), (5, 2, 6), (5, 2, 9),
    ):
        alphas = [
            [[1] + [0] * (f - 1)] + [[0] * f] * (e - 1),
            [[1] + [0] * (f - 1), [1] + [0] * (f - 1)] + [[0] * f] * (e - 2),
        ]
        for alpha in alphas:
            R = LocalRing(p, f, e, alpha, prec=7)
            Y = [[tuple(rng.randrange(p * p) for _ in range(e * f))] for _ in range(1)]
            d_ir = R.deltas_ir70(Y)
            d_dec = R.deltas_decomp(Y)
            assert d_ir == d_dec, (p, f, e, d_ir, d_dec)
            counts["two_way_ir70_decomp"] += 1

    # --- CHECK 3: Theorem B (Rank-1 exact attainment, non-isomorphic fields, & exhaustive spectra) ---
    r1_cases = [
        # Regime I: f=1, e=p+1
        (2, 1, 3, 1), (2, 1, 3, 2), (3, 1, 4, 1), (3, 1, 4, 2), (5, 1, 6, 1), (7, 1, 8, 1),
        # Regime II: f=1, p+2 <= e < 2p
        (3, 1, 5, 1), (3, 1, 5, 2), (5, 1, 7, 1), (5, 1, 8, 1), (5, 1, 9, 1), (7, 1, 13, 1),
        # Regime III: f >= 2, p < e <= 2p-2
        (3, 2, 4, 1), (3, 2, 4, 2), (3, 3, 4, 1), (5, 2, 6, 1), (5, 2, 7, 1), (7, 2, 10, 1),
        # Regime IVa: p=2, e=3, (f=2 or c=1)
        (2, 2, 3, 1), (2, 2, 3, 2), (2, 2, 3, 3), (2, 3, 3, 1), (2, 4, 3, 1),
        # Regime IVb: p=2, e=3, f >= 3 and c >= 2
        (2, 3, 3, 2), (2, 3, 3, 3), (2, 4, 3, 2),
        # Regime IVc: e = 2p-1, p >= 3, f >= 2
        (3, 2, 5, 1), (3, 2, 5, 2), (3, 3, 5, 1), (5, 2, 9, 1), (5, 3, 9, 1), (7, 2, 13, 1),
    ]
    for p, f, e, c in r1_cases:
        u1, v1 = rank1_exact_uv(p, e, f, c)
        Y_wit = rank1_witness(p, e, f, c)
        # Test across binomial, non-binomial twist, and (when applicable) non-isomorphic alpha_0!
        alphas = [
            [[1] + [0] * (f - 1)] + [[0] * f] * (e - 1),
            [[1] + [0] * (f - 1), [1] + [0] * (f - 1)] + [[0] * f] * (e - 2),
        ]
        if f == 1 and gcd(e, p - 1) > 1:
            # Non-isomorphic tame field: e.g. pi^4 = -3 (p=3,e=4), pi^6 = 2*5 (p=5,e=6)
            non_eth = next(a for a in range(2, p) if pow(a, (p - 1) // gcd(e, p - 1), p) != 1)
            alphas.append([[non_eth]] + [[0]] * (e - 1))
        elif f >= 2:
            # Non-prime-field leading unit alpha_0 = t (e.g. non-isomorphic pi^3 = 2*omega at p=2,f=2,e=3)
            alphas.append([[0, 1] + [0] * (f - 2)] + [[0] * f] * (e - 1))

        for alpha in alphas:
            R = LocalRing(p, f, e, alpha, prec=4)
            ds = R.deltas_decomp(Y_wit)
            assert ds == [0, f * u1, f * v1], (p, f, e, c, alpha, ds, u1, v1)
            counts["rank1_witnesses"] += 1

        # Random upper-bound checks on this case (with twisted alpha)
        R_tw = LocalRing(p, f, e, alphas[1], prec=4)
        for _ in range(10):
            Y = [[tuple(rng.randrange(p * p) for _ in range(e * f))] for _ in range(c)]
            _, d1, d2 = R_tw.deltas_decomp(Y)
            assert d1 % f == 0 and d2 % f == 0
            assert d1 <= f * u1 and d2 <= f * v1
            assert (p - 1) * d1 + d2 <= f * ((p - 1) * u1 + v1)
            counts["rank1_random_upper"] += 1

    # Exhaustive rank-1 finite-chart checks (including all 64 mod-4 charts for p=2,f=1,e=3!)
    R213 = LocalRing(2, 1, 3, [[1], [0], [0]], prec=4)
    spec_213 = set()
    for a0, a1, a2 in product(range(4), repeat=3):
        _, d1, d2 = R213.deltas_decomp([[(a0, a1, a2)]])
        spec_213.add((d1, d2))
        counts["rank1_exhaustive_charts"] += 1
    assert spec_213 == {(0, 0), (0, 1), (1, 1), (1, 3)}, spec_213

    R223 = LocalRing(2, 2, 3, [[1, 0], [0, 0], [0, 0]], prec=4)
    max_y_p2f2e3c1 = 0
    for coeffs in product(range(2), repeat=6):
        _, d1, d2 = R223.deltas_decomp([[coeffs]])
        assert d1 % 2 == 0 and d2 % 2 == 0
        assert d1 // 2 <= 2 and d2 // 2 <= 3
        max_y_p2f2e3c1 = max(max_y_p2f2e3c1, d2 // 2)
        counts["rank1_exhaustive_charts"] += 1
    # Also check all 64 p-divisible Case-C charts Y = 2*Y_tilde at p=2,f=2,e=3!
    for coeffs in product(range(2), repeat=6):
        _, d1, d2 = R223.deltas_decomp([[tuple(2 * x for x in coeffs)]])
        assert d1 == 0 and d2 // 2 <= 1
        counts["rank1_exhaustive_charts"] += 1
    assert max_y_p2f2e3c1 == 3

    R314 = LocalRing(3, 1, 4, [[1], [0], [0], [0]], prec=4)
    spec_314_mod3 = set()
    for a1, a2, a3 in product(range(3), repeat=3):
        _, d1, d2 = R314.deltas_decomp([[(0, a1, a2, a3)]])
        spec_314_mod3.add((d1, d2))
        counts["rank1_exhaustive_charts"] += 1
    assert spec_314_mod3 == {(0, 0), (1, 1), (1, 2), (1, 3)}, spec_314_mod3

    R315 = LocalRing(3, 1, 5, [[1], [0], [0], [0], [0]], prec=4)
    spec_315_mod3 = set()
    for a1, a2, a3, a4 in product(range(3), repeat=4):
        _, d1, d2 = R315.deltas_decomp([[(0, a1, a2, a3, a4)]])
        spec_315_mod3.add((d1, d2))
        counts["rank1_exhaustive_charts"] += 1
    assert max(2 * x + y for x, y in spec_315_mod3) == 7
    assert (2, 3) in spec_315_mod3

    # --- CHECK 4: Theorem C (Large-rank r >= pc exact attainment & universal upper bound) ---
    large_cases = [
        (2, 1, 3, 1), (2, 1, 3, 2), (2, 2, 3, 1), (2, 3, 3, 1),
        (3, 1, 4, 1), (3, 1, 5, 1), (3, 1, 5, 2), (3, 2, 4, 1), (3, 2, 5, 1), (3, 3, 5, 1),
        (5, 1, 6, 1), (5, 1, 7, 1), (5, 1, 9, 1), (5, 2, 6, 1), (5, 2, 9, 1),
    ]
    for p, f, e, c in large_cases:
        alpha_tw = [[1] + [0] * (f - 1), [1] + [0] * (f - 1)] + [[0] * f] * (e - 2)
        R = LocalRing(p, f, e, alpha_tw, prec=4)
        t = second_pole_cap(p, e, f, c)
        for r in range(p * c, p * c + t + 2):
            Y_wit = large_rank_witness(p, e, f, r, c)
            _, d1, d2 = R.deltas_decomp(Y_wit)
            u = general_u(p, e, f, r, c)
            want_y = e * c + min(r - p * c, t)
            assert (d1, d2) == (f * u, f * want_y), (p, f, e, c, r, d1, d2, u, want_y)
            assert (p - 1) * d1 + d2 == f * general_upper_E2_over_f(p, e, f, r, c)
            counts["large_rank_witnesses"] += 1

        # Universal upper bound check across middle ranks (1 < r < pc) and large ranks (r >= pc)
        test_ranks = sorted({r for r in (2, p * c - 1, p * c, p * c + 1) if r >= 2})
        for r in test_ranks:
            ub = f * general_upper_E2_over_f(p, e, f, r, c)
            u_cap = f * general_u(p, e, f, r, c)
            for _ in range(8):
                Y = [
                    [tuple(rng.randrange(p * p) for _ in range(e * f)) for _ in range(r)]
                    for _ in range(c)
                ]
                _, d1, d2 = R.deltas_decomp(Y)
                assert d1 <= u_cap
                assert (p - 1) * d1 + d2 <= ub, (p, f, e, c, r, d1, d2, ub)
                counts["general_rank_upper"] += 1

    # --- CHECK 5: Arbitrary uniformizers pi' = u*pi (invariance vs fixed-coordinate shift) ---
    # 5a. Uniformizer invariance across both pure-unit and non-binomial twists
    unif_tests = [
        # (p, f, e, base_alpha, pi_new, Y_base)
        (2, 1, 3, [[1], [0], [0]], (0, 1, 1), [[(0, 1, 0)]]),
        (3, 1, 4, [[1], [0], [0], [0]], (0, 2, 1, 1), [[(0, 1, 2, 1)]]),
        (3, 1, 5, [[1], [0], [0], [0], [0]], (0, 1, 2, 0, 1), [[(0, 1, 1, 0, 2), (0, 0, 1, 1, 0)]]),
        (3, 2, 5, [[1, 0], [0, 0], [0, 0], [0, 0], [0, 0]],
         (0, 0, 1, 1, 1, 0, 0, 0, 0, 0), [[(0, 1, 1, 0, 2, 1, 0, 0, 1, 0)]]),
        (5, 1, 6, [[1], [0], [0], [0], [0], [0]], (0, 2, 3, 1, 0, 0), [[(0, 1, 0, 2, 0, 1)]]),
    ]
    for p, f, e, a_base, pi_new, Y_base in unif_tests:
        R_base = LocalRing(p, f, e, a_base, prec=7)
        ds_base = R_base.deltas_ir70(Y_base)
        a_new, Y_new = R_base.change_uniformizer(pi_new, Y_base)
        R_new = LocalRing(p, f, e, a_new, prec=6)
        ds_new = R_new.deltas_decomp(Y_new)
        assert ds_base == ds_new, (p, f, e, ds_base, ds_new)
        counts["uniformizer_invariance"] += 1

    # 5b. EX1: p=3, f=2, e=5, r=2, c=1, Y = (pi^2, 3*t) (non-binomial twist alpha_1)
    Y_ex1 = [
        [
            (0, 0, 0, 0, 1, 0, 0, 0, 0, 0),  # pi^2
            (0, 3, 0, 0, 0, 0, 0, 0, 0, 0),  # 3*t
        ]
    ]
    R_ex1_bin = LocalRing(3, 2, 5, [[1, 0], [0, 0], [0, 0], [0, 0], [0, 0]], prec=7)
    R_ex1_tw1 = LocalRing(3, 2, 5, [[1, 0], [1, 0], [0, 0], [0, 0], [0, 0]], prec=7)
    ds_ex1_bin = R_ex1_bin.deltas_ir70(Y_ex1)
    ds_ex1_tw1 = R_ex1_tw1.deltas_ir70(Y_ex1)
    assert ds_ex1_bin == [0, 2, 4] and ds_ex1_tw1 == [0, 2, 6]
    # True uniformizer shift pi' = pi*(1 + pi) preserves [0, 2, 4]; dropping alpha_1 gives [0, 2, 6]!
    pi_ex1_new = (0, 0, 1, 0, 1, 0, 0, 0, 0, 0)
    a_ex1_new, Y_ex1_new = R_ex1_bin.change_uniformizer(pi_ex1_new, Y_ex1)
    assert [x % 3 for x in a_ex1_new[1]] == [2, 0]  # alpha'_1 = e*u_1 = 5 = 2 mod 3
    R_ex1_true = LocalRing(3, 2, 5, a_ex1_new, prec=7)
    ds_ex1_true_new = R_ex1_true.deltas_ir70(Y_ex1_new)
    assert ds_ex1_true_new == [0, 2, 4]
    a_ex1_naive = [a_ex1_new[0]] + [[0, 0]] * 4
    R_ex1_naive = LocalRing(3, 2, 5, a_ex1_naive, prec=7)
    ds_ex1_naive = R_ex1_naive.deltas_ir70(Y_ex1_new)
    assert ds_ex1_naive == [0, 2, 6]
    counts["uniformizer_invariance"] += 1

    # 5c. EX2: p=2, f=3, e=3, r=2, c=2, pure-unit alpha_0 shift (l=2, b=1 tail pi^4/4)
    Y_ex2 = [
        [(0, 0, 0, 0, 1, 0, 0, 0, 0), (0, 2, 2, 0, 0, 0, 0, 0, 0)],  # (t*pi,   2*(t+t^2))
        [(0, 0, 0, 0, 0, 1, 0, 0, 0), (0, 2, 0, 0, 0, 0, 0, 0, 0)],  # (t^2*pi, 2*t)
    ]
    R_ex2_a1 = LocalRing(2, 3, 3, [[1, 0, 0], [0, 0, 0], [0, 0, 0]], prec=7)
    R_ex2_at = LocalRing(2, 3, 3, [[0, 1, 0], [0, 0, 0], [0, 0, 0]], prec=7)
    ds_ex2_a1 = R_ex2_a1.deltas_ir70(Y_ex2)
    ds_ex2_at = R_ex2_at.deltas_ir70(Y_ex2)
    assert ds_ex2_a1 == [0, 3, 9] and ds_ex2_at == [0, 3, 12]
    # Pure unit scaling pi' = t^5 * pi gives (pi')^3 = t^15 * 2 = 2*t and preserves [0, 3, 9]!
    t5 = R_ex2_a1.t_pow(5)
    pi_ex2_new = (0, 0, 0) + t5 + (0, 0, 0)
    a_ex2_new, Y_ex2_new = R_ex2_a1.change_uniformizer(pi_ex2_new, Y_ex2)
    assert [x % 2 for x in a_ex2_new[0]] == [0, 1, 0]  # alpha'_0 = t mod 2
    R_ex2_scaled = LocalRing(2, 3, 3, a_ex2_new, prec=7)
    ds_ex2_scaled = R_ex2_scaled.deltas_ir70(Y_ex2_new)
    assert ds_ex2_scaled == [0, 3, 9]
    counts["uniformizer_invariance"] += 1

    # 5d. EX3: Rank-1 fixed-coordinate alpha-invariance (contrasting with EX1/EX2 at r=2)
    # Test Case A, B, C rank-1 charts across binomial, non-binomial alpha_1, and alpha_0=t
    for p, f, e, c, Y_r1 in (
        (3, 2, 5, 1, [[(0, 0, 0, 0, 1, 0, 0, 0, 0, 0)]]),  # Case B: pi^2
        (3, 2, 5, 1, [[(0, 1, 1, 0, 0, 0, 0, 0, 0, 0)]]),  # Case A: t + pi
        (2, 3, 3, 2, [[(0, 0, 0, 0, 1, 0, 0, 0, 0)], [(0, 0, 0, 0, 0, 1, 0, 0, 0)]]),  # Case B at (2,3)
    ):
        R_b = LocalRing(p, f, e, [[1] + [0] * (f - 1)] + [[0] * f] * (e - 1), prec=4)
        R_t1 = LocalRing(p, f, e, [[1] + [0] * (f - 1), [1] + [0] * (f - 1)] + [[0] * f] * (e - 2), prec=4)
        R_a0 = LocalRing(p, f, e, [[0, 1] + [0] * (f - 2)] + [[0] * f] * (e - 1), prec=4)
        d_b = R_b.deltas_decomp(Y_r1)
        d_t1 = R_t1.deltas_decomp(Y_r1)
        d_a0 = R_a0.deltas_decomp(Y_r1)
        assert d_b == d_t1 == d_a0, (p, f, e, c, d_b, d_t1, d_a0)
        counts["uniformizer_invariance"] += 1

    # -----------------------------------------------------------------------
    # CHECK 6: Seven substantive mutated negative controls (NC-1 .. NC-7)
    # CRITICAL: ALL setup/precondition asserts strictly OUTSIDE try: blocks;
    # ONLY the single mutated mathematical assertion lives inside try:.
    # -----------------------------------------------------------------------

    # NC-1: Square.md f=1 cap y <= min(r, (e-1)*c) fails at p=2,f=1,e=3,r=1,c=1
    R_nc1 = LocalRing(2, 1, 3, [[1], [0], [0]], prec=7)
    Y_nc1 = [[(0, 1, 0)]]
    ds_nc1_dir = R_nc1.deltas_direct_qwitt(Y_nc1)
    ds_nc1_ir = R_nc1.deltas_ir70(Y_nc1)
    assert ds_nc1_dir == ds_nc1_ir == [0, 1, 3]
    nc1_caught = False
    try:
        assert ds_nc1_dir[2] <= 1 * min(1, (3 - 1) * 1)
    except AssertionError:
        nc1_caught = True
    assert nc1_caught
    counts["negative_controls"] += 1

    # NC-2: Square.md "no second pole for f=1" (y <= e*c) fails at p=3,f=1,e=5,r=4,c=1
    R_nc2 = LocalRing(3, 1, 5, [[1], [0], [0], [0], [0]], prec=7)
    Y_nc2 = large_rank_witness(3, 5, 1, 4, 1)
    ds_nc2_ir = R_nc2.deltas_ir70(Y_nc2)
    ds_nc2_dec = R_nc2.deltas_decomp(Y_nc2)
    assert ds_nc2_ir == ds_nc2_dec == [0, 4, 6]
    nc2_caught = False
    try:
        assert ds_nc2_ir[2] <= 1 * 5 * 1
    except AssertionError:
        nc2_caught = True
    assert nc2_caught
    counts["negative_controls"] += 1

    # NC-3: Square.md f >= 2 second-pole threshold r > e*c fails at p=2,f=2,e=3,r=3=ec,c=1
    R_nc3 = LocalRing(2, 2, 3, [[1, 0], [0, 0], [0, 0]], prec=7)
    Y_nc3 = large_rank_witness(2, 3, 2, 3, 1)
    ds_nc3_ir = R_nc3.deltas_ir70(Y_nc3)
    ds_nc3_dec = R_nc3.deltas_decomp(Y_nc3)
    assert ds_nc3_ir == ds_nc3_dec == [0, 6, 8]
    sq_pred_nc3 = 2 * (min(2 * 3, 3 + 1, 3 * 1) + min(3 - min(3, 3 * 1), (3 - 1) * 1))
    assert sq_pred_nc3 == 6
    nc3_caught = False
    try:
        assert ds_nc3_ir[2] <= sq_pred_nc3
    except AssertionError:
        nc3_caught = True
    assert nc3_caught
    counts["negative_controls"] += 1

    # NC-4: Omitting e = 2p-1 boundary feedback w_2 (claiming rank-1 v_1 <= 3 always)
    R_nc4 = LocalRing(3, 2, 5, [[1, 0], [0, 0], [0, 0], [0, 0], [0, 0]], prec=7)
    Y_nc4 = rank1_witness(3, 5, 2, 1)
    ds_nc4_ir = R_nc4.deltas_ir70(Y_nc4)
    ds_nc4_dec = R_nc4.deltas_decomp(Y_nc4)
    assert ds_nc4_ir == ds_nc4_dec == [0, 4, 8]
    nc4_caught = False
    try:
        assert ds_nc4_ir[2] <= 3 * 2
    except AssertionError:
        nc4_caught = True
    assert nc4_caught
    counts["negative_controls"] += 1

    # NC-5: Ignoring (p,e)=(2,3) exception (claiming rank-1 v_1 == 4 at p=2,f=2,e=3,c=1)
    assert max_y_p2f2e3c1 == 3
    nc5_caught = False
    try:
        assert max_y_p2f2e3c1 == 4
    except AssertionError:
        nc5_caught = True
    assert nc5_caught
    counts["negative_controls"] += 1

    # NC-6: Naive binomial truncation after pi' = pi*(1+pi) fails on EX1
    assert ds_ex1_true_new == [0, 2, 4] and ds_ex1_naive == [0, 2, 6]
    nc6_caught = False
    try:
        assert ds_ex1_naive == ds_ex1_true_new
    except AssertionError:
        nc6_caught = True
    assert nc6_caught
    counts["negative_controls"] += 1

    # NC-7: Claiming fixed-coordinate chart is insensitive to leading unit alpha_0 on EX2
    assert ds_ex2_a1 == [0, 3, 9] and ds_ex2_at == [0, 3, 12] and ds_ex2_scaled == [0, 3, 9]
    nc7_caught = False
    try:
        assert ds_ex2_at == ds_ex2_a1
    except AssertionError:
        nc7_caught = True
    assert nc7_caught
    counts["negative_controls"] += 1

    # --- CHECK 7: Direct Theorem A(4) w_1(s_1) checks (D1a/D1b/D1c) & D2 + middle-rank witnesses ---
    # 7a. D1a witness: (p, f, e, r, c) = (2, 3, 3, 1, 1), pi^3 = 2, Y = (pi), s_1 = t
    R_d1a = LocalRing(2, 3, 3, [[1, 0, 0], [0, 0, 0], [0, 0, 0]], prec=7)
    Y_d1a = [[(0, 0, 0, 1, 0, 0, 0, 0, 0)]]
    s1_d1a = [(0, 1, 0)]
    s_vec_d1a = [(0, 0, 0, 0, 1, 0, 0, 0, 0)]
    w1_act_d1a = R_d1a.phi2_single(Y_d1a, s_vec_d1a)
    w1_frm_d1a = R_d1a.w1_closed_form(Y_d1a, s1_d1a)
    w1_mut_d1a = R_d1a.w1_closed_form(Y_d1a, s1_d1a, use_sigma1=True)
    assert w1_act_d1a == w1_frm_d1a
    assert w1_act_d1a[0][0:3] == (0, 2, 2)  # p * sigma^2(t) = 2 * (t + t^2)
    assert w1_mut_d1a[0][0:3] == (0, 0, 2)  # erroneous p * sigma(t) = 2 * t^2
    counts["w1_formula_checks"] += 1

    # 7b. D1b witness: (p, f, e, r, c) = (3, 2, 5, 2, 2), pi^5 = 3, Y = pi * [[1, t], [t, t^2]]
    R_d1b = LocalRing(3, 2, 5, [[1, 0], [0, 0], [0, 0], [0, 0], [0, 0]], prec=7)
    t_32 = R_d1b.t_pow(1)
    t2_32 = R_d1b.t_pow(2)
    st_32 = R_d1b.sigma_u(t_32)
    pi_u_32 = lambda u: (0, 0) + tuple(u) + (0, 0) * 3
    Y_d1b = [[pi_u_32((1, 0)), pi_u_32(t_32)], [pi_u_32(t_32), pi_u_32(t2_32)]]
    s1_d1b = [tuple((-x) % R_d1b.mod for x in st_32), (1, 0)]
    s_vec_d1b = [pi_u_32(s1_d1b[0]), pi_u_32(s1_d1b[1])]
    w1_act_d1b = R_d1b.phi2_single(Y_d1b, s_vec_d1b)
    w1_frm_d1b = R_d1b.w1_closed_form(Y_d1b, s1_d1b)
    w1_mut_d1b = R_d1b.w1_closed_form(Y_d1b, s1_d1b, old_delta_23=True)
    assert w1_act_d1b == w1_frm_d1b
    assert R_d1b.deltas_ir70(Y_d1b) == R_d1b.deltas_decomp(Y_d1b) == [0, 6, 8]
    assert any(x != 0 for row in w1_act_d1b for x in row)
    assert all(x == 0 for row in w1_mut_d1b for x in row)
    counts["w1_formula_checks"] += 1

    # 7c. D1c witness: (p, f, e, r, c) = (2, 3, 3, 2, 1), pi^3 = 2*(1+pi), Y = (t, t^2), B_1 = 0
    R_d1c = LocalRing(2, 3, 3, [[1, 0, 0], [1, 0, 0], [0, 0, 0]], prec=7)
    t1_23 = R_d1c.t_pow(1)
    t2_23 = R_d1c.t_pow(2)
    d0_23 = tuple((a - b) % R_d1c.mod for a, b in zip(R_d1c.sigma_u(t1_23), t1_23))
    d1_23 = tuple((a - b) % R_d1c.mod for a, b in zip(R_d1c.sigma_u(t2_23), t2_23))
    s1_d1c = [R_d1c.sigma_u(R_d1c.sigma_u(d1_23)), R_d1c.sigma_u(R_d1c.sigma_u(d0_23))]
    Y_d1c = [[tuple(t1_23) + (0,) * 6, tuple(t2_23) + (0,) * 6]]
    s_vec_d1c = [(0, 0, 0) + s1_d1c[0] + (0, 0, 0), (0, 0, 0) + s1_d1c[1] + (0, 0, 0)]
    w1_act_d1c = R_d1c.phi2_single(Y_d1c, s_vec_d1c)
    w1_frm_d1c = R_d1c.w1_closed_form(Y_d1c, s1_d1c)
    w1_mut_d1c = R_d1c.w1_closed_form(Y_d1c, s1_d1c, drop_alpha1_t2=True)
    assert w1_act_d1c == w1_frm_d1c
    assert w1_act_d1c[0][3:6] == (2, 0, 0) and w1_act_d1c[0][6:9] == (2, 0, 0)
    assert w1_mut_d1c[0][6:9] == (0, 0, 0)
    # Also verify exact uniformizer covariance of Term II under pi' = pi*(1+pi) on R_d1c!
    pi_cov = (0, 0, 0, 1, 0, 0, 1, 0, 0)
    a_cov, Y_cov = R_d1c.change_uniformizer(pi_cov, Y_d1c)
    R_cov = LocalRing(2, 3, 3, a_cov, prec=6)
    s_vec_cov = [(0, 0, 0) + s1_d1c[0] + (0, 0, 0), (0, 0, 0) + s1_d1c[1] + (0, 0, 0)]
    assert R_cov.phi2_single(Y_cov, s_vec_cov) == R_cov.w1_closed_form(Y_cov, s1_d1c)
    assert R_d1c.deltas_ir70(Y_d1c) == R_cov.deltas_decomp(Y_cov)
    counts["w1_formula_checks"] += 2

    # 7d. Additional closed-form w_1(s_1) checks across twisted Eisenstein rings (p=3, 5)
    for p, f, e in ((3, 2, 4), (3, 3, 5), (5, 2, 6), (5, 2, 9)):
        a_tw = [[1] + [0] * (f - 1), [1] + [0] * (f - 1)] + [[0] * f] * (e - 2)
        Rw = LocalRing(p, f, e, a_tw, prec=5)
        # Rank-1 chart Y = pi^(e-p) + t*pi^(e-p+1) has D=0, B_1=..=B_{e-p-1}=0 so s_1=t is in ker(v_1)
        v = [0] * (e * f)
        v[(e - p) * f] = 1
        v[(e - p + 1) * f + 1] = 1
        Yw = [[tuple(v)]]
        s1_w = [(0, 1) + (0,) * (f - 2)]
        s_vec_w = [(0,) * f + s1_w[0] + (0,) * ((e - 2) * f)]
        assert Rw.phi2_single(Yw, s_vec_w) == Rw.w1_closed_form(Yw, s1_w)
        counts["w1_formula_checks"] += 1

    # 7e. D2 checks: f=1 genuine 1/p^2 pole at r=2 < pc=3 AND y > ec at r=pc=3 (with x < u)
    R_d2 = LocalRing(3, 1, 5, [[1], [0], [0], [0], [0]], prec=7)
    Y_d2_r2 = [[(0, 1, 0, 0, 0), (0, 0, 0, 0, 1)]]  # (pi, pi^4), r=2 < pc=3
    s_d2_r2 = [(0, R_d2.mod - 1, 0, 0, 0), (1, 0, 0, 0, 0)]  # (-pi, 1)^T in L_ker
    phi2_d2 = R_d2.phi2_single(Y_d2_r2, s_d2_r2)
    assert phi2_d2[0][4] == 8 and phi2_d2[0][4] % 3 != 0  # genuine -pi^4/9 second pole!
    assert R_d2.deltas_ir70(Y_d2_r2) == R_d2.deltas_decomp(Y_d2_r2) == [0, 2, 4]
    counts["f1_second_pole_checks"] += 1

    Y_d2_r3 = [[(0, 1, 0, 0, 0), (0, 0, 1, 0, 0), (0, 0, 0, 0, 1)]]  # (pi, pi^2, pi^4), r=3=pc
    ds_d2_r3 = R_d2.deltas_ir70(Y_d2_r3)
    assert ds_d2_r3 == R_d2.deltas_decomp(Y_d2_r3) == [0, 3, 6]
    assert ds_d2_r3[2] > 5 and 2 * ds_d2_r3[1] + ds_d2_r3[2] == 12 < 13
    counts["f1_second_pole_checks"] += 1

    # 7f. Middle-rank explicit witnesses (closing Erratum 2): p=3,c=1,r=2 & p=5,c=1,(e=6/9)
    mid_witness_specs = [
        (3, 1, 4, [[(0, 1, 0, 0), (0, 0, 1, 0)]], [0, 2, 4]),
        (3, 1, 5, [[(0, 1, 0, 0, 0), (0, 0, 1, 0, 0)]], [0, 3, 5]),
        (3, 2, 4, [[(0, 1, 1, 0, 0, 0, 0, 0), (0, 0, 0, 0, 1, 0, 0, 0)]], [0, 6, 8]),
        (3, 2, 5, [[(0, 1, 0, 0, 1, 0, 0, 0, 0, 0), (0, 0, 1, 0, 0, 0, 0, 0, 0, 0)]], [0, 8, 10]),
        (5, 1, 6, [[(0, 1, 0, 0, 0, 0), (0, 0, 1, 0, 0, 0)]], [0, 2, 4]),
        (5, 1, 6, [[(0, 1, 0, 0, 0, 0), (0, 0, 1, 0, 0, 0), (0, 0, 0, 1, 0, 0)]], [0, 3, 5]),
        (5, 1, 6, [[(0, 1, 0, 0, 0, 0), (0, 0, 1, 0, 0, 0), (0, 0, 0, 1, 0, 0), (0, 0, 0, 0, 1, 0)]], [0, 4, 6]),
        (5, 2, 9, [[(0, 1, 1, 0) + (0,) * 14, (0, 0, 0, 0, 1, 0) + (0,) * 12]], [0, 8, 12]),
        (5, 2, 9, [[(0, 1, 1, 0) + (0,) * 14, (0, 0, 0, 0, 1, 0) + (0,) * 12, (0, 0, 0, 0, 0, 0, 1, 0) + (0,) * 10]], [0, 12, 16]),
        (5, 2, 9, [[(0, 1, 0, 0, 0, 0, 0, 0, 1, 0) + (0,) * 8, (0, 0, 1, 0) + (0,) * 14,
                    (0, 0, 0, 0, 1, 0) + (0,) * 12, (0, 0, 0, 0, 0, 0, 1, 0) + (0,) * 10]], [0, 16, 18]),
    ]
    for p, f, e, Y_mid, want in mid_witness_specs:
        a_tw = [[1] + [0] * (f - 1), [1] + [0] * (f - 1)] + [[0] * f] * (e - 2)
        Rm = LocalRing(p, f, e, a_tw, prec=4)
        got = Rm.deltas_decomp(Y_mid)
        assert got == want, (p, f, e, len(Y_mid[0]), got, want)
        assert (p - 1) * got[1] + got[2] == f * general_upper_E2_over_f(p, e, f, len(Y_mid[0]), 1)
        counts["middle_rank_witnesses"] += 1

    # NC-8 (D1a): Mutated w_1 using sigma(s_1) instead of sigma^2(s_1) fails at (2,3,3,1,1)
    assert w1_act_d1a == w1_frm_d1a
    nc8_caught = False
    try:
        assert w1_mut_d1a == w1_act_d1a
    except AssertionError:
        nc8_caught = True
    assert nc8_caught
    counts["negative_controls"] += 1

    # NC-9 (D1b): Mutated w_1 using delta_{(p,e)=(2,3)} instead of delta_{e=2p-1} fails at (3,2,5,2,2)
    assert w1_act_d1b == w1_frm_d1b
    nc9_caught = False
    try:
        assert w1_mut_d1b == w1_act_d1b
    except AssertionError:
        nc9_caught = True
    assert nc9_caught
    counts["negative_controls"] += 1

    # NC-10 (D1c): Mutated (2,3) Term II omitting +(pi^2/2)*alpha_1*D*sigma(z_1) fails at (2,3,3,2,1)
    assert w1_act_d1c == w1_frm_d1c
    nc10_caught = False
    try:
        assert w1_mut_d1c == w1_act_d1c
    except AssertionError:
        nc10_caught = True
    assert nc10_caught
    counts["negative_controls"] += 1

    # NC-11 (D2): Claiming f=1 1/p^2 pole existence requires r > pc fails at (3,1,5,2,1) (r=2 < pc=3)
    assert len(Y_d2_r2[0]) == 2 < 3 * 1 and phi2_d2[0][4] == 8
    nc11_caught = False
    try:
        assert all(x % 3 == 0 for x in phi2_d2[0])
    except AssertionError:
        nc11_caught = True
    assert nc11_caught
    counts["negative_controls"] += 1

    total_pos = sum(v for k, v in counts.items() if k != "negative_controls")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    run_all_checks()
