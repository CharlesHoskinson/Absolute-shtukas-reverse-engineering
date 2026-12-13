"""Exact standalone stdlib audit & checker for rounds/104/Degree.md (Overlap).

Verifies every step of the arbitrary-rank overlapping-translate dyadic degree bound:
  - Exact 2-adic HNF and Smith Normal Form over Z/2^M Z (zero floats).
  - Exact scalar q-Witt orders M_k(C), F, V, tau_k, Frobenius ring lift sigma_k,
    image I_{i-1}, V-filtration F_h I_{i-1}, graded spaces D_{i,h}, deficits b_{i,h},
    and explicit exact lifts Fx = V^{a-1} z (including non-rational Eisenstein units).
  - Direct full-lattice verification of T_j = M_j^n cap P_j vs descending projected
    filtration R_h, unramified sublattice U_h = R_h^unr, explicit lifted elements
    V^{j-i}(x * sigma_i(v_{a,t})) in S_h, positive-pi projection Theta_h, and
    layer-by-layer lower bounds for arbitrary rank r and multi-direction overlaps.
  - Larger-scale standalone IR70 fixed-size recursion sweep (up to r=3, j=4, e=6).
  - Seven substantive mutated failing negative controls with all setup assertions
    placed strictly outside try/except AssertionError blocks.
"""

from fractions import Fraction
import time


# ---------------------------------------------------------------------------
# 1. Exact 2-adic linear algebra: HNF over Z/2^M Z, SNF over Z/2^M Z, F_2 rank
# ---------------------------------------------------------------------------

def v2(x):
    """Exact 2-adic valuation of nonzero integer x."""
    assert x != 0
    return (x & -x).bit_length() - 1


def phi2(h):
    """Rank of O_h = Z_2[q] / Phi_{2^h}(q): phi_0 = 1, phi_h = 2^{h-1} for h >= 1."""
    return 1 if h == 0 else (1 << (h - 1))


def q_power_mod_phi(h, a):
    """Return (pos, sign) with q^a = sign * q^pos in O_h = Z_2[q]/Phi_{2^h}(q)."""
    if h == 0:
        return 0, 1
    ph = 1 << (h - 1)
    t, r = divmod(a, ph)
    return r, (-1 if (t & 1) else 1)


def f2_rank(rows):
    """Exact rank over F_2 of a list of integer rows (reduced mod 2)."""
    piv = {}
    for row in rows:
        x = 0
        for i, val in enumerate(row):
            if val & 1:
                x |= (1 << i)
        while x:
            b = x.bit_length() - 1
            p = piv.get(b)
            if p is None:
                piv[b] = x
                break
            x ^= p
    return len(piv)


class Z2kHNF:
    """Exact Hermite Normal Form of a Z-submodule of (Z/2^M Z)^ncols with push-down.

    Maintains pivot rows piv[c] = (k_c, row) with row[:c] == 0 and row[c] == 2^{k_c}
    such that 2^{M - k_c} * row lies in the span of piv[> c] mod 2^M.
    """

    def __init__(self, ncols, M):
        self.ncols = ncols
        self.M = M
        self.mod = 1 << M
        self.mask = self.mod - 1
        self.piv = {}

    def insert(self, row):
        mask = self.mask
        mod = self.mod
        M = self.M
        ncols = self.ncols
        piv = self.piv
        queue = [[x & mask for x in row]]
        while queue:
            r = queue.pop()
            for c in range(ncols):
                val = r[c]
                if not val:
                    continue
                k = (val & -val).bit_length() - 1
                entry = piv.get(c)
                if entry is None:
                    inv = pow(val >> k, -1, mod)
                    rn = [(x * inv) & mask for x in r]
                    piv[c] = (k, rn)
                    if k > 0:
                        sh = M - k
                        queue.append([(x << sh) & mask for x in rn])
                    break
                kp, p = entry
                if k < kp:
                    inv = pow(val >> k, -1, mod)
                    rn = [(x * inv) & mask for x in r]
                    piv[c] = (k, rn)
                    if k > 0:
                        sh = M - k
                        queue.append([(x << sh) & mask for x in rn])
                    mult = p[c] >> k
                    r = [(x - mult * y) & mask for x, y in zip(p, rn)]
                else:
                    mult = val >> kp
                    r = [(x - mult * y) & mask for x, y in zip(r, p)]

    def extend(self, rows):
        for row in rows:
            self.insert(row)

    def copy(self):
        out = Z2kHNF(self.ncols, self.M)
        out.piv = {c: (k, list(r)) for c, (k, r) in self.piv.items()}
        return out

    def contains(self, vec):
        mask = self.mask
        r = [x & mask for x in vec]
        piv = self.piv
        for c in range(self.ncols):
            val = r[c]
            if not val:
                continue
            entry = piv.get(c)
            if entry is None:
                return False
            kp, p = entry
            k = (val & -val).bit_length() - 1
            if k < kp:
                return False
            mult = val >> kp
            r = [(x - mult * y) & mask for x, y in zip(r, p)]
        return True

    def length(self):
        """Exact Z_2-length of (span + 2^M Z^N) / 2^M Z^N."""
        M = self.M
        return sum(M - k for k, _ in self.piv.values())

    def colength(self):
        """Exact Z_2-length of Z^N / (span + 2^M Z^N)."""
        return self.M * self.ncols - self.length()

    def basis(self):
        return [self.piv[c][1] for c in sorted(self.piv)]

    def intersect(self, other):
        """Exact Zassenhaus intersection (A + 2^M Z^N) cap (B + 2^M Z^N) mod 2^M."""
        assert self.ncols == other.ncols and self.M == other.M
        n = self.ncols
        z = Z2kHNF(2 * n, self.M)
        zeros = [0] * n
        for r in self.basis():
            z.insert(r + r)
        for r in other.basis():
            z.insert(r + zeros)
        out = Z2kHNF(n, self.M)
        for c in sorted(z.piv):
            if c >= n:
                out.insert(z.piv[c][1][n:])
        return out

    def graded_slice(self, start, end):
        """Exact HNF of vectors in span with coords [:start] == 0, projected to [start:end]."""
        out = Z2kHNF(end - start, self.M)
        for c in sorted(self.piv):
            if start <= c < end:
                out.insert(self.piv[c][1][start:end])
        return out


def snf_2adic_exponents(rows, ncols, M):
    """Exact two-sided Smith Normal Form diagonalization over Z/2^M Z.

    Returns sorted list of invariant factor exponents 0 <= e_i < M.
    Independent cross-check of Z2kHNF.length() = sum(M - e_i).
    """
    mod = 1 << M
    mask = mod - 1
    mat = [[x & mask for x in r] for r in rows]
    nrows = len(mat)
    exps = []
    r0 = c0 = 0
    while r0 < nrows and c0 < ncols:
        best = None
        for i in range(r0, nrows):
            row = mat[i]
            for j in range(c0, ncols):
                v = row[j]
                if v:
                    k = (v & -v).bit_length() - 1
                    if best is None or k < best[0]:
                        best = (k, i, j)
                        if k == 0:
                            break
            if best is not None and best[0] == 0:
                break
        if best is None:
            break
        k, pi, pj = best
        if pi != r0:
            mat[r0], mat[pi] = mat[pi], mat[r0]
        if pj != c0:
            for i in range(r0, nrows):
                mat[i][c0], mat[i][pj] = mat[i][pj], mat[i][c0]
        inv = pow(mat[r0][c0] >> k, -1, mod)
        mat[r0][c0:] = [(x * inv) & mask for x in mat[r0][c0:]]
        piv_row = mat[r0]
        for i in range(r0 + 1, nrows):
            v = mat[i][c0]
            if v:
                mult = v >> k
                row_i = mat[i]
                for j in range(c0, ncols):
                    row_i[j] = (row_i[j] - mult * piv_row[j]) & mask
        for j in range(c0 + 1, ncols):
            mat[r0][j] = 0
        exps.append(k)
        r0 += 1
        c0 += 1
    return sorted(exps)


def solve_linear_mod2k(A_rows, targets, ncols_domain, M):
    """Given linear map A: Z^d -> (Z/2^M Z)^m (rows are images of e_0..e_{d-1}),
    find exact preimage x in (Z/2^M Z)^d for each target y in targets.
    """
    assert len(A_rows) == ncols_domain
    m = len(A_rows[0])
    mod = 1 << M
    mask = mod - 1
    piv = {}
    for idx, row in enumerate(A_rows):
        e_vec = [0] * ncols_domain
        e_vec[idx] = 1
        queue = [([x & mask for x in row], e_vec)]
        while queue:
            r, coeff = queue.pop()
            for c in range(m):
                val = r[c]
                if not val:
                    continue
                k = (val & -val).bit_length() - 1
                entry = piv.get(c)
                if entry is None:
                    inv = pow(val >> k, -1, mod)
                    rn = [(x * inv) & mask for x in r]
                    cn = [(x * inv) & mask for x in coeff]
                    piv[c] = (k, rn, cn)
                    if k > 0:
                        sh = M - k
                        queue.append(([(x << sh) & mask for x in rn],
                                      [(x << sh) & mask for x in cn]))
                    break
                kp, p, pc = entry
                if k < kp:
                    inv = pow(val >> k, -1, mod)
                    rn = [(x * inv) & mask for x in r]
                    cn = [(x * inv) & mask for x in coeff]
                    piv[c] = (k, rn, cn)
                    if k > 0:
                        sh = M - k
                        queue.append(([(x << sh) & mask for x in rn],
                                      [(x << sh) & mask for x in cn]))
                    mult = p[c] >> k
                    r = [(x - mult * y) & mask for x, y in zip(p, rn)]
                    coeff = [(x - mult * y) & mask for x, y in zip(pc, cn)]
                else:
                    mult = val >> kp
                    r = [(x - mult * y) & mask for x, y in zip(r, p)]
                    coeff = [(x - mult * y) & mask for x, y in zip(coeff, pc)]
    sols = []
    for y in targets:
        r = [x & mask for x in y]
        sol = [0] * ncols_domain
        for c in range(m):
            val = r[c]
            if not val:
                continue
            assert c in piv, "target not in image"
            kp, p, pc = piv[c]
            k = (val & -val).bit_length() - 1
            assert k >= kp, "target not in image (valuation)"
            mult = val >> kp
            r = [(x - mult * y0) & mask for x, y0 in zip(r, p)]
            sol = [(x + mult * y0) & mask for x, y0 in zip(sol, pc)]
        assert all(x == 0 for x in r)
        sols.append(sol)
    return sols


# ---------------------------------------------------------------------------
# 2. Exact unramified & Eisenstein local rings U = Z_2[zeta_ell], C = U[pi]
# ---------------------------------------------------------------------------

class LocalRing:
    """Exact arithmetic in U = Z_2[zeta_ell] and C = U[pi]/(pi^e - 2*u) mod 2^M.

    Here ell in {1, 3, 5} (2 primitive mod ell when ell > 1), so f = phi(ell)
    and {1, zeta, ..., zeta^{f-1}} is a Teichmuller Z_2-basis of U.
    u_coeffs is a list of length e of f-tuples in U, with u_coeffs[0] a unit in U.
    """

    def __init__(self, ell, e, u_coeffs, M):
        assert ell in (1, 3, 5)
        self.ell = ell
        self.f = 1 if ell == 1 else ell - 1
        assert self.f == 1 or len({pow(2, a, ell) for a in range(self.f)}) == self.f
        self.e = e
        self.c = (e + 1) // 2
        self.M = M
        self.mod = 1 << M
        self.mask = self.mod - 1
        assert len(u_coeffs) == e
        self.u_coeffs = [tuple(x % self.mod for x in ub) for ub in u_coeffs]
        # Verify u_0 is a unit in U (nonzero mod 2 since U/2U is a field)
        assert any(x & 1 for x in self.u_coeffs[0]), "u_0 must be a unit in U"
        self.dim = self.e * self.f
        self._build_tables()

    def _build_tables(self):
        # Precompute zeta^t reduction in basis {1, zeta, ..., zeta^{f-1}}
        f = self.f
        ell = self.ell
        self.zeta_pow = []
        for t in range(4 * ell + 1):
            r = t % ell
            if ell == 1:
                self.zeta_pow.append((1,))
            elif r < f:
                v = [0] * f
                v[r] = 1
                self.zeta_pow.append(tuple(v))
            else:
                # zeta^{ell-1} = -1 - zeta - ... - zeta^{f-1}
                self.zeta_pow.append(tuple(-1 for _ in range(f)))

    def u_zero(self):
        return (0,) * self.f

    def u_one(self):
        return (1,) + (0,) * (self.f - 1)

    def u_add(self, a, b):
        mask = self.mask
        return tuple((x + y) & mask for x, y in zip(a, b))

    def u_mul(self, a, b):
        f = self.f
        ell = self.ell
        mask = self.mask
        res = [0] * f
        for i, x in enumerate(a):
            if not x:
                continue
            for j, y in enumerate(b):
                if not y:
                    continue
                xy = (x * y) & mask
                zp = self.zeta_pow[(i + j) % ell]
                for k in range(f):
                    if zp[k]:
                        res[k] = (res[k] + xy * zp[k]) & mask
        return tuple(res)

    def u_phi(self, a, steps=1):
        """Arithmetic Frobenius phi^steps on U: zeta -> zeta^{2^steps}."""
        f = self.f
        ell = self.ell
        mask = self.mask
        pwr = pow(2, steps, ell) if ell > 1 else 1
        res = [0] * f
        for i, x in enumerate(a):
            if not x:
                continue
            zp = self.zeta_pow[(i * pwr) % ell]
            for k in range(f):
                if zp[k]:
                    res[k] = (res[k] + x * zp[k]) & mask
        return tuple(res)

    def u_phi_inv(self, a, steps=1):
        steps_mod = (-steps) % self.f
        return self.u_phi(a, steps_mod)

    def u_v2(self, a):
        """Exact 2-adic valuation of a in U (returns None if a == 0 mod 2^M)."""
        vals = [v2(x) for x in a if x & self.mask]
        return min(vals) if vals else None

    # Elements of C are length-(e*f) tuples: index b*f + t is coeff of zeta^t * pi^b
    def c_zero(self):
        return (0,) * self.dim

    def c_one(self):
        return (1,) + (0,) * (self.dim - 1)

    def c_basis_el(self, b, t):
        v = [0] * self.dim
        v[b * self.f + t] = 1
        return tuple(v)

    def c_from_u(self, a):
        return tuple(a) + (0,) * (self.dim - self.f)

    def c_add(self, x, y):
        mask = self.mask
        return tuple((a + b) & mask for a, b in zip(x, y))

    def c_scale(self, s, x):
        mask = self.mask
        return tuple((s * a) & mask for a in x)

    def c_mul_pi(self, x):
        """Multiply x in C by pi using pi^e = 2 * sum u_b pi^b."""
        f = self.f
        e = self.e
        mask = self.mask
        out = [0] * self.dim
        # Shift b -> b+1 for b < e-1
        for b in range(e - 1):
            base_in = b * f
            base_out = (b + 1) * f
            for t in range(f):
                out[base_out + t] = x[base_in + t]
        # Top coeff at b = e-1 multiplies 2 * u
        top = x[(e - 1) * f: e * f]
        if any(top):
            for b in range(e):
                ub = self.u_coeffs[b]
                if any(ub):
                    prod = self.u_mul(top, ub)
                    base = b * f
                    for t in range(f):
                        out[base + t] = (out[base + t] + 2 * prod[t]) & mask
        return tuple(out)

    def c_mul(self, x, y):
        f = self.f
        e = self.e
        mask = self.mask
        res = [0] * self.dim
        cur = y
        for b in range(e):
            xb = x[b * f: (b + 1) * f]
            if any(xb):
                for b2 in range(e):
                    cb2 = cur[b2 * f: (b2 + 1) * f]
                    if any(cb2):
                        p = self.u_mul(xb, cb2)
                        base = b2 * f
                        for t in range(f):
                            res[base + t] = (res[base + t] + p[t]) & mask
            if b + 1 < e:
                cur = self.c_mul_pi(cur)
        return tuple(res)

    def c_pow(self, x, n):
        res = self.c_one()
        base = x
        while n:
            if n & 1:
                res = self.c_mul(res, base)
            base = self.c_mul(base, base)
            n >>= 1
        return res

    def c_vpi(self, x):
        """Exact pi-valuation of x in C (assumes true valuation < e*M)."""
        f = self.f
        e = self.e
        best = None
        for b in range(e):
            xb = x[b * f: (b + 1) * f]
            v = self.u_v2(xb)
            if v is not None:
                val = b + e * v
                if best is None or val < best:
                    best = val
        return best

    def different_exponent(self):
        """Compute d = v_pi(f'(pi)) directly AND cross-check Orbit.md:55 formula."""
        e = self.e
        f = self.f
        # Direct evaluation of f'(pi) = e*pi^{e-1} - 2*sum_{b=1}^{e-1} b*u_b*pi^{b-1}
        deriv = [0] * self.dim
        deriv[(e - 1) * f] = e % self.mod
        for b in range(1, e):
            for t in range(f):
                deriv[(b - 1) * f + t] = (deriv[(b - 1) * f + t] - 2 * b * self.u_coeffs[b][t]) & self.mask
        d_direct = self.c_vpi(tuple(deriv))
        # Orbit.md:55 formula
        terms = [e - 1 + e * v2(e)]
        for b in range(1, e):
            vb = self.u_v2(self.u_coeffs[b])
            if vb is not None:
                terms.append(e + b - 1 + e * (v2(b) + vb))
        d_formula = min(terms)
        assert d_direct == d_formula, (d_direct, d_formula)
        return d_direct

    def orbit_S_codimension(self):
        """Exact F_{2^f}-codimension h of S in C/2C (Orbit.md:41-47)."""
        e = self.e
        c = self.c
        f = self.f
        u_el = tuple(x for ub in self.u_coeffs for x in ub)
        gens = []
        # List 1: pi^{2b} for 0 <= b < c
        for b in range(c):
            el = self.c_basis_el(2 * b, 0)
            for t in range(f):
                gens.append(self.c_mul(self.c_basis_el(0, t), el))
        # List 2: u * pi^{2b - e} for c <= b < e
        for b in range(c, e):
            el = self.c_mul(u_el, self.c_basis_el(2 * b - e, 0))
            for t in range(f):
                gens.append(self.c_mul(self.c_basis_el(0, t), el))
        rk = f2_rank(gens)
        assert rk % f == 0
        return e - rk // f


# ---------------------------------------------------------------------------
# 3. Exact q-Witt order M_k(C) in descending ghost order (k, k-1, ..., 0)
# ---------------------------------------------------------------------------

class QWittOrder:
    """Exact scalar q-Witt order M_k(C) inside prod_{h=k..0} (C otimes O_h) mod 2^M."""

    def __init__(self, ring, k):
        self.ring = ring
        self.k = k
        self.M = ring.M
        self.mod = ring.mod
        self.mask = ring.mask
        # Descending ghost layout: h = k, k-1, ..., 0
        self.offsets = {}
        cur = 0
        for h in range(k, -1, -1):
            ph = phi2(h)
            size = ph * ring.dim
            self.offsets[h] = (cur, cur + size, ph)
            cur += size
        self.ncols = cur
        # Build canonical Z_2-basis of M_k(C): V^{k-m}(q^a tau_m(zeta^t pi^b))
        self.basis_labels = []
        self.basis_rows = []
        for m in range(k, -1, -1):
            pm = phi2(m)
            for a in range(pm):
                for b in range(ring.e):
                    for t in range(ring.f):
                        self.basis_labels.append((m, a, b, t))
                        self.basis_rows.append(self.v_shift_tau_basis(m, a, b, t))
        self.hnf = Z2kHNF(self.ncols, self.M)
        self.hnf.extend(self.basis_rows)

    def v_shift_tau_basis(self, m, a, b, t):
        """Ghost vector of V^{k-m}(q^a tau_m(zeta^t pi^b)) in M_k(C)."""
        ring = self.ring
        gen = ring.c_basis_el(b, t)
        return self.v_shift_tau(m, a, gen)

    def v_shift_tau(self, m, a, x_c):
        """Ghost vector of V^{k-m}(q^a tau_m(x_c)) in M_k(C) for any x_c in C."""
        ring = self.ring
        mask = self.mask
        row = [0] * self.ncols
        scale = 1 << (self.k - m)
        cur = x_c
        for h in range(m, -1, -1):
            if h < m:
                cur = ring.c_mul(cur, cur)
            off, _, _ = self.offsets[h]
            pos, sgn = q_power_mod_phi(h, a)
            base = off + pos * ring.dim
            sc = (sgn * scale) & mask
            for idx, v in enumerate(cur):
                if v:
                    row[base + idx] = (row[base + idx] + sc * v) & mask
        return row

    def sigma(self, u_el):
        """Ring homomorphism sigma_k: U -> M_k(U) with ghost h equal to phi^{k-h}(u_el)."""
        ring = self.ring
        row = [0] * self.ncols
        for h in range(self.k, -1, -1):
            val = ring.u_phi(u_el, self.k - h)
            off, _, _ = self.offsets[h]
            for t in range(ring.f):
                row[off + t] = val[t]
        return row

    def mul_ghost(self, x, y):
        """Ghostwise product of x, y in prod_{h=k..0} (C otimes O_h) mod 2^M."""
        ring = self.ring
        mask = self.mask
        out = [0] * self.ncols
        for h in range(self.k, -1, -1):
            off, _, ph = self.offsets[h]
            d = ring.dim
            for p1 in range(ph):
                a1 = tuple(x[off + p1 * d: off + (p1 + 1) * d])
                if not any(a1):
                    continue
                for p2 in range(ph):
                    a2 = tuple(y[off + p2 * d: off + (p2 + 1) * d])
                    if not any(a2):
                        continue
                    prod = ring.c_mul(a1, a2)
                    pos, sgn = q_power_mod_phi(h, p1 + p2)
                    base = off + pos * d
                    for idx, v in enumerate(prod):
                        if v:
                            out[base + idx] = (out[base + idx] + sgn * v) & mask
        return out

    def poly_q_el(self, coeffs):
        """Element sum_a coeffs[a] * q^a in M_k(Z_2)."""
        ring = self.ring
        mask = self.mask
        out = [0] * self.ncols
        for h in range(self.k, -1, -1):
            off, _, _ = self.offsets[h]
            for a, c in enumerate(coeffs):
                if not c:
                    continue
                pos, sgn = q_power_mod_phi(h, a)
                base = off + pos * ring.dim
                out[base] = (out[base] + sgn * c) & mask
        return out

    def apply_F(self, x):
        """Forget top ghost k: returns vector in descending ghosts (k-1, ..., 0)."""
        _, end_k, _ = self.offsets[self.k]
        return list(x[end_k:])

    def apply_V_from(self, y_lower):
        """Apply V to y_lower in M_{k-1}(C): top ghost 0, lower ghosts * 2."""
        _, end_k, _ = self.offsets[self.k]
        mask = self.mask
        return [0] * end_k + [(2 * v) & mask for v in y_lower]

    def apply_V_power(self, y_h, h):
        """Apply V^{k-h} to y_h in M_h(C)."""
        start_h, _, _ = self.offsets[h]
        sh = self.k - h
        mask = self.mask
        return [0] * start_h + [(v << sh) & mask for v in y_h]

    def unramified_basis(self):
        """Canonical Z_2-basis of M_k(U) inside prod (C otimes O_h)."""
        rows = []
        for m in range(self.k, -1, -1):
            pm = phi2(m)
            for a in range(pm):
                for t in range(self.ring.f):
                    rows.append(self.v_shift_tau_basis(m, a, 0, t))
        return rows


# ---------------------------------------------------------------------------
# 4. Exact scalar audit: I_{i-1}, F_h I_{i-1}, D_{i,h}, b_{i,h}, Fx = V^{a-1} z
# ---------------------------------------------------------------------------

def audit_scalar_tower(ring, j, check_ring_closure=False, check_snf=False):
    """Audit Degree.md Section 2 & Orbit.md for levels 0..j on a given LocalRing.

    Returns (orders, L_vals, D_data, stats) with D_{i,h} info and explicit lifts (x, z).
    """
    orders = [QWittOrder(ring, k) for k in range(j + 1)]
    e, f, c = ring.e, ring.f, ring.c
    d = ring.different_exponent()
    h_cod = ring.orbit_S_codimension()
    snf_cnt = 0
    lift_cnt = 0

    # Verify Orbit.md:53-57 codimension-vs-different relation
    if e % 2 == 1:
        assert d == e - 1 and h_cod == 0
    elif 2 * d < 3 * e:
        assert (d - e) % 2 == 0 and h_cod == (d - e) // 2

    # 1. Verify HQ1 order axioms for each k = 0..j
    for k, Mk in enumerate(orders):
        expected_colen = e * f * ((1 << k) - 1)
        assert Mk.hnf.colength() == expected_colen
        if check_snf and Mk.ncols <= 48:
            exps = snf_2adic_exponents(Mk.basis_rows, Mk.ncols, ring.M)
            snf_colen = ring.M * Mk.ncols - sum(ring.M - ex for ex in exps)
            assert snf_colen == expected_colen
            snf_cnt += 1

        # Check M_k(U) = M_k(C) cap prod(U otimes O_h) and M_k(U) cap 2 M_k(C) = 2 M_k(U)
        MkU = Z2kHNF(Mk.ncols, ring.M)
        MkU.extend(Mk.unramified_basis())
        assert MkU.colength() == ring.M * Mk.ncols - (ring.M * f * (1 << k) - f * ((1 << k) - 1))
        # Verify sigma_k is a ring homomorphism into M_k(U)
        if f > 1:
            u1 = (1, 1) + (0,) * (f - 2)
            u2 = (0, 1) + (0,) * (f - 2)
            s1, s2 = Mk.sigma(u1), Mk.sigma(u2)
            assert MkU.contains(s1) and MkU.contains(s2)
            assert Mk.mul_ghost(s1, s2) == Mk.sigma(ring.u_mul(u1, u2))
        if check_ring_closure and len(Mk.basis_rows) <= 32:
            for r1 in Mk.basis_rows:
                for r2 in Mk.basis_rows:
                    assert Mk.hnf.contains(Mk.mul_ghost(r1, r2))
            # Check tau_k(x) in M_k(C) for non-basis sum x = 1 + pi + zeta
            if e > 1:
                x_mix = ring.c_add(ring.c_basis_el(0, 0), ring.c_basis_el(1, 0))
                if f > 1:
                    x_mix = ring.c_add(x_mix, ring.c_basis_el(0, 1))
                assert Mk.hnf.contains(Mk.v_shift_tau(k, 0, x_mix))

    # 2. Verify F: M_i(U) -> M_{i-1}(U) surjectivity via explicit cyclotomic product
    for i in range(1, j + 1):
        Mi = orders[i]
        Mim1 = orders[i - 1]
        for h in range(i):
            # Product_{m=h+1}^{i-1} Phi_{2^m}(q)
            poly = [1]
            for m in range(h + 1, i):
                deg = 1 << (m - 1)
                nxt = [0] * (len(poly) + deg)
                for idx, val in enumerate(poly):
                    nxt[idx] += val
                    nxt[idx + deg] += val
                poly = nxt
            prod_el = Mi.poly_q_el(poly)
            for a in range(phi2(h)):
                qa_el = Mi.poly_q_el([0] * a + [1])
                for t in range(f):
                    u_el = tuple(int(s == t) for s in range(f))
                    u_pre = ring.u_phi_inv(u_el, i - h)
                    x_u = Mi.mul_ghost(Mi.mul_ghost(prod_el, qa_el), Mi.sigma(u_pre))
                    assert Mi.hnf.contains(x_u)
                    lhs = Mi.apply_F(x_u)
                    rhs = Mim1.apply_V_power(orders[h].v_shift_tau_basis(h, a, 0, t), h)
                    assert lhs == rhs

    # 3. Verify Orbit.md:37 identity tau_k(2y) == V(z * tau_{k-1}(y^2)) mod 2 M_k
    for k in range(1, j + 1):
        Mk = orders[k]
        Mkm1 = orders[k - 1]
        two_c = ring.c_scale(2, ring.c_one())
        tau_two = Mk.v_shift_tau(k, 0, two_c)
        const_two = Mk.poly_q_el([2])
        diff = [(a - b) & ring.mask for a, b in zip(tau_two, const_two)]
        # Top ghost of diff is 0; lower ghosts divided by 2 give z in M_{k-1}(Z_2)
        _, end_k, _ = Mk.offsets[k]
        assert all(v == 0 for v in diff[:end_k])
        # Exact z_h = 2^{2^{k-h}-1} - 1 on ghost h <= k-1
        z_vec = [0] * Mkm1.ncols
        for h in range(k - 1, -1, -1):
            off, _, _ = Mkm1.offsets[h]
            val = ((1 << ((1 << (k - h)) - 1)) - 1) & ring.mask
            z_vec[off] = val
        assert Mkm1.hnf.contains(z_vec)
        assert Mk.apply_V_from(z_vec) == diff
        # Check tau_k(2y) - V(z * tau_{k-1}(y^2)) in 2 M_k for y = u * pi^{2b-e}
        two_Mk = Z2kHNF(Mk.ncols, ring.M)
        two_Mk.extend([[(2 * v) & ring.mask for v in r] for r in Mk.basis_rows])
        u_el = tuple(x for ub in ring.u_coeffs for x in ub)
        for b in range(c, e):
            y = ring.c_mul(u_el, ring.c_basis_el(2 * b - e, 0))
            lhs = Mk.v_shift_tau(k, 0, ring.c_scale(2, y))
            y2 = ring.c_mul(y, y)
            rhs = Mk.apply_V_from(Mkm1.mul_ghost(z_vec, Mkm1.v_shift_tau(k - 1, 0, y2)))
            delta = [(a - b0) & ring.mask for a, b0 in zip(lhs, rhs)]
            assert two_Mk.contains(delta)

    # 4. Compute I_{i-1}, L_{i-1}, F_h I_{i-1}, D_{i,h}, b_{i,h}, and exact lifts Fx = V^{a-1} z
    L_vals = []
    D_data = {}
    for i in range(1, j + 1):
        k = i - 1
        Mi = orders[i]
        Mk = orders[k]
        # Work in coordinates of the canonical Z_2-basis of M_k(C)!
        # Express F(basis of M_i) in terms of basis of M_k (exact mod 2^M).
        F_gens = [Mi.apply_F(r) for r in Mi.basis_rows]
        # Since F(M_i) subset M_k, solve Mk_basis * coord = F_gens mod 2^M
        coords_in_Mk = solve_linear_mod2k(Mk.basis_rows, F_gens, len(Mk.basis_rows), ring.M)
        # Verify exactness
        for g_vec, coord in zip(F_gens, coords_in_Mk):
            rebuilt = [0] * Mk.ncols
            for c_val, b_row in zip(coord, Mk.basis_rows):
                if c_val:
                    for idx, bv in enumerate(b_row):
                        rebuilt[idx] = (rebuilt[idx] + c_val * bv) & ring.mask
            assert rebuilt == g_vec

        # I_k subset M_k / 2 M_k is the F_2-span of coords_in_Mk mod 2!
        # Notice our canonical basis of M_k is ALREADY ordered by m = k, k-1, ..., 0:
        # V^{k-h} M_h corresponds precisely to basis indices with m <= h!
        L_k = f2_rank(coords_in_Mk)
        L_vals.append(L_k)
        assert L_k % f == 0
        # Check Orbit.md:47 recurrence and Orbit.md:61 bound
        if k == 0:
            assert L_k == f * c
        else:
            prev_L = L_vals[k - 1]
            drop = f * c * phi2(k) + prev_L - L_k
            assert 0 <= drop <= f * h_cod * (1 << (k - 1))
        assert 2 * L_k >= f * (2 * e - d) * (1 << k)
        if e % 2 == 1 or d == e:
            assert L_k == f * c * (1 << k)

        # Extract graded pieces D_{i,h} via F_2 row reduction respecting the m = k..0 block order!
        # Basis indices of Mk are grouped by m = k, k-1, ..., 0; each block m has size ef * phi2(m).
        block_ranges = {}
        cur = 0
        for m in range(k, -1, -1):
            sz = e * f * phi2(m)
            block_ranges[m] = (cur, cur + sz)
            cur += sz
        # Row-reduce coords_in_Mk mod 2 from column 0 (m=k) to cur-1 (m=0), tracking integer
        # combinations of Mi.basis_rows so we ALSO obtain exact lifts x in M_i, z in M_h!
        piv_f2 = {}
        for gen_idx, coord in enumerate(coords_in_Mk):
            vec_mod2 = [x & 1 for x in coord]
            # Track exact combination of Mi generators (sparse dict)
            comb = {gen_idx: 1}
            for col in range(cur):
                if vec_mod2[col]:
                    if col not in piv_f2:
                        piv_f2[col] = (vec_mod2, comb)
                        break
                    pvec, pcomb = piv_f2[col]
                    vec_mod2 = [a ^ b for a, b in zip(vec_mod2, pvec)]
                    for gi, gv in pcomb.items():
                        comb[gi] = comb.get(gi, 0) + gv
        assert len(piv_f2) == L_k

        # For each h in 0..k, pivots in block_ranges[h] represent F_h I_k / F_{h-1} I_k = D_{i,h}!
        # Check: in block h, the canonical basis is (a in 0..phi2(h)-1, b in 0..e-1, t in 0..f-1),
        # which maps bijectively under top_h to the same basis of (C/2C) otimes O_h!
        sum_b = 0
        for h in range(i):
            lo, hi = block_ranges[h]
            sz = hi - lo
            d_rows = []
            exact_lifts = []
            for col in range(lo, hi):
                if col in piv_f2:
                    pvec, pcomb = piv_f2[col]
                    # Check pvec[:lo] == 0 (indeed col >= lo is the leading 1!)
                    assert all(v == 0 for v in pvec[:lo])
                    d_vec = pvec[lo:hi]
                    d_rows.append(d_vec)
                    # Build exact x0 in M_i from pcomb
                    x0 = [0] * Mi.ncols
                    for gi, gv in pcomb.items():
                        row_i = Mi.basis_rows[gi]
                        for idx, v in enumerate(row_i):
                            x0[idx] = (x0[idx] + gv * v) & ring.mask
                    # Compute F(x0) and its exact coordinates in Mk.basis_rows
                    fx0 = Mi.apply_F(x0)
                    c_fx0 = solve_linear_mod2k(Mk.basis_rows, [fx0], len(Mk.basis_rows), ring.M)[0]
                    # Because pvec[:lo] == 0, c_fx0[idx] is EVEN for all idx < lo!
                    # Write c_fx0[idx] = 2 * q_idx for idx < lo, and subtract V(sum q_idx * Mk_basis[idx]) from x0!
                    err_half = [0] * Mk.ncols
                    for idx in range(lo):
                        assert c_fx0[idx] % 2 == 0
                        q_idx = (c_fx0[idx] // 2) & ring.mask
                        if q_idx:
                            b_row = Mk.basis_rows[idx]
                            for p_i, bv in enumerate(b_row):
                                err_half[p_i] = (err_half[p_i] + q_idx * bv) & ring.mask
                    v_err = Mi.apply_V_from(err_half)
                    x_exact = [(a - b0) & ring.mask for a, b0 in zip(x0, v_err)]
                    assert Mi.hnf.contains(x_exact)
                    fx_exact = Mi.apply_F(x_exact)
                    # Remaining coordinates idx >= lo live in V^{k-h} M_h!
                    # Reconstruct z in M_h from c_fx0[lo:]
                    Mh = orders[h]
                    z_exact = [0] * Mh.ncols
                    for offset_idx, b_row_h in enumerate(Mh.basis_rows):
                        cv = c_fx0[lo + offset_idx]
                        if cv:
                            for p_i, bv in enumerate(b_row_h):
                                z_exact[p_i] = (z_exact[p_i] + cv * bv) & ring.mask
                    assert Mh.hnf.contains(z_exact)
                    # Verify EXACT identity Fx == V^{i-1-h} z in M_{i-1}(C)!
                    assert fx_exact == Mk.apply_V_power(z_exact, h)
                    # Verify top_h(z_exact) mod 2 matches d_vec!
                    top_z = z_exact[:Mh.offsets[h][1]]
                    assert [v & 1 for v in top_z] == d_vec
                    exact_lifts.append((x_exact, z_exact, d_vec))
                    lift_cnt += 1

            dim_D = len(d_rows)
            assert dim_D % f == 0
            # Verify (U/2) otimes O_h subset D_{i,h} subset span(1, pi^2, ..., pi^{2c-2}) otimes O_h
            # Basis index inside block h: pos * (e*f) + b * f + t
            # Upper inclusion: every d_vec has 0 on all odd b and all b >= 2c-1
            for dv in d_rows:
                for pos in range(phi2(h)):
                    for b in range(e):
                        if b % 2 == 1:
                            for t in range(f):
                                assert dv[pos * e * f + b * f + t] == 0
            # Lower inclusion: every (U/2) otimes O_h basis vector (b=0) lies in span(d_rows)
            u_vecs = []
            for pos in range(phi2(h)):
                for t in range(f):
                    v = [0] * sz
                    v[pos * e * f + t] = 1
                    u_vecs.append(v)
            assert f2_rank(d_rows + u_vecs) == dim_D

            # Verify nesting D_{i,h} subset D_{i-1,h} when i >= h + 2
            if i >= h + 2:
                prev_d = D_data[(i - 1, h)]["d_rows"]
                assert f2_rank(prev_d + d_rows) == len(prev_d)

            b_ih = c * phi2(h) - dim_D // f
            assert 0 <= b_ih <= (c - 1) * phi2(h)
            sum_b += b_ih
            D_data[(i, h)] = {
                "dim": dim_D,
                "b": b_ih,
                "d_rows": d_rows,
                "lifts": exact_lifts,
            }
        # Verify Degree.md eq. (3)
        assert sum_b == c * (1 << k) - L_k // f
        assert Fraction(sum_b) <= (Fraction(c - e) + Fraction(d, 2)) * (1 << k)

    return orders, L_vals, D_data, {"snf": snf_cnt, "lifts": lift_cnt}


# ---------------------------------------------------------------------------
# 5. Plane helpers: residual growth g_a, column selection, unramified B_a & s_a
# ---------------------------------------------------------------------------

def residual_growth_and_columns(ring, chart, j):
    """Compute g_1..g_j and select v_{a,1}..v_{a,g_a} in L = im([I_r; chart]).

    chart is an m x r matrix of U-elements (f-tuples), n = m + r.
    Returns (g_list, selected_cols) where selected_cols[a] is a list of g_a
    column indices in 0..r-1 (representing the standard basis columns of L)
    whose projected Frobenius translates Pi(phi^a(v)) enlarge Pi(V_{a-1}) by g_a.
    """
    m = len(chart)
    r = len(chart[0])
    f = ring.f
    # Base columns of L: v_col = [e_col; chart[:, col]] in U^n
    # Since Pi = [-chart, I_m], Pi(phi^a(v_col)) = phi^a(chart[:, col]) - chart * phi^a(e_col)
    # = phi^a(chart[:, col]) - chart[:, col]!
    # Let's verify this directly by computing full vectors in F_2^{n*f} AND projected vectors in F_2^{m*f}!
    full_span_f2 = []
    proj_span_f2 = []

    def u_vec_f2_orbit(u_vec):
        """Return f rows over F_2 representing F_{2^f}-span of u_vec."""
        rows = []
        for s in range(f):
            zs = tuple(int(t == s) for t in range(f))
            row = []
            for x in u_vec:
                prod = ring.u_mul(zs, x)
                row.extend(v & 1 for v in prod)
            rows.append(row)
        return rows

    # Add a = 0 (L itself) to full_span_f2
    for col in range(r):
        v_full = [ring.u_one() if row_i == col else ring.u_zero() for row_i in range(r)]
        v_full += [chart[row_i][col] for row_i in range(m)]
        full_span_f2.extend(u_vec_f2_orbit(v_full))
    dim_full = f2_rank(full_span_f2)
    assert dim_full == r * f
    dim_proj = 0

    g_list = []
    selected = {}
    for a in range(1, j + 1):
        chosen_a = []
        for col in range(r):
            v_full = [ring.u_one() if row_i == col else ring.u_zero() for row_i in range(r)]
            v_full += [ring.u_phi(chart[row_i][col], a) for row_i in range(m)]
            v_proj = [
                tuple((x - y) & 1 for x, y in zip(ring.u_phi(chart[row_i][col], a), chart[row_i][col]))
                for row_i in range(m)
            ]
            cand_full = u_vec_f2_orbit(v_full)
            cand_proj = u_vec_f2_orbit(v_proj)
            new_full = f2_rank(full_span_f2 + cand_full)
            new_proj = f2_rank(proj_span_f2 + cand_proj)
            assert new_full - dim_full == new_proj - dim_proj
            assert (new_proj - dim_proj) in (0, f)
            if new_proj > dim_proj:
                full_span_f2.extend(cand_full)
                proj_span_f2.extend(cand_proj)
                dim_full = new_full
                dim_proj = new_proj
                chosen_a.append(col)
        g_list.append(len(chosen_a))
        selected[a] = chosen_a
    # Verify g_a is nonincreasing in a
    assert all(x >= y for x, y in zip(g_list, g_list[1:]))
    return g_list, selected


def unramified_Ba_recursion(ring, chart, j):
    """Exact IR70 (4) recursion B_0 = U^n, B_a = phi(B_{a-1} + 1/2(B_{a-1} cap W)).

    Works with scaled lattices 2^a B_a subset U^n mod 2^M (M >= j + 3).
    Verifies U^n = B_0 subset B_1 subset ... subset B_j, l_U(B_a/U^n) = a*r,
    exact s_a = l_U((B_a cap W)/L), and returns (B_val, s_list, delta_list).
    """
    m = len(chart)
    r = len(chart[0])
    n = m + r
    f = ring.f
    M = ring.M
    assert M >= j + 3
    mask = ring.mask

    # Store 2^a B_a inside U^n = Z^{n*f} mod 2^M
    # Initially 2^0 B_0 = U^n
    Ba = Z2kHNF(n * f, M)
    for idx in range(n * f):
        row = [0] * (n * f)
        row[idx] = 1
        Ba.insert(row)

    # Basis of L = W cap U^n inside U^n
    L_rows = []
    for col in range(r):
        for s in range(f):
            zs = tuple(int(t == s) for t in range(f))
            row = [0] * (n * f)
            row[col * f + s] = 1
            for row_i in range(m):
                prod = ring.u_mul(zs, chart[row_i][col])
                for t in range(f):
                    row[(r + row_i) * f + t] = prod[t]
            L_rows.append(row)

    def apply_phi_vec(vec):
        out = [0] * (n * f)
        for coord in range(n):
            u_el = tuple(vec[coord * f: (coord + 1) * f])
            pu = ring.u_phi(u_el, 1)
            for t in range(f):
                out[coord * f + t] = pu[t]
        return out

    def project_pi_vec(vec):
        """Pi(vec) = [-chart, I_m] * vec in U^m."""
        out = [0] * (m * f)
        for row_i in range(m):
            acc = list(vec[(r + row_i) * f: (r + row_i + 1) * f])
            for col in range(r):
                u_el = tuple(vec[col * f: (col + 1) * f])
                if any(u_el):
                    prod = ring.u_mul(chart[row_i][col], u_el)
                    for t in range(f):
                        acc[t] = (acc[t] - prod[t]) & mask
            for t in range(f):
                out[row_i * f + t] = acc[t]
        return out

    s_list = []
    delta_list = [0]
    prev_scaled = Ba

    for a in range(1, j + 1):
        # Compute 2^{a-1}(B_{a-1} cap W) = (2^{a-1} B_{a-1}) cap L!
        # Wait: B_{a-1} subset 2^{-(a-1)} U^n => 2^{a-1} B_{a-1} subset U^n,
        # so 2^{a-1}(B_{a-1} cap W) = (2^{a-1} B_{a-1}) cap (U^n cap W) = (2^{a-1} B_{a-1}) cap L!
        L_hnf = Z2kHNF(n * f, M)
        L_hnf.extend(L_rows)
        inter_prev = prev_scaled.intersect(L_hnf)
        # 2^a B_a = phi(2 * (2^{a-1} B_{a-1}) + 2^{a-1}(B_{a-1} cap W))
        nxt = Z2kHNF(n * f, M)
        for row in prev_scaled.basis():
            nxt.insert(apply_phi_vec([(2 * x) & mask for x in row]))
        for row in inter_prev.basis():
            nxt.insert(apply_phi_vec(row))

        # Check monotonicity B_{a-1} subset B_a <=> 2*(2^{a-1} B_{a-1}) subset 2^a B_a
        for row in prev_scaled.basis():
            assert nxt.contains([(2 * x) & mask for x in row])

        # Check l_U(B_a / U^n) = a * r:
        # colength(U^n / 2^a U^n) = a * n * f; colength(U^n / 2^a B_a) = a*n*f - l_{Z_2}(B_a/U^n)
        len_Ba = a * n * f - nxt.colength()
        assert len_Ba == a * r * f

        # Compute s_a = l_U((B_a cap W) / L):
        # 2^a(B_a cap W) = (2^a B_a) cap L; and 2^a L subset 2^a(B_a cap W) subset L
        inter_cur = nxt.intersect(L_hnf)
        two_a_L = Z2kHNF(n * f, M)
        two_a_L.extend([[(x << a) & mask for x in row] for row in L_rows])
        for row in two_a_L.basis():
            assert inter_cur.contains(row)
        s_a_f = inter_cur.length() - two_a_L.length()
        assert s_a_f % f == 0
        s_a = s_a_f // f
        s_list.append(s_a)

        # Compute delta_a = l_{Z_2}(Pi(B_a) / Pi(U^n)) = a*m*f - colength(U^m / Pi(2^a B_a))
        proj_hnf = Z2kHNF(m * f, M)
        proj_hnf.extend([project_pi_vec(row) for row in nxt.basis()])
        delta_a = a * m * f - proj_hnf.colength()
        assert delta_a == f * (a * r - s_a)
        delta_list.append(delta_a)
        prev_scaled = nxt

    P = (1 << j) - 1
    E_j_U = sum(phi2(j - a) * delta_list[a] for a in range(1, j + 1))
    assert E_j_U % f == 0
    B_val = E_j_U // f
    assert r * P - B_val == sum(phi2(j - a) * s_list[a - 1] for a in range(1, j + 1))
    return B_val, s_list, delta_list


# ---------------------------------------------------------------------------
# 6. Full direct lattice audit of Degree.md Section 3 on an arbitrary plane
# ---------------------------------------------------------------------------

def audit_plane_direct(ring, orders, D_data, chart, j, check_Tj=True):
    """Directly build M_j(C)^n, Q = Pi(M_j(C)^n), descending filtration R_h,
    unramified U_h = R_h^unr, baseline N_h, lifted subgroup S_h, and Theta_h(S_h).
    Checks every identity and inequality in Degree.md Sections 1-3 layer-by-layer.
    """
    m = len(chart)
    r = len(chart[0])
    n = m + r
    e, f, c = ring.e, ring.f, ring.c
    d = ring.different_exponent()
    P = (1 << j) - 1
    Mj = orders[j]
    mask = ring.mask
    M = ring.M
    assert M >= j + 2

    # 1. Downstairs overlap & IR70 (4)
    g_list, selected = residual_growth_and_columns(ring, chart, j)
    B_val, s_list, _ = unramified_Ba_recursion(ring, chart, j)
    G_val = sum((1 << (j - a)) * g for a, g in enumerate(g_list, 1))
    for a in range(1, j + 1):
        assert s_list[a - 1] >= r - g_list[a - 1]
    assert B_val <= r * P
    assert G_val >= 2 * B_val - r * P + (r - g_list[-1])
    assert G_val >= 2 * B_val - r * P

    # Embed U-chart into C-chart
    chart_c = [[ring.c_from_u(chart[row_i][col]) for col in range(r)] for row_i in range(m)]

    # Build projected ghost lattice Q = Pi(M_j(C)^n) and Q_unr = Pi(M_j(U)^n)
    # in descending ghost order: h = j, j-1, ..., 0, with m coords of C otimes O_h per block.
    q_offsets = {}
    cur = 0
    for h in range(j, -1, -1):
        ph = phi2(h)
        sz = m * ph * ring.dim
        q_offsets[h] = (cur, cur + sz, ph)
        cur += sz
    q_ncols = cur

    def project_scalar_in_coord(scalar_row, coord):
        """Apply Pi = [-chart, I_m] to scalar_row * e_coord in M_j(C)^n."""
        out = [0] * q_ncols
        for h in range(j, -1, -1):
            s_off, _, ph = Mj.offsets[h]
            q_off, _, _ = q_offsets[h]
            for pos in range(ph):
                val_c = tuple(scalar_row[s_off + pos * ring.dim: s_off + (pos + 1) * ring.dim])
                if not any(val_c):
                    continue
                if coord < r:
                    for row_i in range(m):
                        prod = ring.c_mul(chart_c[row_i][coord], val_c)
                        base = q_off + (row_i * ph + pos) * ring.dim
                        for idx, v in enumerate(prod):
                            if v:
                                out[base + idx] = (out[base + idx] - v) & mask
                else:
                    row_i = coord - r
                    base = q_off + (row_i * ph + pos) * ring.dim
                    for idx, v in enumerate(val_c):
                        if v:
                            out[base + idx] = (out[base + idx] + v) & mask
        return out

    Q_hnf = Z2kHNF(q_ncols, M)
    for coord in range(n):
        for b_row in Mj.basis_rows:
            Q_hnf.insert(project_scalar_in_coord(b_row, coord))

    Q_unr_hnf = Z2kHNF(q_ncols, M)
    unr_basis = Mj.unramified_basis()
    for coord in range(n):
        for b_row in unr_basis:
            Q_unr_hnf.insert(project_scalar_in_coord(b_row, coord))

    # 2. Compute E_j(C) from projected colength AND cross-check directly via T_j = M_j^n cap P_j!
    E_j_from_Q = e * f * m * P - Q_hnf.colength()
    assert E_j_from_Q % f == 0
    H_val = E_j_from_Q // f

    # Unramified E_j(U) from Q_unr: recall Q_unr lies in U-coordinates (b = 0 only)!
    # Extract U-coordinates of Q_unr to verify exact agreement with B_val.
    E_j_U_direct = 0
    for h in range(j, -1, -1):
        lo, hi, ph = q_offsets[h]
        Uh = Q_unr_hnf.graded_slice(lo, hi)
        # Baseline 2^{j-h} (U^m otimes O_h) inside C^m otimes O_h
        Nh_unr = Z2kHNF(hi - lo, M)
        sh = j - h
        for row_i in range(m):
            for pos in range(ph):
                for t in range(f):
                    vec = [0] * (hi - lo)
                    vec[(row_i * ph + pos) * ring.dim + t] = (1 << sh) & mask
                    Nh_unr.insert(vec)
        for brow in Nh_unr.basis():
            assert Uh.contains(brow)
        E_j_U_direct += Uh.length() - Nh_unr.length()
    assert E_j_U_direct == f * B_val

    # Independent cross-check via T_j = M_j(C)^n cap P_j(C) when dimension is compact
    tj_checked = 0
    if check_Tj and n * Mj.ncols <= 96:
        tot = n * Mj.ncols
        Mjn = Z2kHNF(tot, M)
        for coord in range(n):
            off = coord * Mj.ncols
            for b_row in Mj.basis_rows:
                row = [0] * tot
                row[off: off + Mj.ncols] = b_row
                Mjn.insert(row)
        Pj = Z2kHNF(tot, M)
        for h in range(j, -1, -1):
            s_off, _, ph = Mj.offsets[h]
            for pos in range(ph):
                for col in range(r):
                    for b in range(e):
                        for t in range(f):
                            el = ring.c_basis_el(b, t)
                            row = [0] * tot
                            base_c = col * Mj.ncols + s_off + pos * ring.dim
                            row[base_c: base_c + ring.dim] = el
                            for row_i in range(m):
                                prod = ring.c_mul(chart_c[row_i][col], el)
                                base_r = (r + row_i) * Mj.ncols + s_off + pos * ring.dim
                                row[base_r: base_r + ring.dim] = prod
                            Pj.insert(row)
        Tj = Mjn.intersect(Pj)
        E_j_from_Tj = (Pj.length() - Tj.length()) - e * f * r * P
        assert E_j_from_Tj == E_j_from_Q
        tj_checked = 1

    # 3. Descending filtration R_h, U_h = R_h^unr, N_h, explicit lifted S_h, and Theta_h!
    sum_Rh_above_Nh = 0
    sum_Uh_above_Nh = 0
    sum_layer_lb = 0

    for h in range(j, -1, -1):
        lo, hi, ph = q_offsets[h]
        sz = hi - lo
        Rh = Q_hnf.graded_slice(lo, hi)
        Uh = Q_unr_hnf.graded_slice(lo, hi)
        Nh = Z2kHNF(sz, M)
        sh = j - h
        for idx in range(sz):
            vec = [0] * sz
            vec[idx] = (1 << sh) & mask
            Nh.insert(vec)

        # Verify N_h subset R_h and U_h subset R_h
        for brow in Nh.basis():
            assert Rh.contains(brow)
        for brow in Uh.basis():
            assert Rh.contains(brow)

        # Verify U_h cap N_h == 2^{j-h} (U^m otimes O_h) (Degree.md:47)
        Uh_cap_Nh = Uh.intersect(Nh)
        Nh_unr = Z2kHNF(sz, M)
        for row_i in range(m):
            for pos in range(ph):
                for t in range(f):
                    vec = [0] * sz
                    vec[(row_i * ph + pos) * ring.dim + t] = (1 << sh) & mask
                    Nh_unr.insert(vec)
        assert Uh_cap_Nh.length() == Nh_unr.length()
        for brow in Nh_unr.basis():
            assert Uh_cap_Nh.contains(brow)

        Uh_plus_Nh = Uh.copy()
        Uh_plus_Nh.extend(Nh.basis())
        len_Rh_Nh = Rh.length() - Nh.length()
        len_Uh_Nh = Uh_plus_Nh.length() - Nh.length()
        assert len_Uh_Nh == Uh.length() - Nh_unr.length()
        sum_Rh_above_Nh += len_Rh_Nh
        sum_Uh_above_Nh += len_Uh_Nh

        if h == j:
            assert len_Rh_Nh == 0
            continue

        # Construct S_h explicitly from V^{j-i}(x * sigma_i(v_{a,t})) for i = h+1..j!
        Sh = Z2kHNF(sz, M)
        theta_rows = []
        expected_layer_dim = 0
        for i in range(h + 1, j + 1):
            a = i - h
            Mi = orders[i]
            chosen_cols = selected[a]
            assert len(chosen_cols) == g_list[a - 1]
            expected_layer_dim += f * g_list[a - 1] * ((c - 1) * ph - D_data[(i, h)]["b"])

            for col in chosen_cols:
                # Lifted column sigma_i(v_col) in M_i(U)^n:
                # coord col has 1, coords r+row_i have sigma_i(chart[row_i][col])
                sigma_col = [None] * n
                sigma_col[col] = Mi.sigma(ring.u_one())
                for row_i in range(m):
                    sigma_col[r + row_i] = Mi.sigma(chart[row_i][col])

                # Expected Pi(phi^a(v_col)) in U^m
                pi_phi_a = [
                    ring.c_from_u(
                        tuple((x - y) & mask for x, y in zip(ring.u_phi(chart[row_i][col], a), chart[row_i][col]))
                    )
                    for row_i in range(m)
                ]

                for x_exact, z_exact, _ in D_data[(i, h)]["lifts"]:
                    # Form u = V^{j-i}(x_exact * sigma_i(v_col)) in M_j(C)^n and project by Pi!
                    proj_u = [0] * q_ncols
                    for coord in range(n):
                        sc_i = sigma_col[coord]
                        if sc_i is None:
                            continue
                        prod_i = Mi.mul_ghost(x_exact, sc_i)
                        u_coord = Mj.apply_V_power(prod_i, i)
                        assert Mj.hnf.contains(u_coord)
                        p_vec = project_scalar_in_coord(u_coord, coord)
                        for idx, v in enumerate(p_vec):
                            if v:
                                proj_u[idx] = (proj_u[idx] + v) & mask

                    # Verify proj_u in Q and proj_u vanishes identically on all ghosts > h!
                    assert Q_hnf.contains(proj_u)
                    assert all(v == 0 for v in proj_u[:lo])

                    # Verify ghost h equals 2^{j-h-1} * top_h(z_exact) * Pi(phi^a(v_col))!
                    ghost_h = proj_u[lo:hi]
                    expected_gh = [0] * sz
                    Mh = orders[h]
                    top_z_slice = z_exact[:Mh.offsets[h][1]]
                    scale = 1 << (j - h - 1)
                    for pos in range(ph):
                        z_pos = tuple(top_z_slice[pos * ring.dim: (pos + 1) * ring.dim])
                        if not any(z_pos):
                            continue
                        for row_i in range(m):
                            pr = ring.c_mul(z_pos, pi_phi_a[row_i])
                            base = (row_i * ph + pos) * ring.dim
                            for idx, v in enumerate(pr):
                                if v:
                                    expected_gh[base + idx] = (expected_gh[base + idx] + scale * v) & mask
                    assert ghost_h == expected_gh
                    assert Rh.contains(ghost_h)
                    Sh.insert(ghost_h)

                    # Apply Theta_h: extract positive-pi powers (b >= 1), divide by 2^{j-h-1}, mod 2
                    t_row = []
                    for row_i in range(m):
                        for pos in range(ph):
                            base = (row_i * ph + pos) * ring.dim
                            for b in range(1, e):
                                for t in range(f):
                                    val = ghost_h[base + b * f + t]
                                    assert val % scale == 0
                                    t_row.append((val // scale) & 1)
                    theta_rows.append(t_row)

        # Verify exact dimension of Theta_h(S_h) AND layer-by-layer lower bound!
        dim_theta = f2_rank(theta_rows) if theta_rows else 0
        assert dim_theta == expected_layer_dim

        # Verify S_h / (S_h cap (U_h + N_h)) surjects onto Theta_h(S_h)
        Sh_plus = Uh_plus_Nh.copy()
        Sh_plus.extend(Sh.basis())
        quot_len = Sh_plus.length() - Uh_plus_Nh.length()
        assert quot_len >= dim_theta
        assert Rh.length() - Uh_plus_Nh.length() >= quot_len >= dim_theta
        sum_layer_lb += dim_theta

    # Verify exact sum identities and Degree.md (4), (1), and sharpened bound!
    assert sum_Rh_above_Nh == E_j_from_Q == f * H_val
    assert sum_Uh_above_Nh == f * B_val
    assert sum_layer_lb % f == 0
    assert H_val >= B_val + sum_layer_lb // f
    assert Fraction(H_val) >= Fraction(B_val + (c - 1) * G_val) - r * (Fraction(c - e) + Fraction(d, 2)) * P
    assert 2 * (e * B_val - H_val) <= r * d * P
    # Sharpened bound from 2*phi_0 = 2 = 2^0 + 1:
    assert e * B_val - H_val <= Fraction(r * d * P, 2) + (2 * c - e - 1) * (r * P - B_val) - (c - 1) * (r - g_list[-1])
    if sum(g_list) == j * r and (e % 2 == 1 or d == e):
        assert 2 * (e * B_val - H_val) == r * d * P

    return {
        "g": g_list,
        "s": s_list,
        "B": B_val,
        "H": H_val,
        "G": G_val,
        "d": d,
        "layer_lb": sum_layer_lb // f,
        "tj_checked": tj_checked,
        "layers_checked": j,
    }


# ---------------------------------------------------------------------------
# 7. Standalone IR70 fixed-size recursion (9) for larger sweep (r <= 3, j <= 4)
# ---------------------------------------------------------------------------

def ir70_recursion_E(ring_e, chart_u, j):
    """Exact standalone IR70 (9) recursion for arbitrary Eisenstein ring C = U[pi].

    Supports arbitrary u = sum u_b pi^b with u_b in U. Returns (deltas, E_j).
    """
    e, f = ring_e.e, ring_e.f
    m = len(chart_u)
    r = len(chart_u[0])
    n = m + r
    c_mem = int(e > 1)
    while e > 1 and (1 << c_mem) < e * (c_mem + 1):
        c_mem += 1
    prec = j + c_mem + 3
    ring = LocalRing(ring_e.ell, e, ring_e.u_coeffs, prec)
    mask = ring.mask
    mod = ring.mod
    chart_c = [[ring.c_from_u(chart_u[row_i][col]) for col in range(r)] for row_i in range(m)]

    # Positions: (-1, 0, s, a) for U^n and (l, b, s, a) for 0 <= l < c_mem, 1 <= b < e
    positions = [(-1, 0, s, a) for s in range(n) for a in range(f)]
    positions += [
        (l, b, s, a)
        for l in range(c_mem)
        for b in range(1, e)
        for s in range(n)
        for a in range(f)
    ]
    size = len(positions)
    pos_idx = {key: idx for idx, key in enumerate(positions)}
    target_dim = m * ring.dim

    # Build Pi(basis_el) in C^m for each position and shift map p*S
    proj_rows = []
    shift_maps = []
    for l, b, s, a in positions:
        k_pow = max(0, l)
        el = ring.c_pow(ring.c_basis_el(b, a), 1 << k_pow)
        scale = 1 << (c_mem - k_pow)
        vec = [0] * target_dim
        if s < r:
            for row_i in range(m):
                pr = ring.c_mul(chart_c[row_i][s], el)
                base = row_i * ring.dim
                for idx, v in enumerate(pr):
                    if v:
                        vec[base + idx] = (-scale * v) & mask
        else:
            row_i = s - r
            base = row_i * ring.dim
            for idx, v in enumerate(el):
                if v:
                    vec[base + idx] = (scale * v) & mask
        proj_rows.append(vec)
        if l < 0:
            zp = ring.zeta_pow[(2 * a) % ring.ell]
            shift_maps.append([(pos_idx[(-1, 0, s, t)], zp[t] & mask) for t in range(f) if zp[t]])
        elif l + 1 < c_mem:
            shift_maps.append([(pos_idx[(l + 1, b, s, a)], 2)])
        else:
            shift_maps.append([])

    def fresh_rows(level):
        sc = (1 << level) & mask
        out = []
        for idx, key in enumerate(positions):
            if key[0] <= 0:
                row = [0] * size
                row[idx] = sc
                out.append(row)
        return out

    def project(row):
        out = [0] * target_dim
        for idx, v in enumerate(row):
            if v:
                pr = proj_rows[idx]
                for t, y in enumerate(pr):
                    if y:
                        out[t] = (out[t] + v * y) & mask
        return out

    def shifted(row):
        out = [0] * size
        for idx, v in enumerate(row):
            if v:
                for dst, coeff in shift_maps[idx]:
                    out[dst] = (out[dst] + v * coeff) & mask
        return out

    def eliminate_pair(rows, ims, height):
        rows = [list(x) for x in rows]
        ims = [list(x) for x in ims]
        start = 0
        for lev in range(height):
            div = 1 << lev
            double_div = div << 1
            while start < len(rows):
                piv = None
                for i in range(start, len(rows)):
                    im_i = ims[i]
                    for col, x in enumerate(im_i):
                        if x % double_div:
                            piv = (i, col)
                            break
                    if piv is not None:
                        break
                if piv is None:
                    break
                i, col = piv
                rows[start], rows[i] = rows[i], rows[start]
                ims[start], ims[i] = ims[i], ims[start]
                inv = pow(ims[start][col] >> lev, -1, mod)
                rows[start] = [(x * inv) & mask for x in rows[start]]
                ims[start] = [(x * inv) & mask for x in ims[start]]
                for i in range(start + 1, len(rows)):
                    t = ims[i][col] >> lev
                    if t:
                        rows[i] = [(x - t * y) & mask for x, y in zip(rows[i], rows[start])]
                        ims[i] = [(x - t * y) & mask for x, y in zip(ims[i], ims[start])]
                start += 1
        return rows[:start], rows[start:]

    rows = fresh_rows(0)
    deltas = []
    for level in range(j + 1):
        ims = [project(x) for x in rows]
        im_hnf = Z2kHNF(target_dim, level + c_mem)
        im_hnf.extend(ims)
        deltas.append(im_hnf.length())
        if level == j:
            break
        pivs, others = eliminate_pair(rows, ims, level + c_mem + 1)
        nxt = fresh_rows(level + 1)
        nxt.extend(shifted(x) for x in others)
        nxt.extend(shifted([(2 * y) & mask for y in x]) for x in pivs)
        nxt_hnf = Z2kHNF(size, prec)
        nxt_hnf.extend(nxt)
        rows = nxt_hnf.basis()

    E_j = sum(phi2(j - a) * deltas[a] for a in range(1, j + 1))
    return deltas, E_j


# ---------------------------------------------------------------------------
# 8. Six substantive mutated failing negative controls
# ---------------------------------------------------------------------------

def run_negative_controls():
    """Seven substantive mutated negative controls.

    CRITICAL discipline: ALL setup/precondition assertions happen STRICTLY OUTSIDE
    try/except AssertionError blocks, so ONLY the exact mutated mathematical claim
    raises AssertionError inside try:.
    """
    nc_passed = 0

    # --- NC1: Drop constant-coefficient subtraction ((c-1) -> c in eq. (4)) ---
    ring1 = LocalRing(3, 2, [(1, 0), (1, 0)], 5)  # U=Z_2[zeta_3], pi^2=2(1+pi), e=2, d=2, c=1
    orders1, _, D1, _ = audit_scalar_tower(ring1, 1)
    chart1 = [[(0, 1)]]  # W = <(1, zeta_3)>, g=[1], B=1, H=1, G=1
    res1 = audit_plane_direct(ring1, orders1, D1, chart1, 1)
    assert res1["B"] == 1 and res1["H"] == 1 and res1["G"] == 1 and res1["d"] == 2
    assert ring1.c == 1
    caught = False
    try:
        # Mutated claim: omit constant-coefficient subtraction, replacing (c-1) by c in (4)
        assert Fraction(res1["H"]) >= Fraction(res1["B"] + ring1.c * res1["G"]) - 1 * (Fraction(ring1.c - ring1.e) + Fraction(res1["d"], 2)) * 1
    except AssertionError:
        caught = True
    assert caught, "NC1 failed to reject dropped constant-coefficient subtraction"
    nc_passed += 1

    # --- NC2: Naive independent-translate formula Orbit.md (1) applied to overlapping plane ---
    ring2 = LocalRing(3, 3, [(1, 0), (0, 0), (0, 0)], 6)  # U=Z_2[zeta_3], pi^3=2, e=3, d=2
    orders2, L2, D2, _ = audit_scalar_tower(ring2, 2)
    chart2 = [[(0, 1)]]  # Quadratic residue orbit over F_4: g=[1, 0], overlaps at a=2!
    res2 = audit_plane_direct(ring2, orders2, D2, chart2, 2)
    assert res2["g"] == [1, 0] and sum(res2["g"]) < 2 * 1
    indep_H_pred = sum(L2) // ring2.f
    assert indep_H_pred == 6 and res2["H"] == 4
    caught = False
    try:
        # Mutated claim: apply independent-translate formula H == r * sum(L_k)/f to overlapping plane
        assert res2["H"] == indep_H_pred
    except AssertionError:
        caught = True
    assert caught, "NC2 failed to reject independent-translate formula on overlapping plane"
    nc_passed += 1

    # --- NC3: Assume residual descent (G == 0) implies B == 0 on second-digit plane ---
    ring3 = LocalRing(3, 3, [(1, 0), (0, 0), (0, 0)], 6)
    orders3, _, D3, _ = audit_scalar_tower(ring3, 2)
    chart3 = [[(0, 2)]]  # W = <(1, 2*zeta_3)>, residual reduction is <(1,0)> (g=[0,0], G=0), yet B=1
    res3 = audit_plane_direct(ring3, orders3, D3, chart3, 2)
    assert res3["g"] == [0, 0] and res3["G"] == 0 and res3["B"] == 1 and res3["H"] == 1
    caught = False
    try:
        # Mutated claim: residual overlap G == 0 forces B == 0 (misses second 2-adic digit!)
        assert res3["G"] > 0 or res3["B"] == 0
    except AssertionError:
        caught = True
    assert caught, "NC3 failed to reject G == 0 => B == 0 on second-digit plane"
    nc_passed += 1

    # --- NC4: Ignore wild deficit b_{i,h} (claim 2*(e*B - H) <= r*e*P for wild d > e) ---
    ring4 = LocalRing(5, 4, [(1, 0, 0, 0), (0, 0, 0, 0), (0, 0, 0, 0), (0, 0, 0, 0)], 6)
    # pi^4 = 2 over U = Z_2[zeta_5], e = 4, d = 11 > e = 4, c = 2
    orders4, _, D4, _ = audit_scalar_tower(ring4, 2)
    # Independent translates through j=2: W = <(1, zeta_5, zeta_5^2)> in U^3
    chart4 = [[(0, 1, 0, 0)], [(0, 0, 1, 0)]]
    res4 = audit_plane_direct(ring4, orders4, D4, chart4, 2, check_Tj=False)
    assert res4["g"] == [1, 1] and res4["d"] == 11 and res4["B"] == 3
    # Here L_0/f = 2, L_1/f = 3 (deficit b_{2,0} = 1 > 0!), so H = 5, 2*(e*B - H) = 14 > 12 = r*e*P
    assert D4[(2, 0)]["b"] == 1 and res4["H"] == 5
    caught = False
    try:
        # Mutated claim: replace d by e (ignoring wild deficit b_{i,h})
        assert 2 * (ring4.e * res4["B"] - res4["H"]) <= 1 * ring4.e * 3
    except AssertionError:
        caught = True
    assert caught, "NC4 failed to reject ignoring wild deficit b_{i,h}"
    nc_passed += 1

    # --- NC5: Naive Teichmuller additivity tau_1(w1 + w2) == tau_1(w1) + tau_1(w2) mod 2 M_1(U) ---
    ring5 = LocalRing(3, 1, [(1, 0)], 4)
    M1 = QWittOrder(ring5, 1)
    two_M1 = Z2kHNF(M1.ncols, ring5.M)
    two_M1.extend([[(2 * v) & ring5.mask for v in r] for r in M1.basis_rows])
    w1 = ring5.c_basis_el(0, 0)
    w2 = ring5.c_basis_el(0, 1)
    t_sum = M1.v_shift_tau(1, 0, ring5.c_add(w1, w2))
    t_add = [(a + b) & ring5.mask for a, b in zip(M1.v_shift_tau(1, 0, w1), M1.v_shift_tau(1, 0, w2))]
    diff5 = [(a - b) & ring5.mask for a, b in zip(t_sum, t_add)]
    # Setup check: diff5 IS in M_1(U) (it equals V(zeta_3)), showing why sigma_k (not tau_k) is needed
    assert M1.hnf.contains(diff5)
    caught = False
    try:
        # Mutated claim: tau_1 is additive modulo 2 M_1(U)
        assert two_M1.contains(diff5)
    except AssertionError:
        caught = True
    assert caught, "NC5 failed to reject naive tau_1 additivity mod 2 M_1(U)"
    nc_passed += 1

    # --- NC6: Naive global product-baseline inclusion prod_h 2^{j-h}(C^m otimes O_h) subset Q ---
    # For W = <(1, 2*zeta_3)> at j = 1 over U = Z_2[zeta_3]: R_1 = U, R_0 = 2 U,
    # so prod_h 2^{1-h} U = U x 2U contains (1, 0), yet (1, 0) is NOT in Q!
    ring6b = LocalRing(3, 1, [(1, 0)], 4)
    M1b = QWittOrder(ring6b, 1)
    q_cols = M1b.ncols
    Q6b = Z2kHNF(q_cols, ring6b.M)
    c_2z = ring6b.c_from_u((0, 2))
    for coord in (0, 1):
        for brow in M1b.basis_rows:
            out = [0] * q_cols
            for h in (1, 0):
                off, _, _ = M1b.offsets[h]
                val = tuple(brow[off: off + ring6b.dim])
                if coord == 0:
                    val = ring6b.c_scale(-1, ring6b.c_mul(c_2z, val))
                out[off: off + ring6b.dim] = val
            Q6b.insert(out)
    # Setup check: (1, 0) has ghost 1 in R_1 = U and ghost 0 = 0 in 2 U = R_0
    e_top_only = [1] + [0] * (q_cols - 1)
    assert Q6b.graded_slice(0, ring6b.dim).contains(e_top_only[:ring6b.dim])
    assert Q6b.graded_slice(ring6b.dim, q_cols).contains([2, 0])
    caught = False
    try:
        # Mutated claim: product of baselines prod_h 2^{j-h}(C^m otimes O_h) is contained in Q
        assert Q6b.contains(e_top_only)
    except AssertionError:
        caught = True
    assert caught, "NC6 failed to reject naive product-baseline inclusion in Q"
    nc_passed += 1

    # --- NC7: Claim s_a == r - g_a as an equality (fails on deeper 2-adic digits) ---
    ring7 = LocalRing(3, 1, [(1, 0)], 6)
    chart7 = [[(0, 4)]]  # W = <(1, 4*zeta_3)>, g = [0, 0], B_2 cap W = (1/4) L => s_2 = 2 > 1 = r - g_2!
    g7, _ = residual_growth_and_columns(ring7, chart7, 2)
    _, s7, _ = unramified_Ba_recursion(ring7, chart7, 2)
    assert g7 == [0, 0] and s7 == [1, 2]
    caught = False
    try:
        # Mutated claim: s_a == r - g_a holds with equality
        assert s7[1] == 1 - g7[1]
    except AssertionError:
        caught = True
    assert caught, "NC7 failed to reject strict equality s_a == r - g_a"
    nc_passed += 1

    return nc_passed


# ---------------------------------------------------------------------------
# 9. Main verification driver
# ---------------------------------------------------------------------------

def main():
    t0_ns = time.monotonic_ns()
    scalar_checks = 0
    snf_checks = 0
    exact_lift_checks = 0
    direct_plane_checks = 0
    tj_cross_checks = 0
    layer_bound_checks = 0
    recursion_checks = 0
    sharpness_checks = 0

    # --- Suite 1: Scalar tower audit (15 rings + 4 f=4 rings = 19 rings total) ---
    scalar_specs = [
        # (ell, e, u_coeffs, j, M, check_ring_closure, check_snf, label)
        (1, 1, [(1,)], 3, 6, True, True, "unramified Q_2"),
        (3, 1, [(1, 0)], 3, 6, True, True, "unramified f=2"),
        (5, 1, [(1, 0, 0, 0)], 2, 5, True, True, "unramified f=4"),
        (1, 3, [(1,), (0,), (0,)], 3, 6, True, True, "tame e=3 d=2 f=1"),
        (3, 3, [(1, 0), (0, 0), (0, 0)], 2, 6, True, True, "tame e=3 d=2 f=2"),
        (1, 5, [(1,), (0,), (0,), (0,), (0,)], 2, 5, False, True, "tame e=5 d=4 f=1"),
        (3, 2, [(1, 0), (1, 0)], 3, 6, True, True, "wild e=2 d=2 f=2 rational u1"),
        (3, 2, [(1, 0), (0, 1)], 3, 6, True, True, "wild e=2 d=2 f=2 non-rational u1=zeta_3"),
        (3, 2, [(1, 0), (0, 0)], 3, 6, True, True, "wild e=2 d=3=3e/2 f=2"),
        (3, 4, [(1, 0), (0, 1), (0, 0), (0, 0)], 2, 6, False, True, "wild e=4 d=4 f=2 non-rational u1=zeta_3"),
        (1, 4, [(1,), (0,), (0,), (1,)], 3, 6, True, True, "wild e=4 d=6=3e/2 f=1"),
        (1, 4, [(1,), (2,), (0,), (0,)], 3, 6, True, True, "wild e=4 d=8=2e f=1"),
        (1, 4, [(1,), (0,), (0,), (0,)], 3, 6, True, True, "wild e=4 d=11>2e f=1"),
        (3, 6, [(1, 0), (0, 0), (0, 0), (0, 1), (0, 0), (0, 0)], 2, 5, False, False, "wild e=6 d=8<3e/2 f=2 non-rational u3=zeta_3"),
        (1, 8, [(1,), (0,), (0,), (1,), (0,), (0,), (0,), (0,)], 2, 5, False, True, "wild e=8 d=10<3e/2 f=1"),
    ]
    ring_cache = {}
    for ell, e, u_c, j, M, chk_rc, chk_snf, label in scalar_specs:
        ring = LocalRing(ell, e, u_c, M)
        orders, L_vals, D_data, st = audit_scalar_tower(ring, j, check_ring_closure=chk_rc, check_snf=chk_snf)
        ring_cache[label] = (ring, orders, D_data)
        scalar_checks += 1
        snf_checks += st["snf"]
        exact_lift_checks += st["lifts"]

    # --- Suite 2: Direct full-lattice plane checks (rank r=1,2,3; multi-direction overlaps; second-digit; sharpness) ---
    f2_z0, f2_z1, f2_2z1 = (1, 0), (0, 1), (0, 2)
    f2_0 = (0, 0)
    f4_0 = (0, 0, 0, 0)
    f4_z0 = (1, 0, 0, 0)
    f4_z1 = (0, 1, 0, 0)
    f4_z2 = (0, 0, 1, 0)
    f4_z3 = (0, 0, 0, 1)
    f4_2z1 = (0, 2, 0, 0)
    f4_2z2 = (0, 0, 2, 0)

    # Extra f=4 rings for direct plane tests (including wild e=4 d=11 with nonzero deficit b_{2,0}=1!)
    extra_f4 = [
        ("f4 e=3 d=2", LocalRing(5, 3, [f4_z0, f4_0, f4_0], 5)),
        ("f4 e=2 d=2", LocalRing(5, 2, [f4_z0, f4_z1], 5)),
        ("f4 e=4 d=4", LocalRing(5, 4, [f4_z0, f4_z2, f4_0, f4_0], 5)),
        ("f4 e=4 d=11", LocalRing(5, 4, [f4_z0, f4_0, f4_0, f4_0], 5)),
    ]
    for label, ring in extra_f4:
        orders, _, D_data, st = audit_scalar_tower(ring, 2)
        ring_cache[label] = (ring, orders, D_data)
        scalar_checks += 1
        snf_checks += st["snf"]
        exact_lift_checks += st["lifts"]

    # Confirm nonzero wild deficits on our wild intermediate/high-d test rings
    assert ring_cache["wild e=6 d=8<3e/2 f=2 non-rational u3=zeta_3"][2][(2, 0)]["b"] == 1
    assert ring_cache["f4 e=4 d=11"][2][(2, 0)]["b"] == 1

    direct_cases = [
        # (ring_tuple, chart, j, check_Tj, expect_g, expect_sharp)
        # 1. Quadratic residue orbit (r=1, m=1, f=2, g=[1,0]) across tame, wild d=e (non-rat), wild d=3, wild d=4, wild e=6 d=8
        (ring_cache["tame e=3 d=2 f=2"], [[f2_z1]], 2, True, [1, 0], False),
        (ring_cache["wild e=2 d=2 f=2 non-rational u1=zeta_3"], [[f2_z1]], 3, False, [1, 0, 0], False),
        (ring_cache["wild e=2 d=3=3e/2 f=2"], [[f2_z1]], 2, True, [1, 0], False),
        (ring_cache["wild e=4 d=4 f=2 non-rational u1=zeta_3"], [[f2_z1]], 2, False, [1, 0], False),
        (ring_cache["wild e=6 d=8<3e/2 f=2 non-rational u3=zeta_3"], [[f2_z1]], 2, False, [1, 0], False),
        # 2. Loss of second digit (g=[0,0], B=1>0) across tame e=3, wild e=2 d=2, wild e=4 d=4, wild e=6 d=8
        (ring_cache["tame e=3 d=2 f=2"], [[f2_2z1]], 2, True, [0, 0], False),
        (ring_cache["wild e=2 d=2 f=2 non-rational u1=zeta_3"], [[f2_2z1]], 2, True, [0, 0], False),
        (ring_cache["wild e=4 d=4 f=2 non-rational u1=zeta_3"], [[f2_2z1]], 2, False, [0, 0], False),
        (ring_cache["wild e=6 d=8<3e/2 f=2 non-rational u3=zeta_3"], [[f2_2z1]], 2, False, [0, 0], False),
        # 3. Rank r=2, codim m=2 over f=2: partial overlap g=[1,0], full rank-2 step g=[2,0], wild e=6 d=8 (b_{2,0}=1)!
        (ring_cache["tame e=3 d=2 f=2"], [[f2_z1, f2_0], [f2_0, f2_2z1]], 2, False, [1, 0], False),
        (ring_cache["wild e=4 d=4 f=2 non-rational u1=zeta_3"], [[f2_z1, f2_0], [f2_0, f2_2z1]], 2, False, [1, 0], False),
        (ring_cache["wild e=6 d=8<3e/2 f=2 non-rational u3=zeta_3"], [[f2_z1, f2_0], [f2_0, f2_2z1]], 2, False, [1, 0], False),
        (ring_cache["tame e=3 d=2 f=2"], [[f2_z1, f2_0], [f2_0, f2_z1]], 2, False, [2, 0], False),
        (ring_cache["wild e=2 d=2 f=2 non-rational u1=zeta_3"], [[f2_z1, f2_0], [f2_0, f2_z1]], 2, False, [2, 0], False),
        # 4. Rank r=2, codim m=1 over f=2 (higher rank than codim, forced overlap g=[1,0]!)
        (ring_cache["tame e=3 d=2 f=2"], [[f2_z1, f2_2z1]], 2, True, [1, 0], False),
        (ring_cache["wild e=4 d=4 f=2 non-rational u1=zeta_3"], [[f2_z1, f2_2z1]], 2, False, [1, 0], False),
        # 5. Independent translates through j=2 (f=4, r=1, m=2, g=[1,1]) -> EXACT SHARPNESS!
        (ring_cache["f4 e=3 d=2"], [[f4_z1], [f4_z2]], 2, False, [1, 1], True),
        (ring_cache["f4 e=2 d=2"], [[f4_z1], [f4_z2]], 2, False, [1, 1], True),
        (ring_cache["f4 e=4 d=4"], [[f4_z1], [f4_z2]], 2, False, [1, 1], True),
        # 6. Higher-rank multi-direction overlap over f=4 (r=2, m=3, g=[2,1]), incl. wild e=4 d=11 (b_{2,0}=1)!
        (ring_cache["f4 e=3 d=2"], [[f4_z1, f4_0], [f4_z2, f4_0], [f4_0, f4_z1]], 2, False, [2, 1], False),
        (ring_cache["f4 e=2 d=2"], [[f4_z1, f4_0], [f4_z2, f4_0], [f4_0, f4_z1]], 2, False, [2, 1], False),
        (ring_cache["f4 e=4 d=11"], [[f4_z1, f4_0], [f4_z2, f4_0], [f4_0, f4_z1]], 2, False, [2, 1], False),
        # 7. Rank r=2, m=2 over f=4: partial overlap g=[1,1] (one moves twice, one second-digit!)
        (ring_cache["f4 e=3 d=2"], [[f4_z1, f4_2z1], [f4_z2, f4_0]], 2, False, [1, 1], False),
        # 8. Rank r=3, m=2 over f=4: high-rank multi-direction overlap g=[2,0] and g=[1,1]!
        (ring_cache["f4 e=3 d=2"], [[f4_z1, f4_0, f4_2z1], [f4_0, f4_z2, f4_2z2]], 2, False, [2, 0], False),
        (ring_cache["f4 e=2 d=2"], [[f4_z1, f4_2z1, f4_0], [f4_z2, f4_0, f4_2z2]], 2, False, [1, 1], False),
    ]
    for (ring, orders, D_data), chart, j, chk_Tj, exp_g, exp_sharp in direct_cases:
        res = audit_plane_direct(ring, orders, D_data, chart, j, check_Tj=chk_Tj)
        assert res["g"] == exp_g, (res["g"], exp_g)
        direct_plane_checks += 1
        tj_cross_checks += res["tj_checked"]
        layer_bound_checks += res["layers_checked"]
        if exp_sharp:
            assert 2 * (ring.e * res["B"] - res["H"]) == len(chart[0]) * res["d"] * ((1 << j) - 1)
            sharpness_checks += 1

    # --- Suite 3: Larger-scale standalone IR70 recursion sweep (j=3,4; r=1,2,3; e=2..6; wild intermediate d) ---
    r_chk, o_chk, d_chk = ring_cache["wild e=6 d=8<3e/2 f=2 non-rational u3=zeta_3"]
    _, ej_rec = ir70_recursion_E(r_chk, [[f2_z1]], 2)
    res_dir = audit_plane_direct(r_chk, o_chk, d_chk, [[f2_z1]], 2, check_Tj=False)
    assert ej_rec == r_chk.f * res_dir["H"]
    r_f4_e3, o_f4_e3, d_f4_e3 = ring_cache["f4 e=3 d=2"]
    _, ej_rec2 = ir70_recursion_E(r_f4_e3, [[f4_z1, f4_2z1], [f4_z2, f4_0]], 2)
    res_dir2 = audit_plane_direct(r_f4_e3, o_f4_e3, d_f4_e3, [[f4_z1, f4_2z1], [f4_z2, f4_0]], 2, check_Tj=False)
    assert ej_rec2 == r_f4_e3.f * res_dir2["H"]
    recursion_checks += 2

    sweep_rings_f2 = [
        LocalRing(3, 2, [f2_z0, f2_0], 7),                                  # e=2, d=3
        LocalRing(3, 2, [f2_z0, f2_z1], 7),                                 # e=2, d=2 (non-rat)
        LocalRing(3, 3, [f2_z0, f2_0, f2_0], 7),                            # e=3, d=2
        LocalRing(3, 4, [f2_z0, f2_0, f2_0, f2_z1], 7),                     # e=4, d=6=3e/2 (non-rat)
        LocalRing(3, 5, [f2_z0, f2_0, f2_0, f2_0, f2_0], 7),                # e=5, d=4
        LocalRing(3, 6, [f2_z0, f2_0, f2_0, f2_z1, f2_0, f2_0], 7),         # e=6, d=8<3e/2 (non-rat)
    ]
    sweep_charts_f2 = [
        ([[f2_z1]], 4),                         # quadratic residue orbit j=4
        ([[f2_2z1]], 4),                        # second-digit j=4
        ([[(0, 4)]], 4),                        # third-digit j=4 (B=0 at j=2, B=1 at j=3!)
        ([[f2_z1, f2_2z1], [f2_0, f2_z1]], 3),  # rank 2, codim 2, j=3
        ([[f2_z1, f2_2z1, (0, 4)]], 3),         # rank 3, codim 1, j=3 (mixed 1st/2nd/3rd digits!)
    ]
    base_f2 = LocalRing(3, 1, [f2_z0], 7)
    for chart, j in sweep_charts_f2:
        r_pl = len(chart[0])
        P = (1 << j) - 1
        g_list, _ = residual_growth_and_columns(base_f2, chart, j)
        B_val, s_list, _ = unramified_Ba_recursion(base_f2, chart, j)
        G_val = sum((1 << (j - a)) * g for a, g in enumerate(g_list, 1))
        assert G_val >= 2 * B_val - r_pl * P + (r_pl - g_list[-1])
        for ring in sweep_rings_f2:
            d_exp = ring.different_exponent()
            _, E_j_C = ir70_recursion_E(ring, chart, j)
            assert E_j_C % ring.f == 0
            H_val = E_j_C // ring.f
            c_val = ring.c
            assert 0 <= ring.e * B_val - H_val
            assert Fraction(H_val) >= Fraction(B_val + (c_val - 1) * G_val) - r_pl * (Fraction(c_val - ring.e) + Fraction(d_exp, 2)) * P
            assert 2 * (ring.e * B_val - H_val) <= r_pl * d_exp * P
            assert ring.e * B_val - H_val <= Fraction(r_pl * d_exp * P, 2) + (2 * c_val - ring.e - 1) * (r_pl * P - B_val) - (c_val - 1) * (r_pl - g_list[-1])
            recursion_checks += 1

    # Also test j=3 independent translates over f=4 (sharpness at j=3 for tame e=3 and wild e=2 d=2!)
    base_f4 = LocalRing(5, 1, [f4_z0], 7)
    chart_f4_indep3 = [[f4_z1], [f4_z2], [f4_z3]]  # r=1, m=3, g=[1,1,1] at j=3!
    g_f4_3, _ = residual_growth_and_columns(base_f4, chart_f4_indep3, 3)
    B_f4_3, _, _ = unramified_Ba_recursion(base_f4, chart_f4_indep3, 3)
    assert g_f4_3 == [1, 1, 1] and B_f4_3 == 7
    for ring in (LocalRing(5, 3, [f4_z0, f4_0, f4_0], 7), LocalRing(5, 2, [f4_z0, f4_z1], 7)):
        d_exp = ring.different_exponent()
        _, E_j_C = ir70_recursion_E(ring, chart_f4_indep3, 3)
        assert E_j_C % ring.f == 0
        H_val = E_j_C // ring.f
        assert 2 * (ring.e * B_f4_3 - H_val) == 1 * d_exp * 7
        recursion_checks += 1
        sharpness_checks += 1

    # --- Suite 4: Substantive mutated failing negative controls ---
    nc_passed = run_negative_controls()
    assert nc_passed == 7

    elapsed_ms = (time.monotonic_ns() - t0_ns) // 1_000_000
    print("Overlap exact checker PASSED (zero floats, pure stdlib)")
    print(f"  scalar_tower_checks={scalar_checks}")
    print(f"  snf_cross_checks={snf_checks}")
    print(f"  exact_Fx_Va_lift_checks={exact_lift_checks}")
    print(f"  direct_full_lattice_plane_checks={direct_plane_checks}")
    print(f"  direct_Tj_intersection_checks={tj_cross_checks}")
    print(f"  layer_by_layer_Theta_h_checks={layer_bound_checks}")
    print(f"  ir70_recursion_sweep_checks={recursion_checks}")
    print(f"  sharpness_attainment_checks={sharpness_checks}")
    print(f"  mutated_negative_controls_passed={nc_passed}")
    print(f"  total_top_level_checks={scalar_checks + direct_plane_checks + recursion_checks + nc_passed}")
    print(f"  elapsed_ms={elapsed_ms}")


if __name__ == "__main__":
    main()
