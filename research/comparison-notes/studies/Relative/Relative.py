"""Standalone exact direct-ghost checker for Relative.

Tests whether the unramified dyadic base hypothesis in rounds/104/Degree.md (1)
can be removed for ramified dyadic bases K/Q_2 (e_0 >= 2) with tame relative
extensions L/K (odd relative ramification index b = e_{L/K}), using independent
exact Z_2-lattice ghost arithmetic (pure stdlib int and Fraction; zero floats,
zero '/' operators) and mutated failing negative controls.
"""

from fractions import Fraction


def v2(x):
    if x == 0:
        return 10**9
    return (x & -x).bit_length() - 1


def inv_odd(a, mod):
    return pow(a, -1, mod)


def phi(h):
    return 1 if h == 0 else (1 << (h - 1))


def poly_mul_mod(a, b, mod_poly, mod_m):
    d = len(mod_poly) - 1
    res = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                if y:
                    res[i + j] = (res[i + j] + x * y) % mod_m
    while len(res) > d:
        c = res.pop()
        if c:
            off = len(res) - d
            for i in range(d):
                res[off + i] = (res[off + i] - c * mod_poly[i]) % mod_m
    while len(res) < d:
        res.append(0)
    return res


def echelon_z2(rows, ncols, P):
    """Exact 2-adic upper-triangular row echelon basis mod 2^P."""
    mod_m = 1 << P
    basis = {}
    for r in rows:
        cur = [x % mod_m for x in r]
        for col in range(ncols):
            x = cur[col]
            if x == 0:
                continue
            vx = v2(x)
            if col not in basis:
                u = inv_odd(x >> vx, mod_m)
                cur = [(y * u) % mod_m for y in cur]
                basis[col] = (vx, cur)
                break
            vb, brow = basis[col]
            if vx < vb:
                u = inv_odd(x >> vx, mod_m)
                cur = [(y * u) % mod_m for y in cur]
                basis[col] = (vx, cur)
                factor = brow[col] >> vx
                cur = [(brow[k] - factor * cur[k]) % mod_m for k in range(ncols)]
            else:
                factor = x >> vb
                cur = [(cur[k] - factor * brow[k]) % mod_m for k in range(ncols)]
    return basis


def lat_idx(bas):
    return sum(v for v, _ in bas.values())


class GenRing:
    """Exact ring C = U[pi] / (pi^e + sum_{k=0}^{e-1} coeffs[k] pi^k) mod 2^P,
    where U = Z_2[w]/(w_poly) is unramified of degree f in {1, 2}."""

    def __init__(self, e, f, coeffs_pi, P):
        self.e = e
        self.f = f
        self.D = e * f
        self.P = P
        self.M = 1 << P
        if f == 1:
            self.w_poly = [0, 1]
        elif f == 2:
            self.w_poly = [1, 1, 1]
        else:
            raise ValueError("Unsupported residue degree f")
        self.coeffs = coeffs_pi
        self.mul_pi_tab = [self._mul_pi_basis(i) for i in range(self.D)]
        self.mul_w_tab = [self._mul_w_basis(i) for i in range(self.D)]
        self._m_cache = {}

    @classmethod
    def eisenstein_unit(cls, e0, f0, u0_coeffs, P):
        """Ring C_0 = U[pi_0] with pi_0^{e0} = 2 * u0(pi_0)."""
        mod_m = 1 << P
        coeffs = [[(-2 * c) % mod_m for c in row] for row in u0_coeffs]
        return cls(e0, f0, coeffs, P)

    @classmethod
    def tame_radical(cls, base_ring, b):
        """Ring C' = C_0[pi] with pi^b = pi_0, so pi^{b*e0} = 2 * u0(pi^b)."""
        eL = base_ring.e * b
        f = base_ring.f
        coeffs = [[0] * f for _ in range(eL)]
        for k in range(base_ring.e):
            coeffs[k * b] = base_ring.coeffs[k][:]
        return cls(eL, f, coeffs, base_ring.P)

    def _mul_w_basis(self, idx_b):
        b_idx, a_idx = divmod(idx_b, self.f)
        v = [0] * self.f
        v[a_idx] = 1
        if self.f == 1:
            res_w = v
        else:
            w_el = [0] * self.f
            w_el[1] = 1
            res_w = poly_mul_mod(v, w_el, self.w_poly, self.M)
        out = [0] * self.D
        for k in range(self.f):
            out[b_idx * self.f + k] = res_w[k]
        return out

    def _mul_pi_basis(self, idx_b):
        b_idx, a_idx = divmod(idx_b, self.f)
        if b_idx + 1 < self.e:
            out = [0] * self.D
            out[(b_idx + 1) * self.f + a_idx] = 1
            return out
        v = [0] * self.f
        v[a_idx] = 1
        out = [0] * self.D
        for bb in range(self.e):
            if self.f == 1:
                prod = [(self.coeffs[bb][0] * v[0]) % self.M]
            else:
                prod = poly_mul_mod(self.coeffs[bb], v, self.w_poly, self.M)
            for k in range(self.f):
                out[bb * self.f + k] = (-prod[k]) % self.M
        return out

    def zero(self):
        return [0] * self.D

    def one(self):
        v = [0] * self.D
        v[0] = 1
        return v

    def pi(self):
        v = [0] * self.D
        if self.e == 1:
            for k in range(self.f):
                v[k] = (-self.coeffs[0][k]) % self.M
        else:
            v[self.f] = 1
        return v

    def w(self):
        assert self.f >= 2
        v = [0] * self.D
        v[1] = 1
        return v

    def add(self, x, y):
        mod_m = self.M
        return [(a + b) % mod_m for a, b in zip(x, y)]

    def sub(self, x, y):
        mod_m = self.M
        return [(a - b) % mod_m for a, b in zip(x, y)]

    def scale(self, c, x):
        mod_m = self.M
        c = c % mod_m
        return [(c * a) % mod_m for a in x]

    def mul_pi(self, x):
        mod_m = self.M
        out = [0] * self.D
        for i, c in enumerate(x):
            if c:
                row = self.mul_pi_tab[i]
                for k, r in enumerate(row):
                    if r:
                        out[k] = (out[k] + c * r) % mod_m
        return out

    def mul_w(self, x):
        mod_m = self.M
        out = [0] * self.D
        for i, c in enumerate(x):
            if c:
                row = self.mul_w_tab[i]
                for k, r in enumerate(row):
                    if r:
                        out[k] = (out[k] + c * r) % mod_m
        return out

    def mul(self, x, y):
        mod_m = self.M
        out = [0] * self.D
        cur_pi = y[:]
        for b_idx in range(self.e):
            cur = cur_pi[:]
            for a_idx in range(self.f):
                c = x[b_idx * self.f + a_idx]
                if c:
                    for k in range(self.D):
                        if cur[k]:
                            out[k] = (out[k] + c * cur[k]) % mod_m
                if a_idx + 1 < self.f:
                    cur = self.mul_w(cur)
            if b_idx + 1 < self.e:
                cur_pi = self.mul_pi(cur_pi)
        return out

    def pow(self, x, n):
        res = self.one()
        base = x[:]
        while n > 0:
            if n & 1:
                res = self.mul(res, base)
            base = self.mul(base, base)
            n >>= 1
        return res

    def inv_unit(self, x):
        u0 = [0] * self.D
        for a in range(self.f):
            u0[a] = x[a] & 1
        y = self.pow(u0, (1 << self.f) - 2) if self.f > 1 else self.one()
        for _ in range(self.P + 4):
            xy = self.mul(x, y)
            y = self.mul(y, self.sub(self.scale(2, self.one()), xy))
        assert self.mul(x, y) == self.one()
        return y

    def val_pi(self, x):
        best = 10**9
        for b_idx in range(self.e):
            for a_idx in range(self.f):
                c = x[b_idx * self.f + a_idx]
                if c:
                    v = self.e * v2(c) + b_idx
                    if v < best:
                        best = v
        return best

    def div_exact(self, num, den):
        cols = [
            self.mul(den, [1 if k == i else 0 for k in range(self.D)])
            for i in range(self.D)
        ]
        D = self.D
        mod_m = self.M
        mat = [[cols[j][i] for j in range(D)] + [num[i]] for i in range(D)]
        row_order = []
        used = [False] * D
        for col in range(D):
            best_r = -1
            best_v = 10**9
            for r_idx in range(D):
                if not used[r_idx] and mat[r_idx][col] != 0:
                    vr = v2(mat[r_idx][col])
                    if vr < best_v:
                        best_v = vr
                        best_r = r_idx
            assert best_r != -1
            used[best_r] = True
            u = inv_odd(mat[best_r][col] >> best_v, mod_m)
            mat[best_r] = [(x * u) % mod_m for x in mat[best_r]]
            for r_idx in range(D):
                if r_idx != best_r and mat[r_idx][col] != 0:
                    fac = mat[r_idx][col] >> best_v
                    mat[r_idx] = [
                        (mat[r_idx][k] - fac * mat[best_r][k]) % mod_m
                        for k in range(D + 1)
                    ]
            row_order.append((col, best_r, best_v))
        q = [0] * D
        for col, r_idx, bv in row_order:
            rhs = mat[r_idx][D]
            assert rhs == 0 or v2(rhs) >= bv
            q[col] = (rhs >> bv) % mod_m
        return q


def embed_tame(base_ring, ext_ring, b, x_base):
    """Embed element of C_0 into C' = C_0[pi] via pi_0 -> pi^b."""
    out = ext_ring.zero()
    for k in range(base_ring.e):
        for a in range(base_ring.f):
            out[(k * b) * base_ring.f + a] = x_base[k * base_ring.f + a]
    return out


def mul_q_oh(vec_blocks, h, R):
    if h == 0:
        return [vec_blocks[0][:]]
    d = len(vec_blocks)
    mod_m = R.M
    out = [[(-x) % mod_m for x in vec_blocks[d - 1]]]
    for t in range(1, d):
        out.append(vec_blocks[t - 1][:])
    return out


def ghost_dims(R, j):
    offs = []
    cur = 0
    for h in range(j + 1):
        offs.append(cur)
        cur += phi(h) * R.D
    return offs, cur


def build_M_rows(R, j, c=None):
    """Exact Z_2-basis of M_j^{(c)}(R) in ghost coordinates (c=None => untwisted M_j(R))."""
    if c is None:
        c = (0,) * j
    key = (j, c)
    if key in R._m_cache:
        return R._m_cache[key]
    offs, tot = ghost_dims(R, j)
    max_w = 1 << j
    pi_pows = [R.one()]
    for _ in range(max_w):
        pi_pows.append(R.mul_pi(pi_pows[-1]))
    basis_C = [[1 if k == i else 0 for k in range(R.D)] for i in range(R.D)]
    rows = []
    for k in range(j + 1):
        for u in basis_C:
            blocks = []
            for h in range(j + 1):
                blks = [R.zero() for _ in range(phi(h))]
                if h <= k:
                    w = 0
                    for s in range(h + 1, k + 1):
                        if c[s - 1]:
                            w += 1 << (s - 1 - h)
                    val = R.scale(
                        1 << (j - k), R.mul(R.pow(u, 1 << (k - h)), pi_pows[w])
                    )
                    blks[0] = val
                blocks.append(blks)
            for _ in range(1 << k):
                row = []
                for h in range(j + 1):
                    for blk in blocks[h]:
                        row.extend(blk)
                rows.append(row)
                blocks = [mul_q_oh(blocks[h], h, R) for h in range(j + 1)]
    bas = echelon_z2(rows, tot, R.P)
    assert len(bas) == tot
    res = ([bas[col][1] for col in range(tot)], offs, tot)
    R._m_cache[key] = res
    return res


def mul_ring_on_ghosts(R, a_elem, vec):
    out = []
    D = R.D
    for pos in range(0, len(vec), D):
        out.extend(R.mul(a_elem, vec[pos : pos + D]))
    return out


def compute_E(R, j, A, c=None):
    """Exact E_j^{(c)}(R, W) and stage defects [d_1, ..., d_j] by direct ghost intersection."""
    if c is None:
        c = (0,) * j
    m = len(A)
    r = len(A[0])
    mod_m = R.M
    P = R.P
    ds = []
    for i in range(1, j + 1):
        M_rows, offs, tot = build_M_rows(R, i, c[:i])
        nr = r * tot
        nc = m * tot
        aug = []
        for q_idx in range(r):
            for l_idx in range(tot):
                row = [0] * (nc + nr)
                row[nc + q_idx * tot + l_idx] = 1
                ml = M_rows[l_idx]
                for p_idx in range(m):
                    row[p_idx * tot : (p_idx + 1) * tot] = mul_ring_on_ghosts(
                        R, A[p_idx][q_idx], ml
                    )
                aug.append(row)
        for p_idx in range(m):
            for l_idx in range(tot):
                row = [0] * (nc + nr)
                row[p_idx * tot : (p_idx + 1) * tot] = M_rows[l_idx]
                aug.append(row)
        bas = echelon_z2(aug, nc + nr, P)
        ker_u = [bas[col][1][nc:] for col in range(nc, nc + nr)]
        top_off = offs[i]
        top_len = phi(i) * R.D
        top_rows = []
        for u in ker_u:
            tr = [0] * (r * top_len)
            for q_idx in range(r):
                qoff = q_idx * tot
                toff = q_idx * top_len
                for l_idx in range(tot):
                    c_ql = u[qoff + l_idx]
                    if c_ql:
                        ml = M_rows[l_idx]
                        for k in range(top_len):
                            if ml[top_off + k]:
                                tr[toff + k] = (
                                    tr[toff + k] + c_ql * ml[top_off + k]
                                ) % mod_m
            top_rows.append(tr)
        top_bas = echelon_z2(top_rows, r * top_len, P)
        assert len(top_bas) == r * top_len
        ds.append(lat_idx(top_bas))
    return sum(ds), ds


def slice_carry_vector(lam, b, j):
    """Carry vector c(lam) = (c_1, ..., c_j) for slice lam in Z/bZ (b odd)."""
    # r(lam, h) = (lam * 2^{j-h}) mod b; 2 * r(lam, s) = r(lam, s-1) + c_s * b
    r_vals = [(lam * (1 << (j - h))) % b for h in range(j + 1)]
    c = []
    for s in range(1, j + 1):
        cs = (2 * r_vals[s]) // b
        assert 2 * r_vals[s] == r_vals[s - 1] + cs * b
        assert cs in (0, 1)
        c.append(cs)
    return tuple(c)


def compute_flip_modules(R, j, c, s, A):
    """For a bit flip at s (c[s-1] == 0 -> 1), compute exact kernel length ell(ker(t: N_j -> Z_j)),
    per-step Route-2 quotient lengths dim(Q_i / t Q_i), generator counts mu(Q_i),
    and untwisted generator counts mu(Q_{i,0}) for i = s..j."""
    assert c[s - 1] == 0
    m = len(A)
    r = len(A[0])
    mod_m = R.M
    P = R.P
    M_low, offs_low, tot_low = build_M_rows(R, s - 1, c[: s - 1])
    nc_lo = m * tot_low
    S_low_gens = []
    for p_idx in range(m):
        for ml in M_low:
            v = [0] * nc_lo
            v[p_idx * tot_low : (p_idx + 1) * tot_low] = ml
            S_low_gens.append(v)
    for q_idx in range(r):
        for ml in M_low:
            v = [0] * nc_lo
            for p_idx in range(m):
                v[p_idx * tot_low : (p_idx + 1) * tot_low] = mul_ring_on_ghosts(
                    R, A[p_idx][q_idx], ml
                )
            S_low_gens.append(v)
    S_low_bas = echelon_z2(S_low_gens, nc_lo, P)
    S_low_rows = [S_low_bas[col][1] for col in range(nc_lo)]

    def mul_t_pow_low(vec, pw):
        out = [0] * nc_lo
        D = R.D
        for p_idx in range(m):
            poff = p_idx * tot_low
            for h in range(s):
                pih = R.pow(R.pi(), pw * (1 << (s - 1 - h)))
                hoff = poff + offs_low[h]
                for slot in range(phi(h)):
                    soff = hoff + slot * D
                    out[soff : soff + D] = R.mul(pih, vec[soff : soff + D])
        return out

    def mul_u_low(vec):
        out = [0] * nc_lo
        D = R.D
        for p_idx in range(m):
            poff = p_idx * tot_low
            for h in range(s):
                hoff = poff + offs_low[h]
                blks = [vec[hoff + k * D : hoff + (k + 1) * D] for k in range(phi(h))]
                qblks = mul_q_oh(blks, h, R)
                for k in range(phi(h)):
                    for d_idx in range(D):
                        out[hoff + k * D + d_idx] = (
                            qblks[k][d_idx] - blks[k][d_idx]
                        ) % mod_m
        return out

    L_N_list = []
    L_Np_list = []
    r2_dims = []
    mu_Q_dims = []
    mu_Q0_dims = []

    for idx_k, i in enumerate(range(s, j + 1)):
        a_i = i - s + 1
        Mi_rows, _, tot_i = build_M_rows(R, i, c[:i])
        hi_len = tot_i - tot_low
        nc_hi = m * hi_len

        def pack_reord(vec_m_toti):
            hi = []
            lo = []
            for p_idx in range(m):
                poff = p_idx * tot_i
                lo.extend(vec_m_toti[poff : poff + tot_low])
                hi.extend(vec_m_toti[poff + tot_low : poff + tot_i])
            return hi + lo

        S_i_reord = []
        for p_idx in range(m):
            for ml in Mi_rows:
                v = [0] * (m * tot_i)
                v[p_idx * tot_i : (p_idx + 1) * tot_i] = ml
                S_i_reord.append(pack_reord(v))
        for q_idx in range(r):
            for ml in Mi_rows:
                v = [0] * (m * tot_i)
                for p_idx in range(m):
                    v[p_idx * tot_i : (p_idx + 1) * tot_i] = mul_ring_on_ghosts(
                        R, A[p_idx][q_idx], ml
                    )
                S_i_reord.append(pack_reord(v))
        bas_i = echelon_z2(S_i_reord, nc_hi + nc_lo, P)
        F_rows = [bas_i[col][1][nc_hi:] for col in range(nc_hi, nc_hi + nc_lo)]
        two_a_S = [[((1 << a_i) * x) % mod_m for x in row] for row in S_low_rows]
        L_Ni_bas = echelon_z2(F_rows + two_a_S, nc_lo, P)
        L_Ni_rows = [L_Ni_bas[col][1] for col in range(nc_lo)]

        plus_gens = list(L_Ni_rows)
        cur_rows = L_Ni_rows
        steps_t = min((1 << a_i) - 1, R.e * (1 << s))
        for _ in range(steps_t):
            cur_rows = [mul_t_pow_low(row, 1) for row in cur_rows]
            plus_gens.extend(cur_rows)
        L_Np_bas = echelon_z2(plus_gens + two_a_S, nc_lo, P)
        L_Np_rows = [L_Np_bas[col][1] for col in range(nc_lo)]

        L_N_list.append((L_Ni_bas, L_Ni_rows))
        L_Np_list.append((L_Np_bas, L_Np_rows))

        den0 = (
            two_a_S
            if idx_k == 0
            else [[(2 * x) % mod_m for x in row] for row in L_N_list[idx_k - 1][1]]
            + two_a_S
        )
        denp = (
            two_a_S
            if idx_k == 0
            else [[(2 * x) % mod_m for x in row] for row in L_Np_list[idx_k - 1][1]]
            + two_a_S
        )
        tpow_N = [mul_t_pow_low(row, 1 << a_i) for row in L_Ni_rows]
        u_N = [mul_u_low(row) for row in L_Ni_rows]
        t_Np = [mul_t_pow_low(row, 1) for row in L_Np_rows]
        u_Np = [mul_u_low(row) for row in L_Np_rows]

        mu_q0 = lat_idx(echelon_z2(den0 + tpow_N + u_N, nc_lo, P)) - lat_idx(L_Ni_bas)
        dim_r2 = lat_idx(echelon_z2(denp + t_Np, nc_lo, P)) - lat_idx(L_Np_bas)
        mu_q = lat_idx(echelon_z2(denp + t_Np + u_Np, nc_lo, P)) - lat_idx(L_Np_bas)
        mu_Q0_dims.append(mu_q0)
        r2_dims.append(dim_r2)
        mu_Q_dims.append(mu_q)

    a_j = j - s + 1
    two_aj_S = [[((1 << a_j) * x) % mod_m for x in row] for row in S_low_rows]
    L_Nj_bas, L_Nj_rows = L_N_list[-1]
    t_L_Nj = [mul_t_pow_low(row, 1) for row in L_Nj_rows]
    ell_Kj = lat_idx(echelon_z2(t_L_Nj + two_aj_S, nc_lo, P)) - lat_idx(L_Nj_bas)
    return ell_Kj, r2_dims, mu_Q_dims, mu_Q0_dims


def check_ring_lemma_single(R, k):
    """Verify Phi_{2^k}(q) in t * R_k (mod 2 M_k(C_0)) and dim_{F_2}(R_k / t R_k) <= f_0 * phi(k)."""
    M_rows, offs, tot = build_M_rows(R, k, (0,) * k)
    mod_m = R.M
    P = R.P
    two_M = [[(2 * x) % mod_m for x in row] for row in M_rows]

    def mul_t_mk(vec):
        out = [0] * tot
        D = R.D
        for h in range(k + 1):
            pih = R.pow(R.pi(), 1 << (k - h))
            hoff = offs[h]
            for slot in range(phi(h)):
                soff = hoff + slot * D
                out[soff : soff + D] = R.mul(pih, vec[soff : soff + D])
        return out

    def mul_q_mk(vec):
        out = [0] * tot
        D = R.D
        for h in range(k + 1):
            hoff = offs[h]
            blks = [vec[hoff + idx_s * D : hoff + (idx_s + 1) * D] for idx_s in range(phi(h))]
            qblks = mul_q_oh(blks, h, R)
            for idx_s in range(phi(h)):
                out[hoff + idx_s * D : hoff + (idx_s + 1) * D] = qblks[idx_s]
        return out

    # Generate subring R_k <= M_k(C_0) / 2 M_k(C_0) closed under q, t = tau_k(pi_0), and tau_k(w)
    def mul_w_mk(vec):
        out = [0] * tot
        D = R.D
        w_el = R.w()
        for h in range(k + 1):
            wh = R.pow(w_el, 1 << (k - h))
            hoff = offs[h]
            for slot in range(phi(h)):
                soff = hoff + slot * D
                out[soff : soff + D] = R.mul(wh, vec[soff : soff + D])
        return out

    one_vec = [0] * tot
    for h in range(k + 1):
        one_vec[offs[h]] = 1
    rk_bas = echelon_z2([one_vec] + two_M, tot, P)
    rk_idx = lat_idx(rk_bas)
    while True:
        rk_rows = [rk_bas[col][1] for col in range(tot)]
        nxt_rows = rk_rows + [mul_q_mk(v) for v in rk_rows] + [mul_t_mk(v) for v in rk_rows]
        if R.f == 2:
            nxt_rows.extend(mul_w_mk(v) for v in rk_rows)
        new_bas = echelon_z2(nxt_rows + two_M, tot, P)
        new_idx = lat_idx(new_bas)
        if new_idx == rk_idx:
            break
        rk_bas = new_bas
        rk_idx = new_idx
    rk_rows = [rk_bas[col][1] for col in range(tot)]
    t_rk_rows = [mul_t_mk(v) for v in rk_rows]
    t_rk_bas = echelon_z2(t_rk_rows + two_M, tot, P)
    dim_rk_mod_t = lat_idx(t_rk_bas) - rk_idx

    # Build Phi_{2^k}(q) * 1 in M_k(C_0):
    # Phi_{2^k}(q) = q^{2^{k-1}} + 1: on ghost k it is 0; on ghost h < k it is 2!
    phi_vec = [0] * tot
    for h in range(k):
        phi_vec[offs[h]] = 2 % mod_m
    comb_bas = echelon_z2(t_rk_rows + two_M + [phi_vec], tot, P)
    phi_in_t_rk = lat_idx(comb_bas) == lat_idx(t_rk_bas)
    return phi_in_t_rk, dim_rk_mod_t


def find_G_dvr(R, M_mat):
    m = len(M_mat)
    n = len(M_mat[0])
    cur = [[x[:] for x in row] for row in M_mat]
    G = [[R.one() if i == j else R.zero() for j in range(n)] for i in range(n)]
    for step in range(m):
        target_col = n - 1 - step
        best_c = -1
        best_v = 10**9
        for col in range(target_col + 1):
            vc = R.val_pi(cur[step][col])
            if vc < best_v:
                best_v = vc
                best_c = col
        assert best_c != -1 and best_v < 10**8
        if best_c != target_col:
            for row in cur:
                row[best_c], row[target_col] = row[target_col], row[best_c]
            for row in G:
                row[best_c], row[target_col] = row[target_col], row[best_c]
        piv = cur[step][target_col]
        for col in range(target_col):
            if any(cur[step][col]):
                q = R.div_exact(cur[step][col], piv)
                for row in cur:
                    row[col] = R.sub(row[col], R.mul(q, row[target_col]))
                for row in G:
                    row[col] = R.sub(row[col], R.mul(q, row[target_col]))
    return G


def mat_mul_ring(R, X, Y):
    nr = len(X)
    nk = len(Y)
    nc = len(Y[0])
    out = [[R.zero() for _ in range(nc)] for _ in range(nr)]
    for i in range(nr):
        for k in range(nk):
            if any(X[i][k]):
                for j in range(nc):
                    if any(Y[k][j]):
                        out[i][j] = R.add(out[i][j], R.mul(X[i][k], Y[k][j]))
    return out


def mat_pow_entry(R, X, e):
    return [[R.pow(x, e) for x in row] for row in X]


def compute_uncoupled_a2_gap(R, A):
    """Compute exact index gap of 2 * Pi * Q_2 * M_1^m modulo 2 * Xbar_2 at s=2, a=2."""
    m = len(A)
    r = len(A[0])
    n = r + m
    Pi = [
        [R.scale(-1, A[p_idx][q_idx]) for q_idx in range(r)]
        + [R.one() if q_idx == p_idx else R.zero() for q_idx in range(m)]
        for p_idx in range(m)
    ]
    B0 = [
        [[R.one() if i == l else R.zero() for l in range(n)] for i in range(n)]
        for _ in range(5)
    ]
    B_hist = [B0]
    for k in range(2):
        Gk = find_G_dvr(R, mat_mul_ring(R, Pi, B_hist[k][0]))
        B_next = []
        for h in range(4 - k):
            prod = mat_mul_ring(R, B_hist[k][h + 1], mat_pow_entry(R, Gk, 1 << (h + 1)))
            for row in prod:
                for col in range(r, n):
                    row[col] = R.scale(2, row[col])
            B_next.append(prod)
        B_hist.append(B_next)

    mod_m = R.M
    P = R.P
    P_chk = P - 8
    M_low, offs_low, tot_low = build_M_rows(R, 1, (0,))
    nc_lo = m * tot_low
    M2, _, tot2 = build_M_rows(R, 2, (0, 0))
    hi_len = tot2 - tot_low
    nc_hi = m * hi_len

    def pack(vec):
        hi = []
        lo = []
        for p_idx in range(m):
            poff = p_idx * tot2
            lo.extend(vec[poff : poff + tot_low])
            hi.extend(vec[poff + tot_low : poff + tot2])
        return hi + lo

    S2 = []
    for p_idx in range(m):
        for ml in M2:
            v = [0] * (m * tot2)
            v[p_idx * tot2 : (p_idx + 1) * tot2] = ml
            S2.append(pack(v))
    for q_idx in range(r):
        for ml in M2:
            v = [0] * (m * tot2)
            for p_idx in range(m):
                v[p_idx * tot2 : (p_idx + 1) * tot2] = mul_ring_on_ghosts(
                    R, A[p_idx][q_idx], ml
                )
            S2.append(pack(v))
    b2 = echelon_z2(S2, nc_hi + nc_lo, P)
    Xbar2 = [b2[col][1][nc_hi:] for col in range(nc_hi, nc_hi + nc_lo)]

    M_g = [
        mat_mul_ring(
            R, Pi, [[B_hist[2][1 - h][row][col] for col in range(r, n)] for row in range(n)]
        )
        for h in range(2)
    ]
    two_piq = []
    D = R.D
    for col in range(m):
        for wvec in M_low:
            res = [0] * nc_lo
            for p_idx in range(m):
                poff = p_idx * tot_low
                for h in range(2):
                    coeff = M_g[h][p_idx][col]
                    if any(coeff):
                        hoff = offs_low[h]
                        for slot in range(phi(h)):
                            soff = hoff + slot * D
                            res[poff + soff : poff + soff + D] = R.mul(
                                coeff, wvec[soff : soff + D]
                            )
            two_piq.append(res)
    two_X2 = [[(2 * x) % mod_m for x in row] for row in Xbar2]
    bas_x = echelon_z2(two_X2, nc_lo, P_chk)
    bas_c = echelon_z2(two_X2 + two_piq, nc_lo, P_chk)
    return lat_idx(bas_x) - lat_idx(bas_c)


def run_all_checks():
    checks = 0
    neg_controls = 0

    # =========================================================================
    # GROUP 1: Exact Z/bZ-slice decomposition (Theorem A) vs direct upstairs M_j(C')
    # =========================================================================
    g1_checks = 0
    g1_cases = [
        # (name, e0, f0, u0, b, j, make_A)
        ("e2f1_u10_b3_j2_pi", 2, 1, [[1], [0]], 3, 2, lambda R: [[R.pi()]]),
        ("e2f1_u11_b3_j2_pi", 2, 1, [[1], [1]], 3, 2, lambda R: [[R.pi()]]),
        ("e2f1_u10_b5_j2_pi", 2, 1, [[1], [0]], 5, 2, lambda R: [[R.pi()]]),
        ("e2f1_u10_b3_j3_pi", 2, 1, [[1], [0]], 3, 3, lambda R: [[R.pi()]]),
        ("e3f1_u100_b3_j2_pi2", 3, 1, [[1], [0], [0]], 3, 2, lambda R: [[R.pow(R.pi(), 2)]]),
        ("e3f1_u110_b3_j2_r2", 3, 1, [[1], [1], [0]], 3, 2, lambda R: [[R.pi(), R.pow(R.pi(), 2)]]),
        ("e3f1_u100_b3_j3_pi2", 3, 1, [[1], [0], [0]], 3, 3, lambda R: [[R.pow(R.pi(), 2)]]),
        ("e4f1_u1010_b3_j2_pi", 4, 1, [[1], [0], [1], [0]], 3, 2, lambda R: [[R.pi()]]),
        ("e2f2_u10_b3_j2_w_pi", 2, 2, [[1, 0], [0, 0]], 3, 2, lambda R: [[R.w()], [R.pi()]]),
        ("e3f2_u100_b3_j2_w_pi2", 3, 2, [[1, 0], [0, 0], [0, 0]], 3, 2, lambda R: [[R.w()], [R.pow(R.pi(), 2)]]),
    ]
    for _, e0, f0, u0, b, j, mkA in g1_cases:
        R0 = GenRing.eisenstein_unit(e0, f0, u0, 14)
        RL = GenRing.tame_radical(R0, b)
        A0 = mkA(R0)
        AL = [[embed_tame(R0, RL, b, x) for x in row] for row in A0]
        EK, dsK = compute_E(R0, j, A0)
        EL_direct, dsL_direct = compute_E(RL, j, AL)

        # Compute slice sum independently
        slice_Es = []
        slice_ds = []
        carry_vecs = []
        for lam in range(b):
            c_lam = slice_carry_vector(lam, b, j)
            carry_vecs.append(c_lam)
            ec, dsc = compute_E(R0, j, A0, c_lam)
            slice_Es.append(ec)
            slice_ds.append(dsc)

        assert slice_Es[0] == EK
        assert slice_ds[0] == dsK
        assert sum(slice_Es) == EL_direct
        for i_idx in range(j):
            assert sum(sd[i_idx] for sd in slice_ds) == dsL_direct[i_idx]
        # Verify exact carry balance and pairing
        for s_idx in range(j):
            assert sum(carry_vecs[lam][s_idx] for lam in range(1, b)) == (b - 1) // 2
            for lam in range(1, b):
                assert carry_vecs[b - lam][s_idx] == 1 - carry_vecs[lam][s_idx]
        # Verify Degree.md (1) directly from direct upstairs EL_direct
        r_g1 = len(A0[0])
        delta_g1 = Fraction(EK, e0 * f0 * (1 << j)) - Fraction(
            EL_direct, (e0 * b) * f0 * (1 << j)
        )
        rhs_g1 = (
            Fraction(1, 2)
            * (1 - Fraction(1, 1 << j))
            * r_g1
            * Fraction(b - 1, e0 * b)
        )
        assert Fraction(0, 1) <= delta_g1 <= rhs_g1
        g1_checks += 1
    checks += g1_checks

    # =========================================================================
    # GROUP 2: Key Ring Lemma (Theorem C): Phi_{2^k}(q) in t R_k and dim(R_k/tR_k) <= f_0 phi(k)
    # =========================================================================
    g2_checks = 0
    g2_rings = [
        (1, 1, [[1]]),
        (2, 1, [[1], [0]]),
        (2, 1, [[1], [1]]),
        (3, 1, [[1], [0], [0]]),
        (3, 1, [[1], [1], [1]]),
        (4, 1, [[1], [0], [1], [0]]),
        (5, 1, [[1], [1], [0], [1], [0]]),
        (2, 2, [[1, 0], [0, 0]]),
        (2, 2, [[1, 1], [1, 0]]),
        (3, 2, [[1, 0], [1, 1], [0, 1]]),
    ]
    for e0, f0, u0 in g2_rings:
        for k in (1, 2, 3):
            R0 = GenRing.eisenstein_unit(e0, f0, u0, 12)
            in_ideal, dim_quot = check_ring_lemma_single(R0, k)
            assert in_ideal
            assert dim_quot <= f0 * phi(k)
            g2_checks += 1
    checks += g2_checks

    # =========================================================================
    # GROUP 3: Monotonicity, exact kernel identity (Theorem B) & boundary flips s=1, s=j (Theorem D)
    # =========================================================================
    g3_checks = 0
    g3_specs = [
        (2, 1, [[1], [0]], lambda R: [[R.pi()]], 3),
        (2, 1, [[1], [1]], lambda R: [[R.pi()], [R.scale(2, R.one())]], 3),
        (3, 1, [[1], [0], [0]], lambda R: [[R.pow(R.pi(), 2)]], 4),
        (3, 1, [[1], [1], [0]], lambda R: [[R.pi(), R.pow(R.pi(), 2)]], 3),
        (4, 1, [[1], [0], [0], [0]], lambda R: [[R.pi()], [R.pow(R.pi(), 2)]], 3),
        (2, 2, [[1, 0], [1, 1]], lambda R: [[R.mul(R.pi(), R.w())], [R.scale(2, R.pow(R.w(), 2))]], 3),
        (3, 2, [[1, 0], [0, 0], [0, 0]], lambda R: [[R.w()], [R.pow(R.pi(), 2)]], 3),
    ]
    for e0, f0, u0, mkA, jmax in g3_specs:
        R0 = GenRing.eisenstein_unit(e0, f0, u0, 18)
        A0 = mkA(R0)
        r = len(A0[0])
        for jj in range(1, jmax + 1):
            for s in sorted({1, jj}):
                # Test base carry vector c with c[s-1] = 0 (and one nonzero sibling if jj >= 2)
                c_list = [(0,) * jj]
                if jj >= 2:
                    alt = [1] * jj
                    alt[s - 1] = 0
                    c_list.append(tuple(alt))
                for c in c_list:
                    cp = list(c)
                    cp[s - 1] = 1
                    cp = tuple(cp)
                    ec, dsc = compute_E(R0, jj, A0, c)
                    ecp, dscp = compute_E(R0, jj, A0, cp)
                    # Bitwise stage monotonicity (Theorem B)
                    for i_idx in range(jj):
                        assert dsc[i_idx] >= dscp[i_idx]
                    diff = ec - ecp
                    ell_Kj, r2_dims, mu_Q_dims, _ = compute_flip_modules(R0, jj, c, s, A0)
                    # Exact kernel identity (Theorem B)
                    assert diff == ell_Kj
                    # Boundary flip bound (Theorem D): s=1 => jj*r*f0; s=jj => r*f0*phi(jj-1)
                    bound = (jj - s + 1) * r * f0 * phi(s - 1)
                    assert 0 <= diff <= bound
                    assert all(d <= r * f0 * phi(s - 1) for d in r2_dims)
                    assert all(mu <= r * f0 for mu in mu_Q_dims)
                    g3_checks += 1
    checks += g3_checks

    # =========================================================================
    # GROUP 4: Corollary E (Degree.md (1) for j=1,2 on ramified K, tame L/K) + Sharpness
    # =========================================================================
    g4_checks = 0
    g4_specs = [
        (2, 1, [[1], [0]], [[3, 5, 7]], lambda R: [[R.pi()]]),
        (2, 1, [[1], [1]], [[3, 5]], lambda R: [[R.pi()], [R.scale(2, R.one())]]),
        (3, 1, [[1], [0], [0]], [[3, 5]], lambda R: [[R.pow(R.pi(), 2)]]),
        (3, 1, [[1], [1], [0]], [[3, 5]], lambda R: [[R.pi(), R.pow(R.pi(), 2)]]),
        (4, 1, [[1], [0], [1], [0]], [[3, 5]], lambda R: [[R.pi()], [R.pow(R.pi(), 3)]]),
        (5, 1, [[1], [0], [0], [0], [0]], [[3]], lambda R: [[R.pi()], [R.pow(R.pi(), 2)]]),
        (2, 2, [[1, 0], [1, 1]], [[3, 5]], lambda R: [[R.w()], [R.pi()]]),
        (3, 2, [[1, 0], [0, 0], [0, 0]], [[3, 5]], lambda R: [[R.w()], [R.pow(R.pi(), 2)]]),
    ]
    for e0, f0, u0, b_wrap, mkA in g4_specs:
        R0 = GenRing.eisenstein_unit(e0, f0, u0, 14)
        A0 = mkA(R0)
        r = len(A0[0])
        for jj in (1, 2):
            EK, _ = compute_E(R0, jj, A0)
            for b in b_wrap[0]:
                EL = sum(compute_E(R0, jj, A0, slice_carry_vector(lam, b, jj))[0] for lam in range(b))
                eL = e0 * b
                v2_diff = Fraction(b - 1, eL)
                delta = Fraction(EK, e0 * f0 * (1 << jj)) - Fraction(EL, eL * f0 * (1 << jj))
                rhs = Fraction(1, 2) * (1 - Fraction(1, 1 << jj)) * r * v2_diff
                assert Fraction(0, 1) <= delta <= rhs
                g4_checks += 1

    # Sharpness witness S1 (pure ramified j=1): e0=2, f0=1, pi_0^2=2, W=<(1, pi_0)>, b=3 and b=5
    R_s1 = GenRing.eisenstein_unit(2, 1, [[1], [0]], 14)
    A_s1 = [[R_s1.pi()]]
    EK_s1, _ = compute_E(R_s1, 1, A_s1)
    assert EK_s1 == 1
    for b_s1, exp_EL, exp_delta in [(3, 2, Fraction(1, 12)), (5, 3, Fraction(1, 10))]:
        RL_s1 = GenRing.tame_radical(R_s1, b_s1)
        AL_s1 = [[embed_tame(R_s1, RL_s1, b_s1, R_s1.pi())]]
        EL_s1, _ = compute_E(RL_s1, 1, AL_s1)
        assert EL_s1 == exp_EL
        delta_s1 = Fraction(EK_s1, 2 * 1 * 2) - Fraction(EL_s1, (2 * b_s1) * 1 * 2)
        rhs_s1 = Fraction(1, 2) * Fraction(1, 2) * Fraction(b_s1 - 1, 2 * b_s1)
        assert delta_s1 == exp_delta == rhs_s1
        g4_checks += 1

    # Sharpness witness S2 (pure ramified j=1, e0=3): e0=3, f0=1, pi_0^3=2, W=<(1, pi_0^2)>, b=3
    R_s2 = GenRing.eisenstein_unit(3, 1, [[1], [0], [0]], 14)
    A_s2 = [[R_s2.pow(R_s2.pi(), 2)]]
    RL_s2 = GenRing.tame_radical(R_s2, 3)
    EK_s2, _ = compute_E(R_s2, 1, A_s2)
    EL_s2, _ = compute_E(RL_s2, 1, [[embed_tame(R_s2, RL_s2, 3, R_s2.pow(R_s2.pi(), 2))]])
    delta_s2 = Fraction(EK_s2, 3 * 1 * 2) - Fraction(EL_s2, 9 * 1 * 2)
    rhs_s2 = Fraction(1, 4) * Fraction(2, 9)
    assert EK_s2 == 1 and EL_s2 == 2 and delta_s2 == Fraction(1, 18) == rhs_s2
    g4_checks += 1

    # Sharpness witness S3 (ramified j=2): e0=3, f0=2, pi_0^3=2, W=<(1, w, pi_0^2)>, b=3 and b=5
    R_s3 = GenRing.eisenstein_unit(3, 2, [[1, 0], [0, 0], [0, 0]], 14)
    A_s3 = [[R_s3.w()], [R_s3.pow(R_s3.pi(), 2)]]
    EK_s3, _ = compute_E(R_s3, 2, A_s3)
    assert EK_s3 == 10
    for b_s3, exp_EL, exp_delta in [(3, 24, Fraction(1, 12)), (5, 38, Fraction(1, 10))]:
        EL_s3 = sum(
            compute_E(R_s3, 2, A_s3, slice_carry_vector(lam, b_s3, 2))[0]
            for lam in range(b_s3)
        )
        assert EL_s3 == exp_EL
        delta_s3 = Fraction(EK_s3, 3 * 2 * 4) - Fraction(EL_s3, (3 * b_s3) * 2 * 4)
        rhs_s3 = Fraction(1, 2) * Fraction(3, 4) * Fraction(b_s3 - 1, 3 * b_s3)
        assert delta_s3 == exp_delta == rhs_s3
        g4_checks += 1
    checks += g4_checks

    # =========================================================================
    # GROUP 5: Higher depths j=3, 4 (intermediate flips 1 < s < j) & open Claim (*)
    # =========================================================================
    g5_checks = 0
    g5_cases = [
        (2, 1, [[1], [0]], lambda R: [[R.pi()]], 4),
        (2, 1, [[1], [1]], lambda R: [[R.pi()], [R.scale(2, R.one())]], 4),
        (3, 1, [[1], [0], [0]], lambda R: [[R.pow(R.pi(), 2)]], 4),
        (3, 1, [[1], [1], [0]], lambda R: [[R.pi()], [R.pow(R.pi(), 2)]], 4),
        (3, 1, [[1], [1], [0]], lambda R: [[R.pi(), R.pow(R.pi(), 2)]], 3),
        (4, 1, [[1], [0], [0], [0]], lambda R: [[R.pi()], [R.pow(R.pi(), 2)], [R.pow(R.pi(), 3)]], 4),
        (2, 2, [[1, 0], [1, 1]], lambda R: [[R.pi()], [R.mul(R.pi(), R.w())], [R.scale(2, R.pow(R.w(), 2))]], 4),
        (3, 2, [[1, 0], [0, 0], [0, 0]], lambda R: [[R.mul(R.pi(), R.w())], [R.mul(R.pow(R.pi(), 2), R.pow(R.w(), 2))]], 3),
    ]
    sharp_j3_s2_seen = False
    for e0, f0, u0, mkA, jmax in g5_cases:
        R0 = GenRing.eisenstein_unit(e0, f0, u0, 18)
        A0 = mkA(R0)
        r = len(A0[0])
        # Check tame Degree.md (1) at j=3 for b=3, 5 via slice sum
        EK3, _ = compute_E(R0, 3, A0)
        for b in (3, 5):
            EL3 = sum(compute_E(R0, 3, A0, slice_carry_vector(lam, b, 3))[0] for lam in range(b))
            delta3 = Fraction(EK3, e0 * f0 * 8) - Fraction(EL3, (e0 * b) * f0 * 8)
            rhs3 = Fraction(1, 2) * Fraction(7, 8) * r * Fraction(b - 1, e0 * b)
            assert Fraction(0, 1) <= delta3 <= rhs3
            g5_checks += 1
        # Check intermediate flips 1 < s < jmax on c = (0,...,0) and c with c_1=1
        for s in range(2, jmax):
            for c_init in [(0,) * jmax, (1,) + (0,) * (jmax - 1)]:
                ell_Kj, r2_dims, mu_Q_dims, _ = compute_flip_modules(R0, jmax, c_init, s, A0)
                b1 = r * f0 * phi(s - 1)
                a_j = jmax - s + 1
                assert ell_Kj <= a_j * b1
                assert all(d <= b1 for d in r2_dims)
                assert all(mu <= r * f0 for mu in mu_Q_dims)
                if jmax == 3 and s == 2 and e0 == 3 and f0 == 2 and c_init == (0, 0, 0):
                    assert ell_Kj == 4 and a_j * b1 == 4
                    sharp_j3_s2_seen = True
                g5_checks += 1
    assert sharp_j3_s2_seen
    checks += g5_checks

    # =========================================================================
    # GROUP 6: Falsified shortcuts (3 explicit counterexamples) & wild boundary spot-checks
    # =========================================================================
    g6_checks = 0
    # Counterexample CE1: stagewise d_4^{(0,0,0,0)} - d_4^{(0,1,0,0)} = 2 > 1 = r*f0*phi_1
    R_ce1 = GenRing.eisenstein_unit(3, 1, [[1], [0], [0]], 18)
    A_ce1 = [[R_ce1.pow(R_ce1.pi(), 2)]]
    E_ce1_0, ds_ce1_0 = compute_E(R_ce1, 4, A_ce1, (0, 0, 0, 0))
    E_ce1_1, ds_ce1_1 = compute_E(R_ce1, 4, A_ce1, (0, 1, 0, 0))
    assert ds_ce1_0 == [1, 1, 3, 7] and ds_ce1_1 == [1, 1, 3, 5]
    assert ds_ce1_0[3] - ds_ce1_1[3] == 2 > 1 * 1 * phi(1)
    assert E_ce1_0 - E_ce1_1 == 2 <= (4 - 2 + 1) * 1 * 1 * phi(1)
    g6_checks += 1

    # Counterexample CE2: uncoupled a=2 containment 2*Pi*Q_2*M_1^m <= 2*Xbar_2 fails (gap=1)
    R_ce2 = GenRing.eisenstein_unit(3, 1, [[1], [0], [0]], 24)
    gap_ce2 = compute_uncoupled_a2_gap(R_ce2, [[R_ce2.pi()]])
    assert gap_ce2 == 1
    g6_checks += 1

    # Counterexample CE3: mu(B_4 / A_4) = 3 > r=1 while t-closure mu(Q_4) = 1
    R_ce3 = GenRing.eisenstein_unit(5, 1, [[1], [0], [0], [0], [0]], 20)
    A_ce3 = [[R_ce3.pi()], [R_ce3.pow(R_ce3.pi(), 2)], [R_ce3.pow(R_ce3.pi(), 3)]]
    ell_ce3, r2_ce3, mu_Q_ce3, mu_Q0_ce3 = compute_flip_modules(
        R_ce3, 4, (0, 0, 0, 0), 2, A_ce3
    )
    assert mu_Q0_ce3 == [1, 2, 3]
    assert mu_Q_ce3 == [1, 1, 1]
    assert r2_ce3 == [1, 1, 1]
    assert ell_ce3 <= 3
    g6_checks += 1

    # Wild relative extension boundary spot-checks over ramified K (outside tame Theorem A)
    # W2: K: pi_0^2 = 2 (e0=2, f0=1), L: pi^2 + pi_0*pi + pi_0 = 0 (eL=4, v_2(D_{L/K}) = 1/2)
    # Minimal poly of pi over Z_2: pi^4 - 2*pi^2 - 4*pi - 2 = 0
    K_w2 = GenRing.eisenstein_unit(2, 1, [[1], [0]], 14)
    L_w2 = GenRing(4, 1, [[-2], [-4], [-2], [0]], 14)
    pi0_in_Lw2 = L_w2.mul(
        L_w2.scale(-1, L_w2.pow(L_w2.pi(), 2)),
        L_w2.inv_unit(L_w2.add(L_w2.pi(), L_w2.one())),
    )
    assert L_w2.mul(pi0_in_Lw2, pi0_in_Lw2) == L_w2.scale(2, L_w2.one())
    assert L_w2.add(L_w2.add(L_w2.pow(L_w2.pi(), 2), L_w2.mul(pi0_in_Lw2, L_w2.pi())), pi0_in_Lw2) == L_w2.zero()
    assert L_w2.val_pi(L_w2.add(L_w2.scale(2, L_w2.pi()), pi0_in_Lw2)) == 2
    _, dsKw2 = compute_E(K_w2, 2, [[K_w2.pi()]])
    _, dsLw2 = compute_E(L_w2, 2, [[pi0_in_Lw2]])
    for jj in (1, 2):
        del_w2 = Fraction(sum(dsKw2[:jj]), 2 * (1 << jj)) - Fraction(
            sum(dsLw2[:jj]), 4 * (1 << jj)
        )
        rhs_w2 = Fraction(1, 2) * (1 - Fraction(1, 1 << jj)) * Fraction(1, 2)
        assert Fraction(0, 1) <= del_w2 <= rhs_w2
        if jj == 1:
            assert del_w2 == Fraction(1, 8) == rhs_w2
        g6_checks += 1

    # W5_f2: K: pi_0^3 = 2 (e0=3, f0=2), L: pi^2 + pi_0*pi + pi_0 = 0 (eL=6, v_2(D_{L/K}) = 1/3)
    # Minimal poly of pi over Z_2[w]: pi^6 + 2*pi^3 + 6*pi^2 + 6*pi + 2 = 0
    K_w5 = GenRing.eisenstein_unit(3, 2, [[1, 0], [0, 0], [0, 0]], 14)
    L_w5 = GenRing(6, 2, [[2, 0], [6, 0], [6, 0], [2, 0], [0, 0], [0, 0]], 14)
    pi0_in_Lw5 = L_w5.mul(
        L_w5.scale(-1, L_w5.pow(L_w5.pi(), 2)),
        L_w5.inv_unit(L_w5.add(L_w5.pi(), L_w5.one())),
    )
    assert L_w5.pow(pi0_in_Lw5, 3) == L_w5.scale(2, L_w5.one())
    assert L_w5.add(L_w5.add(L_w5.pow(L_w5.pi(), 2), L_w5.mul(pi0_in_Lw5, L_w5.pi())), pi0_in_Lw5) == L_w5.zero()
    assert L_w5.val_pi(L_w5.add(L_w5.scale(2, L_w5.pi()), pi0_in_Lw5)) == 2
    AK_w5 = [[K_w5.w()], [K_w5.pow(K_w5.pi(), 2)]]
    AL_w5 = [[L_w5.w()], [L_w5.pow(pi0_in_Lw5, 2)]]
    _, dsKw5 = compute_E(K_w5, 2, AK_w5)
    _, dsLw5 = compute_E(L_w5, 2, AL_w5)
    for jj, exp_del in [(1, Fraction(1, 12)), (2, Fraction(1, 8))]:
        del_w5 = Fraction(sum(dsKw5[:jj]), 3 * 2 * (1 << jj)) - Fraction(
            sum(dsLw5[:jj]), 6 * 2 * (1 << jj)
        )
        rhs_w5 = Fraction(1, 2) * (1 - Fraction(1, 1 << jj)) * Fraction(1, 3)
        assert del_w5 == exp_del == rhs_w5
        g6_checks += 1
    checks += g6_checks

    # =========================================================================
    # NEGATIVE CONTROLS (NC1-NC8): ALL setup assertions STRICTLY OUTSIDE try:
    # =========================================================================
    # NC1: Mutate half-different factor 1/2 -> 1/3 on sharp pure-ramified j=1 witness
    nc1_delta = Fraction(1, 4) - Fraction(2, 12)
    nc1_true_rhs = Fraction(1, 2) * Fraction(1, 2) * Fraction(2, 6)
    nc1_mut_rhs = Fraction(1, 3) * Fraction(1, 2) * Fraction(2, 6)
    assert nc1_delta == Fraction(1, 12) and nc1_delta == nc1_true_rhs
    nc1_caught = False
    try:
        assert nc1_delta <= nc1_mut_rhs, "NC1: mutated 1/3 factor violates sharp j=1"
    except AssertionError as exc:
        assert "NC1:" in str(exc)
        nc1_caught = True
    assert nc1_caught
    neg_controls += 1

    # NC2: Mutate half-different factor 1/2 -> 5/12 on sharp ramified j=2 witness
    nc2_delta = Fraction(10, 24) - Fraction(24, 72)
    nc2_true_rhs = Fraction(1, 2) * Fraction(3, 4) * Fraction(2, 9)
    nc2_mut_rhs = Fraction(5, 12) * Fraction(3, 4) * Fraction(2, 9)
    assert nc2_delta == Fraction(1, 12) and nc2_delta == nc2_true_rhs
    nc2_caught = False
    try:
        assert nc2_delta <= nc2_mut_rhs, "NC2: mutated 5/12 factor violates sharp j=2"
    except AssertionError as exc:
        assert "NC2:" in str(exc)
        nc2_caught = True
    assert nc2_caught
    neg_controls += 1

    # NC3: Mutate stagewise flip claim d_4^{(c)} - d_4^{(c')} <= r*f0*phi_1 on CE1
    nc3_stage_drop = ds_ce1_0[3] - ds_ce1_1[3]
    nc3_false_bound = 1 * 1 * phi(1)
    assert nc3_stage_drop == 2 and nc3_false_bound == 1
    nc3_caught = False
    try:
        assert nc3_stage_drop <= nc3_false_bound, "NC3: false stagewise flip bound at i=4,s=2"
    except AssertionError as exc:
        assert "NC3:" in str(exc)
        nc3_caught = True
    assert nc3_caught
    neg_controls += 1

    # NC4: Mutate Z/bZ-slice decomposition by dropping carry twists (all slices c=(0,0))
    R_nc4 = GenRing.eisenstein_unit(2, 1, [[1], [0]], 14)
    RL_nc4 = GenRing.tame_radical(R_nc4, 3)
    EK_nc4, _ = compute_E(R_nc4, 2, [[R_nc4.pi()]])
    EL_nc4, _ = compute_E(RL_nc4, 2, [[embed_tame(R_nc4, RL_nc4, 3, R_nc4.pi())]])
    nc4_untwisted_sum = 3 * EK_nc4
    assert EK_nc4 == 2 and EL_nc4 == 5 and nc4_untwisted_sum == 6
    nc4_caught = False
    try:
        assert nc4_untwisted_sum == EL_nc4, "NC4: dropping carry twists breaks slice identity"
    except AssertionError as exc:
        assert "NC4:" in str(exc)
        nc4_caught = True
    assert nc4_caught
    neg_controls += 1

    # NC5: Mutate relative different valuation by extra e_0 factor (v_2(D_{L/K}) / e_0)
    nc5_mut_v2_diff = Fraction(3 - 1, 3 * 2 * 2)
    nc5_mut_rhs = Fraction(1, 2) * Fraction(1, 2) * nc5_mut_v2_diff
    assert nc1_delta == Fraction(1, 12) and nc5_mut_rhs == Fraction(1, 24)
    nc5_caught = False
    try:
        assert nc1_delta <= nc5_mut_rhs, "NC5: extra 1/e_0 in different violates sharp j=1"
    except AssertionError as exc:
        assert "NC5:" in str(exc)
        nc5_caught = True
    assert nc5_caught
    neg_controls += 1

    # NC6: Mutate Theorem D top-bit flip bound r*f0*phi(j-1) -> r*f0*phi(j-1) - 1 on sharp j=2, s=2
    nc6_e00, _ = compute_E(R_s3, 2, A_s3, (0, 0))
    nc6_e01, _ = compute_E(R_s3, 2, A_s3, (0, 1))
    nc6_drop = nc6_e00 - nc6_e01
    nc6_true_bound = 1 * 2 * phi(1)
    assert nc6_drop == 2 and nc6_true_bound == 2
    nc6_caught = False
    try:
        assert nc6_drop <= nc6_true_bound - 1, "NC6: tightened top-bit flip bound fails"
    except AssertionError as exc:
        assert "NC6:" in str(exc)
        nc6_caught = True
    assert nc6_caught
    neg_controls += 1

    # NC7: Mutate Theorem D bottom-bit flip bound j*r*f0 -> (j-1)*r*f0 on sharp j=2, s=1
    nc7_e10, _ = compute_E(R_s3, 2, A_s3, (1, 0))
    nc7_drop = nc6_e00 - nc7_e10
    nc7_true_bound = 2 * 1 * 2 * phi(0)
    assert nc7_drop == 4 and nc7_true_bound == 4
    nc7_caught = False
    try:
        assert nc7_drop <= (2 - 1) * 1 * 2 * phi(0), "NC7: tightened bottom-bit flip bound fails"
    except AssertionError as exc:
        assert "NC7:" in str(exc)
        nc7_caught = True
    assert nc7_caught
    neg_controls += 1

    # NC8: Mutate uncoupled a=2 containment 2*Pi*Q_2*M_1^m <= 2*Xbar_2 on CE2 (assert gap == 0)
    assert gap_ce2 == 1
    nc8_caught = False
    try:
        assert gap_ce2 == 0, "NC8: uncoupled a=2 containment fails on e0=3, y=pi_0"
    except AssertionError as exc:
        assert "NC8:" in str(exc)
        nc8_caught = True
    assert nc8_caught
    neg_controls += 1

    print(
        f"Relative PASS: positive_checks={checks} "
        f"(G1={g1_checks}, G2={g2_checks}, G3={g3_checks}, "
        f"G4={g4_checks}, G5={g5_checks}, G6={g6_checks}), "
        f"negative_controls={neg_controls}/8"
    )


if __name__ == "__main__":
    run_all_checks()
