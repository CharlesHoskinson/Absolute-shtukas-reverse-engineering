"""Prime-square elimination through the boundary e = p. See Ramified.md for assumptions."""

from random import Random

# ---------------------------------------------------------------------------
# Basic exact cyclotomic & Z_p-module helpers (zero floats)
# ---------------------------------------------------------------------------


def phi_pk(p, k):
    """Euler totient phi(p^k) for k >= 0."""
    return p**k - (p ** (k - 1) if k else 0)


def q_power_coords(p, i, a):
    """Sparse integral coordinates of q^a in Z_p[q]/Phi_{p^i}(q)."""
    a %= p**i
    if a < phi_pk(p, i):
        return [(a, 1)]
    step = p ** (i - 1)
    return [(a - m * step, -1) for m in range(1, p)]


def image_length_mod_pj(rows, p, j):
    """Exact log_p |span_{Z_p}(rows) + p^j Z_p^m / p^j Z_p^m| via p-adic pivots."""
    mod = p**j
    cur = [[x % mod for x in row] for row in rows]
    total = 0
    for level in range(j):
        scale = p**level
        next_scale = p * scale
        pivots = {}
        deeper = []
        for row in cur:
            for col, prow in pivots.items():
                val = row[col]
                if val:
                    q = val // scale
                    row = [(x - q * y) % mod for x, y in zip(row, prow)]
            col = next((idx for idx, x in enumerate(row) if x % next_scale), None)
            if col is not None:
                inv = pow(row[col] // scale, -1, mod)
                pivots[col] = [(x * inv) % mod for x in row]
            elif any(row):
                deeper.append(row)
        cur = []
        for row in deeper:
            for col, prow in pivots.items():
                val = row[col]
                if val:
                    q = val // scale
                    row = [(x - q * y) % mod for x, y in zip(row, prow)]
            if any(row):
                cur.append(row)
        total += (j - level) * len(pivots)
    return total


# ---------------------------------------------------------------------------
# General unramified + arbitrary Eisenstein ring C = U[pi]/(pi^e + p*g(pi))
# ---------------------------------------------------------------------------


class EisensteinRing:
    """Exact arithmetic in C / p^prec C, U = Z_p[t]/(P_U(t)), pi^e + p*sum g_i pi^i = 0."""

    def __init__(self, p, poly_u, e, g_coeffs, prec):
        assert p >= 2 and e >= 1 and prec >= 2
        assert poly_u[-1] == 1 and len(poly_u) >= 2
        f = len(poly_u) - 1
        assert len(g_coeffs) == e
        assert all(len(c) == f for c in g_coeffs)
        assert any(x % p != 0 for x in g_coeffs[0]), "Eisenstein requires g_0 unit mod p"

        self.p = p
        self.poly_u = list(poly_u)
        self.f = f
        self.e = e
        self.prec = prec
        self.mod = p**prec
        self.g = [[x % self.mod for x in c] for c in g_coeffs]
        self.dim = e * f
        self._compute_sigma()

    def u_zero(self):
        return [0] * self.f

    def u_one(self):
        return [1] + [0] * (self.f - 1)

    def u_add(self, a, b, mod=None):
        m = self.mod if mod is None else mod
        return [(x + y) % m for x, y in zip(a, b)]

    def u_sub(self, a, b, mod=None):
        m = self.mod if mod is None else mod
        return [(x - y) % m for x, y in zip(a, b)]

    def u_neg(self, a, mod=None):
        m = self.mod if mod is None else mod
        return [(-x) % m for x in a]

    def u_mul(self, a, b, mod=None):
        f = self.f
        m = self.mod if mod is None else mod
        res = [0] * (2 * f - 1)
        for i, x in enumerate(a):
            if x:
                for j, y in enumerate(b):
                    res[i + j] += x * y
        for k in range(2 * f - 2, f - 1, -1):
            c = res[k] % m
            if c:
                for i in range(f):
                    res[k - f + i] -= c * self.poly_u[i]
        return [x % m for x in res[:f]]

    def u_pow(self, a, exp, mod=None):
        m = self.mod if mod is None else mod
        res = self.u_one()
        base = [x % m for x in a]
        while exp:
            if exp & 1:
                res = self.u_mul(res, base, m)
            base = self.u_mul(base, base, m)
            exp >>= 1
        return res

    def k_inv(self, a):
        a_p = [x % self.p for x in a]
        assert any(a_p), "cannot invert zero in residue field k"
        inv = self.u_pow(a_p, self.p**self.f - 2, self.p)
        assert self.u_mul(a_p, inv, self.p) == self.u_one()
        return inv

    def u_inv(self, a):
        b = self.k_inv(a)
        two = [2 % self.mod] + [0] * (self.f - 1)
        k = 1
        while k < self.prec:
            b = self.u_mul(b, self.u_sub(two, self.u_mul(a, b)))
            k *= 2
        assert self.u_mul(a, b) == self.u_one()
        return b

    def _eval_u_poly(self, coeffs, x):
        acc = self.u_zero()
        for c in reversed(coeffs):
            acc = self.u_mul(acc, x)
            acc[0] = (acc[0] + c) % self.mod
        return acc

    def _compute_sigma(self):
        if self.f == 1:
            self.sigma_powers = [[1]]
            return
        t = [0, 1] + [0] * (self.f - 2)
        cur = self.u_pow(t, self.p)
        dpoly = [(i * self.poly_u[i]) % self.mod for i in range(1, self.f + 1)]
        k = 1
        while k < self.prec:
            val = self._eval_u_poly(self.poly_u, cur)
            der = self._eval_u_poly(dpoly, cur)
            cur = self.u_sub(cur, self.u_mul(val, self.u_inv(der)))
            k *= 2
        assert self._eval_u_poly(self.poly_u, cur) == self.u_zero()
        pw = [self.u_one()]
        for _ in range(1, self.f):
            pw.append(self.u_mul(pw[-1], cur))
        self.sigma_powers = pw
        # Verify sigma^f == id mod p^prec on generator t
        assert self.sigma_u(t, times=self.f) == t

    def sigma_u(self, a, times=1, mod=None):
        m = self.mod if mod is None else mod
        cur = [x % m for x in a]
        for _ in range(times):
            res = [0] * self.f
            for c, pw in zip(cur, self.sigma_powers):
                if c:
                    for i in range(self.f):
                        res[i] = (res[i] + c * pw[i]) % m
            cur = res
        return cur

    def sigma_inv_k(self, a):
        return self.sigma_u(a, times=self.f - 1, mod=self.p)

    def trace_k(self, a):
        acc = self.u_zero()
        cur = [x % self.p for x in a]
        for _ in range(self.f):
            acc = self.u_add(acc, cur, self.p)
            cur = self.sigma_u(cur, 1, self.p)
        return acc

    def c_mul_pi(self, a):
        f, e, p, mod = self.f, self.e, self.p, self.mod
        out = [0] * (e * f)
        for i in range(e - 1):
            out[(i + 1) * f : (i + 2) * f] = a[i * f : (i + 1) * f]
        top = a[(e - 1) * f : e * f]
        if any(top):
            for i in range(e):
                prod = self.u_mul(top, self.g[i])
                for j in range(f):
                    out[i * f + j] = (out[i * f + j] - p * prod[j]) % mod
        return out

    def c_mul(self, a, b):
        f, e = self.f, self.e
        out = [0] * (e * f)
        cur_a = list(a)
        for i in range(e):
            bi = b[i * f : (i + 1) * f]
            if any(bi):
                for j in range(e):
                    aj = cur_a[j * f : (j + 1) * f]
                    if any(aj):
                        prod = self.u_mul(aj, bi)
                        for m in range(f):
                            out[j * f + m] = (out[j * f + m] + prod[m]) % self.mod
            if i + 1 < e:
                cur_a = self.c_mul_pi(cur_a)
        return out

    def c_pow(self, a, exp):
        res = [1] + [0] * (self.dim - 1)
        base = list(a)
        while exp:
            if exp & 1:
                res = self.c_mul(res, base)
            base = self.c_mul(base, base)
            exp >>= 1
        return res


# ---------------------------------------------------------------------------
# Exact linear algebra over k = F_{p^f}
# ---------------------------------------------------------------------------


def k_rref(ring, mat):
    """Exact RREF over k = F_{p^f}. Returns (nonzero_rref_rows, pivot_cols)."""
    p = ring.p
    rows = [[[v % p for v in x] for x in row] for row in mat]
    m = len(rows)
    if m == 0:
        return [], []
    n = len(rows[0])
    pivots = []
    r = 0
    for col in range(n):
        piv = next((i for i in range(r, m) if any(rows[i][col])), None)
        if piv is None:
            continue
        rows[r], rows[piv] = rows[piv], rows[r]
        inv = ring.k_inv(rows[r][col])
        rows[r] = [ring.u_mul(x, inv, p) for x in rows[r]]
        for i in range(m):
            if i != r and any(rows[i][col]):
                fac = rows[i][col]
                rows[i] = [
                    ring.u_sub(x, ring.u_mul(fac, y, p), p)
                    for x, y in zip(rows[i], rows[r])
                ]
        pivots.append(col)
        r += 1
    return rows[:r], pivots


def k_nullspace(ring, mat, ncols):
    """Exact basis of right nullspace of mat over k."""
    p = ring.p
    zero = ring.u_zero()
    one = ring.u_one()
    rref, pivots = k_rref(ring, mat)
    piv_set = set(pivots)
    free_cols = [c for c in range(ncols) if c not in piv_set]
    basis = []
    for fc in free_cols:
        vec = [list(zero) for _ in range(ncols)]
        vec[fc] = list(one)
        for row_idx, pc in enumerate(pivots):
            vec[pc] = ring.u_neg(rref[row_idx][fc], p)
        basis.append(vec)
    return basis


def k_rank(ring, vectors):
    if not vectors:
        return 0
    _, pivs = k_rref(ring, vectors)
    return len(pivs)


# ---------------------------------------------------------------------------
# Engine 1: Direct W_j(C)^n ghost-lattice projection (no IR70 Lambda_a)
# ---------------------------------------------------------------------------


def direct_ghost_E(ring, Y, j):
    """Exact E_j(W) from direct W_j(C)^n tower basis projected by P(a,b)=b-Ya mod p^j."""
    p, dim = ring.p, ring.dim
    c = len(Y)
    r = len(Y[0]) if c else 0
    n = r + c
    if c == 0 or r == 0:
        return 0
    assert ring.prec >= j
    c_basis = [[int(idx == m) for idx in range(dim)] for m in range(dim)]
    basis_pows = [[ring.c_pow(bm, p**k) for bm in c_basis] for k in range(j + 1)]

    def proj(coord_s, val_c):
        out = [0] * (c * dim)
        if coord_s < r:
            for row in range(c):
                prod = ring.c_mul(Y[row][coord_s], val_c)
                off = row * dim
                for idx in range(dim):
                    out[off + idx] = (-prod[idx]) % ring.mod
        else:
            off = (coord_s - r) * dim
            for idx in range(dim):
                out[off + idx] = val_c[idx] % ring.mod
        return out

    full = c * dim * (p**j)
    rows = []
    for k in range(j + 1):
        scale = p ** (j - k)
        for q_exp in range(phi_pk(p, k)):
            for coord_s in range(n):
                for m in range(dim):
                    row = [0] * full
                    for h in range(k + 1):
                        shift = p ** (h - 1) if h else 0
                        pv = proj(coord_s, basis_pows[k - h][m])
                        for z, sign in q_power_coords(p, h, q_exp):
                            off = (shift + z) * c * dim
                            for pos, val in enumerate(pv):
                                if val:
                                    row[off + pos] += sign * val * scale
                    rows.append(row)
    c_j = (p**j - 1) // (p - 1)
    return c * dim * c_j - j * full + image_length_mod_pj(rows, p, j)


def verify_hq1_ring_structure(ring):
    """Directly verify HQ1 index of W_2(C) and exact gamma_2(pi^b) carry identity."""
    p, e, f, dim = ring.p, ring.e, ring.f, ring.dim
    assert 2 <= e <= p and ring.prec >= 3

    # 1. Exact index [C x D_1 x D_2 : W_2(C)] == p^(e*f*(p+1)) (HQ1 line 34)
    c_basis = [[int(idx == m) for idx in range(dim)] for m in range(dim)]
    pows = [[ring.c_pow(bm, p**k) for bm in c_basis] for k in range(3)]
    full = dim * (p**2)
    rows = []
    for k in range(3):
        scale = p ** (2 - k)
        for q_exp in range(phi_pk(p, k)):
            for m in range(dim):
                row = [0] * full
                for h in range(k + 1):
                    shift = p ** (h - 1) if h else 0
                    val = pows[k - h][m]
                    for z, sign in q_power_coords(p, h, q_exp):
                        off = (shift + z) * dim
                        for pos, x in enumerate(val):
                            if x:
                                row[off + pos] += sign * x * scale
                rows.append(row)
    index_exp = 2 * full - image_length_mod_pj(rows, p, 2)
    assert index_exp == e * f * (p + 1), (index_exp, e * f * (p + 1))

    # 2. Direct check of gamma_2(pi^b) in W_1(C) / p W_1(C) for all 1 <= b < e:
    # Build W_1(C) lattice mod p^2 inside C x D_1 (rank dim * p)
    full1 = dim * p
    w1_rows = []
    for k in range(2):
        scale = p ** (1 - k)
        for q_exp in range(phi_pk(p, k)):
            for m in range(dim):
                row = [0] * full1
                for h in range(k + 1):
                    shift = 1 if h else 0
                    val = pows[k - h][m]
                    for z, sign in q_power_coords(p, h, q_exp):
                        off = (shift + z) * dim
                        for pos, x in enumerate(val):
                            if x:
                                row[off + pos] += sign * x * scale
                w1_rows.append(row)
    # p * W_1(C) inside (C x D_1) / p^2
    pw1_rows = [[(p * x) % (p**2) for x in row] for row in w1_rows]
    base_len = image_length_mod_pj(pw1_rows, p, 2)
    assert base_len == dim * p - dim  # [C x D_1 : W_1(C)] = p^dim

    def in_pW1(vec):
        return image_length_mod_pj(pw1_rows + [vec], p, 2) == base_len

    # (zeta_p - 1)^(p-1) in O_1 = Z_p[q]/Phi_p(q)
    # Compute polynomial (q - 1)^(p-1) mod Phi_p(q)
    poly = [1] + [0] * (p - 1)
    for _ in range(p - 1):
        nxt = [0] * p
        for deg, coeff in enumerate(poly):
            if coeff:
                if deg + 1 < p:
                    nxt[deg + 1] += coeff
                nxt[deg] -= coeff
        # reduce deg p-1 using q^(p-1) = -1 - q - ... - q^(p-2)
        top = nxt[p - 1]
        if top:
            for d in range(p - 1):
                nxt[d] -= top
            nxt[p - 1] = 0
        poly = nxt
    zeta_m1_pm1 = poly[: p - 1]  # length p-1

    pi = [0] * f + [1] + [0] * (dim - f - 1)
    u0 = ring.u_neg(ring.g[0]) + [0] * (dim - f)  # constant unit u_0 = -g_0 in C

    for b in range(1, e):
        pi_b = ring.c_pow(pi, b)
        # tau_1(pi^(b*p)) = (pi^(b*p^2), pi^(b*p)) in C x D_1
        g0_coord = ring.c_pow(pi_b, p * p)
        g1_coord = ring.c_pow(pi_b, p)
        vec = g0_coord + g1_coord + [0] * ((p - 2) * dim)
        if b * p > e:
            assert in_pW1(vec), f"expected gamma_2(pi^{b}) = 0"
        else:
            # b == 1 and e == p: must NOT be in p W_1(C), and adding (0, u_0*(zeta_p-1)^(p-1)) MUST be in p W_1(C)
            assert b == 1 and e == p
            assert not in_pW1(vec), "expected gamma_2(pi) != 0 for e=p"
            corr = [0] * dim
            for deg in range(p - 1):
                c_mul = zeta_m1_pm1[deg]
                corr.extend((c_mul * x) % ring.mod for x in u0)
            sum_vec = [(x + y) % ring.mod for x, y in zip(vec, corr)]
            assert in_pW1(sum_vec), "expected tau_1(pi^p) + (0, u_0*(zeta_p-1)^(p-1)) in p W_1(C)"
            # Also check (q - 1) * gamma_2(pi) == 0 mod p W_1(C):
            # Multiplying tau_1(pi^p) = (pi^(p^2), pi^p) by (q - 1) = (0, zeta_p - 1) gives (0, (zeta_p - 1)*pi^p)
            qm1_vec = [0] * dim + [(-x) % ring.mod for x in g1_coord]
            if p > 2:
                qm1_vec += list(g1_coord) + [0] * ((p - 3) * dim)
            else:
                # for p=2, zeta_2 = -1, so zeta_2 - 1 = -2
                qm1_vec = [0] * dim + [(-2 * x) % ring.mod for x in g1_coord]
            assert in_pW1(qm1_vec), "expected (q - 1) * gamma_2(pi) = 0 mod p W_1(C)"
    return True


# ---------------------------------------------------------------------------
# Engine 2: Independent ascending HQ1 elimination formula (exact, no Lambda_a)
# ---------------------------------------------------------------------------


def square_bound(e, f, r, c):
    """Square.md claimed (u, v, max_E2) for 2 <= e <= p."""
    if f == 1:
        u = min(r, (e - 1) * c)
        v = u
    else:
        N = e * c
        t = (e - 1) * c if f == 2 else N
        u = min(r, N)
        v = min(2 * r, r + c, N) + min(r - u, t)
    return u, v


def hq1_elimination(ring, Y, carry_sign=-1):
    """Independent HQ1 elimination computing exact (x, y, q2, dim_J2, d, E1, E2).

    carry_sign = -1 is the proved exact formula; carry_sign in {0, +1} is used
    strictly for mutated negative controls NC1/NC2.
    """
    p, e, f = ring.p, ring.e, ring.f
    assert 2 <= e <= p and ring.prec >= 2
    c = len(Y)
    r = len(Y[0]) if c else 0
    if c == 0 or r == 0:
        return {
            "x": 0, "y": 0, "q2": 0, "dim_J2": 0, "d": 0,
            "delta1": 0, "delta2": 0, "E1": 0, "E2": 0, "slot0_zero": True,
        }

    # Decompose Y = A + sum_{i=1}^{e-1} pi^i B_i over U
    A = [[Y[row][col][:f] for col in range(r)] for row in range(c)]
    Bs = [
        [[Y[row][col][i * f : (i + 1) * f] for col in range(r)] for row in range(c)]
        for i in range(1, e)
    ]

    D_k = [
        [ring.u_sub(ring.sigma_u(A[row][col], 1, p), A[row][col], p) for col in range(r)]
        for row in range(c)
    ]
    Bs_k = [
        [[[v % p for v in Bs[idx][row][col]] for col in range(r)] for row in range(c)]
        for idx in range(e - 1)
    ]
    d = k_rank(ring, D_k)

    # Stacked discrepancy matrix M_k = (D; -B_1; ...; -B_{e-1}) of size (e*c) x r over k
    M_k = [list(row) for row in D_k]
    for idx in range(e - 1):
        for row in range(c):
            M_k.append([ring.u_neg(Bs_k[idx][row][col], p) for col in range(r)])

    H_basis = k_nullspace(ring, M_k, r)
    dim_H = len(H_basis)
    x = r - dim_H

    def mat_vec_k(mat, vec):
        out = []
        for row in mat:
            acc = ring.u_zero()
            for a_val, b_val in zip(row, vec):
                acc = ring.u_add(acc, ring.u_mul(a_val, b_val, p), p)
            out.append(acc)
        return out

    # Second-pole image (D, -B) * sigma(z) for z in H
    q2_vecs = [mat_vec_k(M_k, [ring.sigma_u(v, 1, p) for v in h]) for h in H_basis]
    q2 = k_rank(ring, q2_vecs)

    # H cap sigma^{-1}(H) via k-relations among q2_vecs
    if dim_H > 0:
        mat_q2 = [[q2_vecs[j][i] for j in range(dim_H)] for i in range(e * c)]
        rel_basis = k_nullspace(ring, mat_q2, dim_H)
        H2_basis = []
        for rel in rel_basis:
            coeffs = [ring.sigma_inv_k(v) for v in rel]
            z = [ring.u_zero() for _ in range(r)]
            for cj, hj in zip(coeffs, H_basis):
                for idx in range(r):
                    z[idx] = ring.u_add(z[idx], ring.u_mul(cj, hj[idx], p), p)
            H2_basis.append(z)
    else:
        H2_basis = []
    assert len(H2_basis) == dim_H - q2

    # Build J_2 = I_1 + im(sigma(D)) + im(Theta) inside (C/pC)^c = k^{e*c}
    J2_gens = [[M_k[row][col] for row in range(e * c)] for col in range(r)]
    for col in range(r):
        vec = [ring.sigma_u(D_k[row][col], 1, p) for row in range(c)] + [
            ring.u_zero() for _ in range((e - 1) * c)
        ]
        J2_gens.append(vec)

    u0_k = ring.u_neg(ring.g[0], p)
    su0_k = ring.sigma_u(u0_k, 1, p)
    p2 = p * p
    for z in H2_basis:
        # w = sigma(z) in U^r (arbitrary lift mod p^2; coset mod I_1 is lift-independent)
        w_lift = [ring.sigma_u(v, 1, p) for v in z]
        vec = []
        for row in range(c):
            acc = ring.u_zero()
            for col in range(r):
                diff_A = ring.u_sub(ring.sigma_u(A[row][col], 1, p2), A[row][col], p2)
                acc = ring.u_add(acc, ring.u_mul(diff_A, w_lift[col], p2), p2)
            assert all(val % p == 0 for val in acc)
            slot0 = [(val // p) % p for val in acc]
            if e == p and carry_sign != 0:
                carry = ring.u_zero()
                for col in range(r):
                    s2b1 = ring.sigma_u(Bs_k[0][row][col], 2, p)
                    carry = ring.u_add(carry, ring.u_mul(s2b1, w_lift[col], p), p)
                carry = ring.u_mul(su0_k, carry, p)
                if carry_sign == -1:
                    slot0 = ring.u_sub(slot0, carry, p)
                elif carry_sign == 1:
                    slot0 = ring.u_add(slot0, carry, p)
                else:
                    raise ValueError(carry_sign)
            vec.append(slot0)
        for idx in range(e - 1):
            for row in range(c):
                acc = ring.u_zero()
                for col in range(r):
                    acc = ring.u_sub(acc, ring.u_mul(Bs[idx][row][col], w_lift[col], p2), p2)
                assert all(val % p == 0 for val in acc)
                vec.append([(val // p) % p for val in acc])
        J2_gens.append(vec)

    dim_J2 = k_rank(ring, J2_gens)
    slot0_zero = all(not any(vec[row]) for vec in J2_gens for row in range(c))
    y = q2 + dim_J2
    delta1 = f * x
    delta2 = f * y
    E2 = (p - 1) * delta1 + delta2

    # Check proved structural inequalities when using the true carry_sign == -1
    if carry_sign == -1:
        u, v = square_bound(e, f, r, c)
        assert x <= u
        if f == 1:
            assert d == 0 and q2 == 0 and slot0_zero
            assert y <= min(r, (e - 1) * c)
        else:
            N = e * c
            t = (e - 1) * c if f == 2 else N
            assert q2 <= min(r - x, t)
            assert y <= r + d <= min(2 * r, r + c)
            assert y <= N + q2 <= N + min(r - x, t)
        assert (p - 1) * x + y <= (p - 1) * u + v
        assert E2 <= f * ((p - 1) * u + v)

    return {
        "x": x, "y": y, "q2": q2, "dim_J2": dim_J2, "d": d,
        "delta1": delta1, "delta2": delta2, "E1": delta1, "E2": E2,
        "slot0_zero": slot0_zero,
    }


# ---------------------------------------------------------------------------
# Engine 3: Constructive 4-regime witness builder for arbitrary (U, f(pi))
# ---------------------------------------------------------------------------


def find_frobenius_params(ring):
    """Find a_1 in k with D_1 = sigma(a_1)-a_1 != 0 (f>=2), and for f>=3 a_2 with D_2/D_1 not in F_p."""
    p, f = ring.p, ring.f
    assert f >= 2
    t = [0, 1] + [0] * (f - 2)
    a1 = t
    d1 = ring.u_sub(ring.sigma_u(a1, 1, p), a1, p)
    assert any(d1)
    # Non-prime scalar lam outside F_p (for B-pivot repetition): t itself
    lam_B = t
    assert ring.sigma_u(lam_B, 1, p) != lam_B
    if f == 2:
        return a1, d1, lam_B, None
    # For f >= 3, find a2 in {t^2, t^3, ...} so D2 = sigma(a2) - a2 is F_p-independent of D1
    # Equivalently ratio D2/D1 is not in F_p, i.e. sigma(D2/D1) != D2/D1.
    d1_inv = ring.k_inv(d1)
    a2 = ring.u_mul(t, t, p)
    d2 = ring.u_sub(ring.sigma_u(a2, 1, p), a2, p)
    ratio = ring.u_mul(d2, d1_inv, p)
    if not any(d2) or ring.sigma_u(ratio, 1, p) == ratio:
        # Fallback search over basis monomials t^m
        for deg in range(2, f):
            cand = [int(i == deg) for i in range(f)]
            d_cand = ring.u_sub(ring.sigma_u(cand, 1, p), cand, p)
            if any(d_cand):
                rat = ring.u_mul(d_cand, d1_inv, p)
                if ring.sigma_u(rat, 1, p) != rat:
                    a2 = cand
                    break
        else:
            raise AssertionError("failed to find independent trace-zero pair for f >= 3")
    return a1, d1, lam_B, a2


def build_witness(ring, r, c):
    """Construct an explicit chart Y (c x r) attaining (delta_1, delta_2) = (f*u, f*v)."""
    e, f, dim = ring.e, ring.f, ring.dim
    Y = [[[0] * dim for _ in range(r)] for _ in range(c)]
    if r == 0 or c == 0:
        return Y

    def set_layer(row, col, layer, u_vec):
        off = layer * f
        for i in range(f):
            Y[row][col][off + i] = u_vec[i]

    one = ring.u_one()
    b_rows = [(layer, row) for layer in range(1, e) for row in range(c)]
    b = len(b_rows)  # (e - 1) * c

    if f == 1:
        for col in range(min(r, b)):
            layer, row = b_rows[col]
            set_layer(row, col, layer, one)
        return Y

    a1, _, lam_B, a2 = find_frobenius_params(ring)
    N = e * c

    if r <= N:
        # Place identity pivots in B on first min(r, b) columns
        for col in range(min(r, b)):
            layer, row = b_rows[col]
            set_layer(row, col, layer, one)
        if r <= b:
            # Put min(r, c) D-pivots on columns 0 .. min(r, c) - 1
            for row in range(min(r, c)):
                set_layer(row, row, 0, a1)
        else:
            # b < r <= N: put missing r - b D-pivots on cols b .. r-1,
            # and remaining c - (r - b) = N - r D-pivots on cols 0 .. N-r-1
            missing = r - b
            for j in range(missing):
                set_layer(j, b + j, 0, a1)
            for j in range(c - missing):
                set_layer(missing + j, j, 0, a1)
        return Y

    # r > N: first N columns = full pivots (b for B, then c for D)
    for col, (layer, row) in enumerate(b_rows):
        set_layer(row, col, layer, one)
    for row in range(c):
        set_layer(row, b + row, 0, a1)

    extra_cap = b if f == 2 else N
    extra = min(r - N, extra_cap)
    for m in range(extra):
        col = N + m
        if m < b:
            layer, row = b_rows[m]
            set_layer(row, col, layer, lam_B)
        else:
            row = m - b
            set_layer(row, col, 0, a2)
    return Y


# ---------------------------------------------------------------------------
# Concrete engineered witnesses (u_0-dependence & trade-off)
# ---------------------------------------------------------------------------


def make_u0_witness_p2_f3():
    """Minimal u_0-dependence witness at (p,e,f,r,c) = (2,2,3,3,1)."""
    poly_u = [1, 1, 0, 1]  # t^3 + t + 1 irreducible mod 2
    base = EisensteinRing(2, poly_u, 2, [[1, 0, 0], [0, 0, 0]], prec=3)
    # z = (1, t, t^2), sigma(z) = (1, t^2, t+t^2).
    # B1_raw = [t, t^2, 1+t+t^2] satisfies B1.z = B1.sigma(z) = 0 mod 2,
    # sigma^2(B1).sigma(z) = t + t^2 = sigma(t) - t mod 2!
    z = [[1, 0, 0], [0, 1, 0], [0, 0, 1]]
    sz = [base.sigma_u(v, 1, 4) for v in z]
    B1_raw = [[0, 1, 0], [0, 0, 1], [1, 1, 1]]
    dot = [0, 0, 0]
    for b_v, s_v in zip(B1_raw, sz):
        dot = base.u_add(dot, base.u_mul(b_v, s_v, 4), 4)
    B1 = [base.u_sub(B1_raw[0], dot, 4), B1_raw[1], B1_raw[2]]
    A = [[0, 2, 0], [0, 0, 0], [0, 0, 0]]  # 2 * [t, 0, 0]
    Y = [[A[j] + B1[j] for j in range(3)]]
    return poly_u, Y


def make_u0_witness_p3_f3():
    """Odd-prime sign witness at (p,e,f,r,c) = (3,3,3,3,1)."""
    poly_u = [1, 2, 0, 1]  # t^3 - t + 1 irreducible mod 3
    base = EisensteinRing(3, poly_u, 3, [[2, 0, 0], [0, 0, 0], [0, 0, 0]], prec=3)
    z = [[1, 0, 0], [0, 1, 0], [0, 0, 1]]
    sz = [base.sigma_u(v, 1, 3) for v in z]
    B1_sol = k_nullspace(base, [z, sz], 3)[0]
    carry_val = [0, 0, 0]
    for b_v, s_v in zip(B1_sol, sz):
        carry_val = base.u_add(carry_val, base.u_mul(base.sigma_u(b_v, 2, 3), s_v, 3), 3)
    assert any(carry_val)

    # Scale B1 by u_scale in F_27^* so Tr(sigma^2(u_scale)*carry_val) = 0
    u_scale = None
    target_D1 = None
    for a0 in range(3):
        for a1 in range(3):
            for a2 in range(3):
                cand = [a0, a1, a2]
                if not any(cand):
                    continue
                prod = base.u_mul(base.sigma_u(cand, 2, 3), carry_val, 3)
                if not any(base.trace_k(prod)):
                    u_scale = cand
                    target_D1 = prod
                    break
            if u_scale is not None:
                break
        if u_scale is not None:
            break
    assert u_scale is not None

    a_elem = None
    for a0 in range(3):
        for a1 in range(3):
            for a2 in range(3):
                cand = [a0, a1, a2]
                if base.u_sub(base.sigma_u(cand, 1, 3), cand, 3) == target_D1:
                    a_elem = cand
                    break
            if a_elem is not None:
                break
        if a_elem is not None:
            break
    assert a_elem is not None

    sz9 = [base.sigma_u(v, 1, 9) for v in z]
    B1_scaled = [base.u_mul(u_scale, b_v, 9) for b_v in B1_sol]
    dot = [0, 0, 0]
    for b_v, s_v in zip(B1_scaled, sz9):
        dot = base.u_add(dot, base.u_mul(b_v, s_v, 9), 9)
    B1_scaled[0] = base.u_sub(B1_scaled[0], dot, 9)
    A = [[3 * v for v in a_elem], [0, 0, 0], [0, 0, 0]]
    B2 = [[0, 0, 0], [0, 0, 0], [0, 0, 0]]
    Y = [[A[j] + B1_scaled[j] + B2[j] for j in range(3)]]
    return poly_u, Y


def make_tradeoff_witness():
    """Weighted trade-off witness at (p,e,f,r,c)=(2,2,3,2,1): x=1<u=2, y=3>v=2, E2=12=max."""
    poly_u = [1, 1, 0, 1]
    ring = EisensteinRing(2, poly_u, 2, [[1, 0, 0], [0, 1, 0]], prec=3)
    a1, d1, _, a2 = find_frobenius_params(ring)
    d2 = ring.u_sub(ring.sigma_u(a2, 1, 2), a2, 2)
    # Set A = (a1, a2), B_1 = (d1, d2) so D == B_1 of rank 1, ker D = span((d2, d1)) not sigma-stable!
    Y = [[a1 + d1, a2 + d2]]
    return ring, Y


# ---------------------------------------------------------------------------
# Main verification driver
# ---------------------------------------------------------------------------


def main():
    counts = {
        "hq1_ring_checks": 0,
        "engine_cross_checks": 0,
        "nonbinomial_invariance_checks": 0,
        "u0_dependence_checks": 0,
        "vanishing_threshold_checks": 0,
        "asymmetry_pair_checks": 0,
        "regime_witness_checks": 0,
        "wide_attainment_checks": 0,
        "tradeoff_checks": 0,
        "negative_controls_caught": 0,
    }

    # Irreducible polynomials defining U = Z_p[t]/(P_U(t)) for f = 1, 2, 3, 4
    poly_map = {
        (2, 1): [0, 1],
        (2, 2): [1, 1, 1],
        (2, 3): [1, 1, 0, 1],
        (2, 4): [1, 1, 1, 1, 1],
        (3, 1): [0, 1],
        (3, 2): [1, 0, 1],
        (3, 3): [1, 2, 0, 1],
        (5, 1): [0, 1],
        (5, 2): [1, 1, 1],
        (5, 3): [2, 3, 0, 1],  # t^3 + 3t + 2 irreducible mod 5
    }

    # --- Suite 1: Direct HQ1 W_2(C) index & gamma_2(pi^b) carry checks ---
    suite1_specs = [
        (2, 2, 1, [[1], [0]]),
        (2, 2, 1, [[1], [1]]),
        (2, 2, 2, [[0, 1], [1, 1]]),
        (2, 2, 3, [[0, 1, 0], [1, 0, 1]]),
        (3, 2, 1, [[2], [1]]),
        (3, 3, 1, [[1], [2], [1]]),
        (3, 2, 2, [[1, 1], [0, 2]]),
        (3, 3, 2, [[1, 2], [2, 1], [1, 0]]),
        (3, 3, 3, [[2, 0, 0], [0, 1, 0], [1, 0, 1]]),
        (5, 2, 1, [[2], [3]]),
        (5, 5, 1, [[3], [1], [4], [0], [2]]),
    ]
    for p, e, f, g_coeffs in suite1_specs:
        ring = EisensteinRing(p, poly_map[(p, f)], e, g_coeffs, prec=3)
        assert verify_hq1_ring_structure(ring)
        counts["hq1_ring_checks"] += 1

    # --- Suite 2: Engine 1 (direct W_2(C)^n) vs Engine 2 (HQ1 elimination) ---
    # + intermediate Eisenstein coefficient invariance
    rng = Random(20261213)
    cross_configs = [
        (2, 2, 1, 1, 1), (2, 2, 1, 2, 1), (2, 2, 1, 1, 2),
        (2, 2, 2, 1, 1), (2, 2, 2, 2, 1), (2, 2, 2, 3, 1), (2, 2, 2, 1, 2),
        (2, 2, 3, 1, 1), (2, 2, 3, 2, 1), (2, 2, 3, 3, 1), (2, 2, 3, 4, 1),
        (2, 2, 4, 2, 1), (2, 2, 4, 3, 1),
        (3, 2, 1, 1, 1), (3, 2, 1, 2, 1), (3, 3, 1, 2, 1), (3, 3, 1, 1, 2),
        (3, 2, 2, 2, 1), (3, 3, 2, 2, 1), (3, 3, 2, 3, 1),
        (3, 2, 3, 2, 1), (3, 3, 3, 2, 1),
        (5, 2, 1, 2, 1),
    ]
    for p, e, f, r, c in cross_configs:
        poly_u = poly_map[(p, f)]
        for trial in range(3):
            g_base = [[rng.randrange(p * p) for _ in range(f)] for _ in range(e)]
            while not any(x % p for x in g_base[0]):
                g_base[0] = [rng.randrange(p * p) for _ in range(f)]
            ring = EisensteinRing(p, poly_u, e, g_base, prec=3)
            # Include both random charts and charts with p-divisible A (forces larger H)
            Y = [
                [
                    [
                        rng.randrange(p * p) * (p if trial == 2 and idx < f else 1)
                        for idx in range(e * f)
                    ]
                    for _ in range(r)
                ]
                for _ in range(c)
            ]
            res2 = hq1_elimination(ring, Y)
            E1_d = direct_ghost_E(ring, Y, 1)
            E2_d = direct_ghost_E(ring, Y, 2)
            assert E1_d == res2["E1"] and E2_d == res2["E2"], (p, e, f, r, c, trial, E1_d, E2_d, res2)
            counts["engine_cross_checks"] += 1

            # Perturb ALL intermediate coefficients g_1..g_{e-1} and p-adic lift of g_0 (same u_0 mod p)
            g_alt = [
                [(g_base[0][j] + p * rng.randrange(p)) % (p * p) for j in range(f)]
            ] + [[rng.randrange(p * p) for _ in range(f)] for _ in range(1, e)]
            ring_alt = EisensteinRing(p, poly_u, e, g_alt, prec=3)
            res2_alt = hq1_elimination(ring_alt, Y)
            E1_alt = direct_ghost_E(ring_alt, Y, 1)
            E2_alt = direct_ghost_E(ring_alt, Y, 2)
            assert (E1_alt, E2_alt) == (E1_d, E2_d) == (res2_alt["E1"], res2_alt["E2"])
            counts["nonbinomial_invariance_checks"] += 1

    # --- Suite 3: e=p carry & u_0-dependence witnesses + vanishing threshold ---
    poly23, Y_u0_2 = make_u0_witness_p2_f3()
    u0_2_cases = [
        ([1, 0, 0], [0, 0, 0], 3, 9),
        ([1, 0, 0], [1, 0, 0], 3, 9),
        ([1, 0, 0], [0, 1, 0], 3, 9),
        ([1, 0, 0], [1, 1, 1], 3, 9),
        ([0, 1, 0], [0, 0, 0], 3, 12),
        ([0, 1, 0], [1, 1, 0], 3, 12),
        ([0, 0, 1], [1, 0, 1], 3, 12),
    ]
    for g0, g1, exp_E1, exp_E2 in u0_2_cases:
        ring = EisensteinRing(2, poly23, 2, [g0, g1], prec=3)
        res = hq1_elimination(ring, Y_u0_2)
        E1_d = direct_ghost_E(ring, Y_u0_2, 1)
        E2_d = direct_ghost_E(ring, Y_u0_2, 2)
        assert (E1_d, E2_d) == (res["E1"], res["E2"]) == (exp_E1, exp_E2)
        counts["u0_dependence_checks"] += 1

    poly33, Y_u0_3 = make_u0_witness_p3_f3()
    u0_3_cases = [
        ([2, 0, 0], [0, 0, 0], [0, 0, 0], 3, 12),  # u_0 = +1 (cancels)
        ([2, 0, 0], [0, 1, 0], [1, 0, 1], 3, 12),  # u_0 = +1, non-binomial
        ([1, 0, 0], [0, 0, 0], [0, 0, 0], 3, 15),  # u_0 = -1 (does not cancel)
        ([1, 0, 0], [1, 2, 0], [0, 1, 0], 3, 15),  # u_0 = -1, non-binomial
        ([0, 1, 0], [2, 1, 1], [1, 1, 2], 3, 15),  # u_0 = -t, non-binomial
    ]
    for g0, g1, g2, exp_E1, exp_E2 in u0_3_cases:
        ring = EisensteinRing(3, poly33, 3, [g0, g1, g2], prec=3)
        res = hq1_elimination(ring, Y_u0_3)
        E1_d = direct_ghost_E(ring, Y_u0_3, 1)
        E2_d = direct_ghost_E(ring, Y_u0_3, 2)
        assert (E1_d, E2_d) == (res["E1"], res["E2"]) == (exp_E1, exp_E2)
        counts["u0_dependence_checks"] += 1

    # Vanishing threshold checks: full Eisenstein invariance (even varying u_0!) when f<=2 or r<=2 or e<p
    threshold_cases = [
        (2, 2, 1, 3, 1),  # f = 1, e = p, r = 3
        (2, 2, 2, 3, 1),  # f = 2, e = p, r = 3
        (2, 2, 3, 2, 1),  # f = 3, e = p, r = 2
        (3, 2, 3, 3, 1),  # f = 3, e < p, r = 3
    ]
    for p, e, f, r, c in threshold_cases:
        poly_u = poly_map[(p, f)]
        # Engineer Y with A = p*A1 so H is large (contains ker B)
        Y = [
            [
                [
                    (p * rng.randrange(p) if idx < f else rng.randrange(p * p))
                    for idx in range(e * f)
                ]
                for _ in range(r)
            ]
            for _ in range(c)
        ]
        # Compare two different u_0 residues and different intermediate terms
        g_a = [[1] + [0] * (f - 1)] + [[0] * f for _ in range(1, e)]
        g_b_0 = ([2] if f == 1 and p > 2 else ([1] if f == 1 else [0, 1] + [0] * (f - 2)))
        g_b = [g_b_0] + [[1] + [0] * (f - 1) for _ in range(1, e)]
        ra = EisensteinRing(p, poly_u, e, g_a, prec=3)
        rb = EisensteinRing(p, poly_u, e, g_b, prec=3)
        ea = (direct_ghost_E(ra, Y, 1), direct_ghost_E(ra, Y, 2))
        eb = (direct_ghost_E(rb, Y, 1), direct_ghost_E(rb, Y, 2))
        assert ea == eb
        assert (hq1_elimination(ra, Y)["E1"], hq1_elimination(ra, Y)["E2"]) == ea
        assert (hq1_elimination(rb, Y)["E1"], hq1_elimination(rb, Y)["E2"]) == eb
        counts["vanishing_threshold_checks"] += 1

    # --- Suite 4: Rank-asymmetric pairs, 4 regimes, wide attainment, trade-off ---
    asym_pairs = [
        (3, 3, 1, [[1], [2], [1]], 2, 1, 6, 3),
        (2, 2, 2, [[1, 1], [0, 1]], 2, 1, 8, 6),
        (2, 2, 2, [[1, 1], [0, 1]], 3, 1, 10, 6),
        (2, 2, 3, [[0, 1, 0], [1, 1, 0]], 4, 1, 18, 9),
    ]
    for p, e, f, g_c, r_hi, c_lo, exp_hi, exp_lo in asym_pairs:
        ring = EisensteinRing(p, poly_map[(p, f)], e, g_c, prec=3)
        Y_hi = build_witness(ring, r_hi, c_lo)
        Y_lo = build_witness(ring, c_lo, r_hi)
        res_hi = hq1_elimination(ring, Y_hi)
        res_lo = hq1_elimination(ring, Y_lo)
        assert res_hi["E2"] == exp_hi and res_lo["E2"] == exp_lo
        assert res_hi["E2"] > res_lo["E2"]
        # Direct Engine-1 confirmation on both (r_hi, c_lo) and (c_lo, r_hi) when compact
        assert direct_ghost_E(ring, Y_hi, 2) == exp_hi
        if c_lo * r_hi * e * f * p * p <= 160:
            assert direct_ghost_E(ring, Y_lo, 2) == exp_lo
        counts["asymmetry_pair_checks"] += 1

    # Explicit 4-regime witnesses at (p,e,f) = (3,3,2), non-binomial pi^3 + 3(1+t + (2+t)pi + t*pi^2) = 0
    ring_4reg = EisensteinRing(3, poly_map[(3, 2)], 3, [[1, 1], [2, 1], [0, 1]], prec=3)
    regimes = [
        ("tall", 1, 1, 1, 2, 1, 0),           # r=1 <= c=1: rank D=1, rank B=1, x=1, y=2, q2=0
        ("intermediate", 2, 1, 2, 3, 1, 0),   # c=1 < r=2 <= b=2: rank D=1 < rank B=2, x=2, y=3, q2=0
        ("near_full", 3, 1, 3, 3, 1, 0),      # b=2 < r=3 <= N=3: rank D=1, rank B=2, x=3, y=3, q2=0
        ("over_wide_f2", 5, 1, 3, 5, 1, 2),   # r=5 > N=3, f=2: t=b=2, q2=2, y=5
        ("over_wide_cap", 6, 1, 3, 5, 1, 2),  # r=6 > N+t=5, f=2: q2 capped at t=2
    ]
    for _, r, c, exp_x, exp_y, exp_d, exp_q2 in regimes:
        Y = build_witness(ring_4reg, r, c)
        res = hq1_elimination(ring_4reg, Y)
        u, v = square_bound(3, 2, r, c)
        assert (res["x"], res["y"], res["d"], res["q2"]) == (exp_x, exp_y, exp_d, exp_q2)
        assert (u, v) == (exp_x, exp_y)
        if r <= 3:
            assert direct_ghost_E(ring_4reg, Y, 2) == res["E2"]
        counts["regime_witness_checks"] += 1

    # Also verify f=3 over-wide repeating D-pivots at (p,e,f)=(2,2,3), r=4, c=1 (q2=2=N, y=4)
    ring_f3 = EisensteinRing(2, poly_map[(2, 3)], 2, [[0, 1, 0], [1, 1, 1]], prec=3)
    Y_f3_ow = build_witness(ring_f3, 4, 1)
    res_f3_ow = hq1_elimination(ring_f3, Y_f3_ow)
    assert (res_f3_ow["x"], res_f3_ow["y"], res_f3_ow["q2"], res_f3_ow["E2"]) == (2, 4, 2, 18)
    assert direct_ghost_E(ring_f3, Y_f3_ow, 2) == 18
    counts["regime_witness_checks"] += 1

    # Wide-grid witness attainment via Engine 2 across p in {2,3,5}, 2 <= e <= p, f in {1,2,3}
    for p in (2, 3, 5):
        for e in range(2, p + 1):
            for f in (1, 2, 3):
                poly_u = poly_map[(p, f)]
                # Non-binomial Eisenstein polynomial with nontrivial g_0 and intermediate terms
                g_c = [[(1 if i == 0 else (i % p)) for _ in range(f)] for i in range(e)]
                if f >= 2:
                    g_c[0][1] = 1
                ring = EisensteinRing(p, poly_u, e, g_c, prec=3)
                for c in (1, 2):
                    r_vals = sorted({0, 1, c, (e - 1) * c, e * c, e * c + 1, 2 * e * c})
                    for r in r_vals:
                        u, v = square_bound(e, f, r, c)
                        Y = build_witness(ring, r, c)
                        res = hq1_elimination(ring, Y)
                        assert (res["x"], res["y"]) == (u, v), (p, e, f, r, c, res, u, v)
                        assert res["E2"] == f * ((p - 1) * u + v)
                        counts["wide_attainment_checks"] += 1

    # Trade-off witness: delta_2 > f*v while E_2 == max E_2
    ring_to, Y_to = make_tradeoff_witness()
    res_to = hq1_elimination(ring_to, Y_to)
    E1_to = direct_ghost_E(ring_to, Y_to, 1)
    E2_to = direct_ghost_E(ring_to, Y_to, 2)
    u_to, v_to = square_bound(2, 3, 2, 1)
    assert (u_to, v_to) == (2, 2)
    assert (res_to["x"], res_to["y"], res_to["q2"], res_to["dim_J2"]) == (1, 3, 1, 2)
    assert (E1_to, E2_to) == (res_to["E1"], res_to["E2"]) == (3, 12)
    assert res_to["delta2"] == 9 > 3 * v_to and E2_to == 3 * ((2 - 1) * u_to + v_to)
    counts["tradeoff_checks"] += 1

    # --- Suite 5: Six substantive mutated failing negative controls ---
    # CRITICAL discipline: ALL setup/precondition asserts strictly OUTSIDE try:,
    # ONLY the single mutated mathematical assertion INSIDE try:.

    # NC1: Dropping the e=p carry term in Theta fails on (2,2,3,3,1) with u_0 = 1 (cancelling carry)
    ring_nc1 = EisensteinRing(2, poly23, 2, [[1, 0, 0], [1, 1, 0]], prec=3)
    E2_nc1_direct = direct_ghost_E(ring_nc1, Y_u0_2, 2)
    E2_nc1_true = hq1_elimination(ring_nc1, Y_u0_2, carry_sign=-1)["E2"]
    E2_nc1_mut = hq1_elimination(ring_nc1, Y_u0_2, carry_sign=0)["E2"]
    assert E2_nc1_direct == 9 and E2_nc1_true == 9 and E2_nc1_mut == 12
    nc1_caught = False
    try:
        assert E2_nc1_mut == E2_nc1_direct
    except AssertionError:
        nc1_caught = True
    assert nc1_caught
    counts["negative_controls_caught"] += 1

    # NC2: Flipping the e=p carry sign (+ instead of -) fails at odd prime (3,3,3,3,1) with u_0 = +1
    ring_nc2 = EisensteinRing(3, poly33, 3, [[2, 0, 0], [0, 1, 0], [1, 0, 1]], prec=3)
    E2_nc2_direct = direct_ghost_E(ring_nc2, Y_u0_3, 2)
    E2_nc2_true = hq1_elimination(ring_nc2, Y_u0_3, carry_sign=-1)["E2"]
    E2_nc2_mut = hq1_elimination(ring_nc2, Y_u0_3, carry_sign=+1)["E2"]
    assert E2_nc2_direct == 12 and E2_nc2_true == 12 and E2_nc2_mut == 15
    nc2_caught = False
    try:
        assert E2_nc2_mut == E2_nc2_direct
    except AssertionError:
        nc2_caught = True
    assert nc2_caught
    counts["negative_controls_caught"] += 1

    # NC3: Claiming rank-corank symmetry max E_2(r,c) == max E_2(c,r) fails at (2,2,2), (3,1) vs (1,3)
    ring_nc3 = EisensteinRing(2, poly_map[(2, 2)], 2, [[1, 1], [0, 1]], prec=3)
    Y_nc3_31 = build_witness(ring_nc3, 3, 1)
    E2_nc3_31 = direct_ghost_E(ring_nc3, Y_nc3_31, 2)
    u_13, v_13 = square_bound(2, 2, 1, 3)
    max_E2_13 = 2 * ((2 - 1) * u_13 + v_13)
    assert E2_nc3_31 == 10 and max_E2_13 == 6
    nc3_caught = False
    try:
        assert E2_nc3_31 <= max_E2_13
    except AssertionError:
        nc3_caught = True
    assert nc3_caught
    counts["negative_controls_caught"] += 1

    # NC4: Claiming unweighted delta_2 <= f*v fails on the (2,2,3,2,1) trade-off witness
    d2_nc4 = E2_to - (2 - 1) * E1_to
    cap_nc4 = 3 * v_to
    assert d2_nc4 == 9 and cap_nc4 == 6 and E2_to == 12
    nc4_caught = False
    try:
        assert d2_nc4 <= cap_nc4
    except AssertionError:
        nc4_caught = True
    assert nc4_caught
    counts["negative_controls_caught"] += 1

    # NC5: Claiming naive degree-two cap delta_2 <= f*e*c fails on non-binomial (2,2,2,3,1)
    E1_nc5 = direct_ghost_E(ring_nc3, Y_nc3_31, 1)
    d2_nc5 = E2_nc3_31 - (2 - 1) * E1_nc5
    naive_cap_nc5 = 2 * 2 * 1  # f * e * c = 4
    assert E1_nc5 == 4 and d2_nc5 == 6 and naive_cap_nc5 == 4
    nc5_caught = False
    try:
        assert d2_nc5 <= naive_cap_nc5
    except AssertionError:
        nc5_caught = True
    assert nc5_caught
    counts["negative_controls_caught"] += 1

    # NC6: Applying Square.md's 2<=e<=p max E_2 formula at e = p + 1 (p=2, e=3, f=2, r=1, c=1) fails
    ring_nc6 = EisensteinRing(2, poly_map[(2, 2)], 3, [[1, 0], [1, 0], [0, 0]], prec=3)
    # Y = [zeta_3] (1x1 chart): (F(Y) - Y) = zeta_3^2 - zeta_3 acts on k + pi^2*k (since F(pi)=pi^2 != 0),
    # giving E_1 = delta_1 = 4 > 2 = f*u and E_2 = 8 > 6 = f*((p-1)*u + v).
    Y_nc6 = [[[0, 1, 0, 0, 0, 0]]]
    E1_nc6 = direct_ghost_E(ring_nc6, Y_nc6, 1)
    E2_nc6 = direct_ghost_E(ring_nc6, Y_nc6, 2)
    u_nc6, v_nc6 = square_bound(3, 2, 1, 1)
    max_E2_nc6 = 2 * ((2 - 1) * u_nc6 + v_nc6)
    assert E1_nc6 == 4 and E2_nc6 == 8 and (u_nc6, v_nc6) == (1, 2) and max_E2_nc6 == 6
    nc6_caught = False
    try:
        assert E2_nc6 <= max_E2_nc6
    except AssertionError:
        nc6_caught = True
    assert nc6_caught
    counts["negative_controls_caught"] += 1

    total_checks = sum(counts.values())


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    main()
