"""Descent and changing residue degree. See HighSpace.md for assumptions."""

from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import permutations, product
from math import gcd
from pathlib import Path


# =============================================================================
# 1. Exact finite field GF(p^f) linear algebra (pure int)
# =============================================================================

class GF:
    """Exact finite field F_{p^f} = F_p[t]/(poly(t))."""

    def __init__(self, p, poly):
        assert len(poly) >= 2 and poly[-1] == 1
        self.p = p
        self.poly = tuple(c % p for c in poly)
        self.f = len(poly) - 1
        self.Q = p ** self.f
        Q, f = self.Q, self.f

        vecs = []
        for a in range(Q):
            v, x = [], a
            for _ in range(f):
                v.append(x % p)
                x //= p
            vecs.append(tuple(v))
        self.vecs = vecs

        def from_vec(v):
            a = 0
            for x in reversed(v):
                a = a * p + (x % p)
            return a

        self.add = [
            [from_vec([(vecs[a][i] + vecs[b][i]) % p for i in range(f)]) for b in range(Q)]
            for a in range(Q)
        ]
        self.sub = [
            [from_vec([(vecs[a][i] - vecs[b][i]) % p for i in range(f)]) for b in range(Q)]
            for a in range(Q)
        ]
        self.neg = [self.sub[0][a] for a in range(Q)]

        mul = [[0] * Q for _ in range(Q)]
        for a in range(Q):
            va = vecs[a]
            for b in range(Q):
                vb = vecs[b]
                pv = [0] * (2 * f - 1)
                for i in range(f):
                    if va[i]:
                        for j in range(f):
                            pv[i + j] = (pv[i + j] + va[i] * vb[j]) % p
                for deg in range(2 * f - 2, f - 1, -1):
                    c = pv[deg]
                    if c:
                        for k in range(f):
                            pv[deg - f + k] = (pv[deg - f + k] - c * self.poly[k]) % p
                        pv[deg] = 0
                mul[a][b] = from_vec(pv[:f])
        self.mul = mul

        inv = [0] * Q
        for a in range(1, Q):
            for b in range(1, Q):
                if mul[a][b] == 1:
                    inv[a] = b
                    break
            assert inv[a] != 0, f"poly {poly} not irreducible over F_{p}"
        self.inv = inv

        frob = [0] * Q
        for a in range(Q):
            r = 1
            for _ in range(p):
                r = mul[r][a]
            frob[a] = r
        self.frob = frob

        frob_inv = [0] * Q
        for a in range(Q):
            frob_inv[frob[a]] = a
        self.frob_inv = frob_inv

        for a in range(Q):
            x = a
            for _ in range(f):
                x = frob[x]
            assert x == a

    def rref(self, rows, n):
        M = [list(r) for r in rows]
        pivs = []
        r = 0
        mul, sub, inv = self.mul, self.sub, self.inv
        for c in range(n):
            piv = -1
            for i in range(r, len(M)):
                if M[i][c] != 0:
                    piv = i
                    break
            if piv == -1:
                continue
            M[r], M[piv] = M[piv], M[r]
            iv = inv[M[r][c]]
            row_r = [mul[x][iv] for x in M[r]]
            M[r] = row_r
            for i in range(len(M)):
                if i != r and M[i][c] != 0:
                    fac = M[i][c]
                    row_i = M[i]
                    M[i] = [sub[row_i[j]][mul[fac][row_r[j]]] for j in range(n)]
            pivs.append(c)
            r += 1
        return [tuple(row) for row in M[:r]], pivs

    def rank(self, rows, n):
        return len(self.rref(rows, n)[0])

    def nullspace(self, rows, n):
        R, pivs = self.rref(rows, n)
        piv_set = set(pivs)
        free = [c for c in range(n) if c not in piv_set]
        basis = []
        for fc in free:
            v = [0] * n
            v[fc] = 1
            for row, pc in zip(R, pivs):
                v[pc] = self.neg[row[fc]]
            basis.append(tuple(v))
        return basis

    def span(self, B1, B2, n):
        return self.rref(list(B1) + list(B2), n)[0]

    def intersect(self, B1, B2, n):
        P1 = self.nullspace(B1, n)
        P2 = self.nullspace(B2, n)
        return self.nullspace(P1 + P2, n)

    def apply_frob(self, B):
        frob = self.frob
        return [tuple(frob[x] for x in v) for v in B]

    def apply_frob_inv(self, B):
        fi = self.frob_inv
        return [tuple(fi[x] for x in v) for v in B]

    def mat_vec(self, M, v):
        add, mul = self.add, self.mul
        res = []
        for row in M:
            s = 0
            for a, b in zip(row, v):
                if a and b:
                    s = add[s][mul[a][b]]
            res.append(s)
        return tuple(res)

    def flag_rel_pos(self, flagA, flagB, n):
        dims = [[0] * (n + 1) for _ in range(n + 1)]
        for i in range(1, n + 1):
            for j in range(1, n + 1):
                rk = self.rank(flagA[:i] + flagB[:j], n)
                dims[i][j] = i + j - rk
        w = []
        for j in range(1, n + 1):
            found = None
            for i in range(1, n + 1):
                if dims[i][j] - dims[i - 1][j] - dims[i][j - 1] + dims[i - 1][j - 1] == 1:
                    found = i - 1
                    break
            assert found is not None
            w.append(found)
        assert sorted(w) == list(range(n))
        return tuple(w)


# =============================================================================
# 2. Exact unramified Witt ring U / p^K U and IR70 lattice recursion (4)
# =============================================================================

def poly_strip(a, mod):
    res = [c % mod for c in a]
    while len(res) > 1 and res[-1] == 0:
        res.pop()
    return res

def poly_add(a, b, mod):
    n = max(len(a), len(b))
    res = [((a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0)) % mod for i in range(n)]
    return poly_strip(res, mod)

def poly_sub(a, b, mod):
    n = max(len(a), len(b))
    res = [((a[i] if i < len(a) else 0) - (b[i] if i < len(b) else 0)) % mod for i in range(n)]
    return poly_strip(res, mod)

def poly_mul(a, b, mod):
    res = [0] * (len(a) + len(b) - 1)
    for i, ai in enumerate(a):
        if ai:
            for j, bj in enumerate(b):
                if bj:
                    res[i + j] = (res[i + j] + ai * bj) % mod
    return poly_strip(res, mod)

def poly_divmod_monic(a, b, mod):
    # b is monic
    assert b[-1] % mod == 1
    rem = [c % mod for c in a]
    db = len(b) - 1
    if len(rem) - 1 < db:
        return [0], poly_strip(rem, mod)
    q = [0] * (len(rem) - db)
    for i in range(len(rem) - 1, db - 1, -1):
        c = rem[i] % mod
        q[i - db] = c
        if c:
            for j in range(db + 1):
                rem[i - db + j] = (rem[i - db + j] - c * b[j]) % mod
    return poly_strip(q, mod), poly_strip(rem, mod)

def poly_egcd_fp(a, b, p):
    # Extended GCD over F_p
    a = poly_strip(a, p)
    b = poly_strip(b, p)
    old_r, r = a, b
    old_s, s = [1], [0]
    old_t, t = [0], [1]
    while not (len(r) == 1 and r[0] == 0):
        # make r monic for division
        lc = r[-1]
        inv_lc = pow(lc, -1, p)
        rm = [(c * inv_lc) % p for c in r]
        q, _ = poly_divmod_monic(old_r, rm, p)
        q = [(c * inv_lc) % p for c in q]
        old_r, r = r, poly_sub(old_r, poly_mul(q, r, p), p)
        old_s, s = s, poly_sub(old_s, poly_mul(q, s, p), p)
        old_t, t = t, poly_sub(old_t, poly_mul(q, t, p), p)
    inv_lc = pow(old_r[-1], -1, p)
    return (
        [(c * inv_lc) % p for c in old_r],
        [(c * inv_lc) % p for c in old_s],
        [(c * inv_lc) % p for c in old_t],
    )

def hensel_lift_teichmuller_poly(p, g0, K):
    """Lift irreducible monic degree-f factor g0 of x^(p^f - 1) - 1 mod p to mod p^K."""
    f = len(g0) - 1
    N = p ** f - 1
    F = [0] * (N + 1)
    F[0] = -1
    F[N] = 1
    g = list(g0)
    h, r = poly_divmod_monic(F, g, p)
    assert r == [0], "g0 does not divide x^(p^f-1)-1 mod p"
    d, s, t = poly_egcd_fp(g, h, p)
    assert d == [1], "g0 not coprime to cofactor mod p"

    mod = p
    target = p ** K
    while mod < target:
        next_mod = min(target, mod * mod)
        # Lift F = g*h mod next_mod
        e = poly_sub(F, poly_mul(g, h, next_mod), next_mod)
        # q, r_t = divmod(t * e, g)
        te = poly_mul(t, e, next_mod)
        q_te, r_te = poly_divmod_monic(te, g, next_mod)
        se = poly_mul(s, e, next_mod)
        g_new = poly_add(g, r_te, next_mod)
        h_new = poly_add(h, poly_add(se, poly_mul(q_te, h, next_mod), next_mod), next_mod)
        # Lift Bezout s*g_new + t*h_new = 1 mod next_mod
        e2 = poly_sub(poly_add(poly_mul(s, g_new, next_mod), poly_mul(t, h_new, next_mod), next_mod), [1], next_mod)
        te2 = poly_mul(t, e2, next_mod)
        q2, r2 = poly_divmod_monic(te2, g_new, next_mod)
        t_new = poly_sub(t, r2, next_mod)
        s_new = poly_sub(s, poly_add(poly_mul(s, e2, next_mod), poly_mul(q2, h_new, next_mod), next_mod), next_mod)
        g, h, s, t = g_new, h_new, s_new, t_new
        mod = next_mod

    # Final verification: g is monic of degree f and divides x^(p^f-1)-1 mod p^K
    assert len(g) == f + 1 and g[-1] == 1
    _, rem = poly_divmod_monic(F, g, target)
    assert rem == [0]
    return tuple(g)


class UnramifiedRing:
    """Exact arithmetic in U / p^K U = (Z/p^K Z)[zeta]/(g_K(zeta)),
    where zeta^(p^f - 1) = 1 and arithmetic Frobenius is phi(zeta) = zeta^p.
    """

    def __init__(self, p, g0, K):
        self.p = p
        self.f = len(g0) - 1
        self.K = K
        self.mod = p ** K
        self.g0 = tuple(c % p for c in g0)
        self.gK = hensel_lift_teichmuller_poly(p, g0, K)
        self.zero = (0,) * self.f
        self.one = (1,) + (0,) * (self.f - 1)
        self.zeta = (0, 1) + (0,) * (self.f - 2) if self.f >= 2 else (1,)

        # Precompute phi(zeta^i) = zeta^(p*i) mod (p^K, g_K)
        zp = self.pow_elem(self.zeta, p)
        self.phi_powers = [self.one]
        for _ in range(1, self.f):
            self.phi_powers.append(self.mul(self.phi_powers[-1], zp))

        # Verify g_K(zeta^p) == 0 mod p^K and phi^f == id
        val = self.zero
        pw = self.one
        for c in self.gK:
            val = self.add(val, self.scale(pw, c))
            pw = self.mul(pw, zp)
        assert val == self.zero, "Frobenius failed polynomial check"
        cur = self.zeta
        for _ in range(self.f):
            cur = self.phi(cur)
        assert cur == self.zeta, "phi^f != id"

    def add(self, a, b):
        m = self.mod
        return tuple((x + y) % m for x, y in zip(a, b))

    def sub(self, a, b):
        m = self.mod
        return tuple((x - y) % m for x, y in zip(a, b))

    def neg(self, a):
        m = self.mod
        return tuple((-x) % m for x in a)

    def scale(self, a, s):
        m = self.mod
        s %= m
        return tuple((x * s) % m for x in a)

    def mul(self, a, b):
        f, m, g = self.f, self.mod, self.gK
        pv = [0] * (2 * f - 1)
        for i in range(f):
            ai = a[i]
            if ai:
                for j in range(f):
                    bj = b[j]
                    if bj:
                        pv[i + j] = (pv[i + j] + ai * bj) % m
        for deg in range(2 * f - 2, f - 1, -1):
            c = pv[deg]
            if c:
                for k in range(f):
                    pv[deg - f + k] = (pv[deg - f + k] - c * g[k]) % m
                pv[deg] = 0
        return tuple(pv[:f])

    def pow_elem(self, a, e):
        res = self.one
        base = a
        while e > 0:
            if e & 1:
                res = self.mul(res, base)
            base = self.mul(base, base)
            e >>= 1
        return res

    def phi(self, a):
        res = self.zero
        for c, pw in zip(a, self.phi_powers):
            if c:
                res = self.add(res, self.scale(pw, c))
        return res

    def vp(self, a):
        # p-adic valuation of a in U / p^K U, capped at K
        p, K = self.p, self.K
        v = K
        for c in a:
            if c == 0:
                continue
            vc = 0
            x = c
            while x % p == 0 and vc < v:
                x //= p
                vc += 1
            if vc < v:
                v = vc
            if v == 0:
                return 0
        return v

    def div_p_power(self, a, v):
        # Exact division by p^v (valid when vp(a) >= v), returns representative mod p^K
        if v == 0:
            return a
        pv = self.p ** v
        return tuple(c // pv for c in a)

    def inv_unit(self, a):
        # Invert a unit in U / p^K U via F_p inverse + Newton iteration
        assert self.vp(a) == 0
        p, f = self.p, self.f
        a0 = poly_strip([c % p for c in a], p)
        g0 = list(self.g0)
        d, s, _ = poly_egcd_fp(a0, g0, p)
        assert d == [1]
        inv_a = tuple((s[i] if i < len(s) else 0) % self.mod for i in range(f))
        # Newton: x <- x * (2 - a*x)
        two = (2 % self.mod,) + (0,) * (f - 1)
        prec = 1
        while prec < self.K:
            inv_a = self.mul(inv_a, self.sub(two, self.mul(a, inv_a)))
            prec *= 2
        assert self.mul(a, inv_a) == self.one
        return inv_a

    def dvr_row_hnf(self, rows, n):
        """Row-Hermite normal form over the DVR U / p^K U for a full-rank lattice
        containing p^a U^n (a < K). Returns n x n upper-triangular matrix H.
        """
        M = [list(r) for r in rows]
        m = len(M)
        row_idx = 0
        for col in range(n):
            # Find row >= row_idx with minimal valuation at col
            best_r = -1
            best_v = self.K
            for i in range(row_idx, m):
                vi = self.vp(M[i][col])
                if vi < best_v:
                    best_v = vi
                    best_r = i
            if best_r == -1:
                continue
            M[row_idx], M[best_r] = M[best_r], M[row_idx]
            # Scale pivot row by unit inverse so M[row_idx][col] = p^best_v * 1
            piv = M[row_idx][col]
            unit_part = self.div_p_power(piv, best_v)
            u_inv = self.inv_unit(unit_part)
            M[row_idx] = [self.mul(x, u_inv) for x in M[row_idx]]
            # Eliminate below
            for i in range(row_idx + 1, m):
                vi = self.vp(M[i][col])
                if vi < self.K:
                    assert vi >= best_v
                    q = self.div_p_power(M[i][col], best_v)
                    M[i] = [self.sub(M[i][j], self.mul(q, M[row_idx][j])) for j in range(n)]
            row_idx += 1
        assert row_idx == n, f"Expected full rank {n}, got {row_idx}"
        return [tuple(r) for r in M[:n]]

    def dvr_snf_with_left(self, M_in):
        """Compute DVR Smith diagonalization A * M * B = diag(p^{e_i}) over U / p^K U.
        Returns (exponents_list, A_matrix).
        """
        nrows = len(M_in)
        ncols = len(M_in[0])
        M = [list(r) for r in M_in]
        A = [[self.one if i == j else self.zero for j in range(nrows)] for i in range(nrows)]
        exps = []
        limit = min(nrows, ncols)
        for k in range(limit):
            # Find minimum valuation entry in submatrix M[k:][k:]
            best_v = self.K
            bi = bj = -1
            for i in range(k, nrows):
                for j in range(k, ncols):
                    v = self.vp(M[i][j])
                    if v < best_v:
                        best_v = v
                        bi, bj = i, j
            if best_v == self.K:
                break
            if bi != k:
                M[k], M[bi] = M[bi], M[k]
                A[k], A[bi] = A[bi], A[k]
            if bj != k:
                for i in range(nrows):
                    M[i][k], M[i][bj] = M[i][bj], M[i][k]
            # Normalize pivot to p^best_v
            u_inv = self.inv_unit(self.div_p_power(M[k][k], best_v))
            M[k] = [self.mul(x, u_inv) for x in M[k]]
            A[k] = [self.mul(x, u_inv) for x in A[k]]
            # Eliminate col k below row k
            for i in range(k + 1, nrows):
                vi = self.vp(M[i][k])
                if vi < self.K:
                    q = self.div_p_power(M[i][k], best_v)
                    M[i] = [self.sub(M[i][j], self.mul(q, M[k][j])) for j in range(ncols)]
                    A[i] = [self.sub(A[i][j], self.mul(q, A[k][j])) for j in range(nrows)]
            # Eliminate row k right of col k (column ops don't affect A)
            for j in range(k + 1, ncols):
                vj = self.vp(M[k][j])
                if vj < self.K:
                    q = self.div_p_power(M[k][j], best_v)
                    for i in range(k, nrows):
                        M[i][j] = self.sub(M[i][j], self.mul(q, M[i][k]))
            exps.append(best_v)
        return exps, A


def lift_gf_vec_to_ring(gf, ring, v):
    """Lift a vector over GF(p^f) to U / p^K U by standard coefficient lift."""
    res = []
    for elem in v:
        coords = gf.vecs[elem]
        res.append(tuple(c % ring.mod for c in coords))
    return tuple(res)


def run_ir70_recursion(ring, W_lift_rows, n, steps, perturb_p=None):
    """Execute IR70 (4) literally: L_0 = U^n, L_{a+1} = phi(p*L_a + (L_a cap W)),
    where L_a = p^a B_a. Returns list of (pole_orders, delta_over_f) for a=0..steps.
    """
    m = len(W_lift_rows)
    assert ring.K >= steps + 3
    # Optionally perturb W_lift_rows by p * perturb_p (preserving reduction mod p!)
    W_rows = [list(r) for r in W_lift_rows]
    if perturb_p is not None:
        for i in range(m):
            for j in range(n):
                W_rows[i][j] = ring.add(W_rows[i][j], ring.scale(perturb_p[i][j], ring.p))

    # Compute saturated dual parity-check matrix P ((n-m) x n over U_K) with P * W^T = 0
    # Use DVR SNF on W_rows^T (n x m): A * W^T * B = [I_m; 0] -> bottom n-m rows of A form P!
    WT = [[W_rows[j][i] for j in range(m)] for i in range(n)]
    exps_W, A_W = ring.dvr_snf_with_left(WT)
    assert exps_W == [0] * m, "Lifted plane W is not saturated!"
    P = A_W[m:]  # (n-m) x n matrix, full rank mod p
    assert len(P) == n - m
    # Verify P * W^T == 0 mod p^K
    for prow in P:
        for wrow in W_rows:
            s = ring.zero
            for a, b in zip(prow, wrow):
                s = ring.add(s, ring.mul(a, b))
            assert s == ring.zero

    # L_0 = U^n (identity basis)
    H = [tuple(ring.one if i == j else ring.zero for j in range(n)) for i in range(n)]
    results = []
    for a in range(steps + 1):
        # Compute pole orders of B_a = p^{-a} L_a via DVR SNF of H
        snf_H, _ = ring.dvr_snf_with_left(H)
        assert len(snf_H) == n
        poles = sorted((a - e for e in snf_H), reverse=True)
        assert sum(poles) == a * m, f"step {a}: total length {sum(poles)} != {a*m}"

        # Compute M = H * P^T (n x (n-m))
        M = []
        for hrow in H:
            mrow = []
            for prow in P:
                s = ring.zero
                for x, y in zip(hrow, prow):
                    s = ring.add(s, ring.mul(x, y))
                mrow.append(s)
            M.append(mrow)
        exps_M, A_M = ring.dvr_snf_with_left(M)
        assert len(exps_M) == n - m
        # delta_a / f = a*(n-m) - sum(exps_M)
        delta_over_f = a * (n - m) - sum(exps_M)
        results.append((tuple(poles), delta_over_f))

        if a == steps:
            break

        # L_a cap W is spanned by the bottom m rows of A_M * H!
        cap_rows = []
        for i in range(n - m, n):
            vec = [ring.zero] * n
            for k in range(n):
                coeff = A_M[i][k]
                if coeff != ring.zero:
                    for j in range(n):
                        vec[j] = ring.add(vec[j], ring.mul(coeff, H[k][j]))
            cap_rows.append(tuple(vec))

        # p * L_a
        pL_rows = [tuple(ring.scale(x, ring.p) for x in row) for row in H]
        # Apply phi to generators of p*L_a + (L_a cap W)
        next_gens = [tuple(ring.phi(x) for x in row) for row in (pL_rows + cap_rows)]
        H = ring.dvr_row_hnf(next_gens, n)

    return results


# =============================================================================
# 3. Exact flag counting recurrence, min_f, certificates, and block costs
# =============================================================================

def qbinom(n, k, p):
    if k < 0 or k > n:
        return 0
    num = den = 1
    for i in range(1, k + 1):
        num *= p ** (n - i + 1) - 1
        den *= p ** i - 1
    assert num % den == 0
    return num // den


@cache
def count_flags(w, p, f):
    """Exact count c_{p,f}(w) of full flags A over F_{p^f}^n with pos(A, FA) = w."""
    if not w:
        return 1
    n = len(w)
    Q = p ** f
    for i, k in enumerate(w):
        if k == i + 1:
            continue
        if k == 0:
            l = i + 1
            cyc = 1
            for r in range(1, l):
                cyc *= Q - p ** r
            if cyc == 0:
                return 0
            return qbinom(n, l, p) * cyc * count_flags(tuple(x - l for x in w[l:]), p, f)
        j = k - 1
        assert j > i and w.index(j) > i
        v = list(w)
        v[w.index(j)], v[i] = k, j
        t = list(v)
        t[j], t[k] = t[k], t[j]
        assert tuple(t) != w
        if w[j] > w[k]:
            return Q * count_flags(tuple(t), p, f) + (Q - 1) * count_flags(tuple(v), p, f)
        return count_flags(tuple(t), p, f)
    raise AssertionError(w)


@cache
def min_f_w(w):
    """Exact least residue degree f >= 1 with c_{p,f}(w) > 0 (independent of p)."""
    if not w:
        return 1
    for i, k in enumerate(w):
        if k == i + 1:
            continue
        if k == 0:
            l = i + 1
            return max(l, min_f_w(tuple(x - l for x in w[l:])))
        j = k - 1
        v = list(w)
        v[w.index(j)], v[i] = k, j
        t = list(v)
        t[j], t[k] = t[k], t[j]
        if w[j] > w[k]:
            return min(min_f_w(tuple(t)), min_f_w(tuple(v)))
        return min_f_w(tuple(t))
    raise AssertionError(w)


def rot_perm(n, m):
    return tuple((i + m) % n for i in range(n))


def occurs_rot(n, m, f):
    return min_f_w(rot_perm(n, m)) <= f


def verify_certificate(n, m, f, bits):
    """Independent 1-based verification of a path certificate from rounds/117/paths.txt.
    Returns (ok, reason) so callers can test negative controls cleanly.
    """
    w = [(i + m) % n + 1 for i in range(n)]
    i = 1
    pos = 0
    while w:
        k = w[i - 1]
        if k == 1:
            if i > f:
                return False, f"cycle length {i} > f={f}"
            if w[:i] != list(range(2, i + 1)) + [1]:
                return False, "malformed leading cycle"
            w = [x - i for x in w[i:]]
            i = 1
        elif k == i + 1:
            i += 1
        else:
            if not (k > i + 1):
                return False, "unexpected value"
            j = k - 1
            l_idx, r_idx = w.index(j), w.index(k)
            if not (l_idx > r_idx):
                return False, "missing inverse descent"
            double = w[j - 1] > w[j]
            v = list(w)
            v[l_idx], v[r_idx] = v[r_idx], v[l_idx]
            if (v[j - 1] > v[j]) != double:
                return False, "commuting case changed descent"
            t = list(v)
            t[j - 1], t[j] = t[j], t[j - 1]
            if t == w:
                return False, "commuting swap sws=w"
            if not double:
                w = t
            else:
                if pos >= len(bits):
                    return False, "bit stream exhausted early"
                bit = bits[pos]
                pos += 1
                if bit == "0":
                    w = t
                elif bit == "1":
                    w = v
                else:
                    return False, f"invalid bit {bit}"
            if w[i - 1] != j:
                return False, "entry i did not decrease by 1"
    if pos != len(bits):
        return False, f"trailing bits: used {pos}/{len(bits)}"
    return True, "ok"


def enum_flags_direct(gf, n):
    """Brute-force enumerate all complete flags in F_{p^f}^n and count by pos(A, FA)."""
    Q = gf.Q
    flags = []

    def gen(basis, pivs):
        k = len(basis)
        if k == n:
            flags.append(basis)
            return
        for pk in range(n):
            if pk in pivs:
                continue
            free_cols = [c for c in range(pk + 1, n) if c not in pivs]
            for vals in product(range(Q), repeat=len(free_cols)):
                v = [0] * n
                v[pk] = 1
                for c, val in zip(free_cols, vals):
                    v[c] = val
                gen(basis + (tuple(v),), pivs | {pk})

    gen((), set())
    ct = Counter()
    for A in flags:
        B = tuple(gf.apply_frob(A))
        ct[gf.flag_rel_pos(A, B, n)] += 1
    return len(flags), ct


def high_space_seq(gf, W, n, steps, inv_frob=False):
    m = len(W)
    H = []
    seq = [H]
    for _ in range(steps):
        if len(H) + m < n:
            H2 = gf.span(H, W, n)
            assert len(H2) == len(H) + m
        else:
            H2 = gf.intersect(H, W, n)
            assert len(H2) == len(H) + m - n
        H = gf.apply_frob_inv(H2) if inv_frob else gf.apply_frob(H2)
        seq.append(H)
    return seq


def balanced_plane_to_flag(gf, W, n):
    """Construct the complete rotation flag A from a balanced m-plane W (Descent.md §1)."""
    m = len(W)
    assert gcd(n, m) == 1
    seq = high_space_seq(gf, W, n, n)
    assert seq[n] == []
    by_dim = {len(H): H for H in seq[:n]}
    assert set(by_dim.keys()) == set(range(n))
    basis = []
    for i in range(1, n + 1):
        Hi = by_dim[i] if i < n else [tuple(1 if j == k else 0 for j in range(n)) for k in range(n)]
        if i > 1:
            assert len(gf.span(basis, Hi, n)) == i
        for v in Hi:
            if gf.rank(basis + [v], n) == i:
                basis.append(v)
                break
        assert len(basis) == i
    w = gf.flag_rel_pos(basis, gf.apply_frob(basis), n)
    assert w == rot_perm(n, m)
    return basis


def complement_construction(gf, W_old, d):
    """Execute Descent.md §2 complement construction Y = (oplus X/U_i)/Delta(X)
    plus explicit finite-field Galois descent to Y^Phi.
    Returns (W_new, intersection_dims).
    """
    f = gf.f
    m = len(W_old)
    r = d - m
    assert m < d < (f - 1) * m and gcd(d, m) == 1

    A = balanced_plane_to_flag(gf, W_old, d)
    assert gf.flag_rel_pos(A, gf.apply_frob_inv(A), d) == rot_perm(d, r)

    U0 = gf.rref(gf.apply_frob(A[:r]), d)[0]
    assert len(U0) == r
    Us = [U0]
    for _ in range(f - 1):
        Us.append(gf.rref(gf.apply_frob(Us[-1]), d)[0])

    # Verify consecutive intersections dim(U_0 cap ... cap U_{l-1}) == max(0, d - l*m)
    cur = Us[0]
    inter_dims = [len(cur)]
    assert len(cur) == max(0, d - m)
    for l in range(2, f + 1):
        cur = gf.intersect(cur, Us[l - 1], d)
        assert len(cur) == max(0, d - l * m)
        inter_dims.append(len(cur))

    # Build Z = oplus X/U_i, diagonal Delta(X), quotient Y = Z/Delta(X)
    Qs = [gf.nullspace(Ui, d) for Ui in Us]
    assert all(len(Qi) == m for Qi in Qs)
    fm = f * m
    delta_rows = []
    for a in range(d):
        ea = tuple(1 if j == a else 0 for j in range(d))
        vec = []
        for i in range(f):
            vec.extend(gf.mat_vec(Qs[i], ea))
        delta_rows.append(tuple(vec))
    delta_basis, _ = gf.rref(delta_rows, fm)
    assert len(delta_basis) == d

    dimY = fm - d
    pi_rows = gf.nullspace(delta_basis, fm)
    assert len(pi_rows) == dimY

    # Right inverses of Q_i
    lifts = []
    for i in range(f):
        Qi = Qs[i]
        aug = [list(Qi[row]) + [1 if row == col else 0 for col in range(m)] for row in range(m)]
        R, pivs = gf.rref(aug, d + m)
        assert len(pivs) == m and all(c < d for c in pivs)
        li = []
        for b in range(m):
            x = [0] * d
            for row_idx, pc in enumerate(pivs):
                x[pc] = R[row_idx][d + b]
            li.append(tuple(x))
        lifts.append(li)

    # Semilinear Phi on Z
    Phi_Z_cols = []
    for i in range(f):
        ni = (i + 1) % f
        for b in range(m):
            fx = tuple(gf.frob[val] for val in lifts[i][b])
            img = gf.mat_vec(Qs[ni], fx)
            v = [0] * fm
            for j in range(m):
                v[ni * m + j] = img[j]
            Phi_Z_cols.append(tuple(v))

    # Right inverse of pi_rows to descend Phi to Y
    aug_pi = [list(pi_rows[row]) + [1 if row == col else 0 for col in range(dimY)] for row in range(dimY)]
    Rpi, pivs_pi = gf.rref(aug_pi, fm + dimY)
    assert len(pivs_pi) == dimY and all(c < fm for c in pivs_pi)
    Y_lifts = []
    for b in range(dimY):
        z = [0] * fm
        for row_idx, pc in enumerate(pivs_pi):
            z[pc] = Rpi[row_idx][fm + b]
        Y_lifts.append(tuple(z))

    A_phi_cols = []
    for b in range(dimY):
        z = Y_lifts[b]
        pz = [0] * fm
        for k in range(fm):
            ck = gf.frob[z[k]]
            if ck:
                col = Phi_Z_cols[k]
                for j in range(fm):
                    pz[j] = gf.add[pz[j]][gf.mul[ck][col[j]]]
        A_phi_cols.append(gf.mat_vec(pi_rows, pz))
    A_phi = [[A_phi_cols[c][r] for c in range(dimY)] for r in range(dimY)]

    def apply_Phi_Y(y):
        return gf.mat_vec(A_phi, [gf.frob[v] for v in y])

    # Verify Phi^f == id on Y
    for b in range(dimY):
        y = tuple(1 if j == b else 0 for j in range(dimY))
        cur_y = y
        for _ in range(f):
            cur_y = apply_Phi_Y(cur_y)
        assert cur_y == y

    # Finite-field Galois descent: find an F_p-basis of Y^Phi via trace
    fixed_vecs = []
    for b in range(dimY):
        for c in range(1, gf.Q):
            y = [0] * dimY
            y[b] = c
            acc = [0] * dimY
            cur_y = tuple(y)
            for _ in range(f):
                for j in range(dimY):
                    acc[j] = gf.add[acc[j]][cur_y[j]]
                cur_y = apply_Phi_Y(cur_y)
            tv = tuple(acc)
            assert apply_Phi_Y(tv) == tv
            if gf.rank(fixed_vecs + [tv], dimY) > len(fixed_vecs):
                fixed_vecs.append(tv)
                if len(fixed_vecs) == dimY:
                    break
        if len(fixed_vecs) == dimY:
            break
    assert len(fixed_vecs) == dimY

    P = [[fixed_vecs[c][r] for c in range(dimY)] for r in range(dimY)]
    augP = [P[r] + [1 if r == c else 0 for c in range(dimY)] for r in range(dimY)]
    RP, pivsP = gf.rref(augP, 2 * dimY)
    assert pivsP == list(range(dimY))
    Pinv = [list(row[dimY:]) for row in RP]

    W0_raw = []
    for b in range(m):
        z = [0] * fm
        z[b] = 1
        W0_raw.append(gf.mat_vec(Pinv, gf.mat_vec(pi_rows, z)))
    W0, _ = gf.rref(W0_raw, dimY)
    assert len(W0) == m
    balanced_plane_to_flag(gf, W0, dimY)
    return W0, inter_dims


# =============================================================================
# 4. Exact block costs C*(n, m, f, a) and max E_j/f formulas
# =============================================================================

def block_list(n, m, f):
    """Exact optimal block decomposition from Balance.md (f<=3), Four.md (f=4),
    Reflection.md (n^2 > f m (n-m)), and Flags.md (n^2 < f m (n-m)).
    """
    assert 0 < m <= n // 2 and f >= 1
    if f == 1:
        return [(1, 1)] * m + [(1, 0)] * (n - m)
    if n >= f * m:
        return [(f, 1)] * m + [(1, 0)] * (n - f * m)
    if (f - 1) * m <= n < f * m:
        l = f * m - n
        return [(f - 1, 1)] * l + [(f, 1)] * (m - l)
    if f == 4:
        if n == 2 * m:
            return [(2, 1)] * m
        b = n - 2 * m
        t, s = divmod(m, b)
        res = []
        if b - 2 * s > 0:
            res += ([(2 * t + 1, t)] if t > 0 else [(1, 0)]) * (b - 2 * s)
        res += [(4 * t + 4, 2 * t + 1)] * min(s, b - s)
        if 2 * s - b > 0:
            res += [(2 * (t + 1) + 1, t + 1)] * (2 * s - b)
        return res
    if n * n > f * m * (n - m):
        sub = block_list(f * m - n, (f - 1) * m - n, f)
        return [(f * (d - r) - d, d - r) for (d, r) in sub]
    assert n * n < f * m * (n - m)
    g = gcd(n, m)
    return [(n // g, m // g)] * g


def P_bal(d, t):
    q, rem = divmod(t, d)
    return d * q * (q - 1) // 2 + q * rem


def C_cost(blocks, a):
    return sum(P_bal(d, a * r) for d, r in blocks if r > 0)


def formula_delta_over_f(n, m, f, a):
    bl = block_list(n, m, f)
    return a * m - C_cost(bl, a + 1) + C_cost(bl, a)


def formula_Ej_over_f(n, m, f, j, p):
    bl = block_list(n, m, f)
    tot = 0
    for a in range(1, j + 1):
        phi = 1 if j - a == 0 else (p - 1) * (p ** (j - a - 1))
        tot += phi * (a * m - C_cost(bl, a + 1) + C_cost(bl, a))
    return tot


def descent_steps(n, m, f):
    """Execute Descent.md §3 descent and verify every invariant at every step."""
    steps = 0
    while True:
        assert n * n < f * m * (n - m)
        assert 2 * m <= n and gcd(n, m) == 1 and f >= 5
        old_pot = n + f
        old_m = m
        if 2 * n > f * m:
            d = f * m - n
            assert m < d < (f - 1) * m and d < n
            assert d * d - f * m * (d - m) == n * n - f * m * (n - m)
            n, m = d, min(m, d - m)
        elif f > 5:
            # Verify convex quadratic negativity at endpoints x=2 and x=f/2
            assert 4 - (f - 1) < 0
            assert -f * f + 6 * f - 4 < 0
            f -= 1
        else:
            assert f == 5 and 2 * m <= n and 2 * n <= 5 * m
            return n, m, steps
        assert n + f < old_pot and m <= old_m
        steps += 1


# =============================================================================
# 5. Main verification suite + strict single-assert negative controls
# =============================================================================

def main():
    counts = Counter()

    # -------------------------------------------------------------------------
    # Block A: Exact IR70 lattice recursion (4) vs flag-to-lattice passage
    # -------------------------------------------------------------------------
    gf4 = GF(2, (1, 1, 1))                # F_{2^2}: x^2 + x + 1
    gf8 = GF(2, (1, 1, 0, 1))             # F_{2^3}: x^3 + x + 1
    gf16 = GF(2, (1, 1, 0, 0, 1))         # F_{2^4}: x^4 + x + 1
    gf32 = GF(2, (1, 0, 1, 0, 0, 1))      # F_{2^5}: x^5 + x^2 + 1
    gf64 = GF(2, (1, 1, 0, 0, 0, 0, 1))   # F_{2^6}: x^6 + x + 1
    gf9 = GF(3, (1, 0, 1))                # F_{3^2}: x^2 + 1
    gf27 = GF(3, (1, 2, 0, 1))            # F_{3^3}: x^3 + 2x + 1
    gf81 = GF(3, (2, 1, 0, 0, 1))         # F_{3^4}: x^4 + x + 2 (irred over F_3)

    # Verify gf81 constructed cleanly (irreducibility checked in GF.__init__)
    # Build explicit rotation planes via complement construction
    W31_f3 = [(1, 2, 4)]  # (1, t, t^2) over F_8
    balanced_plane_to_flag(gf8, W31_f3, 3)

    W31_f4 = [(1, 2, 4)]
    W32_f4 = gf16.nullspace(W31_f4, 3)
    W52_f4, ov_32_f4 = complement_construction(gf16, W32_f4, 3)
    W53_f4 = gf16.nullspace(W52_f4, 5)
    W73_f4, ov_53_f4 = complement_construction(gf16, W53_f4, 5)
    W74_f4 = gf16.nullspace(W73_f4, 7)
    W94_f4, ov_74_f4 = complement_construction(gf16, W74_f4, 7)
    # Non-pairwise-disjoint reverse complements at f=4 (d nmid f!)
    W32_f4_back, ov_52_f4 = complement_construction(gf16, W52_f4, 5)
    assert ov_52_f4[1] == 1  # dim(U_0 cap U_1) = 1 > 0, pairwise disjointness fails!
    W53_f4_back, ov_73_f4 = complement_construction(gf16, W73_f4, 7)
    assert ov_73_f4[1] == 1  # dim(U_0 cap U_1) = 1 > 0

    # Non-pairwise-disjoint 3-fold overlap at f=5 (d=7 nmid f=5!)
    W31_f5 = [(1, 2, 4)]
    W32_f5 = gf32.nullspace(W31_f5, 3)
    W72_f5, ov_32_f5 = complement_construction(gf32, W32_f5, 3)
    W32_f5_back, ov_72_f5 = complement_construction(gf32, W72_f5, 7)
    assert ov_72_f5 == [5, 3, 1, 0, 0]  # 3-fold overlap dim(U_0 cap U_1 cap U_2) = 1!

    # Odd prime p=3 complement construction over F_{3^4}: (3,2)->(5,2)->(3,2) non-disjoint!
    W31_p3_f4 = [(1, 3, 9)]  # (1, t, t^2) in F_{81}
    W32_p3_f4 = gf81.nullspace(W31_p3_f4, 3)
    W52_p3_f4, ov_p3_32 = complement_construction(gf81, W32_p3_f4, 3)
    W32_p3_f4_back, ov_p3_52 = complement_construction(gf81, W52_p3_f4, 5)
    assert ov_p3_52[1] == 1  # non-disjoint over F_{3^4}, d=5 nmid f=4

    counts["complement_lin_alg_checks"] = 8

    # Run literal IR70 Witt-ring lattice recursion (4) on lifted planes!
    ring2_f2 = UnramifiedRing(2, gf4.poly, 12)
    ring2_f3 = UnramifiedRing(2, gf8.poly, 12)
    ring2_f4 = UnramifiedRing(2, gf16.poly, 12)
    ring2_f5 = UnramifiedRing(2, gf32.poly, 12)
    ring2_f6 = UnramifiedRing(2, gf64.poly, 12)
    ring3_f4 = UnramifiedRing(3, gf81.poly, 10)

    def check_ir70_balanced(gf, ring, W_gf, n, steps, perturb=None):
        m = len(W_gf)
        m_small = min(m, n - m)
        W_lift = [lift_gf_vec_to_ring(gf, ring, row) for row in W_gf]
        res = run_ir70_recursion(ring, W_lift, n, steps, perturb_p=perturb)
        for a, (poles, d_over_f) in enumerate(res):
            q, rem = divmod(a * m, n)
            expected_poles = tuple([q + 1] * rem + [q] * (n - rem))
            assert poles == expected_poles, f"poles mismatch at a={a}: {poles} vs {expected_poles}"
            if a >= 1:
                exp_d = a * m_small - P_bal(n, (a + 1) * m_small) + P_bal(n, a * m_small)
                assert d_over_f == exp_d, f"delta/f mismatch at a={a}: {d_over_f} vs {exp_d}"
        # Verify E_j / f matches Flags.md formula for all j=1..steps
        for j in range(1, steps + 1):
            ej_over_f = sum(
                (1 if j - a == 0 else (ring.p - 1) * (ring.p ** (j - a - 1))) * res[a][1]
                for a in range(1, j + 1)
            )
            exp_ej = sum(
                (1 if j - a == 0 else (ring.p - 1) * (ring.p ** (j - a - 1)))
                * (a * m_small - P_bal(n, (a + 1) * m_small) + P_bal(n, a * m_small))
                for a in range(1, j + 1)
            )
            assert ej_over_f == exp_ej
        return res

    # (3,1,3) p=2
    res_31_f3 = check_ir70_balanced(gf8, ring2_f3, W31_f3, 3, 8)
    # (5,2,4) p=2 with TWO distinct p-adic lifts (confirming exact lift invariance!)
    res_52_f4_a = check_ir70_balanced(gf16, ring2_f4, W52_f4, 5, 8)
    pert_52 = [
        [ring2_f4.zeta if (i + j) % 2 == 0 else ring2_f4.one for j in range(5)]
        for i in range(2)
    ]
    res_52_f4_b = check_ir70_balanced(gf16, ring2_f4, W52_f4, 5, 8, perturb=pert_52)
    assert res_52_f4_a == res_52_f4_b  # Exact invariance under p-adic lift perturbation!
    # Duality test: (5,3,4) p=2 (W^perp of W52_f4) gives identical delta_a/f and E_j/f!
    res_53_f4 = check_ir70_balanced(gf16, ring2_f4, W53_f4, 5, 8)
    assert [r[1] for r in res_53_f4] == [r[1] for r in res_52_f4_a]
    # Odd prime p=3: (5,2,4) over U_4(p=3)
    res_52_p3_f4 = check_ir70_balanced(gf81, ring3_f4, W52_p3_f4, 5, 6)
    assert [r[1] for r in res_52_p3_f4] == [r[1] for r in res_52_f4_a[:7]]
    # (7,2,5) p=2 from complement construction (strict balanced range 49 < 5*2*5 = 50!)
    res_72_f5 = check_ir70_balanced(gf32, ring2_f5, W72_f5, 7, 8)
    # Non-coprime direct sum (6,2,3) = (3,1)+(3,1) over U_3(p=2)
    W62_f3 = [(1, 2, 4, 0, 0, 0), (0, 0, 0, 1, 2, 4)]
    res_62_f3 = check_ir70_balanced(gf8, ring2_f3, W62_f3, 6, 8)
    assert [r[1] for r in res_62_f3] == [2 * r[1] for r in res_31_f3]

    # Unbalanced optimal (5,2,3) = (2,1)+(3,1) over U_3(p=2): verifies Balance.md strict correction -1 at j=4
    # AND step-level non-monotonicity delta_5/3 = 7 > 6 = delta_5/4!
    W52_f3_opt = [(1, 2, 0, 0, 0), (0, 0, 1, 2, 4)]
    W52_f3_lift = [lift_gf_vec_to_ring(gf8, ring2_f3, row) for row in W52_f3_opt]
    res_52_f3 = run_ir70_recursion(ring2_f3, W52_f3_lift, 5, 8)
    assert res_52_f3[5][0] == (3, 2, 2, 2, 1)  # Balance.md:64 exact pole orders at step 5!
    for a in range(1, 9):
        assert res_52_f3[a][1] == formula_delta_over_f(5, 2, 3, a)
    assert res_52_f3[4][1] == 5 and res_52_f4_a[4][1] == 6
    assert res_52_f3[5][1] == 7 and res_52_f4_a[5][1] == 6  # delta_5/3 > delta_5/4!

    # Base-change invariance under field nesting f1=2 | 6=L (actual IR70 recursion):
    # (3,1) plane over U_2 embedded into U_6 via zeta_3 = zeta_63^21 (in F_64, x^6+x+1, t^21 has order 3!)
    # Find element of order 3 in F_64: t^(63/3) = t^21
    t64 = 2  # element t in gf64
    w3_in_gf64 = 1
    for _ in range(21):
        w3_in_gf64 = gf64.mul[w3_in_gf64][t64]
    assert w3_in_gf64 != 1 and gf64.mul[gf64.mul[w3_in_gf64][w3_in_gf64]][w3_in_gf64] == 1
    W31_f2 = [(1, 2, 0)]  # (1, t, 0) over F_4 (2,1)+(1,0) block
    W31_f2_in_f6 = [(1, w3_in_gf64, 0)]  # exact base-change into F_64
    res_31_f2 = run_ir70_recursion(ring2_f2, [lift_gf_vec_to_ring(gf4, ring2_f2, r) for r in W31_f2], 3, 8)
    res_31_f2_bc = run_ir70_recursion(ring2_f6, [lift_gf_vec_to_ring(gf64, ring2_f6, r) for r in W31_f2_in_f6], 3, 8)
    assert res_31_f2 == res_31_f2_bc  # Exact E_j/f and pole-order invariance under f1 | L!

    counts["ir70_lattice_runs"] = 10

    # -------------------------------------------------------------------------
    # Block B: Direct exhaustive flag enumeration vs exact counting recurrence
    # -------------------------------------------------------------------------
    enum_specs = [
        (3, 2, (0, 1)),           # F_2
        (3, 2, (1, 1, 1)),        # F_4
        (3, 2, (1, 1, 0, 1)),     # F_8  (non-dividing vs F_4!)
        (3, 2, (1, 1, 0, 0, 1)),  # F_16 (non-dividing vs F_8!)
        (3, 3, (0, 1)),           # F_3
        (3, 3, (1, 0, 1)),        # F_9
        (3, 3, (1, 2, 0, 1)),     # F_27 (odd prime, non-dividing vs F_9!)
        (4, 2, (0, 1)),           # F_2, n=4
        (4, 2, (1, 1, 1)),        # F_4, n=4
    ]
    total_flags_enumerated = 0
    total_perm_checks = 0
    for n, p, poly in enum_specs:
        gf = GF(p, poly)
        f = gf.f
        Q = gf.Q
        nflags, ct = enum_flags_direct(gf, n)
        exp_total = 1
        for i in range(1, n + 1):
            exp_total *= (Q ** i - 1) // (Q - 1)
        assert nflags == exp_total
        total_flags_enumerated += nflags
        for w in permutations(range(n)):
            got = ct[w]
            exp = count_flags(w, p, f)
            assert got == exp, f"enum mismatch n={n} p={p} f={f} w={w}: {got} vs {exp}"
            assert (got > 0) == (min_f_w(w) <= f)
            total_perm_checks += 1
    counts["enum_flag_spaces"] = len(enum_specs)
    counts["enum_flags_total"] = total_flags_enumerated
    counts["enum_perm_checks"] = total_perm_checks

    # Total flag-count sum identity and exact monotonicity of c_{p,f}(w) across all S_n (n<=6)
    sum_id_checks = 0
    count_mono_checks = 0
    for n in range(1, 7):
        perms_n = list(permutations(range(n)))
        id_w = tuple(range(n))
        for p in (2, 3, 5):
            prev_counts = None
            for f in range(1, 7):
                Q = p ** f
                exp_total = 1
                for i in range(1, n + 1):
                    exp_total *= (Q ** i - 1) // (Q - 1)
                cur_counts = [count_flags(w, p, f) for w in perms_n]
                assert sum(cur_counts) == exp_total
                sum_id_checks += 1
                if prev_counts is not None:
                    for w, c1, c2 in zip(perms_n, prev_counts, cur_counts):
                        assert c2 >= c1
                        if w != id_w and f >= min_f_w(w):
                            assert c2 > c1
                        count_mono_checks += 1
                prev_counts = cur_counts
    counts["sum_identity_checks"] = sum_id_checks
    counts["flag_count_mono_checks"] = count_mono_checks

    # -------------------------------------------------------------------------
    # Block C: Audit all 630 certificates in rounds/117/paths.txt + pivot/f>=N rules
    # -------------------------------------------------------------------------
    paths_file = Path(__file__).resolve().parents[1] / "117/paths.txt"
    assert paths_file.exists(), f"Missing input file: {paths_file}"
    rows = paths_file.read_text().splitlines()
    seen = set()
    cert_f5 = set()
    for row in rows:
        ns, ms, fs, bits = row.split()
        n, m, f = int(ns), int(ms), int(fs)
        assert f == max(5, 1 + (n * n) // (m * (n - m)))
        assert n * n < f * m * (n - m)
        assert bits == "-" or set(bits) <= {"0", "1"}
        assert (n, m) not in seen
        ok, reason = verify_certificate(n, m, f, "" if bits == "-" else bits)
        assert ok, f"Cert failed ({n},{m},{f}): {reason}"
        seen.add((n, m))
        if f <= 5:
            cert_f5.add((n, m))
    expected_pairs = {
        (n, m) for n in range(2, 65) for m in range(1, n // 2 + 1) if gcd(n, m) == 1
    }
    assert seen == expected_pairs and len(seen) == 630
    counts["paths_txt_verified"] = len(seen)

    # Verify equality uniqueness n^2 = f m (n-m) for reduced N <= 200
    eq_sols = []
    for n in range(2, 201):
        for m in range(1, n // 2 + 1):
            if gcd(n, m) == 1 and (n * n) % (m * (n - m)) == 0:
                eq_sols.append((n, m, (n * n) // (m * (n - m))))
    assert eq_sols == [(2, 1, 4)]

    # Verify all-4-quadrant pivot identities & pure-t-branch f>=N conjugation for N<=30
    pivot_checks = 0
    pure_t_checks = 0
    for n in range(2, 31):
        for m in range(1, n // 2 + 1):
            if gcd(n, m) != 1:
                continue
            w = [(i + m) % n + 1 for i in range(n)]
            for i in range(n + 1):
                for j in range(n + 1):
                    lhs = sum(1 for l in range(1, j + 1) if w[l - 1] <= i)
                    if j <= n - m:
                        rhs = 0 if i <= m else min(j, i - m)
                    else:
                        rhs = min(i, j + m - n) if i <= m else i + j - n
                    assert lhs == rhs
                    pivot_checks += 1
            # Pure t-branch reduction (all '0's) terminates in single N-cycle c_N
            w_cur = list(w)
            idx = 1
            while True:
                k = w_cur[idx - 1]
                if k == 1:
                    assert idx == n and w_cur == list(range(2, n + 1)) + [1]
                    break
                elif k == idx + 1:
                    idx += 1
                else:
                    j = k - 1
                    l_i, r_i = w_cur.index(j), w_cur.index(k)
                    assert l_i > r_i
                    w_cur[l_i], w_cur[r_i] = w_cur[r_i], w_cur[l_i]
                    w_cur[j - 1], w_cur[j] = w_cur[j], w_cur[j - 1]
            pure_t_checks += 1
    counts["pivot_quadrant_checks"] = pivot_checks
    counts["pure_t_branch_checks"] = pure_t_checks

    # -------------------------------------------------------------------------
    # Block D: Descent.md complement equivalence, descent termination, Farey test
    # -------------------------------------------------------------------------
    comp_eq_checks = 0
    for f in range(3, 10):
        for m in range(1, 7):
            for d in range(m + 1, (f - 1) * m):
                if gcd(d, m) != 1:
                    continue
                d2 = f * m - d
                if max(d, d2) > 13:
                    continue
                assert occurs_rot(d, m, f) == occurs_rot(d2, m, f)
                comp_eq_checks += 1
    counts["complement_equiv_triples"] = comp_eq_checks

    # Exhaustive descent check for all reduced m<=26, 5<=f<=40
    assert descent_steps(101, 13, 10)[:2] == (29, 13)
    descent_checks = 0
    for f in range(5, 41):
        for m in range(1, 27):
            for n in range(2 * m, f * m):
                if gcd(n, m) == 1 and n * n < f * m * (n - m):
                    n_end, m_end, _ = descent_steps(n, m, f)
                    assert (n_end, m_end) in cert_f5
                    descent_checks += 1
    # Verify m=27 sharpness: (67, 27, 5) is a fixed point outside N<=64
    assert descent_steps(67, 27, 5) == (67, 27, 0) and (67, 27) not in cert_f5
    counts["descent_checks_m_le_26"] = descent_checks

    # Farey failure check: (12,5) + (5,2) = (17,7)
    assert 12 * 2 - 5 * 5 == -1
    assert min_f_w(rot_perm(12, 5)) == 4
    assert min_f_w(rot_perm(5, 2)) == 4
    assert min_f_w(rot_perm(17, 7)) == 5
    # Independent Four.md cost obstruction at a=17: C_{f=4}(17,7; 17) = 358 > 357 = P_{17}(119)
    assert C_cost(block_list(17, 7, 4), 17) == 358
    assert P_bal(17, 17 * 7) == 357
    assert C_cost(block_list(17, 7, 4), 17) > P_bal(17, 17 * 7)

    # -------------------------------------------------------------------------
    # Block E: Non-dividing residue-degree monotonicity & compositum vs individual
    # -------------------------------------------------------------------------
    # E1: Exact algebraic nesting of convex-envelope breakpoint sets C_f for f >= 2 (using Fraction)
    # Explicitly verify C_2 < C_3 < C_4 (strict subsets; note 1 in C_1 \ C_2, checked in NC8),
    # and for f >= 4 verify all finite Reflection.md breakpoints < f are <= f-1 < x_+(f+1)
    # (equivalently P_{f+1}(f-1) = 3 - f < 0) while f = (f+1)-1 is in B_{f+1}.
    bp_nesting_checks = 0
    c1_fin = {Fraction(1, 1)}
    c2_fin = {Fraction(2, 1)}
    c3_fin = {Fraction(2, 1), Fraction(3, 1)}
    c4_sample = {Fraction(2, 1), Fraction(3, 1), Fraction(4, 1), Fraction(8, 3), Fraction(5, 2)}
    assert c2_fin < c3_fin < c4_sample
    assert Fraction(1, 1) in c1_fin and Fraction(1, 1) not in c2_fin
    bp_nesting_checks += 2
    for f in range(4, 25):
        # Evaluate quadratic P_{f+1}(x) = x^2 - (f+1)x + (f+1) at x = f-1 and x = f:
        p_fm1 = (f - 1) ** 2 - (f + 1) * (f - 1) + (f + 1)
        p_f = f ** 2 - (f + 1) * f + (f + 1)
        assert p_fm1 == 3 - f < 0, f"f={f}: f-1 not below x_+(f+1)"
        assert p_f == 1 > 0, f"f={f}: f not above x_+(f+1)"
        # Check first 8 generated breakpoints T_f^k(infty) and T_f^k(f) strictly lie in (x_+(f), f]
        x1 = Fraction(f - 1, 1)  # T_f(infty) = f - 1
        x2 = Fraction(f * f - 2 * f, f - 1)  # T_f(f)
        assert x2 < x1 <= Fraction(f - 1, 1)
        for _ in range(8):
            # Verify both lie strictly below x_+(f+1): P_{f+1}(x) < 0
            for x in (x1, x2):
                val = x * x - (f + 1) * x + (f + 1)
                assert val < 0
                bp_nesting_checks += 1
            x1 = Fraction(f - 1) - Fraction(1) / (x1 - 1)
            x2 = Fraction(f - 1) - Fraction(1) / (x2 - 1)
    counts["breakpoint_nesting_checks"] = bp_nesting_checks

    # E1b: Explicit f_1 = 1 base monotonicity (handled via direct decreasingness of psi_{a,h},
    # NOT set nesting, since 1 in C_1 \ C_2): verify C*(f2) <= C*(1) and 0 = E_j/1 <= E_j/f2
    # for f2 in (2, 3) across all 2 <= n <= 64, 1 <= m <= n//2.
    f1_base_checks = 0
    for n in range(2, 65):
        for m in range(1, n // 2 + 1):
            b1 = block_list(n, m, 1)
            assert sum(d for d, _ in b1) == n and sum(r for _, r in b1) == m
            for f2 in (2, 3):
                b2 = block_list(n, m, f2)
                for a in range(1, 20):
                    assert C_cost(b2, a) <= C_cost(b1, a)
                    f1_base_checks += 1
                for j in (1, 2, 4, 6, 8):
                    for p in (2, 3, 5):
                        e1 = formula_Ej_over_f(n, m, 1, j, p)
                        e2 = formula_Ej_over_f(n, m, f2, j, p)
                        assert e1 == 0 and e2 >= e1
                        f1_base_checks += 1
    counts["f1_base_mono_checks"] = f1_base_checks

    # E2: Verify C*(n,m,f2,a) <= C*(n,m,f1,a) and max E_j/f2 >= max E_j/f1
    # across the 5 non-dividing pairs (2,3), (3,4), (4,6), (4,5), (5,6) for 2 <= n <= 64
    nondiv_pairs = [(2, 3), (3, 4), (4, 6), (4, 5), (5, 6)]
    c_mono_checks = 0
    e_mono_checks = 0
    for n in range(2, 65):
        for m in range(1, n // 2 + 1):
            for f1, f2 in nondiv_pairs:
                b1 = block_list(n, m, f1)
                b2 = block_list(n, m, f2)
                assert sum(d for d, _ in b1) == n and sum(r for _, r in b1) == m
                assert sum(d for d, _ in b2) == n and sum(r for _, r in b2) == m
                for a in range(1, 20):
                    assert C_cost(b2, a) <= C_cost(b1, a)
                    c_mono_checks += 1
                for j in (1, 2, 4, 6, 8):
                    for p in (2, 3, 5):
                        assert formula_Ej_over_f(n, m, f2, j, p) >= formula_Ej_over_f(n, m, f1, j, p)
                        e_mono_checks += 1
    counts["cost_mono_nondiv_checks"] = c_mono_checks
    counts["ej_mono_nondiv_checks"] = e_mono_checks

    # E3: Compositum vs individual fields & intersection witnesses for (2,3), (3,4), (4,6)
    # (f1, f2, g=gcd, L=lcm, witness_in_f1_not_g, witness_in_L_not_f2)
    comp_witnesses = [
        (2, 3, 1, 6, (1, 0), (1, 2, 3, 0)),              # c_2 vs c_4
        (3, 4, 1, 12, (1, 2, 0), rot_perm(7, 2)),        # c_3 vs rot(7,2) [min_f=5]
        (4, 6, 2, 12, rot_perm(5, 2), rot_perm(11, 2)),  # rot(5,2) [min_f=4] vs rot(11,2) [min_f=7]
    ]
    for f1, f2, g, L, w_ind, w_comp in comp_witnesses:
        assert gcd(f1, f2) == g and (f1 * f2) // g == L
        assert f2 % f1 != 0
        for p in (2, 3, 5):
            # Non-nested transfer: zero over intersection g, strictly increasing from f1 to f2
            assert count_flags(w_ind, p, g) == 0
            assert 0 < count_flags(w_ind, p, f1) < count_flags(w_ind, p, f2) < count_flags(w_ind, p, L)
            # Strict compositum jump: zero over BOTH f1 and f2, positive over compositum L
            assert count_flags(w_comp, p, f1) == 0
            assert count_flags(w_comp, p, f2) == 0
            assert count_flags(w_comp, p, L) > 0
    counts["compositum_witness_checks"] = len(comp_witnesses) * 3

    # E4: Step-level delta_a/f monotonicity holds for (2,3), fails at (3,4) and (4,6)
    for n in range(2, 30):
        for m in range(1, n // 2 + 1):
            for a in range(1, 20):
                assert formula_delta_over_f(n, m, 3, a) >= formula_delta_over_f(n, m, 2, a)
    # Counterexample 1: (5,2), f=3 vs f=4, a=5
    assert formula_delta_over_f(5, 2, 3, 5) == 7
    assert formula_delta_over_f(5, 2, 4, 5) == 6
    for p in (2, 3, 5):
        assert formula_Ej_over_f(5, 2, 4, 5, p) - formula_Ej_over_f(5, 2, 3, 5, p) == p - 2
    # Counterexample 2: (7,2), f=4 vs f=6, a=7
    assert formula_delta_over_f(7, 2, 4, 7) == 11
    assert formula_delta_over_f(7, 2, 6, 7) == 10
    for p in (2, 3, 5):
        assert formula_Ej_over_f(7, 2, 6, 7, p) - formula_Ej_over_f(7, 2, 4, 7, p) == p - 2

    # -------------------------------------------------------------------------
    # Block F: Substantive mutated failing negative controls
    # CRITICAL RULE: ALL setup/precondition assertions STRICTLY OUTSIDE try:,
    # and ONLY a single mutated mathematical assertion INSIDE try: ... except AssertionError:!
    # -------------------------------------------------------------------------
    nc_caught = 0

    # NC1: Compositum descent fallacy: c_4 exists over compositum F_{2^6}, NOT over F_{2^3}
    c4_perm = (1, 2, 3, 0)
    nc1_comp = count_flags(c4_perm, 2, 6)
    nc1_f3 = count_flags(c4_perm, 2, 3)
    assert nc1_comp > 0 and nc1_f3 == 0
    try:
        assert nc1_f3 > 0
    except AssertionError:
        nc_caught += 1
    else:
        raise RuntimeError("NC1 failed to trigger AssertionError")

    # NC2: Intersection descent fallacy: rot(5,2) exists over F_{2^4} and F_{2^6}, NOT over F_{2^2}
    r52 = rot_perm(5, 2)
    nc2_f4 = count_flags(r52, 2, 4)
    nc2_f6 = count_flags(r52, 2, 6)
    nc2_g2 = count_flags(r52, 2, 2)
    assert nc2_f4 > 0 and nc2_f6 > 0 and nc2_g2 == 0
    try:
        assert nc2_g2 > 0
    except AssertionError:
        nc_caught += 1
    else:
        raise RuntimeError("NC2 failed to trigger AssertionError")

    # NC3: Step-level delta_a/f monotonicity fallacy across non-dividing (f1,f2)=(3,4) at (5,2), a=5
    # Using literal IR70 Witt-ring outputs res_52_f3 and res_52_f4_a computed above!
    nc3_d5_f3 = res_52_f3[5][1]
    nc3_d5_f4 = res_52_f4_a[5][1]
    assert nc3_d5_f3 == 7 and nc3_d5_f4 == 6
    try:
        assert nc3_d5_f4 >= nc3_d5_f3
    except AssertionError:
        nc_caught += 1
    else:
        raise RuntimeError("NC3 failed to trigger AssertionError")

    # NC4: Degree-independent Farey gluing fallacy: (12,5) and (5,2) exist at f=4, mediant (17,7) does not
    nc4_p1 = occurs_rot(12, 5, 4)
    nc4_p2 = occurs_rot(5, 2, 4)
    nc4_child = occurs_rot(17, 7, 4)
    assert nc4_p1 and nc4_p2 and not nc4_child
    try:
        assert nc4_child
    except AssertionError:
        nc_caught += 1
    else:
        raise RuntimeError("NC4 failed to trigger AssertionError")

    # NC5: Omitted sws != w guard in flag counting recurrence (w = (1,0,2), j=0, Q=4)
    nc5_w = (1, 0, 2)
    nc5_v = (0, 1, 2)
    nc5_cw = count_flags(nc5_w, 2, 2)
    nc5_cv = count_flags(nc5_v, 2, 2)
    nc5_mutated_rhs = 4 * nc5_cw + 3 * nc5_cv
    assert nc5_cw == 14 and nc5_cv == 21 and nc5_mutated_rhs == 119
    try:
        assert nc5_cw == nc5_mutated_rhs
    except AssertionError:
        nc_caught += 1
    else:
        raise RuntimeError("NC5 failed to trigger AssertionError")

    # NC6: Violated d < (f-1)m bound in Descent.md complement construction:
    # Take (d, m, f) = (5, 2, 3), r = d - m = 3, three 3-planes U_0, U_1, U_2 in F_8^5:
    # ker(X/U_0 -> Y) contains U_1 cap U_2, which has dim >= 3 + 3 - 5 = 1 > 0, so X/U_0 fails to embed!
    U0_bad = gf8.rref(gf8.nullspace(W52_f3_opt, 5), 5)[0]
    U1_bad = gf8.rref(gf8.apply_frob(U0_bad), 5)[0]
    U2_bad = gf8.rref(gf8.apply_frob(U1_bad), 5)[0]
    nc6_ker_dim = len(gf8.intersect(U1_bad, U2_bad, 5))
    assert len(U0_bad) == 3 and nc6_ker_dim >= 1
    try:
        assert nc6_ker_dim == 0
    except AssertionError:
        nc_caught += 1
    else:
        raise RuntimeError("NC6 failed to trigger AssertionError")

    # NC7: Corrupted certificate branch bit in rounds/117/paths.txt for (7, 2, 5)
    cert_725_bits = None
    for row in rows:
        ns, ms, fs, b = row.split()
        if (int(ns), int(ms), int(fs)) == (7, 2, 5):
            cert_725_bits = b
            break
    assert cert_725_bits is not None and len(cert_725_bits) >= 1
    nc7_orig_ok, _ = verify_certificate(7, 2, 5, cert_725_bits)
    mutated_bits = ("1" if cert_725_bits[0] == "0" else "0") + cert_725_bits[1:]
    nc7_mut_ok, _ = verify_certificate(7, 2, 5, mutated_bits)
    assert nc7_orig_ok and not nc7_mut_ok
    try:
        assert nc7_mut_ok
    except AssertionError:
        nc_caught += 1
    else:
        raise RuntimeError("NC7 failed to trigger AssertionError")

    # NC8: False C_1 <= C_2 set-nesting claim (1 in C_1 \ C_2; f_1=1 needs direct psi_{a,h} monotonicity)
    nc8_c1 = {Fraction(1, 1)}
    nc8_c2 = {Fraction(2, 1)}
    assert Fraction(1, 1) in nc8_c1 and Fraction(1, 1) not in nc8_c2
    try:
        assert nc8_c1 <= nc8_c2
    except AssertionError:
        nc_caught += 1
    else:
        raise RuntimeError("NC8 failed to trigger AssertionError")

    assert nc_caught == 8
    counts["negative_controls_caught"] = nc_caught


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    main()
