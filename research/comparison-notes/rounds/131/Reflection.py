"""The fixed-rank maximum for positive discriminant. See Reflection.md for assumptions."""

from math import gcd

# ---------------------------------------------------------------------------
# 1. Exact integer formulas: descent, blocks, costs, universal pairs
# ---------------------------------------------------------------------------

def disc(f, n, m):
    return n * n - f * m * (n - m)


def blocks_r116(f, n, m):
    """Recursive block decomposition of rounds/116/Reflection.md:9-11."""
    assert f >= 4 and 0 < 2 * m <= n and disc(f, n, m) > 0
    if n >= f * m:
        out = [(f, 1)] * m + [(1, 0)] * (n - f * m)
        return out
    if n >= (f - 1) * m:
        return [(f - 1, 1)] * (f * m - n) + [(f, 1)] * (n - (f - 1) * m)
    sub = blocks_r116(f, f * m - n, (f - 1) * m - n)
    return [(f * (d - r) - d, d - r) for d, r in sub]


def blocks_r120(f, n, m):
    """Iterative block decomposition of rounds/120/maximum.py:2-18."""
    steps = 0
    while n < (f - 1) * m and n * n > f * m * (n - m):
        n, m = f * m - n, (f - 1) * m - n
        steps += 1
    if n >= f * m:
        pieces = [(f, 1, m), (1, 0, n - f * m)]
    elif n >= (f - 1) * m:
        pieces = [(f - 1, 1, f * m - n), (f, 1, n - (f - 1) * m)]
    else:
        pieces = [(n, m, 1)]
    out = []
    for d, r, count in pieces:
        if count:
            for _ in range(steps):
                d, r = f * (d - r) - d, d - r
            out.append((d, r, count))
    return out


def blocks_four(n, m):
    """Degree-four closed block formula of rounds/115/Four.md:7-11."""
    assert 0 < 2 * m <= n
    if n == 2 * m:
        return [(2, 1)] * m
    if n >= 4 * m:
        return [(4, 1)] * m + [(1, 0)] * (n - 4 * m)
    b = n - 2 * m
    t, s = divmod(m, b)
    at = (2 * t + 1, t)
    bt = (4 * t + 4, 2 * t + 1)
    at1 = (2 * (t + 1) + 1, t + 1)
    out = []
    if b - 2 * s > 0:
        out += [at] * (b - 2 * s)
    if min(s, b - s) > 0:
        out += [bt] * min(s, b - s)
    if 2 * s - b > 0:
        out += [at1] * (2 * s - b)
    return out


def block_cost_divmod(d, r, a):
    """rounds/120/Maximum.md:7 cost contribution d*q*(q-1)//2 + q*b."""
    q, b = divmod(a * r, d)
    return d * q * (q - 1) // 2 + q * b


def block_cost_tails(d, r, a):
    """rounds/116/Reflection.md:13 sum_{h>=1} max(0, a*r - h*d)."""
    if r == 0:
        return 0
    total = 0
    h = 1
    while a * r > h * d:
        total += a * r - h * d
        h += 1
    return total


def max_Ej_formula(p, f, n, rank, depth):
    """Exact formula of rounds/120/Maximum.md:9 and rounds/116/Reflection.md:15."""
    m = min(rank, n - rank)
    if m == 0:
        return 0
    pieces = blocks_r120(f, n, m)

    def cost(a):
        return sum(c * block_cost_divmod(d, r, a) for d, r, c in pieces)

    total = 0
    for a in range(1, depth + 1):
        w = 1 if a == depth else (p - 1) * (p ** (depth - a - 1))
        total += w * (a * m - cost(a + 1) + cost(a))
    return f * total


def universal_pair(f, n, m, a, h):
    """Universal supporting pair (x, y) from rounds/116/Reflection.md:31-37."""
    assert f >= 4 and 0 < 2 * m <= n and disc(f, n, m) > 0
    assert a >= 1 and h >= 1
    if a <= 2 * h:
        return (0, 0)
    if n >= f * m:
        return (max(a - f * h, 0), 0)
    if a >= (f - 1) * h:
        if n <= (f - 1) * m or a >= f * h:
            return (a, h)
        u = a - (f - 1) * h
        return (f * u, u)
    if n >= (f - 1) * m:
        return (0, 0)
    x, y = universal_pair(f, f * m - n, (f - 1) * m - n, f * h - a, (f - 1) * h - a)
    return ((f - 1) * x - f * y, x - y)


# ---------------------------------------------------------------------------
# 2. Exact finite-field arithmetic F_{p^f} = F_p[T]/(g(T)) and linear algebra
# ---------------------------------------------------------------------------

def poly_trim(a):
    a = list(a)
    while len(a) > 1 and a[-1] == 0:
        a.pop()
    return a


def poly_mod_p(a, p):
    return poly_trim([c % p for c in a])


def poly_mul_mod(a, b, mod_poly, mod_int):
    f = len(mod_poly) - 1
    res = [0] * (2 * f)
    for i, ca in enumerate(a):
        if ca:
            for j, cb in enumerate(b):
                if cb:
                    res[i + j] = (res[i + j] + ca * cb) % mod_int
    for deg in range(len(res) - 1, f - 1, -1):
        c = res[deg]
        if c:
            for k in range(f):
                res[deg - f + k] = (res[deg - f + k] - c * mod_poly[k]) % mod_int
            res[deg] = 0
    return res[:f]


def poly_add_mod(a, b, mod_int):
    return [(x + y) % mod_int for x, y in zip(a, b)]


def poly_sub_mod(a, b, mod_int):
    return [(x - y) % mod_int for x, y in zip(a, b)]


def poly_neg_mod(a, mod_int):
    return [(-x) % mod_int for x in a]


def poly_pow_mod(base, exp, mod_poly, mod_int):
    f = len(mod_poly) - 1
    res = [1] + [0] * (f - 1)
    cur = list(base)
    e = exp
    while e > 0:
        if e & 1:
            res = poly_mul_mod(res, cur, mod_poly, mod_int)
        e >>= 1
        if e:
            cur = poly_mul_mod(cur, cur, mod_poly, mod_int)
    return res


def poly_gcd_fp(a, b, p):
    a = poly_mod_p(a, p)
    b = poly_mod_p(b, p)
    while not (len(b) == 1 and b[0] == 0):
        # Euclidean division in F_p[T]
        rem = list(a)
        inv_lb = pow(b[-1], -1, p)
        db = len(b) - 1
        while len(rem) - 1 >= db and not (len(rem) == 1 and rem[0] == 0):
            coeff = (rem[-1] * inv_lb) % p
            shift = len(rem) - 1 - db
            for i in range(db + 1):
                rem[shift + i] = (rem[shift + i] - coeff * b[i]) % p
            rem = poly_trim(rem)
        a, b = b, rem
    inv_la = pow(a[-1], -1, p)
    return [(c * inv_la) % p for c in a]


class FiniteField:
    """Exact field F_{p^f} = F_p[T]/(g(T)) with Frobenius bar_sigma."""

    def __init__(self, p, g):
        assert g[-1] == 1
        self.p = p
        self.f = len(g) - 1
        self.g = [c % p for c in g]
        self.zero = tuple([0] * self.f)
        self.one = tuple([1] + [0] * (self.f - 1))
        # Verify irreducibility of g over F_p
        t_poly = [0, 1] + [0] * (self.f - 2) if self.f > 1 else [0]
        assert poly_pow_mod(t_poly, p ** self.f, self.g, p) == t_poly
        for d in range(1, self.f):
            if self.f % d == 0:
                tp = poly_pow_mod(t_poly, p ** d, self.g, p)
                diff = poly_sub_mod(tp, t_poly, p)
                assert poly_gcd_fp(diff, self.g, p) == [1]
        # Precompute Frobenius matrix on basis 1, T, ..., T^{f-1}
        self.frob_basis = []
        for i in range(self.f):
            ei = [0] * self.f
            ei[i] = 1
            self.frob_basis.append(tuple(poly_pow_mod(ei, p, self.g, p)))

    def add(self, a, b):
        p = self.p
        return tuple((x + y) % p for x, y in zip(a, b))

    def sub(self, a, b):
        p = self.p
        return tuple((x - y) % p for x, y in zip(a, b))

    def neg(self, a):
        p = self.p
        return tuple((-x) % p for x in a)

    def mul(self, a, b):
        if a == self.zero or b == self.zero:
            return self.zero
        return tuple(poly_mul_mod(a, b, self.g, self.p))

    def inv(self, a):
        assert a != self.zero
        # Extended Euclidean algorithm in F_p[T]
        p = self.p
        r0, r1 = list(self.g), poly_trim(list(a))
        t0, t1 = [0], [1]
        while not (len(r1) == 1 and r1[0] == 0):
            # Divide r0 by r1
            rem = list(r0)
            q = [0] * max(1, len(r0) - len(r1) + 1)
            inv_l = pow(r1[-1], -1, p)
            d1 = len(r1) - 1
            while len(rem) - 1 >= d1 and not (len(rem) == 1 and rem[0] == 0):
                coeff = (rem[-1] * inv_l) % p
                shift = len(rem) - 1 - d1
                q[shift] = coeff
                for i in range(d1 + 1):
                    rem[shift + i] = (rem[shift + i] - coeff * r1[i]) % p
                rem = poly_trim(rem)
            q = poly_trim(q)
            # t2 = t0 - q * t1
            prod = [0] * (len(q) + len(t1))
            for i, cq in enumerate(q):
                for j, ct in enumerate(t1):
                    prod[i + j] = (prod[i + j] + cq * ct) % p
            L = max(len(t0), len(prod))
            t2 = [((t0[i] if i < len(t0) else 0) - (prod[i] if i < len(prod) else 0)) % p for i in range(L)]
            t2 = poly_trim(t2)
            r0, r1 = r1, rem
            t0, t1 = t1, t2
        assert len(r0) == 1 and r0[0] != 0
        inv_c = pow(r0[0], -1, p)
        out = [(c * inv_c) % p for c in t0]
        if len(out) < self.f:
            out += [0] * (self.f - len(out))
        res = tuple(out[:self.f])
        assert self.mul(a, res) == self.one
        return res

    def frob(self, a):
        p = self.p
        res = [0] * self.f
        for c, fb in zip(a, self.frob_basis):
            if c:
                for j in range(self.f):
                    res[j] = (res[j] + c * fb[j]) % p
        return tuple(res)

    def frob_vec(self, v):
        return [self.frob(x) for x in v]


def ff_rref(F, rows, ncols):
    """Row-reduced echelon basis over FiniteField F."""
    piv = {}
    for row in rows:
        x = list(row)
        for j in range(ncols):
            if x[j] == F.zero:
                continue
            if j not in piv:
                u = F.inv(x[j])
                x = [F.mul(a, u) for a in x]
                # Eliminate any already-known pivots k > j from x
                for k in sorted(piv):
                    if k > j and x[k] != F.zero:
                        factor = x[k]
                        x = [F.sub(a, F.mul(factor, b)) for a, b in zip(x, piv[k])]
                # Eliminate j from all existing pivots
                for k, pv in piv.items():
                    if pv[j] != F.zero:
                        factor = pv[j]
                        piv[k] = [F.sub(a, F.mul(factor, b)) for a, b in zip(pv, x)]
                piv[j] = x
                break
            factor = x[j]
            pv = piv[j]
            x = [F.sub(a, F.mul(factor, b)) for a, b in zip(x, pv)]
    return [piv[j] for j in sorted(piv)], sorted(piv)


def ff_nullspace(F, rows, ncols):
    """Basis of right nullspace {x in F^ncols : M x = 0}."""
    rref, piv_cols = ff_rref(F, rows, ncols)
    piv_set = set(piv_cols)
    piv_map = dict(zip(piv_cols, rref))
    out = []
    for free_col in range(ncols):
        if free_col in piv_set:
            continue
        vec = [F.zero] * ncols
        vec[free_col] = F.one
        for pc in piv_cols:
            vec[pc] = F.neg(piv_map[pc][free_col])
        out.append(vec)
    return out


def ff_meet(F, A, B, n):
    return ff_nullspace(F, ff_nullspace(F, A, n) + ff_nullspace(F, B, n), n)


def ff_sum_basis(F, A, B, n):
    rref, _ = ff_rref(F, A + B, n)
    return rref


def ff_mat_vec(F, M, v):
    out = []
    for row in M:
        acc = F.zero
        for a, b in zip(row, v):
            if a != F.zero and b != F.zero:
                acc = F.add(acc, F.mul(a, b))
        out.append(acc)
    return out


def ff_mat_mul(F, A, B):
    m = len(A)
    k = len(B)
    n = len(B[0]) if k else 0
    out = []
    for i in range(m):
        row = []
        for j in range(n):
            acc = F.zero
            for t in range(k):
                if A[i][t] != F.zero and B[t][j] != F.zero:
                    acc = F.add(acc, F.mul(A[i][t], B[t][j]))
            row.append(acc)
        out.append(row)
    return out


def ff_mat_inv(F, M):
    n = len(M)
    aug = [list(M[i]) + [F.one if i == j else F.zero for j in range(n)] for i in range(n)]
    rref, pivs = ff_rref(F, aug, 2 * n)
    assert pivs == list(range(n))
    return [row[n:] for row in rref]


def ff_semilinear_solve_fixed(F, P):
    """Find an F_p-basis of {y in F^d : P * frob(y) = y} via exact F_p linear algebra."""
    d = len(P)
    f = F.f
    p = F.p
    N = d * f
    # Basis of F^d over F_p: e_{coord, deg} -> index coord*f + deg
    cols = []
    for coord in range(d):
        for deg in range(f):
            # Input vector v has T^deg in slot coord
            t_pow = tuple(1 if t == deg else 0 for t in range(f))
            fv = F.frob(t_pow)
            # Compute P * frob(v) - v
            img = [F.mul(P[r][coord], fv) for r in range(d)]
            img[coord] = F.sub(img[coord], t_pow)
            flat = [img[r][t] for r in range(d) for t in range(f)]
            cols.append(flat)
    # Build N x N matrix M over F_p where M * c = 0
    M = [[cols[col][row] for col in range(N)] for row in range(N)]
    # Row-reduce over F_p
    piv = {}
    for row in M:
        x = list(row)
        for j in range(N):
            if x[j] == 0:
                continue
            if j not in piv:
                inv = pow(x[j], -1, p)
                x = [(a * inv) % p for a in x]
                for k in sorted(piv):
                    if k > j and x[k]:
                        fac = x[k]
                        x = [(a - fac * b) % p for a, b in zip(x, piv[k])]
                for k, pv in piv.items():
                    if pv[j]:
                        fac = pv[j]
                        piv[k] = [(a - fac * b) % p for a, b in zip(pv, x)]
                piv[j] = x
                break
            fac = x[j]
            pv = piv[j]
            x = [(a - fac * b) % p for a, b in zip(x, pv)]
    piv_cols = sorted(piv)
    piv_set = set(piv_cols)
    basis = []
    for free_col in range(N):
        if free_col in piv_set:
            continue
        vec = [0] * N
        vec[free_col] = 1
        for pc in piv_cols:
            vec[pc] = (-piv[pc][free_col]) % p
        # Unflatten to vector in F^d
        y = [tuple(vec[r * f:(r + 1) * f]) for r in range(d)]
        # Verify P * frob(y) == y
        lhs = ff_mat_vec(F, P, F.frob_vec(y))
        assert lhs == y
        basis.append(y)
    return basis


def ff_quotient_lift(F, d, U_list, P):
    """Exact quotient functor Y = (oplus_i X/U_i) / Delta(X) over F_{p^f} with action psi_Y.

    U_list[i] is a basis (list of vectors in F^d) of U_i, with psi(v) = P * frob(v)
    satisfying psi(U_i) = U_{(i+1) mod f}.
    Returns (d_new, W_list, P_new) with psi_Y(y) = P_new * frob(y).
    """
    f = F.f
    r = len(U_list[0])
    m0 = d - r
    # Check psi(U_i) = U_{i+1}
    for i in range(f):
        img = [ff_mat_vec(F, P, F.frob_vec(v)) for v in U_list[i]]
        r1, _ = ff_rref(F, img, d)
        r2, _ = ff_rref(F, U_list[(i + 1) % f], d)
        assert r1 == r2
    # Annihilators A_i (m0 x d): kernel is U_i, so x -> A_i x identifies X/U_i with F^{m0}
    A_list = [ff_nullspace(F, U_list[i], d) for i in range(f)]
    for A in A_list:
        assert len(A) == m0
    # Diagonal map Delta: F^d -> F^{f*m0} has rows [A_0; A_1; ...; A_{f-1}] (f*m0 x d)
    # Rows of Delta^T (d x f*m0) span im(Delta) inside F^{f*m0}
    stacked = [row for A in A_list for row in A]  # (f*m0) x d
    im_delta_rows = [[stacked[row][col] for row in range(f * m0)] for col in range(d)]
    # Check Delta is injective
    rref_delta, _ = ff_rref(F, im_delta_rows, f * m0)
    assert len(rref_delta) == d
    # Quotient map Q: F^{f*m0} -> F^{d_new} with ker(Q) = im(Delta)
    Q = ff_nullspace(F, im_delta_rows, f * m0)  # d_new x (f*m0)
    d_new = f * m0 - d
    assert len(Q) == d_new
    # Columns of Q partitioned into f blocks of size m0 give bases of W_i in Y = F^{d_new}
    W_list = []
    for i in range(f):
        Wi = [[Q[row][i * m0 + col] for row in range(d_new)] for col in range(m0)]
        W_list.append(Wi)
    # Induced semilinear action psi_Y on Y:
    # For each i, induced map M_i: X/U_{i-1} -> X/U_i satisfies M_i * frob(A_{i-1} x) = A_i * P * frob(x)
    # i.e. M_i * frob(A_{i-1}) = A_i * P (where frob acts entrywise on A_{i-1}).
    M_list = []
    for i in range(f):
        prev = (i - 1) % f
        # Solve M_i * frob(A_prev) = A_i * P (both are m0 x d matrices with same right kernel frob(U_prev) = P^{-1} U_i)
        fA_prev = [F.frob_vec(row) for row in A_list[prev]]  # m0 x d, full row rank m0
        rhs = ff_mat_mul(F, A_list[i], P)  # m0 x d
        # Pick m0 independent columns of fA_prev
        fA_T = [[fA_prev[r0][c0] for r0 in range(m0)] for c0 in range(d)]
        _, piv_cols = ff_rref(F, fA_prev, d)
        assert len(piv_cols) == m0
        sub_lhs = [[fA_prev[r0][c0] for c0 in piv_cols] for r0 in range(m0)]
        sub_rhs = [[rhs[r0][c0] for c0 in piv_cols] for r0 in range(m0)]
        Mi = ff_mat_mul(F, sub_rhs, ff_mat_inv(F, sub_lhs))
        # Verify Mi * fA_prev == rhs on ALL d columns
        assert ff_mat_mul(F, Mi, fA_prev) == rhs
        M_list.append(Mi)
    # Build block cyclic matrix B_tilde ((f*m0) x (f*m0)) for tilde_psi:
    # (y_0, ..., y_{f-1}) -> (M_0 frob(y_{f-1}), M_1 frob(y_0), ..., M_{f-1} frob(y_{f-2}))
    # Compute P_new (d_new x d_new) such that P_new * frob(Q) = Q * B_tilde
    fQ = [F.frob_vec(row) for row in Q]  # d_new x (f*m0), full row rank d_new
    QB = [[F.zero] * (f * m0) for _ in range(d_new)]
    for i in range(f):
        prev = (i - 1) % f
        Q_i = [[Q[r0][i * m0 + c0] for c0 in range(m0)] for r0 in range(d_new)]
        prod = ff_mat_mul(F, Q_i, M_list[i])  # d_new x m0
        for r0 in range(d_new):
            for c0 in range(m0):
                QB[r0][prev * m0 + c0] = prod[r0][c0]
    _, piv_cols_Q = ff_rref(F, fQ, f * m0)
    assert len(piv_cols_Q) == d_new
    sub_fQ = [[fQ[r0][c0] for c0 in piv_cols_Q] for r0 in range(d_new)]
    sub_QB = [[QB[r0][c0] for c0 in piv_cols_Q] for r0 in range(d_new)]
    P_new = ff_mat_mul(F, sub_QB, ff_mat_inv(F, sub_fQ))
    # Verify exact descent: P_new * frob(Q) == Q * B_tilde on all f*m0 columns
    assert ff_mat_mul(F, P_new, fQ) == QB
    # Verify psi_Y^f == id_Y
    cur = [[F.one if r0 == c0 else F.zero for c0 in range(d_new)] for r0 in range(d_new)]
    for _ in range(f):
        fcur = [F.frob_vec(row) for row in cur]
        cur = ff_mat_mul(F, P_new, fcur)
    eye_new = [[F.one if r0 == c0 else F.zero for c0 in range(d_new)] for r0 in range(d_new)]
    assert cur == eye_new
    return d_new, W_list, P_new


def verify_balanced_ff(F, d, W_list):
    """Verify balancedness in BOTH orientations from EVERY starting index over F_{p^f}."""
    f = F.f
    m = len(W_list[0])
    # Pairwise disjointness
    for i in range(f):
        for j in range(i + 1, f):
            assert len(ff_meet(F, W_list[i], W_list[j], d)) == 0
    if m == 0:
        return
    period = d // gcd(d, m)
    for direction in (1, -1):
        for start in range(f):
            S = []
            for step in range(1, period + 1):
                idx = (start + direction * (step - 1)) % f
                W = W_list[idx]
                sum_b = ff_sum_basis(F, S, W, d)
                assert len(sum_b) == min(d, len(S) + m)
                if len(S) + m < d:
                    S = sum_b
                else:
                    S = ff_meet(F, S, W, d)
                assert len(S) == (step * m) % d
            assert len(S) == 0


def descend_plane_to_standard_frob(F, d, W0, P):
    """Galois descent: express W0 in an F_p-basis of Y^psi so psi becomes coordinate Frobenius."""
    basis = ff_semilinear_solve_fixed(F, P)
    assert len(basis) == d
    # Matrix B has columns = basis vectors (d x d), invertible over F
    B = [[basis[col][row] for col in range(d)] for row in range(d)]
    B_inv = ff_mat_inv(F, B)
    # Express W0 in basis B: w_std = B_inv * w
    W0_std = [ff_mat_vec(F, B_inv, w) for w in W0]
    W0_rref, _ = ff_rref(F, W0_std, d)
    assert len(W0_rref) == len(W0)
    return W0_rref, B, B_inv


# ---------------------------------------------------------------------------
# 3. Exact unramified p-adic ring U / p^N U and lattice recursion
# ---------------------------------------------------------------------------

class UnramifiedRing:
    """Exact arithmetic in U / p^N U = (Z / p^N Z)[T] / (g(T)) with Hensel-lifted Frobenius."""

    def __init__(self, p, g, N):
        self.p = p
        self.f = len(g) - 1
        self.N = N
        self.mod = p ** N
        self.g = [c % self.mod for c in g]
        self.F = FiniteField(p, [c % p for c in g])
        self.zero = tuple([0] * self.f)
        self.one = tuple([1] + [0] * (self.f - 1))
        # Hensel-lift Frobenius image of T: alpha = T^p mod p, g(alpha) = 0 mod p^N
        t_poly = [0, 1] + [0] * (self.f - 2)
        alpha = tuple(poly_pow_mod(t_poly, p, [c % p for c in g], p))
        g_prime = [(i * g[i]) % self.mod for i in range(1, len(g))]
        for _ in range(N.bit_length() + 2):
            val = self.eval_poly(self.g, alpha)
            if val == self.zero:
                break
            dval = self.eval_poly(g_prime, alpha)
            alpha = self.sub(alpha, self.mul(val, self.inv_unit(dval)))
        assert self.eval_poly(self.g, alpha) == self.zero
        # Precompute sigma(T^i) = alpha^i mod (p^N, g)
        self.sigma_basis = [self.one]
        cur = self.one
        for _ in range(1, self.f):
            cur = self.mul(cur, alpha)
            self.sigma_basis.append(cur)
        # Verify sigma^f(T) == T mod p^N
        x = tuple(t_poly)
        for _ in range(self.f):
            x = self.sigma(x)
        assert x == tuple(t_poly)

    def eval_poly(self, coeffs, x):
        acc = self.zero
        for c in reversed(coeffs):
            acc = self.mul(acc, x)
            if c % self.mod:
                acc = self.add(acc, tuple([c % self.mod] + [0] * (self.f - 1)))
        return acc

    def add(self, a, b):
        m = self.mod
        return tuple((x + y) % m for x, y in zip(a, b))

    def sub(self, a, b):
        m = self.mod
        return tuple((x - y) % m for x, y in zip(a, b))

    def neg(self, a):
        m = self.mod
        return tuple((-x) % m for x in a)

    def mul(self, a, b):
        if a == self.zero or b == self.zero:
            return self.zero
        return tuple(poly_mul_mod(a, b, self.g, self.mod))

    def scalar_p_pow(self, k):
        if k >= self.N:
            return self.zero
        return tuple([(self.p ** k) % self.mod] + [0] * (self.f - 1))

    def val(self, a):
        """p-adic valuation in {0, 1, ..., N}."""
        if a == self.zero:
            return self.N
        p = self.p
        v = self.N
        for c in a:
            if c:
                vc = 0
                x = c
                while x % p == 0:
                    x //= p
                    vc += 1
                if vc < v:
                    v = vc
                    if v == 0:
                        return 0
        return v

    def div_p_pow(self, a, k):
        """Divide a (known divisible by p^k) by p^k; returns representative mod p^N."""
        if k == 0:
            return a
        pk = self.p ** k
        return tuple((c // pk) % self.mod for c in a)

    def inv_unit(self, u):
        assert self.val(u) == 0
        # Invert mod p in FiniteField, then Newton-lift
        u_mod_p = tuple(c % self.p for c in u)
        w = self.F.inv(u_mod_p)
        two = tuple([2 % self.mod] + [0] * (self.f - 1))
        for _ in range(self.N.bit_length() + 2):
            prod = self.mul(u, w)
            if prod == self.one:
                break
            w = self.mul(w, self.sub(two, prod))
        assert self.mul(u, w) == self.one
        return w

    def sigma(self, a):
        m = self.mod
        res = [0] * self.f
        for c, sb in zip(a, self.sigma_basis):
            if c:
                for j in range(self.f):
                    res[j] = (res[j] + c * sb[j]) % m
        return tuple(res)

    def sigma_vec(self, v):
        return [self.sigma(x) for x in v]


def ring_hnf(R, rows, ncols, col_order=None):
    """Exact Hermite-style row reduction over local PIR U/p^N U."""
    if col_order is None:
        col_order = list(range(ncols))
    M = [list(r) for r in rows]
    m = len(M)
    piv_row = 0
    for col in col_order:
        if piv_row >= m:
            break
        # Find row >= piv_row with minimum valuation in column `col`
        best_r = -1
        best_v = R.N
        for r in range(piv_row, m):
            vr = R.val(M[r][col])
            if vr < best_v:
                best_v = vr
                best_r = r
                if best_v == 0:
                    break
        if best_v >= R.N:
            continue
        M[piv_row], M[best_r] = M[best_r], M[piv_row]
        # Scale pivot row by inverse of unit part so pivot entry becomes p^{best_v}
        u = R.div_p_pow(M[piv_row][col], best_v)
        u_inv = R.inv_unit(u)
        M[piv_row] = [R.mul(a, u_inv) for a in M[piv_row]]
        # Eliminate column `col` in all rows > piv_row
        for r in range(piv_row + 1, m):
            vr = R.val(M[r][col])
            if vr >= R.N:
                continue
            # M[r][col] = p^{vr} * ur = (p^{vr - best_v} * ur) * p^{best_v}
            q = R.div_p_pow(M[r][col], best_v)
            M[r] = [R.sub(a, R.mul(q, b)) for a, b in zip(M[r], M[piv_row])]
        piv_row += 1
    return [r for r in M if any(x != R.zero for x in r)]


def ring_snf_valuations(R, matrix):
    """Compute exact Smith Normal Form p-adic valuations (in 0..N) of matrix over U/p^N U."""
    M = [list(r) for r in matrix]
    if not M:
        return []
    nrows = len(M)
    ncols = len(M[0])
    vals = []
    k = 0
    while k < nrows and k < ncols:
        # Find entry with minimum valuation in submatrix [k:, k:]
        best_v = R.N
        bi, bj = -1, -1
        for i in range(k, nrows):
            for j in range(k, ncols):
                v = R.val(M[i][j])
                if v < best_v:
                    best_v = v
                    bi, bj = i, j
                    if best_v == 0:
                        break
            if best_v == 0:
                break
        if best_v >= R.N:
            break
        M[k], M[bi] = M[bi], M[k]
        for i in range(nrows):
            M[i][k], M[i][bj] = M[i][bj], M[i][k]
        # Normalize pivot to p^{best_v}
        u = R.div_p_pow(M[k][k], best_v)
        u_inv = R.inv_unit(u)
        M[k] = [R.mul(a, u_inv) for a in M[k]]
        # Clear row k and col k
        for i in range(k + 1, nrows):
            if R.val(M[i][k]) < R.N:
                q = R.div_p_pow(M[i][k], best_v)
                for j in range(k, ncols):
                    M[i][j] = R.sub(M[i][j], R.mul(q, M[k][j]))
        for j in range(k + 1, ncols):
            if R.val(M[k][j]) < R.N:
                M[k][j] = R.zero
        vals.append(best_v)
        k += 1
    return sorted(vals)


def ring_mat_mul(R, A, B):
    m = len(A)
    k = len(B)
    n = len(B[0]) if k else 0
    out = []
    for i in range(m):
        row = []
        for j in range(n):
            acc = R.zero
            for t in range(k):
                if A[i][t] != R.zero and B[t][j] != R.zero:
                    acc = R.add(acc, R.mul(A[i][t], B[t][j]))
            row.append(acc)
        out.append(row)
    return out


def ring_mat_inv(R, M):
    n = len(M)
    aug = [list(M[i]) + [R.one if i == j else R.zero for j in range(n)] for i in range(n)]
    # Forward elimination
    for col in range(n):
        piv = -1
        for r in range(col, n):
            if R.val(aug[r][col]) == 0:
                piv = r
                break
        assert piv != -1
        aug[col], aug[piv] = aug[piv], aug[col]
        u_inv = R.inv_unit(aug[col][col])
        aug[col] = [R.mul(a, u_inv) for a in aug[col]]
        for r in range(n):
            if r != col and aug[r][col] != R.zero:
                fac = aug[r][col]
                aug[r] = [R.sub(a, R.mul(fac, b)) for a, b in zip(aug[r], aug[col])]
    return [row[n:] for row in aug]


def lift_saturated_plane(R, W0_rref, d):
    """Lift rref basis W0_rref over F_{p^f} to a saturated rank-r submodule A_0 <= U^d.

    Returns (A0_rows, P, P_inv) where P = [A0; C0] in GL_d(U) (rows = basis of L = U^d).
    """
    r = len(W0_rref)
    A0 = [[tuple(c % R.mod for c in entry) for entry in row] for row in W0_rref]
    # Find pivot columns of W0_rref
    piv_cols = []
    for row in W0_rref:
        for j, x in enumerate(row):
            if x != R.F.zero:
                piv_cols.append(j)
                break
    assert len(piv_cols) == r
    piv_set = set(piv_cols)
    # Complete A0 to a GL_d(U) basis P (rows = A0 followed by standard basis on non-pivot cols)
    P = list(A0)
    for j in range(d):
        if j not in piv_set:
            ej = [R.one if c == j else R.zero for c in range(d)]
            P.append(ej)
    # Verify P is unimodular over U/p^N U (proving A0 is saturated with zero torsion!)
    P_inv = ring_mat_inv(R, P)
    # Also verify SNF valuations of A0 are all 0
    assert ring_snf_valuations(R, A0) == [0] * r
    return A0, P, P_inv


def run_padic_lattice_recursion(R, A0, P, P_inv, d, steps):
    """Run exact lattice recursion B_{a+1} = sigma(B_a + p^{-1}(B_a cap W)) over U/p^N U.

    Stores M_a = p^M B_a inside L = U^d (with M = steps, N >= steps + 2).
    Zero precision loss because p^{M+1} L / p = p^M L <= p^M B_a.
    Returns list of dicts per step a = 0..steps with pole_orders, s_a, Q_a, T_h.
    """
    r = len(A0)
    M = steps
    assert R.N >= M + 2
    pM = R.scalar_p_pow(M)
    # Basis rows of p^M * L (standard coordinates)
    L_scaled = [[pM if i == j else R.zero for j in range(d)] for i in range(d)]
    B_rows = list(L_scaled)  # p^M B_0 = p^M L
    col_order = list(range(r, d)) + list(range(r))  # non-W coordinates first

    history = []
    for a in range(steps + 1):
        # Compute exact elementary divisors of p^M B_a inside L:
        # Since L <= B_a <= p^{-M} L, SNF valuations v_i of p^M B_a satisfy lambda_i = M - v_i.
        snf_v = ring_snf_valuations(R, B_rows)
        assert len(snf_v) == d
        pole_orders = sorted([M - v for v in snf_v], reverse=True)
        assert all(lam >= 0 for lam in pole_orders)
        assert sum(pole_orders) == a * r

        # Express B_rows in P-basis (rows * P_inv): first r coords are A_0, last d-r are C_0
        B_in_P = ring_mat_mul(R, B_rows, P_inv)
        H_P = ring_hnf(R, B_in_P, d, col_order=col_order)
        # Rows whose last d-r coordinates are all zero generate p^M A_a = p^M (B_a cap W)
        A_in_P = [row for row in H_P if all(row[j] == R.zero for j in range(r, d))]
        A_first_r = [row[:r] for row in A_in_P]
        snf_A = ring_snf_valuations(R, A_first_r)
        assert len(snf_A) == r
        mu_orders = sorted([M - v for v in snf_A], reverse=True)
        assert all(mu >= 0 for mu in mu_orders)
        s_a = sum(mu_orders)
        Q_a = sum(lam * (lam - 1) // 2 for lam in pole_orders)
        # Pole tails T_h(B_a) for h = 1..max(pole_orders, 1)
        T_h = {}
        max_lam = pole_orders[0] if pole_orders else 0
        for h in range(1, max(max_lam, 1) + 2):
            T_h[h] = sum(max(lam - h, 0) for lam in pole_orders)
        history.append({
            "a": a,
            "pole_orders": pole_orders,
            "mu_orders": mu_orders,
            "s_a": s_a,
            "Q_a": Q_a,
            "T_h": T_h,
        })
        if a == steps:
            break
        # Form p^{-1}(p^M A_a) = p^{M-1} A_a: every entry in A_in_P is divisible by p (since a < M)
        A_div_p_in_P = []
        for row in A_in_P:
            assert all(R.val(x) >= 1 for x in row)
            A_div_p_in_P.append([R.div_p_pow(x, 1) for x in row])
        # Map back to standard coordinates (multiply on right by P)
        A_div_p_std = ring_mat_mul(R, A_div_p_in_P, P)
        # Next lattice: sigma(B_a + p^{-1} A_a), include L_scaled to ensure exact mod p^M absorption
        combined = B_rows + A_div_p_std + L_scaled
        sig_comb = [R.sigma_vec(row) for row in combined]
        B_rows = ring_hnf(R, sig_comb, d)
    return history


def compute_Ej_from_history(p, f, m, history, depth):
    total = 0
    for a in range(1, depth + 1):
        w = 1 if a == depth else (p - 1) * (p ** (depth - a - 1))
        total += w * (a * m - history[a]["s_a"])
    return f * total


# ---------------------------------------------------------------------------
# 4. Positive verification suites
# ---------------------------------------------------------------------------

def suite_1_descent_and_blocks():
    checks = 0
    # 1a. Exhaustive descent, invariant, Farey determinant, r116 vs r120 vs Four.md
    for f in range(4, 10):
        for m in range(1, 16):
            for n in range(2 * m, f * m + 4):
                D = disc(f, n, m)
                if D <= 0:
                    continue
                # Discriminant identity
                assert D == (n - 2 * m) * (n - (f - 2) * m) + (4 - f) * m * m
                assert n > (f - 2) * m and n > 2 * m
                if n < (f - 1) * m:
                    n1, m1 = f * m - n, (f - 1) * m - n
                    assert disc(f, n1, m1) == D
                    assert 0 < m1 < m and 2 * m1 < n1 < n
                bl = blocks_r116(f, n, m)
                assert sum(d for d, _ in bl) == n
                assert sum(r for _, r in bl) == m
                for d, r in bl:
                    assert d >= 2 * r >= 0
                    if n < (f - 1) * m:
                        assert (f - 2) * r <= d <= (f - 1) * r
                # Distinct block types: at most 2, and Farey neighbors (det = +-1)
                uniq = sorted(set(bl))
                assert 1 <= len(uniq) <= 2
                if len(uniq) == 2:
                    (d1, r1), (d2, r2) = uniq
                    assert abs(d1 * r2 - d2 * r1) == 1
                # Compare r116 vs r120
                bl120 = []
                for d, r, c in blocks_r120(f, n, m):
                    bl120.extend([(d, r)] * c)
                assert sorted(bl120) == sorted(bl)
                # Compare r116 vs Four.md at f = 4
                if f == 4:
                    assert sorted(blocks_four(n, m)) == sorted(bl)
                # Verify divmod cost == tail sum cost for a = 1..2*f
                for a in range(1, 2 * f + 1):
                    c1 = sum(block_cost_divmod(d, r, a) for d, r in bl)
                    c2 = sum(block_cost_tails(d, r, a) for d, r in bl)
                    assert c1 == c2
                checks += 1

    # 1b. Boundary equality characterization n^2 = f*m*(n-m) <=> f=4 and n=2m
    for f in range(1, 25):
        for m in range(1, 35):
            for n in range(2 * m, f * m + 2):
                eq = (n * n == f * m * (n - m))
                assert eq == (f == 4 and n == 2 * m)
    checks += 1

    # 1c. Worked examples from Maximum.md:18, Reflection.md:17, Balance.md:14,58
    assert max_Ej_formula(2, 5, 27, 11, 4) == 650
    assert blocks_r116(5, 11, 3) == [(11, 3)]
    assert sorted(blocks_r116(5, 19, 5)) == [(4, 1), (15, 4)]
    assert sorted(blocks_r116(5, 26, 7)) == [(11, 3), (15, 4)]
    # Balance.md:58 strict case f=3, n=5, m=2, j=4 (exact max = naive bound - 1)
    naive_P = [block_cost_divmod(5, 2, a) for a in range(1, 6)]
    for p in (2, 3, 5):
        naive_E4 = 0
        for a in range(1, 5):
            w = 1 if a == 4 else (p - 1) * (p ** (3 - a))
            naive_E4 += w * (2 * a - naive_P[a] + naive_P[a - 1])
        assert max_Ej_formula(p, 3, 5, 2, 4) == 3 * (naive_E4 - 1)
    # Balance.md:14 j=2 formula for f=1,2,3
    for p in (2, 3, 5):
        assert max_Ej_formula(p, 1, 5, 2, 2) == 0
        assert max_Ej_formula(p, 2, 5, 2, 2) == 2 * (p * 2)
        assert max_Ej_formula(p, 3, 5, 2, 2) == 3 * ((p - 1) * 2 + min(4, 3))
    checks += 1
    return checks


def gauss_binom_2(d, k):
    num = 1
    den = 1
    for i in range(k):
        num *= (1 << (d - i)) - 1
        den *= (1 << (i + 1)) - 1
    assert num % den == 0
    return num // den


def subspace_profile_F2(F, d, W0):
    """Exact {(dim V, dim(V_F cap W0))} over ALL F_2-subspaces V <= F_2^d (checked by Gaussian binomial)."""
    assert F.p == 2 and d <= 6
    pairs = {(0, 0)}

    def gen_rref(k, start_col, cur_rows, counter):
        if len(cur_rows) == k:
            counter[0] += 1
            V_F = [[F.one if ((row >> c) & 1) else F.zero for c in range(d)] for row in cur_rows]
            meet_dim = len(ff_meet(F, V_F, W0, d))
            pairs.add((k, meet_dim))
            return
        rem = k - len(cur_rows)
        for pcol in range(start_col, d - rem + 1):
            if any((r >> pcol) & 1 for r in cur_rows):
                continue
            free_cols = [c for c in range(pcol + 1, d)]
            for mask in range(1 << len(free_cols)):
                row = 1 << pcol
                for idx, fc in enumerate(free_cols):
                    if (mask >> idx) & 1:
                        row |= (1 << fc)
                gen_rref(k, pcol + 1, cur_rows + [row], counter)

    for k in range(1, d + 1):
        cnt = [0]
        gen_rref(k, 0, [], cnt)
        assert cnt[0] == gauss_binom_2(d, k)
    return pairs


def eval_F_from_profile(profile, a, h):
    return max(a * r - h * d for d, r in profile)


def suite_2_universal_pairs_and_systems():
    checks = 0
    # 2a. Universal pair verification across parameter grid
    for f in range(4, 9):
        for m in range(1, 10):
            for n in range(2 * m, f * m + 3):
                if disc(f, n, m) <= 0:
                    continue
                bl = blocks_r116(f, n, m)
                for h in range(1, 6):
                    for a in range(1, f * h + 2):
                        x, y = universal_pair(f, n, m, a, h)
                        assert x >= 2 * y >= 0
                        # Check OrbitDescent support inequality
                        assert 2 * (x - y) <= (f - 1) * x - f * y and 0 <= x - y
                        rhs = sum(max(a * r - h * d, 0) for d, r in bl)
                        assert x * m - y * n == rhs
                checks += 1

    # 2b. Direct check of universal pairs & transfer inequality on actual cyclic F_{2^4}-systems
    # including non-spanning, degenerate, above-half-rank, and lifted block systems!
    F4 = FiniteField(2, [1, 1, 0, 0, 1])  # F_{16}, g(T) = T^4 + T + 1
    t = (0, 1, 0, 0)
    t2 = F4.mul(t, t)
    t3 = F4.mul(t2, t)
    t5 = F4.mul(t3, t2)
    z0, z1 = F4.zero, F4.one

    test_systems = [
        # (name, d_sys, W0_basis)
        ("non-spanning_line_in_dim5", 5, [[z1, t, t2, z0, z0]]),
        ("degenerate_rational_plane_dim4", 4, [[z1, z0, z0, z0], [z0, z1, z0, z0]]),
        ("above_half_rank_dim4_rank3", 4, [[z1, z0, z0, t], [z0, z1, z0, t2], [z0, z0, z1, t3]]),
        ("mixed_dim5_rank2_lifted_A2", 5, None),  # filled from actual Galois descent below!
        ("non-spanning_rank2_dim5", 5, [[z1, t, z0, z0, z0], [z0, z0, z1, t5, z0]]),
    ]
    # Build actual descended A2 = (5, 2) over F_{16}
    P0 = [[z1]]
    d1, U1, P1 = ff_quotient_lift(F4, 1, [[] for _ in range(4)], P0)
    d2, U2, P2 = ff_quotient_lift(F4, d1, U1, P1)
    assert (d2, len(U2[0])) == (5, 2)
    W_A2_std, _, _ = descend_plane_to_standard_frob(F4, d2, U2[0], P2)
    test_systems[3] = ("mixed_dim5_rank2_lifted_A2", 5, W_A2_std)

    # Collect universal pairs from diverse positive-discriminant numerical inputs at f=4
    num_inputs = [(4, 1), (5, 1), (3, 1), (7, 2), (5, 2), (8, 3), (7, 3), (11, 4)]
    for name, d_sys, W0 in test_systems:
        W0_rref, _ = ff_rref(F4, W0, d_sys)
        m_sys = len(W0_rref)
        # Build conjugates W_i = frob^i(W0) and actual kernel system Z
        W_conj = [W0_rref]
        for _ in range(3):
            W_conj.append([F4.frob_vec(v) for v in W_conj[-1]])
        # Sum map Sigma: oplus_{i=0}^3 W_i -> F^{d_sys} (size d_sys x 4*m_sys)
        cols = [v for Wi in W_conj for v in Wi]  # 4*m_sys vectors of length d_sys
        sigma_mat = [[cols[c][r0] for c in range(4 * m_sys)] for r0 in range(d_sys)]
        Z_basis = ff_nullspace(F4, sigma_mat, 4 * m_sys)
        N_Z = len(Z_basis)
        assert N_Z >= 4 * m_sys - d_sys
        # Compute U_0 = ker(pi_0: Z -> W_0) inside Z
        proj0_rows = [[Z_basis[c][r0] for c in range(N_Z)] for r0 in range(m_sys)]
        U0_Z = ff_nullspace(F4, proj0_rows, N_Z)
        M_Z = len(U0_Z)
        assert M_Z >= N_Z - m_sys

        # Compute exact profile of (X, W0) over all F_2-subspaces
        prof_X = subspace_profile_F2(F4, d_sys, W0_rref)

        # When 0 < N_Z <= 6, also descend (Z, psi_Z, U0_Z) and compute exact profile of Z!
        prof_Z = None
        if 0 < N_Z <= 6:
            # Induced cyclic shift on coords of oplus_{i=0}^3 W_i:
            # Basis of W_i is frob^i(W0), so frob maps the c-th basis vector of W_i to the c-th basis vector of W_{i+1}.
            # Thus psi_Z(v_0, v_1, v_2, v_3) = (frob(v_3), frob(v_0), frob(v_1), frob(v_2)) in block coordinates!
            # Solve Z_mat * P_Z = shifted_frob(Z_mat) where Z_mat (4*m_sys x N_Z) has columns Z_basis
            Z_mat = [[Z_basis[c][r0] for c in range(N_Z)] for r0 in range(4 * m_sys)]
            fZ_shifted = []
            for i in range(4):
                prev = (i - 1) % 4
                for j in range(m_sys):
                    fZ_shifted.append(F4.frob_vec(Z_mat[prev * m_sys + j]))
            # Find N_Z independent rows of Z_mat
            Z_T = [list(b) for b in Z_basis]  # N_Z x (4*m_sys)
            _, piv_rows = ff_rref(F4, Z_T, 4 * m_sys)
            assert len(piv_rows) == N_Z
            sub_Z = [[Z_mat[r0][c0] for c0 in range(N_Z)] for r0 in piv_rows]
            sub_rhs = [[fZ_shifted[r0][c0] for c0 in range(N_Z)] for r0 in piv_rows]
            P_Z = ff_mat_mul(F4, ff_mat_inv(F4, sub_Z), sub_rhs)
            assert ff_mat_mul(F4, Z_mat, P_Z) == fZ_shifted
            # Note: psi_Z(Z_mat * c) = shifted_frob(Z_mat * c) = fZ_shifted * frob(c) = Z_mat * P_Z * frob(c)
            U0_Z_std, _, _ = descend_plane_to_standard_frob(F4, N_Z, U0_Z, P_Z)
            prof_Z = subspace_profile_F2(F4, N_Z, U0_Z_std)

        # Verify universal pairs AND transfer inequality against exact F_{X,W}(a, h)
        for h in range(1, 5):
            for a in range(1, 4 * h + 2):
                F_exact = eval_F_from_profile(prof_X, a, h)
                for n_num, m_num in num_inputs:
                    x, y = universal_pair(4, n_num, m_num, a, h)
                    assert F_exact >= x * m_sys - y * d_sys, (name, a, h, n_num, m_num)
                if prof_Z is not None and 4 * h - a >= 0 and 3 * h - a >= 0:
                    F_Z_exact = eval_F_from_profile(prof_Z, 4 * h - a, 3 * h - a)
                    assert F_exact >= F_Z_exact, (name, a, h, F_exact, F_Z_exact)
                # For the exact A2 = (5, 2) witness, F_exact must EQUAL the block sum!
                if name == "mixed_dim5_rank2_lifted_A2":
                    assert F_exact == max(0, 2 * a - 5 * h)
        checks += 1
    return checks


def suite_3_quotient_and_galois_descent():
    checks = 0
    # Test both p | f and p nmid f: (2,4), (2,5), (3,4), (2,6)
    configs = [
        (2, [1, 1, 0, 0, 1], 14),          # F_{16}, p=2 | f=4
        (2, [1, 0, 1, 0, 0, 1], 16),       # F_{32}, p=2 nmid f=5
        (3, [2, 1, 0, 0, 1], 12),          # F_{81}, p=3 nmid f=4
        (2, [1, 1, 0, 0, 0, 0, 1], 25),    # F_{64}, p=2 | f=6
    ]
    for p, g, max_dim in configs:
        F = FiniteField(p, g)
        f = F.f
        # Initial block 1: (1, 0) with P = [1]
        P_10 = [[F.one]]
        U_10 = [[] for _ in range(f)]
        # Initial block 2: (f, 1) coordinate lines with cyclic shift matrix P_f1
        P_f1 = [[F.one if r0 == (c0 + 1) % f else F.zero for c0 in range(f)] for r0 in range(f)]
        U_f1 = [[[F.one if j == i else F.zero for j in range(f)]] for i in range(f)]

        for init_d, init_U, init_P in [(1, U_10, P_10), (f, U_f1, P_f1)]:
            d, U_list, P = init_d, init_U, init_P
            while True:
                verify_balanced_ff(F, d, U_list)
                # Explicit Galois descent to standard Frobenius basis
                W0_std, B, _ = descend_plane_to_standard_frob(F, d, U_list[0], P)
                # Check standard-Frobenius conjugates are also balanced in both orientations
                W_std_conj = [W0_std]
                for _ in range(f - 1):
                    W_std_conj.append([F.frob_vec(v) for v in W_std_conj[-1]])
                verify_balanced_ff(F, d, W_std_conj)
                # Verify next lift dimension
                r = len(U_list[0])
                d_next = f * (d - r) - d
                checks += 1
                if d_next > max_dim:
                    break
                d, U_list, P = ff_quotient_lift(F, d, U_list, P)
    return checks


def direct_sum_planes(F, blocks_std):
    """Form direct sum of standard-Frobenius planes [(d_k, W0_k), ...]."""
    tot_d = sum(d for d, _ in blocks_std)
    W_all = []
    offset = 0
    for d, W0 in blocks_std:
        for v in W0:
            row = [F.zero] * offset + list(v) + [F.zero] * (tot_d - offset - d)
            W_all.append(row)
        offset += d
    return tot_d, W_all


def build_std_block(F, base_kind, lift_count):
    """Build standard-Frobenius descended block over F_{p^f} by lifting base_kind lift_count times."""
    f = F.f
    if base_kind == "1_0":
        d, U, P = 1, [[] for _ in range(f)], [[F.one]]
    elif base_kind == "f_1":
        d = f
        P = [[F.one if r0 == (c0 + 1) % f else F.zero for c0 in range(f)] for r0 in range(f)]
        U = [[[F.one if j == i else F.zero for j in range(f)]] for i in range(f)]
    else:
        raise ValueError(base_kind)
    for _ in range(lift_count):
        d, U, P = ff_quotient_lift(F, d, U, P)
    W0_std, _, _ = descend_plane_to_standard_frob(F, d, U[0], P)
    return d, W0_std


def suite_4_padic_lattice_and_saturation():
    checks = 0

    # --- 4a. p=2, f=4 (p | f): single blocks (8,3), (5,2), multi-block (11,4)=(8,3)+(3,1), and dual (11,7) ---
    g4 = [1, 1, 0, 0, 1]  # T^4 + T + 1
    F4 = FiniteField(2, g4)
    d_31, W_31 = build_std_block(F4, "1_0", 1)
    d_52, W_52 = build_std_block(F4, "1_0", 2)
    d_83, W_83 = build_std_block(F4, "f_1", 1)
    assert (d_31, len(W_31)) == (3, 1)
    assert (d_52, len(W_52)) == (5, 2)
    assert (d_83, len(W_83)) == (8, 3)

    d_11_4, W_11_4 = direct_sum_planes(F4, [(d_83, W_83), (d_31, W_31)])
    # Dual plane W_11_7 = W_11_4^perp (rank 7 in dim 11)
    W_11_7 = ff_nullspace(F4, W_11_4, d_11_4)
    W_11_7, _ = ff_rref(F4, W_11_7, d_11_4)
    assert len(W_11_7) == 7

    R4 = UnramifiedRing(2, g4, 12)
    f4_cases = [
        ("f4_block_5_2", d_52, W_52, 2, 7, [(5, 2)]),
        ("f4_block_8_3", d_83, W_83, 3, 9, [(8, 3)]),
        ("f4_multiblock_11_4", d_11_4, W_11_4, 4, 9, [(8, 3), (3, 1)]),
        ("f4_dual_11_7", d_11_4, W_11_7, 7, 9, [(8, 3), (3, 1)]),
    ]
    for name, d, W_std, rank, steps, expected_blocks in f4_cases:
        A0, P, P_inv = lift_saturated_plane(R4, W_std, d)
        hist = run_padic_lattice_recursion(R4, A0, P, P_inv, d, steps)
        m = min(rank, d - rank)
        for a in range(steps):
            # Exact equality in layer-cost increment Q(B_{a+1}) - Q(B_a) == s_a
            # (for dual rank > d/2, we check E_j and projected length equality!)
            if rank == m:
                assert hist[a + 1]["Q_a"] - hist[a]["Q_a"] == hist[a]["s_a"], (name, a)
                # Exact pole-tail equality T_h(B_{a+1}) == sum_{(D,R)} max(0, (a+1)*R - h*D)
                for h, th_val in hist[a + 1]["T_h"].items():
                    exp_th = sum(max(0, (a + 1) * rb - h * db) for db, rb in expected_blocks)
                    assert th_val == exp_th, (name, a + 1, h, th_val, exp_th)
        # Verify E_j(W) == maximum(2, 4, d, rank, j) simultaneously at ALL depths j = 0..steps
        for j in range(steps + 1):
            ej = compute_Ej_from_history(2, 4, rank, hist, j)
            assert ej == max_Ej_formula(2, 4, d, rank, j), (name, j, ej)
        checks += 1

    # --- 4b. p=2, f=5: single block (11,3) (Reflection.md:17) & multi-block (19,5) = (15,4)+(4,1) ---
    g5 = [1, 0, 1, 0, 0, 1]  # T^5 + T^2 + 1
    F5 = FiniteField(2, g5)
    d_41, W_41 = build_std_block(F5, "1_0", 1)
    d_11_3, W_11_3 = build_std_block(F5, "1_0", 2)
    d_15_4, W_15_4 = build_std_block(F5, "f_1", 1)
    assert (d_41, len(W_41)) == (4, 1)
    assert (d_11_3, len(W_11_3)) == (11, 3)
    assert (d_15_4, len(W_15_4)) == (15, 4)
    d_19_5, W_19_5 = direct_sum_planes(F5, [(d_15_4, W_15_4), (d_41, W_41)])

    R5 = UnramifiedRing(2, g5, 11)
    for name, d, W_std, rank, steps, expected_blocks in [
        ("f5_block_11_3", d_11_3, W_11_3, 3, 8, [(11, 3)]),
        ("f5_multiblock_19_5", d_19_5, W_19_5, 5, 8, [(15, 4), (4, 1)]),
    ]:
        A0, P, P_inv = lift_saturated_plane(R5, W_std, d)
        hist = run_padic_lattice_recursion(R5, A0, P, P_inv, d, steps)
        for a in range(steps):
            assert hist[a + 1]["Q_a"] - hist[a]["Q_a"] == hist[a]["s_a"], (name, a)
            for h, th_val in hist[a + 1]["T_h"].items():
                exp_th = sum(max(0, (a + 1) * rb - h * db) for db, rb in expected_blocks)
                assert th_val == exp_th, (name, a + 1, h, th_val, exp_th)
        for j in range(steps + 1):
            ej = compute_Ej_from_history(2, 5, rank, hist, j)
            assert ej == max_Ej_formula(2, 5, d, rank, j), (name, j, ej)
        checks += 1

    # --- 4c. Direct integral saturation of quotient Y_U and inverse integral kernel Z_U over U/p^N U ---
    # Check 1: Direct integral quotient of saturated lifted (4, 1) at f=5 -> Y_U of rank 11
    R5_sat = UnramifiedRing(2, g5, 6)
    A0_41, P_41, P_inv_41 = lift_saturated_plane(R5_sat, W_41, 4)
    # Build f=5 conjugates U_{i,U} = sigma^i(A0_41) <= U^4 and annihilators (rank 3 x 4 over U)
    ann_blocks = []
    cur_A = A0_41
    for _ in range(5):
        # Complete cur_A (1 x 4) to GL_4(U); rows 1..3 of P_cur_inv^T are exact annihilators over U
        piv_col = next(j for j in range(4) if R5_sat.val(cur_A[0][j]) == 0)
        P_cur = [cur_A[0]] + [[R5_sat.one if j == c else R5_sat.zero for j in range(4)] for c in range(4) if c != piv_col]
        P_cur_inv = ring_mat_inv(R5_sat, P_cur)
        # Columns 1..3 of P_cur_inv are annihilators of cur_A[0]
        ann_i = [[P_cur_inv[row][col] for row in range(4)] for col in range(1, 4)]
        ann_blocks.append(ann_i)
        cur_A = [R5_sat.sigma_vec(row) for row in cur_A]
    # Delta_U: U^4 -> oplus_{i=0}^4 (U^4/U_{i,U}) = U^{15}, matrix is 15 x 4
    Delta_U = [row for ann in ann_blocks for row in ann]
    # Y_U is torsion-free iff SNF valuations of Delta_U are ALL 0!
    assert ring_snf_valuations(R5_sat, Delta_U) == [0, 0, 0, 0]
    # W_{0, U} is saturated in Y_U iff [Delta_U | e_0, e_1, e_2] (15 x 7) has ALL 7 SNF valuations 0!
    Delta_plus_W0 = [list(Delta_U[r0]) + [R5_sat.one if r0 == c0 else R5_sat.zero for c0 in range(3)] for r0 in range(15)]
    assert ring_snf_valuations(R5_sat, Delta_plus_W0) == [0] * 7
    checks += 1

    # Check 2: Inverse integral kernel exact sequence 0 -> Z_U -> oplus A_{0,i} -> L -> 0 on lifted (5, 11, 3)
    A0_11_3, _, _ = lift_saturated_plane(R5_sat, W_11_3, 11)
    conj_11_3 = [A0_11_3]
    for _ in range(4):
        conj_11_3.append([R5_sat.sigma_vec(row) for row in conj_11_3[-1]])
    # Sum map Sigma_U: U^{15} -> U^{11} (11 x 15 matrix, columns = basis vectors of A_{0,i})
    cols_11_3 = [v for Ai in conj_11_3 for v in Ai]
    Sigma_U = [[cols_11_3[c][r0] for c in range(15)] for r0 in range(11)]
    # Surjectivity over U (zero cokernel torsion): all 11 SNF valuations equal 0!
    assert ring_snf_valuations(R5_sat, Sigma_U) == [0] * 11
    # Check pi_0: Z_U -> A_{0,0} surjectivity over U via [Sigma_U; pi_0] (14 x 15) having SNF all 0!
    # Wait: Sigma_U surjective + (Sigma_U, pi_0) surjective <=> pi_0|_{ker(Sigma_U)} surjective over U!
    # Indeed, by snake lemma on 0 -> Z_U -> U^{15} -> U^{11} -> 0, coker(pi_0|_{Z_U}) = coker((Sigma_U, pi_0))!
    pi0_rows = [[R5_sat.one if c == r0 else R5_sat.zero for c in range(15)] for r0 in range(3)]
    assert ring_snf_valuations(R5_sat, Sigma_U + pi0_rows) == [0] * 14
    checks += 1

    return checks


# ---------------------------------------------------------------------------
# 5. Substantive mutated failing negative controls (single assert inside try:)
# ---------------------------------------------------------------------------

def run_negative_controls():
    nc_passed = 0

    # NC1: Dropping positive discriminant (5, 5, 2) breaks rank descent m' < m
    f1, n1, m1 = 5, 5, 2
    assert 2 * m1 <= n1 < (f1 - 1) * m1
    assert disc(f1, n1, m1) == -5 < 0
    m1_next = (f1 - 1) * m1 - n1
    assert m1_next == 3
    try:
        assert m1_next < m1
    except AssertionError:
        nc_passed += 1
    else:
        raise RuntimeError("NC1 failed to catch non-positive discriminant rank increase")

    # NC2: Dropping zero-rank (1, 0) block before lifting breaks (f=5, n=19, m=5)
    f2, n2, m2 = 5, 19, 5
    exact_bl = blocks_r116(f2, n2, m2)
    assert sum(d for d, _ in exact_bl) == n2 and sum(r for _, r in exact_bl) == m2
    # Mutated base at (n', m') = (6, 1) drops (1, 0) before lifting
    mutated_base = [(5, 1)]  # omitted (1, 0)
    mutated_lifted = [(f2 * (d - r) - d, d - r) for d, r in mutated_base]
    assert mutated_lifted == [(15, 4)]
    try:
        assert sum(d for d, _ in mutated_lifted) == n2
    except AssertionError:
        nc_passed += 1
    else:
        raise RuntimeError("NC2 failed to catch dropped (1, 0) block before lifting")

    # NC3: Quotient pairwise disjointness fails at f=3 (violating f >= 4)
    F3 = FiniteField(2, [1, 1, 0, 1])  # F_8, g(T) = T^3 + T + 1
    # 3 pairwise disjoint lines in F_8^2: (1,0), (0,1), (1,1)
    U3 = [
        [[F3.one, F3.zero]],
        [[F3.zero, F3.one]],
        [[F3.one, F3.one]],
    ]
    for i in range(3):
        for j in range(i + 1, 3):
            assert len(ff_meet(F3, U3[i], U3[j], 2)) == 0
    ann3 = [ff_nullspace(F3, u, 2) for u in U3]
    stacked3 = [row for A in ann3 for row in A]  # 3 x 2
    im_delta3 = [[stacked3[r0][c0] for r0 in range(3)] for c0 in range(2)]
    Q3 = ff_nullspace(F3, im_delta3, 3)  # 1 x 3
    assert len(Q3) == 1
    W3 = [[[Q3[0][i]]] for i in range(3)]
    assert all(W3[i][0][0] != F3.zero for i in range(3))
    meet01_dim = len(ff_meet(F3, W3[0], W3[1], 1))
    try:
        assert meet01_dim == 0
    except AssertionError:
        nc_passed += 1
    else:
        raise RuntimeError("NC3 failed to catch pairwise disjointness failure at f=3")

    # NC4: Rational disjointness without residual disjointness creates hidden 2-torsion in Y_U
    g4 = [1, 1, 0, 0, 1]
    R4_nc = UnramifiedRing(2, g4, 6)
    two = R4_nc.scalar_p_pow(1)
    one = R4_nc.one
    zero = R4_nc.zero
    # Four saturated rank-1 submodules U_{i,U} <= U^3, all congruent to U*(1,0,0) mod 2,
    # yet rationally spanning U^3 (so Delta_K is injective over K, but Delta_U is NOT saturated!)
    t_elem = (0, 1, 0, 0)
    U_bad = [
        [one, zero, zero],
        [one, two, zero],
        [one, zero, two],
        [one, R4_nc.mul(two, t_elem), two],
    ]
    # Setup checks strictly outside try:
    for u in U_bad:
        assert ring_snf_valuations(R4_nc, [u]) == [0]  # each U_{i,U} is saturated in U^3
    # Build exact annihilators of each u_i in U^3 (2 x 3 each) -> Delta_bad is 8 x 3
    Delta_bad = []
    for u in U_bad:
        a1, a2, a3 = u  # a1 = 1
        # Rows (-a2, 1, 0) and (-a3, 0, 1) annihilate (1, a2, a3) and have unit 2x2 minor
        Delta_bad.append([R4_nc.neg(a2), one, zero])
        Delta_bad.append([R4_nc.neg(a3), zero, one])
    snf_bad = ring_snf_valuations(R4_nc, Delta_bad)
    assert len(snf_bad) == 3  # Delta_K IS injective over K (full rank 3)!
    assert snf_bad == [0, 0, 1]  # Hidden 2-torsion factor Z/2Z in Y_U!
    try:
        assert snf_bad == [0, 0, 0]
    except AssertionError:
        nc_passed += 1
    else:
        raise RuntimeError("NC4 failed to catch hidden 2-torsion in integral quotient Y_U")

    # NC5: Naive single-block Balance.md bound P_n(am) is strictly unattainable for (f=5, n=19, m=5)
    f5, n5, m5 = 5, 19, 5
    bl5 = blocks_r116(f5, n5, m5)
    assert sorted(bl5) == [(4, 1), (15, 4)]
    c_blocks_19 = sum(block_cost_divmod(d, r, 19) for d, r in bl5)
    c_naive_19 = block_cost_divmod(n5, m5, 19)
    x5, y5 = universal_pair(f5, n5, m5, 19, 5)
    assert (x5, y5) == (4, 1) and x5 * m5 - y5 * n5 == 1
    assert c_blocks_19 - c_naive_19 == 1
    try:
        assert c_blocks_19 == c_naive_19
    except AssertionError:
        nc_passed += 1
    else:
        raise RuntimeError("NC5 failed to catch strict gap between Reflection.md and naive Balance.md")

    # NC6: Unbalanced saturated plane at (p=2, f=4, n=8, m=3) falls strictly below max E_4
    F4 = FiniteField(2, g4)
    R4_nc6 = UnramifiedRing(2, g4, 8)
    _, W_83 = build_std_block(F4, "f_1", 1)
    # Replace row 0 of W_83 with a Q_2-rational line e_0 = (1, 0, ..., 0), keeping rank 3
    W_unbal = [[F4.one] + [F4.zero] * 7, W_83[1], W_83[2]]
    W_unbal_rref, _ = ff_rref(F4, W_unbal, 8)
    assert len(W_unbal_rref) == 3
    A0_u, P_u, P_inv_u = lift_saturated_plane(R4_nc6, W_unbal_rref, 8)
    hist_u = run_padic_lattice_recursion(R4_nc6, A0_u, P_u, P_inv_u, 8, 5)
    ej_u = compute_Ej_from_history(2, 4, 3, hist_u, 4)
    ej_max = max_Ej_formula(2, 4, 8, 3, 4)
    assert ej_u < ej_max  # Upper bound holds strictly
    try:
        assert ej_u == ej_max
    except AssertionError:
        nc_passed += 1
    else:
        raise RuntimeError("NC6 failed to catch strict shortfall of unbalanced plane")

    # NC7: Y_U torsion-free (cap bar_U_i = 0) yet bar_U_1 cap bar_U_2 cap bar_U_3 != 0
    # creates hidden 2-torsion in Y_U / W_{0,U} (W_{0,U} not saturated in Y_U!)
    U_semi = [
        [zero, one, zero],
        [one, zero, zero],
        [one, two, zero],
        [one, zero, two],
    ]
    for u in U_semi:
        assert ring_snf_valuations(R4_nc, [u]) == [0]
    # Exact annihilators (2 x 3 each) -> Delta_semi is 8 x 3
    Delta_semi = [
        [one, zero, zero], [zero, zero, one],                  # ann(0,1,0)
        [zero, one, zero], [zero, zero, one],                  # ann(1,0,0)
        [R4_nc.neg(two), one, zero], [zero, zero, one],        # ann(1,2,0)
        [zero, one, zero], [R4_nc.neg(two), zero, one],        # ann(1,0,2)
    ]
    # Y_U itself IS torsion-free (Delta_semi has all 3 SNF valuations = 0)!
    assert ring_snf_valuations(R4_nc, Delta_semi) == [0, 0, 0]
    # Test saturation of W_{0,U} in Y_U via [Delta_semi | e_0, e_1] (8 x 5)
    Delta_semi_plus_W0 = [
        list(Delta_semi[r0]) + [one if r0 == c0 else zero for c0 in range(2)]
        for r0 in range(8)
    ]
    snf_semi_W0 = ring_snf_valuations(R4_nc, Delta_semi_plus_W0)
    assert len(snf_semi_W0) == 5 and snf_semi_W0 == [0, 0, 0, 0, 1]
    try:
        assert snf_semi_W0 == [0, 0, 0, 0, 0]
    except AssertionError:
        nc_passed += 1
    else:
        raise RuntimeError("NC7 failed to catch non-saturation of W_{0,U} inside torsion-free Y_U")

    return nc_passed


def main():
    c1 = suite_1_descent_and_blocks()
    c2 = suite_2_universal_pairs_and_systems()
    c3 = suite_3_quotient_and_galois_descent()
    c4 = suite_4_padic_lattice_and_saturation()
    nc = run_negative_controls()
    total_checks = c1 + c2 + c3 + c4


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    main()
