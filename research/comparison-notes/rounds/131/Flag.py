"""Rotation flags in degree five. See Flag.md for assumptions."""

from itertools import permutations
from math import gcd


# ---------------------------------------------------------------------------
# Section 1: Exact finite field GF(p^f) and linear algebra (pure int)
# ---------------------------------------------------------------------------

def poly_mod_p(poly, p):
    res = [c % p for c in poly]
    while len(res) > 1 and res[-1] == 0:
        res.pop()
    return res


def poly_mul(a, b, p):
    res = [0] * (len(a) + len(b) - 1)
    for i, ca in enumerate(a):
        if ca:
            for j, cb in enumerate(b):
                if cb:
                    res[i + j] = (res[i + j] + ca * cb) % p
    return poly_mod_p(res, p)


def poly_divmod(a, b, p):
    a = poly_mod_p(a, p)
    b = poly_mod_p(b, p)
    db = len(b) - 1
    inv_lc = pow(b[-1], -1, p)
    q = [0] * max(1, len(a) - db)
    r = a[:]
    while len(r) - 1 >= db and not (len(r) == 1 and r[0] == 0):
        shift = len(r) - 1 - db
        coeff = (r[-1] * inv_lc) % p
        q[shift] = coeff
        for i in range(db + 1):
            r[shift + i] = (r[shift + i] - coeff * b[i]) % p
        r = poly_mod_p(r, p)
    return poly_mod_p(q, p), r


def poly_is_irreducible(mod_poly, p):
    """Exact irreducibility test for monic polynomial mod_poly of degree <= 5 over F_p."""
    deg = len(mod_poly) - 1
    if deg <= 1:
        return deg == 1
    # Check all monic divisors of degree 1 .. deg // 2
    max_d = deg // 2
    for d in range(1, max_d + 1):
        count = p ** d
        for code in range(count):
            coeffs = []
            x = code
            for _ in range(d):
                coeffs.append(x % p)
                x //= p
            coeffs.append(1)
            _, rem = poly_divmod(mod_poly, coeffs, p)
            if len(rem) == 1 and rem[0] == 0:
                return False
    return True


class FiniteField:
    """Exact finite field F_{p^f} = F_p[x] / (mod_poly) with packed integer elements."""

    def __init__(self, p, mod_poly):
        assert poly_is_irreducible(mod_poly, p)
        self.p = p
        self.f = len(mod_poly) - 1
        self.q = p ** self.f
        self.mod_poly = mod_poly[:]
        self.zero = 0
        self.one = 1

        # Decode / encode helpers
        self._to_poly = []
        for code in range(self.q):
            c = []
            x = code
            for _ in range(self.f):
                c.append(x % p)
                x //= p
            self._to_poly.append(c)

        # Precompute addition, negation, multiplication, inverse, Frobenius tables
        self.add_tbl = [[0] * self.q for _ in range(self.q)]
        self.neg_tbl = [0] * self.q
        self.mul_tbl = [[0] * self.q for _ in range(self.q)]
        self.inv_tbl = [0] * self.q
        self.frob_tbl = [0] * self.q

        for a in range(self.q):
            pa = self._to_poly[a]
            self.neg_tbl[a] = self._encode([(-c) % p for c in pa])
            for b in range(self.q):
                pb = self._to_poly[b]
                self.add_tbl[a][b] = self._encode([(pa[i] + pb[i]) % p for i in range(self.f)])
                _, prod = poly_divmod(poly_mul(pa, pb, p), mod_poly, p)
                self.mul_tbl[a][b] = self._encode(prod)

        for a in range(1, self.q):
            for b in range(1, self.q):
                if self.mul_tbl[a][b] == 1:
                    self.inv_tbl[a] = b
                    break
            assert self.inv_tbl[a] != 0

        for a in range(self.q):
            # a^p by repeated multiplication
            cur = 1
            for _ in range(p):
                cur = self.mul_tbl[cur][a]
            self.frob_tbl[a] = cur

        # Verify Frobenius has exact order f on field elements
        for a in range(self.q):
            cur = a
            for _ in range(self.f):
                cur = self.frob_tbl[cur]
            assert cur == a

    def _encode(self, poly):
        code = 0
        mult = 1
        for i in range(self.f):
            c = poly[i] if i < len(poly) else 0
            code += (c % self.p) * mult
            mult *= self.p
        return code

    def add(self, a, b):
        return self.add_tbl[a][b]

    def sub(self, a, b):
        return self.add_tbl[a][self.neg_tbl[b]]

    def mul(self, a, b):
        return self.mul_tbl[a][b]

    def inv(self, a):
        return self.inv_tbl[a]

    def frob(self, a):
        return self.frob_tbl[a]

    def frob_vec(self, vec):
        return tuple(self.frob_tbl[x] for x in vec)


def ff_rref(field, rows, ncols):
    """Exact reduced row echelon form over FiniteField; returns (basis_rows, pivots)."""
    mat = [list(r) for r in rows]
    pivots = []
    r = 0
    for c in range(ncols):
        piv = -1
        for i in range(r, len(mat)):
            if mat[i][c] != 0:
                piv = i
                break
        if piv == -1:
            continue
        mat[r], mat[piv] = mat[piv], mat[r]
        inv_v = field.inv(mat[r][c])
        row_r = mat[r]
        for j in range(c, ncols):
            if row_r[j] != 0:
                row_r[j] = field.mul(row_r[j], inv_v)
        for i in range(len(mat)):
            if i != r and mat[i][c] != 0:
                fac = mat[i][c]
                row_i = mat[i]
                for j in range(c, ncols):
                    if row_r[j] != 0:
                        row_i[j] = field.sub(row_i[j], field.mul(fac, row_r[j]))
        pivots.append(c)
        r += 1
    return [tuple(mat[i]) for i in range(r)], pivots


def ff_rank(field, rows, ncols):
    if not rows:
        return 0
    basis, _ = ff_rref(field, rows, ncols)
    return len(basis)


def ff_intersection_basis(field, basis_a, basis_b, ncols):
    """Exact basis of span(basis_a) cap span(basis_b) via Zassenhaus / kernel."""
    if not basis_a or not basis_b:
        return []
    # Find all linear relations sum c_i a_i - sum d_j b_j = 0
    # Put transpose [A^T | B^T] (ncols x (ka + kb)) in RREF
    ka = len(basis_a)
    kb = len(basis_b)
    mat = []
    for col in range(ncols):
        row = [basis_a[i][col] for i in range(ka)] + [field.neg_tbl[basis_b[j][col]] for j in range(kb)]
        mat.append(row)
    rref_rows, pivots = ff_rref(field, mat, ka + kb)
    piv_set = set(pivots)
    free_cols = [c for c in range(ka + kb) if c not in piv_set]
    inter_vecs = []
    for fc in free_cols:
        sol = [0] * (ka + kb)
        sol[fc] = 1
        for idx, pc in enumerate(pivots):
            if rref_rows[idx][fc] != 0:
                sol[pc] = field.neg_tbl[rref_rows[idx][fc]]
        # Reconstruct v = sum_{i < ka} sol[i] * basis_a[i]
        v = [0] * ncols
        for i in range(ka):
            if sol[i] != 0:
                for col in range(ncols):
                    v[col] = field.add(v[col], field.mul(sol[i], basis_a[i][col]))
        inter_vecs.append(tuple(v))
    basis_inter, _ = ff_rref(field, inter_vecs, ncols)
    return basis_inter


def ff_sum_basis(field, basis_a, basis_b, ncols):
    basis_sum, _ = ff_rref(field, list(basis_a) + list(basis_b), ncols)
    return basis_sum


def ff_dual_basis(field, basis, ncols):
    """Exact annihilator U^perp in F^ncols."""
    rref_rows, pivots = ff_rref(field, basis, ncols)
    piv_set = set(pivots)
    free_cols = [c for c in range(ncols) if c not in piv_set]
    dual = []
    for fc in free_cols:
        v = [0] * ncols
        v[fc] = 1
        for idx, pc in enumerate(pivots):
            if rref_rows[idx][fc] != 0:
                v[pc] = field.neg_tbl[rref_rows[idx][fc]]
        dual.append(tuple(v))
    res, _ = ff_rref(field, dual, ncols)
    return res


def flag_intersection_matrix_ff(field, flag_a, flag_b, n):
    """Exact (n+1)x(n+1) matrix M[i][j] = dim(A_i cap B_j) from subspaces over GF(Q)."""
    mat = [[0] * (n + 1) for _ in range(n + 1)]
    for i in range(n + 1):
        for j in range(n + 1):
            if i == 0 or j == 0:
                mat[i][j] = 0
            elif i == n:
                mat[i][j] = j
            elif j == n:
                mat[i][j] = i
            else:
                rk_sum = ff_rank(field, flag_a[i] + flag_b[j], n)
                mat[i][j] = i + j - rk_sum
    return mat


def permutation_from_rank_matrix(mat):
    """Recover unique 0-based permutation w from (n+1)x(n+1) rank matrix M(w)."""
    n = len(mat) - 1
    w = [-1] * n
    for j in range(n):
        found = []
        for i in range(n):
            diff = mat[i + 1][j + 1] - mat[i][j + 1] - mat[i + 1][j] + mat[i][j]
            if diff == 1:
                found.append(i)
            elif diff != 0:
                return None
        if len(found) != 1:
            return None
        w[j] = found[0]
    if sorted(w) != list(range(n)):
        return None
    return tuple(w)


def enumerate_flags_dim3(field):
    """Enumerate all complete flags in F_Q^3 and count relative positions to Frobenius."""
    q = field.q
    # Enumerate all lines (1-spaces) in normalized form (first nonzero entry = 1)
    lines = []
    # (1, a, b)
    for a in range(q):
        for b in range(q):
            lines.append((1, a, b))
    # (0, 1, b)
    for b in range(q):
        lines.append((0, 1, b))
    # (0, 0, 1)
    lines.append((0, 0, 1))
    assert len(lines) == q * q + q + 1

    # Enumerate all planes (2-spaces) via normalized dual normal vector (c0, c1, c2)
    counts = {p: 0 for p in permutations(range(3))}
    total_flags = 0

    for v1 in lines:
        # Find two complementary basis vectors spanning F^3 / <v1>
        if v1[0] == 1:
            c1, c2 = (0, 1, 0), (0, 0, 1)
        elif v1[1] == 1:
            c1, c2 = (1, 0, 0), (0, 0, 1)
        else:
            c1, c2 = (1, 0, 0), (0, 1, 0)

        # Q + 1 planes containing v1: span(v1, c1 + t*c2) and span(v1, c2)
        second_vecs = []
        for t in range(q):
            second_vecs.append(tuple(field.add(c1[k], field.mul(t, c2[k])) for k in range(3)))
        second_vecs.append(c2)

        fv1 = field.frob_vec(v1)
        for v2 in second_vecs:
            fv2 = field.frob_vec(v2)
            flag_a = [[], [v1], [v1, v2], [(1, 0, 0), (0, 1, 0), (0, 0, 1)]]
            flag_b = [[], [fv1], [fv1, fv2], [(1, 0, 0), (0, 1, 0), (0, 0, 1)]]
            mat = flag_intersection_matrix_ff(field, flag_a, flag_b, 3)
            w = permutation_from_rank_matrix(mat)
            assert w is not None
            counts[w] += 1
            total_flags += 1

    return counts, total_flags


# ---------------------------------------------------------------------------
# Section 2: Pure permutation, Coxeter length, Bruhat & rank-matrix algebra
# ---------------------------------------------------------------------------

def rank_matrix(w):
    """Flag-intersection dimension matrix M(w)[i][j] = #{l < j : w[l] < i}."""
    n = len(w)
    mat = [[0] * (n + 1) for _ in range(n + 1)]
    for i in range(1, n + 1):
        row = mat[i]
        cnt = 0
        for j in range(1, n + 1):
            if w[j - 1] < i:
                cnt += 1
            row[j] = cnt
    return mat


def coxeter_length(w):
    n = len(w)
    inv = 0
    for i in range(n):
        wi = w[i]
        for j in range(i + 1, n):
            if wi > w[j]:
                inv += 1
    return inv


def invert_perm(w):
    inv = [0] * len(w)
    for i, v in enumerate(w):
        inv[v] = i
    return tuple(inv)


def left_swap(w, j):
    """s_j w: swaps VALUES j and j+1."""
    k = j + 1
    return tuple(k if x == j else (j if x == k else x) for x in w)


def right_swap(w, j):
    """w s_j: swaps POSITIONS j and j+1."""
    res = list(w)
    res[j], res[j + 1] = res[j + 1], res[j]
    return tuple(res)


def conj_swap(w, j):
    """s_j w s_j: swaps both positions and values at (j, j+1)."""
    return right_swap(left_swap(w, j), j)


def dual_perm(w):
    """w_0 w w_0: reverses both domain and codomain."""
    n = len(w)
    return tuple(n - 1 - w[n - 1 - i] for i in range(n))


def rotation_perm(n, m):
    return tuple((i + m) % n for i in range(n))


def is_legal_t_move(w, j):
    """Pure predicate (no asserts): inverse descent and non-commuting."""
    if j < 0 or j + 1 >= len(w):
        return False
    w_inv = invert_perm(w)
    return w_inv[j] > w_inv[j + 1] and conj_swap(w, j) != w


def is_legal_v_move(w, j):
    """Pure predicate (no asserts): inverse descent, non-commuting, and right descent."""
    return is_legal_t_move(w, j) and w[j] > w[j + 1]


def verify_rank_matrix_step(w, j):
    """Pure check of exact M(w) transformation and Coxeter length laws at (j, j+1)."""
    n = len(w)
    w_inv = invert_perm(w)
    if not (w_inv[j] > w_inv[j + 1] and conj_swap(w, j) != w):
        return False, "precondition failed"
    v = left_swap(w, j)
    t = conj_swap(w, j)
    lw = coxeter_length(w)
    lv = coxeter_length(v)
    lt = coxeter_length(t)
    if lv != lw - 1:
        return False, "v length mismatch"
    mw = rank_matrix(w)
    mv = rank_matrix(v)
    mt = rank_matrix(t)

    # Exact M(v) - M(w) identity on row j+1, cols w_inv[j+1] < c <= w_inv[j]
    a_pos = w_inv[j + 1]
    b_pos = w_inv[j]
    for r in range(n + 1):
        for c in range(n + 1):
            expected_diff = 1 if (r == j + 1 and a_pos < c <= b_pos) else 0
            if mv[r][c] - mw[r][c] != expected_diff:
                return False, "M(v)-M(w) identity mismatch"

    if w[j] < w[j + 1]:
        # Right ascent: l(t) = l(w), M(t) drops by 1 on col j+1, rows v[j] < r <= v[j+1]
        if lt != lw:
            return False, "ascent t length mismatch"
        for r in range(n + 1):
            for c in range(n + 1):
                expected_diff = -1 if (c == j + 1 and v[j] < r <= v[j + 1]) else 0
                if mt[r][c] - mv[r][c] != expected_diff:
                    return False, "ascent M(t)-M(v) identity mismatch"
    else:
        # Double descent: l(t) = l(w) - 2, M(t) >= M(v) >= M(w) (Bruhat t < v < w)
        if lt != lw - 2:
            return False, "descent t length mismatch"
        for r in range(n + 1):
            for c in range(n + 1):
                expected_diff = 1 if (c == j + 1 and v[j + 1] < r <= v[j]) else 0
                if mt[r][c] - mv[r][c] != expected_diff:
                    return False, "descent M(t)-M(v) identity mismatch"
                if not (mt[r][c] >= mv[r][c] >= mw[r][c]):
                    return False, "Bruhat domination failed"
    return True, "ok"


def check_direct_sum_rank_matrix(w, z):
    """Pure check that M(w)[z][z] == z and M(w) is exact block sum of gamma_z and w_rem."""
    n = len(w)
    if z <= 0 or z > n:
        return False
    mw = rank_matrix(w)
    if mw[z][z] != z:
        return False
    gamma = tuple(list(range(1, z)) + [0])
    if w[:z] != gamma:
        return False
    w_rem = tuple(x - z for x in w[z:])
    if sorted(w_rem) != list(range(n - z)):
        return False
    mg = rank_matrix(gamma)
    mr = rank_matrix(w_rem)
    for r in range(n + 1):
        for c in range(n + 1):
            if r <= z and c <= z:
                exp = mg[r][c]
            elif r <= z < c:
                exp = r
            elif c <= z < r:
                exp = c
            else:
                exp = z + mr[r - z][c - z]
            if mw[r][c] != exp:
                return False
    return True


# ---------------------------------------------------------------------------
# Section 3: Direct GF(p^5) realization of rounds/118/Descent.md complement
# ---------------------------------------------------------------------------

def build_moore_rotation_flag(field, n, m):
    """Explicit complete flag over GF(p^f) for coprime (n, m) with n = 2 or n = f."""
    assert gcd(n, m) == 1
    assert n in (2, field.f) and n <= field.f
    # Need v in F_{p^f}^n whose iterates v, Fv, ..., F^{n-1}v are linearly independent.
    # For n = 5 = f, take the F_p-basis (1, x, x^2, x^3, x^4) of F_{p^5}.
    # For n = 2, f = 5: pick (1, x) which are F_p-independent; their conjugates (1, x) and (1, x^p)
    # are F_Q-independent since x^p != x (x not in F_p)!
    if n == 2:
        v = (1, field.p)  # (1, x)
        # Wait: F^2(v) != v over F_{p^5}! For n = 2, standard 2-cycle gamma_2 ONLY requires
        # A_1 = <v>, A_2 = <v, Fv> = F_Q^2, which ALWAYS has pos(A, FA) = gamma_2 = rot(2, 1)!
        fv = field.frob_vec(v)
        flag = [[], [v], [v, fv]]
        return flag
    assert n == field.f
    # v = (1, x, x^2, ..., x^{f-1})
    v = tuple(field.p ** k for k in range(n))
    orbits = [v]
    for _ in range(n - 1):
        orbits.append(field.frob_vec(orbits[-1]))
    # Order e_k = F^{(k * inv_m) mod n} v so that F(e_k) = e_{(k + m) mod n}
    inv_m = pow(m, -1, n)
    e = [orbits[(k * inv_m) % n] for k in range(n)]
    flag = [e[:i] for i in range(n + 1)]
    return flag


def dualize_flag_ff(field, flag, n):
    """Dual flag A^perp in F_Q^n: (A^perp)_i = (A_{n-i})^perp."""
    return [ff_dual_basis(field, flag[n - i], n) for i in range(n + 1)]


def apply_frob_subspace(field, basis):
    return [field.frob_vec(v) for v in basis]


def descent_complement_flag_ff(field, flag_old, d, m):
    """Literal vector-space realization of rounds/118/Descent.md lines 21-43.

    Given complete flag flag_old in X = F_{p^f}^d with pos(A, FA) = rot(d, m),
    where m < d < (f-1)m and gcd(d, m) = 1, constructs an explicit complete flag
    in Y = F_{p^f}^{f*m - d} with pos(B, FB) = rot(f*m - d, m).
    """
    f = field.f
    assert m < d < (f - 1) * m and gcd(d, m) == 1
    r = d - m
    n_new = f * m - d

    # 1. Obtain cyclic family U_i = F^i U of r-planes balanced for increasing indices.
    # Since pos(A, FA) = rot(d, m), pos(A, F^{-1} A) = rot(d, d-m) = rot(d, r).
    # Put U = F(A_r) so F^{-1}(U) = A_r; then U_i = F^i U is balanced for increasing i.
    u0 = apply_frob_subspace(field, flag_old[r])
    u_fam = [u0]
    for _ in range(f - 1):
        u_fam.append(apply_frob_subspace(field, u_fam[-1]))

    # Check consecutive intersection dimensions max(0, d - l*m)
    for l in range(1, f + 1):
        cur = u_fam[0]
        for t in range(1, l):
            cur = ff_intersection_basis(field, cur, u_fam[t], d)
        assert len(cur) == max(0, d - l * m)

    # 2. Build quotient spaces X / U_i explicitly via complementary bases, then
    #    Y = (oplus_{i=0}^{f-1} X/U_i) / Delta(X).
    # Represent Y directly as (F_Q^{f*d}) / K where K = (oplus U_i) + Delta(X).
    big_dim = f * d
    k_gens = []
    # oplus U_i
    for i in range(f):
        for vec in u_fam[i]:
            full = [0] * big_dim
            for c in range(d):
                full[i * d + c] = vec[c]
            k_gens.append(tuple(full))
    # Delta(X)
    for c in range(d):
        full = [0] * big_dim
        for i in range(f):
            full[i * d + c] = 1
        k_gens.append(tuple(full))

    k_rref, k_pivs = ff_rref(field, k_gens, big_dim)
    assert len(k_pivs) == f * r + d  # dim K = f*(d-m) + d, so dim Y = f*d - dim K = f*m - d
    k_piv_set = set(k_pivs)
    y_coords = [c for c in range(big_dim) if c not in k_piv_set]
    assert len(y_coords) == n_new

    def project_to_y(big_vec):
        """Reduce big_vec modulo K_rref and read off free coordinates y_coords."""
        v = list(big_vec)
        for row, pc in zip(k_rref, k_pivs):
            fac = v[pc]
            if fac != 0:
                for col in range(pc, big_dim):
                    if row[col] != 0:
                        v[col] = field.sub(v[col], field.mul(fac, row[col]))
        return tuple(v[c] for c in y_coords)

    # Semilinear operator Phi on Y: Phi(x_0, ..., x_{f-1}) = (F(x_{f-1}), F(x_0), ..., F(x_{f-2}))
    # Compute Phi on the n_new standard lifts e_{y_coords[j]} in F_Q^{f*d}.
    phi_cols = []
    for c in y_coords:
        i_blk, c_in = divmod(c, d)
        # Apply F and shift block i_blk -> (i_blk + 1) % f (e_c has entry 1, F(1) = 1)
        new_blk = (i_blk + 1) % f
        img = [0] * big_dim
        img[new_blk * d + c_in] = 1
        phi_cols.append(project_to_y(img))

    def apply_phi_y(y_vec):
        res = [0] * n_new
        for j, val in enumerate(y_vec):
            if val != 0:
                fval = field.frob(val)
                col = phi_cols[j]
                for row_i in range(n_new):
                    if col[row_i] != 0:
                        res[row_i] = field.add(res[row_i], field.mul(fval, col[row_i]))
        return tuple(res)

    # 3. Finite-field Galois descent: find an F_Q-basis of Y consisting of Phi-fixed vectors
    #    using traces Tr_Phi(alpha * e_j) = sum_{t=0}^{f-1} Phi^t(alpha * e_j).
    fixed_vecs = []
    for j in range(n_new):
        for alpha in (1, field.p, field.p * field.p % field.q, (field.p + 1) % field.q):
            if alpha == 0:
                continue
            seed = [0] * n_new
            seed[j] = alpha
            cur = tuple(seed)
            acc = list(cur)
            for _ in range(f - 1):
                cur = apply_phi_y(cur)
                for idx in range(n_new):
                    acc[idx] = field.add(acc[idx], cur[idx])
            cand = tuple(acc)
            assert apply_phi_y(cand) == cand
            if ff_rank(field, fixed_vecs + [cand], n_new) > len(fixed_vecs):
                fixed_vecs.append(cand)
                if len(fixed_vecs) == n_new:
                    break
        if len(fixed_vecs) == n_new:
            break
    assert len(fixed_vecs) == n_new

    # Change-of-basis matrix P whose columns are fixed_vecs; invert P over F_Q
    # Build [P | I] and RREF
    aug = []
    for row_i in range(n_new):
        row = [fixed_vecs[col_j][row_i] for col_j in range(n_new)] + [
            1 if row_i == col_j else 0 for col_j in range(n_new)
        ]
        aug.append(row)
    inv_rref, inv_pivs = ff_rref(field, aug, 2 * n_new)
    assert inv_pivs == list(range(n_new))
    p_inv = [row[n_new:] for row in inv_rref]

    def to_standard_coords(y_vec):
        out = [0] * n_new
        for row_i in range(n_new):
            s = 0
            prow = p_inv[row_i]
            for col_j in range(n_new):
                if prow[col_j] != 0 and y_vec[col_j] != 0:
                    s = field.add(s, field.mul(prow[col_j], y_vec[col_j]))
            out[row_i] = s
        return tuple(out)

    # 4. Express W_0 = image of summand i=0 (X / U_0) in standard Phi-fixed coordinates
    w0_gens = []
    for c in range(d):
        big = [0] * big_dim
        big[c] = 1
        w0_gens.append(to_standard_coords(project_to_y(big)))
    w0_basis, _ = ff_rref(field, w0_gens, n_new)
    assert len(w0_basis) == m

    # 5. Run the balanced F-recursion H_0 = 0, H_{a+1} = F(H_a star W_0) and build flag
    spaces = {0: []}
    cur = []
    for _ in range(n_new):
        dim_cur = len(cur)
        if dim_cur + m < n_new:
            nxt_raw = ff_sum_basis(field, cur, w0_basis, n_new)
            assert len(nxt_raw) == dim_cur + m
        else:
            nxt_raw = ff_intersection_basis(field, cur, w0_basis, n_new)
            assert len(nxt_raw) == dim_cur + m - n_new
        cur = apply_frob_subspace(field, nxt_raw)
        cur, _ = ff_rref(field, cur, n_new)
        spaces[len(cur)] = cur

    assert len(spaces) == n_new
    std_full = [tuple(1 if i == j else 0 for j in range(n_new)) for i in range(n_new)]
    flag_new = [spaces[i] for i in range(n_new)] + [std_full]
    # Verify chain inclusion A_i subset A_{i+1}
    for i in range(n_new):
        assert ff_rank(field, flag_new[i] + flag_new[i + 1], n_new) == i + 1
    return flag_new


# ---------------------------------------------------------------------------
# Section 4: Exact multivariate polynomial ring Z[vars] for universal algebra
# ---------------------------------------------------------------------------

def poly_mv_add(p1, p2):
    out = dict(p1)
    for k, v in p2.items():
        nv = out.get(k, 0) + v
        if nv == 0:
            out.pop(k, None)
        else:
            out[k] = nv
    return out


def poly_mv_sub(p1, p2):
    return poly_mv_add(p1, {k: -v for k, v in p2.items()})


def poly_mv_mul(p1, p2):
    out = {}
    for k1, v1 in p1.items():
        for k2, v2 in p2.items():
            k = tuple(a + b for a, b in zip(k1, k2))
            nv = out.get(k, 0) + v1 * v2
            if nv == 0:
                out.pop(k, None)
            else:
                out[k] = nv
    return out


def verify_universal_polynomial_identities():
    """Exact polynomial coefficient proofs over Z (not finite samples)."""
    # 1. 4*(5*s*(h - s) - h^2) == (2*h - 3*s)*(7*s - 2*h) + s^2 in Z[h, s]
    h = {(1, 0): 1}
    s = {(0, 1): 1}
    c4 = {(0, 0): 4}
    c5 = {(0, 0): 5}
    c2 = {(0, 0): 2}
    c3 = {(0, 0): 3}
    c7 = {(0, 0): 7}
    lhs1 = poly_mv_mul(
        c4,
        poly_mv_sub(poly_mv_mul(poly_mv_mul(c5, s), poly_mv_sub(h, s)), poly_mv_mul(h, h)),
    )
    rhs1 = poly_mv_add(
        poly_mv_mul(
            poly_mv_sub(poly_mv_mul(c2, h), poly_mv_mul(c3, s)),
            poly_mv_sub(poly_mv_mul(c7, s), poly_mv_mul(c2, h)),
        ),
        poly_mv_mul(s, s),
    )
    assert lhs1 == rhs1

    # 2. 4*(5*s*(s + b) - (2*s + b)^2) == (3*s - 2*b)*(2*b + s) + s^2 in Z[b, s]
    b = {(1, 0): 1}
    s2 = {(0, 1): 1}
    two_s_plus_b = poly_mv_add(poly_mv_mul(c2, s2), b)
    lhs2 = poly_mv_mul(
        c4,
        poly_mv_sub(
            poly_mv_mul(poly_mv_mul(c5, s2), poly_mv_add(s2, b)),
            poly_mv_mul(two_s_plus_b, two_s_plus_b),
        ),
    )
    rhs2 = poly_mv_add(
        poly_mv_mul(
            poly_mv_sub(poly_mv_mul(c3, s2), poly_mv_mul(c2, b)),
            poly_mv_add(poly_mv_mul(c2, b), s2),
        ),
        poly_mv_mul(s2, s2),
    )
    assert lhs2 == rhs2

    # 3. (5*m - n)^2 - 5*m*(4*m - n) == n^2 - 5*m*(n - m) in Z[n, m]
    n = {(1, 0): 1}
    m = {(0, 1): 1}
    five_m_minus_n = poly_mv_sub(poly_mv_mul(c5, m), n)
    four_m_minus_n = poly_mv_sub(poly_mv_mul(c4, m), n)
    lhs3 = poly_mv_sub(
        poly_mv_mul(five_m_minus_n, five_m_minus_n),
        poly_mv_mul(poly_mv_mul(c5, m), four_m_minus_n),
    )
    rhs3 = poly_mv_sub(
        poly_mv_mul(n, n),
        poly_mv_mul(poly_mv_mul(c5, m), poly_mv_sub(n, m)),
    )
    assert lhs3 == rhs3
    return 3


# ---------------------------------------------------------------------------
# Section 5: Independent labeled-digraph simulator + symbolic invariants (Five.md)
# ---------------------------------------------------------------------------

def expected_state_five(b, s, q, i):
    """Closed-form symbolic invariant (surviving_set, arrow_dict) at start of step i.

    Returns (expected_surviving_sorted_list, expected_arrows_dict) for 0 <= i <= b.
    """
    m = 2 * b + s
    x_lbl = lambda k: k
    y_lbl = lambda r: b + r
    u_lbl = lambda k: m + k
    v_lbl = lambda r: m + b + r
    t_lbl = lambda k: 2 * m + k

    surv = []
    arrows = {}

    # X, U, T surviving for i <= k < b
    for k in range(i, b):
        surv.extend([x_lbl(k), u_lbl(k), t_lbl(k)])
        arrows[x_lbl(k)] = u_lbl(k)
        arrows[u_lbl(k)] = t_lbl(k)
        arrows[t_lbl(k)] = y_lbl(s + k)

    if q == 0:
        # All Y survive throughout q=0
        if i <= s:
            for r in range(i):
                surv.append(y_lbl(r))
                arrows[y_lbl(r)] = y_lbl(r)
            for r in range(i, b):
                surv.extend([y_lbl(r), v_lbl(r)])
                arrows[y_lbl(r)] = v_lbl(r)
                arrows[v_lbl(r)] = x_lbl(r)
            for l in range(i):
                surv.append(y_lbl(b + l))
                arrows[y_lbl(b + l)] = y_lbl(s + l)
            for l in range(i, s):
                surv.extend([y_lbl(b + l), v_lbl(b + l)])
                arrows[y_lbl(b + l)] = v_lbl(b + l)
                arrows[v_lbl(b + l)] = y_lbl(l)
        else:
            for r in range(s):
                surv.append(y_lbl(r))
                arrows[y_lbl(r)] = y_lbl(r)
            for r in range(s, i):
                surv.append(y_lbl(r))
                arrows[y_lbl(r)] = y_lbl(s + r)
            for r in range(i, b):
                surv.extend([y_lbl(r), v_lbl(r)])
                arrows[y_lbl(r)] = v_lbl(r)
                arrows[v_lbl(r)] = x_lbl(r)
            for l in range(s):
                surv.append(y_lbl(b + l))
                arrows[y_lbl(b + l)] = y_lbl(s + l)
    else:
        # q >= 1: 4 phases
        if i <= (q - 1) * s:
            for r in range(i):
                surv.append(y_lbl(r))
                arrows[y_lbl(r)] = y_lbl(r + s)
            for r in range(i, b):
                surv.extend([y_lbl(r), v_lbl(r)])
                arrows[y_lbl(r)] = v_lbl(r)
                arrows[v_lbl(r)] = x_lbl(r)
            for l in range(s):
                surv.extend([y_lbl(b + l), v_lbl(b + l)])
                arrows[y_lbl(b + l)] = v_lbl(b + l)
                arrows[v_lbl(b + l)] = y_lbl(l)
        elif i <= (2 * q - 1) * s:
            # Phase 2: residue-class invariant C_l(j_l)
            # For each l in 0..s-1, let j_l = number of completed steps in class l + (q - 1)
            # Specifically, steps k in [(q-1)s, i) with k = j*s + l have run.
            for l in range(s):
                # Next j to execute for class l:
                q_cur, r_cur = divmod(i, s)
                j_l = q_cur + (1 if l < r_cur else 0)
                # 1. r in 0 .. 2q-2-j_l
                for r_idx in range(0, 2 * q - 1 - j_l):
                    idx = r_idx * s + l
                    surv.append(y_lbl(idx))
                    if j_l == q - 1 and r_idx == q - 1:
                        surv.append(v_lbl(idx))
                        arrows[y_lbl(idx)] = v_lbl(idx)
                        arrows[v_lbl(idx)] = x_lbl(idx)
                    else:
                        arrows[y_lbl(idx)] = y_lbl(idx + s)
                # 2. r = 2q-1-j_l (only when j_l >= q)
                if j_l >= q:
                    idx = (2 * q - 1 - j_l) * s + l
                    surv.append(y_lbl(idx))
                    arrows[y_lbl(idx)] = x_lbl(j_l * s + l)
                # 3. r in 2q-j_l .. q-1: DELETED
                # 4. r in q .. j_l: FIXED
                for r_idx in range(q, j_l + 1):
                    idx = r_idx * s + l
                    surv.append(y_lbl(idx))
                    arrows[y_lbl(idx)] = y_lbl(idx)
                # 5. r in j_l+1 .. 2q-1: untouched
                for r_idx in range(j_l + 1, 2 * q):
                    idx = r_idx * s + l
                    surv.extend([y_lbl(idx), v_lbl(idx)])
                    arrows[y_lbl(idx)] = v_lbl(idx)
                    arrows[v_lbl(idx)] = x_lbl(idx)
            # Untouched r in [2qs, b) and [b, b+s)
            for r in range(2 * q * s, b):
                surv.extend([y_lbl(r), v_lbl(r)])
                arrows[y_lbl(r)] = v_lbl(r)
                arrows[v_lbl(r)] = x_lbl(r)
            for l in range(s):
                surv.extend([y_lbl(b + l), v_lbl(b + l)])
                arrows[y_lbl(b + l)] = v_lbl(b + l)
                arrows[v_lbl(b + l)] = y_lbl(l)
        elif i <= 2 * q * s:
            done_l = i - (2 * q - 1) * s
            for l in range(done_l, s):
                surv.append(y_lbl(l))
                arrows[y_lbl(l)] = x_lbl((2 * q - 1) * s + l)
            for r in range(q * s, 2 * q * s):
                surv.append(y_lbl(r))
                arrows[y_lbl(r)] = y_lbl(r)
            for r in range(2 * q * s, b):
                surv.extend([y_lbl(r), v_lbl(r)])
                arrows[y_lbl(r)] = v_lbl(r)
                arrows[v_lbl(r)] = x_lbl(r)
            for l in range(done_l):
                surv.append(y_lbl(b + l))
                arrows[y_lbl(b + l)] = y_lbl(2 * q * s + l)
            for l in range(done_l, s):
                surv.extend([y_lbl(b + l), v_lbl(b + l)])
                arrows[y_lbl(b + l)] = v_lbl(b + l)
                arrows[v_lbl(b + l)] = y_lbl(l)
        else:
            # Phase 4: 2qs < i <= b
            for r in range(q * s, 2 * q * s):
                surv.append(y_lbl(r))
                arrows[y_lbl(r)] = y_lbl(r)
            for r in range(2 * q * s, i):
                surv.append(y_lbl(r))
                arrows[y_lbl(r)] = y_lbl(r + s)
            for r in range(i, b):
                surv.extend([y_lbl(r), v_lbl(r)])
                arrows[y_lbl(r)] = v_lbl(r)
                arrows[v_lbl(r)] = x_lbl(r)
            for l in range(s):
                surv.append(y_lbl(b + l))
                arrows[y_lbl(b + l)] = y_lbl(2 * q * s + l)

    surv.sort()
    return surv, arrows


def simulate_five_schedule(
    b,
    s,
    u_rule=None,
    use_right_swap_bug=False,
    check_full_matrix=False,
    check_symbolic_invariants=True,
):
    """Pure simulator of Five.md using independent labeled-digraph (L, pi) + permutation w.

    Contains ZERO internal asserts so negative controls can inspect exact failure modes
    and execute a single assert outside setup.
    """
    m = 2 * b + s
    n = 5 * b + 2 * s
    q = (2 * b - s) // (4 * s) if 2 * b >= s else 0
    h = b if q == 0 else b - (2 * q - 1) * s

    L = list(range(n))
    pi = {x: (x + m) % n for x in range(n)}
    pos_of = {x: idx for idx, x in enumerate(L)}
    w = tuple(pos_of[pi[L[p]]] for p in range(n))

    four_cycles = 0
    five_cycles = 0
    total_t_moves = 0
    total_v_moves = 0
    full_matrix_steps = 0

    def promote_step(prefix_end, exchange_label):
        nonlocal L, pi, pos_of, w, total_t_moves, total_v_moves, full_matrix_steps
        exch_pending = exchange_label
        while w[prefix_end] > prefix_end + 1:
            k = w[prefix_end]
            j = k - 1
            # Check inverse descent & non-commuting directly on w
            if not is_legal_t_move(w, j):
                return False, f"illegal t-move at j={j}"
            if check_full_matrix:
                ok_m, msg_m = verify_rank_matrix_step(w, j)
                if not ok_m:
                    return False, f"rank matrix check failed: {msg_m}"
                full_matrix_steps += 1
            crossed = L[j]
            moving = L[k]
            do_exchange = (exch_pending is not None and crossed == exch_pending)
            if do_exchange:
                if not is_legal_v_move(w, j):
                    return False, f"illegal v-move at crossing {moving} past {crossed}"
                if use_right_swap_bug:
                    # Mutated bug: apply w s_j instead of s_j w
                    w = right_swap(w, j)
                    L[j], L[k] = L[k], L[j]
                    pos_of[L[j]] = j
                    pos_of[L[k]] = k
                    # Check prefix endpoint invariant w[prefix_end] == j
                    if w[prefix_end] != j:
                        return False, f"ws bug broke prefix endpoint pointer: w[{prefix_end}]={w[prefix_end]} != {j}"
                else:
                    w_expected = left_swap(w, j)
                    # Independent labeled-digraph update: L' = L s_j, pi' = pi o (crossed, moving)
                    L[j], L[k] = L[k], L[j]
                    pos_of[L[j]] = j
                    pos_of[L[k]] = k
                    pi[crossed], pi[moving] = pi[moving], pi[crossed]
                    w = tuple(pos_of[pi[L[p]]] for p in range(len(L)))
                    if w != w_expected:
                        return False, "labeled-digraph v-move mismatch with s_j w"
                exch_pending = None
                total_v_moves += 1
            else:
                w_expected = conj_swap(w, j)
                L[j], L[k] = L[k], L[j]
                pos_of[L[j]] = j
                pos_of[L[k]] = k
                w = tuple(pos_of[pi[L[p]]] for p in range(len(L)))
                if w != w_expected:
                    return False, "labeled-digraph t-move mismatch with s_j w s_j"
                total_t_moves += 1
        if w[prefix_end] != prefix_end + 1:
            return False, f"promotion ended with w[{prefix_end}]={w[prefix_end]}"
        if exch_pending is not None:
            return False, f"scheduled exchange label {exch_pending} was never crossed"
        return True, "ok"

    for i in range(b):
        if check_symbolic_invariants and not use_right_swap_bug and u_rule is None:
            exp_surv, exp_arrows = expected_state_five(b, s, q, i)
            if L != exp_surv:
                return {"ok": False, "failure_step": i, "failure_reason": f"surviving list mismatch at step {i}"}
            if pi != exp_arrows:
                return {"ok": False, "failure_step": i, "failure_reason": f"arrow table mismatch at step {i}"}

        if not L or L[0] != i:
            return {"ok": False, "failure_step": i, "failure_reason": f"L[0]={L[0] if L else None} != X_{i}"}

        # Promote U_i (plain)
        ok, msg = promote_step(0, None)
        if not ok:
            return {"ok": False, "failure_step": i, "failure_reason": f"step {i} promote U: {msg}"}

        # Determine exchange schedule for T_i and subsequent vertices
        if q == 0 and i < s:
            swaps = [b + b + i, b + i, None]  # Y_{b+i}, Y_i, plain
        elif q >= 1 and (q - 1) * s <= i < (2 * q - 1) * s:
            j_blk, l_rem = divmod(i, s)
            if u_rule is None:
                u_idx = (2 * q - 2 - j_blk) * s + l_rem
            else:
                u_idx = u_rule(q, s, j_blk, l_rem)
            swaps = [b + i + s, b + u_idx, None]  # Y_{i+s}, Y_u, plain
        elif q >= 1 and (2 * q - 1) * s <= i < 2 * q * s:
            l_rem = i - (2 * q - 1) * s
            swaps = [b + b + l_rem, None, None]  # Y_{b+l}, plain, plain
        else:
            swaps = [b + i, None]  # ordinary cut: Y_i, plain

        for prefix_end, exch in enumerate(swaps, start=1):
            ok, msg = promote_step(prefix_end, exch)
            if not ok:
                return {"ok": False, "failure_step": i, "failure_reason": f"step {i} pos {prefix_end}: {msg}"}

        z = len(swaps) + 2
        if z not in (4, 5):
            return {"ok": False, "failure_step": i, "failure_reason": f"bad cycle length {z}"}
        if check_full_matrix:
            if not check_direct_sum_rank_matrix(w, z):
                return {"ok": False, "failure_step": i, "failure_reason": f"direct-sum M(w) failed at step {i}"}
        else:
            if w[:z] != tuple(list(range(1, z)) + [0]):
                return {"ok": False, "failure_step": i, "failure_reason": f"prefix cycle failed at step {i}: {w[:z]}"}
            # Still verify F-stability M(w)[z][z] == z directly
            if sum(1 for l in range(z) if w[l] < z) != z:
                return {"ok": False, "failure_step": i, "failure_reason": f"M(w)[z][z] != z at step {i}"}

        if z == 4:
            four_cycles += 1
        else:
            five_cycles += 1

        # Delete prefix cycle
        deleted = set(L[:z])
        L = L[z:]
        for d_lbl in deleted:
            del pi[d_lbl]
        pos_of = {x: idx for idx, x in enumerate(L)}
        w = tuple(pos_of[pi[L[p]]] for p in range(len(L)))

    if check_symbolic_invariants and not use_right_swap_bug and u_rule is None:
        exp_surv, exp_arrows = expected_state_five(b, s, q, b)
        if L != exp_surv or pi != exp_arrows:
            return {"ok": False, "failure_step": b, "failure_reason": "final symbolic state mismatch"}

    fixed = q * s if q >= 1 else s
    if h <= 0:
        return {"ok": False, "failure_step": b, "failure_reason": f"nonpositive h={h}"}
    expected_final = tuple(list(range(fixed)) + [fixed + (idx + s) % h for idx in range(h)])
    if w != expected_final:
        return {"ok": False, "failure_step": b, "failure_reason": f"final permutation mismatch: got {w}, want {expected_final}"}

    return {
        "ok": True,
        "b": b,
        "s": s,
        "q": q,
        "h": h,
        "n": n,
        "m": m,
        "four_cycles": four_cycles,
        "five_cycles": five_cycles,
        "fixed": fixed,
        "t_moves": total_t_moves,
        "v_moves": total_v_moves,
        "full_matrix_steps": full_matrix_steps,
        "final_w": w,
    }


# ---------------------------------------------------------------------------
# Section 6: Independent verifier for rounds/119/Cut.md & full induction tree
# ---------------------------------------------------------------------------

def cut_interval_perm(a, t, c):
    """Exact 5-interval permutation P(a, t, c) of rounds/119/Cut.md line 17."""
    d = a + t + c
    n_cur = 2 * c + 3 * a + t
    vals = (
        list(range(d, d + a))
        + list(range(c, c + t))
        + list(range(d + a, n_cur))
        + list(range(0, c))
        + list(range(c + t, d))
    )
    return tuple(vals)


def simulate_cut_md(b, s, check_full_matrix=True):
    """Independent replay of rounds/119/Cut.md removing b four-cycles."""
    m = 2 * b + s
    n = 5 * b + 2 * s
    w = rotation_perm(n, m)
    assert w == cut_interval_perm(b, 0, s + b)

    t_moves = 0
    v_moves = 0
    for stage in range(b):
        a = b - stage
        c = s + a
        d = a + stage + c
        n_cur = 2 * c + 3 * a + stage
        assert w == cut_interval_perm(a, stage, c)
        # Sharpening check: c + stage = s + b > b strictly!
        assert c + stage == s + b > b

        L = list(range(n_cur))
        pi = {x: w[x] for x in range(n_cur)}
        pos_of = {x: x for x in range(n_cur)}

        def prom(prefix_end, exch):
            nonlocal w, t_moves, v_moves
            pending = exch
            while w[prefix_end] > prefix_end + 1:
                k = w[prefix_end]
                j = k - 1
                assert is_legal_t_move(w, j)
                if check_full_matrix and n_cur <= 40:
                    ok_m, _ = verify_rank_matrix_step(w, j)
                    assert ok_m
                crossed, moving = L[j], L[k]
                if pending is not None and crossed == pending:
                    assert is_legal_v_move(w, j)
                    L[j], L[k] = L[k], L[j]
                    pos_of[L[j]], pos_of[L[k]] = j, k
                    pi[crossed], pi[moving] = pi[moving], pi[crossed]
                    w = tuple(pos_of[pi[L[p]]] for p in range(n_cur))
                    pending = None
                    v_moves += 1
                else:
                    L[j], L[k] = L[k], L[j]
                    pos_of[L[j]], pos_of[L[k]] = j, k
                    w = tuple(pos_of[pi[L[p]]] for p in range(n_cur))
                    t_moves += 1
            assert w[prefix_end] == prefix_end + 1 and pending is None

        prom(0, None)          # promote d
        prom(1, b)             # promote N-a, exchange at b
        prom(2, None)          # promote d+a
        assert check_direct_sum_rank_matrix(w, 4)
        w = tuple(x - 4 for x in w[4:])
        assert w == cut_interval_perm(a - 1, stage + 1, c - 1)

    assert w == rotation_perm(2 * s + b, s)
    return t_moves, v_moves


def verify_single_cycle_conjugation_base_cases():
    """Verify (2, 1) is gamma_2 and (5, 2) conjugates to gamma_5 by pure t-moves."""
    assert rotation_perm(2, 1) == (1, 0)
    w = rotation_perm(5, 2)
    # Apply the Flags.md line 41 t-only promotion rule
    steps = 0
    for i in range(4):
        while w[i] > i + 1:
            j = w[i] - 1
            assert is_legal_t_move(w, j)
            ok_m, _ = verify_rank_matrix_step(w, j)
            assert ok_m
            w = conj_swap(w, j)
            steps += 1
    assert w == (1, 2, 3, 4, 0)
    return steps


def verify_induction_tree(max_n=200):
    """Verify well-founded induction closure for all coprime (n, m), n <= max_n, n^2 < 5m(n-m)."""
    pair_count = 0
    branch_counts = {"base_2_1": 0, "base_5_2": 0, "dual": 0, "descent": 0, "cut": 0, "five_q0": 0, "five_qge1": 0}
    max_depth = 0

    for n0 in range(2, max_n + 1):
        for m0 in range(1, n0):
            if gcd(n0, m0) != 1 or n0 * n0 >= 5 * m0 * (n0 - m0):
                continue
            pair_count += 1
            n, m = n0, m0
            depth = 0
            while True:
                depth += 1
                assert 0 < m < n and gcd(n, m) == 1 and n * n < 5 * m * (n - m)
                if 2 * m > n:
                    m = n - m
                    branch_counts["dual"] += 1
                    continue
                if n == 2 * m:
                    assert (n, m) == (2, 1)
                    branch_counts["base_2_1"] += 1
                    break
                if 2 * n == 5 * m:
                    assert (n, m) == (5, 2)
                    branch_counts["base_5_2"] += 1
                    break
                if 2 * n > 5 * m:
                    d = 5 * m - n
                    assert m < d < 4 * m and d < n
                    n = d
                    branch_counts["descent"] += 1
                    continue
                # 2m < n < 5m/2
                b = n - 2 * m
                s = m - 2 * b
                assert b > 0 and s > 0 and m == 2 * b + s and n == 5 * b + 2 * s
                if 2 * b < 3 * s:
                    n_next, m_next = 2 * s + b, s
                    assert n_next < n and n_next * n_next < 5 * m_next * (n_next - m_next)
                    n, m = n_next, m_next
                    branch_counts["cut"] += 1
                else:
                    q = (2 * b - s) // (4 * s)
                    h = b if q == 0 else b - (2 * q - 1) * s
                    assert q >= 0 and 2 * q * s < b and 3 * s <= 2 * h < 7 * s
                    assert h < n and h * h < 5 * s * (h - s)
                    n, m = h, s
                    if q == 0:
                        branch_counts["five_q0"] += 1
                    else:
                        branch_counts["five_qge1"] += 1
            if depth > max_depth:
                max_depth = depth
    return pair_count, max_depth, branch_counts


# ---------------------------------------------------------------------------
# Section 7: Substantive Negative Controls (strict single-assert inside try:)
# ---------------------------------------------------------------------------

def run_negative_controls(f4_counts):
    """Run 8 mutated failing negative controls.

    CRITICAL discipline: ALL setup, computation, and precondition assertions occur
    STRICTLY OUTSIDE each try: ... except AssertionError: block. Inside each try:
    block sits ONLY the single assert of the mutated mathematical claim.
    """
    caught_count = 0

    # NC1: Right-swap ws instead of left-swap sw breaks Five.md prefix invariant on (17, 7)
    res_good_17 = simulate_five_schedule(3, 1, use_right_swap_bug=False, check_full_matrix=False)
    res_ws_17 = simulate_five_schedule(3, 1, use_right_swap_bug=True, check_full_matrix=False)
    assert res_good_17["ok"] is True
    assert res_ws_17["ok"] is False
    assert res_ws_17["failure_step"] == 0
    assert "ws bug broke prefix endpoint pointer" in res_ws_17["failure_reason"]
    caught = False
    try:
        assert res_ws_17["ok"], res_ws_17["failure_reason"]
    except AssertionError:
        caught = True
    assert caught
    caught_count += 1

    # NC2: Forbidden v-move at an actual right ascent encountered in (12, 5) step 0
    # At step 0 of (12, 5): initial w = rot(12, 5). Promoting U_0=5 crosses Y_2=4 (pos j=4, k=5).
    # Here U_0 -> T_0=10, Y_2 -> V_2=9, so w[4]=9 < 10=w[5] (right ascent!).
    w12 = rotation_perm(12, 5)
    j_ascent = 4
    assert is_legal_t_move(w12, j_ascent) is True
    assert w12[j_ascent] == 9 and w12[j_ascent + 1] == 10
    v_legal_at_ascent = is_legal_v_move(w12, j_ascent)
    caught = False
    try:
        assert v_legal_at_ascent, "v-move forbidden at right ascent (w[4]=9 < w[5]=10)"
    except AssertionError:
        caught = True
    assert caught
    caught_count += 1

    # NC3: Corrupted mirror index u_bad = j*s + l in q = 2 on (27, 11) (b=5, s=1)
    res_good_27 = simulate_five_schedule(5, 1, u_rule=None, check_full_matrix=False)
    res_bad_u_27 = simulate_five_schedule(
        5, 1, u_rule=lambda q, s, j_blk, l_rem: j_blk * s + l_rem, check_full_matrix=False
    )
    assert res_good_27["ok"] is True
    assert res_bad_u_27["ok"] is False
    assert res_bad_u_27["failure_step"] == 2
    caught = False
    try:
        assert res_bad_u_27["ok"], res_bad_u_27["failure_reason"]
    except AssertionError:
        caught = True
    assert caught
    caught_count += 1

    # NC4: Cycle length bound l <= f: gamma_3 does not exist over F_{2^2} (f = 2 < 3)
    assert sum(f4_counts.values()) == 105
    assert f4_counts[(1, 0, 2)] == 14
    c_gamma3_f4 = f4_counts[(1, 2, 0)]
    caught = False
    try:
        assert c_gamma3_f4 > 0, "standard 3-cycle gamma_3 has zero flags over F_{2^2}"
    except AssertionError:
        caught = True
    assert caught
    caught_count += 1

    # NC5: Combinatorial breakdown of Five.md q=0 when b < s: (b, s) = (1, 2) -> (9, 4)
    # Only b = 1 step runs instead of s = 2, leaving V_{b+1} unconsumed (residual length 4 != 3).
    b5, s5 = 1, 2
    assert b5 < s5 and 2 * b5 < 3 * s5
    res_oob = simulate_five_schedule(b5, s5, check_full_matrix=False, check_symbolic_invariants=False)
    assert res_oob["ok"] is False
    assert "final permutation mismatch" in res_oob["failure_reason"]
    caught = False
    try:
        assert res_oob["ok"], res_oob["failure_reason"]
    except AssertionError:
        caught = True
    assert caught
    caught_count += 1

    # NC6: Misapplying Cut.md to 3s <= 2b breaks discriminant n'^2 < 5m'(n'-m'): (27, 11) -> (7, 1)
    b6, s6 = 5, 1
    assert 3 * s6 <= 2 * b6
    simulate_cut_md(b6, s6, check_full_matrix=False)
    n_cut, m_cut = 2 * s6 + b6, s6
    assert (n_cut, m_cut) == (7, 1)
    disc_cut = 5 * m_cut * (n_cut - m_cut) - n_cut * n_cut
    assert disc_cut == -19
    caught = False
    try:
        assert disc_cut > 0, "Cut.md image (7,1) violates n'^2 < 5m'(n'-m')"
    except AssertionError:
        caught = True
    assert caught
    caught_count += 1

    # NC7: Premature direct-sum cut at z = 4 on a completed 5-cycle prefix fails M(w)[4][4] == 4
    # Replay step 0 of (12, 5) up to the completed 5-cycle prefix (X_0, U_0, T_0, V_2, V_0)
    w = rotation_perm(12, 5)
    L = list(range(12))
    pi = {x: (x + 5) % 12 for x in range(12)}
    pos_of = {x: x for x in range(12)}
    for prefix_end, exch in [(0, None), (1, 4), (2, 2), (3, None)]:
        pending = exch
        while w[prefix_end] > prefix_end + 1:
            k = w[prefix_end]
            j = k - 1
            crossed, moving = L[j], L[k]
            L[j], L[k] = L[k], L[j]
            pos_of[L[j]], pos_of[L[k]] = j, k
            if pending is not None and crossed == pending:
                pi[crossed], pi[moving] = pi[moving], pi[crossed]
                pending = None
            w = tuple(pos_of[pi[L[p]]] for p in range(12))
        assert w[prefix_end] == prefix_end + 1 and pending is None
    assert check_direct_sum_rank_matrix(w, 5) is True
    m_step0 = rank_matrix(w)
    assert m_step0[5][5] == 5
    premature_f_stable = (m_step0[4][4] == 4)
    caught = False
    try:
        assert premature_f_stable, f"premature cut at z=4 fails F-stability: M[4][4]={m_step0[4][4]}"
    except AssertionError:
        caught = True
    assert caught
    caught_count += 1

    # NC8: Discriminant breakdown of Five.md q=0 in the gap s < b < 3s/2: (b, s) = (4, 3) -> (26, 11)
    # The permutation reduction still executes combinatorially to id_3 oplus rot(4, 3),
    # yet h = 4 violates h^2 < 5s(h - s) (16 >= 15), showing why the cutoff 3s <= 2b is tighter than b >= s.
    b8, s8 = 4, 3
    assert s8 < b8 and 2 * b8 < 3 * s8
    res_gap = simulate_five_schedule(b8, s8, check_full_matrix=False, check_symbolic_invariants=True)
    assert res_gap["ok"] is True
    assert res_gap["h"] == 4
    disc8 = 5 * s8 * (res_gap["h"] - s8) - res_gap["h"] * res_gap["h"]
    assert disc8 == -1
    caught = False
    try:
        assert disc8 > 0, "Five.md q=0 residual (4, 3) violates h^2 < 5s(h - s)"
    except AssertionError:
        caught = True
    assert caught
    caught_count += 1

    return caught_count


# ---------------------------------------------------------------------------
# Main execution
# ---------------------------------------------------------------------------

def main():
    # 1. Exact finite-field complete flag variety checks over F_{2^2}, F_{2^3}, F_{3^2}
    ff_specs = [
        ("F_4", 2, [1, 1, 1]),      # x^2 + x + 1
        ("F_8", 2, [1, 1, 0, 1]),   # x^3 + x + 1
        ("F_9", 3, [1, 0, 1]),      # x^2 + 1
    ]
    total_flags_enum = 0
    hecke_identities_checked = 0
    f4_counts = None

    for name, p, poly in ff_specs:
        F = FiniteField(p, poly)
        counts, n_flags = enumerate_flags_dim3(F)
        total_flags_enum += n_flags
        assert n_flags == (F.q * F.q + F.q + 1) * (F.q + 1)
        if name == "F_4":
            f4_counts = counts

        # Check all Hecke-trace identities and sw/ws trace equality
        for w in counts:
            # Duality check
            assert counts[w] == counts[dual_perm(w)]
            for j in range(2):
                if is_legal_t_move(w, j):
                    t = conj_swap(w, j)
                    v = left_swap(w, j)
                    if w[j] < w[j + 1]:
                        assert counts[w] == counts[t]
                    else:
                        assert counts[w] == F.q * counts[t] + (F.q - 1) * counts[v]
                        # Verify c(sw) == c(ws) trace identity (distinct from labeled-digraph rule!)
                        assert counts[v] == counts[right_swap(w, j)]
                    hecke_identities_checked += 1

        # Check direct-sum formula c(w1 oplus w2) = [3 choose 1]_p * c(w1) * c(w2)
        binom_3_1_p = p * p + p + 1
        c_id2 = p + 1
        c_g2 = F.q - p
        assert counts[(0, 1, 2)] == binom_3_1_p * c_id2
        assert counts[(1, 0, 2)] == binom_3_1_p * c_g2
        assert counts[(0, 2, 1)] == binom_3_1_p * c_g2
        # Check cycle length rule l <= f
        if F.f < 3:
            assert counts[(1, 2, 0)] == 0
        else:
            assert counts[(1, 2, 0)] > 0

    # 2. Direct finite-field realization of rounds/118/Descent.md over F_{2^5} and F_{3^5}
    f5_specs = [
        ("F_32", 2, [1, 0, 1, 0, 0, 1]),    # x^5 + x^2 + 1 over F_2
        ("F_243", 3, [1, 2, 0, 0, 0, 1]),   # x^5 + 2x + 1 over F_3
    ]
    descent_realizations = 0
    for name, p, poly in f5_specs:
        F5 = FiniteField(p, poly)
        # Base (2, 1) -> (3, 1) -> dual (3, 2) -> (7, 2) (exercises m < d < 2m!)
        flag_2_1 = build_moore_rotation_flag(F5, 2, 1)
        assert permutation_from_rank_matrix(
            flag_intersection_matrix_ff(F5, flag_2_1, [apply_frob_subspace(F5, s) for s in flag_2_1], 2)
        ) == rotation_perm(2, 1)

        flag_3_1 = descent_complement_flag_ff(F5, flag_2_1, 2, 1)
        assert permutation_from_rank_matrix(
            flag_intersection_matrix_ff(F5, flag_3_1, [apply_frob_subspace(F5, s) for s in flag_3_1], 3)
        ) == rotation_perm(3, 1)
        descent_realizations += 1

        flag_3_2 = dualize_flag_ff(F5, flag_3_1, 3)
        assert permutation_from_rank_matrix(
            flag_intersection_matrix_ff(F5, flag_3_2, [apply_frob_subspace(F5, s) for s in flag_3_2], 3)
        ) == rotation_perm(3, 2)

        flag_7_2 = descent_complement_flag_ff(F5, flag_3_2, 3, 2)
        assert permutation_from_rank_matrix(
            flag_intersection_matrix_ff(F5, flag_7_2, [apply_frob_subspace(F5, s) for s in flag_7_2], 7)
        ) == rotation_perm(7, 2)
        descent_realizations += 1

        # Base (5, 2) -> dual (5, 3) -> (10, 3)
        flag_5_2 = build_moore_rotation_flag(F5, 5, 2)
        assert permutation_from_rank_matrix(
            flag_intersection_matrix_ff(F5, flag_5_2, [apply_frob_subspace(F5, s) for s in flag_5_2], 5)
        ) == rotation_perm(5, 2)

        flag_5_3 = dualize_flag_ff(F5, flag_5_2, 5)
        assert permutation_from_rank_matrix(
            flag_intersection_matrix_ff(F5, flag_5_3, [apply_frob_subspace(F5, s) for s in flag_5_3], 5)
        ) == rotation_perm(5, 3)

        flag_10_3 = descent_complement_flag_ff(F5, flag_5_3, 5, 3)
        assert permutation_from_rank_matrix(
            flag_intersection_matrix_ff(F5, flag_10_3, [apply_frob_subspace(F5, s) for s in flag_10_3], 10)
        ) == rotation_perm(10, 3)
        descent_realizations += 1

    # 3. Universal polynomial identities over Z
    poly_id_count = verify_universal_polynomial_identities()

    # 4. Targeted Five.md symbolic-invariant + Coxeter/rank-matrix verification
    # Covers q=0,1,2,3,5; boundaries 2b=3s, 2b=5s-1, 2b=5s, 2b=5s+1, 2b=9s-1, 2h=7s-1;
    # 2qs + l >= b overlap regime; and both coprime and non-coprime (b, s).
    five_cases = [
        (3, 2, True),    # (19, 8): q=0, lower boundary 2b=3s
        (2, 1, True),    # (12, 5): q=0, upper boundary 2b=5s-1
        (6, 4, True),    # (38, 16): q=0, non-coprime, 2b=3s
        (7, 3, True),    # (41, 17): q=0, 2b=5s-1
        (3, 1, True),    # (17, 7): q=1, degree-4 obstruction, j=q-1 only
        (4, 1, True),    # (22, 9): q=1, upper boundary 2b=9s-1
        (5, 2, True),    # (29, 12): q=1, 2b=5s, hits 2qs+l = b
        (8, 3, False),   # (46, 19): q=1, hits 2qs+l >= b for l=2
        (13, 3, False),  # (71, 29): q=1, upper boundary 2h = 7s-1
        (5, 1, True),    # (27, 11): q=2, first j > q-1 chain step
        (9, 2, False),   # (49, 20): q=2, 2qs+l = b overlap
        (10, 2, False),  # (54, 22): q=2, non-coprime
        (7, 1, True),    # (37, 15): q=3, chain length 3
        (13, 2, False),  # (69, 28): q=3, 2qs+l = b overlap
        (11, 1, False),  # (57, 23): q=5, deep chain
        (21, 5, False),  # (115, 47): q=2, s=5, hits 2qs+l >= b for l=1,2,3,4
    ]
    five_total_t = 0
    five_total_v = 0
    five_full_matrix_steps = 0
    five_four_cycles = 0
    five_five_cycles = 0
    for b, s, full_mat in five_cases:
        res = simulate_five_schedule(b, s, check_full_matrix=full_mat, check_symbolic_invariants=True)
        assert res["ok"], res
        q = res["q"]
        if q == 0:
            assert res["five_cycles"] == s
            assert res["four_cycles"] == b - s
            assert res["fixed"] == s
        else:
            assert res["five_cycles"] == (q + 1) * s
            assert res["four_cycles"] == b - (q + 1) * s
            assert res["fixed"] == q * s
        assert 5 * res["five_cycles"] + 4 * res["four_cycles"] + res["fixed"] + res["h"] == res["n"]
        five_total_t += res["t_moves"]
        five_total_v += res["v_moves"]
        five_full_matrix_steps += res["full_matrix_steps"]
        five_four_cycles += res["four_cycles"]
        five_five_cycles += res["five_cycles"]

    # 5. Cut.md 5-interval verification + base-case conjugation + full induction tree (n <= 200)
    cut_cases = [(1, 1), (1, 2), (2, 3), (4, 3), (7, 5)]
    cut_total_t = 0
    cut_total_v = 0
    for b, s in cut_cases:
        tm, vm = simulate_cut_md(b, s, check_full_matrix=True)
        cut_total_t += tm
        cut_total_v += vm

    base_5_2_t_steps = verify_single_cycle_conjugation_base_cases()
    ind_pairs, ind_max_depth, ind_branches = verify_induction_tree(200)

    # 6. Eight substantive single-assert negative controls
    nc_caught = run_negative_controls(f4_counts)
    assert nc_caught == 8


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    main()
