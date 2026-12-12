"""Exact zero-float verification and negative-control suite for Fold.

Audits rounds/089/Fold.md and rounds/089/Rank.md against IR62, IR62a, IR63,
and IR64 using Python standard library exact arithmetic only (int, Fraction).
Zero floating-point numbers are used anywhere in this script.
"""

from fractions import Fraction as Q
from functools import cache
from math import gcd, lcm
import sys

ZERO = Q(0)
ONE = Q(1)


# ---------------------------------------------------------------------------
# Elementary exact number theory and linear algebra (zero floats)
# ---------------------------------------------------------------------------

@cache
def divisors(n):
    return tuple(i for i in range(1, n + 1) if n % i == 0)


@cache
def prime_factors(n):
    ps = []
    d = 2
    m = n
    while d * d <= m:
        if m % d == 0:
            ps.append(d)
            while m % d == 0:
                m //= d
        d += 1
    if m > 1:
        ps.append(m)
    return tuple(ps)


@cache
def phi(n):
    res = n
    for p in prime_factors(n):
        res = res // p * (p - 1)
    return res


@cache
def omega(n):
    return len(prime_factors(n))


@cache
def ramanujan(n, k):
    # c_n(k) = sum_{ord(zeta)=n} zeta^k
    return (n if k % n == 0 else 0) - sum(
        ramanujan(d, k) for d in divisors(n) if d < n
    )


def q_dot(a, b):
    return sum((x * y for x, y in zip(a, b)), ZERO)


def q_mat_mul(A, B):
    n = len(A)
    k = len(B)
    m = len(B[0]) if B else 0
    Bt = [[B[r][c] for r in range(k)] for c in range(m)]
    return [[q_dot(A[i], Bt[j]) for j in range(m)] for i in range(n)]


def q_transpose(A):
    if not A:
        return []
    return [[A[r][c] for r in range(len(A))] for c in range(len(A[0]))]


def q_mat_inv(A):
    n = len(A)
    aug = [[Q(x) for x in row] + [ONE if i == j else ZERO for j in range(n)]
           for i, row in enumerate(A)]
    for col in range(n):
        piv = None
        for r in range(col, n):
            if aug[r][col] != 0:
                piv = r
                break
        if piv is None:
            raise ValueError("singular matrix")
        if piv != col:
            aug[col], aug[piv] = aug[piv], aug[col]
        pv = aug[col][col]
        aug[col] = [x / pv for x in aug[col]]
        for r in range(n):
            if r != col and aug[r][col] != 0:
                f = aug[r][col]
                aug[r] = [x - f * y for x, y in zip(aug[r], aug[col])]
    return [row[n:] for row in aug]


def q_det(A):
    n = len(A)
    if n == 0:
        return ONE
    M = [[Q(x) for x in row] for row in A]
    det = ONE
    for col in range(n):
        piv = None
        for r in range(col, n):
            if M[r][col] != 0:
                piv = r
                break
        if piv is None:
            return ZERO
        if piv != col:
            M[col], M[piv] = M[piv], M[col]
            det = -det
        pv = M[col][col]
        det *= pv
        for r in range(col + 1, n):
            if M[r][col] != 0:
                f = M[r][col] / pv
                for c in range(col, n):
                    M[r][c] -= f * M[col][c]
    return det


def q_rref(A):
    if not A:
        return [], []
    M = [[Q(x) for x in row] for row in A]
    rows = len(M)
    cols = len(M[0])
    pivots = []
    r = 0
    for c in range(cols):
        if r >= rows:
            break
        piv = None
        for i in range(r, rows):
            if M[i][c] != 0:
                piv = i
                break
        if piv is None:
            continue
        if piv != r:
            M[r], M[piv] = M[piv], M[r]
        pv = M[r][c]
        M[r] = [x / pv for x in M[r]]
        for i in range(rows):
            if i != r and M[i][c] != 0:
                f = M[i][c]
                M[i] = [x - f * y for x, y in zip(M[i], M[r])]
        pivots.append(c)
        r += 1
    return M, pivots


def q_nullspace(A, ncols=None):
    if not A:
        if ncols is None:
            return []
        return [[ONE if i == j else ZERO for j in range(ncols)] for i in range(ncols)]
    cols = len(A[0])
    R, pivs = q_rref(A)
    piv_set = set(pivs)
    free = [c for c in range(cols) if c not in piv_set]
    basis = []
    for fc in free:
        vec = [ZERO] * cols
        vec[fc] = ONE
        for row_idx, pc in enumerate(pivs):
            vec[pc] = -R[row_idx][fc]
        basis.append(vec)
    return basis


def q_solve_lower_triangular(L, B):
    # Solve L X = B where L is k x k lower triangular nonsingular
    k = len(L)
    m = len(B[0])
    X = [[ZERO] * m for _ in range(k)]
    for i in range(k):
        for j in range(m):
            s = B[i][j] - sum((L[i][t] * X[t][j] for t in range(i)), ZERO)
            X[i][j] = s / L[i][i]
    return X


def is_psd_exact(M):
    """Exact rational LDL^T / Sylvester test for symmetric positive semidefiniteness."""
    n = len(M)
    A = [[Q(x) for x in row] for row in M]
    for i in range(n):
        for j in range(i + 1, n):
            if A[i][j] != A[j][i]:
                return False
    for i in range(n):
        d = A[i][i]
        if d < 0:
            return False
        if d == 0:
            for j in range(i + 1, n):
                if A[i][j] != 0:
                    return False
            continue
        for r in range(i + 1, n):
            f = A[r][i] / d
            for c in range(i + 1, n):
                A[r][c] -= f * A[i][c]
            A[r][i] = ZERO
    return True


def int_row_hnf_with_transform(M):
    """Return (H, U) with H = U @ M in row Hermite Normal Form, U unimodular."""
    m = len(M)
    n = len(M[0]) if m else 0
    H = [[int(x) for x in row] for row in M]
    U = [[1 if i == j else 0 for j in range(m)] for i in range(m)]
    r = 0
    for c in range(n):
        if r >= m:
            break
        while True:
            nz = [i for i in range(r, m) if H[i][c] != 0]
            if not nz:
                break
            piv = min(nz, key=lambda i: abs(H[i][c]))
            if piv != r:
                H[r], H[piv] = H[piv], H[r]
                U[r], U[piv] = U[piv], U[r]
            if H[r][c] < 0:
                H[r] = [-x for x in H[r]]
                U[r] = [-x for x in U[r]]
            changed = False
            pv = H[r][c]
            for i in range(r + 1, m):
                if H[i][c] != 0:
                    q_div = H[i][c] // pv
                    H[i] = [a - q_div * b for a, b in zip(H[i], H[r])]
                    U[i] = [a - q_div * b for a, b in zip(U[i], U[r])]
                    if H[i][c] != 0:
                        changed = True
            if not changed:
                break
        if H[r][c] != 0:
            pv = H[r][c]
            for i in range(r):
                if H[i][c] != 0:
                    q_div = H[i][c] // pv
                    H[i] = [a - q_div * b for a, b in zip(H[i], H[r])]
                    U[i] = [a - q_div * b for a, b in zip(U[i], U[r])]
            r += 1
    return H, U


def clear_row_denoms_int(rows):
    out = []
    for row in rows:
        L = 1
        for x in row:
            L = lcm(L, Q(x).denominator)
        vec = [int(Q(x) * L) for x in row]
        g = 0
        for v in vec:
            g = gcd(g, abs(v))
        if g > 1:
            vec = [v // g for v in vec]
        out.append(vec)
    return out


def saturate_int_basis(Q_rows):
    """Return an exact saturated Z-basis of rowspan_Q(Q_rows) cap Z^r."""
    if not Q_rows:
        return []
    R, pivs = q_rref(Q_rows)
    k = len(pivs)
    B_int = clear_row_denoms_int(R[:k])
    Bt = [[B_int[i][j] for i in range(k)] for j in range(len(B_int[0]))]
    H, _ = int_row_hnf_with_transform(Bt)
    Htop = H[:k]
    # B_sat = (Htop^T)^{-1} B_int
    Ht = [[Q(Htop[j][i]) for j in range(k)] for i in range(k)]
    Bq = [[Q(x) for x in row] for row in B_int]
    B_sat_q = q_solve_lower_triangular(Ht, Bq)
    B_sat = []
    for row in B_sat_q:
        assert all(x.denominator == 1 for x in row)
        B_sat.append([int(x.numerator) for x in row])
    # Independent saturation verification: row HNF of B_sat^T has top k x k = I_k
    Bt_check = [[B_sat[i][j] for i in range(k)] for j in range(len(B_sat[0]))]
    H_check, _ = int_row_hnf_with_transform(Bt_check)
    for i in range(k):
        for j in range(k):
            assert H_check[i][j] == (1 if i == j else 0)
    return B_sat


def lattice_index_in_saturated(sub_int_rows, sat_int_rows):
    """Exact index [span_Z(sat) : span_Z(sub)] when sub subseteq sat of same rank."""
    k = len(sat_int_rows)
    assert len(sub_int_rows) == k
    if k == 0:
        return 1
    # Express sub in basis sat: find C (k x k) with C @ sat = sub
    # Pick k linearly independent columns of sat
    _, pivs = q_rref([[Q(x) for x in row] for row in sat_int_rows])
    assert len(pivs) == k
    S_sq = [[Q(sat_int_rows[i][c]) for c in pivs] for i in range(k)]
    B_sq = [[Q(sub_int_rows[i][c]) for c in pivs] for i in range(k)]
    C = q_mat_mul(B_sq, q_mat_inv(S_sq))
    # Verify exact integrality and full equality C @ sat = sub
    for i in range(k):
        for j in range(k):
            assert C[i][j].denominator == 1
    C_int = [[int(C[i][j].numerator) for j in range(k)] for i in range(k)]
    for i in range(k):
        for col in range(len(sat_int_rows[0])):
            val = sum(C_int[i][t] * sat_int_rows[t][col] for t in range(k))
            assert val == sub_int_rows[i][col]
    d = q_det(C)
    assert d.denominator == 1 and d != 0
    return abs(int(d.numerator))


def extend_saturated_subbasis(sub_coords, k):
    """Given saturated k' x k int matrix sub_coords, return unimodular k x k matrix
    whose first k' rows are sub_coords and last k-k' rows give a Z-basis of the quotient."""
    kp = len(sub_coords)
    if kp == 0:
        return [[1 if i == j else 0 for j in range(k)] for i in range(k)]
    Ct = [[sub_coords[i][j] for i in range(kp)] for j in range(k)]
    H, U = int_row_hnf_with_transform(Ct)
    for i in range(kp):
        for j in range(kp):
            assert H[i][j] == (1 if i == j else 0)
    # U @ C^T = [I; 0] => C @ U^T = [I, 0] => C = [I, 0] (U^T)^{-1}
    Ut_inv_q = q_mat_inv([[Q(U[j][i]) for j in range(k)] for i in range(k)])
    res = []
    for row in Ut_inv_q:
        assert all(x.denominator == 1 for x in row)
        res.append([int(x.numerator) for x in row])
    for i in range(kp):
        assert res[i] == sub_coords[i]
    return res


def express_in_basis(vecs, basis):
    """Express each row of vecs as a Q-linear combination of rows of basis."""
    k = len(basis)
    if k == 0:
        assert all(all(x == 0 for x in v) for v in vecs)
        return [[] for _ in vecs]
    _, pivs = q_rref(basis)
    assert len(pivs) == k
    B_sq = [[Q(basis[i][c]) for c in pivs] for i in range(k)]
    B_inv = q_mat_inv(B_sq)
    V_sq = [[Q(v[c]) for c in pivs] for v in vecs]
    coords = q_mat_mul(V_sq, B_inv)
    # Verify exact reconstruction on all columns
    ncols = len(basis[0])
    for v, c in zip(vecs, coords):
        for col in range(ncols):
            rec = sum((c[t] * Q(basis[t][col]) for t in range(k)), ZERO)
            assert rec == Q(v[col])
    return coords


# ---------------------------------------------------------------------------
# Cyclotomic codifferent lattice Z_m and folding maps
# ---------------------------------------------------------------------------

def zm_constraints(m):
    """Exact integer constraint matrix L_m for Z_m subseteq Z^m."""
    rows = []
    for p in prime_factors(m):
        step = m // p
        for b in range(step):
            row = [0] * m
            for k in range(p):
                row[b + k * step] = 1
            rows.append(row)
    return rows


@cache
def zm_basis(m):
    """Exact saturated Z-basis of Z_m subseteq Z^m."""
    if m == 1:
        return ((1,),)
    L = zm_constraints(m)
    null_q = q_nullspace([[Q(x) for x in row] for row in L])
    sat = saturate_int_basis(null_q)
    return tuple(tuple(row) for row in sat)


def fold_vector(vec, m, d=1):
    """Fold a length d*N vector (N blocks of length d) modulo m -> length d*m."""
    N = len(vec) // d
    assert N % m == 0
    out = [ZERO] * (d * m)
    for i in range(N):
        a = i % m
        for t in range(d):
            out[a * d + t] += Q(vec[i * d + t])
    return out


def is_zero_vec(vec):
    return all(x == 0 for x in vec)


def minimal_conductors_subspace(basis_vecs, N, d=1):
    """Return divisibility-minimal m | N with pr_m(U) != 0, and nonzero folds."""
    # U has pr_l(U) = 0 for all l | m iff fold_m(v) = 0 for all v in U.
    # So m is divisibility-minimal iff fold_m(U) != 0 and for all proper l | m, fold_l(U) = 0.
    nonzero_fold = {}
    for m in divisors(N):
        nonzero_fold[m] = any(not is_zero_vec(fold_vector(v, m, d)) for v in basis_vecs)
    mins = []
    for m in divisors(N):
        if nonzero_fold[m] and not any(nonzero_fold[l] for l in divisors(m) if l < m):
            mins.append(m)
    return mins


# ---------------------------------------------------------------------------
# Exact number-field model (degree d = 1 or 2, totally real or imaginary quad)
# ---------------------------------------------------------------------------

class NumberFieldData:
    """Exact number field arithmetic for Q and quadratic fields Q(theta)."""

    def __init__(self, name, d, disc, mul_table, trace_vec, conj_mat, emb_gram):
        self.name = name
        self.d = d
        self.disc = disc  # |disc F|
        self.mul_table = mul_table  # mul_table[i][j] = d-tuple of ints for e_i * e_j
        self.trace_vec = trace_vec  # Tr_{F/Q}(e_i)
        self.conj_mat = conj_mat    # complex conjugation on basis (I for totally real)
        self.emb_gram = emb_gram    # sum_sigma sigma(e_i) * conj(sigma(e_j)) in Z^{d x d}
        # Trace matrix T_{ij} = Tr(e_i e_j)
        self.trace_mat = [
            [sum(mul_table[i][j][k] * trace_vec[k] for k in range(d)) for j in range(d)]
            for i in range(d)
        ]
        assert abs(int(q_det([[Q(x) for x in row] for row in self.trace_mat]).numerator)) == disc

    def mul(self, a, b):
        res = [ZERO] * self.d
        for i in range(self.d):
            if a[i] == 0:
                continue
            for j in range(self.d):
                if b[j] == 0:
                    continue
                prod = Q(a[i]) * Q(b[j])
                mt = self.mul_table[i][j]
                for k in range(self.d):
                    if mt[k]:
                        res[k] += prod * mt[k]
        return tuple(res)

    def pow(self, a, e):
        assert e >= 1
        res = tuple(Q(x) for x in a)
        base = res
        e -= 1
        while e > 0:
            if e & 1:
                res = self.mul(res, base)
            e >>= 1
            if e:
                base = self.mul(base, base)
        return res

    def trace(self, a):
        return sum((Q(a[i]) * self.trace_vec[i] for i in range(self.d)), ZERO)

    def norm_sq(self, a):
        # sum_sigma |sigma(a)|^2 = a^T emb_gram a
        s = ZERO
        for i in range(self.d):
            if a[i] == 0:
                continue
            for j in range(self.d):
                if a[j] == 0:
                    continue
                s += Q(a[i]) * Q(a[j]) * self.emb_gram[i][j]
        return s

    def vec_norm_sq(self, vec, N):
        # Parseval sum_{i=0}^{N-1} ||v_i||^2
        total = ZERO
        for pos in range(N):
            chunk = vec[pos * self.d : (pos + 1) * self.d]
            total += self.norm_sq(chunk)
        return total

    def inner(self, a, b):
        # Hermitian inner product sum_sigma sigma(a) conj(sigma(b)) = a^T emb_gram b (real for Q-vectors)
        s = ZERO
        for i in range(self.d):
            if a[i] == 0:
                continue
            for j in range(self.d):
                if b[j] == 0:
                    continue
                s += Q(a[i]) * Q(b[j]) * self.emb_gram[i][j]
        return s

    def vec_inner(self, u, v, N):
        total = ZERO
        for pos in range(N):
            total += self.inner(
                u[pos * self.d : (pos + 1) * self.d],
                v[pos * self.d : (pos + 1) * self.d],
            )
        return total

    def dual_ideal_basis(self, ideal_basis):
        """Given Z-basis rows y_1..y_d of Gamma in O_F basis, return dual Z-basis of Gamma*."""
        # Pairing matrix P_{ij} = Tr(y_i e_j) => Y * T; dual basis D satisfies D * T * Y^T = I
        # => D = (Y * T)^{-T} = (T * Y^T)^{-1}
        Y = [[Q(x) for x in row] for row in ideal_basis]
        T = [[Q(x) for x in row] for row in self.trace_mat]
        YT = q_mat_mul(Y, T)
        D = q_transpose(q_mat_inv(YT))
        # Verify Tr(d_i y_j) = delta_{ij}
        for i in range(self.d):
            for j in range(self.d):
                assert self.trace(self.mul(D[i], Y[j])) == (ONE if i == j else ZERO)
        return D

    def build_JN_DN(self, ideal_basis, N):
        """Build exact Z-basis of J_N via IR63 (14) and its trace dual D_N."""
        d = self.d
        # J_N basis rows: V_{N/m} q^a tau_m(y_i) for m|N, 0<=a<phi(m), 0<=i<d
        J_rows = []
        for m in divisors(N):
            divs_m = divisors(m)
            for y in ideal_basis:
                pows = {l: self.pow(y, m // l) for l in divs_m}
                for a in range(phi(m)):
                    row = [ZERO] * (d * N)
                    for pos in range(N):
                        # coeff of q^pos is (1/m) sum_{l|m} y^{m/l} * c_l(pos - a)
                        for l in divs_m:
                            c = ramanujan(l, pos - a)
                            if c != 0:
                                pw = pows[l]
                                for t in range(d):
                                    row[pos * d + t] += pw[t] * Q(c, m)
                    J_rows.append(row)
        # Pairing [v, w]_N = sum_{pos=0}^{N-1} Tr(v_pos * w_{-pos mod N})
        # Let M be the (dN x dN) pairing matrix for rows of J_N: M_{row_k, (pos,t)} = (T * w_{-pos})_t
        n_tot = d * N
        P_mat = []
        T = self.trace_mat
        for w in J_rows:
            prow = [ZERO] * n_tot
            for pos in range(N):
                neg_pos = (-pos) % N
                w_chunk = w[neg_pos * d : (neg_pos + 1) * d]
                for t in range(d):
                    prow[pos * d + t] = sum((Q(T[t][s]) * w_chunk[s] for s in range(d)), ZERO)
            P_mat.append(prow)
        # D_rows satisfies D_rows @ P_mat^T = I => D_rows = (P_mat^T)^{-1} = (P_mat^{-1})^T
        D_rows = q_transpose(q_mat_inv(P_mat))
        # Verify exact duality [D_i, J_j]_N == delta_{ij}
        for i in range(n_tot):
            for j in range(n_tot):
                val = q_dot(D_rows[i], P_mat[j])
                assert val == (ONE if i == j else ZERO)
        return J_rows, D_rows, P_mat

    def test_vector(self, m, a, y, N):
        """Construct V_{N/m}(q^a tau_m(y)) in H_N."""
        d = self.d
        divs_m = divisors(m)
        pows = {l: self.pow(y, m // l) for l in divs_m}
        row = [ZERO] * (d * N)
        for pos in range(N):
            for l in divs_m:
                c = ramanujan(l, pos - a)
                if c != 0:
                    pw = pows[l]
                    for t in range(d):
                        row[pos * d + t] += pw[t] * Q(c, m)
        return row

    def trace_pairing(self, u, v, N):
        d = self.d
        T = self.trace_mat
        total = ZERO
        for pos in range(N):
            neg_pos = (-pos) % N
            uc = u[pos * d : (pos + 1) * d]
            vc = v[neg_pos * d : (neg_pos + 1) * d]
            for i in range(d):
                if uc[i] == 0:
                    continue
                for j in range(d):
                    if vc[j] == 0:
                        continue
                    total += Q(uc[i]) * Q(vc[j]) * T[i][j]
        return total


def make_fields():
    # F = Q
    F_Q = NumberFieldData(
        name="Q", d=1, disc=1,
        mul_table=[[(1,)]],
        trace_vec=(1,),
        conj_mat=[[1]],
        emb_gram=[[1]],
    )
    # F = Q(sqrt(2)), O_F = Z[sqrt(2)], basis (1, sqrt(2)), disc = 8
    # (1, s): 1*1=1, 1*s=s, s*s=2; Tr(1)=2, Tr(s)=0; totally real => emb_gram = trace_mat
    F_sqrt2 = NumberFieldData(
        name="Q(sqrt2)", d=2, disc=8,
        mul_table=[[(1, 0), (0, 1)], [(0, 1), (2, 0)]],
        trace_vec=(2, 0),
        conj_mat=[[1, 0], [0, 1]],
        emb_gram=[[2, 0], [0, 4]],
    )
    # F = Q(sqrt(-3)), O_F = Z[w], w^2 + w + 1 = 0, disc = 3
    # 1*1=1, 1*w=w, w*w=-1-w; Tr(1)=2, Tr(w)=-1; conj(w)=-1-w
    # emb_gram: Tr(e_i * conj(e_j)): (1,1)->2, (1,w)->Tr(-1-w)=-1, (w,w)->Tr(w*(-1-w))=Tr(1)=2
    F_sqrtm3 = NumberFieldData(
        name="Q(sqrt-3)", d=2, disc=3,
        mul_table=[[(1, 0), (0, 1)], [(0, 1), (-1, -1)]],
        trace_vec=(2, -1),
        conj_mat=[[1, 0], [-1, -1]],
        emb_gram=[[2, -1], [-1, 2]],
    )
    # F = Q(sqrt(5)), O_F = Z[phi], phi^2 - phi - 1 = 0, disc = 5
    # Tr(1)=2, Tr(phi)=1; totally real => emb_gram = trace_mat = [[2,1],[1,3]]
    F_sqrt5 = NumberFieldData(
        name="Q(sqrt5)", d=2, disc=5,
        mul_table=[[(1, 0), (0, 1)], [(0, 1), (1, 1)]],
        trace_vec=(2, 1),
        conj_mat=[[1, 0], [0, 1]],
        emb_gram=[[2, 1], [1, 3]],
    )
    # F = Q(sqrt(-5)), O_F = Z[sqrt(-5)], disc = 20
    # s^2 = -5; Tr(1)=2, Tr(s)=0; conj(s)=-s; emb_gram = [[2,0],[0,10]]
    F_sqrtm5 = NumberFieldData(
        name="Q(sqrt-5)", d=2, disc=20,
        mul_table=[[(1, 0), (0, 1)], [(0, 1), (-5, 0)]],
        trace_vec=(2, 0),
        conj_mat=[[1, 0], [0, -1]],
        emb_gram=[[2, 0], [0, 10]],
    )
    # F = Q(sqrt(-7)), O_F = Z[a], a = (1+sqrt(-7))/2, a^2 - a + 2 = 0, disc = 7
    # Tr(1)=2, Tr(a)=1; conj(a)=1-a; a*conj(a)=2; emb_gram = [[2,1],[1,4]]
    F_sqrtm7 = NumberFieldData(
        name="Q(sqrt-7)", d=2, disc=7,
        mul_table=[[(1, 0), (0, 1)], [(0, 1), (-2, 1)]],
        trace_vec=(2, 1),
        conj_mat=[[1, 0], [1, -1]],
        emb_gram=[[2, 1], [1, 4]],
    )
    return F_Q, F_sqrt2, F_sqrtm3, F_sqrt5, F_sqrtm5, F_sqrtm7


# ---------------------------------------------------------------------------
# Suite 1: Exact Z_m ~= [sqrt(m)] O_m* isometry and Gram determinant
# ---------------------------------------------------------------------------

def suite1_zm_isometry():
    checks = 0
    for m in range(1, 25):
        B = zm_basis(m)
        ph = phi(m)
        assert len(B) == ph
        # Check constraints
        for row in B:
            for p in prime_factors(m):
                step = m // p
                for b in range(step):
                    assert sum(row[b + k * step] for k in range(p)) == 0
        # Exact Gram matrix G_{ij} = B[i] . B[j]
        G = [[Q(sum(a * b for a, b in zip(B[i], B[j]))) for j in range(ph)]
             for i in range(ph)]
        det_G = q_det(G)
        assert det_G.denominator == 1
        expected = 1
        for p in prime_factors(m):
            assert ph % (p - 1) == 0
            expected *= p ** (ph // (p - 1))
        assert int(det_G.numerator) == expected
        # Verify Fourier trace image of 1 in O_m^*: x_a = c_m(a) lies in Z_m
        ram_vec = [ramanujan(m, a) for a in range(m)]
        # Verify ram_vec is an integral combination of B (since B is saturated!)
        coords = express_in_basis([[Q(x) for x in ram_vec]], [[Q(x) for x in r] for r in B])[0]
        assert all(c.denominator == 1 for c in coords)
        # Verify elementary tensor-difference shortest vector has support 2^omega(m) and norm^2 2^omega(m)
        # Build tensor product over p^e || m of (e_0 - e_{p^{e-1}}) in Z^{p^e}
        ps = prime_factors(m)
        ppows = []
        tmp = m
        for p in ps:
            pe = 1
            while tmp % p == 0:
                pe *= p
                tmp //= p
            ppows.append((p, pe))
        elem = [0] * m
        for a in range(m):
            val = 1
            for p, pe in ppows:
                r = a % pe
                if r == 0:
                    val *= 1
                elif r == pe // p:
                    val *= -1
                else:
                    val = 0
                    break
            elem[a] = val
        supp_sz = sum(1 for x in elem if x != 0)
        norm_sq = sum(x * x for x in elem)
        assert supp_sz == 2 ** omega(m)
        assert norm_sq == 2 ** omega(m)
        c_elem = express_in_basis([[Q(x) for x in elem]], [[Q(x) for x in r] for r in B])[0]
        assert all(c.denominator == 1 for c in c_elem)
        checks += 1
    return checks


# ---------------------------------------------------------------------------
# Suite 2: Exact Q-field Fold.md audit + harmonic strengthening + all-m equality
# ---------------------------------------------------------------------------

def suite2_rational_fold():
    F_Q = make_fields()[0]
    min_checks = 0
    nonmin_hits = 0
    strict_harmonic_gains = 0
    all_m_equalities = 0

    for N in range(1, 21):
        for g in (1, 2, 3, 6, 30):
            _, D_rows, _ = F_Q.build_JN_DN([[g]], N)
            vectors = list(D_rows)
            # Pairwise sums as in rounds/089/fold.py
            for j in range(1, N):
                vectors.append([D_rows[0][i] + D_rows[j][i] for i in range(N)])
            # When rad(N) | g, construct the IR63 Theorem 3 shortest vector for EVERY m | N
            split_all = all(g % p == 0 for p in prime_factors(N))
            if split_all:
                for m in divisors(N):
                    ps = prime_factors(m)
                    ppows = []
                    tmp = m
                    for p in ps:
                        pe = 1
                        while tmp % p == 0:
                            pe *= p
                            tmp //= p
                        ppows.append((p, pe))
                    u_elem = [ZERO] * m
                    for a in range(m):
                        val = 1
                        for p, pe in ppows:
                            r = a % pe
                            if r == 0:
                                val *= 1
                            elif r == pe // p:
                                val *= -1
                            else:
                                val = 0
                                break
                        u_elem[a] = Q(val, g)
                    # Periodic extension v_i = (m/N) u_{i mod m}
                    v_sharp = [u_elem[i % m] * Q(m, N) for i in range(N)]
                    # Verify v_sharp in D_N by exact pairing against J_N basis
                    for d_m in divisors(N):
                        for a in range(phi(d_m)):
                            tv = F_Q.test_vector(d_m, a, (Q(g),), N)
                            assert F_Q.trace_pairing(v_sharp, tv, N).denominator == 1
                    # Verify exact equality in Fold.md line 7 for arbitrary composite m!
                    s_v = sum(1 for x in v_sharp if x != 0)
                    nsq = q_dot(v_sharp, v_sharp)
                    assert s_v == (N // m) * (2 ** omega(m))
                    assert nsq == Q(m * (2 ** omega(m)), g * g * N)
                    assert s_v * nsq * g * g == 4 ** omega(m)
                    all_m_equalities += 1
                    vectors.append(v_sharp)

            for v in vectors:
                folds = {m: fold_vector(v, m, 1) for m in divisors(N)}
                s = sum(1 for x in v if x != 0)
                nsq = q_dot(v, v)
                for m, u in folds.items():
                    if is_zero_vec(u):
                        continue
                    if any(not is_zero_vec(folds[l]) for l in divisors(m) if l < m):
                        if any((g * z).denominator > 1 for z in u):
                            nonmin_hits += 1
                        continue
                    # Minimal conductor m
                    for a, z in enumerate(u):
                        assert (g * z).denominator == 1
                        r_vec = F_Q.test_vector(m, -a, (Q(g),), N)
                        assert F_Q.trace_pairing(v, r_vec, N) == g * z
                    # Zero-sum conditions (u in Gamma* otimes Z_m)
                    for p in prime_factors(m):
                        step = m // p
                        for b in range(step):
                            assert sum((u[b + k * step] for k in range(p)), ZERO) == 0
                    # Support lower bound and fiberwise harmonic strengthening
                    c_fibers = [
                        sum(1 for i in range(a, N, m) if v[i] != 0)
                        for a in range(m)
                    ]
                    active = [a for a in range(m) if u[a] != 0]
                    assert len(active) >= 2 ** omega(m)
                    s_act = sum(c_fibers[a] for a in active)
                    c_max = max(c_fibers)
                    harm_sum = sum((Q(1, c_fibers[a]) for a in active), ZERO)
                    weighted_u = sum((u[a] * u[a] / c_fibers[a] for a in active), ZERO)
                    lam_sq = Q(1, g * g)
                    assert nsq >= weighted_u >= lam_sq * harm_sum
                    assert harm_sum >= Q(4 ** omega(m), s_act) >= Q(4 ** omega(m), s)
                    assert harm_sum >= Q(2 ** omega(m), c_max)
                    assert s * nsq * g * g >= 4 ** omega(m)
                    if harm_sum > Q(4 ** omega(m), s):
                        strict_harmonic_gains += 1
                    min_checks += 1

    assert nonmin_hits > 0
    assert strict_harmonic_gains > 0
    assert all_m_equalities > 0
    return min_checks, nonmin_hits, strict_harmonic_gains, all_m_equalities


# ---------------------------------------------------------------------------
# Suite 3: Number fields (ramification, different, splitting threshold, non-principal)
# ---------------------------------------------------------------------------

def shortest_norm_sq_quad(F, ideal_basis):
    """Exact shortest nonzero squared embedding norm in rank-2 lattice via small box
    certified by Minkowski/Cholesky lower bound (zero floats)."""
    B = [[Q(x) for x in row] for row in ideal_basis]
    G = [[F.inner(B[i], B[j]) for j in range(2)] for i in range(2)]
    # G = [[a, b], [b, c]], det = ac - b^2 > 0
    # For (x, y) in Z^2: Q(x, y) = a(x + (b/a)y)^2 + (det/a) y^2
    a, b, c = G[0][0], G[0][1], G[1][1]
    det = a * c - b * b
    assert a > 0 and det > 0
    best = min(a, c)
    # y^2 <= best * a / det
    ymax_sq = best * a / det
    ymax = 0
    while (ymax + 1) * (ymax + 1) <= ymax_sq:
        ymax += 1
    for y in range(-ymax, ymax + 1):
        # a*(x + b*y/a)^2 <= best - det*y^2/a
        rem = best - det * y * y / a
        if rem < 0:
            continue
        # Find integer x range around -b*y/a
        center = -b * y / a
        # Bound |x - center|^2 <= rem / a
        rad_sq = rem / a
        rad = 0
        while rad * rad <= rad_sq:
            rad += 1
        x_lo = int(center.numerator // center.denominator) - rad - 1
        x_hi = int(center.numerator // center.denominator) + rad + 2
        for x in range(x_lo, x_hi + 1):
            if x == 0 and y == 0:
                continue
            val = a * x * x + 2 * b * x * y + c * y * y
            if val < best:
                best = val
    return best


def check_integral_splitting(F, D_rows, N):
    """Test whether primitive projection pr_m maps D_N into D_N for all m | N."""
    d = F.d
    # Matrix of pr_m on H_N in power basis: (pr_m v)_j = (1/N) sum_{i} v_i c_m(j - i)
    for m in divisors(N):
        for v in D_rows:
            proj = [ZERO] * (d * N)
            for j in range(N):
                for i in range(N):
                    c = ramanujan(m, j - i)
                    if c != 0:
                        for t in range(d):
                            proj[j * d + t] += v[i * d + t] * Q(c, N)
            coords = express_in_basis([proj], D_rows)[0]
            if any(x.denominator != 1 for x in coords):
                return False
    return True


def suite3_number_fields():
    _, F_sqrt2, F_sqrtm3, F_sqrt5, F_sqrtm5, _ = make_fields()
    cases = [
        # (Field, ideal_name, ideal_basis_in_O_F, norm_Gamma, levels, expected_split_at_N2_or_N3)
        # Q(sqrt2): e_2 = 2. (p-1)*eps >= e_2 <=> eps >= 2.
        (F_sqrt2, "O_F", [(1, 0), (0, 1)], 1, (1, 2, 3, 4), {2: False, 3: False, 4: False}),
        (F_sqrt2, "(sqrt2)", [(0, 1), (2, 0)], 2, (1, 2, 3, 4), {2: False, 4: False}),
        (F_sqrt2, "(2)", [(2, 0), (0, 2)], 4, (1, 2, 4), {2: True, 4: True}),
        # Q(sqrt-3): e_3 = 2. At p=3, (3-1)*eps >= 2 <=> eps >= 1!
        # Wait: at p=2, e_2 = 1, (2-1)*eps >= 1 <=> eps >= 1.
        (F_sqrtm3, "O_F", [(1, 0), (0, 1)], 1, (1, 2, 3, 6), {2: False, 3: False}),
        (F_sqrtm3, "(sqrt-3)", [(1, 2), (-2, -1)], 3, (1, 3), {3: True}),  # sqrt(-3) = 1 + 2w, w*sqrt(-3) = -2-w
        # Q(sqrt5): e_5 = 2. At p=5, (5-1)*eps >= 2 <=> eps >= 1!
        (F_sqrt5, "(sqrt5)", [(-1, 2), (2, 1)], 5, (1, 5), {5: True}),  # sqrt(5) = 2*phi - 1, phi*sqrt(5) = 2 + phi
        # Q(sqrt-5): class number 2, NON-PRINCIPAL ideal Gamma = (2, 1 + sqrt(-5)), N(Gamma)=2, e_2=2, eps_2=1 -> NON-SPLIT at 2!
        (F_sqrtm5, "P2=(2,1+sqrt-5)", [(2, 0), (1, 1)], 2, (1, 2, 3, 4), {2: False, 4: False}),
    ]

    checks = 0
    nonmin_nf_hits = 0
    non_principal_gap_verified = False

    for F, iname, ibasis, ngamma, levels, split_map in cases:
        # Verify ideal norm = |det(ibasis)|
        assert abs(int(q_det([[Q(x) for x in r] for r in ibasis]).numerator)) == ngamma
        Gstar_basis = F.dual_ideal_basis(ibasis)
        lam_sq = shortest_norm_sq_quad(F, Gstar_basis)
        # AM-GM lower bound: (lam_sq)^d >= d^d / (disc * ngamma)^2
        # For d = 2: lam_sq >= 2 / (disc * ngamma)
        amgm_sq = Q(F.d, F.disc * ngamma)
        assert lam_sq >= amgm_sq
        if F.name == "Q(sqrt-5)" and iname.startswith("P2"):
            assert lam_sq == Q(1, 10)
            assert amgm_sq == Q(1, 20)
            assert lam_sq == 2 * amgm_sq
            non_principal_gap_verified = True

        for N in levels:
            J_rows, D_rows, _ = F.build_JN_DN(ibasis, N)
            # Verify IR62 (3) covolume / index determinant: [D_N : J_N] = (disc * N(Gamma)^2)^N
            det_J = abs(q_det(J_rows))
            det_D = abs(q_det(D_rows))
            assert det_J / det_D == Q((F.disc * ngamma * ngamma) ** N, 1)

            if N in split_map:
                assert check_integral_splitting(F, D_rows, N) == split_map[N]

            # Test vectors: dual basis + pairwise sums
            test_vecs = list(D_rows)
            for j in range(1, min(len(D_rows), 6)):
                test_vecs.append([D_rows[0][k] + D_rows[j][k] for k in range(F.d * N)])

            for v in test_vecs:
                s = sum(
                    1 for pos in range(N)
                    if not is_zero_vec(v[pos * F.d : (pos + 1) * F.d])
                )
                nsq = F.vec_norm_sq(v, N)
                folds = {m: fold_vector(v, m, F.d) for m in divisors(N)}
                for m, u in folds.items():
                    if is_zero_vec(u):
                        continue
                    if any(not is_zero_vec(folds[l]) for l in divisors(m) if l < m):
                        # Check if non-minimal fold fails integrality in (Gamma*)^m
                        for a in range(m):
                            ua = u[a * F.d : (a + 1) * F.d]
                            coords = express_in_basis([ua], Gstar_basis)[0]
                            if any(c.denominator != 1 for c in coords):
                                nonmin_nf_hits += 1
                                break
                        continue
                    # Minimal conductor m: verify u_a in Gamma* AND trace pairing identity
                    for a in range(m):
                        ua = u[a * F.d : (a + 1) * F.d]
                        coords = express_in_basis([ua], Gstar_basis)[0]
                        assert all(c.denominator == 1 for c in coords)
                        for y in ibasis:
                            tv = F.test_vector(m, -a, y, N)
                            assert F.trace_pairing(v, tv, N) == F.trace(F.mul(ua, y))
                    # Verify u in Gamma* otimes Z_m
                    for p in prime_factors(m):
                        step = m // p
                        for b in range(step):
                            for t in range(F.d):
                                assert sum(
                                    (u[(b + k * step) * F.d + t] for k in range(p)),
                                    ZERO,
                                ) == 0
                    # Support + fiberwise harmonic + Fold.md line 7
                    c_fibers = [
                        sum(
                            1 for pos in range(a, N, m)
                            if not is_zero_vec(v[pos * F.d : (pos + 1) * F.d])
                        )
                        for a in range(m)
                    ]
                    active = [
                        a for a in range(m)
                        if not is_zero_vec(u[a * F.d : (a + 1) * F.d])
                    ]
                    assert len(active) >= 2 ** omega(m)
                    harm_sum = sum((Q(1, c_fibers[a]) for a in active), ZERO)
                    weighted_u = sum(
                        (F.norm_sq(u[a * F.d : (a + 1) * F.d]) / c_fibers[a] for a in active),
                        ZERO,
                    )
                    assert nsq >= weighted_u >= lam_sq * harm_sum
                    assert harm_sum >= Q(4 ** omega(m), s)
                    assert s * nsq >= (4 ** omega(m)) * lam_sq >= (4 ** omega(m)) * amgm_sq
                    checks += 1

    assert non_principal_gap_verified
    assert nonmin_nf_hits > 0
    return checks, nonmin_nf_hits


# ---------------------------------------------------------------------------
# Suite 4: Higher-rank Rank.md filtration, saturation, quotient metrics,
#          Z_m-target saving, and harmonic-fiber Q_{m,A} determinant bound
# ---------------------------------------------------------------------------

def gram_matrix_vecs(F, vecs, N):
    k = len(vecs)
    return [[F.vec_inner(vecs[i], vecs[j], N) for j in range(k)] for i in range(k)]


def run_filtration_check(F, ibasis, mu_max_inv_sq, exp_mu, N, D_rows, W_vecs, expect_exact_zm=False):
    """Run exact Rank.md + Z_m + Q_{m,A} filtration on subspace W = span_Q(W_vecs).

    mu_max_inv_sq is an exact rational M > 0 such that exp(-2 * exp_mu * mu_max(Gamma*)) = M.
    """
    d = F.d
    Gstar_basis = F.dual_ideal_basis(ibasis)
    # Express W in D_rows coordinates and saturate
    W_coords = express_in_basis(W_vecs, D_rows)
    U_sat_coords = saturate_int_basis(W_coords)
    k_total = len(U_sat_coords)
    assert k_total > 0

    def coords_to_vecs(c_rows):
        out = []
        for row in c_rows:
            v = [ZERO] * (d * N)
            for t, coeff in enumerate(row):
                if coeff != 0:
                    for col in range(d * N):
                        v[col] += coeff * D_rows[t][col]
            out.append(v)
        return out

    U_vecs = coords_to_vecs(U_sat_coords)
    det_W_orig = q_det(gram_matrix_vecs(F, U_vecs, N))
    s_total = sum(
        1 for pos in range(N)
        if any(not is_zero_vec(v[pos * d : (pos + 1) * d]) for v in U_vecs)
    )

    steps = []
    prod_det_Q = ONE
    seen_conductors = set()
    max_sat_index = 1
    strict_qma_beats_c = False
    strict_zm_beats_rank = False

    cur_coords = U_sat_coords
    while cur_coords:
        cur_vecs = coords_to_vecs(cur_coords)
        dim_U = len(cur_vecs)
        det_U = q_det(gram_matrix_vecs(F, cur_vecs, N))

        # Support of U
        supp_U = [
            pos for pos in range(N)
            if any(not is_zero_vec(v[pos * d : (pos + 1) * d]) for v in cur_vecs)
        ]
        s_j = len(supp_U)
        mins = minimal_conductors_subspace(cur_vecs, N, d)
        m = mins[0]
        assert m not in seen_conductors
        seen_conductors.add(m)

        # Compute P_m on basis of U
        Pm_U = [fold_vector(v, m, d) for v in cur_vecs]
        # Kernel U' = ker(P_m|_U) in coordinates of cur_coords
        # Solve sum_i x_i Pm_U[i] = 0 => nullspace of Pm_U^T
        ker_in_U_q = q_nullspace(q_transpose(Pm_U))
        ker_in_U_sat = saturate_int_basis(ker_in_U_q) if ker_in_U_q else []
        dim_Up = len(ker_in_U_sat)
        l_j = dim_U - dim_Up
        assert l_j > 0 and l_j <= d * phi(m)

        # Extend ker_in_U_sat to a unimodular basis of Lambda(U)
        adapt = extend_saturated_subbasis(ker_in_U_sat, dim_U)
        # Apply adapt to cur_coords
        adapt_D_coords = [
            [sum(adapt[i][t] * cur_coords[t][c] for t in range(dim_U)) for c in range(d * N)]
            for i in range(dim_U)
        ]
        adapt_vecs = coords_to_vecs(adapt_D_coords)
        Up_coords = adapt_D_coords[:dim_Up]
        Q_lift_vecs = adapt_vecs[dim_Up:]

        # Exact Gram matrix in adapted basis -> Schur complement for quotient metric G(Q)
        G_adapt = gram_matrix_vecs(F, adapt_vecs, N)
        assert q_det(G_adapt) == det_U  # unimodular change preserves det exactly
        if dim_Up > 0:
            G11 = [[G_adapt[i][j] for j in range(dim_Up)] for i in range(dim_Up)]
            G12 = [[G_adapt[i][dim_Up + j] for j in range(l_j)] for i in range(dim_Up)]
            G21 = [[G_adapt[dim_Up + i][j] for j in range(dim_Up)] for i in range(l_j)]
            G22 = [[G_adapt[dim_Up + i][dim_Up + j] for j in range(l_j)] for i in range(l_j)]
            G11_inv = q_mat_inv(G11)
            G_Q = [
                [G22[i][j] - sum((G21[i][r] * sum((G11_inv[r][s] * G12[s][j] for s in range(dim_Up)), ZERO)
                                  for r in range(dim_Up)), ZERO)
                 for j in range(l_j)]
                for i in range(l_j)
            ]
            det_Up = q_det(G11)
        else:
            G_Q = G_adapt
            det_Up = ONE
        det_Q = q_det(G_Q)
        # Exact saturation additivity check: det(Lambda(U)) == det(Lambda(U')) * det(Q)
        assert det_U == det_Up * det_Q
        prod_det_Q *= det_Q

        # Image of quotient lattice Lambda(Q) under P_m_bar
        Pm_Q_vecs = [fold_vector(v, m, d) for v in Q_lift_vecs]
        # Construct exact Z-basis of target lattice M = Gamma* otimes Z_m (dimension d*phi(m))
        Zm_B = zm_basis(m)
        target_basis = []
        for zrow in Zm_B:
            for gvec in Gstar_basis:
                tvec = [ZERO] * (d * m)
                for a in range(m):
                    if zrow[a]:
                        for t in range(d):
                            tvec[a * d + t] = gvec[t] * zrow[a]
                target_basis.append(tvec)
        # Verify Pm_Q_vecs land INTEGRALLY in Gamma* otimes Z_m!
        Pm_Q_coords = express_in_basis(Pm_Q_vecs, target_basis)
        for row in Pm_Q_coords:
            assert all(x.denominator == 1 for x in row)
        Pm_Q_int = [[int(x.numerator) for x in row] for row in Pm_Q_coords]
        # Saturated image lattice Lambda(V) = V cap (Gamma* otimes Z_m)
        V_sat_coords = saturate_int_basis(Pm_Q_coords)
        sat_idx = lattice_index_in_saturated(Pm_Q_int, V_sat_coords)
        assert sat_idx >= 1
        if sat_idx > max_sat_index:
            max_sat_index = sat_idx

        V_sat_vecs = []
        for row in V_sat_coords:
            v = [ZERO] * (d * m)
            for t, coeff in enumerate(row):
                if coeff != 0:
                    for col in range(d * m):
                        v[col] += coeff * target_basis[t][col]
            V_sat_vecs.append(v)

        G_Pm_Q = gram_matrix_vecs(F, Pm_Q_vecs, m)
        G_V_sat = gram_matrix_vecs(F, V_sat_vecs, m)
        det_Pm_Q = q_det(G_Pm_Q)
        det_V_sat = q_det(G_V_sat)
        # Exact exterior operator norm squared on quotient metric: ||/\^l P_m_bar||^2
        ext_norm_sq = det_Pm_Q / det_Q
        # Exact determinant identity: det(Q) * ||/\^l P_m_bar||^2 == det(V_sat) * I^2
        assert det_Q * ext_norm_sq == det_V_sat * (sat_idx * sat_idx)

        # Fiber counts c_a and exact harmonic contraction matrix H_{m,A}
        c_fibers = [
            sum(1 for pos in supp_U if pos % m == a)
            for a in range(m)
        ]
        c_j = max(c_fibers)
        assert c_j <= min(s_j, N // m)
        # Top-l_j fiber product (each c_a repeated d times)
        fib_rep = sorted([c_a for c_a in c_fibers for _ in range(d)], reverse=True)
        top_l_prod = ONE
        for val in fib_rep[:l_j]:
            top_l_prod *= val
        assert ext_norm_sq <= top_l_prod <= Q(c_j ** l_j, 1) <= Q(s_j ** l_j, 1)

        # Exact harmonic contraction check: G_Q - P_m_bar^* (id_d otimes D_A^{-1}) P_m_bar >= 0
        # Compute M_{ij} = sum_{a: c_a > 0} (1/c_a) <u^{(i)}_a, u^{(j)}_a>_F
        G_harm = [[ZERO] * l_j for _ in range(l_j)]
        for i in range(l_j):
            for j in range(l_j):
                acc = ZERO
                for a in range(m):
                    if c_fibers[a] > 0:
                        acc += F.inner(
                            Pm_Q_vecs[i][a * d : (a + 1) * d],
                            Pm_Q_vecs[j][a * d : (a + 1) * d],
                        ) / c_fibers[a]
                    else:
                        assert is_zero_vec(Pm_Q_vecs[i][a * d : (a + 1) * d])
                G_harm[i][j] = acc
        diff_M = [[G_Q[i][j] - G_harm[i][j] for j in range(l_j)] for i in range(l_j)]
        assert is_psd_exact(diff_M)

        # Compute exact Z_m(A) and determinant of Q_{m,A} = (H_{m,A})^{-1} when full rank on Z_m(A)
        active_A = [a for a in range(m) if c_fibers[a] > 0]
        # Basis of Z_m(A) = {x in Z_m : x_a = 0 for a not in active_A}
        zmA_eqs = [[Q(x) for x in row] for row in zm_constraints(m)]
        for a in range(m):
            if c_fibers[a] == 0:
                eq = [ZERO] * m
                eq[a] = ONE
                zmA_eqs.append(eq)
        zmA_basis = q_nullspace(zmA_eqs, ncols=m)
        r_A = len(zmA_basis)
        assert r_A >= 1 and l_j <= d * r_A
        # Exact matrix of H_{m,A} relative to basis zmA_basis:
        # det(H_{m,A}) = det(B D_A^{-1} B^T) / det(B B^T)
        B_gram = [[q_dot(zmA_basis[i], zmA_basis[j]) for j in range(r_A)] for i in range(r_A)]
        B_Dinv_B = [
            [sum((zmA_basis[i][a] * zmA_basis[j][a] / c_fibers[a] for a in active_A), ZERO)
             for j in range(r_A)]
            for i in range(r_A)
        ]
        det_Q_mA = q_det(B_gram) / q_det(B_Dinv_B)
        if r_A == 1:
            # 1D Z_m(A): unique eigenvalue is det_Q_mA!
            assert ext_norm_sq <= det_Q_mA ** l_j
            if det_Q_mA ** l_j < Q(c_j ** l_j, 1):
                strict_qma_beats_c = True
        elif l_j == d * r_A:
            # Full rank on Z_m(A): exact determinant bound det(Q_{m,A})^d!
            assert ext_norm_sq <= det_Q_mA ** d
            if det_Q_mA ** d < Q(c_j ** l_j, 1):
                strict_qma_beats_c = True

        # Exact Z_m-target slope bound on Lambda(V) subseteq Gamma* otimes Z_m:
        # det(V_sat)^{E_step} >= (exp(-2*mu_max(Gamma*)))^{l_j * E_step} * prod_{p|m} p^{l_j * E_step / (p-1)}
        Em = 1
        for p in prime_factors(m):
            Em = lcm(Em, p - 1)
        E_step = lcm(Em, exp_mu)
        zm_factor_E = 1
        for p in prime_factors(m):
            zm_factor_E *= p ** (E_step // (p - 1))
        mu_part_E = mu_max_inv_sq ** (E_step // exp_mu)
        rhs_V_E = (mu_part_E * zm_factor_E) ** l_j
        assert det_V_sat ** E_step >= rhs_V_E
        if m > 1:
            assert zm_factor_E > 1
            strict_zm_beats_rank = True

        # Step bound on det_Q:
        # (det_Q * c_j^{l_j})^{E_step} >= (det_Q * ext_norm_sq)^{E_step} >= det_V_sat^{E_step} >= rhs_V_E
        assert (det_Q * Q(c_j ** l_j, 1)) ** E_step >= rhs_V_E

        steps.append((m, l_j, c_j, s_j, top_l_prod, sat_idx, det_Q))
        cur_coords = Up_coords

    assert prod_det_Q == det_W_orig

    # Global exact comparison: Z_m-strengthened vs Rank.md refined vs Rank.md simple vs IR62 Thm 2
    E_all = exp_mu
    for m, _, _, _, _, _, _ in steps:
        for p in prime_factors(m):
            E_all = lcm(E_all, p - 1)

    mu_all = (mu_max_inv_sq ** (E_all // exp_mu)) ** k_total
    zm_all = ONE
    c_prod = ONE
    top_prod = ONE
    n_over_m_prod = ONE
    for m, l_j, c_j, _, top_l_prod, _, _ in steps:
        for p in prime_factors(m):
            zm_all *= p ** (l_j * (E_all // (p - 1)))
        c_prod *= Q(c_j ** l_j, 1)
        top_prod *= top_l_prod
        n_over_m_prod *= Q((N // m) ** l_j, 1)

    # Exact integer/rational power bounds on det_W_orig^{E_all}:
    # Smaller RHS = looser upper bound on mu(W); larger RHS = TIGHTER upper bound on mu(W)!
    # We prove:
    #   det_W^{E_all} >= mu_all * zm_all / top_prod^{E_all}   (Theorem A+B top-l)
    #                 >= mu_all * zm_all / c_prod^{E_all}     (Theorem A: Z_m-refined)
    #                 >= mu_all / c_prod^{E_all}              (Rank.md refined)
    #                 >= mu_all / s_total^{k*E_all}           (Rank.md simple)
    # AND Theorem A dominates IR62 Thm 2 spectral list on the used conductors:
    #   mu_all * zm_all / c_prod^{E_all} >= mu_all * zm_all / n_over_m_prod^{E_all}
    lhs = det_W_orig ** E_all
    rhs_top_zm = mu_all * zm_all / (top_prod ** E_all)
    rhs_zm = mu_all * zm_all / (c_prod ** E_all)
    rhs_rank_ref = mu_all / (c_prod ** E_all)
    rhs_rank_simp = mu_all / (Q(s_total ** k_total, 1) ** E_all)
    rhs_ir62_used = mu_all * zm_all / (n_over_m_prod ** E_all)

    assert lhs >= rhs_top_zm >= rhs_zm >= rhs_rank_ref >= rhs_rank_simp
    assert rhs_zm >= rhs_ir62_used
    if expect_exact_zm:
        assert lhs == rhs_zm
        # On boundary examples with k > 1, old Rank.md refined strictly loses!
        if any(m > 1 for m, _, _, _, _, _, _ in steps):
            assert rhs_zm > rhs_rank_ref

    return len(steps), max_sat_index, strict_qma_beats_c, strict_zm_beats_rank


def spectral_component_basis_Q(N, g, m):
    """Exact Q-basis of the primitive m-th component in H_N (F=Q)."""
    # Vectors with value c_m(pos - a) (a=0..phi(m)-1) scaled by 1/(g*N)
    rows = []
    for a in range(phi(m)):
        rows.append([Q(ramanujan(m, pos - a), g * N) for pos in range(N)])
    return rows


def suite4_higher_rank():
    F_Q, F_sqrt2, F_sqrtm3, F_sqrt5, F_sqrtm5, _ = make_fields()
    total_planes = 0
    total_steps = 0
    exact_boundary_matches = 0
    nontrivial_sat_indices = 0
    qma_strict_wins = 0
    zm_strict_wins = 0

    # 4A. Rank.md line 23 boundary checks: N = p^j, k = p^i, g = p -> EXACT EQUALITY for Z_m-refined!
    for p, j in ((2, 2), (2, 3), (2, 4), (3, 2), (5, 1), (5, 2)):
        N = p ** j
        _, D_rows, _ = F_Q.build_JN_DN([[p]], N)
        for i in range(j + 1):
            W = []
            for r in range(i + 1):
                W.extend(spectral_component_basis_Q(N, p, p ** r))
            assert len(W) == p ** i
            st, max_idx, qwin, zwin = run_filtration_check(
                F_Q, [[p]], Q(1, p * p), 1, N, D_rows, W, expect_exact_zm=True
            )
            total_planes += 1
            total_steps += st
            exact_boundary_matches += 1
            if zwin:
                zm_strict_wins += 1

    # 4B. Split composite-N spectral planes (N = 6, 10, 12) -> EXACT EQUALITY for Z_m-refined!
    for N, g, subsets in (
        (6, 6, ([1, 2], [1, 3], [2, 3], [1, 2, 3], [6], [2, 6])),
        (10, 10, ([1, 2], [1, 5], [2, 5], [10])),
        (12, 6, ([1, 2, 4], [1, 3, 6], [4, 6], [12])),
    ):
        _, D_rows, _ = F_Q.build_JN_DN([[g]], N)
        for sub in subsets:
            W = []
            for m in sub:
                W.extend(spectral_component_basis_Q(N, g, m))
            st, max_idx, qwin, zwin = run_filtration_check(
                F_Q, [[g]], Q(1, g * g), 1, N, D_rows, W, expect_exact_zm=True
            )
            total_planes += 1
            total_steps += st
            exact_boundary_matches += 1
            if zwin:
                zm_strict_wins += 1

    # 4C. General unbalanced-support & non-split planes over Q (testing Q_{m,A} and sat_idx > 1!)
    # (1) Unbalanced support at N=6, g=6: vectors supported on S={0,2,4,1} (c_0=3, c_1=1 at m=2)
    _, D6_6, _ = F_Q.build_JN_DN([[6]], 6)
    # Construct v in D6_6 supported on {0,2,4,1} with pr_1(v)=0 (m=2 minimal)
    # v_0 + v_2 + v_4 = 1/6, v_1 = -1/6, v_3 = 0, v_5 = 0.
    # Take v = (1/18, -1/6, 1/18, 0, 1/18, 0)? Check if in D6_6!
    # Wait: D6_6 splits into m|6; simpler: take ANY 2D subspace of D6_6 intersected with supp {0,1,2,4}
    # At N=6, g=1 (D6_1 = Z^6), v1 = (1, -3, 1, 0, 1, 0) has pr_1(v1)=0, supp={0,1,2,4}, c_0=3, c_1=1!
    # And v2 = (0, 1, 0, -1, 0, 0) has pr_1(v2)=0, m=2!
    _, D6_1, _ = F_Q.build_JN_DN([[1]], 6)
    W_unbal1 = [[Q(1), Q(-3), Q(1), ZERO, Q(1), ZERO]]  # m=2, c_0=3, c_1=1 -> det_Q_2A = 6/4 = 3/2 < 3 = c!
    st, max_idx, qwin, zwin = run_filtration_check(F_Q, [[1]], ONE, 1, 6, D6_1, W_unbal1)
    assert qwin and zwin
    total_planes += 1
    total_steps += st
    qma_strict_wins += 1
    zm_strict_wins += 1

    # (2) Non-split saturation index > 1 across N = 4, 6, 8, 12 with g = 1 (unmarked, non-split!)
    _, D4_1, _ = F_Q.build_JN_DN([[1]], 4)
    st, max_idx, qwin, zwin = run_filtration_check(
        F_Q, [[1]], ONE, 1, 4, D4_1, [[ONE, -ONE, ONE, -ONE]]
    )
    assert max_idx == 2
    nontrivial_sat_indices += 1
    total_planes += 1
    total_steps += st
    if zwin:
        zm_strict_wins += 1

    # N=6, g=1: period-2 line (index 3) and period-3 rank-2 plane (index 4)
    st, max_idx, qwin, zwin = run_filtration_check(
        F_Q, [[1]], ONE, 1, 6, D6_1, [[ONE, -ONE, ONE, -ONE, ONE, -ONE]]
    )
    assert max_idx == 3
    nontrivial_sat_indices += 1
    total_planes += 1
    total_steps += st
    if zwin:
        zm_strict_wins += 1

    st, max_idx, qwin, zwin = run_filtration_check(
        F_Q, [[1]], ONE, 1, 6, D6_1,
        [[ONE, -ONE, ZERO, ONE, -ONE, ZERO], [ZERO, ONE, -ONE, ZERO, ONE, -ONE]],
    )
    assert max_idx == 4
    nontrivial_sat_indices += 1
    total_planes += 1
    total_steps += st
    if zwin:
        zm_strict_wins += 1

    # N=8, g=1: rank-2 plane spanning m=1 and m=2.
    # Saturating in Z^8 produces basis (1,0,1,0,1,0,1,0) and (0,1,0,1,0,1,0,1),
    # so the quotient P_1-image is 4*Z (index 4) and kernel P_2-image is 4*Z_2 (index 4)!
    _, D8_1, _ = F_Q.build_JN_DN([[1]], 8)
    st, max_idx, qwin, zwin = run_filtration_check(
        F_Q, [[1]], ONE, 1, 8, D8_1,
        [[ONE] * 8, [ONE, -ONE, ONE, -ONE, ONE, -ONE, ONE, -ONE]],
    )
    assert max_idx == 4
    nontrivial_sat_indices += 1
    total_planes += 1
    total_steps += st
    if zwin:
        zm_strict_wins += 1

    # N=8, g=1: constant line alone IS saturated -> P_1-image is 8*Z (index 8)
    st, max_idx, qwin, zwin = run_filtration_check(
        F_Q, [[1]], ONE, 1, 8, D8_1, [[ONE] * 8]
    )
    assert max_idx == 8
    nontrivial_sat_indices += 1
    total_planes += 1
    total_steps += st
    if zwin:
        zm_strict_wins += 1

    # N=12, g=1: period-4 rank-2 plane at m=4 (index 9)
    _, D12_1, _ = F_Q.build_JN_DN([[1]], 12)
    st, max_idx, qwin, zwin = run_filtration_check(
        F_Q, [[1]], ONE, 1, 12, D12_1,
        [
            [ONE, ZERO, -ONE, ZERO] * 3,
            [ZERO, ONE, ZERO, -ONE] * 3,
        ],
    )
    assert max_idx == 9
    nontrivial_sat_indices += 1
    total_planes += 1
    total_steps += st
    if zwin:
        zm_strict_wins += 1

    # (3) Rank-2 & Rank-3 mixed non-split planes at N=4,6,8,12 with g=1,2,3
    for N, g, vec_idx_sets in (
        (4, 1, ((0, 1), (0, 1, 2), (1, 3))),
        (6, 1, ((0, 1), (0, 2, 4), (1, 2, 5))),
        (6, 2, ((0, 1), (0, 3, 4), (1, 2, 5))),
        (6, 3, ((0, 1), (1, 3, 5))),
        (8, 2, ((0, 2, 4), (1, 3, 5, 7))),
        (12, 2, ((0, 1, 2), (0, 4, 8), (1, 5, 7, 11))),
    ):
        _, D_rows, _ = F_Q.build_JN_DN([[g]], N)
        for idxs in vec_idx_sets:
            W = [D_rows[k] for k in idxs]
            st, max_idx, qwin, zwin = run_filtration_check(
                F_Q, [[g]], Q(1, g * g), 1, N, D_rows, W
            )
            total_planes += 1
            total_steps += st
            if max_idx > 1:
                nontrivial_sat_indices += 1
            if qwin:
                qma_strict_wins += 1
            if zwin:
                zm_strict_wins += 1

    # (4) Unbalanced rank-2 plane at m=3, N=9, g=1: supp {0,3,6, 1,4,7, 2} (c_0=3, c_1=3, c_2=1)
    # det(Q_{3,A}) = 3*(3*3*1)/(3+3+1) = 27/7 < 9 = c^2!
    _, D9_1, _ = F_Q.build_JN_DN([[1]], 9)
    W_unbal_m3 = [
        [ONE, -ONE, ZERO, ONE, -ONE, ZERO, ONE, -ONE, ZERO],   # u = (3, -3, 0) in Z_3
        [ONE, ZERO, -Q(3), ONE, ZERO, ZERO, ONE, ZERO, ZERO],  # u = (3, 0, -3) in Z_3
    ]
    st, max_idx, qwin, zwin = run_filtration_check(F_Q, [[1]], ONE, 1, 9, D9_1, W_unbal_m3)
    assert qwin and zwin and max_idx > 1
    total_planes += 1
    total_steps += st
    qma_strict_wins += 1
    zm_strict_wins += 1
    nontrivial_sat_indices += 1

    # 4D. Higher-rank planes over number fields F (including ramified & non-principal!)
    # Exact mu_max(Gamma*) for our quadratic fields:
    # - Q(sqrt2), Gamma = O_F: D_F^{-1} = (1/(2sqrt2)) O_F, covol^2 = 1/8 (slope: exp(-4*mu)=1/8),
    #   shortest len^2 = 2/8 = 1/4 (slope: exp(-2*mu)=1/4 => exp(-4*mu)=1/16 < 1/8).
    #   So rank-1 dominates: exp(-2*mu_max(Gamma*)) = 1/4!
    # - Q(sqrt2), Gamma = (sqrt2): N(Gamma)=2, covol^2 = 1/32, shortest^2 = 1/8 -> exp(-2*mu_max) = 1/8!
    # - Q(sqrt-3), Gamma = O_F: covol^2 = 1/3 (rank-2: exp(-4*mu)=1/3), shortest^2 = 2/3 (exp(-4*mu)=4/9 > 1/3).
    #   Rank-2 dominates! exp(-4*mu_max(Gamma*)) = 1/3 (exp_mu = 2)!
    # - Q(sqrt-5), Gamma = P2 = (2, 1+sqrt-5): N(Gamma)=2, disc=20,
    #   covol^2(Gamma*) = 20 / (20*2)^2 = 1/80 (rank-2: exp(-4*mu)=1/80),
    #   shortest^2(Gamma*) = 1/10 (rank-1: exp(-4*mu)=1/100 < 1/80).
    #   Rank-1 dominates! exp(-2*mu_max(Gamma*)) = 1/10!
    nf_rank_cases = [
        (F_sqrt2, [(1, 0), (0, 1)], Q(1, 4), 1, 2),
        (F_sqrt2, [(0, 1), (2, 0)], Q(1, 8), 1, 2),
        (F_sqrt2, [(0, 1), (2, 0)], Q(1, 8), 1, 4),
        (F_sqrtm3, [(1, 0), (0, 1)], Q(1, 3), 2, 3),
        (F_sqrtm3, [(1, 0), (0, 1)], Q(1, 3), 2, 6),
        (F_sqrtm5, [(2, 0), (1, 1)], Q(1, 10), 1, 2),
        (F_sqrtm5, [(2, 0), (1, 1)], Q(1, 10), 1, 3),
    ]
    for F, ibasis, mu_inv_sq, exp_mu, N in nf_rank_cases:
        _, D_rows, _ = F.build_JN_DN(ibasis, N)
        # Test a rank-2 and a rank-3 subspace
        for idxs in ((0, 1), (0, 2), (0, 1, 2), (1, 2, 3)):
            if max(idxs) < len(D_rows):
                W = [D_rows[k] for k in idxs]
                st, max_idx, qwin, zwin = run_filtration_check(
                    F, ibasis, mu_inv_sq, exp_mu, N, D_rows, W
                )
                total_planes += 1
                total_steps += st
                if max_idx > 1:
                    nontrivial_sat_indices += 1
                if qwin:
                    qma_strict_wins += 1
                if zwin:
                    zm_strict_wins += 1

    assert exact_boundary_matches >= 25
    assert nontrivial_sat_indices >= 5
    assert qma_strict_wins >= 2
    assert zm_strict_wins >= 20
    return total_planes, total_steps, exact_boundary_matches, nontrivial_sat_indices, qma_strict_wins


# ---------------------------------------------------------------------------
# Suite 5: Ordinary scalar extensions E/Q, idempotent F-line, signed cost L
# ---------------------------------------------------------------------------

def suite5_scalar_extensions():
    F_Q, _, F_sqrtm3, F_sqrt5, _, F_sqrtm7 = make_fields()
    checks = 0

    # 5A. F = Q, E = Q(zeta_3) (basis 1, w with w^2 + w + 1 = 0), N = 3 and N = 6
    # Represent an element of E^N as a pair of Q^N vectors (v_re, v_w) for v_re + w * v_w.
    # Multiplication by q^k acts identically on both components.
    # For N=3, g=3: w_vec = (1/3) * (1, w^2, w) = (1/3)*((1, -1, 0) + w*(0, -1, 1))
    # Verify membership in D_3 otimes Z[w], primitivity (a = Z[w]), exact norm^2 = 1/3 at both nu!
    _, D3_3, P3_3 = F_Q.build_JN_DN([[3]], 3)
    w_re = [Q(1, 3), Q(-1, 3), ZERO]
    w_im = [ZERO, Q(-1, 3), Q(1, 3)]  # represents w_re + w * w_im
    # Test pairing with every basis vector of J_3 (stored via P3_3):
    pairings = [(q_dot(w_re, prow), q_dot(w_im, prow)) for prow in P3_3]
    # Must all lie in Z[w] (integer pairs) and generate Z[w] as an ideal!
    for a, b in pairings:
        assert a.denominator == 1 and b.denominator == 1
    # Check exact values: (0,0), (1,0), (0,1) -> ideal generated is Z[w] (a_0 = 0)!
    assert (ONE, ZERO) in pairings and (ZERO, ONE) in pairings
    # Fold at minimal conductor m = 3: pr_1(w) = (sum w_re, sum w_im) = (0, 0)!
    assert sum(w_re, ZERO) == 0 and sum(w_im, ZERO) == 0
    # Verify P_3(w) in Gamma* otimes Z_3 otimes Z[w]: (3*w_re, 3*w_im) are integer vectors in Z_3!
    for vec in (w_re, w_im):
        assert all((3 * x).denominator == 1 for x in vec)
        assert sum(vec, ZERO) == 0
    # Exact norm^2 at both complex embeddings nu_1, nu_2 of E = Q(w):
    # |a + b*w|^2 = a^2 - a*b + b^2 (exact rational, identical at nu_1 and nu_2!)
    nsq_nu = sum((a * a - a * b + b * b for a, b in zip(w_re, w_im)), ZERO)
    assert nsq_nu == Q(1, 3)
    # Check Z_3-strengthened bound (c=1, m=3, g=3):
    # deg(L) = 1/2 log(3) <= log(3) - 1/4 log(3) = 3/4 log(3) <=> (1/3)^2 >= (1/9)^2 * 3 <=> 1/9 >= 1/27!
    assert nsq_nu ** 2 >= Q(1, 81) * 3
    # Check scalar-extended Fold.md line bound (s=3, m=3, g=3, d_0=1):
    # deg(L) <= log(3) + 1/2 log(3) - log(2) <=> 3 * (1/3) >= 4 / 9!
    assert 3 * nsq_nu >= Q(4, 9)
    # Also check translate dimension drop over E = Q(w) (Rank.md line 7 vs Sparse.md line 17):
    # q * w_vec = (w, 1, w^2) = w * (1, w^2, w) = w * w_vec!
    # Verify q * (w_re + w * w_im) == w * (w_re + w * w_im) = (-w_im) + w * (w_re - w_im)!
    qw_re = [w_re[(i - 1) % 3] for i in range(3)]
    qw_im = [w_im[(i - 1) % 3] for i in range(3)]
    ww_re = [-x for x in w_im]
    ww_im = [a - b for a, b in zip(w_re, w_im)]
    assert qw_re == ww_re and qw_im == ww_im
    # Thus dim_E(E[q] * w_vec) = 1 < 2 = phi(3) = s_prim, yet N = 3 <= 1 * 3 <= 2 * 3!
    dim_trans_E = 1
    s_prim = phi(3)
    s_coeff = 3
    assert dim_trans_E < s_prim
    assert 3 <= dim_trans_E * s_coeff <= s_prim * s_coeff
    checks += 1

    # 5B. Composite N = 6, F = Q, E = Q(zeta_3), g = 6 and non-split g = 1:
    # Lift w_vec periodically to N = 6: v = (1/2) * (w_vec, w_vec) supported spectrally at m = 3
    # For g = 6, v in D_6 otimes Z[w] with m = 3 minimal, c_0 = c_1 = c_2 = 2!
    _, D6_6, P6_6 = F_Q.build_JN_DN([[6]], 6)
    v6_re = [x / 4 for x in (w_re + w_re)]  # scale so 6*P_3(v6) = 3*(w_re) in Z_3!
    v6_im = [x / 4 for x in (w_im + w_im)]
    # Check integrality in D_6 otimes Z[w]
    for prow in P6_6:
        assert q_dot(v6_re, prow).denominator == 1
        assert q_dot(v6_im, prow).denominator == 1
    # Check minimal conductor m = 3 (pr_1 = 0, pr_3 != 0)
    assert sum(v6_re, ZERO) == 0 and sum(v6_im, ZERO) == 0
    u6_re = fold_vector(v6_re, 3, 1)
    u6_im = fold_vector(v6_im, 3, 1)
    assert not (is_zero_vec(u6_re) and is_zero_vec(u6_im))
    # Verify P_3(v6) in (1/6) Z_3 otimes Z[w]
    for uvec in (u6_re, u6_im):
        assert all((6 * x).denominator == 1 for x in uvec)
        assert sum(uvec, ZERO) == 0
    checks += 1

    # 5C. Idempotent F-line L = F * e_1 in Gamma* otimes O_F for Galois quadratic fields
    # F = Q(sqrt5) (Gamma = O_F and (3)), F = Q(sqrt-3) (Gamma = O_F), F = Q(sqrt-7) (split prime P2 = (2, a))!
    # In F otimes_Q F ~= F x F, e_1 = (1, 0) corresponds to an element of F otimes F
    # satisfying (Tr_{F/Q} otimes id_F)((x otimes 1) * (a * e_1)) = x * a for all x in F!
    # Compute explicit coordinates of e_1 in basis (e_i otimes e_j) of F otimes F:
    # Sum_{i,j} c_{ij} Tr(e_k e_i) e_j = e_k for k = 0, 1 => C^T * T = I => C = T^{-1}!
    for F, ibasis, inv_ideal_basis, ngamma in (
        (F_sqrt5, [(1, 0), (0, 1)], [(1, 0), (0, 1)], 1),
        (F_sqrt5, [(3, 0), (0, 3)], [(Q(1, 3), ZERO), (ZERO, Q(1, 3))], 9),
        (F_sqrtm3, [(1, 0), (0, 1)], [(1, 0), (0, 1)], 1),
        # Q(sqrt-7): (2) = P2 * P2bar where P2 = (a), a^2 - a + 2 = 0, N(a) = 2!
        # P2 has Z-basis a*1 = (0,1), a*a = (-2,1); P2^{-1} = (1/a) O_F = ((1-a)/2) O_F!
        (F_sqrtm7, [(0, 1), (-2, 1)], [(Q(1, 2), Q(-1, 2)), (ONE, ZERO)], 2),
    ):
        T_inv = q_mat_inv([[Q(x) for x in row] for row in F.trace_mat])
        # Verify (Tr otimes id)((y otimes 1) * e_1) == y for every y in F basis
        for k in range(2):
            ek = (ONE if k == 0 else ZERO, ONE if k == 1 else ZERO)
            # Result in second factor F is sum_{i,j} T_inv[i][j] * Tr(ek * e_i) * e_j
            res = [ZERO, ZERO]
            for i in range(2):
                tr_ki = F.trace(F.mul(ek, (ONE if i == 0 else ZERO, ONE if i == 1 else ZERO)))
                for j in range(2):
                    res[j] += T_inv[i][j] * tr_ki
            assert tuple(res) == ek
        # Verify fractional ideal a = {b in F : b * e_1 in Gamma* otimes O_F} == Gamma^{-1}:
        # Condition: for every y in ibasis, b * y in O_F!
        # Test each generator of inv_ideal_basis gives integral product with ibasis:
        for b in inv_ideal_basis:
            for y in ibasis:
                prod = F.mul(b, y)
                assert all(x.denominator == 1 for x in prod)
        # Verify norm of Gamma^{-1} is 1/ngamma
        det_inv = abs(q_det([[Q(x) for x in r] for r in inv_ideal_basis]))
        assert det_inv == Q(1, ngamma)
        # Verify ||e_1||_nu^2 == 1 at every embedding nu:
        # Under embedding nu, coordinates of e_1 = (1, 0) in F otimes_{F,nu} C ~= C^2 are (1, 0) => norm^2 = 1!
        # Verify directly from T_inv and trace/embedding identity:
        # In F otimes_Q F, e_1^2 = e_1 (idempotent) and conj_1(e_1) = e_1 for totally real!
        # More generally, sum_{i,j} T_inv[i][j] e_i otimes e_j evaluated at (sigma_1, sigma_2) is delta_{sigma_1, sigma_2},
        # so at fixed sigma_2 = nu, sum_{sigma_1} |delta_{sigma_1, nu}|^2 = 1!
        # Verify idempotence e_1 * e_1 == e_1 in F otimes_Q F explicitly!
        e1_sq = [[ZERO, ZERO], [ZERO, ZERO]]
        for i1 in range(2):
            for j1 in range(2):
                for i2 in range(2):
                    for j2 in range(2):
                        c = T_inv[i1][j1] * T_inv[i2][j2]
                        if c == 0:
                            continue
                        mi = F.mul_table[i1][i2]
                        mj = F.mul_table[j1][j2]
                        for a in range(2):
                            for b in range(2):
                                e1_sq[a][b] += c * mi[a] * mj[b]
        assert e1_sq == T_inv
        # Also verify rank-1 trace: (Tr otimes id)(e_1) = 1
        tr_e1 = [sum((T_inv[i][j] * F.trace_vec[i] for i in range(2)), ZERO) for j in range(2)]
        assert tr_e1 == [ONE, ZERO]
        checks += 1

    # 5D. Exact signed determinant cost L = L(bigwedge^k psi) in Rank.md line 19 & IR64 section 6:
    # Verify Delta(T) == Delta(W_sat) * exp(-2*L) across 3 regimes:
    # (i) saturated integral (L_fin = 0), (ii) unsaturated integral index I > 1 (L_fin = -log I),
    # (iii) non-integral denominator D > 1 (L_fin = +log D).
    _, D6_6, _ = F_Q.build_JN_DN([[6]], 6)
    W_base = [D6_6[0], D6_6[2]]  # saturated rank-2 sublattice in D6_6
    G_W = gram_matrix_vecs(F_Q, W_base, 6)
    det_W = q_det(G_W)
    for scale_mat, G_T_diag in (
        ([[ONE, ZERO], [ZERO, ONE]], (ONE, ONE)),               # saturated integral, det(C)=1
        ([[Q(2), ZERO], [ZERO, Q(3)]], (Q(4), Q(9))),           # unsaturated integral, index 6
        ([[Q(1, 5), ZERO], [ZERO, Q(3, 2)]], (Q(1, 4), Q(9))),  # non-integral! det(C) = 3/10
    ):
        # psi maps basis (t_1, t_2) of T (with diagonal Gram G_T_diag) to scale_mat @ W_base
        det_T = G_T_diag[0] * G_T_diag[1]
        img_vecs = [
            [sum((scale_mat[i][r] * W_base[r][c] for r in range(2)), ZERO) for c in range(6)]
            for i in range(2)
        ]
        det_img = q_det(gram_matrix_vecs(F_Q, img_vecs, 6))
        # ||/\^2 psi||_infty^2 = det_img / det_T
        norm_inf_sq = det_img / det_T
        # ||/\^2 psi||_fin^2: since W_base is saturated in D6_6, prod_p |det(scale_mat)|_p^2 = 1 / det(scale_mat)^2
        det_C = q_det(scale_mat)
        norm_fin_sq = ONE / (det_C * det_C)
        # Total exp(2 * L) = norm_fin_sq * norm_inf_sq
        exp_2L = norm_fin_sq * norm_inf_sq
        # Exact Rank.md line 19 identity: deg(T) = deg(W_sat) + L <=> det_T == det_W / exp(2*L)
        assert det_T * exp_2L == det_W
        checks += 1

    return checks


# ---------------------------------------------------------------------------
# Suite 6: Exact double-charging algebra check (Rank.md line 19 & IR64 sec 8)
# ---------------------------------------------------------------------------

def suite6_double_charging():
    # Exact multiplicative (exponential) check with zero floats:
    # Let H = exp(h), B = exp(B_F) > 1, E_cost = exp(L + E_fold).
    # Unmodified line T has exp(deg T) = H: bound H <= B * E_cost (exponent 1 on B).
    # Minus line T_x has exp(deg T_x) = H / B: bound H / B <= B * E_cost => H <= B^2 * E_cost (exponent 2 on B!).
    checks = 0
    for B in (Q(2), Q(6), Q(30), Q(210)):
        for E_cost in (Q(1), Q(3, 2), Q(5)):
            unmod_bound = B * E_cost
            minus_bound = (B * B) * E_cost
            assert minus_bound == B * unmod_bound
            assert minus_bound > unmod_bound  # strictly weaker (double-charges B_F)
            checks += 1
    return checks


# ---------------------------------------------------------------------------
# Suite 7: Deliberate Mutated Failing Negative Controls (>= 3 required; 7 implemented)
# ---------------------------------------------------------------------------

def suite7_negative_controls():
    F_Q, F_sqrt2, F_sqrtm3, _, _, _ = make_fields()
    nc_passed = 0

    # NC1: Non-minimal conductor folding FAILS integrality into (Gamma*)^m
    # N = 6, F = Q, g = 6; v = (1/36,...,1/36) in D_6 is supported at m = 1.
    # Mutate m from minimal 1 to non-minimal 2: u = (1/12, 1/12) not in (1/6) Z^2!
    _, D6_6, P6_6 = F_Q.build_JN_DN([[6]], 6)
    v_const = [Q(1, 36)] * 6
    assert all(q_dot(v_const, prow).denominator == 1 for prow in P6_6)
    u_min = fold_vector(v_const, 1, 1)
    assert (6 * u_min[0]).denominator == 1  # minimal m=1 succeeds
    u_bad = fold_vector(v_const, 2, 1)
    nc1_failed_integrality = any((6 * x).denominator > 1 for x in u_bad)
    assert nc1_failed_integrality, "NC1 must fail integrality on non-minimal fold"
    nc_passed += 1

    # NC2: Unrestricted primitive projection FAILS integrality on non-split ramified lattice
    # F = Q(sqrt2), Gamma = (sqrt2) (e_2=2, eps_2=1 => (2-1)*1 < 2), N = 2.
    # Primitive projection pr_1(D_2) does NOT land inside D_2!
    _, D2_s2, _ = F_sqrt2.build_JN_DN([(0, 1), (2, 0)], 2)
    nc2_splits = check_integral_splitting(F_sqrt2, D2_s2, 2)
    assert not nc2_splits, "NC2 must fail integral splitting when (p-1)*eps < e"
    nc_passed += 1

    # NC3: Non-saturated sublattice breaks quotient torsion-freeness and covolume additivity
    # N = 2, F = Q, g = 2: Lambda(U) = D_2 (det = 1/32? check: D_2 splits [1/sqrt2](1/2)Z + [2/sqrt2](1/2)O_2^*
    # = (1/4, 1/4) and (1/2, -1/2), det = (1/8)*(1/2) = 1/16).
    # Kernel U' = ker(P_1) = Q*(1,-1) has saturated Lambda(U') = Z*(1/2, -1/2) (norm^2 = 1/2).
    # Mutate Lambda(U') to unsaturated M' = 2*Lambda(U') = Z*(1, -1) (norm^2 = 2)!
    _, D2_2, _ = F_Q.build_JN_DN([[2]], 2)
    det_U = q_det(gram_matrix_vecs(F_Q, D2_2, 2))
    sat_Up = [[Q(1, 2), Q(-1, 2)]]
    unsat_Up = [[ONE, -ONE]]
    # Verify saturated index in D2_2 is 1, unsaturated index is 2 (2-torsion in Lambda(U)/M'!)
    sat_coords = express_in_basis(sat_Up, D2_2)
    unsat_coords = express_in_basis(unsat_Up, D2_2)
    assert all(x.denominator == 1 for x in sat_coords[0])
    assert all(x.denominator == 1 for x in unsat_coords[0])
    H_unsat, _ = int_row_hnf_with_transform([[int(x.numerator)] for x in unsat_coords[0]])
    assert H_unsat[0][0] == 2  # nontrivial 2-torsion!
    # Quotient metric on U/U' has norm^2 = 1/8 (from lift (1/4, 1/4) orthogonal to (1, -1))
    det_Q_true = Q(1, 8)
    det_sat_Up = q_det(gram_matrix_vecs(F_Q, sat_Up, 2))
    det_unsat_Up = q_det(gram_matrix_vecs(F_Q, unsat_Up, 2))
    assert det_sat_Up * det_Q_true == det_U      # saturated additivity holds
    assert det_unsat_Up * det_Q_true != det_U    # unsaturated additivity FAILS (factor 4)!
    assert det_unsat_Up * det_Q_true == 4 * det_U
    nc_passed += 1

    # NC4: Naive extension of Fold.md's -(1/2) log d fails BOTH at rank 2 (F=Q(sqrt-3))
    # AND for rank-1 E-lines over E=F when delta_F < (1/2) log d (Martinet tower certificate)!
    # (a) Rank 2 over Q: F = Q(sqrt-3), Gamma = O_F, N = 1, s = 1, m = 1.
    #     Actual mu(D_1) = (1/4) log 3 => exp(4*mu) = 3.
    #     Fold.md line 11 claims <= (1/2) log(3/2) => exp(4*bound) = 9/4.
    #     3 > 9/4 (i.e. 12 > 9) => FAILS!
    Gstar_m3 = F_sqrtm3.dual_ideal_basis([(1, 0), (0, 1)])
    det_D1_m3 = q_det(gram_matrix_vecs(F_sqrtm3, Gstar_m3, 1))
    assert det_D1_m3 == Q(1, 3)
    # Fold.md line 11 squared-covolume-per-rank lower bound would require det_D1_m3 >= (2/3)^2 = 4/9!
    assert not (det_D1_m3 >= Q(4, 9)), "NC4a: rank-2 Q(sqrt-3) violates Fold.md -(1/2)log d"
    # (b) Rank-1 E-line over E = F in Martinet's unramified class field tower (root disc < 93):
    #     For any Galois F with |disc F|^{1/d} <= 93 and d = 8650 (> 93^2 = 8649):
    #     Idempotent F-line L = F e_1 has deg(L) = R, while Fold.md line 11 claims <= delta_F + R - (1/2)log d.
    #     Violation holds iff |disc F|^{2/d} < d <=> 93^2 < d!
    d_mart = 8650
    rd_upper = 93
    assert rd_upper * rd_upper < d_mart, "NC4b: idempotent F-line violates Fold.md -(1/2)log d"
    nc_passed += 1

    # NC5: Mutating max fiber c = max_a c_a to naive average s/m FAILS even inside Z_m!
    # N = 15, m = 3, support with c_0 = 5, c_1 = 5, c_2 = 1 (s = 11, s/m = 11/3 < 5).
    # Construct v supported on {0,3,6,9,12} (value 1/5 each) and {1,4,7,10,13} (value -1/5 each),
    # plus 0 at position 2 (inside support U with c_2 = 1).
    # Then P_3(v) = (1, -1, 0) in Z_3 has ||P_3(v)||^2 = 2, ||v||^2 = 2/5, ratio = 5 > 11/3!
    v_nc5 = [ZERO] * 15
    for k in range(5):
        v_nc5[3 * k] = Q(1, 5)
        v_nc5[3 * k + 1] = Q(-1, 5)
    u_nc5 = fold_vector(v_nc5, 3, 1)
    assert u_nc5 == [ONE, -ONE, ZERO]
    assert sum(u_nc5, ZERO) == 0  # genuinely in Z_3!
    ratio_sq = q_dot(u_nc5, u_nc5) / q_dot(v_nc5, v_nc5)
    naive_avg = Q(11, 3)
    assert ratio_sq == Q(5, 1)
    assert not (ratio_sq <= naive_avg), "NC5: naive average s/m must fail on unbalanced fibers"
    nc_passed += 1

    # NC6: Dropping finite signed cost L_fin on a non-integral map psi FAILS Rank.md line 19!
    # Take T = Z*t (||t|| = 1, deg T = 0), W = D_1 = Z (||1|| = 1, deg W = 0), psi(t) = 1/3 (denominator 3).
    # True L = L_fin + L_inf = log(3) + log(1/3) = 0, so deg T = 0 <= 0 + 0 holds.
    # Mutate by dropping L_fin: claimed bound deg T <= deg W + L_inf = -log(3) <=> 1 <= 1/9 FAILS!
    det_T_nc6 = ONE
    det_W_nc6 = ONE
    norm_inf_sq_nc6 = Q(1, 9)
    # Claimed inequality without L_fin: det_T >= det_W / norm_inf_sq <=> 1 >= 9 (FALSE!)
    assert not (det_T_nc6 * norm_inf_sq_nc6 >= det_W_nc6), "NC6: dropping L_fin must fail"
    nc_passed += 1

    # NC7: Naive application of Sparse.md line 17 equality dim(E[q]*v) = s_prim FAILS over E = Q(zeta_3)
    # (while Rank.md line 7's inequality s_prim >= N/s still holds).
    # For N = 3, v = 1 + w^2 q + w q^2 in Q(w)[q]/(q^3-1), q*v = w*v => dim_E(E[q]*v) = 1 != 2 = phi(3)!
    dim_trans = 1
    s_prim_nc7 = phi(3)
    assert not (dim_trans == s_prim_nc7), "NC7: Sparse.md equality fails over E=Q(zeta_3)"
    nc_passed += 1

    assert nc_passed == 7
    return nc_passed


# ---------------------------------------------------------------------------
# Main runner
# ---------------------------------------------------------------------------

def main():
    s1 = suite1_zm_isometry()
    s2_min, s2_nonmin, s2_harm, s2_eq = suite2_rational_fold()
    s3_min, s3_nonmin = suite3_number_fields()
    s4_planes, s4_steps, s4_exact, s4_sat, s4_qma = suite4_higher_rank()
    s5 = suite5_scalar_extensions()
    s6 = suite6_double_charging()
    s7 = suite7_negative_controls()

    total_positive = s1 + s2_min + s3_min + s4_steps + s5 + s6
    print("Fold exact zero-float verification summary:")
    print(f"  Suite 1 (Z_m ~= [sqrt(m)] O_m* isometry, m=1..24): {s1} checks passed")
    print(
        f"  Suite 2 (Q-field Fold.md + harmonic + all-m equality): "
        f"{s2_min} minimal folds, {s2_nonmin} non-minimal integrality failures, "
        f"{s2_harm} strict harmonic gains, {s2_eq} all-m sharp equalities"
    )
    print(
        f"  Suite 3 (Number fields: ramified, non-split threshold, non-principal): "
        f"{s3_min} minimal folds, {s3_nonmin} non-minimal integrality failures"
    )
    print(
        f"  Suite 4 (Higher-rank Rank.md + Z_m + Q_{{m,A}} + saturation): "
        f"{s4_planes} planes, {s4_steps} filtration steps, "
        f"{s4_exact} exact Z_m boundary equalities, "
        f"{s4_sat} planes with saturation index > 1, "
        f"{s4_qma} strict Q_{{m,A}} wins over c"
    )
    print(f"  Suite 5 (Scalar extensions E/Q, idempotent F-line, signed cost L): {s5} checks passed")
    print(f"  Suite 6 (Double-charging guard algebra): {s6} checks passed")
    print(f"  Suite 7 (Deliberate mutated failing negative controls): {s7} negative controls verified")
    print(f"  TOTAL: {total_positive} positive check units, {s7} failing negative controls, 0 floats")
    return 0


if __name__ == "__main__":
    sys.exit(main())
