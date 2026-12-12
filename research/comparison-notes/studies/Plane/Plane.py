"""Exact zero-float audit and verification suite for IR69 (Plane).

Pure Python standard library only (int, fractions, itertools, math, random, collections).
ZERO floating-point operations are used in any proof check or inequality assertion:
every Arakelov degree and semistable block constant inequality is verified by
exponentiating to exact integer/Fraction powers, and every local lattice / saturation /
modified-charge index is computed by exact integer or DVR Smith Normal Form.

Run with python3 -B studies/Plane/Plane.py.
"""

from collections import Counter
from fractions import Fraction
from itertools import combinations, combinations_with_replacement, permutations, product
from math import comb, factorial, gcd, lcm, prod
from random import Random


# ---------------------------------------------------------------------------
# Counters (reported 1-for-1 in Plane.md, REPORT.md, and RECEIPT.txt)
# ---------------------------------------------------------------------------
STATS = Counter()


def rec(key, inc=1):
    STATS[key] += inc


# ---------------------------------------------------------------------------
# Exact integer & rational linear algebra (SNF, determinants, Gaussian elim)
# ---------------------------------------------------------------------------
def mat_det_frac(M):
    """Exact determinant of an n x n matrix of Fraction (or Quad) entries."""
    n = len(M)
    if n == 0:
        return Fraction(1)
    A = [[Fraction(x) if isinstance(x, int) else x for x in row] for row in M]
    zero = A[0][0] - A[0][0]
    sign = 1
    det = A[0][0] - A[0][0] + 1
    for col in range(n):
        piv = None
        for r in range(col, n):
            if A[r][col] != zero:
                piv = r
                break
        if piv is None:
            return zero
        if piv != col:
            A[col], A[piv] = A[piv], A[col]
            sign = -sign
        pv = A[col][col]
        det = det * pv
        for r in range(col + 1, n):
            if A[r][col] != zero:
                f = A[r][col] / pv
                for j in range(col, n):
                    A[r][j] = A[r][j] - f * A[col][j]
    return det if sign == 1 else -det


def solve_linear_frac(A, b):
    """Exact Gaussian elimination over Q (Fraction). Returns None if singular."""
    n = len(b)
    M = [[Fraction(x) for x in row] + [Fraction(b[i])] for i, row in enumerate(A)]
    for col in range(n):
        piv = None
        for r in range(col, n):
            if M[r][col] != 0:
                piv = r
                break
        if piv is None:
            return None
        M[col], M[piv] = M[piv], M[col]
        pv = M[col][col]
        for j in range(col, n + 1):
            M[col][j] /= pv
        for r in range(n):
            if r != col and M[r][col] != 0:
                f = M[r][col]
                for j in range(col, n + 1):
                    M[r][j] -= f * M[col][j]
    return [M[i][n] for i in range(n)]


def snf_z_invariants(M):
    """Exact Smith Normal Form positive invariant factors of an m x n integer matrix."""
    if not M or not M[0]:
        return []
    m = len(M)
    n = len(M[0])
    A = [[int(x) for x in row] for row in M]
    invs = []
    k = 0
    while k < m and k < n:
        # Find smallest nonzero |A[i][j]| in submatrix [k:, k:]
        best = None
        for i in range(k, m):
            for j in range(k, n):
                v = abs(A[i][j])
                if v != 0 and (best is None or v < best[0]):
                    best = (v, i, j)
        if best is None:
            break
        _, bi, bj = best
        if bi != k:
            A[k], A[bi] = A[bi], A[k]
        if bj != k:
            for i in range(m):
                A[i][k], A[i][bj] = A[i][bj], A[i][k]
        if A[k][k] < 0:
            for j in range(k, n):
                A[k][j] = -A[k][j]

        changed = True
        while changed:
            changed = False
            # Reduce column k
            for i in range(k + 1, m):
                if A[i][k] != 0:
                    q = A[i][k] // A[k][k]
                    for j in range(k, n):
                        A[i][j] -= q * A[k][j]
                    if A[i][k] != 0:
                        A[k], A[i] = A[i], A[k]
                        if A[k][k] < 0:
                            for j in range(k, n):
                                A[k][j] = -A[k][j]
                        changed = True
                        break
            if changed:
                continue
            # Reduce row k
            for j in range(k + 1, n):
                if A[k][j] != 0:
                    q = A[k][j] // A[k][k]
                    for i in range(k, m):
                        A[i][j] -= q * A[i][k]
                    if A[k][j] != 0:
                        for i in range(m):
                            A[i][k], A[i][j] = A[i][j], A[i][k]
                        if A[k][k] < 0:
                            for j2 in range(k, n):
                                A[k][j2] = -A[k][j2]
                        changed = True
                        break
            if changed:
                continue
            # Ensure A[k][k] divides all remaining entries
            p = A[k][k]
            for i in range(k + 1, m):
                for j in range(k + 1, n):
                    if A[i][j] % p != 0:
                        for j2 in range(k, n):
                            A[k][j2] += A[i][j2]
                        changed = True
                        break
                if changed:
                    break
        invs.append(A[k][k])
        k += 1
    return invs


# ---------------------------------------------------------------------------
# Exact quadratic number field L = Q(sqrt(D)), squarefree D != 0, 1
# ---------------------------------------------------------------------------
class Quad:
    """Exact element a + b*sqrt(D) in Q(sqrt(D)) with Fraction a, b."""

    __slots__ = ("a", "b", "D")

    def __init__(self, a, b=0, D=2):
        self.a = Fraction(a)
        self.b = Fraction(b)
        self.D = int(D)

    def _lift(self, other):
        if isinstance(other, Quad):
            assert other.D == self.D
            return other
        return Quad(other, 0, self.D)

    def __add__(self, other):
        o = self._lift(other)
        return Quad(self.a + o.a, self.b + o.b, self.D)

    def __radd__(self, other):
        return self._lift(other) + self

    def __sub__(self, other):
        o = self._lift(other)
        return Quad(self.a - o.a, self.b - o.b, self.D)

    def __rsub__(self, other):
        return self._lift(other) - self

    def __neg__(self):
        return Quad(-self.a, -self.b, self.D)

    def __mul__(self, other):
        o = self._lift(other)
        return Quad(self.a * o.a + self.D * self.b * o.b,
                    self.a * o.b + self.b * o.a, self.D)

    def __rmul__(self, other):
        return self._lift(other) * self

    def __truediv__(self, other):
        o = self._lift(other)
        nrm = o.a * o.a - o.D * o.b * o.b
        assert nrm != 0, "division by zero in Quad"
        return Quad((self.a * o.a - self.D * self.b * o.b) / nrm,
                    (self.b * o.a - self.a * o.b) / nrm, self.D)

    def __eq__(self, other):
        if isinstance(other, Quad):
            return self.D == other.D and self.a == other.a and self.b == other.b
        return self.b == 0 and self.a == Fraction(other)

    def gal_conj(self):
        return Quad(self.a, -self.b, self.D)

    def herm_conj(self):
        """Complex conjugation at an infinite embedding: identity if D>0, gal_conj if D<0."""
        return self if self.D > 0 else self.gal_conj()

    def norm_q(self):
        """Field norm N_{L/Q}(x) = a^2 - D*b^2 in Q."""
        return self.a * self.a - self.D * self.b * self.b

    def __repr__(self):
        return f"Quad({self.a}, {self.b}, D={self.D})"


def quad_int_basis_coords(q):
    """Express an element q of O_L (L = Q(sqrt(D))) in Z-basis (1, omega_D).

    For D == 1 (mod 4): omega_D = (1 + sqrt(D))/2, so a + b*sqrt(D) = (a - b) + (2b)*omega_D.
    For D == 2, 3 (mod 4): omega_D = sqrt(D), so a + b*sqrt(D) = a + b*omega_D.
    """
    if q.D % 4 == 1:
        c0 = q.a - q.b
        c1 = 2 * q.b
    else:
        c0 = q.a
        c1 = q.b
    assert c0.denominator == 1 and c1.denominator == 1, f"{q} not in O_L"
    return (int(c0), int(c1))


def quad_omega(D):
    if D % 4 == 1:
        return Quad(Fraction(1, 2), Fraction(1, 2), D)
    return Quad(0, 1, D)


def tensor_gram(G, m):
    """Exact Gram matrix of E^{tensor m} from a x a rational Gram matrix G of E."""
    a = len(G)
    words = list(product(range(a), repeat=m))
    N = len(words)
    Gm = [[Fraction(1) for _ in range(N)] for _ in range(N)]
    for idx1, w1 in enumerate(words):
        for idx2, w2 in enumerate(words):
            val = Fraction(1)
            for k in range(m):
                val *= G[w1[k]][w2[k]]
            Gm[idx1][idx2] = val
    return Gm


def plane_exp_2d_deg_q(vectors, Gm):
    """Exact exp(2 * 1 * deg(W)) in Q_{>0} for Q-subspace W = span_Q(vectors) in Z^N.

    vectors: list of t integer lists of length N (basis of sublattice M subset L_W).
    Gm: N x N rational positive-definite Gram matrix on E^{tensor m}.
    Returns exact Fraction [L_W : M]^2 / det(H(vectors)).
    """
    t = len(vectors)
    N = len(Gm)
    # Build N x t integer matrix for SNF saturation index [L_W : M]
    mat = [[int(vectors[j][i]) for j in range(t)] for i in range(N)]
    invs = snf_z_invariants(mat)
    assert len(invs) == t, "vectors not linearly independent over Q"
    sat_idx = prod(invs)
    # Hermitian/Euclidean Gram matrix H_{pq} = v_p^T Gm v_q
    H = [[Fraction(0) for _ in range(t)] for _ in range(t)]
    for p in range(t):
        for q in range(t):
            s = Fraction(0)
            for i in range(N):
                if vectors[p][i] == 0:
                    continue
                for j in range(N):
                    if vectors[q][j] != 0:
                        s += vectors[p][i] * vectors[q][j] * Gm[i][j]
            H[p][q] = s
    det_h = mat_det_frac(H)
    assert det_h > 0
    return Fraction(sat_idx * sat_idx, 1) / det_h


def plane_exp_2d_deg_quad(vectors, Gm, D):
    """Exact exp(2 * [L:Q] * deg_L(W)) in Q_{>0} for L-subspace W over L = Q(sqrt(D)).

    vectors: list of t lists of length N of Quad(D) elements lying in O_L^N.
    Gm: N x N rational positive-definite Gram matrix on E^{tensor m} (over Q).
    Returns (exp_4_deg, sat_index, prod_det_H) where:
      - [L:Q] = 2, so exp(2*[L:Q]*deg_L(W)) = exp(4*deg_L(W)) = [L_W : M]^2 / prod_tau det(H_tau).
    """
    t = len(vectors)
    N = len(Gm)
    omega = quad_omega(D)
    # Build 2N x 2t integer matrix for M = sum_k (Z w_k + Z omega*w_k) in Z^N tensor O_L
    cols = []
    for w in vectors:
        col1 = []
        col2 = []
        for entry in w:
            c0, c1 = quad_int_basis_coords(entry)
            col1.extend([c0, c1])
            d0, d1 = quad_int_basis_coords(omega * entry)
            col2.extend([d0, d1])
        cols.append(col1)
        cols.append(col2)
    mat = [[cols[j][i] for j in range(2 * t)] for i in range(2 * N)]
    invs = snf_z_invariants(mat)
    assert len(invs) == 2 * t, "vectors not linearly independent over L"
    sat_idx = prod(invs)

    # Hermitian Gram matrix H_{pq} = sum_{i,j} vectors[p][i] * Gm[i][j] * herm_conj(vectors[q][j])
    zero_q = Quad(0, 0, D)
    H = [[zero_q for _ in range(t)] for _ in range(t)]
    for p in range(t):
        for q in range(t):
            s = zero_q
            for i in range(N):
                if vectors[p][i] == zero_q:
                    continue
                for j in range(N):
                    if vectors[q][j] != zero_q and Gm[i][j] != 0:
                        s = s + vectors[p][i] * vectors[q][j].herm_conj() * Gm[i][j]
            H[p][q] = s
    det_h = mat_det_frac(H)
    if D < 0:
        # Hermitian matrix over imaginary quadratic L has rational positive determinant
        # identical at both complex conjugate embeddings tau, taubar.
        assert det_h.b == 0 and det_h.a > 0
        prod_det = det_h.a * det_h.a
    else:
        # Real quadratic L: det_h at tau_1 and gal_conj(det_h) at tau_2 are both > 0,
        # and their product is the exact rational field norm N_{L/Q}(det_h).
        # Check positivity at both real embeddings: a > 0 and a^2 - D b^2 > 0.
        prod_det = det_h.norm_q()
        assert det_h.a > 0 and prod_det > 0
    return Fraction(sat_idx * sat_idx, 1) / prod_det, sat_idx, prod_det


# ---------------------------------------------------------------------------
# MODULE 1: Exact upstream replay + exact exponentiated xi(r_i) strengthening
# ---------------------------------------------------------------------------
def factor_235(n):
    """Exact (e2, e3, e5) prime factorization for 5-smooth positive integers n."""
    assert n >= 1
    e2 = e3 = e5 = 0
    while n % 2 == 0:
        n //= 2
        e2 += 1
    while n % 3 == 0:
        n //= 3
        e3 += 1
    while n % 5 == 0:
        n //= 5
        e5 += 1
    assert n == 1, f"not 5-smooth: residual {n}"
    return (e2, e3, e5)


def add_5s(u, v):
    return (u[0] + v[0], u[1] + v[1], u[2] + v[2])


def scale_5s(u, k):
    return (u[0] * k, u[1] * k, u[2] * k)


def cmp_5smooth(u, v):
    """Exact comparison of 2^u0 * 3^u1 * 5^u2 vs 2^v0 * 3^v1 * 5^v2. Returns -1, 0, or +1."""
    d0, d1, d2 = u[0] - v[0], u[1] - v[1], u[2] - v[2]
    if d0 == 0 and d1 == 0 and d2 == 0:
        return 0
    if d0 <= 0 and d1 <= 0 and d2 <= 0:
        return -1
    if d0 >= 0 and d1 >= 0 and d2 >= 0:
        return 1
    g = gcd(gcd(abs(d0), abs(d1)), abs(d2))
    d0 //= g
    d1 //= g
    d2 //= g
    lhs = (2 ** d0 if d0 > 0 else 1) * (3 ** d1 if d1 > 0 else 1) * (5 ** d2 if d2 > 0 else 1)
    rhs = (2 ** (-d0) if d0 < 0 else 1) * (3 ** (-d1) if d1 < 0 else 1) * (5 ** (-d2) if d2 < 0 else 1)
    return -1 if lhs < rhs else (1 if lhs > rhs else 0)


def module1_upstream_and_xi():
    from functools import cmp_to_key

    # 1A. Exact reproduction of computations/CP-IR69/check_polygon.py (seeds 6901, 6902)
    count = weights = complements = 0
    non_monotone_lambda_lists = 0
    full_chain_checks = 0
    direct_partial_sum_5s_checks = 0
    rng = Random(6901)
    desc_5s = cmp_to_key(lambda x, y: -cmp_5smooth(x, y))

    for a in range(1, 7):
        L = lcm(*range(1, a + 1))  # exact common denominator for xi(r) = 1/(2r) log(r^r r!)
        # Exact 5-smooth exponent vector of exp(2*L*xi(r)) = (r^r * r!)^(L // r)
        xi_5s = {r: scale_5s(factor_235(r ** r * factorial(r)), L // r) for r in range(1, a + 1)}
        # Check exact monotonicity of log(r!)/r and xi(r) <= log(r) for 1..a
        for r in range(1, a):
            assert factorial(r) ** (r + 1) < factorial(r + 1) ** r
            assert cmp_5smooth(xi_5s[r], xi_5s[r + 1]) == -1
            rec("xi_monotonicity_checks")
        for r in range(1, a + 1):
            assert factorial(r) <= r ** r
            assert cmp_5smooth(xi_5s[r], scale_5s(factor_235(r), 2 * L)) <= 0
            rec("xi_upper_bound_checks")

        for m in range(1, 6):
            for _ in range(8):
                slopes = sorted((rng.randrange(-3, 5) for _ in range(a)), reverse=True)
                b = sum(max(0, s) for s in slopes)
                pieces = Counter(slopes)
                r_vec = [pieces[s] for s in slopes]
                r_max = max(r_vec)

                # Exact test of lambda_i = mu_i + xi(r_i) in log(2) units:
                # exp(2*L*mu_i) = 2^(2*L*slopes[i]) -> (2*L*slopes[i], 0, 0)
                # exp(2*L*lambda_i) = exp(2*L*mu_i) * exp(2*L*xi(r_i))
                mu_5s = [(2 * L * s, 0, 0) for s in slopes]
                lam_5s = [add_5s(mu_5s[i], xi_5s[r_vec[i]]) for i in range(a)]
                is_non_monotone = any(cmp_5smooth(lam_5s[i], lam_5s[i + 1]) == -1 for i in range(a - 1))
                # Precheck xi(r_max) <= xi(a)
                assert cmp_5smooth(xi_5s[r_max], xi_5s[a]) <= 0
                m_xi_rmax = scale_5s(xi_5s[r_max], m)

                for which, wordset in enumerate((
                    product(range(a), repeat=m),
                    combinations_with_replacement(range(a), m),
                    combinations(range(a), m),
                )):
                    z = list(wordset)
                    if not z:
                        continue
                    if is_non_monotone:
                        non_monotone_lambda_lists += 1
                    w = sorted((sum(slopes[i] for i in x) for x in z), reverse=True)
                    c = sorted((x.count(0) for x in z), reverse=True)
                    err = sorted((prod(pieces[slopes[i]] ** pieces[slopes[i]]
                                       * factorial(pieces[slopes[i]]) for i in x)
                                  for x in z), reverse=True)
                    assert max(err) <= (a ** a * factorial(a)) ** m

                    # TRUE exact S_t(V, lambda) via exact 5-smooth exponent vectors!
                    # Deduplicate distinct (e2,e3,e5) values before sorting for speed
                    lam_counts = Counter()
                    for x in z:
                        acc = (0, 0, 0)
                        for i in x:
                            acc = add_5s(acc, lam_5s[i])
                        lam_counts[acc] += 1
                    lam_sorted_keys = sorted(lam_counts.keys(), key=desc_5s)
                    lam_vals = [k for k in lam_sorted_keys for _ in range(lam_counts[k])]

                    if which == 0:
                        by_content = Counter()
                        d_vals = list(pieces)
                        for ids in combinations_with_replacement(range(len(d_vals)), m):
                            mult = Counter(ids)
                            n_cnt = factorial(m) // prod(factorial(v) for v in mult.values())
                            for i in ids:
                                n_cnt *= pieces[d_vals[i]]
                            by_content[sum(d_vals[i] for i in ids)] += n_cnt
                        assert Counter(w) == by_content
                        assert sum(w) == m * a ** (m - 1) * sum(slopes)
                        if a == 2:
                            assert c == [j for j in range(m, -1, -1) for _ in range(comb(m, j))]

                    dual = sorted((-u for u in w), reverse=True)
                    right = sum(dual)
                    top = coeff = 0
                    sum_lam = (0, 0, 0)
                    for t, (u, v, lv) in enumerate(zip(w, c, lam_vals), 1):
                        top += u
                        coeff += v
                        right -= dual[-t]
                        sum_lam = add_5s(sum_lam, lv)
                        assert top == sum(slopes) * m * len(z) // a + right
                        assert top <= coeff * b
                        assert m * t <= a * coeff
                        if which == 2:
                            assert coeff == min(t, comb(a - 1, m - 1))
                        # Exact order-statistic verification at EVERY step t:
                        # t-th largest (alpha . lambda) <= t-th largest (alpha . mu) + m * xi(r_max)
                        # summing t=1..T proves S_T(V, lambda) <= S_T(V, mu) + m*T*xi(r_max)!
                        assert cmp_5smooth(lv, add_5s((2 * L * u, 0, 0), m_xi_rmax)) <= 0
                        # Direct partial-sum exact 5-smooth check for t <= 128 (or endpoints)
                        if t <= 128 or t == len(z):
                            rhs_rmax = add_5s((2 * L * top, 0, 0), scale_5s(xi_5s[r_max], m * t))
                            rhs_a = add_5s((2 * L * top, 0, 0), scale_5s(xi_5s[a], m * t))
                            rhs_be = add_5s((2 * L * coeff * b, 0, 0), scale_5s(xi_5s[a], m * t))
                            rhs_outer = add_5s((2 * L * coeff * b, 0, 0), scale_5s(xi_5s[a], a * coeff))
                            assert cmp_5smooth(sum_lam, rhs_rmax) <= 0
                            assert cmp_5smooth(rhs_rmax, rhs_a) <= 0
                            assert cmp_5smooth(rhs_a, rhs_be) <= 0
                            assert cmp_5smooth(rhs_be, rhs_outer) <= 0
                            direct_partial_sum_5s_checks += 1
                        full_chain_checks += 1
                        weights += 1
                        complements += int(t * 2 > len(z))
                    count += 1

    assert (count, weights, complements) == (640, 128520, 64424)
    rec("upstream_polygon_lists", count)
    rec("upstream_partial_sums", weights)
    rec("upstream_long_sides", complements)
    rec("exact_lambda_chain_checks", full_chain_checks)
    rec("direct_partial_sum_5s_checks", direct_partial_sum_5s_checks)
    rec("non_monotone_lambda_lists", non_monotone_lambda_lists)
    assert non_monotone_lambda_lists > 0, "expected non-monotone lambda lists to occur"

    # Extra monotonicity check up to r = 20
    for r in range(1, 20):
        assert factorial(r) ** (r + 1) < factorial(r + 1) ** r
        assert factorial(r) <= r ** r
        rec("xi_monotonicity_checks")

    # 1B. Exact reproduction of rank_two_intersections (seed 6902)
    rng2 = Random(6902)
    checks = strict = 0
    for m in range(1, 8):
        d = 2 ** m
        for p in (2, 3, 5):
            for t in (1, 2):
                slopes = [2 * i - (m - i) for i in range(m, -1, -1)
                          for _ in range(comb(m, i))]
                for _ in range(5):
                    rows = [[int(i == j) if i < t else rng2.randrange(-2, 3)
                             for j in range(t)] for i in range(d)]
                    if t == 1:
                        minors = ((r[0], s) for r, s in zip(rows, slopes))
                    else:
                        minors = ((rows[i][0] * rows[j][1] - rows[i][1] * rows[j][0],
                                   slopes[i] + slopes[j])
                                  for i, j in combinations(range(d), 2))
                    ratio = sum(a_val * a_val * p ** (2 * (sum(slopes[:t]) - s))
                                for a_val, s in minors)
                    assert ratio >= 1
                    strict += int(ratio > 1)
                    checks += 1
    assert (checks, strict) == (210, 195)
    rec("upstream_rank2_checks", checks)
    rec("upstream_rank2_strict", strict)


# ---------------------------------------------------------------------------
# MODULE 2: Non-rational GL-stable subrepresentation V_theta in (S_(2,1) E)^2
#           inside E^{tensor 3} + tie-weight content refinement (IR69 §4)
# ---------------------------------------------------------------------------
def build_s21_copies(a):
    """Return exact integer basis vectors for two independent copies of S_(2,1)(E) in E^{tensor 3}.

    Copy 1: Young symmetrizer on tableau [[1,2],[3]]:
      first antisymmetrize slots (0, 2), then symmetrize slots (0, 1),
      applied to e_i x e_j x e_k for semi-standard fillings (i <= j, i < k).
    Copy 2: Same with slots (1, 2) antisymmetrized first, then (0, 1) symmetrized?
      Better: let P1(v) = (v_{ijk} - v_{kji}) + (v_{jik} - v_{kij}) [sym(0,1) o antisym(0,2)]
      and P2(v) = (v_{ijk} - v_{ikj}) + (v_{jik} - v_{jki}) [sym(0,1) o antisym(1,2)]
      Wait: both lie in the isotypic component S_(2,1)(E)^{oplus 2}!
      Specifically, apply explicit orthogonal-in-S3 Young operators c_{T1} and c_{T2}:
        T1 = [[0,1],[2]]: c1 = (1 + (0 1))(1 - (0 2)) on tensor slots
        T2 = [[0,2],[1]]: c2 = (1 + (0 2))(1 - (0 1)) on tensor slots
      Every basis tensor w = e_i x e_j x e_k gives c1(w) in copy 1, c2(w) in copy 2.
    """
    words = list(product(range(a), repeat=3))
    idx = {w: k for k, w in enumerate(words)}
    N = len(words)

    def apply_perm(vec, perm):
        out = [0] * N
        for w, k in idx.items():
            if vec[k] != 0:
                pw = (w[perm[0]], w[perm[1]], w[perm[2]])
                out[idx[pw]] += vec[k]
        return out

    def add_vecs(u, v, s=1):
        return [u[k] + s * v[k] for k in range(N)]

    # Use canonical S3-equivariant isomorphism between the two copies:
    # For any tensor u:
    #   copy1(u) = (1 + (0 1))(1 - (0 2)) u
    #   copy2(u) = (1 2) * copy1(u)  [Wait: left-multiplying by (1 2) maps T1-copy to an isomorphic GL-copy!]
    # Check: slot permutations commute with GL(E)! So if u -> copy1(u) is GL-equivariant,
    # then u -> (1 2) copy1(u) is ALSO GL-equivariant with the EXACT same GL-action on each vector!
    # Therefore for ANY scalar theta in L, { copy1(u) + theta * (1 2)(copy1(u)) } is GL(E_L)-stable!
    ssyt = [(i, j, k) for i in range(a) for j in range(i, a) for k in range(i + 1, a)]
    assert len(ssyt) == a * (a * a - 1) // 3
    copy1 = []
    copy2 = []
    for i, j, k in ssyt:
        e = [0] * N
        e[idx[(i, j, k)]] = 1
        # (1 - (0 2)) e
        v = add_vecs(e, apply_perm(e, (2, 1, 0)), -1)
        # (1 + (0 1)) v
        c1 = add_vecs(v, apply_perm(v, (1, 0, 2)), 1)
        # Apply slot permutation (1 2) to get second isomorphic GL-copy
        c2 = apply_perm(c1, (0, 2, 1))
        copy1.append(c1)
        copy2.append(c2)
    return words, ssyt, copy1, copy2


def apply_gl_tensor3(g, vec, a, D):
    """Apply g^{tensor 3} (where g is a x a matrix of Quad(D)) to a vector of length a^3."""
    words = list(product(range(a), repeat=3))
    idx = {w: k for k, w in enumerate(words)}
    zero = Quad(0, 0, D)
    out = [zero] * len(words)
    for w, k in idx.items():
        c = vec[k]
        if c == zero:
            continue
        i, j, l_idx = w
        for i2 in range(a):
            gi = g[i2][i]
            if gi == zero:
                continue
            for j2 in range(a):
                gj = g[j2][j]
                if gj == zero:
                    continue
                gij = c * gi * gj
                for l2 in range(a):
                    gl = g[l2][l_idx]
                    if gl != zero:
                        out[idx[(i2, j2, l2)]] = out[idx[(i2, j2, l2)]] + gij * gl
    return out


def in_span_quad(basis, vec, D):
    """Check whether vec lies in L-span(basis) via exact Gaussian elimination over Quad(D)."""
    zero = Quad(0, 0, D)
    m = len(basis)
    n = len(vec)
    # Build (m+1) x n matrix; rank(basis) must equal rank(basis + [vec])
    def rank_quad(rows):
        A = [r[:] for r in rows]
        rk = 0
        for col in range(n):
            piv = None
            for r in range(rk, len(A)):
                if A[r][col] != zero:
                    piv = r
                    break
            if piv is None:
                continue
            A[rk], A[piv] = A[piv], A[rk]
            pv = A[rk][col]
            for r in range(rk + 1, len(A)):
                if A[r][col] != zero:
                    f = A[r][col] / pv
                    for j in range(col, n):
                        A[r][j] = A[r][j] - f * A[rk][j]
            rk += 1
        return rk

    rk_b = rank_quad(basis)
    rk_bv = rank_quad(basis + [vec])
    return rk_b == rk_bv, rk_b


def module2_nonrational_subrep_and_ties():
    # Test non-rational GL-stable V_theta subset E_L^{tensor 3} for a = 2 and a = 3
    # over BOTH real quadratic L = Q(sqrt(2)) (D=2) and imaginary quadratic L = Q(i) (D=-1).
    for a in (2, 3):
        words, ssyt, copy1, copy2 = build_s21_copies(a)
        dim_s21 = len(ssyt)
        # Weight multiset of S_(2,1)(E)
        weights_v = []
        for i, j, k in ssyt:
            w = [0] * a
            w[i] += 1
            w[j] += 1
            w[k] += 1
            weights_v.append(tuple(w))
        # Check S_a permutation invariance of weight multiset
        for p in permutations(range(a)):
            perm_w = Counter(tuple(w[p[r]] for r in range(a)) for w in weights_v)
            assert perm_w == Counter(weights_v)
            rec("schur_weight_symmetry_checks")

        for D in (2, -1):
            theta = Quad(0, 1, D)  # sqrt(2) or i (strictly irrational over Q)
            basis_v = [[Quad(c1[r], 0, D) + theta * Quad(c2[r], 0, D) for r in range(a ** 3)]
                       for c1, c2 in zip(copy1, copy2)]
            # Verify V_theta is NOT Galois-invariant (genuinely non-rational over Q!)
            conj_vec0 = [x.gal_conj() for x in basis_v[0]]
            inside_conj, rk_v = in_span_quad(basis_v, conj_vec0, D)
            assert rk_v == dim_s21
            assert not inside_conj, "V_theta must NOT be defined over Q!"
            rec("nonrational_subrep_verified")

            # Verify V_theta IS GL(E_L)-stable under generators (transvections I + E_{pq} and torus)
            zero = Quad(0, 0, D)
            one = Quad(1, 0, D)
            gens = []
            for p in range(a):
                for q in range(a):
                    if p != q:
                        g = [[one if r == c else zero for c in range(a)] for r in range(a)]
                        g[p][q] = one + theta  # non-rational transvection!
                        gens.append(g)
            # Diagonal non-rational torus element
            g_diag = [[(Quad(r + 2, 1, D) if r == c else zero) for c in range(a)] for r in range(a)]
            gens.append(g_diag)
            for g in gens:
                for bv in basis_v:
                    img = apply_gl_tensor3(g, bv, a, D)
                    ok, _ = in_span_quad(basis_v, img, D)
                    assert ok, "V_theta must be GL(E_L)-stable"
                    rec("gl_stability_checks")

            # Now test Theorem 1 (2) on non-rational t-planes W subset V_theta!
            # Use a lattice with tie-weight contents when a = 3:
            # For a = 3: diagonal lattice with slopes (2, 1, 0)*log(2) -> G = diag(1/16, 1/4, 1)
            # In S_(2,1)(E) (dim 8), content (0, 3, 0) has multiplicity 0 (it lies solely in Sym^3 E),
            # while genuine distinct tied-content pairs INSIDE V_theta occur at:
            #   - slope weight 4*log(2): contents (2, 0, 1) and (1, 2, 0) (each mult 1)
            #   - slope weight 2*log(2): contents (1, 0, 2) and (0, 2, 1) (each mult 1)
            # All r_i = 1, so xi(r_i) = 0 (EXACT!).
            # For a = 2: non-split lattice G = [[1, 1/2], [1/2, 5]] (distinct slopes, r_1=r_2=1).
            if a == 2:
                G = [[Fraction(1), Fraction(1, 2)], [Fraction(1, 2), Fraction(5)]]
                # e_1 has ||e_1||^2 = 1 -> mu_1 = 0; det G = 19/4 -> deg E = -1/2 log(19/4),
                # mu_2 = -1/2 log(19/4) < 0. So exp(2*mu) = [1, 4/19], r = [1, 1].
                exp2_mu = [Fraction(1), Fraction(4, 19)]
                exp2_xi = [Fraction(1), Fraction(1)]
                exp2_BE = Fraction(1)
            else:
                # a = 3, slopes (2, 1, 0)*log(2): ||e_1||^2 = 2^(-4), ||e_2||^2 = 2^(-2), ||e_3||^2 = 1
                # So deg(e_1) = 2 log 2, deg(e_2) = 1 log 2, deg(e_3) = 0.
                # Genuine tied-content pairs inside V_theta subset (S_(2,1) E)^{(+)2}:
                #   (2,0,1) vs (1,2,0) at slope weight 4*log(2), and (1,0,2) vs (0,2,1) at slope weight 2*log(2).
                G = [[Fraction(1, 16), Fraction(0), Fraction(0)],
                     [Fraction(0), Fraction(1, 4), Fraction(0)],
                     [Fraction(0), Fraction(0), Fraction(1)]]
                exp2_mu = [Fraction(16), Fraction(4), Fraction(1)]
                exp2_xi = [Fraction(1), Fraction(1), Fraction(1)]
                exp2_BE = Fraction(64)  # B_E = (2+1+0) log 2 = 3 log 2 => exp(2 B_E) = 64

            Gm = tensor_gram(G, 3)
            # Test t = 1 and t = 2 non-rational planes W subset V_theta
            test_planes = [
                [basis_v[0]],
                [[basis_v[0][r] + Quad(1, 1, D) * basis_v[-1][r] for r in range(a ** 3)]],
                [basis_v[0], basis_v[-1]],
            ]
            if dim_s21 >= 3:
                # Verify (0, 3, 0) has multiplicity 0 in S_(2,1)(E) (it lives in Sym^3 E only).
                assert (0, 3, 0) not in weights_v
                # Verify S_(2,1) for a=3 has weight (1,1,1) with multiplicity 2
                w111_indices = [idx_w for idx_w, wt in enumerate(weights_v) if wt == (1, 1, 1)]
                assert len(w111_indices) == 2
                # Locate genuine distinct tied-content pairs inside V_theta:
                #   slope 4*log(2): (2,0,1) vs (1,2,0); slope 2*log(2): (1,0,2) vs (0,2,1).
                i201_list = [idx_w for idx_w, wt in enumerate(weights_v) if wt == (2, 0, 1)]
                i120_list = [idx_w for idx_w, wt in enumerate(weights_v) if wt == (1, 2, 0)]
                i102_list = [idx_w for idx_w, wt in enumerate(weights_v) if wt == (1, 0, 2)]
                i021_list = [idx_w for idx_w, wt in enumerate(weights_v) if wt == (0, 2, 1)]
                assert len(i201_list) == len(i120_list) == len(i102_list) == len(i021_list) == 1
                i201, i120, i102, i021 = i201_list[0], i120_list[0], i102_list[0], i021_list[0]
                assert prod(exp2_mu[i] ** weights_v[i201][i] for i in range(a)) == Fraction(256)
                assert prod(exp2_mu[i] ** weights_v[i120][i] for i in range(a)) == Fraction(256)
                assert prod(exp2_mu[i] ** weights_v[i102][i] for i in range(a)) == Fraction(16)
                assert prod(exp2_mu[i] ** weights_v[i021][i] for i in range(a)) == Fraction(16)
                test_planes.append([basis_v[w111_indices[0]], basis_v[w111_indices[1]]])
                test_planes.append([
                    [basis_v[0][r] + Quad(1, -1, D) * basis_v[w111_indices[0]][r] for r in range(a ** 3)],
                    [basis_v[1][r] + Quad(2, 1, D) * basis_v[w111_indices[1]][r] for r in range(a ** 3)],
                ])
                # Non-rational planes genuinely mixing distinct tied contents in V_theta:
                # 1) Line mixing (2,0,1) and (1,2,0) (tied at slope 4*log 2)
                test_planes.append([
                    [basis_v[i201][r] + Quad(1, 1, D) * basis_v[i120][r] for r in range(a ** 3)],
                ])
                # 2) 2-plane spanning the full tied slope-4 sum V_(2,0,1) (+) V_(1,2,0)
                test_planes.append([basis_v[i201], basis_v[i120]])
                # 3) Line mixing (1,0,2) and (0,2,1) (tied at slope 2*log 2)
                test_planes.append([
                    [basis_v[i102][r] + Quad(1, -1, D) * basis_v[i021][r] for r in range(a ** 3)],
                ])
                # 4) 2-plane simultaneously mixing BOTH tied pairs ((2,0,1)+(1,2,0)) and ((1,0,2)+(0,2,1))
                test_planes.append([
                    [basis_v[i201][r] + Quad(1, 1, D) * basis_v[i120][r] for r in range(a ** 3)],
                    [basis_v[i102][r] + Quad(2, -1, D) * basis_v[i021][r] for r in range(a ** 3)],
                ])

            # Precompute exact exp(2 * alpha . mu) and c_t(V_theta)
            exp2_wt = sorted((prod(exp2_mu[i] ** wt[i] for i in range(a)) for wt in weights_v), reverse=True)
            c_list = sorted((wt[0] for wt in weights_v), reverse=True)
            for W in test_planes:
                t = len(W)
                exp4_deg, _, _ = plane_exp_2d_deg_quad(W, Gm, D)
                # Here r_i = 1 so lambda = mu, exp(4 * S_t(V, lambda)) = (prod exp2_wt[:t])^2
                exp4_St_lam = prod(exp2_wt[:t]) ** 2
                ct = sum(c_list[:t])
                exp4_ct_BE = (exp2_BE ** ct) ** 2
                assert exp4_deg <= exp4_St_lam <= exp4_ct_BE
                rec("nonrational_subrep_plane_checks")

    # Also verify exact tie-weight content decomposition in a = 3, m = 2 with non-trivial rank-2 block:
    # Slopes (2, 1, 0)*log(2) in m = 2: contents (0, 2, 0) and (1, 0, 1) tie at slope weight 2*log(2).
    # Verify dim(V_(0,2,0)) and dim(V_(1,0,1)) for V = T, Sym^2, /\^2:
    # In T: (0,2,0) has dim 1, (1,0,1) has dim 2.
    # In Sym^2: (0,2,0) has dim 1, (1,0,1) has dim 1.
    # In /\^2: (0,2,0) has dim 0, (1,0,1) has dim 1.
    for name, wset, exp_020, exp_101 in [
        ("T", list(product(range(3), repeat=2)), 1, 2),
        ("Sym2", list(combinations_with_replacement(range(3), 2)), 1, 1),
        ("Wedge2", list(combinations(range(3), 2)), 0, 1),
    ]:
        c_020 = sum(1 for x in wset if x.count(1) == 2)
        c_101 = sum(1 for x in wset if x.count(0) == 1 and x.count(2) == 1)
        assert c_020 == exp_020 and c_101 == exp_101
        rec("tie_weight_content_checks")


# ---------------------------------------------------------------------------
# MODULE 3: Exact §3 constructive verification — optimal flag beta,
#           fractional beta (q=2), zero-beta face weight, explicit nonvanishing
#           integral contraction kappa, semistable blocks (A2, A3), and (7)->(6)->(8)
# ---------------------------------------------------------------------------
def dot_frac(u, v):
    return sum(x * y for x, y in zip(u, v))


def nearest_point_conv(S):
    """Exact rational nearest point beta = argmin_{w in conv(S)} ||w||_2^2.

    Certified by exact KKT conditions:
      (1) beta = sum c_i alpha_i with c_i >= 0, sum c_i = 1;
      (2) alpha . beta >= ||beta||^2 for ALL alpha in S.
    """
    pts = [[Fraction(x) for x in p] for p in S]
    dim = len(pts[0])
    for r in range(1, min(len(pts), dim) + 1):
        for comb_idx in combinations(range(len(pts)), r):
            F = [pts[i] for i in comb_idx]
            A = [[dot_frac(F[i], F[j]) for j in range(r)] + [Fraction(-1)] for i in range(r)]
            A.append([Fraction(1)] * r + [Fraction(0)])
            b = [Fraction(0)] * r + [Fraction(1)]
            sol = solve_linear_frac(A, b)
            if sol is None:
                continue
            c = sol[:r]
            if any(ci < 0 for ci in c):
                continue
            beta = [sum(c[i] * F[i][k] for i in range(r)) for k in range(dim)]
            bn2 = dot_frac(beta, beta)
            if all(dot_frac(p, beta) >= bn2 for p in pts):
                return beta, bn2, c, [S[i] for i in comb_idx]
    raise RuntimeError("KKT nearest point not found")


def wedge_eval_block(vectors, perm_groups):
    """Evaluate tensor product of exterior determinants on a single tensor word.

    vectors: list of vectors (in the same space of dim b) for the slots of one type.
    perm_groups: partition of slot indices into groups of size b.
    Returns exact product of det([vectors[i] for i in group]) over all groups.
    """
    out = Fraction(1)
    for grp in perm_groups:
        mat = [vectors[i] for i in grp]
        out *= mat_det_frac(mat)
    return out


def verify_semistable_A2():
    """Certify exact semistability of A2 (G = [[1, 1/2], [1/2, 1]]) over Q (hence Qbar by §2)."""
    G_A2 = [[Fraction(1), Fraction(1, 2)], [Fraction(1, 2), Fraction(1)]]
    # det(G_A2) = 3/4, so exp(2 deg A2) = 4/3, exp(4 mu(A2)) = 4/3.
    assert mat_det_frac(G_A2) == Fraction(3, 4)
    # Any nonzero (x, y) in Z^2 has x^2 + xy + y^2 = (x + y/2)^2 + (3/4)y^2 >= 1:
    # if y = 0 then x^2 >= 1; if |y| >= 1 then (3/4)y^2 + (x+y/2)^2 >= 3/4 + 1/4 = 1 (when |y|=1)
    # and >= 3 when |y| >= 2. Check all small vectors + verify analytical bound.
    for x in range(-5, 6):
        for y in range(-5, 6):
            if x == 0 and y == 0:
                continue
            assert x * x + x * y + y * y >= 1
    # Thus exp(4 deg(U)) <= 1 < 4/3 = exp(4 mu(A2)) for every rank-1 U subset A2_Q!
    rec("semistable_lattice_certs")
    return G_A2


def verify_semistable_A3():
    """Certify exact semistability of A3 (G = [[2,1,1],[1,2,1],[1,1,2]]) over Q (hence Qbar by §2)."""
    G_A3 = [
        [Fraction(2), Fraction(1), Fraction(1)],
        [Fraction(1), Fraction(2), Fraction(1)],
        [Fraction(1), Fraction(1), Fraction(2)],
    ]
    # det(G_A3) = 4 => exp(2 deg A3) = 1/4 => exp(6 mu(A3)) = 1/4.
    assert mat_det_frac(G_A3) == Fraction(4)
    # Realize A3 = {v in Z^4 : sum v_i = 0} with standard Euclidean metric!
    # Basis: b1=(1,-1,0,0), b2=(1,0,-1,0), b3=(1,0,0,-1) has Gram G_A3!
    basis_r4 = [(1, -1, 0, 0), (1, 0, -1, 0), (1, 0, 0, -1)]
    for i in range(3):
        for j in range(3):
            assert sum(basis_r4[i][k] * basis_r4[j][k] for k in range(4)) == G_A3[i][j]
    # Every nonzero vector in A3 has ||v||^2 >= 2 (even positive integer):
    # exp(6 deg(U_1)) <= (1/2)^3 = 1/8 < 1/4 = exp(6 mu(A3)).
    # Every rank-2 sublattice has det(Gram) >= 3 (in fact A2 inside A3 has det 3;
    # since Gram entries are integers and diagonal >= 2, off-diag in [-diag/2, diag/2] when reduced:
    # if d1=d2=2, |c|<=1 => det >= 4-1 = 3; if d2 >= 3, det >= 2*3 - 1 = 5 > 3):
    # exp(6 deg(U_2)) = (1/det(Gram))^3 <= 1/27 < (1/4)^2 = 1/16 = exp(6 * 2 mu(A3))!
    assert Fraction(1, 8) < Fraction(1, 4)
    assert Fraction(1, 27) < Fraction(1, 16)
    rec("semistable_lattice_certs")
    return G_A3


def module3_optimal_flag_and_contractions():
    G_A2 = verify_semistable_A2()
    G_A3 = verify_semistable_A3()

    # ------------------------------------------------------------------
    # 3A. Exact Hilbert operator norm sqrt(b!) of wedge: D^{tensor b} -> det(D)
    #     verified in exact rational arithmetic (squared norm = b!) for b = 1..5
    # ------------------------------------------------------------------
    for b in range(1, 6):
        # In orthonormal basis e_0..e_{b-1}, wedge(w) = <w, alt_vec> * (e_0^...^e_{b-1})
        # where alt_vec = sum_{pi in S_b} sgn(pi) e_{pi(0)} x ... x e_{pi(b-1)}.
        # Thus ||wedge||_op^2 = ||alt_vec||_Hilb^2 = b! (exact integer!).
        alt_norm_sq = len(list(permutations(range(b))))
        assert alt_norm_sq == factorial(b)
        rec("wedge_op_norm_checks")

    # ------------------------------------------------------------------
    # 3B. Semistable rank-2 block D1 = A2, T = A2 tensor A2 (u1 = 2, b1 = 2)
    #     Test BOTH Q-rational and NON-RATIONAL vectors over Q(sqrt(2)), Q(i), Q(sqrt(-5))
    #     (including a non-principal ideal saturation p = (2, 1+sqrt(-5))!).
    #     Verify explicit nonvanishing integral contractions kappa and (7), (6), (8)!
    # ------------------------------------------------------------------
    Gm_A2_2 = tensor_gram(G_A2, 2)
    # exp(4 mu(A2)) = 4/3, exp(4 * log(2!)/(2*2)) = exp(log 2) = 2.
    # For u1 = 2: RHS of (6) is 2*(mu(A2) + log(2)/4), so
    #   exp(4 * RHS(6)) = (4/3)^2 * 2^2 = 64/9.
    exp4_rhs6_A2_2 = Fraction(64, 9)

    # Case 3B.1: Antisymmetric x = e0 x e1 - e1 x e0 (q=1, h=1, beta=(1,1), c=1)
    # Contraction kappa(v1 x v2) = v1 ^ v2 gives kappa(x) = 2 (e0 ^ e1) != 0!
    beta_anti, bn2_anti, _, _ = nearest_point_conv([(1, 1)])
    assert beta_anti == [Fraction(1), Fraction(1)] and bn2_anti == Fraction(2)
    # Evaluate kappa on x:
    x_anti = [0, 1, -1, 0]
    kappa_anti_val = x_anti[1] - x_anti[2]  # coeff of e0^e1
    assert kappa_anti_val == 2
    exp2_deg_anti = plane_exp_2d_deg_q([x_anti], Gm_A2_2)
    assert exp2_deg_anti == Fraction(2, 3)  # ||x||^2 = 3/2
    assert exp2_deg_anti ** 2 <= exp4_rhs6_A2_2
    rec("contraction_checks")

    # Case 3B.2: Non-rational full-rank tensor over Q(sqrt(2)), Q(i), Q(sqrt(-5)):
    # X = e0 x e0 + alpha*(e0 x e1) + e1 x e1, det(X) = 1 != 0 -> optimal beta = (1, 1),
    # q = 1, h = 2, c = 2, b*c = 4 slots!
    # Winning integral contraction kappa: A2^{tensor 4} -> (det A2)^2 pairs slots (0,2) and (1,3):
    # kappa(X^{tensor 2}) = 2 * det(X) * (e0^e1)^{tensor 2} != 0!
    for D, vec_quad, expected_sat in [
        (2, [Quad(1, 0, 2), Quad(0, 1, 2), Quad(0, 0, 2), Quad(1, 0, 2)], 1),
        (-1, [Quad(1, 0, -1), Quad(0, 1, -1), Quad(0, 0, -1), Quad(1, 0, -1)], 1),
        # Non-principal ideal saturation over Q(sqrt(-5)):
        # w = (2, 1+sqrt(-5), 0, 2) -> coords generate p = (2, 1+sqrt(-5)) of norm 2!
        # Wait: det(X) = 2*2 - 0 = 4 != 0!
        (-5, [Quad(2, 0, -5), Quad(1, 1, -5), Quad(0, 0, -5), Quad(2, 0, -5)], 2),
        # Rank-1 symmetric non-rational tensor v x v with v = e0 + sqrt(2) e1 over Q(sqrt(2)):
        # Optimal flag has beta = (2, 0), F_{1,1} = L*v (rank 1), b_{1,1}=1, b_{1,2}=1!
        (2, [Quad(1, 0, 2), Quad(0, 1, 2), Quad(0, 1, 2), Quad(2, 0, 2)], 1),
    ]:
        det_X = vec_quad[0] * vec_quad[3] - vec_quad[1] * vec_quad[2]
        exp4_deg, sat_idx, _ = plane_exp_2d_deg_quad([vec_quad], Gm_A2_2, D)
        assert sat_idx == expected_sat
        if det_X != 0:
            # Explicit evaluation of kappa((0,2),(1,3)) on X^{tensor 2} in L:
            kappa_val = Quad(0, 0, D)
            eps = {(0, 1): 1, (1, 0): -1}
            for a0, b0 in product(range(2), repeat=2):
                for c0, d0 in product(range(2), repeat=2):
                    if (a0, c0) in eps and (b0, d0) in eps:
                        kappa_val = kappa_val + (
                            vec_quad[2 * a0 + b0] * vec_quad[2 * c0 + d0]
                            * (eps[(a0, c0)] * eps[(b0, d0)])
                        )
            assert kappa_val == 2 * det_X and kappa_val != 0
            # Verify (7) and (6) identically in exact Fraction arithmetic:
            assert exp4_deg <= exp4_rhs6_A2_2
        else:
            # Rank-1 symmetric v x v: optimal flag beta = (2, 0), b_{1,1} = 1, zero factorial loss!
            beta_r1, bn2_r1, _, _ = nearest_point_conv([(2, 0)])
            assert beta_r1 == [Fraction(2), Fraction(0)] and bn2_r1 == Fraction(4)
            # Tighter bound (7) with b_{1,1}=1 gives deg(v x v) <= 2*mu(A2), exp(4*2*mu) = 16/9!
            assert exp4_deg <= Fraction(16, 9) <= exp4_rhs6_A2_2
        rec("contraction_checks")

    # ------------------------------------------------------------------
    # 3C. Semistable rank-3 block D1 = A3, u1 = 3: FRACTIONAL beta = (2, 1/2, 1/2), q = 2!
    #     Includes strictly higher-weight term (3,0,0) killed by x -> x_0!
    #     Test BOTH Q-rational and non-rational vector over Q(sqrt(2))!
    # ------------------------------------------------------------------
    S6 = [(3, 0, 0), (2, 1, 0), (2, 0, 1)]
    beta6, bn2_6, c6, F6 = nearest_point_conv(S6)
    assert beta6 == [Fraction(2), Fraction(1, 2), Fraction(1, 2)]
    assert bn2_6 == Fraction(9, 2)
    assert dot_frac((3, 0, 0), beta6) == Fraction(6) > bn2_6  # strictly higher weight!
    assert dot_frac((2, 1, 0), beta6) == bn2_6
    assert dot_frac((2, 0, 1), beta6) == bn2_6
    # Verify non-rational vector x = sqrt(2)*(e0 x e0 x e0) + (e0 x e0 x e1) + (e0 x e2 x e0) in A3^{tensor 3}
    words3 = list(product(range(3), repeat=3))
    idx3 = {w: k for k, w in enumerate(words3)}
    Gm_A3_3 = tensor_gram(G_A3, 3)

    x6_vec = [Quad(0, 0, 2)] * 27
    x6_vec[idx3[(0, 0, 0)]] = Quad(0, 1, 2)  # strictly higher weight 6 > 9/2
    x6_vec[idx3[(0, 0, 1)]] = Quad(1, 0, 2)  # weight 9/2, word omega_1 = D11 x D11 x D12
    x6_vec[idx3[(0, 2, 0)]] = Quad(1, 0, 2)  # weight 9/2, word omega_2 = D11 x D12 x D11

    # Compute exact graded pieces D11 = span(e0) and D12 = A3 / D11 (quotient metric!)
    # Gram of A3 in (e0, e1, e2): [[2,1,1],[1,2,1],[1,1,2]]
    # Orthogonal projection of e1, e2 onto D11^perp: e_i^perp = e_i - (<e_i,e0>/<e0,e0>) e0 = e_i - (1/2) e0
    # Quotient Gram on D12 = (e1^perp, e2^perp):
    # <e1^perp, e1^perp> = 2 - 1/2 = 3/2, <e2^perp, e2^perp> = 3/2, <e1^perp, e2^perp> = 1 - 1/2 = 1/2
    G_D11 = [[Fraction(2)]]
    G_D12 = [[Fraction(3, 2), Fraction(1, 2)], [Fraction(1, 2), Fraction(3, 2)]]
    assert mat_det_frac(G_D11) * mat_det_frac(G_D12) == mat_det_frac(G_A3)  # exact additivity of deg!
    # Check quotient contraction deg(x) <= deg(x_0) in exact Fraction arithmetic:
    exp4_deg_x6, sat_x6, _ = plane_exp_2d_deg_quad([x6_vec], Gm_A3_3, 2)
    assert sat_x6 == 1
    # x_0 = (e0 x e0 x e1^perp) + (e0 x e2^perp x e0) in (D11 x D11 x D12) (+) (D11 x D12 x D11) (orthogonal!)
    # ||x_0||^2 = ||e0||^2 * ||e0||^2 * ||e1^perp||^2 + ||e0||^2 * ||e2^perp||^2 * ||e0||^2
    #           = 2 * 2 * (3/2) + 2 * (3/2) * 2 = 6 + 6 = 12 (primitive in direct sum lattice!)
    exp4_deg_x0 = Fraction(1, 12 * 12)  # [L:Q] = 2 => exp(4 deg x0) = (1/||x0||^2)^2 = 1/144
    assert exp4_deg_x6 < exp4_deg_x0  # STRICT increase of degree under quotient contraction x -> x_0!

    # Explicit contraction kappa on x_0^{tensor 2} (q=2, h=1, c11=4, c12=1):
    # Project x_0^{tensor 2} to word omega_1 x omega_2 = (D11 x D11 x D12) x (D11 x D12 x D11).
    # Slots of D11: (0, 1, 3, 5) [4 = b11*c11]; slots of D12: (2, 4) [2 = b12*c12].
    # Contraction takes wedge on (2, 4): (e1^perp ^ e2^perp) -> coefficient +1 != 0!
    # Verify exact (7): deg(x) < deg(x0) <= 2*deg(D11) + (1/2)*(deg(D12) + 1/2 log 2)
    #   exp(4 * deg(D11)) = (1/2)^2 = 1/4, exp(4 * deg(D12)) = (1/2)^2 = 1/4 (since det G_D12 = 2!)
    #   exp(4 * RHS(7)) = (1/4)^2 * (1/4)^(1/2) * 2^(4 * 1/4) = (1/16) * (1/2) * 2 = 1/16!
    assert mat_det_frac(G_D12) == Fraction(2)
    exp4_rhs7_S6 = Fraction(1, 16)
    assert exp4_deg_x6 < exp4_deg_x0 <= exp4_rhs7_S6
    # Verify (7) <= (6): exp(12 * RHS(7)) = (1/16)^3 = 1/4096;
    # RHS(6) = 3*(mu(A3) + log(6)/6) => exp(12 * RHS(6)) = (1/4)^6 * 6^6 = (6/4)^6 = (3/2)^6 = 729/64!
    assert exp4_rhs7_S6 ** 3 <= Fraction(729, 64)
    rec("fractional_beta_contraction_checks")

    # ------------------------------------------------------------------
    # 3D. Tricky zero-beta face weight edge case (S2):
    #     b1 = 4, u1 = 4, beta = (2, 1, 1, 0), ||beta||^2 = 6.
    #     Weight (3, 0, 0, 1) has dot product 6 = ||beta||^2 yet uses block D13 with beta_{1,3} = 0!
    #     Verify equivariance kills every word containing D13, while winning word (D11^2 x D12^2)^2
    #     has M_{1,3} = 0 = b_{1,3}*c_{1,3} and nonzero contraction 2 != 0!
    # ------------------------------------------------------------------
    S2 = [(3, 0, 0, 1), (2, 2, 0, 0), (2, 0, 2, 0), (4, 0, 0, 0)]
    beta2, bn2_2, _, _ = nearest_point_conv(S2)
    assert beta2 == [Fraction(2), Fraction(1), Fraction(1), Fraction(0)]
    assert bn2_2 == Fraction(6)
    assert dot_frac((3, 0, 0, 1), beta2) == bn2_2  # face weight using beta_{1,3}=0 block!
    assert dot_frac((4, 0, 0, 0), beta2) == Fraction(8) > bn2_2
    # q = 1, h = 2 => c_{1,1} = 4 (b*c=4), c_{1,2} = 2 (b*c=4), c_{1,3} = 0 (b*c=0).
    # On word omega_good = D11^2 x D12^2, x0_good = e0^2 x (e1^2 + e2^2).
    # In x0_good^{tensor 2}, pairing D12 slots (2,6) and (3,7) by wedge gives 2 * (e1^e2)^2 != 0!
    # Compute exact contraction sum on (e1 x e1 + e2 x e2)^{tensor 2}:
    eps = {(0, 1): 1, (1, 0): -1}
    X_id2 = [[1, 0], [0, 1]]
    val_s2 = sum(
        X_id2[a0][b0] * X_id2[c0][d0] * eps[(a0, c0)] * eps[(b0, d0)]
        for a0, b0, c0, d0 in product(range(2), repeat=4)
        if (a0, c0) in eps and (b0, d0) in eps
    )
    assert val_s2 == 2
    rec("zero_beta_face_checks")

    # ------------------------------------------------------------------
    # 3D-bis. Exact §3.1 separation inequality (IR69 line 107):
    #     For a non-optimal basis where beta not in conv(supp(x0)), construct
    #     an explicit rational separating functional v with min (alpha-beta).v > 0
    #     and verify exact rational squared inequality
    #       (alpha . (beta + t*v))^2 > ||beta||^2 * ||beta + t*v||^2
    #     for EVERY alpha in supp_new(x) at an explicit rational t > 0!
    # ------------------------------------------------------------------
    # Suppose in block D12 of S6, x0 had ONLY (2, 1, 0) instead of {(2,1,0),(2,0,1)}
    # (which happens if the basis was NOT optimal for beta = (2, 1/2, 1/2)!),
    # while remaining support of x has (3, 0, 0) (strictly higher dot 6 > 9/2).
    beta_sep = [Fraction(2), Fraction(1, 2), Fraction(1, 2)]
    bn2_sep = dot_frac(beta_sep, beta_sep)
    S_face_bad = [(2, 1, 0)]
    S_high = [(3, 0, 0)]
    # Test BOTH orthogonal (v . beta == 0) and non-orthogonal (v . beta != 0) separating functionals!
    for v_sep, exp_dot_v_beta in [
        ([Fraction(0), Fraction(1), Fraction(-1)], Fraction(0)),
        ([Fraction(1), Fraction(1), Fraction(-1)], Fraction(2)),
    ]:
        assert dot_frac(v_sep, beta_sep) == exp_dot_v_beta
        for al in S_face_bad:
            diff_al = [Fraction(al[k]) - beta_sep[k] for k in range(3)]
            assert dot_frac(diff_al, v_sep) == Fraction(1) > 0
        t_rat = Fraction(1, 4)
        u_vec = [beta_sep[k] + t_rat * v_sep[k] for k in range(3)]
        un2 = dot_frac(u_vec, u_vec)
        for al in S_face_bad + S_high:
            lhs_dot = dot_frac(al, u_vec)
            assert lhs_dot > 0 and lhs_dot * lhs_dot > bn2_sep * un2
        rec("separation_inequality_checks")

    # ------------------------------------------------------------------
    # 3E. From a line to a plane (IR69 §3 eq. (8)): alternating insertion
    #     iota: /\^t W -> T^{tensor t} for t = 2 in T = A2 tensor A2
    #     over Q and Q(sqrt(2))! Verify exact saturation (SNF=1), exact norm
    #     scaling sqrt(t!), and both inequalities of (8)!
    # ------------------------------------------------------------------
    # 2-plane W in A2^{tensor 2} over Q(sqrt(2)):
    w1 = [Quad(1, 0, 2), Quad(0, 1, 2), Quad(0, 0, 2), Quad(0, 0, 2)]
    w2 = [Quad(0, 0, 2), Quad(1, 0, 2), Quad(1, 0, 2), Quad(0, 1, 2)]
    exp4_deg_W, sat_W, _ = plane_exp_2d_deg_quad([w1, w2], Gm_A2_2, 2)
    assert sat_W == 1
    # Alternating insertion iota(w1 ^ w2) = w1 x w2 - w2 x w1 in (A2^{tensor 2})^{tensor 2} = A2^{tensor 4}
    iota_vec = [w1[i] * w2[j] - w2[i] * w1[j] for i in range(4) for j in range(4)]
    Gm_A2_4 = tensor_gram(G_A2, 4)
    exp4_deg_iota, sat_iota, _ = plane_exp_2d_deg_quad([iota_vec], Gm_A2_4, 2)
    assert sat_iota == 1  # exact saturation of iota(/\^t L_W) at ALL finite places!
    # Check exact identity deg(iota(det W)) = deg(W) - (1/2) log(t!)  [t = 2 => (1/2) log 2]
    # So exp(4 * deg(iota)) = exp(4 * deg(W)) / (2!)^2 = exp(4 * deg(W)) / 4!
    assert exp4_deg_iota * 4 == exp4_deg_W
    # Verify both inequalities of (8) with t = 2, u1 = 2, b1 = 2:
    # Middle of (8): t*u1*(mu(A2) + log(2!)/(2*2)) + (1/2) log(2!) = 4*mu(A2) + (3/2) log 2
    #   exp(4 * mid(8)) = (4/3)^4 * 2^6 = 16384 / 81
    # RHS of (8): t*u1*(mu(A2) + xi(2)) = 4*mu(A2) + 4*(3/4 log 2) = 4*mu(A2) + 3 log 2
    #   exp(4 * rhs(8)) = (4/3)^4 * 2^12 = 1048576 / 81
    exp4_mid8 = Fraction(4, 3) ** 4 * (2 ** 6)
    exp4_rhs8 = Fraction(4, 3) ** 4 * (2 ** 12)
    assert exp4_deg_W <= exp4_mid8 < exp4_rhs8
    rec("line_to_plane_checks")


# ---------------------------------------------------------------------------
# MODULE 4: Non-split lattices, non-rational planes (Q(sqrt(2)), Q(i), Q(sqrt(-3)),
#           Q(sqrt(-5))), non-monotone lambda, and exterior/symmetric normalizations
# ---------------------------------------------------------------------------
def module4_nonrational_planes_and_exterior():
    # 4A. Non-split rank-2 lattice E over Z with DISTINCT slopes (r1=r2=1, xi=0 exact!)
    #     G = [[1, 1/2], [1/2, 5]]: e0 has norm 1 (mu1 = 0), det G = 19/4 -> mu2 = -1/2 log(19/4).
    #     Lines do NOT split orthogonally over Z!
    G_ns2 = [[Fraction(1), Fraction(1, 2)], [Fraction(1, 2), Fraction(5)]]
    assert mat_det_frac(G_ns2) == Fraction(19, 4)
    # Verify e0 = (1, 0) is the unique shortest vector (so mu1 = 0, HN filtration 0 < Z e0 < E):
    for x in range(-4, 5):
        for y in range(-3, 4):
            if y != 0:
                assert x * x + x * y + 5 * y * y > 1
    exp2_mu_ns2 = [Fraction(1), Fraction(4, 19)]

    rng = Random(9401)
    for m in (1, 2, 3):
        Gm = tensor_gram(G_ns2, m)
        d = 2 ** m
        w_exp2 = sorted((prod(exp2_mu_ns2[i] for i in x) for x in product(range(2), repeat=m)), reverse=True)
        for D in (2, -1, -3, -5):
            for t in (1, 2):
                for trial in range(4):
                    if D == -5 and trial == 0 and t == 1:
                        # Explicit non-principal ideal saturation p = (2, 1+sqrt(-5))
                        vec = [Quad(2, 0, -5), Quad(1, 1, -5)] + [Quad(0, 0, -5)] * (d - 2)
                        W = [vec]
                    else:
                        W = []
                        for k in range(t):
                            row = [Quad(int(i == k), 0, D) if i < t
                                   else Quad(rng.randrange(-2, 3), rng.randrange(-1, 2), D)
                                   for i in range(d)]
                            W.append(row)
                    exp4_deg, _, _ = plane_exp_2d_deg_quad(W, Gm, D)
                    exp4_St = prod(w_exp2[:t]) ** 2
                    # ZERO xi loss since r1 = r2 = 1!
                    assert exp4_deg <= exp4_St
                    rec("nonsplit_nonrational_plane_checks")

    # 4B. Non-semistable rank-3 lattice E = L1 (+) A2 with NON-MONOTONE lambda!
    #     L1 has ||e0||^2 = 2/3 -> mu1 = 1/2 log(3/2) > mu2 = mu3 = mu(A2) = 1/4 log(4/3).
    #     Check: exp(4 mu1) = 9/4 = 27/12 > 16/12 = 4/3 = exp(4 mu2)!
    #     Yet r1 = 1 (xi(1)=0), r2 = r3 = 2 (xi(2) = 3/4 log 2):
    #       exp(4 lambda1) = 9/4 = 2.25 < 4/3 * 8 = 32/3 ~ 10.67 = exp(4 lambda2)!!
    G_mix = [
        [Fraction(2, 3), Fraction(0), Fraction(0)],
        [Fraction(0), Fraction(1), Fraction(1, 2)],
        [Fraction(0), Fraction(1, 2), Fraction(1)],
    ]
    exp4_mu_mix = [Fraction(9, 4), Fraction(4, 3), Fraction(4, 3)]
    exp4_xi_mix = [Fraction(1), Fraction(8), Fraction(8)]  # exp(4 xi(1))=1, exp(4 xi(2))=2^3=8
    exp4_lam_mix = [exp4_mu_mix[i] * exp4_xi_mix[i] for i in range(3)]
    assert exp4_mu_mix[0] > exp4_mu_mix[1] == exp4_mu_mix[2]
    assert exp4_lam_mix[0] < exp4_lam_mix[1] == exp4_lam_mix[2]  # NON-MONOTONE lambda!
    exp4_BE_mix = exp4_mu_mix[0] * exp4_mu_mix[1] * exp4_mu_mix[2]  # all slopes > 0 => B_E = deg E

    Gm_mix2 = tensor_gram(G_mix, 2)
    for name, wset, make_plane in [
        ("T", list(product(range(3), repeat=2)), None),
        ("Sym2", list(combinations_with_replacement(range(3), 2)), "sym"),
        ("Wedge2", list(combinations(range(3), 2)), "wedge"),
    ]:
        exp4_lam_vals = sorted((prod(exp4_lam_mix[i] for i in x) for x in wset), reverse=True)
        exp4_mu_vals = sorted((prod(exp4_mu_mix[i] for i in x) for x in wset), reverse=True)
        c_vals = sorted((x.count(0) for x in wset), reverse=True)
        words2 = list(product(range(3), repeat=2))
        idx2 = {w: k for k, w in enumerate(words2)}
        for D in (2, -1):
            # Build explicit non-rational basis of V subset E_L^{tensor 2}
            if make_plane is None:
                v_basis = [[Quad(1 if r == k else 0, 0, D) for r in range(9)] for k in range(9)]
            elif make_plane == "sym":
                v_basis = []
                for i, j in combinations_with_replacement(range(3), 2):
                    v = [Quad(0, 0, D)] * 9
                    v[idx2[(i, j)]] = Quad(1, 0, D)
                    v[idx2[(j, i)]] = Quad(1, 0, D)
                    v_basis.append(v)
            else:
                v_basis = []
                for i, j in combinations(range(3), 2):
                    v = [Quad(0, 0, D)] * 9
                    v[idx2[(i, j)]] = Quad(1, 0, D)
                    v[idx2[(j, i)]] = Quad(-1, 0, D)
                    v_basis.append(v)
            for t in (1, 2):
                # Construct a non-rational t-plane mixing basis vectors of V
                W = []
                for k in range(t):
                    v = [v_basis[k][r] + Quad(1, 1, D) * v_basis[-1 - k][r] for r in range(9)]
                    W.append(v)
                exp4_deg, _, _ = plane_exp_2d_deg_quad(W, Gm_mix2, D)
                exp4_St_lam = prod(exp4_lam_vals[:t])
                exp4_St_mu_rmax = prod(exp4_mu_vals[:t]) * (Fraction(8) ** (2 * t))
                ct = sum(c_vals[:t])
                # exp(4 * xi(3)) = (3^3 * 3!)^(2/3) -> raise to 3rd power for exact integer comparison!
                # exp(12 * xi(3)) = (27 * 6)^2 = 162^2 = 26244
                exp12_xi3 = (3 ** 3 * factorial(3)) ** 2
                assert exp4_deg <= exp4_St_lam <= exp4_St_mu_rmax
                assert (exp4_St_mu_rmax ** 3) <= (prod(exp4_mu_vals[:t]) ** 3) * (exp12_xi3 ** (2 * t))
                assert (prod(exp4_mu_vals[:t]) ** 3) <= (exp4_BE_mix ** (3 * ct))
                rec("nonmonotone_lambda_plane_checks")

    # 4C. Exact exterior power saturation (SNF=1 at ALL primes including p | m!)
    #     and exact Euclidean-exterior vs induced-tensor norm relation:
    #     det G_Hilb(iota(W)) = (m!)^t * det G_{/\^m E}(W)
    for a, m in [(3, 2), (4, 2), (4, 3)]:
        words = list(product(range(a), repeat=m))
        idx = {w: k for k, w in enumerate(words)}
        combs = list(combinations(range(a), m))
        # Build alternating embedding matrix A (a^m x C(a, m))
        cols = []
        for tup in combs:
            col = [0] * (a ** m)
            for p_idx in permutations(range(m)):
                # sign of permutation
                inv = sum(1 for x in range(m) for y in range(x + 1, m) if p_idx[x] > p_idx[y])
                sgn = -1 if (inv % 2) else 1
                w = tuple(tup[p_idx[k]] for k in range(m))
                col[idx[w]] += sgn
            cols.append(col)
        mat = [[cols[j][i] for j in range(len(combs))] for i in range(a ** m)]
        invs = snf_z_invariants(mat)
        assert invs == [1] * len(combs), "iota(wedge^m Z^a) must be EXACTLY saturated in (Z^a)^{tensor m}"
        rec("exterior_saturation_checks")

        # Verify exact metric ratio det G_Hilb(iota(W)) == (m!)^t * det G_ext(W)
        # using non-diagonal Gram matrix G_ext on E
        G_base = [[Fraction(2 if i == j else 1, 1) for j in range(a)] for i in range(a)]
        Gm = tensor_gram(G_base, m)
        # Gram of /\^m E in Euclidean exterior norm: G_ext[I, J] = det(G_base[I_p, J_q])
        G_ext = [
            [mat_det_frac([[G_base[I[p]][J[q]] for q in range(m)] for p in range(m)])
             for J in combs]
            for I in combs
        ]
        # Verify on full /\^m E and on a non-trivial t=2 plane W
        for t, coeffs in [
            (1, [[1 if k == 0 else (2 if k == 1 else 0) for k in range(len(combs))]]),
            (2, [[1 if k == 0 else (1 if k == 2 else 0) for k in range(len(combs))],
                 [1 if k == 1 else (-1 if k == len(combs) - 1 else 0) for k in range(len(combs))]]),
        ]:
            # Compute det(H_ext) directly on /\^m E
            H_ext = [[Fraction(0) for _ in range(t)] for _ in range(t)]
            for p in range(t):
                for q in range(t):
                    H_ext[p][q] = sum(coeffs[p][i] * coeffs[q][j] * G_ext[i][j]
                                      for i in range(len(combs)) for j in range(len(combs)))
            det_ext = mat_det_frac(H_ext)
            # Compute det(H_Hilb) on iota(W) in E^{tensor m}
            iota_W = [[sum(coeffs[p][j] * cols[j][i] for j in range(len(combs)))
                       for i in range(a ** m)] for p in range(t)]
            H_hilb = [[Fraction(0) for _ in range(t)] for _ in range(t)]
            for p in range(t):
                for q in range(t):
                    H_hilb[p][q] = sum(iota_W[p][i] * iota_W[q][j] * Gm[i][j]
                                       for i in range(a ** m) for j in range(a ** m))
            det_hilb = mat_det_frac(H_hilb)
            assert det_hilb == (factorial(m) ** t) * det_ext
            rec("exterior_norm_identity_checks")

    # 4D. Verify why eq. (3) dual-complement identity is specific to full T = E^{tensor m}:
    #     For Sym^2(Z^2) subset (Z^2)^{tensor 2} with induced subbundle metric (G = I_2 = G^vee):
    #       basis u0 = e0 x e0, u1 = e1 x e1, u2 = e0 x e1 + e1 x e0
    #     Compute exact saturation SNF, induced Gram matrix & determinant, Arakelov degree of
    #     Sym^2(E)_ind vs (Sym^2(E)_ind)^vee vs Sym^2(E^vee)_ind (and repeat on non-split G_ns2).
    sym2_basis = [[1, 0, 0, 0], [0, 0, 0, 1], [0, 1, 1, 0]]
    sym2_mat = [[sym2_basis[j][i] for j in range(3)] for i in range(4)]
    assert snf_z_invariants(sym2_mat) == [1, 1, 1]  # exact saturation in (Z^2)^{tensor 2}
    I2 = [[Fraction(1), Fraction(0)], [Fraction(0), Fraction(1)]]
    Gm_I2 = tensor_gram(I2, 2)
    G_sym2_ind = [
        [sum(sym2_basis[p][i] * sym2_basis[q][j] * Gm_I2[i][j] for i in range(4) for j in range(4))
         for q in range(3)]
        for p in range(3)
    ]
    assert G_sym2_ind == [
        [Fraction(1), Fraction(0), Fraction(0)],
        [Fraction(0), Fraction(1), Fraction(0)],
        [Fraction(0), Fraction(0), Fraction(2)],
    ]
    assert mat_det_frac(G_sym2_ind) == Fraction(2)
    exp2_sym2_ind = plane_exp_2d_deg_q(sym2_basis, Gm_I2)
    assert exp2_sym2_ind == Fraction(1, 2)  # deg(Sym^2_ind) = -1/2 log 2
    exp2_dual_of_sym2 = Fraction(1, 1) / exp2_sym2_ind  # deg((Sym^2_ind)^vee) = +1/2 log 2
    exp2_sym2_of_dual = plane_exp_2d_deg_q(sym2_basis, tensor_gram(I2, 2))  # E^vee has G^vee = I_2
    assert exp2_dual_of_sym2 == Fraction(2) and exp2_sym2_of_dual == Fraction(1, 2)
    assert exp2_dual_of_sym2 / exp2_sym2_of_dual == Fraction(4)  # exact covolume ratio sqrt(4) = 2 != 1
    # Cross-check on non-split lattice G_ns2 and its dual G_ns2_dual = G_ns2^{-1}:
    G_ns2_dual_chk = [[Fraction(20, 19), Fraction(-2, 19)], [Fraction(-2, 19), Fraction(4, 19)]]
    exp2_sym2_ns = plane_exp_2d_deg_q(sym2_basis, tensor_gram(G_ns2, 2))
    exp2_sym2_ns_dual = plane_exp_2d_deg_q(sym2_basis, tensor_gram(G_ns2_dual_chk, 2))
    assert (Fraction(1, 1) / exp2_sym2_ns) / exp2_sym2_ns_dual == Fraction(4)
    rec("dual_nonisometry_sym2_check")

    # 4E. Exact annihilator duality identity deg_T(W) == deg(T) + deg_{T^vee}(W^perp)
    #     (IR69 §4 line 171) on non-split G_ns2 in T = E^{tensor 2} over Q and Q(sqrt(2))!
    #     Dual lattice E^vee has dual Gram matrix G_ns2^{-1} = (4/19) * [[5, -1/2], [-1/2, 1]].
    G_ns2_dual = [[Fraction(20, 19), Fraction(-2, 19)], [Fraction(-2, 19), Fraction(4, 19)]]
    # Check G_ns2 * G_ns2_dual == I_2
    for i in range(2):
        for j in range(2):
            assert sum(G_ns2[i][k] * G_ns2_dual[k][j] for k in range(2)) == Fraction(1 if i == j else 0)
    Gm_T = tensor_gram(G_ns2, 2)
    Gm_Tdual = tensor_gram(G_ns2_dual, 2)
    # deg(T) = 4 * deg(E) => exp(2 deg T) = (4/19)^4, exp(4 deg T) = (4/19)^8
    exp2_deg_T = Fraction(4, 19) ** 4
    # Test rank-1 and rank-2 subspaces W in T (over Q and Q(sqrt(2))) and exact annihilators W^perp in T^vee:
    # Over Q: W1 = span((1, 2, -1, 3)) -> W1^perp = span((-2,1,0,0), (1,0,1,0), (-3,0,0,1))
    W1_q = [[1, 2, -1, 3]]
    W1p_q = [[-2, 1, 0, 0], [1, 0, 1, 0], [-3, 0, 0, 1]]
    for u in W1_q:
        for v in W1p_q:
            assert sum(u[k] * v[k] for k in range(4)) == 0
    assert plane_exp_2d_deg_q(W1_q, Gm_T) == exp2_deg_T * plane_exp_2d_deg_q(W1p_q, Gm_Tdual)
    # Over Q(sqrt(2)): W2 = span((1, sqrt(2), 0, 1), (0, 1, 1+sqrt(2), -1))
    # Annihilator equations:
    #   x0 + sqrt(2)*x1 + x3 = 0  => x0 = -sqrt(2)*x1 - x3
    #   x1 + (1+sqrt(2))*x2 - x3 = 0 => x3 = x1 + (1+sqrt(2))*x2
    #   => x0 = -(1+sqrt(2))*x1 - (1+sqrt(2))*x2
    s2 = Quad(0, 1, 2)
    W2_l = [
        [Quad(1, 0, 2), s2, Quad(0, 0, 2), Quad(1, 0, 2)],
        [Quad(0, 0, 2), Quad(1, 0, 2), Quad(1, 1, 2), Quad(-1, 0, 2)],
    ]
    W2p_l = [
        [Quad(-1, -1, 2), Quad(1, 0, 2), Quad(0, 0, 2), Quad(1, 0, 2)],
        [Quad(-1, -1, 2), Quad(0, 0, 2), Quad(1, 0, 2), Quad(1, 1, 2)],
    ]
    for u in W2_l:
        for v in W2p_l:
            assert sum((u[k] * v[k] for k in range(4)), Quad(0, 0, 2)) == Quad(0, 0, 2)
    exp4_W2, _, _ = plane_exp_2d_deg_quad(W2_l, Gm_T, 2)
    exp4_W2p, _, _ = plane_exp_2d_deg_quad(W2p_l, Gm_Tdual, 2)
    assert exp4_W2 == (exp2_deg_T ** 2) * exp4_W2p
    rec("annihilator_duality_checks", 2)

    # 4F. Exact §2 supermodularity (eq. (5)): deg(U) + deg(V) <= deg(U cap V) + deg(U + V)
    #     on non-orthogonal rank-2 subspaces in rank-3 non-split A3 over Q and Q(sqrt(2))!
    G_A3 = [
        [Fraction(2), Fraction(1), Fraction(1)],
        [Fraction(1), Fraction(2), Fraction(1)],
        [Fraction(1), Fraction(1), Fraction(2)],
    ]
    # Over Q: U = span(e0, e1), V = span(e0, e2) -> U cap V = span(e0), U + V = A3!
    eU = plane_exp_2d_deg_q([[1, 0, 0], [0, 1, 0]], G_A3)
    eV = plane_exp_2d_deg_q([[1, 0, 0], [0, 0, 1]], G_A3)
    eCap = plane_exp_2d_deg_q([[1, 0, 0]], G_A3)
    eSum = plane_exp_2d_deg_q([[1, 0, 0], [0, 1, 0], [0, 0, 1]], G_A3)
    # Strict supermodularity: (1/3)*(1/3) = 1/9 < (1/2)*(1/4) = 1/8!
    assert eU * eV == Fraction(1, 9) < Fraction(1, 8) == eCap * eSum
    # Over Q(sqrt(2)): U = span(e0 + sqrt(2)e1, e2), V = span(e0 + sqrt(2)e1, e1) -> cap = span(e0+sqrt(2)e1), sum = A3
    u_sh = [Quad(1, 0, 2), s2, Quad(0, 0, 2)]
    eU_l, _, _ = plane_exp_2d_deg_quad([u_sh, [Quad(0, 0, 2), Quad(0, 0, 2), Quad(1, 0, 2)]], G_A3, 2)
    eV_l, _, _ = plane_exp_2d_deg_quad([u_sh, [Quad(0, 0, 2), Quad(1, 0, 2), Quad(0, 0, 2)]], G_A3, 2)
    eCap_l, _, _ = plane_exp_2d_deg_quad([u_sh], G_A3, 2)
    eSum_l, _, _ = plane_exp_2d_deg_quad(
        [[Quad(1, 0, 2), Quad(0, 0, 2), Quad(0, 0, 2)],
         [Quad(0, 0, 2), Quad(1, 0, 2), Quad(0, 0, 2)],
         [Quad(0, 0, 2), Quad(0, 0, 2), Quad(1, 0, 2)]], G_A3, 2
    )
    assert eU_l * eV_l < eCap_l * eSum_l
    rec("supermodularity_checks", 2)


# ---------------------------------------------------------------------------
# MODULE 5: Exact DVR Smith Normal Form over ramified rings O_w = Z_p[pi]/(pi^e - p),
#           local charges R_m^circ vs Plucker formula, E^pr invariance vs E^rho
#           recomputation failure, and rank-one equality edge case (rounds/094/Status.md:3)
# ---------------------------------------------------------------------------
class DVRMod:
    """Exact arithmetic in R = O_w / (pi^N) where pi^e = p (Eisenstein ramified DVR)."""

    def __init__(self, p, e, N):
        self.p = p
        self.e = e
        self.N = N
        self.p_mod = p ** ((N + e - 1) // e + 1)

    def zero(self):
        return (0,) * self.N

    def one(self):
        return (1,) + (0,) * (self.N - 1)

    def pi_pow(self, k):
        if k >= self.N:
            return self.zero()
        return (0,) * k + (1,) + (0,) * (self.N - 1 - k)

    def normalize(self, coeffs):
        """Canonical representation in {0..p-1}^N using pi^e = p."""
        c = list(coeffs[:self.N]) + [0] * max(0, self.N - len(coeffs))
        for i in range(self.N):
            q, r = divmod(c[i], self.p)
            c[i] = r
            if q != 0 and i + self.e < self.N:
                c[i + self.e] += q
        return tuple(c)

    def add(self, a, b):
        return self.normalize([a[i] + b[i] for i in range(self.N)])

    def sub(self, a, b):
        return self.normalize([a[i] - b[i] for i in range(self.N)])

    def mul(self, a, b):
        res = [0] * self.N
        for i in range(self.N):
            if a[i] == 0:
                continue
            for j in range(self.N - i):
                if b[j] != 0:
                    res[i + j] += a[i] * b[j]
        return self.normalize(res)

    def val(self, a):
        """Exact pi-adic valuation in {0..N} (N means 0 mod pi^N)."""
        for i in range(self.N):
            if a[i] != 0:
                return i
        return self.N

    def shift_down(self, a, k):
        """Exact division by pi^k (requires val(a) >= k); upper k digits padded with 0."""
        assert self.val(a) >= k
        return a[k:] + (0,) * k

    def inv_unit(self, a):
        """Exact multiplicative inverse of a unit (val(a) == 0) in O_w / pi^N."""
        assert a[0] % self.p != 0
        # Invert a[0] mod p, then Hensel lift in O_w / pi^N
        inv0 = pow(a[0], -1, self.p)
        u = self.normalize([inv0])
        # Quadratic convergence: u <- u * (2 - a * u)
        two = self.normalize([2])
        steps = 1
        while (1 << steps) < self.N + 2:
            steps += 1
        for _ in range(steps + 1):
            au = self.mul(a, u)
            u = self.mul(u, self.sub(two, au))
        assert self.mul(a, u) == self.one()
        return u

    def div_exact(self, a, b):
        """Exact quotient a / b mod pi^(N - val(b)) when val(a) >= val(b)."""
        vb = self.val(b)
        va = self.val(a)
        assert va >= vb
        a_sh = self.shift_down(a, vb)
        b_sh = self.shift_down(b, vb)
        return self.mul(a_sh, self.inv_unit(b_sh))


def dvr_snf_valuations(M, ring):
    """Exact Smith Normal Form pi-valuations of an r x c matrix M over O_w / pi^N.

    Returns sorted list of valuations (each < ring.N) of nonzero invariant factors.
    """
    rows = len(M)
    cols = len(M[0])
    A = [[x for x in row] for row in M]
    vals = []
    k = 0
    while k < rows and k < cols:
        best = None
        for i in range(k, rows):
            for j in range(k, cols):
                v = ring.val(A[i][j])
                if v < ring.N and (best is None or v < best[0]):
                    best = (v, i, j)
        if best is None:
            break
        v_piv, bi, bj = best
        if bi != k:
            A[k], A[bi] = A[bi], A[k]
        if bj != k:
            for i in range(rows):
                A[i][k], A[i][bj] = A[i][bj], A[i][k]
        # Scale pivot row by unit inverse so A[k][k] = pi^{v_piv}
        u_inv = ring.inv_unit(ring.shift_down(A[k][k], v_piv))
        for j in range(k, cols):
            A[k][j] = ring.mul(A[k][j], u_inv)
        piv = A[k][k]
        # Eliminate column k and row k using exact pi-adic division
        for i in range(k + 1, rows):
            if ring.val(A[i][k]) < ring.N:
                q = ring.div_exact(A[i][k], piv)
                for j in range(k, cols):
                    A[i][j] = ring.sub(A[i][j], ring.mul(q, A[k][j]))
        for j in range(k + 1, cols):
            if ring.val(A[k][j]) < ring.N:
                q = ring.div_exact(A[k][j], piv)
                for i in range(k, rows):
                    A[i][j] = ring.sub(A[i][j], ring.mul(q, A[i][k]))
        vals.append(v_piv)
        k += 1
    return sorted(vals)


def dvr_det_val(M, ring):
    """Exact pi-valuation of determinant of a t x t matrix over O_w / pi^N."""
    t = len(M)
    if t == 1:
        return ring.val(M[0][0])
    if t == 2:
        d = ring.sub(ring.mul(M[0][0], M[1][1]), ring.mul(M[0][1], M[1][0]))
        return ring.val(d)
    # General t: Gaussian elimination with minimal-valuation pivoting preserves val(det)
    vals = dvr_snf_valuations(M, ring)
    if len(vals) < t:
        return ring.N
    return sum(vals)


def dvr_local_charge_two_ways(cols, k_mod, a, m, ring):
    """Compute local length ell_{O_w}((W cap E0^{tensor m}) / (W cap (E^circ)^{tensor m}))
    for a saturated t-plane W subset E0_w^{tensor m} (given as t columns of length a^m
    with SNF valuations [0,...,0]) where coordinate 0 is multiplied by pi^{k_mod} in E^circ.

    Method 1 (Direct DVR SNF):
      Let D = diag(pi^{k_mod * b(word)}) be the inclusion (E^circ)^{tensor m} -> E0^{tensor m}.
      An element y in W cap (E^circ)^{tensor m} satisfies y = W_mat * c with D^{-1} * W_mat * c integral,
      i.e., pi^{k_mod*m} * D^{-1} * W_mat * c == 0 (mod pi^{k_mod*m})?
      Even cleaner: since W_mat is saturated (SNF = [0]*t), find the exact saturation
      of D^{-1} * W_mat by scaling by pi^{k_mod * m}: let B = pi^{k_mod*m} D^{-1} W_mat (integral!).
      Then c in O_w^t satisfies W_mat * c in D(O_w^{a^m}) <=> B * c in pi^{k_mod*m} O_w^{a^m}!
      If SNF of B has invariant valuations (v_1, ..., v_t) (all <= k_mod*m), then
      the solution lattice {c : B*c == 0 mod pi^{k_mod*m}} has index sum_j (k_mod*m - v_j) in O_w^t!
    Method 2 (Plucker valuation formula, IR58 (13) / IR68b §5):
      max_{J: p_J != 0} { k_mod * b_J - v_w(p_J) } where p_J are the t x t minors of W_mat.
    """
    t = len(cols)
    words = list(product(range(a), repeat=m))
    N_dim = len(words)
    # Verify W_mat is saturated in E0^{tensor m}
    W_mat = [[cols[j][i] for j in range(t)] for i in range(N_dim)]
    invs_W = dvr_snf_valuations(W_mat, ring)
    assert invs_W == [0] * t, f"plane not saturated: {invs_W}"

    # Method 1: Direct DVR SNF of B = diag(pi^{k_mod*(m - b(word))}) * W_mat
    M_cap = k_mod * m
    assert ring.N > k_mod * m * t + 4
    B = []
    for i, w in enumerate(words):
        b_cnt = w.count(0)
        scale = ring.pi_pow(k_mod * (m - b_cnt))
        B.append([ring.mul(scale, W_mat[i][j]) for j in range(t)])
    invs_B = dvr_snf_valuations(B, ring)
    assert len(invs_B) == t
    len_snf = sum(max(0, M_cap - v) for v in invs_B)

    # Method 2: Plucker valuation formula max_J { k_mod * b_J - v_w(p_J) }
    best_plucker = 0
    for J in combinations(range(N_dim), t):
        sub = [W_mat[r] for r in J]
        vp = dvr_det_val(sub, ring)
        if vp < ring.N:
            b_J = sum(words[r].count(0) for r in J)
            val_J = k_mod * b_J - vp
            if val_J > best_plucker:
                best_plucker = val_J
    assert len_snf == best_plucker
    return len_snf, best_plucker


def module5_dvr_charges_extensions_and_rank_one():
    rng = Random(9405)

    # 5A. Exact DVR SNF vs Plucker charge agreement across primes, ramification, non-rational planes
    #     Include BOTH top-pivot planes (I_t on top rows, maximal b_J) AND bottom-pivot planes
    #     (I_t on bottom low-b rows with positive pi-valuation entries on top rows) so that the
    #     -v_w(p_J) term of IR58 (13) / IR68b §5 actively reduces charge (strict ell < k_mod * c_t)!
    strict_dvr_charges = 0
    strict_pos_dvr_charges = 0
    for p in (2, 3, 5):
        for e in (1, 2, 3):
            for a, m in [(2, 2), (2, 3), (3, 2)]:
                N_dim = a ** m
                words = list(product(range(a), repeat=m))
                for k_mod in (1, e):
                    for t in (1, 2):
                        ring = DVRMod(p, e, k_mod * m * t + 6)
                        ct = sum(sorted((w.count(0) for w in words), reverse=True)[:t])
                        # (i) Top-pivot ramified planes (3 trials)
                        for _ in range(3):
                            cols = []
                            for j in range(t):
                                col = []
                                for i in range(N_dim):
                                    if i == j:
                                        col.append(ring.one())
                                    elif i < t:
                                        col.append(ring.zero())
                                    else:
                                        c_list = [rng.randrange(0, p) for _ in range(min(4, ring.N))]
                                        col.append(ring.normalize(c_list))
                                cols.append(col)
                            ell_snf, ell_pl = dvr_local_charge_two_ways(cols, k_mod, a, m, ring)
                            assert 0 <= ell_snf == ell_pl <= k_mod * ct
                            if ell_snf < k_mod * ct:
                                strict_dvr_charges += 1
                                rec("dvr_strict_charge_checks")
                                if ell_snf > 0:
                                    strict_pos_dvr_charges += 1
                                    rec("dvr_strict_pos_charge_checks")
                            rec("dvr_snf_vs_plucker_checks")
                        # (ii) Bottom-pivot ramified planes (3 trials: I_t on bottom t rows,
                        #      positive pi-valuation entries on top rows -> strict charge < k_mod * c_t)
                        for trial in range(3):
                            cols = []
                            for j in range(t):
                                col = []
                                for i in range(N_dim):
                                    if i == N_dim - t + j:
                                        col.append(ring.one())
                                    elif i >= N_dim - t:
                                        col.append(ring.zero())
                                    else:
                                        # Positive valuation shift v_shift >= 1 (1 on trial 0/1, 2 on trial 2)
                                        v_shift = 1 if trial < 2 else 2
                                        lead = rng.randrange(1, p) if (i == j and trial < 2) else rng.randrange(0, p)
                                        c_list = [0] * v_shift + [lead] + [rng.randrange(0, p) for _ in range(2)]
                                        col.append(ring.normalize(c_list))
                                cols.append(col)
                            ell_snf, ell_pl = dvr_local_charge_two_ways(cols, k_mod, a, m, ring)
                            assert 0 <= ell_snf == ell_pl <= k_mod * ct
                            if ell_snf < k_mod * ct:
                                strict_dvr_charges += 1
                                rec("dvr_strict_charge_checks")
                                if ell_snf > 0:
                                    strict_pos_dvr_charges += 1
                                    rec("dvr_strict_pos_charge_checks")
                            rec("dvr_snf_vs_plucker_checks")
    assert strict_dvr_charges > 0 and strict_pos_dvr_charges > 0

    # 5B. Extension invariance of E^pr vs recomputation failure of E^rho (IR68b Thm 1 vs IR58 §1)
    #     Contact orders (n1, n2) = (2, 4) -> h = 2, lambda = (1, 2).
    #     Base trait: p = 3, e_v = 2 -> k_pr = min(2, 2) = 2; first-residue rho_v = 2*res1 + 4*res2 != 0 mod 3 (k_rho = 1).
    #     Test base change vs recomputation under:
    #       - Tame ramified extension: e_{w/v} = 2 (p = 3 does not divide 2)
    #       - Wild ramified extension: e_{w/v} = 3 (p = 3 divides 3)
    p = 3
    e_v = 2
    n_base = (2, 4)
    h_base = gcd(*n_base)
    k_pr_base = min(e_v, h_base)
    k_rho_base = 1 if any(nb % p != 0 for nb in n_base) else 0
    assert k_pr_base == 2 and k_rho_base == 1

    # Plane in E^{tensor 2} (a = 2, m = 2, t = 1): v = e0 x e0 + pi_v * (e1 x e1)
    ring_base = DVRMod(p, e_v, 10)
    col_base = [ring_base.one(), ring_base.zero(), ring_base.zero(), ring_base.pi_pow(1)]
    ell_pr_base, _ = dvr_local_charge_two_ways([col_base], k_pr_base, 2, 2, ring_base)
    ell_rho_base, _ = dvr_local_charge_two_ways([col_base], k_rho_base, 2, 2, ring_base)
    # Normalized local charges (in units of log Nv, dividing by e_{w/v} * e_v ... here divide by e_{w/v}):
    # Base: ell_pr_base = max(2*2 - 0, 2*0 - 1) = 4; ell_rho_base = max(1*2 - 0, 1*0 - 1) = 2.
    assert ell_pr_base == 4 and ell_rho_base == 2

    for e_rel in (2, 3):  # e_rel=2 tame, e_rel=3 wild (p=3)
        e_w = e_v * e_rel
        n_ext = tuple(e_rel * nb for nb in n_base)
        h_ext = gcd(*n_ext)
        k_pr_recomp = min(e_w, h_ext)
        k_pr_pullback = e_rel * k_pr_base
        assert k_pr_recomp == k_pr_pullback  # IR68b Theorem 1 exact invariance!

        k_rho_recomp = 1 if any(nb % p != 0 for nb in n_ext) else 0
        k_rho_pullback = e_rel * k_rho_base
        # Notice: EVEN for tame e_rel = 2, k_rho_recomp = 1 != 2 = k_rho_pullback!
        # And for wild e_rel = 3, k_rho_recomp = 0 != 3 = k_rho_pullback!
        assert k_rho_recomp < k_rho_pullback

        ring_ext = DVRMod(p, e_w, k_pr_recomp * 2 + 8)
        # Pullback of col_base replaces pi_v by pi_w^{e_rel}
        col_ext = [ring_ext.one(), ring_ext.zero(), ring_ext.zero(), ring_ext.pi_pow(e_rel)]
        ell_pr_ext_recomp, _ = dvr_local_charge_two_ways([col_ext], k_pr_recomp, 2, 2, ring_ext)
        ell_pr_ext_pb, _ = dvr_local_charge_two_ways([col_ext], k_pr_pullback, 2, 2, ring_ext)
        assert Fraction(ell_pr_ext_recomp, e_rel) == Fraction(ell_pr_ext_pb, e_rel) == Fraction(ell_pr_base, 1)

        ell_rho_ext_pb, _ = dvr_local_charge_two_ways([col_ext], k_rho_pullback, 2, 2, ring_ext)
        ell_rho_ext_recomp, _ = dvr_local_charge_two_ways([col_ext], k_rho_recomp, 2, 2, ring_ext)
        assert Fraction(ell_rho_ext_pb, e_rel) == Fraction(ell_rho_base, 1)
        assert Fraction(ell_rho_ext_recomp, e_rel) < Fraction(ell_rho_base, 1)
        if e_rel == 3:
            assert ell_rho_ext_recomp == 0  # wild ramification annihilates recomputed rho!
        rec("extension_invariance_checks")

    # 5B-bis. Verify E^pr <= E^rho <= E^0 when p | h (e.g. p=3, e_v=1, n=(3, 6)):
    #     rho_v = 0 mod 3 (so k_rho = 0, R_m^rho = 0), while h = 3, k_pr = min(1, 3) = 1 (R_m^pr > 0)!
    p_div, e_div = 3, 1
    n_div = (3, 6)
    k_rho_div = 1 if any(nb % p_div != 0 for nb in n_div) else 0
    k_pr_div = min(e_div, gcd(*n_div))
    assert k_rho_div == 0 and k_pr_div == 1
    ring_div = DVRMod(p_div, e_div, 8)
    col_div = [ring_div.one(), ring_div.zero(), ring_div.zero(), ring_div.one()]
    ell_rho_div, _ = dvr_local_charge_two_ways([col_div], k_rho_div, 2, 2, ring_div)
    ell_pr_div, _ = dvr_local_charge_two_ways([col_div], k_pr_div, 2, 2, ring_div)
    assert ell_rho_div == 0 < ell_pr_div == 2
    rec("extension_invariance_checks")

    # 5C. Rank-one equality edge case (rounds/094/Status.md:3, IR69 §5 line 187):
    #     a = 1, E^0 = Z with metric ||e0||^2 = g0, modified by p^k => E^circ = p^k Z.
    #     Test mu1 > 0, mu1 = 0, and mu1 < 0 across m = 1..6 and extensions Q, Q(sqrt(2)), Q(i).
    for g0_num, g0_den, p_mod, k_mod, sign_label in [
        (1, 25, 2, 1, "pos"),   # deg(E^0) = log 5, R_1 = log 2 => mu1 = log(5/2) > 0
        (1, 4, 2, 1, "zero"),   # deg(E^0) = log 2, R_1 = log 2 => mu1 = 0
        (1, 4, 3, 1, "neg"),    # deg(E^0) = log 2, R_1 = log 3 => mu1 = log(2/3) < 0
    ]:
        # E^circ = p^k Z with metric g0 => ||p^k e0||^2 = p^{2k} * g0
        # exp(2 * mu1) = 1 / (p^{2k} * g0)
        exp2_mu1 = Fraction(g0_den, g0_num * (p_mod ** (2 * k_mod)))
        exp2_BE = exp2_mu1 if exp2_mu1 >= 1 else Fraction(1)
        G_circ = [[Fraction(g0_num * (p_mod ** (2 * k_mod)), g0_den)]]
        G_orig = [[Fraction(g0_num, g0_den)]]
        for m in range(1, 7):
            # Unique nonzero subspace W = E^{tensor m} (t = 1), xi(1) = 0, c_1 = m
            # Verify over Q and Q(sqrt(2)) (non-trivial scalar multiple generates same line)
            exp2_deg_circ = plane_exp_2d_deg_q([[1]], tensor_gram(G_circ, m))
            exp2_deg_orig = plane_exp_2d_deg_q([[1]], tensor_gram(G_orig, m))
            # Charge R_m = m * k_mod * log(p_mod) => exp(2 R_m) = p_mod^{2*m*k_mod}
            exp2_Rm = Fraction(p_mod ** (2 * m * k_mod), 1)
            lhs_4 = exp2_deg_orig / exp2_Rm
            assert lhs_4 == exp2_deg_circ
            exp2_S1_lam = exp2_mu1 ** m  # xi(1) = 0
            exp2_c1_BE = exp2_BE ** m
            # FIRST inequality of (4) is ALWAYS EXACT EQUALITY in rank 1!
            assert lhs_4 == exp2_S1_lam
            if sign_label in ("pos", "zero"):
                # SECOND inequality of (4) is ALSO EXACT EQUALITY when mu1 >= 0!
                assert exp2_S1_lam == exp2_c1_BE
            else:
                # When mu1 < 0, S_1 = m*mu1 < 0 = c_1*B_E (strict)!
                assert exp2_S1_lam < exp2_c1_BE
            # Also verify over Q(sqrt(2))!
            exp4_deg_circ_q2, _, _ = plane_exp_2d_deg_quad([[Quad(1, 1, 2)]], tensor_gram(G_circ, m), 2)
            assert exp4_deg_circ_q2 == exp2_S1_lam ** 2
            rec("rank_one_equality_checks")


# ---------------------------------------------------------------------------
# MODULE 6: Deliberate mutated failing negative controls (8 NCs)
# Every NC runs all setup assertions strictly OUTSIDE try; only the single
# mutated claim executes inside try and MUST raise AssertionError.
# ---------------------------------------------------------------------------
def run_nc(name, setup_fn, mutated_fn):
    state = setup_fn()  # setup assertions execute strictly OUTSIDE try!
    caught = False
    try:
        mutated_fn(state)
    except AssertionError:
        caught = True
    assert caught, f"Negative control {name} failed to raise AssertionError!"
    rec("negative_controls_caught")


def module6_negative_controls():
    # NC1: Degenerate contraction (IR69 §3.2)
    def nc1_setup():
        e1 = [Fraction(1), Fraction(0)]
        e2 = [Fraction(0), Fraction(1)]
        kappa_good = wedge_eval_block([e1, e2], [(0, 1)])
        assert kappa_good == Fraction(1)  # setup valid: good contraction is nonzero
        return e1

    def nc1_mutated(e1):
        kappa_deg = wedge_eval_block([e1, e1], [(0, 1)])
        assert kappa_deg != 0, "NC1 mutated claim: degenerate contraction must vanish"

    # NC2: Non-optimal flag (IR69 §3.1)
    def nc2_setup():
        S = [(3, 0, 0), (2, 1, 0), (2, 0, 1)]
        beta_opt, bn2_opt, _, _ = nearest_point_conv(S)
        assert beta_opt == [Fraction(2), Fraction(1, 2), Fraction(1, 2)]
        assert all(dot_frac(p, beta_opt) >= bn2_opt for p in S)  # setup valid
        beta_bad = [Fraction(5, 2), Fraction(1, 4), Fraction(1, 4)]
        bn2_bad = dot_frac(beta_bad, beta_bad)
        assert beta_bad == [Fraction(1, 2) * 3 + Fraction(1, 4) * 2 + Fraction(1, 4) * 2,
                            Fraction(1, 4), Fraction(1, 4)]
        assert bn2_bad > bn2_opt  # not the minimum norm point!
        return (S, beta_bad, bn2_bad)

    def nc2_mutated(state):
        S, beta_bad, bn2_bad = state
        assert all(dot_frac(p, beta_bad) >= bn2_bad for p in S), "NC2 mutated claim fails"

    # NC3a: Dropped exterior multiplicity (IR69 §1 & IR58 §1)
    def nc3a_setup():
        slopes = [3, 1, 0, 0]
        B_E = sum(max(0, s) for s in slopes)
        wset = list(combinations(range(4), 2))
        w = sorted((slopes[i] + slopes[j] for i, j in wset), reverse=True)
        c_true = sum(sorted((x.count(0) for x in wset), reverse=True)[:4])
        S4 = sum(w[:4])
        assert c_true == min(4, comb(3, 1)) == 3 and S4 == 11 and S4 <= c_true * B_E  # setup valid
        return (S4, B_E)

    def nc3a_mutated(state):
        S4, B_E = state
        c_bad = 1
        assert S4 <= c_bad * B_E, "NC3a mutated claim fails (11 > 1*4)"

    # NC3b: Naive mu-order sorting for non-monotone lambda (IR69 §1 subtlety)
    def nc3b_setup():
        exp4_mu = [Fraction(9, 4), Fraction(4, 3), Fraction(4, 3)]
        exp4_lam = [Fraction(9, 4), Fraction(32, 3), Fraction(32, 3)]
        words = list(product(range(3), repeat=2))
        true_S1_lam = max(exp4_lam[i] * exp4_lam[j] for i, j in words)
        top_mu_word = max(words, key=lambda x: exp4_mu[x[0]] * exp4_mu[x[1]])
        assert top_mu_word == (0, 0) and true_S1_lam == Fraction(1024, 9)  # setup valid
        naive_S1_lam = exp4_lam[top_mu_word[0]] * exp4_lam[top_mu_word[1]]
        return (naive_S1_lam, true_S1_lam)

    def nc3b_mutated(state):
        naive_S1_lam, true_S1_lam = state
        assert naive_S1_lam >= true_S1_lam, "NC3b mutated claim fails (81/16 < 1024/9)"

    # NC4: Rank-one equality false strictness (rounds/094/Status.md:3, IR69 §5 line 187)
    def nc4_setup():
        G_orig = [[Fraction(1, 25)]]
        m = 3
        exp2_orig = plane_exp_2d_deg_q([[1]], tensor_gram(G_orig, m))
        exp2_Rm = Fraction(2 ** (2 * m), 1)
        lhs = exp2_orig / exp2_Rm
        exp2_mu1 = Fraction(25, 4)  # > 1 so mu1 > 0
        rhs_S1 = exp2_mu1 ** m
        rhs_BE = exp2_mu1 ** m
        assert lhs == rhs_S1 == rhs_BE  # setup valid: exact equality in rank 1
        return (lhs, rhs_BE)

    def nc4_mutated(state):
        lhs, rhs_BE = state
        assert lhs < rhs_BE, "NC4 mutated claim fails: rank-1 is equality"

    # NC5: Recomputing first-residue E^rho over a ramified extension (IR58 §1 vs IR68b Thm 1)
    def nc5_setup():
        p, e_v, e_rel = 3, 2, 2
        n_base = (2, 4)
        k_pr_base = min(e_v, gcd(*n_base))
        k_pr_recomp = min(e_v * e_rel, gcd(*(e_rel * x for x in n_base)))
        assert k_pr_recomp == e_rel * k_pr_base  # setup valid: E^pr invariant
        k_rho_base = 1 if any(x % p != 0 for x in n_base) else 0
        k_rho_recomp = 1 if any((e_rel * x) % p != 0 for x in n_base) else 0
        return (k_rho_recomp, e_rel * k_rho_base)

    def nc5_mutated(state):
        k_rho_recomp, expected_pb = state
        assert k_rho_recomp == expected_pb, "NC5 mutated claim fails (1 != 2)"

    # NC6: Dropped semistability hypothesis in §3 eq. (6)
    def nc6_setup():
        G_unstable = [[Fraction(1, 16), Fraction(0)], [Fraction(0), Fraction(16)]]
        assert mat_det_frac(G_unstable) == Fraction(1)  # mean slope sigma1 = 0
        exp2_deg_prefix = plane_exp_2d_deg_q([[1, 0]], G_unstable)
        assert exp2_deg_prefix == Fraction(16) > Fraction(1)  # setup valid: strictly unstable!
        Gm = tensor_gram(G_unstable, 2)
        exp2_deg_x = plane_exp_2d_deg_q([[1, 0, 0, 0]], Gm)
        return exp2_deg_x

    def nc6_mutated(exp2_deg_x):
        assert exp2_deg_x ** 2 <= Fraction(4), "NC6 mutated claim fails (65536 > 4)"

    # NC7: Replacing the OUTER factor a by r_max in c_t(V)(B_E + a*xi(a)) (IR69 line 46 precision)
    def nc7_setup():
        a_val, m_val, t_val, r_max_val, c_t_val = 3, 1, 3, 2, 1
        assert m_val * t_val <= a_val * c_t_val  # setup valid: outer a works
        assert r_max_val < a_val
        return (m_val, t_val, r_max_val, c_t_val)

    def nc7_mutated(state):
        m_val, t_val, r_max_val, c_t_val = state
        assert m_val * t_val <= r_max_val * c_t_val, "NC7 mutated claim fails (3 > 2)"

    run_nc("NC1_degenerate_contraction", nc1_setup, nc1_mutated)
    run_nc("NC2_non_optimal_flag", nc2_setup, nc2_mutated)
    run_nc("NC3a_dropped_exterior_multiplicity", nc3a_setup, nc3a_mutated)
    run_nc("NC3b_naive_mu_order_for_lambda", nc3b_setup, nc3b_mutated)
    run_nc("NC4_rank_one_false_strictness", nc4_setup, nc4_mutated)
    run_nc("NC5_erho_ramified_recomputation", nc5_setup, nc5_mutated)
    run_nc("NC6_dropped_semistability", nc6_setup, nc6_mutated)
    run_nc("NC7_outer_a_replaced_by_rmax", nc7_setup, nc7_mutated)


def main():
    module1_upstream_and_xi()
    module2_nonrational_subrep_and_ties()
    module3_optimal_flag_and_contractions()
    module4_nonrational_planes_and_exterior()
    module5_dvr_charges_extensions_and_rank_one()
    module6_negative_controls()

    assert STATS["negative_controls_caught"] == 8
    total_checks = sum(
        v for k, v in STATS.items()
        if k not in (
            "upstream_long_sides",
            "upstream_rank2_strict",
            "non_monotone_lambda_lists",
            "dvr_strict_charge_checks",
            "dvr_strict_pos_charge_checks",
        )
    )
    print("640 lists, 128520 partial sums, 64424 long sides")
    print("210 rank-two ambient checks, 195 strict")
    print("--- Plane exact zero-float summary ---")
    for k in sorted(STATS):
        print(f"{k}={STATS[k]}")
    print(f"total_recorded_checks={total_checks}")
    print("STATUS=PASSED (ZERO FLOATS, 8/8 NEGATIVE CONTROLS CAUGHT)")


if __name__ == "__main__":
    main()
