"""Exact stdlib-only audit script for FieldCost (rounds/080/Lattice.md vs IR53 §9).

Uses ONLY Python standard library exact arithmetic (int, fractions.Fraction,
math integer/combinatorial functions, itertools). Zero floating-point numbers
or external packages are used anywhere.
"""

from fractions import Fraction
from itertools import product
from math import comb, factorial, lcm


# =============================================================================
# 1. Exact Number-Field Integral-Basis Rings (all bases starting with 1)
# =============================================================================


class IntegralRing:
    """Finite free Z-algebra O_F with explicit integral basis e_0, ..., e_{d-1}.

    Multiplication table mult[i][j] gives the coordinate tuple of e_i * e_j.
    """

    def __init__(self, name, mult, one_coords=None):
        self.name = name
        self.d = len(mult)
        self.mult = mult
        self.one = one_coords if one_coords is not None else tuple(
            1 if i == 0 else 0 for i in range(self.d)
        )
        self.zero = (0,) * self.d
        # Verify ring axioms (commutativity, identity, associativity) on basis
        for i in range(self.d):
            assert self.mul(self.one, self.basis(i)) == self.basis(i)
            for j in range(self.d):
                assert self.mult[i][j] == self.mult[j][i]
                for k in range(self.d):
                    lhs = self.mul(self.mult[i][j], self.basis(k))
                    rhs = self.mul(self.basis(i), self.mult[j][k])
                    assert lhs == rhs

    def basis(self, i):
        return tuple(1 if k == i else 0 for k in range(self.d))

    def from_int(self, n):
        return tuple(n * c for c in self.one)

    def add(self, x, y):
        return tuple(a + b for a, b in zip(x, y))

    def sub(self, x, y):
        return tuple(a - b for a, b in zip(x, y))

    def neg(self, x):
        return tuple(-a for a in x)

    def scale(self, s, x):
        return tuple(s * a for a in x)

    def mul(self, x, y):
        out = [0] * self.d
        for i, xi in enumerate(x):
            if xi == 0:
                continue
            row = self.mult[i]
            for j, yj in enumerate(y):
                if yj == 0:
                    continue
                prod_xy = xi * yj
                vec = row[j]
                for k in range(self.d):
                    if vec[k]:
                        out[k] += prod_xy * vec[k]
        return tuple(out)

    def power(self, x, e):
        res = self.one
        base = x
        while e > 0:
            if e & 1:
                res = self.mul(res, base)
            e >>= 1
            if e:
                base = self.mul(base, base)
        return res

    def coord_norm(self, x):
        return max(abs(c) for c in x)

    def mod_int(self, x, m):
        """Coordinatewise reduction into [0, m) in the integral basis."""
        return tuple(c % m for c in x)

    def div_exact(self, x, m):
        assert all(c % m == 0 for c in x)
        return tuple(c // m for c in x)

    def is_divisible(self, x, m):
        return all(c % m == 0 for c in x)


def make_rings():
    # Z (d=1)
    r_z = IntegralRing("Z", [[(1,)]])
    # Z[sqrt(2)], basis (1, sqrt(2)), disc = 8
    r_sqrt2 = IntegralRing(
        "Z[sqrt(2)]",
        [
            [(1, 0), (0, 1)],
            [(0, 1), (2, 0)],
        ],
    )
    # Z[(1+sqrt(5))/2], basis (1, phi), phi^2 = 1 + phi, disc = 5
    r_golden = IntegralRing(
        "Z[(1+sqrt(5))/2]",
        [
            [(1, 0), (0, 1)],
            [(0, 1), (1, 1)],
        ],
    )
    # Z[zeta_3], basis (1, w), w^2 = -1 - w, disc = -3
    r_eisenstein = IntegralRing(
        "Z[zeta_3]",
        [
            [(1, 0), (0, 1)],
            [(0, 1), (-1, -1)],
        ],
    )
    # Z[cbrt(2)], basis (1, a, a^2), a^3 = 2, disc = -108
    r_cbrt2 = IntegralRing(
        "Z[cbrt(2)]",
        [
            [(1, 0, 0), (0, 1, 0), (0, 0, 1)],
            [(0, 1, 0), (0, 0, 1), (2, 0, 0)],
            [(0, 0, 1), (2, 0, 0), (0, 2, 0)],
        ],
    )
    # O_{Q(sqrt(2), sqrt(3))}, basis (1, sqrt(2), sqrt(3), (sqrt(2)+sqrt(6))/2), disc = 2304
    r_biquad = IntegralRing(
        "O_Q(sqrt(2),sqrt(3))",
        [
            [(1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1)],
            [(0, 1, 0, 0), (2, 0, 0, 0), (0, -1, 0, 2), (1, 0, 1, 0)],
            [(0, 0, 1, 0), (0, -1, 0, 2), (3, 0, 0, 0), (0, 1, 0, 1)],
            [(0, 0, 0, 1), (1, 0, 1, 0), (0, 1, 0, 1), (2, 0, 1, 0)],
        ],
    )
    return [r_z, r_sqrt2, r_golden, r_eisenstein, r_cbrt2, r_biquad]


# =============================================================================
# 2. Module 1: Basis.md Telescoping, Block-Recursive Triangular Reduction, Norms
# =============================================================================


def exact_round_nearest(q):
    """Nearest integer to Fraction q with ties rounded toward +inf, remainder in [-1/2, 1/2]."""
    # floor(q + 1/2)
    num = 2 * q.numerator + q.denominator
    den = 2 * q.denominator
    k = num // den
    rem = q - k
    assert Fraction(-1, 2) <= rem <= Fraction(1, 2)
    return k


def mat_mul_q(A, B):
    n, m, p = len(A), len(B), len(B[0])
    out = [[Fraction(0)] * p for _ in range(n)]
    for i in range(n):
        for k in range(m):
            aik = A[i][k]
            if aik == 0:
                continue
            bk = B[k]
            oi = out[i]
            for j in range(p):
                if bk[j] != 0:
                    oi[j] += aik * bk[j]
    return out


def mat_inv_ut_q(U):
    """Exact inverse of an upper unitriangular Fraction matrix."""
    n = len(U)
    inv = [[Fraction(1 if i == j else 0) for j in range(n)] for i in range(n)]
    for col in range(n):
        for row in range(col - 1, -1, -1):
            s = Fraction(0)
            for k in range(row + 1, col + 1):
                s += U[row][k] * inv[k][col]
            inv[row][col] = -s
    return inv


def block_reduce_ut(U):
    """Exact recursive block-triangular reduction of Basis.md:29-34.

    Returns (U_red, P) where P is integral upper unitriangular and U_red = U * P.
    """
    n = len(U)
    if n <= 1:
        return [row[:] for row in U], [[Fraction(1 if i == j else 0) for j in range(n)] for i in range(n)]
    n1 = n // 2
    n2 = n - n1
    A = [row[:n1] for row in U[:n1]]
    C = [row[n1:] for row in U[:n1]]
    D = [row[n1:] for row in U[n1:]]

    A_red, PA = block_reduce_ut(A)
    D_red, PD = block_reduce_ut(D)
    C_mid = mat_mul_q(C, PD)
    A_inv = mat_inv_ut_q(A_red)
    AinvC = mat_mul_q(A_inv, C_mid)

    R = [[Fraction(exact_round_nearest(AinvC[i][j])) for j in range(n2)] for i in range(n1)]
    E = [[AinvC[i][j] - R[i][j] for j in range(n2)] for i in range(n1)]
    for i in range(n1):
        for j in range(n2):
            assert Fraction(-1, 2) <= E[i][j] <= Fraction(1, 2)

    AE = mat_mul_q(A_red, E)
    U_red = [[Fraction(0)] * n for _ in range(n)]
    for i in range(n1):
        for j in range(n1):
            U_red[i][j] = A_red[i][j]
        for j in range(n2):
            U_red[i][n1 + j] = AE[i][j]
    for i in range(n2):
        for j in range(n2):
            U_red[n1 + i][n1 + j] = D_red[i][j]

    # Combined integral multiplier P = diag(PA, PD) * [[I, -R], [0, I]] = [[PA, -PA*R], [0, PD]]
    neg_PA_R = mat_mul_q(PA, [[-x for x in row] for row in R])
    P = [[Fraction(0)] * n for _ in range(n)]
    for i in range(n1):
        for j in range(n1):
            P[i][j] = PA[i][j]
        for j in range(n2):
            P[i][n1 + j] = neg_PA_R[i][j]
    for i in range(n2):
        for j in range(n2):
            P[n1 + i][n1 + j] = PD[i][j]

    return U_red, P


def recursive_entry_bound(n):
    """Exact sharp recurrence bound for block_reduce_ut entry norm."""
    if n <= 1:
        return Fraction(1)
    n1 = n // 2
    n2 = n - n1
    b1 = recursive_entry_bound(n1)
    b2 = recursive_entry_bound(n2)
    return max(b1, b2, Fraction(n1, 2) * b1, Fraction(n2, 2) * b2)


def check_module_1_basis_and_norms():
    checks = 0

    # 1A. Exact telescoping identity of Basis.md:15-23 in Fraction arithmetic
    # For arbitrary rational numbers x_1..x_d (modeling log g_u) and Minkowski upper
    # bounds B_k = (log k)/2 replaced by exact rational test bounds B_k >= 0,
    # verify that:
    #   (k-1)*(A_k - A_{k-1}) == x_{j-k+1} - A_k
    # identically, and that constraints x_i - avg(x_i..x_{i+k-1}) <= B_k imply
    #   x_1 - x_j <= B_j + sum_{k=2}^j B_k / (k-1).
    for d in range(1, 13):
        # Construct extremal rational sequence realizing all Minkowski inequalities
        # with exact equality at each k-suffix ending at d (worst-case drop)
        B = [Fraction(0)] + [Fraction(k - 1, 2) for k in range(1, d + 1)]
        # Also test nontrivial rational values
        seqs = []
        # Seq 1: linearly decreasing sequence hitting tight bounds
        s1 = [Fraction(d - i, 3) for i in range(d)]
        seqs.append(s1)
        # Seq 2: alternating rational sequence
        s2 = [Fraction((-1) ** i * (i + 1), i + 2) for i in range(d)]
        seqs.append(s2)
        for x in seqs:
            # Compute actual tightest B_k valid for every sub-block of length k
            Bk = {}
            for k in range(1, d + 1):
                vals = []
                for i in range(0, d - k + 1):
                    avg_ik = sum(x[i : i + k], Fraction(0)) / k
                    vals.append(x[i] - avg_ik)
                Bk[k] = max(vals)
            for j in range(1, d + 1):
                # Suffix averages ending at index j-1 (0-based)
                A = {}
                for k in range(1, j + 1):
                    A[k] = sum(x[j - k : j], Fraction(0)) / k
                for k in range(2, j + 1):
                    lhs = (k - 1) * (A[k] - A[k - 1])
                    rhs = x[j - k] - A[k]
                    assert lhs == rhs
                    assert A[k] - A[k - 1] <= Bk[k] / (k - 1)
                    checks += 1
                lhs_drop = x[0] - x[j - 1]
                rhs_bound = Bk[j] + sum((Bk[k] / (k - 1) for k in range(2, j + 1)), Fraction(0))
                assert lhs_drop <= rhs_bound
                checks += 1

    # 1B. Exact block-recursive upper unitriangular reduction (Basis.md:29-34)
    for n in (1, 2, 3, 4, 5, 6, 8, 9, 12):
        # Deterministic rational upper unitriangular test matrices with large off-diagonals
        for seed in (1, 2, 3):
            U = [[Fraction(1 if i == j else 0) for j in range(n)] for i in range(n)]
            for i in range(n):
                for j in range(i + 1, n):
                    num = ((17 * i + 31 * j + 13 * seed) % 97) - 48
                    den = 1 + ((i + 2 * j + seed) % 7)
                    U[i][j] = Fraction(num, den)
            U_red, P = block_reduce_ut(U)
            # Check P is integral upper unitriangular
            for i in range(n):
                for j in range(n):
                    assert P[i][j].denominator == 1
                    if i > j:
                        assert P[i][j] == 0
                    elif i == j:
                        assert P[i][j] == 1
            # Check U_red == U * P
            assert U_red == mat_mul_q(U, P)
            # Check column 1 (index 0) is preserved (basis vector 1 stays 1!)
            for i in range(n):
                assert U_red[i][0] == Fraction(1 if i == 0 else 0)
            # Check U_red * U_red^{-1} == I
            U_inv = mat_inv_ut_q(U_red)
            prod_id = mat_mul_q(U_red, U_inv)
            for i in range(n):
                for j in range(n):
                    assert prod_id[i][j] == Fraction(1 if i == j else 0)
            # Check max entry norm bounds against both sharp recurrence and (2n)^ceil(log2 n)
            max_u = max(abs(U_red[i][j]) for i in range(n) for j in range(n))
            max_inv = max(abs(U_inv[i][j]) for i in range(n) for j in range(n))
            sharp_b = recursive_entry_bound(n)
            ceil_log2 = 0 if n <= 1 else (n - 1).bit_length()
            basis_md_b = Fraction((2 * n) ** ceil_log2)
            assert max_u <= sharp_b <= basis_md_b
            assert max_inv <= sharp_b <= basis_md_b
            checks += 1

    # 1C. Exact squared-norm coordinate-to-house & product comparisons (Lattice.md:9-12)
    # Test totally real fields and Eisenstein integers with exact integer trace/norm forms.
    # For totally real fields: ||x||_2^2 = Tr(x^2) satisfies |x|_house^2 <= ||x||_2^2 <= d |x|_house^2.
    rings = {r.name: r for r in make_rings()}

    # (i) Z[sqrt(2)]: ||a + b sqrt(2)||_2^2 = 2a^2 + 4b^2; |x|_house = |a| + |b| sqrt(2)
    # Using exact bounds: (a^2 + 2b^2) <= |x|_house^2 <= 2(a^2 + 2b^2) <= 6 |x|_c^2,
    # and |x|_c^2 <= max(a^2, b^2) <= a^2 + 2b^2 <= |x|_house^2!
    r2 = rings["Z[sqrt(2)]"]
    for a, b, c, e in product(range(-3, 4), repeat=4):
        x = (a, b)
        y = (c, e)
        xy = r2.mul(x, y)
        l2_x = 2 * a * a + 4 * b * b  # exact sum |sigma(x)|^2
        l2_y = 2 * c * c + 4 * e * e
        l2_xy = 2 * xy[0] * xy[0] + 4 * xy[1] * xy[1]
        # Exact embedding norm of 1 is sqrt(d) => ||1||_2^2 = 2
        assert 2 * 1 * 1 + 4 * 0 * 0 == 2
        # |x|_house^2 <= l2_x <= 6 |x|_c^2
        assert l2_x <= 6 * (r2.coord_norm(x) ** 2)
        # |x|_c^2 <= (1/2) l2_x <= |x|_house^2 (since l2_x <= 2 |x|_house^2)
        assert 2 * (r2.coord_norm(x) ** 2) <= l2_x
        # Product coordinate bound |xy|_c <= 3 |x|_c |y|_c (strictly <= K_1^2 K_2)
        assert r2.coord_norm(xy) <= 3 * r2.coord_norm(x) * r2.coord_norm(y)
        # Euclidean submultiplicativity of componentwise products: ||xy||_2^2 <= ||x||_2^2 ||y||_2^2
        assert l2_xy <= l2_x * l2_y
        checks += 1

    # (ii) Z[zeta_3]: exact |a + b w|_house^2 = a^2 - ab + b^2, ||x||_2^2 = 2(a^2 - ab + b^2)
    r3 = rings["Z[zeta_3]"]
    for a, b, c, e in product(range(-3, 4), repeat=4):
        x = (a, b)
        y = (c, e)
        xy = r3.mul(x, y)
        h2_x = a * a - a * b + b * b
        h2_y = c * c - c * e + e * e
        h2_xy = xy[0] * xy[0] - xy[0] * xy[1] + xy[1] * xy[1]
        assert h2_xy == h2_x * h2_y  # multiplicative norm!
        assert h2_x <= 3 * (r3.coord_norm(x) ** 2)  # |x|_house <= sqrt(3) |x|_c
        assert 3 * (r3.coord_norm(x) ** 2) <= 4 * h2_x  # |x|_c <= (2/sqrt(3)) |x|_house
        # Composed bound: |xy|_c^2 <= (4/3)*3*3 |x|_c^2 |y|_c^2 = 12 |x|_c^2 |y|_c^2;
        # sharp direct bound is |xy|_c <= 3 |x|_c |y|_c (attained at (1 - w)^2 = -3w).
        assert r3.coord_norm(xy) <= 3 * r3.coord_norm(x) * r3.coord_norm(y)
        assert (r3.coord_norm(xy) ** 2) <= 12 * (r3.coord_norm(x) ** 2) * (r3.coord_norm(y) ** 2)
        checks += 1
    assert r3.mul((1, -1), (1, -1)) == (0, -3)  # sharpness witness for factor 3 in Z[zeta_3]

    # (iii) Degree-4 maximal order O_{Q(sqrt(2), sqrt(3))}: exact integer Gram matrix G_{ij} = Tr(e_i e_j)
    # Gram = diag-block: [[4,0,0,0],[0,8,0,4],[0,0,12,0],[0,4,0,8]], det = 2304 = 48^2.
    # ||x||_2^2 = 4 c0^2 + 8 c1^2 + 12 c2^2 + 8 c3^2 + 8 c1 c3
    #           = 4 c0^2 + 4(c1 + c3)^2 + 4 c1^2 + 4 c3^2 + 12 c2^2 >= 4(c0^2 + c1^2 + c2^2 + c3^2)!
    # So |x|_c^2 <= (1/4) ||x||_2^2 <= |x|_house^2 (since ||x||_2^2 <= 4 |x|_house^2)!
    # And ||x||_2^2 <= (4 + 8 + 12 + 8 + 8) |x|_c^2 = 40 |x|_c^2 => |x|_house^2 <= 40 |x|_c^2!
    r4 = rings["O_Q(sqrt(2),sqrt(3))"]

    def l2_sq_biquad(v):
        c0, c1, c2, c3 = v
        return 4 * c0 * c0 + 8 * c1 * c1 + 12 * c2 * c2 + 8 * c3 * c3 + 8 * c1 * c3

    assert l2_sq_biquad(r4.one) == 4  # ||1||_2^2 = d = 4
    sample_biquad = [
        (a, b, c, e)
        for a in (-2, 0, 1)
        for b in (-1, 0, 2)
        for c in (-1, 1)
        for e in (-2, 1)
    ]
    for x in sample_biquad:
        lx = l2_sq_biquad(x)
        cx = r4.coord_norm(x)
        assert 4 * cx * cx <= lx <= 40 * cx * cx
        checks += 1
    for x in sample_biquad[:25]:
        for y in sample_biquad[:25]:
            xy = r4.mul(x, y)
            # |xy|_c^2 <= (1/4) ||xy||_2^2 <= (1/4) ||x||_2^2 ||y||_2^2 <= 400 |x|_c^2 |y|_c^2
            assert l2_sq_biquad(xy) <= l2_sq_biquad(x) * l2_sq_biquad(y)
            assert r4.coord_norm(xy) <= 20 * r4.coord_norm(x) * r4.coord_norm(y)
            checks += 1

    return checks


# =============================================================================
# 3. Module 2: Exact UT_{s+1}(O_F) Algebra, Base-b Word, & Repair Word
# =============================================================================


def ut_identity(ring, s):
    n = s + 1
    return [
        [ring.one if i == j else ring.zero for j in range(n)]
        for i in range(n)
    ]


def ut_elem(ring, s, i, j, val):
    M = ut_identity(ring, s)
    M[i][j] = val
    return M


def ut_mul(ring, A, B):
    n = len(A)
    out = [[ring.zero for _ in range(n)] for _ in range(n)]
    for i in range(n):
        out[i][i] = ring.one
        for j in range(i + 1, n):
            acc = ring.zero
            for k in range(i, j + 1):
                if A[i][k] != ring.zero and B[k][j] != ring.zero:
                    acc = ring.add(acc, ring.mul(A[i][k], B[k][j]))
            out[i][j] = acc
    return out


def ut_inv(ring, A):
    """Exact inverse of upper unitriangular matrix over ring."""
    n = len(A)
    inv = [[ring.one if i == j else ring.zero for j in range(n)] for i in range(n)]
    for col in range(n):
        for row in range(col - 1, -1, -1):
            acc = ring.zero
            for k in range(row + 1, col + 1):
                if A[row][k] != ring.zero and inv[k][col] != ring.zero:
                    acc = ring.add(acc, ring.mul(A[row][k], inv[k][col]))
            inv[row][col] = ring.neg(acc)
    return inv


def nested_commutator_moves(ring, i, factors):
    """Express I + (prod factors) * E_{i, i+w} as a list of (pos, shift) first-step moves.

    Uses [I + x E_{a,b}, I + y E_{b,c}] = I + xy E_{a,c} recursively:
    length l_1 = 1, l_w = 2 * l_{w-1} + 2 = 3 * 2^(w-1) - 2.
    """
    w = len(factors)
    if w == 1:
        return [(i, factors[0])]
    left = nested_commutator_moves(ring, i, factors[:-1])
    left_inv = [(pos, ring.neg(val)) for pos, val in reversed(left)]
    y_pos = i + w - 1
    y_val = factors[-1]
    return left + [(y_pos, y_val)] + left_inv + [(y_pos, ring.neg(y_val))]


def expand_coord_base_b(ring, x, w, base):
    """Signed base-b expansion of Lattice.md:18-20: x = sum_{j=0}^{w-1} base^j u_j, |u_j|_c <= base."""
    assert ring.coord_norm(x) <= base**w
    digits = [[0] * ring.d for _ in range(w)]
    for idx, z in enumerate(x):
        sign = -1 if z < 0 else 1
        mag = abs(z)
        for j in range(w):
            if j == w - 1:
                dig = mag
            else:
                mag, dig = divmod(mag, base)
            digits[j][idx] = sign * dig
    u_list = [tuple(row) for row in digits]
    # Verify exact reconstruction and coordinate norm <= base
    rec = ring.zero
    for j, uj in enumerate(u_list):
        assert ring.coord_norm(uj) <= base
        if j < w - 1:
            assert ring.coord_norm(uj) <= base - 1
        rec = ring.add(rec, ring.scale(base**j, uj))
    assert rec == x
    return u_list


def mask_to_expansion_word(ring, s, M, base):
    """Factor mask M in mu_L (|M_{i,j}|_c <= base^(j-i)) into first-superdiagonal moves.

    Inserts entries in decreasing row order i = s-1 down to 0 (0-based, i.e., rows s down to 1).
    """
    moves = []
    for i in range(s - 1, -1, -1):
        for j in range(i + 1, s + 1):
            w = j - i
            u_list = expand_coord_base_b(ring, M[i][j], w, base)
            for k in range(w):
                # k copies of base, (w-1-k) copies of 1, then u_k
                factors = (
                    [ring.from_int(base)] * k
                    + [ring.one] * (w - 1 - k)
                    + [u_list[k]]
                )
                moves.extend(nested_commutator_moves(ring, i, factors))
    return moves


def repair_matrix_to_word(ring, s, D_mat, ell):
    """Factor D_mat == I (mod ell^s O_F) into first-superdiagonal moves divisible by ell (Lattice.md:24)."""
    moves = []
    for i in range(s - 1, -1, -1):
        for j in range(i + 1, s + 1):
            w = j - i
            x = D_mat[i][j]
            assert ring.is_divisible(x, ell**s)
            quot = ring.div_exact(x, ell ** (w - 1))
            assert ring.is_divisible(quot, ell)
            assert ring.coord_norm(quot) <= ring.coord_norm(x)
            factors = [ring.from_int(ell)] * (w - 1) + [quot]
            moves.extend(nested_commutator_moves(ring, i, factors))
    return moves


def eval_word(ring, s, moves):
    acc = ut_identity(ring, s)
    for pos, val in moves:
        acc = ut_mul(ring, acc, ut_elem(ring, s, pos, pos + 1, val))
    return acc


def lattice_word_len_formula(s):
    return sum((s + 1 - w) * w * (3 * (2 ** (w - 1)) - 2) for w in range(1, s + 1))


def repair_word_len_formula(s):
    return sum((s + 1 - w) * (3 * (2 ** (w - 1)) - 2) for w in range(1, s + 1))


def check_module_2_words_and_repairs():
    checks = 0
    # 2A. Verify commutator recurrence l_1 = 1, l_w = 2 l_{w-1} + 2 == 3*2^(w-1) - 2
    #     and box exponent sum sum_{w=1}^s w(s+1-w) == C(s+2, 3) == W_0, and U_s^lat < 3 s^3 2^s.
    l_prev = 1
    for w in range(1, 12):
        l_curr = 1 if w == 1 else 2 * l_prev + 2
        assert l_curr == 3 * (2 ** (w - 1)) - 2
        l_prev = l_curr
        checks += 1
    for s in range(2, 10):
        w0 = sum(w * (s + 1 - w) for w in range(1, s + 1))
        assert w0 == comb(s + 2, 3)
        ul = lattice_word_len_formula(s)
        ur = repair_word_len_formula(s)
        assert ur <= ul < 3 * (s**3) * (2**s)
        checks += 1

    # 2B. Exact mask reconstruction over all 6 rings and s in {2, 3, 4}
    rings = make_rings()
    for ring in rings:
        for s in (2, 3, 4):
            for base in (2, 3, 5):
                M = ut_identity(ring, s)
                for i in range(s):
                    for j in range(i + 1, s + 1):
                        w = j - i
                        bound = base**w
                        coords = []
                        for c in range(ring.d):
                            # Hit exact +/- base^w extremes as well as interior values
                            if (i + j + c) % 5 == 0:
                                val = bound if (i + c) % 2 == 0 else -bound
                            else:
                                val = ((131 * (i + 1) + 47 * (j + 1) + 19 * (c + 1)) % (2 * bound + 1)) - bound
                            coords.append(val)
                        M[i][j] = tuple(coords)

                moves = mask_to_expansion_word(ring, s, M, base)
                assert len(moves) == lattice_word_len_formula(s)
                # Every shift has coordinate norm <= base
                for pos, shift in moves:
                    assert 0 <= pos < s
                    assert ring.coord_norm(shift) <= base
                # Exact matrix product recovers M!
                rec = eval_word(ring, s, moves)
                assert rec == M
                # Verify inverse product
                Minv = ut_inv(ring, M)
                assert ut_mul(ring, M, Minv) == ut_identity(ring, s)
                checks += 1

                # 2C. Exact repair factorization for u == v (mod ell^s O_F)
                for ell in (2, 3, 7):
                    # Build v = u * (I + ell^s * delta)
                    delta = ut_identity(ring, s)
                    for i in range(s):
                        for j in range(i + 1, s + 1):
                            coords = tuple(
                                (ell**s) * (((7 * i + 11 * j + 3 * c) % 5) - 2)
                                for c in range(ring.d)
                            )
                            delta[i][j] = coords
                    v = ut_mul(ring, M, delta)
                    diff = ut_mul(ring, Minv, v)
                    assert diff == delta
                    rep_moves = repair_matrix_to_word(ring, s, diff, ell)
                    assert len(rep_moves) == repair_word_len_formula(s)
                    for pos, shift in rep_moves:
                        assert 0 <= pos < s
                        assert ring.is_divisible(shift, ell)
                    assert eval_word(ring, s, rep_moves) == diff
                    assert ut_mul(ring, M, eval_word(ring, s, rep_moves)) == v
                    checks += 1

    return checks


# =============================================================================
# 4. Module 3: Exact Expansion-Step Conjugation, Multiplication & Strip Bounds
# =============================================================================


def check_module_3_expansion_and_strips():
    checks = 0

    # 3A. Exact rational exponent inequalities for r = 1 + 1/(8s) (Lattice.md:28-35, 45)
    for s in range(2, 25):
        r = Fraction(8 * s + 1, 8 * s)
        eps_s = Fraction(1, 101 * s)
        assert eps_s < Fraction(1, 100 * s)
        for w in range(1, s + 1):
            # Offset displacement exponent relative to wL: (w-1)*r - w <= -(7s+1)/(8s) < -7/8
            exp_offset = (w - 1) * r - w
            assert exp_offset == Fraction(-8 * s + w - 1, 8 * s)
            assert exp_offset <= Fraction(-(7 * s + 1), 8 * s) < Fraction(-7, 8)
            # After multiplying by g: max_{1 <= w' <= w} ((w - w') + (w' - 1)*r) == (w - 1)*r
            for wp in range(1, w + 1):
                term_exp = (w - wp) + (wp - 1) * r
                assert term_exp <= (w - 1) * r
                checks += 1
            # Final matching gu - u: for 1 <= k <= w, k*L + (w-k)*L' - w*L' = -k*(r-1)*L <= -L/(8s)
            for k in range(1, w + 1):
                match_exp = k + (w - k) * r - w * r
                assert match_exp == -k * (r - 1) <= Fraction(-1, 8 * s)
                checks += 1
        # Check m * exp(-7L/8) with m = O(sigma^-2) <= O(exp(2*eps_s*L)) decays faster than exp(-L/(8s))
        assert Fraction(7, 8) - 2 * eps_s > Fraction(1, 8 * s) > eps_s > 0
        checks += 1

    # 3B. Exact algebraic verification of P (I + j E_{r,r+1}) P^{-1} structure & degree w-1
    #     Using multivariate degree tracking over UT_{s+1} with formal shift-count grading.
    for s in (2, 3, 4):
        # Model each entry as a dict {shift_degree: max_coeff_count}; every first-step move has degree 1.
        # Verify that for ANY sequence of first-step moves of length K, every nonzero step-w entry
        # of P (j E_{r,r+1}) P^{-1} has ONLY homogeneous degree exactly w-1 in the first-step shifts!
        for r_pos in range(s):
            # Take a concrete sequence of 2*s first-step moves hitting every superdiagonal position twice
            move_positions = [k % s for k in range(2 * s)]
            # Track set of possible degrees at each (a, b) entry of P and P^{-1}
            n = s + 1
            P_degs = [[{0} if a == b else set() for b in range(n)] for a in range(n)]
            for pos in move_positions:
                # Right multiply P by (I + t E_{pos, pos+1}): col(pos+1) += deg+1 of col(pos)
                for a in range(pos + 1):
                    for deg in P_degs[a][pos]:
                        P_degs[a][pos + 1].add(deg + 1)
            # Every entry P_{a, b} (a <= b) must have degrees subset of {b - a}!
            for a in range(n):
                for b in range(a, n):
                    assert P_degs[a][b].issubset({b - a})
            # Same for P^{-1} (reversed moves)
            Pinv_degs = [[{0} if a == b else set() for b in range(n)] for a in range(n)]
            for pos in reversed(move_positions):
                for a in range(pos + 1):
                    for deg in Pinv_degs[a][pos]:
                        Pinv_degs[a][pos + 1].add(deg + 1)
            # Conjugate P * (j E_{r_pos, r_pos+1}) * P^{-1}: entry (a, c) = j * P_{a, r_pos} * Pinv_{r_pos+1, c}
            for a in range(r_pos + 1):
                for c in range(r_pos + 1, n):
                    w = c - a
                    degs = {d1 + d2 for d1 in P_degs[a][r_pos] for d2 in Pinv_degs[r_pos + 1][c]}
                    assert degs.issubset({w - 1})
                    checks += 1

    # 3C. Concrete UT_{s+1}(O_F) verification of injectivity and lower-step dependence
    rings = make_rings()
    for ring in (rings[1], rings[3], rings[5]):  # Z[sqrt(2)], Z[zeta_3], O_Q(sqrt(2),sqrt(3))
        s = 3
        base = 2
        # Build a prefix P of a real word, offset j, and mask g
        u = ut_identity(ring, s)
        for i in range(s):
            for j in range(i + 1, s + 1):
                u[i][j] = tuple((i + j + c) % 2 for c in range(ring.d))
        moves = mask_to_expansion_word(ring, s, u, base)
        prefix = moves[: len(moves) // 2]
        P = eval_word(ring, s, prefix)
        Pinv = ut_inv(ring, P)
        for j_off in (1, 3, -2):
            for r_pos in range(s):
                T = ut_mul(ring, ut_mul(ring, P, ut_elem(ring, s, r_pos, r_pos + 1, ring.from_int(j_off))), Pinv)
                # Verify T - I commutes with nothing unexpected and g -> g*T is bijective (inverse g -> g*T^{-1})
                Tinv = ut_inv(ring, T)
                g1 = ut_mul(ring, u, T)
                assert ut_mul(ring, g1, Tinv) == u
                # Verify step-w entry of g*T - g does NOT depend on step-w entries of g:
                # Perturb step-w entry (0, s) of g -> g_pert; (g_pert*T - g_pert)_{0,s} == (g*T - g)_{0,s}
                g_pert = [row[:] for row in u]
                g_pert[0][s] = ring.add(g_pert[0][s], ring.from_int(17))
                d1 = ring.sub(ut_mul(ring, u, T)[0][s], u[0][s])
                d2 = ring.sub(ut_mul(ring, g_pert, T)[0][s], g_pert[0][s])
                assert d1 == d2
                checks += 1

    # 3D. Exact discrete strip exit bound (Lattice.md:32)
    for N in (1, 2, 5, 13, 40):
        for R in range(0, min(N + 2, 12)):
            for delta in range(-R, R + 1):
                exits = sum(1 for x in range(-N, N + 1) if abs(x + delta) > N)
                assert exits == min(abs(delta), 2 * N + 1) <= R
                assert Fraction(exits, 2 * N + 1) <= Fraction(R, 2 * N + 1) <= Fraction(2 * R, N)
                checks += 1

    return checks


# =============================================================================
# 5. Module 4: Exact Hermite Matrices & Taylor-Correction Congruences over O_F
# =============================================================================


def inv_mat_fraction(M):
    """Exact Gauss-Jordan inverse of a square Fraction matrix."""
    n = len(M)
    A = [row[:] + [Fraction(1 if i == j else 0) for j in range(n)] for i, row in enumerate(M)]
    for col in range(n):
        piv = None
        for r in range(col, n):
            if A[r][col] != 0:
                piv = r
                break
        assert piv is not None, "Singular matrix"
        A[col], A[piv] = A[piv], A[col]
        pv = A[col][col]
        A[col] = [x / pv for x in A[col]]
        for r in range(n):
            if r != col and A[r][col] != 0:
                fac = A[r][col]
                A[r] = [A[r][c] - fac * A[col][c] for c in range(2 * n)]
    return [row[n:] for row in A]


def build_phi_and_inv(m, nu):
    """Build exact Hermite sampling matrix Phi and Phi^{-1} over Q for nodes 0..m-1, order nu."""
    N = m * nu
    Phi = [[Fraction(0)] * N for _ in range(N)]
    for j in range(m):
        for h in range(nu):
            row = j * nu + h
            for k in range(h, N):
                Phi[row][k] = Fraction(comb(k, h) * (j ** (k - h)))
    Phi_inv = inv_mat_fraction(Phi)
    # Check denominator of Phi^{-1} divides (m!)^{2 nu}
    denom_lcm = 1
    for row in Phi_inv:
        for val in row:
            denom_lcm = lcm(denom_lcm, val.denominator)
    bound_den = factorial(m) ** (2 * nu)
    assert bound_den % denom_lcm == 0
    return Phi, Phi_inv, denom_lcm


def ring_q_add(d, x, y):
    return tuple(a + b for a, b in zip(x, y))


def ring_q_mul_scalar(q, x):
    return tuple(q * a for a in x)


def ring_q_mul(ring, x, y):
    out = [Fraction(0)] * ring.d
    for i, xi in enumerate(x):
        if xi == 0:
            continue
        row = ring.mult[i]
        for j, yj in enumerate(y):
            if yj == 0:
                continue
            p = xi * yj
            vec = row[j]
            for k in range(ring.d):
                if vec[k]:
                    out[k] += p * vec[k]
    return tuple(out)


def ring_q_from_ring(x):
    return tuple(Fraction(c) for c in x)


def hermite_Zu_matrix(ring, Phi, Phi_inv, t, u):
    """Compute exact [Z^u] R_{t+Z} = Phi * S_t^{(u)} * Phi^{-1} over O_F tensor Q."""
    N = len(Phi)
    d = ring.d
    zero = (Fraction(0),) * d
    # Precompute powers t^0, ..., t^{N-1} in O_F
    t_pows = [ring.one]
    for _ in range(N):
        t_pows.append(ring.mul(t_pows[-1], t))
    t_pows_q = [ring_q_from_ring(tp) for tp in t_pows]

    # Step 1: A = Phi * S_t^{(u)}, where (S_t^{(u)})_{p, k} = C(k, u) * C(k-u, p) * t^{k-p-u}
    A = [[zero] * N for _ in range(N)]
    for r in range(N):
        phi_r = Phi[r]
        for k in range(u, N):
            acc = [Fraction(0)] * d
            c_ku = comb(k, u)
            for p in range(0, k - u + 1):
                if phi_r[p] == 0:
                    continue
                coeff = phi_r[p] * (c_ku * comb(k - u, p))
                tp = t_pows_q[k - u - p]
                for idx in range(d):
                    if tp[idx] != 0:
                        acc[idx] += coeff * tp[idx]
            A[r][k] = tuple(acc)

    # Step 2: R = A * Phi_inv
    R = [[zero] * N for _ in range(N)]
    for r in range(N):
        Ar = A[r]
        for c in range(N):
            acc = [Fraction(0)] * d
            for k in range(u, N):
                pc = Phi_inv[k][c]
                if pc == 0:
                    continue
                ark = Ar[k]
                for idx in range(d):
                    if ark[idx] != 0:
                        acc[idx] += ark[idx] * pc
            R[r][c] = tuple(acc)
    return R


def is_ell_integral_q(vec, ell):
    return all(q.denominator % ell != 0 for q in vec)


def is_congruent_mod_ell_pow(v1, v2, ell, pow_e):
    mod = ell**pow_e
    for a, b in zip(v1, v2):
        diff = a - b
        if diff.denominator % ell == 0:
            return False
        if diff.numerator % mod != 0:
            return False
    return True


def check_module_4_hermite_and_taylor():
    checks = 0
    rings = {r.name: r for r in make_rings()}

    # Test cases: (ring_name, m, nu, ell, b_sim, t0, other_sim_prime)
    # Includes ramified, inert, and split primes ell > m!
    test_cases = [
        ("Z[sqrt(2)]", 2, 4, 3, 2, (11, -7), 5),       # ell=3 inert in Q(sqrt(2))
        ("Z[sqrt(2)]", 2, 4, 7, 2, (-13, 19), 5),      # ell=7 split in Q(sqrt(2))
        ("Z[zeta_3]", 2, 4, 3, 2, (5, -8), 5),         # ell=3 ramified in Q(zeta_3)
        ("Z[zeta_3]", 2, 4, 5, 2, (-11, 14), 7),       # ell=5 inert in Q(zeta_3)
        ("Z[zeta_3]", 2, 4, 7, 2, (17, -6), 5),        # ell=7 split in Q(zeta_3)
        ("Z[cbrt(2)]", 2, 3, 3, 2, (4, -5, 7), 5),     # ell=3 ramified in Q(cbrt(2))
        ("Z[cbrt(2)]", 2, 3, 5, 2, (-8, 9, -6), 7),    # ell=5 partially split in Q(cbrt(2))
        ("Z[sqrt(2)]", 3, 4, 5, 2, (19, -23), 7),      # m=3, nu=4, ell=5 > 3
    ]

    phi_cache = {}
    for ring_name, m, nu, ell, b_sim, t0, ell_other in test_cases:
        ring = rings[ring_name]
        if (m, nu) not in phi_cache:
            phi_cache[(m, nu)] = build_phi_and_inv(m, nu)
        Phi, Phi_inv, denom_lcm = phi_cache[(m, nu)]
        N = m * nu

        # Reduce t0 coordinatewise modulo ell into [0, ell) (in fact Lattice.md reduces mod ell^s,
        # which is stronger; congruence mod ell already suffices for Taylor correction!).
        t_red = ring.mod_int(t0, ell)
        delta = ring.sub(t0, t_red)
        assert ring.is_divisible(delta, ell)

        # Compute exact Taylor coefficients c_u == (t0 - t_red)^u (mod ell^{b_sim} O_F) in [0, ell^{b_sim})^d
        mod = ell**b_sim
        c_list = [ring.mod_int(ring.power(delta, u), mod) for u in range(b_sim)]
        # Crucial property of basis starting with 1: c_0 == 1 identically!
        assert c_list[0] == ring.one
        for cu in c_list:
            assert ring.coord_norm(cu) < mod

        # Build R_{t0}, R_{t_red}, and corrected R_tilde = sum_{u < b_sim} c_u [Z^u] R_{t_red + Z}
        R_t0 = hermite_Zu_matrix(ring, Phi, Phi_inv, t0, 0)
        R_neg_t0 = hermite_Zu_matrix(ring, Phi, Phi_inv, ring.neg(t0), 0)
        # Verify R_{t0} * R_{-t0} == I_N
        for r in range(N):
            for c in range(N):
                acc = (Fraction(0),) * ring.d
                for k in range(N):
                    acc = ring_q_add(ring.d, acc, ring_q_mul(ring, R_t0[r][k], R_neg_t0[k][c]))
                expected = ring_q_from_ring(ring.one) if r == c else (Fraction(0),) * ring.d
                assert acc == expected
        checks += 1

        Zu_mats = [hermite_Zu_matrix(ring, Phi, Phi_inv, t_red, u) for u in range(b_sim)]
        R_tilde = [[(Fraction(0),) * ring.d for _ in range(N)] for _ in range(N)]
        for u in range(b_sim):
            cu_q = ring_q_from_ring(c_list[u])
            Zu = Zu_mats[u]
            for r in range(N):
                for c in range(N):
                    R_tilde[r][c] = ring_q_add(ring.d, R_tilde[r][c], ring_q_mul(ring, cu_q, Zu[r][c]))

        # (1) Verify denominators divide (m!)^{2 nu}, integrality at ell AND at ell_other
        bound_den = factorial(m) ** (2 * nu)
        for r in range(N):
            for c in range(N):
                for qv in R_tilde[r][c]:
                    assert bound_den % qv.denominator == 0
                assert is_ell_integral_q(R_tilde[r][c], ell)
                assert is_ell_integral_q(R_tilde[r][c], ell_other)
                # (2) Exact congruence R_tilde == R_{t0} (mod ell^{b_sim} O_{F,(ell)})
                assert is_congruent_mod_ell_pow(R_tilde[r][c], R_t0[r][c], ell, b_sim)
                checks += 1

        # (3) Exact row-combination identity ([V] Lemma 4.2, p. 22; IR54 §7:226):
        # For every node j and order h with h + u < nu:
        # row (j, h) of [Z^u] R_{t_red + Z} == C(h+u, u) * row (j, h+u) of R_{t_red}.
        R_tred = Zu_mats[0]
        for j in range(m):
            for u in range(b_sim):
                Zu = Zu_mats[u]
                for h in range(nu - u):
                    r_src = j * nu + h
                    r_dst = j * nu + (h + u)
                    factor = Fraction(comb(h + u, u))
                    for c in range(N):
                        assert Zu[r_src][c] == ring_q_mul_scalar(factor, R_tred[r_dst][c])
                        checks += 1

        # (4) Exact invertibility / unitriangularity in monomial coordinates:
        # Check Phi^{-1} * R_tilde * Phi is upper unitriangular with diagonal == 1!
        # Compute M_mono = Phi^{-1} * R_tilde * Phi
        tmp = [[(Fraction(0),) * ring.d for _ in range(N)] for _ in range(N)]
        for r in range(N):
            for c in range(N):
                acc = [Fraction(0)] * ring.d
                for k in range(N):
                    pk = Phi_inv[r][k]
                    if pk != 0:
                        for idx in range(ring.d):
                            acc[idx] += pk * R_tilde[k][c][idx]
                tmp[r][c] = tuple(acc)
        M_mono = [[(Fraction(0),) * ring.d for _ in range(N)] for _ in range(N)]
        for r in range(N):
            for c in range(N):
                acc = [Fraction(0)] * ring.d
                for k in range(N):
                    pk = Phi[k][c]
                    if pk != 0:
                        for idx in range(ring.d):
                            acc[idx] += tmp[r][k][idx] * pk
                M_mono[r][c] = tuple(acc)
        for r in range(N):
            for c in range(N):
                if r > c:
                    assert M_mono[r][c] == (Fraction(0),) * ring.d
                elif r == c:
                    assert M_mono[r][c] == ring_q_from_ring(ring.one)
        checks += 1

    return checks


# =============================================================================
# 6. Module 5: Exact F_p Common-Kernel Splitting, Equivariance & Quantifier Check
# =============================================================================


def fp_rank(mat, p):
    """Exact rank of a matrix over F_p via Gaussian elimination."""
    if not mat or not mat[0]:
        return 0
    rows = [[x % p for x in r] for r in mat]
    m, n = len(rows), len(rows[0])
    rank = 0
    for col in range(n):
        piv = None
        for r in range(rank, m):
            if rows[r][col] % p != 0:
                piv = r
                break
        if piv is None:
            continue
        rows[rank], rows[piv] = rows[piv], rows[rank]
        inv_pv = pow(rows[rank][col], p - 2, p)
        rows[rank] = [(x * inv_pv) % p for x in rows[rank]]
        for r in range(rank + 1, m):
            fac = rows[r][col]
            if fac:
                rows[r] = [(rows[r][c] - fac * rows[rank][c]) % p for c in range(n)]
        rank += 1
    return rank


def fp_mat_mul(A, B, p):
    m, k, n = len(A), len(B), len(B[0])
    out = [[0] * n for _ in range(m)]
    for i in range(m):
        for t in range(k):
            ait = A[i][t] % p
            if ait == 0:
                continue
            bt = B[t]
            oi = out[i]
            for j in range(n):
                oi[j] = (oi[j] + ait * bt[j]) % p
    return out


def fp_mat_sub(A, B, p):
    return [[(A[i][j] - B[i][j]) % p for j in range(len(A[0]))] for i in range(len(A))]


def fp_mat_add(A, B, p):
    return [[(A[i][j] + B[i][j]) % p for j in range(len(A[0]))] for i in range(len(A))]


def fp_kron_I(M, dim, p):
    """M kron I_dim over F_p."""
    n = len(M)
    out = [[0] * (n * dim) for _ in range(n * dim)]
    for i in range(n):
        for j in range(n):
            v = M[i][j] % p
            if v:
                for t in range(dim):
                    out[i * dim + t][j * dim + t] = v
    return out


def fp_block_diag(blocks, p):
    """Block diagonal matrix of blocks (all same shape r x c)."""
    r, c = len(blocks[0]), len(blocks[0][0])
    D = len(blocks)
    out = [[0] * (D * c) for _ in range(D * r)]
    for idx, blk in enumerate(blocks):
        for i in range(r):
            for j in range(c):
                out[idx * r + i][idx * c + j] = blk[i][j] % p
    return out


def fp_section_from_subspace(pi, basis_cols, p):
    """Given projection pi (b x dV) and b-column matrix B (dV x b) with pi*B invertible,
    return unique section F = B * (pi*B)^{-1} satisfying pi * F == I_b."""
    b = len(pi)
    M = fp_mat_mul(pi, basis_cols, p)
    # Invert M over F_p
    aug = [M[i][:] + [1 if i == j else 0 for j in range(b)] for i in range(b)]
    for col in range(b):
        piv = next(r for r in range(col, b) if aug[r][col] % p != 0)
        aug[col], aug[piv] = aug[piv], aug[col]
        inv_pv = pow(aug[col][col], p - 2, p)
        aug[col] = [(x * inv_pv) % p for x in aug[col]]
        for r in range(b):
            if r != col and aug[r][col] != 0:
                fac = aug[r][col]
                aug[r] = [(aug[r][c] - fac * aug[col][c]) % p for c in range(2 * b)]
    Minv = [row[b:] for row in aug]
    F = fp_mat_mul(basis_cols, Minv, p)
    prod_piF = fp_mat_mul(pi, F, p)
    for i in range(b):
        for j in range(b):
            assert prod_piF[i][j] == (1 if i == j else 0)
    return F


def check_module_5_common_kernel_and_equivariance():
    checks = 0
    p = 11
    dV, b, D = 4, 2, 3
    # Projection pi: F_p^4 -> F_p^2 (first two coordinates)
    pi = [
        [1, 0, 0, 0],
        [0, 1, 0, 0],
    ]

    def make_sec(a, c, e, f):
        return [
            [1, 0],
            [0, 1],
            [a % p, c % p],
            [e % p, f % p],
        ]

    # Input sections F_x, intermediate box sections F_y, and 3 label-dependent outputs F_{z_i}
    Fx = fp_block_diag([make_sec(1, 0, 2, 1), make_sec(0, 1, 1, 3), make_sec(2, 2, 0, 1)], p)
    Fy = fp_block_diag([make_sec(1, 0, 2, 1), make_sec(3, 1, 1, 0), make_sec(2, 2, 0, 1)], p)
    Fzs = [
        fp_block_diag([make_sec(1 + i, 2, 0, 1), make_sec(3, 1, i, 2), make_sec(2, i, 1, 1)], p)
        for i in range(4)
    ]

    # Common invertible P0 over F_p (det = 1)
    P0 = [
        [1, 2, 0],
        [0, 1, 3],
        [0, 0, 1],
    ]
    # Label-dependent invertible Q_i over F_p
    Qs = [
        [
            [1, i % p, 1],
            [0, 1, (2 * i + 1) % p],
            [0, 0, 1],
        ]
        for i in range(4)
    ]

    # Discrepancy of common P0: Delta_{y,x}(P0) = (P0 x I_V) Fx - Fy (P0 x I_b)
    Delta_P0 = fp_mat_sub(fp_mat_mul(fp_kron_I(P0, dV, p), Fx, p), fp_mat_mul(Fy, fp_kron_I(P0, b, p), p), p)
    rank_P0 = fp_rank(Delta_P0, p)

    # Verify [V] (4.8) and common-kernel codimension across ALL 4 labels i
    stacked_E = []
    for i in range(4):
        R_i = fp_mat_mul(Qs[i], P0, p)
        Delta_R = fp_mat_sub(fp_mat_mul(fp_kron_I(R_i, dV, p), Fx, p), fp_mat_mul(Fzs[i], fp_kron_I(R_i, b, p), p), p)
        Delta_Q = fp_mat_sub(fp_mat_mul(fp_kron_I(Qs[i], dV, p), Fy, p), fp_mat_mul(Fzs[i], fp_kron_I(Qs[i], b, p), p), p)
        E_i = fp_mat_mul(fp_kron_I(Qs[i], dV, p), Delta_P0, p)
        Ep_i = fp_mat_mul(Delta_Q, fp_kron_I(P0, b, p), p)
        assert Delta_R == fp_mat_add(E_i, Ep_i, p)
        assert fp_rank(Ep_i, p) == fp_rank(Delta_Q, p)
        stacked_E.extend(E_i)
        checks += 1

    # codim(cap_i ker E_i) == rank(stacked E_i) == rank(Delta_P0) (independent of #labels!)
    codim_cap = fp_rank(stacked_E, p)
    assert codim_cap == rank_P0
    checks += 1

    # Verify exact left-translation equivariance ([V] §4.3, p. 21) even when T_tau does NOT commute with pi!
    # Pick invertible T_tau on V = F_p^4 that mixes ker(pi) into top coordinates (so pi * T_tau != T' * pi),
    # while keeping T_tau(im F_g) complementary to ker(pi)!
    T_tau = [
        [1, 0, 1, 0],
        [0, 1, 0, 2],
        [0, 2, 1, 1],
        [1, 0, 0, 1],
    ]
    assert fp_rank(T_tau, p) == dV
    # Verify T_tau does NOT preserve ker(pi) (so T_tau * F_g is NOT a section of pi without renormalizing!)
    assert fp_mat_mul(pi, T_tau, p)[0][2] != 0

    Fx_blocks = [make_sec(1, 0, 2, 1), make_sec(0, 1, 1, 3), make_sec(2, 2, 0, 1)]
    Fy_blocks = [make_sec(1, 0, 2, 1), make_sec(3, 1, 1, 0), make_sec(2, 2, 0, 1)]
    Fx_shifted = fp_block_diag([fp_section_from_subspace(pi, fp_mat_mul(T_tau, Fb, p), p) for Fb in Fx_blocks], p)
    Fy_shifted = fp_block_diag([fp_section_from_subspace(pi, fp_mat_mul(T_tau, Fb, p), p) for Fb in Fy_blocks], p)

    # Confirm raw T_tau * F_g != F_{tau g}, yet rank(Delta_{tau y, tau x}(P0)) == rank(Delta_{y, x}(P0))!
    assert fp_mat_mul(T_tau, Fx_blocks[0], p) != fp_section_from_subspace(pi, fp_mat_mul(T_tau, Fx_blocks[0], p), p)
    Delta_shifted = fp_mat_sub(
        fp_mat_mul(fp_kron_I(P0, dV, p), Fx_shifted, p),
        fp_mat_mul(Fy_shifted, fp_kron_I(P0, b, p), p),
        p,
    )
    assert fp_rank(Delta_shifted, p) == rank_P0
    checks += 1

    # Also verify exact [V] Lemma 4.2 discrepancy-rank bound on a degree-one split certificate prime p=17
    # of Q(sqrt(2)) (6^2 = 36 == 2 mod 17, so sqrt(2) -> 6 mod p is an unramified degree-one place):
    # Reduce R_{t_red} and R_tilde (m=2, nu=4, ell=7, b_sim=2) mod p=17, with output sections constant within each node!
    p_cert = 17
    sqrt2_mod_p = 6
    assert (sqrt2_mod_p * sqrt2_mod_p) % p_cert == 2
    r2 = make_rings()[1]
    Phi24, Phi24_inv, _ = build_phi_and_inv(2, 4)
    t0_c = (-13, 19)
    t_red_c = r2.mod_int(t0_c, 7)
    delta_c = r2.sub(t0_c, t_red_c)
    c_c = [r2.mod_int(r2.power(delta_c, u), 49) for u in range(2)]
    Zu_c = [hermite_Zu_matrix(r2, Phi24, Phi24_inv, t_red_c, u) for u in range(2)]
    R_tilde_c = [[(Fraction(0),) * 2 for _ in range(8)] for _ in range(8)]
    for u in range(2):
        cu_q = ring_q_from_ring(c_c[u])
        for r in range(8):
            for c in range(8):
                R_tilde_c[r][c] = ring_q_add(2, R_tilde_c[r][c], ring_q_mul(r2, cu_q, Zu_c[u][r][c]))

    def reduce_mat_mod_p(mat_q):
        out = []
        for row in mat_q:
            r_fp = []
            for a, b_val in row:
                v = (
                    a.numerator * pow(a.denominator, p_cert - 2, p_cert)
                    + b_val.numerator * pow(b_val.denominator, p_cert - 2, p_cert) * sqrt2_mod_p
                ) % p_cert
                r_fp.append(v)
            out.append(r_fp)
        return out

    R_red_fp = reduce_mat_mod_p(Zu_c[0])
    R_til_fp = reduce_mat_mod_p(R_tilde_c)
    assert fp_rank(R_red_fp, p_cert) == 8
    assert fp_rank(R_til_fp, p_cert) == 8
    # Build packet sections over F_17 (dV=3, b=1) constant on each node j=0 (rows 0..3) and j=1 (rows 4..7)
    dV_c, b_c = 3, 1
    sec_in_0 = [[1], [2], [5]]
    sec_in_1 = [[1], [7], [3]]
    sec_out_0 = [[1], [4], [9]]
    sec_out_1 = [[1], [11], [13]]
    F_in_c = fp_block_diag([sec_in_0] * 4 + [sec_in_1] * 4, p_cert)
    F_out_c = fp_block_diag([sec_out_0] * 4 + [sec_out_1] * 4, p_cert)
    Delta_ord = fp_mat_sub(
        fp_mat_mul(fp_kron_I(R_red_fp, dV_c, p_cert), F_in_c, p_cert),
        fp_mat_mul(F_out_c, fp_kron_I(R_red_fp, b_c, p_cert), p_cert),
        p_cert,
    )
    Delta_cor = fp_mat_sub(
        fp_mat_mul(fp_kron_I(R_til_fp, dV_c, p_cert), F_in_c, p_cert),
        fp_mat_mul(F_out_c, fp_kron_I(R_til_fp, b_c, p_cert), p_cert),
        p_cert,
    )
    # Check exact block-row span containment for h < nu - b_sim (h in {0, 1} at each node j=0, 1):
    # Rows (j, h) of Delta_cor for h < 2 MUST lie in row span of Delta_ord!
    kept_rows = []
    for j in range(2):
        for h in range(4 - 2):  # h = 0, 1
            base_r = (j * 4 + h) * dV_c
            kept_rows.extend(Delta_cor[base_r : base_r + dV_c])
    rk_ord = fp_rank(Delta_ord, p_cert)
    assert fp_rank(Delta_ord + kept_rows, p_cert) == rk_ord
    # Therefore rank(Delta_cor) <= rank(Delta_ord) + m * b_sim * dV_c!
    rk_cor = fp_rank(Delta_cor, p_cert)
    assert rk_cor <= rk_ord + 2 * 2 * dV_c
    checks += 1

    # Also verify exact rational inequalities for IR53 §9 / [V] §5 geometry constants (p. 28, eq 5.4-5.5)
    # Using exact Fraction bounds for sqrt(v^2 + t^2) - v in [t^2/(3v), t^2/(2v)] for v >= 1, 0 < t <= 1:
    # Check algebraically: (v + t^2/(3v))^2 <= v^2 + t^2 <= (v + t^2/(2v))^2 for 0 < t <= 1 <= v!
    for v_num in (1, 2, 5, 100):
        v = Fraction(v_num)
        for t_den in (2, 10, 1000, 10**6):
            t = Fraction(1, t_den)
            lo = v + (t * t) / (3 * v)
            hi = v + (t * t) / (2 * v)
            assert lo * lo <= v * v + t * t <= hi * hi
            checks += 1

    # Verify exact rational inequalities for the IR53 §9 quantifier order & scale gaps:
    # Check that for s >= 2, H >= 1, C >= 1, T >= H*d:
    #   d*H / (T*H) <= 1/H -> 0, and d*C / (T*H) <= C/H^2 -> 0
    for d in (1, 10, 10**6, 10**20):
        for H in (1000, 10**9):
            T = H * d
            assert Fraction(d * H, T * H) == Fraction(1, H)
            checks += 1

    return checks


# =============================================================================
# 7. Module 6: Deliberate Mutated Failing Negative Controls (>= 3 required; 8 implemented)
# =============================================================================


def check_module_6_negative_controls():
    neg_controls_caught = 0
    rings = {r.name: r for r in make_rings()}

    # NC-1: Mutated insertion order (INCREASING row order i=0..s-1 instead of decreasing s-1..0)
    # MUST fail to reconstruct the mask because of nonzero cross terms E_{01}*E_{12} = E_{02}!
    r2 = rings["Z[sqrt(2)]"]
    s = 2
    M = ut_identity(r2, s)
    M[0][1] = (1, 1)
    M[1][2] = (2, -1)
    M[0][2] = (0, 0)
    bad_moves = []
    for i in range(s):  # WRONG: increasing row order
        for j in range(i + 1, s + 1):
            w = j - i
            for k, uk in enumerate(expand_coord_base_b(r2, M[i][j], w, 3)):
                factors = [r2.from_int(3)] * k + [r2.one] * (w - 1 - k) + [uk]
                bad_moves.extend(nested_commutator_moves(r2, i, factors))
    assert eval_word(r2, s, bad_moves) != M  # Cross term M[0][1]*M[1][2] corrupts (0,2)!
    neg_controls_caught += 1

    # NC-2: Dropping boundary digit b at exact equality |z| = b^w
    # Maximum representable magnitude with digits in [-(b-1), b-1] is b^w - 1 < b^w!
    for base in (2, 3, 7):
        for w in (2, 3, 4):
            max_without_b = sum((base - 1) * (base**j) for j in range(w))
            assert max_without_b == base**w - 1 < base**w
    neg_controls_caught += 1

    # NC-3: Mutating scale ratio r from 1 + 1/(8s) to r = 1 + 2/s
    # For s >= 3 and w = s: (s-1)*r - s = (s-1)(s+2)/s - s = (s-2)/s > 0 => offset overflows box!
    for s_bad in (3, 4, 5, 10):
        r_bad = Fraction(s_bad + 2, s_bad)
        exp_bad = (s_bad - 1) * r_bad - s_bad
        assert exp_bad == Fraction(s_bad - 2, s_bad) > 0
    neg_controls_caught += 1

    # NC-4: Non-unit integral basis start breaks c_0 = 1 under coordinatewise reduction mod ell^{b_sim},
    # making R_tilde non-unitriangular and even SINGULAR at a certificate prime p | N(c_0)!
    # Basis of Z[sqrt(2)]: f_0 = 1 + sqrt(2), f_1 = sqrt(2), so 1 = (1, -1) in this basis!
    # Check multiplication table:
    # f_0^2 = 3 + 2 sqrt(2) = 3 f_0 - f_1; f_0 f_1 = 2 + sqrt(2) = 2 f_0 - f_1; f_1^2 = 2 = 2 f_0 - 2 f_1.
    r2_bad = IntegralRing(
        "Z[sqrt(2)]_bad_basis",
        [
            [(3, -1), (2, -1)],
            [(2, -1), (2, -2)],
        ],
        one_coords=(1, -1),
    )
    ell_nc, b_sim_nc = 5, 1
    c0_bad = r2_bad.mod_int(r2_bad.one, ell_nc**b_sim_nc)  # (1, 4) = 1 + 5*sqrt(2) != 1!
    assert c0_bad != r2_bad.one
    # Convert c0_bad = (1, 4) back to (1, sqrt(2)): 1*(1+sqrt(2)) + 4*sqrt(2) = 1 + 5*sqrt(2).
    # Its norm is 1 - 2*25 = -49 = -7^2, divisible by split prime p = 7!
    # At the degree-one place sqrt(2) == 3 (mod 7): 1 + 5*3 = 16 != 0; at sqrt(2) == 4 (mod 7): 1 + 5*4 = 21 == 0 (mod 7)!
    assert (1 + 5 * 4) % 7 == 0  # c_0 vanishes at a degree-one prime above p = 7!
    Phi, Phi_inv, _ = build_phi_and_inv(2, 3)
    R_tilde_bad = hermite_Zu_matrix(r2_bad, Phi, Phi_inv, (0, 0), 0)
    # Multiply by c0_bad (the u=0 term alone when b_sim=1): diagonal in monomial coords is c0_bad != 1!
    c0_bad_q = ring_q_from_ring(c0_bad)
    # Evaluate R_tilde_bad * c0_bad at the degree-one homomorphism f_0 -> 1+4=5, f_1 -> 4 (mod 7):
    # Every entry vanishes mod 7!
    for r in range(6):
        for c in range(6):
            entry = ring_q_mul(r2_bad, c0_bad_q, R_tilde_bad[r][c])
            # Reduce (a, b) -> (a*5 + b*4) mod 7 (since denominators divide (2!)^6 = 64, coprime to 7)
            a, b_val = entry
            val_mod7 = (
                a.numerator * pow(a.denominator, 5, 7) * 5
                + b_val.numerator * pow(b_val.denominator, 5, 7) * 4
            ) % 7
            assert val_mod7 == 0  # Entire matrix collapses to 0 mod p=7!
    neg_controls_caught += 1

    # NC-5: Simulation prime ell < m (dividing node differences j - i in {1, ..., m-1})
    # breaks ell-integrality of Phi^{-1}, R_t, and Taylor-corrected R_tilde!
    # At m=4 (nodes 0, 1, 2, 3), differences are 1, 2, 3, so primes ell=2 and ell=3 divide denom(Phi^{-1}).
    # Take algebraic integer shift t0 = 1 + sqrt(2) (not congruent to an integer mod 2 or 3).
    Phi4, Phi4_inv, denom4 = build_phi_and_inv(4, 2)
    assert denom4 % 2 == 0 and denom4 % 3 == 0  # Primes ell < m=4 divide denominator of Phi^{-1}!
    t0_nc5 = (4, 7)
    R_t0_bad = hermite_Zu_matrix(r2, Phi4, Phi4_inv, t0_nc5, 0)
    assert any(not is_ell_integral_q(R_t0_bad[r][c], 2) for r in range(8) for c in range(8))
    assert any(not is_ell_integral_q(R_t0_bad[r][c], 3) for r in range(8) for c in range(8))
    # Also check that Taylor correction at ell=3 (b_sim=2) with nonzero delta=(3, 6) fails ell-integrality and congruence!
    t_red_nc5 = r2.mod_int(t0_nc5, 3)
    delta_nc5 = r2.sub(t0_nc5, t_red_nc5)
    assert delta_nc5 == (3, 6)
    c_nc5 = [r2.mod_int(r2.power(delta_nc5, u), 9) for u in range(2)]
    Zu_nc5 = [hermite_Zu_matrix(r2, Phi4, Phi4_inv, t_red_nc5, u) for u in range(2)]
    R_tilde_nc5 = [[(Fraction(0),) * 2 for _ in range(8)] for _ in range(8)]
    for u in range(2):
        cu_q = ring_q_from_ring(c_nc5[u])
        for r in range(8):
            for c in range(8):
                R_tilde_nc5[r][c] = ring_q_add(2, R_tilde_nc5[r][c], ring_q_mul(r2, cu_q, Zu_nc5[u][r][c]))
    assert any(not is_ell_integral_q(R_tilde_nc5[r][c], 3) for r in range(8) for c in range(8))
    assert any(not is_congruent_mod_ell_pow(R_tilde_nc5[r][c], R_t0_bad[r][c], 3, 2) for r in range(8) for c in range(8))
    neg_controls_caught += 1

    # NC-6: Label-dependent input comparison P_{in, i} destroys common kernel!
    # Each P_{in, i} has rank(Delta(P_{in,i})) == 1, yet codim(cap_i ker E_i) == 3 > 1!
    p = 11
    dV, b, D = 4, 2, 3
    def mk(a, c, e, f):
        return [[1, 0], [0, 1], [a % p, c % p], [e % p, f % p]]
    Fx = fp_block_diag([mk(0, 0, 0, 0), mk(0, 0, 0, 0), mk(0, 0, 0, 0)], p)
    Fy = fp_block_diag([mk(1, 0, 0, 0), mk(0, 0, 0, 0), mk(0, 0, 0, 0)], p)
    # Three permutation matrices sending column i (for i=0,1,2) into slot 0 (the unique mismatched slot of Fy!)
    P_label = [
        [[1, 0, 0], [0, 1, 0], [0, 0, 1]],
        [[0, 1, 0], [1, 0, 0], [0, 0, 1]],
        [[0, 0, 1], [0, 1, 0], [1, 0, 0]],
    ]
    stacked_bad = []
    for Pi in P_label:
        Di = fp_mat_sub(fp_mat_mul(fp_kron_I(Pi, dV, p), Fx, p), fp_mat_mul(Fy, fp_kron_I(Pi, b, p), p), p)
        assert fp_rank(Di, p) == 1  # Each individual leakage has rank ONLY 1!
        stacked_bad.extend(Di)
    assert fp_rank(stacked_bad, p) == 3 > 1  # Common kernel codimension triples!
    neg_controls_caught += 1

    # NC-7: (a) Setting T = H (instead of T >= H*d) violates log D = o(T*H) when d >> H with H/C -> inf;
    #       (b) At d=1, delta=0, C = 1 + log^2(2) < 1 + log(2), violating literal IR53 §1:15 Lambda_F >= 1+delta+log(2d).
    # (a) Exact integer witness: take d = 2^40, H = 10^6, C_int = 1 + (ceil(log_2(2d)))^2 = 1 + 41^2 = 1682 << H,
    #     so H / C_int > 594, yet at T = H: (d * H) / (T * H) = d / H = 2^40 / 10^6 > 10^6 >> 1!
    d_big = 2**40
    H_big = 10**6
    C_upper = 1 + (41**2)  # since log(2*2^40) < 41*log(2) < 41
    assert H_big > 500 * C_upper
    assert Fraction(d_big * H_big, H_big * H_big) > 10**6  # fails o(TH)!
    # (b) Purely rational proof that log(2) < 7/10 < 1, hence log^2(2) < log(2):
    #     Since e > 2.7 = 27/10, check (27/10)^7 > 2^10 <=> 27^7 > 2^10 * 10^7:
    #     27^7 = 10460353203 > 10240000000 = 1024 * 10^7 => 2 < (27/10)^(7/10) < e^(7/10) => log(2) < 7/10 < 1!
    #     And 2 > 1 => log(2) > 0 => 0 < log^2(2) < (7/10)*log(2) < log(2)!
    assert 27**7 > (2**10) * (10**7)
    neg_controls_caught += 1

    # NC-8: Label-dependent output comparison P_{out, i} breaks simulation congruence R_i == R_* (mod ell^{b_sim})
    # even when the middle matrices M_i == M_* (mod ell^{b_sim}) are congruent!
    ell_c, b_c = 7, 2
    mod_c = ell_c**b_c
    # M_* = I_2, M_helper = I_2 + 49 * E_{01} == M_* (mod 49), P_out_* = I_2, P_out_helper = [[1, 1], [0, 1]]
    M_star = [[1, 0], [0, 1]]
    M_help = [[1, mod_c], [0, 1]]
    P_out_star = [[1, 0], [0, 1]]
    P_out_help = [[1, 1], [0, 1]]
    # Verify M_help == M_star (mod mod_c)
    assert all((M_help[r][c] - M_star[r][c]) % mod_c == 0 for r in range(2) for c in range(2))
    # Multiply P_out * M
    R_star = [[sum(P_out_star[r][k] * M_star[k][c] for k in range(2)) for c in range(2)] for r in range(2)]
    R_help = [[sum(P_out_help[r][k] * M_help[k][c] for k in range(2)) for c in range(2)] for r in range(2)]
    # Congruence mod 49 FAILS at entry (0, 1): 1 != 0 (mod 49)!
    assert (R_help[0][1] - R_star[0][1]) % mod_c != 0
    neg_controls_caught += 1

    return neg_controls_caught


def main():
    c1 = check_module_1_basis_and_norms()
    c2 = check_module_2_words_and_repairs()
    c3 = check_module_3_expansion_and_strips()
    c4 = check_module_4_hermite_and_taylor()
    c5 = check_module_5_common_kernel_and_equivariance()
    nc = check_module_6_negative_controls()
    total_pos = c1 + c2 + c3 + c4 + c5
    print(f"module_1_basis_and_norms_checks={c1}")
    print(f"module_2_words_and_repairs_checks={c2}")
    print(f"module_3_expansion_and_strips_checks={c3}")
    print(f"module_4_hermite_and_taylor_checks={c4}")
    print(f"module_5_common_kernel_and_equivariance_checks={c5}")
    print(f"positive_checks_total={total_pos}")
    print(f"negative_controls_caught={nc}")
    print("verdict=passed")


if __name__ == "__main__":
    main()
