"""Independent zero-float audit and counterexample verifier for IR68a (Graphs).

Pure Python standard library only (int, fractions, functools, math).
Zero floats used anywhere in computations or assertions.
Implements exact Z-SNF, exact rational basis-change projection into M_j-basis,
exact p-adic invariant factors (checked at two consecutive precisions),
arbitrary-residue-degree local integer rings, q-Witt ghost lattices, raw vs
V-closed graph intersections, tame averaging formula (4), Artin/Swan conductors
(5), quotient refinement law (6), wild shifted filtration action (7)-(8),
free-disc conormal torsion (9)-(11), dyadic stage-1 discrepancy theorem, global
degree / Arakelov slope budget comparisons, and 8 deliberate mutated failing
negative controls.
"""

from fractions import Fraction
from functools import lru_cache
from math import gcd


# ---------------------------------------------------------------------------
# 1. Exact arithmetic & Smith Normal Form engines (ZERO floats)
# ---------------------------------------------------------------------------

def v_p(p, n):
    """Exact p-adic valuation of a nonzero integer n."""
    assert n != 0, "valuation of zero requested"
    n = abs(n)
    k = 0
    while n % p == 0:
        n //= p
        k += 1
    return k


def phi_pp(p, r):
    """Euler totient phi(p^r) with phi(1) = 1."""
    if r == 0:
        return 1
    return p**r - p**(r - 1)


@lru_cache(maxsize=None)
def q_power_coords(p, r, a):
    """Sparse integer coordinates of q^a in Z[q]/Phi_{p^r}(q).

    Basis is 1, q, ..., q^{phi(p^r)-1}.
    Since Phi_{p^r}(q) = sum_{k=0}^{p-1} q^{k * p^{r-1}} for r >= 1,
    q^a for phi(p^r) <= a < p^r equals -sum_{k=1}^{p-1} q^{a - k*p^{r-1}}.
    """
    a %= p**r
    if a < phi_pp(p, r):
        return ((a, 1),)
    step = p**(r - 1)
    return tuple((a - k * step, -1) for k in range(1, p))


def padic_invariant_exponents(rows, ncols, p, height):
    """Exact p-adic invariant-factor exponents of row span in (Z/p^height Z)^ncols.

    Returns a sorted tuple of exponents e in {0, 1, ..., height-1} (one per
    nonzero pivot) together with total log_p(|image|) = sum(height - e).
    """
    mod = p**height
    cur = [[x % mod for x in row] for row in rows if any(x % mod for x in row)]
    exps = []
    for a in range(height):
        scale = p**a
        pivots = {}
        deeper = []
        for row in cur:
            for col, prow in pivots.items():
                val = row[col]
                if val:
                    q = val // scale
                    row = [(x - q * y) % mod for x, y in zip(row, prow)]
            col = next((i for i, x in enumerate(row) if x % (p * scale)), None)
            if col is not None:
                unit = row[col] // scale
                inv = pow(unit, -1, mod)
                pivots[col] = [(x * inv) % mod for x in row]
            elif any(row):
                deeper.append(row)
        exps.extend([a] * len(pivots))
        cur = []
        for row in deeper:
            for col, prow in pivots.items():
                val = row[col]
                if val:
                    q = val // scale
                    row = [(x - q * y) % mod for x, y in zip(row, prow)]
            if any(row):
                cur.append(row)
    img_len = sum(height - e for e in exps)
    return tuple(exps), img_len


def lattice_snf_and_index(rows, ncols, p, height):
    """Compute exact Z_p-SNF exponents and index of full-rank lattice span in Z_p^ncols.

    Cross-checks precision stability between height-1 and height so no
    higher elementary divisor is truncated.
    """
    exps_lo, len_lo = padic_invariant_exponents(rows, ncols, p, height - 1)
    exps_hi, len_hi = padic_invariant_exponents(rows, ncols, p, height)
    idx_lo = (height - 1) * ncols - len_lo
    idx_hi = height * ncols - len_hi
    assert idx_lo == idx_hi, f"precision {height} insufficient: {idx_lo} vs {idx_hi}"
    assert len(exps_hi) == ncols, f"sublattice not full rank: {len(exps_hi)} != {ncols}"
    assert exps_lo == exps_hi, f"SNF exponents shifted: {exps_lo} vs {exps_hi}"
    return exps_hi, idx_hi


def exact_int_snf(matrix):
    """Exact Smith Normal Form over Z for an integer matrix (m x n).

    Returns the sorted tuple of positive diagonal invariant factors (d_1 | d_2 | ...).
    Used as an independent Z-linear cross-check on explicit witness matrices.
    """
    A = [list(row) for row in matrix]
    m = len(A)
    n = len(A[0]) if m else 0
    k = 0
    diag = []
    while k < m and k < n:
        best = None
        for i in range(k, m):
            for j in range(k, n):
                v = abs(A[i][j])
                if v and (best is None or v < best[0]):
                    best = (v, i, j)
        if best is None:
            break
        _, bi, bj = best
        A[k], A[bi] = A[bi], A[k]
        if bj != k:
            for i in range(m):
                A[i][k], A[i][bj] = A[i][bj], A[i][k]
        if A[k][k] < 0:
            A[k] = [-x for x in A[k]]

        while True:
            changed = False
            piv = A[k][k]
            for i in range(k + 1, m):
                if A[i][k] != 0:
                    q = A[i][k] // piv
                    for j in range(k, n):
                        A[i][j] -= q * A[k][j]
                    if A[i][k] != 0:
                        A[k], A[i] = A[i], A[k]
                        if A[k][k] < 0:
                            A[k] = [-x for x in A[k]]
                        changed = True
                        break
            if changed:
                continue
            piv = A[k][k]
            for j in range(k + 1, n):
                if A[k][j] != 0:
                    q = A[k][j] // piv
                    for i in range(k, m):
                        A[i][j] -= q * A[i][k]
                    if A[k][j] != 0:
                        for i in range(m):
                            A[i][k], A[i][j] = A[i][j], A[i][k]
                        if A[k][k] < 0:
                            A[k] = [-x for x in A[k]]
                        changed = True
                        break
            if changed:
                continue
            piv = A[k][k]
            bad = None
            for i in range(k + 1, m):
                for j in range(k + 1, n):
                    if A[i][j] % piv != 0:
                        bad = i
                        break
                if bad is not None:
                    break
            if bad is not None:
                for j in range(k, n):
                    A[k][j] += A[bad][j]
                continue
            break
        diag.append(A[k][k])
        k += 1
    return tuple(diag)


def invert_rational_matrix(M):
    """Exact inverse of an n x n nonsingular integer/Fraction matrix over Q."""
    n = len(M)
    A = [[Fraction(x) for x in row] + [Fraction(1 if i == j else 0) for j in range(n)]
         for i, row in enumerate(M)]
    for col in range(n):
        piv = next((r for r in range(col, n) if A[r][col] != 0), None)
        assert piv is not None, "matrix singular over Q"
        A[col], A[piv] = A[piv], A[col]
        inv = Fraction(1, A[col][col])
        A[col] = [x * inv for x in A[col]]
        for r in range(n):
            if r != col and A[r][col] != 0:
                fac = A[r][col]
                A[r] = [A[r][c] - fac * A[col][c] for c in range(2 * n)]
    return [row[n:] for row in A]


def express_in_basis(basis_rows, target_rows):
    """Express each row in target_rows as exact integer coords in basis_rows.

    If basis_rows are the rows of an n x n invertible matrix B, solves c * B = v
    over Q and asserts every coordinate c_i is an exact integer.
    """
    B_inv = invert_rational_matrix(basis_rows)
    n = len(basis_rows)
    out = []
    for v in target_rows:
        coords = []
        for j in range(n):
            s = sum(Fraction(v[i]) * B_inv[i][j] for i in range(n))
            assert s.denominator == 1, f"vector not integral in basis: {s}"
            coords.append(s.numerator)
        out.append(coords)
    return out


# ---------------------------------------------------------------------------
# 2. Local integer rings C = O_L mod p^height with arbitrary (e, f) & Galois g
# ---------------------------------------------------------------------------

def hensel_root_of_unity(p, t, height):
    """Lift a primitive t-th root of unity in Z_p (for t | p-1) mod p^height."""
    assert (p - 1) % t == 0 and t > 1
    for x in range(2, p):
        if pow(x, t, p) == 1 and all(pow(x, i, p) != 1 for i in range(1, t)):
            return pow(x, p**(height - 1), p**height)
    raise ValueError("no primitive t-th root mod p")


class LocalRing:
    """Finite free Z_p-algebra C = O_L modulo p^height of rank d = e * f.

    Elements are tuples of length rank = e*f in Z/p^height Z.
    """

    def __init__(self, name, p, e, f, height, one, mul_fn, pi_elt=None, u_basis=None):
        self.name = name
        self.p = p
        self.e = e
        self.f = f
        self.rank = e * f
        self.height = height
        self.mod = p**height
        self.one = one
        self._mul = mul_fn
        self.pi = pi_elt
        self.u_basis = u_basis
        self._pow_cache = {}

    def add(self, x, y):
        m = self.mod
        return tuple((a + b) % m for a, b in zip(x, y))

    def sub(self, x, y):
        m = self.mod
        return tuple((a - b) % m for a, b in zip(x, y))

    def scale(self, c, x):
        m = self.mod
        return tuple((c * a) % m for a in x)

    def mul(self, x, y):
        return self._mul(x, y)

    def power(self, x, exp):
        key = (x, exp)
        if key in self._pow_cache:
            return self._pow_cache[key]
        if exp == 0:
            res = self.one
        elif exp == 1:
            res = x
        else:
            half = self.power(x, exp // 2)
            res = self.mul(half, half)
            if exp & 1:
                res = self.mul(res, x)
        self._pow_cache[key] = res
        return res

    def basis(self):
        return [tuple(1 if i == k else 0 for i in range(self.rank))
                for k in range(self.rank)]

    def verify_automorphism(self, g_imgs):
        """Assert that Z_p-linear map sending basis[k] -> g_imgs[k] is a ring map."""
        assert len(g_imgs) == self.rank
        B = self.basis()

        def apply_g(x):
            acc = [0] * self.rank
            for coeff, img in zip(x, g_imgs):
                if coeff:
                    for i, v in enumerate(img):
                        acc[i] += coeff * v
            m = self.mod
            return tuple(v % m for v in acc)

        assert apply_g(self.one) == self.one, "g does not fix 1"
        for i in range(self.rank):
            for k in range(i, self.rank):
                lhs = apply_g(self.mul(B[i], B[k]))
                rhs = self.mul(g_imgs[i], g_imgs[k])
                assert lhs == rhs, f"g not multiplicative on basis ({i},{k})"
        return apply_g


def make_eisenstein_ring(name, p, e, height, f=1, u_poly=None, pi_poly=None):
    """Construct C = U[pi]/(pi^e - sum_{k=0}^{e-1} c_k pi^k) mod p^height.

    Basis is {w^a * pi^b : 0 <= a < f, 0 <= b < e} indexed by f*b + a.
    """
    mod = p**height
    rank = e * f
    if u_poly is None:
        assert f == 1
        u_poly = ()
    if pi_poly is None:
        pi_poly = [(p % mod,) + (0,) * (f - 1)] + [(0,) * f] * (e - 1)

    def u_mul(a, b):
        tmp = [0] * (2 * f - 1)
        for i in range(f):
            if a[i]:
                for j in range(f):
                    tmp[i + j] += a[i] * b[j]
        for deg in range(2 * f - 2, f - 1, -1):
            c = tmp[deg]
            if c:
                for i in range(f):
                    tmp[deg - f + i] -= c * u_poly[i]
        return tuple(x % mod for x in tmp[:f])

    def mul(x, y):
        blocks = [[0] * f for _ in range(2 * e - 1)]
        for b1 in range(e):
            xb = x[f * b1:f * (b1 + 1)]
            if not any(xb):
                continue
            for b2 in range(e):
                yb = y[f * b2:f * (b2 + 1)]
                if not any(yb):
                    continue
                prod = u_mul(xb, yb)
                tgt = blocks[b1 + b2]
                for i in range(f):
                    tgt[i] += prod[i]
        for deg in range(2 * e - 2, e - 1, -1):
            c = tuple(v % mod for v in blocks[deg])
            if any(c):
                for b in range(e):
                    if any(pi_poly[b]):
                        prod = u_mul(c, pi_poly[b])
                        tgt = blocks[deg - e + b]
                        for i in range(f):
                            tgt[i] += prod[i]
        out = []
        for b in range(e):
            out.extend(v % mod for v in blocks[b])
        return tuple(out)

    one = (1,) + (0,) * (rank - 1)
    pi_elt = tuple(1 if idx == f else 0 for idx in range(rank)) if e > 1 else tuple(
        p % mod if idx == 0 else 0 for idx in range(rank)
    )
    u_basis = [tuple(1 if idx == a else 0 for idx in range(rank)) for a in range(f)]
    return LocalRing(name, p, e, f, height, one, mul, pi_elt=pi_elt, u_basis=u_basis)


def make_cyclotomic_ring(p, depth, height):
    """Construct C = Z_p[zeta_{p^depth}] in power basis 1, zeta, ..., zeta^{e-1}."""
    e = phi_pp(p, depth)
    mod = p**height

    def mul(x, y):
        acc = [0] * e
        for i, vx in enumerate(x):
            if not vx:
                continue
            for j, vy in enumerate(y):
                if not vy:
                    continue
                prod = vx * vy
                for idx, sgn in q_power_coords(p, depth, i + j):
                    acc[idx] += sgn * prod
        return tuple(v % mod for v in acc)

    one = (1,) + (0,) * (e - 1)
    pi_elt = tuple((-1 if i == 0 else (1 if i == 1 else 0)) % mod for i in range(e))
    u_basis = [one]
    return LocalRing(f"Q_{p}(zeta_{p**depth})", p, e, 1, height, one, mul,
                     pi_elt=pi_elt, u_basis=u_basis)


def cyclotomic_auto(ring, p, depth, exp_b):
    """Galois automorphism g_b: zeta -> zeta^b on Q_p(zeta_{p^depth})."""
    e = ring.e
    mod = ring.mod
    imgs = []
    for i in range(e):
        vec = [0] * e
        for idx, sgn in q_power_coords(p, depth, i * exp_b):
            vec[idx] = (vec[idx] + sgn) % mod
        imgs.append(tuple(vec))
    return ring.verify_automorphism(imgs)


# ---------------------------------------------------------------------------
# 3. q-Witt ghost engine: M_j, B_j(g), A_j(g), J_j(m^k), and eq. (4)
# ---------------------------------------------------------------------------

def ghost_dim(ring, j):
    return ring.rank * (ring.p**j)


def layer_offset(ring, r):
    return ring.rank * (ring.p**(r - 1) if r else 0)


def v_teich_ghost(ring, j, s, x, q_exp=0):
    """Ghost vector of q^{q_exp} * V^{j-s} tau_s(x) in prod_{r=0}^j C tensor O_r."""
    p = ring.p
    mod = ring.mod
    rk = ring.rank
    row = [0] * ghost_dim(ring, j)
    scale = p**(j - s)
    for r in range(s + 1):
        val = ring.power(x, p**(s - r))
        start = layer_offset(ring, r)
        for q_idx, sgn in q_power_coords(p, r, q_exp):
            fac = sgn * scale
            base = start + rk * q_idx
            for i, c in enumerate(val):
                row[base + i] = (row[base + i] + fac * c) % mod
    return row


def build_Mj_basis_ghosts(ring, j):
    """Exact Z_p-basis of M_j = W_j(C) in ghost coordinates (length rank*p^j)."""
    p = ring.p
    B = ring.basis()
    rows = []
    for s in range(j + 1):
        for q_exp in range(phi_pp(p, s)):
            for x in B:
                rows.append(v_teich_ghost(ring, j, s, x, q_exp))
    return rows


def build_ideal_Jj_power(ring, j, power_k):
    """Direct IR68 Sec. 2 construction of J_j(m^k) from V^{j-s} q^a tau_s(y), y in m^k."""
    p = ring.p
    pi_k = ring.power(ring.pi, power_k) if power_k > 0 else ring.one
    gens = [ring.mul(pi_k, b) for b in ring.basis()]
    rows = []
    for s in range(j + 1):
        for q_exp in range(phi_pp(p, s)):
            for y in gens:
                rows.append(v_teich_ghost(ring, j, s, y, q_exp))
    return rows


def assert_equal_lattices(rows_a, rows_b, dim, p, height):
    """Assert exact equality of two full-rank Z_p-lattices in Z_p^dim."""
    snf_a, idx_a = lattice_snf_and_index(rows_a, dim, p, height)
    snf_b, idx_b = lattice_snf_and_index(rows_b, dim, p, height)
    _, idx_ab = lattice_snf_and_index(rows_a + rows_b, dim, p, height)
    assert idx_a == idx_b == idx_ab and snf_a == snf_b


def compute_graph_intersections(ring, g_fn, j, check_Mj_index=False):
    """Compute exact SNF/indices of M_j/B_j(g) (raw) and M_j/A_j(g) (V-closed)."""
    p = ring.p
    rk = ring.rank
    dim = ghost_dim(ring, j)
    mod = ring.mod
    B = ring.basis()
    gB = [g_fn(x) for x in B]

    hq1_index = rk * (p**j - 1) // (p - 1)
    if check_Mj_index:
        mj_rows = build_Mj_basis_ghosts(ring, j)
        _, actual_mj_idx = lattice_snf_and_index(mj_rows, dim, p, ring.height)
        assert actual_mj_idx == hq1_index, f"HQ1 mismatch: {actual_mj_idx} vs {hq1_index}"

    def add_stage_products(high, target_rows):
        for sa in range(high + 1):
            for sb in range(high + 1):
                low = min(sa, sb)
                scale = p**(j + high - sa - sb)
                for x in B:
                    x_pows = [ring.power(x, p**(sa - r)) for r in range(low + 1)]
                    for idx_y in range(rk):
                        y, gy = B[idx_y], gB[idx_y]
                        if y == gy:
                            continue
                        coeff = []
                        nonzero = False
                        for r in range(low + 1):
                            exp_y = p**(sb - r)
                            diff_y = ring.sub(ring.power(gy, exp_y), ring.power(y, exp_y))
                            prod = ring.mul(x_pows[r], diff_y)
                            scaled = ring.scale(scale, prod)
                            if any(scaled):
                                nonzero = True
                            coeff.append(scaled)
                        if not nonzero:
                            continue
                        for z in range(p**low):
                            row = [0] * dim
                            for r in range(low + 1):
                                start = layer_offset(ring, r)
                                cr = coeff[r]
                                if not any(cr):
                                    continue
                                for q_idx, sgn in q_power_coords(p, r, z):
                                    base = start + rk * q_idx
                                    for i, val in enumerate(cr):
                                        row[base + i] = (row[base + i] + sgn * val) % mod
                            if any(row):
                                target_rows.append(row)

    raw_rows = []
    add_stage_products(j, raw_rows)
    raw_snf, raw_ghost_idx = lattice_snf_and_index(raw_rows, dim, p, ring.height)
    raw_len = raw_ghost_idx - hq1_index

    closed_rows = list(raw_rows)
    for high in range(j - 1, -1, -1):
        add_stage_products(high, closed_rows)
    closed_snf, closed_ghost_idx = lattice_snf_and_index(closed_rows, dim, p, ring.height)
    closed_len = closed_ghost_idx - hq1_index

    return {
        "raw_len": raw_len,
        "closed_len": closed_len,
        "raw_rows": raw_rows,
        "closed_rows": closed_rows,
        "raw_snf_ghost": raw_snf,
        "closed_snf_ghost": closed_snf,
        "hq1_index": hq1_index,
    }


def verify_eq4_tame_formula(p, e, f, t, j, height, u_poly=None, pi_poly_D=None):
    """Directly verify IR68a eq. (4) for P_H B_j(g) inside W_j(D), D = C^H.

    Works for ANY g in I of order t > 1 with gcd(p, t) = 1 (even e > p-1).
    """
    assert gcd(p, t) == 1 and t > 1 and e % t == 0
    e0 = e // t
    D = make_eisenstein_ring(f"D(p={p},e0={e0},f={f})", p, e0, height, f=f,
                             u_poly=u_poly, pi_poly=pi_poly_D)
    dim_D = ghost_dim(D, j)
    hq1_D = D.rank * (p**j - 1) // (p - 1)
    T = D.pi
    rhs_rows = []
    for a in range(j + 1):
        for b in range(a, j + 1):
            d = b - a
            m_d = (p**d + t - 1) // t
            Tm = D.power(T, m_d)
            for l in range(j - b + 1):
                stage = j - b - l
                T_l = D.power(Tm, p**l)
                for z in D.basis():
                    arg = D.mul(T_l, z)
                    for q_exp in range(phi_pp(p, stage)):
                        vec = v_teich_ghost(D, j, stage, arg, q_exp)
                        if a > 0:
                            pa = p**a
                            vec = [(pa * v) % D.mod for v in vec]
                        if any(vec):
                            rhs_rows.append(vec)
    snf4, ghost_idx4 = lattice_snf_and_index(rhs_rows, dim_D, p, height)
    len4 = ghost_idx4 - hq1_D

    prod_rows = []
    for k in range(j + 1):
        r = j - k
        scale = p**(2 * k)
        start = layer_offset(D, r)
        for z in D.basis():
            tz = D.scale(scale, D.mul(T, z))
            for q_idx in range(phi_pp(p, r)):
                row = [0] * dim_D
                base = start + D.rank * q_idx
                for i, v in enumerate(tz):
                    row[base + i] = v % D.mod
                if any(row):
                    prod_rows.append(row)
    _, ghost_idx_prod = lattice_snf_and_index(prod_rows, dim_D, p, height)
    _, ghost_idx_sum = lattice_snf_and_index(rhs_rows + prod_rows, dim_D, p, height)
    prod_match = (ghost_idx4 == ghost_idx_prod == ghost_idx_sum)
    return len4, snf4, prod_match


# ---------------------------------------------------------------------------
# 4. Exact quotient compatibility & Artin/Swan conductor helpers
# ---------------------------------------------------------------------------

def class_functions_from_deltas(group_elems, id_elem, deltas, f_res):
    """Build exact Fraction class functions a(g) and s(g) from Delta(g) (g != 1)."""
    a_fn = {}
    s_fn = {}
    for g in group_elems:
        if g == id_elem:
            continue
        d = Fraction(deltas[g])
        a_fn[g] = -d
        s_fn[g] = -(d - f_res) if d > f_res else Fraction(0)
    a_fn[id_elem] = -sum(a_fn.values(), Fraction(0))
    s_fn[id_elem] = -sum(s_fn.values(), Fraction(0))
    return a_fn, s_fn


def check_refinement_law(G_elems, H_elems, coset_reps, mul_fn, a_up, a_down):
    """Return dict {rep: (lhs_down, rhs_up_avg, lhs - rhs)} for IR68a eq. (6)."""
    diffs = {}
    H_sz = len(H_elems)
    for rep in coset_reps:
        lhs = a_down[rep]
        rhs = sum(a_up[mul_fn(rep, h)] for h in H_elems) / H_sz
        diffs[rep] = (lhs, rhs, lhs - rhs)
    return diffs


def tame_refinement_excess_formula(f, e, H_size, H0_size, t_bar, p, j):
    """Exact closed-form formula for LHS - RHS of eq. (6) on a_j^raw for tame e <= p-1.

    Let m_1 be the maximal divisor of H0_size coprime to t_bar. Then
      a_j^{raw, L^H}(g_bar) - |H|^{-1} sum_{h in H} a_j^{raw, L}(gh)
        = + f * (e / (|H| * t_bar)) * (prod_{l^b || m_1} (1 + b*(1 - 1/l)) - 1)
            * (1 - p^{-j}) / (p - 1).
    """
    m1 = H0_size
    tmp = t_bar
    d = 2
    while d * d <= tmp:
        if tmp % d == 0:
            while m1 % d == 0:
                m1 //= d
            while tmp % d == 0:
                tmp //= d
        d += 1
    if tmp > 1:
        while m1 % tmp == 0:
            m1 //= tmp
    prod_val = Fraction(1)
    rem = m1
    d = 2
    while d * d <= rem:
        if rem % d == 0:
            b = 0
            while rem % d == 0:
                rem //= d
                b += 1
            prod_val *= (1 + b * Fraction(d - 1, d))
        d += 1
    if rem > 1:
        prod_val *= (1 + Fraction(rem - 1, rem))
    factor_j = Fraction(1 - Fraction(1, p**j), p - 1)
    return Fraction(f * e, H_size * t_bar) * (prod_val - 1) * factor_j


# ---------------------------------------------------------------------------
# 5. Free-disc conormal torsion K_j = J_j(I^2)/J_j(I)^2 (IR68a Sec. 5)
# ---------------------------------------------------------------------------

def verify_free_disc(p, e, j, f=1, u_poly=None):
    """Independent exact SNF check of IR68a eqs. (9)-(11) for C[X], I=(X).

    Verifies BOTH length AND full elementary-divisor multiset of K_{j,w}
    for all 2 <= w <= p^j + 8.
    """
    height = 2 * j + 4
    C = make_eisenstein_ring(f"C(p={p},e={e},f={f})", p, e, height, f=f, u_poly=u_poly)
    rk = C.rank
    B = C.basis()
    total_len = 0
    cases = 0
    for w in range(2, p**j + 9):
        rw = 0
        while p**(rw + 1) <= w - 1:
            rw += 1
        lw = min(v_p(p, w), rw)
        l_eff = min(j, lw)
        dim_w = rk * (p**l_eff)
        full_idx = rk * ((j - l_eff) * (p**l_eff) + (p**l_eff - 1) // (p - 1))
        rows = []
        for u in range(1, w // 2 + 1):
            v = w - u
            max_sa = min(j, v_p(p, u))
            max_sb = min(j, v_p(p, v))
            for sa in range(max_sa + 1):
                for sb in range(max_sb + 1):
                    low = min(sa, sb)
                    assert low <= l_eff
                    scale = p**(2 * j - sa - sb)
                    for x in B:
                        xp = [C.power(x, p**(sa - r)) for r in range(low + 1)]
                        for y in B:
                            coeff = [C.scale(scale, C.mul(xp[r], C.power(y, p**(sb - r))))
                                     for r in range(low + 1)]
                            for z in range(p**low):
                                row = [0] * dim_w
                                for r in range(low + 1):
                                    start = layer_offset(C, r)
                                    cr = coeff[r]
                                    for q_idx, sgn in q_power_coords(p, r, z):
                                        base = start + rk * q_idx
                                        for i, val in enumerate(cr):
                                            row[base + i] = (row[base + i] + sgn * val) % C.mod
                                if any(row):
                                    rows.append(row)
        snf_prod, idx_prod = lattice_snf_and_index(rows, dim_w, p, height)
        actual_len = idx_prod - full_idx
        exp_exp = max(j - rw, 0)
        expected_len = rk * (p**l_eff) * exp_exp
        assert actual_len == expected_len, (p, e, f, j, w, actual_len, expected_len)

        w_basis = build_Mj_basis_ghosts(C, l_eff)
        w_scaled = [[(p**(j - l_eff) * val) % C.mod for val in row] for row in w_basis]
        snf_target, idx_target = lattice_snf_and_index(w_scaled, dim_w, p, height)
        assert idx_target == full_idx
        assert snf_prod == tuple(e0 + exp_exp for e0 in snf_target), (
            f"elementary divisor mismatch at (p={p},e={e},j={j},w={w})"
        )
        total_len += actual_len
        cases += 1

    expected_total = rk * (j * (p**j) - (p**j - 1) // (p - 1))
    assert total_len == expected_total, (p, e, f, j, total_len, expected_total)
    return cases, total_len


# ---------------------------------------------------------------------------
# 6. Witt subtraction polynomials & IR68a Sec. 4 wild action (eqs. (7)-(8))
# ---------------------------------------------------------------------------

def poly_sub(A, B):
    out = dict(A)
    for k, v in B.items():
        nv = out.get(k, 0) - v
        if nv:
            out[k] = nv
        elif k in out:
            del out[k]
    return out


def poly_mul(A, B):
    out = {}
    for (a1, b1), v1 in A.items():
        for (a2, b2), v2 in B.items():
            k = (a1 + a2, b1 + b2)
            out[k] = out.get(k, 0) + v1 * v2
    return {k: v for k, v in out.items() if v}


def poly_pow(A, n):
    res = {(0, 0): 1}
    base = A
    while n:
        if n & 1:
            res = poly_mul(res, base)
        base = poly_mul(base, base)
        n >>= 1
    return res


def poly_scale_div(A, c):
    out = {}
    for k, v in A.items():
        assert v % c == 0, f"non-integral Witt polynomial coeff {v} / {c}"
        out[k] = v // c
    return out


def witt_subtraction_polys(p, max_l):
    """Exact universal integral Witt subtraction polynomials w_l(a, b) in Z[a, b]."""
    a_poly = {(1, 0): 1}
    b_poly = {(0, 1): 1}
    ws = []
    for n in range(max_l + 1):
        rhs = poly_sub(poly_pow(b_poly, p**n), poly_pow(a_poly, p**n))
        for l in range(n):
            term = poly_pow(ws[l], p**(n - l))
            scaled = {k: (p**l) * v for k, v in term.items()}
            rhs = poly_sub(rhs, scaled)
        ws.append(poly_scale_div(rhs, p**n))
    return ws


def verify_sec4_wild_action():
    """Verify exact Witt subtraction identities and IR68a Sec. 4 eqs. (7)-(8)."""
    checks = 0
    for p, max_l in ((2, 3), (3, 2), (5, 1)):
        ws = witt_subtraction_polys(p, max_l)
        for l, wl in enumerate(ws):
            for (i, k), v in wl.items():
                assert i + k == p**l
            assert sum(wl.values()) == 0  # (b - a) | w_l(a, b)
            assert sum(k * v for (i, k), v in wl.items()) == 1  # w_l(1, 1+h) = h mod h^2
            checks += 3

    for p, depth, g_exp, expected_s in ((2, 3, 5, 3), (3, 2, 4, 2)):
        height = 6
        C = make_cyclotomic_ring(p, depth, height)
        g = cyclotomic_auto(C, p, depth, g_exp)
        pi = C.pi
        alpha = C.sub(g(pi), pi)
        B = C.basis()

        def in_m_power(vec, k):
            pk = C.power(pi, k)
            gens = [list(C.mul(pk, b)) for b in B]
            _, idx1 = lattice_snf_and_index(gens, C.rank, p, height)
            _, idx2 = lattice_snf_and_index(gens + [list(vec)], C.rank, p, height)
            return idx1 == idx2

        assert in_m_power(alpha, expected_s + 1) and not in_m_power(alpha, expected_s + 2)
        checks += 1
        for a in range(1, p + 3):
            y = C.power(pi, a)
            diff_y = C.sub(g(y), y)
            lin = C.scale(a, C.mul(alpha, C.power(pi, a - 1)))
            assert in_m_power(diff_y, a + expected_s)
            assert in_m_power(C.sub(diff_y, lin), a + expected_s + 1)
            if a % p != 0:
                assert not in_m_power(diff_y, a + expected_s + 1)
            else:
                assert in_m_power(diff_y, a + expected_s + 1)
            checks += 3

        u = C.add(C.one, pi)
        for n in range(1, p + 2):
            x = C.mul(C.power(pi, n), u)
            gx = g(x)
            lhs = C.mul(pi, C.sub(gx, x))
            rhs = C.scale(n, C.mul(alpha, x))
            assert in_m_power(C.sub(lhs, rhs), n + expected_s + 2)
            checks += 1

        # Verify nontrivial Frobenius twist in F_{p^2} (w^p != w!) for IR68a line 196:
        # (sum n_b c_b)^{p^{j-r}} == sum n_b c_b^{p^{j-r}} in F_{p^2}
        u_poly = (1, 1) if p == 2 else (1, 0)  # w^2+w+1 (p=2), w^2+1 (p=3)
        F2 = make_eisenstein_ring(f"F_{p}^2", p, 1, 1, f=2, u_poly=u_poly)
        w = (0, 1)
        assert F2.power(w, p) != w, "Frobenius on F_{p^2} must be nontrivial"
        for j_test in (1, 2):
            for r in range(j_test + 1):
                exp_f = p**(j_test - r)
                for n1, n2 in ((1, 2), (2, 3), (p - 1, 1)):
                    for c1 in ((1, 1), (0, 1)):
                        for c2 in ((1, 0), (1, p - 1)):
                            comb = F2.add(F2.scale(n1, c1), F2.scale(n2, c2))
                            lhs_f = F2.power(comb, exp_f)
                            rhs_f = F2.add(F2.scale(n1, F2.power(c1, exp_f)),
                                           F2.scale(n2, F2.power(c2, exp_f)))
                            assert lhs_f == rhs_f
                            checks += 1
    return checks


# ---------------------------------------------------------------------------
# 7. Explicit Witnesses W1-W4 & Full Audit Suites
# ---------------------------------------------------------------------------

def run_explicit_witness_W1():
    """W1: Minimal local raw-vs-V-closed counterexample with derived exact 6x6 Z-SNF.

    p = 3, L = Q_3(sqrt(3)), pi^2 = 3, g(pi) = -pi, e = 2, f = 1, t = 2, j = 1.
    """
    p, e, f, j, height = 3, 2, 1, 1, 8
    C = make_eisenstein_ring("Q_3(sqrt(3))", p, e, height, f=1)
    g = C.verify_automorphism([(1, 0), (0, (-1) % C.mod)])
    res = compute_graph_intersections(C, g, j, check_Mj_index=True)
    assert res["raw_len"] == 4 and res["closed_len"] == 3

    # Build exact unreduced integer ghost basis of M_1 (6x6, det = 9 = 3^2)
    # Basis: [V(1), V(pi), tau_1(1), tau_1(pi), q*tau_1(1), q*tau_1(pi)]
    mj_basis = build_Mj_basis_ghosts(C, j)
    assert exact_int_snf(mj_basis) == (1, 1, 1, 1, 3, 3)

    # Construct exact UNREDUCED Z-generators of B_1(g) and A_1(g) directly from products
    # (no mod p^height truncation!) to run exact Z-SNF directly in the M_1-basis!
    def exact_ghost_pair_mul(v1, v2):
        # Exact ghost product in C x (C tensor O_1) over Z (pi^2 = 3, q^2+q+1 = 0)
        def c_mul(a, b):
            return (a[0] * b[0] + 3 * a[1] * b[1], a[0] * b[1] + a[1] * b[0])
        out = [0] * 6
        # Layer 0 (indices 0,1)
        p0 = c_mul(v1[0:2], v2[0:2])
        out[0], out[1] = p0
        # Layer 1: (a0 + a1 q)(b0 + b1 q) = (a0 b0 - a1 b1) + (a0 b1 + a1 b0 - a1 b1) q
        a0, a1 = v1[2:4], v1[4:6]
        b0, b1 = v2[2:4], v2[4:6]
        m00, m01, m10, m11 = c_mul(a0, b0), c_mul(a0, b1), c_mul(a1, b0), c_mul(a1, b1)
        out[2], out[3] = m00[0] - m11[0], m00[1] - m11[1]
        out[4], out[5] = m01[0] + m10[0] - m11[0], m01[1] + m10[1] - m11[1]
        return out

    # Exact Z-basis of M_1 in ghost coords:
    # V(1)=(3,0,0,0,0,0), V(pi)=(0,3,0,0,0,0),
    # tau_1(1)=(1,0,1,0,0,0), tau_1(pi)=(0,3,0,1,0,0),
    # q*tau_1(1)=(1,0,0,0,1,0), q*tau_1(pi)=(0,3,0,0,0,1)
    M1_exact = [
        [3, 0, 0, 0, 0, 0],
        [0, 3, 0, 0, 0, 0],
        [1, 0, 1, 0, 0, 0],
        [0, 3, 0, 1, 0, 0],
        [1, 0, 0, 0, 1, 0],
        [0, 3, 0, 0, 0, 1],
    ]
    assert M1_exact == mj_basis  # matches mod-engine basis identically!
    # Action of g on ghost vector: negates every pi-coordinate (indices 1, 3, 5)
    g_ghost = lambda v: [v[0], -v[1], v[2], -v[3], v[4], -v[5]]
    diffs_M1 = [[gx - x for gx, x in zip(g_ghost(v), v)] for v in M1_exact]
    B1_exact = [exact_ghost_pair_mul(u, d) for u in M1_exact for d in diffs_M1 if any(d)]
    # A_1(g) = B_1(g) + V(B_0(g)) where B_0(g) = m = <pi, 3>, so V(B_0(g)) = <(0,3,0,0,0,0), (9,0,0,0,0,0)>
    V_B0_exact = [[0, 3, 0, 0, 0, 0], [9, 0, 0, 0, 0, 0]]
    A1_exact = B1_exact + V_B0_exact

    # Express BOTH B_1(g) and A_1(g) directly in M_1-basis over Z (no hand-coded 3x3 shortcuts!)
    B1_in_M1 = express_in_basis(M1_exact, B1_exact)
    A1_in_M1 = express_in_basis(M1_exact, A1_exact)
    # Note: 2 is a unit in Z_3; over Z, (g-1) carries a factor of 2 on pi-coords, so compute
    # 3-adic valuations of the EXACT Z-SNF invariant factors!
    snf_B_Z = exact_int_snf(B1_in_M1)
    snf_A_Z = exact_int_snf(A1_in_M1)
    snf_B_3 = tuple(3**v_p(3, d) for d in snf_B_Z)
    snf_A_3 = tuple(3**v_p(3, d) for d in snf_A_Z)
    assert snf_A_3 == (1, 1, 1, 1, 3, 9), f"M_1/A_1 3-SNF mismatch: {snf_A_3} (Z-SNF={snf_A_Z})"
    assert snf_B_3 == (1, 1, 1, 1, 3, 27), f"M_1/B_1 3-SNF mismatch: {snf_B_3} (Z-SNF={snf_B_Z})"
    # Cross-check against invariant 3x3 Z_3-basis matrices (where -2 is inverted):
    assert exact_int_snf([[3, 0, -1], [0, 3, -1], [0, 0, 3]]) == (1, 3, 9)
    assert exact_int_snf([[3, 0, -1], [0, 3, -1], [0, 0, 9]]) == (1, 3, 27)

    # Exact witness element V(pi^2) = V(3) = (9, 0, 0, 0, 0, 0) = 3 * V(1) in M_1-basis:
    v3_ghost = v_teich_ghost(C, 1, 0, C.power(C.pi, 2))
    assert v3_ghost == [9, 0, 0, 0, 0, 0]
    assert express_in_basis(M1_exact, [v3_ghost]) == [[3, 0, 0, 0, 0, 0]]
    _, idx_A = lattice_snf_and_index(res["closed_rows"], 6, p, height)
    _, idx_A_plus = lattice_snf_and_index(res["closed_rows"] + [v3_ghost], 6, p, height)
    assert idx_A == idx_A_plus
    _, idx_B = lattice_snf_and_index(res["raw_rows"], 6, p, height)
    _, idx_B_plus = lattice_snf_and_index(res["raw_rows"] + [v3_ghost], 6, p, height)
    assert idx_B_plus == idx_B - 1
    _, idx_B_plus3 = lattice_snf_and_index(res["raw_rows"] + [[(3 * x) % C.mod for x in v3_ghost]], 6, p, height)
    assert idx_B_plus3 == idx_B

    # Exact lattice equality A_1(g) == J_1(m)
    assert_equal_lattices(res["closed_rows"], build_ideal_Jj_power(C, 1, 1), 6, p, height)

    # Raw Artin conductor of nontrivial char of C_2 is 4/3 (non-integral) vs closed 1
    a_cl, _ = class_functions_from_deltas([0, 1], 0, {1: Fraction(3, 3)}, 1)
    a_rw, _ = class_functions_from_deltas([0, 1], 0, {1: Fraction(4, 3)}, 1)
    assert (a_cl[0] - a_cl[1]) / 2 == Fraction(1)
    assert (a_rw[0] - a_rw[1]) / 2 == Fraction(4, 3)

    # Verify eq. (4) and product lattice on W_1(Z_3)
    len4, _, prod_match = verify_eq4_tame_formula(3, 2, 1, 2, 1, height)
    assert len4 == 4 and prod_match
    return 18


def run_explicit_witness_W2():
    """W2: Minimal tame quotient-compatibility & inflation counterexample.

    p = 7, L = Q_7(7^{1/6}) -> Q_7(7^{1/3}) (C_6 -> C_3) and Q_7(7^{1/2}) (C_6 -> C_2);
    also p = 5, Q_5(5^{1/4}) -> Q_5(5^{1/2}) (C_4 -> C_2, exact cancellation criterion).
    """
    checks = 0
    p, j, height = 7, 1, 7
    L6 = make_eisenstein_ring("Q_7(7^(1/6))", p, 6, height, f=1)
    z6 = hensel_root_of_unity(p, 6, height)
    raw6, cl6 = {}, {}
    for k in range(1, 6):
        zk = pow(z6, k, L6.mod)
        imgs = [tuple(pow(zk, b, L6.mod) if i == b else 0 for i in range(6)) for b in range(6)]
        gk = L6.verify_automorphism(imgs)
        res = compute_graph_intersections(L6, gk, j, check_Mj_index=(k == 1))
        t_ord = 6 // gcd(6, k)
        assert res["closed_len"] == p**j
        assert res["raw_len"] == p**j + (6 // t_ord) * (p**j - 1) // (p - 1)
        raw6[k] = Fraction(res["raw_len"], p**j)
        cl6[k] = Fraction(res["closed_len"], p**j)
        checks += 2
    assert raw6 == {1: Fraction(8, 7), 2: Fraction(9, 7), 3: Fraction(10, 7),
                    4: Fraction(9, 7), 5: Fraction(8, 7)}
    assert sum(int(v * p**j) for v in cl6.values()) == 35
    assert sum(int(v * p**j) for v in raw6.values()) == 44

    L3 = make_eisenstein_ring("Q_7(7^(1/3))", p, 3, height, f=1)
    z3 = pow(z6, 2, L3.mod)
    raw3, cl3 = {}, {}
    for k in (1, 2):
        zk = pow(z3, k, L3.mod)
        imgs = [tuple(pow(zk, b, L3.mod) if i == b else 0 for i in range(3)) for b in range(3)]
        res = compute_graph_intersections(L3, L3.verify_automorphism(imgs), j, check_Mj_index=(k == 1))
        assert res["closed_len"] == 7 and res["raw_len"] == 8
        raw3[k] = Fraction(res["raw_len"], p**j)
        cl3[k] = Fraction(res["closed_len"], p**j)
        checks += 2

    G6 = list(range(6))
    a_cl6, _ = class_functions_from_deltas(G6, 0, cl6, 1)
    a_rw6, _ = class_functions_from_deltas(G6, 0, raw6, 1)
    a_cl3, _ = class_functions_from_deltas([0, 1, 2], 0, cl3, 1)
    a_rw3, _ = class_functions_from_deltas([0, 1, 2], 0, raw3, 1)
    mul6 = lambda x, y: (x + y) % 6
    ref_cl = check_refinement_law(G6, [0, 3], [0, 1, 2], mul6, a_cl6, a_cl3)
    for _, (_, _, diff) in ref_cl.items():
        assert diff == 0
    ref_rw = check_refinement_law(G6, [0, 3], [0, 1, 2], mul6, a_rw6, a_rw3)
    assert ref_rw[1] == (Fraction(-8, 7), Fraction(-17, 14), Fraction(1, 14))
    assert ref_rw[2] == (Fraction(-8, 7), Fraction(-17, 14), Fraction(1, 14))
    assert ref_rw[0] == (Fraction(16, 7), Fraction(17, 7), Fraction(-1, 7))
    assert tame_refinement_excess_formula(f=1, e=6, H_size=2, H0_size=2, t_bar=3, p=7, j=1) == Fraction(1, 14)

    # Artin conductor of nontrivial character chi of C_3 (chi(1)+chi(2) = -1)
    cond_down = (a_rw3[0] - a_rw3[1]) / 3
    cond_up = (a_rw6[0] + a_rw6[3] - Fraction(1, 2) * (a_rw6[1] + a_rw6[4] + a_rw6[2] + a_rw6[5])) / 6
    assert cond_down == Fraction(8, 7) and cond_up == Fraction(17, 14) and cond_down != cond_up
    assert (a_cl3[0] - a_cl3[1]) / 3 == Fraction(1)
    assert (a_cl6[0] + a_cl6[3] - Fraction(1, 2) * (a_cl6[1] + a_cl6[4] + a_cl6[2] + a_cl6[5])) / 6 == Fraction(1)
    checks += 12

    # C_6 -> C_2 (H' = {0, 2, 4})
    L2 = make_eisenstein_ring("Q_7(7^(1/2))", p, 2, height, f=1)
    res2 = compute_graph_intersections(L2, L2.verify_automorphism([(1, 0), (0, (-1) % L2.mod)]), j, check_Mj_index=True)
    assert res2["closed_len"] == 7 and res2["raw_len"] == 8
    a_rw2, _ = class_functions_from_deltas([0, 1], 0, {1: Fraction(8, 7)}, 1)
    ref_rw_c2 = check_refinement_law(G6, [0, 2, 4], [0, 1], mul6, a_rw6, a_rw2)
    assert ref_rw_c2[1] == (Fraction(-8, 7), Fraction(-26, 21), Fraction(2, 21))
    assert tame_refinement_excess_formula(f=1, e=6, H_size=3, H0_size=3, t_bar=2, p=7, j=1) == Fraction(2, 21)
    checks += 5

    # C_4 -> C_2 at p = 5 (every prime of |H_0|=2 divides t_bar=2 => exact cancellation!)
    L4 = make_eisenstein_ring("Q_5(5^(1/4))", 5, 4, 7, f=1)
    z4 = hensel_root_of_unity(5, 4, 7)
    raw4 = {}
    for k in (1, 2, 3):
        zk = pow(z4, k, L4.mod)
        imgs = [tuple(pow(zk, b, L4.mod) if i == b else 0 for i in range(4)) for b in range(4)]
        res = compute_graph_intersections(L4, L4.verify_automorphism(imgs), 1, check_Mj_index=(k == 1))
        raw4[k] = Fraction(res["raw_len"], 5)
    L2_5 = make_eisenstein_ring("Q_5(5^(1/2))", 5, 2, 7, f=1)
    res2_5 = compute_graph_intersections(L2_5, L2_5.verify_automorphism([(1, 0), (0, (-1) % L2_5.mod)]), 1)
    a_rw4, _ = class_functions_from_deltas([0, 1, 2, 3], 0, raw4, 1)
    a_rw2_5, _ = class_functions_from_deltas([0, 1], 0, {1: Fraction(res2_5["raw_len"], 5)}, 1)
    ref_c4 = check_refinement_law([0, 1, 2, 3], [0, 2], [0, 1], lambda x, y: (x + y) % 4, a_rw4, a_rw2_5)
    assert ref_c4[1][2] == 0 and ref_c4[0][2] == 0
    assert tame_refinement_excess_formula(f=1, e=4, H_size=2, H0_size=2, t_bar=2, p=5, j=1) == 0
    assert (a_rw2_5[0] - a_rw2_5[1]) / 2 == Fraction(6, 5)
    assert sum(int(v * 5) for v in raw4.values()) == 19
    checks += 6

    return checks


def run_explicit_witness_W3():
    """W3: Wild quotient-compatibility failures (both signs!) + dyadic stage-1 theorem."""
    checks = 0
    for j in (1, 2):
        h = 2 * j + 6
        L8 = make_cyclotomic_ring(2, 3, h)
        raw8, cl8 = {}, {}
        for g_exp in (3, 5, 7):
            res = compute_graph_intersections(L8, cyclotomic_auto(L8, 2, 3, g_exp), j, check_Mj_index=(g_exp == 3))
            raw8[g_exp] = Fraction(res["raw_len"], 2**j)
            cl8[g_exp] = Fraction(res["closed_len"], 2**j)
            if j == 1:
                i_g = 2**v_p(2, g_exp - 1)
                assert res["raw_len"] - res["closed_len"] == i_g // 2
            checks += 1
        G8 = [1, 3, 5, 7]
        a_cl8, s_cl8 = class_functions_from_deltas(G8, 1, cl8, 1)
        a_rw8, s_rw8 = class_functions_from_deltas(G8, 1, raw8, 1)
        mul8 = lambda x, y: (x * y) % 8

        Lq2 = make_eisenstein_ring("Q_2(sqrt(2))", 2, 2, h, f=1)
        res_q2 = compute_graph_intersections(Lq2, Lq2.verify_automorphism([(1, 0), (0, (-1) % Lq2.mod)]), j, check_Mj_index=True)
        assert_equal_lattices(res_q2["closed_rows"], build_ideal_Jj_power(Lq2, j, 3), ghost_dim(Lq2, j), 2, h)
        assert res_q2["closed_len"] == 3 * (2**j)
        assert res_q2["raw_len"] == 3 * (2**j) + (2**j - 1)
        a_cl_q2, s_cl_q2 = class_functions_from_deltas([1, 3], 1, {3: Fraction(res_q2["closed_len"], 2**j)}, 1)
        a_rw_q2, s_rw_q2 = class_functions_from_deltas([1, 3], 1, {3: Fraction(res_q2["raw_len"], 2**j)}, 1)

        assert check_refinement_law(G8, [1, 7], [1, 3], mul8, a_cl8, a_cl_q2)[3][2] == 0
        assert check_refinement_law(G8, [1, 7], [1, 3], mul8, s_cl8, s_cl_q2)[3][2] == 0
        ref_a_rw = check_refinement_law(G8, [1, 7], [1, 3], mul8, a_rw8, a_rw_q2)
        ref_s_rw = check_refinement_law(G8, [1, 7], [1, 3], mul8, s_rw8, s_rw_q2)
        if j == 1:
            assert ref_a_rw[3] == (Fraction(-7, 2), Fraction(-15, 4), Fraction(1, 4))
            assert ref_s_rw[3] == (Fraction(-5, 2), Fraction(-11, 4), Fraction(1, 4))
            assert (a_rw_q2[1] - a_rw_q2[3]) / 2 == Fraction(7, 2)
            assert (a_rw8[1] + a_rw8[7] - a_rw8[3] - a_rw8[5]) / 4 == Fraction(15, 4)
        else:
            assert ref_a_rw[3] == (Fraction(-15, 4), Fraction(-33, 8), Fraction(3, 8))
            assert ref_s_rw[3] == (Fraction(-11, 4), Fraction(-25, 8), Fraction(3, 8))
            assert (a_rw_q2[1] - a_rw_q2[3]) / 2 == Fraction(15, 4)
            assert (a_rw8[1] + a_rw8[7] - a_rw8[3] - a_rw8[5]) / 4 == Fraction(33, 8)
        checks += 9

        Lqm2 = make_eisenstein_ring("Q_2(sqrt(-2))", 2, 2, h, f=1, pi_poly=[((-2) % (2**h),), (0,)])
        res_qm2 = compute_graph_intersections(Lqm2, Lqm2.verify_automorphism([(1, 0), (0, (-1) % Lqm2.mod)]), j)
        assert res_qm2["raw_len"] == res_q2["raw_len"] and res_qm2["closed_len"] == res_q2["closed_len"]
        checks += 1

    # W3b: OPPOSITE SIGN error! Q_2(zeta_16) -> Q_2(zeta_8) (H = {1, 9}) at j = 1, 2
    for j in (1, 2):
        h = 2 * j + 6
        L16 = make_cyclotomic_ring(2, 4, h)
        L8 = make_cyclotomic_ring(2, 3, h)
        r5_8 = compute_graph_intersections(L8, cyclotomic_auto(L8, 2, 3, 5), j)
        r5_16 = compute_graph_intersections(L16, cyclotomic_auto(L16, 2, 4, 5), j)
        r13_16 = compute_graph_intersections(L16, cyclotomic_auto(L16, 2, 4, 13), j)
        lhs_a = -Fraction(r5_8["raw_len"], 2**j)
        rhs_a = -(Fraction(r5_16["raw_len"], 2**j) + Fraction(r13_16["raw_len"], 2**j)) / 2
        assert -Fraction(r5_8["closed_len"], 2**j) == -(Fraction(r5_16["closed_len"], 2**j) + Fraction(r13_16["closed_len"], 2**j)) / 2
        if j == 1:
            assert lhs_a == Fraction(-5, 1) and rhs_a == Fraction(-5, 1)
        else:
            assert lhs_a == Fraction(-11, 2) and rhs_a == Fraction(-5, 1)
            assert lhs_a - rhs_a == Fraction(-1, 2)
        checks += 4

    # W3c: Odd wild prime p = 3, Q_3(zeta_9) -> Q_3(zeta_9 + zeta_9^{-1}) (H = {1, 8}) at j = 1
    h3 = 7
    L9 = make_cyclotomic_ring(3, 2, h3)
    r4_9 = compute_graph_intersections(L9, cyclotomic_auto(L9, 3, 2, 4), 1)
    r5_9 = compute_graph_intersections(L9, cyclotomic_auto(L9, 3, 2, 5), 1)
    r8_9 = compute_graph_intersections(L9, cyclotomic_auto(L9, 3, 2, 8), 1)
    assert (r4_9["raw_len"], r4_9["closed_len"]) == (11, 9)
    assert (r5_9["raw_len"], r5_9["closed_len"]) == (4, 3)
    assert (r8_9["raw_len"], r8_9["closed_len"]) == (4, 3)
    pi_poly_D3 = [((-3) % (3**h3),), ((-9) % (3**h3),), ((-6) % (3**h3),)]
    len4_g8, _, prod_g8 = verify_eq4_tame_formula(3, 6, 1, 2, 1, h3, pi_poly_D=pi_poly_D3)
    assert len4_g8 == 4 and not prod_g8

    Lcub = make_eisenstein_ring("Q_3(zeta_9+zeta_9^-1)", 3, 3, h3, f=1, pi_poly=pi_poly_D3)
    g_pi = (0, 4 % Lcub.mod, 1)
    g_cub = Lcub.verify_automorphism([Lcub.one, g_pi, Lcub.mul(g_pi, g_pi)])
    rcub = compute_graph_intersections(Lcub, g_cub, 1, check_Mj_index=True)
    assert_equal_lattices(rcub["closed_rows"], build_ideal_Jj_power(Lcub, 1, 2), ghost_dim(Lcub, 1), 3, h3)
    assert (rcub["raw_len"], rcub["closed_len"]) == (7, 6)
    assert -Fraction(rcub["closed_len"], 3) == -(Fraction(r4_9["closed_len"], 3) + Fraction(r5_9["closed_len"], 3)) / 2
    assert -Fraction(rcub["raw_len"], 3) - (-(Fraction(r4_9["raw_len"], 3) + Fraction(r5_9["raw_len"], 3)) / 2) == Fraction(1, 6)
    checks += 9

    # W3d: Dyadic stage-1 theorem check for f = 2 wild extensions
    h2 = 7
    pi_poly_i = [((-2) % (2**h2), 0), ((-2) % (2**h2), 0)]
    Li_f2 = make_eisenstein_ring("Q_2(zeta_3, i)", 2, 2, h2, f=2, u_poly=(1, 1), pi_poly=pi_poly_i)
    m2 = Li_f2.mod
    g_i_f2 = Li_f2.verify_automorphism([
        (1, 0, 0, 0), (0, 1, 0, 0), ((-2) % m2, 0, (-1) % m2, 0), (0, (-2) % m2, 0, (-1) % m2),
    ])
    res_i_f2 = compute_graph_intersections(Li_f2, g_i_f2, 1, check_Mj_index=True)
    assert (res_i_f2["raw_len"], res_i_f2["closed_len"]) == (10, 8)

    Lsq2_f2 = make_eisenstein_ring("Q_2(zeta_3, sqrt(2))", 2, 2, h2, f=2, u_poly=(1, 1))
    g_sq2_f2 = Lsq2_f2.verify_automorphism([
        (1, 0, 0, 0), (0, 1, 0, 0), (0, 0, (-1) % m2, 0), (0, 0, 0, (-1) % m2),
    ])
    res_sq2_f2 = compute_graph_intersections(Lsq2_f2, g_sq2_f2, 1, check_Mj_index=True)
    assert (res_sq2_f2["raw_len"], res_sq2_f2["closed_len"]) == (14, 12)
    checks += 4

    return checks


def run_explicit_witness_W4():
    """W4: Minimal free-disc raw conormal torsion witness (unramified Z_2[X], j=2) with exact Z-SNF."""
    # C = Z_2 (e=1, f=1), B = Z_2[X], I = (X), j = 2.
    # Weights w = 2, 3, 4:
    #   w = 2: l'=0, r(2)=0, J_2(I^2)_2 = V^2(Z_2 X^2) = 4*Z_2, (J_2(I)^2)_2 = (V^2(Z_2 X))^2 = 16*Z_2 => Z/4Z
    #   w = 3: l'=0, r(3)=1, J_2(I^2)_3 = V^2(Z_2 X^3) = 4*Z_2, (J_2(I)^2)_3 = V^2(Z_2 X)*V(Z_2 X^2) = 8*Z_2 => Z/2Z
    #   w = 4: l'=1, r(4)=1, J_2(I^2)_4 = V(W_1(Z_2) tau_1(X^2)) in G_1(Z_2) = Z_2 x Z_2;
    #          basis of W_1(Z_2) in G_1(Z_2): tau_1(1)=(1,1), V(1)=(2,0);
    #          J_2(I^2)_4 basis = [(2, 2), (4, 0)];
    #          (J_2(I)^2)_4 from split 2+2 = V(W_1(Z_2) tau_1(X)) * V(W_1(Z_2) tau_1(X)):
    #          ghost products of [(2,2), (4,0)] with itself: (4,4), (8,0), (16,0) => in J_2(I^2)_4 basis: 2*I_2!
    J2_w4 = [[2, 2], [4, 0]]
    # Products of generators of J_2(I)_2 = [(2,2), (4,0)] with itself (and splits 1+3 -> [(16,0)]):
    prod_w4 = [[4, 4], [8, 0], [16, 0]]
    coords_w4 = express_in_basis(J2_w4, prod_w4)
    snf_w4 = exact_int_snf(coords_w4)
    assert snf_w4 == (2, 2), f"unexpected w=4 SNF: {snf_w4}"  # K_{2,4} = Z/2 (+) Z/2 (length 2)
    assert exact_int_snf(express_in_basis([[4]], [[16]])) == (4,)  # K_{2,2} = Z/4 (length 2)
    assert exact_int_snf(express_in_basis([[4]], [[8]])) == (2,)   # K_{2,3} = Z/2 (length 1)
    # Cross-check with general verify_free_disc engine:
    cases, tot = verify_free_disc(2, 1, 2, f=1)
    assert cases == 11 and tot == 5  # 2 + 1 + 2 = 5, matching 1*1*4*(2 - 3/4) = 5!
    return 5


def run_ir68a_full_audit_suites():
    """Replay & extend all IR68a Sec. 1-6 checks (unramified, f=2, S_3, e>p-1, 47+47+423)."""
    checks = 0

    # A. Outside inertia (unramified Frobenius): B_j(g) = A_j(g) = M_j (length 0)
    for p, u_poly in ((2, (1, 1)), (3, (1, 0)), (5, (2, 0))):
        for j in (0, 1, 2):
            if p == 5 and j == 2:
                continue
            h = 2 * j + 4
            U = make_eisenstein_ring(f"Q_{p}^ur2", p, 1, h, f=2, u_poly=u_poly)
            u1 = u_poly[1]
            g_frob = U.verify_automorphism([(1, 0), ((-u1) % U.mod, (-1) % U.mod)])
            res = compute_graph_intersections(U, g_frob, j, check_Mj_index=True)
            assert res["raw_len"] == 0 and res["closed_len"] == 0
            checks += 2

    # B. Nonabelian S_3 = Gal(Q_2(zeta_3, 2^{1/3})/Q_2): e=3, f=2, I=C_3 (tame, e > p-1)
    for j in (0, 1, 2):
        h = 2 * j + 5
        Ls3 = make_eisenstein_ring("S3(p=2)", 2, 3, h, f=2, u_poly=(1, 1))
        m = Ls3.mod
        sig_imgs = [
            (1, 0, 0, 0, 0, 0), (0, 1, 0, 0, 0, 0),
            (0, 0, 0, 1, 0, 0), (0, 0, (-1) % m, (-1) % m, 0, 0),
            (0, 0, 0, 0, (-1) % m, (-1) % m), (0, 0, 0, 0, 1, 0),
        ]
        res_sig = compute_graph_intersections(Ls3, Ls3.verify_automorphism(sig_imgs), j, check_Mj_index=True)
        if j <= 1:
            assert_equal_lattices(res_sig["closed_rows"], build_ideal_Jj_power(Ls3, j, 1), ghost_dim(Ls3, j), 2, h)
        len4_s3, _, prod_s3 = verify_eq4_tame_formula(2, 3, 2, 3, j, h, u_poly=(1, 1))
        assert res_sig["raw_len"] == len4_s3 == {0: 2, 1: 4, 2: 10}[j]
        assert res_sig["closed_len"] == 2 * (2**j)
        if j >= 1:
            assert not prod_s3
        # Transposition outside inertia
        c_imgs = [
            (1, 0, 0, 0, 0, 0), ((-1) % m, (-1) % m, 0, 0, 0, 0),
            (0, 0, 1, 0, 0, 0), (0, 0, (-1) % m, (-1) % m, 0, 0),
            (0, 0, 0, 0, 1, 0), (0, 0, 0, 0, (-1) % m, (-1) % m),
        ]
        res_c = compute_graph_intersections(Ls3, Ls3.verify_automorphism(c_imgs), j)
        assert res_c["raw_len"] == 0 and res_c["closed_len"] == 0
        # At j = 2 check Artin conductor of 2-dim irrep rho_2 of S_3:
        # chi(1)=2, chi(sigma)=chi(sigma^2)=-1, chi(transposition)=0
        if j == 2:
            # Closed: a(1)=4, a(sig)=a(sig^2)=-2 => (4*2 + 2*(-2)*(-1))/6 = 2
            # Raw: a_raw(1)=5, a_raw(sig)=a_raw(sig^2)=-5/2 => (5*2 + 2*(-5/2)*(-1))/6 = 5/2
            d_cl = Fraction(res_sig["closed_len"], 4)
            d_rw = Fraction(res_sig["raw_len"], 4)
            assert (2 * d_cl * 2 + 2 * (-d_cl) * (-1)) / 6 == Fraction(2)
            assert (2 * d_rw * 2 + 2 * (-d_rw) * (-1)) / 6 == Fraction(5, 2)
        checks += 7

    # C. Tame e > p-1: p=3, e=4, t=2, f=1 (pi^4=3, g(pi)=-pi) at j=0,1,2
    for j in (0, 1, 2):
        h = 2 * j + 5
        L = make_eisenstein_ring("Q_3(3^(1/4))", 3, 4, h, f=1)
        g = L.verify_automorphism([tuple(((-1)**b if i == b else 0) % L.mod for i in range(4))
                                   for b in range(4)])
        res = compute_graph_intersections(L, g, j, check_Mj_index=True)
        len4, _, prod_m = verify_eq4_tame_formula(3, 4, 1, 2, j, h)
        assert res["raw_len"] == len4
        assert res["closed_len"] == 3**j
        assert res["raw_len"] - res["closed_len"] == {0: 0, 1: 1, 2: 4}[j]
        if j >= 1:
            assert not prod_m
            assert res["raw_len"] - res["closed_len"] != (4 // 2) * (3**j - 1) // 2
        checks += 4

    # D. Tame f=2 extension in e <= p-1 range: p=3, e=2, t=2, f=2 (j=0,1,2)
    for j in (0, 1, 2):
        h = 2 * j + 5
        L = make_eisenstein_ring("Q_3(i,sqrt(3))", 3, 2, h, f=2, u_poly=(1, 0))
        m = L.mod
        g_in = L.verify_automorphism([(1, 0, 0, 0), (0, 1, 0, 0),
                                      (0, 0, (-1) % m, 0), (0, 0, 0, (-1) % m)])
        res_in = compute_graph_intersections(L, g_in, j, check_Mj_index=True)
        assert res_in["closed_len"] == 2 * (3**j)
        assert res_in["raw_len"] - res_in["closed_len"] == 2 * (2 // 2) * (3**j - 1) // 2
        g_ur = L.verify_automorphism([(1, 0, 0, 0), (0, (-1) % m, 0, 0),
                                      (0, 0, 1, 0), (0, 0, 0, (-1) % m)])
        res_ur = compute_graph_intersections(L, g_ur, j)
        assert res_ur["raw_len"] == 0 and res_ur["closed_len"] == 0
        if j == 1:
            assert Fraction(res_in["raw_len"], 3) / 2 == Fraction(4, 3)
        checks += 5

    # E. Full 47 tame graph pairs of IR68a Sec. 6 (e <= p-1, f=1) + eq. (4) & product lattice
    tame_count = 0
    for p in (3, 5, 7, 11, 13):
        for e in range(2, p):
            if (p - 1) % e != 0:
                continue
            for t in range(2, e + 1):
                if e % t != 0:
                    continue
                for j in range(4):
                    if e * (p**j) <= 80:
                        h = 2 * j + 5
                        L = make_eisenstein_ring(f"tame({p},{e},{t})", p, e, h, f=1)
                        zt = hensel_root_of_unity(p, t, h)
                        imgs = [tuple(pow(zt, b, L.mod) if i == b else 0 for i in range(e))
                                for b in range(e)]
                        g = L.verify_automorphism(imgs)
                        res = compute_graph_intersections(L, g, j)
                        assert res["closed_len"] == p**j
                        assert res["raw_len"] - res["closed_len"] == (e // t) * (p**j - 1) // (p - 1)
                        if (e // t) * (p**j) <= 25:
                            len4, _, pm = verify_eq4_tame_formula(p, e, 1, t, j, h)
                            assert len4 == res["raw_len"] and pm
                        tame_count += 1
    assert tame_count == 47, f"expected 47 tame pairs, got {tame_count}"
    checks += tame_count

    # F. Full 47 cyclotomic graph pairs of IR68a Sec. 6 + exact J_j(m^i) check
    wild_count = 0
    for p, depth in ((2, 2), (2, 3), (2, 4), (3, 2)):
        e = phi_pp(p, depth)
        for g_exp in range(2, p**depth):
            if gcd(p, g_exp) != 1:
                continue
            for j in range(4):
                if e * (p**j) <= 50:
                    h = 2 * j + 5
                    L = make_cyclotomic_ring(p, depth, h)
                    g = cyclotomic_auto(L, p, depth, g_exp)
                    res = compute_graph_intersections(L, g, j)
                    i_g = p**v_p(p, g_exp - 1)
                    assert res["closed_len"] == (p**j) * i_g
                    assert 0 <= res["raw_len"] - res["closed_len"] <= (e - 1) * (p**j - 1) // (p - 1)
                    if p == 2 and j == 1:
                        assert res["raw_len"] - res["closed_len"] == min(i_g, e) // 2
                    if e * (p**j) <= 16:
                        assert_equal_lattices(res["closed_rows"], build_ideal_Jj_power(L, j, i_g),
                                              ghost_dim(L, j), p, h)
                    wild_count += 1
    assert wild_count == 47, f"expected 47 cyclotomic pairs, got {wild_count}"
    checks += wild_count

    # G. Full 423 free-disc matrices of IR68a Sec. 6 + f=2 extension
    disc_cases = 0
    for p in (2, 3, 5, 7):
        for j in range(4):
            for e in (1, 2, 3):
                if e * (p**j) <= 45:
                    cnt, _ = verify_free_disc(p, e, j, f=1)
                    disc_cases += cnt
    assert disc_cases == 423, f"expected 423 free-disc cases, got {disc_cases}"
    cnt_f2, tot_f2 = verify_free_disc(2, 1, 2, f=2, u_poly=(1, 1))
    assert cnt_f2 == 11 and tot_f2 == 10
    checks += disc_cases + cnt_f2

    return checks, tame_count, wild_count, disc_cases


def run_global_degree_budget_checks():
    """Exact Fraction verification of global degree & Arakelov slope budget impact."""
    checks = 0

    def prod_formula(e):
        rem = e
        out = Fraction(1)
        d = 2
        while d * d <= rem:
            if rem % d == 0:
                a = 0
                while rem % d == 0:
                    rem //= d
                    a += 1
                out *= (1 + a * Fraction(d - 1, d))
            d += 1
        if rem > 1:
            out *= (1 + Fraction(rem - 1, rem))
        return out - 1

    for e in range(2, 61):
        direct = sum(Fraction(1, e // gcd(e, k)) for k in range(1, e))
        assert direct == prod_formula(e)
        tau_e = sum(1 for d in range(1, e + 1) if e % d == 0)
        assert direct <= tau_e - 1
        checks += 2

    for a in range(2, 13):
        e = 2**(a - 1)
        sum_i = sum(2**v_p(2, b - 1) for b in range(3, 2**a, 2))
        assert sum_i == (a - 1) * e
        raw_diff_sum_j1 = sum(2**(v_p(2, b - 1) - 1) for b in range(3, 2**a, 2))
        assert raw_diff_sum_j1 == sum_i // 2
        norm_delta_coeff = Fraction(sum_i, e)
        norm_raw_excess_coeff = Fraction(raw_diff_sum_j1, 2 * e)
        assert norm_delta_coeff == Fraction(a - 1)
        assert norm_raw_excess_coeff == Fraction(a - 1, 4)
        assert norm_raw_excess_coeff / norm_delta_coeff == Fraction(1, 4)
        checks += 3

    for a, diff_sum_j2, expected_ratio in ((2, 3, Fraction(3, 8)),
                                           (3, 12, Fraction(3, 8)),
                                           (4, 32, Fraction(1, 3))):
        e = 2**(a - 1)
        assert Fraction(diff_sum_j2, e * 4) / Fraction(a - 1) == expected_ratio
        checks += 1

    for p in (2, 3, 5, 7):
        prev = Fraction(-1)
        for j in range(1, 8):
            coeff = Fraction(j) - Fraction(1 - Fraction(1, p**j), p - 1)
            assert coeff > prev
            assert coeff > Fraction(j) - Fraction(1, p - 1)
            assert coeff == Fraction(j * (p**j) - (p**j - 1) // (p - 1), p**j)
            prev = coeff
            checks += 2

    expected_p2 = [Fraction(1, 2), Fraction(5, 4), Fraction(17, 8),
                   Fraction(49, 16), Fraction(129, 32)]
    for j, exp_val in enumerate(expected_p2, start=1):
        assert Fraction(j) - Fraction(1 - Fraction(1, 2**j), 1) == exp_val
        checks += 1

    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29):
        c1 = Fraction(1) - Fraction(1, p)
        assert c1 >= Fraction(1, 2)
        if p >= 3:
            assert c1 >= Fraction(2, 3)
        checks += 1

    return checks


# ---------------------------------------------------------------------------
# 8. Deliberate mutated failing negative controls (8 distinct NCs)
# ---------------------------------------------------------------------------

def run_negative_controls():
    """Each NC verifies valid setup first, then asserts the mutated claim raises AssertionError."""
    results = []

    def expect_fail(name, setup_fn, mutated_claim_fn):
        ctx = setup_fn()
        failed = False
        msg = ""
        try:
            mutated_claim_fn(ctx)
        except AssertionError as exc:
            failed = True
            msg = str(exc)
        assert failed, f"NEGATIVE CONTROL {name} UNEXPECTEDLY PASSED!"
        results.append((name, msg))

    # NC1: Equating raw unclosed B_1(g) and V-closed A_1(g) on p=3, Q_3(sqrt(3)), j=1
    def nc1_setup():
        C = make_eisenstein_ring("NC1_Q3(sqrt3)", 3, 2, 7, f=1)
        g = C.verify_automorphism([(1, 0), (0, (-1) % C.mod)])
        res = compute_graph_intersections(C, g, 1, check_Mj_index=True)
        assert res["closed_len"] == 3 and res["raw_len"] == 4
        return res

    def nc1_mutated(res):
        assert res["raw_len"] == res["closed_len"], (
            f"mutated raw==closed failed: {res['raw_len']} != {res['closed_len']}"
        )

    expect_fail("NC1_equate_raw_and_vclosed_graph", nc1_setup, nc1_mutated)

    # NC2: Raw unclosed quotient compatibility (6) on tame C_6 -> C_3 at p=7, j=1
    def nc2_setup():
        p, h = 7, 7
        L6 = make_eisenstein_ring("NC2_L6", p, 6, h, f=1)
        z6 = hensel_root_of_unity(p, 6, h)
        r1 = compute_graph_intersections(L6, L6.verify_automorphism(
            [tuple(pow(z6, b, L6.mod) if i == b else 0 for i in range(6)) for b in range(6)]), 1)
        r4 = compute_graph_intersections(L6, L6.verify_automorphism(
            [tuple(pow(z6, 4 * b, L6.mod) if i == b else 0 for i in range(6)) for b in range(6)]), 1)
        L3 = make_eisenstein_ring("NC2_L3", p, 3, h, f=1)
        z3 = pow(z6, 2, L3.mod)
        rd = compute_graph_intersections(L3, L3.verify_automorphism(
            [tuple(pow(z3, b, L3.mod) if i == b else 0 for i in range(3)) for b in range(3)]), 1)
        assert Fraction(rd["closed_len"], 7) == (Fraction(r1["closed_len"], 7) + Fraction(r4["closed_len"], 7)) / 2
        return rd, r1, r4

    def nc2_mutated(ctx):
        rd, r1, r4 = ctx
        lhs = -Fraction(rd["raw_len"], 7)
        rhs = -(Fraction(r1["raw_len"], 7) + Fraction(r4["raw_len"], 7)) / 2
        assert lhs == rhs, f"mutated raw tame eq.(6) failed: {lhs} != {rhs}"

    expect_fail("NC2_raw_quotient_compatibility_tame", nc2_setup, nc2_mutated)

    # NC3: Raw unclosed quotient compatibility (6) on wild Q_2(zeta_8) -> Q_2(sqrt(2)) (j=1, positive error +1/4)
    def nc3_setup():
        h = 8
        L8 = make_cyclotomic_ring(2, 3, h)
        r3 = compute_graph_intersections(L8, cyclotomic_auto(L8, 2, 3, 3), 1)
        r5 = compute_graph_intersections(L8, cyclotomic_auto(L8, 2, 3, 5), 1)
        Lq2 = make_eisenstein_ring("NC3_Lq2", 2, 2, h, f=1)
        rd = compute_graph_intersections(Lq2, Lq2.verify_automorphism([(1, 0), (0, (-1) % Lq2.mod)]), 1)
        assert Fraction(rd["closed_len"], 2) == (Fraction(r3["closed_len"], 2) + Fraction(r5["closed_len"], 2)) / 2
        return rd, r3, r5

    def nc3_mutated(ctx):
        rd, r3, r5 = ctx
        lhs = -Fraction(rd["raw_len"], 2)
        rhs = -(Fraction(r3["raw_len"], 2) + Fraction(r5["raw_len"], 2)) / 2
        assert lhs == rhs, f"mutated raw wild eq.(6) failed: {lhs} != {rhs}"

    expect_fail("NC3_raw_quotient_compatibility_wild_pos", nc3_setup, nc3_mutated)

    # NC4: Opposite-sign wild quotient compatibility failure: Q_2(zeta_16) -> Q_2(zeta_8) at j=2 (negative error -1/2)
    def nc4_setup():
        h = 10
        L16 = make_cyclotomic_ring(2, 4, h)
        L8 = make_cyclotomic_ring(2, 3, h)
        rd = compute_graph_intersections(L8, cyclotomic_auto(L8, 2, 3, 5), 2)
        r5 = compute_graph_intersections(L16, cyclotomic_auto(L16, 2, 4, 5), 2)
        r13 = compute_graph_intersections(L16, cyclotomic_auto(L16, 2, 4, 13), 2)
        assert Fraction(rd["closed_len"], 4) == (Fraction(r5["closed_len"], 4) + Fraction(r13["closed_len"], 4)) / 2
        return rd, r5, r13

    def nc4_mutated(ctx):
        rd, r5, r13 = ctx
        lhs = -Fraction(rd["raw_len"], 4)
        rhs = -(Fraction(r5["raw_len"], 4) + Fraction(r13["raw_len"], 4)) / 2
        assert lhs == rhs, f"mutated raw wild opposite-sign eq.(6) failed: {lhs} != {rhs}"

    expect_fail("NC4_raw_quotient_compatibility_wild_neg", nc4_setup, nc4_mutated)

    # NC5: Dropping quotient torsion K_j = J_j(I^2)/J_j(I)^2 on unramified free disc Z_2[X], j=2
    def nc5_setup():
        cases, tot = verify_free_disc(2, 1, 2, f=1)
        assert cases == 11 and tot == 5
        return tot

    def nc5_mutated(tot):
        assert tot == 0, f"mutated drop-torsion K_2==0 failed: ell(K_2) = {tot} != 0"

    expect_fail("NC5_drop_quotient_torsion_free_disc", nc5_setup, nc5_mutated)

    # NC6: Ignoring ramification threshold e <= p-1 in eq. (3) on p=3, e=4, t=2, j=1
    def nc6_setup():
        L = make_eisenstein_ring("NC6_e4", 3, 4, 7, f=1)
        g = L.verify_automorphism([tuple(((-1)**b if i == b else 0) % L.mod for i in range(4)) for b in range(4)])
        res = compute_graph_intersections(L, g, 1, check_Mj_index=True)
        len4, _, _ = verify_eq4_tame_formula(3, 4, 1, 2, 1, 7)
        assert res["raw_len"] == len4 == 4 and res["closed_len"] == 3
        return res

    def nc6_mutated(res):
        pred_eq3 = (4 // 2) * (3**1 - 1) // (3 - 1)
        actual = res["raw_len"] - res["closed_len"]
        assert actual == pred_eq3, f"mutated eq.(3) beyond e<=p-1 failed: actual {actual} != {pred_eq3}"

    expect_fail("NC6_ignore_ramification_bound_eq3", nc6_setup, nc6_mutated)

    # NC7: Ignoring non-transverse wild shift s = i(g)-1 on Q_2(zeta_8), g_5 (s=3, a=1)
    def nc7_setup():
        C = make_cyclotomic_ring(2, 3, 6)
        g5 = cyclotomic_auto(C, 2, 3, 5)
        diff = C.sub(g5(C.pi), C.pi)
        B = C.basis()

        def in_mk(v, k):
            pk = C.power(C.pi, k)
            gens = [list(C.mul(pk, b)) for b in B]
            _, i1 = lattice_snf_and_index(gens, C.rank, 2, 6)
            _, i2 = lattice_snf_and_index(gens + [list(v)], C.rank, 2, 6)
            return i1 == i2

        assert in_mk(diff, 4) and not in_mk(diff, 5)
        return diff, in_mk

    def nc7_mutated(ctx):
        diff, in_mk = ctx
        assert not in_mk(diff, 2), "mutated unshifted wild action nonzero failed: diff lies in m^4 subset m^2"

    expect_fail("NC7_ignore_nontransverse_wild_shift", nc7_setup, nc7_mutated)

    # NC8: Equating raw unclosed regular-representation sum with trace-dual length ell(S_1(0)) on Q_2(zeta_8)
    def nc8_setup():
        L8 = make_cyclotomic_ring(2, 3, 8)
        raw_sum = cl_sum = 0
        for g_exp in (3, 5, 7):
            res = compute_graph_intersections(L8, cyclotomic_auto(L8, 2, 3, g_exp), 1)
            raw_sum += res["raw_len"]
            cl_sum += res["closed_len"]
        assert cl_sum == 16 and raw_sum == 20
        return raw_sum, cl_sum

    def nc8_mutated(ctx):
        raw_sum, cl_sum = ctx
        assert raw_sum == cl_sum, f"mutated raw sum == ell(S_1(0)) failed: {raw_sum} != {cl_sum}"

    expect_fail("NC8_equate_raw_sum_with_trace_dual", nc8_setup, nc8_mutated)

    return results


# ---------------------------------------------------------------------------
# 9. Main entry point
# ---------------------------------------------------------------------------

def main():
    c_w1 = run_explicit_witness_W1()
    c_w2 = run_explicit_witness_W2()
    c_w3 = run_explicit_witness_W3()
    c_w4 = run_explicit_witness_W4()
    c_s4 = verify_sec4_wild_action()
    c_full, tame_n, wild_n, disc_n = run_ir68a_full_audit_suites()
    c_glob = run_global_degree_budget_checks()
    nc_results = run_negative_controls()

    total_checks = c_w1 + c_w2 + c_w3 + c_w4 + c_s4 + c_full + c_glob
    print("=== Graphs (IR68a) Independent Zero-Float Audit Summary ===")
    print(f"W1 (p=3 Q_3(sqrt(3)) j=1 derived 6x6 Z-SNF):     {c_w1} checks passed")
    print(f"W2 (p=7 C_6->C_3,C_2 & p=5 C_4->C_2 tame ref.):  {c_w2} checks passed")
    print(f"W3 (wild dyadic & p=3 ref. + dyadic j=1 thm):    {c_w3} checks passed")
    print(f"W4 (unramified Z_2[X] j=2 free-disc Z-SNF):      {c_w4} checks passed")
    print(f"Sec4 (Witt subtraction & wild shifted F_p^2):    {c_s4} checks passed")
    print(f"IR68a full replay+extensions (tame={tame_n}, wild={wild_n}, disc={disc_n}): {c_full} checks passed")
    print(f"Global degree & Arakelov slope budget checks:    {c_glob} checks passed")
    print(f"TOTAL positive checks passed:                    {total_checks}")
    print(f"TOTAL deliberate failing negative controls:      {len(nc_results)}/{len(nc_results)} caught AssertionError")
    for name, msg in nc_results:
        print(f"  [NC-CAUGHT] {name}: {msg}")
    print("VERDICT: passed (all positive assertions & negative controls verified, zero floats)")


if __name__ == "__main__":
    main()
