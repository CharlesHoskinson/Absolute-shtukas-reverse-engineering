"""Exact arithmetic verification for Order (scaled and general orders).

Pure Python standard library only (int, fractions.Fraction, math.gcd, math.isqrt,
itertools). Zero floating-point operations are used anywhere in the proofs or
assertions. Tests conductor, index, multiplicative closure, condition-number and
product constants, exact coordinate division, congruence surjectivity mod l^s and
mod l^{b_sim}, next p-adic digit revival for uniform scaled orders O_f = Z + f*O_F
and general orders (partial-split ideal-conductor, monogenic non-maximal, and
ultrametric tree orders), tightened pure-O_f line bounds, multi-prime CRT/GS
cost blowup checks, and six deliberate failing negative controls (NC1-NC6).
"""

from fractions import Fraction
from itertools import product
from math import gcd, isqrt


# ---------------------------------------------------------------------------
# Exact integer and Fraction linear algebra utilities (zero floats)
# ---------------------------------------------------------------------------

def ceil_div(a: int, b: int) -> int:
    assert b > 0
    return (a + b - 1) // b


def v_p(n: int, p: int) -> int:
    assert n != 0 and p >= 2
    n = abs(n)
    k = 0
    while n % p == 0:
        n //= p
        k += 1
    return k


def exact_det(mat: list[list[int]]) -> int:
    """Bareiss fraction-free exact integer determinant."""
    n = len(mat)
    a = [row[:] for row in mat]
    sign = 1
    prev_pivot = 1
    for k in range(n):
        pivot_row = None
        for i in range(k, n):
            if a[i][k] != 0:
                pivot_row = i
                break
        if pivot_row is None:
            return 0
        if pivot_row != k:
            a[k], a[pivot_row] = a[pivot_row], a[k]
            sign = -sign
        pivot = a[k][k]
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                num = a[i][j] * pivot - a[i][k] * a[k][j]
                assert num % prev_pivot == 0
                a[i][j] = num // prev_pivot
            a[i][k] = 0
        prev_pivot = pivot
    return sign * a[n - 1][n - 1]


def exact_inv_frac(mat: list[list[int]]) -> list[list[Fraction]]:
    """Exact Gauss-Jordan inverse over Q using Fraction."""
    n = len(mat)
    aug = [
        [Fraction(mat[i][j]) for j in range(n)]
        + [Fraction(1 if i == j else 0) for j in range(n)]
        for i in range(n)
    ]
    for col in range(n):
        piv = None
        for r in range(col, n):
            if aug[r][col] != 0:
                piv = r
                break
        assert piv is not None, "Singular matrix in exact_inv_frac"
        if piv != col:
            aug[col], aug[piv] = aug[piv], aug[col]
        pv = aug[col][col]
        aug[col] = [x / pv for x in aug[col]]
        for r in range(n):
            if r != col and aug[r][col] != 0:
                factor = aug[r][col]
                aug[r] = [aug[r][c] - factor * aug[col][c] for c in range(2 * n)]
    return [row[n:] for row in aug]


def mat_vec_frac(mat: list[list[Fraction]], vec: list[int]) -> list[Fraction]:
    return [sum(row[j] * vec[j] for j in range(len(vec))) for row in mat]


def smith_normal_form_diag(mat: list[list[int]]) -> list[int]:
    """Exact Smith Normal Form positive diagonal entries (e_1 | e_2 | ... | e_r)."""
    m = len(mat)
    n = len(mat[0])
    a = [row[:] for row in mat]
    r = 0
    for _ in range(min(m, n)):
        # Find nonzero entry with smallest abs value in submatrix a[r:, r:]
        while True:
            best = None
            for i in range(r, m):
                for j in range(r, n):
                    val = abs(a[i][j])
                    if val != 0 and (best is None or val < best[0]):
                        best = (val, i, j)
            if best is None:
                return _finalize_snf(a, m, n)
            _, bi, bj = best
            if bi != r:
                a[r], a[bi] = a[bi], a[r]
            if bj != r:
                for i in range(m):
                    a[i][r], a[i][bj] = a[i][bj], a[i][r]
            if a[r][r] < 0:
                a[r] = [-x for x in a[r]]
            piv = a[r][r]
            changed = False
            for i in range(r + 1, m):
                if a[i][r] != 0:
                    q = a[i][r] // piv
                    for j in range(r, n):
                        a[i][j] -= q * a[r][j]
                    if a[i][r] != 0:
                        changed = True
            if changed:
                continue
            for j in range(r + 1, n):
                if a[r][j] != 0:
                    q = a[r][j] // piv
                    for i in range(r, m):
                        a[i][j] -= q * a[i][r]
                    if a[r][j] != 0:
                        changed = True
            if changed:
                continue
            # Check divisibility of the remaining block a[r+1:, r+1:] by piv
            bad = None
            for i in range(r + 1, m):
                for j in range(r + 1, n):
                    if a[i][j] % piv != 0:
                        bad = (i, j)
                        break
                if bad is not None:
                    break
            if bad is not None:
                bi, _ = bad
                for j in range(r, n):
                    a[r][j] += a[bi][j]
                continue
            break
        r += 1
    return _finalize_snf(a, m, n)


def _finalize_snf(a: list[list[int]], m: int, n: int) -> list[int]:
    diag = []
    for i in range(min(m, n)):
        if a[i][i] != 0:
            diag.append(abs(a[i][i]))
    for i in range(len(diag) - 1):
        assert diag[i + 1] % diag[i] == 0
    return diag


def hensel_lift_poly_root(coeffs: list[int], r0: int, p: int, k: int) -> int:
    """Lift a simple root r0 of f(x) = sum coeffs[i] x^i mod p to mod p^k."""
    def eval_f(x: int, mod: int) -> int:
        acc = 0
        pw = 1
        for c in coeffs:
            acc = (acc + c * pw) % mod
            pw = (pw * x) % mod
        return acc

    def eval_df(x: int, mod: int) -> int:
        acc = 0
        pw = 1
        for i in range(1, len(coeffs)):
            acc = (acc + i * coeffs[i] * pw) % mod
            pw = (pw * x) % mod
        return acc

    r = r0 % p
    assert eval_f(r, p) == 0
    assert eval_df(r, p) % p != 0
    cur_mod = p
    for _ in range(1, k):
        next_mod = cur_mod * p
        fv = eval_f(r, next_mod)
        assert fv % cur_mod == 0
        dfv = eval_df(r, p)
        step = ((-fv // cur_mod) * pow(dfv, -1, p)) % p
        r = (r + step * cur_mod) % next_mod
        cur_mod = next_mod
    assert eval_f(r, p ** k) == 0
    return r


# ---------------------------------------------------------------------------
# Maximal order O_F and suborder / lattice representation
# ---------------------------------------------------------------------------

class MaximalOrder:
    """Ring of integers O_F with basis w_0=1, w_1, ..., w_{d-1}."""

    def __init__(self, name: str, mult_table: list[list[list[int]]]):
        self.name = name
        self.d = len(mult_table)
        self.mult_table = mult_table
        # Verify w_0 = 1 acts as identity
        for i in range(self.d):
            unit_vec = [1 if k == i else 0 for k in range(self.d)]
            assert self.mult_table[0][i] == unit_vec
            assert self.mult_table[i][0] == unit_vec
        # Verify commutativity and associativity
        for i in range(self.d):
            for j in range(self.d):
                assert self.mult_table[i][j] == self.mult_table[j][i]
        for i in range(self.d):
            for j in range(self.d):
                for k in range(self.d):
                    e_i = [1 if t == i else 0 for t in range(self.d)]
                    e_j = [1 if t == j else 0 for t in range(self.d)]
                    e_k = [1 if t == k else 0 for t in range(self.d)]
                    assert self.mul(self.mul(e_i, e_j), e_k) == self.mul(e_i, self.mul(e_j, e_k))

    def mul(self, x: list[int], y: list[int]) -> list[int]:
        out = [0] * self.d
        for i in range(self.d):
            xi = x[i]
            if xi == 0:
                continue
            for j in range(self.d):
                yj = y[j]
                if yj == 0:
                    continue
                xy = xi * yj
                row = self.mult_table[i][j]
                for k in range(self.d):
                    out[k] += xy * row[k]
        return out

    def mul_matrix(self, x: list[int]) -> list[list[int]]:
        """Matrix rho(x) in O_F basis: column j is x * w_j."""
        cols = []
        for j in range(self.d):
            ej = [1 if t == j else 0 for t in range(self.d)]
            cols.append(self.mul(x, ej))
        return [[cols[j][i] for j in range(self.d)] for i in range(self.d)]

    def trace(self, x: list[int]) -> int:
        m = self.mul_matrix(x)
        return sum(m[i][i] for i in range(self.d))

    def discriminant(self) -> int:
        gram = []
        for i in range(self.d):
            row = []
            for j in range(self.d):
                row.append(self.trace(self.mult_table[i][j]))
            gram.append(row)
        return exact_det(gram)

    def uniform_scaled_order_cols(self, f: int) -> list[list[int]]:
        """Columns for O_f = Z + f*O_F: u_0 = 1, u_i = f*w_i (i >= 1)."""
        cols = [[1] + [0] * (self.d - 1)]
        for i in range(1, self.d):
            col = [0] * self.d
            col[i] = f
            cols.append(col)
        return cols


def analyze_sublattice(O_F: MaximalOrder, basis_cols: list[list[int]]) -> dict:
    """Exact analysis of a full-rank sublattice U <= O_F (columns = basis vectors)."""
    d = O_F.d
    assert len(basis_cols) == d
    # Convert columns to matrix U (entry [row][col] = basis_cols[col][row])
    U = [[basis_cols[j][i] for j in range(d)] for i in range(d)]
    idx = abs(exact_det(U))
    assert idx > 0
    U_inv = exact_inv_frac(U)
    snf = smith_normal_form_diag(U)
    assert len(snf) == d
    prod_snf = 1
    for e in snf:
        prod_snf *= e
    assert prod_snf == idx
    f0 = snf[-1]  # exp(O_F / U)

    # Check 1 in lattice
    one_coords = mat_vec_frac(U_inv, [1] + [0] * (d - 1))
    contains_one = all(c.denominator == 1 for c in one_coords)

    # Check multiplicative closure and compute exact max product norm on basis
    closed = True
    closure_witness = None
    max_prod_coord = 0
    for i in range(d):
        for j in range(i, d):
            prod_vec = O_F.mul(basis_cols[i], basis_cols[j])
            coords = mat_vec_frac(U_inv, prod_vec)
            if not all(c.denominator == 1 for c in coords):
                closed = False
                if closure_witness is None:
                    closure_witness = (i, j, prod_vec, coords)
            else:
                local_max = max(abs(c.numerator) for c in coords)
                if local_max > max_prod_coord:
                    max_prod_coord = local_max

    # Compute exact conductor ideal f(O) = {x in O_F : x * O_F <= O} when closed & 1 in O
    cond_norm = None
    cond_invariants = None
    if closed and contains_one:
        # f0 * U_inv is an integer matrix
        f0_Uinv = []
        for row in U_inv:
            int_row = []
            for c in row:
                val = c * f0
                assert val.denominator == 1
                int_row.append(val.numerator)
            f0_Uinv.append(int_row)
        # Stack A_j = (f0 * U_inv) * rho(w_j) for j = 0..d-1
        stacked = []
        for j in range(d):
            ej = [1 if t == j else 0 for t in range(d)]
            rho_j = O_F.mul_matrix(ej)
            for r in range(d):
                row_vec = [
                    sum(f0_Uinv[r][t] * rho_j[t][c] for t in range(d))
                    for c in range(d)
                ]
                stacked.append(row_vec)
        s_diag = smith_normal_form_diag(stacked)
        assert len(s_diag) == d
        cond_invariants = sorted(f0 // gcd(f0, s) for s in s_diag)
        cn = 1
        for ci in cond_invariants:
            cn *= ci
        cond_norm = cn

    return {
        "U": U,
        "U_inv": U_inv,
        "index": idx,
        "snf": snf,
        "f0": f0,
        "contains_one": contains_one,
        "closed": closed,
        "closure_witness": closure_witness,
        "max_prod_coord": max_prod_coord,
        "cond_norm": cond_norm,
        "cond_invariants": cond_invariants,
    }


def verify_split_embeddings(O_F: MaximalOrder, p: int, k: int, emb_basis: list[list[int]]) -> None:
    """Verify d distinct ring homomorphisms O_F -> Z/p^k Z."""
    d = O_F.d
    mod = p ** k
    assert len(emb_basis) == d
    # Check pairwise distinct mod p
    mod_p_tuples = [tuple(val % p for val in emb) for emb in emb_basis]
    assert len(set(mod_p_tuples)) == d
    # Check ring homomorphism on all basis pairs
    for emb in emb_basis:
        assert emb[0] % mod == 1
        for i in range(d):
            for j in range(d):
                lhs = (emb[i] * emb[j]) % mod
                rhs = sum(O_F.mult_table[i][j][t] * emb[t] for t in range(d)) % mod
                assert lhs == rhs


def eval_emb(emb: list[int], vec: list[int], mod: int) -> int:
    return sum(emb[i] * vec[i] for i in range(len(vec))) % mod


def analyze_padic_structure(
    O_F: MaximalOrder,
    basis_cols: list[list[int]],
    p: int,
    max_k: int,
    emb_basis: list[list[int]],
) -> dict:
    """Compute exact pairwise separation a_O(r,t), N_k, dim(K_m), and index relation."""
    d = O_F.d
    mod = p ** max_k
    # Pairwise separation valuations a_O(r,t) = min_i v_p(sigma_t(u_i) - sigma_r(u_i))
    sep = {}
    for r in range(d):
        for t in range(r + 1, d):
            vals = []
            for u in basis_cols:
                diff = (eval_emb(emb_basis[t], u, mod) - eval_emb(emb_basis[r], u, mod)) % mod
                if diff == 0:
                    vals.append(max_k)
                else:
                    vals.append(v_p(diff, p))
            a_rt = min(vals)
            assert a_rt < max_k, "Increase max_k to resolve separation valuation"
            sep[(r, t)] = a_rt
            sep[(t, r)] = a_rt

    # Verify exact ultrametric inequality a(r,w) >= min(a(r,t), a(t,w))
    for r in range(d):
        for t in range(d):
            for w in range(d):
                if r != t and t != w and r != w:
                    assert sep[(r, w)] >= min(sep[(r, t)], sep[(t, w)])

    # Equivalence class counts N_k for k = 1..max_k
    N_k = {}
    for k in range(1, max_k + 1):
        # Union-find / BFS on r ~_k t iff a(r,t) >= k
        seen = set()
        classes = 0
        for r in range(d):
            if r in seen:
                continue
            classes += 1
            for t in range(d):
                if t == r or sep[(r, t)] >= k:
                    seen.add(t)
        N_k[k] = classes
    assert N_k[max_k] == d

    # Exact dim_{F_p}(K_m) for m = 1..max_k via Z/p^m Z image filtration
    # E_m = image of Z-span of basis_cols in (Z/p^m Z)^d via Phi_m
    # A vector x in Z^d gives Phi_m(U x) = 0 mod p^{m-1} iff M_{m-1} x = 0 mod p^{m-1}.
    # Because Phi_k : O_F/p^k O_F -> (Z/p^k Z)^d is an isomorphism,
    # dim K_m = rank_{F_p} of (O cap p^{m-1} O_F) / p^m O_F inside p^{m-1} O_F / p^m O_F = F_p^d!
    # Using SNF of U: in the SNF basis of O_F, O = diag(e_1, ..., e_d) Z^d.
    # For each coordinate i with a_i = v_p(e_i), coordinate i contributes to K_m iff a_i <= m - 1!
    # We compute dim K_m BOTH directly via Phi_m kernel AND verify against SNF a_i!
    U = [[basis_cols[j][i] for j in range(d)] for i in range(d)]
    snf = smith_normal_form_diag(U)
    a_snf = [v_p(e, p) for e in snf]

    # Direct computation of dim K_m from Phi_m without using SNF:
    # For m = 1..max_k, find exact Z-basis of L_{m-1} = {x in Z^d : U x in p^{m-1} Z^d}
    # by computing image of U mod p^{m-1} and projecting U x / p^{m-1} mod p.
    # Equivalently, U^{-1} * p^{m-1} * e_i? Even simpler: let H_m = image of
    # [U | p^m I_d] in Z^d / p^m Z^d: its index in Z^d is prod_{j=1}^m p^{d - dim K_j}!
    # Compute exact index [Z^d : U Z^d + p^m Z^d] via SNF of [U | p^m I_d]!
    dim_K = {}
    prev_val = 0
    for m in range(1, max_k + 1):
        pm = p ** m
        aug = [U[r] + [pm if r == c else 0 for c in range(d)] for r in range(d)]
        diag_m = smith_normal_form_diag(aug)
        val_m = sum(v_p(x, p) for x in diag_m)
        codim_m = val_m - prev_val
        dim_K[m] = d - codim_m
        prev_val = val_m
        # Verify against SNF formula: #{i : a_snf[i] <= m - 1}
        assert dim_K[m] == sum(1 for ai in a_snf if ai <= m - 1)
        # Verify Theorem B inequality: dim K_m <= N_m(O, p)
        assert dim_K[m] <= N_k[m]

    # Verify exact local index formula v_p([O_F : O]) = sum_{m=1}^{max_k} (d - dim K_m)
    vp_idx = sum(a_snf)
    assert vp_idx == sum(d - dim_K[m] for m in range(1, max_k + 1))
    assert vp_idx >= sum(d - N_k[m] for m in range(1, max_k + 1))

    return {
        "sep": sep,
        "a_max": max(sep.values()),
        "N_k": N_k,
        "dim_K": dim_K,
        "vp_index": vp_idx,
        "sum_d_minus_N": sum(d - N_k[m] for m in range(1, max_k + 1)),
    }


def check_congruence_and_division(
    O_F: MaximalOrder,
    basis_cols: list[list[int]],
    ell: int,
    k: int,
) -> dict:
    """Exact cokernel size and kernel index of pi_k : O -> O_F / ell^k O_F."""
    d = O_F.d
    U = [[basis_cols[j][i] for j in range(d)] for i in range(d)]
    snf = smith_normal_form_diag(U)
    a_ell = [v_p(e, ell) for e in snf]
    # Exact cokernel |O_F / (O + ell^k O_F)| via SNF of [U | ell^k I_d]
    lk = ell ** k
    aug = [U[r] + [lk if r == c else 0 for c in range(d)] for r in range(d)]
    coker_snf = smith_normal_form_diag(aug)
    coker_size = 1
    for x in coker_snf:
        coker_size *= x
    expected_coker = 1
    for ai in a_ell:
        expected_coker *= ell ** min(ai, k)
    assert coker_size == expected_coker
    surjective = (coker_size == 1)
    assert surjective == (a_ell[-1] == 0)
    return {
        "coker_size": coker_size,
        "surjective": surjective,
        "kernel_index_over_lkO": coker_size,
        "a_ell": a_ell,
    }


def build_tree_order_basis(
    O_F: MaximalOrder,
    p: int,
    h: int,
    emb_basis: list[list[int]],
    labels: list[tuple[int, ...]],
) -> list[list[int]]:
    """Construct exact Z-basis of O_tree = Phi_h^{-1}(E_tree) inside O_F."""
    d = O_F.d
    mod = p ** h
    # Construct CRT matrix M_crt: row r is emb_basis[r] mod p^h
    # Invert M_crt modulo p^h via Hensel lifting of inverse over Z/p^h Z
    # First invert M_crt mod p over F_p
    a = [[emb_basis[r][c] % p for c in range(d)] + [1 if r == c else 0 for c in range(d)] for r in range(d)]
    for col in range(d):
        piv = None
        for r in range(col, d):
            if a[r][col] != 0:
                piv = r
                break
        assert piv is not None
        a[col], a[piv] = a[piv], a[col]
        inv_pv = pow(a[col][col], -1, p)
        a[col] = [(x * inv_pv) % p for x in a[col]]
        for r in range(d):
            if r != col and a[r][col] != 0:
                fac = a[r][col]
                a[r] = [(a[r][c] - fac * a[col][c]) % p for c in range(2 * d)]
    inv_m = [row[d:] for row in a]
    # Newton lift inv_m <- inv_m * (2I - M * inv_m) mod p^{2^t} until >= p^h
    cur_mod = p
    while cur_mod < mod:
        next_mod = min(mod, cur_mod * cur_mod)
        # Compute M * inv_m mod next_mod
        prod_m = [
            [
                sum(emb_basis[i][t] * inv_m[t][j] for t in range(d)) % next_mod
                for j in range(d)
            ]
            for i in range(d)
        ]
        two_minus = [
            [((2 if i == j else 0) - prod_m[i][j]) % next_mod for j in range(d)]
            for i in range(d)
        ]
        inv_m = [
            [
                sum(inv_m[i][t] * two_minus[t][j] for t in range(d)) % next_mod
                for j in range(d)
            ]
            for i in range(d)
        ]
        cur_mod = next_mod
    # Verify M_crt * inv_m == I mod p^h
    for i in range(d):
        for j in range(d):
            val = sum(emb_basis[i][t] * inv_m[t][j] for t in range(d)) % mod
            assert val == (1 if i == j else 0)

    def crt_lift(target: list[int]) -> list[int]:
        vec = [
            sum(inv_m[i][j] * target[j] for j in range(d)) % mod
            for i in range(d)
        ]
        for r in range(d):
            assert eval_emb(emb_basis[r], vec, mod) == target[r] % mod
        return vec

    # Build exact generating set of E_tree inside (Z/p^h Z)^d:
    # For each level m = 0..h-1 and each prefix pref of length m+1,
    # indicator vector p^m * 1_{prefix == pref} lies in E_tree!
    # Wait: for m=0, prefix length 1 -> indicator of w_0 = c (mod p^h) has x_w = x_{w'} whenever w_0 = w'_0!
    # For general m in 0..h-1, prefix of length m+1 -> p^m * 1_{prefix == pref}:
    #   - For j <= m: p^m * 1 === 0 mod p^j (all equal!)
    #   - For j >= m+1: if (w_0..w_{j-1}) == (w'_0..w'_{j-1}), then prefixes of length m+1 also match, so equal!
    # Plus p^h * O_F!
    # Even better: we can select a direct Z-basis of size d without redundant generators!
    # Choose canonical tree-basis of E_tree as a Z/p^h Z-submodule:
    # Start with 1 = (1,...,1). At each level m = 0..h-1, for each parent prefix P of length m,
    # drop one child (covered by parent) and keep p^m * 1_{child} for the remaining children!
    # Total count: 1 + sum_{m=0}^{h-1} (#parents_m * (#children - 1)) = #leaves = d!
    basis_cols = [[1] + [0] * (d - 1)]  # u_0 = 1
    for m in range(h):
        # Group indices by prefix of length m
        groups = {}
        for idx_r, lab in enumerate(labels):
            parent = lab[:m]
            child = lab[: m + 1]
            groups.setdefault(parent, {}).setdefault(child, []).append(idx_r)
        for parent in sorted(groups.keys()):
            children = sorted(groups[parent].keys())
            # Skip first child (absorbed into parent indicator), emit p^m * 1_{child} for the rest
            for child in children[1:]:
                target = [p ** m if i in groups[parent][child] else 0 for i in range(d)]
                basis_cols.append(crt_lift(target))
    assert len(basis_cols) == d
    return basis_cols


# ---------------------------------------------------------------------------
# Concrete number fields
# ---------------------------------------------------------------------------

def make_quadratic_sqrt6() -> tuple[MaximalOrder, int, list[list[int]]]:
    """F = Q(sqrt(6)), O_F = Z[sqrt(6)], disc = 24, p = 5 splits (+1, -1)."""
    # w_0 = 1, w_1 = sqrt(6), w_1^2 = 6
    mt = [
        [[1, 0], [0, 1]],
        [[0, 1], [6, 0]],
    ]
    O_F = MaximalOrder("Q(sqrt(6))", mt)
    assert O_F.discriminant() == 24
    # x^2 - 6 = 0 mod 5^5: roots 1 and 4 mod 5
    r1 = hensel_lift_poly_root([-6, 0, 1], 1, 5, 5)
    r2 = hensel_lift_poly_root([-6, 0, 1], 4, 5, 5)
    embs = [[1, r1], [1, r2]]
    verify_split_embeddings(O_F, 5, 5, embs)
    return O_F, 5, embs


def make_quadratic_sqrt5() -> tuple[MaximalOrder, int, list[list[int]]]:
    """F = Q(sqrt(5)), O_F = Z[(1+sqrt(5))/2], disc = 5, p = 11 splits."""
    # w_0 = 1, w_1 = phi, phi^2 = 1 + phi
    mt = [
        [[1, 0], [0, 1]],
        [[0, 1], [1, 1]],
    ]
    O_F = MaximalOrder("Q(sqrt(5))", mt)
    assert O_F.discriminant() == 5
    # x^2 - x - 1 = 0 mod 11^4: roots 4 (16-4-1=11) and 8 (64-8-1=55)
    r1 = hensel_lift_poly_root([-1, -1, 1], 4, 11, 4)
    r2 = hensel_lift_poly_root([-1, -1, 1], 8, 11, 4)
    embs = [[1, r1], [1, r2]]
    verify_split_embeddings(O_F, 11, 4, embs)
    return O_F, 11, embs


def make_cubic_419() -> tuple[MaximalOrder, int, list[list[int]]]:
    """F = Q(a), a^3 - 4a + 5 = 0, disc = -419 (prime => O_F = Z[a]), p = 5 splits (0,2,3)."""
    # w_0 = 1, w_1 = a, w_2 = a^2; a^3 = -5 + 4a; a^4 = -5a + 4a^2
    mt = [
        [[1, 0, 0], [0, 1, 0], [0, 0, 1]],
        [[0, 1, 0], [0, 0, 1], [-5, 4, 0]],
        [[0, 0, 1], [-5, 4, 0], [0, -5, 4]],
    ]
    O_F = MaximalOrder("Q[x]/(x^3-4x+5)", mt)
    assert O_F.discriminant() == -419
    p, k = 5, 5
    mod = p ** k
    roots = [hensel_lift_poly_root([5, -4, 0, 1], r0, p, k) for r0 in (0, 2, 3)]
    embs = [[1, r, (r * r) % mod] for r in roots]
    verify_split_embeddings(O_F, p, k, embs)
    return O_F, p, embs


def make_multiquadratic_1mod8(primes_d: list[int], k_bits: int) -> tuple[MaximalOrder, int, list[list[int]]]:
    """Compositum of Q(sqrt(q_i)) with pairwise coprime primes q_i == 1 mod 8; p = 2 splits completely."""
    r_cnt = len(primes_d)
    d = 1 << r_cnt
    # Generator w_j = (1 + sqrt(q_j))/2 satisfies w_j^2 = w_j + c_j where c_j = (q_j - 1)//4
    cs = []
    for q in primes_d:
        assert q % 8 == 1
        cs.append((q - 1) // 4)
    # Basis indexed by subset mask m in 0..d-1: prod_{j in m} w_j
    mt = [[[0] * d for _ in range(d)] for _ in range(d)]
    for m1 in range(d):
        for m2 in range(d):
            # Product of subsets m1 and m2: for j in m1 & m2, w_j^2 = c_j + w_j
            common = m1 & m2
            sym = m1 ^ m2
            # Expand prod_{j in common} (c_j + w_j)
            poly = {sym: 1}
            for j in range(r_cnt):
                if common & (1 << j):
                    new_poly = {}
                    for mask, coeff in poly.items():
                        new_poly[mask] = new_poly.get(mask, 0) + coeff * cs[j]
                        new_poly[mask | (1 << j)] = new_poly.get(mask | (1 << j), 0) + coeff
                    poly = new_poly
            for mask, coeff in poly.items():
                mt[m1][m2][mask] = coeff
    name = "Q(" + ",".join(f"sqrt({q})" for q in primes_d) + ")"
    O_F = MaximalOrder(name, mt)
    # Verify exact discriminant = prod_j q_j^{d/2}
    expected_disc = 1
    for q in primes_d:
        expected_disc *= q ** (d // 2)
    assert O_F.discriminant() == expected_disc

    # Lift roots of x^2 - x - c_j = 0 mod 2^{k_bits}: roots 0 and 1 mod 2
    mod = 1 << k_bits
    gen_roots = [
        [
            hensel_lift_poly_root([-c, -1, 1], 0, 2, k_bits),
            hensel_lift_poly_root([-c, -1, 1], 1, 2, k_bits),
        ]
        for c in cs
    ]
    embs = []
    for bits in product((0, 1), repeat=r_cnt):
        emb = []
        for mask in range(d):
            val = 1
            for j in range(r_cnt):
                if mask & (1 << j):
                    val = (val * gen_roots[j][bits[j]]) % mod
            emb.append(val)
        embs.append(emb)
    verify_split_embeddings(O_F, 2, k_bits, embs)
    return O_F, 2, embs


# ---------------------------------------------------------------------------
# High-entry matrix line helper (generalizing rounds/080/check.py:5-8)
# ---------------------------------------------------------------------------

def high_entries_mod(g: list[list[int]], i: int, a: int, b: int, mod: int) -> tuple[int, ...]:
    """Entries at distance >= 2 above diagonal of (I - a E_{i,i+1}) G (I + b E_{i,i+1}) mod mod."""
    n = len(g)
    return tuple(
        (
            g[x][y]
            + (b * g[x][i] if y == i + 1 else 0)
            - (a * g[i + 1][y] if x == i else 0)
        )
        % mod
        for x in range(n)
        for y in range(x + 2, n)
    )


def check_general_line_bound(
    g: list[list[int]],
    i: int,
    u_s: int,
    u_t: int,
    v_s: int,
    v_t: int,
    t_s: int,
    t_t: int,
    m: int,
    p: int,
    mod: int,
) -> tuple[bool, int, int]:
    """Check (m - ceil(m/p)) * y <= m * x for a line move over Z/mod Z."""
    x = sum(
        any(high_entries_mod(g, i, u_s + j * v_s, u_t + j * v_t, mod))
        for j in range(m)
    )
    y = sum(
        any(high_entries_mod(g, i, u_s + (j + t_s) * v_s, u_t + (j + t_t) * v_t, mod))
        for j in range(m)
    )
    ok = (m - ceil_div(m, p)) * y <= m * x
    return ok, x, y


def check_tight_pure_of_line_bound(
    g: list[list[int]],
    i: int,
    u_s: int,
    u_t: int,
    v_s: int,
    v_t: int,
    t_s: int,
    t_t: int,
    m: int,
    p: int,
    mod: int,
) -> tuple[bool, int, int]:
    """Check tightened bound (m - ceil(m/p)) * y <= (m - floor(m/p)) * x."""
    x = sum(
        any(high_entries_mod(g, i, u_s + j * v_s, u_t + j * v_t, mod))
        for j in range(m)
    )
    y = sum(
        any(high_entries_mod(g, i, u_s + (j + t_s) * v_s, u_t + (j + t_t) * v_t, mod))
        for j in range(m)
    )
    ok = (m - ceil_div(m, p)) * y <= (m - (m // p)) * x
    return ok, x, y


# ---------------------------------------------------------------------------
# Suite runners
# ---------------------------------------------------------------------------

def suite_1_quadratic() -> int:
    checks = 0
    # 1A. Q(sqrt(6)) at p = 5
    O_F6, p6, embs6 = make_quadratic_sqrt6()
    for f in (1, 5, 15, 25, 125):
        cols = O_F6.uniform_scaled_order_cols(f)
        info = analyze_sublattice(O_F6, cols)
        assert info["contains_one"] and info["closed"]
        assert info["index"] == f
        assert info["snf"] == [1, f]
        assert info["f0"] == f
        assert info["cond_norm"] == f * f
        assert info["cond_invariants"] == [f, f]
        # Sharp product constant: u_1^2 = 6*f^2 * u_0
        assert info["max_prod_coord"] == 6 * f * f
        # Verify w-fold power u_1^w for w = 1..6
        u1 = [0, f]
        cur = [1, 0]
        for w in range(1, 7):
            cur = O_F6.mul(cur, u1)
            coords = mat_vec_frac(info["U_inv"], cur)
            assert all(c.denominator == 1 for c in coords)
            if w % 2 == 0:
                assert coords[0].numerator == (6 ** (w // 2)) * (f ** w)
                assert coords[1].numerator == 0
            else:
                assert coords[0].numerator == 0
                assert coords[1].numerator == (6 ** (w // 2)) * (f ** (w - 1))
            checks += 1

        # p-adic separation and terminal box fiber bound at precision 5^{a+1}
        pad = analyze_padic_structure(O_F6, cols, p6, 5, embs6)
        a = v_p(f, p6)
        assert pad["a_max"] == a
        assert pad["sep"][(0, 1)] == a
        mod = p6 ** (a + 1)
        # Delta = sigma_1(u_1) - sigma_0(u_1) mod 5^{a+1}
        delta = (eval_emb(embs6[1], u1, mod) - eval_emb(embs6[0], u1, mod)) % mod
        assert delta != 0 and v_p(delta, p6) == a
        # Terminal box fiber check on central entry coordinate z_2 in [-R, R]
        for R in (1, 2, 4, 7, 12, 30):
            for c0 in range(0, mod, p6 ** a):  # nontrivial fiber when p^a | c0
                good = sum((c0 + z2 * delta) % mod == 0 for z2 in range(-R, R + 1))
                assert good <= ceil_div(2 * R + 1, p6)
                checks += 1
        # Congruence surjectivity checks mod ell^k
        for ell in (3, 5, 7):
            for k in (2, 3, 5):
                cong = check_congruence_and_division(O_F6, cols, ell, k)
                assert cong["coker_size"] == ell ** min(v_p(f, ell), k)
                checks += 1

    # 1B. Q(sqrt(5)), O_F = Z[(1+sqrt(5))/2], exact Fibonacci f^w growth for ALL w >= 2
    O_F5, p5, embs5 = make_quadratic_sqrt5()
    fib = [0, 1]
    for _ in range(10):
        fib.append(fib[-1] + fib[-2])
    for f in (1, 11, 22, 121):
        cols = O_F5.uniform_scaled_order_cols(f)
        info = analyze_sublattice(O_F5, cols)
        assert info["contains_one"] and info["closed"]
        assert info["index"] == f and info["f0"] == f and info["cond_norm"] == f * f
        u1 = [0, f]
        cur = [1, 0]
        for w in range(1, 9):
            cur = O_F5.mul(cur, u1)
            coords = mat_vec_frac(info["U_inv"], cur)
            assert coords[0] == Fraction((f ** w) * fib[w - 1])
            assert coords[1] == Fraction((f ** (w - 1)) * fib[w])
            checks += 1
        pad = analyze_padic_structure(O_F5, cols, p5, 4, embs5)
        assert pad["a_max"] == v_p(f, p5)
        checks += 1

    # 1C. Exact condition-number lower bound equality on Z + f*Z[i] and Z + f*Z[sqrt(2)]
    # Universal bound: kappa_2(B_O)^2 >= I^{2/(d-1)} * d^{-d/(d-1)} * |disc(O_F)|^{1/(d-1)}
    # For d=2: kappa_2(B_f)^2 >= f^2 * (1/4) * |disc(O_F)|.
    for disc_abs, gram_22_unit in ((4, 2), (8, 4)):  # Q(i): |disc|=4, ||i||_2^2=2; Q(sqrt(2)): |disc|=8, ||sqrt(2)||_2^2=4
        for f in (1, 2, 5, 13, 100):
            # B_f^T B_f = diag(2, gram_22_unit * f^2) (orthogonal columns since Tr(i)=Tr(sqrt(2))=0)
            lam_min = Fraction(2)
            lam_max = Fraction(gram_22_unit * f * f)
            kappa_sq = lam_max / lam_min
            universal_lb_sq = Fraction(f * f * disc_abs, 4)
            assert kappa_sq == universal_lb_sq
            checks += 1

    return checks


def suite_2_cubic() -> int:
    checks = 0
    O_F, p, embs = make_cubic_419()
    d = O_F.d

    # Five orders in Q[x]/(x^3 - 4x + 5)
    orders = [
        ("O_F", O_F.uniform_scaled_order_cols(1), 1, [1, 1, 1], 1, 1, 0, {1: 3, 2: 3}, {1: 3, 2: 3}),
        ("O_5", O_F.uniform_scaled_order_cols(5), 25, [1, 5, 5], 5, 125, 1, {1: 1, 2: 3}, {1: 1, 2: 3}),
        ("O_25", O_F.uniform_scaled_order_cols(25), 625, [1, 25, 25], 25, 15625, 2, {1: 1, 2: 1, 3: 3}, {1: 1, 2: 1, 3: 3}),
        ("O_15", O_F.uniform_scaled_order_cols(15), 225, [1, 15, 15], 15, 3375, 1, {1: 1, 2: 3}, {1: 1, 2: 3}),
        # Partial-split ideal-conductor order O_part = Z + p_1 * p_2 = Z + Z(a^2 - 2a) + Z(5a)
        ("O_part", [[1, 0, 0], [0, -2, 1], [0, 5, 0]], 5, [1, 1, 5], 5, 25, 1, {1: 2, 2: 3}, {1: 2, 2: 3}),
        # Monogenic non-maximal order Z[5a] = Z + 5Za + 25Za^2
        ("O_mono", [[1, 0, 0], [0, 5, 0], [0, 0, 25]], 125, [1, 5, 25], 25, 15625, 1, {1: 1, 2: 3, 3: 3}, {1: 1, 2: 2, 3: 3}),
    ]

    for name, cols, exp_idx, exp_snf, exp_f0, exp_cn, exp_amax, exp_N, exp_K in orders:
        info = analyze_sublattice(O_F, cols)
        assert info["contains_one"] and info["closed"], f"{name} should be an order"
        assert info["index"] == exp_idx
        assert info["snf"] == exp_snf
        assert info["f0"] == exp_f0
        assert info["cond_norm"] == exp_cn
        pad = analyze_padic_structure(O_F, cols, p, 4, embs)
        assert pad["a_max"] == exp_amax
        for m, val in exp_N.items():
            assert pad["N_k"][m] == val
        for m, val in exp_K.items():
            assert pad["dim_K"][m] == val
        checks += 10

        # Specific structural checks
        if name == "O_part":
            # Ideal conductor strictly larger than f0 * O_F (norm 25 < 125)
            assert info["cond_norm"] < (info["f0"] ** d)
            assert pad["sep"][(0, 1)] == 1
            assert pad["sep"][(0, 2)] == 0 and pad["sep"][(1, 2)] == 0
            checks += 3
        if name == "O_mono":
            # Strict gap a_max = 1 < 2 = v_5(f0), and strict gap dim K_2 = 2 < 3 = N_2
            assert pad["a_max"] < v_p(info["f0"], p)
            assert pad["dim_K"][2] < pad["N_k"][2]
            assert pad["vp_index"] == 3 and pad["sum_d_minus_N"] == 2
            checks += 3

        # Terminal box fiber bound at precision p^{a(r,t)+1} for EVERY pair (r, t)
        for r in range(d):
            for t in range(r + 1, d):
                a_rt = pad["sep"][(r, t)]
                mod = p ** (a_rt + 1)
                # Find distinguishing basis vector u_{i*}
                deltas = [
                    (eval_emb(embs[t], u, mod) - eval_emb(embs[r], u, mod)) % mod
                    for u in cols
                ]
                dist_deltas = [dl for dl in deltas if dl != 0 and v_p(dl, p) == a_rt]
                assert len(dist_deltas) >= 1
                dl = dist_deltas[0]
                for R in (1, 3, 8, 17):
                    for c0 in (0, p ** a_rt, (2 * (p ** a_rt)) % mod):
                        good = sum((c0 + z * dl) % mod == 0 for z in range(-R, R + 1))
                        assert good <= ceil_div(2 * R + 1, p)
                        checks += 1

        # Exact congruence surjectivity / cokernel mod ell^k
        for ell in (5, 7):
            for k in (2, 3, 5):
                cong = check_congruence_and_division(O_F, cols, ell, k)
                exp_coker = 1
                for e_i in exp_snf:
                    exp_coker *= ell ** min(v_p(e_i, ell), k)
                assert cong["coker_size"] == exp_coker
                checks += 1

    return checks


def suite_3_quartic_and_tree() -> int:
    checks = 0
    O_F, p, embs = make_multiquadratic_1mod8([17, 41], k_bits=6)
    d = O_F.d
    assert d == 4 and p == 2

    # 3A. Uniform scaled orders O_2, O_4, O_8: verify Theorem A sharpening
    # For x in O_{2^{a_in}}, number of distinct values of sigma_r^{(a+1)}(x) is <= 2^{max(0, a - a_in + 1)}.
    for a in (0, 1, 2, 3):
        f = 1 << a
        cols = O_F.uniform_scaled_order_cols(f)
        info = analyze_sublattice(O_F, cols)
        assert info["contains_one"] and info["closed"]
        assert info["index"] == f ** (d - 1)
        assert info["cond_norm"] == f ** d
        pad = analyze_padic_structure(O_F, cols, p, 5, embs)
        assert pad["a_max"] == a
        assert all(val == a for val in pad["sep"].values())
        checks += 4

        # Check all initial orders O_{2^{a_in}} for a_in in 0..4
        mod = 1 << (a + 1)
        for a_in in range(5):
            f_in = 1 << a_in
            max_allowed = 1 << max(0, a - a_in + 1)
            # Exhaustive sample of coordinate vectors in [-2, 2]^4
            for c0, c1, c2, c3 in product((-2, -1, 0, 1, 2), repeat=4):
                x = [c0, f_in * c1, f_in * c2, f_in * c3]
                imgs = {eval_emb(embs[r], x, mod) for r in range(d)}
                assert len(imgs) <= max_allowed
            checks += 1

    # 3B. Ultrametric tree order O_tree (p=2, q=2, h=2, d=4)
    labels = [(0, 0), (0, 1), (1, 0), (1, 1)]
    tree_cols = build_tree_order_basis(O_F, p=2, h=2, emb_basis=embs, labels=labels)
    tinfo = analyze_sublattice(O_F, tree_cols)
    assert tinfo["contains_one"] and tinfo["closed"]
    assert tinfo["index"] == 4  # 2^{4-2} = 4
    assert tinfo["f0"] == 2
    assert tinfo["cond_norm"] == 16  # 2^4 = 16 => f(O_tree) = 2 * O_F
    assert tinfo["cond_invariants"] == [2, 2, 2, 2]
    tpad = analyze_padic_structure(O_F, tree_cols, p=2, max_k=4, emb_basis=embs)
    assert tpad["N_k"][1] == 2 and tpad["N_k"][2] == 4
    assert tpad["dim_K"][1] == 2 and tpad["dim_K"][2] == 4
    assert tpad["vp_index"] == 2 and tpad["sum_d_minus_N"] == 2
    # Exact separation valuations match tree prefix depth
    for r in range(d):
        for t in range(r + 1, d):
            exp_a = 1 if labels[r][0] == labels[t][0] else 0
            assert tpad["sep"][(r, t)] == exp_a
            checks += 1

    # Construct explicit single separating element g_1 in O_tree with CRT values (0, 2, 1, 3) mod 4:
    # u_0 = 1 -> (1,1,1,1); wait: let's express target (0, 2, 1, 3) directly from tree_cols!
    # Our tree_cols are: (1,1,1,1), (0,0,1,1), (0,2,0,0), (0,0,0,2) mod 4!
    # So target (0, 2, 1, 3) = 0*u_0 + 1*u_1 + 1*u_2 + 1*u_3!
    g1 = [sum(tree_cols[j][i] for j in (1, 2, 3)) for i in range(d)]
    g1_coords = mat_vec_frac(tinfo["U_inv"], g1)
    assert all(c.denominator == 1 for c in g1_coords)
    assert [eval_emb(embs[r], g1, 4) for r in range(d)] == [0, 2, 1, 3]
    # Verify g1 separates ALL 6 pairs at precision 2^{a(r,t)+1}!
    for r in range(d):
        for t in range(r + 1, d):
            a_rt = tpad["sep"][(r, t)]
            mod = 1 << (a_rt + 1)
            assert (eval_emb(embs[t], g1, mod) - eval_emb(embs[r], g1, mod)) % mod != 0
            checks += 1

    return checks


def suite_4_octic_depth3_tree() -> int:
    checks = 0
    O_F, p, embs = make_multiquadratic_1mod8([17, 41, 73], k_bits=5)
    d = O_F.d
    assert d == 8 and p == 2

    # Depth-3 binary tree order (p=2, q=2, h=3, d=8)
    labels = list(product((0, 1), repeat=3))
    tree_cols = build_tree_order_basis(O_F, p=2, h=3, emb_basis=embs, labels=labels)
    tinfo = analyze_sublattice(O_F, tree_cols)
    assert tinfo["contains_one"] and tinfo["closed"]
    # Exact index: v_2(I) = (8 - 2) + (8 - 4) = 10 => I = 1024
    assert tinfo["index"] == 1024
    assert tinfo["f0"] == 4
    assert tinfo["cond_norm"] == 4 ** 8
    assert tinfo["cond_invariants"] == [4] * 8
    tpad = analyze_padic_structure(O_F, tree_cols, p=2, max_k=4, emb_basis=embs)
    assert tpad["N_k"][1] == 2 and tpad["N_k"][2] == 4 and tpad["N_k"][3] == 8
    assert tpad["dim_K"][1] == 2 and tpad["dim_K"][2] == 4 and tpad["dim_K"][3] == 8
    assert tpad["vp_index"] == 10 and tpad["sum_d_minus_N"] == 10
    checks += 10

    # Construct explicit single element g_1 in O_tree with CRT values w_0 + 2*w_1 + 4*w_2 mod 8:
    # By construction, tree_cols[0]=(1..1), followed by level-0 child (w_0=1),
    # two level-1 children (w_1=1 with factor 2), four level-2 children (w_2=1 with factor 4)!
    # Sum of all tree_cols[1:] has target w_0 + 2*w_1 + 4*w_2!
    g1 = [sum(tree_cols[j][i] for j in range(1, d)) for i in range(d)]
    g1_coords = mat_vec_frac(tinfo["U_inv"], g1)
    assert all(c.denominator == 1 for c in g1_coords)
    expected_vals = [lab[0] + 2 * lab[1] + 4 * lab[2] for lab in labels]
    assert [eval_emb(embs[r], g1, 8) for r in range(d)] == expected_vals
    # Verify g_1 separates ALL 28 pairs at their exact separation depth 2^{a(r,t)+1}!
    for r in range(d):
        for t in range(r + 1, d):
            # First differing bit
            exp_a = next(m for m in range(3) if labels[r][m] != labels[t][m])
            assert tpad["sep"][(r, t)] == exp_a
            mod = 1 << (exp_a + 1)
            diff = (eval_emb(embs[t], g1, mod) - eval_emb(embs[r], g1, mod)) % mod
            assert diff != 0 and v_p(diff, 2) == exp_a
            checks += 1

    # Contrast with uniform O_4 = Z + 4*O_F: index = 4^7 = 2^14 > 2^10,
    # and ANY single element x in O_4 takes <= 2 values mod 8 across all 8 embeddings!
    u_cols = O_F.uniform_scaled_order_cols(4)
    uinfo = analyze_sublattice(O_F, u_cols)
    assert uinfo["index"] == 4 ** 7 and v_p(uinfo["index"], 2) == 14 > 10
    for c_idx in range(1, d):
        x = u_cols[c_idx]
        vals_mod8 = [eval_emb(embs[r], x, 8) for r in range(d)]
        assert len(set(vals_mod8)) <= 2
        # Count colliding pairs mod 8: at least 2 * C(4,2) = 12 out of 28
        collisions = sum(
            1 for r in range(d) for t in range(r + 1, d) if vals_mod8[r] == vals_mod8[t]
        )
        assert collisions >= 12
        checks += 1

    return checks


def mat_mul_mod(a: list[list[int]], b: list[list[int]], mod: int) -> list[list[int]]:
    n = len(a)
    return [
        [sum(a[i][k] * b[k][j] for k in range(n)) % mod for j in range(n)]
        for i in range(n)
    ]


def suite_5_line_recurrences() -> int:
    checks = 0
    # 5.0 Direct full-matrix verification of (I - a E) G (I + b E) == G + b GE - a EG over Z/p^{a+1}Z
    for p, a in ((2, 1), (3, 1), (5, 2)):
        mod = p ** (a + 1)
        for s in (2, 3):
            n = s + 1
            for i in range(s):
                # Deterministic nontrivial unitriangular G mod p^{a+1}
                g = [
                    [((x + 2 * y + 1) * (p ** (a - 1))) % mod if x < y else (1 if x == y else 0) for y in range(n)]
                    for x in range(n)
                ]
                for av, bv in ((1, 2), (p, p + 1), (mod - 1, p ** a)):
                    left = [[1 if x == y else ((-av) % mod if x == i and y == i + 1 else 0) for y in range(n)] for x in range(n)]
                    right = [[1 if x == y else (bv % mod if x == i and y == i + 1 else 0) for y in range(n)] for x in range(n)]
                    full = mat_mul_mod(mat_mul_mod(left, g, mod), right, mod)
                    high_full = tuple(full[x][y] for x in range(n) for y in range(x + 2, n))
                    assert high_full == high_entries_mod(g, i, av, bv, mod)
                    checks += 1

    # 5A. Exhaustive general p-integral line bound + exact attainment at s=3
    for p, a in ((2, 1), (2, 2), (3, 1), (5, 1)):
        mod = p ** (a + 1)
        pa = p ** a
        # Sharp attainment at s=3: G = I + p^a E_{01} + p^a E_{23}, i=1, u=0, v=1, t_t=0, t_s=1
        g_sharp = [
            [1, pa, 0, 0],
            [0, 1, 0, 0],
            [0, 0, 1, pa],
            [0, 0, 0, 1],
        ]
        for m in range(2, 2 * p + 3):
            ok, x, y = check_general_line_bound(g_sharp, 1, 0, 0, 1, 1, 1, 0, m, p, mod)
            assert ok
            assert x == m - ceil_div(m, p) and y == m
            assert (m - ceil_div(m, p)) * y == m * x  # EXACT EQUALITY
            checks += 1

    # 5B. Exhaustive verification of tightened pure-O_f line bound (a >= 1)
    # Every off-diagonal entry of G is a multiple of p^a, and t_s == t_t (mod p^a).
    for p, a in ((2, 1), (2, 2), (3, 1)):
        mod = p ** (a + 1)
        pa = p ** a
        # Exhaust over s = 2 (i = 0 and i = 1)
        for i in (0, 1):
            for g01, g12, g02 in product(range(p), repeat=3):
                g = [
                    [1, g01 * pa, g02 * pa],
                    [0, 1, g12 * pa],
                    [0, 0, 1],
                ]
                for u_s, u_t, v_s, v_t in product(range(p), repeat=4):
                    for t0 in range(p):
                        # Pure O_f: t_s == t_t == t0 mod p^a (add distinct p^a multiples to test full Z/p^{a+1}Z)
                        t_s = t0
                        t_t = (t0 + pa) % mod
                        for m in (2, p, p + 1, 2 * p, 2 * p + 1):
                            ok, x, y = check_tight_pure_of_line_bound(
                                g, i, u_s, u_t, v_s, v_t, t_s, t_t, m, p, mod
                            )
                            assert ok
                            if m % p == 0:
                                assert y == x or y == 0
                            checks += 1

        # Exhaust over s = 3 (i = 1, active entries G_{01}, G_{23}, G_{02}, G_{13}, G_{03})
        for g01, g23, g02, g13 in product(range(p), repeat=4):
            g = [
                [1, g01 * pa, g02 * pa, 0],
                [0, 1, 0, g13 * pa],
                [0, 0, 1, g23 * pa],
                [0, 0, 0, 1],
            ]
            for v_s, v_t, t0 in product(range(p), repeat=3):
                for m in (p, p + 1, 2 * p):
                    ok, x, y = check_tight_pure_of_line_bound(
                        g, 1, 0, 0, v_s, v_t, t0, (t0 + pa) % mod, m, p, mod
                    )
                    assert ok
                    if m % p == 0:
                        assert y == x or y == 0
                    checks += 1

    return checks


def suite_6_congruence_and_repair_exact() -> int:
    """Verify exact coordinate division in O_f when gcd(ell, f) = 1 vs ell | f."""
    checks = 0
    O_F, _, _ = make_cubic_419()
    # Coprime prime ell = 7, f = 5 (gcd(7, 5) = 1): O_5 cap 7^s O_F == 7^s O_5
    cols5 = O_F.uniform_scaled_order_cols(5)
    info5 = analyze_sublattice(O_F, cols5)
    for s in (2, 3, 4):
        ls = 7 ** s
        # Take arbitrary elements in 7^s O_F that happen to lie in O_5
        for c0, c1, c2 in product((-2, -1, 0, 1, 2), repeat=3):
            # Any x in O_5 cap 7^s O_F has O_F-coords (ls*c0, 5*ls*c1, 5*ls*c2)
            x_OF = [ls * c0, 5 * ls * c1, 5 * ls * c2]
            coords_O5 = mat_vec_frac(info5["U_inv"], x_OF)
            assert all(c.denominator == 1 and c.numerator % ls == 0 for c in coords_O5)
            # Exact division by 7^{w-1} for w = 1..s stays in 7 * O_5
            for w in range(1, s + 1):
                div_val = 7 ** (w - 1)
                q_coords = [c.numerator // div_val for c in coords_O5]
                assert all(qc % 7 == 0 for qc in q_coords)
                checks += 1
        # Check congruence bijection O_5 / 7^s O_5 -> O_F / 7^s O_F on a basis of O_F
        # Every O_F basis vector has a lift in O_5 mod 7^s O_F
        inv5 = pow(5, -1, ls)
        for j in range(1, 3):
            # lift of w_j mod 7^s O_F inside O_5 is (inv5 * 5) * w_j = inv5 * u_j
            lift_OF = [0, 0, 0]
            lift_OF[j] = (inv5 * 5)
            assert (lift_OF[j] - 1) % ls == 0
            coords = mat_vec_frac(info5["U_inv"], lift_OF)
            assert all(c.denominator == 1 for c in coords)
            checks += 1

    # Verify base-b digit word inside O_5 (Lattice.md:18-22) and central multiplier tau = f
    for w in (1, 2, 3, 4):
        for base in (3, 7):
            # Test extreme and interior vectors in [-base^w, base^w]^3 (O_5 coordinates)
            for vec in (
                [base ** w, -(base ** w), base ** w - 1],
                [-(base ** w), 0, base ** (w - 1) + 1],
                [1, -2, 3],
            ):
                digits = [
                    [
                        (-1 if z < 0 else 1)
                        * (abs(z) // (base ** j) if j == w - 1 else (abs(z) // (base ** j)) % base)
                        for z in vec
                    ]
                    for j in range(w)
                ]
                assert max(abs(z) for row in digits for z in row) <= base
                reconstructed = [sum(digits[j][t] * (base ** j) for j in range(w)) for t in range(3)]
                assert reconstructed == vec
                checks += 1

    # Verify central multiplier tau = f: for y in O_F, f*y lies in O_f with |f*y|_{c,O_f} <= f*|y|_{c,O_F},
    # and if z_ell == z_* (mod ell^s O_F) then f*z_ell == f*z_* (mod ell^s O_f) EVEN WHEN ell | f!
    for f_val, ell, s_val in ((5, 5, 2), (25, 5, 3), (15, 5, 2), (5, 7, 3)):
        cols_f = O_F.uniform_scaled_order_cols(f_val)
        info_f = analyze_sublattice(O_F, cols_f)
        ls = ell ** s_val
        for y in ([3, -4, 7], [-11, 2, -5]):
            fy = [f_val * c for c in y]
            fy_coords = mat_vec_frac(info_f["U_inv"], fy)
            assert all(c.denominator == 1 for c in fy_coords)
            assert max(abs(c.numerator) for c in fy_coords) <= f_val * max(abs(c) for c in y)
            # Perturb y by ell^s * delta in ell^s * O_F: f*(y + ell^s*delta) - f*y lies in ell^s * O_f!
            diff_OF = [f_val * ls * c for c in (2, -3, 5)]
            diff_Of = mat_vec_frac(info_f["U_inv"], diff_OF)
            assert all(c.denominator == 1 and c.numerator % ls == 0 for c in diff_Of)
            checks += 1

    return checks


def suite_7_multiprime_and_gs_exact() -> int:
    """Exact integer/Fraction checks of the index-sum bound and S-split GS CRT base."""
    checks = 0

    # 7A. Exact rational verification of sum_{m=1}^K (d - q^m) / d > log_q(d) - q/(q-1)
    # Test exact algebraic identity at d = q^K * r for exact rational/integer steps
    for q in (8, 27, 64, 125):
        for K in range(1, 7):
            # At d = q^K (t = 0): LHS = K - (q^{K+1} - q) / (q^K * (q - 1)) > K - q/(q-1)
            d_val = q ** K
            lhs = Fraction(sum(d_val - (q ** m) for m in range(1, K + 1)), d_val)
            rhs = Fraction(K) - Fraction(q, q - 1)
            assert lhs > rhs
            # At d = q^{K+1} - 1 (t approaching 1): LHS = K - (q^{K+1}-q)/(d*(q-1))
            d_val2 = (q ** (K + 1)) - 1
            lhs2 = Fraction(sum(d_val2 - (q ** m) for m in range(1, K + 1)), d_val2)
            # Here log_q(d_val2) < K + 1, so compare with (K + 1) - q/(q-1) = K - 1/(q-1)
            rhs2 = Fraction(K + 1) - Fraction(q, q - 1)
            assert lhs2 > rhs2
            checks += 2

    # 7B. Exact S-split imaginary quadratic CRT + Golod-Shafarevich inequality
    def first_primes(count: int) -> list[int]:
        ps = []
        cand = 2
        while len(ps) < count:
            if all(cand % p != 0 for p in ps if p * p <= cand):
                ps.append(cand)
            cand += 1
        return ps

    def crt_two(a1: int, m1: int, a2: int, m2: int) -> tuple[int, int]:
        inv = pow(m1 % m2, -1, m2)
        k = ((a2 - a1) * inv) % m2
        return a1 + m1 * k, m1 * m2

    # Exact end-to-end CRT + GS base check for N in (3, 5, 7)
    for N in (3, 5, 7):
        t0 = N + 4 * isqrt(N) + 12
        all_p = first_primes(N + t0)
        S = all_p[:N]
        Q_primes = all_p[N : N + t0]
        D0 = 1
        for q in Q_primes:
            D0 *= q
        M_split = 8
        for p in S:
            if p != 2:
                M_split *= p
        a_split = pow((-D0) % M_split, -1, M_split)
        m_val, M_tot = crt_two(a_split, M_split, 1, D0)
        if m_val == 0:
            m_val = M_tot
        assert (-D0 * m_val) % 8 == 1
        for p in S:
            if p != 2:
                assert (-D0 * m_val) % p == 1
        assert gcd(m_val, D0) == 1
        assert gcd(m_val, M_split) == 1
        # Verify GS inequality on the base lower bound d_2 >= t0 - 1 - N
        d2_lb = t0 - 1 - N
        assert (d2_lb - 2) * (d2_lb - 2) > 8 * N + 8
        # Verify upper bound on D <= D0 * m_val <= 8 * D0^2 * prod_{odd p in S} p
        assert D0 * m_val <= 8 * D0 * D0 * (M_split // 8)
        checks += 5

    # Verify squarefree-part invariance for odd squares b^2 coprime to p
    for b in (3, 5, 7, 11, 15, 21):
        assert (b * b) % 8 == 1
        for p in (3, 5, 7, 11, 13, 17, 19, 23):
            if gcd(b, p) == 1:
                assert pow((b * b) % p, (p - 1) // 2, p) == 1
                checks += 1

    # Exact bit-length demonstration of superlinear growth of multi-prime conductor sum vs C(F_N)
    # Using 1/2 < ln(2) < 1:
    #   L_lb > ln(2) * (lb_scaled / (7 * eM)),
    #   C(F_N) = 1 + delta_K + (ln(2*d_N))^2 < ln(2) * (2 + delta_ub_bits + (k_deg + 1)^2).
    # Thus L_lb / C(F_N) > Fraction(lb_scaled, 7 * eM * C_ub) with zero floating-point arithmetic.
    eM = 3
    ratios = []
    for N in (50, 200, 800, 2000, 4000):
        t0 = N + 4 * isqrt(N) + 12
        all_p = first_primes(N + t0)
        S = all_p[:N]
        Q_primes = all_p[N : N + t0]
        log2_D_ub = 3 + 2 * sum(q.bit_length() for q in Q_primes) + sum(p.bit_length() for p in S)
        delta_ub_bits = ceil_div(log2_D_ub, 2)
        k_deg = isqrt(delta_ub_bits)
        C_ub = 2 + delta_ub_bits + (k_deg + 1) * (k_deg + 1)
        lb_scaled = 0
        for p in S:
            term = 7 * k_deg - 8 * eM * p.bit_length()
            if term > 0:
                lb_scaled += term
        ratio = Fraction(lb_scaled, 7 * eM * C_ub)
        ratios.append((N, ratio))
        d2_lb = t0 - 1 - N
        assert (d2_lb - 2) * (d2_lb - 2) > 8 * N + 8
        checks += 2
    # Verify ratio grows strictly with N, matches exact certified fractions, and exceeds 1 at N = 2000 and 7/4 at N = 4000
    for idx in range(len(ratios) - 1):
        assert ratios[idx][1] < ratios[idx + 1][1]
    assert ratios[0] == (50, Fraction(2978, 42861))
    assert ratios[3] == (2000, Fraction(1195352, 977109))
    assert ratios[4] == (4000, Fraction(1853248, 1032633))
    assert ratios[3][1] > Fraction(1, 1)
    assert ratios[4][1] > Fraction(7, 4)
    checks += 9

    return checks


# ---------------------------------------------------------------------------
# Six Deliberate Failing Negative Controls (NC1 - NC6)
# ---------------------------------------------------------------------------

def run_negative_controls() -> dict[str, str]:
    results = {}

    # NC1: Non-closed non-uniform basis scaling in cubic field Q[x]/(x^3 - 4x + 5)
    # Lambda = Z + Z*a + 5*Z*a^2 fails multiplicative closure because a * a = a^2 has U-coord (0, 0, 1/5).
    O_F3, p3, embs3 = make_cubic_419()
    bad_cols = [[1, 0, 0], [0, 1, 0], [0, 0, 5]]
    bad_info = analyze_sublattice(O_F3, bad_cols)
    assert bad_info["contains_one"] is True
    assert bad_info["closed"] is False  # MUST FAIL closure
    i_w, j_w, prod_w, coords_w = bad_info["closure_witness"]
    assert (i_w, j_w) == (1, 1) and prod_w == [0, 0, 1] and coords_w == [Fraction(0), Fraction(0), Fraction(1, 5)]
    results["NC1_non_closed_lattice"] = "REJECTED_AS_EXPECTED (a*a has U-coord 1/5)"

    # NC2: First-digit collapse at precision p^a (a >= 1) for O_f = Z + f*O_F
    # Testing the terminal box of O_25 in Q(sqrt(6)) at mod 5^2 instead of 5^3 yields 0 bad masks!
    O_F6, p6, embs6 = make_quadratic_sqrt6()
    f = 25
    a = 2
    mod_wrong = p6 ** a       # 25 (too low!)
    mod_right = p6 ** (a + 1) # 125 (next digit!)
    R = 12
    # Central entry z = z0 * 1 + z1 * (25 * sqrt(6))
    bad_at_pa = 0
    bad_at_pa1 = 0
    total_box = (2 * R + 1) ** 2
    for z0 in range(-R, R + 1):
        for z1 in range(-R, R + 1):
            elem = [z0, f * z1]
            diff_wrong = (eval_emb(embs6[1], elem, mod_wrong) - eval_emb(embs6[0], elem, mod_wrong)) % mod_wrong
            diff_right = (eval_emb(embs6[1], elem, mod_right) - eval_emb(embs6[0], elem, mod_right)) % mod_right
            if diff_wrong != 0:
                bad_at_pa += 1
            if diff_right != 0:
                bad_at_pa1 += 1
    assert bad_at_pa == 0  # Complete collapse at precision p^a!
    # Lower bound (S) fails at precision p^a: 0 < (2R+1 - ceil((2R+1)/5)) * (2R+1)
    min_bad_required = (2 * R + 1 - ceil_div(2 * R + 1, p6)) * (2 * R + 1)
    assert bad_at_pa < min_bad_required
    assert bad_at_pa1 >= min_bad_required  # Revives at precision p^{a+1}!
    results["NC2_first_digit_collapse_mod_pa"] = f"REJECTED_AS_EXPECTED (bad_mod_25=0 < {min_bad_required} <= bad_mod_125={bad_at_pa1})"

    # NC3: Non-integral shift v = p, t = 1/p over Z/p^{a+1}Z violates line recurrence
    # s = 2, G = I + p^a E_{01}, E = E_{12}, u = 0, v = p, t = 1/p => input z=jp, output z'=jp+1
    for p, a in ((2, 1), (3, 1), (5, 2)):
        mod = p ** (a + 1)
        pa = p ** a
        g = [[1, pa, 0], [0, 1, 0], [0, 0, 1]]
        m = 2 * p
        x = sum(any(high_entries_mod(g, 1, j * p, j * p, mod)) for j in range(m))
        y = sum(any(high_entries_mod(g, 1, j * p + 1, j * p + 1, mod)) for j in range(m))
        assert x == 0 and y == m
        assert not ((m - ceil_div(m, p)) * y <= m * x)  # MUST FAIL line bound
    results["NC3_nonintegral_shift_t_inv_p"] = "REJECTED_AS_EXPECTED (x=0 bad inputs -> y=m bad outputs mod p^{a+1})"

    # NC4: Non-unit-separated nodes j in {0, p} mod p^{a+1} (a >= 1) defeat naive 2-zero contact
    for p, a in ((2, 1), (3, 1), (5, 2)):
        mod = p ** (a + 1)
        pa = p ** a
        # Affine function H(j) = 0 + j * p^a mod p^{a+1}
        j1, j2 = 0, p
        assert j1 != j2 and gcd(j2 - j1, mod) != 1  # non-unit difference
        assert (j1 * pa) % mod == 0 and (j2 * pa) % mod == 0
        assert (1 * pa) % mod != 0  # Does NOT vanish identically!
    results["NC4_nonunit_separated_nodes"] = "REJECTED_AS_EXPECTED (p^a*j=0 at j=0,p yet p^a*1!=0 mod p^{a+1})"

    # NC5: Exact division exits O_f and congruence surjectivity fails when ell | f
    # In cubic O_25 = Z + 25*O_F at ell = 5 (a = 2, s = 2, w = 2):
    cols25 = O_F3.uniform_scaled_order_cols(25)
    info25 = analyze_sublattice(O_F3, cols25)
    # x = u_1 = 25*a lies in O_25 cap 5^2*O_F, yet x/5 = 5*a is NOT in O_25!
    x_elem = [0, 25, 0]
    assert all(c % 25 == 0 for c in x_elem)  # x in 5^2 * O_F
    assert all(c.denominator == 1 for c in mat_vec_frac(info25["U_inv"], x_elem))  # x in O_25
    x_div_5 = [c // 5 for c in x_elem]  # [0, 5, 0] in O_F
    coords_div = mat_vec_frac(info25["U_inv"], x_div_5)
    assert coords_div == [Fraction(0), Fraction(1, 5), Fraction(0)]
    assert not all(c.denominator == 1 for c in coords_div)  # Exits O_25!
    # Congruence surjectivity failure mod 5^2 and mod 5^5
    cong2 = check_congruence_and_division(O_F3, cols25, 5, 2)
    cong5 = check_congruence_and_division(O_F3, cols25, 5, 5)
    assert not cong2["surjective"] and cong2["coker_size"] == 5 ** 4
    assert not cong5["surjective"] and cong5["coker_size"] == 5 ** 4
    results["NC5_div_and_surj_fail_ell_div_f"] = "REJECTED_AS_EXPECTED (25a/5 has U-coord 1/5; coker=5^4)"

    # NC6: Cross-shift t in O_F \ O_2 violates tightened pure-O_f bound while obeying Split.md bound
    p, a, m = 2, 1, 4
    mod = p ** (a + 1)
    pa = p ** a
    g_cross = [[1, pa, 0, 0], [0, 1, 0, 0], [0, 0, 1, pa], [0, 0, 0, 1]]
    ok_tight, x_c, y_c = check_tight_pure_of_line_bound(g_cross, 1, 0, 0, 1, 1, 1, 0, m, p, mod)
    ok_gen, _, _ = check_general_line_bound(g_cross, 1, 0, 0, 1, 1, 1, 0, m, p, mod)
    assert x_c == 2 and y_c == 4
    assert ok_tight is False  # Violates tightened bound: (4-2)*4 = 8 > 4 = (4-2)*2
    assert ok_gen is True     # Still obeys general Split.md bound: (4-2)*4 = 8 <= 8 = 4*2
    results["NC6_cross_shift_violates_tight_bound"] = "REJECTED_AS_EXPECTED (tight 8>4 fails; general 8<=8 holds)"

    return results


def main() -> None:
    c1 = suite_1_quadratic()
    c2 = suite_2_cubic()
    c3 = suite_3_quartic_and_tree()
    c4 = suite_4_octic_depth3_tree()
    c5 = suite_5_line_recurrences()
    c6 = suite_6_congruence_and_repair_exact()
    c7 = suite_7_multiprime_and_gs_exact()
    nc = run_negative_controls()

    total_pos = c1 + c2 + c3 + c4 + c5 + c6 + c7
    print("Order exact verification summary (zero floats, stdlib-only):")
    print(f"  suite_1_quadratic:             {c1} checks passed")
    print(f"  suite_2_cubic:                 {c2} checks passed")
    print(f"  suite_3_quartic_and_tree:      {c3} checks passed")
    print(f"  suite_4_octic_depth3_tree:     {c4} checks passed")
    print(f"  suite_5_line_recurrences:      {c5} checks passed")
    print(f"  suite_6_congruence_repair:     {c6} checks passed")
    print(f"  suite_7_multiprime_gs_exact:   {c7} checks passed")
    print(f"  total_positive_checks:         {total_pos}")
    print(f"  negative_controls_verified:    {len(nc)}")
    for name, msg in nc.items():
        print(f"    {name}: {msg}")
    print("VERDICT: passed")


if __name__ == "__main__":
    main()
