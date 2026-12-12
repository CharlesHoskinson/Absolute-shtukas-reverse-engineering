"""Exact stdlib-only verification and negative controls for Uniform (IR54).

Audits IR54 (brox/6f2e1535/research/independent/56-polynomial-masks.md) for fixed u:
  Suite 1: Section 4 polynomial word decomposition, nested commutators, decreasing-row product.
  Suite 2: Section 5 uniform expansion step (degree bounds, offset conjugation, scaled monomials,
           displacement bounds, boundary strips, final matching).
  Suite 3: Sections 6 & 8 degree-growth schedule, geometric ratios, scale increments, 9-piece
           leakage budget, and acyclic quantifier / parameter inequalities.
  Suite 4: Section 7 polynomial repair divisibility, monomial splitting, intermediate buffer
           offsets, and exact Hermite / Taylor-corrected matrices over quadratic number fields.
  Suite 5: Section 7 shared input kernel factorization over F_p and Witt scalar homogeneity.
  Suite 6: Section 9 relative Vandermonde, divided-difference determinant B(X, Y), trace map C(y),
           and Section 1 cyclotomic / radical field inequalities.
  Negative Controls 1-6 (9 distinct failing mutations): dropped shared kernel, growing u / bad
           L^sharp scale, scaled offsets during degree growth, omitted repair monomial splitting,
           weakened repair modulus / bad simulation prime l <= b, excessive expansion ratio r',
           and b_i = 0 omission.

All arithmetic uses exact Python int, fractions.Fraction, and modular arithmetic over F_p.
Zero floating-point numbers or external packages are used anywhere in this script.
"""

from collections import defaultdict
from fractions import Fraction
from itertools import product
import math


# ---------------------------------------------------------------------------
# Exact multivariate polynomial arithmetic over Z: dict[tuple[int, ...], int]
# ---------------------------------------------------------------------------

def poly_clean(p):
    return {k: v for k, v in p.items() if v != 0}


def poly_zero(u):
    return {}


def poly_const(c, u):
    return {(0,) * u: c} if c != 0 else {}


def poly_add(a, b):
    out = defaultdict(int, a)
    for k, v in b.items():
        out[k] += v
    return poly_clean(out)


def poly_sub(a, b):
    out = defaultdict(int, a)
    for k, v in b.items():
        out[k] -= v
    return poly_clean(out)


def poly_neg(a):
    return {k: -v for k, v in a.items() if v != 0}


def poly_scale(c, a):
    if c == 0:
        return {}
    return {k: c * v for k, v in a.items() if v != 0}


def poly_mul(a, b):
    out = defaultdict(int)
    for ia, va in a.items():
        for ib, vb in b.items():
            out[tuple(x + y for x, y in zip(ia, ib))] += va * vb
    return poly_clean(out)


def poly_deg_vec(p, u):
    if not p:
        return (0,) * u
    return tuple(max(idx[i] for idx in p) for i in range(u))


def poly_coeff_norm(p):
    return max((abs(v) for v in p.values()), default=0)


def poly_mod(p, mod):
    return poly_clean({k: v % mod for k, v in p.items()})


def poly_div_exact(p, d):
    out = {}
    for k, v in p.items():
        assert v % d == 0, f"Coefficient {v} not divisible by {d}"
        out[k] = v // d
    return poly_clean(out)


def poly_deg_le(deg_vec, bound_vec):
    return all(a <= b for a, b in zip(deg_vec, bound_vec))


# ---------------------------------------------------------------------------
# Exact upper-unitriangular matrix arithmetic over Z[X_1, ..., X_u]
# ---------------------------------------------------------------------------

def ut_identity(n, u):
    one = poly_const(1, u)
    zero = poly_zero(u)
    return [[one if i == j else zero for j in range(n)] for i in range(n)]


def ut_elem(n, u, i, j, p):
    assert 0 <= i < j < n
    m = ut_identity(n, u)
    m[i][j] = poly_clean(p)
    return m


def ut_mul(A, B, u):
    n = len(A)
    out = [[poly_zero(u) for _ in range(n)] for _ in range(n)]
    for i in range(n):
        out[i][i] = poly_const(1, u)
        for j in range(i + 1, n):
            acc = poly_zero(u)
            for k in range(i, j + 1):
                if A[i][k] and B[k][j]:
                    acc = poly_add(acc, poly_mul(A[i][k], B[k][j]))
            out[i][j] = acc
    return out


def ut_inv(A, u):
    """Exact inverse of upper unitriangular matrix via finite geometric series."""
    n = len(A)
    # Solve A * X = I by back-substitution on each column
    X = ut_identity(n, u)
    for j in range(1, n):
        for i in range(j - 1, -1, -1):
            acc = poly_zero(u)
            for k in range(i + 1, j + 1):
                if A[i][k] and X[k][j]:
                    acc = poly_add(acc, poly_mul(A[i][k], X[k][j]))
            X[i][j] = poly_neg(acc)
    return X


def ut_eq(A, B):
    n = len(A)
    return all(A[i][j] == B[i][j] for i in range(n) for j in range(n))


def ut_step_deg_ok(A, u, M_vec):
    n = len(A)
    for i in range(n):
        for j in range(i + 1, n):
            w = j - i
            bound = tuple(w * m for m in M_vec)
            if not poly_deg_le(poly_deg_vec(A[i][j], u), bound):
                return False
    return True


def ut_mod(A, mod):
    n = len(A)
    return [[A[i][j] if i == j else poly_mod(A[i][j], mod) for j in range(n)] for i in range(n)]


# ---------------------------------------------------------------------------
# IR54 Section 4: Word decomposition and nested commutators
# ---------------------------------------------------------------------------

def commutator_word_moves(i, factors):
    """Return list of first-step moves (row_idx, poly) whose product is I + (prod factors) E_{i, i+w}."""
    w = len(factors)
    assert w >= 1
    if w == 1:
        return [(i, poly_clean(factors[0]))]
    # [X, Y] = X Y X^{-1} Y^{-1}, where X = I + (prod factors[:-1]) E_{i, i+w-1}, Y = I + factors[-1] E_{i+w-1, i+w}
    sub_pos = commutator_word_moves(i, factors[:-1])
    sub_neg = [(r, poly_neg(p)) for r, p in reversed(sub_pos)]
    last_pos = [(i + w - 1, poly_clean(factors[-1]))]
    last_neg = [(i + w - 1, poly_neg(factors[-1]))]
    return sub_pos + last_pos + sub_neg + last_neg


def eval_first_step_word(n, u, moves):
    acc = ut_identity(n, u)
    for row, p in moves:
        acc = ut_mul(acc, ut_elem(n, u, row, row + 1, p), u)
    return acc


def ir54_sec4_factor_poly(poly, M_vec, w, base):
    """IR54 §4 splitting of step-w poly (deg <= w*M_vec, |c| <= base^w) into <= w^(u+1) products."""
    u = len(M_vec)
    blocks = defaultdict(dict)
    for idx, coeff in poly.items():
        assert abs(coeff) <= base ** w
        offsets = tuple(min(i // m, w - 1) for i, m in zip(idx, M_vec))
        rem = tuple(i - j * m for i, j, m in zip(idx, offsets, M_vec))
        assert poly_deg_le(rem, M_vec)
        mag = abs(coeff)
        sgn = 1 if coeff >= 0 else -1
        for v in range(w):
            if v == w - 1:
                digit = mag
            else:
                mag, digit = divmod(mag, base)
            assert 0 <= digit <= base
            if digit != 0:
                blocks[(offsets, v)][rem] = sgn * digit
    products_out = []
    for (offsets, v), last_poly in sorted(blocks.items()):
        factors = []
        for rank in range(w - 1):
            exp_vec = tuple(m if rank < j else 0 for j, m in zip(offsets, M_vec))
            c = base if rank < v else 1
            factors.append({exp_vec: c})
        factors.append(poly_clean(last_poly))
        products_out.append(factors)
    assert len(products_out) <= w ** (u + 1)
    return products_out


def ir54_sec4_mask_word(mask, M_vec, base, expand_monomials=False):
    """Express mask in UT_{s+1}(A) as first-step moves in decreasing row order (IR54 §4)."""
    n = len(mask)
    s = n - 1
    u = len(M_vec)
    moves = []
    for i in range(s - 1, -1, -1):
        for j in range(i + 1, n):
            w = j - i
            entry = mask[i][j]
            if not entry:
                continue
            for factors in ir54_sec4_factor_poly(entry, M_vec, w, base):
                for row, p in commutator_word_moves(i, factors):
                    if expand_monomials:
                        for mon, coeff in sorted(p.items()):
                            moves.append((row, {mon: coeff}))
                    else:
                        moves.append((row, p))
    return moves


def ir54_sec7_repair_factor_poly(poly, m_vec, w, ell):
    """IR54 §7 repair splitting: poly divisible by ell^s (hence ell^w), deg <= w*m_vec -> <= w^u products."""
    u = len(m_vec)
    quot = poly_div_exact(poly, ell ** (w - 1))
    for coeff in quot.values():
        assert coeff % ell == 0
    blocks = defaultdict(dict)
    for idx, coeff in quot.items():
        offsets = tuple(min(i // m, w - 1) for i, m in zip(idx, m_vec))
        rem = tuple(i - j * m for i, j, m in zip(idx, offsets, m_vec))
        assert poly_deg_le(rem, m_vec)
        blocks[offsets][rem] = coeff
    products_out = []
    for offsets, last_poly in sorted(blocks.items()):
        factors = []
        for rank in range(w - 1):
            exp_vec = tuple(m if rank < j else 0 for j, m in zip(offsets, m_vec))
            factors.append({exp_vec: ell})
        factors.append(poly_clean(last_poly))
        products_out.append(factors)
    assert len(products_out) <= w ** u
    return products_out


def ir54_sec7_repair_word(u0, v0, m_vec, ell):
    """Repair word from u0 to v0 when u0 == v0 (mod ell^s A), IR54 §7 line 237."""
    n = len(u0)
    s = n - 1
    u = len(m_vec)
    diff = ut_mul(ut_inv(u0, u), v0, u)
    # Verify exact ell^s divisibility and step-w degree <= w * m_vec
    for i in range(n):
        for j in range(i + 1, n):
            w = j - i
            assert poly_deg_le(poly_deg_vec(diff[i][j], u), tuple(w * m for m in m_vec))
            for c in diff[i][j].values():
                assert c % (ell ** s) == 0
    moves = []
    for i in range(s - 1, -1, -1):
        for j in range(i + 1, n):
            w = j - i
            entry = diff[i][j]
            if not entry:
                continue
            for factors in ir54_sec7_repair_factor_poly(entry, m_vec, w, ell):
                for row, p in commutator_word_moves(i, factors):
                    moves.append((row, p))
    return moves


# ---------------------------------------------------------------------------
# Exact rational bounds on e and logarithms (ZERO FLOATS)
# ---------------------------------------------------------------------------

def rational_exp_bounds(x, terms=20):
    """Return exact (lo, hi) Fraction bounds for exp(x) for Fraction x >= 0."""
    assert x >= 0
    # Split x = k + r with integer k >= 0 and 0 <= r < 1, or compute directly for small x.
    if x > 1:
        k = int(x)
        r = x - k
        lo1, hi1 = rational_exp_bounds(Fraction(1), terms=terms)
        lor, hir = rational_exp_bounds(r, terms=terms)
        return (lo1 ** k) * lor, (hi1 ** k) * hir
    s = Fraction(0)
    term = Fraction(1)
    for n in range(terms):
        if n > 0:
            term = term * x / n
        s += term
    # Remainder for 0 <= x <= 1: sum_{n>=terms} x^n / n! <= term * x / terms * (1 / (1 - x/(terms+1)))
    next_term = term * x / terms
    rem_hi = next_term * Fraction(terms + 1, terms)
    return s, s + rem_hi


def rational_neg_exp_upper(x, terms=20):
    """Exact Fraction upper bound for exp(-x) = 1 / exp(x) when x >= 0."""
    lo, _ = rational_exp_bounds(x, terms=terms)
    return Fraction(1, 1) / lo


# ---------------------------------------------------------------------------
# Exact linear algebra over F_p and quadratic field Q(sqrt(D))
# ---------------------------------------------------------------------------

def fp_rank(rows, ncols, p):
    """Exact rank of an m x ncols matrix over F_p."""
    mat = [[v % p for v in row] for row in rows]
    r = 0
    for c in range(ncols):
        piv = None
        for i in range(r, len(mat)):
            if mat[i][c] % p != 0:
                piv = i
                break
        if piv is None:
            continue
        mat[r], mat[piv] = mat[piv], mat[r]
        inv = pow(mat[r][c], p - 2, p)
        mat[r] = [(v * inv) % p for v in mat[r]]
        for i in range(len(mat)):
            if i != r and mat[i][c] != 0:
                fac = mat[i][c]
                mat[i] = [(mat[i][k] - fac * mat[r][k]) % p for k in range(ncols)]
        r += 1
    return r


def fp_mat_mul(A, B, p):
    m = len(A)
    k = len(B)
    n = len(B[0])
    out = [[0] * n for _ in range(m)]
    for i in range(m):
        for t in range(k):
            a = A[i][t]
            if a:
                for j in range(n):
                    out[i][j] = (out[i][j] + a * B[t][j]) % p
    return out


def fp_kron(A, B, p):
    ra, ca = len(A), len(A[0])
    rb, cb = len(B), len(B[0])
    out = [[0] * (ca * cb) for _ in range(ra * rb)]
    for i in range(ra):
        for j in range(ca):
            a = A[i][j]
            if a:
                for u in range(rb):
                    for v in range(cb):
                        out[i * rb + u][j * cb + v] = (a * B[u][v]) % p
    return out


def fp_block_diag(blocks, p):
    tot_r = sum(len(B) for B in blocks)
    tot_c = sum(len(B[0]) for B in blocks)
    out = [[0] * tot_c for _ in range(tot_r)]
    r0 = c0 = 0
    for B in blocks:
        rb, cb = len(B), len(B[0])
        for i in range(rb):
            for j in range(cb):
                out[r0 + i][c0 + j] = B[i][j] % p
        r0 += rb
        c0 += cb
    return out


def quad_add(x, y):
    return (x[0] + y[0], x[1] + y[1])


def quad_sub(x, y):
    return (x[0] - y[0], x[1] - y[1])


def quad_mul(x, y, D):
    return (x[0] * y[0] + D * x[1] * y[1], x[0] * y[1] + x[1] * y[0])


def quad_pow(x, e, D):
    res = (Fraction(1), Fraction(0))
    base = x
    while e > 0:
        if e & 1:
            res = quad_mul(res, base, D)
        base = quad_mul(base, base, D)
        e >>= 1
    return res


def quad_scale(c, x):
    return (c * x[0], c * x[1])


def quad_inv(x, D):
    norm = x[0] * x[0] - D * x[1] * x[1]
    assert norm != 0
    return (x[0] / norm, -x[1] / norm)


def frac_mat_inv(M):
    """Exact inverse of square matrix over Fraction."""
    n = len(M)
    A = [list(row) + [Fraction(1 if i == j else 0) for j in range(n)] for i, row in enumerate(M)]
    for col in range(n):
        piv = None
        for r in range(col, n):
            if A[r][col] != 0:
                piv = r
                break
        assert piv is not None, "Matrix is singular"
        A[col], A[piv] = A[piv], A[col]
        inv = Fraction(1, 1) / A[col][col]
        A[col] = [v * inv for v in A[col]]
        for r in range(n):
            if r != col and A[r][col] != 0:
                fac = A[r][col]
                A[r] = [A[r][k] - fac * A[col][k] for k in range(2 * n)]
    return [row[n:] for row in A]


def hermite_sampling_matrix(b, nu):
    """Exact b*nu x b*nu matrix Phi mapping monomial coords [X^k] to Taylor samples [U^h] f(j+U)."""
    dim = b * nu
    Phi = []
    for j in range(b):
        for h in range(nu):
            row = []
            for k in range(dim):
                if k < h:
                    row.append(Fraction(0))
                else:
                    row.append(Fraction(math.comb(k, h) * (j ** (k - h))))
            Phi.append(row)
    return Phi


def hermite_matrix_quad(b, nu, t_quad, D, Phi_inv=None):
    """Exact R_t over Q(sqrt(D)) as a (b*nu)x(b*nu) matrix of (Fraction, Fraction) pairs."""
    dim = b * nu
    if Phi_inv is None:
        Phi_inv = frac_mat_inv(hermite_sampling_matrix(b, nu))
    # Build Phi_shifted: row (j, h), col k is [U^h] (j + t + U)^k = C(k, h) * (j + t)^(k-h)
    Phi_shift = []
    for j in range(b):
        jt = (Fraction(j) + t_quad[0], t_quad[1])
        pows = [(Fraction(1), Fraction(0))]
        for _ in range(dim):
            pows.append(quad_mul(pows[-1], jt, D))
        for h in range(nu):
            row = []
            for k in range(dim):
                if k < h:
                    row.append((Fraction(0), Fraction(0)))
                else:
                    row.append(quad_scale(Fraction(math.comb(k, h)), pows[k - h]))
            Phi_shift.append(row)
    # R_t = Phi_shift * Phi_inv
    R = [[(Fraction(0), Fraction(0)) for _ in range(dim)] for _ in range(dim)]
    for i in range(dim):
        for k in range(dim):
            c = Phi_shift[i][k]
            if c[0] != 0 or c[1] != 0:
                for col in range(dim):
                    v = Phi_inv[k][col]
                    if v != 0:
                        R[i][col] = quad_add(R[i][col], quad_scale(v, c))
    return R


def hermite_taylor_corrected_quad(b, nu, t_quad, c_list, D, Phi_inv=None):
    """Exact R~_t = sum_{u < b_s} c_u [Z^u] R_{t+Z} over Q(sqrt(D))."""
    dim = b * nu
    b_s = len(c_list)
    if Phi_inv is None:
        Phi_inv = frac_mat_inv(hermite_sampling_matrix(b, nu))
    # Row (j, h), col k of sum_{u < b_s} c_u [U^h Z^u] (j + t + U + Z)^k
    # = sum_{u < b_s, h+u <= k} c_u * C(k, h) * C(k-h, u) * (j+t)^(k-h-u)
    M_corr = []
    for j in range(b):
        jt = (Fraction(j) + t_quad[0], t_quad[1])
        pows = [(Fraction(1), Fraction(0))]
        for _ in range(dim):
            pows.append(quad_mul(pows[-1], jt, D))
        for h in range(nu):
            row = []
            for k in range(dim):
                acc = (Fraction(0), Fraction(0))
                for u in range(min(b_s, k - h + 1)):
                    coeff = Fraction(math.comb(k, h) * math.comb(k - h, u))
                    term = quad_mul(c_list[u], quad_scale(coeff, pows[k - h - u]), D)
                    acc = quad_add(acc, term)
                row.append(acc)
            M_corr.append(row)
    R_tilde = [[(Fraction(0), Fraction(0)) for _ in range(dim)] for _ in range(dim)]
    for i in range(dim):
        for k in range(dim):
            c = M_corr[i][k]
            if c[0] != 0 or c[1] != 0:
                for col in range(dim):
                    v = Phi_inv[k][col]
                    if v != 0:
                        R_tilde[i][col] = quad_add(R_tilde[i][col], quad_scale(v, c))
    return R_tilde


# ---------------------------------------------------------------------------
# POSITIVE SUITE 1: IR54 Section 4 (Word decomposition & nested commutators)
# ---------------------------------------------------------------------------

def suite_1_polynomial_word():
    checks = 0
    # 1a. Verify exact commutator length formula l_w = 3*2^(w-1) - 2 and matrix identity
    for s in (2, 3, 4):
        n = s + 1
        u = 2
        for w in range(1, s + 1):
            factors = [{(k % 2, (k + 1) % 2): (k + 2)} for k in range(w)]
            moves = commutator_word_moves(0, factors)
            assert len(moves) == 3 * (2 ** (w - 1)) - 2
            prod_poly = poly_const(1, u)
            for f in factors:
                prod_poly = poly_mul(prod_poly, f)
            expected = ut_elem(n, u, 0, w, prod_poly)
            actual = eval_first_step_word(n, u, moves)
            assert ut_eq(actual, expected)
            checks += 1

    # 1b. Full mask decomposition (with extreme coefficients +-base^w and degrees w*M_vec)
    test_configs = [
        (2, (2,), 3),
        (2, (2, 3), 5),
        (3, (2, 2), 4),
        (3, (1, 2, 1), 3),
        (4, (2,), 3),
    ]
    for s, M_vec, base in test_configs:
        n = s + 1
        u = len(M_vec)
        mask = ut_identity(n, u)
        for i in range(n):
            for j in range(i + 1, n):
                w = j - i
                rad = base ** w
                p = {}
                exps = list(product(*(range(w * m + 1) for m in M_vec)))
                for idx_k, mon in enumerate(exps):
                    # Deterministic dense polynomial hitting both extreme endpoints +-base^w
                    if idx_k == 0:
                        val = rad
                    elif idx_k == len(exps) - 1:
                        val = -rad
                    else:
                        val = ((137 * idx_k + 31 * (i + 1) * (j + 1)) % (2 * rad + 1)) - rad
                    if val != 0:
                        p[mon] = val
                mask[i][j] = p

        # Standard first-step polynomial word
        moves = ir54_sec4_mask_word(mask, M_vec, base, expand_monomials=False)
        U_su = sum((s + 1 - w) * (w ** (u + 1)) * (3 * (2 ** (w - 1)) - 2) for w in range(1, s + 1))
        assert len(moves) <= U_su
        for _, p in moves:
            assert poly_deg_le(poly_deg_vec(p, u), M_vec)
            assert poly_coeff_norm(p) <= base
        assert ut_eq(eval_first_step_word(n, u, moves), mask)
        checks += 1

        # Monomial-expanded word (IR54 line 128)
        V_M = math.prod(m + 1 for m in M_vec)
        mon_moves = ir54_sec4_mask_word(mask, M_vec, base, expand_monomials=True)
        assert len(mon_moves) <= V_M * U_su
        for _, p in mon_moves:
            assert len(p) <= 1
            assert poly_deg_le(poly_deg_vec(p, u), M_vec)
            assert poly_coeff_norm(p) <= base
        assert ut_eq(eval_first_step_word(n, u, mon_moves), mask)
        checks += 1

    return checks


# ---------------------------------------------------------------------------
# POSITIVE SUITE 2: IR54 Section 5 (Uniform expansion step & offset conjugation)
# ---------------------------------------------------------------------------

def suite_2_uniform_expansion():
    checks = 0
    # 2a. Exact Fraction verification of (w-1)*r < w and displacement decay > 7/8 > 3/4
    for s in range(2, 13):
        r = Fraction(1) + Fraction(1, 8 * s)
        for w in range(1, s + 1):
            assert Fraction(w - 1) * r < Fraction(w)
            decay = Fraction(1) - Fraction(w - 1, 8 * s)
            assert decay >= Fraction(7 * s + 1, 8 * s)
            assert decay > Fraction(7, 8)
            assert decay > Fraction(3, 4)
            checks += 1

    # 2b. Exact matrix test of degree-growth offset conjugation C_j = F_1 e_i(j) F_1^{-1}
    #     with M < M' <= r * M (here s=2, r=17/16; take M=(16,16), M'=(17,17))
    s = 2
    n = s + 1
    u = 2
    M_vec = (16, 16)
    Mp_vec = (17, 17)
    r = Fraction(17, 16)
    assert all(Fraction(mp) <= r * Fraction(m) for m, mp in zip(M_vec, Mp_vec))
    # Build prefix F_1 of 2 moves of degree <= M'
    p1 = {(17, 17): 3, (0, 0): -2}
    p2 = {(17, 0): 5, (0, 17): 4}
    F1 = ut_mul(ut_elem(n, u, 0, 1, p1), ut_elem(n, u, 1, 2, p2), u)
    F1_inv = ut_inv(F1, u)
    assert ut_eq(ut_mul(F1, F1_inv, u), ut_identity(n, u))
    for i_dir in range(s):
        j_off = 7
        ej = ut_elem(n, u, i_dir, i_dir + 1, poly_const(j_off, u))
        et = ut_elem(n, u, i_dir, i_dir + 1, {(17, 17): 2, (1, 0): 1})
        # Exact commutation of offset and move
        assert ut_eq(ut_mul(ej, et, u), ut_mul(et, ej, u))
        Cj = ut_mul(ut_mul(F1, ej, u), F1_inv, u)
        # Step-w degree of Cj must be <= (w-1)*M' <= w*M
        for a in range(n):
            for c in range(a + 1, n):
                w = c - a
                assert poly_deg_le(poly_deg_vec(Cj[a][c], u), tuple((w - 1) * mp for mp in Mp_vec))
                assert poly_deg_le(poly_deg_vec(Cj[a][c], u), tuple(w * m for m in M_vec))
        # Right translation of g in mu(M, L) preserves step-w degree <= w*M
        g = ut_identity(n, u)
        g[0][1] = {(16, 16): 11}
        g[1][2] = {(16, 15): -9}
        g[0][2] = {(32, 32): 100}
        assert ut_step_deg_ok(ut_mul(g, Cj, u), u, M_vec)
        # Verify exact identity (g * Cj) * F1 = g * F1 * e_i(j) and (g * Cj) * F1 * et = g * F1 * et * e_i(j)
        assert ut_eq(ut_mul(ut_mul(g, Cj, u), F1, u), ut_mul(ut_mul(g, F1, u), ej, u))
        assert ut_eq(
            ut_mul(ut_mul(ut_mul(g, Cj, u), F1, u), et, u),
            ut_mul(ut_mul(ut_mul(g, F1, u), et, u), ej, u),
        )
        checks += 1

    # 2c. Exact matrix test of fixed-degree scaled monomial offset C_j = F_1 e_i(j X^nu) F_1^{-1}
    #     at M = M' = M_0 (using small M_0_test=(3, 3) to exercise the exact algebraic identity)
    s = 3
    n = s + 1
    u = 2
    M0 = (3, 3)
    F1_sc = eval_first_step_word(
        n, u,
        [(0, {(3, 3): 2}), (1, {(3, 2): -3}), (2, {(2, 3): 5}), (0, {(1, 3): 4})],
    )
    F1_sc_inv = ut_inv(F1_sc, u)
    for i_dir in range(s):
        nu_exp = (3, 3)
        ej_sc = ut_elem(n, u, i_dir, i_dir + 1, {nu_exp: 5})
        et_sc = ut_elem(n, u, i_dir, i_dir + 1, {nu_exp: 11})
        assert ut_eq(ut_mul(ej_sc, et_sc, u), ut_mul(et_sc, ej_sc, u))
        Cj_sc = ut_mul(ut_mul(F1_sc, ej_sc, u), F1_sc_inv, u)
        assert ut_step_deg_ok(Cj_sc, u, M0)
        g_sc = ut_identity(n, u)
        g_sc[0][1] = {(3, 3): 7}
        g_sc[1][2] = {(3, 3): -5}
        g_sc[2][3] = {(3, 3): 9}
        g_sc[0][3] = {(9, 9): 42}
        assert ut_step_deg_ok(ut_mul(g_sc, Cj_sc, u), u, M0)
        checks += 1

    # 2d. Exact boundary-strip counting bound on uniform integer interval [-N, N]
    for N in (2, 5, 13, 40):
        for disp in range(-N - 3, N + 4):
            exits = sum(1 for x in range(-N, N + 1) if abs(x + disp) > N)
            prob = Fraction(exits, 2 * N + 1)
            b_prime = abs(disp)
            assert prob <= Fraction(2 * b_prime, N)
            if b_prime == 0:
                assert exits == 0
            checks += 1

    return checks


# ---------------------------------------------------------------------------
# POSITIVE SUITE 3: IR54 Sections 6 & 8 (Degree growth, scales, leakage & DAG)
# ---------------------------------------------------------------------------

def suite_3_scales_and_quantifiers():
    checks = 0

    # 3a. Exact integer simulation of degree growth M_l -> min(m_l, floor(r * M_l))
    for s in (2, 3, 4, 5):
        M0 = 32 * s
        r = Fraction(1) + Fraction(1, 8 * s)
        target_vecs = [
            (M0,),
            (M0, M0),
            (M0 + 1, 5 * M0),
            (2 * M0, 10 * M0, 50 * M0),
            (M0, 100 * M0),
        ]
        for m_vec in target_vecs:
            u = len(m_vec)
            cur = (M0,) * u
            traj = [cur]
            while cur != m_vec:
                nxt = []
                for cur_l, m_l in zip(cur, m_vec):
                    cand = (cur_l * (8 * s + 1)) // (8 * s)  # exact floor(r * cur_l)
                    assert cand > cur_l
                    step_val = min(m_l, cand)
                    if step_val < m_l:
                        # Non-final step must increase (1 + M_l) by at least 1 + 1/(16s)
                        assert Fraction(1 + step_val, 1 + cur_l) >= Fraction(1) + Fraction(1, 16 * s)
                    nxt.append(step_val)
                cur = tuple(nxt)
                traj.append(cur)
            l_steps = len(traj) - 1
            V_m = math.prod(1 + m for m in m_vec)
            sum_V = sum(math.prod(1 + x for x in vec) for vec in traj)
            # Exact geometric sum bound from IR54 line 260: sum_j V_{M_j} <= (16s + 2) V_m
            assert sum_V <= (16 * s + 2) * V_m
            # Exact bound on step count l <= 17*s*W (using exact integer check via (1+1/(16s))^(l-1) < V_m)
            if l_steps >= 1:
                assert (Fraction(16 * s + 1, 16 * s) ** (l_steps - 1)) < Fraction(V_m)
            # Exact scale schedule L_j = L_sharp * (1 + (r-1)*j/(l+1))
            # Check L_j < L_{j+1} <= r*L_j and L_{j+1}-L_j >= A_s*(B+W)
            W_int = 1 + V_m.bit_length()  # exact integer >= 1 + log_2(V_m) >= 1 + ln(V_m)
            B_val = 10
            A_s = 10
            C_sB = 144 * s * s * A_s * (B_val + 1)
            K1_val = W_int
            L_sharp = Fraction(C_sB * (K1_val + W_int * W_int))
            L_seq = [L_sharp * (Fraction(1) + (r - 1) * Fraction(j, l_steps + 1)) for j in range(l_steps + 1)]
            for j in range(l_steps):
                assert L_seq[j] < L_seq[j + 1] <= r * L_seq[j]
                inc = L_seq[j + 1] - L_seq[j]
                assert inc >= Fraction(A_s * (B_val + W_int))
            assert L_seq[-1] < r * L_sharp
            checks += 1

    # 3a2. Exact rational bound (1 + 1/(16s))^(17s) > e for s in {2, 3, 4, 5} (IR54 §6 step count l < 17s W)
    _, e_hi = rational_exp_bounds(Fraction(1), terms=20)
    for s in (2, 3, 4, 5):
        assert (Fraction(16 * s + 1, 16 * s) ** (17 * s)) > e_hi
        checks += 1

    # 3b. Exact 8-path leakage budget for Q_{ij}: 4*e^(-3B) + 4*e^(-2B) < 0.741 (B>=1) and < 0.084 (B>=2)
    e_neg1_hi = rational_neg_exp_upper(Fraction(1), terms=25)
    for B in (1, 2, 5, 20):
        coeff_Q = 4 * (e_neg1_hi ** (3 * B)) + 4 * (e_neg1_hi ** (2 * B))
        assert coeff_Q < Fraction(741, 1000)
        if B >= 2:
            assert coeff_Q < Fraction(84, 1000)
        checks += 1

    # 3c. Exact acyclic parameter DAG from IR54 §§3, 6 & [V] (4.1), (5.4)-(5.5)
    for u in (1, 2, 3):
        for s in (2, 3):
            C_star = Fraction(10)
            rho = Fraction(1, 100)
            zeta = Fraction(1, 10)
            c_pol = Fraction(1, 10000)
            gamma = min(Fraction(1), c_pol / (4 * C_star))
            a0 = Fraction(1, 4) * min(Fraction(1), rho * gamma)
            L0 = Fraction(4 * s * s)
            W0 = Fraction(math.comb(s + 2, 3))
            beta = a0 / L0
            J = Fraction(1000)
            kappa = Fraction(10) * J / beta
            M0 = 32 * s
            r = Fraction(1) + Fraction(1, 8 * s)
            # Check polarization & decoding inequalities (IR54 §3 line 89, 98)
            # With gamma*n*q <= T <= 2*gamma*n*q:
            assert C_star * (2 * gamma) <= c_pol  # C_* T <= c n q
            assert (a0 + beta * L0) < rho * gamma  # (a_0 + beta L_0) n q < rho T
            # Check C_s^circ and fixed-u lambda, c_+, C_mask BEFORE B
            C_s_circ = sum((s + 1 - w) * ((w * M0 + 1) ** u) * (w + 2) for w in range(1, s + 1))
            eps_s = Fraction(1, 1000 * s)
            lam = eps_s / (4 * C_s_circ)
            assert lam > 0
            # Choose smallest integer j_+ >= 0 with eps_s * r^(j_+) / (2 * C_s_circ) >= kappa + 4
            # Check existence via exact rational inequality r^j >= (kappa+4) * 2 * C_s_circ / eps_s
            target_ratio = (kappa + 4) * 2 * C_s_circ / eps_s
            # Fast integer upper bound on j_+: since r^(8s) >= 2 (exact Bernoulli (1+1/(8s))^(8s) >= 2)
            assert r ** (8 * s) >= 2
            k_pow = (int(target_ratio) + 1).bit_length()
            j_plus = 8 * s * k_pow
            assert eps_s * (r ** j_plus) / (2 * C_s_circ) >= kappa + 4
            c_plus = (r ** j_plus) / (2 * C_s_circ)
            C_mask = max(Fraction(1), C_s_circ * c_plus)
            # Check L_-, L_+ alphabet bounds for B = 2 * C_s_circ (so L_- = 1)
            B_min = 2 * C_s_circ
            L_minus = Fraction(B_min, 2 * C_s_circ)
            L_plus = c_plus * B_min
            assert L_minus >= 1
            assert C_s_circ * L_minus <= B_min
            assert C_s_circ * L_plus <= C_mask * B_min
            # Check [V] (5.4)-(5.5) rational geometry inequalities (using exact rational sqrt bounds)
            lam_h = Fraction(1, 100)
            G0 = 2 * C_mask
            c0 = lam_h * beta * lam / 100
            t_g = c0 / (100 * (J + C_mask + 5))
            # Exact bounds for v >= 1: t^2/(3v) <= sqrt(v^2 + t^2) - v <= t^2/(2v)
            # Verify algebraic identity (v + t^2/(3v))^2 <= v^2 + t^2 <= (v + t^2/(2v))^2 for 0 < t <= 1 <= v
            for v_len in (Fraction(1), G0, Fraction(1) + lam_h):
                assert (v_len + t_g * t_g / (3 * v_len)) ** 2 <= v_len * v_len + t_g * t_g
                assert v_len * v_len + t_g * t_g <= (v_len + t_g * t_g / (2 * v_len)) ** 2
            # Hence e_gap >= t_g^2 / 6 and 100 * e_gap <= 50 * t_g^2 <= c0
            assert 50 * t_g * t_g <= c0
            # Check Hermite C_a = 2 + 8*W0/a0 derivation: (1 + 2*sigma/a0)^W0 - 1 <= 4*W0*sigma/a0
            # whenever 2*W0*sigma/a0 <= 1
            sigma_edge = a0 / (2 * W0)
            lhs_herm = (Fraction(1) + 2 * sigma_edge / a0) ** int(W0) - 1
            rhs_herm = 4 * W0 * sigma_edge / a0
            assert lhs_herm <= rhs_herm
            checks += 1

    return checks


# ---------------------------------------------------------------------------
# POSITIVE SUITE 4: IR54 Section 7 (Polynomial repair & Taylor correction)
# ---------------------------------------------------------------------------

def suite_4_repair_and_taylor():
    checks = 0

    # 4a. Exact polynomial repair in UT_{s+1}(Z[X_1, ..., X_u])
    repair_configs = [
        (2, (2, 2), 5),
        (3, (2, 2), 7),
        (3, (1, 2, 1), 5),
        (4, (2,), 3),
    ]
    for s, m_vec, ell in repair_configs:
        n = s + 1
        u = len(m_vec)
        u0 = ut_identity(n, u)
        v0 = ut_identity(n, u)
        for i in range(n):
            for j in range(i + 1, n):
                w = j - i
                exps = list(product(*(range(w * m + 1) for m in m_vec)))
                p_base = {}
                p_shift = {}
                for k, mon in enumerate(exps):
                    c0 = ((29 * k + 7 * i + 11 * j) % 19) - 9
                    dc = ((13 * k + 5 * i - 3 * j) % 11) - 5
                    if c0 != 0:
                        p_base[mon] = c0
                    val_v = c0 + (ell ** s) * dc
                    if val_v != 0:
                        p_shift[mon] = val_v
                u0[i][j] = p_base
                v0[i][j] = p_shift
        assert ut_eq(ut_mod(u0, ell ** s), ut_mod(v0, ell ** s))
        moves = ir54_sec7_repair_word(u0, v0, m_vec, ell)
        U_rep = sum((s + 1 - w) * (w ** u) * (3 * (2 ** (w - 1)) - 2) for w in range(1, s + 1))
        assert len(moves) <= U_rep
        cur = u0
        for row, p_shift in moves:
            # Every repair move has deg <= m_vec and is divisible coefficientwise by ell
            assert poly_deg_le(poly_deg_vec(p_shift, u), m_vec)
            for c in p_shift.values():
                assert c % ell == 0
            # Check intermediate buffer conjugation u' e_i(j) (u')^{-1} respects step-w degree <= w*m_vec
            cur_inv = ut_inv(cur, u)
            conj = ut_mul(ut_mul(cur, ut_elem(n, u, row, row + 1, poly_const(3, u)), u), cur_inv, u)
            for a in range(n):
                for c_idx in range(a + 1, n):
                    w = c_idx - a
                    assert poly_deg_le(poly_deg_vec(conj[a][c_idx], u), tuple((w - 1) * m for m in m_vec))
                    assert poly_deg_le(poly_deg_vec(conj[a][c_idx], u), tuple(w * m for m in m_vec))
            cur = ut_mul(cur, ut_elem(n, u, row, row + 1, p_shift), u)
            assert ut_step_deg_ok(cur, u, m_vec)
        assert ut_eq(cur, v0)
        checks += 1

    # 4b. Exact Hermite R_t and Taylor-corrected R~_t over Q(sqrt(2))
    #     Test ramified (ell=2 with b=1? Need ell > b!), inert (ell=5 > b=3), split (ell=7 > b=3)
    #     and ramified ell=2 with b=1!
    D_quad = 2
    for ell, b, nu, b_s in [(2, 1, 5, 3), (5, 3, 4, 2), (7, 3, 4, 2)]:
        assert ell > b
        Phi = hermite_sampling_matrix(b, nu)
        Phi_inv = frac_mat_inv(Phi)
        dim = b * nu
        # Verify common denominator of Phi_inv divides (b!)^(2*nu)
        common_denom = math.factorial(b) ** (2 * nu)
        for row in Phi_inv:
            for val in row:
                assert (val * common_denom).denominator == 1

        # Pick t, t0 in Z[sqrt(2)] with t == t0 (mod ell)
        t_q = (Fraction(3), Fraction(-2))
        delta_q = (Fraction(ell * 4), Fraction(ell * (-3)))
        t0_q = quad_add(t_q, delta_q)
        mod_val = ell ** b_s
        # c_u in Z[sqrt(2)] congruent to (t0 - t)^u mod ell^(b_s), with c_0 = 1
        c_list = [(Fraction(1), Fraction(0))]
        for u_ord in range(1, b_s):
            pw = quad_pow(delta_q, u_ord, D_quad)
            c_list.append((Fraction(int(pw[0]) % mod_val), Fraction(int(pw[1]) % mod_val)))

        R_t = hermite_matrix_quad(b, nu, t_q, D_quad, Phi_inv=Phi_inv)
        R_t0 = hermite_matrix_quad(b, nu, t0_q, D_quad, Phi_inv=Phi_inv)
        R_tilde = hermite_taylor_corrected_quad(b, nu, t_q, c_list, D_quad, Phi_inv=Phi_inv)

        # (i) Verify R_t, R_t0, R_tilde are integral at ell and R_tilde == R_t0 (mod ell^{b_s})
        for r_idx in range(dim):
            for c_idx in range(dim):
                for comp in range(2):
                    v_t = R_t[r_idx][c_idx][comp]
                    v_t0 = R_t0[r_idx][c_idx][comp]
                    v_til = R_tilde[r_idx][c_idx][comp]
                    assert math.gcd(v_t.denominator, ell) == 1
                    assert math.gcd(v_t0.denominator, ell) == 1
                    assert math.gcd(v_til.denominator, ell) == 1
                    diff_val = v_til - v_t0
                    assert math.gcd(diff_val.denominator, ell) == 1
                    assert diff_val.numerator % mod_val == 0

        # (ii) Verify unitriangularity in monomial coordinates: Phi^{-1} * R_tilde * Phi is upper unitriangular!
        #      Compute M_mon = Phi^{-1} * R_tilde * Phi
        tmp = [[(Fraction(0), Fraction(0)) for _ in range(dim)] for _ in range(dim)]
        for i in range(dim):
            for k in range(dim):
                a = Phi_inv[i][k]
                if a != 0:
                    for j in range(dim):
                        tmp[i][j] = quad_add(tmp[i][j], quad_scale(a, R_tilde[k][j]))
        M_mon = [[(Fraction(0), Fraction(0)) for _ in range(dim)] for _ in range(dim)]
        for i in range(dim):
            for k in range(dim):
                c_val = tmp[i][k]
                if c_val[0] != 0 or c_val[1] != 0:
                    for j in range(dim):
                        bv = Phi[k][j]
                        if bv != 0:
                            M_mon[i][j] = quad_add(M_mon[i][j], quad_scale(bv, c_val))
        for i in range(dim):
            assert M_mon[i][i] == (Fraction(1), Fraction(0))
            for j in range(i):
                assert M_mon[i][j] == (Fraction(0), Fraction(0))

        # (iii) Verify exact row-span identity for h + b_s <= nu (IR54 line 226)
        for j in range(b):
            for h in range(nu - b_s + 1):
                r_idx = j * nu + h
                for c_idx in range(dim):
                    expected_cell = (Fraction(0), Fraction(0))
                    for u_ord in range(b_s):
                        comb_hu = Fraction(math.comb(h + u_ord, u_ord))
                        src = R_t[j * nu + h + u_ord][c_idx]
                        expected_cell = quad_add(expected_cell, quad_mul(c_list[u_ord], quad_scale(comb_hu, src), D_quad))
                    assert R_tilde[r_idx][c_idx] == expected_cell

        # (iv) Repair case t_0 = 0 (with t == 0 mod ell) conjugated by arbitrary permutation Pi:
        #      Pi^{-1} R~_t Pi == I (mod ell^{b_s}) EVEN on mismatched boundary entries!
        t_rep = (Fraction(ell * 3), Fraction(ell * (-5)))
        c_rep = [(Fraction(1), Fraction(0))]
        neg_t_rep = quad_scale(Fraction(-1), t_rep)
        for u_ord in range(1, b_s):
            pw = quad_pow(neg_t_rep, u_ord, D_quad)
            c_rep.append((Fraction(int(pw[0]) % mod_val), Fraction(int(pw[1]) % mod_val)))
        R_rep = hermite_taylor_corrected_quad(b, nu, t_rep, c_rep, D_quad, Phi_inv=Phi_inv)
        # Arbitrary cyclic permutation Pi of [0..dim-1]
        perm = [(i + 1) % dim for i in range(dim)]
        for i in range(dim):
            for j in range(dim):
                # (Pi^{-1} R_rep Pi)[i][j] = R_rep[perm[i]][perm[j]]
                val = R_rep[perm[i]][perm[j]]
                target = (Fraction(1 if i == j else 0), Fraction(0))
                for comp in range(2):
                    d_cell = val[comp] - target[comp]
                    assert math.gcd(d_cell.denominator, ell) == 1
                    assert d_cell.numerator % mod_val == 0
        checks += 1

    return checks


# ---------------------------------------------------------------------------
# POSITIVE SUITE 5: Shared Input Kernel over F_p & Witt Scalar Homogeneity
# ---------------------------------------------------------------------------

def suite_5_shared_kernel_and_witt():
    checks = 0
    # 5a. Exact shared-kernel factorization Delta_ij = E_ij + E'_ij over F_p (IR54 line 241)
    p = 101
    D = 6
    b_pkt = 2
    d_V = 4
    I_V = [[1 if i == j else 0 for j in range(d_V)] for i in range(d_V)]
    I_b = [[1 if i == j else 0 for j in range(b_pkt)] for i in range(b_pkt)]

    # Projection pi: first b_pkt coordinates; section F_g(v) = [v_0, v_1, a*v_0+b*v_1, c*v_0+d*v_1]^T
    def make_section(params):
        a, b_c, c, d_c = params
        return [
            [1, 0],
            [0, 1],
            [a % p, b_c % p],
            [c % p, d_c % p],
        ]

    # Common input sections F^- and common intermediate sections F^0
    F_minus = fp_block_diag([make_section((i + 1, 2 * i + 3, 3 * i + 1, i + 5)) for i in range(D)], p)
    F_zero = fp_block_diag([make_section((i + 1, 2 * i + 3, 3 * i + 1, i + 5)) if i < 4 else make_section((7 * i, 11, 13, 17)) for i in range(D)], p)

    # Common invertible P_0 (block-preserving on first 4 indices, nontrivial mixing on last 2)
    P0 = [[1 if i == j else 0 for j in range(D)] for i in range(D)]
    P0[4][5] = 3
    P0[5][4] = 2  # det = 1 - 6 = -5 != 0 mod 101

    # Compute Delta(P0) = (P0 x I_V) F^- - F^0 (P0 x I_b)
    lhs_P0 = fp_mat_mul(fp_kron(P0, I_V, p), F_minus, p)
    rhs_P0 = fp_mat_mul(F_zero, fp_kron(P0, I_b, p), p)
    Delta_P0 = [[(lhs_P0[r][c] - rhs_P0[r][c]) % p for c in range(D * b_pkt)] for r in range(D * d_V)]
    rank_P0 = fp_rank(Delta_P0, D * b_pkt, p)
    assert 0 < rank_P0 < D * b_pkt  # nontrivial common discrepancy

    # Build N = 12 distinct labels with different invertible Q_i and output sections F^+_i
    N_labels = 12
    stacked_E_rows = []
    for label in range(N_labels):
        # Invertible Q_i (upper triangular with 1s on diagonal)
        Qi = [[1 if r == c else (0 if r > c else ((label + 1) * (r + 2 * c + 1)) % p) for c in range(D)] for r in range(D)]
        # Output sections F^+_i: matches F^0 on first 5 indices, differs on last 1
        F_plus_i = fp_block_diag(
            [make_section((i + 1, 2 * i + 3, 3 * i + 1, i + 5)) if i < 4
             else (make_section((7 * i, 11, 13, 17)) if i == 4 else make_section((label + 2, 3 * label + 1, 5, 9)))
             for i in range(D)],
            p,
        )
        R_i = fp_mat_mul(Qi, P0, p)
        # Full Delta_i
        l_full = fp_mat_mul(fp_kron(R_i, I_V, p), F_minus, p)
        r_full = fp_mat_mul(F_plus_i, fp_kron(R_i, I_b, p), p)
        Delta_i = [[(l_full[r][c] - r_full[r][c]) % p for c in range(D * b_pkt)] for r in range(D * d_V)]
        # E_i = (Qi x I_V) Delta_P0
        E_i = fp_mat_mul(fp_kron(Qi, I_V, p), Delta_P0, p)
        # Delta(Qi) = (Qi x I_V) F^0 - F^+_i (Qi x I_b), E'_i = Delta(Qi) (P0 x I_b)
        l_Q = fp_mat_mul(fp_kron(Qi, I_V, p), F_zero, p)
        r_Q = fp_mat_mul(F_plus_i, fp_kron(Qi, I_b, p), p)
        Delta_Qi = [[(l_Q[r][c] - r_Q[r][c]) % p for c in range(D * b_pkt)] for r in range(D * d_V)]
        Ep_i = fp_mat_mul(Delta_Qi, fp_kron(P0, I_b, p), p)
        # Exact factorization Delta_i == E_i + E'_i
        for r in range(D * d_V):
            for c in range(D * b_pkt):
                assert (E_i[r][c] + Ep_i[r][c]) % p == Delta_i[r][c]
        # Rank bound on E'_i
        assert fp_rank(Ep_i, D * b_pkt, p) == fp_rank(Delta_Qi, D * b_pkt, p)
        stacked_E_rows.extend(E_i)
        checks += 1

    # codim(intersection_i ker E_i) == rank(vertical stack of all E_i) == rank(Delta_P0)!
    codim_shared = fp_rank(stacked_E_rows, D * b_pkt, p)
    assert codim_shared == rank_P0
    checks += 1

    # 5b. Exact Witt scalar multiplication homogeneity & distributivity for s = 2, 3 (IR54 §3 line 98)
    #     (i) Symbolic multiplication-polynomial homogeneity: for constant Witt vector c and variable Z,
    #         slot a of c * Z over Z[Z_0, ...] (and mod p) is homogeneous of exact Z-weight p^a.
    #         Checked for W_2 at p in {3, 5, 7, 11} and W_3 at p in {3, 5}.
    def poly_pow_int(poly_d, e, u_vars):
        res = {(0,) * u_vars: 1}
        base_p = poly_d
        while e > 0:
            if e & 1:
                res = poly_mul(res, base_p)
            base_p = poly_mul(base_p, base_p)
            e >>= 1
        return res

    for s_witt, primes_witt in ((2, (3, 5, 7, 11)), (3, (3, 5))):
        for p_witt in primes_witt:
            c_vec = tuple((2 + i) % p_witt or 1 for i in range(s_witt))
            w_c = [
                sum((p_witt ** i) * (c_vec[i] ** (p_witt ** (a - i))) for i in range(a + 1))
                for a in range(s_witt)
            ]

            def ghost_Z(a):
                out = {}
                for i in range(a + 1):
                    exp = [0] * s_witt
                    exp[i] = p_witt ** (a - i)
                    out[tuple(exp)] = p_witt ** i
                return out

            F_slots = []
            for a in range(s_witt):
                rhs = poly_scale(w_c[a], ghost_Z(a))
                for i in range(a):
                    rhs = poly_sub(rhs, poly_scale(p_witt ** i, poly_pow_int(F_slots[i], p_witt ** (a - i), s_witt)))
                Fa = poly_div_exact(rhs, p_witt ** a)
                Fa_modp = poly_mod(Fa, p_witt)
                assert len(Fa_modp) > 0
                for exps in Fa.keys():
                    wt = sum(exps[i] * (p_witt ** i) for i in range(s_witt))
                    assert wt == p_witt ** a
                F_slots.append(Fa)
                checks += 1

    #     (ii) Exact Witt-vector ring arithmetic & decoder distributivity over W_s(F_p)
    #          for s in {2, 3} and p in {3, 5, 7, 11}: verify tau^{-1}*(tau*y +_Witt Delta) = y +_Witt (tau^{-1}*Delta)
    #          and preservation of leading-zero increment valuation under multiplication by Witt unit tau^{-1}.
    for s_witt in (2, 3):
        for p_witt in (3, 5, 7, 11):
            mod_ps = p_witt ** s_witt

            def witt_ghosts(v):
                return [
                    sum((p_witt ** i) * (v[i] ** (p_witt ** (a - i))) for i in range(a + 1))
                    for a in range(s_witt)
                ]

            def ghosts_to_witt(gs):
                coords = []
                for a in range(s_witt):
                    num = gs[a] - sum((p_witt ** i) * (coords[i] ** (p_witt ** (a - i))) for i in range(a))
                    assert num % (p_witt ** a) == 0
                    coords.append((num // (p_witt ** a)) % p_witt)
                return tuple(coords)

            def witt_add(x, y):
                gx, gy = witt_ghosts(x), witt_ghosts(y)
                return ghosts_to_witt([a + b for a, b in zip(gx, gy)])

            def witt_mul(x, y):
                gx, gy = witt_ghosts(x), witt_ghosts(y)
                return ghosts_to_witt([a * b for a, b in zip(gx, gy)])

            def witt_inv(u_w):
                assert u_w[0] % p_witt != 0
                gu = witt_ghosts(u_w)
                # Solve inv_a sequentially so w_a(u) * w_a(inv) == 1 (mod p^{a+1})
                coords = []
                for a in range(s_witt):
                    rem = (1 - gu[a] * sum((p_witt ** i) * (coords[i] ** (p_witt ** (a - i))) for i in range(a))) % (p_witt ** (a + 1))
                    assert rem % (p_witt ** a) == 0
                    rhs_fp = (rem // (p_witt ** a)) % p_witt
                    inv0 = pow(u_w[0], -1, p_witt)
                    coords.append((rhs_fp * inv0) % p_witt)
                return tuple(coords)

            one_w = (1,) + (0,) * (s_witt - 1)
            tau_samples = [
                tuple(((1 + i + k) % p_witt) if i > 0 else ((1 + k) % (p_witt - 1) + 1) for i in range(s_witt))
                for k in range(3)
            ]
            y_samples = [
                tuple((2 * i + k) % p_witt for i in range(s_witt))
                for k in range(3)
            ]
            delta_samples = [
                tuple((i + 2 * k + 1) % p_witt for i in range(s_witt))
                for k in range(2)
            ] + [(0,) + tuple((1 + i) % p_witt for i in range(s_witt - 1))]

            for tau_w in tau_samples:
                tau_inv = witt_inv(tau_w)
                assert witt_mul(tau_w, tau_inv) == one_w
                for y_w in y_samples:
                    ty = witt_mul(tau_w, y_w)
                    for d_w in delta_samples:
                        lhs = witt_mul(tau_inv, witt_add(ty, d_w))
                        rhs = witt_add(y_w, witt_mul(tau_inv, d_w))
                        assert lhs == rhs
                        if d_w[0] == 0:
                            assert witt_mul(tau_inv, d_w)[0] == 0
            checks += 1

    return checks


# ---------------------------------------------------------------------------
# POSITIVE SUITE 6: IR54 Section 9 (Field presentation, B(X,Y), C(y)) & Sec 1
# ---------------------------------------------------------------------------

def suite_6_field_presentation_and_sec1():
    checks = 0

    # 6a. Exact cyclotomic inequality m <= 2 * phi(m)^2 for all 1 <= m <= 5000 (IR54 line 42)
    def euler_phi(n):
        res = n
        d = 2
        tmp = n
        while d * d <= tmp:
            if tmp % d == 0:
                while tmp % d == 0:
                    tmp //= d
                res -= res // d
            d += 1
        if tmp > 1:
            res -= res // tmp
        return res

    eq_attained = False
    for m in range(1, 5001):
        ph = euler_phi(m)
        assert m <= 2 * ph * ph
        if m == 2 * ph * ph:
            eq_attained = True
    assert eq_attained  # attained at m = 2
    checks += 1

    # 6a2. Exact pure-radical Eisenstein discriminant bound B_K <= 2*delta_K (IR54 line 43)
    #      For K = Q(u^(1/m)) with |u| >= 2 squarefree and m >= 2:
    #      X^m - u is Eisenstein at every prime p | u, so [K:Q] = m, each p | u is totally ramified
    #      with local different exponent >= m - 1, giving v_p(Delta_K) >= m - 1 and |Delta_K| >= |u|^(m-1).
    #      Hence 2*delta_K = (2/m)*log|Delta_K| >= (2*(m-1)/m)*log|u| >= log|u| = B_K,
    #      equivalently exact integer inequality (|Delta_K|_lb)^2 >= |u|^m.
    def prime_factors_squarefree(n_abs):
        facs = []
        d = 2
        tmp = n_abs
        while d * d <= tmp:
            if tmp % d == 0:
                cnt = 0
                while tmp % d == 0:
                    tmp //= d
                    cnt += 1
                assert cnt == 1, f"{n_abs} is not squarefree at prime {d}"
                facs.append(d)
            d += 1
        if tmp > 1:
            facs.append(tmp)
        return facs

    for m_rad, u_rad in (
        (2, 2), (2, 3), (2, 6), (2, -5), (3, 2), (3, 6), (3, 10),
        (4, 2), (4, 6), (5, 3), (5, 14), (6, 2), (7, 10),
    ):
        u_abs = abs(u_rad)
        assert m_rad >= 2 and u_abs >= 2
        primes_u = prime_factors_squarefree(u_abs)
        assert len(primes_u) >= 1 and math.prod(primes_u) == u_abs
        # Check Eisenstein criterion at every p | u: leading coeff 1 not div by p, middle 0, const -u div by p not p^2
        for p_e in primes_u:
            assert u_rad % p_e == 0 and u_rad % (p_e * p_e) != 0
        # Exact polynomial discriminant |disc(X^m - u)| = m^m * |u|^(m-1);
        # because X^m - u is Eisenstein at each p | u, Z[alpha] is p-maximal at every p | u,
        # so v_p(Delta_K) == v_p(disc(X^m - u)) == m*v_p(m) + (m - 1) >= m - 1!
        poly_disc_abs = (m_rad ** m_rad) * (u_abs ** (m_rad - 1))
        delta_K_lb = 1
        for p_e in primes_u:
            vp_m = 0
            tmp_m = m_rad
            while tmp_m % p_e == 0:
                tmp_m //= p_e
                vp_m += 1
            vp_disc = m_rad * vp_m + (m_rad - 1)
            assert vp_disc >= m_rad - 1
            assert poly_disc_abs % (p_e ** vp_disc) == 0
            assert poly_disc_abs % (p_e ** (vp_disc + 1)) != 0
            delta_K_lb *= p_e ** vp_disc
        # Exact integer verification of B_K <= 2*delta_K: |Delta_K|^2 >= |u|^m (and even |u|^(2*(m-1)) >= |u|^m)
        assert (u_abs ** (m_rad - 1)) ** 2 >= u_abs ** m_rad
        assert delta_K_lb ** 2 >= u_abs ** m_rad
        checks += 1

    # 6b. Exact base-(v+1) Vandermonde encoding in IR54 §9 line 273
    for a in (1, 2, 3, 4):
        for h in (1, 2, 5, 16, 27):
            # v = ceil(h^(1/a)) computed purely with exact integers
            v = 1
            while v ** a < h:
                v += 1
            assert (v - 1) ** a < h <= v ** a
            assert (v + 1) ** a > h
            # Encode 0..h-1 in base v+1 and verify distinct exponent tuples with all coords <= v
            seen = set()
            for k in range(h):
                digits = []
                tmp = k
                for _ in range(a):
                    digits.append(tmp % (v + 1))
                    tmp //= (v + 1)
                assert tmp == 0
                assert all(0 <= dig <= v for dig in digits)
                # Verify weighted sum recovers k exactly
                assert sum(digits[i] * ((v + 1) ** i) for i in range(a)) == k
                seen.add(tuple(digits))
            assert len(seen) == h
            # Check h*v <= d^2 when h <= d (in particular v <= h)
            assert v <= h
            checks += 1

    # 6c. Exact divided-difference determinant B(X,Y) and trace map C(y) = Tr(y B(X, xi))
    #     Case 1: F = Q(sqrt(2), sqrt(3)) (d=4), K = Q(sqrt(2)) (h=2), xi = (sqrt(2), sqrt(3)), u=2
    #     Relations P_1(X1, X2) = X1^2 - 2, P_2(X1, X2) = X2^2 - 3
    #     A = [[X1 + Y1, 0], [0, X2 + Y2]], B(X, Y) = (X1 + Y1)(X2 + Y2)
    #     Represent F in basis (1, sqrt(2), sqrt(3), sqrt(6))
    def biquad_mul(x, y):
        a0, a1, a2, a3 = x
        b0, b1, b2, b3 = y
        return (
            a0 * b0 + 2 * a1 * b1 + 3 * a2 * b2 + 6 * a3 * b3,
            a0 * b1 + a1 * b0 + 3 * a2 * b3 + 3 * a3 * b2,
            a0 * b2 + 2 * a1 * b3 + a2 * b0 + 2 * a3 * b1,
            a0 * b3 + a1 * b2 + a2 * b1 + a3 * b0,
        )

    def biquad_trace(x):
        return 4 * x[0]

    def biquad_conj(x, s1, s2):
        # s1, s2 in {+1, -1}: sqrt(2) -> s1*sqrt(2), sqrt(3) -> s2*sqrt(3)
        return (x[0], s1 * x[1], s2 * x[2], s1 * s2 * x[3])

    xi1 = (0, 1, 0, 0)  # sqrt(2)
    xi2 = (0, 0, 1, 0)  # sqrt(3)
    # B(X, xi) = (X1 + sqrt(2))(X2 + sqrt(3)) = sqrt(6) + sqrt(3)*X1 + sqrt(2)*X2 + 1*X1*X2
    B_coeffs = {
        (0, 0): (0, 0, 0, 1),
        (1, 0): (0, 0, 1, 0),
        (0, 1): (0, 1, 0, 0),
        (1, 1): (1, 0, 0, 0),
    }
    tau = biquad_mul((0, 2, 0, 0), (0, 0, 2, 0))  # 2*sqrt(2) * 2*sqrt(3) = 4*sqrt(6)
    assert tau == (0, 0, 0, 4)

    # Verify B(xi, sigma(xi)) == 0 for all sigma != id
    for s1, s2 in [(1, -1), (-1, 1), (-1, -1)]:
        # (xi1 + s1*xi1)*(xi2 + s2*xi2)
        f1 = tuple(a + s1 * b for a, b in zip(xi1, xi1))
        f2 = tuple(a + s2 * b for a, b in zip(xi2, xi2))
        assert biquad_mul(f1, f2) == (0, 0, 0, 0)

    def C_map(y):
        return poly_clean({mon: biquad_trace(biquad_mul(y, bc)) for mon, bc in B_coeffs.items()})

    def eval_biquad(poly):
        acc = (0, 0, 0, 0)
        for (e1, e2), coeff in poly.items():
            term = (coeff, 0, 0, 0)
            for _ in range(e1):
                term = biquad_mul(term, xi1)
            for _ in range(e2):
                term = biquad_mul(term, xi2)
            acc = tuple(a + b for a, b in zip(acc, term))
        return acc

    # Test additivity, phi(C(y)) = tau * y, and coefficientwise congruence mod ell^s
    ell_test, s_test = 7, 3
    for y1, y2 in [((3, -1, 2, 5), (1, 4, -2, 0)), ((0, 0, 0, 1), (7, 1, 0, -3))]:
        Cy1 = C_map(y1)
        Cy2 = C_map(y2)
        y_sum = tuple(a + b for a, b in zip(y1, y2))
        assert C_map(y_sum) == poly_add(Cy1, Cy2)
        assert eval_biquad(Cy1) == biquad_mul(tau, y1)
        assert eval_biquad(Cy2) == biquad_mul(tau, y2)
        # Perturb y1 by ell^s * y2 -> C(y1 + ell^s*y2) == C(y1) (mod ell^s A)
        y_pert = tuple(a + (ell_test ** s_test) * b for a, b in zip(y1, y2))
        assert poly_mod(C_map(y_pert), ell_test ** s_test) == poly_mod(Cy1, ell_test ** s_test)
        checks += 1

    # Case 2: Edge case h = 1 (F = K = Q(sqrt(2)), t = 1, a = 1, beta_1 = 0 -> xi = (sqrt(2), 0))
    # Relations P_1 = X1^2 - 2, P_2 = X2 -> B(X, Y) = X1 + Y1, tau = 2*sqrt(2)
    tau_q = (Fraction(0), Fraction(2))
    xi1_q = (Fraction(0), Fraction(1))
    xi2_q = (Fraction(0), Fraction(0))
    for y_q in [(5, -3), (1, 7), (0, 1)]:
        # B(X, xi) = X1 + sqrt(2)
        # Tr(y * (X1 + sqrt(2))) = 2*y[0]*X1 + 4*y[1]
        Cy = poly_clean({(1, 0): 2 * y_q[0], (0, 0): 4 * y_q[1]})
        # Evaluate Cy at (xi1_q, xi2_q) directly in Q(sqrt(2))
        ev = (Fraction(0), Fraction(0))
        for (e1, e2), coeff in Cy.items():
            term = (Fraction(coeff), Fraction(0))
            for _ in range(e1):
                term = quad_mul(term, xi1_q, 2)
            for _ in range(e2):
                term = quad_mul(term, xi2_q, 2)
            ev = quad_add(ev, term)
        rhs = quad_mul(tau_q, (Fraction(y_q[0]), Fraction(y_q[1])), 2)
        assert ev == rhs
        checks += 1

    return checks


# ---------------------------------------------------------------------------
# DELIBERATE MUTATED FAILING NEGATIVE CONTROLS (all must fail their invariant!)
# ---------------------------------------------------------------------------

def run_negative_controls():
    controls_triggered = 0

    # NC1: Drop the shared input kernel (replace common P_0 by label-dependent P_{0,i})
    #      Verify codim(intersection_i ker E_i) grows past rank(Delta(P_{0,0})), breaking IR53:331!
    p = 101
    D = 6
    b_pkt = 2
    d_V = 4
    I_V = [[1 if i == j else 0 for j in range(d_V)] for i in range(d_V)]
    I_b = [[1 if i == j else 0 for j in range(b_pkt)] for i in range(b_pkt)]

    def make_sec(params):
        a, b_c, c, d_c = params
        return [[1, 0], [0, 1], [a % p, b_c % p], [c % p, d_c % p]]

    F_minus = fp_block_diag([make_sec((i + 1, 2 * i + 3, 3 * i + 1, i + 5)) for i in range(D)], p)
    F_zero = fp_block_diag([make_sec((5 * i + 2, 7 * i + 1, 11 * i + 3, 13 * i + 4)) for i in range(D)], p)

    # Label-dependent P_{0, i} each swapping a different pair (0, i) -> distinct kernels!
    stacked_rows = []
    indiv_ranks = []
    for i in range(1, D):
        Pi = [[1 if r == c else 0 for c in range(D)] for r in range(D)]
        Pi[0][0] = Pi[i][i] = 0
        Pi[0][i] = Pi[i][0] = 1
        # Wait: make F_zero match F_minus on indices != i, differ only at index i, so each rank is small
        F_zero_i = fp_block_diag(
            [make_sec((k + 1, 2 * k + 3, 3 * k + 1, k + 5)) if k != i else make_sec((99, 97, 95, 93)) for k in range(D)],
            p,
        )
        # Swap columns 0 and i in Pi: Delta(Pi) acts on indices 0 and i
        lhs = fp_mat_mul(fp_kron(Pi, I_V, p), F_minus, p)
        rhs = fp_mat_mul(F_zero_i, fp_kron(Pi, I_b, p), p)
        Delta_Pi = [[(lhs[r][c] - rhs[r][c]) % p for c in range(D * b_pkt)] for r in range(D * d_V)]
        indiv_ranks.append(fp_rank(Delta_Pi, D * b_pkt, p))
        stacked_rows.extend(Delta_Pi)
    codim_broken = fp_rank(stacked_rows, D * b_pkt, p)
    max_indiv = max(indiv_ranks)
    # Without shared P_0, joint codimension strictly exceeds the single-label discrepancy rank!
    assert codim_broken > max_indiv
    controls_triggered += 1

    # NC2a: Quantifier-order violation (growing u after fixing B, C_mask):
    #       Fix B, C_mask for u=1, s=2; then grow u -> log #mu(M_0, L_-) explodes past B!
    s = 2
    M0 = 32 * s
    C_u1 = sum((s + 1 - w) * ((w * M0 + 1) ** 1) * (w + 2) for w in range(1, s + 1))
    B_fixed = 4 * C_u1
    L_minus_fixed = Fraction(B_fixed, 2 * C_u1)  # = 2
    # At u=2 with the SAME L_minus_fixed = 2, actual log cardinality exceeds B_fixed!
    # Lower bound: (2*floor(e^(w*L)) + 1) > e^(w*L) => log #mu > L * sum (s+1-w)*(w*M0+1)^u * w
    log_card_lb_u2 = L_minus_fixed * sum((s + 1 - w) * ((w * M0 + 1) ** 2) * w for w in range(1, s + 1))
    assert log_card_lb_u2 > B_fixed
    controls_triggered += 1

    # NC2b: Dropping W^2 in L^sharp (setting L^sharp = C_{s,B} * (K_1 + W) with K_1 = W):
    #       As W grows, L_{j+1} - L_j stays bounded while required C_s * W grows unboundedly!
    s = 2
    C_sB_fixed = 1000
    C_s_needed = 2  # V_M^2 -> needs L_{j+1} - L_j > 2*W
    W_large = 10000
    # Number of degree-growth steps l >= W_large / (17*s) when m_1 grows to e^{W_large}
    l_lb = W_large // (17 * s)
    L_sharp_bad = Fraction(C_sB_fixed * (2 * W_large))
    inc_bad = L_sharp_bad / (8 * s * (l_lb + 1))
    assert inc_bad < Fraction(C_s_needed * W_large)
    controls_triggered += 1

    # NC3: Using scaled monomial offsets j*X^nu during degree growth (M < M' <= r*M):
    #      Overflow of step-w degree bound w*M!
    s = 2
    n = s + 1
    u = 2
    M_vec = (16, 16)
    Mp_vec = (17, 17)
    F1 = ut_elem(n, u, 0, 1, {(17, 17): 1})
    F1_inv = ut_inv(F1, u)
    ej_bad = ut_elem(n, u, 1, 2, {(17, 17): 1})  # scaled offset of degree M'
    Cj_bad = ut_mul(ut_mul(F1, ej_bad, u), F1_inv, u)
    # Step-2 entry (0, 2) has degree (34, 34) > 2*(16, 16) = (32, 32)!
    assert poly_deg_vec(Cj_bad[0][2], u) == (34, 34)
    assert not ut_step_deg_ok(Cj_bad, u, M_vec)
    controls_triggered += 1

    # NC4: Omitting monomial block splitting in polynomial repair (Z-style factor a'/ell^(w-1)):
    #      Last factor has degree w*m_vec > m_vec, violating first-step degree bound!
    s = 2
    u = 2
    m_vec = (3, 3)
    ell = 5
    # Step-2 entry of u0^{-1} v0 divisible by ell^2 with full degree 2*m_vec = (6, 6)
    entry_w2 = {(6, 6): ell ** 2}
    naive_last_factor = poly_div_exact(entry_w2, ell)  # degree (6, 6)
    assert not poly_deg_le(poly_deg_vec(naive_last_factor, u), m_vec)
    controls_triggered += 1

    # NC5a: Weakening repair congruence from mod ell^s to mod ell^(s-1):
    #       Dividing a step-s entry by ell^(s-1) leaves a remainder NOT divisible by ell!
    s = 3
    ell = 5
    entry_weak = {(0,): ell ** (s - 1)}  # divisible by ell^(s-1) but NOT ell^s
    quot_weak = poly_div_exact(entry_weak, ell ** (s - 1))
    assert quot_weak[(0,)] % ell != 0  # fails ell-divisibility required for Taylor repair to t_0 = 0
    controls_triggered += 1

    # NC5b: Violating simulation prime integrality condition ell > b (take b = 4, ell = 3 <= b - 1):
    #       Nodes are 0..b-1, so pairwise differences divide (b-1)! = 6; at t = 1 + sqrt(2),
    #       Hermite matrix R_t has denominator divisible by ell = 3, breaking O_{F,(ell)}-integrality!
    b_bad, nu_bad, ell_bad = 4, 2, 3
    Phi_inv_bad = frac_mat_inv(hermite_sampling_matrix(b_bad, nu_bad))
    R_bad = hermite_matrix_quad(b_bad, nu_bad, (Fraction(1), Fraction(1)), 2, Phi_inv=Phi_inv_bad)
    has_bad_denom = any(
        (R_bad[r][c][0].denominator % ell_bad == 0) or (R_bad[r][c][1].denominator % ell_bad == 0)
        for r in range(b_bad * nu_bad)
        for c in range(b_bad * nu_bad)
    )
    assert has_bad_denom
    controls_triggered += 1

    # NC6a: Exceeding expansion ratio r = 1 + 1/(8s) (take r' = 2 at s = 3):
    #       Both degree bound (w-1)*r' <= w and displacement decay 1 - (s-1)*(r'-1) > 0 FAIL!
    s_bad = 3
    r_bad = Fraction(2)
    assert not (Fraction(s_bad - 1) * r_bad <= Fraction(s_bad))  # 4 > 3
    assert Fraction(1) - Fraction(s_bad - 1) * (r_bad - 1) < 0   # -1 < 0
    controls_triggered += 1

    # NC6b: Allowing m_1 = 0 in IR54 §1 with large h_square(alpha_1):
    #       B_K = 0*h_square(alpha_1) = 0, while m_ell = max(M_0, u*D_1) = M_0 forces
    #       m_1 * h_square(alpha_1) = 32s * h_square(alpha_1) -> arbitrarily larger than B_K + L!
    s_z, h_alpha = 2, 10 ** 9
    M0_z = 32 * s_z
    b1_bad = 0
    B_K_bad = b1_bad * h_alpha
    m1_clamped = max(M0_z, 2 * (2 * b1_bad + 1))
    K1_term_bad = m1_clamped * h_alpha
    assert B_K_bad == 0 and K1_term_bad == M0_z * h_alpha
    controls_triggered += 1

    return controls_triggered, [
        "NC1_drop_shared_kernel",
        "NC2a_grow_u_past_B",
        "NC2b_drop_W2_in_Lsharp",
        "NC3_scaled_offset_deg_growth",
        "NC4_omit_repair_monomial_split",
        "NC5a_weaken_repair_mod_ells1",
        "NC5b_bad_sim_prime_ell_le_b",
        "NC6a_exceed_ratio_r",
        "NC6b_allow_m1_eq_0",
    ]


def main():
    c1 = suite_1_polynomial_word()
    c2 = suite_2_uniform_expansion()
    c3 = suite_3_scales_and_quantifiers()
    c4 = suite_4_repair_and_taylor()
    c5 = suite_5_shared_kernel_and_witt()
    c6 = suite_6_field_presentation_and_sec1()
    nc, nc_names = run_negative_controls()
    assert nc == len(nc_names)
    total_pos = c1 + c2 + c3 + c4 + c5 + c6
    print(f"suite_1_word={c1}")
    print(f"suite_2_expansion={c2}")
    print(f"suite_3_scales_quantifiers={c3}")
    print(f"suite_4_repair_taylor={c4}")
    print(f"suite_5_shared_kernel_witt={c5}")
    print(f"suite_6_field_presentation={c6}")
    print(f"positive_checks_total={total_pos}")
    print(f"negative_controls_triggered={nc}")
    print("negative_controls=" + ",".join(nc_names))
    print("VERDICT=passed")


if __name__ == "__main__":
    main()
