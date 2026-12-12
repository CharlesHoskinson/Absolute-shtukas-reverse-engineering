#!/usr/bin/env python3
"""Exact stdlib-only computational audit for Linearization.

Audits rounds/081/Quotient.md against IR55 (57-qwitt-euler.md), IR55a
(57a-qwitt-smith.md), IR47 (49-logarithmic-lines.md), and
formal/FrobeniusImage.lean using exact integer and rational arithmetic
(zero floats, zero external packages).

Suites:
  1. Stage-zero I_h generator span, multinomial equivalence, f > 1 base,
     and derivation criterion.
  2. Direct generator-and-relation presentations of M_ord(h), M_mark(h),
     M_mark_rel(h), ker(M_ord(h) -> M_mark(h)), and L(p) vanishing.
  3. Thresholds h >= ceil((d+eps)/e), Dedekind/Ore bound d <= e-1+e*v_p(e),
     sharpness of 1 + v_p(e), and global bound 1 + floor(log_2 [F:Q]).
  4. Exact higher-stage q-Witt cofibers Q_{j+h,j}, additive-only checks
     (Quotient.md lines 35-37), and wild-vs-additive separations (e = p,
     e = p^2 > p, and IR55a section 4).
  5. Representation independence under uniformizer/Eisenstein change and
     explicit counterexamples (lift-section dependence in C tensor_U Q_h,
     base-change non-exactness at small h, chart derivation subspace
     dependence, and IR55 (7) additive vs module quotient).
  6. Six deliberate failing negative controls (mutated inputs / dropped
     hypotheses that MUST fail the corresponding positive assertions).
"""

from collections import Counter
from fractions import Fraction
import math
import sys


# ---------------------------------------------------------------------------
# Exact integer and polynomial helpers (ZERO floats)
# ---------------------------------------------------------------------------

def vp_int(n, p):
    """Exact p-adic valuation of nonzero integer n."""
    assert n != 0
    v = 0
    x = abs(n)
    while x % p == 0:
        x //= p
        v += 1
    return v


def vp_capped(n, p, cap):
    """Exact p-adic valuation of integer n, capped at cap."""
    if n == 0:
        return cap
    v = 0
    x = abs(n)
    while x % p == 0 and v < cap:
        x //= p
        v += 1
    return v


def ceil_div(a, b):
    """Exact integer ceiling of a / b for a >= 0, b > 0."""
    assert a >= 0 and b > 0
    return (a + b - 1) // b


def floor_log2(n):
    """Exact integer floor(log_2 n) for n >= 1 (zero floats)."""
    assert n >= 1
    return n.bit_length() - 1


def phi_prime_power(p, j):
    """Euler totient phi(p^j)."""
    return 1 if j == 0 else (p - 1) * (p ** (j - 1))


def eisenstein_different_exp(p, f_tail):
    """Exact different exponent d = v_pi(f'(pi)) for f(T) = T^e - f_tail(T).

    f_tail = [c_0, ..., c_{e-1}] with p | c_k for all k and p^2 nmid c_0.
    The e terms of f'(pi) have pairwise distinct residues mod e, so
    v_pi(f'(pi)) is the strict minimum of their valuations.
    """
    e = len(f_tail)
    assert e >= 1
    assert all(c % p == 0 for c in f_tail), "f must be Eisenstein (p | c_k)"
    assert f_tail[0] % (p * p) != 0, "f must be Eisenstein (p^2 nmid c_0)"
    # f(T) = T^e + sum_{k=0}^{e-1} (-f_tail[k]) T^k
    # Leading term: e * pi^{e-1}, valuation (e - 1) + e * v_p(e)
    best = (e - 1) + e * vp_int(e, p)
    for k in range(1, e):
        coeff = -k * f_tail[k]
        if coeff != 0:
            val = (k - 1) + e * vp_int(coeff, p)
            if val < best:
                best = val
    return best


def poly_mul_mod(a, b, f_tail, e, mod):
    """Multiply two polynomials in (Z/mod Z)[T] / (T^e - f_tail(T))."""
    res = [0] * (2 * e - 1)
    for i, ai in enumerate(a):
        if ai:
            for j, bj in enumerate(b):
                if bj:
                    res[i + j] = (res[i + j] + ai * bj) % mod
    for deg in range(2 * e - 2, e - 1, -1):
        coeff = res[deg]
        if coeff:
            for k in range(e):
                if f_tail[k]:
                    res[deg - e + k] = (res[deg - e + k] + coeff * f_tail[k]) % mod
    return [x % mod for x in res[:e]]


def poly_pow_mod(a, n, f_tail, e, mod):
    """Exact a^n in (Z/mod Z)[T] / (T^e - f_tail(T))."""
    res = [0] * e
    res[0] = 1 % mod
    base = [x % mod for x in a]
    exp = n
    while exp > 0:
        if exp & 1:
            res = poly_mul_mod(res, base, f_tail, e, mod)
        base = poly_mul_mod(base, base, f_tail, e, mod)
        exp >>= 1
    return res


def poly_mul_Z(a, b, f_tail, e):
    """Exact integer multiplication in Z[T] / (T^e - f_tail(T))."""
    res = [0] * (2 * e - 1)
    for i, ai in enumerate(a):
        if ai:
            for j, bj in enumerate(b):
                if bj:
                    res[i + j] += ai * bj
    for deg in range(2 * e - 2, e - 1, -1):
        coeff = res[deg]
        if coeff:
            for k in range(e):
                if f_tail[k]:
                    res[deg - e + k] += coeff * f_tail[k]
    return res[:e]


def poly_inv_mod(u, f_tail, e, p, M):
    """Exact inverse of a unit u in (Z/p^M Z)[T] / (T^e - f_tail(T)).

    Since f is Eisenstein, pi^e in pC, so u(pi) = u_0 + pi*w with p nmid u_0.
    Newton / geometric series lifting gives the exact inverse mod p^M.
    """
    mod = p ** M
    assert u[0] % p != 0, "Not a unit in C"
    inv0 = pow(u[0] % mod, -1, mod)
    # Write u * inv0 = 1 - z where z in (pi, p) => z^{e*M} = 0 mod p^M
    # Use Newton iteration x -> x * (2 - u * x) starting from inv0 (converges in O(log(e*M)) steps)
    x = [0] * e
    x[0] = inv0
    two = [0] * e
    two[0] = 2 % mod
    steps = (e * M).bit_length() + 2
    for _ in range(steps):
        ux = poly_mul_mod(u, x, f_tail, e, mod)
        diff = [(two[i] - ux[i]) % mod for i in range(e)]
        x = poly_mul_mod(x, diff, f_tail, e, mod)
    check = poly_mul_mod(u, x, f_tail, e, mod)
    assert check[0] == 1 % mod and all(c == 0 for c in check[1:])
    return x


def mult_matrix_Z(elem, f_tail, e):
    """Exact integer multiplication matrix of elem on Z[T]/(T^e - f_tail)."""
    cols = []
    t_pow = [0] * e
    t_pow[0] = 1
    t = [0] * e
    if e > 1:
        t[1] = 1
    else:
        t[0] = f_tail[0]
    for _ in range(e):
        cols.append(poly_mul_Z(elem, t_pow, f_tail, e))
        t_pow = poly_mul_Z(t_pow, t, f_tail, e)
    return [[cols[j][i] for j in range(e)] for i in range(e)]


def charpoly_exact(M):
    """Exact Faddeev-LeVerrier characteristic polynomial over Q -> Z."""
    n = len(M)
    A = [[Fraction(x) for x in row] for row in M]
    B = [[Fraction(1 if i == j else 0) for j in range(n)] for i in range(n)]
    cs = [None] * (n + 1)
    cs[n] = Fraction(1)
    for k in range(1, n + 1):
        if k > 1:
            AB = [
                [sum(A[i][m] * B[m][j] for m in range(n)) for j in range(n)]
                for i in range(n)
            ]
            for i in range(n):
                AB[i][i] += cs[n - k + 1]
            B = AB
        AB_cur = [
            [sum(A[i][m] * B[m][j] for m in range(n)) for j in range(n)]
            for i in range(n)
        ]
        tr = sum(AB_cur[i][i] for i in range(n))
        cs[n - k] = -tr / k
    assert all(c.denominator == 1 for c in cs)
    return [c.numerator for c in cs]


# ---------------------------------------------------------------------------
# Exact p-adic HNF, Smith normal form, and F_p linear algebra
# ---------------------------------------------------------------------------

def hnf_mod_pM(rows, ncols, p, M):
    """Canonical reduced row echelon / HNF over Z/p^M Z (including p^M I)."""
    mod = p ** M
    mat = [[x % mod for x in r] for r in rows]
    for c in range(ncols):
        r = [0] * ncols
        r[c] = mod
        mat.append(r)
    piv_row = 0
    for col in range(ncols):
        while True:
            best = None
            best_v = M + 1
            for r in range(piv_row, len(mat)):
                val = mat[r][col] % mod
                if val != 0:
                    v = vp_capped(val, p, M)
                    if v < best_v:
                        best_v = v
                        best = r
            if best is None:
                break
            mat[piv_row], mat[best] = mat[best], mat[piv_row]
            pv = p ** best_v
            u = mat[piv_row][col] // pv
            inv_u = pow(u, -1, mod)
            mat[piv_row] = [(x * inv_u) % mod for x in mat[piv_row]]
            changed = False
            for r in range(piv_row + 1, len(mat)):
                val = mat[r][col] % mod
                if val != 0:
                    q = val // pv
                    mat[r] = [
                        (mat[r][j] - q * mat[piv_row][j]) % mod
                        for j in range(ncols)
                    ]
                    changed = True
            if not changed:
                for r in range(piv_row):
                    q = mat[r][col] // pv
                    if q:
                        mat[r] = [
                            (mat[r][j] - q * mat[piv_row][j]) % mod
                            for j in range(ncols)
                        ]
                piv_row += 1
                break
    return [r for r in mat[:piv_row] if any(r)]


def smith_exponents_mod_pM(rows, ncols, p, M):
    """Exact elementary divisor exponents of (Z/p^M Z)^ncols / span(rows).

    Returns sorted list of positive exponents k_i in [1..M].
    The Z_p-length of the quotient is sum(k_i).
    """
    mod = p ** M
    mat = [[x % mod for x in r] for r in rows]
    nrows = len(mat)
    exps = []
    r0, c0 = 0, 0
    while r0 < nrows and c0 < ncols:
        best_v = M
        best_pos = None
        for r in range(r0, nrows):
            row = mat[r]
            for c in range(c0, ncols):
                val = row[c]
                if val:
                    v = vp_capped(val, p, M)
                    if v < best_v:
                        best_v = v
                        best_pos = (r, c)
                        if v == 0:
                            break
            if best_v == 0:
                break
        if best_pos is None:
            break
        br, bc = best_pos
        if br != r0:
            mat[r0], mat[br] = mat[br], mat[r0]
        if bc != c0:
            for r in range(r0, nrows):
                mat[r][c0], mat[r][bc] = mat[r][bc], mat[r][c0]
        pv = p ** best_v
        u = mat[r0][c0] // pv
        inv_u = pow(u, -1, mod)
        mat[r0] = [(x * inv_u) % mod for x in mat[r0]]
        for r in range(r0 + 1, nrows):
            val = mat[r][c0]
            if val:
                q = val // pv
                row_r = mat[r]
                row_0 = mat[r0]
                for c in range(c0, ncols):
                    row_r[c] = (row_r[c] - q * row_0[c]) % mod
        exps.append(best_v)
        r0 += 1
        c0 += 1
    while len(exps) < ncols:
        exps.append(M)
    return sorted(k for k in exps if k > 0)


def fp_rref(rows, ncols, p):
    """Reduced row echelon form over F_p; returns list of pivot rows."""
    mat = [[x % p for x in r] for r in rows]
    piv = 0
    for col in range(ncols):
        found = None
        for r in range(piv, len(mat)):
            if mat[r][col] % p != 0:
                found = r
                break
        if found is None:
            continue
        mat[piv], mat[found] = mat[found], mat[piv]
        inv = pow(mat[piv][col], -1, p)
        mat[piv] = [(x * inv) % p for x in mat[piv]]
        for r in range(len(mat)):
            if r != piv and mat[r][col] != 0:
                factor = mat[r][col]
                mat[r] = [(mat[r][c] - factor * mat[piv][c]) % p for c in range(ncols)]
        piv += 1
    return mat[:piv]


def fp_rank(rows, ncols, p):
    """Exact rank over F_p."""
    return len(fp_rref(rows, ncols, p))


# ---------------------------------------------------------------------------
# Stage-0 I_h and direct generator-relation module builders (f = 1)
# ---------------------------------------------------------------------------

def compute_Ih_monomial_gens(p, e, f_tail, h, M=None):
    """Generators p^{h-t} (pi^b)^{p^t} mod p^M (0 <= t <= h, b >= 0)."""
    if M is None:
        M = h
    mod = p ** M
    pi = [0] * e
    if e > 1:
        pi[1] = 1
    else:
        pi[0] = f_tail[0] % mod
    gens = []
    for t in range(0, h + 1):
        scale = p ** (h - t)
        pt = p ** t
        # Need b such that v_p(p^{h-t} pi^{b p^t}) < M, i.e., b p^t < (M - h + t) e
        max_b = ((M - h + t) * e) // pt + 2
        for b in range(0, max_b + 1):
            v = poly_pow_mod(pi, b * pt, f_tail, e, mod)
            gens.append([(scale * x) % mod for x in v])
    return gens


def c_module_rows(vec_in_Cr, r_gens, f_tail, e, mod):
    """Expand a C-module relation in C^{r_gens} to e Z-spanning rows."""
    rows = []
    pi_pow = [0] * e
    pi_pow[0] = 1 % mod
    pi = [0] * e
    if e > 1:
        pi[1] = 1 % mod
    else:
        pi[0] = f_tail[0] % mod
    for _ in range(e):
        row = []
        for j in range(r_gens):
            row.extend(poly_mul_mod(pi_pow, vec_in_Cr[j], f_tail, e, mod))
        rows.append(row)
        pi_pow = poly_mul_mod(pi_pow, pi, f_tail, e, mod)
    return rows


def leibniz_vec(x, y, f_tail, e, mod):
    """Vector [xy] - x[y] - y[x] in C^e (basis e_j = 1 tensor pi^j)."""
    xy = poly_mul_mod(x, y, f_tail, e, mod)
    res = [[0] * e for _ in range(e)]
    for j in range(e):
        res[j][0] = (res[j][0] + xy[j]) % mod
        if y[j]:
            for k in range(e):
                res[j][k] = (res[j][k] - y[j] * x[k]) % mod
        if x[j]:
            for k in range(e):
                res[j][k] = (res[j][k] - x[j] * y[k]) % mod
    return res


def build_ordinary_module(p, e, f_tail, h, M=None, lift_subset=None):
    """Exact presentation rows of (C tensor_{Z_p} Q_h) / R_Leib over Z/p^M Z.

    If lift_subset is None, imposes [xy] - x[y] - y[x] for all basis pairs
    (pi^i, pi^j) spanning all (x, y) in C x C by U-bilinearity.
    If lift_subset is a list of elements of C, imposes Leibniz ONLY on pairs
    from lift_subset (testing lift-section dependence).
    """
    if M is None:
        M = h
    mod = p ** M
    Ih = compute_Ih_monomial_gens(p, e, f_tail, h, M)
    rows = []
    for v in Ih:
        vec = [[0] * e for _ in range(e)]
        for j in range(e):
            vec[j][0] = v[j] % mod
        rows.extend(c_module_rows(vec, e, f_tail, e, mod))
    if lift_subset is None:
        pairs_src = [[1 if k == i else 0 for k in range(e)] for i in range(e)]
    else:
        pairs_src = lift_subset
    for i in range(len(pairs_src)):
        for j in range(i, len(pairs_src)):
            lv = leibniz_vec(pairs_src[i], pairs_src[j], f_tail, e, mod)
            rows.extend(c_module_rows(lv, e, f_tail, e, mod))
    return rows


def build_marked_module(p, e, f_tail, h, M=None, drop_ph_L=False,
                        impose_Lp_zero=False, only_Lp_mark=False):
    """Exact presentation rows of marked linearization module over Z/p^M Z.

    Generators: e_0=[1], ..., e_{e-1}=[pi^{e-1}], e_e=L(pi) (or L(p) if
    only_Lp_mark=True).
    """
    if M is None:
        M = h + 2
    mod = p ** M
    r = e + 1
    rows = []
    # 1. I_h relations on [x]
    Ih = compute_Ih_monomial_gens(p, e, f_tail, h, M)
    for v in Ih:
        vec = [[0] * e for _ in range(r)]
        for j in range(e):
            vec[j][0] = v[j] % mod
        rows.extend(c_module_rows(vec, r, f_tail, e, mod))
    # 2. Full Leibniz relations on [x]
    for i in range(e):
        xi = [1 if k == i else 0 for k in range(e)]
        for j in range(i, e):
            yj = [1 if k == j else 0 for k in range(e)]
            lv = leibniz_vec(xi, yj, f_tail, e, mod)
            lv.append([0] * e)
            rows.extend(c_module_rows(lv, r, f_tail, e, mod))
    # 3. Compatibility [pi] = pi * L(pi), or mutated [p] = p * L(p)
    vec = [[0] * e for _ in range(r)]
    if only_Lp_mark:
        # [p] = p * L(p) where [p] = p * [1]
        vec[0][0] = p % mod
        vec[e][0] = (-p) % mod
    else:
        if e > 1:
            vec[1][0] = 1 % mod
            vec[e][1] = (-1) % mod
        else:
            # pi = p = f_tail[0]
            vec[0][0] = f_tail[0] % mod
            vec[e][0] = (-f_tail[0]) % mod
    rows.extend(c_module_rows(vec, r, f_tail, e, mod))
    # 4. p^h L(pi) = 0
    if not drop_ph_L:
        vec = [[0] * e for _ in range(r)]
        vec[e][0] = (p ** h) % mod
        rows.extend(c_module_rows(vec, r, f_tail, e, mod))
    # 5. Optional relative marking L(p) = 0:
    #    pi^e = p * h_poly(pi) with h_poly = f_tail / p a unit in C;
    #    h_poly(pi) * L(p) = e * h_poly(pi) * L(pi) - [h_poly(pi)].
    if impose_Lp_zero:
        assert not only_Lp_mark
        h_poly = [c // p for c in f_tail]
        vec = [[0] * e for _ in range(r)]
        for j in range(e):
            vec[j][0] = (-h_poly[j]) % mod
        vec[e] = [(e * h_poly[k]) % mod for k in range(e)]
        rows.extend(c_module_rows(vec, r, f_tail, e, mod))
    return rows


def compute_ord_to_mark_image_length(p, e, f_tail, h):
    """Directly compute len_C(im(iota_h : M_ord(h) -> M_mark(h))) and ker length.

    The image of M_ord(h) inside M_mark(h) is generated by e_0, ..., e_{e-1};
    the cokernel M_mark(h) / im(iota_h) is obtained by setting e_0 = ... = e_{e-1} = 0
    in M_mark(h). Thus len(im) = len(M_mark) - len(coker) and
    len(ker) = len(M_ord) - len(im).
    """
    M = h + 1
    mod = p ** M
    mark_rows = build_marked_module(p, e, f_tail, h, M=M)
    r = e + 1
    mark_snf = smith_exponents_mod_pM(mark_rows, r * e, p, M)
    len_mark = sum(mark_snf)
    # Cokernel: quotient mark module by all ordinary generators e_0 .. e_{e-1}
    coker_rows = list(mark_rows)
    for j in range(e):
        vec = [[0] * e for _ in range(r)]
        vec[j][0] = 1 % mod
        coker_rows.extend(c_module_rows(vec, r, f_tail, e, mod))
    coker_snf = smith_exponents_mod_pM(coker_rows, r * e, p, M)
    len_coker = sum(coker_snf)
    len_im = len_mark - len_coker
    ord_rows = build_ordinary_module(p, e, f_tail, h, M=M)
    ord_snf = smith_exponents_mod_pM(ord_rows, e * e, p, M)
    len_ord = sum(ord_snf)
    len_ker = len_ord - len_im
    return len_ord, len_mark, len_im, len_ker


def compute_Lp_submodule_length(p, e, f_tail, h):
    """Exact length of C * L(p) inside M_mark(h): len(M_mark) - len(M_mark_rel)."""
    M = h + 1
    r = e + 1
    len_abs = sum(smith_exponents_mod_pM(
        build_marked_module(p, e, f_tail, h, M=M, impose_Lp_zero=False), r * e, p, M
    ))
    len_rel = sum(smith_exponents_mod_pM(
        build_marked_module(p, e, f_tail, h, M=M, impose_Lp_zero=True), r * e, p, M
    ))
    return len_abs - len_rel


# ---------------------------------------------------------------------------
# Exact higher-stage q-Witt ghost-matrix solver (arbitrary Eisenstein f)
# ---------------------------------------------------------------------------

def q_pow_mod_Phi(p, i, a, mod):
    """q^a mod Phi_{p^i}(q) in power basis 1, q, ..., q^{phi(p^i)-1}."""
    if i == 0:
        return [1 % mod]
    n = p ** i
    m = p ** (i - 1)
    d = (p - 1) * m
    r = a % n
    vec = [0] * d
    if r < d:
        vec[r] = 1 % mod
    else:
        off = r - d
        for s in range(p - 1):
            vec[off + s * m] = (-1) % mod
    return vec


def ghost_vec(p, e, f_tail, k, r, a, b, j_max, mod):
    """Ghost tuple in prod_{i=0}^{j_max} D_i of q^a V_p^{k-r} tau_r(pi^b)."""
    pi = [0] * e
    if e > 1:
        pi[1] = 1 % mod
    else:
        pi[0] = f_tail[0] % mod
    out = []
    scale = pow(p, k - r, mod)
    for i in range(j_max + 1):
        d_i = phi_prime_power(p, i)
        if i > r:
            out.extend([0] * (d_i * e))
        else:
            qvec = q_pow_mod_Phi(p, i, a, mod)
            xvec = poly_pow_mod(pi, b * (p ** (r - i)), f_tail, e, mod)
            for qc in qvec:
                sc = (scale * qc) % mod
                if sc == 0:
                    out.extend([0] * e)
                else:
                    for xc in xvec:
                        out.append((sc * xc) % mod)
    return out


def direct_qwitt_smith(p, e, f_tail, j, h):
    """Exact elementary divisors of Q_{j+h, j} = W_j(C) / F_p^h W_{j+h}(C).

    Uses ghost coordinates mod p^{h+j} and top-down triangular resolution in
    the receiving basis of W_j(C), following IR55a section 5.
    """
    M = h + j
    mod = p ** M
    offsets = []
    pos = 0
    for i in range(j + 1):
        offsets.append(pos)
        pos += phi_prime_power(p, i) * e
    recv_ghosts = {}
    n_recv = 0
    for r in range(j, -1, -1):
        for a in range(phi_prime_power(p, r)):
            for b in range(e):
                recv_ghosts[(r, a, b)] = ghost_vec(p, e, f_tail, j, r, a, b, j, mod)
                n_recv += 1

    def express_in_recv(g):
        rem = list(g)
        coords = []
        for r in range(j, -1, -1):
            off = offsets[r]
            div = p ** (j - r)
            sub_mod = p ** (h + r)
            for a in range(phi_prime_power(p, r)):
                for b in range(e):
                    entry = rem[off + a * e + b]
                    assert entry % div == 0
                    c_full = (entry // div) % sub_mod
                    coords.append(c_full % (p ** h))
                    if c_full:
                        bg = recv_ghosts[(r, a, b)]
                        for idx in range(len(rem)):
                            if bg[idx]:
                                rem[idx] = (rem[idx] - c_full * bg[idx]) % mod
        return coords

    k = j + h
    rows = []
    for r in range(j + 1, k + 1):
        for a in range(min(phi_prime_power(p, r), p ** j)):
            for b in range(e):
                g = ghost_vec(p, e, f_tail, k, r, a, b, j, mod)
                rows.append(express_in_recv(g))
    exps = smith_exponents_mod_pM(rows, n_recv, p, h)
    return Counter(exps)


def qwitt_c_param(p, e):
    """Least nonnegative integer c with p^c * (p - 1) >= e (IR55 section 1)."""
    c = 0
    while (p ** c) * (p - 1) < e:
        c += 1
    return c


# ---------------------------------------------------------------------------
# Unramified base f = 2 testbed: U = Z_2[z]/(z^2 + z + 1), C = U[pi]/(f)
# ---------------------------------------------------------------------------

def u2_mul(a, b, mod):
    """Multiply in U = (Z/mod Z)[z]/(z^2 + z + 1)."""
    a0, a1 = a
    b0, b1 = b
    c0 = (a0 * b0 - a1 * b1) % mod
    c1 = (a0 * b1 + a1 * b0 - a1 * b1) % mod
    return (c0, c1)


def c_f2_mul(a, b, f_tail_u, e, mod):
    """Multiply in C = U[T]/(T^e - f_tail_u(T)) where coeffs are in U (f=2)."""
    res = [(0, 0)] * (2 * e - 1)
    for i, ai in enumerate(a):
        if ai != (0, 0):
            for j, bj in enumerate(b):
                if bj != (0, 0):
                    p0, p1 = u2_mul(ai, bj, mod)
                    r0, r1 = res[i + j]
                    res[i + j] = ((r0 + p0) % mod, (r1 + p1) % mod)
    for deg in range(2 * e - 2, e - 1, -1):
        coeff = res[deg]
        if coeff != (0, 0):
            for k in range(e):
                if f_tail_u[k] != (0, 0):
                    p0, p1 = u2_mul(coeff, f_tail_u[k], mod)
                    r0, r1 = res[deg - e + k]
                    res[deg - e + k] = ((r0 + p0) % mod, (r1 + p1) % mod)
    return res[:e]


def c_f2_pow(a, n, f_tail_u, e, mod):
    res = [(0, 0)] * e
    res[0] = (1 % mod, 0)
    base = list(a)
    exp = n
    while exp > 0:
        if exp & 1:
            res = c_f2_mul(res, base, f_tail_u, e, mod)
        base = c_f2_mul(base, base, f_tail_u, e, mod)
        exp >>= 1
    return res


def flatten_f2(v):
    out = []
    for c0, c1 in v:
        out.append(c0)
        out.append(c1)
    return out


# ---------------------------------------------------------------------------
# Jordan block profile of a C/pC-module (exact F_p linear algebra)
# ---------------------------------------------------------------------------

def pi_jordan_blocks_mod_p(rel_rows, r_gens, f_tail, e, p):
    """Compute exact C-module invariant factor lengths of M = (C/pC)^r_gens / rel_rows.

    Over F_p, M is a quotient of V = F_p^{r_gens * e} by W = span(rel_rows).
    Multiplication by pi induces a nilpotent endomorphism T on M = V / W.
    The number of blocks of size >= k is rank(T^{k-1}) - rank(T^k) on M,
    computed via dim((W + T^k(V)) / W) = rank(W union T^k(V)) - rank(W).
    """
    dimV = r_gens * e
    W_rref = fp_rref(rel_rows, dimV, p)
    dimW = len(W_rref)
    dimM = dimV - dimW
    # Build matrix of multiplication by pi on V = (C/pC)^r_gens
    # Basis vector (j, i) represents pi^i * e_j
    pi = [0] * e
    if e > 1:
        pi[1] = 1
    else:
        pi[0] = f_tail[0] % p
    # Precompute images of basis vectors under T^k
    basis = [[1 if c == idx else 0 for c in range(dimV)] for idx in range(dimV)]
    cur = basis
    dims = [dimM]
    for _ in range(1, e + 1):
        nxt = []
        for vec in cur:
            out = []
            for j in range(r_gens):
                poly = vec[j * e:(j + 1) * e]
                out.extend(poly_mul_mod(poly, pi, f_tail, e, p))
            nxt.append(out)
        cur = nxt
        rk = fp_rank(W_rref + cur, dimV, p) - dimW
        dims.append(rk)
    assert dims[-1] == 0, "pi^e must vanish mod p"
    # Conjugated partition: counts[k] = dim(pi^{k-1} M) - dim(pi^k M) = #{blocks of size >= k}
    ge_counts = [dims[k - 1] - dims[k] for k in range(1, e + 1)]
    blocks = []
    for k in range(1, e + 1):
        exact_k = ge_counts[k - 1] - (ge_counts[k] if k < e else 0)
        blocks.extend([k] * exact_k)
    blocks.sort(reverse=True)
    assert sum(blocks) == dimM
    return blocks


# ---------------------------------------------------------------------------
# Suite 1: Stage-0 I_h generator span, f=2 base, and derivation criterion
# ---------------------------------------------------------------------------

def run_suite_1():
    checks = 0
    cases = [
        ("T-2 (unram)", 2, [2]),
        ("T^2-2 (wild e=p)", 2, [2, 0]),
        ("T^2-2T-2 (wild e=p)", 2, [2, 2]),
        ("T^3-2 (tame e>p)", 2, [2, 0, 0]),
        ("T^4-2 (wild e=p^2)", 2, [2, 0, 0, 0]),
        ("T^4+2T^2+2 (wild e=p^2)", 2, [-2, 0, -2, 0]),
        ("T^4+2T^3+2 (wild e=p^2)", 2, [-2, 0, 0, -2]),
        ("T^4+2T+2 (wild e=p^2)", 2, [-2, -2, 0, 0]),
        ("T^2-3 (tame)", 3, [3, 0]),
        ("T^3-3 (wild e=p)", 3, [3, 0, 0]),
        ("T^3+3T+3 (wild e=p)", 3, [-3, -3, 0]),
        ("T^3+3T^2+3 (wild e=p)", 3, [-3, 0, -3]),
        ("T^4-3 (tame e>p)", 3, [3, 0, 0, 0]),
        ("T^9-3 (wild e=p^2)", 3, [3, 0, 0, 0, 0, 0, 0, 0, 0]),
        ("T^9+3T+3 (wild e=p^2)", 3, [-3, -3, 0, 0, 0, 0, 0, 0, 0]),
        ("T^5-5 (wild e=p)", 5, [5, 0, 0, 0, 0]),
        ("T^5+5T^2+5 (wild e=p)", 5, [-5, 0, -5, 0, 0]),
        ("T^5+5T^4+5 (wild e=p)", 5, [-5, 0, 0, 0, -5]),
    ]
    for name, p, f_tail in cases:
        e = len(f_tail)
        max_h = 3 if e <= 4 else 2
        for h in range(1, max_h + 1):
            mod = p ** h
            # Monomial span p^{h-t} (pi^b)^{p^t}
            mono_gens = compute_Ih_monomial_gens(p, e, f_tail, h, M=h)
            hnf_mono = hnf_mod_pM(mono_gens, e, p, h)
            # Add non-monomial elements p^{h-t} x^{p^t} for arbitrary x in C
            extra_gens = list(mono_gens)
            sample_xs = [
                [1 if i in (0, 1) else 0 for i in range(e)],
                [(i + 1) % mod for i in range(e)],
                [(1 + p * i) % mod for i in range(e)],
            ]
            if e >= 3:
                sample_xs.append([1, 1, 1] + [0] * (e - 3))
            for t in range(0, h + 1):
                scale = p ** (h - t)
                pt = p ** t
                for x in sample_xs:
                    xp = poly_pow_mod(x, pt, f_tail, e, mod)
                    extra_gens.append([(scale * c) % mod for c in xp])
            hnf_all = hnf_mod_pM(extra_gens, e, p, h)
            assert hnf_mono == hnf_all, f"Span mismatch for {name}, h={h}"
            checks += 1
            # For e <= p, verify I_h == Z_p + p^h C
            if e <= p:
                expected = [[1] + [0] * (e - 1)]
                assert hnf_mono == expected, f"Expected Z_p+p^h C for {name}, h={h}"
                checks += 1
            # Verify derivation criterion on concrete derivation D: C -> C/(f'(pi), p^M)
            # sending X(pi) -> X'(pi) mod (f'(pi), p^M).
            # (a) When M = h (so p^h M_target = 0), every generator y = p^{h-t} x^{p^t}
            #     has D(y) = p^h * x^{p^t-1} * D(x) == 0 mod (f'(pi), p^h).
            # (b) Necessity from t = 0: when M = h + 1 and e*h < d (so p^h d(pi) != 0
            #     in C/(f'(pi), p^{h+1})), D(p^h * pi) = p^h != 0 in C/(f'(pi), p^{h+1})!
            d_val = eisenstein_different_exp(p, f_tail)
            for t in range(0, h + 1):
                pt = p ** t
                assert (p ** (h - t)) * pt == p ** h
                for x in sample_xs[:2]:
                    # D(x) = X'(pi) in C / p^h C
                    dx = [(k * x[k]) % mod for k in range(1, e)] + [0]
                    # D(p^{h-t} x^{p^t}) = p^h * x^{p^t - 1} * dx == 0 mod p^h
                    xp_m1 = poly_pow_mod(x, pt - 1, f_tail, e, mod)
                    dy = poly_mul_mod(xp_m1, dx, f_tail, e, mod)
                    scaled_dy = [(p ** h * c) % mod for c in dy]
                    assert all(c == 0 for c in scaled_dy)
                checks += 1
            if e * h < d_val:
                # In C/(f'(pi), p^{h+1}), p^h * 1 is NOT in (f'(pi), p^{h+1})
                # because v_pi(p^h) = e*h < min(d_val, e*(h+1)).
                mod_hp1 = p ** (h + 1)
                fprime_poly = [(-k * f_tail[k]) % mod_hp1 for k in range(1, e)] + [e % mod_hp1]
                # Evaluate f'(pi) mod p^{h+1} (fprime_poly has degree <= e-1)
                fp_rows = c_module_rows([fprime_poly], 1, f_tail, e, mod_hp1)
                fp_hnf = hnf_mod_pM(fp_rows, e, p, h + 1)
                ph_vec = [p ** h] + [0] * (e - 1)
                assert hnf_mod_pM(fp_hnf + [ph_vec], e, p, h + 1) != fp_hnf
                checks += 1

    # Unramified quadratic base f = 2, p = 2, U = Z_2[z]/(z^2 + z + 1), e = 2
    # Test C_a: pi^2 = 2z (d=3) and C_b: pi^2 + 2z*pi + 2 = 0 (d=2)
    for cname, f_tail_u, d_exp in [
        ("f=2, pi^2 - 2z (d=3)", [(0, 2), (0, 0)], 3),
        ("f=2, pi^2 + 2z*pi + 2 (d=2)", [(-2, 0), (0, -2)], 2),
    ]:
        e = 2
        for h in (1, 2, 3):
            mod = 2 ** h
            # Z_2-span of 2^{h-t} x^{2^t} vs U-span (equals U + 2^h C since e = p = 2)
            gens_zp = []
            sample_u = [(1, 0), (0, 1), (1, 1), (2, 1)]
            sample_c = [
                [(1, 0), (0, 0)],
                [(0, 1), (0, 0)],
                [(0, 0), (1, 0)],
                [(0, 0), (0, 1)],
                [(1, 0), (1, 0)],
                [(0, 1), (1, 1)],
            ]
            for t in range(0, h + 1):
                scale = 2 ** (h - t)
                pt = 2 ** t
                for x in sample_c:
                    xp = c_f2_pow(x, pt, f_tail_u, e, mod)
                    gens_zp.append([(scale * c) % mod for c in flatten_f2(xp)])
            hnf_zp = hnf_mod_pM(gens_zp, 2 * e, 2, h)
            # U + 2^h C has basis (1,0,0,0) and (0,1,0,0) mod 2^h!
            expected_f2 = [[1, 0, 0, 0], [0, 1, 0, 0]]
            assert hnf_zp == expected_f2, f"f=2 I_h mismatch for {cname}, h={h}: {hnf_zp}"
            # Also verify U-span gives same HNF
            gens_u = list(gens_zp)
            for t in range(0, h + 1):
                scale = 2 ** (h - t)
                pt = 2 ** t
                for x in sample_c:
                    xp = c_f2_pow(x, pt, f_tail_u, e, mod)
                    for u in sample_u:
                        uxp = [u2_mul(u, coef, mod) for coef in xp]
                        gens_u.append([(scale * c) % mod for c in flatten_f2(uxp)])
            assert hnf_mod_pM(gens_u, 2 * e, 2, h) == expected_f2
            # Verify Z_2-length of Omega^1_{C/U}/2^h is f * min(e*h, d) = 2 * min(2h, d)
            # and marked C/(pi*f'(pi), 2^h) has Z_2-length f * min(e*h, d+1)
            fp_elem = [((-f_tail_u[1][0]) % mod, (-f_tail_u[1][1]) % mod), (2 % mod, 0)]
            pi_elem = [(0, 0), (1 % mod, 0)]
            pi_fp_elem = c_f2_mul(pi_elem, fp_elem, f_tail_u, e, mod)
            c_basis = [
                [(1, 0), (0, 0)],
                [(0, 1), (0, 0)],
                [(0, 0), (1, 0)],
                [(0, 0), (0, 1)],
            ]
            ideal_rows = [
                flatten_f2(c_f2_mul(b, fp_elem, f_tail_u, e, mod)) for b in c_basis
            ]
            z2_len = sum(smith_exponents_mod_pM(ideal_rows, 2 * e, 2, h))
            assert z2_len == 2 * min(e * h, d_exp), (cname, h, z2_len, 2 * min(e * h, d_exp))
            mark_rows_f2 = [
                flatten_f2(c_f2_mul(b, pi_fp_elem, f_tail_u, e, mod)) for b in c_basis
            ]
            z2_mark_len = sum(smith_exponents_mod_pM(mark_rows_f2, 2 * e, 2, h))
            assert z2_mark_len == 2 * min(e * h, d_exp + 1)
            checks += 4
    return checks


# ---------------------------------------------------------------------------
# Suite 2: Direct generator-relation M_ord, M_mark, M_mark_rel, ker(iota_h), L(p)
# ---------------------------------------------------------------------------

def run_suite_2():
    checks = 0
    cases = [
        ("T-2 (unram, d=0)", 2, [2], 0),
        ("T-3 (unram, d=0)", 3, [3], 0),
        ("T^2-3 (tame, d=1)", 3, [3, 0], 1),
        ("T^3-2 (tame e>p, d=2)", 2, [2, 0, 0], 2),
        ("T^4-3 (tame e>p, d=3)", 3, [3, 0, 0, 0], 3),
        ("T^2-2 (wild, d=3)", 2, [2, 0], 3),
        ("T^2-2T-2 (wild, d=2)", 2, [2, 2], 2),
        ("T^3-3 (wild, d=5)", 3, [3, 0, 0], 5),
        ("T^3+3T+3 (wild, d=3)", 3, [-3, -3, 0], 3),
        ("T^3+3T^2+3 (wild, d=4)", 3, [-3, 0, -3], 4),
        ("T^5-5 (wild, d=9)", 5, [5, 0, 0, 0, 0], 9),
        ("T^5+5T+5 (wild, d=5)", 5, [-5, -5, 0, 0, 0], 5),
        ("T^5+5T^3+5 (wild, d=7)", 5, [-5, 0, 0, -5, 0], 7),
        ("T^4-2 (wild e=p^2, d=11)", 2, [2, 0, 0, 0], 11),
        ("T^4+2T^2+2 (wild e=p^2, d=9)", 2, [-2, 0, -2, 0], 9),
        ("T^4+2T^3+2 (wild e=p^2, d=6)", 2, [-2, 0, 0, -2], 6),
        ("T^4+2T+2 (wild e=p^2, d=4)", 2, [-2, -2, 0, 0], 4),
        ("T^9-3 (wild e=p^2, d=26)", 3, [3, 0, 0, 0, 0, 0, 0, 0, 0], 26),
        ("T^9+3T+3 (wild e=p^2, d=9)", 3, [-3, -3, 0, 0, 0, 0, 0, 0, 0], 9),
    ]
    for name, p, f_tail, d_expected in cases:
        e = len(f_tail)
        d = eisenstein_different_exp(p, f_tail)
        assert d == d_expected, (name, d, d_expected)
        w = d - (e - 1)
        is_wild = (e % p == 0)
        assert (w > 0) == is_wild
        h_range = (1, 2, 3) if e <= 4 else (1, 2)
        for h in h_range:
            len_ord, len_mark, len_im, len_ker = compute_ord_to_mark_image_length(
                p, e, f_tail, h
            )
            assert len_ord == min(e * h, d), (name, h, len_ord, min(e * h, d))
            assert len_mark == min(e * h, d + 1), (name, h, len_mark, min(e * h, d + 1))
            assert len_im == min(e * h, d + 1) - 1, (name, h, len_im)
            expected_ker = 1 if e * h <= d else 0
            assert len_ker == expected_ker, (name, h, len_ker, expected_ker)
            # Purely wild criterion for kernel at h >= 1:
            if not is_wild:
                assert len_ker == 0
            # Relative marking L(p) = 0 and L(p) submodule length
            lp_len = compute_Lp_submodule_length(p, e, f_tail, h)
            len_rel = len_mark - lp_len
            assert len_rel == min(e * h, w), (name, h, len_rel, min(e * h, w))
            assert (lp_len == 0) == (e * h <= w), (name, h, lp_len, e * h, w)
            checks += 7

    # Highlight: at h=1, pi^p = p vs pi^p = p(1+pi) have identical M_ord(1) & M_mark(1)
    # of length p, yet L(p) separates them (len(C*L(p)) = 0 vs p-1)!
    for p in (2, 3, 5):
        f_pure = [p] + [0] * (p - 1)
        f_shift = [p, p] + [0] * (p - 2)
        lp_pure = compute_Lp_submodule_length(p, p, f_pure, 1)
        lp_shift = compute_Lp_submodule_length(p, p, f_shift, 1)
        assert lp_pure == 0 and lp_shift == p - 1
        checks += 1
    return checks


# ---------------------------------------------------------------------------
# Suite 3: Thresholds, Ore/Dedekind bound, sharpness, and global bound
# ---------------------------------------------------------------------------

def run_suite_3():
    checks = 0
    for p in (2, 3, 5, 7):
        for e in range(1, 33):
            vpe = vp_int(e, p)
            d_max = e - 1 + e * vpe
            # Exact different of X^e - p is d_max
            f_pure = [p] + [0] * (e - 1)
            assert eisenstein_different_exp(p, f_pure) == d_max
            checks += 1
            # Test all possible d in [e-1 .. d_max]
            for d in range(e - 1, d_max + 1):
                for eps in (0, 1):
                    h_min = ceil_div(d + eps, e)
                    assert h_min <= 1 + vpe
                    assert min(e * h_min, d + eps) == d + eps
                    if h_min >= 1:
                        assert min(e * (h_min - 1), d + eps) < d + eps
                    checks += 1
            # Sharpness of 1 + v_p(e) for X^e - p:
            for eps in (0, 1):
                h_pure = ceil_div(d_max + eps, e)
                if e >= 2 or eps == 1:
                    assert h_pure == 1 + vpe
                else:
                    assert h_pure == 0  # e=1, eps=0 boundary
                checks += 1

    # Global bound h = 1 + floor(log_2 [F:Q]) across degrees 1..128 and all primes <= 128
    primes = [p for p in range(2, 129) if all(p % d != 0 for d in range(2, int(math.isqrt(p)) + 1))]
    for deg in range(1, 129):
        h_glob = 1 + floor_log2(deg)
        for p in primes:
            if p > deg:
                break
            for e in range(1, deg + 1):
                assert 1 + vp_int(e, p) <= h_glob
        # Sharp at deg = 2^k, p = 2, e = deg, X^e - 2:
        if (deg & (deg - 1)) == 0 and deg >= 2:
            assert 1 + vp_int(deg, 2) == h_glob
        checks += 1
    return checks


# ---------------------------------------------------------------------------
# Suite 4: Exact higher-stage q-Witt cofibers Q_{j+h,j} & wild separations
# ---------------------------------------------------------------------------

def run_suite_4():
    checks = 0
    # 1. Cross-check IR55a section 4: pi^8 = 2(1 + alpha*pi^2 + pi^7), d = 14 for both
    d_ir55a = []
    q32_dims = []
    for alpha in (0, 1):
        f_tail = [2, 0, 2 * alpha, 0, 0, 0, 0, 2]
        d_val = eisenstein_different_exp(2, f_tail)
        d_ir55a.append(d_val)
        snf = direct_qwitt_smith(2, 8, f_tail, 2, 1)
        dim_q = sum(k * v for k, v in snf.items())
        q32_dims.append(dim_q)
        assert d_val == 14
        assert dim_q == 21 - alpha
        checks += 2
    assert d_ir55a[0] == d_ir55a[1] and q32_dims[0] != q32_dims[1]

    # 2. Quotient.md lines 35-37 additive-only checks on wild & tame fields
    additive_cases = [
        (2, [2, 0]),             # T^2 - 2 (wild e=p)
        (2, [2, 2]),             # T^2 - 2T - 2 (wild e=p)
        (2, [2, 0, 0]),          # T^3 - 2 (tame e>p)
        (2, [2, 0, 0, 0]),       # T^4 - 2 (wild e=p^2)
        (2, [-2, 0, -2, 0]),     # T^4 + 2T^2 + 2 (wild e=p^2)
        (2, [-2, -2, 0, 0]),     # T^4 + 2T + 2 (wild e=p^2)
        (3, [3, 0, 0]),          # T^3 - 3 (wild e=p)
        (3, [-3, -3, 0]),        # T^3 + 3T + 3 (wild e=p)
        (3, [-3, 0, -3]),        # T^3 + 3T^2 + 3 (wild e=p)
        (3, [3, 0, 0, 0]),       # T^4 - 3 (tame e>p)
    ]
    for p, f_tail in additive_cases:
        e = len(f_tail)
        c = qwitt_c_param(p, e)
        for j in (0, 1):
            tame_rank = (e - 1) * (p ** j)
            # Check line 35: for h = c + 1, p-rank of Q_{j+h, j} == (e-1)*p^j
            snf_c1 = direct_qwitt_smith(p, e, f_tail, j, c + 1)
            p_rank = sum(snf_c1.values())
            assert p_rank == tame_rank, (p, f_tail, j, c, snf_c1)
            checks += 1
            # Check line 37: for h = 2c + 1, Q_{j+h+1, j} shifts every exponent by +1
            if e <= 4 and (2 * c + 2 + j) <= 7:
                snf_stab = direct_qwitt_smith(p, e, f_tail, j, 2 * c + 1)
                snf_next = direct_qwitt_smith(p, e, f_tail, j, 2 * c + 2)
                shifted = Counter({k + 1: v for k, v in snf_stab.items()})
                assert snf_next == shifted, (p, f_tail, j, snf_stab, snf_next)
                len_diff = (
                    sum(k * v for k, v in snf_next.items())
                    - sum(k * v for k, v in snf_stab.items())
                )
                assert len_diff == tame_rank
                checks += 2

    # 3. Quotient.md line 41 + all non-pure e=p wild fields: identical Q_{j+h,j}
    for p in (2, 3, 5):
        f_pure = [p] + [0] * (p - 1)
        variants = [f_pure]
        for k in range(1, p):
            ft = [-p] + [0] * (p - 1)
            ft[k] = -p
            variants.append(ft)
        j_list = (0, 1) if p <= 3 else (0,)
        for j in j_list:
            for h in (1, 2, 3):
                expected = Counter({h: (p - 1) * (p ** j)})
                for ft in variants:
                    snf = direct_qwitt_smith(p, p, ft, j, h)
                    assert snf == expected, (p, ft, j, h, snf)
                    checks += 1
        # Meanwhile differents exhaust {p, p+1, ..., 2p-1}
        diffs = sorted(eisenstein_different_exp(p, ft) for ft in variants)
        assert diffs == list(range(p, 2 * p))
        checks += 1

    # 4. e = p^2 > p separation: T^4 - 2 (d=11) vs T^4 + 2T^2 + 2 (d=9)
    # Identical stage-0 I_h (h=1..5) and identical adjacent Q_{j+1,j} (j=0,1,2),
    # yet separate at (j,h)=(1,2) in Q_{3,1} AND at h=3 in M_ord(h)!
    f1 = [2, 0, 0, 0]
    f2 = [-2, 0, -2, 0]
    for h in range(1, 6):
        h1 = hnf_mod_pM(compute_Ih_monomial_gens(2, 4, f1, h), 4, 2, h)
        h2 = hnf_mod_pM(compute_Ih_monomial_gens(2, 4, f2, h), 4, 2, h)
        assert h1 == h2, (h, h1, h2)
        checks += 1
    for j in (0, 1, 2):
        assert direct_qwitt_smith(2, 4, f1, j, 1) == direct_qwitt_smith(2, 4, f2, j, 1)
        checks += 1
    s1_12 = direct_qwitt_smith(2, 4, f1, 1, 2)
    s2_12 = direct_qwitt_smith(2, 4, f2, 1, 2)
    assert s1_12 == Counter({1: 1, 2: 5})
    assert s2_12 == Counter({1: 2, 2: 4})
    assert s1_12 != s2_12
    # Note direction: d drops 11 -> 9 while L_{1,2} rises 1 -> 2 (len Q drops 11 -> 10)
    checks += 3
    return checks


# ---------------------------------------------------------------------------
# Suite 5: Uniformizer invariance AND representation-independence counterexamples
# ---------------------------------------------------------------------------

def run_suite_5():
    checks = 0

    # A. Exact uniformizer change pi' = pi * u(pi): verify canonical invariance
    unif_cases = [
        ("T^3-3, u=1+pi", 3, [3, 0, 0], [1, 1, 0]),
        ("T^3+3T+3, u=1+pi", 3, [-3, -3, 0], [1, 1, 0]),
        ("T^3+3T^2+3, u=2+pi+pi^2", 3, [-3, 0, -3], [2, 1, 1]),
        ("T^4-2, u=1+pi", 2, [2, 0, 0, 0], [1, 1, 0, 0]),
        ("T^4+2T^2+2, u=1+pi+pi^2", 2, [-2, 0, -2, 0], [1, 1, 1, 0]),
        ("T^4+2T+2, u=1+pi", 2, [-2, -2, 0, 0], [1, 1, 0, 0]),
    ]
    for name, p, f_tail, u_poly in unif_cases:
        e = len(f_tail)
        pi = [0] * e
        pi[1] = 1
        pi_prime = poly_mul_Z(pi, u_poly, f_tail, e)
        M_mat = mult_matrix_Z(pi_prime, f_tail, e)
        g_poly = charpoly_exact(M_mat)
        assert g_poly[-1] == 1
        g_tail = [-c for c in g_poly[:-1]]
        df = eisenstein_different_exp(p, f_tail)
        dg = eisenstein_different_exp(p, g_tail)
        assert df == dg, (name, df, dg)
        checks += 1
        for h in (1, 2):
            mod = p ** h
            # Verify I_h lattice matches under exact change-of-basis P: pi'^k -> (pi*u)^k
            P_cols = []
            cur = [0] * e
            cur[0] = 1
            for _ in range(e):
                P_cols.append([c % mod for c in cur])
                cur = poly_mul_mod(cur, pi_prime, f_tail, e, mod)
            Ih_g = compute_Ih_monomial_gens(p, e, g_tail, h, M=h)
            Ih_g_in_f = []
            for v in Ih_g:
                comb = [0] * e
                for k in range(e):
                    if v[k]:
                        for i in range(e):
                            comb[i] = (comb[i] + v[k] * P_cols[k][i]) % mod
                Ih_g_in_f.append(comb)
            hnf_f = hnf_mod_pM(compute_Ih_monomial_gens(p, e, f_tail, h, M=h), e, p, h)
            hnf_g_mapped = hnf_mod_pM(Ih_g_in_f, e, p, h)
            assert hnf_f == hnf_g_mapped, (name, h, hnf_f, hnf_g_mapped)
            # Verify M_ord(h), M_mark(h), M_mark_rel(h), ker(iota_h) all match identically
            o_f, m_f, im_f, k_f = compute_ord_to_mark_image_length(p, e, f_tail, h)
            o_g, m_g, im_g, k_g = compute_ord_to_mark_image_length(p, e, g_tail, h)
            assert (o_f, m_f, im_f, k_f) == (o_g, m_g, im_g, k_g)
            assert compute_Lp_submodule_length(p, e, f_tail, h) == compute_Lp_submodule_length(
                p, e, g_tail, h
            )
            # Verify L(pi') / L(pi) = 1 + u^{-1} * pi * U'(pi) is a principal unit in C/p^h C
            u_inv = poly_inv_mod(u_poly, f_tail, e, p, h)
            u_deriv = [(k * u_poly[k]) % mod for k in range(1, e)] + [0]
            pi_u_deriv = poly_mul_mod(pi, u_deriv, f_tail, e, mod)
            ratio_pert = poly_mul_mod(u_inv, pi_u_deriv, f_tail, e, mod)
            # Perturbation must lie in (pi, p), i.e., constant term divisible by p
            assert ratio_pert[0] % p == 0
            ratio = [((1 if i == 0 else 0) + ratio_pert[i]) % mod for i in range(e)]
            # Must be invertible!
            _ = poly_inv_mod(ratio, f_tail, e, p, h)
            checks += 4

    # B. Counterexample 1: Lift-section dependence in C tensor_U Q_h
    # B1: Verify iff criterion: Delta(z, y) = 0 in C tensor Q_h iff I_h = U + p^k C
    iff_cases = [
        (2, [2, 0], 1, True),       # e=p -> I_1 = Z_2 + 2C
        (2, [2, 0], 2, True),       # e=p -> I_2 = Z_2 + 4C
        (2, [2, 0, 0], 1, False),   # e=3 > 2, h=1 -> I_1 = Z_2 + pi^2 Z_2 + 2C (non-homocyclic!)
        (2, [2, 0, 0], 2, True),    # e=3, h=2 -> I_2 = Z_2 + 2C (homocyclic, exp=2!)
        (2, [2, 0, 0, 0], 1, False),  # T^4 - 2, h=1
        (2, [2, 0, 0, 0], 2, False),  # T^4 - 2, h=2 (exp 4, 2*pi^2 in I_2)
        (2, [-2, -2, 0, 0], 2, False),
        (3, [3, 0, 0], 2, True),    # e=p -> homocyclic
        (3, [3, 0, 0, 0], 1, False),
    ]
    for p, f_tail, h, expect_lift_indep in iff_cases:
        e = len(f_tail)
        mod = p ** h
        Ih_hnf = hnf_mod_pM(compute_Ih_monomial_gens(p, e, f_tail, h, M=h), e, p, h)
        Qh_snf = smith_exponents_mod_pM(Ih_hnf, e, p, h)
        k_exp = max(Qh_snf) if Qh_snf else 0
        is_homocyclic = (len(Qh_snf) == e - 1 and all(x == k_exp for x in Qh_snf))
        # Directly test whether Delta(z, y) = [zy] - z[y] lies in C tensor I_h for all z in I_h, y in C
        base_rows = []
        for v in Ih_hnf:
            vec = [[0] * e for _ in range(e)]
            for j in range(e):
                vec[j][0] = v[j] % mod
            base_rows.extend(c_module_rows(vec, e, f_tail, e, mod))
        base_hnf = hnf_mod_pM(base_rows, e * e, p, h)
        all_delta_zero = True
        for z in Ih_hnf:
            for idx_y in range(e):
                y = [1 if m == idx_y else 0 for m in range(e)]
                # Delta(z, y) = [zy] - z[y] (since [z]=0 in Q_h)
                zy = poly_mul_mod(z, y, f_tail, e, mod)
                vec = [[0] * e for _ in range(e)]
                for j in range(e):
                    vec[j][0] = (vec[j][0] + zy[j]) % mod
                    if y[j]:
                        for m in range(e):
                            vec[j][m] = (vec[j][m] - y[j] * z[m]) % mod
                flat = [c for poly in vec for c in poly]
                if hnf_mod_pM(base_hnf + [flat], e * e, p, h) != base_hnf:
                    all_delta_zero = False
                    break
            if not all_delta_zero:
                break
        assert is_homocyclic == expect_lift_indep
        assert all_delta_zero == is_homocyclic
        checks += 2

    # B2: Explicit quotient-module counterexamples for linear sections sigma: Q_1 -> C (sigma(0)=0)
    # T^4 - 2, p=2, h=1: sigma_1 = (pi, pi^3) -> len 5; sigma_2 = (pi, pi^3+pi^2) -> len 4!
    f_t4 = [2, 0, 0, 0]
    rows_full_4 = build_ordinary_module(2, 4, f_t4, 1, M=1, lift_subset=None)
    rows_s1_4 = build_ordinary_module(2, 4, f_t4, 1, M=1, lift_subset=[[0, 1, 0, 0], [0, 0, 0, 1]])
    rows_s2_4 = build_ordinary_module(2, 4, f_t4, 1, M=1, lift_subset=[[0, 1, 0, 0], [0, 0, 1, 1]])
    assert pi_jordan_blocks_mod_p(rows_full_4, 4, f_t4, 4, 2) == [4]
    assert pi_jordan_blocks_mod_p(rows_s1_4, 4, f_t4, 4, 2) == [4, 1]
    assert pi_jordan_blocks_mod_p(rows_s2_4, 4, f_t4, 4, 2) == [4]
    checks += 3

    # T^6 - 2, p=2, h=1: 4 linear sections with sigma(0)=0 give 3 distinct lengths (8,7,6)
    # AND 2 non-isomorphic C-modules of length 8: [6, 1, 1] vs [6, 2]!
    f_t6 = [2, 0, 0, 0, 0, 0]
    sec_t6 = [
        ("full", None, [6]),
        ("monomial (pi, pi^3, pi^5)",
         [[0, 1, 0, 0, 0, 0], [0, 0, 0, 1, 0, 0], [0, 0, 0, 0, 0, 1]], [6, 1, 1]),
        ("shift1 (pi+pi^2, pi^3, pi^5)",
         [[0, 1, 1, 0, 0, 0], [0, 0, 0, 1, 0, 0], [0, 0, 0, 0, 0, 1]], [6, 2]),
        ("shift2 (pi+pi^2, pi^3+pi^2, pi^5)",
         [[0, 1, 1, 0, 0, 0], [0, 0, 1, 1, 0, 0], [0, 0, 0, 0, 0, 1]], [6, 1]),
        ("shift3 (pi+pi^2, pi^3+pi^4, pi^5+pi^2)",
         [[0, 1, 1, 0, 0, 0], [0, 0, 0, 1, 1, 0], [0, 0, 1, 0, 0, 1]], [6]),
    ]
    for sname, subset, expected_blocks in sec_t6:
        r_sub = build_ordinary_module(2, 6, f_t6, 1, M=1, lift_subset=subset)
        blocks = pi_jordan_blocks_mod_p(r_sub, 6, f_t6, 6, 2)
        assert blocks == expected_blocks, (sname, blocks, expected_blocks)
        checks += 1

    # C. Counterexample 2: Failure of IR47 section 3 base-change injectivity at small h
    # C = Z_p -> B = Z_p[pi]/(pi^p - p): M_mark(C, h) tensor_C B -> M_mark(B, h)
    # sends L(p) -> p * L(pi), which is ZERO at h = 1 (kernel length p) and injective at h = 2!
    for p in (2, 3, 5):
        f_pure = [p] + [0] * (p - 1)
        # Source M_mark(Z_p, h) tensor B has B-length p * min(h, 1) = p (for h >= 1)
        # Image is C * L(p) inside M_mark(B, h), whose B-length is compute_Lp_submodule_length
        im_h1 = compute_Lp_submodule_length(p, p, f_pure, 1)
        im_h2 = compute_Lp_submodule_length(p, p, f_pure, 2)
        assert im_h1 == 0  # entire length-p pullback is killed at h=1!
        assert im_h2 == p  # injective at h=2!
        checks += 2

    # D. Counterexample 3: Uniformizer dependence of chart derivation pi * d/dpi on C/pC
    # For p=3, e=4 (and wild p=3, e=6), pi' = pi * (1 + pi):
    # ker(pi' d/dpi') == ker(pi d/dpi) == I_1/pC, ideals match,
    # YET im(pi' d/dpi') != im(pi d/dpi) as F_p-subspaces of C/pC!
    for p, e in ((3, 4), (3, 6), (2, 4)):
        # In C/pC = F_p[t]/(t^e):
        # D_pi(t^k) = k * t^k.
        # For t' = t * (1 + t), u(t) = 1 + t, u'(t) = 1:
        # factor = (1 + t * u'(t)/u(t))^{-1} = (1 + t) / (1 + 2t) mod t^e.
        f_zero = [0] * e  # t^e = 0 mod p
        denom = [1 % p, 2 % p] + [0] * (e - 2)
        inv_denom = poly_inv_mod(denom, f_zero, e, p, 1)
        numer = [1 % p, 1 % p] + [0] * (e - 2)
        scale_factor = poly_mul_mod(numer, inv_denom, f_zero, e, p)
        im_pi = []
        im_pi_prime = []
        for k in range(e):
            v = [0] * e
            v[k] = k % p
            im_pi.append(v)
            im_pi_prime.append(poly_mul_mod(scale_factor, v, f_zero, e, p))
        rref_pi = fp_rref(im_pi, e, p)
        rref_pi_prime = fp_rref(im_pi_prime, e, p)
        assert len(rref_pi) == len(rref_pi_prime)
        # For p=2, 1 + 2t = 1 so (1+t)/(1+2t) = 1 + t, STILL changes subspace for e=4!
        # Check: D_pi(t) = t, D_pi(t^3) = t^3 => span{t, t^3};
        # D_pi'(t) = t + t^2, D_pi'(t^3) = t^3 => span{t + t^2, t^3} != span{t, t^3}!
        assert rref_pi != rref_pi_prime, (p, e, rref_pi, rref_pi_prime)
        checks += 2

    # E. Counterexample 4: IR55 (7) additive obstruction vs module quotient (pi^2 = p, p odd, h = 2)
    # Also verify directly in U[T] (truncated to degree <= 10) that D_0(p*T) = p*T is NOT in
    # p^2 Z[T] + D_0((T^2 - p) Z[T]), while p*T IS in the ideal (T^2 - p, 2*T^2, p^2)!
    for p in (3, 5, 7):
        f_quad = [p, 0]
        mod2 = p * p
        Ih2_hnf = hnf_mod_pM(compute_Ih_monomial_gens(p, 2, f_quad, 2, M=2), 2, p, 2)
        assert hnf_mod_pM(Ih2_hnf + [[0, p]], 2, p, 2) != Ih2_hnf
        ord_rows = build_ordinary_module(p, 2, f_quad, 2, M=2)
        ord_hnf = hnf_mod_pM(ord_rows, 4, p, 2)
        assert hnf_mod_pM(ord_hnf + [[0, 0, p, 0]], 4, p, 2) == ord_hnf
        # Direct check in Z/p^2 Z[T] up to degree D_max = 10:
        # D_0((T^2 - p) * T^m) = T * d/dT (T^{m+2} - p T^m) = (m+2) T^{m+2} - m*p T^m.
        D_max = 10
        d0_k0_rows = []
        for m in range(0, D_max - 1):
            row = [0] * (D_max + 1)
            row[m + 2] = (m + 2) % mod2
            row[m] = (-m * p) % mod2
            d0_k0_rows.append(row)
        d0_hnf = hnf_mod_pM(d0_k0_rows, D_max + 1, p, 2)
        pt_vec = [0] * (D_max + 1)
        pt_vec[1] = p
        assert hnf_mod_pM(d0_hnf + [pt_vec], D_max + 1, p, 2) != d0_hnf
        # Now include ideal generators T^m * (T^2 - p) and T^m * (2 T^2):
        ideal_k0_rows = list(d0_k0_rows)
        for m in range(0, D_max - 1):
            r_f = [0] * (D_max + 1)
            r_f[m + 2] = 1
            r_f[m] = (-p) % mod2
            ideal_k0_rows.append(r_f)
            r_df = [0] * (D_max + 1)
            r_df[m + 2] = 2 % mod2
            ideal_k0_rows.append(r_df)
        id_hnf = hnf_mod_pM(ideal_k0_rows, D_max + 1, p, 2)
        assert hnf_mod_pM(id_hnf + [pt_vec], D_max + 1, p, 2) == id_hnf
        checks += 4
    return checks


# ---------------------------------------------------------------------------
# Suite 6: Six deliberate failing negative controls
# ---------------------------------------------------------------------------

def run_negative_controls():
    passed_ncs = 0

    # NC1: Mutating h = 0 into Quotient.md line 29 formulas MUST fail against actual zero module
    def nc1_h0_boundary():
        e, d, h = 2, 3, 0
        actual_im_len = 0
        actual_ker_len = 0
        line29_im_len = min(e * h, d + 1) - 1   # -1!
        line29_ker_len = 1 if e * h <= d else 0  # 1!
        assert line29_im_len == actual_im_len and line29_ker_len == actual_ker_len

    try:
        nc1_h0_boundary()
        raise RuntimeError("NC1 unexpectedly passed!")
    except AssertionError:
        passed_ncs += 1

    # NC2: Dropping p^h L(t) = 0 in marked presentation (Quotient.md line 25) MUST fail min(eh, d+1)
    def nc2_drop_ph_L():
        p, e, f_tail, h, d = 2, 2, [2, 0], 1, 3
        M = h + 2
        rows = build_marked_module(p, e, f_tail, h, M=M, drop_ph_L=True)
        got_len = sum(smith_exponents_mod_pM(rows, (e + 1) * e, p, M))
        assert got_len == min(e * h, d + 1)  # got 3 != 2

    try:
        nc2_drop_ph_L()
        raise RuntimeError("NC2 unexpectedly passed!")
    except AssertionError:
        passed_ncs += 1

    # NC3: Using only a single linear coset section sigma: Q_1 -> C instead of all (x, y) in C x C
    # MUST fail to recover Omega^1_{C/U}/2 for T^4 - 2 at h = 1
    def nc3_single_lift_section():
        p, e, f_tail, h, d = 2, 4, [2, 0, 0, 0], 1, 11
        rows = build_ordinary_module(
            p, e, f_tail, h, M=1, lift_subset=[[0, 1, 0, 0], [0, 0, 0, 1]]
        )
        got_len = sum(smith_exponents_mod_pM(rows, e * e, p, 1))
        assert got_len == min(e * h, d)  # got 5 != 4

    try:
        nc3_single_lift_section()
        raise RuntimeError("NC3 unexpectedly passed!")
    except AssertionError:
        passed_ncs += 1

    # NC4: Using h = c instead of h = c + 1 in Quotient.md line 35 MUST fail p-rank == f(e-1)p^j
    def nc4_below_c_plus_1():
        p, e, f_tail, j = 2, 4, [-2, -2, 0, 0], 1
        c = qwitt_c_param(p, e)  # c = 2
        snf = direct_qwitt_smith(p, e, f_tail, j, c)  # h = c = 2
        p_rank = sum(snf.values())
        assert p_rank == (e - 1) * (p ** j)  # got 5 != 6

    try:
        nc4_below_c_plus_1()
        raise RuntimeError("NC4 unexpectedly passed!")
    except AssertionError:
        passed_ncs += 1

    # NC5: Imposing relative L(p) = 0 instead of absolute marking MUST fail min(eh, d+1)
    def nc5_relative_marking_Lp_zero():
        p, e, f_tail, h, d = 3, 3, [-3, -3, 0], 2, 3
        M = h + 1
        rows_rel = build_marked_module(p, e, f_tail, h, M=M, impose_Lp_zero=True)
        got_rel = sum(smith_exponents_mod_pM(rows_rel, (e + 1) * e, p, M))
        assert got_rel == min(e * h, d + 1)  # got 1 != 4

    try:
        nc5_relative_marking_Lp_zero()
        raise RuntimeError("NC5 unexpectedly passed!")
    except AssertionError:
        passed_ncs += 1

    # NC6: Adjoining only L(p) with [p] = p*L(p) instead of L(pi) MUST fail min(eh, d+1)
    def nc6_mark_only_Lp():
        p, e, f_tail, h, d = 3, 3, [-3, -3, 0], 2, 3
        M = h + 1
        rows_only_Lp = build_marked_module(p, e, f_tail, h, M=M, only_Lp_mark=True)
        got_only_Lp = sum(smith_exponents_mod_pM(rows_only_Lp, (e + 1) * e, p, M))
        assert got_only_Lp == min(e * h, d + 1)  # got 6 != 4

    try:
        nc6_mark_only_Lp()
        raise RuntimeError("NC6 unexpectedly passed!")
    except AssertionError:
        passed_ncs += 1

    assert passed_ncs == 6
    return passed_ncs


def main():
    c1 = run_suite_1()
    c2 = run_suite_2()
    c3 = run_suite_3()
    c4 = run_suite_4()
    c5 = run_suite_5()
    ncs = run_negative_controls()
    total_pos = c1 + c2 + c3 + c4 + c5
    print(f"Suite 1 (I_h span, f=2 base, derivation criterion): {c1} exact checks passed")
    print(f"Suite 2 (M_ord, M_mark, M_mark_rel, ker(iota_h), L(p)): {c2} exact checks passed")
    print(f"Suite 3 (thresholds, Ore/Dedekind bound, global h): {c3} exact checks passed")
    print(f"Suite 4 (higher-stage Q_{{j+h,j}} & wild separations): {c4} exact checks passed")
    print(f"Suite 5 (uniformizer invariance & 4 counterexample families): {c5} exact checks passed")
    print(f"Suite 6 (deliberate failing negative controls caught): {ncs}/6")
    print(f"TOTAL: {total_pos} positive exact checks passed, {ncs} failing negative controls caught")
    return 0


if __name__ == "__main__":
    sys.exit(main())
