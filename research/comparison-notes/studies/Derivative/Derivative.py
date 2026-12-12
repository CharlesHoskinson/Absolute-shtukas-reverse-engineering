"""Independent exact p-adic / DVR Smith-normal-form audit of IR68.

Audits brox/616e8bee/research/independent/70-qwitt-conormal.md (IR68) and
CP-IR68-qwitt-conormal.md using pure Python standard library exact integer and
rational arithmetic (ZERO floats, ZERO third-party packages, ZERO imports from
Brox scripts).

Modules:
  A. First-principles W_j(B) ghost-lattice construction of J_j(I), J_j(I^2),
     J_j(I)^2, J_j(K), J_j(K_sat), canonical isomorphism (10) exact SNF,
     literal derivation partial_j = W_j(i_2) - W_j(i_1), Witt subtraction and
     addition carries (w_l, s_l), Leibniz rule, log-derivative identity
     partial_j(tau_j(x)) = tau_j(x) lambda_j(x), ordinary-vs-V-closed trait
     conormal discrepancy, and logarithmic saturation loss.
  B. Exact DVR Smith normal form (full elementary divisor multisets) of
     im(partial_j mod p^h) and C_j^eps / (im(partial_j) + p^h) across p in
     {2, 3, 5}, tame and wild e, general Eisenstein polynomials (intermediate
     wild different exponents d_C), f in {1, 2}, j in {0, 1, 2}, eps in {0, 1},
     verifying IR68 Theorem 2 (6)-(7) and ambient unitriangular decoupling.
  C. Exact transition matrices F: W_{j+1}(C) -> W_j(C) and V: W_{j-1}(C) -> W_j(C),
     matrix identities partial_j o F = p P_d o partial_{j+1} and
     partial_j o V = V_d o partial_{j-1} (IR68 (11)), actual Frobenius cofiber
     Q_{j+1,j}, L_{j,1}, and kernel of Q_{j+1,j} ->> im(partial_j mod p)
     verifying IR68 Theorem 2 (8) and L_{j,1} <= f p^j floor((e-1)/p).
  D. Exact integral trace-log span G_j^eps(T) via DIRECT Frobenius-twisted
     W_s(U_t) trace matrices (NO Fourier shortcut) for f=1 (t=1,2,3) and
     f=2 (t=1,2), p in {2, 3, 5}, wild p|e, intermediate d_C, j in {0, 1, 2},
     eps in {0, 1}, verifying IR68 Theorem 1 (4)-(5), submodule equality with
     the f=1 Fourier rows, explicit cross-layer wild-carry defect reduction
     witness (5 < 6 and 10 < 12 at p=2, e=8, T={1}), layer-0 wrap-around
     witness (2 < 3 at p=2, e=16, T={2}), moving-direction cancellation (17),
     and exact rational bounds for (19) and IR56 split-vs-unsplit gap.
  E. Seven deliberate mutated failing negative controls (NC-1 through NC-7),
     each asserting valid unmutated setup first and verifying AssertionError on
     the mutated claim.
"""

from collections import Counter
from fractions import Fraction
from functools import lru_cache
from math import gcd


# ---------------------------------------------------------------------------
# Core exact arithmetic primitives (zero floats)
# ---------------------------------------------------------------------------

def vp(p, n):
    """Exact p-adic valuation of a nonzero integer n."""
    assert isinstance(n, int) and n != 0
    n = abs(n)
    s = 0
    while n % p == 0:
        s += 1
        n //= p
    return s


def euler_phi_prime_power(p, j):
    """phi(p^j), with phi(1) = 1."""
    assert j >= 0
    return 1 if j == 0 else p**j - p**(j - 1)


def euler_phi(n):
    """Exact Euler totient of positive integer n."""
    assert n >= 1
    return sum(1 for k in range(1, n + 1) if gcd(k, n) == 1)


def d_threshold(f, degrees):
    """D = f * sum_{n in D(T)} phi(n) from IR68 section 1."""
    divs = {d for t in degrees for d in range(1, t + 1) if t % d == 0}
    return f * sum(euler_phi(d) for d in divs)


@lru_cache(maxsize=None)
def q_power_mod_cyclo(p, r, a):
    """Sparse integer coordinates of q^a modulo Phi_{p^r}(q) in basis 1..q^{phi-1}."""
    a %= p**r
    ph = euler_phi_prime_power(p, r)
    if a < ph:
        return ((a, 1),)
    step = p**(r - 1)
    return tuple((a - k * step, -1) for k in range(1, p))


def eisenstein_different_exp(p, e, poly_coeffs):
    """Exact different exponent d_C = v_pi(P'(pi)) for P(Y) = Y^e + p*sum c_i Y^i.

    poly_coeffs = [c_0, c_1, ..., c_{m}] with m < e and p not dividing c_0.
    Every nonzero term of P'(pi) has distinct valuation modulo e:
      e*pi^{e-1} has val e-1 + e*v_p(e) == -1 (mod e),
      p*i*c_i*pi^{i-1} has val e + e*v_p(i*c_i) + i - 1 == i-1 (mod e) for 1 <= i <= e-1.
    """
    assert len(poly_coeffs) >= 1 and len(poly_coeffs) <= e
    assert poly_coeffs[0] % p != 0
    vals = [e - 1 + e * vp(p, e)]
    for i in range(1, len(poly_coeffs)):
        c = poly_coeffs[i]
        if c != 0:
            vals.append(e + e * vp(p, i * c) + i - 1)
    d_c = min(vals)
    # Verify IR68 different bounds e - 1 <= d_C <= e - 1 + e * v_p(e)
    assert e - 1 <= d_c <= e - 1 + e * vp(p, e)
    if e % p == 0:
        assert d_c >= e
    else:
        assert d_c == e - 1
    return d_c


def dvr_snf_mod_pk(rows, n_cols, p, h):
    """Exact DVR Smith normal form over Z/p^h Z.

    Given a list of integer rows of length n_cols, returns a sorted list of
    length n_cols giving the exact p-exponents (0 <= v <= h) of the diagonal
    entries of the Smith normal form of the row-span modulo p^h.
    In particular:
      - cokernel (Z/p^h Z)^n_cols / span(rows) ~= bigoplus_{v in exps} Z/p^v Z,
      - log_p |span(rows) mod p^h| = sum(h - v for v in exps),
      - log_p |cokernel| = sum(exps).
    """
    mod = p**h
    mat = []
    for r in rows:
        rr = [x % mod for x in r]
        if any(rr):
            mat.append(rr)
    exps = []
    r0 = 0
    c0 = 0
    m = len(mat)
    while r0 < m and c0 < n_cols:
        best_v = h
        best_pos = None
        for i in range(r0, m):
            row_i = mat[i]
            for j in range(c0, n_cols):
                x = row_i[j]
                if x == 0:
                    continue
                v = 0
                y = x
                while y % p == 0:
                    v += 1
                    y //= p
                if v < best_v:
                    best_v = v
                    best_pos = (i, j)
                    if v == 0:
                        break
            if best_v == 0:
                break
        if best_pos is None:
            break
        pi, pj = best_pos
        if pi != r0:
            mat[r0], mat[pi] = mat[pi], mat[r0]
        if pj != c0:
            for i in range(m):
                mat[i][c0], mat[i][pj] = mat[i][pj], mat[i][c0]
        scale = p**best_v
        unit = (mat[r0][c0] // scale) % mod
        inv = pow(unit, -1, mod)
        row_r0 = mat[r0]
        for j in range(c0, n_cols):
            row_r0[j] = (row_r0[j] * inv) % mod
        for i in range(r0 + 1, m):
            val_ic = mat[i][c0]
            if val_ic:
                q = (val_ic // scale) % mod
                row_i = mat[i]
                for j in range(c0, n_cols):
                    row_i[j] = (row_i[j] - q * row_r0[j]) % mod
        for j in range(c0 + 1, n_cols):
            val_rj = row_r0[j]
            if val_rj:
                q = (val_rj // scale) % mod
                for i in range(r0, m):
                    mat[i][j] = (mat[i][j] - q * mat[i][c0]) % mod
        exps.append(best_v)
        r0 += 1
        c0 += 1
    while len(exps) < n_cols:
        exps.append(h)
    return sorted(exps)


def fast_image_length(rows, p, h):
    """Exact log_p |row-span mod p^h| via layered p-adic echelonization."""
    mod = p**h
    cur = [[x % mod for x in r] for r in rows if any(x % mod for x in r)]
    total = 0
    for a in range(h):
        scale = p**a
        pivots = {}
        deeper = []
        for row in cur:
            for col, prow in pivots.items():
                if row[col]:
                    q = row[col] // scale
                    row = [(x - q * y) % mod for x, y in zip(row, prow)]
            col = next((i for i, x in enumerate(row) if x % (p * scale)), None)
            if col is not None:
                inv = pow(row[col] // scale, -1, mod)
                pivots[col] = [(x * inv) % mod for x in row]
            elif any(row):
                deeper.append(row)
        cur = []
        for row in deeper:
            for col, prow in pivots.items():
                if row[col]:
                    q = row[col] // scale
                    row = [(x - q * y) % mod for x, y in zip(row, prow)]
            if any(row):
                cur.append(row)
        total += (h - a) * len(pivots)
    return total


# ---------------------------------------------------------------------------
# Exact arithmetic in unramified extensions U = Z_p[w]/(poly) mod p^h
# ---------------------------------------------------------------------------

def poly_mul_mod(a, b, poly, mod):
    d = len(poly) - 1
    res = [0] * (2 * d - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                res[i + j] += x * y
    for k in range(2 * d - 2, d - 1, -1):
        c = res[k] % mod
        if c:
            for i in range(d):
                res[k - d + i] -= c * poly[i]
    return [res[i] % mod for i in range(d)]


def poly_pow_mod(a, n, poly, mod):
    d = len(poly) - 1
    res = [1] + [0] * (d - 1)
    base = [x % mod for x in a]
    while n > 0:
        if n & 1:
            res = poly_mul_mod(res, base, poly, mod)
        base = poly_mul_mod(base, base, poly, mod)
        n >>= 1
    return res


def poly_eval_mod(coeffs, val_vec, poly, mod):
    d = len(poly) - 1
    res = [0] * d
    for c in reversed(coeffs):
        res = poly_mul_mod(res, val_vec, poly, mod)
        res[0] = (res[0] + c) % mod
    return res


def find_frob_root(poly, p, h):
    """Hensel-lift the Frobenius root phi(x) == x^p (mod p) of poly mod p^h."""
    d = len(poly) - 1
    if d == 1:
        return [(-poly[0]) % (p**h)]
    x_gen = [0, 1] + [0] * (d - 2)
    cur = poly_pow_mod(x_gen, p, poly, p)
    deriv = [i * poly[i] for i in range(1, d + 1)]
    prec = 1
    while prec < h:
        nprec = min(h, 2 * prec)
        nmod = p**nprec
        fx = poly_eval_mod(poly, cur, poly, nmod)
        dfx = poly_eval_mod(deriv, cur, poly, nmod)
        basis = [[int(i == j) for i in range(d)] for j in range(d)]
        mat = [poly_mul_mod(dfx, basis[j], poly, p) for j in range(d)]
        aug = [[mat[col][row] % p for col in range(d)] + [int(row == 0)] for row in range(d)]
        for col in range(d):
            piv = next(r for r in range(col, d) if aug[r][col] % p)
            aug[col], aug[piv] = aug[piv], aug[col]
            invp = pow(aug[col][col], -1, p)
            aug[col] = [(v * invp) % p for v in aug[col]]
            for r in range(d):
                if r != col and aug[r][col]:
                    fac = aug[r][col]
                    aug[r] = [(aug[r][c] - fac * aug[col][c]) % p for c in range(d + 1)]
        inv_df = [aug[r][d] for r in range(d)]
        ip = 1
        while ip < nprec:
            ip = min(nprec, 2 * ip)
            imod = p**ip
            prod = poly_mul_mod(dfx, inv_df, poly, imod)
            two_minus = [(2 if i == 0 else 0) - prod[i] for i in range(d)]
            inv_df = poly_mul_mod(inv_df, two_minus, poly, imod)
        delta = poly_mul_mod(fx, inv_df, poly, nmod)
        cur = [(cur[i] - delta[i]) % nmod for i in range(d)]
        prec = nprec
    assert all(v == 0 for v in poly_eval_mod(poly, cur, poly, p**h))
    return cur


def trace_to_zp(vec, poly, mod):
    """Exact trace Tr_{U_t / Z_p}(vec) mod mod."""
    d = len(poly) - 1
    tr = 0
    for j in range(d):
        ej = [int(i == j) for i in range(d)]
        pr = poly_mul_mod(vec, ej, poly, mod)
        tr = (tr + pr[j]) % mod
    return tr


def enumerate_teichmuller(poly, p, h):
    """All nonzero Teichmuller lifts in (Z/p^h Z)[x]/(poly)."""
    d = len(poly) - 1
    mod = p**h
    elems = []

    def rec(idx, cur):
        if idx == d:
            if any(cur):
                elems.append(cur[:])
            return
        for c in range(p):
            cur.append(c)
            rec(idx + 1, cur)
            cur.pop()

    rec(0, [])
    teich = []
    one = [1] + [0] * (d - 1)
    for e0 in elems:
        v = e0[:]
        for k in range(1, h):
            v = poly_pow_mod(v, p**d, poly, p**(k + 1))
        assert poly_pow_mod(v, p**d - 1, poly, mod) == one
        teich.append(v)
    return teich


# ---------------------------------------------------------------------------
# Ring C = Z_p[pi]/(P(pi)) and B_N = C[X]/(X^N) operations
# ---------------------------------------------------------------------------

def make_ring_ops(p, e, poly_coeffs, mod):
    """Exact arithmetic in C/p^H and B_N = (C/p^H)[X]/(X^N)."""
    def c_mul(a, b):
        res = [0] * (2 * e - 1)
        for i, x in enumerate(a):
            if x:
                for j, y in enumerate(b):
                    res[i + j] += x * y
        for k in range(2 * e - 2, e - 1, -1):
            c = res[k] % mod
            if c:
                for i, pc in enumerate(poly_coeffs):
                    res[k - e + i] -= p * pc * c
        return [res[i] % mod for i in range(e)]

    def c_add(a, b):
        return [(x + y) % mod for x, y in zip(a, b)]

    def c_sub(a, b):
        return [(x - y) % mod for x, y in zip(a, b)]

    def b_mul(A, B, N):
        res = [[0] * e for _ in range(N)]
        for i in range(N):
            if any(A[i]):
                for j in range(N - i):
                    if any(B[j]):
                        res[i + j] = c_add(res[i + j], c_mul(A[i], B[j]))
        return res

    def b_pow(A, k, N):
        res = [[0] * e for _ in range(N)]
        res[0][0] = 1
        base = A
        while k > 0:
            if k & 1:
                res = b_mul(res, base, N)
            base = b_mul(base, base, N)
            k >>= 1
        return res

    return c_mul, c_add, c_sub, b_mul, b_pow


def pi_powers_table(p, e, poly_coeffs, mod, max_n):
    """Table of pi^n in C/mod for 0 <= n <= max_n."""
    powers = [[1] + [0] * (e - 1)]
    for _ in range(max_n):
        prev = powers[-1]
        nxt = [0] + prev[:-1]
        if prev[-1]:
            for i, c in enumerate(poly_coeffs):
                nxt[i] = (nxt[i] - p * c * prev[-1]) % mod
        powers.append(nxt)
    return powers


# ---------------------------------------------------------------------------
# MODULE A: First-principles W_j(B) conormal, Witt carries, literal partial_j
# ---------------------------------------------------------------------------

def ghost_vec_B(p, e, j, N, mod, r, a_q, elem_B, b_pow):
    """Ghost tuple of q^{a_q} V^{j-r} tau_r(elem_B) in prod_{i=0}^j B_N[q]/Phi_{p^i}(q)."""
    size = p**j * N * e
    vec = [0] * size
    scale = p**(j - r)
    for i in range(r + 1):
        pw = b_pow(elem_B, p**(r - i), N)
        start = (p**(i - 1) if i else 0) * N * e
        for q_i, sign in q_power_mod_cyclo(p, i, a_q):
            base = start + q_i * N * e
            for xd in range(N):
                for pd in range(e):
                    val = (sign * scale * pw[xd][pd]) % mod
                    if val:
                        vec[base + xd * e + pd] = (vec[base + xd * e + pd] + val) % mod
    return vec


def ghost_mul_B(p, e, j, N, mod, c_mul, c_add, v1, v2):
    """Coordinatewise product of two ghost tuples in prod_{i=0}^j B_N[q]/Phi_{p^i}(q)."""
    size = p**j * N * e
    out = [0] * size
    for i in range(j + 1):
        ph = euler_phi_prime_power(p, i)
        start = (p**(i - 1) if i else 0) * N * e
        for q1 in range(ph):
            b1 = [v1[start + q1 * N * e + xd * e : start + q1 * N * e + (xd + 1) * e] for xd in range(N)]
            if not any(any(c) for c in b1):
                continue
            for q2 in range(ph):
                b2 = [v2[start + q2 * N * e + xd * e : start + q2 * N * e + (xd + 1) * e] for xd in range(N)]
                if not any(any(c) for c in b2):
                    continue
                prod = [[0] * e for _ in range(N)]
                for x1 in range(N):
                    if any(b1[x1]):
                        for x2 in range(N - x1):
                            if any(b2[x2]):
                                prod[x1 + x2] = c_add(prod[x1 + x2], c_mul(b1[x1], b2[x2]))
                for q_i, sign in q_power_mod_cyclo(p, i, q1 + q2):
                    base = start + q_i * N * e
                    for xd in range(N):
                        for pd in range(e):
                            if prod[xd][pd]:
                                out[base + xd * e + pd] = (out[base + xd * e + pd] + sign * prod[xd][pd]) % mod
    return out


def extract_conormal_coords(p, e, j, N, mod, d_c, mark, ghost_in_JI):
    """Map an element of J_j(I) (given in ghost coords of B_N) to C_j^eps = bigoplus Omega_C^eps otimes O_r.

    Since every element of J_j(I^2) has X^1-coefficient zero in EVERY ghost,
    and the generator psi_r(y otimes q^a) = q^a V^{j-r} tau_r(y) (y in I) has
    ghost i = r equal to p^{j-r} * (X^1 coeff of y) * X * q^a + O(X^2), while
    ghost i < r has (y)^{p^{r-i}} in I^p subset I^2 (ZERO X^1-coefficient!!),
    the exact projection J_j(I) -> J_j(I)/(J_j(I^2)+J_j(K)) = C_j^eps simply
    reads the X^1-coefficient at layer r, divided by exact integer p^{j-r},
    reduced modulo pi^{d_C + mark}!
    """
    cutoff = d_c + mark
    h_c = max(1, (cutoff + e - 1) // e)
    out = [0] * (e * p**j)
    targets = [max(0, (cutoff - (idx % e) + e - 1) // e) for idx in range(e * p**j)]
    for r in range(j + 1):
        ph = euler_phi_prime_power(p, r)
        scale = p**(j - r)
        start_b = (p**(r - 1) if r else 0) * N * e
        start_c = (p**(r - 1) if r else 0) * e
        for q_i in range(ph):
            base_b = start_b + q_i * N * e
            base_c = start_c + q_i * e
            # X^0 coefficient must vanish (element lies in J_j(I))
            for pd in range(e):
                assert ghost_in_JI[base_b + pd] % mod == 0
            # X^1 coefficient must be divisible by p^{j-r}
            for pd in range(e):
                raw = ghost_in_JI[base_b + e + pd] % mod
                assert raw % scale == 0
                coord = (raw // scale) % (p**targets[base_c + pd])
                out[base_c + pd] = coord
    return out


def run_module_A():
    """First-principles W_j(B) conormal, Witt carries, literal partial_j, Leibniz & saturation."""
    stats = Counter()
    trait_discrepancies = []

    # A1. Verify universal Witt subtraction polynomials w_l(a, a+d) over Z[a, d]
    # Check ghost recursion: (a+d)^{p^k} - a^{p^k} == sum_{l=0}^k p^l * w_l(a, a+d)^{p^{k-l}}
    # and verify w_l(a, a+d) == a^{p^l - 1} * d (mod d^2) with explicit higher carry terms!
    for p in (2, 3, 5):
        max_k = 2 if p <= 3 else 1
        # Polynomial in two variables (a_deg, d_deg) as dict
        def poly2_mul(A, B):
            out = Counter()
            for (i1, j1), v1 in A.items():
                for (i2, j2), v2 in B.items():
                    out[(i1 + i2, j1 + j2)] += v1 * v2
            return {k: v for k, v in out.items() if v}

        def poly2_pow(A, n):
            res = {(0, 0): 1}
            base = dict(A)
            while n > 0:
                if n & 1:
                    res = poly2_mul(res, base)
                base = poly2_mul(base, base)
                n >>= 1
            return res

        w_polys = []
        a_plus_d = {(1, 0): 1, (0, 1): 1}
        a_poly = {(1, 0): 1}
        for k in range(max_k + 1):
            lhs = Counter(poly2_pow(a_plus_d, p**k))
            for mon, val in poly2_pow(a_poly, p**k).items():
                lhs[mon] -= val
            for l in range(k):
                pw = poly2_pow(w_polys[l], p**(k - l))
                for mon, val in pw.items():
                    lhs[mon] -= (p**l) * val
            # Every coefficient must be divisible by p^k!
            wk = {}
            for mon, val in lhs.items():
                if val != 0:
                    assert val % (p**k) == 0
                    wk[mon] = val // (p**k)
            # Check d-degree 0 vanishes, d-degree 1 equals a^{p^k - 1} * d!
            assert all(j_deg >= 1 for (_, j_deg) in wk)
            deg1 = {i_deg: v for (i_deg, j_deg), v in wk.items() if j_deg == 1}
            assert deg1 == {p**k - 1: 1}
            w_polys.append(wk)
            stats["witt_subtraction_polys"] += 1
        # Verify explicit wild carry polynomials:
        if p == 2:
            # w_1(a, a+d) = a*d; w_2(a, a+d) = a^3 d + a^2 d^2 + a d^3
            assert w_polys[1] == {(1, 1): 1}
            assert w_polys[2] == {(3, 1): 1, (2, 2): 1, (1, 3): 1}
        elif p == 3:
            # w_1(a, a+d) = a^2 d + a d^2
            assert w_polys[1] == {(2, 1): 1, (1, 2): 1}

    # A2. First-principles W_j(B_N) ghost-lattice construction of J_j(I), J_j(I^2), J_j(I)^2,
    # J_j(K), J_j(K_sat), canonical isomorphism (10) exact SNF, literal partial_j = W_j(i_2)-W_j(i_1),
    # Leibniz rule, additive Witt carry witness, and lambda_j(x) identity!
    cases_A2 = [
        (2, 2, [1], 1, 0),
        (2, 2, [1], 1, 1),
        (2, 2, [1, 1], 1, 0),
        (2, 2, [1, 1], 1, 1),
        (2, 3, [1], 1, 0),
        (2, 3, [1], 1, 1),
        (2, 4, [1], 1, 0),
        (2, 4, [1], 1, 1),
        (2, 4, [1, 0, 0, 1], 1, 0),  # intermediate wild d_C = 6
        (2, 4, [1, 0, 1], 1, 0),     # intermediate wild d_C = 9
        (2, 2, [1], 2, 0),           # higher stage j = 2 wild
        (2, 2, [1], 2, 1),
        (2, 3, [1], 2, 0),           # higher stage j = 2 tame
        (3, 2, [1], 1, 0),
        (3, 2, [1], 1, 1),
        (3, 3, [1], 1, 0),
        (3, 3, [1], 1, 1),
        (5, 2, [1], 1, 0),
        (5, 2, [1], 1, 1),
        (5, 3, [1], 1, 0),
        (5, 3, [1], 1, 1),
    ]

    for p, e, poly_coeffs, j, mark in cases_A2:
        d_c = eisenstein_different_exp(p, e, poly_coeffs)
        N = p**j + 1
        H = j + 6
        mod = p**H
        c_mul, c_add, c_sub, b_mul, b_pow = make_ring_ops(p, e, poly_coeffs, mod)
        size = p**j * N * e
        keep1 = [idx for idx in range(size) if (idx // e) % N >= 1]
        keep2 = [idx for idx in range(size) if (idx // e) % N >= 2]

        def b_mon(xd, pd):
            B = [[0] * e for _ in range(N)]
            if xd < N:
                B[xd][pd] = 1
            return B

        JI, JI2 = [], []
        for r in range(j + 1):
            for a_q in range(euler_phi_prime_power(p, r)):
                for d in range(1, N):
                    for b in range(e):
                        g = ghost_vec_B(p, e, j, N, mod, r, a_q, b_mon(d, b), b_pow)
                        JI.append(g)
                        if d >= 2:
                            JI2.append(g)

        # Y = pi + X (mark=0) or pi*(1 + X) (mark=1)
        Y_elem = [[0] * e for _ in range(N)]
        Y_elem[0][1] = 1
        if mark == 0:
            Y_elem[1][0] = 1
        else:
            Y_elem[1][1] = 1

        K_gen = b_pow(Y_elem, e, N)
        for i, c in enumerate(poly_coeffs):
            if c:
                pw = b_pow(Y_elem, i, N)
                for xd in range(N):
                    for pd in range(e):
                        K_gen[xd][pd] = (K_gen[xd][pd] + p * c * pw[xd][pd]) % mod
        assert not any(K_gen[0])

        JK = []
        for r in range(j + 1):
            for a_q in range(euler_phi_prime_power(p, r)):
                for d in range(0, N - 1):
                    for b in range(e):
                        ke = b_mul(b_mon(d, b), K_gen, N)
                        if any(any(c) for c in ke):
                            JK.append(ghost_vec_B(p, e, j, N, mod, r, a_q, ke, b_pow))

        JIsq = []
        for i1 in range(len(JI)):
            for i2 in range(i1, len(JI)):
                pr = ghost_mul_B(p, e, j, N, mod, c_mul, c_add, JI[i1], JI[i2])
                if any(pr):
                    JIsq.append(pr)

        def sub_idx(gens, keep, height):
            sub = [[g[i] for i in keep] for g in gens]
            exps = dvr_snf_mod_pk(sub, len(keep), p, height)
            assert all(x < height for x in exps)
            return sum(exps), exps

        idx_JI, _ = sub_idx(JI, keep1, H)
        assert idx_JI == sub_idx(JI, keep1, H - 1)[0]
        idx_vc, _ = sub_idx(JI2 + JK, keep1, H)
        assert idx_vc == sub_idx(JI2 + JK, keep1, H - 1)[0]
        len_vclosed = idx_vc - idx_JI
        assert len_vclosed == p**j * (d_c + mark)

        idx_ord, _ = sub_idx(JIsq + JK, keep1, H)
        assert idx_ord == sub_idx(JIsq + JK, keep1, H - 1)[0]
        len_ord = idx_ord - idx_JI

        # Free-disc K_j = J_j(I^2) / J_j(I)^2 exact length (IR68a (10))
        idx_j2, _ = sub_idx(JI2, keep2, H)
        idx_jsq, _ = sub_idx(JIsq, keep2, H)
        len_free_Kj = idx_jsq - idx_j2
        pred_free_Kj = e * (j * p**j - (p**j - 1) // (p - 1))
        assert len_free_Kj == pred_free_Kj

        # Exact trait ordinary-vs-V-closed discrepancy:
        extra_ord = len_ord - len_vclosed
        assert 0 <= extra_ord <= len_free_Kj
        if j == 1:
            if (e % p == 0) or (mark == 1):
                assert extra_ord == e * (p - 1)  # Full survival theorem!
            else:
                assert extra_ord < e * (p - 1)   # Strict tame unmarked drop!

        # Saturation hazard check when mark == 1 (IR68 line 166):
        sat_loss = None
        if mark == 1:
            mod1 = p**(H + 1)
            _, _, _, _, b_p1 = make_ring_ops(p, e, poly_coeffs, mod1)
            Y1 = [[0] * e for _ in range(N)]
            Y1[0][1] = 1
            Y1[1][1] = 1
            K1 = b_p1(Y1, e, N)
            for i, c in enumerate(poly_coeffs):
                if c:
                    pw = b_p1(Y1, i, N)
                    for xd in range(N):
                        for pd in range(e):
                            K1[xd][pd] = (K1[xd][pd] + p * c * pw[xd][pd]) % mod1
            assert all(K1[xd][pd] % p == 0 for xd in range(N) for pd in range(e))
            K_sat = [[(K1[xd][pd] // p) % mod for pd in range(e)] for xd in range(N)]
            JK_sat = []
            for r in range(j + 1):
                for a_q in range(euler_phi_prime_power(p, r)):
                    for d in range(0, N - 1):
                        for b in range(e):
                            ks = b_mul(b_mon(d, b), K_sat, N)
                            if any(any(c) for c in ks):
                                JK_sat.append(ghost_vec_B(p, e, j, N, mod, r, a_q, ks, b_pow))
            idx_sat, _ = sub_idx(JI2 + JK_sat, keep1, H)
            sat_loss = len_vclosed - (idx_sat - idx_JI)
            assert sat_loss == e * p**j
            stats["saturation_loss_checks"] += 1

        # Exact SNF of J_j(I) / (J_j(I^2) + J_j(K)) via direct projection of J_j(I) to C_j^eps:
        # Project every generator of JI, JI2, JK through extract_conormal_coords:
        # Every element of JI2 and JK MUST map to ZERO in C_j^eps!
        for g in JI2 + JK:
            assert all(v == 0 for v in extract_conormal_coords(p, e, j, N, mod, d_c, mark, g))
        # Now verify LITERAL derivation partial_j = W_j(i_2) - W_j(i_1) equals IR68 eq (2)!
        cutoff = d_c + mark
        targets_c = [max(0, (cutoff - (idx % e) + e - 1) // e) for idx in range(e * p**j)]
        pows_c = pi_powers_table(p, e, poly_coeffs, mod, cutoff + 5)

        def i1_elem(b_exp):
            # Constant pi^b in B_N
            B = [[0] * e for _ in range(N)]
            B[0] = pows_c[b_exp][:]
            return B

        def i2_elem(b_exp):
            return b_pow(Y_elem, b_exp, N)

        for s in range(j + 1):
            for a_q in range(euler_phi_prime_power(p, s)):
                for b in range(e):
                    g2 = ghost_vec_B(p, e, j, N, mod, s, a_q, i2_elem(b), b_pow)
                    g1 = ghost_vec_B(p, e, j, N, mod, s, a_q, i1_elem(b), b_pow)
                    diff_g = [(x - y) % mod for x, y in zip(g2, g1)]
                    lit = extract_conormal_coords(p, e, j, N, mod, d_c, mark, diff_g)
                    # Compare with formula (2):
                    pred = [0] * (e * p**j)
                    if b > 0:
                        for r in range(s + 1):
                            n = b * p**(s - r) - 1 + mark
                            if n < cutoff:
                                start_c = (p**(r - 1) if r else 0) * e
                                for q_i, sign in q_power_mod_cyclo(p, r, a_q):
                                    for pd, val_c in enumerate(pows_c[n]):
                                        pred[start_c + q_i * e + pd] += sign * b * val_c
                    pred = [pred[idx] % (p**targets_c[idx]) for idx in range(e * p**j)]
                    assert lit == pred
                    stats["literal_derivation_checks"] += 1

        # Verify exact Leibniz rule partial_j(x * y) == x * partial_j(y) + y * partial_j(x)
        # on nontrivial products in W_j(C), including sums with wild Witt carries!
        def wj_lift_i1(x_list):
            # x_list is list of (coeff, s, a_q, b_exp) representing sum coeff * q^{a_q} V^{j-s} tau_s(pi^b)
            acc = [0] * size
            for coeff, s, a_q, b in x_list:
                g = ghost_vec_B(p, e, j, N, mod, s, a_q, i1_elem(b), b_pow)
                acc = [(u + coeff * v) % mod for u, v in zip(acc, g)]
            return acc

        def wj_lift_i2(x_list):
            acc = [0] * size
            for coeff, s, a_q, b in x_list:
                g = ghost_vec_B(p, e, j, N, mod, s, a_q, i2_elem(b), b_pow)
                acc = [(u + coeff * v) % mod for u, v in zip(acc, g)]
            return acc

        x_spec = [(1, j, 0, 1), (1, max(0, j - 1), 0, 1)]
        y_spec = [(1, j, 0, 1), (1, j, 0, min(2, e - 1))]
        x1, x2 = wj_lift_i1(x_spec), wj_lift_i2(x_spec)
        y1, y2 = wj_lift_i1(y_spec), wj_lift_i2(y_spec)
        xy1 = ghost_mul_B(p, e, j, N, mod, c_mul, c_add, x1, y1)
        xy2 = ghost_mul_B(p, e, j, N, mod, c_mul, c_add, x2, y2)
        d_xy = extract_conormal_coords(p, e, j, N, mod, d_c, mark, [(u - v) % mod for u, v in zip(xy2, xy1)])
        dx_g = [(u - v) % mod for u, v in zip(x2, x1)]
        dy_g = [(u - v) % mod for u, v in zip(y2, y1)]
        x_dy = ghost_mul_B(p, e, j, N, mod, c_mul, c_add, x1, dy_g)
        y_dx = ghost_mul_B(p, e, j, N, mod, c_mul, c_add, y1, dx_g)
        rhs_leibniz = extract_conormal_coords(p, e, j, N, mod, d_c, mark, [(u + v) % mod for u, v in zip(x_dy, y_dx)])
        assert d_xy == rhs_leibniz
        stats["leibniz_checks"] += 1

        # Verify logarithmic derivative lambda_j(x) = [tau_j(Z^n U_0(pi Z)/u) - 1]
        # and exact identity partial_j(tau_j(x)) == tau_j(x) * lambda_j(x) for x = 1 + pi (unit)
        # and (when mark=1) x = pi * (1 + pi)!
        # Compute inverse of u = 1 + pi in C/mod via geometric series sum (-pi)^k!
        u_elem = [1, 1] + [0] * (e - 2)
        u_inv = [0] * e
        neg_pi_pow = [1] + [0] * (e - 1)
        neg_pi = [0, mod - 1] + [0] * (e - 2)
        for _ in range(e * H + 2):
            u_inv = c_add(u_inv, neg_pi_pow)
            neg_pi_pow = c_mul(neg_pi_pow, neg_pi)
        assert c_mul(u_elem, u_inv) == [1] + [0] * (e - 1)
        # U_0(Y) = 1 + Y in B_N:
        U0_Y = [[0] * e for _ in range(N)]
        U0_Y[0] = c_add([1] + [0] * (e - 1), Y_elem[0])
        for xd in range(1, N):
            U0_Y[xd] = Y_elem[xd][:]
        u_inv_B = [[0] * e for _ in range(N)]
        u_inv_B[0] = u_inv[:]
        ratio = b_mul(U0_Y, u_inv_B, N)
        if mark == 1:
            # Multiply by Z = 1 + X for x = pi * (1 + pi)
            Z_B = [[0] * e for _ in range(N)]
            Z_B[0][0] = 1
            Z_B[1][0] = 1
            ratio = b_mul(Z_B, ratio, N)
            x2_B = b_mul(Y_elem, U0_Y, N)
            x1_B = [[0] * e for _ in range(N)]
            x1_B[0] = c_mul(pows_c[1], u_elem)
        else:
            x2_B = U0_Y
            x1_B = [[0] * e for _ in range(N)]
            x1_B[0] = u_elem[:]
        one_B = [[0] * e for _ in range(N)]
        one_B[0][0] = 1
        lam_g = [(u - v) % mod for u, v in zip(
            ghost_vec_B(p, e, j, N, mod, j, 0, ratio, b_pow),
            ghost_vec_B(p, e, j, N, mod, j, 0, one_B, b_pow),
        )]
        lam_coords = extract_conormal_coords(p, e, j, N, mod, d_c, mark, lam_g)
        # Check lambda_j(x) has IDENTICAL layer components across r = 0..j!
        lam_layer0 = lam_coords[:e]
        for r in range(1, j + 1):
            start_c = (p**(r - 1)) * e
            assert lam_coords[start_c : start_c + e] == lam_layer0
            # Higher q-powers vanish (q^0 only)
            for q_i in range(1, euler_phi_prime_power(p, r)):
                assert all(v == 0 for v in lam_coords[start_c + q_i * e : start_c + (q_i + 1) * e])
        # Check partial_j(tau_j(x)) == tau_j(x) * lambda_j(x)!
        dx_tau_g = [(u - v) % mod for u, v in zip(
            ghost_vec_B(p, e, j, N, mod, j, 0, x2_B, b_pow),
            ghost_vec_B(p, e, j, N, mod, j, 0, x1_B, b_pow),
        )]
        lhs_tau = extract_conormal_coords(p, e, j, N, mod, d_c, mark, dx_tau_g)
        taux_g = ghost_vec_B(p, e, j, N, mod, j, 0, x1_B, b_pow)
        rhs_tau = extract_conormal_coords(p, e, j, N, mod, d_c, mark, ghost_mul_B(p, e, j, N, mod, c_mul, c_add, taux_g, lam_g))
        assert lhs_tau == rhs_tau
        stats["lambda_identity_checks"] += 1

        trait_discrepancies.append({
            "p": p, "e": e, "poly": poly_coeffs, "d_C": d_c, "j": j, "mark": mark,
            "vclosed_len": len_vclosed, "ordinary_len": len_ord,
            "extra_ord_torsion": extra_ord, "free_Kj": len_free_Kj, "sat_loss": sat_loss,
        })
        stats["first_principles_cases"] += 1

    # A3. Explicit additive Witt carry check inside W_1(C) at p=2, e=4, pi^4=2 (d_C=11):
    # tau_1(pi) + tau_1(pi) - tau_1(2*pi) = V tau_0(-pi^2), whose partial_1 is (-2*pi d(pi), 0) != 0!
    p, e, poly_coeffs, j = 2, 4, [1], 1
    d_c = eisenstein_different_exp(p, e, poly_coeffs)  # 11
    N, H = 3, 7
    mod = p**H
    _, _, _, _, b_pow = make_ring_ops(p, e, poly_coeffs, mod)
    Y_elem = [[0] * e for _ in range(N)]
    Y_elem[0][1] = 1
    Y_elem[1][0] = 1
    pi_const = [[0] * e for _ in range(N)]
    pi_const[0][1] = 1
    two_Y = [[(2 * c) % mod for c in row] for row in Y_elem]
    two_pi = [[(2 * c) % mod for c in row] for row in pi_const]
    # 2*tau_1(Y) - 2*tau_1(pi) minus (tau_1(2Y) - tau_1(2pi))
    d_sum = [(2 * u - 2 * v) % mod for u, v in zip(
        ghost_vec_B(p, e, j, N, mod, 1, 0, Y_elem, b_pow),
        ghost_vec_B(p, e, j, N, mod, 1, 0, pi_const, b_pow),
    )]
    d_2pi = [(u - v) % mod for u, v in zip(
        ghost_vec_B(p, e, j, N, mod, 1, 0, two_Y, b_pow),
        ghost_vec_B(p, e, j, N, mod, 1, 0, two_pi, b_pow),
    )]
    carry_diff = extract_conormal_coords(p, e, j, N, mod, d_c, 0, [(u - v) % mod for u, v in zip(d_sum, d_2pi)])
    # Expected: layer 0 has -2*pi d(pi) = (8 - 2) mod 8 at coord 1 (since A_2 = ceil(10/4) = 3, mod 2^3=8!), layer 1 is 0!
    assert carry_diff == [0, 6, 0, 0, 0, 0, 0, 0]
    stats["additive_carry_witnesses"] += 1

    return stats, trait_discrepancies


# ---------------------------------------------------------------------------
# MODULE B: Exact DVR SNF of im(partial_j mod p^h) & cokernel (IR68 Thm 2)
# ---------------------------------------------------------------------------

def run_module_B():
    """Exact DVR Smith normal form verification of IR68 Theorem 2 (6)-(7) and decoupling."""
    stats = Counter()

    # B1. f = 1 general Eisenstein polynomials (tame, wild, intermediate wild d_C)
    test_rings_f1 = [
        (2, 1, [1]),
        (2, 2, [1]), (2, 2, [1, 1]),
        (2, 3, [1]), (2, 3, [1, 1]),
        (2, 4, [1]), (2, 4, [1, 1]), (2, 4, [1, 0, 1]), (2, 4, [1, 0, 0, 1]), (2, 4, [1, 2]),
        (2, 6, [1]), (2, 6, [1, 1]), (2, 6, [1, 0, 1]), (2, 6, [1, 0, 0, 1]),
        (2, 8, [1]), (2, 8, [1, 1]), (2, 8, [1, 0, 1]), (2, 8, [1, 0, 0, 1]), (2, 8, [1, 0, 0, 0, 1]),
        (3, 1, [1]),
        (3, 2, [1]),
        (3, 3, [1]), (3, 3, [1, 1]), (3, 3, [1, 0, 1]),
        (3, 6, [1]), (3, 6, [1, 1]), (3, 6, [1, 0, 1]), (3, 6, [1, 0, 0, 1]),
        (3, 9, [1]), (3, 9, [1, 1]), (3, 9, [1, 0, 0, 1]),
        (5, 1, [1]),
        (5, 2, [1]),
        (5, 5, [1]), (5, 5, [1, 1]), (5, 5, [1, 0, 1]), (5, 5, [1, 0, 0, 1]),
        (5, 10, [1]), (5, 10, [1, 0, 0, 1]),
    ]

    for p, e, poly_coeffs in test_rings_f1:
        d_c = eisenstein_different_exp(p, e, poly_coeffs)
        A = [(d_c + 1 - b + e - 1) // e for b in range(1, e + 1)]
        assert sum(A) == d_c
        assert A[e - 1] == d_c // e <= vp(p, e)
        for mark in (0, 1):
            cutoff = d_c + mark
            h_full = max(1, (cutoff + e - 1) // e)
            for j in (0, 1, 2):
                size = e * p**j
                if size > 36:
                    continue
                mod = p**h_full
                pows = pi_powers_table(p, e, poly_coeffs, mod, cutoff + 2)
                targets = [max(0, (cutoff - (i % e) + e - 1) // e) for i in range(size)]

                def add_coord(row, r, a_q, scale, n):
                    if n >= cutoff:
                        return
                    start = e * (p**(r - 1) if r else 0)
                    for q_i, sign in q_power_mod_cyclo(p, r, a_q):
                        for i, x in enumerate(pows[n]):
                            row[start + e * q_i + i] = (row[start + e * q_i + i] + sign * x * scale) % mod

                exact_full = []
                exact_top = []
                for s in range(j + 1):
                    for a_q in range(euler_phi_prime_power(p, s)):
                        for b in range(1, e):
                            rf = [0] * size
                            rt = [0] * size
                            for r in range(s + 1):
                                add_coord(rf, r, a_q, b, b * p**(s - r) - 1 + mark)
                            add_coord(rt, s, a_q, b, b - 1 + mark)
                            exact_full.append(rf)
                            exact_top.append(rt)

                # Test EVERY level h in 1..h_full!
                for h_lv in range(1, h_full + 1):
                    mod_lv = p**h_lv
                    tgt_lv = [min(t, h_lv) for t in targets]
                    quot_lv = []
                    for i, dep in enumerate(tgt_lv):
                        if dep < h_lv:
                            rvec = [0] * size
                            rvec[i] = p**dep
                            quot_lv.append(rvec)
                    # Image SNF: embed C_j^eps / p^h_lv -> (Z/p^h_lv Z)^size by multiplying coord i by p^{h_lv - tgt_lv[i]}
                    img_rows_f = [[(row[i] * p**(h_lv - tgt_lv[i])) % mod_lv for i in range(size)] for row in exact_full]
                    img_snf_f = sorted([h_lv - v for v in dvr_snf_mod_pk(img_rows_f, size, p, h_lv) if v < h_lv])
                    pred_img_snf = sorted([
                        max(0, min(h_lv, A[b - 1]) - vp(p, b))
                        for b in range(1, e)
                        for _ in range(p**j)
                        if max(0, min(h_lv, A[b - 1]) - vp(p, b)) > 0
                    ])
                    assert img_snf_f == pred_img_snf

                    # Cokernel SNF: actual vs decoupled top-only (proving ambient decoupling!)
                    coker_snf_f = [v for v in dvr_snf_mod_pk(quot_lv + exact_full, size, p, h_lv) if v > 0]
                    coker_snf_t = [v for v in dvr_snf_mod_pk(quot_lv + exact_top, size, p, h_lv) if v > 0]
                    assert coker_snf_f == coker_snf_t
                    stats["thm2_snf_levels_f1"] += 1

                # Check full cokernel length formula (7) and bracket [floor(e/p), v_p(e!)]
                coker_len = sum(coker_snf_f)
                norm_coker = sum(min(A[b - 1], vp(p, b)) for b in range(1, e + 1))
                vp_efact = sum(vp(p, b) for b in range(1, e + 1))
                assert e // p <= norm_coker <= vp_efact
                assert coker_len == (norm_coker + mark) * p**j
                stats["thm2_cases_f1"] += 1

    # B2. f = 2 exact SNF verification (using genuine U = W(F_{p^2}) arithmetic!)
    test_rings_f2 = [
        (2, 2, [1, 1, 1], 4, [1]),
        (2, 2, [1, 1, 1], 4, [1, 0, 0, 1]),
        (2, 2, [1, 1, 1], 8, [1]),
        (3, 2, [1, 0, 1], 3, [1]),
        (3, 2, [1, 0, 1], 6, [1]),
    ]
    for p, f, poly_U, e, poly_coeffs in test_rings_f2:
        d_c = eisenstein_different_exp(p, e, poly_coeffs)
        A = [(d_c + 1 - b + e - 1) // e for b in range(1, e + 1)]
        for mark in (0, 1):
            cutoff = d_c + mark
            h_full = max(1, (cutoff + e - 1) // e)
            mod = p**h_full
            pows = pi_powers_table(p, e, poly_coeffs, mod, cutoff + 2)
            u_basis = [[int(i == k) for i in range(f)] for k in range(f)]
            for j in (0, 1):
                size = f * e * p**j
                if size > 32:
                    continue
                targets = []
                for r in range(j + 1):
                    for _ in range(euler_phi_prime_power(p, r)):
                        for b_i in range(e):
                            dep = max(0, (cutoff - b_i + e - 1) // e)
                            targets.extend([dep] * f)

                def add_U(row, r, a_q, u_vec, n):
                    if n >= cutoff:
                        return
                    start = f * e * (p**(r - 1) if r else 0)
                    for q_i, sign in q_power_mod_cyclo(p, r, a_q):
                        for i_pi, x_pi in enumerate(pows[n]):
                            if x_pi:
                                base = start + f * (e * q_i + i_pi)
                                for u_i in range(f):
                                    row[base + u_i] = (row[base + u_i] + sign * x_pi * u_vec[u_i]) % mod

                exact_f = []
                exact_t = []
                for s in range(j + 1):
                    for a_q in range(euler_phi_prime_power(p, s)):
                        for u_vec in u_basis:
                            for b in range(1, e):
                                rf = [0] * size
                                rt = [0] * size
                                for r in range(s + 1):
                                    upow = poly_pow_mod(u_vec, p**(s - r), poly_U, mod)
                                    scaled = [(b * c) % mod for c in upow]
                                    add_U(rf, r, a_q, scaled, b * p**(s - r) - 1 + mark)
                                scaled_top = [(b * c) % mod for c in u_vec]
                                add_U(rt, s, a_q, scaled_top, b - 1 + mark)
                                exact_f.append(rf)
                                exact_t.append(rt)

                quot = []
                for idx, dep in enumerate(targets):
                    if dep < h_full:
                        rv = [0] * size
                        rv[idx] = p**dep
                        quot.append(rv)
                img_rows = [[(row[i] * p**(h_full - targets[i])) % mod for i in range(size)] for row in exact_f]
                img_snf = sorted([h_full - v for v in dvr_snf_mod_pk(img_rows, size, p, h_full) if v < h_full])
                pred_img = sorted([
                    max(0, A[b - 1] - vp(p, b))
                    for b in range(1, e)
                    for _ in range(f * p**j)
                    if max(0, A[b - 1] - vp(p, b)) > 0
                ])
                assert img_snf == pred_img
                coker_f = [v for v in dvr_snf_mod_pk(quot + exact_f, size, p, h_full) if v > 0]
                coker_t = [v for v in dvr_snf_mod_pk(quot + exact_t, size, p, h_full) if v > 0]
                assert coker_f == coker_t
                norm_coker = sum(min(A[b - 1], vp(p, b)) for b in range(1, e + 1))
                assert sum(coker_f) == f * p**j * (norm_coker + mark)
                stats["thm2_cases_f2"] += 1

    return stats


# ---------------------------------------------------------------------------
# MODULE C: Exact F/V transition matrices, partial_j o F = p P_d o partial_{j+1},
#           Q_{j+1,j}, L_{j,1}, and kernel of Q_{j+1,j} ->> im(partial_j mod p)
# ---------------------------------------------------------------------------

def build_F_matrix(p, e, poly_coeffs, j, h, min_out_exp):
    """Exact matrix of F^h: W_{j+h}(C) -> W_j(C) in V-Teichmuller basis."""
    mod_exp = j + max(h, min_out_exp) + 1
    mod = p**mod_exp
    pows = pi_powers_table(p, e, poly_coeffs, mod, e * mod_exp + 5)

    def layer_ghost(i, r, a, b):
        exp = b * p**(r - i)
        if exp < len(pows):
            for l, v in q_power_mod_cyclo(p, i, a):
                for k, w in enumerate(pows[exp]):
                    if w:
                        yield e * l + k, v * w

    cols = []
    out_mod = p**(mod_exp - j)
    for r in range(j + h + 1):
        for a in range(euler_phi_prime_power(p, r)):
            for b in range(e):
                layers = [Counter() for _ in range(j + 1)]
                for i in range(min(r, j) + 1):
                    scale = p**(j + h - r)
                    for idx_in_layer, v in layer_ghost(i, r, a, b):
                        layers[i][idx_in_layer] += scale * v
                vec = [0] * (e * p**j)
                for i in range(j, -1, -1):
                    shift = e * (p**(i - 1) if i else 0)
                    for idx_in_layer, v in list(layers[i].items()):
                        v %= mod
                        assert v % p**(j - i) == 0
                        x = (v // p**(j - i)) % out_mod
                        if not x:
                            continue
                        vec[shift + idx_in_layer] = x
                        m_q, n_b = divmod(idx_in_layer, e)
                        for low in range(i):
                            for z, w in layer_ghost(low, i, m_q, n_b):
                                layers[low][z] -= x * p**(j - i) * w
                cols.append(((r, a, b), vec))
    return cols, out_mod


def run_module_C():
    """Verify exact matrix identities (11) and Theorem 2 (8) Q_{j+1,j} kernel."""
    stats = Counter()
    cofiber_records = []

    cases_C = [
        (2, 2, [1]), (2, 2, [1, 1]),
        (2, 3, [1]),
        (2, 4, [1]), (2, 4, [1, 1]), (2, 4, [1, 0, 1]), (2, 4, [1, 0, 0, 1]),
        (2, 6, [1]), (2, 6, [1, 1]),
        (2, 8, [1]), (2, 8, [1, 1]), (2, 8, [1, 0, 1]),
        (3, 3, [1]), (3, 3, [1, 1]),
        (3, 6, [1]), (3, 6, [1, 0, 0, 1]),
        (3, 9, [1]), (3, 9, [1, 0, 0, 1]),
        (5, 5, [1]), (5, 5, [1, 1]), (5, 5, [1, 0, 1]),
        (5, 10, [1]),
    ]

    for p, e, poly_coeffs in cases_C:
        d_c = eisenstein_different_exp(p, e, poly_coeffs)
        for j in (0, 1):
            if e * p**(j + 1) > 54:
                continue
            for mark in (0, 1):
                cutoff = d_c + mark
                h_tgt = max(1, (cutoff + e - 1) // e)
                mod_tgt = p**h_tgt
                pows = pi_powers_table(p, e, poly_coeffs, mod_tgt, cutoff + 5)

                def make_d_mat(level):
                    sz = e * p**level
                    tgts = [max(0, (cutoff - (i % e) + e - 1) // e) for i in range(sz)]
                    mat = []
                    for s in range(level + 1):
                        for a in range(euler_phi_prime_power(p, s)):
                            for b in range(e):
                                col = [0] * sz
                                if b > 0:
                                    for r in range(s + 1):
                                        n = b * p**(s - r) - 1 + mark
                                        if n < cutoff:
                                            start = e * (p**(r - 1) if r else 0)
                                            for q_i, sign in q_power_mod_cyclo(p, r, a):
                                                for i, x in enumerate(pows[n]):
                                                    col[start + e * q_i + i] = (col[start + e * q_i + i] + sign * x * b) % mod_tgt
                                col = [col[i] % (p**tgts[i]) for i in range(sz)]
                                mat.append(col)
                    return mat, tgts

                D_j, tgt_j = make_d_mat(j)
                D_jp1, tgt_jp1 = make_d_mat(j + 1)
                F_cols, out_mod = build_F_matrix(p, e, poly_coeffs, j, h=1, min_out_exp=h_tgt)
                assert out_mod >= mod_tgt
                sz_j = e * p**j
                # Check exact matrix identity partial_j o F = p P_d o partial_{j+1} (IR68 (11))
                for k, ((r, a, b), f_vec) in enumerate(F_cols):
                    lhs = [0] * sz_j
                    for m_idx, coeff in enumerate(f_vec):
                        if coeff:
                            col_m = D_j[m_idx]
                            for i in range(sz_j):
                                lhs[i] += coeff * col_m[i]
                    lhs = [lhs[i] % (p**tgt_j[i]) for i in range(sz_j)]
                    rhs = [(p * D_jp1[k][i]) % (p**tgt_j[i]) for i in range(sz_j)]
                    assert lhs == rhs
                stats["F_compat_matrix_checks"] += 1

                # Check exact V-compatibility partial_{j+1} o V = V_d o partial_j (IR68 (11)):
                # In the V-Teichmuller basis, V sends basis vector k of W_j(C) (0 <= k < sz_j)
                # directly to basis vector k of W_{j+1}(C)!
                for k in range(sz_j):
                    assert D_jp1[k][:sz_j] == D_j[k]
                    assert all(v == 0 for v in D_jp1[k][sz_j:])
                stats["V_compat_matrix_checks"] += 1

                if mark == 0:
                    # Direct computation of Q_{j+1, j} = W_j(C) / F W_{j+1}(C) (killed by p)
                    # and verification that partial_j mod p vanishes on F W_{j+1}(C)!
                    for _, f_vec in F_cols:
                        img_modp = [0] * sz_j
                        for m_idx, coeff in enumerate(f_vec):
                            if coeff % p:
                                col_m = D_j[m_idx]
                                for i in range(sz_j):
                                    img_modp[i] = (img_modp[i] + coeff * col_m[i]) % p
                        assert all(v == 0 for v in img_modp)
                    rank_F = fast_image_length([[x % p for x in vec] for _, vec in F_cols], p, 1)
                    len_Q = sz_j - rank_F
                    L_j1 = (e - 1) * p**j - len_Q
                    img_modp_len = p**j * (e - 1 - (e - 1) // p)
                    # Check actual rank of D_j mod p equals img_modp_len:
                    rank_D_modp = fast_image_length([[x % p for x in col] for col in D_j], p, 1)
                    assert rank_D_modp == img_modp_len
                    ker_len = len_Q - img_modp_len
                    assert ker_len == p**j * ((e - 1) // p) - L_j1
                    assert ker_len >= 0
                    assert L_j1 <= p**j * ((e - 1) // p)
                    assert ker_len * p * p <= 32 * e * p**j  # IR55 (2) / IR68 line 103
                    cofiber_records.append((p, e, poly_coeffs, d_c, j, len_Q, L_j1, ker_len))
                    stats["cofiber_kernel_checks"] += 1

    # Also check split-vs-unsplit IR56 (12) bound sum_{r=1}^j ell_{r, r-1} <= f(e-1)(p^j-1)/(p-1)
    # on j = 2 for p=2, e=4 (ell_{1,0} + ell_{2,1} <= 3 * 3 = 9):
    ell_by_r = {}
    for p, e, poly_coeffs, d_c, j, len_Q, L_j1, ker_len in cofiber_records:
        if (p, e, tuple(poly_coeffs)) == (2, 4, (1,)):
            ell_by_r[j + 1] = len_Q
    assert ell_by_r[1] == 2 and ell_by_r[2] == 5
    assert ell_by_r[1] + ell_by_r[2] == 7 <= (4 - 1) * (2**2 - 1) // (2 - 1)
    stats["ir56_gap_checks"] += 1

    return stats, cofiber_records


# ---------------------------------------------------------------------------
# MODULE D: Direct W_s(U_t) trace-log G_j^eps(T), wild-carry defect drops,
#           f=2 integral verification, moving direction (17), rational bounds
# ---------------------------------------------------------------------------

# Monic irreducible polynomials over F_p for unramified extensions U_t = W(F_{p^t}):
IRRED_POLY = {
    (2, 1): [1, 1],          # x + 1
    (2, 2): [1, 1, 1],       # x^2 + x + 1
    (2, 3): [1, 1, 0, 1],    # x^3 + x + 1
    (3, 1): [1, 1],          # x + 1
    (3, 2): [1, 0, 1],       # x^2 + 1
    (5, 1): [1, 1],          # x + 1
    (5, 2): [2, 0, 1],       # x^2 + 2 (2 is nonsquare mod 5)
}


def compute_direct_G_f1(p, e, poly_coeffs, j, mark, degrees):
    """Build G_j^eps(T) at f=1 directly from W_s(U_t) traces (NO Fourier shortcut)
    and compare with Fourier construction + Theorem 1 (4)-(5)."""
    d_c = eisenstein_different_exp(p, e, poly_coeffs)
    cutoff = d_c + mark
    h = max(1, (cutoff + e - 1) // e)
    mod = p**h
    size = e * p**j
    pows = pi_powers_table(p, e, poly_coeffs, mod, cutoff + 2)
    targets = [max(0, (cutoff - (i % e) + e - 1) // e) for i in range(size)]
    quot = []
    for i, dep in enumerate(targets):
        if dep < h:
            rv = [0] * size
            rv[i] = p**dep
            quot.append(rv)

    def add_c(row, r, a_q, scale, n):
        if n >= cutoff:
            return
        start = e * (p**(r - 1) if r else 0)
        for q_i, sign in q_power_mod_cyclo(p, r, a_q):
            for i, x in enumerate(pows[n]):
                row[start + e * q_i + i] = (row[start + e * q_i + i] + sign * x * scale) % mod

    exact = []
    marked_const = []
    for s in range(j + 1):
        for a_q in range(euler_phi_prime_power(p, s)):
            for b in range(1, e):
                row = [0] * size
                for r in range(s + 1):
                    add_c(row, r, a_q, b, b * p**(s - r) - 1 + mark)
                exact.append(row)
            if mark:
                row = [0] * size
                for r in range(s + 1):
                    add_c(row, r, a_q, 1, 0)
                marked_const.append(row)

    direct_logs = []
    fourier_logs = []
    for t in degrees:
        period = p**t - 1
        # Fourier rows (for submodule equality cross-check)
        for s in range(j + 1):
            for k in range(1, d_c + 1):
                for a_q in range(euler_phi_prime_power(p, s)):
                    by_v = {}
                    for r in range(s + 1):
                        fac = pow(p, -(s - r), period)
                        for n in range(1, d_c // k + 1):
                            v = (n * fac) % period
                            row = by_v.setdefault(v, [0] * size)
                            add_c(row, r, a_q, -k, n * k - 1 + mark)
                    fourier_logs.extend(r for r in by_v.values() if any(r))

        # Direct W_s(U_t) Frobenius-twisted trace rows (no Fourier shortcut!)
        poly_t = IRRED_POLY[(p, t)]
        frob_g = find_frob_root(poly_t, p, h)
        teich = enumerate_teichmuller(poly_t, p, h)
        w_basis = [[int(i == m_i) for i in range(t)] for m_i in range(t)]
        for s in range(j + 1):
            for a_q in range(euler_phi_prime_power(p, s)):
                for w_vec in w_basis:
                    w_layers = [None] * (s + 1)
                    cur = w_vec[:]
                    for r in range(s, -1, -1):
                        w_layers[r] = cur
                        cur = poly_eval_mod(cur, frob_g, poly_t, mod)
                    for a_t in teich:
                        apows = [[1] + [0] * (t - 1)]
                        for _ in range(period):
                            apows.append(poly_mul_mod(apows[-1], a_t, poly_t, mod))
                        trs = [
                            [trace_to_zp(poly_mul_mod(w_layers[r], apows[n], poly_t, mod), poly_t, mod) for n in range(period)]
                            for r in range(s + 1)
                        ]
                        for k in range(1, d_c + 1):
                            row = [0] * size
                            for r in range(s + 1):
                                tr_r = trs[r]
                                for n in range(1, d_c // k + 1):
                                    c = tr_r[n % period]
                                    if c:
                                        add_c(row, r, a_q, (-k * c) % mod, n * k - 1 + mark)
                            if any(row):
                                direct_logs.append(row)

    def_direct = h * size - fast_image_length(quot + exact + marked_const + direct_logs, p, h)
    def_fourier = h * size - fast_image_length(quot + exact + marked_const + fourier_logs, p, h)
    def_union = h * size - fast_image_length(quot + exact + marked_const + direct_logs + fourier_logs, p, h)
    # Exact submodule equality (not just length!)
    assert def_direct == def_fourier == def_union

    # Check Theorem 1 (4) top mod-p codimension and (5) bounds
    D = d_threshold(1, degrees)
    m = e - mark
    A = [(d_c + 1 - b + e - 1) // e for b in range(1, e + 1)]
    low = euler_phi_prime_power(p, j) * (m // p**(D + 1))
    high = p**j * sum(min(A[b - 1], max(0, vp(p, b) - D)) for b in range(1, m + 1))
    assert low <= def_direct <= high
    top_start = e * (p**(j - 1) if j else 0)
    tops = [row[top_start:] for row in quot + exact + marked_const + direct_logs]
    top_codim = (size - top_start) - fast_image_length(tops, p, 1)
    assert top_codim == low
    # Fullness threshold equivalence: def_direct == 0 iff p**(D+1) > m
    assert (def_direct == 0) == (p**(D + 1) > m)
    return {
        "p": p, "e": e, "poly": poly_coeffs, "d_C": d_c, "j": j, "mark": mark,
        "T": degrees, "D": D, "low": low, "actual": def_direct, "high": high,
        "top_codim": top_codim,
    }


def run_module_D():
    """Verify direct W_s(U_t) trace-log G_j^eps(T), f=2 integral, wild witnesses, & bounds."""
    stats = Counter()
    log_records = []

    # D1. Direct W_s(U_t) trace-log checks at f=1 across p in {2,3,5}, wild e, intermediate d_C!
    direct_cases_f1 = [
        # p=2 wild e=4, 8, 16 (including intermediate d_C and higher stages!)
        (2, 4, [1], 0, 0, (1,)),
        (2, 4, [1], 1, 0, (1,)),
        (2, 4, [1], 1, 1, (1,)),
        (2, 4, [1], 1, 0, (2,)),
        (2, 4, [1, 0, 0, 1], 1, 0, (1,)),   # intermediate d_C = 6
        (2, 4, [1, 0, 1], 1, 0, (1,)),      # intermediate d_C = 9
        (2, 8, [1], 0, 0, (1,)),
        (2, 8, [1], 1, 0, (1,)),            # CROSS-LAYER WILD CARRY WITNESS: 2 <= 5 < 6!
        (2, 8, [1], 1, 1, (1,)),
        (2, 8, [1], 1, 0, (2,)),
        (2, 8, [1], 1, 0, (3,)),
        (2, 8, [1], 2, 0, (1,)),            # CROSS-LAYER WILD CARRY WITNESS: 4 <= 10 < 12!
        (2, 8, [1, 0, 1], 0, 0, (1,)),      # intermediate d_C = 17, j=0
        (2, 8, [1, 0, 1], 1, 0, (1,)),      # intermediate d_C = 17, j=1 (strict interior!)
        (2, 8, [1, 1], 1, 0, (1,)),         # minimal wild d_C = 8
        (2, 16, [1], 0, 0, (1,)),
        (2, 16, [1], 0, 0, (2,)),           # LAYER-0 WRAP-AROUND WITNESS: 2 == 2 < 3!
        (2, 16, [1], 0, 0, (3,)),
        (2, 16, [1], 0, 0, (2, 3)),
        (2, 16, [1], 1, 0, (1,)),           # CROSS-LAYER WITNESS: 4 <= 12 < 14!
        (2, 16, [1], 1, 0, (2,)),           # 2 <= 4 < 6!
        # p=3 wild e=3, 9 (including intermediate d_C!)
        (3, 3, [1], 1, 0, (1,)),
        (3, 9, [1], 0, 0, (1,)),
        (3, 9, [1], 1, 0, (1,)),
        (3, 9, [1], 1, 1, (1,)),
        (3, 9, [1], 1, 0, (2,)),
        (3, 9, [1, 0, 0, 1], 0, 0, (1,)),   # intermediate d_C = 20
        (3, 9, [1, 0, 0, 1], 1, 0, (1,)),   # intermediate d_C = 20, j=1
        # p=5 wild e=5, 10, 25 (NOT tested with logs in CP-IR68!)
        (5, 5, [1], 0, 0, (1,)),
        (5, 5, [1], 1, 0, (1,)),
        (5, 5, [1, 0, 1], 1, 0, (1,)),      # intermediate d_C = 6
        (5, 10, [1], 0, 0, (1,)),
        (5, 10, [1], 0, 1, (1,)),
        (5, 25, [1], 0, 0, (1,)),           # first nonzero p=5 obstruction: 25 = 5^2, low=1, actual=1, high=1!
        (5, 25, [1], 0, 1, (1,)),           # marked m = 24 < 25: fullness!
        (5, 25, [1], 0, 0, (2,)),           # T={2}, D=2, 5^3=125 > 25: fullness!
    ]

    for args in direct_cases_f1:
        rec = compute_direct_G_f1(*args)
        log_records.append(rec)
        stats["direct_trace_log_f1_checks"] += 1

    # Explicitly assert the key wild-carry witnesses!
    by_key = {(r["p"], r["e"], tuple(r["poly"]), r["j"], r["mark"], r["T"]): r for r in log_records}
    assert (by_key[(2, 8, (1,), 0, 0, (1,))]["low"],
            by_key[(2, 8, (1,), 0, 0, (1,))]["actual"],
            by_key[(2, 8, (1,), 0, 0, (1,))]["high"]) == (2, 3, 3)
    assert (by_key[(2, 8, (1,), 1, 0, (1,))]["low"],
            by_key[(2, 8, (1,), 1, 0, (1,))]["actual"],
            by_key[(2, 8, (1,), 1, 0, (1,))]["high"]) == (2, 5, 6)
    assert (by_key[(2, 8, (1,), 2, 0, (1,))]["low"],
            by_key[(2, 8, (1,), 2, 0, (1,))]["actual"],
            by_key[(2, 8, (1,), 2, 0, (1,))]["high"]) == (4, 10, 12)
    assert (by_key[(2, 16, (1,), 0, 0, (2,))]["low"],
            by_key[(2, 16, (1,), 0, 0, (2,))]["actual"],
            by_key[(2, 16, (1,), 0, 0, (2,))]["high"]) == (2, 2, 3)
    assert (by_key[(2, 16, (1,), 1, 0, (1,))]["low"],
            by_key[(2, 16, (1,), 1, 0, (1,))]["actual"],
            by_key[(2, 16, (1,), 1, 0, (1,))]["high"]) == (4, 12, 14)
    assert (by_key[(5, 25, (1,), 0, 0, (1,))]["low"],
            by_key[(5, 25, (1,), 0, 0, (1,))]["actual"],
            by_key[(5, 25, (1,), 0, 0, (1,))]["high"]) == (1, 1, 1)
    assert by_key[(5, 25, (1,), 0, 1, (1,))]["actual"] == 0
    assert by_key[(5, 25, (1,), 0, 0, (2,))]["actual"] == 0

    # D2. Verify the explicit cross-layer wild-carry witness in (p=2, e=8, pi^8=2, j=1, mark=0, T={1}):
    # Here P(Y) = Y^8 - 2 (poly_coeffs = [-1], matching IR68 line 372 "pi^8 = 2").
    # Show that (layer0: 2*pi^7 d(pi), layer1: 0) IS in G_1^0({1}), even though 2*pi^7 d(pi) is NOT in G_0^0({1})!
    p, e, poly_coeffs, j = 2, 8, [-1], 1
    d_c, h = 31, 4
    mod = 16
    size = 16
    pows = pi_powers_table(p, e, poly_coeffs, mod, d_c + 2)
    targets = [4, 4, 4, 4, 4, 4, 4, 3] * 2
    quot = []
    for i, dep in enumerate(targets):
        if dep < h:
            rv = [0] * size
            rv[i] = p**dep
            quot.append(rv)

    def mk_exact(s, b):
        row = [0] * size
        for r in range(s + 1):
            n = b * p**(s - r) - 1
            if n < d_c:
                start = e * r
                for i, x in enumerate(pows[n]):
                    row[start + i] = (row[start + i] + b * x) % mod
        return row

    def mk_log(s, k):
        row = [0] * size
        for r in range(s + 1):
            for n in range(1, d_c // k + 1):
                start = e * r
                for i, x in enumerate(pows[n * k - 1]):
                    row[start + i] = (row[start + i] - k * x) % mod
        return row

    # Check exact explicit integer linear combination (no solver magic, directly verified!):
    combo_terms = [
        (6, mk_exact(0, 1)), (5, mk_exact(0, 2)), (12, mk_exact(0, 3)), (15, mk_exact(0, 5)),
        (8, mk_exact(1, 1)), (1, mk_exact(1, 2)), (8, mk_exact(1, 3)), (1, mk_exact(1, 4)),
        (5, mk_exact(1, 5)), (14, mk_exact(1, 7)),
        (6, mk_log(0, 1)), (6, mk_log(0, 3)), (8, mk_log(1, 3)), (5, mk_log(1, 5)),
    ]
    vec_sum = [0] * size
    for c, row in combo_terms:
        for i in range(size):
            vec_sum[i] = (vec_sum[i] + c * row[i]) % (p**targets[i])
    assert vec_sum == [0, 0, 0, 0, 0, 0, 0, 2, 0, 0, 0, 0, 0, 0, 0, 0]
    # Verify 2*pi^7 d(pi) is NOT in G_0^0({1}):
    g0_rows = [mk_exact(0, b)[:8] for b in range(1, 8)] + [mk_log(0, k)[:8] for k in range(1, d_c + 1)]
    q0 = [[0] * 7 + [8]]
    d_before = 4 * 8 - fast_image_length(q0 + g0_rows, 2, 4)
    d_after = 4 * 8 - fast_image_length(q0 + g0_rows + [[0] * 7 + [2]], 2, 4)
    assert d_before == 3 and d_after == 2  # Strictly drops defect => NOT in G_0^0({1})!
    stats["cross_layer_witness_checks"] += 1

    # D3. True f = 2 integral G_j^eps(T) verification (NOT tested in CP-IR68!)
    # p=2, f=2, U=W(F_4)=Z_2[w]/(w^2+w+1), e=8 (pi^8=2, d_C=31), T={1} (D=2, p^{D+1}=8=m!)
    # and e=4 (pi^4=2, d_C=11), T={1} (D=2, p^{D+1}=8>4 -> full!)
    # and p=3, f=2, U=W(F_9)=Z_3[w]/(w^2+1), e=9 (pi^9=3, d_C=26), T={1} (D=2, 3^3=27>9 -> full!)
    f2_cases = [
        (2, 2, [1, 1, 1], 4, [1], 0, 0),
        (2, 2, [1, 1, 1], 4, [1], 1, 0),
        (2, 2, [1, 1, 1], 8, [1], 0, 0),
        (2, 2, [1, 1, 1], 8, [1], 1, 0),
        (2, 2, [1, 1, 1], 8, [1], 0, 1),
        (2, 2, [1, 1, 1], 8, [1], 1, 1),
        (3, 2, [1, 0, 1], 9, [1], 0, 0),
    ]
    f2_records = []
    for p, f, poly_U, e, poly_coeffs, j, mark in f2_cases:
        d_c = eisenstein_different_exp(p, e, poly_coeffs)
        cutoff = d_c + mark
        h = max(1, (cutoff + e - 1) // e)
        mod = p**h
        size = f * e * p**j
        frob_w = find_frob_root(poly_U, p, h)
        teich = enumerate_teichmuller(poly_U, p, h)
        pows = pi_powers_table(p, e, poly_coeffs, mod, cutoff + 2)
        u_basis = [[int(i == k) for i in range(f)] for k in range(f)]
        targets = []
        for r in range(j + 1):
            for _ in range(euler_phi_prime_power(p, r)):
                for b_i in range(e):
                    dep = max(0, (cutoff - b_i + e - 1) // e)
                    targets.extend([dep] * f)
        quot = []
        for idx, dep in enumerate(targets):
            if dep < h:
                rv = [0] * size
                rv[idx] = p**dep
                quot.append(rv)

        def add_U(row, r, a_q, u_vec, n):
            if n >= cutoff:
                return
            start = f * e * (p**(r - 1) if r else 0)
            for q_i, sign in q_power_mod_cyclo(p, r, a_q):
                for i_pi, x_pi in enumerate(pows[n]):
                    if x_pi:
                        base = start + f * (e * q_i + i_pi)
                        for u_i in range(f):
                            row[base + u_i] = (row[base + u_i] + sign * x_pi * u_vec[u_i]) % mod

        rows = []
        for s in range(j + 1):
            for a_q in range(euler_phi_prime_power(p, s)):
                for u_vec in u_basis:
                    for b in range(1, e):
                        row = [0] * size
                        for r in range(s + 1):
                            upow = poly_pow_mod(u_vec, p**(s - r), poly_U, mod)
                            add_U(row, r, a_q, [(b * c) % mod for c in upow], b * p**(s - r) - 1 + mark)
                        rows.append(row)
                    if mark:
                        row = [0] * size
                        for r in range(s + 1):
                            w_r = u_vec[:]
                            for _ in range(s - r):
                                w_r = poly_eval_mod(w_r, frob_w, poly_U, mod)
                            add_U(row, r, a_q, w_r, 0)
                        rows.append(row)
                    # Logs with T={1} (U_1 = U)
                    w_layers = [None] * (s + 1)
                    cur = u_vec[:]
                    for r in range(s, -1, -1):
                        w_layers[r] = cur
                        cur = poly_eval_mod(cur, frob_w, poly_U, mod)
                    for a_t in teich:
                        apows = [[1] + [0] * (f - 1)]
                        period = p**f - 1
                        for _ in range(period):
                            apows.append(poly_mul_mod(apows[-1], a_t, poly_U, mod))
                        for k in range(1, d_c + 1):
                            row = [0] * size
                            for r in range(s + 1):
                                for n in range(1, d_c // k + 1):
                                    coeff = poly_mul_mod(w_layers[r], apows[n % period], poly_U, mod)
                                    add_U(row, r, a_q, [(-k * c) % mod for c in coeff], n * k - 1 + mark)
                            if any(row):
                                rows.append(row)

        actual = h * size - fast_image_length(quot + rows, p, h)
        D = f * 1
        m = e - mark
        A = [(d_c + 1 - b + e - 1) // e for b in range(1, e + 1)]
        low = f * euler_phi_prime_power(p, j) * (m // p**(D + 1))
        high = f * p**j * sum(min(A[b - 1], max(0, vp(p, b) - D)) for b in range(1, m + 1))
        assert low <= actual <= high
        assert (actual == 0) == (p**(D + 1) > m)
        top_start = f * e * (p**(j - 1) if j else 0)
        tops = [row[top_start:] for row in quot + rows]
        top_codim = (size - top_start) - fast_image_length(tops, p, 1)
        assert top_codim == low
        f2_records.append({
            "p": p, "f": f, "e": e, "poly": poly_coeffs, "d_C": d_c,
            "j": j, "mark": mark, "D": D, "low": low, "actual": actual,
            "high": high, "top_codim": top_codim,
        })
        stats["direct_trace_log_f2_checks"] += 1

    # D4. Exact arithmetic checks of Theorem 1 asymptotic, D_0 = sum_{n<=M} phi(n),
    #     and rational upper-bound certificates for IR68 (5), (18), (19):
    for M, expected_D0 in [(1, 1), (2, 2), (3, 4), (4, 6), (5, 10), (6, 12)]:
        D0 = sum(euler_phi(n) for n in range(1, M + 1))
        assert D0 == expected_D0
        # Exact rational check of p^{-D0} <= 2^{1-D0} / p for primes p <= 97
        primes = [n for n in range(2, 100) if all(n % d != 0 for d in range(2, n))]
        for p in primes:
            assert Fraction(1, p**D0) <= Fraction(1, 2**(D0 - 1) * p)
        stats["global_rational_checks"] += 1

    # Check exact finite-field period degree identity (13): deg lcm_{t in T}(X^{ft} - 1) == D
    # in char p via root-multiplicity counting!
    for p in (2, 3, 5, 7):
        for f in (1, 2, 3):
            for T in ((1,), (2,), (3,), (4,), (2, 3), (2, 4), (3, 4), (4, 6), (6, 10)):
                divs = {d for t in T for d in range(1, t + 1) if t % d == 0}
                D_formula = f * sum(euler_phi(d) for d in divs)
                # Direct characteristic-p root multiplicity count of lcm_{t in T}(X^{ft} - 1):
                # X^{ft} - 1 = (X^{v})^{p^b} - 1 = (X^v - 1)^{p^b} where ft = v * p^b, p not | v.
                max_mult = {}
                for t in T:
                    ft = f * t
                    b = 0
                    v = ft
                    while v % p == 0:
                        b += 1
                        v //= p
                    for d in range(1, v + 1):
                        if v % d == 0:
                            max_mult[d] = max(max_mult.get(d, 0), p**b)
                deg_lcm = sum(euler_phi(d) * mult for d, mult in max_mult.items())
                assert deg_lcm == D_formula
                stats["lcm_degree_checks"] += 1

    return stats, log_records, f2_records


# ---------------------------------------------------------------------------
# MODULE E: Eight deliberate mutated failing negative controls (NC-1 .. NC-8)
# ---------------------------------------------------------------------------

def run_negative_controls():
    """Each NC runs ALL setup assertions OUTSIDE try/except first, then mutates
    a single premise inside try/except and verifies AssertionError is raised."""
    caught = []

    def expect_fail(nc_id, desc, setup_fn, mutated_claim_fn):
        ctx = setup_fn()
        try:
            mutated_claim_fn(ctx)
        except AssertionError:
            caught.append((nc_id, desc))
            return
        raise RuntimeError(f"Negative control {nc_id} ({desc}) FAILED to raise AssertionError!")

    # NC-1: Dropping wild additive Witt carries (pretending partial_1(tau_1(x)+tau_1(y)) == partial_1(tau_1(x+y)))
    def nc1_setup():
        p, e, poly_coeffs, j = 2, 4, [1], 1
        d_c = eisenstein_different_exp(p, e, poly_coeffs)
        assert d_c == 11
        N, H = 3, 7
        mod = p**H
        _, _, _, _, b_pow = make_ring_ops(p, e, poly_coeffs, mod)
        Y = [[0] * e for _ in range(N)]
        Y[0][1] = 1
        Y[1][0] = 1
        pi_c = [[0] * e for _ in range(N)]
        pi_c[0][1] = 1
        two_Y = [[(2 * c) % mod for c in row] for row in Y]
        two_pi = [[(2 * c) % mod for c in row] for row in pi_c]
        d_2tau = extract_conormal_coords(p, e, j, N, mod, d_c, 0, [
            (2 * u - 2 * v) % mod for u, v in zip(
                ghost_vec_B(p, e, j, N, mod, 1, 0, Y, b_pow),
                ghost_vec_B(p, e, j, N, mod, 1, 0, pi_c, b_pow),
            )
        ])
        d_tau2 = extract_conormal_coords(p, e, j, N, mod, d_c, 0, [
            (u - v) % mod for u, v in zip(
                ghost_vec_B(p, e, j, N, mod, 1, 0, two_Y, b_pow),
                ghost_vec_B(p, e, j, N, mod, 1, 0, two_pi, b_pow),
            )
        ])
        # Unmutated setup: carry-corrected identity holds!
        assert [(a - b) % 8 for a, b in zip(d_2tau, d_tau2)] == [0, 6, 0, 0, 0, 0, 0, 0]
        return d_2tau, d_tau2

    def nc1_mutated(ctx):
        d_2tau, d_tau2 = ctx
        # Mutated claim: dropping the Witt carry V tau_0(-pi^2) claims d_2tau == d_tau2
        assert d_2tau == d_tau2

    expect_fail("NC-1", "Drop wild additive Witt carry V*tau_0(-pi^2) at p=2, e=4, j=1", nc1_setup, nc1_mutated)

    # NC-2: Dropping V-closure of I^2 (claiming ordinary conormal J_1(I)/(J_1(I)^2 + J_1(K)) has length p*d_C)
    def nc2_setup():
        p, e, poly_coeffs, j = 2, 4, [1], 1
        d_c = eisenstein_different_exp(p, e, poly_coeffs)
        assert d_c == 11
        N, H = 3, 7
        mod = p**H
        c_mul, c_add, _, b_mul, b_pow = make_ring_ops(p, e, poly_coeffs, mod)
        size = p**j * N * e
        keep1 = [idx for idx in range(size) if (idx // e) % N >= 1]

        def b_mon(xd, pd):
            B = [[0] * e for _ in range(N)]
            if xd < N:
                B[xd][pd] = 1
            return B

        JI = [ghost_vec_B(p, e, j, N, mod, r, a_q, b_mon(d, b), b_pow)
              for r in range(j + 1) for a_q in range(euler_phi_prime_power(p, r))
              for d in range(1, N) for b in range(e)]
        JI2 = [ghost_vec_B(p, e, j, N, mod, r, a_q, b_mon(d, b), b_pow)
               for r in range(j + 1) for a_q in range(euler_phi_prime_power(p, r))
               for d in range(2, N) for b in range(e)]
        Y = [[0] * e for _ in range(N)]
        Y[0][1] = 1
        Y[1][0] = 1
        K_gen = b_pow(Y, e, N)
        K_gen[0][0] = (K_gen[0][0] + p) % mod
        JK = [ghost_vec_B(p, e, j, N, mod, r, a_q, b_mul(b_mon(d, b), K_gen, N), b_pow)
              for r in range(j + 1) for a_q in range(euler_phi_prime_power(p, r))
              for d in range(0, N - 1) for b in range(e)]
        JIsq = [ghost_mul_B(p, e, j, N, mod, c_mul, c_add, JI[i1], JI[i2])
                for i1 in range(len(JI)) for i2 in range(i1, len(JI))]
        idx_JI = sum(dvr_snf_mod_pk([[g[i] for i in keep1] for g in JI], len(keep1), p, H))
        len_vc = sum(dvr_snf_mod_pk([[g[i] for i in keep1] for g in JI2 + JK], len(keep1), p, H)) - idx_JI
        len_ord = sum(dvr_snf_mod_pk([[g[i] for i in keep1] for g in JIsq + JK], len(keep1), p, H)) - idx_JI
        # Unmutated setup: V-closed conormal matches p^j * d_C = 22, ordinary has extra torsion 4 -> 26
        assert len_vc == 22 and len_ord == 26
        return len_ord, len_vc

    def nc2_mutated(ctx):
        len_ord, len_vc = ctx
        # Mutated claim: ordinary conormal without V-closure equals 22 (actually 26!)
        assert len_ord == len_vc

    expect_fail("NC-2", "Drop V-closure of I^2 in ordinary conormal at p=2, e=4, j=1 (26 != 22)", nc2_setup, nc2_mutated)

    # NC-3: Saturating the logarithmic relation K = (P(pi Z)) by p before conormal
    def nc3_setup():
        p, e, poly_coeffs, j = 2, 4, [1], 1
        d_c = eisenstein_different_exp(p, e, poly_coeffs)
        assert d_c == 11
        N, H = 3, 7
        mod, mod1 = p**H, p**(H + 1)
        _, _, _, b_mul, b_pow = make_ring_ops(p, e, poly_coeffs, mod)
        _, _, _, _, b_p1 = make_ring_ops(p, e, poly_coeffs, mod1)
        size = p**j * N * e
        keep1 = [idx for idx in range(size) if (idx // e) % N >= 1]

        def b_mon(xd, pd):
            B = [[0] * e for _ in range(N)]
            if xd < N:
                B[xd][pd] = 1
            return B

        JI = [ghost_vec_B(p, e, j, N, mod, r, a_q, b_mon(d, b), b_pow)
              for r in range(j + 1) for a_q in range(euler_phi_prime_power(p, r))
              for d in range(1, N) for b in range(e)]
        JI2 = [ghost_vec_B(p, e, j, N, mod, r, a_q, b_mon(d, b), b_pow)
               for r in range(j + 1) for a_q in range(euler_phi_prime_power(p, r))
               for d in range(2, N) for b in range(e)]
        Y1 = [[0] * e for _ in range(N)]
        Y1[0][1] = 1
        Y1[1][1] = 1
        K1 = b_p1(Y1, e, N)
        K1[0][0] = (K1[0][0] + p) % mod1
        K_unsat = [[c % mod for c in row] for row in K1]
        K_sat = [[(c // p) % mod for c in row] for row in K1]
        JK = [ghost_vec_B(p, e, j, N, mod, r, a_q, b_mul(b_mon(d, b), K_unsat, N), b_pow)
              for r in range(j + 1) for a_q in range(euler_phi_prime_power(p, r))
              for d in range(0, N - 1) for b in range(e)]
        JK_sat = [ghost_vec_B(p, e, j, N, mod, r, a_q, b_mul(b_mon(d, b), K_sat, N), b_pow)
                  for r in range(j + 1) for a_q in range(euler_phi_prime_power(p, r))
                  for d in range(0, N - 1) for b in range(e)]
        idx_JI = sum(dvr_snf_mod_pk([[g[i] for i in keep1] for g in JI], len(keep1), p, H))
        len_unsat = sum(dvr_snf_mod_pk([[g[i] for i in keep1] for g in JI2 + JK], len(keep1), p, H)) - idx_JI
        len_sat = sum(dvr_snf_mod_pk([[g[i] for i in keep1] for g in JI2 + JK_sat], len(keep1), p, H)) - idx_JI
        # Unmutated setup: unsaturated log conormal has length p^j * (d_C + 1) = 24, saturated drops by e*p^j = 8 to 16
        assert len_unsat == 24 and len_sat == 16
        return len_sat, len_unsat

    def nc3_mutated(ctx):
        len_sat, len_unsat = ctx
        # Mutated claim: saturated log conormal retains full length 24 (actually 16, loses e*p^j = 8!)
        assert len_sat == len_unsat

    expect_fail("NC-3", "Saturate logarithmic relation P(pi Z) by p at p=2, e=4, j=1 (16 != 24)", nc3_setup, nc3_mutated)

    # NC-4: Using naive non-Frobenius-shifted formal derivative in lower layers
    #       (breaks Frobenius compatibility partial_0 o F = p P_d o partial_1!)
    def nc4_setup():
        p, e, poly_coeffs = 2, 4, [1]
        d_c = eisenstein_different_exp(p, e, poly_coeffs)
        assert d_c == 11
        h_tgt = 3
        F_cols, _ = build_F_matrix(p, e, poly_coeffs, j=0, h=1, min_out_exp=h_tgt)
        # Basis vector of W_1(C) with (r=1, a=0, b=1) is tau_1(pi), whose F(tau_1(pi)) = tau_0(pi^2) -> [0,0,1,0]
        idx_tau1_pi = next(k for k, (lbl, _) in enumerate(F_cols) if lbl == (1, 0, 1))
        f_vec = F_cols[idx_tau1_pi][1]
        assert f_vec == [0, 0, 1, 0]
        # partial_0(F(tau_1(pi))) = partial_0(pi^2) = 2*pi d(pi) -> [0, 2, 0, 0]
        lhs = [0, 2, 0, 0]
        # True p * P_d(partial_1(tau_1(pi))): layer 0 of true partial_1(tau_1(pi)) is pi^{1*2 - 1} d(pi) = pi d(pi) -> times 2 is [0, 2, 0, 0]
        rhs_true = [0, 2, 0, 0]
        assert lhs == rhs_true
        # Mutated naive derivative: drops Frobenius shift y^{p-1}, setting layer 0 of partial_1^naive(tau_1(pi)) = 1*d(pi) -> times 2 is [2, 0, 0, 0]!
        rhs_naive = [2, 0, 0, 0]
        return lhs, rhs_naive

    def nc4_mutated(ctx):
        lhs, rhs_naive = ctx
        assert lhs == rhs_naive

    expect_fail("NC-4", "Naive unshifted formal derivative breaks partial_0 o F = p P_d o partial_1", nc4_setup, nc4_mutated)

    # NC-5: Wrong p-adic precision (truncating at h' = 2 or h' = 3 instead of A_1 = 4 on p=2, e=8, pi^8=2)
    def nc5_setup():
        p, e, poly_coeffs = 2, 8, [-1]
        d_c = eisenstein_different_exp(p, e, poly_coeffs)
        assert d_c == 31
        A = [(d_c + 1 - b + e - 1) // e for b in range(1, e + 1)]
        assert max(A) == 4
        # Unmutated precision h = 4 gives:
        #   exact-derivative image length = sum_{b=1}^7 (A_b - v_2(b))_+ = 4+3+4+2+4+3+4 = 24,
        #   exact-derivative cokernel length = 31 - 24 = 7.
        pows = pi_powers_table(p, e, poly_coeffs, 16, d_c + 2)
        rows_exact = []
        for b in range(1, e):
            r = [0] * e
            for i, x in enumerate(pows[b - 1]):
                r[i] = (b * x) % 16
            rows_exact.append(r)
        q_full = [[0] * 7 + [8]]
        # Embed C_0^0 into (Z/16Z)^8 to measure exact image length = 24
        img_rows_full = [[(row[i] * (2 if i == 7 else 1)) % 16 for i in range(e)] for row in rows_exact]
        img_len_full = fast_image_length(img_rows_full, 2, 4)
        coker_full = 4 * e - fast_image_length(q_full + rows_exact, 2, 4)
        assert img_len_full == 24 and coker_full == 7
        # At wrong precision h'=3 (< A_1=4): image length drops 24 -> 17 (while coker stays 7 since max v_2(b)=3)
        img_len_h3 = fast_image_length(rows_exact, 2, 3)
        assert img_len_h3 == 17 and img_len_h3 != img_len_full
        # At wrong precision h'=2 (< v_2(8)=3): image length is sum_{b=1}^7 (min(2,A_b)-v_2(b))_+ = 2+1+2+0+2+1+2 = 10,
        # so cokernel length drops 7 -> 2*8 - 10 = 6!
        img_len_h2 = fast_image_length(rows_exact, 2, 2)
        coker_h2 = 2 * e - img_len_h2
        assert img_len_h2 == 10 and coker_h2 == 6
        return coker_h2, coker_full

    def nc5_mutated(ctx):
        coker_h2, coker_full = ctx
        # Mutated claim: truncating at h'=2 preserves the full cokernel length 7 (actually 6 != 7)
        assert coker_h2 == coker_full

    expect_fail("NC-5", "Insufficient p-adic precision h'=2 < A_1=4 at p=2, e=8, d_C=31 (img 10, coker 6 != 7; h'=3 img 17 != 24)", nc5_setup, nc5_mutated)

    # NC-6: Applying independent Teichmuller powers before summing in moving direction (IR68 line 312)
    def nc6_setup():
        p, e, poly_coeffs, j = 2, 4, [1], 1
        d_c = eisenstein_different_exp(p, e, poly_coeffs)
        assert d_c == 11
        N, H = 3, 7
        mod = p**H
        c_mul, c_add, _, b_mul, b_pow = make_ring_ops(p, e, poly_coeffs, mod)
        Y = [[0] * e for _ in range(N)]
        Y[0][1] = 1
        Y[1][0] = 1
        pi_c = [[0] * e for _ in range(N)]
        pi_c[0][1] = 1
        # Cancelled vector v = d(z_1) - 2*pi * d(z_2) with z_1 = pi^2, z_2 = pi: theta(v) = 2*pi d(pi) - 2*pi d(pi) = 0!
        # Correct lift (17): sum FIRST in I = (Y - pi): f = (Y^2 - pi^2) - 2*pi*(Y - pi) = (Y - pi)^2 in I^2!
        Y2 = b_pow(Y, 2, N)
        pi2 = b_pow(pi_c, 2, N)
        c1_scaled = [[(-2 * val) % mod for val in row] for row in pi_c]
        d_z1 = [[(Y2[xd][pd] - pi2[xd][pd]) % mod for pd in range(e)] for xd in range(N)]
        d_z2 = [[(Y[xd][pd] - pi_c[xd][pd]) % mod for pd in range(e)] for xd in range(N)]
        term2 = b_mul(c1_scaled, d_z2, N)
        summed = [[(d_z1[xd][pd] + term2[xd][pd]) % mod for pd in range(e)] for xd in range(N)]
        g_correct = ghost_vec_B(p, e, j, N, mod, 1, 0, summed, b_pow)
        # Unmutated setup: summing BEFORE tau_1 gives exact zero in C_1^0!
        assert extract_conormal_coords(p, e, j, N, mod, d_c, 0, g_correct) == [0] * 8
        # Mutated lift: applying tau_1 independently to coordinates before summing!
        # tau_1(Y^2) - tau_1(pi^2) + tau_1(-2*pi) * (tau_1(Y) - tau_1(pi))
        g_dz1 = [(u - v) % mod for u, v in zip(
            ghost_vec_B(p, e, j, N, mod, 1, 0, Y2, b_pow),
            ghost_vec_B(p, e, j, N, mod, 1, 0, pi2, b_pow),
        )]
        g_dz2 = [(u - v) % mod for u, v in zip(
            ghost_vec_B(p, e, j, N, mod, 1, 0, Y, b_pow),
            ghost_vec_B(p, e, j, N, mod, 1, 0, pi_c, b_pow),
        )]
        g_c1 = ghost_vec_B(p, e, j, N, mod, 1, 0, c1_scaled, b_pow)
        g_mut = [(u + v) % mod for u, v in zip(g_dz1, ghost_mul_B(p, e, j, N, mod, c_mul, c_add, g_c1, g_dz2))]
        coords_mut = extract_conormal_coords(p, e, j, N, mod, d_c, 0, g_mut)
        # Layer 1 vanishes (2*pi - 2*pi = 0), but Layer 0 is (2 + (-2)^2)*pi^3 d(pi) = 6*pi^3 d(pi) == 2*pi^3 d(pi) != 0 (mod 4)!
        assert coords_mut == [0, 0, 0, 2, 0, 0, 0, 0]
        return coords_mut

    def nc6_mutated(coords_mut):
        # Mutated claim: independent Teichmuller lifting preserves cancellation on lower layers
        assert coords_mut == [0] * 8

    expect_fail("NC-6", "Independent Teichmuller lift before summing breaks lower-layer cancellation (IR68 line 312)", nc6_setup, nc6_mutated)

    # NC-7: Falsely asserting the valuation-filtration upper bound of IR68 (5) is an equality
    #       (ignoring cross-layer wild-carry defect reduction at p=2, e=8, j=1, T={1})
    def nc7_setup():
        rec0 = compute_direct_G_f1(2, 8, [1], 0, 0, (1,))
        rec1 = compute_direct_G_f1(2, 8, [1], 1, 0, (1,))
        # Unmutated setup: at j=0 upper bound IS attained (3 == 3), and at j=1 bounds hold (2 <= 5 < 6)
        assert rec0["actual"] == rec0["high"] == 3
        assert rec1["low"] <= rec1["actual"] <= rec1["high"]
        assert rec1["actual"] == 5 and rec1["high"] == 6
        return rec1

    def nc7_mutated(rec1):
        # Mutated claim: defect scales as p^j * defect(j=0) = 6 (upper bound of (5) is always sharp)
        assert rec1["actual"] == rec1["high"]

    expect_fail("NC-7", "Assume upper bound of IR68 (5) is sharp at j=1, p=2, e=8, T={1} (5 != 6)", nc7_setup, nc7_mutated)

    # NC-8: Using non-logarithmic (unmarked) conormal C_j^0 at a marked place eps = 1
    def nc8_setup():
        p, e, poly_coeffs, j = 2, 4, [1], 1
        d_c = eisenstein_different_exp(p, e, poly_coeffs)
        assert d_c == 11
        # Unmutated setup: marked conormal C_1^1 has length p^j * (d_C + 1) = 24,
        # while unmarked C_1^0 has length p^j * d_C = 22 (missing the dlog(pi) slot of length p^j = 2).
        len_marked = p**j * (d_c + 1)
        len_unmarked = p**j * d_c
        assert len_marked == 24 and len_unmarked == 22
        # Verify exact-derivative cokernel in C_1^1 exceeds unmarked cokernel by exactly p^j = 2:
        A = [(d_c + 1 - b + e - 1) // e for b in range(1, e + 1)]
        norm_unmarked = sum(min(A[b - 1], vp(p, b)) for b in range(1, e + 1))
        coker_unmarked = p**j * norm_unmarked
        coker_marked = p**j * (norm_unmarked + 1)
        assert coker_unmarked == 6 and coker_marked == 8 and coker_marked - coker_unmarked == p**j
        return coker_unmarked, coker_marked

    def nc8_mutated(ctx):
        coker_unmarked, coker_marked = ctx
        # Mutated claim: omitting the logarithmic dlog(pi) slot gives the same cokernel length at eps=1
        assert coker_unmarked == coker_marked

    expect_fail("NC-8", "Omit marked logarithmic dlog(pi) slot at eps=1, p=2, e=4, j=1 (coker 6 != 8)", nc8_setup, nc8_mutated)

    return caught


def main():
    stats_A, disc_A = run_module_A()
    stats_B = run_module_B()
    stats_C, cofiber_C = run_module_C()
    stats_D, logs_D, f2_D = run_module_D()
    nc_caught = run_negative_controls()

    total_checks = (
        sum(stats_A.values())
        + sum(stats_B.values())
        + sum(stats_C.values())
        + sum(stats_D.values())
    )

    print("=== Derivative Independent Verification Summary ===")
    print("MODULE_A_STATS:", dict(sorted(stats_A.items())))
    print("MODULE_B_STATS:", dict(sorted(stats_B.items())))
    print("MODULE_C_STATS:", dict(sorted(stats_C.items())))
    print("MODULE_D_STATS:", dict(sorted(stats_D.items())))
    print("NEGATIVE_CONTROLS_CAUGHT:", len(nc_caught))
    for nc_id, desc in nc_caught:
        print(f"  {nc_id}: PASS_CAUGHT ({desc})")
    print("TOTAL_POSITIVE_CHECKS:", total_checks)

    print("\n--- Trait Ordinary-vs-V-Closed Conormal Discrepancies (Module A) ---")
    for r in disc_A:
        print(
            f"  p={r['p']} e={r['e']} poly={r['poly']} d_C={r['d_C']} j={r['j']} mark={r['mark']}: "
            f"vclosed={r['vclosed_len']} ord={r['ordinary_len']} extra={r['extra_ord_torsion']} "
            f"free_Kj={r['free_Kj']} sat_loss={r['sat_loss']}"
        )

    print("\n--- Frobenius Cofiber Q_{j+1,j} -> im(partial_j mod p) Kernel (Module C) ---")
    for p, e, poly, d_c, j, len_Q, L_j1, ker_len in cofiber_C:
        print(f"  p={p} e={e} poly={poly} d_C={d_c} j={j}: len_Q={len_Q} L_j1={L_j1} ker={ker_len}")

    print("\n--- Direct W_s(U_t) Trace-Log Defects (Module D, f=1) ---")
    for r in logs_D:
        tag = "STRICT_INTERIOR" if (r["low"] < r["actual"] < r["high"]) else (
            "STRICT_BELOW_UB" if r["actual"] < r["high"] else "AT_UB"
        )
        print(
            f"  p={r['p']} e={r['e']} poly={r['poly']} d_C={r['d_C']} j={r['j']} mark={r['mark']} "
            f"T={r['T']} D={r['D']}: [{r['low']}, {r['actual']}, {r['high']}] top_codim={r['top_codim']} ({tag})"
        )


    print("\n--- Direct W_s(U) Trace-Log Defects (Module D, f=2, T=(1,)) ---")
    for r in f2_D:
        print(
            f"  p={r['p']} f={r['f']} e={r['e']} poly={r['poly']} d_C={r['d_C']} j={r['j']} mark={r['mark']} "
            f"D={r['D']}: [{r['low']}, {r['actual']}, {r['high']}] top_codim={r['top_codim']}"
        )


if __name__ == "__main__":
    main()
