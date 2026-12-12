"""Independent exact integer Smith Normal Form verification of finite integral
cyclotomic gluing at arbitrary thickness (Gluing / F0.3).

Uses Python standard library exact integer arithmetic ONLY (int, math,
itertools, fractions; zero floats, zero sympy, zero third-party packages).
"""

import itertools
import math
from fractions import Fraction


# ---------------------------------------------------------------------------
# Exact integer polynomial arithmetic (ascending degree: c_0 + c_1 q + ...)
# ---------------------------------------------------------------------------

def poly_trim(p):
    out = list(p)
    while out and out[-1] == 0:
        out.pop()
    return out


def poly_add(a, b):
    n = max(len(a), len(b))
    out = [0] * n
    for i in range(len(a)):
        out[i] += a[i]
    for i in range(len(b)):
        out[i] += b[i]
    return poly_trim(out)


def poly_sub(a, b):
    n = max(len(a), len(b))
    out = [0] * n
    for i in range(len(a)):
        out[i] += a[i]
    for i in range(len(b)):
        out[i] -= b[i]
    return poly_trim(out)


def poly_mul(a, b):
    a = poly_trim(a)
    b = poly_trim(b)
    if not a or not b:
        return []
    out = [0] * (len(a) + len(b) - 1)
    for i, ai in enumerate(a):
        if ai:
            for j, bj in enumerate(b):
                if bj:
                    out[i + j] += ai * bj
    return poly_trim(out)


def poly_pow(a, e):
    assert e >= 0
    out = [1]
    base = poly_trim(a)
    exp = e
    while exp > 0:
        if exp & 1:
            out = poly_mul(out, base)
        exp >>= 1
        if exp:
            base = poly_mul(base, base)
    return out


def poly_divmod_monic(a, b):
    """Exact polynomial division in Z[q] by monic b."""
    b = poly_trim(b)
    assert b and b[-1] == 1, "Divisor must be monic"
    rem = poly_trim(a)
    db = len(b) - 1
    if len(rem) < len(b):
        return [], rem
    q = [0] * (len(rem) - db)
    for i in range(len(rem) - 1, db - 1, -1):
        coeff = rem[i]
        if coeff:
            q[i - db] = coeff
            for j in range(db + 1):
                rem[i - db + j] -= coeff * b[j]
    q = poly_trim(q)
    rem = poly_trim(rem)
    assert len(rem) <= db
    assert poly_add(poly_mul(q, b), rem) == poly_trim(a)
    return q, rem


def poly_deriv(p):
    if len(p) <= 1:
        return []
    return poly_trim([i * p[i] for i in range(1, len(p))])


def poly_monomial(deg):
    return [0] * deg + [1]


def poly_pad(p, length):
    assert len(p) <= length
    return list(p) + [0] * (length - len(p))


def poly_is_divisible_by_int(p, m):
    return all(c % m == 0 for c in p)


# ---------------------------------------------------------------------------
# Cyclotomic polynomials and Euler totient
# ---------------------------------------------------------------------------

def is_prime(n):
    if n < 2:
        return False
    d = 2
    while d * d <= n:
        if n % d == 0:
            return False
        d += 1
    return True


def euler_phi(n):
    assert n >= 1
    res = n
    x = n
    d = 2
    while d * d <= x:
        if x % d == 0:
            while x % d == 0:
                x //= d
            res = res // d * (d - 1)
        d += 1
    if x > 1:
        res = res // x * (x - 1)
    return res


def layer_degree(p, r):
    assert is_prime(p) and r >= 0
    return 1 if r == 0 else (p - 1) * (p ** (r - 1))


def cyclotomic_prime_power(p, r):
    """f_0(q) = q - 1; f_r(q) = Phi_{p^r}(q) = sum_{j=0}^{p-1} q^{j p^{r-1}}."""
    assert is_prime(p) and r >= 0
    if r == 0:
        return [-1, 1]
    step = p ** (r - 1)
    out = [0] * ((p - 1) * step + 1)
    for j in range(p):
        out[j * step] = 1
    return out


_CYCLO_CACHE = {}


def cyclotomic_poly(n):
    """General n-th cyclotomic polynomial Phi_n(q) via exact monic division."""
    assert n >= 1
    if n in _CYCLO_CACHE:
        return list(_CYCLO_CACHE[n])
    prod = [1]
    for d in range(1, n):
        if n % d == 0:
            prod = poly_mul(prod, cyclotomic_poly(d))
    qn_minus_1 = [-1] + [0] * (n - 1) + [1]
    phi_n, rem = poly_divmod_monic(qn_minus_1, prod)
    assert rem == [], f"Division remainder nonzero for Phi_{n}"
    assert len(phi_n) - 1 == euler_phi(n)
    _CYCLO_CACHE[n] = tuple(phi_n)
    return phi_n


def vp(n, p):
    """Exact p-adic valuation of nonzero integer n."""
    assert n != 0 and is_prime(p)
    n = abs(n)
    e = 0
    while n % p == 0:
        n //= p
        e += 1
    return e


# ---------------------------------------------------------------------------
# Exact integer linear algebra: matrix multiply, Bareiss det, certified Z-SNF
# ---------------------------------------------------------------------------

def mat_identity(n):
    return [[1 if i == j else 0 for j in range(n)] for i in range(n)]


def mat_mul(A, B):
    m = len(A)
    k = len(B)
    n = len(B[0]) if B else 0
    assert (not A and k == 0) or len(A[0]) == k
    out = [[0] * n for _ in range(m)]
    for i in range(m):
        Ai = A[i]
        Oi = out[i]
        for t in range(k):
            a_it = Ai[t]
            if a_it:
                Bt = B[t]
                for j in range(n):
                    if Bt[j]:
                        Oi[j] += a_it * Bt[j]
    return out


def mat_vec_mul(A, v):
    return [sum(a * b for a, b in zip(row, v)) for row in A]


def nearest_int_div(num, den):
    """Exact integer quotient closest to num/den (den > 0), zero floats."""
    assert den > 0
    if num >= 0:
        return (2 * num + den) // (2 * den)
    return -((2 * (-num) + den) // (2 * den))


def bareiss_det(M):
    """Exact fraction-free Bareiss determinant of a square integer matrix."""
    n = len(M)
    if n == 0:
        return 1
    for row in M:
        assert len(row) == n
    A = [list(row) for row in M]
    sign = 1
    prev = 1
    for k in range(n - 1):
        piv = None
        for i in range(k, n):
            if A[i][k] != 0:
                piv = i
                break
        if piv is None:
            return 0
        if piv != k:
            A[k], A[piv] = A[piv], A[k]
            sign = -sign
        p = A[k][k]
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                num = p * A[i][j] - A[i][k] * A[k][j]
                assert num % prev == 0
                A[i][j] = num // prev
            A[i][k] = 0
        prev = p
    return sign * A[n - 1][n - 1]


def smith_normal_form_Z(M, verify=True):
    """Compute certified Z-Smith Normal Form: U * M * V = D.

    Returns (U, D, V, U_inv, V_inv, diag) with:
      - U, U_inv in GL_m(Z), U * U_inv == I_m
      - V, V_inv in GL_n(Z), V * V_inv == I_n
      - U * M * V == D diagonal, diag = [d_1, ..., d_r] with d_i > 0, d_i | d_{i+1}.
    """
    m = len(M)
    n = len(M[0]) if m else 0
    A = [list(row) for row in M]
    U = mat_identity(m)
    U_inv = mat_identity(m)
    V = mat_identity(n)
    V_inv = mat_identity(n)

    def swap_rows(i, j):
        if i == j:
            return
        A[i], A[j] = A[j], A[i]
        U[i], U[j] = U[j], U[i]
        for r in range(m):
            U_inv[r][i], U_inv[r][j] = U_inv[r][j], U_inv[r][i]

    def negate_row(i):
        A[i] = [-x for x in A[i]]
        U[i] = [-x for x in U[i]]
        for r in range(m):
            U_inv[r][i] = -U_inv[r][i]

    def add_row(src, dst, c):
        if c == 0:
            return
        As, Ad = A[src], A[dst]
        for col in range(n):
            if As[col]:
                Ad[col] += c * As[col]
        Us, Ud = U[src], U[dst]
        for col in range(m):
            if Us[col]:
                Ud[col] += c * Us[col]
        for r in range(m):
            v = U_inv[r][dst]
            if v:
                U_inv[r][src] -= c * v

    def swap_cols(i, j):
        if i == j:
            return
        for r in range(m):
            A[r][i], A[r][j] = A[r][j], A[r][i]
        for r in range(n):
            V[r][i], V[r][j] = V[r][j], V[r][i]
        V_inv[i], V_inv[j] = V_inv[j], V_inv[i]

    def negate_col(i):
        for r in range(m):
            A[r][i] = -A[r][i]
        for r in range(n):
            V[r][i] = -V[r][i]
        V_inv[i] = [-x for x in V_inv[i]]

    def add_col(src, dst, c):
        if c == 0:
            return
        for r in range(m):
            v = A[r][src]
            if v:
                A[r][dst] += c * v
        for r in range(n):
            v = V[r][src]
            if v:
                V[r][dst] += c * v
        Vs, Vd = V_inv[src], V_inv[dst]
        for col in range(n):
            if Vd[col]:
                Vs[col] -= c * Vd[col]

    limit = min(m, n)
    for k in range(limit):
        while True:
            # Find smallest nonzero |A[i][j]| in trailing submatrix (i>=k, j>=k)
            best_val = None
            best_pos = None
            for i in range(k, m):
                Ai = A[i]
                for j in range(k, n):
                    val = abs(Ai[j])
                    if val != 0 and (best_val is None or val < best_val):
                        best_val = val
                        best_pos = (i, j)
                        if val == 1:
                            break
                if best_val == 1:
                    break
            if best_pos is None:
                break
            swap_rows(k, best_pos[0])
            swap_cols(k, best_pos[1])
            if A[k][k] < 0:
                negate_row(k)

            # Clear column k and row k using nearest-integer Euclidean steps
            while True:
                p = A[k][k]
                # Reduce column k
                shrunk = False
                for i in range(k + 1, m):
                    if A[i][k] != 0:
                        q = nearest_int_div(A[i][k], p)
                        add_row(k, i, -q)
                        if A[i][k] != 0:
                            swap_rows(k, i)
                            if A[k][k] < 0:
                                negate_row(k)
                            shrunk = True
                            break
                if shrunk:
                    continue
                # Reduce row k
                for j in range(k + 1, n):
                    if A[k][j] != 0:
                        q = nearest_int_div(A[k][j], p)
                        add_col(k, j, -q)
                        if A[k][j] != 0:
                            swap_cols(k, j)
                            if A[k][k] < 0:
                                negate_col(k)
                            shrunk = True
                            break
                if shrunk:
                    continue
                break

            # Verify divisibility of trailing submatrix by A[k][k]
            p = A[k][k]
            bad_row = None
            for i in range(k + 1, m):
                Ai = A[i]
                for j in range(k + 1, n):
                    if Ai[j] % p != 0:
                        bad_row = i
                        break
                if bad_row is not None:
                    break
            if bad_row is None:
                break
            add_row(bad_row, k, 1)

    diag = []
    for k in range(limit):
        if A[k][k] != 0:
            assert A[k][k] > 0
            diag.append(A[k][k])
        else:
            break

    if verify:
        assert mat_mul(U, U_inv) == mat_identity(m)
        assert mat_mul(V, V_inv) == mat_identity(n)
        assert mat_mul(mat_mul(U, M), V) == A
        for i in range(m):
            for j in range(n):
                if i != j:
                    assert A[i][j] == 0
        for idx in range(len(diag) - 1):
            assert diag[idx + 1] % diag[idx] == 0
        for idx in range(len(diag), limit):
            assert A[idx][idx] == 0

    return U, A, V, U_inv, V_inv, diag


def non_unit_invariants(diag):
    return tuple(d for d in diag if d > 1)


def diag_product(diag):
    out = 1
    for d in diag:
        out *= d
    return out


# ---------------------------------------------------------------------------
# Gluing, multiplication, and Taylor embedding matrices
# ---------------------------------------------------------------------------

def gluing_matrix(polys):
    """Matrix of A/(prod P_i) -> bigoplus A/(P_i) in monomial bases."""
    degs = [len(P) - 1 for P in polys]
    total = sum(degs)
    cols = []
    for j in range(total):
        mon = poly_monomial(j)
        col = []
        for P, d in zip(polys, degs):
            _, rem = poly_divmod_monic(mon, P)
            col.extend(poly_pad(rem, d))
        cols.append(col)
    # Transpose columns into rows
    M = [[cols[c][r] for c in range(total)] for r in range(total)]
    # Verify prod(P_i) lies in kernel of the reduction map
    prod_P = [1]
    for P in polys:
        prod_P = poly_mul(prod_P, P)
    assert len(prod_P) - 1 == total
    for P in polys:
        _, rem = poly_divmod_monic(prod_P, P)
        assert rem == []
    return M


def mul_mod_matrix(F, G):
    """Matrix of multiplication by G on A/(F) in monomial basis."""
    d = len(F) - 1
    cols = []
    for j in range(d):
        _, rem = poly_divmod_monic(poly_mul(poly_monomial(j), G), F)
        cols.append(poly_pad(rem, d))
    return [[cols[c][r] for c in range(d)] for r in range(d)]


def taylor_embedding_matrix(m, a):
    """Matrix of tau_{m,a}: Z[q]/(Phi_m^a) -> Z[zeta_m][u]/(u^a), q -> zeta_m(1 - u).

    Basis of domain: 1, q, ..., q^{a*phi(m)-1}.
    Basis of codomain: {zeta_m^k u^l : 0 <= l < a, 0 <= k < phi(m)}.
    """
    phi_m = cyclotomic_poly(m)
    deg = len(phi_m) - 1
    total = a * deg
    cols = []
    for j in range(total):
        _, zeta_pow = poly_divmod_monic(poly_monomial(j), phi_m)
        zeta_vec = poly_pad(zeta_pow, deg)
        col = []
        for ell in range(a):
            c = math.comb(j, ell) * (-1 if (ell & 1) else 1)
            col.extend([c * z for z in zeta_vec])
        cols.append(col)
    return [[cols[c][r] for c in range(total)] for r in range(total)]


def gswz_direct_matrix(N):
    """Matrix of iota^N: Z[q]/((q;q)_{N-1}) -> bigoplus_{m=1}^{N-1} Z[zeta_m][u]/(u^{(N-1)//m}).

    Domain basis: 1, q, ..., q^{D-1} where D = N(N-1)/2 = deg((q;q)_{N-1}).
    Codomain basis: for each m=1..N-1, {zeta_m^k u^l : 0 <= l < (N-1)//m, 0 <= k < phi(m)}.
    """
    D = N * (N - 1) // 2
    exps = [(m, (N - 1) // m) for m in range(1, N)]
    assert sum(euler_phi(m) * a for m, a in exps) == D
    cols = []
    for j in range(D):
        col = []
        for m, a in exps:
            phi_m = cyclotomic_poly(m)
            deg = len(phi_m) - 1
            _, zeta_pow = poly_divmod_monic(poly_monomial(j), phi_m)
            zeta_vec = poly_pad(zeta_pow, deg)
            for ell in range(a):
                c = math.comb(j, ell) * (-1 if (ell & 1) else 1)
                col.extend([c * z for z in zeta_vec])
        cols.append(col)
    return [[cols[c][r] for c in range(D)] for r in range(D)]


# ---------------------------------------------------------------------------
# Theoretical predictions (Theorem C3c, sharp overlap criterion, Dedekind SNF)
# ---------------------------------------------------------------------------

def expected_c3c_exponent(p, layers):
    """Exact exponent sum_{i<j} a_i a_j d_{r_i} after sorting layers by r."""
    sorted_layers = sorted(layers, key=lambda x: x[0])
    for idx in range(len(sorted_layers) - 1):
        assert sorted_layers[idx][0] < sorted_layers[idx + 1][0], "Layers must be distinct"
    for r, a in sorted_layers:
        assert r >= 0 and a >= 1
    exp = 0
    for i, (r, a) in enumerate(sorted_layers):
        dr = layer_degree(p, r)
        for s, b in sorted_layers[i + 1:]:
            exp += a * b * dr
    return exp


def expected_c3c_index(p, layers):
    return p ** expected_c3c_exponent(p, layers)


def naive_mod_pb_criterion(p, r, s, a, b):
    """Exact IFF condition for (f_r^a, f_s^b) == (f_r^a, p^b) (0 <= r < s)."""
    assert 0 <= r < s and a >= 1 and b >= 1
    k = layer_degree(p, s) // layer_degree(p, r)
    assert layer_degree(p, s) == k * layer_degree(p, r)
    max_j = (a - 1) // k
    for j in range(1, max_j + 1):
        c = math.comb(b, j)
        if c == 0 or vp(c, p) < j:
            return False
    return True


def expected_dedekind_snf(p, ds, M):
    """Non-unit invariant factors of Z[zeta_{p^s}] / p_s^M."""
    q0, r0 = divmod(M, ds)
    factors = []
    if q0 > 0:
        factors.extend([p ** q0] * (ds - r0))
    if r0 > 0:
        factors.extend([p ** (q0 + 1)] * r0)
    return tuple(sorted(factors))


def verify_gluing_case(p, layers, counters):
    """Verify exact SNF, Bareiss det, and C3c index for a single-prime layer list."""
    polys = [poly_pow(cyclotomic_prime_power(p, r), a) for r, a in layers]
    M = gluing_matrix(polys)
    dim = len(M)
    U, D, V, U_inv, V_inv, diag = smith_normal_form_Z(M, verify=True)
    counters["snf_matrices"] += 1
    assert len(diag) == dim, "Gluing map must be injective (full rank)"
    snf_index = diag_product(diag)
    bdet = abs(bareiss_det(M))
    assert snf_index == bdet
    pred_exp = expected_c3c_exponent(p, layers)
    pred_index = p ** pred_exp
    assert snf_index == pred_index, (p, layers, snf_index, pred_index)
    # Every invariant factor must be a power of p
    for d in diag:
        if d > 1:
            assert d == p ** vp(d, p)
    counters["c3c_cases"] += 1
    counters["max_snf_dim"] = max(counters["max_snf_dim"], dim)

    # Exact rational inverse M^{-1} = V * D^{-1} * U via Fraction:
    # verify M * M^{-1} == I and lcm of denominators of M^{-1} == d_max = exp(coker(psi))
    if dim <= 12:
        M_inv = [[Fraction(0) for _ in range(dim)] for _ in range(dim)]
        den_lcm = 1
        for i in range(dim):
            for j in range(dim):
                s = Fraction(0)
                for k in range(dim):
                    if V[i][k] and U[k][j]:
                        s += Fraction(V[i][k] * U[k][j], diag[k])
                M_inv[i][j] = s
                den_lcm = math.lcm(den_lcm, s.denominator)
        for i in range(dim):
            for j in range(dim):
                acc = Fraction(0)
                for k in range(dim):
                    if M[i][k]:
                        acc += M[i][k] * M_inv[k][j]
                assert acc == (Fraction(1) if i == j else Fraction(0))
        assert den_lcm == diag[-1], (p, layers, den_lcm, diag[-1])
        counters["rational_inverse_checks"] += 1

    return diag


# ---------------------------------------------------------------------------
# Test suites
# ---------------------------------------------------------------------------

def run_suite_1_cyclotomic_identities_and_c3c(counters):
    """Suite 1: Cyclotomic identities, base-f_r expansion, and Theorem C3c SNF."""
    # 1a. Verify q^{p^r} - 1 = prod_{k=0}^r f_k and exact match with cyclotomic_poly
    for p, max_r in [(2, 4), (3, 3), (5, 2), (7, 2)]:
        prod = [1]
        for r in range(max_r + 1):
            fr = cyclotomic_prime_power(p, r)
            assert fr == cyclotomic_poly(1 if r == 0 else p ** r)
            assert len(fr) - 1 == layer_degree(p, r)
            prod = poly_mul(prod, fr)
            target = [-1] + [0] * (p ** r - 1) + [1]
            assert prod == target
            counters["identity_checks"] += 1

    # 1b. Exact base-f_r expansion identity: f_s = p * u_{r,s} + f_r^{d_s/d_r}, u in 1 + f_r A
    for p, max_r in [(2, 4), (3, 3), (5, 2), (7, 2)]:
        for r in range(max_r + 1):
            fr = cyclotomic_prime_power(p, r)
            dr = layer_degree(p, r)
            for s in range(r + 1, max_r + 1):
                fs = cyclotomic_prime_power(p, s)
                ds = layer_degree(p, s)
                assert ds % dr == 0
                k = ds // dr
                cur = list(fs)
                coeffs = []
                for _ in range(k + 1):
                    cur, rem = poly_divmod_monic(cur, fr)
                    coeffs.append(rem)
                assert cur == []
                assert coeffs[k] == [1], "Top coefficient in base-f_r expansion must be 1"
                assert coeffs[0] == [p], "Constant remainder must be p (Lemma C3a)"
                u = []
                fr_pow = [1]
                for j in range(k):
                    assert poly_is_divisible_by_int(coeffs[j], p)
                    c_tilde = [c // p for c in coeffs[j]]
                    u = poly_add(u, poly_mul(c_tilde, fr_pow))
                    fr_pow = poly_mul(fr_pow, fr)
                # u == 1 mod f_r
                _, u_rem = poly_divmod_monic(u, fr)
                assert u_rem == [1]
                # Reconstruct f_s = p * u + f_r^k
                recon = poly_add([p * c for c in u], poly_pow(fr, k))
                assert recon == fs
                counters["base_expansion_checks"] += 1

    # 1c. Comprehensive Theorem C3c SNF verification across primes, layers, thicknesses
    # Includes single-layer (t=1), two-layer (t=2), three-layer (t=3), four-layer (t=4),
    # gapped layers, asymmetric thicknesses, and uniform-thickness towers.
    cases_by_prime = {
        2: [
            [(0, 1)], [(1, 1)], [(2, 2)], [(3, 1)],
            [(0, 1), (1, 1)], [(0, 2), (1, 1)], [(0, 1), (1, 2)], [(0, 2), (1, 2)],
            [(0, 3), (1, 1)], [(0, 1), (1, 3)], [(0, 3), (1, 2)], [(0, 2), (1, 3)],
            [(0, 4), (1, 1)], [(0, 3), (1, 4)], [(0, 4), (1, 3)], [(0, 4), (1, 4)],
            [(0, 3), (1, 8)], [(0, 4), (1, 8)], [(0, 5), (1, 2)], [(0, 6), (1, 3)],
            [(0, 1), (2, 1)], [(0, 2), (2, 1)], [(0, 3), (2, 1)], [(0, 2), (2, 2)],
            [(0, 3), (2, 2)], [(0, 4), (2, 2)], [(0, 5), (2, 1)],
            [(1, 1), (2, 1)], [(1, 2), (2, 1)], [(1, 3), (2, 1)], [(1, 2), (2, 2)],
            [(1, 3), (2, 2)], [(0, 1), (3, 1)], [(0, 4), (3, 1)], [(0, 5), (3, 1)],
            [(1, 2), (3, 1)], [(2, 1), (3, 1)], [(2, 2), (3, 1)], [(2, 3), (3, 1)],
            [(2, 2), (3, 2)],
            [(0, 1), (1, 1), (2, 1)], [(0, 2), (1, 1), (2, 1)],
            [(0, 1), (1, 2), (2, 1)], [(0, 1), (1, 1), (2, 2)],
            [(0, 2), (1, 2), (2, 2)], [(0, 2), (1, 1), (2, 2)],
            [(0, 3), (1, 2), (2, 2)], [(0, 3), (1, 3), (2, 3)],
            [(0, 1), (1, 1), (3, 1)], [(0, 1), (2, 1), (3, 1)],
            [(1, 1), (2, 1), (3, 1)], [(1, 2), (2, 1), (3, 1)],
            [(0, 1), (1, 1), (2, 1), (3, 1)], [(0, 2), (1, 2), (2, 2), (3, 2)],
            [(0, 2), (1, 1), (2, 2), (3, 1)],
        ],
        3: [
            [(0, 1)], [(1, 2)], [(2, 1)],
            [(0, 1), (1, 1)], [(0, 2), (1, 1)], [(0, 3), (1, 1)], [(0, 4), (1, 1)],
            [(0, 5), (1, 1)], [(0, 1), (1, 2)], [(0, 2), (1, 2)], [(0, 3), (1, 2)],
            [(0, 3), (1, 3)], [(0, 4), (1, 3)], [(0, 2), (1, 4)],
            [(0, 1), (2, 1)], [(0, 2), (2, 1)], [(0, 6), (2, 1)], [(0, 7), (2, 1)],
            [(1, 1), (2, 1)], [(1, 2), (2, 1)], [(1, 3), (2, 1)], [(1, 4), (2, 1)],
            [(1, 2), (2, 2)], [(1, 3), (2, 2)],
            [(0, 1), (1, 1), (2, 1)], [(0, 2), (1, 1), (2, 1)],
            [(0, 2), (1, 2), (2, 2)], [(0, 1), (1, 2), (2, 1)],
        ],
        5: [
            [(0, 1)], [(1, 2)],
            [(0, 1), (1, 1)], [(0, 2), (1, 1)], [(0, 4), (1, 1)], [(0, 5), (1, 1)],
            [(0, 2), (1, 2)], [(0, 4), (1, 2)], [(0, 5), (1, 2)], [(0, 3), (1, 3)],
            [(0, 1), (2, 1)], [(0, 2), (2, 1)],
            [(1, 1), (2, 1)], [(0, 1), (1, 1), (2, 1)],
        ],
        7: [
            [(0, 1)], [(0, 1), (1, 1)], [(0, 2), (1, 1)], [(0, 6), (1, 1)],
            [(0, 7), (1, 1)], [(0, 2), (1, 2)], [(0, 3), (1, 2)],
        ],
    }

    for p, layer_list in cases_by_prime.items():
        for layers in layer_list:
            verify_gluing_case(p, layers, counters)

    # 1d. Complete prime-power tower uniform-thickness closed form:
    # index(p; 0..m at uniform thickness N) = p^{N^2 (p^m - 1)/(p - 1)}
    for p, m, N in [(2, 1, 1), (2, 1, 2), (2, 1, 3), (2, 1, 4),
                    (2, 2, 1), (2, 2, 2), (2, 2, 3),
                    (2, 3, 1), (2, 3, 2),
                    (3, 1, 1), (3, 1, 2), (3, 1, 3), (3, 1, 4),
                    (3, 2, 1), (3, 2, 2),
                    (5, 1, 1), (5, 1, 2), (5, 1, 3),
                    (7, 1, 1), (7, 1, 2)]:
        layers = [(r, N) for r in range(m + 1)]
        exp_formula = N * N * ((p ** m - 1) // (p - 1))
        assert expected_c3c_exponent(p, layers) == exp_formula
        diag = verify_gluing_case(p, layers, counters)
        assert diag_product(diag) == p ** exp_formula
        counters["uniform_tower_checks"] += 1

    # 1e. Also check all 17 exact instances from Brox's computations/check_gluing.py
    # via exact Bareiss determinant (matching dim <= 60 bound)
    brox_patterns = (
        [(0, 1)], [(0, 1), (1, 1)], [(1, 2), (2, 1)],
        [(0, 2), (1, 1), (2, 2)], [(0, 1), (2, 1)],
        [(1, 1), (2, 1), (3, 1)],
    )
    brox_count = 0
    for p in (2, 3, 5):
        for layers in brox_patterns:
            dim = sum(a * layer_degree(p, r) for r, a in layers)
            if dim > 60:
                continue
            polys = [poly_pow(cyclotomic_prime_power(p, r), a) for r, a in layers]
            M = gluing_matrix(polys)
            bdet = abs(bareiss_det(M))
            assert bdet == expected_c3c_index(p, layers)
            brox_count += 1
    assert brox_count == 17
    counters["brox_17_replay"] = brox_count

    # 1f. Exact Habiro truncation sharpness:
    # prod f_{r_i}^{a_i} | (q;q)_N  <=>  N >= N_0 = max_i(a_i * p^{r_i})
    def q_pochhammer_monic(N):
        # prod_{k=1}^N (q^k - 1) = (-1)^N (q;q)_N (monic)
        out = [1]
        for k in range(1, N + 1):
            out = poly_mul(out, [-1] + [0] * (k - 1) + [1])
        return out

    habiro_cases = [
        (2, [(0, 1), (1, 1)]),
        (2, [(0, 2), (1, 1)]),
        (2, [(0, 3), (1, 2)]),
        (2, [(0, 1), (1, 1), (2, 1)]),
        (2, [(0, 2), (2, 2)]),
        (3, [(0, 1), (1, 1)]),
        (3, [(0, 2), (1, 2)]),
        (3, [(0, 1), (1, 1), (2, 1)]),
        (5, [(0, 1), (1, 1)]),
        (5, [(0, 3), (1, 2)]),
    ]
    for p, layers in habiro_cases:
        F = [1]
        for r, a in layers:
            F = poly_mul(F, poly_pow(cyclotomic_prime_power(p, r), a))
        N0 = max(a * (p ** r) for r, a in layers)
        assert N0 >= 1
        _, rem_ok = poly_divmod_monic(q_pochhammer_monic(N0), F)
        assert rem_ok == [], f"F must divide (q;q)_{N0}"
        _, rem_fail = poly_divmod_monic(q_pochhammer_monic(N0 - 1), F)
        assert rem_fail != [], f"F must NOT divide (q;q)_{N0 - 1}"
        counters["habiro_sharpness_checks"] += 1


def run_suite_2_exact_overlap_structure(counters):
    """Suite 2: Exact thickened overlap A/(f_r^a, f_s^b), IFF criterion, and Dedekind SNF."""
    two_layer_cases = [
        # p=2, r=0, s=1 (k=1): rich test of sharp binomial valuation criterion
        (2, 0, 1, 1, 1), (2, 0, 1, 1, 2), (2, 0, 1, 1, 3), (2, 0, 1, 1, 4),
        (2, 0, 1, 2, 1), (2, 0, 1, 2, 2), (2, 0, 1, 2, 3), (2, 0, 1, 2, 4),
        (2, 0, 1, 3, 1), (2, 0, 1, 3, 2), (2, 0, 1, 3, 3), (2, 0, 1, 3, 4),
        (2, 0, 1, 3, 8), (2, 0, 1, 4, 1), (2, 0, 1, 4, 2), (2, 0, 1, 4, 4),
        (2, 0, 1, 4, 8), (2, 0, 1, 5, 1), (2, 0, 1, 5, 8), (2, 0, 1, 5, 16),
        # p=2, r=0, s=2 (k=2)
        (2, 0, 2, 1, 1), (2, 0, 2, 2, 1), (2, 0, 2, 2, 2), (2, 0, 2, 2, 3),
        (2, 0, 2, 3, 1), (2, 0, 2, 3, 2), (2, 0, 2, 3, 3), (2, 0, 2, 4, 1),
        (2, 0, 2, 4, 2), (2, 0, 2, 5, 1), (2, 0, 2, 5, 4), (2, 0, 2, 5, 8),
        # p=2, r=1, s=2 (k=2)
        (2, 1, 2, 1, 1), (2, 1, 2, 2, 1), (2, 1, 2, 2, 2), (2, 1, 2, 3, 1),
        (2, 1, 2, 3, 2), (2, 1, 2, 3, 3),
        # p=2, r=0, s=3 (k=4) and r=2, s=3 (k=2)
        (2, 0, 3, 4, 1), (2, 0, 3, 4, 2), (2, 0, 3, 5, 1), (2, 0, 3, 5, 2),
        (2, 2, 3, 1, 1), (2, 2, 3, 2, 1), (2, 2, 3, 2, 2), (2, 2, 3, 3, 1),
        (2, 2, 3, 3, 2),
        # p=3, r=0, s=1 (k=2)
        (3, 0, 1, 1, 1), (3, 0, 1, 2, 1), (3, 0, 1, 2, 2), (3, 0, 1, 2, 3),
        (3, 0, 1, 3, 1), (3, 0, 1, 3, 2), (3, 0, 1, 3, 3), (3, 0, 1, 4, 1),
        (3, 0, 1, 4, 3), (3, 0, 1, 5, 1), (3, 0, 1, 5, 3), (3, 0, 1, 5, 9),
        # p=3, r=1, s=2 (k=3)
        (3, 1, 2, 1, 1), (3, 1, 2, 2, 1), (3, 1, 2, 3, 1), (3, 1, 2, 3, 2),
        (3, 1, 2, 4, 1), (3, 1, 2, 4, 3),
        # p=5, r=0, s=1 (k=4)
        (5, 0, 1, 1, 1), (5, 0, 1, 4, 1), (5, 0, 1, 4, 2), (5, 0, 1, 5, 1),
        (5, 0, 1, 5, 2), (5, 0, 1, 5, 5),
        # p=7, r=0, s=1 (k=6)
        (7, 0, 1, 6, 1), (7, 0, 1, 7, 1), (7, 0, 1, 7, 7),
    ]

    for p, r, s, a, b in two_layer_cases:
        F = poly_pow(cyclotomic_prime_power(p, r), a)
        G = poly_pow(cyclotomic_prime_power(p, s), b)
        dr = layer_degree(p, r)
        ds = layer_degree(p, s)

        # 1. Exact multiplication matrix m_G on A/(F)
        M_mul = mul_mod_matrix(F, G)
        _, _, _, _, _, diag_mul = smith_normal_form_Z(M_mul, verify=True)
        counters["snf_matrices"] += 1
        inv_mul = non_unit_invariants(diag_mul)

        # Verify exact SIGNED resultant det(m_G on A/(F)) = +p^{a*b*d_r}
        det_FG = bareiss_det(M_mul)
        assert det_FG == p ** (a * b * dr)
        assert diag_product(diag_mul) == p ** (a * b * dr)

        # Verify symmetric multiplication matrix m_F on A/(G) has IDENTICAL non-unit SNF
        # and exact signed determinant (-1)^{(a d_r)(b d_s)} p^{a b d_r}
        if b * ds <= 18:
            M_mul_rev = mul_mod_matrix(G, F)
            _, _, _, _, _, diag_rev = smith_normal_form_Z(M_mul_rev, verify=True)
            counters["snf_matrices"] += 1
            assert non_unit_invariants(diag_rev) == inv_mul
            sign_rev = -1 if ((a * dr * b * ds) & 1) else 1
            assert bareiss_det(M_mul_rev) == sign_rev * (p ** (a * b * dr))

        # Verify full gluing matrix has IDENTICAL non-unit SNF when dim <= 20
        if a * dr + b * ds <= 20:
            M_glue = gluing_matrix([F, G])
            _, _, _, _, _, diag_glue = smith_normal_form_Z(M_glue, verify=True)
            counters["snf_matrices"] += 1
            assert non_unit_invariants(diag_glue) == inv_mul

        # 2. Check exact IFF criterion for (f_r^a, f_s^b) == (f_r^a, p^b)
        # Note: A/(f_r^a, p^b) has SNF = (p^b,) * (a * dr), AND since M_mul represents
        # multiplication by G on A/(F) ~ Z^{a*dr}, (F, G) == (F, p^b) iff G in (F, p^b)
        # iff M_mul == 0 mod p^b iff all entries of M_mul are divisible by p^b!
        all_div_pb = all(entry % (p ** b) == 0 for row in M_mul for entry in row)
        snf_is_pb_copies = (inv_mul == tuple([p ** b] * (a * dr)))
        assert all_div_pb == snf_is_pb_copies
        predicted_same = naive_mod_pb_criterion(p, r, s, a, b)
        assert all_div_pb == predicted_same, (p, r, s, a, b, all_div_pb, predicted_same, inv_mul)
        if predicted_same:
            counters["overlap_naive_match"] += 1
            if a > ds // dr:
                counters["overlap_a_gt_k_rescue"] += 1
        else:
            counters["overlap_naive_mismatch"] += 1

        # 3. For b == 1, verify exact Dedekind quotient SNF Z[zeta_{p^s}] / p_s^{a d_r}
        if b == 1:
            expected_inv = expected_dedekind_snf(p, ds, a * dr)
            assert inv_mul == expected_inv, (p, r, s, a, inv_mul, expected_inv)
            counters["dedekind_snf_checks"] += 1

        counters["overlap_checks"] += 1

    # 4. Multi-layer step-k Dedekind SNF check: A/(prod_{i<k} f_{r_i}^{a_i}, f_{r_k})
    multilayer_dedekind = [
        (2, [(0, 1), (1, 1)], 2),
        (2, [(0, 2), (1, 1)], 2),
        (2, [(0, 1), (1, 1), (2, 1)], 3),
        (2, [(0, 2), (1, 1), (2, 2)], 3),
        (3, [(0, 1), (1, 1)], 2),
        (3, [(0, 2), (1, 2)], 2),
        (3, [(0, 3), (1, 2)], 2),
        (5, [(0, 1), (1, 1)], 2),
    ]
    for p, prev_layers, rk in multilayer_dedekind:
        P_prev = [1]
        M_exp = 0
        for r, a in prev_layers:
            P_prev = poly_mul(P_prev, poly_pow(cyclotomic_prime_power(p, r), a))
            M_exp += a * layer_degree(p, r)
        Fk = cyclotomic_prime_power(p, rk)
        dk = layer_degree(p, rk)
        M_step = mul_mod_matrix(Fk, P_prev)
        _, _, _, _, _, diag_step = smith_normal_form_Z(M_step, verify=True)
        counters["snf_matrices"] += 1
        assert non_unit_invariants(diag_step) == expected_dedekind_snf(p, dk, M_exp)
        counters["dedekind_snf_checks"] += 1


def run_suite_3_triple_layer_obstruction(counters):
    """Suite 3: Explicit witness that pairwise compatibility does not suffice for t=3."""
    p = 2
    f0 = cyclotomic_prime_power(2, 0)  # q - 1
    f1 = cyclotomic_prime_power(2, 1)  # q + 1
    f2 = cyclotomic_prime_power(2, 2)  # q^2 + 1
    M3 = gluing_matrix([f0, f1, f2])
    U, D, V, U_inv, V_inv, diag = smith_normal_form_Z(M3, verify=True)
    counters["snf_matrices"] += 1
    assert diag_product(diag) == 8  # true gluing index = 2^3 = 8
    assert non_unit_invariants(diag) == (2, 4)  # cokernel Z/2 + Z/4

    # Witness vector v = (0 mod f0, 0 mod f1, (1 - q) mod f2) = [0, 0, 1, -1]
    v = [0, 0, 1, -1]

    # 1. Explicit integral lift on each of the 3 pairs:
    # Pair (f0, f1): P01 = 0 -> (0, 0)
    assert poly_divmod_monic([], f0)[1] == []
    assert poly_divmod_monic([], f1)[1] == []
    # Pair (f0, f2): P02 = 1 - q -> 0 mod (q-1), 1 - q mod (q^2+1)
    assert poly_divmod_monic([1, -1], f0)[1] == []
    assert poly_divmod_monic([1, -1], f2)[1] == [1, -1]
    # Pair (f1, f2): P12 = -q(q+1) = -q - q^2 -> 0 mod (q+1), 1 - q mod (q^2+1)
    assert poly_divmod_monic([0, -1, -1], f1)[1] == []
    assert poly_divmod_monic([0, -1, -1], f2)[1] == [1, -1]

    # 2. Prove v is NOT in im(M3) via exact SNF divisibility check:
    # M3 x = v  <=>  D (V^{-1} x) = U v  <=>  d_i | (U v)_i for all i.
    Uv = mat_vec_mul(U, v)
    divisible = all(Uv[i] % diag[i] == 0 for i in range(len(diag)))
    assert not divisible, "Witness (0, 0, 1-q) must NOT lift globally to A/(f0 f1 f2)"

    # 3. Verify 2*v = (0, 0, 2 - 2q) DOES lift globally, with explicit lift (1-q)(1-q^2)
    Uv2 = mat_vec_mul(U, [2 * x for x in v])
    assert all(Uv2[i] % diag[i] == 0 for i in range(len(diag)))
    y = [Uv2[i] // diag[i] for i in range(len(diag))]
    x_lift = mat_vec_mul(V, y)
    assert mat_vec_mul(M3, x_lift) == [2 * c for c in v]

    # 4. Exact index of pairwise-compatible subgroup in Z^4:
    # A tuple (a, b, c0 + c1 q) is pairwise compatible iff:
    #   a == b (mod 2), a == c0 + c1 (mod 2), b == c0 - c1 (mod 2).
    # Notice b == c0 - c1 == c0 + c1 (mod 2) is redundant with the first two!
    # Check over (Z/4Z)^4 or directly on Z^4: parity constraints give 2 independent mod-2
    # equations, so pairwise-compatible lattice has index 2^2 = 4 in Z^4, whereas im(M3) has index 8.
    pw_compatible = 0
    globally_liftable = 0
    for tup in itertools.product(range(4), repeat=4):
        a, b, c0, c1 = tup
        if (a - b) % 2 == 0 and (a - (c0 + c1)) % 2 == 0 and (b - (c0 - c1)) % 2 == 0:
            pw_compatible += 1
        Ut = mat_vec_mul(U, list(tup))
        if all(Ut[i] % diag[i] == 0 for i in range(len(diag))):
            globally_liftable += 1
    assert 4 ** 4 // pw_compatible == 4
    assert 4 ** 4 // globally_liftable == 8
    counters["triple_obstruction_checks"] += 1


def run_suite_4_multiprime_and_gswz_bridge(counters):
    """Suite 4: Multi-prime coprime gluing and exact GSWZ Proposition 5.1 bridge."""
    # 4a. Distinct positive prime-power layers are comaximal (index = 1, unit SNF)
    for (p, r, a), (l, s, b) in [
        ((2, 1, 1), (3, 1, 1)), ((2, 1, 2), (3, 1, 2)),
        ((2, 2, 1), (3, 1, 1)), ((2, 2, 2), (3, 1, 1)),
        ((2, 1, 1), (5, 1, 1)), ((2, 2, 1), (5, 1, 1)),
        ((3, 1, 1), (5, 1, 1)), ((3, 1, 2), (5, 1, 1)),
        ((2, 3, 1), (3, 1, 1)), ((3, 2, 1), (2, 1, 2)),
    ]:
        P = poly_pow(cyclotomic_prime_power(p, r), a)
        Q = poly_pow(cyclotomic_prime_power(l, s), b)
        M = gluing_matrix([P, Q])
        _, _, _, _, _, diag = smith_normal_form_Z(M, verify=True)
        counters["snf_matrices"] += 1
        assert non_unit_invariants(diag) == (), (p, r, a, l, s, b, diag)
        assert abs(bareiss_det(mul_mod_matrix(P, Q))) == 1
        counters["multiprime_checks"] += 1

    # 4b. Multi-prime towers sharing f_0^{a0}: exact factorization of gluing index
    # (Phi_1^{a0}, Phi_{p^r}^{a}, Phi_{l^s}^{b}, ...)
    multiprime_shared = [
        (1, [(2, [(1, 1)]), (3, [(1, 1)])]),
        (2, [(2, [(1, 1)]), (3, [(1, 1)])]),
        (1, [(2, [(1, 1), (2, 1)]), (3, [(1, 1)])]),
        (2, [(2, [(1, 2), (2, 1)]), (3, [(1, 1)])]),
        (1, [(2, [(1, 1)]), (3, [(1, 1)]), (5, [(1, 1)])]),
        (2, [(2, [(1, 1)]), (3, [(1, 2)]), (5, [(1, 1)])]),
    ]
    for a0, prime_specs in multiprime_shared:
        polys = [poly_pow(cyclotomic_prime_power(2, 0), a0)]
        expected_prod = 1
        for p, pos_layers in prime_specs:
            for r, a in pos_layers:
                assert r >= 1
                polys.append(poly_pow(cyclotomic_prime_power(p, r), a))
            expected_prod *= expected_c3c_index(p, [(0, a0)] + pos_layers)
        M = gluing_matrix(polys)
        _, _, _, _, _, diag = smith_normal_form_Z(M, verify=True)
        counters["snf_matrices"] += 1
        assert diag_product(diag) == expected_prod
        counters["multiprime_checks"] += 1

    # 4c. Within-layer Taylor index: [Z[zeta_m][u]/(u^a) : Z[q]/(Phi_m^a)] == |disc(Phi_m)|^{a(a-1)/2}
    disc_cache = {}
    for m in range(1, 10):
        phi_m = cyclotomic_poly(m)
        disc_abs = abs(bareiss_det(mul_mod_matrix(phi_m, poly_deriv(phi_m))))
        disc_cache[m] = disc_abs
    # Known exact values: |disc(Phi_1)|=1, |disc(Phi_2)|=1, |disc(Phi_3)|=3, |disc(Phi_4)|=4,
    # |disc(Phi_5)|=125, |disc(Phi_6)|=3, |disc(Phi_7)|=16807, |disc(Phi_8)|=256, |disc(Phi_9)|=19683
    assert disc_cache[1] == 1 and disc_cache[2] == 1 and disc_cache[3] == 3
    assert disc_cache[4] == 4 and disc_cache[5] == 125 and disc_cache[6] == 3

    for m, max_a in [(1, 4), (2, 4), (3, 4), (4, 3), (5, 3), (6, 3), (7, 2), (8, 2)]:
        for a in range(1, max_a + 1):
            Mt = taylor_embedding_matrix(m, a)
            _, _, _, _, _, diag_t = smith_normal_form_Z(Mt, verify=True)
            counters["snf_matrices"] += 1
            pred = disc_cache[m] ** (a * (a - 1) // 2)
            assert diag_product(diag_t) == pred
            counters["gswz_bridge_checks"] += 1

    # 4d. Full GSWZ Proposition 5.1 factorization:
    # |det(M_N)| = (CRT gluing index of (q;q)_{N-1}) * prod_{m=1}^{N-1} |disc(Phi_m)|^{a_m(a_m-1)/2}
    #            = prod_{n=1}^{N-1} D_1(n) * D_2(n)
    def gswz_D1(n):
        prod = 1
        for m in range(1, n + 1):
            if n % m == 0:
                ell = n // m
                phi = euler_phi(m)
                prod *= (m ** ((2 * ell - 1) * phi)) * (math.factorial(ell - 1) ** phi)
        return prod

    def gswz_D2(n):
        # D2(n)^2 = n^n / prod_{m|n} |disc(Phi_m)|
        num = n ** n
        den = 1
        for m in range(1, n + 1):
            if n % m == 0:
                den *= disc_cache[m]
        assert num % den == 0
        sq = num // den
        root = math.isqrt(sq)
        assert root * root == sq
        return root

    gswz_table_D = {1: 1, 2: 4, 3: 216, 4: 1327104, 5: 99532800000}
    cum_D = 1
    for N_val in range(2, 9):  # N_val corresponds to (q;q)_{N_val - 1}, table row n = N_val - 1
        n = N_val - 1
        cum_D *= gswz_D1(n) * gswz_D2(n)
        if n in gswz_table_D:
            assert cum_D == gswz_table_D[n]

        exps = [(m, n // m) for m in range(1, n + 1)]
        # Compute exact CRT index via pairwise resultants
        crt_index = 1
        for i in range(len(exps)):
            m1, a1 = exps[i]
            P1 = cyclotomic_poly(m1)
            for j in range(i + 1, len(exps)):
                m2, a2 = exps[j]
                P2 = cyclotomic_poly(m2)
                res_abs = abs(bareiss_det(mul_mod_matrix(P1, P2)))
                crt_index *= res_abs ** (a1 * a2)
        taylor_index = 1
        for m, a in exps:
            taylor_index *= disc_cache[m] ** (a * (a - 1) // 2)
        assert crt_index * taylor_index == cum_D, (N_val, crt_index, taylor_index, cum_D)

        # For N_val <= 6 (dim <= 15), directly construct M_{N_val} and verify exact det / SNF
        if N_val <= 6:
            M_gswz = gswz_direct_matrix(N_val)
            assert abs(bareiss_det(M_gswz)) == cum_D
            if N_val <= 5:  # dim <= 10: full certified SNF
                _, _, _, _, _, diag_g = smith_normal_form_Z(M_gswz, verify=True)
                counters["snf_matrices"] += 1
                assert diag_product(diag_g) == cum_D
        counters["gswz_bridge_checks"] += 1


def run_suite_5_negative_controls(counters):
    """Suite 5: Five deliberate mutated negative controls, each asserted to FAIL."""
    caught = []

    # NC1: Mutated exponent formula — dropping thicknesses a_i*a_j -> 1 ("charging bad prime once")
    try:
        p = 2
        layers = [(0, 2), (1, 1)]
        polys = [poly_pow(cyclotomic_prime_power(p, r), a) for r, a in layers]
        _, _, _, _, _, diag = smith_normal_form_Z(gluing_matrix(polys), verify=True)
        counters["snf_matrices"] += 1
        actual = diag_product(diag)  # 4
        mutated_pred = p ** sum(layer_degree(p, r) for i, (r, _) in enumerate(layers)
                                for _ in layers[i + 1:])  # 2 (unthickened formula!)
        assert actual == mutated_pred, f"NC1 caught: actual={actual} != unthickened={mutated_pred}"
        raise RuntimeError("NC1 failed to trigger!")
    except AssertionError as exc:
        assert "NC1 caught" in str(exc)
        caught.append(("NC1_unthickened_formula", str(exc)))

    # NC2: Mutated exponent formula — using larger layer degree d_{r_j} instead of d_{r_i} (reversing r < s)
    try:
        p = 3
        layers = [(0, 1), (1, 1)]
        polys = [poly_pow(cyclotomic_prime_power(p, r), a) for r, a in layers]
        _, _, _, _, _, diag = smith_normal_form_Z(gluing_matrix(polys), verify=True)
        counters["snf_matrices"] += 1
        actual = diag_product(diag)  # 3^1 = 3
        mutated_pred = p ** (1 * 1 * layer_degree(p, 1))  # 3^2 = 9 (reversed r > s!)
        assert actual == mutated_pred, f"NC2 caught: actual={actual} != reversed={mutated_pred}"
        raise RuntimeError("NC2 failed to trigger!")
    except AssertionError as exc:
        assert "NC2 caught" in str(exc)
        caught.append(("NC2_reversed_layer_degree", str(exc)))

    # NC3: Mutated overlap claim — assuming naive (f_r^a, f_s^b) == (f_r^a, p^b) unconditionally
    try:
        p, r, s, a, b = 2, 0, 1, 2, 1
        F = poly_pow(cyclotomic_prime_power(p, r), a)
        G = poly_pow(cyclotomic_prime_power(p, s), b)
        _, _, _, _, _, diag = smith_normal_form_Z(mul_mod_matrix(F, G), verify=True)
        counters["snf_matrices"] += 1
        actual_inv = non_unit_invariants(diag)  # (4,)
        naive_inv = (2, 2)  # SNF of A/(f_0^2, 2) = (Z/2Z)^2
        assert actual_inv == naive_inv, f"NC3 caught: actual_snf={actual_inv} != naive_snf={naive_inv}"
        raise RuntimeError("NC3 failed to trigger!")
    except AssertionError as exc:
        assert "NC3 caught" in str(exc)
        caught.append(("NC3_naive_overlap_isomorphism", str(exc)))

    # NC4: Mutated input polynomial — replacing f_1(q) = q + 1 by non-cyclotomic q + 3
    try:
        p = 2
        f0 = cyclotomic_prime_power(2, 0)  # q - 1
        g1_mut = [3, 1]  # q + 3 != q + 1
        _, _, _, _, _, diag = smith_normal_form_Z(gluing_matrix([f0, g1_mut]), verify=True)
        counters["snf_matrices"] += 1
        actual = diag_product(diag)  # |Res(q-1, q+3)| = 4
        c3c_pred = expected_c3c_index(2, [(0, 1), (1, 1)])  # 2
        assert actual == c3c_pred, f"NC4 caught: mutated_poly_index={actual} != c3c={c3c_pred}"
        raise RuntimeError("NC4 failed to trigger!")
    except AssertionError as exc:
        assert "NC4 caught" in str(exc)
        caught.append(("NC4_mutated_polynomial", str(exc)))

    # NC5: Mutated multi-layer claim — assuming pairwise compatibility implies global lift for t=3
    try:
        f0 = cyclotomic_prime_power(2, 0)
        f1 = cyclotomic_prime_power(2, 1)
        f2 = cyclotomic_prime_power(2, 2)
        M3 = gluing_matrix([f0, f1, f2])
        U, _, _, _, _, diag = smith_normal_form_Z(M3, verify=True)
        counters["snf_matrices"] += 1
        v = [0, 0, 1, -1]  # pairwise compatible on (f0,f1), (f0,f2), (f1,f2)
        Uv = mat_vec_mul(U, v)
        assert all(Uv[i] % diag[i] == 0 for i in range(len(diag))), (
            f"NC5 caught: pairwise-compatible witness (0,0,1-q) fails global lift (Uv={Uv}, diag={diag})"
        )
        raise RuntimeError("NC5 failed to trigger!")
    except AssertionError as exc:
        assert "NC5 caught" in str(exc)
        caught.append(("NC5_pairwise_sufficiency_false", str(exc)))

    assert len(caught) == 5
    counters["negative_controls_caught"] = len(caught)
    return caught


def main():
    counters = {
        "snf_matrices": 0,
        "c3c_cases": 0,
        "max_snf_dim": 0,
        "rational_inverse_checks": 0,
        "identity_checks": 0,
        "base_expansion_checks": 0,
        "uniform_tower_checks": 0,
        "brox_17_replay": 0,
        "habiro_sharpness_checks": 0,
        "overlap_checks": 0,
        "overlap_naive_match": 0,
        "overlap_naive_mismatch": 0,
        "overlap_a_gt_k_rescue": 0,
        "dedekind_snf_checks": 0,
        "triple_obstruction_checks": 0,
        "multiprime_checks": 0,
        "gswz_bridge_checks": 0,
        "negative_controls_caught": 0,
    }

    run_suite_1_cyclotomic_identities_and_c3c(counters)
    run_suite_2_exact_overlap_structure(counters)
    run_suite_3_triple_layer_obstruction(counters)
    run_suite_4_multiprime_and_gswz_bridge(counters)
    caught = run_suite_5_negative_controls(counters)

    # Emit selected exact SNF witnesses for direct citation in Gluing.md / REPORT.md
    witness_specs = [
        ("W1_p2_r01_a2_b1", 2, [(0, 2), (1, 1)]),
        ("W2_p2_r01_a2_b2", 2, [(0, 2), (1, 2)]),
        ("W3_p2_r01_a2_b3", 2, [(0, 2), (1, 3)]),
        ("W4_p2_r01_a3_b4", 2, [(0, 3), (1, 4)]),
        ("W5_p2_r01_a3_b8", 2, [(0, 3), (1, 8)]),
        ("W6_p2_r012_a111", 2, [(0, 1), (1, 1), (2, 1)]),
        ("W7_p2_r012_a222", 2, [(0, 2), (1, 2), (2, 2)]),
        ("W8_p3_r01_a2_b1", 3, [(0, 2), (1, 1)]),
        ("W9_p3_r01_a3_b1", 3, [(0, 3), (1, 1)]),
        ("W10_p3_r01_a3_b3", 3, [(0, 3), (1, 3)]),
        ("W11_p3_r12_a3_b1", 3, [(1, 3), (2, 1)]),
        ("W12_p3_r12_a4_b1", 3, [(1, 4), (2, 1)]),
    ]
    witnesses = []
    for label, p, layers in witness_specs:
        polys = [poly_pow(cyclotomic_prime_power(p, r), a) for r, a in layers]
        _, _, _, _, _, diag = smith_normal_form_Z(gluing_matrix(polys), verify=True)
        counters["snf_matrices"] += 1
        witnesses.append((label, p, layers, diag_product(diag), non_unit_invariants(diag)))

    print("VERDICT: passed")
    print(f"snf_matrices_certified={counters['snf_matrices']}")
    print(f"max_snf_dim={counters['max_snf_dim']}")
    print(f"c3c_snf_cases={counters['c3c_cases']}")
    print(f"rational_inverse_checks={counters['rational_inverse_checks']}")
    print(f"uniform_tower_checks={counters['uniform_tower_checks']}")
    print(f"brox_17_replay={counters['brox_17_replay']}")
    print(f"habiro_sharpness_checks={counters['habiro_sharpness_checks']}")
    print(f"identity_checks={counters['identity_checks']}")
    print(f"base_expansion_checks={counters['base_expansion_checks']}")
    print(f"overlap_checks={counters['overlap_checks']}")
    print(f"overlap_naive_match={counters['overlap_naive_match']}")
    print(f"overlap_naive_mismatch={counters['overlap_naive_mismatch']}")
    print(f"overlap_a_gt_k_rescue={counters['overlap_a_gt_k_rescue']}")
    print(f"dedekind_snf_checks={counters['dedekind_snf_checks']}")
    print(f"triple_obstruction_checks={counters['triple_obstruction_checks']}")
    print(f"multiprime_checks={counters['multiprime_checks']}")
    print(f"gswz_bridge_checks={counters['gswz_bridge_checks']}")
    print(f"negative_controls_caught={counters['negative_controls_caught']}/5")
    for label, p, layers, idx, inv in witnesses:
        print(f"  witness {label}: p={p} layers={layers} index={idx} non_unit_snf={inv}")
    for name, msg in caught:
        print(f"  {name}: {msg}")
    print("mismatches=0")


if __name__ == "__main__":
    main()
