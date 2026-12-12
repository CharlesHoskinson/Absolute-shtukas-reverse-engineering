"""Exact zero-float verification suite for Sign (audit of rounds/093/Sparse.md).

Pure Python standard library only (int, fractions, itertools, math; zero floats used as proof).
Audits:
  1. Scalar recurrence congruences across all 6 ramified 2-adic quadratic classes
     (repairing the omitted 10/-6 mod 16 class in rounds/093/check.py:13) and odd
     ramified primes, including the repaired mod-p^(k+1) step for odd p and the
     marked-ramified-2 dichotomy.
  2. Exact global q-Witt primal lattices J_N and trace duals D_N = J_N^* in
     H_N = F tensor Q[q]/(q^N - 1) over all 8 quadratic 2-adic types (split, inert,
     and all 6 ramified classes) and composite levels N up to 12.
  3. Exact straightening involution U (Sparse.md:14-16), verifying isometry,
     trace-pairing preservation, local straightening at unmarked unramified primes,
     and local preservation at all other primes.
  4. Exact lower-bound coefficient/cyclotomic-evaluation inclusion into
     (I cap F^+-) tensor Z[zeta_m] on full Z-bases of D^+ and D^-.
  5. Exact upper-bound true q-Witt dual membership tests for both signs
     (2 v_+ e_{B_+}, 2 v_- e_{B_-}, v_- e_{B_-}, v_+ e_{B_+}, and sharpened
     v_+ (1 + q^{N/2}) e_{B_+}) plus exact rational Fincke-Pohst SVP witnesses
     establishing sharpness of both endpoints of [-1/2 log 2, +log 2] and sign crossover.
  6. Deliberate mutated failing negative controls (10 distinct failure checks across
     8 mathematical failure modes), each asserting valid setup before asserting failure.
"""

from fractions import Fraction
from itertools import product
from math import gcd, isqrt


# ---------------------------------------------------------------------------
# Exact arithmetic in quadratic fields F = Q(sqrt(D0))
# ---------------------------------------------------------------------------

def disc_and_basis(D0: int):
    """Return (Delta, half) where O_F = Z + Z*w; w = (1+sqrt(D0))/2 if half else sqrt(D0)."""
    if D0 % 4 == 1:
        return D0, True
    return 4 * D0, False


def legendre(a: int, p: int) -> int:
    r = a % p
    if r == 0:
        return 0
    return 1 if pow(r, (p - 1) // 2, p) == 1 else -1


def prime_splitting(D0: int, p: int) -> str:
    Delta, _ = disc_and_basis(D0)
    if Delta % p == 0:
        return "ramified"
    if p == 2:
        return "split" if (Delta % 8 == 1) else "inert"
    return "split" if legendre(Delta, p) == 1 else "inert"


def f_mul(x, y, D0: int, half: bool):
    a, b = x
    c, d = y
    if half:
        k = (D0 - 1) // 4
        return (a * c + b * d * k, a * d + b * c + b * d)
    return (a * c + b * d * D0, a * d + b * c)


def f_pow(x, e: int, D0: int, half: bool):
    r = (Fraction(1), Fraction(0))
    base = x
    while e > 0:
        if e & 1:
            r = f_mul(r, base, D0, half)
        base = f_mul(base, base, D0, half)
        e >>= 1
    return r


def f_tr(x, D0: int, half: bool) -> Fraction:
    return 2 * x[0] + x[1] if half else 2 * x[0]


def f_sigma(x, D0: int, half: bool):
    return (x[0] + x[1], -x[1]) if half else (x[0], -x[1])


def f_norm_sq(x, D0: int, half: bool) -> Fraction:
    """Exact Parseval N=1 squared norm sum_{tau: F -> C} |tau(x)|^2."""
    a, b = x
    if half:
        u = a + b * Fraction(1, 2)
        v = b * Fraction(1, 2)
    else:
        u, v = a, b
    return 2 * (u * u + abs(D0) * v * v)


def prime_factors(n: int) -> dict:
    res = {}
    d = 2
    while d * d <= n:
        while n % d == 0:
            res[d] = res.get(d, 0) + 1
            n //= d
        d += 1
    if n > 1:
        res[n] = res.get(n, 0) + 1
    return res


def divisors(n: int) -> list:
    ds = [1]
    for p, e in prime_factors(n).items():
        ds = [d * (p ** k) for d in ds for k in range(e + 1)]
    return sorted(ds)


def v_p(n: int, p: int) -> int:
    assert n != 0
    n = abs(n)
    k = 0
    while n % p == 0:
        n //= p
        k += 1
    return k


def v_p_frac(x: Fraction, p: int) -> int:
    assert x != 0
    return v_p(x.numerator, p) - v_p(x.denominator, p)


# ---------------------------------------------------------------------------
# Exact cyclotomic polynomials and polynomial reduction
# ---------------------------------------------------------------------------

def cyclotomic_poly(m: int) -> list:
    """Return exact integer coefficients [c_0, ..., c_d] of monic Phi_m(x)."""
    def poly_div(num, den):
        num = list(num)
        d_deg = len(den) - 1
        q_deg = len(num) - 1 - d_deg
        q = [0] * (q_deg + 1)
        for i in range(q_deg, -1, -1):
            c = num[i + d_deg]
            assert c % den[d_deg] == 0
            c //= den[d_deg]
            q[i] = c
            for j in range(d_deg + 1):
                num[i + j] -= c * den[j]
        assert all(x == 0 for x in num)
        return q

    phis = {}
    for d in divisors(m):
        p = [0] * (d + 1)
        p[0] = -1
        p[d] = 1
        for k in divisors(d):
            if k < d:
                p = poly_div(p, phis[k])
        phis[d] = p
    return phis[m]


def poly_mod_monic(poly: list, mod_poly: list) -> list:
    res = list(poly)
    deg_m = len(mod_poly) - 1
    assert mod_poly[deg_m] == 1
    for i in range(len(res) - 1, deg_m - 1, -1):
        c = res[i]
        if c != 0:
            for j in range(deg_m + 1):
                res[i - deg_m + j] -= c * mod_poly[j]
    return res[:deg_m] + [Fraction(0)] * max(0, deg_m - len(res))


# ---------------------------------------------------------------------------
# Exact integer HNF and Fraction matrix operations
# ---------------------------------------------------------------------------

def hnf_columns(mat_int: list) -> list:
    """Column HNF of an integer matrix (rows = coordinates, cols = generators).

    Returns a full-rank d x d upper-triangular basis matrix (in columns) whose Z-column-span
    equals the Z-column-span of mat_int.
    """
    rows = [list(r) for r in zip(*mat_int)]
    d = len(rows[0])
    piv_row = 0
    for col in range(d):
        while True:
            nz = [(abs(rows[r][col]), r) for r in range(piv_row, len(rows)) if rows[r][col] != 0]
            if not nz:
                break
            nz.sort()
            _, best = nz[0]
            rows[piv_row], rows[best] = rows[best], rows[piv_row]
            if rows[piv_row][col] < 0:
                rows[piv_row] = [-x for x in rows[piv_row]]
            piv = rows[piv_row][col]
            changed = False
            for r in range(piv_row + 1, len(rows)):
                if rows[r][col] != 0:
                    q = rows[r][col] // piv
                    for c in range(col, d):
                        rows[r][c] -= q * rows[piv_row][c]
                    if rows[r][col] != 0:
                        changed = True
            if not changed:
                break
        if piv_row < len(rows) and rows[piv_row][col] != 0:
            piv = rows[piv_row][col]
            for r in range(piv_row):
                q = rows[r][col] // piv
                if q:
                    for c in range(col, d):
                        rows[r][c] -= q * rows[piv_row][c]
            piv_row += 1
    assert piv_row == d, f"Expected full rank {d}, got {piv_row}"
    return [list(c) for c in zip(*rows[:d])]


def mat_inv_frac(M: list) -> list:
    n = len(M)
    A = [
        [Fraction(M[i][j]) for j in range(n)]
        + [Fraction(1 if i == j else 0) for j in range(n)]
        for i in range(n)
    ]
    for col in range(n):
        piv = next(r for r in range(col, n) if A[r][col] != 0)
        A[col], A[piv] = A[piv], A[col]
        pv = A[col][col]
        A[col] = [x / pv for x in A[col]]
        for r in range(n):
            if r != col and A[r][col] != 0:
                fac = A[r][col]
                A[r] = [A[r][j] - fac * A[col][j] for j in range(2 * n)]
    return [row[n:] for row in A]


def mat_mul(A: list, B: list) -> list:
    n, m, k = len(A), len(B[0]), len(B)
    return [[sum(A[i][t] * B[t][j] for t in range(k)) for j in range(m)] for i in range(n)]


def mat_vec(A: list, v: list) -> list:
    return [sum(A[i][j] * v[j] for j in range(len(v))) for i in range(len(A))]


def mat_transpose(A: list) -> list:
    return [list(c) for c in zip(*A)]


def mat_det_frac(M: list) -> Fraction:
    n = len(M)
    A = [[Fraction(M[i][j]) for j in range(n)] for i in range(n)]
    det = Fraction(1)
    for col in range(n):
        piv = next((r for r in range(col, n) if A[r][col] != 0), None)
        if piv is None:
            return Fraction(0)
        if piv != col:
            A[col], A[piv] = A[piv], A[col]
            det = -det
        pv = A[col][col]
        det *= pv
        for r in range(col + 1, n):
            if A[r][col] != 0:
                fac = A[r][col] / pv
                for j in range(col, n):
                    A[r][j] -= fac * A[col][j]
    return det


# ---------------------------------------------------------------------------
# Galois-invariant reduced ideals and true q-Witt lattices J_N, D_N
# ---------------------------------------------------------------------------

def gamma_basis(D0: int, marked_primes: list):
    """Exact Z-basis [y1, y2] of the Galois-invariant reduced ideal Gamma above marked_primes."""
    Delta, half = disc_and_basis(D0)
    g_ur = 1
    ram_ps = []
    for p in marked_primes:
        if Delta % p == 0:
            ram_ps.append(p)
        else:
            g_ur *= p
    R = 1
    rem = 0
    mod = 1
    for p in ram_ps:
        R *= p
        if p == 2:
            r = 0 if (D0 % 4 == 2) else 1
        else:
            r = ((p - 1) // 2) if half else 0
        k = ((r - rem) * pow(mod, -1, p)) % p
        rem = rem + mod * k
        mod *= p
    y1 = (Fraction(g_ur * R), Fraction(0))
    y2 = (Fraction(g_ur * rem), Fraction(g_ur))
    norm_gamma = (g_ur ** 2) * R
    # Verify ideal closure under w and sigma-invariance
    for y in (y1, y2):
        for test_el in (f_mul((Fraction(0), Fraction(1)), y, D0, half), f_sigma(y, D0, half)):
            c2 = test_el[1] / y2[1]
            c1 = (test_el[0] - c2 * y2[0]) / y1[0]
            assert c1.denominator == 1 and c2.denominator == 1
    return [y1, y2], norm_gamma, g_ur, R


def build_trace_gram(D0: int, N: int) -> list:
    _, half = disc_and_basis(D0)
    dim = 2 * N
    G_tr = [[Fraction(0)] * dim for _ in range(dim)]
    tr11 = f_tr(f_mul((Fraction(1), Fraction(0)), (Fraction(1), Fraction(0)), D0, half), D0, half)
    tr1w = f_tr(f_mul((Fraction(1), Fraction(0)), (Fraction(0), Fraction(1)), D0, half), D0, half)
    trww = f_tr(f_mul((Fraction(0), Fraction(1)), (Fraction(0), Fraction(1)), D0, half), D0, half)
    for a in range(N):
        b = (-a) % N
        G_tr[2 * a][2 * b] = tr11
        G_tr[2 * a][2 * b + 1] = tr1w
        G_tr[2 * a + 1][2 * b] = tr1w
        G_tr[2 * a + 1][2 * b + 1] = trww
    return G_tr


def build_parseval_gram(D0: int, N: int) -> list:
    _, half = disc_and_basis(D0)
    if half:
        g00, g01, g11 = Fraction(2), Fraction(1), Fraction(1 + abs(D0), 2)
    else:
        g00, g01, g11 = Fraction(2), Fraction(0), Fraction(2 * abs(D0))
    dim = 2 * N
    G = [[Fraction(0)] * dim for _ in range(dim)]
    for a in range(N):
        G[2 * a][2 * a] = g00
        G[2 * a][2 * a + 1] = g01
        G[2 * a + 1][2 * a] = g01
        G[2 * a + 1][2 * a + 1] = g11
    return G


def build_J_and_D_from_ideal(D0: int, y_basis: list, norm_gamma: int, N: int):
    """Build exact global Z-bases of J_N and D_N = J_N^* for an integral ideal Gamma."""
    Delta, half = disc_and_basis(D0)
    dim = 2 * N
    G0_cols = []
    for a in range(N):
        for y in y_basis:
            vec = [Fraction(0)] * dim
            vec[2 * a] = y[0]
            vec[2 * a + 1] = y[1]
            G0_cols.append(vec)
    span_vecs = [[x * N for x in v] for v in G0_cols]
    pf = prime_factors(N)
    for p, j in pf.items():
        pj = p ** j
        L = N // pj
        ep = L * pow(L, -1, pj) if L > 1 else 1
        eL = pj * pow(pj, -1, L) if L > 1 else 0
        E = {}
        for m in range(1, j + 1):
            step = p ** (j - m)
            pm = p ** m
            vec_E = [Fraction(0)] * pj
            for t in range(pm):
                vec_E[t * step] = Fraction(1, pm)
            E[m] = vec_E
        loc_vecs = []
        for r in range(j + 1):
            ph = 1 if r == 0 else (p - 1) * (p ** (r - 1))
            for y in y_basis:
                cs = [(Fraction(0), Fraction(0))] * (j + 1)
                for s in range(r + 1):
                    pw = f_pow(y, p ** (r - s), D0, half)
                    sc = Fraction(p ** (j - r))
                    cs[s] = (pw[0] * sc, pw[1] * sc)
                poly = [(Fraction(0), Fraction(0))] * pj
                poly[0] = cs[j]
                for s in range(j):
                    diff = (cs[s][0] - cs[s + 1][0], cs[s][1] - cs[s + 1][1])
                    if diff != (0, 0):
                        Em = E[j - s]
                        for idx in range(pj):
                            if Em[idx] != 0:
                                poly[idx] = (
                                    poly[idx][0] + diff[0] * Em[idx],
                                    poly[idx][1] + diff[1] * Em[idx],
                                )
                for a in range(ph):
                    loc_vecs.append([poly[(idx - a) % pj] for idx in range(pj)])
        scale_L2 = L * L
        for b in range(L):
            for lv in loc_vecs:
                vec = [Fraction(0)] * dim
                for a_p in range(pj):
                    c = (a_p * ep + b * eL) % N
                    vec[2 * c] += lv[a_p][0] * scale_L2
                    vec[2 * c + 1] += lv[a_p][1] * scale_L2
                span_vecs.append(vec)
    mat_int = [[int(x * N) for x in v] for v in span_vecs]
    cols_int = [list(c) for c in zip(*mat_int)]
    hnf_J = hnf_columns(cols_int)
    B_J = [[Fraction(hnf_J[i][j], N) for j in range(dim)] for i in range(dim)]
    det_J = Fraction(1)
    for i in range(dim):
        det_J *= B_J[i][i]
    assert det_J == norm_gamma ** N, f"det(J_N) mismatch: {det_J} != {norm_gamma**N}"
    G_tr = build_trace_gram(D0, N)
    B_D = mat_inv_frac(mat_mul(mat_transpose(B_J), G_tr))
    det_D = abs(mat_det_frac(B_D))
    assert det_D == Fraction(1, (abs(Delta) * norm_gamma) ** N)
    return B_J, B_D, G_tr


def build_straighten_matrix(D0: int, marked_primes: list, N: int) -> list:
    """Rational isometry U from Sparse.md:14-16 acting by phi_p^{j-v_p(m)} at unmarked unramified p."""
    _, half = disc_and_basis(D0)
    pf = prime_factors(N)
    dim = 2 * N
    U = [[Fraction(1 if i == j else 0) for j in range(dim)] for i in range(dim)]
    s1 = f_sigma((Fraction(1), Fraction(0)), D0, half)
    sw = f_sigma((Fraction(0), Fraction(1)), D0, half)
    S_mat = [[s1[0], sw[0]], [s1[1], sw[1]]]
    mark_set = set(marked_primes)
    for p, j in pf.items():
        if p in mark_set or prime_splitting(D0, p) != "inert":
            continue
        pj = p ** j
        L = N // pj
        ep = L * pow(L, -1, pj) if L > 1 else 1
        E = {}
        for m in range(j + 1):
            step = p ** (j - m)
            pm = p ** m
            vec_E = [Fraction(0)] * pj
            for t in range(pm):
                vec_E[t * step] = Fraction(1, pm)
            E[m] = vec_E
        even_poly = [Fraction(0)] * pj
        odd_poly = [Fraction(0)] * pj
        for r in range(j + 1):
            Pr = E[j] if r == 0 else [E[j - r][k] - E[j - r + 1][k] for k in range(pj)]
            target = odd_poly if ((j - r) % 2 == 1) else even_poly
            for k in range(pj):
                target[k] += Pr[k]
        Up = [[Fraction(0)] * dim for _ in range(dim)]
        for a in range(N):
            for k in range(pj):
                ev = even_poly[k]
                od = odd_poly[k]
                if ev == 0 and od == 0:
                    continue
                dest = (a + k * ep) % N
                Up[2 * dest][2 * a] += ev + od * S_mat[0][0]
                Up[2 * dest][2 * a + 1] += od * S_mat[0][1]
                Up[2 * dest + 1][2 * a] += od * S_mat[1][0]
                Up[2 * dest + 1][2 * a + 1] += ev + od * S_mat[1][1]
        U = mat_mul(Up, U)
    return U


def build_sigma_matrix(D0: int, N: int) -> list:
    _, half = disc_and_basis(D0)
    s1 = f_sigma((Fraction(1), Fraction(0)), D0, half)
    sw = f_sigma((Fraction(0), Fraction(1)), D0, half)
    dim = 2 * N
    M = [[Fraction(0)] * dim for _ in range(dim)]
    for a in range(N):
        M[2 * a][2 * a] = s1[0]
        M[2 * a][2 * a + 1] = sw[0]
        M[2 * a + 1][2 * a] = s1[1]
        M[2 * a + 1][2 * a + 1] = sw[1]
    return M


def get_I_plus_minus(D0: int, marked_primes: list):
    """Exact generators v_+ in I cap Q and v_- in I cap Q*sqrt(D0) plus scalar coeffs."""
    _, half = disc_and_basis(D0)
    y_basis, _, _, _ = gamma_basis(D0, marked_primes)
    G2 = build_trace_gram(D0, 1)
    Y = [[y_basis[0][0], y_basis[1][0]], [y_basis[0][1], y_basis[1][1]]]
    I_mat = mat_inv_frac(mat_mul(mat_transpose(Y), G2))

    def to_sd(x):
        return (x[0] + x[1] * Fraction(1, 2), x[1] * Fraction(1, 2)) if half else x

    def from_sd(u, v):
        return (u - v, 2 * v) if half else (u, v)

    c1 = to_sd((I_mat[0][0], I_mat[1][0]))
    c2 = to_sd((I_mat[0][1], I_mat[1][1]))
    if c1[1] == 0:
        u_plus = abs(c1[0])
    elif c2[1] == 0:
        u_plus = abs(c2[0])
    else:
        r = c1[1] / c2[1]
        u_plus = abs(r.denominator * c1[0] - r.numerator * c2[0])
    if c1[0] == 0:
        v_minus_c = abs(c1[1])
    elif c2[0] == 0:
        v_minus_c = abs(c2[1])
    else:
        r = c1[0] / c2[0]
        v_minus_c = abs(r.denominator * c1[1] - r.numerator * c2[1])
    return from_sd(u_plus, Fraction(0)), from_sd(Fraction(0), v_minus_c), u_plus, v_minus_c


def vec_eB_times_v(v, B: int, N: int) -> list:
    M = N // B
    assert N % B == 0 and gcd(B, M) == 1
    eB_shift = M * pow(M, -1, B) if M > 1 else 1
    vec = [Fraction(0)] * (2 * N)
    for i in range(B):
        idx = (i * eB_shift) % N
        vec[2 * idx] += v[0] / B
        vec[2 * idx + 1] += v[1] / B
    return vec


def vec_sharpened_unmarked2_plus(vp, B_plus: int, N: int) -> list:
    """Build v_+ * (1 + q^{N/2}) * e_{B_+} in R_N (for even M_+ = N/B_+)."""
    assert N % 2 == 0 and (N // B_plus) % 2 == 0
    M = N // B_plus
    eB_shift = M * pow(M, -1, B_plus) if M > 1 else 1
    vec = [Fraction(0)] * (2 * N)
    for i in range(B_plus):
        for delta in (0, N // 2):
            idx = (i * eB_shift + delta) % N
            vec[2 * idx] += vp[0] / B_plus
            vec[2 * idx + 1] += vp[1] / B_plus
    return vec


def check_in_dual(vec: list, B_J: list, G_tr: list):
    """Exact membership test: vec in D_N <=> [vec, col]_N in Z for all columns of B_J."""
    dim = len(vec)
    vG = [sum(vec[i] * G_tr[i][k] for i in range(dim)) for k in range(dim)]
    for j in range(dim):
        val = sum(vG[k] * B_J[k][j] for k in range(dim))
        if val.denominator != 1:
            return False, val
    return True, Fraction(0)


def check_in_lattice(vec: list, B_inv: list) -> bool:
    coords = mat_vec(B_inv, vec)
    return all(c.denominator == 1 for c in coords)


def check_local_lattice_eq(B1: list, B2: list, p: int) -> bool:
    """Verify Z_p-span(B1) == Z_p-span(B2) exactly via M = B2^{-1} B1 in GL_n(Z_p)."""
    M = mat_mul(mat_inv_frac(B2), B1)
    for row in M:
        for x in row:
            if x != 0 and v_p_frac(x, p) < 0:
                return False
    det_M = mat_det_frac(M)
    return det_M != 0 and v_p_frac(det_M, p) == 0


def parseval_norm_sq(vec: list, G_par: list) -> Fraction:
    Gv = mat_vec(G_par, vec)
    return sum(vec[i] * Gv[i] for i in range(len(vec)))


def exact_svp(basis_cols: list, G_par: list):
    """Exact zero-float LLL (delta=3/4) + Fincke-Pohst enumeration for shortest nonzero vector."""
    n = len(basis_cols)
    d = len(basis_cols[0])
    B = [[basis_cols[i][j] for i in range(n)] for j in range(d)]

    def dot(u, v):
        Gv = [sum(G_par[i][j] * v[j] for j in range(n)) for i in range(n)]
        return sum(u[i] * Gv[i] for i in range(n))

    def gs(B_rows):
        Bstar = []
        mu = [[Fraction(0)] * d for _ in range(d)]
        Bnorm = []
        for i in range(d):
            v = list(B_rows[i])
            for j in range(i):
                mu[i][j] = dot(B_rows[i], Bstar[j]) / Bnorm[j]
                v = [v[k] - mu[i][j] * Bstar[j][k] for k in range(n)]
            Bstar.append(v)
            Bnorm.append(dot(v, v))
        return Bstar, mu, Bnorm

    Bstar, mu, Bnorm = gs(B)
    k = 1
    while k < d:
        for j in range(k - 1, -1, -1):
            q = (2 * mu[k][j].numerator + mu[k][j].denominator) // (2 * mu[k][j].denominator)
            if q != 0:
                B[k] = [B[k][t] - q * B[j][t] for t in range(n)]
                Bstar, mu, Bnorm = gs(B)
        if Bnorm[k] >= (Fraction(3, 4) - mu[k][k - 1] ** 2) * Bnorm[k - 1]:
            k += 1
        else:
            B[k], B[k - 1] = B[k - 1], B[k]
            Bstar, mu, Bnorm = gs(B)
            k = max(k - 1, 1)

    best_norm = min(dot(v, v) for v in B)
    best_vec = min(B, key=lambda v: dot(v, v))
    coords = [0] * d

    def dfs(level: int, partial_norm: Fraction):
        nonlocal best_norm, best_vec
        if level < 0:
            if partial_norm > 0 and partial_norm < best_norm:
                best_norm = partial_norm
                best_vec = [sum(coords[i] * B[i][t] for i in range(d)) for t in range(n)]
            return
        center = -sum(mu[j][level] * coords[j] for j in range(level + 1, d))
        rem = best_norm - partial_norm
        if rem < 0:
            return
        bound_sq = rem / Bnorm[level]
        R = isqrt(bound_sq.numerator // bound_sq.denominator) + 2
        c_floor = center.numerator // center.denominator
        for x in range(c_floor - R, c_floor + R + 1):
            diff = Fraction(x) - center
            new_norm = partial_norm + Bnorm[level] * diff * diff
            if new_norm <= best_norm:
                coords[level] = x
                dfs(level - 1, new_norm)
        coords[level] = 0

    dfs(d - 1, Fraction(0))
    return best_norm, best_vec


# ---------------------------------------------------------------------------
# SUITE 1: Scalar recurrence audit (all 6 ramified 2-adic classes + odd p)
# ---------------------------------------------------------------------------

def run_suite_1_recurrences():
    def mul_mod(x, y, d, m):
        a, b = x
        c, e = y
        return ((a * c + d * b * e) % m, (a * e + b * c) % m)

    def pow_mod(x, p, d, m):
        z = (1, 0)
        for _ in range(p):
            z = mul_mod(z, x, d, m)
        return z

    # Verify the 2-adic square-class bug in rounds/093/check.py:13:
    # -1 and 7 lie in the SAME class in Q_2^x/(Q_2^x)^2 since (-1)*7 = -7 = 1 mod 8,
    # whereas 10 (or -6) = 2*5 mod 16 is absent from [2, 3, 6, 7, -1, -2].
    assert (-1 * 7) % 8 == 1
    check_py_d2 = [2, 3, 6, 7, -1, -2]
    classes_present = set()
    for d in check_py_d2:
        if d % 2 == 1:
            classes_present.add((0, d % 8))
        else:
            classes_present.add((1, (d // 2) % 8))
    assert len(classes_present) == 5 and (1, 5) not in classes_present
    all_6_ram2 = [3, -1, 2, 6, 10, -2]
    classes_6 = {
        (0, d % 8) if d % 2 == 1 else (1, (d // 2) % 8) for d in all_6_ram2
    }
    assert len(classes_6) == 6

    rec_tests = 0
    odd_strong_tests = 0
    marked_ram2_d3_tests = 0
    marked_ram2_d2_tests = 0
    naive_plus_rejected = 0

    for p in (2, 3, 5, 7, 11):
        d_list = all_6_ram2 if p == 2 else [p, 2 * p, -p]
        m = p ** 10
        for d in d_list:
            for u, v in product(range(-6, 7), repeat=2):
                a, b = u, v
                a_pow = u % m
                for k in range(1, 9):
                    c, e = pow_mod((a, b), p, d, m)
                    a_pow = pow(a_pow, p, m)
                    # Trace-zero divisibility: p^k | b_k
                    assert e % (p ** k) == 0
                    # Doubled (p=2) or plain (odd p) successive congruence
                    assert ((2 if p == 2 else 1) * (c - a)) % (p ** k) == 0
                    if (c - a) % (p ** k) != 0:
                        naive_plus_rejected += 1
                    if p > 2:
                        # Repaired stronger congruence from k - v_p(i) + i/2 >= k + 1:
                        assert (c - a_pow) % (p ** (k + 1)) == 0
                        odd_strong_tests += 1
                    else:
                        # Ramified p = 2: a_{k+1} = a_k mod 2^k for k >= 1 (checked via k >= 2: c = a mod 2^(k-1))
                        if k >= 2:
                            assert (c - a) % (2 ** (k - 1)) == 0
                        if (u * u - d * v * v) % 2 == 0:
                            # y in maximal ideal p_2
                            if d % 4 == 3:
                                # D0 = 3 mod 4: BOTH 2^k | a_k and 2^k | b_k (NO factor-of-2 loss!)
                                assert c % (2 ** k) == 0 and e % (2 ** k) == 0
                                marked_ram2_d3_tests += 1
                            else:
                                # D0 = 2 mod 4: 2^(2k) | b_k (NO loss for minus sign!), 2*a_k in 2^k Z
                                assert e % (2 ** min(2 * k, 10)) == 0
                                assert (2 * c) % (2 ** k) == 0
                                marked_ram2_d2_tests += 1
                    rec_tests += 1
                    a, b = c, e

    # Explicit proof-gap witness at p=2, D0=2, y=1+sqrt(2):
    # a_k = a_0^(2^k) mod 2^k holds for ALL k=1..8, yet a_2 - a_1 = 14 != 0 mod 4!
    a, b = 1, 1
    seq_a = [a]
    for k in range(1, 9):
        a, b = a * a + 2 * b * b, 2 * a * b
        assert (a - 1) % (2 ** k) == 0
        seq_a.append(a)
    assert seq_a[0] == 1 and seq_a[1] == 3 and seq_a[2] == 17
    assert (seq_a[2] - seq_a[1]) % 4 == 2

    return {
        "rec_tests": rec_tests,
        "odd_strong_tests": odd_strong_tests,
        "marked_ram2_d3_tests": marked_ram2_d3_tests,
        "marked_ram2_d2_tests": marked_ram2_d2_tests,
        "naive_plus_rejected": naive_plus_rejected,
    }


# ---------------------------------------------------------------------------
# SUITES 2-5: True q-Witt lattices, straightening U, lower & upper bounds, SVP
# ---------------------------------------------------------------------------

def get_pure_dual_basis(D0: int, N: int, U: list, B_J: list, G_tr: list, sign: str) -> list:
    """Exact Z-basis (columns in u_a or v_a coords) of D^+- = D cap H_N^+-."""
    _, half = disc_and_basis(D0)
    dim = 2 * N
    GUJ = mat_mul(G_tr, mat_mul(U, B_J))
    rows_P = []
    for a in range(N):
        if sign == "+":
            row = list(GUJ[2 * a])
        else:
            if half:
                row = [-GUJ[2 * a][j] + 2 * GUJ[2 * a + 1][j] for j in range(dim)]
            else:
                row = list(GUJ[2 * a + 1])
        rows_P.append(row)
    lcm_d = 1
    for r in rows_P:
        for x in r:
            lcm_d = lcm_d * x.denominator // gcd(lcm_d, x.denominator)
    mat_int = [[int(x * lcm_d) for x in r] for r in rows_P]
    H_int = hnf_columns(mat_int)
    H_frac = [[Fraction(H_int[i][j], lcm_d) for j in range(N)] for i in range(N)]
    return mat_inv_frac(mat_transpose(H_frac))


def run_suites_2_to_5():
    # Cover all 8 quadratic 2-adic behaviors (split: 17,-7; inert: 5,-3;
    # 6 ramified: 3,-1,2,6,10,-2; plus composite 14,15) and levels up to N=12.
    test_cases = [
        # Split at 2 (D0 = 1 mod 8)
        (17, [], 2), (17, [], 4), (17, [2], 4), (17, [], 6),
        (-7, [], 2), (-7, [], 4), (-7, [7], 6),
        # Inert at 2 (D0 = 5 mod 8)
        (5, [], 2), (5, [], 3), (5, [], 4), (5, [], 6), (5, [], 9),
        (5, [2], 6), (5, [5], 6), (5, [5], 10),
        (-3, [], 2), (-3, [], 4), (-3, [3], 6), (-3, [], 9),
        # Ramified at 2, D0 = 3 mod 4 (classes 3 and 7/-1 mod 8)
        (3, [], 2), (3, [], 4), (3, [], 6), (3, [], 8), (3, [], 12),
        (3, [2], 2), (3, [2], 4), (3, [2], 8), (3, [3], 6), (3, [3], 12),
        (-1, [], 2), (-1, [], 4), (-1, [], 6), (-1, [], 8),
        (-1, [2], 1), (-1, [2], 2), (-1, [2], 4), (-1, [2], 8),
        (15, [3, 5], 2), (15, [3, 5], 4),
        # Ramified at 2, D0 = 2 mod 4 (all 4 even classes: 2, 6, 10, -2 mod 16)
        (2, [], 2), (2, [], 4), (2, [], 6), (2, [], 8),
        (2, [2], 2), (2, [2], 4), (2, [2], 6), (2, [2], 8),
        (6, [], 4), (6, [], 6), (6, [], 12), (6, [2], 4), (6, [3], 6), (6, [2, 3], 2), (6, [2, 3], 4), (6, [2, 3], 8),
        (10, [], 2), (10, [], 4), (10, [2], 4), (10, [5], 2), (10, [5], 4), (10, [2, 5], 2), (10, [2, 5], 4), (10, [2, 5], 8),
        (-2, [], 2), (-2, [], 4), (-2, [], 8), (-2, [2], 2), (-2, [2], 4),
        (14, [2, 7], 2), (14, [2, 7], 4),
    ]

    counts = {
        "lattice_cases": 0,
        "witt_carry_checks": 0,
        "straightening_local_checks": 0,
        "lower_bound_eval_checks": 0,
        "upper_bound_dual_checks": 0,
        "v_plus_in_count": 0,
        "v_plus_out_count": 0,
        "sharpened_unmarked2_checks": 0,
        "svp_exact_checks": 0,
    }

    for D0, marks, N in test_cases:
        Delta, half = disc_and_basis(D0)
        y_basis, norm_gamma, g_ur, g_ram = gamma_basis(D0, marks)
        B_J, B_D, G_tr = build_J_and_D_from_ideal(D0, y_basis, norm_gamma, N)
        G_par = build_parseval_gram(D0, N)
        B_J_inv = mat_inv_frac(B_J)
        dim = 2 * N

        # Suite 2 structural checks: exact duality, q-closure, sigma-invariance, Witt-carry closure
        I_check = mat_mul(mat_mul(mat_transpose(B_J), G_tr), B_D)
        assert all(I_check[i][j] == (1 if i == j else 0) for i in range(dim) for j in range(dim))

        # q-multiplication closure on J_N
        for col_idx in range(dim):
            col = [B_J[i][col_idx] for i in range(dim)]
            q_col = [col[(i - 2) % dim] for i in range(dim)]
            assert check_in_lattice(q_col, B_J_inv)

        # sigma-invariance on J_N
        Sigma = build_sigma_matrix(D0, N)
        Sig_BJ = mat_mul(Sigma, B_J)
        for col_idx in range(dim):
            assert check_in_lattice([Sig_BJ[i][col_idx] for i in range(dim)], B_J_inv)

        # Direct nonlinear Teichmuller generator membership (verify Witt carries lie in B_J)
        pf = prime_factors(N)
        for p, j in pf.items():
            pj = p ** j
            L = N // pj
            ep = L * pow(L, -1, pj) if L > 1 else 1
            E = {}
            for m in range(1, j + 1):
                step = p ** (j - m)
                pm = p ** m
                vec_E = [Fraction(0)] * pj
                for t in range(pm):
                    vec_E[t * step] = Fraction(1, pm)
                E[m] = vec_E
            for c1, c2 in ((1, 1), (1, -1), (2, 1)):
                y = (c1 * y_basis[0][0] + c2 * y_basis[1][0], c1 * y_basis[0][1] + c2 * y_basis[1][1])
                cs = [f_pow(y, p ** (j - s), D0, half) for s in range(j + 1)]
                poly = [(Fraction(0), Fraction(0))] * pj
                poly[0] = cs[j]
                for s in range(j):
                    diff = (cs[s][0] - cs[s + 1][0], cs[s][1] - cs[s + 1][1])
                    if diff != (0, 0):
                        Em = E[j - s]
                        for idx in range(pj):
                            if Em[idx] != 0:
                                poly[idx] = (
                                    poly[idx][0] + diff[0] * Em[idx],
                                    poly[idx][1] + diff[1] * Em[idx],
                                )
                # Embed into J_N via L^2 scaling (unit at p, kills denominators at other primes)
                vec = [Fraction(0)] * dim
                for a_p in range(pj):
                    idx = (a_p * ep) % N
                    vec[2 * idx] += poly[a_p][0] * (L * L)
                    vec[2 * idx + 1] += poly[a_p][1] * (L * L)
                # Check vec in (J_N)_p, i.e. coordinates in B_J have v_p >= 0
                coords = mat_vec(B_J_inv, vec)
                assert all(c == 0 or v_p_frac(c, p) >= 0 for c in coords)
                counts["witt_carry_checks"] += 1

        # Exact closed-form sign ratio (l_- / l_+)^2 == D_mark / D_unmark
        vp, vm, u_plus, v_minus_c = get_I_plus_minus(D0, marks)
        lp_sq = f_norm_sq(vp, D0, half)
        lm_sq = f_norm_sq(vm, D0, half)
        D_mark = gcd(abs(D0), g_ram)
        D_unmark = abs(D0) // D_mark
        assert lm_sq / lp_sq == Fraction(D_mark, D_unmark)

        # Suite 3: Straightening involution U checks
        U = build_straighten_matrix(D0, marks, N)
        U2 = mat_mul(U, U)
        assert all(U2[i][j] == (1 if i == j else 0) for i in range(dim) for j in range(dim))
        UT = mat_transpose(U)
        assert mat_mul(mat_mul(UT, G_tr), U) == G_tr
        assert mat_mul(mat_mul(UT, G_par), U) == G_par
        assert mat_mul(U, Sigma) == mat_mul(Sigma, U)

        UJ = mat_mul(U, B_J)
        UD = mat_mul(U, B_D)
        # Verify UD == (UJ)^*
        I_ud = mat_mul(mat_mul(mat_transpose(UJ), G_tr), UD)
        assert all(I_ud[i][j] == (1 if i == j else 0) for i in range(dim) for j in range(dim))

        # Local lattice equality checks at every prime p | N
        O_R_mat = [[Fraction(1 if i == j else 0) for j in range(dim)] for i in range(dim)]
        mark_set = set(marks)
        for p in pf:
            if p not in mark_set and prime_splitting(D0, p) != "ramified":
                # Straightened to O_F tensor R_N locally at p!
                assert check_local_lattice_eq(UJ, O_R_mat, p)
            else:
                # Preserved locally at p!
                assert check_local_lattice_eq(UJ, B_J, p)
            counts["straightening_local_checks"] += 1

        # Suite 4: Lower-bound coefficient/cyclotomic-evaluation checks on FULL Z-bases of D^+, D^-
        B_plus = 1
        B_minus = 1
        for p, j in pf.items():
            if p in mark_set:
                B_plus *= p ** j
            if p in mark_set or Delta % p == 0:
                B_minus *= p ** j

        for sign, B, gen_coeff in (("+", B_plus, u_plus), ("-", B_minus, v_minus_c)):
            M = N // B
            eB = M * pow(M, -1, B) if M > 1 else 1
            eM = B * pow(B, -1, M) if B > 1 else 0
            basis_pure = get_pure_dual_basis(D0, N, U, B_J, G_tr, sign)
            # Also verify every column of basis_pure really lies in D = U(D_N)
            for col_idx in range(N):
                coeffs = [basis_pure[a][col_idx] for a in range(N)]
                full_vec = [Fraction(0)] * dim
                for a in range(N):
                    if sign == "+":
                        full_vec[2 * a] = coeffs[a]
                    else:
                        if half:
                            full_vec[2 * a] = -coeffs[a]
                            full_vec[2 * a + 1] = 2 * coeffs[a]
                        else:
                            full_vec[2 * a + 1] = coeffs[a]
                ok_d, _ = check_in_dual(mat_vec(U, full_vec), B_J, G_tr)
                assert ok_d
                # Test every q_M^j_M coefficient evaluated at every primitive m-th root (m | B)
                phis = {m: cyclotomic_poly(m) for m in divisors(B)}
                for j_M in range(M):
                    poly_B = [coeffs[(i_B * eB + j_M * eM) % N] for i_B in range(B)]
                    for m in divisors(B):
                        rem = poly_mod_monic(poly_B, phis[m])
                        for c in rem:
                            assert (c / gen_coeff).denominator == 1
                            counts["lower_bound_eval_checks"] += 1

        # Suite 5: Upper-bound true q-Witt dual membership tests for BOTH signs
        vec_p1 = vec_eB_times_v(vp, B_plus, N)
        vec_p2 = [2 * x for x in vec_p1]
        vec_m1 = vec_eB_times_v(vm, B_minus, N)
        vec_m2 = [2 * x for x in vec_m1]

        w_p1 = mat_vec(U, vec_p1)
        w_p2 = mat_vec(U, vec_p2)
        w_m1 = mat_vec(U, vec_m1)
        w_m2 = mat_vec(U, vec_m2)

        # Exact Parseval norms of untwisted vectors
        assert parseval_norm_sq(w_p1, G_par) == lp_sq / B_plus
        assert parseval_norm_sq(w_p2, G_par) == 4 * lp_sq / B_plus
        assert parseval_norm_sq(w_m1, G_par) == lm_sq / B_minus
        assert parseval_norm_sq(w_m2, G_par) == 4 * lm_sq / B_minus

        # 2 v_+ e_{B_+}, 2 v_- e_{B_-}, AND v_- e_{B_-} (without 2!) are ALWAYS in D_N!
        ok_p2, _ = check_in_dual(w_p2, B_J, G_tr)
        ok_m1, _ = check_in_dual(w_m1, B_J, G_tr)
        ok_m2, _ = check_in_dual(w_m2, B_J, G_tr)
        assert ok_p2 and ok_m1 and ok_m2
        counts["upper_bound_dual_checks"] += 3

        # Exact dichotomy for v_+ e_{B_+} (without the factor of 2!)
        ok_p1, bad_p1 = check_in_dual(w_p1, B_J, G_tr)
        j2 = pf.get(2, 0)
        ram2 = (Delta % 2 == 0)
        mark2 = (2 in mark_set)
        expected_p1_in = True
        if ram2 and j2 >= 1:
            if not mark2:
                # Unmarked ramified 2 | M_+: fails for D0 = 3 mod 4 (j2 >= 1) and D0 = 2 mod 4 (j2 >= 2)
                if (D0 % 4 == 3) or (D0 % 4 == 2 and j2 >= 2):
                    expected_p1_in = False
            else:
                # Marked ramified 2 | B_+: fails iff D0 = 2 mod 4 (j2 >= 1)
                if D0 % 4 == 2:
                    expected_p1_in = False
        assert ok_p1 == expected_p1_in, (
            f"Dichotomy mismatch for D0={D0}, marks={marks}, N={N}: got {ok_p1}, expected {expected_p1_in}"
        )
        if ok_p1:
            counts["v_plus_in_count"] += 1
        else:
            assert bad_p1.denominator == 2
            counts["v_plus_out_count"] += 1
        counts["upper_bound_dual_checks"] += 1

        # Sharpened unmarked-ramified-2 plus vector v_+ * (1 + q^{N/2}) * e_{B_+}
        if ram2 and (not mark2) and j2 >= 1:
            w_sharp = mat_vec(U, vec_sharpened_unmarked2_plus(vp, B_plus, N))
            ok_sh, _ = check_in_dual(w_sharp, B_J, G_tr)
            assert ok_sh
            assert parseval_norm_sq(w_sharp, G_par) == 2 * lp_sq / B_plus
            counts["sharpened_unmarked2_checks"] += 1

        counts["lattice_cases"] += 1

    # Exact SVP sharpness checks (zero floats!)
    svp_specs = [
        # (D0, marks, N, expected_ratio_sq = lam1^2 / min(l+^2/B+, l-^2/B-))
        (-1, [2], 1, Fraction(1, 2)),       # Sharp lower endpoint: -1/2 log 2
        (-1, [2], 2, Fraction(1, 1)),       # Exact match at N=2
        (-1, [2], 4, Fraction(1, 1)),       # Exact match at N=4
        (3, [], 2, Fraction(1, 1)),         # Minus sign wins cleanly (0 loss)
        (3, [], 4, Fraction(1, 1)),         # Minus sign wins cleanly (0 loss)
        (2, [], 2, Fraction(1, 1)),         # Minus sign wins cleanly (0 loss)
        (2, [], 4, Fraction(1, 1)),         # Minus sign wins cleanly (0 loss)
        (15, [3, 5], 2, Fraction(2, 1)),    # Sharp unmarked-ramified-2 +1/2 log 2
        (15, [3, 5], 4, Fraction(2, 1)),    # Sharp unmarked-ramified-2 +1/2 log 2
        (2, [2], 2, Fraction(2, 1)),        # Minus wins over doubled plus: +1/2 log 2
        (2, [2], 4, Fraction(2, 1)),        # Minus wins over doubled plus: +1/2 log 2
        (6, [2, 3], 2, Fraction(4, 1)),     # Sharp upper endpoint: +log 2!
        (6, [2, 3], 4, Fraction(4, 1)),     # Sharp upper endpoint: +log 2!
        (10, [2, 5], 2, Fraction(4, 1)),    # Sharp upper endpoint: +log 2!
        (10, [2, 5], 4, Fraction(4, 1)),    # Sharp upper endpoint: +log 2!
        (14, [2, 7], 2, Fraction(4, 1)),    # Sharp upper endpoint: +log 2!
        (14, [2, 7], 4, Fraction(4, 1)),    # Sharp upper endpoint: +log 2!
        # Sign crossover family D0=10, marks=[5]: + wins at N=2 (0 loss!), - wins at N=4 (0 loss!)
        (10, [5], 2, Fraction(1, 1)),
        (10, [5], 4, Fraction(1, 1)),
        # Unramified-prime SVP checks (inert unmarked, split unmarked, inert marked)
        (5, [], 3, Fraction(1, 1)),         # Inert unmarked p=3: U nontrivial, 0 loss
        (17, [], 2, Fraction(1, 1)),        # Split unmarked p=2: 0 loss
        (5, [2], 2, Fraction(1, 1)),        # Inert marked p=2: 0 loss
    ]
    for D0, marks, N, exp_ratio_sq in svp_specs:
        Delta, half = disc_and_basis(D0)
        y_basis, ng, _, _ = gamma_basis(D0, marks)
        _, B_D, _ = build_J_and_D_from_ideal(D0, y_basis, ng, N)
        G_par = build_parseval_gram(D0, N)
        lam1_sq, _ = exact_svp(B_D, G_par)
        vp, vm, _, _ = get_I_plus_minus(D0, marks)
        lp_sq = f_norm_sq(vp, D0, half)
        lm_sq = f_norm_sq(vm, D0, half)
        pf = prime_factors(N)
        B_plus = 1
        B_minus = 1
        for p, j in pf.items():
            if p in marks:
                B_plus *= p ** j
            if p in marks or Delta % p == 0:
                B_minus *= p ** j
        ref_sq = min(lp_sq / B_plus, lm_sq / B_minus)
        ratio_sq = lam1_sq / ref_sq
        # Verify universal sharpened bounds 1/2 <= ratio_sq <= 4 AND exact witness value
        assert Fraction(1, 2) <= ratio_sq <= Fraction(4, 1)
        assert ratio_sq == exp_ratio_sq, f"SVP mismatch D0={D0}, marks={marks}, N={N}: {ratio_sq} != {exp_ratio_sq}"
        counts["svp_exact_checks"] += 1

    # Verify explicit crossover direction and exact Parseval squared norms on D0=10, marks=[5]
    vp10, vm10, _, _ = get_I_plus_minus(10, [5])
    assert f_norm_sq(vp10, 10, False) == Fraction(1, 50)
    assert f_norm_sq(vm10, 10, False) == Fraction(1, 20)
    assert f_norm_sq(vp10, 10, False) / 1 == Fraction(1, 50) < f_norm_sq(vm10, 10, False) / 2  # N=2: 1/50 < 1/40 (+ wins)
    assert f_norm_sq(vm10, 10, False) / 2 == Fraction(1, 40)
    assert f_norm_sq(vm10, 10, False) / 4 == Fraction(1, 80) < f_norm_sq(vp10, 10, False) / 1  # N=4: 1/80 < 1/50 (- wins)

    # Verify §4.4 ghost-coordinate bounds on full dual Z-basis B_D for D0=2*q (q=3,5,7), marks=[2,q], N=2:
    # For every column of B_D, ghost coords (u0 + w0*sqrt(2q), u1 + w1*sqrt(2q)) obey:
    #   u0 + w1, u0 - w1, u1 in (1/(2q))*Z and w0, w1 in (1/(4q))*Z,
    # and the local generators V_2(sqrt(2q)), tau_1(sqrt(2q)), q*tau_1(sqrt(2q)) lie in J_2 globally
    # while tau_1(2) lies in (J_2)_2 locally at 2 (NOT at p|q)!
    for q_odd in (3, 5, 7):
        D0 = 2 * q_odd
        y_basis, ng, _, _ = gamma_basis(D0, [2, q_odd])
        B_J, B_D, G_tr = build_J_and_D_from_ideal(D0, y_basis, ng, 2)
        for col_idx in range(4):
            # In R_2 = Q[q]/(q^2-1): vec = [a0, b0, a1, b1] = (a0 + b0*sqrt) + (a1 + b1*sqrt)*q
            # Ghost at q=1: u0 = a0+a1, w0 = b0+b1; ghost at q=-1: u1 = a0-a1, w1 = b0-b1
            u0 = B_D[0][col_idx] + B_D[2][col_idx]
            w0 = B_D[1][col_idx] + B_D[3][col_idx]
            u1 = B_D[0][col_idx] - B_D[2][col_idx]
            w1 = B_D[1][col_idx] - B_D[3][col_idx]
            assert ((u0 + w1) * (2 * q_odd)).denominator == 1
            assert ((u0 - w1) * (2 * q_odd)).denominator == 1
            assert (u1 * (2 * q_odd)).denominator == 1
            assert (w0 * (4 * q_odd)).denominator == 1
            assert (w1 * (4 * q_odd)).denominator == 1
        # Verify tau_1(2) = (4, 2) -> poly 3 + q is in (J_2)_2 locally at 2, and NOT in (J_2)_q_odd!
        tau1_2 = [Fraction(3), Fraction(0), Fraction(1), Fraction(0)]
        coords_t2 = mat_vec(mat_inv_frac(B_J), tau1_2)
        assert all(c == 0 or v_p_frac(c, 2) >= 0 for c in coords_t2)
        assert any(c != 0 and v_p_frac(c, q_odd) < 0 for c in coords_t2)
        counts["svp_exact_checks"] += 1

    # Verify N=8 pure-plus doubling persists at j=3 for D0=2*q (q=3,5), marks=[2,q]:
    # Every vector in D^+ has 2*v_+ (not v_+) as its evaluation lattice at every m | 8!
    for D0, q_odd in ((6, 3), (10, 5)):
        marks = [2, q_odd]
        N = 8
        y_basis, ng, _, _ = gamma_basis(D0, marks)
        B_J, _, G_tr = build_J_and_D_from_ideal(D0, y_basis, ng, N)
        U = build_straighten_matrix(D0, marks, N)
        _, _, u_plus, _ = get_I_plus_minus(D0, marks)
        assert u_plus == Fraction(1, 4 * q_odd)
        basis_p = get_pure_dual_basis(D0, N, U, B_J, G_tr, "+")
        for col_idx in range(N):
            poly = [basis_p[a][col_idx] for a in range(N)]
            for m in (1, 2, 4, 8):
                rem = poly_mod_monic(poly, cyclotomic_poly(m))
                # Every coefficient lies in (2 * u_plus) * Z = (1 / (2*q_odd)) * Z!
                assert all((c / (2 * u_plus)).denominator == 1 for c in rem)
        counts["svp_exact_checks"] += 1

    return counts


# ---------------------------------------------------------------------------
# SUITE 6: Deliberate Mutated Failing Negative Controls
# ---------------------------------------------------------------------------

def expect_assertion_error(name: str, fn):
    try:
        fn()
    except AssertionError:
        return name
    raise RuntimeError(f"Negative control {name} unexpectedly PASSED instead of failing!")


def run_suite_6_negative_controls():
    caught = []

    # NC-1: Missing unramified Frobenius twist U at inert unmarked p=3 (D0=5, N=3)
    def nc1():
        D0, marks, N = 5, [], 3
        y_basis, ng, _, _ = gamma_basis(D0, marks)
        B_J, _, G_tr = build_J_and_D_from_ideal(D0, y_basis, ng, N)
        U = build_straighten_matrix(D0, marks, N)
        _, vm, _, _ = get_I_plus_minus(D0, marks)
        # Valid setup: twisted vector IS in D_3
        v_const = vec_eB_times_v(vm, 1, N)
        ok_good, _ = check_in_dual(mat_vec(U, v_const), B_J, G_tr)
        assert ok_good
        # Mutated claim: omit twist U^{-1} (claim untwisted v_- * 1 in D_3)
        ok_bad, bad_val = check_in_dual(v_const, B_J, G_tr)
        assert ok_bad, f"Expected failure: untwisted pairing = {bad_val}"

    caught.append(expect_assertion_error("NC-1_missing_unramified_twist", nc1))

    # NC-2: Wrong twist exponent phi_p^{+(j-r)} on cubic unramified extension F_8 / F_2 (f=3, p=2, j=1)
    def nc2():
        # F_8 = F_2[t]/(t^3 + t + 1); Frobenius phi(x) = x^2 mod (t^3 + t + 1)
        def mul_f8(a, b):
            res = 0
            for i in range(3):
                if (b >> i) & 1:
                    res ^= (a << i)
            for i in range(4, 2, -1):
                if (res >> i) & 1:
                    res ^= (0b1011 << (i - 3))
            return res

        def phi(a):
            return mul_f8(a, a)

        def phi_inv(a):
            return phi(phi(a))

        t = 0b010  # t
        # Valid setup: phi has order 3, (phi(t), t) lies in W_1(U) mod 2 (a_0 = phi(b_1)),
        # and BOTH phi^r and phi^{-(1-r)} straighten (a_0, b_1) to equal residues mod 2:
        assert phi(phi(phi(t))) == t and phi(phi(t)) != t
        a0, b1 = phi(t), t
        assert a0 == phi(b1)                       # phi^r gives (a0, phi(b1)): equal!
        assert phi_inv(a0) == b1                   # phi^{-(1-r)} gives (phi^{-1}(a0), b1): equal!
        # Mutated claim: literal Sparse.md:16 exponent phi^{+(1-r)} gives (phi(a0), b1) equal:
        assert phi(a0) == b1, "Positive exponent phi^{+(j-r)} fails for degree f=3!"

    caught.append(expect_assertion_error("NC-2_cubic_positive_twist_exponent", nc2))

    # NC-3a: Dropped ramified-2 factor of 2 in unmarked plus case, D0 = 3 mod 4 (D0=3, N=2)
    def nc3a():
        D0, marks, N = 3, [], 2
        y_basis, ng, _, _ = gamma_basis(D0, marks)
        B_J, _, G_tr = build_J_and_D_from_ideal(D0, y_basis, ng, N)
        vp, _, _, _ = get_I_plus_minus(D0, marks)
        v_p1 = vec_eB_times_v(vp, 1, N)
        # Valid setup: 2 v_+ * 1 IS in D_2
        assert check_in_dual([2 * x for x in v_p1], B_J, G_tr)[0]
        # Mutated claim: drop factor of 2 -> v_+ * 1 in D_2
        ok_bad, bad_val = check_in_dual(v_p1, B_J, G_tr)
        assert ok_bad, f"Expected failure: pairing = {bad_val}"

    caught.append(expect_assertion_error("NC-3a_dropped_2_unmarked_ram2_D3mod4", nc3a))

    # NC-3b: Dropped ramified-2 factor of 2 in unmarked plus case, D0 = 2 mod 4 (D0=2, N=4)
    def nc3b():
        D0, marks = 2, []
        y_basis, ng, _, _ = gamma_basis(D0, marks)
        vp, _, _, _ = get_I_plus_minus(D0, marks)
        # Valid setup: v_+ * 1 passes at N=2, and 2 v_+ * 1 passes at N=4
        B_J2, _, G_tr2 = build_J_and_D_from_ideal(D0, y_basis, ng, 2)
        assert check_in_dual(vec_eB_times_v(vp, 1, 2), B_J2, G_tr2)[0]
        B_J4, _, G_tr4 = build_J_and_D_from_ideal(D0, y_basis, ng, 4)
        v_p1_4 = vec_eB_times_v(vp, 1, 4)
        assert check_in_dual([2 * x for x in v_p1_4], B_J4, G_tr4)[0]
        # Mutated claim: drop factor of 2 at N=4 -> v_+ * 1 in D_4
        ok_bad, bad_val = check_in_dual(v_p1_4, B_J4, G_tr4)
        assert ok_bad, f"Expected failure: pairing = {bad_val}"

    caught.append(expect_assertion_error("NC-3b_dropped_2_unmarked_ram2_D2mod4_N4", nc3b))

    # NC-4: Dropped ramified-2 factor of 2 in marked plus case, D0 = 2 mod 4 (D0=2, marks=[2], N=2)
    def nc4():
        D0, marks, N = 2, [2], 2
        y_basis, ng, _, _ = gamma_basis(D0, marks)
        B_J, _, G_tr = build_J_and_D_from_ideal(D0, y_basis, ng, N)
        vp, vm, _, _ = get_I_plus_minus(D0, marks)
        v_p1 = vec_eB_times_v(vp, 2, N)
        # Valid setup: 2 v_+ e_2 and v_- e_2 are in D_2
        assert check_in_dual([2 * x for x in v_p1], B_J, G_tr)[0]
        assert check_in_dual(vec_eB_times_v(vm, 2, N), B_J, G_tr)[0]
        # Mutated claim: drop factor of 2 -> v_+ e_2 in D_2
        ok_bad, bad_val = check_in_dual(v_p1, B_J, G_tr)
        assert ok_bad, f"Expected failure: pairing = {bad_val}"

    caught.append(expect_assertion_error("NC-4_dropped_2_marked_ram2_D2mod4", nc4))

    # NC-5a: Wrong sign B assignment in upper bound (using B_- = 3 for plus sign at unmarked ramified p=3)
    def nc5a():
        D0, marks, N = 3, [], 3
        y_basis, ng, _, _ = gamma_basis(D0, marks)
        B_J, _, G_tr = build_J_and_D_from_ideal(D0, y_basis, ng, N)
        vp, vm, _, _ = get_I_plus_minus(D0, marks)
        # Valid setup: v_+ e_1 and v_- e_3 are in D_3
        assert check_in_dual(vec_eB_times_v(vp, 1, N), B_J, G_tr)[0]
        assert check_in_dual(vec_eB_times_v(vm, 3, N), B_J, G_tr)[0]
        # Mutated claim: use B_- = 3 for plus sign (2 v_+ e_3 in D_3)
        ok_bad, bad_val = check_in_dual([2 * x for x in vec_eB_times_v(vp, 3, N)], B_J, G_tr)
        assert ok_bad, f"Expected failure: pairing = {bad_val}"

    caught.append(expect_assertion_error("NC-5a_wrong_sign_B_upper_bound", nc5a))

    # NC-5b: Wrong sign B assignment in lower bound (dropping ramified p=3 from B_- for D^-)
    def nc5b():
        D0, marks, N = 3, [], 3
        y_basis, ng, _, _ = gamma_basis(D0, marks)
        B_J, _, G_tr = build_J_and_D_from_ideal(D0, y_basis, ng, N)
        U = build_straighten_matrix(D0, marks, N)
        _, _, _, v_minus_c = get_I_plus_minus(D0, marks)
        basis_m = get_pure_dual_basis(D0, N, U, B_J, G_tr, "-")
        # Valid setup: with B = B_- = 3 (M = 1), evaluations at m=1,3 lie in (I cap F^-) tensor Z[zeta_m]
        for col_idx in range(N):
            poly = [basis_m[a][col_idx] for a in range(N)]
            for m in (1, 3):
                rem = poly_mod_monic(poly, cyclotomic_poly(m))
                assert all((c / v_minus_c).denominator == 1 for c in rem)
        # Mutated claim: drop ramified 3 from B_- (use B = 1, M = 3) -> every q-coeff lies in I cap F^-
        for col_idx in range(N):
            for a in range(N):
                assert (basis_m[a][col_idx] / v_minus_c).denominator == 1

    caught.append(expect_assertion_error("NC-5b_dropped_ramified_from_B_minus_lower", nc5b))

    # NC-6: Fake dual membership projecting to conductor 1 in R_M at unmarked unramified prime (D0=5, N=3)
    def nc6():
        D0, marks, N = 5, [], 3
        y_basis, ng, _, _ = gamma_basis(D0, marks)
        B_J, _, G_tr = build_J_and_D_from_ideal(D0, y_basis, ng, N)
        U = build_straighten_matrix(D0, marks, N)
        vp, vm, _, _ = get_I_plus_minus(D0, marks)
        # Valid setup: U^{-1}(v_+ * 1) and U^{-1}(v_- * 1) are in D_3
        assert check_in_dual(mat_vec(U, vec_eB_times_v(vp, 1, N)), B_J, G_tr)[0]
        assert check_in_dual(mat_vec(U, vec_eB_times_v(vm, 1, N)), B_J, G_tr)[0]
        # Mutated claim: project also in good part M=3 -> 2 v_- e_3 in D_3
        ok_bad, bad_val = check_in_dual(mat_vec(U, [2 * x for x in vec_eB_times_v(vm, 3, N)]), B_J, G_tr)
        assert ok_bad, f"Expected failure: pairing = {bad_val}"

    caught.append(expect_assertion_error("NC-6_fake_dual_good_part_projection", nc6))

    # NC-7: Non-Galois-invariant ideal Gamma = p_11 (11 split in Q(sqrt(5)), N=2 with 2 inert)
    def nc7():
        D0, N = 5, 2
        _, half = disc_and_basis(D0)
        # In O_{Q(sqrt(5))} = Z[w] with w^2 = w + 1, 4^2 - 4 - 1 = 11, so p_11 = Z*11 + Z*(w - 4)
        y1 = (Fraction(11), Fraction(0))
        y2 = (Fraction(-4), Fraction(1))
        # Valid setup: ideal closure under w, norm 11, NOT sigma-invariant, valid J_2/D_2
        for y in (y1, y2):
            wy = f_mul((Fraction(0), Fraction(1)), y, D0, half)
            c2 = wy[1] / y2[1]
            c1 = (wy[0] - c2 * y2[0]) / y1[0]
            assert c1.denominator == 1 and c2.denominator == 1
        sy2 = f_sigma(y2, D0, half)  # (-3, -1): (-3 - 4)/11 = -7/11 not integer
        assert ((sy2[0] - (sy2[1] / y2[1]) * y2[0]) / y1[0]).denominator != 1
        B_J, B_D, G_tr = build_J_and_D_from_ideal(D0, [y1, y2], 11, N)
        U = build_straighten_matrix(D0, [], N)  # U_2 twists at inert unmarked 2
        # Mutated claim: U_2 preserves (J_2)_11 (and (1+sigma) preserves D_2)
        assert check_local_lattice_eq(mat_mul(U, B_J), B_J, 11)

    caught.append(expect_assertion_error("NC-7_non_galois_invariant_ideal", nc7))

    # NC-8: Proof-gap control on Sparse.md:30 (a_k = a^p^k mod p^k does NOT imply a_k = a_{k-1} mod p^k)
    def nc8():
        # Valid setup: at p=2, D0=2, y = 1 + sqrt(2), a_k = a_0^{2^k} mod 2^k for all k=1..8
        a, b = 1, 1
        seq = [a]
        for k in range(1, 9):
            a, b = a * a + 2 * b * b, 2 * a * b
            assert (a - 1) % (2 ** k) == 0
            seq.append(a)
        # Mutated claim (literal step of Sparse.md:30 without mod p^(k+1)): a_k = a_{k-1} mod p^k
        for k in range(1, 9):
            assert (seq[k] - seq[k - 1]) % (2 ** k) == 0

    caught.append(expect_assertion_error("NC-8_proof_gap_mod_pk_vs_pkplus1", nc8))

    return caught


def main():
    s1 = run_suite_1_recurrences()
    s25 = run_suites_2_to_5()
    ncs = run_suite_6_negative_controls()

    print("=== Sign Exact Zero-Float Verification Summary ===")
    print(f"suite1_rec_tests={s1['rec_tests']}")
    print(f"suite1_odd_strong_mod_pkplus1_tests={s1['odd_strong_tests']}")
    print(f"suite1_marked_ram2_d3mod4_tests={s1['marked_ram2_d3_tests']}")
    print(f"suite1_marked_ram2_d2mod4_tests={s1['marked_ram2_d2_tests']}")
    print(f"suite1_naive_plus_congruences_rejected={s1['naive_plus_rejected']}")
    print(f"suite2_5_lattice_cases={s25['lattice_cases']}")
    print(f"suite2_witt_carry_checks={s25['witt_carry_checks']}")
    print(f"suite3_straightening_local_checks={s25['straightening_local_checks']}")
    print(f"suite4_lower_bound_eval_checks={s25['lower_bound_eval_checks']}")
    print(f"suite5_upper_bound_dual_checks={s25['upper_bound_dual_checks']}")
    print(f"suite5_v_plus_in_count={s25['v_plus_in_count']}")
    print(f"suite5_v_plus_out_count={s25['v_plus_out_count']}")
    print(f"suite5_sharpened_unmarked2_checks={s25['sharpened_unmarked2_checks']}")
    print(f"suite5_svp_exact_checks={s25['svp_exact_checks']}")
    print(f"suite6_negative_controls_caught={len(ncs)}")
    for nc in ncs:
        print(f"  caught: {nc}")
    total_checks = (
        s1["rec_tests"]
        + s1["odd_strong_tests"]
        + s1["marked_ram2_d3_tests"]
        + s1["marked_ram2_d2_tests"]
        + s25["lattice_cases"]
        + s25["witt_carry_checks"]
        + s25["straightening_local_checks"]
        + s25["lower_bound_eval_checks"]
        + s25["upper_bound_dual_checks"]
        + s25["sharpened_unmarked2_checks"]
        + s25["svp_exact_checks"]
    )
    print(f"total_positive_checks={total_checks}")
    print("VERDICT=passed")


if __name__ == "__main__":
    main()
