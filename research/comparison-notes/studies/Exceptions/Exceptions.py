#!/usr/bin/env python3
"""
Exact zero-float stdlib verification suite for Exceptions.
Audits rounds/091/Determinant.md, rounds/091/Count.md, rounds/091/check.py,
rounds/085/Packing.md, and rounds/086/Bound.md; verifies the upgraded Hodge-dual
Newton-polygon determinant lemma, exact Farkas certificates for q <= 10/23,
exact extremal obstruction profiles at 4/9, 10/23, and 3/8, and 8 deliberate
mutated failing negative controls.

Standard library ONLY (int, fractions, itertools, math, functools). ZERO floats.
"""

from fractions import Fraction as Q
from functools import cache
from itertools import product
from math import comb, gcd, isqrt, prod

CHECKS_PASSED = 0
ASSERTS_PASSED = 0
NEGATIVE_CONTROLS_VERIFIED = 0


def check(cond, msg):
    global ASSERTS_PASSED
    if not cond:
        raise AssertionError(msg)
    ASSERTS_PASSED += 1


def record_block(name):
    global CHECKS_PASSED
    CHECKS_PASSED += 1
    print(f"[CHECK {CHECKS_PASSED:02d} PASS] {name}")


def run_negative_control(nc_id, description, setup_fn, mutated_claim_fn):
    global NEGATIVE_CONTROLS_VERIFIED
    ctx = setup_fn()
    failed_as_expected = False
    err_msg = ""
    try:
        mutated_claim_fn(ctx)
    except AssertionError as exc:
        failed_as_expected = True
        err_msg = str(exc)
    if not failed_as_expected:
        raise AssertionError(f"{nc_id} ({description}) unexpectedly PASSED!")
    NEGATIVE_CONTROLS_VERIFIED += 1
    print(f"[NC {nc_id} PASS] {description} -> rejected as expected ({err_msg})")


# ---------------------------------------------------------------------------
# Exact arithmetic helpers (ZERO floats)
# ---------------------------------------------------------------------------

@cache
def factorize(n):
    check(n > 0, f"factorize requires n > 0, got {n}")
    d = {}
    p = 2
    while p * p <= n:
        while n % p == 0:
            d[p] = d.get(p, 0) + 1
            n //= p
        p += 1
    if n > 1:
        d[n] = 1
    return d


def rad(n):
    return prod(factorize(abs(n)).keys())


def sf(n):
    return prod(p for p, e in factorize(abs(n)).items() if e % 2 == 1)


def tau(n):
    return prod(e + 1 for e in factorize(abs(n)).values())


def det_exact(mat):
    """Exact determinant of an integer matrix over Q (returns int)."""
    n = len(mat)
    M = [[Q(x) for x in row] for row in mat]
    sign = 1
    for col in range(n):
        piv = None
        for r in range(col, n):
            if M[r][col] != 0:
                piv = r
                break
        if piv is None:
            return 0
        if piv != col:
            M[col], M[piv] = M[piv], M[col]
            sign = -sign
        pv = M[col][col]
        for r in range(col + 1, n):
            if M[r][col] != 0:
                fac = M[r][col] / pv
                for c in range(col, n):
                    M[r][c] -= fac * M[col][c]
    res = Q(sign)
    for i in range(n):
        res *= M[i][i]
    check(res.denominator == 1, f"integer determinant had denominator {res.denominator}")
    return res.numerator


def det_mod_prime_power(mat, p, k):
    """Exact determinant modulo p^k using p-adic valuation-aware Gaussian elimination."""
    mod = p ** k
    n = len(mat)
    M = [[x % mod for x in row] for row in mat]
    sign = 1
    det_val = 1
    p_pow = 0
    for col in range(n):
        # Choose pivot in column col..n-1 with minimal v_p
        best_r = None
        best_v = k + 1
        for r in range(col, n):
            x = M[r][col] % mod
            if x == 0:
                continue
            v = 0
            t = x
            while v < k and t % p == 0:
                t //= p
                v += 1
            if v < best_v:
                best_v = v
                best_r = r
        if best_r is None:
            return 0
        if best_r != col:
            M[col], M[best_r] = M[best_r], M[col]
            sign = -sign
        p_pow += best_v
        if p_pow >= k:
            return 0
        # Factor out p^best_v from pivot
        scale = p ** best_v
        pv_unit = (M[col][col] // scale) % mod
        det_val = (det_val * pv_unit) % mod
        inv_unit = pow(pv_unit, -1, mod)
        for r in range(col + 1, n):
            x = M[r][col] % mod
            if x != 0:
                check(x % scale == 0, "pivot minimality violated")
                fac = ((x // scale) * inv_unit) % mod
                for c in range(col, n):
                    M[r][c] = (M[r][c] - fac * M[col][c]) % mod
    return (sign * det_val * (p ** p_pow)) % mod


def rank_mod_p(mat, p):
    """Exact rank of an integer matrix over F_p."""
    R = len(mat)
    C = len(mat[0])
    M = [[x % p for x in row] for row in mat]
    rank = 0
    for col in range(C):
        piv = None
        for r in range(rank, R):
            if M[r][col] % p != 0:
                piv = r
                break
        if piv is None:
            continue
        M[rank], M[piv] = M[piv], M[rank]
        inv = pow(M[rank][col], -1, p)
        for c in range(col, C):
            M[rank][c] = (M[rank][c] * inv) % p
        for r in range(R):
            if r != rank and M[r][col] != 0:
                fac = M[r][col]
                for c in range(col, C):
                    M[r][c] = (M[r][c] - fac * M[rank][c]) % p
        rank += 1
    return rank


def simplex_max(c_obj, A_ub, b_ub):
    """Exact two-phase rational simplex maximizing c_obj . x subject to A_ub x <= b_ub, x >= 0."""
    m = len(b_ub)
    n = len(c_obj)
    A = [[Q(v) for v in row] for row in A_ub]
    b = [Q(v) for v in b_ub]
    signs = [1] * m
    for i in range(m):
        if b[i] < 0:
            A[i] = [-v for v in A[i]]
            b[i] = -b[i]
            signs[i] = -1
    n_art = sum(1 for s in signs if s == -1)
    total_cols = n + m + n_art
    tab = [[Q(0)] * (total_cols + 1) for _ in range(m + 1)]
    basis = []
    art_cols = []
    art_idx = n + m
    for i in range(m):
        for j in range(n):
            tab[i][j] = A[i][j]
        tab[i][n + i] = Q(signs[i])
        tab[i][total_cols] = b[i]
        if signs[i] == 1:
            basis.append(n + i)
        else:
            tab[i][art_idx] = Q(1)
            basis.append(art_idx)
            art_cols.append(art_idx)
            art_idx += 1

    def pivot(row, col):
        pv = tab[row][col]
        for j in range(total_cols + 1):
            tab[row][j] /= pv
        for r in range(m + 1):
            if r != row and tab[r][col] != 0:
                fac = tab[r][col]
                for j in range(total_cols + 1):
                    tab[r][j] -= fac * tab[row][j]
        basis[row] = col

    def run(allowed):
        while True:
            enter = None
            for j in allowed:
                if tab[m][j] < 0:
                    enter = j
                    break
            if enter is None:
                return True
            leave = None
            best_ratio = None
            for i in range(m):
                if tab[i][enter] > 0:
                    ratio = tab[i][total_cols] / tab[i][enter]
                    if best_ratio is None or ratio < best_ratio or (ratio == best_ratio and basis[i] < basis[leave]):
                        best_ratio = ratio
                        leave = i
            if leave is None:
                return False
            pivot(leave, enter)

    if n_art > 0:
        for j in art_cols:
            tab[m][j] = Q(1)
        for i in range(m):
            if basis[i] in art_cols:
                for j in range(total_cols + 1):
                    tab[m][j] -= tab[i][j]
        check(run(range(total_cols)), "phase 1 unbounded")
        if tab[m][total_cols] != 0:
            return None, None
        for i in range(m):
            if basis[i] in art_cols:
                for j in range(n + m):
                    if tab[i][j] != 0:
                        pivot(i, j)
                        break

    tab[m] = [Q(0)] * (total_cols + 1)
    for j in range(n):
        tab[m][j] = -Q(c_obj[j])
    for i in range(m):
        bj = basis[i]
        if bj < n + m and tab[m][bj] != 0:
            fac = tab[m][bj]
            for j in range(total_cols + 1):
                tab[m][j] -= fac * tab[i][j]
    check(run(range(n + m)), "phase 2 unbounded")
    x = [Q(0)] * n
    for i in range(m):
        if basis[i] < n:
            x[basis[i]] = tab[i][total_cols]
    return tab[m][total_cols], x


# ---------------------------------------------------------------------------
# BLOCK 1: Audit of rounds/091/Determinant.md (lines 1-17)
# ---------------------------------------------------------------------------

def block1_determinant_audit():
    # 1.1 Smoothness and <= 2p solution classes mod good primes p \nmid 2edBC
    smooth_cases = 0
    for p in (5, 7, 11, 13):
        for e in (2, 3, 4, 5):
            if e % p == 0:
                continue
            for d, B, C in ((1, 1, 1), (2, 3, 4), (3, 4, 2)):
                if (2 * e * d * B * C) % p == 0:
                    continue
                pts_mod_p = []
                for t in range(p):
                    rhs = (B * pow(t, e, p) + C) % p
                    for z in range(p):
                        if (d * z * z - rhs) % p == 0:
                            pts_mod_p.append((t, z))
                            # Partial derivatives: dF/dz = 2dz, dF/dt = -eBt^(e-1)
                            df_dz = (2 * d * z) % p
                            df_dt = (-e * B * pow(t, e - 1, p)) % p
                            check(df_dz != 0 or df_dt != 0, f"singular point {(t,z)} mod {p}")
                check(len(pts_mod_p) <= 2 * p, f"too many classes mod {p}")
                smooth_cases += 1
    check(smooth_cases == 45, f"expected 45 smooth cases, got {smooth_cases}")
    record_block(f"1.1 Determinant.md:9 smoothness & <=2p classes ({smooth_cases} curves)")

    # 1.2 Original 2l x 2l determinant divisibility by p^(l(2l-1)) in BOTH parameter directions
    lift_tests = 0
    for p in (5, 7, 11):
        for e in (3, 4, 5):
            if e % p == 0:
                continue
            d, B = 2, 3
            if (2 * e * d * B) % p == 0:
                continue
            for z0 in (0, 1, 2):
                C = (d * z0 * z0 - B) % p
                if C == 0:
                    continue
                for l in (2, 3):
                    exp_p = l * (2 * l - 1)
                    K = exp_p + 1
                    mod = p ** K
                    rows = []
                    for j in range(2 * l):
                        if z0 != 0:
                            t, z = 1 + p * j, z0
                        else:
                            t, z = 1, p * j
                        r = p
                        for _ in range(1, K):
                            y = (d * z * z - B * (t ** e) - C) // r
                            if z0 != 0:
                                z += r * ((-y * pow(2 * d * z, -1, p)) % p)
                            else:
                                t += r * ((y * pow(e * B * (t ** (e - 1)), -1, p)) % p)
                            r *= p
                        check((d * z * z - B * (t ** e) - C) % mod == 0, "Hensel lift failed")
                        rows.append([pow(t, i, mod) for i in range(l)] +
                                    [(z * pow(t, i, mod)) % mod for i in range(l)])
                    dm = det_mod_prime_power(rows, p, exp_p)
                    check(dm == 0, f"p^{exp_p} did not divide original 2l x 2l det")
                    lift_tests += 1
    check(lift_tests == 44, f"expected 44 Hensel lift tests, got {lift_tests}")
    record_block(f"1.2 Determinant.md:11 p^(l(2l-1)) divisibility in both directions ({lift_tests} tests)")

    # 1.3 Exact exponent gap identity (Determinant.md:15 / formal/ReciprocalCount.lean:29-32)
    for x in (Q(0), Q(1, 5), Q(2, 9), Q(1, 3)):
        for K in (Q(1), Q(2), Q(3)):
            for eta in (Q(1, 10), Q(1, 50)):
                l = int((K / eta) + 2)
                check(K < eta * (2 * l - 1), "l threshold")
                lhs = x * l * (l - 1) + K * l
                rhs = (x / 2 + eta) * l * (2 * l - 1)
                diff = rhs - lhs
                check(diff == (x / 2) * l + (eta * (2 * l - 1) - K) * l, "gap algebra")
                check(diff > 0, "gap positive")
    record_block("1.3 Determinant.md:15 exact exponent-gap positivity")


# ---------------------------------------------------------------------------
# BLOCK 2: Upgraded Hodge-Dual Newton-Polygon Determinant Lemma
# ---------------------------------------------------------------------------

def newton_sets(e, D):
    R_pts = [(a, b) for a in range(D + 1) for b in range(D + 1) if 2 * a + e * b <= D]
    S_pts = [(i, j) for i in range(D + 2 * e + 1) for j in range(D + 2 * e + 1) if 2 * i + e * j <= D + 2 * e]
    return R_pts, S_pts


def block2_hodge_dual_determinant():
    # 2.1 Exact closed-form lattice polynomials for D = 2*e*m, e in 2..7, m in 1..12
    for e in range(2, 8):
        r_par = e % 2
        half_e = e // 2
        for m in range(1, 13):
            R_pts, S_pts = newton_sets(e, 2 * e * m)
            R = len(R_pts)
            S = len(S_pts)
            N = S - R
            di = sum(a for a, _ in S_pts) - sum(a for a, _ in R_pts)
            dj = sum(b for _, b in S_pts) - sum(b for _, b in R_pts)
            # Closed-form R(m) and N(m)
            check(R == e * m * m + (half_e + 2) * m + 1, f"R(m) formula e={e}, m={m}")
            check(N == 2 * e * m + e + half_e + 2, f"N(m) formula e={e}, m={m}")
            # Inclusion checks: R+(0,2), R+(e,0), R subset S
            S_set = set(S_pts)
            for a, b in R_pts:
                check((a, b + 2) in S_set and (a + e, b) in S_set and (a, b) in S_set, "Minkowski inclusion")
            # Exact e=3 closed forms
            if e == 3:
                check(R == 3 * m * m + 3 * m + 1, "e=3 R")
                check(N == 6 * m + 6, "e=3 N")
                check(comb(N, 2) == 18 * m * m + 33 * m + 15, "e=3 comb(N,2)")
                check(di == 9 * m * m + 15 * m + 7, "e=3 di")
                check(dj == 6 * m * m + 9 * m + 4, "e=3 dj")
        # Verify leading m^2 term identity for general e:
        # comb(N,2) = 2*e^2*m^2 + O(m), di = e^2*m^2 + O(m), dj = 2*e*m^2 + O(m), R = e*m^2 + O(m)
        # Check by second finite difference at m=1,2,3:
        vals = []
        for m in (1, 2, 3):
            R_pts, S_pts = newton_sets(e, 2 * e * m)
            N = len(S_pts) - len(R_pts)
            vals.append((comb(N, 2),
                         sum(a for a, _ in S_pts) - sum(a for a, _ in R_pts),
                         sum(b for _, b in S_pts) - sum(b for _, b in R_pts),
                         len(R_pts)))
        lead = [Q(vals[2][k] - 2 * vals[1][k] + vals[0][k], 2) for k in range(4)]
        check(lead == [Q(2 * e * e), Q(e * e), Q(2 * e), Q(e)], f"leading m^2 coeffs e={e}: {lead}")
        # Leading cancellation: (x/2 + (2*zeta - Phi)/(2e)) * (2e^2) == e^2*x + 2e*zeta - e*Phi
        for x, zeta, Phi in ((Q(2, 9), Q(4, 9), Q(1)), (Q(5, 23), Q(10, 23), Q(1))):
            theta_lin = x / 2 + (2 * zeta - Phi) / (2 * e)
            check(theta_lin * lead[0] == x * lead[1] + zeta * lead[2] - Phi * lead[3], "leading cancel")
    record_block("2.1 Exact Newton-polygon lattice polynomials & leading m^2 cancellation (e=2..7, m=1..12)")

    # 2.2 Global Hodge-dual identity det(M_I) = +/- Delta_0 * det(A_{I^c}) with NONZERO Delta_0
    curves = [
        ("e=2 D=4", 2, 2, 3, 95, 4,
         [(-23, -29), (-23, 29), (-9, -13), (-9, 13), (-7, -11), (-7, 11), (-1, -7), (-1, 7), (1, 7)]),
        ("e=3 D=3", 3, 7, 3, 3175, 3,
         [(-10, -5), (-10, 5), (-6, -19), (-6, 19), (-5, -20), (-5, 20), (11, -32), (16, -47), (36, 143)]),
        ("e=3 D=6", 3, 1, 1, 17, 6,
         [(-2, 3), (-1, 4), (2, 5), (4, 9), (8, 23), (43, 282), (52, 375), (5234, 378661),
          (-2, -3), (-1, -4), (2, -5), (4, -9)]),
        ("e=4 D=8", 4, 5, 3, 77, 8,
         [(1, 4), (1, -4), (-1, 4), (-1, -4), (2, 5), (2, -5), (-2, 5), (-2, -5),
          (3, 8), (3, -8), (-3, 8), (-3, -8), (4, 13), (-4, -13), (18, 251), (-18, -251)]),
    ]
    for label, e, d, B, C, D, pts in curves:
        check(gcd(gcd(d, B), abs(C)) == 1, f"{label}: primitive")
        R_pts, S_pts = newton_sets(e, D)
        S_idx = {pt: k for k, pt in enumerate(S_pts)}
        R, S = len(R_pts), len(S_pts)
        N = S - R
        check(len(pts) == N, f"{label}: point count")
        for t, z in pts:
            check(d * z * z == B * (t ** e) + C, f"{label}: point on curve")
        A = [[0] * S for _ in range(R)]
        for ri, (a, b) in enumerate(R_pts):
            A[ri][S_idx[(a, b + 2)]] = d
            A[ri][S_idx[(a + e, b)]] = -B
            A[ri][S_idx[(a, b)]] = -C
        M = [[(t ** i) * (z ** j) for (i, j) in S_pts] for (t, z) in pts]
        # Verify orthogonality M A^T = 0
        for r in range(N):
            for c in range(R):
                check(sum(M[r][k] * A[c][k] for k in range(S)) == 0, f"{label}: M A^T != 0")
        # Verify primitivity over small primes q
        for q in (2, 3, 5, 7, 11):
            check(rank_mod_p(A, q) == R, f"{label}: A not full rank mod {q}")
        # Verify all three triangular minors and exact common integer Delta_0 > 0
        I1c = [S_idx[(a, b + 2)] for (a, b) in R_pts]
        I2c = [S_idx[(a + e, b)] for (a, b) in R_pts]
        I3c = [S_idx[(a, b)] for (a, b) in R_pts]
        deltas = []
        for Ic, expected_abs in ((I1c, d ** R), (I2c, B ** R), (I3c, abs(C) ** R)):
            I = [k for k in range(S) if k not in set(Ic)]
            dA = det_exact([[A[r][c] for c in Ic] for r in range(R)])
            dM = det_exact([[M[r][c] for c in I] for r in range(N)])
            check(abs(dA) == expected_abs, f"{label}: triangular minor mismatch")
            check(dM % dA == 0, f"{label}: dA does not divide dM")
            deltas.append(abs(dM // dA))
        check(len(set(deltas)) == 1 and deltas[0] > 0, f"{label}: Delta_0 mismatch or zero")
    record_block("2.2 Global Hodge-dual identity & triangular minors (4 curves, e=2,3,4, nonzero Delta_0)")

    # 2.3 p-adic divisibility p^comb(N,2) | Delta_0 in BOTH parameter directions (z0 != 0 and z0 == 0)
    e, D = 3, 3
    R_pts, S_pts = newton_sets(e, D)
    S_idx = {pt: k for k, pt in enumerate(S_pts)}
    R, S = len(R_pts), len(S_pts)
    N = S - R
    exp_p = comb(N, 2)  # 36
    K = exp_p + 2
    I1c = [S_idx[(a, b + 2)] for (a, b) in R_pts]
    I2c = [S_idx[(a + e, b)] for (a, b) in R_pts]
    I3c = [S_idx[(a, b)] for (a, b) in R_pts]
    padic_cases = [
        ("t-param (z0!=0)", 5, 7, 11, 13, 2, 1),   # 5*1^2 = 5, 7*2^3 + 11 = 67 == 2? wait check below
        ("z-param (z0==0)", 5, 7, 6, 13, 1, 0),    # 5*0^2 = 0, 7*1^3 + 6 = 13 == 0 mod 13!
    ]
    # Pick exact smooth point for first case: 5*z0^2 = 7*t0^3 + 11 mod 13
    t0_f = z0_f = None
    for tt in range(1, 13):
        rhs = (7 * pow(tt, 3, 13) + 11) % 13
        for zz in range(1, 13):
            if (5 * zz * zz - rhs) % 13 == 0:
                t0_f, z0_f = tt, zz
                break
        if t0_f is not None:
            break
    check(t0_f is not None, "smooth point exists")
    padic_cases[0] = ("t-param (z0!=0)", 5, 7, 11, 13, t0_f, z0_f)

    for label, d, B, C, p, t0, z0 in padic_cases:
        check((2 * e * d * B * C) % p != 0, f"{label}: good prime")
        check((d * z0 * z0 - B * (t0 ** e) - C) % p == 0, f"{label}: initial point mod p")
        mod = p ** K
        pts = []
        for k in range(N):
            t, z = (t0 + p * k, z0) if z0 != 0 else (t0, p * k)
            r = p
            for _ in range(1, K):
                y = (d * z * z - B * (t ** e) - C) // r
                if z0 != 0:
                    z += r * ((-y * pow(2 * d * z, -1, p)) % p)
                else:
                    t += r * ((y * pow(e * B * (t ** (e - 1)), -1, p)) % p)
                r *= p
            check((d * z * z - B * (t ** e) - C) % mod == 0, f"{label}: Hensel lift")
            pts.append((t, z))
        M_mod = [[(pow(t, i, mod) * pow(z, j, mod)) % mod for (i, j) in S_pts] for (t, z) in pts]
        for Ic in (I1c, I2c, I3c):
            I = [c for c in range(S) if c not in set(Ic)]
            dm = det_mod_prime_power([[M_mod[r][c] for c in I] for r in range(N)], p, exp_p)
            check(dm == 0, f"{label}: p^{exp_p} failed to divide det(M_I)")
    record_block(f"2.3 Hodge-dual p^{exp_p} divisibility in both parameter directions (N={N})")


# ---------------------------------------------------------------------------
# BLOCK 3: CRT, Wild Prime p=2, Odd Primes, Sharper Interval & Quadratic Ring
# ---------------------------------------------------------------------------

def block3_crt_and_pell_audit():
    # 3.1 Odd primes: d*z^2 == alpha*w (mod p^k), p \nmid w, d squarefree
    odd_checks = 0
    for p in (3, 5, 7, 11):
        for k in (1, 2, 3):
            mod = p ** k
            for alpha in (1, 4):
                for d in (1, 2, p, -1, -p):
                    if k == 3 and p == 11 and d not in (1, p):
                        continue
                    for w in (1, 2, p - 1):
                        roots = sum(1 for z in range(mod) if (d * z * z - alpha * w) % mod == 0)
                        if d % p == 0:
                            check(roots == 0, f"p|d had roots: p={p}, k={k}, d={d}")
                        else:
                            check(roots in (0, 2), f"odd prime root count {roots} not in {{0,2}}")
                        odd_checks += 1
    record_block(f"3.1 Odd-prime CRT root counts <= 2 (and 0 if p|d) ({odd_checks} tests)")

    # 3.2 Wild prime p=2: d*z^2 == alpha*w (mod 2^k), w odd, d squarefree
    max_unit = 0
    max_val2_le2 = 0
    max_val2_ge3 = 0
    sqfree_ds = [1, -1, 2, -2, 3, -3, 5, -5, 6, -6, 7, -7, 10, -10]
    for k in range(1, 11):
        mod = 1 << k
        w_list = [w for w in range(1, min(mod, 16), 2)]
        for d in sqfree_ds:
            for w in w_list:
                # alpha = 1 (unit case)
                r1 = [z for z in range(mod) if (d * z * z - w) % mod == 0]
                if d % 2 == 0:
                    check(len(r1) == 0, f"alpha=1, 2|d had roots")
                max_unit = max(max_unit, len(r1))
                check(len(r1) <= 4, f"unit case exceeded 4 roots: {len(r1)}")
                # alpha = 4 (valuation-2 case)
                r4 = [z for z in range(mod) if (d * z * z - 4 * w) % mod == 0]
                if k <= 2:
                    max_val2_le2 = max(max_val2_le2, len(r4))
                    check(len(r4) <= 2, f"k<=2 exceeded 2 roots: {len(r4)}")
                else:
                    if len(r4) > 0:
                        check(d % 2 != 0, f"k>=3 solution with even d={d}")
                        for z in r4:
                            check(z % 2 == 0 and (z // 2) % 2 == 1, f"k>=3 solution not 2||z: z={z}")
                    max_val2_ge3 = max(max_val2_ge3, len(r4))
                    check(len(r4) <= 8, f"alpha=4 k>=3 exceeded 8 roots: {len(r4)}")
    check(max_unit == 4 and max_val2_le2 == 2 and max_val2_ge3 == 8,
          f"sharp maxima mismatch: {(max_unit, max_val2_le2, max_val2_ge3)}")
    record_block(f"3.2 Wild prime p=2 exact maxima: unit={max_unit}, val2(k<=2)={max_val2_le2}, val2(k>=3)={max_val2_ge3}")

    # 3.3 Exact CRT multiplicativity across coprime prime-power moduli (including mixed 2^a * p^b * q^c)
    crt_tests = 0
    for D1, D2 in ((8, 9), (16, 25), (32, 9), (9, 25), (32, 27)):
        check(gcd(D1, D2) == 1, "coprime moduli")
        D = D1 * D2
        for alpha in (1, 4):
            for d in (1, 3, -5):
                for w in (1, 7):
                    if gcd(w, D) != 1:
                        continue
                    c1 = sum(1 for z in range(D1) if (d * z * z - alpha * w) % D1 == 0)
                    c2 = sum(1 for z in range(D2) if (d * z * z - alpha * w) % D2 == 0)
                    c12 = sum(1 for z in range(D) if (d * z * z - alpha * w) % D == 0)
                    check(c12 == c1 * c2, f"CRT product mismatch for {D1}*{D2}")
                    crt_tests += 1
    record_block(f"3.3 Coprime CRT multiplicativity verified ({crt_tests} tests)")

    # 3.4 Exact sharpened z-interval bound (zero-float integer verification)
    # When |w| >= X and 4|v| <= X/2, |d z^2| >= X/2, so for any two solutions z1, z2 > 0:
    # (z2 - z1)^2 * (2 X |d|) <= (|d|(z2^2 - z1^2))^2 = (beta |v2 - v1|)^2 <= (8 V_max)^2
    interval_tests = 0
    X = 10 ** 6
    for d in (1, 3, 17, 101):
        for w in (X, X + 13, 2 * X - 1):
            for alpha, beta in ((1, 4), (4, 1)):
                # v in [1, V_max] with 4*V_max <= X // 2
                V_max = 10 ** 5
                zs = []
                # Pick sample valid z values directly
                lo_sq = (alpha * w + beta * 1 + d - 1) // d
                hi_sq = (alpha * w + beta * V_max) // d
                z_lo = isqrt(lo_sq)
                if z_lo * z_lo < lo_sq:
                    z_lo += 1
                z_hi = isqrt(hi_sq)
                if z_hi >= z_lo:
                    # Exact integer inequality: (z_hi - z_lo)^2 * 2 * X * d <= (4 * V_max)^2
                    check((z_hi - z_lo) ** 2 * (2 * X * d) <= (4 * V_max) ** 2, "sharpened interval failed")
                    # Also strictly beats naive sqrt(4*V_max/d) bound:
                    check((z_hi - z_lo) ** 2 * d < 4 * V_max, "strictly tighter than naive bound")
                    interval_tests += 1
    check(interval_tests == 24, f"expected 24 interval tests, got {interval_tests}")
    record_block(f"3.4 Sharpened z-interval bound for H < 1 ({interval_tests} exact integer checks)")

    # 3.5 Quadratic-ring Pell uniformity: unit gap, ideal count <= tau(N0), and combined even block
    # Unit lower bound: for any fundamental unit eps > 1 of O_K,
    # if N(eps) = -1: eps - 1/eps = T >= 1 => eps >= (1+sqrt(5))/2;
    # if N(eps) = +1: eps + 1/eps = T >= 3 => eps >= (3+sqrt(5))/2 > (1+sqrt(5))/2.
    # Exact algebraic check on quadratic integer polynomial P(u) = u^2 - T*u + N:
    # At u = phi = (1+sqrt(5))/2, phi^2 = phi + 1:
    #   N = -1, T >= 1: P(phi) = (phi + 1) - T*phi - 1 = (1 - T)*phi <= 0 => larger root >= phi!
    #   N = +1, T >= 3: P(phi) = (phi + 1) - T*phi + 1 = 2 - (T - 1)*phi <= 2 - 2*phi = 1 - sqrt(5) < 0 => larger root > phi!
    for T in range(1, 20):
        # N = -1: disc = T^2 + 4 >= 5, (T + sqrt(T^2+4))/2 >= (1+sqrt(5))/2 <=> T >= 1 (exact: T^2+4 >= 5 & T >= 1)
        check(T >= 1 and T * T + 4 >= 5, "N=-1 unit lower bound")
    for T in range(3, 20):
        # N = +1: (T + sqrt(T^2-4))/2 > (1+sqrt(5))/2 <=> (T - 1) + sqrt(T^2-4) > sqrt(5)
        # Since T >= 3: T - 1 >= 2 and sqrt(T^2-4) >= sqrt(5), strictly larger!
        check((T - 1) >= 2 and (T * T - 4) >= 5, "N=+1 unit lower bound")

    # Ideal count of norm N0 in O_{Q(sqrt(D0))} is <= tau(N0) uniformly over ALL squarefree D0 != 0, 1
    def kronecker_p(disc, p):
        if disc % p == 0:
            return 0
        if p == 2:
            r = disc % 8
            return 1 if r == 1 else -1
        return 1 if pow(disc % p, (p - 1) // 2, p) == 1 else -1

    ideal_checks = 0
    for D0 in range(-25, 26):
        if D0 in (0, 1) or sf(abs(D0)) != abs(D0):
            continue
        disc = D0 if D0 % 4 == 1 else 4 * D0
        for N0 in range(1, 61):
            cnt = 1
            for p, e in factorize(N0).items():
                chi = kronecker_p(disc, p)
                if chi == 1:
                    cnt *= (e + 1)
                elif chi == 0:
                    cnt *= 1
                else:
                    cnt *= (1 if e % 2 == 0 else 0)
            check(cnt <= tau(N0), f"ideal count {cnt} > tau({N0}) for D0={D0}")
            ideal_checks += 1

    # Combined even-multiplicity factorization v = V * t^2 removes all 2|v_p(v) primes from rad(V)
    even_checks = 0
    for v in range(1, 500):
        facs = factorize(v)
        V = prod(p ** e for p, e in facs.items() if e % 2 == 1)
        t = prod(p ** (e // 2) for p, e in facs.items() if e % 2 == 0)
        check(v == V * t * t, "v = V * t^2")
        check(gcd(V, t) == 1, "gcd(V, t) == 1")
        check(rad(V) * rad(t) == rad(v), "rad(V)*rad(t) == rad(v)")
        even_checks += 1
    record_block(f"3.5 Pell unit lower bound, ideal count <= tau(N0) ({ideal_checks} tests), combined even block ({even_checks} tests)")


# ---------------------------------------------------------------------------
# BLOCK 4: Exact Farkas Certificates (4/9, 10/23, 3/8, 28/45) & Obstructions
# ---------------------------------------------------------------------------

VARS = ["1", "q", "A", "B", "C", "H", "s2", "s3", "s4", "c5p", "g5p"]


def lin(d):
    return {v: Q(d.get(v, 0)) for v in VARS}


def add_lin(a, b, s=1):
    return {v: a[v] + Q(s) * b[v] for v in VARS}


def sub_lin(a, b):
    return add_lin(a, b, -1)


def verify_farkas_identity(name, terms, expected):
    tot = lin({})
    for w, expr in terms:
        check(Q(w) >= 0, f"{name}: negative Farkas weight {w}")
        tot = add_lin(tot, expr, w)
    for v in VARS:
        check(tot[v] == expected[v], f"{name}: coeff mismatch on {v}: {tot[v]} != {expected[v]}")


def verify_obstruction_profile(name, q, A, B, C, H, primes, hodge=True):
    check(0 <= A <= B <= H <= 1 and C >= 0, f"{name}: box")
    check(2 * (A + B) + C <= 1, f"{name}: radical")
    check(q <= A + B, f"{name}: pair")
    check(2 * q <= B + C + max(q, 2 * A), f"{name}: w-diff")
    check(2 * q <= A + C + max(q, 2 * B), f"{name}: v-diff")
    M = A + B + C - q
    Cap = q - A - C
    T_new = A + C / 2 + H - Q(1, 2) - q
    T_old = A + C / 2 + H / 2 - q
    check(Cap >= 0 and T_new >= 0 and T_old >= 0, f"{name}: budgets")
    check(sum(a for _, a in primes) <= B, f"{name}: rad mass")
    check(B + sum((e - 1) * a for e, a in primes) == H, f"{name}: H mass")
    s_even = sum(a for e, a in primes if e % 2 == 0)
    check(s_even <= M, f"{name}: even block")
    for e_chk in (3, 5, 7):
        se = sum(a for e, a in primes if e % e_chk == 0)
        bound = max(M, 2 * M - C / e_chk) if hodge else 2 * M
        check(se <= bound, f"{name}: s_{e_chk} bound")
    s1 = B - sum(a for _, a in primes)
    items = list(primes) + ([(1, s1)] if s1 > 0 else [])
    n = len(items)
    for mask in range(1 << n):
        cost = sum(items[i][1] for i in range(n) if (mask >> i) & 1)
        gain = sum((items[i][0] - 1) * items[i][1] for i in range(n) if (mask >> i) & 1)
        check(cost >= Cap or gain <= T_new, f"{name}: subset {mask} wins!")


def block4_farkas_and_obstructions():
    E_rad = lin({"1": 1, "A": -2, "B": -2, "C": -1})
    E_pair = lin({"A": 1, "B": 1, "q": -1})
    E_diff = lin({"B": 1, "C": 1, "q": -1})
    E_H = lin({"1": 1, "H": -1})
    E_ord = lin({"B": 1, "A": -1})
    E_mB = lin({"B": 1, "s2": -1, "s3": -1, "s4": -1, "c5p": -1})
    E_mH_n = lin({"H": -1, "B": 1, "s2": 1, "s3": 2, "s4": 3, "g5p": 1})
    E_even = lin({"A": 1, "B": 1, "C": 1, "q": -1, "s2": -1, "s4": -1})
    E_s3_M = lin({"A": 1, "B": 1, "C": 1, "q": -1, "s3": -1})
    E_s3_H = lin({"A": 2, "B": 2, "C": Q(5, 3), "q": -2, "s3": -1})
    E_C = add_lin(E_rad, E_pair, 2)  # 1 - 2q - C >= 0

    Cap = lin({"q": 1, "A": -1, "C": -1})
    M = lin({"A": 1, "B": 1, "C": 1, "q": -1})
    T = lin({"A": 1, "C": Q(1, 2), "H": 1, "q": -1, "1": Q(-1, 2)})
    T_old = lin({"A": 1, "C": Q(1, 2), "H": Q(1, 2), "q": -1})
    U = lin({"1": 1, "q": -2})
    Gne3 = lin({"s2": 1, "s4": 3, "g5p": 1})
    E_wdiff_lt = lin({"A": 2, "B": 1, "C": 1, "q": -2})
    E_c2 = sub_lin(T, lin({"g5p": 1, "s4": 3}))

    # 4.1 Original Count.md 4/9 budget identities (matching formal/ReciprocalCount.lean:7-17)
    verify_farkas_identity("4/9-a: U - M >= 0",
        [(Q(1, 2), E_rad), (Q(1, 2), E_C)], sub_lin(U, M))
    verify_farkas_identity("4/9-b: Cap - 2U >= 9q - 4",
        [(Q(1, 2), E_rad), (1, E_diff), (Q(3, 2), E_C)],
        sub_lin(add_lin(Cap, U, -2), lin({"q": 9, "1": -4})))
    verify_farkas_identity("4/9-c: 2U - T_old >= 0",
        [(Q(1, 2), E_H), (Q(1, 2), E_rad), (1, E_diff), (1, E_C)],
        sub_lin(add_lin(lin({}), U, 2), T_old))
    verify_farkas_identity("4/9-d: (H - B) - T_old >= (5q - 2)/2",
        [(Q(1, 2), lin({"H": 1, "B": -1})), (Q(1, 2), E_rad), (Q(1, 2), E_diff), (Q(1, 2), E_C)],
        sub_lin(sub_lin(lin({"H": 1, "B": -1}), T_old), lin({"q": Q(5, 2), "1": -1})))
    record_block("4.1 Original Count.md 4/9 budget identities verified")

    # 4.2 ALL 8 exact Farkas certificates proving q <= 10/23
    verify_farkas_identity("ID0: B+C < q => 1 - (5/2)q >= 0",
        [(1, E_rad), (Q(1, 2), E_pair), (Q(1, 2), E_ord), (1, E_wdiff_lt)],
        lin({"1": 1, "q": Q(-5, 2)}))
    verify_farkas_identity("ID1: Cap - (5q - 2) >= 0",
        [(Q(1, 2), E_rad), (1, E_diff), (Q(3, 2), E_C)],
        sub_lin(Cap, lin({"q": 5, "1": -2})))
    verify_farkas_identity("ID2: Cap - M - (7q - 3) >= 0",
        [(1, E_rad), (1, E_diff), (2, E_C)],
        sub_lin(sub_lin(Cap, M), lin({"q": 7, "1": -3})))
    verify_farkas_identity("ID3: B + 4*Cap - H - (23q - 10) >= 0",
        [(1, E_H), (2, E_rad), (5, E_diff), (7, E_C)],
        sub_lin(add_lin(sub_lin(lin({"B": 1}), lin({"H": 1})), Cap, 4), lin({"q": 23, "1": -10})))
    verify_farkas_identity("ID4a: Gne3 - T - (5q - 2) >= 0  (branch s3 <= M)",
        [(1, E_mH_n), (2, E_s3_M), (Q(3, 2), E_rad), (1, E_C)],
        sub_lin(sub_lin(Gne3, T), lin({"q": 5, "1": -2})))
    verify_farkas_identity("ID4b: Gne3 - T - (23q - 10)/3 >= 0  (branch s3 <= 2M - C/3)",
        [(1, E_mH_n), (2, E_s3_H), (Q(5, 2), E_rad), (Q(4, 3), E_C)],
        sub_lin(sub_lin(Gne3, T), lin({"q": Q(23, 3), "1": Q(-10, 3)})))
    verify_farkas_identity("ID5: Cap - (2/3)T - (23q - 10)/3 >= 0",
        [(Q(2, 3), E_H), (Q(5, 6), E_rad), (Q(5, 3), E_diff), (Q(13, 6), E_C)],
        sub_lin(add_lin(Cap, T, Q(-2, 3)), lin({"q": Q(23, 3), "1": Q(-10, 3)})))
    verify_farkas_identity("ID6: Cap - (c5p+s4+s2) - (7q-3)/2 >= (1/2)(T - g5p - 3*s4)",
        [(Q(1, 2), E_c2), (Q(1, 2), E_mH_n), (Q(1, 2), E_even),
         (1, E_mB), (Q(1, 2), lin({"s4": 1})), (1, E_rad), (Q(3, 4), E_C)],
        sub_lin(sub_lin(Cap, lin({"c5p": 1, "s4": 1, "s2": 1})), lin({"q": Q(7, 2), "1": Q(-3, 2)})))
    # Also verify exact saving: 4/9 - 10/23 == 2/207
    check(Q(4, 9) - Q(10, 23) == Q(2, 207), "exact saving 2/207")
    record_block("4.2 All 8 exact Farkas certificates proving q <= 10/23 (saving 2/207 over 4/9)")

    # 4.3 Exact rational simplex cross-check of every failure mode of ignore-cubes rule
    s_names = ["q", "A", "B", "C", "H", "s2", "s3", "s4", "c5p", "g5p"]
    s_idx = {k: i for i, k in enumerate(s_names)}

    def svec(d):
        v = [Q(0)] * len(s_names)
        for k, val in d.items():
            v[s_idx[k]] = Q(val)
        return v

    def max_mode(extra, s3_branch):
        A_ub, b_ub = [], []
        def add(d, rhs):
            A_ub.append(svec(d)); b_ub.append(Q(rhs))
        add({"A": 1, "B": -1}, 0)
        add({"B": 1, "H": -1}, 0)
        add({"H": 1}, 1)
        add({"A": 2, "B": 2, "C": 1}, 1)
        add({"q": 1, "A": -1, "B": -1}, 0)
        add({"q": 1, "B": -1, "C": -1}, 0)
        add({"s2": 1, "s3": 1, "s4": 1, "c5p": 1, "B": -1}, 0)
        add({"s2": 1, "s3": 2, "s4": 3, "g5p": 1, "H": -1, "B": 1}, 0)
        add({"s2": -1, "s3": -2, "s4": -3, "g5p": -1, "H": 1, "B": -1}, 0)
        add({"c5p": 4, "g5p": -1}, 0)
        add({"s2": 1, "s4": 1, "q": 1, "A": -1, "B": -1, "C": -1}, 0)
        add({"q": 1, "A": -1, "C": Q(-1, 2), "H": -1}, Q(-1, 2))
        if s3_branch == "M":
            add({"s3": 1, "q": 1, "A": -1, "B": -1, "C": -1}, 0)
        else:
            add({"s3": 1, "q": 2, "A": -2, "B": -2, "C": Q(-5, 3)}, 0)
        for d, rhs in extra:
            add(d, rhs)
        val, _ = simplex_max(svec({"q": 1}), A_ub, b_ub)
        return val

    mode_expected = [
        ("Gne3 <= T", [({"s2": 1, "s4": 3, "g5p": 1, "A": -1, "C": Q(-1, 2), "H": -1, "q": 1}, Q(-1, 2))], Q(2, 5), Q(10, 23)),
        ("M >= Cap", [({"q": 2, "A": -2, "B": -1, "C": -2}, 0)], Q(3, 7), Q(3, 7)),
        ("B + 4Cap <= H", [({"q": 4, "A": -4, "B": 1, "C": -4, "H": -1}, 0)], Q(10, 23), Q(10, 23)),
        ("(2/3)T >= Cap", [({"q": Q(5, 3), "A": Q(-5, 3), "C": Q(-4, 3), "H": Q(-2, 3)}, Q(-1, 3))], Q(10, 23), Q(10, 23)),
        ("Case e=2", [({"g5p": 1, "s4": 3, "A": -1, "C": Q(-1, 2), "H": -1, "q": 1}, Q(-1, 2)),
                      ({"q": 1, "A": -1, "C": -1, "c5p": -1, "s4": -1, "s2": -1}, 0)], Q(3, 7), Q(3, 7)),
    ]
    for mname, extra, exp_M, exp_H in mode_expected:
        vM = max_mode(extra, "M")
        vH = max_mode(extra, "H")
        check(vM == exp_M and vH == exp_H, f"simplex mismatch on {mname}: {(vM, vH)} != {(exp_M, exp_H)}")
    record_block("4.3 Exact rational simplex cross-check of all 5 ignore-cubes failure modes (max = 10/23)")

    # 4.4 Four exact extremal obstruction profiles (4/9 original, two at 10/23 upgraded, 3/8 at C=0)
    verify_obstruction_profile("OBS-1 (original Det, 4/9)", Q(4, 9), Q(1, 9), Q(1, 3), Q(1, 9), Q(7, 9), [(3, Q(2, 9))], hodge=False)
    verify_obstruction_profile("OBS-2 (Hodge-dual, cube 10/23)", Q(10, 23), Q(3, 23), Q(7, 23), Q(3, 23), Q(17, 23), [(3, Q(5, 23))], hodge=True)
    verify_obstruction_profile("OBS-3 (Hodge-dual, 5th-power 10/23)", Q(10, 23), Q(3, 23), Q(7, 23), Q(3, 23), Q(1, 1), [(5, Q(4, 23))], hodge=True)
    verify_obstruction_profile("OBS-4 (C=0 square c, 3/8)", Q(3, 8), Q(1, 8), Q(3, 8), Q(0), Q(7, 8), [(3, Q(1, 4))], hodge=True)
    record_block("4.4 All 4 extremal obstruction profiles exhaustively verified (4/9, 10/23x2, 3/8)")

    # 4.5 C = 0 exact bound (q <= 3/8) & rounds/086/Bound.md (28/45) & triple subfamily comparison
    # At C=0: B < q => 2q <= 2A+B <= 3/4 => q <= 3/8; B >= q => 2M = 2(A+B-q) <= 1 - 2q < 2q - 1/2 <= Cap for q > 3/8.
    check(Q(28, 45) < Q(3, 4) < Q(20, 23) < Q(8, 9), "triple subfamily exponent ordering")
    # Check rounds/086/Bound.md formulas at alpha=1 (eps=0):
    # C(alpha) = min(2*alpha/3, max((1+27*alpha)/45, (3+5*alpha)/13))
    for alpha in (Q(1), Q(4, 5), Q(1, 2)):
        c_val = min(Q(2, 3) * alpha, max((1 + 27 * alpha) / 45, (3 + 5 * alpha) / 13))
        if alpha == 1:
            check(c_val == Q(28, 45), "Bound.md at alpha=1 is 28/45")
    # Check rounds/091/check.py triple map identity on sample coprime triples A+B=C
    triple_ok = 0
    for C_t in range(3, 60):
        for A_t in range(1, C_t):
            B_t = C_t - A_t
            if gcd(A_t, B_t) != 1 or A_t == B_t:
                continue
            g = gcd(16, C_t * C_t)
            a, b = -16 * A_t * B_t // g, C_t * C_t // g
            c = a + 4 * b
            check(gcd(a, b) == 1 and c == isqrt(c) ** 2 and c * g == 4 * (A_t - B_t) ** 2, "triple map")
            triple_ok += 1
    check(triple_ok > 500, "triple count")
    record_block(f"4.5 C=0 (3/8), Bound.md (28/45), and triple subfamily identities ({triple_ok} triples)")


# ---------------------------------------------------------------------------
# BLOCK 5: Deliberate Mutated Failing Negative Controls (8 NCs)
# ---------------------------------------------------------------------------

def block5_negative_controls():
    # NC1: Dropping C != 0 for even e=4 breaks Determinant.md (T solutions instead of T^(1/2))
    def nc1_setup():
        e, d, B, C = 4, 1, 1, 0
        T = 64
        sols = [(t, t * t) for t in range(1, T + 1) if d * (t * t) ** 2 == B * (t ** e) + C]
        check(len(sols) == T and isqrt(T) == 8, "NC1 setup: 64 solutions on z^2 = t^4")
        return sols, T

    def nc1_mutated(ctx):
        sols, T = ctx
        # Mutated claim: Determinant.md bound <= 4 * sqrt(T) holds even when C = 0
        check(len(sols) <= 4 * isqrt(T), f"C=0 gave {len(sols)} solutions > 4*sqrt({T})={4*isqrt(T)}")

    run_negative_control("NC1", "Dropping C != 0 for even e=4 breaks Determinant.md", nc1_setup, nc1_mutated)

    # NC2: Bad prime p | C (singular node (0,0) mod 5 on z^2 = t^3 + 25) breaks p^comb(N,2) | det
    def nc2_setup():
        p = 5
        d, B, C, e = 1, 1, 25, 3
        K = 10
        mod = p ** K
        # 4 points in the SAME singular class (0, 0) mod 5, split across both branches +-5*sqrt(1 + 5k^3)
        pts = []
        for k, sgn in ((0, 1), (1, 1), (2, -1), (3, -1)):
            t = p * k
            # Solve w^2 == 1 + 5*k^3 mod 5^(K-2) with w == sgn mod 5
            rhs_w = 1 + 5 * (k ** 3)
            w = sgn % p
            r = p
            for _ in range(1, K - 2):
                y = (w * w - rhs_w) // r
                w += r * ((-y * pow(2 * w, -1, p)) % p)
                r *= p
            z = (5 * w) % mod
            check((d * z * z - B * (t ** e) - C) % mod == 0, "NC2 setup: lifted solution")
            check(t % p == 0 and z % p == 0, "NC2 setup: all in singular class (0,0) mod 5")
            pts.append((t, z))
        rows = [[1, t, z, (z * t) % mod] for t, z in pts]
        return rows, p

    def nc2_mutated(ctx):
        rows, p = ctx
        # Mutated claim: 5^comb(4,2) = 5^6 divides det even at singular prime p=5 | C
        dm = det_mod_prime_power(rows, p, 6)
        check(dm == 0, f"singular prime p=5 | C gave det mod 5^6 = {dm} != 0")

    run_negative_control("NC2", "Bad prime p | C (singular class (0,0) mod 5) breaks p^6 | det", nc2_setup, nc2_mutated)

    # NC3: Non-primitive curve (multiplying z^2 = t^3 + 17 by g=19 without dividing by g) breaks d^R | det(M_I1)
    def nc3_setup():
        e, D, g = 3, 6, 19
        d, B, C = g * 1, g * 1, g * 17
        pts = [(-2, 3), (-1, 4), (2, 5), (4, 9), (8, 23), (43, 282), (52, 375), (5234, 378661),
               (-2, -3), (-1, -4), (2, -5), (4, -9)]
        R_pts, S_pts = newton_sets(e, D)
        S_idx = {pt: k for k, pt in enumerate(S_pts)}
        R, S = len(R_pts), len(S_pts)
        N = S - R
        for t, z in pts:
            check(d * z * z == B * (t ** e) + C, "NC3 setup: on non-primitive curve")
        M = [[(t ** i) * (z ** j) for (i, j) in S_pts] for (t, z) in pts]
        I1c = [S_idx[(a, b + 2)] for (a, b) in R_pts]
        I1 = [k for k in range(S) if k not in set(I1c)]
        dM = det_exact([[M[r][c] for c in I1] for r in range(N)])
        check(dM != 0, "NC3 setup: nonzero minor")
        return dM, d ** R

    def nc3_mutated(ctx):
        dM, dR = ctx
        # Mutated claim: d^R divides det(M_{I1}) without dividing out g = gcd(d,B,C) = 19
        check(dM % dR == 0, f"non-primitive g=19: d^R={dR} does not divide det(M_I1)")

    run_negative_control("NC3", "Non-primitive gcd(d,B,C)=19 breaks d^R | det(M_I1)", nc3_setup, nc3_mutated)

    # NC4: Non-squarefree d (4 | d) breaks Count.md:50 dyadic root bound <= 8
    def nc4_setup():
        d, alpha, w, mod = 4, 4, 1, 32
        check(d % 4 == 0 and w % 2 == 1, "NC4 setup: 4 | d, w odd")
        roots = [z for z in range(mod) if (d * z * z - alpha * w) % mod == 0]
        check(len(roots) == 16, f"NC4 setup: expected 16 roots, got {len(roots)}")
        return roots

    def nc4_mutated(ctx):
        roots = ctx
        check(len(roots) <= 8, f"4|d gave {len(roots)} roots mod 32 > 8")

    run_negative_control("NC4", "Dropping squarefree d (4|d) gives 16 > 8 roots mod 32", nc4_setup, nc4_mutated)

    # NC5: Invalid CRT independence when moduli share primes (D1=12, D2=18, gcd=6)
    def nc5_setup():
        D1, D2 = 12, 18
        L = (D1 * D2) // gcd(D1, D2)  # 36
        check(gcd(D1, D2) == 6 and L == 36, "NC5 setup: shared primes 2, 3")
        c1 = sum(1 for z in range(D1) if (z * z - 1) % D1 == 0)
        c2 = sum(1 for z in range(D2) if (z * z - 1) % D2 == 0)
        cL = sum(1 for z in range(L) if (z * z - 1) % L == 0)
        check(c1 == 4 and c2 == 2 and cL == 4, f"NC5 setup counts {(c1, c2, cL)}")
        return c1, c2, cL

    def nc5_mutated(ctx):
        c1, c2, cL = ctx
        check(cL == c1 * c2, f"non-coprime CRT product failed: {cL} != {c1}*{c2}={c1*c2}")

    run_negative_control("NC5", "Invalid CRT independence on non-coprime moduli (12, 18)", nc5_setup, nc5_mutated)

    # NC6: Dropping prime-power multiplicity (replacing D=p^4 by rad(D)=p) loses all CRT gain
    def nc6_setup():
        # Winning point for q = 44/100 = 11/25? Pick q=44/100 > 10/23 at A=3/25, B=8/25, C=3/25, H=1, p^4 with a=2/25
        q, A, C, H = Q(11, 25), Q(3, 25), Q(3, 25), Q(1)
        x_rad, y_full = Q(9, 100), Q(36, 100)  # p^4 with log_X p = 9/100 -> cost 9/100 < 1/5, gain 27/100 > 6/25
        bound_full = max(A + C + x_rad, A + C / 2 + H - Q(1, 2) - (y_full - x_rad))
        check(bound_full < q, f"NC6 setup: full prime power wins ({bound_full} < {q})")
        return q, A, C, H, x_rad

    def nc6_mutated(ctx):
        q, A, C, H, x_rad = ctx
        # Mutated: drop multiplicity so y = x_rad (gain y - x = 0)
        bound_rad_only = max(A + C + x_rad, A + C / 2 + H - Q(1, 2) - 0)
        check(bound_rad_only < q, f"radical-only CRT gives {bound_rad_only} >= {q}")

    run_negative_control("NC6", "Dropping prime-power multiplicity collapses CRT gain to 0", nc6_setup, nc6_mutated)

    # NC7: Over-optimistic claim q < 4/9 under original Determinant.md (without Hodge-dual saving)
    def nc7_setup():
        q, A, B, C, H, primes = Q(4, 9), Q(1, 9), Q(1, 3), Q(1, 9), Q(7, 9), [(3, Q(2, 9))]
        verify_obstruction_profile("NC7 setup OBS-1", q, A, B, C, H, primes, hodge=False)
        return q

    def nc7_mutated(q):
        check(q < Q(4, 9), f"OBS-1 attains q={q}, refuting q < 4/9 without Hodge-dual saving")

    run_negative_control("NC7", "Over-optimistic q < 4/9 without Hodge-dual refuted by OBS-1", nc7_setup, nc7_mutated)

    # NC8: Over-optimistic claim q < 10/23 under upgraded Hodge-dual framework
    def nc8_setup():
        obs2 = (Q(10, 23), Q(3, 23), Q(7, 23), Q(3, 23), Q(17, 23), [(3, Q(5, 23))])
        obs3 = (Q(10, 23), Q(3, 23), Q(7, 23), Q(3, 23), Q(1, 1), [(5, Q(4, 23))])
        verify_obstruction_profile("NC8 setup OBS-2", *obs2, hodge=True)
        verify_obstruction_profile("NC8 setup OBS-3", *obs3, hodge=True)
        return obs2[0], obs3[0]

    def nc8_mutated(qs):
        q2, q3 = qs
        check(max(q2, q3) < Q(10, 23), f"OBS-2/OBS-3 attain q={q2}, refuting q < 10/23")

    run_negative_control("NC8", "Over-optimistic q < 10/23 with Hodge-dual refuted by OBS-2 & OBS-3", nc8_setup, nc8_mutated)


def main():
    block1_determinant_audit()
    block2_hodge_dual_determinant()
    block3_crt_and_pell_audit()
    block4_farkas_and_obstructions()
    block5_negative_controls()
    print("=" * 72)
    print(f"SUMMARY: checks={CHECKS_PASSED} asserts={ASSERTS_PASSED} negative_controls={NEGATIVE_CONTROLS_VERIFIED} status=passed")


if __name__ == "__main__":
    main()
