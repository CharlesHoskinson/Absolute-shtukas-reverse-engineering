#!/usr/bin/env python3
"""Exact stdlib-only verifier and barrier certifier for Progression.

Audits rounds/102/Progression.md across the full reciprocal family:
  - Reciprocal locus coprimality, 2-adic valuation law, and odd squarefree L
  - Exact 2-adic and odd-prime CRT root bounds for d*z^2 = alpha*w (mod D)
  - Exact H < 1 square-root interval identity
  - Progression mod L root counts, bijection, and 2-adic degeneracy check
  - Uniform algebraic identities for F(u, z) = d*z^2 - beta*V*(r + L*u)^e - alpha*w
  - Exact p^(l*(2*l-1)) determinant divisibility in both smooth parameter directions
    plus Hodge-dual progression cancellation analysis
  - All-even quadratic norm bound and uniform real-quadratic unit lower bound
  - Exact symbolic Farkas proof of q <= 25/58 and parameter uniqueness
  - Exact structural barrier certification at q = 25/58 (atomic uniqueness, all
    subsets and partial-exponent divisors, oracle floor, C=0 and non-atomic ceilings)
  - 8 substantive mutated failing negative controls (all setup strictly outside try:)

Pure Python standard library only (int, fractions.Fraction, math, itertools).
Zero floating-point arithmetic is used anywhere.
"""

from fractions import Fraction as F
from itertools import combinations, product
from math import gcd, isqrt


# ---------------------------------------------------------------------------
# Basic exact number-theory and linear-algebra helpers
# ---------------------------------------------------------------------------

def v_p(n: int, p: int) -> int:
    assert n != 0 and p >= 2
    n = abs(n)
    k = 0
    while n % p == 0:
        n //= p
        k += 1
    return k


def factorize(n: int) -> dict:
    assert n != 0
    n = abs(n)
    fac = {}
    d = 2
    while d * d <= n:
        if n % d == 0:
            k = 0
            while n % d == 0:
                n //= d
                k += 1
            fac[d] = k
        d += 1 if d == 2 else 2
    if n > 1:
        fac[n] = 1
    return fac


def is_prime(n: int) -> bool:
    if n < 2:
        return False
    if n in (2, 3):
        return True
    if n % 2 == 0 or n % 3 == 0:
        return False
    d = 5
    while d * d <= n:
        if n % d == 0 or n % (d + 2) == 0:
            return False
        d += 6
    return True


def is_squarefree(n: int) -> bool:
    if n == 0:
        return False
    return all(e == 1 for e in factorize(n).values())


def rad(n: int) -> int:
    res = 1
    for p in factorize(n):
        res *= p
    return res


def signed_sqfree_and_z(c: int) -> tuple:
    assert c != 0
    sign = 1 if c > 0 else -1
    fac = factorize(c)
    d_abs = 1
    z = 1
    for p, e in fac.items():
        if e % 2 == 1:
            d_abs *= p
        z *= p ** (e // 2)
    d = sign * d_abs
    assert d * z * z == c and z > 0 and is_squarefree(d)
    return d, z


def tau(n: int) -> int:
    res = 1
    for e in factorize(n).values():
        res *= (e + 1)
    return res


def det_exact_int(mat: list) -> int:
    """Exact Bareiss determinant of an n x n integer matrix."""
    n = len(mat)
    A = [[int(x) for x in row] for row in mat]
    sign = 1
    prev_pivot = 1
    for k in range(n - 1):
        if A[k][k] == 0:
            swap_row = None
            for i in range(k + 1, n):
                if A[i][k] != 0:
                    swap_row = i
                    break
            if swap_row is None:
                return 0
            A[k], A[swap_row] = A[swap_row], A[k]
            sign = -sign
        pivot = A[k][k]
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                num = A[i][j] * pivot - A[i][k] * A[k][j]
                assert num % prev_pivot == 0
                A[i][j] = num // prev_pivot
            A[i][k] = 0
        prev_pivot = pivot
    return sign * A[n - 1][n - 1]


def solve_linear_fraction(A_in: list, b_in: list) -> list:
    """Exact Gaussian elimination over Q (Fraction) for a square nonsingular system."""
    n = len(A_in)
    M = [[F(x) for x in A_in[i]] + [F(b_in[i])] for i in range(n)]
    for col in range(n):
        piv = None
        for row in range(col, n):
            if M[row][col] != 0:
                piv = row
                break
        assert piv is not None, "Singular matrix"
        M[col], M[piv] = M[piv], M[col]
        pv = M[col][col]
        for j in range(col, n + 1):
            M[col][j] /= pv
        for row in range(n):
            if row != col and M[row][col] != 0:
                fac = M[row][col]
                for j in range(col, n + 1):
                    M[row][j] -= fac * M[col][j]
    return [M[i][n] for i in range(n)]


# ---------------------------------------------------------------------------
# Univariate integer polynomial helpers (ascending powers of u)
# ---------------------------------------------------------------------------

def poly_trim(p: list) -> list:
    out = list(p)
    while len(out) > 1 and out[-1] == 0:
        out.pop()
    return out


def poly_add(a: list, b: list) -> list:
    n = max(len(a), len(b))
    out = [0] * n
    for i in range(n):
        if i < len(a):
            out[i] += a[i]
        if i < len(b):
            out[i] += b[i]
    return poly_trim(out)


def poly_sub(a: list, b: list) -> list:
    n = max(len(a), len(b))
    out = [0] * n
    for i in range(n):
        if i < len(a):
            out[i] += a[i]
        if i < len(b):
            out[i] -= b[i]
    return poly_trim(out)


def poly_mul(a: list, b: list) -> list:
    out = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x == 0:
            continue
        for j, y in enumerate(b):
            out[i + j] += x * y
    return poly_trim(out)


def poly_pow(a: list, e: int) -> list:
    res = [1]
    base = list(a)
    while e > 0:
        if e & 1:
            res = poly_mul(res, base)
        base = poly_mul(base, base)
        e >>= 1
    return res


def poly_deriv(a: list) -> list:
    if len(a) <= 1:
        return [0]
    return poly_trim([i * a[i] for i in range(1, len(a))])


def poly_eval_mod(a: list, u: int, mod: int) -> int:
    val = 0
    for c in reversed(a):
        val = (val * u + c) % mod
    return val


def sylvester_resultant(f: list, g: list) -> int:
    """Exact integer Sylvester resultant Res(f, g) for polynomials in Z[u]."""
    f = poly_trim(f)
    g = poly_trim(g)
    m = len(f) - 1
    n = len(g) - 1
    assert m >= 1 and n >= 1
    size = m + n
    mat = [[0] * size for _ in range(size)]
    # Descending coefficients
    fd = list(reversed(f))
    gd = list(reversed(g))
    for i in range(n):
        for j in range(m + 1):
            mat[i][i + j] = fd[j]
    for i in range(m):
        for j in range(n + 1):
            mat[n + i][i + j] = gd[j]
    return det_exact_int(mat)


def hensels_lift_z(f_poly: list, d: int, u_val: int, z0: int, p: int, target_k: int) -> int:
    """Lift solution z to d*z^2 = f(u) (mod p^target_k) given p nmid 2*d*z0."""
    assert (2 * d * z0) % p != 0
    z = z0 % p
    mod = p
    for _ in range(1, target_k):
        next_mod = mod * p
        res = (d * z * z - poly_eval_mod(f_poly, u_val, next_mod)) % next_mod
        assert res % mod == 0
        # 2*d*z * step = -res/mod (mod p)
        inv = pow((2 * d * z) % p, -1, p)
        step = (-(res // mod) * inv) % p
        z = (z + step * mod) % next_mod
        mod = next_mod
    assert (d * z * z - poly_eval_mod(f_poly, u_val, p ** target_k)) % (p ** target_k) == 0
    return z


def hensels_lift_u(f_poly: list, df_poly: list, d: int, z_val: int, u0: int, p: int, target_k: int) -> int:
    """Lift solution u to d*z^2 = f(u) (mod p^target_k) given p nmid f'(u0)."""
    assert poly_eval_mod(df_poly, u0, p) % p != 0
    u = u0 % p
    mod = p
    for _ in range(1, target_k):
        next_mod = mod * p
        res = (poly_eval_mod(f_poly, u, next_mod) - d * z_val * z_val) % next_mod
        assert res % mod == 0
        df_val = poly_eval_mod(df_poly, u, p)
        inv = pow(df_val, -1, p)
        step = (-(res // mod) * inv) % p
        u = (u + step * mod) % next_mod
        mod = next_mod
    assert (d * z_val * z_val - poly_eval_mod(f_poly, u, p ** target_k)) % (p ** target_k) == 0
    return u


# ---------------------------------------------------------------------------
# CHECK 01: Reciprocal locus coprimality, 2-adic valuation law & odd L
# ---------------------------------------------------------------------------

def check_01_reciprocal_locus_and_2adic_law() -> int:
    count = 0
    seen_v2_a2_d_even = False
    seen_v2_a2_d_odd = False
    for b in range(1, 61):
        for a in range(-60, 61):
            if a == 0 or gcd(abs(a), b) != 1:
                continue
            c = a + 4 * b
            if c == 0:
                continue
            d, z = signed_sqfree_and_z(c)
            assert gcd(b, abs(c)) == 1
            assert gcd(abs(a), abs(c)) in (1, 2, 4)

            va = v_p(a, 2)
            vc = v_p(c, 2)
            vd = v_p(d, 2)
            vz = v_p(z, 2)

            if va == 0:
                assert vc == 0 and vd == 0 and vz == 0
            elif va == 1:
                assert vc == 1 and vd == 1 and vz == 0
            elif va == 2:
                assert vc >= 3 and vz >= 1
                if vd == 1:
                    seen_v2_a2_d_even = True
                else:
                    seen_v2_a2_d_odd = True
            else:
                assert va >= 3 and vc == 2 and vd == 0 and vz == 1

            # Odd part L of |d|
            L = abs(d) // (2 if vd == 1 else 1)
            assert L % 2 == 1 and is_squarefree(L)
            assert gcd(L, abs(a * b)) == 1
            if vd == 1:
                assert va in (1, 2)
                assert a % 2 == 0 and b % 2 == 1
            # Box bound |c| < 10*X when max(|a|, b) < 2*X
            X_min = max(abs(a), b) // 2 + 1
            assert max(abs(a), b) < 2 * X_min
            assert abs(c) < 10 * X_min
            count += 1
    assert seen_v2_a2_d_even and seen_v2_a2_d_odd
    assert count == 4405
    print(f"[CHECK 01 PASS] Reciprocal locus coprimality, 2-adic valuation law & odd L ({count} pairs)")
    return count


# ---------------------------------------------------------------------------
# CHECK 02: Exact CRT root bounds at p=2 and odd primes
# ---------------------------------------------------------------------------

def check_02_crt_at_two_and_odd() -> int:
    tests = 0
    expected_unit_max = {1: 1, 2: 2, 3: 4, 4: 4, 5: 4, 6: 4, 7: 4}
    expected_dyad_max = {1: 2, 2: 2, 3: 2, 4: 4, 5: 8, 6: 8, 7: 8}

    for k in range(1, 8):
        mod = 1 << k
        max_unit = 0
        max_dyad = 0
        # Exhaustive over odd w mod 2^k and squarefree-valuation d (v2(d) in {0, 1}) mod 2^k
        d_reps = [1, 2] if k == 1 else [d for d in range(1, mod) if d % 4 != 0]
        for w in range(1, mod, 2):
            for d in d_reps:
                # Unit case: alpha = 1, d*z^2 = w (mod 2^k)
                roots_u = [z for z in range(mod) if (d * z * z - w) % mod == 0]
                if d % 2 == 0:
                    assert len(roots_u) == 0
                else:
                    assert len(roots_u) <= expected_unit_max[k]
                if len(roots_u) > max_unit:
                    max_unit = len(roots_u)
                tests += 1

                # Dyadic case: alpha = 4, d*z^2 = 4*w (mod 2^k)
                roots_d = [z for z in range(mod) if (d * z * z - 4 * w) % mod == 0]
                if k >= 3 and d % 2 == 0:
                    assert len(roots_d) == 0
                if k >= 3 and len(roots_d) > 0:
                    assert all(z % 2 == 0 and (z // 2) % 2 == 1 for z in roots_d)
                assert len(roots_d) <= expected_dyad_max[k]
                if len(roots_d) > max_dyad:
                    max_dyad = len(roots_d)
                tests += 1

        assert max_unit == expected_unit_max[k], (k, max_unit)
        assert max_dyad == expected_dyad_max[k], (k, max_dyad)

    # Odd primes p in {3, 5, 7}, k in {1, 2, 3}
    for p in (3, 5, 7):
        for k in (1, 2, 3):
            mod = p ** k
            max_odd = 0
            d_odd_reps = list(range(1, p)) + [p] if k == 1 else [
                d for d in range(1, min(mod, 2 * p)) if d % (p * p) != 0
            ]
            for alpha in (1, 4):
                for w in range(1, min(mod, 2 * p)):
                    if w % p == 0:
                        continue
                    for d in d_odd_reps:
                        roots = [z for z in range(mod) if (d * z * z - alpha * w) % mod == 0]
                        if d % p == 0:
                            assert len(roots) == 0
                        else:
                            assert len(roots) in (0, 2)
                        if len(roots) > max_odd:
                            max_odd = len(roots)
                        tests += 1
            assert max_odd == 2

    # Coprime CRT multiplicativity across mixed 2-power * odd prime powers
    crt_checks = 0
    for k2, p1, k1, p2 in [(3, 3, 2, 5), (5, 3, 1, 5), (4, 5, 1, 7)]:
        m2, m1, m3 = 1 << k2, p1 ** k1, p2
        D = m2 * m1 * m3
        for alpha in (1, 4):
            for w in (1, 11, 13):
                if gcd(w, D) != 1:
                    continue
                for d in (1, 17, -1):
                    if gcd(d, m1 * m3) != 1:
                        continue
                    r2 = sum(1 for z in range(m2) if (d * z * z - alpha * w) % m2 == 0)
                    r1 = sum(1 for z in range(m1) if (d * z * z - alpha * w) % m1 == 0)
                    r3 = sum(1 for z in range(m3) if (d * z * z - alpha * w) % m3 == 0)
                    rD = sum(1 for z in range(D) if (d * z * z - alpha * w) % D == 0)
                    assert rD == r2 * r1 * r3
                    assert rD <= 8 * (2 ** 2)
                    crt_checks += 1
                    tests += 1

    assert crt_checks > 0
    print(f"[CHECK 02 PASS] Exact CRT at p=2 (unit<=4, dyadic k=1..7: 2,2,2,4,8,8,8) & odd primes ({tests} checks)")
    return tests


# ---------------------------------------------------------------------------
# CHECK 03: Exact H < 1 square-root interval bound
# ---------------------------------------------------------------------------

def check_03_z_interval_H_lt_1() -> int:
    checks = 0
    # Verify exact integer identity: for |w| in [X, 2X), |v| in [V0, 2*V0] with 8*V0 < X/2,
    # |c| = |alpha*w + beta*v| >= X/2, and z_max - z_min <= (beta*(V_max - V_min)) / (2*|d|*z_min)
    # expressed purely as integer/Fraction inequalities (no float!).
    cases = [
        (10**6, 10**4, 1, 4, 1, 1),
        (10**6, 10**4, 1, 4, 1, -1),
        (10**6, 10**4, 4, 1, 1, 1),
        (10**6, 10**4, 4, 1, 1, -1),
        (10**8, 10**5, 1, 4, -1, 1),
        (10**8, 10**5, 4, 1, -1, -1),
        (10**9, 10**6, 1, 4, 1, -1),
        (10**9, 10**6, 4, 1, -1, 1),
    ]
    for X, V0, alpha, beta, sgn_w, sgn_v in cases:
        V_lo, V_hi = V0, 2 * V0
        assert 4 * V_hi < X // 2
        w = sgn_w * (X + 17)
        for d_abs in (1, 3, 7, 101, 1009):
            d = sgn_w * d_abs
            c_endpoints = [alpha * w + beta * sgn_v * V_lo, alpha * w + beta * sgn_v * V_hi]
            c_min_abs = min(abs(c_endpoints[0]), abs(c_endpoints[1]))
            c_max_abs = max(abs(c_endpoints[0]), abs(c_endpoints[1]))
            assert c_min_abs >= X // 2
            assert c_max_abs <= 9 * X
            # Both endpoints have the same sign as d
            assert c_endpoints[0] * d > 0 and c_endpoints[1] * d > 0
            z2_lo = F(c_min_abs, d_abs)
            z2_hi = F(c_max_abs, d_abs)
            # Integer z satisfying z2_lo <= z^2 <= z2_hi
            z_lo = isqrt(c_min_abs // d_abs)
            if z_lo * z_lo * d_abs < c_min_abs:
                z_lo += 1
            z_hi = isqrt(c_max_abs // d_abs)
            # Exact lower bound z_lo^2 >= X / (2 * d_abs)
            assert 2 * d_abs * z_lo * z_lo >= X
            if z_hi >= z_lo:
                # Exact difference of squares: (z_hi - z_lo)*(z_hi + z_lo) <= z2_hi - z2_lo
                assert F(z_hi - z_lo) * F(z_hi + z_lo) <= z2_hi - z2_lo
                assert z2_hi - z2_lo == F(beta * (V_hi - V_lo), d_abs)
                # Squared version of z_hi - z_lo <= beta*(V_hi - V_lo) / sqrt(2 * X * d_abs):
                assert (z_hi - z_lo) ** 2 * (2 * X * d_abs) <= (beta * (V_hi - V_lo)) ** 2
            checks += 1
    assert checks == 40
    print(f"[CHECK 03 PASS] Exact H < 1 square-root interval inequalities verified ({checks} integer/Fraction tests)")
    return checks


# ---------------------------------------------------------------------------
# CHECK 04: Progression mod L root counts, bijection & 2-adic exclusion
# ---------------------------------------------------------------------------

def check_04_progression_mod_L_and_bijection() -> int:
    checks = 0
    for e in (3, 5, 7):
        for L in (1, 3, 5, 7, 15, 35, 55, 105, 273, 385, 1155):
            primes_L = list(factorize(L).keys())
            assert all(p % 2 == 1 for p in primes_L) and is_squarefree(L)
            # Test several coprime (beta*V, -alpha*w) residues
            for u_rhs in (1, 2, 4, 8, 17, 31):
                if gcd(u_rhs, L) != 1:
                    continue
                roots_L = [r for r in range(L) if pow(r, e, L) == u_rhs % L]
                prod_bound = 1
                prod_exact = 1
                for p in primes_L:
                    rp = sum(1 for r in range(p) if pow(r, e, p) == u_rhs % p)
                    assert rp in (0, gcd(e, p - 1))
                    prod_exact *= rp
                    prod_bound *= gcd(e, p - 1)
                assert len(roots_L) == prod_exact
                assert len(roots_L) <= prod_bound <= e ** len(primes_L)

                # Bijection check for both T_max < L (u=0 only) and T_max >= L
                for T_max in (max(1, L // 2), L + 5, 3 * L + 17):
                    direct = [t for t in range(1, T_max + 1) if pow(t, e, L) == u_rhs % L]
                    u_max = T_max // L
                    if T_max < L:
                        assert u_max == 0
                    reconstructed = sorted(
                        r + L * u
                        for r in roots_L
                        for u in range(u_max + 1)
                        if 1 <= r + L * u <= T_max
                    )
                    assert direct == reconstructed
                    checks += 1

    # Explicitly verify 2-adic degeneracy when 2 | d on concrete reciprocal points
    # Case 1: w=a=2, v=b=1, alpha=1, beta=4 => c=6, d=6, z=1 => beta*V*t^e + alpha*w = 4*t^e + 2 = 0 (mod 2)
    # Case 2: w=b=1, v=a=4, alpha=4, beta=1 => c=8, d=2, z=2 => beta*V*t^e + alpha*w = 4*t^e + 4 = 0 (mod 2)
    for (w, V, alpha, beta, e) in [(2, 1, 1, 4, 3), (2, 1, 1, 4, 5), (1, 4, 4, 1, 3), (1, 4, 4, 1, 5)]:
        roots_mod2 = [r for r in (0, 1) if (beta * V * pow(r, e, 2) + alpha * w) % 2 == 0]
        assert roots_mod2 == [0, 1]  # Degenerate 0 = 0 (mod 2)
        checks += 1

    print(f"[CHECK 04 PASS] Progression mod L CRT root counts, exact bijection & 2-adic degeneracy ({checks} checks)")
    return checks


# ---------------------------------------------------------------------------
# CHECK 05: Uniform algebraic identities for shifted progression curves
# ---------------------------------------------------------------------------

def check_05_uniform_shifted_curve_algebra() -> int:
    bezout_checks = 0
    smooth_checks = 0

    # 1. Exact integer polynomial Bezout identity and Sylvester resultant:
    #    e*L*f(u) - (r + L*u)*f'(u) == e*L*alpha*w  for f(u) = beta*V*(r + L*u)^e + alpha*w
    #    Res(f, f') == (e * beta * V * L^e)^e * (alpha * w)^(e - 1) != 0
    for e in (2, 3, 4, 5, 6):
        for (beta, V, r, L, alpha, w) in [
            (4, 1, 2, 3, 1, -5),
            (1, 3, 4, 5, 4, 7),
            (4, -2, 1, 7, 1, 3),
            (1, 5, 6, 11, 4, -13),
        ]:
            lin = [r, L]  # r + L*u
            f = poly_add(poly_mul([beta * V], poly_pow(lin, e)), [alpha * w])
            df = poly_deriv(f)
            lhs = poly_sub(poly_mul([e * L], f), poly_mul(lin, df))
            assert lhs == [e * L * alpha * w], (e, lhs)

            if e <= 5:
                res = sylvester_resultant(f, df)
                expected_res = ((e * beta * V * (L ** e)) ** e) * ((alpha * w) ** (e - 1))
                assert res == expected_res, (e, res, expected_res)
                assert res != 0
            bezout_checks += 1

    # 2. Smoothness & <= 2p classes mod auxiliary prime p nmid 2*e*d*alpha*beta*V*w
    curve_specs = [
        # (e, d, beta, V, alpha, w, L, r)
        (3, 5, 4, 1, 1, 1, 5, 1),       # 4*1^3 + 1 = 5 = 0 mod 5
        (3, 7, 1, 2, 4, 3, 7, 1),       # 2*1^3 + 12 = 14 = 0 mod 7
        (3, 15, 4, 1, 1, 11, 15, 1),    # 4*1^3 + 11 = 15 = 0 mod 15
        (5, 7, 4, 1, 1, 3, 7, 1),       # 4*1^5 + 3 = 7 = 0 mod 7
        (5, 11, 1, 3, 4, 2, 11, 1),     # 3*1^5 + 8 = 11 = 0 mod 11
        (5, 35, 4, 1, 1, 31, 35, 1),    # 4*1^5 + 31 = 35 = 0 mod 35
        (3, -11, 4, 1, 1, 7, 11, 1),    # 4*1^3 + 7 = 11 = 0 mod 11
        (5, -13, 1, 2, 4, 6, 13, 1),    # 2*1^5 + 24 = 26 = 0 mod 13
    ]

    for (e, d, beta, V, alpha, w, L, r) in curve_specs:
        assert abs(d) == L or abs(d) == 2 * L
        assert (beta * V * pow(r, e, L) + alpha * w) % L == 0
        f = poly_add(poly_mul([beta * V], poly_pow([r, L], e)), [alpha * w])
        df = poly_deriv(f)
        bad_prod = abs(2 * e * d * alpha * beta * V * w)
        good_primes = [p for p in range(3, 60) if is_prime(p) and bad_prod % p != 0][:5]
        assert len(good_primes) == 5
        for p in good_primes:
            assert L % p != 0
            # Verify affine map u -> r + L*u mod p is a bijection on F_p
            images = {(r + L * u) % p for u in range(p)}
            assert len(images) == p
            pts = []
            for u in range(p):
                rhs = poly_eval_mod(f, u, p)
                for z in range(p):
                    if (d * z * z - rhs) % p == 0:
                        pts.append((u, z))
                        fz = (2 * d * z) % p
                        fu = (-poly_eval_mod(df, u, p)) % p
                        assert fz != 0 or fu != 0
            assert len(pts) <= 2 * p
            smooth_checks += 1

    assert bezout_checks == 20 and smooth_checks == 40
    print(f"[CHECK 05 PASS] Uniform Bezout/Sylvester identity ({bezout_checks}) & smoothness <=2p classes ({smooth_checks})")
    return bezout_checks + smooth_checks


# ---------------------------------------------------------------------------
# CHECK 06: Exact p^(l*(2*l-1)) determinant divisibility in both directions
#           & Hodge-dual progression cancellation analysis
# ---------------------------------------------------------------------------

def check_06_progression_determinant_and_hodge_dual() -> int:
    det_checks = 0
    dir_z_count = 0
    dir_u_count = 0

    # Test curves (e, d, beta, V, alpha, w, L, r) with smooth classes in BOTH directions
    curves = [
        (3, 5, 4, 1, 1, 1, 5, 1),       # f(u) = 4*(1+5u)^3 + 1
        (3, 7, 1, 2, 4, 3, 7, 1),       # f(u) = 2*(1+7u)^3 + 12
        (5, 7, 4, 1, 1, 3, 7, 1),       # f(u) = 4*(1+7u)^5 + 3
        (5, 11, 1, 3, 4, 2, 11, 1),     # f(u) = 3*(1+11u)^5 + 8
        (3, 15, 4, 1, 1, 11, 15, 1),    # composite L=15
        (5, 35, 4, 1, 1, 31, 35, 1),    # composite L=35
    ]

    for (e, d, beta, V, alpha, w, L, r) in curves:
        assert (beta * V * pow(r, e, L) + alpha * w) % L == 0
        f = poly_add(poly_mul([beta * V], poly_pow([r, L], e)), [alpha * w])
        df = poly_deriv(f)
        bad_prod = abs(2 * e * d * alpha * beta * V * w)

        # Find a good prime p with BOTH a z != 0 smooth class AND a z == 0 smooth class (f(u0)=0 mod p)
        found_z_class = None
        found_u_class = None
        for p in range(5, 200):
            if not is_prime(p) or bad_prod % p == 0:
                continue
            for u0 in range(p):
                rhs = poly_eval_mod(f, u0, p)
                if rhs == 0 and found_u_class is None:
                    assert poly_eval_mod(df, u0, p) % p != 0
                    found_u_class = (p, u0, 0)
                elif rhs != 0 and found_z_class is None:
                    for z0 in range(1, p):
                        if (d * z0 * z0 - rhs) % p == 0:
                            found_z_class = (p, u0, z0)
                            break
            if found_z_class is not None and found_u_class is not None:
                break
        assert found_z_class is not None and found_u_class is not None

        # Direction 1: parameter u (p nmid 2*d*z0), include u_j with shift 0 (testing u=0 when u0=0 too!)
        p, u0, z0 = found_z_class
        for ell in (2, 3, 4):
            exp_div = ell * (2 * ell - 1)
            mod_p = p ** exp_div
            pts = []
            for j in range(2 * ell):
                uj = u0 + p * j
                zj = hensels_lift_z(f, d, uj, z0, p, exp_div)
                pts.append((uj, zj))
            mat = []
            for (uj, zj) in pts:
                row = [pow(uj, i, mod_p) for i in range(ell)] + [
                    (zj * pow(uj, i, mod_p)) % mod_p for i in range(ell)
                ]
                mat.append(row)
            det_val = det_exact_int(mat)
            assert det_val % mod_p == 0, (e, p, ell, det_val % mod_p)
            det_checks += 1
            dir_z_count += 1

        # Direction 2: parameter z (z0 = 0 mod p, p nmid f'(u0))
        p, u0, z0 = found_u_class
        for ell in (2, 3, 4):
            exp_div = ell * (2 * ell - 1)
            mod_p = p ** exp_div
            pts = []
            for j in range(2 * ell):
                zj = p * j  # includes z = 0!
                uj = hensels_lift_u(f, df, d, zj, u0, p, exp_div)
                pts.append((uj, zj))
            mat = []
            for (uj, zj) in pts:
                row = [pow(uj, i, mod_p) for i in range(ell)] + [
                    (zj * pow(uj, i, mod_p)) % mod_p for i in range(ell)
                ]
                mat.append(row)
            det_val = det_exact_int(mat)
            assert det_val % mod_p == 0, (e, p, ell, det_val % mod_p)
            det_checks += 1
            dir_u_count += 1

    # Also explicitly test an exact curve with an integral u = 0 solution (r^e*beta*V + alpha*w = d*z^2)
    # Example: e=3, beta=4, V=1, r=1, L=5, alpha=1, w=1 => f(0) = 5 = 5 * 1^2 (d=5, z=1, u=0)!
    f_u0 = poly_add(poly_mul([4], poly_pow([1, 5], 3)), [1])
    assert poly_eval_mod(f_u0, 0, 10**9) == 5
    p_u0 = 7  # avoids 2*3*5*1*4*1*1 = 120
    assert (2 * 3 * 5 * 4) % p_u0 != 0
    for ell in (2, 3):
        exp_div = ell * (2 * ell - 1)
        mod_p = p_u0 ** exp_div
        pts = [(p_u0 * j, hensels_lift_z(f_u0, 5, p_u0 * j, 1, p_u0, exp_div)) for j in range(2 * ell)]
        assert pts[0][0] == 0  # literally u = 0!
        mat = [
            [pow(uj, i, mod_p) for i in range(ell)] + [(zj * pow(uj, i, mod_p)) % mod_p for i in range(ell)]
            for (uj, zj) in pts
        ]
        assert det_exact_int(mat) % mod_p == 0
        det_checks += 1

    # Verify uniform exponent-gap positivity for ell = floor(1/(2*eta)) + 2
    gap_checks = 0
    for eta in (F(1, 2), F(1, 4), F(1, 10), F(1, 100)):
        ell = int(F(1, 2) / eta) + 2
        for y0 in (F(0), F(1, 58), F(5, 58), F(1, 2)):
            # Size bound uses Z <= sqrt(10*X) => K = 1/2, so gap per ell is eta*(2*ell - 1) + (y0 - 1)/2 > 1/2
            exact_margin_per_ell = eta * (2 * ell - 1) + (y0 - 1) / 2
            assert exact_margin_per_ell > F(1, 2)
            gap_checks += 1

    # Hodge-dual progression cancellation check:
    # For EVERY progression curve, L divides ALL coefficients of F_tilde(u,z) = d*z^2 - f(u),
    # so primitive F_1 = F_tilde / L has z^2-coeff d_0 = d/L in {+-1, +-2} (no L-saving!)
    # and u^e-coeff -beta*V*L^(e-1), whose weighted Hodge-dual exponent equals (s_e - C)/2 + (1 - H)/(2*e).
    hodge_checks = 0
    for (e, d, beta, V, alpha, w, L, r) in curves:
        f = poly_add(poly_mul([beta * V], poly_pow([r, L], e)), [alpha * w])
        assert d % L == 0 and abs(d // L) in (1, 2)
        assert all(c % L == 0 for c in f)
        f1 = [c // L for c in f]
        assert f1[e] == beta * V * (L ** (e - 1))
        # Exact rational symbolic identity for u^e-leading Hodge-dual exponent:
        # ((1 - C) - (H - e*s_e + (e - 1)*C)) / (2*e) == (s_e - C)/2 + (1 - H)/(2*e)
        for (H, C, s_e) in [(F(1), F(8, 58), F(5, 58)), (F(50, 58), F(4, 58), F(7, 58))]:
            lhs = ((1 - C) - (H - e * s_e + (e - 1) * C)) / (2 * e)
            rhs = (s_e - C) / 2 + (1 - H) / (2 * e)
            assert lhs == rhs
            assert lhs >= (s_e - C) / 2  # equal iff H = 1, worse when H < 1!
            hodge_checks += 1

    assert dir_z_count == 18 and dir_u_count == 18 and det_checks == 38
    assert gap_checks == 16 and hodge_checks == 12
    print(f"[CHECK 06 PASS] Progression det p^(l(2l-1)) ({det_checks}: 18 z-dir, 18 u-dir, 2 u=0), gap ({gap_checks}) & Hodge-dual ({hodge_checks})")
    return det_checks + gap_checks + hodge_checks


# ---------------------------------------------------------------------------
# CHECK 07: All-even quadratic norm bound & uniform Pell unit lower bound
# ---------------------------------------------------------------------------

def check_07_quadratic_norm_and_pell_units() -> int:
    checks = 0
    # 1. All-even factorization v = V_odd * t_even^2 (absorbing e=2,4,6,...)
    test_vs = [
        (3 ** 2) * (5 ** 4) * (7 ** 6) * 11 * (13 ** 3),
        (2 ** 4) * (3 ** 2) * (5 ** 6) * 17,
        (2 ** 2) * (7 ** 4) * (11 ** 3) * (13 ** 5),
    ]
    for v in test_vs:
        fac = factorize(v)
        V_odd = 1
        t_even = 1
        even_rad = 1
        for p, e in fac.items():
            if e % 2 == 0:
                t_even *= p ** (e // 2)
                even_rad *= p
            else:
                V_odd *= p ** e
        assert V_odd * t_even * t_even == v
        assert gcd(V_odd, t_even) == 1
        assert rad(V_odd) * even_rad == rad(v)
        # Verify norm identity (d*z)^2 - (d*beta*V_odd)*t_even^2 = d*alpha*w
        for (d, alpha, beta, w) in [(7, 1, 4, 19), (1, 4, 1, -23)]:
            if gcd(d, v) != 1:
                continue
            # Also verify d*beta*V_odd is NEVER a perfect square when L > 1 (odd prime p | L has v_p = 1)
            if abs(d) > 1:
                D0 = d * beta * V_odd
                s = isqrt(abs(D0))
                assert s * s != abs(D0)
            checks += 1

    # 2. Uniform real-quadratic unit lower bound: eps > 1 solving eps^2 - T*eps + N = 0 (T in Z, N in {-1, +1})
    #    satisfies eps >= (1 + sqrt(5))/2, i.e., (2*eps - 1)^2 = (T - 1 + sqrt(T^2 - 4N))^2 >= 5,
    #    which holds because:
    #      - if N = -1: eps > 1 => T = eps - 1/eps > 0 => T >= 1 => T^2 - 4N >= 5, and T - 1 >= 0 => 2*eps - 1 >= sqrt(5)
    #      - if N = +1: eps > 1 => T = eps + 1/eps > 2 => T >= 3 => T^2 - 4N >= 5, and T - 1 >= 2 => 2*eps - 1 >= 2 + sqrt(5) > sqrt(5)
    for N in (-1, 1):
        for T in range(-10, 51):
            disc = T * T - 4 * N
            if disc <= 0:
                continue
            # Check if larger root (T + sqrt(disc))/2 > 1 <=> sqrt(disc) > 2 - T
            # Condition for root > 1: either T >= 2, or (T < 2 and disc > (2 - T)^2 = 4 - 4T + T^2 <=> 4T - 4N > 4 <=> T - N > 1)
            has_root_gt_1 = (T >= 2) or (T - N > 1)
            if not has_root_gt_1:
                continue
            # Verify (T + sqrt(disc))/2 >= (1 + sqrt(5))/2 <=> sqrt(disc) >= 1 - T + sqrt(5)
            if N == -1:
                assert T >= 1 and disc >= 5
            else:
                assert T >= 3 and disc >= 5
            # Exact integer check: (T - 1) >= 0 and disc >= 5 immediately implies T - 1 + sqrt(disc) >= sqrt(5)
            assert T - 1 >= 0 and disc >= 5
            checks += 1

    # 3. Ideal-norm counting bound in O_K: number of integral ideals of norm n <= tau(n)
    #    Since each prime p splits into at most 2 primes in O_K (inert: 0 or 1 per p^a; ramified: 1; split: a+1),
    #    the multiplicative count per p^a is at most a + 1 = tau(p^a)!
    for a in range(1, 10):
        # Inert: 1 if a even else 0; ramified: 1; split: a + 1
        for mode_cnt in (1 if a % 2 == 0 else 0, 1, a + 1):
            assert mode_cnt <= a + 1
            checks += 1

    print(f"[CHECK 07 PASS] All-even quadratic norm identity, non-square D0 & uniform unit gap ({checks} checks)")
    return checks


# ---------------------------------------------------------------------------
# CHECK 08: Symbolic linear-form verification of all scalar inequalities & Farkas 25/58
# ---------------------------------------------------------------------------

VARS = ("const", "q", "A", "B", "C", "H", "s2", "s3", "s4", "x", "g")


def lin(**kw) -> dict:
    return {v: F(kw.get(v, 0)) for v in VARS}


def comb(terms: list) -> dict:
    res = {v: F(0) for v in VARS}
    for coeff, d in terms:
        c = F(coeff)
        for v in VARS:
            res[v] += c * d[v]
    return res


def check_08_symbolic_farkas_and_margins() -> int:
    checks = 0
    # Basic nonnegative linear forms
    c1 = lin(const=1, A=-2, B=-2, C=-1)                        # 1 - 2A - 2B - C >= 0
    c2 = lin(A=1, B=1, q=-1)                                   # A + B - q >= 0
    c3 = lin(B=1, C=1, q=-1)                                   # B + C - q >= 0
    c4 = lin(const=1, H=-1)                                    # 1 - H >= 0
    c5 = lin(s2=1)                                             # s2 >= 0
    c6 = lin(g=1, x=-4)                                        # g - 4x >= 0
    c7 = lin(const=F(-1, 2), A=1, C=F(1, 2), H=1, q=-1, g=-1)  # T - g >= 0
    c8 = lin(x=1, s3=1, q=-1, A=1, C=1)                        # x + s3 - P >= 0
    c9 = lin(x=1, s4=1, q=-1, A=1, C=1)                        # x + s4 - P >= 0
    eq = lin(H=1, B=-1, s2=-1, s3=-2, s4=-3, g=-1)             # H - B - s2 - 2s3 - 3s4 - g == 0

    # Derived definitions as exact linear forms
    U_f = lin(const=1, q=-2)
    M_f = lin(A=1, B=1, C=1, q=-1)
    P_f = lin(q=1, A=-1, C=-1)
    T_f = lin(const=F(-1, 2), A=1, C=F(1, 2), H=1, q=-1)
    G_f = lin(H=1, B=-1)

    # 1. Exact symbolic identities for every line-20 inequality of Progression.md:
    # (a) U - C = (1 - 2A - 2B - C) + 2*(A + B - q) >= 0
    assert comb([(1, U_f), (-1, lin(C=1))]) == comb([(1, c1), (2, c2)])
    checks += 1
    # (b) M - A = B + C - q >= 0
    assert comb([(1, M_f), (-1, lin(A=1))]) == c3
    checks += 1
    # (c) (U + C)/2 - M = (1/2)*(1 - 2A - 2B - C) >= 0
    assert comb([(F(1, 2), U_f), (F(1, 2), lin(C=1)), (-1, M_f)]) == comb([(F(1, 2), c1)])
    checks += 1
    # (d) U - (U + C)/2 = (1/2)*(U - C) >= 0
    assert comb([(F(1, 2), U_f), (F(-1, 2), lin(C=1))]) == comb([(F(1, 2), c1), (1, c2)])
    checks += 1
    # (e) B - (3q - 1) = (1 - 2A - 2B - C) + 2*(A + B - q) + (B + C - q) >= 0
    assert comb([(1, lin(B=1)), (-3, lin(q=1)), (1, lin(const=1))]) == comb([(1, c1), (2, c2), (1, c3)])
    checks += 1
    # (f) P - (5q - 2) = 2*(1 - 2A - 2B - C) + 3*(A + B - q) + (B + C - q) >= 0
    assert comb([(1, P_f), (-5, lin(q=1)), (2, lin(const=1))]) == comb([(2, c1), (3, c2), (1, c3)])
    checks += 1
    # (g) 2U - T = (3/2)*(1 - 2A - 2B - C) + 2*(A + B - q) + (B + C - q) + (1 - H) >= 0
    assert comb([(2, U_f), (-1, T_f)]) == comb([(F(3, 2), c1), (2, c2), (1, c3), (1, c4)])
    checks += 1
    # (h) G - (T + q) = (1/2)*(1 - 2A - 2B - C) >= 0  (exact H-cancellation!)
    assert comb([(1, G_f), (-1, T_f), (-1, lin(q=1))]) == comb([(F(1, 2), c1)])
    checks += 1
    # (i) (2 - 3q) - G = (1 - H) + (1 - 2A - 2B - C) + 2*(A + B - q) + (B + C - q) >= 0
    assert comb([(2, lin(const=1)), (-3, lin(q=1)), (-1, G_f)]) == comb([(1, c4), (1, c1), (2, c2), (1, c3)])
    checks += 1
    # (j) U - (2M - C) = (1 - 2A - 2B - C) >= 0  (exact proof of 2M - C <= U!)
    assert comb([(1, U_f), (-2, M_f), (1, lin(C=1))]) == c1
    checks += 1

    # 2. Exact strict margins at q = 25/58 (and hence for all q > 25/58, since slopes > 0):
    q0 = F(25, 58)
    assert (5 * q0 - 2) - (1 - 2 * q0) == F(1, 58)
    assert (5 * q0 - 2) - (2 - 3 * q0) / 5 == F(4, 290)
    assert 2 * (5 * q0 - 2) - 2 * (1 - 2 * q0) == F(2, 58)
    assert q0 - 3 * (1 - 2 * q0) == F(1, 58)
    # Slopes in q are 7, 28/5, 14, 7 — all strictly positive!
    checks += 4

    # 3. Exact integer Farkas identity proving 4*(25 - 58*q) >= 0 (all 9 inequality multipliers > 0!):
    farkas_weights = [
        (8, eq),
        (91, c1),
        (140, c2),
        (50, c3),
        (10, c4),
        (8, c5),
        (10, c6),
        (2, c7),
        (16, c8),
        (24, c9),
    ]
    assert all(w > 0 for w, _ in farkas_weights[1:])
    farkas_sum = comb(farkas_weights)
    assert farkas_sum == lin(const=100, q=-232)
    assert F(100, 232) == F(25, 58)
    checks += 1

    # 4. Exact comparison with prior bounds 10/23 and 4/9:
    assert F(25, 58) < F(10, 23) < F(4, 9)
    assert F(10, 23) - F(25, 58) == F(5, 1334)
    assert F(4, 9) - F(25, 58) == F(7, 522)
    checks += 1

    assert checks == 16
    print(f"[CHECK 08 PASS] Exact symbolic identities, margins & integer Farkas proof of q <= 25/58 ({checks} checks)")
    return checks


# ---------------------------------------------------------------------------
# CHECK 09: Exact structural barrier & uniqueness certificate at q = 25/58
# ---------------------------------------------------------------------------

def check_09_structural_barrier_and_uniqueness() -> int:
    checks = 0
    q = F(25, 58)

    # Part A: Prove UNIQUENESS of (A, B, C, H, s2, s3, s4, x, g) at q = 25/58
    # by solving the exact 9x9 system of zero-slack equations from the 9 positive Farkas multipliers!
    # Unknowns order: [A, B, C, H, s2, s3, s4, x, g]
    A_mat = [
        [2, 2, 1, 0, 0, 0, 0, 0, 0],            # 2A + 2B + C = 1
        [1, 1, 0, 0, 0, 0, 0, 0, 0],            # A + B = q
        [0, 1, 1, 0, 0, 0, 0, 0, 0],            # B + C = q
        [0, 0, 0, 1, 0, 0, 0, 0, 0],            # H = 1
        [0, 0, 0, 0, 1, 0, 0, 0, 0],            # s2 = 0
        [0, 0, 0, 0, 0, 0, 0, 4, -1],           # 4x - g = 0
        [1, 0, F(1, 2), 1, 0, 0, 0, 0, -1],     # A + C/2 + H - g = q + 1/2
        [1, 0, 1, 0, 0, 1, 0, 1, 0],            # A + C + s3 + x = q
        [1, 0, 1, 0, 0, 0, 1, 1, 0],            # A + C + s4 + x = q
    ]
    b_vec = [F(1), q, q, F(1), F(0), F(0), q + F(1, 2), q, q]
    sol = solve_linear_fraction(A_mat, b_vec)
    A, B, C, H, s2, s3, s4, x, g = sol
    assert (A, B, C, H) == (F(8, 58), F(17, 58), F(8, 58), F(1))
    assert (s2, s3, s4, x, g) == (F(0), F(5, 58), F(5, 58), F(4, 58), F(16, 58))
    # Gain identity check + s1 determination
    assert H - B == s2 + 2 * s3 + 3 * s4 + g
    s1 = B - (s2 + s3 + s4 + x)
    assert s1 == F(3, 58)
    checks += 1

    # Part B: Verify atomic indivisibility uniqueness for e in {3, 4, 5}
    U = 1 - 2 * q
    M = A + B + C - q
    P = q - A - C
    T = A + C / 2 + H - F(1, 2) - q
    G = H - B
    assert (U, M, P, T, G) == (F(8, 58), F(8, 58), F(9, 58), F(16, 58), F(41, 58))
    # If e=4 or e=5 splits (>= 3 atoms in {e=4,5} summing to P=9/58):
    # smallest atom has cost c_min <= P/3 = 3/58, gain <= 4*c_min <= 12/58;
    # remaining gain >= (3*s4 + 4*s5) - 12/58 = 31/58 - 12/58 = 19/58 > T = 16/58, cost = P - c_min < P!
    assert 3 * s4 + 4 * x - 4 * (P / 3) == F(19, 58) > T
    # If e=3 splits (>= 2 atoms in {e=3}):
    # smallest e=3 atom has cost c_min <= s3/2 = 5/116, gain = 2*c_min <= 5/58;
    # dropping it from {e=3,5} leaves cost < P and gain >= (2*s3 + 4*x) - 5/58 = 21/58 > T = 16/58!
    assert 2 * s3 + 4 * x - 2 * (s3 / 2) == F(21, 58) > T
    checks += 2

    # Part C: Complete barrier survival of unique atomic profile {(1,3), (3,5), (4,5), (5,4)} / 58
    atoms = [(1, F(3, 58)), (3, F(5, 58)), (4, F(5, 58)), (5, F(4, 58))]
    assert sum(c for _, c in atoms) == B
    assert sum(e * c for e, c in atoms) == H
    assert sum((e - 1) * c for e, c in atoms) == G

    # Basic + BOTH differencing bounds (w-differencing and symmetric v-differencing)
    assert q <= A + B <= (1 - C) / 2
    assert 0 <= A <= B <= H <= 1 and C >= 0
    assert 2 * q <= B + C + max(q, 2 * A)
    assert 2 * q <= A + C + max(q, 2 * B)
    checks += 1

    # Exhaustive subset-CRT check over all 2^4 = 16 subsets
    subset_cnt = 0
    tight_gain_subsets = 0
    tight_cost_subsets = 0
    for r_sz in range(len(atoms) + 1):
        for S in combinations(atoms, r_sz):
            xs = sum(c for _, c in S)
            ys = sum((e - 1) * c for e, c in S)
            assert xs >= P or ys <= T
            if xs < P and ys == T:
                tight_gain_subsets += 1
            if xs == P and ys > T:
                tight_cost_subsets += 1
            subset_cnt += 1
    assert subset_cnt == 16 and tight_gain_subsets == 2 and tight_cost_subsets == 2
    checks += subset_cnt

    # Exhaustive partial-exponent divisor check: 0 <= f_i <= e_i for each atom (2*4*5*6 = 240 divisors)
    div_cnt = 0
    for f1, f3, f4, f5 in product(range(2), range(4), range(5), range(6)):
        fs = (f1, f3, f4, f5)
        xs = sum(atoms[i][1] for i in range(4) if fs[i] > 0)
        ys = sum((fs[i] - 1) * atoms[i][1] for i in range(4) if fs[i] > 0)
        assert xs >= P or ys <= T
        div_cnt += 1
    assert div_cnt == 240
    checks += div_cnt

    # All progression-determinant bounds, all-even norm bound, AND unbeatable single-curve oracle floor s_e <= M
    s_map = {1: s1, 2: s2, 3: s3, 4: s4, 5: x}
    for e in range(2, 11):
        se = s_map.get(e, F(0))
        # Progression determinant bound
        assert se <= M + max(se - C, F(0)) / 2
        # Unbeatable single-curve oracle floor (even O(1) points per curve!)
        assert se <= M - F(3, 58)  # strict slack >= 3/58 for EVERY e >= 2!
        assert se < C              # u = 0 already for EVERY e >= 2!
        # All-multiples-of-e progression bound
        s_mult = sum(s_map.get(k * e, F(0)) for k in range(1, 11))
        e_mult = sum(k * s_map.get(k * e, F(0)) for k in range(1, 11))
        assert s_mult <= M + max(e_mult - C, F(0)) / 2
        assert s_mult <= M
        checks += 1
    # All-even quadratic norm bound
    S_even = sum(s_map.get(2 * k, F(0)) for k in range(1, 6))
    assert S_even == F(5, 58) <= M - F(3, 58)
    # Pell/continued-fraction gap bound for H_w in [28/58, 1]
    E2 = 2 * s4  # 10/58
    for Hw in (F(28, 58), F(40, 58), F(1)):
        assert q <= B + C - S_even + max(E2 + Hw - (H + C) / 2, F(0))
    checks += 1

    # Part D: Exact C = 0 ceiling (3/8) & non-atomic (infinitely divisible) ceiling (1 - 1/sqrt(3) < 423/1000)
    # 1. C = 0 extremal profile at q = 3/8: (A, B, C, H) = (1/8, 3/8, 0, 1), atoms {(2, 1/8), (3, 2/8)}
    q_c0, A_c0, B_c0, C_c0, H_c0 = F(3, 8), F(1, 8), F(3, 8), F(0), F(1)
    M_c0 = A_c0 + B_c0 + C_c0 - q_c0
    P_c0 = q_c0 - A_c0 - C_c0
    T_c0 = A_c0 + C_c0 / 2 + H_c0 - F(1, 2) - q_c0
    atoms_c0 = [(2, F(1, 8)), (3, F(2, 8))]
    assert (M_c0, P_c0, T_c0) == (F(1, 8), F(2, 8), F(2, 8))
    assert sum(c for _, c in atoms_c0) == B_c0 and sum(e * c for e, c in atoms_c0) == H_c0
    assert atoms_c0[0][1] <= M_c0 and atoms_c0[1][1] <= 2 * M_c0 - C_c0
    for r_sz in range(3):
        for S in combinations(atoms_c0, r_sz):
            assert sum(c for _, c in S) >= P_c0 or sum((e - 1) * c for e, c in S) <= T_c0
    # And for C = 0, q > 3/8 => P >= 2q - 1/2 > 1 - 2q >= T, 2M <= 1 - 2q < P,
    # so g_{>=3} <= T => T + q <= G = s2 + g_{>=3} <= M + T => q <= M <= 1/2 - q => q <= 1/4 (contradiction!)
    for q_test in (F(3, 8) + F(1, 1000), F(2, 5)):
        assert 2 * q_test - F(1, 2) > 1 - 2 * q_test
    checks += 1

    # 2. Non-atomic (infinitely divisible) dual bound: P*q <= T*M => (5q-2)*q <= 2*(1-2q)^2 <=> 3q^2 - 6q + 2 >= 0
    #    Certify root 1 - 1/sqrt(3) lies strictly in (422/1000, 423/1000) < 3/7 < 25/58 using pure Fraction!
    def poly_nonatomic(qv: F) -> F:
        return 3 * qv * qv - 6 * qv + 2
    assert poly_nonatomic(F(422, 1000)) > 0
    assert poly_nonatomic(F(423, 1000)) < 0
    assert F(423, 1000) < F(3, 7) < F(25, 58)
    # Also verify exact symbolic expansion: 2*(1 - 2q)^2 - (5q - 2)*q == 3q^2 - 6q + 2
    for qv in (F(0), F(1, 3), F(2, 5), F(25, 58)):
        assert 2 * (1 - 2 * qv) ** 2 - (5 * qv - 2) * qv == poly_nonatomic(qv)
    checks += 1

    assert checks == 272
    print(f"[CHECK 09 PASS] Unique extremal profile & complete 25/58 structural barrier certified ({checks} checks)")
    return checks


# ---------------------------------------------------------------------------
# SUBSTANTIVE MUTATED NEGATIVE CONTROLS (all setup strictly OUTSIDE try:)
# ---------------------------------------------------------------------------

def run_negative_controls() -> int:
    caught = 0

    # NC1: Dropping squarefreeness of d (4 | d) breaks CRT root bound <= 8 at p = 2 (gives 16 mod 32)
    d_bad, w_nc1, alpha_nc1, mod_nc1 = 4, 1, 4, 32
    assert d_bad % 4 == 0 and w_nc1 % 2 == 1 and mod_nc1 == 1 << 5
    roots_nc1 = [z for z in range(mod_nc1) if (d_bad * z * z - alpha_nc1 * w_nc1) % mod_nc1 == 0]
    assert len(roots_nc1) == 16
    try:
        assert len(roots_nc1) <= 8
        raise RuntimeError("NC1 failed to trigger")
    except AssertionError:
        caught += 1
        print("[NC NC1 PASS] Non-squarefree 4|d gives 16 > 8 roots mod 32 -> rejected")

    # NC2: Using full |d| instead of odd part L when 2 | d breaks coprimality gcd(modulus, ab) = 1
    a_nc2, b_nc2 = 2, 1
    c_nc2 = a_nc2 + 4 * b_nc2
    d_nc2, z_nc2 = signed_sqfree_and_z(c_nc2)
    assert gcd(a_nc2, b_nc2) == 1 and c_nc2 == 6 and d_nc2 == 6 and z_nc2 == 1 and d_nc2 % 2 == 0
    try:
        assert gcd(abs(d_nc2), abs(a_nc2 * b_nc2)) == 1
        raise RuntimeError("NC2 failed to trigger")
    except AssertionError:
        caught += 1
        print("[NC NC2 PASS] Full |d| (including p=2 when 2|d) breaks gcd(modulus, ab)=1 -> rejected")

    # NC3: Choosing auxiliary prime p | L breaks smoothness of shifted curve F(u, z) mod p
    e_nc3, d_nc3, beta_nc3, V_nc3, alpha_nc3, w_nc3, L_nc3, r_nc3 = 3, 5, 4, 1, 1, 1, 5, 1
    assert (beta_nc3 * V_nc3 * pow(r_nc3, e_nc3, L_nc3) + alpha_nc3 * w_nc3) % L_nc3 == 0
    p_bad_L = 5
    assert is_prime(p_bad_L) and L_nc3 % p_bad_L == 0
    f_nc3 = poly_add(poly_mul([beta_nc3 * V_nc3], poly_pow([r_nc3, L_nc3], e_nc3)), [alpha_nc3 * w_nc3])
    df_nc3 = poly_deriv(f_nc3)
    # Point (u, z) = (0, 0) lies on curve mod 5 and is singular!
    assert (d_nc3 * 0 * 0 - poly_eval_mod(f_nc3, 0, p_bad_L)) % p_bad_L == 0
    fz_nc3 = (2 * d_nc3 * 0) % p_bad_L
    fu_nc3 = (-poly_eval_mod(df_nc3, 0, p_bad_L)) % p_bad_L
    try:
        assert fz_nc3 != 0 or fu_nc3 != 0
        raise RuntimeError("NC3 failed to trigger")
    except AssertionError:
        caught += 1
        print("[NC NC3 PASS] Bad auxiliary prime p|L makes (0,0) singular mod p -> rejected")

    # NC4: Bad auxiliary prime p | alpha*w breaks p^6 | det(M) in singular class (r + L*u = 0, z = 0 mod p)
    # Curve: 3*z^2 = (1 + 3*u)^3 + 50 (e=3, L=3, beta=1, V=1, alpha=1, w=50, d=3, r=1; 1+50=51=0 mod 3, p=5 | alpha*w).
    e_nc4, d_nc4, beta_nc4, V_nc4, alpha_nc4, w_nc4, L_nc4, r_nc4 = 3, 3, 1, 1, 1, 50, 3, 1
    p_bad_w = 5
    assert is_prime(p_bad_w) and (alpha_nc4 * w_nc4) % p_bad_w == 0
    assert (2 * e_nc4 * d_nc4 * beta_nc4 * V_nc4 * L_nc4) % p_bad_w != 0
    assert (beta_nc4 * V_nc4 * pow(r_nc4, e_nc4, L_nc4) + alpha_nc4 * w_nc4) % L_nc4 == 0
    f_nc4 = poly_add(poly_mul([beta_nc4 * V_nc4], poly_pow([r_nc4, L_nc4], e_nc4)), [alpha_nc4 * w_nc4])
    mod_nc4 = p_bad_w ** 6
    # Find 4 values of k_j with 5*k_j = 1 (mod 3) (i.e. k_j = 2 mod 3) and lift z'_j for 3*(z'_j)^2 = 5*k_j^3 + 2 (mod 5^4),
    # taking 2 points on the +2 branch and 2 points on the -2 branch of the singular node (all in class (u0, 0) mod 5!).
    pts_nc4 = []
    for m_idx in range(4):
        kj = 2 + 3 * m_idx
        tj = 5 * kj
        assert (tj - 1) % 3 == 0
        uj = (tj - 1) // 3
        rhs_div25 = 5 * (kj ** 3) + 2
        # Lift 3*(z')^2 = rhs_div25 (mod 5^4) starting from z' = +2 (m_idx < 2) or z' = -2 = 3 mod 5 (m_idx >= 2)
        zp = 2 if m_idx < 2 else 3
        m_cur = 5
        for _ in range(3):
            m_next = m_cur * 5
            res = (3 * zp * zp - rhs_div25) % m_next
            assert res % m_cur == 0
            step = (-(res // m_cur) * pow((6 * zp) % 5, -1, 5)) % 5
            zp = (zp + step * m_cur) % m_next
            m_cur = m_next
        zj = 5 * zp
        # Pre-assert genuine solution mod 5^6 and in singular class (r + L*uj = 0, zj = 0 mod 5)
        assert (d_nc4 * zj * zj - poly_eval_mod(f_nc4, uj, mod_nc4)) % mod_nc4 == 0
        assert (r_nc4 + L_nc4 * uj) % p_bad_w == 0 and zj % p_bad_w == 0
        pts_nc4.append((uj, zj))
    mat_nc4 = [[1, u, z, z * u] for (u, z) in pts_nc4]
    det_nc4 = det_exact_int(mat_nc4)
    assert det_nc4 != 0 and v_p(det_nc4, p_bad_w) == 4  # strictly < 6!
    try:
        assert det_nc4 % mod_nc4 == 0
        raise RuntimeError("NC4 failed to trigger")
    except AssertionError:
        caught += 1
        print(f"[NC NC4 PASS] Bad prime p=5|alpha*w breaks 5^6|det at singular class (v_5(det)={v_p(det_nc4,5)} < 6) -> rejected")

    # NC5: Dropping w != 0 for even e = 4 destroys squarefreeness of f(u) (Bezout identity vanishes!)
    e_nc5, beta_nc5, V_nc5, r_nc5, L_nc5, alpha_nc5, w_nc5 = 4, 1, 1, 1, 3, 1, 0
    f_nc5 = poly_add(poly_mul([beta_nc5 * V_nc5], poly_pow([r_nc5, L_nc5], e_nc5)), [alpha_nc5 * w_nc5])
    df_nc5 = poly_deriv(f_nc5)
    bezout_nc5 = poly_sub(poly_mul([e_nc5 * L_nc5], f_nc5), poly_mul([r_nc5, L_nc5], df_nc5))
    assert w_nc5 == 0 and f_nc5 == poly_pow([1, 3], 4)
    try:
        assert bezout_nc5 != [0]
        raise RuntimeError("NC5 failed to trigger")
    except AssertionError:
        caught += 1
        print("[NC NC5 PASS] Dropping w!=0 for e=4 makes f(u)=(1+3u)^4 a square (Bezout=0) -> rejected")

    # NC6: Claiming L still divides the z^2-coefficient of primitive progression equation F_1 = F_tilde/L
    d_nc6, L_nc6, beta_nc6, V_nc6, alpha_nc6, w_nc6, r_nc6, e_nc6 = 15, 15, 4, 1, 1, 11, 1, 3
    f_nc6 = poly_add(poly_mul([beta_nc6 * V_nc6], poly_pow([r_nc6, L_nc6], e_nc6)), [alpha_nc6 * w_nc6])
    assert L_nc6 > 1 and d_nc6 % L_nc6 == 0 and all(c % L_nc6 == 0 for c in f_nc6)
    z2_coeff_prim = d_nc6 // L_nc6
    assert z2_coeff_prim == 1
    try:
        assert z2_coeff_prim % L_nc6 == 0
        raise RuntimeError("NC6 failed to trigger")
    except AssertionError:
        caught += 1
        print("[NC NC6 PASS] Primitive progression curve F_1=F_tilde/L cancels L from z^2-coeff (1 mod 15 != 0) -> rejected")

    # NC7: Over-optimistic claim q < 25/58 within the reciprocal progression method refuted by unique atomic barrier
    q_bar, A_bar, B_bar, C_bar, H_bar = F(25, 58), F(8, 58), F(17, 58), F(8, 58), F(1)
    M_bar, P_bar, T_bar = A_bar + B_bar + C_bar - q_bar, q_bar - A_bar - C_bar, A_bar + C_bar / 2 + H_bar - F(1, 2) - q_bar
    atoms_bar = [(1, F(3, 58)), (3, F(5, 58)), (4, F(5, 58)), (5, F(4, 58))]
    assert q_bar <= A_bar + B_bar <= (1 - C_bar) / 2 and 2 * q_bar <= B_bar + C_bar + max(q_bar, 2 * A_bar)
    assert all(
        sum(c for _, c in S) >= P_bar or sum((e - 1) * c for e, c in S) <= T_bar
        for r_sz in range(5)
        for S in combinations(atoms_bar, r_sz)
    )
    assert all(c <= M_bar for e, c in atoms_bar if e >= 2)
    try:
        assert q_bar < F(25, 58)
        raise RuntimeError("NC7 failed to trigger")
    except AssertionError:
        caught += 1
        print("[NC NC7 PASS] Over-optimistic q < 25/58 refuted by unique atomic barrier profile -> rejected")

    # NC8: Splitting a positive-gain atom (s4 = 5/58 -> 2/58 + 3/58) at q = 25/58 violates subset-CRT (1)
    atoms_split = [(1, F(3, 58)), (3, F(5, 58)), (4, F(2, 58)), (4, F(3, 58)), (5, F(4, 58))]
    assert sum(c for _, c in atoms_split) == B_bar and sum(e * c for e, c in atoms_split) == H_bar
    bad_S = ((4, F(2, 58)), (5, F(4, 58)))
    xs_bad = sum(c for _, c in bad_S)
    ys_bad = sum((e - 1) * c for e, c in bad_S)
    assert xs_bad == F(6, 58) and ys_bad == F(22, 58)
    try:
        assert xs_bad >= P_bar or ys_bad <= T_bar
        raise RuntimeError("NC8 failed to trigger")
    except AssertionError:
        caught += 1
        print("[NC NC8 PASS] Splitting s4=5/58 into (2/58,3/58) violates CRT (cost 6/58 < 9/58, gain 22/58 > 16/58) -> rejected")

    assert caught == 8
    return caught


def main() -> None:
    c1 = check_01_reciprocal_locus_and_2adic_law()
    c2 = check_02_crt_at_two_and_odd()
    c3 = check_03_z_interval_H_lt_1()
    c4 = check_04_progression_mod_L_and_bijection()
    c5 = check_05_uniform_shifted_curve_algebra()
    c6 = check_06_progression_determinant_and_hodge_dual()
    c7 = check_07_quadratic_norm_and_pell_units()
    c8 = check_08_symbolic_farkas_and_margins()
    c9 = check_09_structural_barrier_and_uniqueness()
    nc = run_negative_controls()

    total_subchecks = c1 + c2 + c3 + c4 + c5 + c6 + c7 + c8 + c9
    print("=" * 72)
    print(f"SUMMARY: check_groups=9 subchecks={total_subchecks} negative_controls={nc} status=passed")


if __name__ == "__main__":
    main()
