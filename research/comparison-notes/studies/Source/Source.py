#!/usr/bin/env python3
"""Exact stdlib-only, zero-float algebraic checker for Source.

Replays exact rational/modular invariants across AP171, AP176, AP177, AKS38,
RA191, RA192, IR35, IR36, IR39, IR40, IR41, and Rounds 074-076, together with
three failing negative controls.
"""

from fractions import Fraction
import math


def inv_mod(a: int, mod: int) -> int:
    return pow(a % mod, -1, mod)


def v_p(n: int, p: int) -> int:
    if n == 0:
        raise ValueError("v_p(0) is undefined")
    n = abs(n)
    k = 0
    while n % p == 0:
        n //= p
        k += 1
    return k


def ceil_div(a: int, b: int) -> int:
    assert b > 0
    return -((-a) // b)


def check_ap171_units() -> dict[str, int]:
    """Exact 5-adic fixed-point calculation of AT-1 half-nome units mod 5^12."""
    mod = 5 ** 12
    x_star = (215 * inv_mod(96, mod)) % mod
    x_0 = pow(x_star, 5, mod)
    x_1 = (1 - pow(1 - x_star, 5, mod)) % mod
    xs = {"*": x_star, "0": x_0, "1": x_1}
    expected_depths = {"*": 1, "0": 5, "1": 2}
    expected_mod125 = {"*": 48, "0": 48, "1": 73}

    def f_series(t: int) -> int:
        num = 1
        den = 1
        # Since 5 | t, t^j = 0 mod 5^12 for j >= 12.
        for j in range(1, 13):
            num = (num * (1 + pow(t, 2 * j, mod))) % mod
            den = (den * (1 + pow(t, 2 * j - 1, mod))) % mod
        return (num * inv_mod(den, mod)) % mod

    inv16 = inv_mod(16, mod)
    units_mod125 = {}
    for ch, xval in xs.items():
        t = (xval * inv16) % mod
        for _ in range(15):
            ft = f_series(t)
            t_next = (xval * inv_mod(pow(ft, 8, mod), mod) * inv16) % mod
            if t_next == t:
                break
            t = t_next
        d = v_p(t, 5)
        assert d == expected_depths[ch], f"depth mismatch on {ch}: {d}"
        u = (t // (5 ** d)) % (5 ** (12 - d))
        u125 = u % 125
        assert u125 == expected_mod125[ch], f"u mod 125 mismatch on {ch}: {u125}"
        assert u125 % 25 == 23
        assert pow(u125, 4, 25) == 16  # primitive mod 25
        units_mod125[ch] = u125
    return units_mod125


def check_ap176_bockstein() -> None:
    """AP176 first-bottom Bockstein Hodge two-form coefficient at p=5, l=1."""
    k = 4
    ell = 1
    c = 4 * k * ((2 * ell) ** (k - 1))
    assert c == 128
    u_mod5 = 3
    coeff = (-c * u_mod5) % 5
    assert coeff == 1  # -384 == 1 mod 5 != 0


def aks38_h_exc(n: int, v: int, p: int = 5) -> int:
    m = p ** n
    return min(v, max(n, ceil_div(2 * n * m - v, m)))


def ra191_cond_exp(n: int, v: int, p: int = 5) -> int:
    m = p ** n
    return ceil_div(v * (m - 1), m)


def check_aks38_and_ra191() -> None:
    depths = (1, 5, 2)
    aks_m5 = tuple(aks38_h_exc(1, v) for v in depths)
    aks_m25 = tuple(aks38_h_exc(2, v) for v in depths)
    assert aks_m5 == (1, 1, 2), f"AKS38 M=5 got {aks_m5}"
    assert aks_m25 == (1, 4, 2), f"AKS38 M=25 got {aks_m25}"

    ra_m5 = tuple(ra191_cond_exp(1, v) for v in depths)
    ra_m25 = tuple(ra191_cond_exp(2, v) for v in depths)
    assert ra_m5 == (1, 4, 2), f"RA191 M=5 got {ra_m5}"
    assert ra_m25 == (1, 5, 2), f"RA191 M=25 got {ra_m25}"

    for n in (1, 2):
        for v in depths:
            assert 0 < aks38_h_exc(n, v) <= ra191_cond_exp(n, v)


def check_ra192_norm_cancellation(p: int, c: int, a_shift: int = 0) -> None:
    """Verify RA192 s.2 exact exponent cancellations in the log mult. group."""
    assert math.gcd(c, 6 * p) == 1
    a_exp = (c * c - 1) // 12 + a_shift
    b_exp = (c - c * c) // 2
    assert (c * c - 1) % 12 == 0 and (c - c * c) % 2 == 0

    h_sum = 0
    l_sum = 0
    for j in range(p):
        h_j = (c * j) // p
        j_prime = c * j - p * h_j
        h_sum += h_j
        l_sum += p * h_j * (h_j - 1) // 2 + j_prime * h_j

    h_closed = (c - 1) * (p - 1) // 2
    l_closed = (
        (c * c - 1) * (p - 1) * (2 * p - 1) // 12 - p * (c - 1) * (p - 1) // 4
    )
    assert h_sum == h_closed
    assert l_sum == l_closed

    q_rem = (p * p - 1) * a_exp + b_exp * p * (p - 1) // 2 + l_sum
    z_rem = (p - 1) * b_exp + c * h_sum
    sign_rem = (p - 1) * b_exp + h_sum

    assert q_rem == 0, f"q-exponent mismatch: {q_rem}"
    assert z_rem == 0, f"z-exponent mismatch: {z_rem}"
    assert sign_rem % 2 == 0, f"sign parity mismatch: {sign_rem}"


def check_ra192_lisse_coboundary() -> None:
    """Verify RA192 s.3 integral coboundary & H^0(G_m, V/5) = 0 at p=5, k=4."""
    for s in range(25):
        assert (16 * (s ** 5 - s)) % 5 == 0
    for chi in range(1, 25):
        if chi % 5 != 0:
            assert (8 * (pow(chi, 4) - 1)) % 5 == 0
    for j in range(1, 5):
        assert (2 * j) % 5 != 0


def check_ir35_and_ir39_cutoffs() -> None:
    """Exact Fraction verification of IR35 (11)-(12) and IR39 weight cutoffs."""
    # IR35 (12): (n, v, j, D_P, m_bare)
    cases = [
        (1, 1, 1, Fraction(1, 4), 2),
        (2, 7, 1, Fraction(1, 5), 5),
        (3, 31, 2, Fraction(9, 50), 11),
    ]
    for n, v, j, d_p, m_bare in cases:
        m = 5 ** n
        q = Fraction(v, m)
        # Upper bound rho <= 1/20 + q - 1/m (exact: delta <= 1/20 + 1/m => rho <= 1/20 + q)
        rho_max = Fraction(1, 20) + q
        a_max = (n - 1) + rho_max + Fraction(j, 4) + d_p
        assert a_max < n, f"IR35 visibility failed at n={n}: {a_max}"

    # Specific IR35 (12) separation inequalities from lines 215-225
    assert Fraction(1, 5) + Fraction(1, 4) > Fraction(1, 4)  # n=1: 0.45 > 0.25
    assert 4 * Fraction(7, 25) + Fraction(1, 4) > Fraction(5, 4)  # n=2: 1.37 > 1.25
    q3 = Fraction(31, 125)
    assert 10 * q3 + Fraction(1, 10) > Fraction(5, 2)  # n=3: 2.58 > 2.5
    assert 5 * q3 + Fraction(5, 4) + Fraction(1, 20) > Fraction(5, 2)  # 2.54 > 2.5

    # n >= 4 check (n = 4..8): A - (n-1) <= 0.99 and (m-1)/5 >= n - 1/2
    for n in range(4, 9):
        a = n // 2
        m = 5 ** a
        big_m = 5 ** n
        d_p = Fraction(2 * m * a, big_m)
        assert Fraction(1, 20) + Fraction(7, 25) + Fraction(1, 2) + d_p <= Fraction(99, 100)
        assert Fraction(m - 1, 5) >= Fraction(2 * n - 1, 2)

    # IR39 CP-IR39 boundary check at p=5, i=2 and i=5
    for p, i, exp_a, exp_c, exp_h1 in [
        (5, 2, Fraction(2, 5), Fraction(5, 2), Fraction(11, 10)),
        (5, 5, Fraction(1, 1), Fraction(25, 4), Fraction(17, 4)),
    ]:
        assert Fraction(i, p) == exp_a
        assert Fraction(i * p, p - 1) == exp_c
        assert Fraction(i - 1) + Fraction(i, p * (p - 1)) == exp_h1


def is_ir40_strict_nonzero(p: int, i: int, v: int, c: int) -> bool:
    """Exact classification of Theorem IR40.1 for 2 <= i <= p and v >= i."""
    assert p >= 5 and 2 <= i <= p and v >= i and c % p != 0
    prim = pow(c, p - 1, p * p) != 1
    if 2 <= i == v <= p - 2:
        return True
    if i == v == p - 1:
        return prim
    if i == p - 1 and v == p:
        return True
    if i == v == p:
        return prim
    return False


def check_ir40_ir41_and_intersection() -> None:
    """Exact checks for IR40 table, IR41 homogeneous mark, and 076/Intersection."""
    u_at1 = 23
    # Verify all 7 AT-1 rows listed in IR40 lines 59-63
    at1_rows = [
        (1, 2, 1),
        (1, 3, 2),
        (1, 4, 3),
        (2, 1, 1),
        (2, 2, 3),
        (5, 1, 3),
        (5, 1, 4),
    ]
    for d, ell, j in at1_rows:
        i = j + 1
        v = d * ell
        c = pow(u_at1, ell, 25)
        assert is_ir40_strict_nonzero(5, i, v, c), f"IR40 failed on {(d, ell, j)}"
        # Also verify weight-4 coefficient binom(4,j)*(2*ell)^(4-j)*4^j is a 5-unit
        w_coeff = math.comb(4, j) * ((2 * ell) ** (4 - j)) * (4 ** j)
        assert w_coeff % 5 != 0

    # IR40 line 65: d=1, ell=5, j=4 has nonprimitive c = u^5 (u^20 == 1 mod 25)
    assert not is_ir40_strict_nonzero(5, 5, 5, pow(u_at1, 5, 25))

    # IR41 & AP19 exact eigenvalues and homogeneous mark table
    b4 = Fraction(-4, 189)
    r4 = Fraction(-31, 32)
    denom_alpha = b4 * (1 - r4)
    denom_beta = b4 * (1 + 2 * r4)
    alpha = Fraction(denom_alpha.denominator, denom_alpha.numerator)
    beta = Fraction(denom_beta.denominator, denom_beta.numerator)
    assert type(alpha) is Fraction and type(beta) is Fraction
    assert alpha == Fraction(-24, 1)
    assert beta == Fraction(252, 5)
    assert 96 + 119 - 215 == 0  # homogeneous mark lies in sum-zero plane

    # Smoothing factor C^2 - C^{-4} mod 5 for C = 13
    c_smooth = 13
    s_mod5 = (c_smooth * c_smooth - inv_mod(pow(c_smooth, 4, 5), 5)) % 5
    assert s_mod5 == 3

    # IR41 table factors and CP-IR41 signed mod-5 values (n_+ = 96, n_- = 119)
    diff = 96 - 119  # -23
    expected_ir41 = {1: (128, 64, 3), 3: (512, 256, 2), 4: (256, 128, 1)}
    for j, (cj_exp, half_exp, mod5_exp) in expected_ir41.items():
        cj = math.comb(4, j) * (2 ** (4 - j)) * (4 ** j)
        assert cj == cj_exp
        assert cj // 2 == half_exp
        # Sign convention in CP-IR41: n_+ = 96, n_- = 119 -> half*(96-119) = -23*half mod 5
        # Wait: check exact sign: 64*(-23) = -1472 == 3 mod 5! 256*(-23) == 2 mod 5! 128*(-23) == 1 mod 5!
        assert (half_exp * diff) % 5 == mod5_exp

    # rounds/076/Intersection.md line 10: 1 + 5^5 has exact order 25 mod 5^7
    mod7 = 5 ** 7
    elem = 1 + 5 ** 5
    assert pow(elem, 5, mod7) != 1
    assert pow(elem, 25, mod7) == 1


def check_negative_controls() -> None:
    """Explicit failing negative controls that must be rejected."""
    # NC1: Perturbing RA192 exponent A by +1 breaks norm cancellation
    nc1_rejected = False
    try:
        check_ra192_norm_cancellation(5, 13, a_shift=1)
    except AssertionError:
        nc1_rejected = True
    assert nc1_rejected, "NC1 failed: perturbed RA192 exponent was not rejected"

    # NC2: Non-primitive unit c = 26 == 1 mod 25 fails IR40 weight i = v = p = 5
    assert not is_ir40_strict_nonzero(5, 5, 5, 26), "NC2 failed: non-primitive unit accepted"

    # NC3: Naive scalar-vanishing detector falsely predicts proper-source lift for 5*f_alpha at M=25
    cleared_scalar_mod5 = (5 * 64 * (96 - 119)) % 5
    assert cleared_scalar_mod5 == 0  # cleared scalar vanishes mod 5
    # Yet IR35 (3) contact-7 row at M=25 (n=2, v=7, j=1, s=1) strictly obstructs 5*f_alpha:
    n, v, j, s = 2, 7, 1, 1
    m = 5 ** n
    a_max = s + Fraction(1, 20) + Fraction(v, m) + Fraction(j, 4) + Fraction(1, 5)
    proper_source_obstructed = (a_max < n) and (
        4 * Fraction(v, m) + Fraction(1, 4) > Fraction(n - 1) + Fraction(1, 4)
    )
    assert proper_source_obstructed, "NC3 failed: proper-source obstruction missing"

    def naive_scalar_implies_lift(scalar_mod5: int, obstructed_on_proper_source: bool) -> None:
        if scalar_mod5 == 0 and obstructed_on_proper_source:
            raise AssertionError("Rejected: vanishing mod-5 scalar does NOT imply proper-source lift")

    nc3_rejected = False
    try:
        naive_scalar_implies_lift(cleared_scalar_mod5, proper_source_obstructed)
    except AssertionError:
        nc3_rejected = True
    assert nc3_rejected, "NC3 failed: naive scalar implication was not rejected"


def main() -> None:
    units = check_ap171_units()
    check_ap176_bockstein()
    check_aks38_and_ra191()
    for p in (5, 7, 11, 13):
        for c in range(1, 30):
            if math.gcd(c, 6 * p) == 1:
                check_ra192_norm_cancellation(p, c)
    check_ra192_lisse_coboundary()
    check_ir35_and_ir39_cutoffs()
    check_ir40_ir41_and_intersection()
    check_negative_controls()
    print(f"Source exact checks: PASSED (AT-1 units mod 125 = {units}, 3/3 negative controls rejected)")


if __name__ == "__main__":
    main()
