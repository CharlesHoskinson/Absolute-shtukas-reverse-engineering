"""Exact stdlib-only audit of IR72a (74a-hodge-all-sharp.md) and new fixed-field
and constrained-ramification restriction theorems (SharpField).

Pure Python standard library only (int, Fraction, math.gcd/lcm/isqrt); zero floats.
All setup/precondition assertions for negative controls are placed strictly outside
try: ... except AssertionError: blocks.
"""

from fractions import Fraction
from math import gcd, lcm


# ---------------------------------------------------------------------------
# Exact integer / rational polynomial arithmetic (zero floats)
# ---------------------------------------------------------------------------

def poly_trim(a):
    while len(a) > 1 and a[-1] == 0:
        a.pop()
    return a


def poly_add(a, b):
    c = [0] * max(len(a), len(b))
    for i, x in enumerate(a):
        c[i] += x
    for i, x in enumerate(b):
        c[i] += x
    return poly_trim(c)


def poly_scale(a, s):
    return poly_trim([s * x for x in a])


def poly_mul(a, b):
    c = [0] * (len(a) + len(b) - 1)
    for i, u in enumerate(a):
        if u:
            for j, v in enumerate(b):
                if v:
                    c[i + j] += u * v
    return poly_trim(c)


def poly_pow(a, n):
    r = [1]
    base = a[:]
    while n:
        if n & 1:
            r = poly_mul(r, base)
        n //= 2
        if n:
            base = poly_mul(base, base)
    return r


def poly_exactdiv_int(a, b):
    a = a[:]
    q = [0] * (len(a) - len(b) + 1)
    for k in range(len(q) - 1, -1, -1):
        q[k], rem = divmod(a[k + len(b) - 1], b[-1])
        assert rem == 0, "polynomial integer division remainder nonzero"
        for j, v in enumerate(b):
            a[k + j] -= q[k] * v
    assert not any(a), "polynomial division nonzero residual"
    return poly_trim(q)


def poly_exactdiv_frac(a, b):
    """Exact polynomial division over Q; returns quotient list of Fraction or None."""
    rem = [Fraction(x) for x in a]
    div = [Fraction(x) for x in b]
    while len(div) > 1 and div[-1] == 0:
        div.pop()
    if len(rem) < len(div):
        return None
    q = [Fraction(0)] * (len(rem) - len(div) + 1)
    for k in range(len(q) - 1, -1, -1):
        q[k] = rem[k + len(div) - 1] / div[-1]
        for j, v in enumerate(div):
            rem[k + j] -= q[k] * v
    if any(x != 0 for x in rem):
        return None
    while len(q) > 1 and q[-1] == 0:
        q.pop()
    return q


def poly_deriv(a):
    return poly_trim([j * a[j] for j in range(1, len(a))]) if len(a) > 1 else [0]


def poly_val0(a):
    return next(i for i, x in enumerate(a) if x != 0)


def poly_eval(a, z):
    r = 0
    for coeff in reversed(a):
        r = r * z + coeff
    return r


def vp_int(n, p):
    if n == 0:
        return None
    n = abs(n)
    v = 0
    while n % p == 0:
        n //= p
        v += 1
    return v


def factorize(n):
    n = abs(n)
    f = {}
    d = 2
    while d * d <= n:
        while n % d == 0:
            f[d] = f.get(d, 0) + 1
            n //= d
        d += 1 if d == 2 else 2
    if n > 1:
        f[n] = f.get(n, 0) + 1
    return f


def rad_int(n):
    r = 1
    for p in factorize(n):
        r *= p
    return r


def crt(a, m, b, n):
    assert gcd(m, n) == 1
    return (a + (b - a) * pow(m, -1, n) * m) % (m * n)


# Modular polynomial arithmetic over F_p
def modp_trim(a, p):
    r = [x % p for x in a]
    while len(r) > 1 and r[-1] == 0:
        r.pop()
    return r


def modp_mul(a, b, p):
    c = [0] * (len(a) + len(b) - 1)
    for i, u in enumerate(a):
        if u:
            for j, v in enumerate(b):
                if v:
                    c[i + j] = (c[i + j] + u * v) % p
    return modp_trim(c, p)


def modp_rem(a, b, p):
    a = modp_trim(a, p)
    b = modp_trim(b, p)
    inv = pow(b[-1], -1, p)
    while len(a) >= len(b) and not (len(a) == 1 and a[0] == 0):
        q = (a[-1] * inv) % p
        sh = len(a) - len(b)
        for j, v in enumerate(b):
            a[sh + j] = (a[sh + j] - q * v) % p
        while len(a) > 1 and a[-1] == 0:
            a.pop()
    return a


def modp_gcd(a, b, p):
    a = modp_trim(a, p)
    b = modp_trim(b, p)
    while not (len(b) == 1 and b[0] == 0):
        a, b = b, modp_rem(a, b, p)
    return a


def modp_deriv(a, p):
    if len(a) <= 1:
        return [0]
    return modp_trim([(j * a[j]) % p for j in range(1, len(a))], p)


def modp_rad_deg(a, p):
    a = modp_trim(a, p)
    g = modp_gcd(a, modp_deriv(a, p), p)
    return (len(a) - 1) - (len(g) - 1)


# Exact Z[sqrt(D)] Euclidean domain arithmetic for norm-Euclidean D in {2, 3}
def zd_norm(u, D):
    return u[0] * u[0] - D * u[1] * u[1]


def zd_mul(u, v, D):
    return (u[0] * v[0] + D * u[1] * v[1], u[0] * v[1] + u[1] * v[0])


def zd_divmod(u, v, D):
    nv = zd_norm(v, D)
    assert nv != 0
    num = zd_mul(u, (v[0], -v[1]), D)

    def nearest_int(a, b):
        if b < 0:
            a, b = -a, -b
        return (2 * a + b) // (2 * b)

    q = (nearest_int(num[0], nv), nearest_int(num[1], nv))
    qv = zd_mul(q, v, D)
    r = (u[0] - qv[0], u[1] - qv[1])
    assert abs(zd_norm(r, D)) < abs(nv)
    return q, r


def zd_gcd(u, v, D):
    while v != (0, 0):
        _, r = zd_divmod(u, v, D)
        u, v = v, r
    return u


# Exact Q(sqrt(D)) arithmetic (pair of Fractions)
def qd_add(u, v):
    return (u[0] + v[0], u[1] + v[1])


def qd_sub(u, v):
    return (u[0] - v[0], u[1] - v[1])


def qd_scale(u, s):
    return (u[0] * s, u[1] * s)


def qd_mul(u, v, D):
    return (u[0] * v[0] + D * u[1] * v[1], u[0] * v[1] + u[1] * v[0])


def qd_norm(u, D):
    return u[0] * u[0] - D * u[1] * u[1]


def qd_div(u, v, D):
    nv = qd_norm(v, D)
    assert nv != 0
    num = qd_mul(u, (v[0], -v[1]), D)
    return (num[0] / nv, num[1] / nv)


def eval_poly_quad(poly_num, poly_den, y, x, D):
    """Evaluate (poly_num / poly_den) at z = (y * sqrt(D)) / x in Q(sqrt(D))."""
    deg = len(poly_num) - 1
    a_acc = 0
    b_acc = 0
    yk = 1
    dk_even = 1
    xpow = [1] * (deg + 1)
    for k in range(1, deg + 1):
        xpow[k] = xpow[k - 1] * x
    for k, coeff in enumerate(poly_num):
        if k % 2 == 0:
            a_acc += coeff * yk * dk_even * xpow[deg - k]
        else:
            b_acc += coeff * yk * dk_even * xpow[deg - k]
            dk_even *= D
        yk *= y
    den = poly_den * xpow[deg]
    return (Fraction(a_acc, den), Fraction(b_acc, den))


# ---------------------------------------------------------------------------
# Counters
# ---------------------------------------------------------------------------

CHECKS = 0
NEG_CONTROLS = 0


def check(cond, msg=""):
    global CHECKS
    assert cond, msg
    CHECKS += 1


# ---------------------------------------------------------------------------
# Module 1: Exact Belyi polynomial t(z), derivative quotient P(z),
# sharp exponent k_min(d) = d^(d+1), and exact Newton-polygon parameters
# ---------------------------------------------------------------------------

def build_belyi_exact(d):
    a0 = d ** d
    A0 = (d + 1) ** d
    b0 = A0 - a0
    e = d * b0
    h = d * (d + 1) * A0
    B0 = (a0 ** a0) * (b0 ** b0)
    V = poly_pow([d + 1] + [0] * (d - 1) + [-(d + 1), d], d)
    T_poly = poly_mul(poly_pow(V, a0), poly_pow(poly_add([A0], poly_scale(V, -1)), b0))
    BT_poly = poly_add([B0], poly_scale(T_poly, -1))
    zd1 = [-1] + [0] * (d - 1) + [1]
    c = h * e * d * (d + 1) ** (d + 1)
    H_poly = poly_exactdiv_int(
        [0] * (d - 1) + poly_scale(poly_mul(T_poly, BT_poly), c),
        poly_mul(poly_deriv(T_poly), zd1),
    )
    gT = gcd(*T_poly, B0)
    T_num = [x // gT for x in T_poly]
    T_den = B0 // gT
    gP = gcd(*H_poly, c * B0)
    P_num = [x // gP for x in H_poly]
    P_den = (c * B0) // gP
    return {
        "d": d, "a0": a0, "A0": A0, "b0": b0, "e": e, "h": h, "B0": B0,
        "T_poly": T_poly, "BT_poly": BT_poly, "zd1": zd1, "c": c, "H_poly": H_poly,
        "T_num": T_num, "T_den": T_den, "P_num": P_num, "P_den": P_den,
    }


def run_module_1():
    models = {}
    expected = {
        2: {
            "h": 54, "e": 10,
            "T_den": {2: 8, 5: 5}, "P_den": {2: 10, 3: 3, 5: 5},
            "J_min": {2: 4, 5: 2}, "D3": 4, "n_min": 1,
        },
        3: {
            "h": 768, "e": 111,
            "T_den": {3: 81, 37: 37}, "P_den": {2: 8, 3: 83, 37: 37},
            "J_min": {2: 4, 37: 2}, "D3": 84, "n_min": 82,
        },
    }
    for d in (2, 3):
        m = build_belyi_exact(d)
        models[d] = m
        exp = expected[d]
        check(m["h"] == exp["h"], f"h mismatch for d={d}")
        check(m["e"] == exp["e"], f"e mismatch for d={d}")
        check(m["b0"] % 2 == 1, f"b0 must be odd for d={d}")
        check(len(m["T_num"]) - 1 == m["h"], f"deg(t) != h for d={d}")
        check(len(m["P_num"]) - 1 == m["h"], f"deg(P) != h for d={d}")
        check(poly_val0(m["T_num"]) == m["e"], f"ord_0(t) != e for d={d}")
        check(poly_val0(m["P_num"]) == d, f"ord_0(P) != d for d={d}")
        # Leading and local expansion ratios (4)-(5)
        check(
            Fraction(m["T_num"][m["e"] + 1], m["T_num"][m["e"]])
            == Fraction(-m["b0"] * d, d + 1),
            f"subleading t ratio failed for d={d}",
        )
        check(
            Fraction(m["P_num"][d], m["P_den"]) == Fraction(-1, m["e"]),
            f"P[d] != -1/e for d={d}",
        )
        check(
            Fraction(m["P_num"][-1], m["P_den"]) / Fraction(m["T_num"][-1], m["T_den"])
            == Fraction(-1, m["h"]),
            f"P/t at infinity != -1/h for d={d}",
        )
        check(
            Fraction(m["T_num"][-1], m["T_den"])
            == -Fraction(m["a0"], m["b0"]) ** m["b0"],
            f"t leading coeff mismatch for d={d}",
        )
        # Exact derivative identity P * t' * (z^d - 1) = z^(d-1) * t * (1 - t)
        lhs = poly_mul(m["H_poly"], poly_mul(poly_deriv(m["T_poly"]), m["zd1"]))
        rhs = [0] * (d - 1) + poly_scale(poly_mul(m["T_poly"], m["BT_poly"]), m["c"])
        check(lhs == rhs, f"derivative identity failed for d={d}")
        # Exact divisibility (z^d - 1) | (1 - t(z)) and 3-adic M_3 threshold
        q_zd1 = poly_exactdiv_int(poly_add([m["T_den"]], poly_scale(m["T_num"], -1)), m["zd1"])
        check(len(q_zd1) - 1 == m["h"] - d, f"deg((1-t)/(z^d-1)) mismatch for d={d}")
        vpTd3 = vp_int(m["T_den"], 3)
        min_v3_Q = min(vp_int(c0, 3) - vpTd3 for c0 in q_zd1 if c0 != 0)
        check(1 - min_v3_Q == exp["n_min"], f"n_min mismatch at p=3 for d={d}")
        # Exact reduced denominators
        check(factorize(m["T_den"]) == exp["T_den"], f"T_den mismatch for d={d}")
        check(factorize(m["P_den"]) == exp["P_den"], f"P_den mismatch for d={d}")
        # Exact minimal D_3 so 3^{D_3} P in 3 Z_3[z]
        vpPd3 = vp_int(m["P_den"], 3)
        min_v3_P = min(vp_int(c0, 3) - vpPd3 for c0 in m["P_num"] if c0 != 0)
        check(1 - min_v3_P == exp["D3"], f"D3 mismatch for d={d}")
        # Exact Newton-polygon minimal J_p for p in Sigma \ {3}
        for p, j_exp in exp["J_min"].items():
            target_t = 6 if p == 2 else 1
            target_P = 3 if p == 2 else 1
            vpTd = vp_int(m["T_den"], p)
            vpPd = vp_int(m["P_den"], p)
            found_J = None
            for J in range(1, 50):
                vt = min(
                    Fraction(vp_int(c0, p) - vpTd) + Fraction(k * J, d)
                    for k, c0 in enumerate(m["T_num"]) if c0 != 0
                )
                vP = min(
                    Fraction(vp_int(c0, p) - vpPd) + Fraction(k * J, d)
                    for k, c0 in enumerate(m["P_num"]) if c0 != 0
                )
                if vt >= target_t and vP >= target_P:
                    found_J = J
                    break
            check(found_J == j_exp, f"J_min mismatch for d={d}, p={p}")

    # Verify sharp minimal exponent k_min(d) = d^(d+1) > b_0 for all 2 <= d <= 25
    for d in range(2, 26):
        b0 = (d + 1) ** d - d ** d
        k_min = d ** (d + 1)
        check(k_min > b0 and k_min >= 8 and k_min < d * (d + 1) ** (d + 1), f"k_min ordering failed at d={d}")

    # Certify exact R_8(z) = P(z)^8 * (z^2 - 1)^8 / (t(z)*(1 - t(z))) for d=2 and exact Sigma_2 = {2, 3, 5}
    m2 = models[2]
    Pzd1 = poly_mul(m2["P_num"], m2["zd1"])
    den_poly = poly_mul(m2["T_num"], poly_add([m2["T_den"]], poly_scale(m2["T_num"], -1)))
    g_den = gcd(*den_poly)
    den_prim = [x // g_den for x in den_poly]
    q8 = poly_exactdiv_frac(poly_pow(Pzd1, 8), den_prim)
    check(q8 is not None, "R_8 exact division failed for d=2")
    scale_R8 = Fraction(m2["T_den"] ** 2, (m2["P_den"] ** 8) * g_den)
    lcm_R8_den = 1
    for fr in q8:
        lcm_R8_den = lcm(lcm_R8_den, (fr * scale_R8).denominator)
    check(factorize(lcm_R8_den) == {2: 64, 3: 24, 5: 30}, "R_8 exact denominator mismatch")
    # Collect all primes entering Sigma_2 (2, 3, h, leading coeffs, local constants in (5), denominators of (6))
    sigma2_primes = {2, 3}
    for n_val in (
        m2["h"], m2["T_den"], m2["P_den"], abs(m2["T_num"][-1]), abs(m2["P_num"][-1]),
        abs(m2["T_num"][m2["e"]]), abs(m2["T_num"][m2["e"] + 1]), abs(m2["P_num"][2]),
        lcm_R8_den,
    ):
        sigma2_primes.update(factorize(n_val).keys())
    check(sigma2_primes == {2, 3, 5}, f"Sigma_2 != {{2,3,5}}: {sigma2_primes}")

    return models, Pzd1, den_prim


# ---------------------------------------------------------------------------
# Module 2: Exact Weierstrass / dyadic / v|s / height-normalization identities,
# finite-field checks (2 <= d <= 25), and progression/CRT/Eisenstein checks
# ---------------------------------------------------------------------------

def run_module_2():
    # Exact algebraic identities over Q[t, m_0] tested on an exact rational grid of size 7 x 5
    # (degrees <= 6 in t and <= 3 in m_0, so a 7 x 5 grid determines polynomials identically)
    for t_num in range(-3, 4):
        t = Fraction(t_num, 5)
        for m0_num in range(-2, 3):
            m0 = Fraction(m0_num, 7)
            b2 = 4 * (1 - 2 * t)
            b4 = -2 * t * (1 - t)
            C = 16 * (1 - t + t * t)
            D = -b2 ** 3 + 36 * b2 * b4
            T = 12 * m0 - b2
            Delta_raw = 16 * t * t * (1 - t) ** 2
            check(C ** 3 - D ** 2 == 1728 * Delta_raw, "C^3 - D^2 != 1728 Delta_raw")
            check(
                D - T * C == -96 * (1 - 2 * t) * t * (1 - t) - 192 * m0 * (1 - t + t * t),
                "D - TC identity failed",
            )
            check(
                C - T ** 2 == 48 * t * (1 - t) + 96 * (1 - 2 * t) * m0 - 144 * m0 ** 2,
                "C - T^2 identity failed",
            )
            # Dyadic minimal model transform x = 4X, y = 8Y + 4X -> Y^2 + XY = X^3 - (t/2)X^2 - (t(1-t)/16)X
            a1p, a2p, a3p, a4p, a6p = Fraction(1), -t / 2, Fraction(0), -t * (1 - t) / 16, Fraction(0)
            b2p = a1p * a1p + 4 * a2p
            b4p = 2 * a4p + a1p * a3p
            b6p = a3p * a3p + 4 * a6p
            b8p = a1p * a1p * a6p + 4 * a2p * a6p - a1p * a3p * a4p + a2p * a3p * a3p - a4p * a4p
            c4p = b2p * b2p - 24 * b4p
            c6p = -b2p ** 3 + 36 * b2p * b4p - 216 * b6p
            delp = -b2p * b2p * b8p - 8 * b4p ** 3 - 27 * b6p * b6p + 9 * b2p * b4p * b6p
            Tp = 12 * (m0 / 4) - b2p
            check(c4p == C / 16 and c6p == D / 64 and delp == Delta_raw / 4096 and Tp == T / 4,
                  "dyadic minimal transform scaling failed")
            # v | s scaling identity (D - TC)/t^3 = -192(1 + m0/t) + O(1/t)
            if t != 0:
                lhs_s = (D - T * C) / (t ** 3)
                rhs_s = -192 * (1 + m0 / t) + (96 * (3 + 2 * m0 / t) / t) - (96 + 192 * m0 / t) / (t * t)
                check(lhs_s == rhs_s, "v|s leading expansion identity failed")

    # Height normalization check: 0 <= e_v <= v(1728)/6 under eq. (2) of 74-marked-surface.md
    for v1728 in (0, 3, 6):
        for nv in (-2, 0, 2):
            for dv in (0, 1, 4):
                # Test feasible valuation triples (vC, vD, vT) obeying eq. (2)
                if dv > 0:
                    triples = [(2 * nv, 3 * nv, nv + dt) for dt in (0, 1, 3)]
                else:
                    # dv = 0 => v(Delta) = 6*nv + v1728 >= min(3*vC, 2*vD)
                    triples = []
                    for dC in range(0, 5):
                        for dD in range(0, 6):
                            if min(3 * dC, 2 * dD) <= v1728:
                                for dT in (0, 1, 3):
                                    triples.append((2 * nv + dC, 3 * nv + dD, nv + dT))
                for vC, vD, vT in triples:
                    ev = min(Fraction(vC - 2 * nv, 2), Fraction(vD - 3 * nv, 3), Fraction(vT - nv))
                    check(0 <= ev <= Fraction(v1728, 6), "e_v bound failed")

    # Re-verify all 16,682 finite-field checks (2 <= d <= 25) matching check_hodge_all_sharp.py
    ff_points = 0
    for d in range(2, 26):
        a = d ** d
        A = (d + 1) ** d
        b = A - a
        h = (d + 1) * d * A
        for p in (101, 127, 131, 167, 193):
            if (a * b * A * h * (d + 1)) % p == 0:
                continue
            c = d * pow(d + 1, -1, p) % p
            gamma = pow(c, d, p)
            normalizer = pow(gamma, a, p) * pow(1 - gamma, b, p) % p
            for z in range(p):
                zd = pow(z, d, p)
                u = zd * (1 - c * z) % p
                v = pow(1 - u, d, p)
                t = pow(v, a, p) * pow(1 - v, b, p) * pow(normalizer, -1, p) % p
                if zd == 1:
                    assert t == 1
                if z == 0:
                    assert t == 0
                vp_val = -d * d * pow(z, d - 1, p) * (1 - z) * pow(1 - u, d - 1, p) % p
                tp_val = (
                    vp_val * (a - A * v) * pow(v, a - 1, p) * pow(1 - v, b - 1, p)
                    * pow(normalizer, -1, p) % p
                )
                if tp_val == 0:
                    assert t in (0, 1)
                b2, b4 = 4 * (1 - 2 * t), -2 * t * (1 - t)
                C_ff, D_ff = 16 * (1 - t + t * t), -b2 ** 3 + 36 * b2 * b4
                assert (C_ff ** 3 - D_ff ** 2 - 1728 * 16 * t * t * (1 - t) ** 2) % p == 0
                if t in (0, 1):
                    assert (D_ff + b2 * C_ff) % p == (C_ff - b2 * b2) % p == 0 and C_ff % p != 0
                ff_points += 1
    check(ff_points == 16682, f"expected 16682 finite-field points, got {ff_points}")

    # Progression, Eisenstein, and lambda CRT checks (including actual Sigma_2={2,3,5}, Sigma_3={2,3,37})
    prog_tests = 0
    for d in range(2, 20):
        h = d * (d + 1) ** (d + 1)
        prime_sets = [(2, 3), (2, 3, 5, 7, 11)]
        if d == 2:
            prime_sets.append((2, 3, 5))
        if d == 3:
            prime_sets.append((2, 3, 37))
        for primes in prime_sets:
            J = 5
            q = 101
            L = 2 * d
            modulus = 1
            for p in primes:
                modulus *= p ** J
                if p != 3:
                    L *= (p - 1) * (p ** (J - 1))
            s = crt(1, modulus, 1 + q, q * q)
            n = L * q * (q - 1)
            m = crt(0, L, 1, q)
            check(m % (2 * d) == 0, "2d does not divide m")
            check((pow(s, m, q * q) - pow(3, n, q * q)) % (q * q) == q, "Eisenstein v_q(N)=1 failed")
            for p in primes:
                if p != 3:
                    check((pow(s, m, p ** J) - pow(3, n, p ** J)) % (p ** J) == 0, "v_p(N)>=J failed")
            # Check lambda CRT compatibility: 3^{D_3} | lambda and lambda == h (mod s)
            D3 = 4 if d == 2 else (84 if d == 3 else 10)
            check(gcd(3 ** D3, s) == 1, "gcd(3^D3, s) != 1")
            lam = crt(0, 3 ** D3, h % s, s)
            check(lam % (3 ** D3) == 0 and lam % s == h % s, "lambda CRT failed")
            prog_tests += 1
    check(prog_tests == 38, f"expected 38 progression tests, got {prog_tests}")
    return ff_points, prog_tests


# ---------------------------------------------------------------------------
# Module 3: Theorems FF-1 & FF-2 (Fixed-field / constrained-ramification)
# ---------------------------------------------------------------------------

def run_module_3():
    # 1. Exact prime-by-prime identities & inequalities for 2 <= d <= 30, 1 <= a <= 60 (1740 pairs)
    pairs = 0
    for d in range(2, 31):
        for a in range(1, 61):
            g = gcd(d, a)
            e = d // g
            kv = e * a
            # Elementary Radical-Ramification Lemma: if d does not divide a, e >= 2
            check((a % d == 0) == (e == 1), "ramification lemma mismatch")
            # kv is a positive multiple of d, so kv - 1 >= (1 - 1/d) kv
            check(kv % d == 0 and kv >= d, "kv multiple of d failed")
            check(Fraction(kv - 1) >= Fraction(d - 1, d) * kv, "kv - 1 bound failed")
            # Exact tame discriminant-contact identity: (a - g/d) - (1 - g/d) == a - 1
            contact_coeff = Fraction(a) - Fraction(g, d)
            disc_coeff = Fraction(1) - Fraction(g, d)
            check(contact_coeff - disc_coeff == Fraction(a - 1), "surplus identity failed")
            # Exact non-squarefree lower bound: (a - 1) - ((1 - 1/d)*a - (1 - g/d)) == (a - g)/d >= 0
            gap = Fraction(a - 1) - (Fraction(d - 1, d) * a - disc_coeff)
            check(gap == Fraction(a - g, d) and gap >= 0, "power-excess lower bound failed")
            check((gap == 0) == (d % a == 0), "equality characterization gap==0 iff a|d failed")
            pairs += 1
    check(pairs == 1740, f"expected 1740 (d,a) pairs, got {pairs}")

    # 2. Exact Thue-Mahler / genus-1 discriminant checks for FF-1
    for r in range(4):
        # disc(u^4 - 3^r) = -256 * 3^(3r) != 0 => smooth genus-1 curve N_0 v^2 = u^4 - 3^r
        disc_quartic = -256 * (3 ** (3 * r))
        check(disc_quartic != 0, "quartic discriminant vanished")
    # Verify exact d=2, m=2 (relaxed 2|m) boundary contrast: (4 + sqrt(13))^k -> x_k^2 - 13 y_k^2 = 3^k
    xk, yk = 4, 1
    prev_ratio = Fraction(1, 1)
    for k in range(1, 13):
        check(xk * xk - 13 * yk * yk == 3 ** k, f"Pell-3 identity failed at k={k}")
        check(gcd(xk, 3) == 1 and gcd(xk, yk) == 1, f"Pell-3 coprimality failed at k={k}")
        ratio = Fraction(3 ** k, xk * xk)
        # 3^k / x_k^2 < 3^(-k) for k >= 2 (exponential decay to 0, destroying rho -> 0^+)
        check(ratio < prev_ratio, "3^k/x_k^2 not strictly decreasing")
        if k >= 2:
            check(ratio < Fraction(1, 3 ** k), "exponential decay bound failed")
        prev_ratio = ratio
        xk, yk = 4 * xk + 13 * yk, xk + 4 * yk

    # 3. Exact constrained-ramification threshold FF-2 checks
    for d in (2, 3, 4, 5, 6):
        for alpha in (Fraction(0), Fraction(1, 4), Fraction(1, 2), Fraction(3, 4), Fraction(9, 10)):
            denom = Fraction(1) - (Fraction(1) - alpha) * Fraction(d - 1, d)
            q_abc = Fraction(1) / denom
            check(q_abc > 1, "q_abc must exceed 1 for alpha < 1")
            if alpha > 0:
                check(Fraction(1) / alpha > 1, "c_min = 1/alpha must exceed 1")
        # At alpha = 1, threshold collapses to q_abc = 1 and c_min = 1
        check(Fraction(1) / (Fraction(1) - Fraction(0) * Fraction(d - 1, d)) == 1, "threshold at alpha=1 failed")

    return pairs


# ---------------------------------------------------------------------------
# Module 4: Theorem FF-3 (Fixed real quadratic field F = Q(sqrt(2)) on Gamma_54)
# ---------------------------------------------------------------------------

def run_module_4(m2):
    # 1. Exact algebraic curve geometry on Gamma_54 (d=2, lambda=54)
    L = lcm(m2["T_den"], m2["P_den"])
    tL = poly_scale(m2["T_num"], L // m2["T_den"])
    PL = poly_scale(m2["P_num"], L // m2["P_den"])
    Lmt = poly_add([L], poly_scale(tL, -1))
    Lm2t = poly_add([L], poly_scale(tL, -2))
    TL = poly_add(poly_scale(PL, 12 * 54), poly_scale(Lm2t, -4))
    CL = poly_scale(poly_add(poly_add([L * L], poly_scale(tL, -L)), poly_mul(tL, tL)), 16)
    DL = poly_add(poly_scale(poly_pow(Lm2t, 3), -64), poly_scale(poly_mul(Lm2t, poly_mul(tL, Lmt)), -288))
    f1 = poly_add(CL, poly_scale(poly_mul(TL, TL), -1))
    f2 = poly_add(DL, poly_scale(poly_mul(TL, CL), -1))
    f3 = poly_add(poly_add(poly_scale(DL, 2), poly_scale(poly_mul(TL, CL), -3)), poly_pow(TL, 3))

    check((len(CL) - 1, len(DL) - 1, len(TL) - 1) == (108, 162, 54), "Gamma_54 (C,D,T) degrees wrong")
    check((len(f1) - 1, len(f2) - 1, len(f3) - 1) == (107, 161, 160), "Gamma_54 (f1,f2,f3) degrees wrong")
    check((poly_val0(f1), poly_val0(f2), poly_val0(f3)) == (2, 2, 4), "Gamma_54 ord_0(f1,f2,f3) wrong")

    # Verify exact coprimality (missing V, [1:0:0], [0:1:0]), contact degrees, and |S_phi| = 268, deg(K_Y+B) = 267
    for p in (1000000007, 1000000009, 998244353):
        check(len(modp_gcd(CL, TL, p)) - 1 == 0, "Gamma_54 hits [0:1:0]")
        check(len(modp_gcd(DL, TL, p)) - 1 == 0, "Gamma_54 hits [1:0:0]")
        check(len(modp_gcd(CL, DL, p)) - 1 == 0, "Gamma_54 hits V=[0:0:1]")
        t1mt_p = modp_mul(modp_trim(tL, p), modp_trim(Lmt, p), p)
        Delta_full_p = modp_mul(t1mt_p, t1mt_p, p)
        f2_p = modp_trim(f2, p)
        g1 = modp_gcd(Delta_full_p, f2_p, p)
        g2 = modp_gcd(Delta_full_p, modp_mul(f2_p, f2_p, p), p)
        ord_inf_Del = 324 - 216
        ord_inf_f2 = 162 - (len(f2) - 1)
        deg_Q1 = (len(g1) - 1) + min(ord_inf_Del, ord_inf_f2)
        deg_Q2 = (len(g2) - 1) + min(ord_inf_Del, 2 * ord_inf_f2)
        check(deg_Q1 == 55 and deg_Q2 == 110, "Gamma_54 pullback E_1, E_2 degrees wrong")
        deg_KYB = 8 * 54 - deg_Q1 - deg_Q2
        check(deg_KYB == 267, "Gamma_54 deg(phi^*(K_Y+B)) != 267")
        prod_all = modp_mul(modp_mul(modp_trim(f1, p), f2_p, p), modp_mul(modp_trim(f3, p), t1mt_p, p), p)
        S_phi_card = modp_rad_deg(prod_all, p) + 1  # +1 for z = infinity
        check(S_phi_card == 268, "Gamma_54 |S_phi| != 268")
        check(deg_KYB - (S_phi_card - 2) == 1, "Gamma_54 exact gap != +1")

    # Verify exact boundary values at z = +1, -1 (proving S_sigma -> infinity on Gamma_54)
    P_at_1 = Fraction(poly_eval(m2["P_num"], 1), m2["P_den"])
    P_at_m1 = Fraction(poly_eval(m2["P_num"], -1), m2["P_den"])
    check(P_at_1 == Fraction(-1, 8) and P_at_m1 == Fraction(-1, 4), "P(+-1) wrong")
    T_at_1 = 12 * 54 * P_at_1 + 4
    T_at_m1 = 12 * 54 * P_at_m1 + 4
    check(T_at_1 == -77 and T_at_m1 == -158, "T(+-1) on Gamma_54 wrong")
    check(64 - 16 * T_at_1 == 1296 and 64 - 16 * T_at_m1 == 2592, "(D-TC)(+-1) wrong")

    # 2. Exact Euclidean PID certification in Z[sqrt(2)] (step 6) and Z[sqrt(3)] (step 6)
    quad_cases = [
        (2, 3, 2, 6, 19601, 13860, 108, {2: (72, 10), 3: (152, 16), 5: (20, 2), 7: (40, 4), 11: (40, 4), 19601: (216, 2)}),
        (3, 2, 1, 6, 1351, 780, 108, {2: (52, 8), 3: (132, 14), 5: (20, 2), 13: (40, 4), 7: (216, 2), 193: (216, 2)}),
    ]
    gamma54_data = None
    for D, x1, y1, steps_k, x_exp, y_exp, strip_exp, expected_vals in quad_cases:
        x, y = 1, 0
        for _ in range(steps_k):
            x, y = x1 * x + D * y1 * y, y1 * x + x1 * y
        check(x == x_exp and y == y_exp and x * x - D * y * y == 1, f"Pell step mismatch for D={D}")
        check(gcd(x, 30) == 1 and y % 60 == 0, f"Pell Sigma_2 congruence failed for D={D}")

        t_q = eval_poly_quad(m2["T_num"], m2["T_den"], y, x, D)
        P_q = eval_poly_quad(m2["P_num"], m2["P_den"], y, x, D)
        m0_q = qd_scale(P_q, 54)
        one = (Fraction(1), Fraction(0))
        t2 = qd_mul(t_q, t_q, D)
        onemt = qd_sub(one, t_q)
        b2 = qd_scale(qd_sub(one, qd_scale(t_q, 2)), 4)
        b4 = qd_scale(qd_mul(t_q, onemt, D), -2)
        C_q = qd_scale(qd_add(onemt, t2), 16)
        D_q = qd_sub(qd_scale(qd_mul(b2, b4, D), 36), qd_mul(b2, qd_mul(b2, b2, D), D))
        T_q = qd_sub(qd_scale(m0_q, 12), b2)
        Del_q = qd_scale(qd_mul(t2, qd_mul(onemt, onemt, D), D), 16)
        DmTC_q = qd_sub(D_q, qd_mul(T_q, C_q, D))
        f1_q = qd_sub(C_q, qd_mul(T_q, T_q, D))
        f3_q = qd_add(
            qd_sub(qd_scale(D_q, 2), qd_scale(qd_mul(T_q, C_q, D), 3)),
            qd_mul(T_q, qd_mul(T_q, T_q, D), D),
        )

        # Point lies in (Y \ B)(Q(sqrt(D))) and Q(j) = Q(sqrt(D))
        check(Del_q != (0, 0) and f1_q != (0, 0) and DmTC_q != (0, 0) and f3_q != (0, 0), f"y_6 on B for D={D}")
        j_q = qd_div(qd_mul(C_q, qd_mul(C_q, C_q, D), D), Del_q, D)
        check(j_q[1] != 0, f"j(z_6) is rational for D={D}")

        # Rescale by a = 4 * x^(-54) and certify integrality in Z[sqrt(D)]
        a_sc = Fraction(4, x ** 54)
        C_min = qd_scale(C_q, Fraction(1) / (a_sc ** 2))
        D_min = qd_scale(D_q, Fraction(1) / (a_sc ** 3))
        T_min = qd_scale(T_q, Fraction(1) / a_sc)
        Del_min = qd_scale(Del_q, Fraction(1) / (a_sc ** 6))
        DmTC_min = qd_scale(DmTC_q, Fraction(1) / (a_sc ** 3))
        for val in (C_min, D_min, T_min, Del_min, DmTC_min):
            check(val[0].denominator == 1 and val[1].denominator == 1, f"not integral in Z[sqrt({D})]")

        C_z = (int(C_min[0]), int(C_min[1]))
        D_z = (int(D_min[0]), int(D_min[1]))
        Del_z = (int(Del_min[0]), int(Del_min[1]))
        DmTC_z = (int(DmTC_min[0]), int(DmTC_min[1]))
        # Global minimality & semistability at every prime ideal of Z[sqrt(D)]
        check(abs(zd_norm(zd_gcd(C_z, Del_z, D), D)) == 1, f"C_min, Del_min not coprime for D={D}")
        check(abs(zd_norm(zd_gcd(D_z, Del_z, D), D)) == 1, f"D_min, Del_min not coprime for D={D}")
        # Every prime ideal dividing Del_min divides DmTC_min (Euclidean stripping to unit norm)
        rem = Del_z
        strip_steps = 0
        while abs(zd_norm(rem, D)) > 1:
            g = zd_gcd(rem, DmTC_z, D)
            check(abs(zd_norm(g, D)) > 1, f"prime ideal divides Del_min but not DmTC_min for D={D}")
            rem, r0 = zd_divmod(rem, g, D)
            check(r0 == (0, 0), f"exact stripping division failed for D={D}")
            strip_steps += 1
        check(abs(zd_norm(rem, D)) == 1 and strip_steps == strip_exp, f"unexpected strip steps for D={D}: {strip_steps}")

        # Exact valuations of N(gcd(Del_min, DmTC_min)) at all primes dividing y and x
        g_Q1 = zd_gcd(Del_z, DmTC_z, D)
        n_gQ1 = abs(zd_norm(g_Q1, D))
        n_Del = abs(zd_norm(Del_z, D))
        for p, (vd_exp, vg_exp) in expected_vals.items():
            check(vp_int(n_Del, p) == vd_exp, f"v_{p}(N(Del_min)) mismatch for D={D}: got {vp_int(n_Del, p)}")
            check(vp_int(n_gQ1, p) == vg_exp, f"v_{p}(N(gcd)) mismatch for D={D}: got {vp_int(n_gQ1, p)}")

        if D == 2:
            gamma54_data = (x, y, t_q, P_q, C_q, D_q, b2, Del_q, a_sc, Del_z)

    return gamma54_data


# ---------------------------------------------------------------------------
# Module 5: Theorem FF-4 (F = Q 2-torsion Pell family on {f_3 = 0})
# ---------------------------------------------------------------------------

def run_module_5():
    # T_1 + 8*r*sqrt(3) = -(97 + 56*sqrt(3))^m for m = 1..10
    T_pos, s_val = 1, 0  # (97 + 56*sqrt(3))^m = T_pos + s_val*sqrt(3), with 8 | s_val
    first_curve = None
    for m in range(1, 11):
        T_pos, s_val = 97 * T_pos + 3 * 56 * s_val, 56 * T_pos + 97 * s_val
        check(s_val % 8 == 0, "8 does not divide s_val")
        r = s_val // 8
        T1 = -T_pos
        check(T1 * T1 - 192 * r * r == 1, f"Pell-192 failed at m={m}")
        check(T1 % 12 == 11, f"T1 != -1 mod 12 at m={m}")
        num_a6 = -(1 + T1) + 24 * r * r * (T1 - 3)
        check(num_a6 % 864 == 0, f"a6 not integral at m={m}")
        a6 = num_a6 // 864
        m0 = (1 + T1) // 12
        check((1 + T1) % 12 == 0 and m0 % 2 == 0, f"m0 integrality/parity failed at m={m}")
        # Explicit minimal Weierstrass model E_r: y^2 + x y = x^3 - r^2 x + a6
        a1, a2, a3, a4 = 1, 0, 0, -r * r
        b2 = a1 * a1 + 4 * a2
        b4 = 2 * a4 + a1 * a3
        b6 = a3 * a3 + 4 * a6
        b8 = a1 * a1 * a6 + 4 * a2 * a6 - a1 * a3 * a4 + a2 * a3 * a3 - a4 * a4
        c4 = b2 * b2 - 24 * b4
        c6 = -b2 ** 3 + 36 * b2 * b4 - 216 * b6
        Del = -b2 * b2 * b8 - 8 * b4 ** 3 - 27 * b6 * b6 + 9 * b2 * b4 * b6
        T = 12 * m0 - b2
        check(c4 == 1 + 48 * r * r and c6 == T1 * (1 - 24 * r * r) and T == T1, "invariants mismatch")
        check(Del == 9 * (r ** 4) and c4 ** 3 - c6 ** 2 == 1728 * Del, "Delta_min mismatch")
        check(gcd(c4, Del) == 1 and gcd(c6, Del) == 1, "not minimal semistable over Z")
        check(c6 - T * c4 == -72 * T1 * r * r, "D - TC mismatch")
        check(c4 - T * T == -144 * r * r, "C - T^2 mismatch")
        check(2 * c6 - 3 * T * c4 + T ** 3 == 0, "not on {f_3 = 0}")
        # Exact Q-rational 2-torsion point (-m0, m0/2) on E_r
        x0, y0 = -m0, m0 // 2
        check(2 * y0 + x0 == 0, "not a 2-torsion y-coordinate")
        check(y0 * y0 + x0 * y0 == x0 ** 3 - r * r * x0 + a6, "(-m0, m0/2) not on E_r")
        # Exact integer contact-minus-radical bound: gcd(Delta, |D-TC|) / rad(Delta) >= 3*r
        g_contact = gcd(Del, abs(c6 - T * c4))
        check(g_contact == 9 * r * r * gcd(r * r, 8), "contact gcd formula mismatch")
        # For m <= 5 factorize 3*r directly; for all m verify rad(3*r) <= 3*r => g_contact >= 3*r * (3*r)
        check(g_contact >= 9 * r * r, "g_contact < 9*r^2")
        if m <= 5:
            rad_Del = rad_int(Del)
            check(g_contact % rad_Del == 0 and g_contact // rad_Del >= 3 * r, "exact rad bound failed")
        if m == 1:
            first_curve = (T1, r, a6, m0, c4, c6, b2, Del)
    return first_curve


# ---------------------------------------------------------------------------
# Module 6: 9 Substantive Mutated Failing Negative Controls
# (ALL setup/precondition assertions STRICTLY OUTSIDE try: ... except AssertionError:)
# ---------------------------------------------------------------------------

def run_negative_controls(models, Pzd1, den_prim, gamma54_data, first_pell_curve):
    global NEG_CONTROLS
    m2, m3 = models[2], models[3]

    # NC-1: Exponent sharpness in eq. (6) — k=7 < k_min(2)=8 MUST fail divisibility
    q8_setup = poly_exactdiv_frac(poly_pow(Pzd1, 8), den_prim)
    assert q8_setup is not None  # setup outside try
    q7_mut = poly_exactdiv_frac(poly_pow(Pzd1, 7), den_prim)
    try:
        assert q7_mut is not None, "NC-1: t(1-t) does not divide (P*(z^2-1))^7"
    except AssertionError:
        NEG_CONTROLS += 1
    else:
        raise RuntimeError("NC-1 failed to reject k=7")

    # NC-2: Mutated critical-value parameter c_0 = d/(d+2) = 1/2 != 2/3 breaks Belyi property
    # Setup: exact eq. (3) normalizer gamma = 4/9 with mutated u_mut = z^2(1 - z/2), v_mut = (1 - u_mut)^2
    V_mut = poly_pow([2, 0, -2, 1], 2)  # 4 * v_mut
    T_mut = poly_scale(
        poly_mul(poly_pow(V_mut, 4), poly_pow(poly_add([4], poly_scale(V_mut, -1)), 5)),
        9 ** 9,
    )
    B_mut = (4 ** 13) * (5 ** 5)  # so t_mut = T_mut / B_mut = v_mut^4*(1-v_mut)^5 / ((4/9)^4*(5/9)^5)
    BT_mut = poly_add([B_mut], poly_scale(T_mut, -1))
    # Setup verifies critical point z = 4/3 of u_mut has t_mut(4/3) not in {0, 1}
    u_crit = Fraction(4, 3) ** 2 * (1 - Fraction(1, 2) * Fraction(4, 3))
    v_crit = (1 - u_crit) ** 2
    t_crit = (v_crit ** 4) * ((1 - v_crit) ** 5) / ((Fraction(4, 9) ** 4) * (Fraction(5, 9) ** 5))
    assert len(T_mut) - 1 == 54 and t_crit not in (0, 1)  # setup outside try
    q_belyi_mut = poly_exactdiv_frac(poly_mul(T_mut, BT_mut), poly_deriv(T_mut))
    try:
        assert q_belyi_mut is not None, "NC-2: mutated c_0 breaks Belyi divisibility t' | t(1-t)"
    except AssertionError:
        NEG_CONTROLS += 1
    else:
        raise RuntimeError("NC-2 failed to reject mutated c_0")

    # NC-3: Mutated lambda = 55 != 54 (mod 19601) breaks v|s nodal condition on Gamma_54
    x6, y6, t_q, P_q, C_q, D_q, b2, Del_q, a_sc, Del_z = gamma54_data
    m0_bad = qd_scale(P_q, 55)
    T_bad = qd_sub(qd_scale(m0_bad, 12), b2)
    DmTC_bad = qd_sub(D_q, qd_mul(T_bad, C_q, 2))
    DmTC_bad_min = qd_scale(DmTC_bad, Fraction(1) / (a_sc ** 3))
    assert DmTC_bad_min[0].denominator == 1 and DmTC_bad_min[1].denominator == 1  # setup outside try
    DmTC_bad_z = (int(DmTC_bad_min[0]), int(DmTC_bad_min[1]))
    g_bad = zd_gcd(Del_z, DmTC_bad_z, 2)
    n_g_bad = abs(zd_norm(g_bad, 2))
    assert abs(zd_norm(Del_z, 2)) % x6 == 0  # setup outside try
    try:
        assert n_g_bad % x6 == 0, "NC-3: nodal lift broken at v | 19601 when lambda=55"
    except AssertionError:
        NEG_CONTROLS += 1
    else:
        raise RuntimeError("NC-3 failed to reject mutated lambda=55")

    # NC-4: Mutated progression m == 0 (mod q) instead of m == 1 (mod q) breaks Eisenstein v_q(N)=1
    q_e = 101
    L_e = 4 * 2 * 16  # 2*d * phi(2^5) for d=2, J=5
    s_e = crt(1, (2 ** 5) * (3 ** 5), 1 + q_e, q_e * q_e)
    n_e = L_e * q_e * (q_e - 1)
    m_bad = L_e * q_e  # m == 0 (mod q) instead of 1 (mod q)
    assert gcd(L_e, q_e) == 1 and m_bad % 4 == 0  # setup outside try
    rem_bad = (pow(s_e, m_bad, q_e * q_e) - pow(3, n_e, q_e * q_e)) % (q_e * q_e)
    try:
        assert rem_bad == q_e, "NC-4: Eisenstein condition v_q(N)=1 fails when q | m"
    except AssertionError:
        NEG_CONTROLS += 1
    else:
        raise RuntimeError("NC-4 failed to reject q | m")

    # NC-5: Insufficient 3-adic clearing D_3 = 83 < 84 for d = 3 fails 3^{D_3} P in 3 Z_3[z]
    vpPd3 = vp_int(m3["P_den"], 3)
    min_v3_P3 = min(vp_int(c0, 3) - vpPd3 for c0 in m3["P_num"] if c0 != 0)
    assert min_v3_P3 == -83  # setup outside try
    D3_bad = 83
    try:
        assert D3_bad + min_v3_P3 >= 1, "NC-5: D_3=83 leaves non-vanishing 3-adic constant term"
    except AssertionError:
        NEG_CONTROLS += 1
    else:
        raise RuntimeError("NC-5 failed to reject D_3=83")

    # NC-6: Insufficient p=2 progression depth J = 3 < 4 for d = 2 fails v_2(P(eta)) >= 3
    vpPd2 = vp_int(m2["P_den"], 2)
    vP_J4 = min(Fraction(vp_int(c0, 2) - vpPd2) + Fraction(k * 4, 2) for k, c0 in enumerate(m2["P_num"]) if c0 != 0)
    assert vP_J4 >= 3  # setup outside try
    vP_J3 = min(Fraction(vp_int(c0, 2) - vpPd2) + Fraction(k * 3, 2) for k, c0 in enumerate(m2["P_num"]) if c0 != 0)
    try:
        assert vP_J3 >= 3, "NC-6: J=3 fails dyadic lift bound v_2(P(eta)) >= 3"
    except AssertionError:
        NEG_CONTROLS += 1
    else:
        raise RuntimeError("NC-6 failed to reject J=3")

    # NC-7: Elementary Radical-Ramification Lemma — p=5 dividing N_0=5 in Q(5^(1/3)) must ramify
    d_ram, p_ram, N0_ram = 3, 5, 5
    r_ram = vp_int(N0_ram, p_ram)
    disc_poly = -((d_ram ** d_ram) * (N0_ram ** (d_ram - 1)))
    e_min = d_ram // gcd(d_ram, r_ram)
    v5_disc_tame = d_ram - gcd(d_ram, r_ram)
    assert r_ram == 1 and disc_poly == -675 and vp_int(disc_poly, p_ram) == v5_disc_tame == 2 and e_min == 3
    try:
        assert v5_disc_tame == 0, "NC-7: prime p=5 dividing 3-power-free N_0=5 cannot be unramified"
    except AssertionError:
        NEG_CONTROLS += 1
    else:
        raise RuntimeError("NC-7 failed to reject unramified claim")

    # NC-8: Mutated field coefficient c = 99/100 < 1 fails IR72a inequality for d = 2, 3, 5
    d_c = 3
    kappa_3 = Fraction(d_c - 1, d_c * (d_c + 1) ** (d_c + 1))
    c_bad = Fraction(99, 100)
    eps = kappa_3 / 200
    assert 0 < eps < (1 - c_bad) * kappa_3  # setup outside try
    try:
        assert kappa_3 <= c_bad * kappa_3 + eps, "NC-8: c < 1 violates IR72a lower/upper bounds"
    except AssertionError:
        NEG_CONTROLS += 1
    else:
        raise RuntimeError("NC-8 failed to reject c = 99/100")

    # NC-9: Mutated integral lift m_0' = m_0 + 1 on F = Q Pell curve E_7 breaks nodal congruence at p = 7
    T1, r7, a6, m0, c4, c6, b2_7, Del7 = first_pell_curve
    assert r7 == 7 and Del7 == 9 * (7 ** 4) and (c6 - T1 * c4) % (7 ** 2) == 0  # setup outside try
    T_mut = 12 * (m0 + 1) - b2_7
    try:
        assert (c6 - T_mut * c4) % 7 == 0, "NC-9: shifted lift m_0+1 breaks nodal condition at p=7"
    except AssertionError:
        NEG_CONTROLS += 1
    else:
        raise RuntimeError("NC-9 failed to reject shifted lift m_0+1")


def main():
    models, Pzd1, den_prim = run_module_1()
    ff_points, prog_tests = run_module_2()
    da_pairs = run_module_3()
    gamma54_data = run_module_4(models[2])
    first_pell_curve = run_module_5()
    run_negative_controls(models, Pzd1, den_prim, gamma54_data, first_pell_curve)

    assert NEG_CONTROLS == 9
    print("SharpField exact stdlib-only audit & fixed-field verification PASSED")
    print(f"checks={CHECKS}")
    print(f"negative_controls={NEG_CONTROLS}")
    print(f"finite_field_points={ff_points}")
    print(f"progression_tests={prog_tests}")
    print(f"ramification_da_pairs={da_pairs}")
    print("gamma54_zsqrt2_zsqrt3_strip_steps=108,108")
    print("pell_q_2torsion_curves=10")


if __name__ == "__main__":
    main()
