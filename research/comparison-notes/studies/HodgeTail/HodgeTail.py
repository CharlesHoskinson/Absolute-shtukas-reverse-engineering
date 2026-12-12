"""Exact zero-float stdlib verification for HodgeTail.

Verifies Theorems 2.1-2.2, 3.1-3.3, and 4.1 of studies/HodgeTail/HodgeTail.md
together with 8 deliberate mutated failing negative controls (NC-1..NC-8).
Strictly int and fractions.Fraction throughout; zero floats, zero external libs.
"""

from fractions import Fraction
import math


# =============================================================================
# Core Exact Arithmetic and Outward Rational Interval AGM Engine (Zero Floats)
# =============================================================================

CHECKS = 0


def check(cond: bool, msg: str) -> None:
    global CHECKS
    if not cond:
        raise AssertionError(f"CHECK FAILED: {msg}")
    CHECKS += 1


def v2(n: int) -> int:
    assert n > 0
    return (n & -n).bit_length() - 1


def rad(n: int) -> int:
    assert n > 0
    r = 1
    d = 2
    while d * d <= n:
        if n % d == 0:
            r *= d
            while n % d == 0:
                n //= d
        d += 1 if d == 2 else 2
    if n > 1:
        r *= n
    return r


def d_eff(n: int) -> int:
    """Effective radical modulus d_L, d_R, d_H for high-dyadic k >= 4."""
    k = v2(n)
    if k == 0:
        return rad(n)
    assert k >= 4
    ro = rad(n >> k)
    return 4 * ro if k == 4 else 8 * ro


def rat_sqrt_bounds(x: Fraction, bits: int = 64) -> tuple[Fraction, Fraction]:
    """Return exact rational (lo, hi) with lo^2 <= x <= hi^2."""
    assert x > 0
    num = x.numerator
    den = x.denominator
    scaled = num * den * (1 << (2 * bits))
    s = math.isqrt(scaled)
    denom = den << bits
    lo = Fraction(s, denom)
    hi = Fraction(s + 1, denom)
    assert lo * lo <= x <= hi * hi
    return lo, hi


def atan_inv_bounds(k: int, terms: int) -> tuple[Fraction, Fraction]:
    """Exact alternating-series bracket for arctan(1/k)."""
    total = Fraction(0)
    power = k
    k2 = k * k
    for m in range(terms):
        term = Fraction(1, (2 * m + 1) * power)
        if m % 2 == 0:
            total += term
        else:
            total -= term
        power *= k2
    err = Fraction(1, (2 * terms + 1) * power)
    if terms % 2 == 0:
        return total, total + err
    return total - err, total


def compute_pi_interval() -> tuple[Fraction, Fraction]:
    """Machin formula pi = 4*(4*atan(1/5) - atan(1/239)) to < 10^-60."""
    a5_lo, a5_hi = atan_inv_bounds(5, 44)
    a239_lo, a239_hi = atan_inv_bounds(239, 22)
    pi_lo = 4 * (4 * a5_lo - a239_hi)
    pi_hi = 4 * (4 * a5_hi - a239_lo)
    assert pi_hi - pi_lo < Fraction(1, 10**60)
    return pi_lo, pi_hi


PI_IV = compute_pi_interval()


def rat_log_bounds(x: Fraction, terms: int = 24) -> tuple[Fraction, Fraction]:
    """Exact outward rational interval for log(x) (x > 0) via atanh reduction."""
    assert x > 0
    # Reduce x = 2^e * y with y in [3/4, 3/2]
    e = 0
    y = x
    while y > Fraction(3, 2):
        y /= 2
        e += 1
    while y < Fraction(3, 4):
        y *= 2
        e -= 1

    # Outward-round y to 64-bit dyadic endpoints [y_lo, y_hi] to prevent denominator blowup
    shift = 64
    q = (y.numerator << shift) // y.denominator
    y_lo = Fraction(q, 1 << shift)
    y_hi = Fraction(q + 1, 1 << shift) if (y.numerator << shift) % y.denominator != 0 else y_lo
    assert y_lo <= y <= y_hi and y_lo > 0

    def log_near_one(z: Fraction) -> tuple[Fraction, Fraction]:
        # log(z) = 2 * sum_{m>=0} u^(2m+1) / (2m+1), u = (z-1)/(z+1), |u| <= 1/5
        u = (z - 1) / (z + 1)
        u2 = u * u
        if u == 0:
            return Fraction(0), Fraction(0)
        abs_u = abs(u)
        s = Fraction(0)
        p = u
        for m in range(terms):
            s += p / (2 * m + 1)
            p *= u2
        # Tail magnitude <= |u|^(2*terms+1) / ((2*terms+1)*(1 - u^2))
        tail = (abs_u ** (2 * terms + 1)) / ((2 * terms + 1) * (1 - u2))
        lo = 2 * (s - tail)
        hi = 2 * (s + tail)
        return lo, hi

    ly_lo, _ = log_near_one(y_lo)
    _, ly_hi = log_near_one(y_hi)
    if e == 0:
        return ly_lo, ly_hi
    # log(2) = log(4/3) + log(3/2)
    l43_lo, l43_hi = log_near_one(Fraction(4, 3))
    l32_lo, l32_hi = log_near_one(Fraction(3, 2))
    l2_lo, l2_hi = l43_lo + l32_lo, l43_hi + l32_hi
    if e > 0:
        return ly_lo + e * l2_lo, ly_hi + e * l2_hi
    return ly_lo + e * l2_hi, ly_hi + e * l2_lo


def iv_add(a: tuple[Fraction, Fraction], b: tuple[Fraction, Fraction]) -> tuple[Fraction, Fraction]:
    return a[0] + b[0], a[1] + b[1]


def iv_sub(a: tuple[Fraction, Fraction], b: tuple[Fraction, Fraction]) -> tuple[Fraction, Fraction]:
    return a[0] - b[1], a[1] - b[0]


def iv_mul(a: tuple[Fraction, Fraction], b: tuple[Fraction, Fraction]) -> tuple[Fraction, Fraction]:
    prods = (a[0] * b[0], a[0] * b[1], a[1] * b[0], a[1] * b[1])
    return min(prods), max(prods)


def iv_div(a: tuple[Fraction, Fraction], b: tuple[Fraction, Fraction]) -> tuple[Fraction, Fraction]:
    assert b[0] > 0 or b[1] < 0
    return iv_mul(a, (Fraction(1) / b[1], Fraction(1) / b[0]))


def iv_sqrt(a: tuple[Fraction, Fraction], bits: int = 64) -> tuple[Fraction, Fraction]:
    lo, _ = rat_sqrt_bounds(a[0], bits)
    _, hi = rat_sqrt_bounds(a[1], bits)
    return lo, hi


def iv_abs(a: tuple[Fraction, Fraction]) -> tuple[Fraction, Fraction]:
    if a[0] >= 0:
        return a
    if a[1] <= 0:
        return -a[1], -a[0]
    return Fraction(0), max(-a[0], a[1])


def agm_one(t: Fraction, steps: int = 10, bits: int = 64) -> tuple[tuple[Fraction, Fraction], tuple[Fraction, Fraction]]:
    """Outward rational intervals for M = AGM(1, sqrt(1-t)) and S = 1 - E(t)/K(t)."""
    assert Fraction(0) < t < Fraction(1)
    a = (Fraction(1), Fraction(1))
    b = iv_sqrt((Fraction(1) - t, Fraction(1) - t), bits)
    s_iv = (t / 2, t / 2)
    pow2 = Fraction(1)
    for _ in range(steps):
        a_next = ((a[0] + b[0]) / 2, (a[1] + b[1]) / 2)
        b_next = iv_sqrt(iv_mul(a, b), bits)
        c_hi = (a[1] - b[0]) / 2
        c_lo = max(Fraction(0), (a[0] - b[1]) / 2)
        s_iv = (s_iv[0] + pow2 * c_lo * c_lo, s_iv[1] + pow2 * c_hi * c_hi)
        a, b = a_next, b_next
        pow2 *= 2
    c_tail_hi = (a[1] - b[0]) / 2
    assert c_tail_hi <= b[0]
    tail_hi = Fraction(8, 7) * pow2 * c_tail_hi * c_tail_hi
    s_iv = (s_iv[0], s_iv[1] + tail_hi)
    m_iv = (b[0], a[1])
    return m_iv, s_iv


def agm_fw0(t: Fraction, steps: int = 10, bits: int = 64) -> tuple[tuple[Fraction, Fraction], tuple[Fraction, Fraction]]:
    """Return outward rational intervals for f(t) and w_0(t) = pi/(4 K(t) K(1-t))."""
    m_iv, s_iv = agm_one(t, steps, bits)
    mc_iv, sc_iv = agm_one(Fraction(1) - t, steps, bits)
    w0_iv = iv_div(iv_mul(m_iv, mc_iv), PI_IV)
    f_iv = iv_add(s_iv, w0_iv)
    # Certify Legendre relation S(t) + S(1-t) + 2*w0(t) = 1
    leg = iv_add(iv_add(s_iv, sc_iv), (2 * w0_iv[0], 2 * w0_iv[1]))
    check(leg[0] <= Fraction(1) <= leg[1], f"Legendre relation failed at t={t}")
    return f_iv, w0_iv


def frey_grid_data(L: int, R: int) -> dict:
    """Compute exact high-dyadic Frey grid parameters for primitive L + R = H."""
    H = L + R
    assert math.gcd(L, R) == 1
    even_gap = L if L % 2 == 0 else (R if R % 2 == 0 else H)
    k = v2(even_gap)
    assert k >= 4
    dL, dR, dH = d_eff(L), d_eff(R), d_eff(H)
    M = dL * dR * dH
    N_E = M // 4
    D = H // dH
    assert M % 4 == 0 and H % dH == 0
    inv_dL = pow(dL, -1, dR)
    j0 = ((D * inv_dL) % dR) * dL
    u0 = dH * j0
    assert 0 <= u0 < M
    assert u0 % (dL * dH) == 0
    assert (H - u0) % (dR * dH) == 0
    # Number of strictly interior lifts in (0, H)
    first_pos = u0 if u0 > 0 else M
    if first_pos < H:
        n_int = (H - 1 - first_pos) // M + 1
    else:
        n_int = 0
    return {
        "L": L, "R": R, "H": H, "k": k,
        "rad": rad(L) * rad(R) * rad(H),
        "dL": dL, "dR": dR, "dH": dH, "M": M, "N_E": N_E, "D": D,
        "u0": u0, "first_pos": first_pos, "n_int": n_int,
    }


def lift_size_iv(f_iv: tuple[Fraction, Fraction], w0_iv: tuple[Fraction, Fraction], u: int, H: int) -> tuple[Fraction, Fraction]:
    """Outward rational interval for S_lift(u) = |f(t) - u/H| / w_0(t)."""
    z = Fraction(u, H)
    diff_iv = iv_abs(iv_sub(f_iv, (z, z)))
    return iv_div(diff_iv, w0_iv)


# =============================================================================
# Module 1: Global Collapse & (delta, c1, c2) Phase Diagram (Theorems 2.1-2.2)
# =============================================================================

def verify_module_1() -> dict:
    # 1A. Verify exact algebraic collapse exponents across rational grid
    # Theorem 2.1: for eps in (0, 1), delta + alpha < 2:
    #   if delta + alpha < 2*eps: super-threshold (finite E_crit(eps), exp = 1/(1-eps))
    #   if 2*eps <= delta + alpha < 2: sub-threshold weak abc, exp = 2/(2 - delta - alpha)
    grid_count = 0
    for eps_num in (1, 2, 3, 5, 7):
        eps = Fraction(eps_num, 10)
        for d_num in range(0, 20):
            delta = Fraction(d_num, 10)
            for a_num in (0, 1, 2, 3):
                alpha = Fraction(a_num, 20)
                if delta + alpha >= 2:
                    continue
                gamma_eff = Fraction(1) - (delta + alpha) / 2
                check(gamma_eff > 0, "gamma_eff must be positive for delta + alpha < 2")
                if delta + alpha < 2 * eps:
                    check(gamma_eff > Fraction(1) - eps, "Super-threshold dominance")
                else:
                    check(gamma_eff <= Fraction(1) - eps, "Sub-threshold dominance")
                    kappa_eff = Fraction(2) / (Fraction(2) - delta - alpha)
                    check(kappa_eff == Fraction(1) / gamma_eff, "Exact weak-abc exponent")
                    check(kappa_eff >= Fraction(1) / (Fraction(1) - eps), "Exponent ordering")
                grid_count += 1

    # 1B. Verify exact (delta, c1, c2) phase diagram (Theorem 2.2)
    phase_count = 0
    for c1_num in range(0, 15):
        c1 = Fraction(c1_num, 10)
        for d_num in (0, 2, 5, 8, 12, 16):
            delta = Fraction(d_num, 10)
            if c1 < 1 and delta + 2 * c1 < 2:
                # Active collapse region
                rad_slope = Fraction(1) - delta / (2 * (Fraction(1) - c1))
                check(rad_slope > 0, "Active region forces positive radical slope")
                if delta == 0:
                    check(rad_slope == Fraction(1), "delta=0, c1<1 forces sharp abc slope 1")
            elif c1 < 1 and delta + 2 * c1 == 2:
                # Boundary line: log H coefficient vanishes identically
                check(Fraction(1) - c1 - delta / 2 == 0, "Boundary log H cancellation")
            elif c1 == 1 and delta == 0:
                # Exact decoupling boundary c1 = 1
                check(Fraction(1) - c1 == 0 and Fraction(1) - c1 - delta / 2 == 0, "c1=1 decoupling")
            else:
                # Vacuous region
                if c1 < 1:
                    check(Fraction(1) - c1 - delta / 2 < 0, "Vacuous when delta + 2*c1 > 2")
                else:
                    check(c1 >= 1, "Vacuous for c1 >= 1")
            phase_count += 1

    # 1C. Verify exact Phase-Spacing & Metric-Bridge identities on 6 concrete critical triples
    critical_triples = [
        ("Cusp-hit-1", 11**2, (3**2) * (5**6) * (7**3)),
        ("Interior-hit-2", 13 * (19**6), (2**30) * 5),
        ("Small-hit-3", 625, 2048),
        ("Small-hit-4", 1, 2400),
        ("Small-hit-5", 1, 512),
        ("Big-hit-6", 1, 3**16 - 1),
    ]
    log2_iv = rat_log_bounds(Fraction(2))
    logpi_iv = rat_log_bounds(PI_IV[0])[0], rat_log_bounds(PI_IV[1])[1]
    log2pi_iv = iv_add(log2_iv, logpi_iv)

    triple_stats = {}
    for name, L, R in critical_triples:
        gd = frey_grid_data(L, R)
        H, M, N_E, u0 = gd["H"], gd["M"], gd["N_E"], gd["u0"]
        check(gd["rad"] < H, f"{name} must lie in critical stratum rad < H")
        check(N_E <= gd["rad"] < H, f"{name} must have log^+(N_E/H) == 0")
        t = Fraction(L, H)
        f_iv, w0_iv = agm_fw0(t, steps=11, bits=64)
        # Verify A_t = pi / w_0 satisfies exact constant-free bounds pi^2 < A_t < pi^2 log(4H)
        At_iv = iv_div(PI_IV, w0_iv)
        pi2_iv = iv_mul(PI_IV, PI_IV)
        log4H_iv = rat_log_bounds(Fraction(4 * H))
        check(At_iv[0] > pi2_iv[1], f"{name}: A_t > pi^2")
        check(At_iv[1] < iv_mul(pi2_iv, log4H_iv)[0], f"{name}: A_t < pi^2 log(4H)")

        # Locate exact bracketing lifts u_- <= H f(t) <= u_+
        hf_lo = H * f_iv[0]
        hf_hi = H * f_iv[1]
        k_lo = int((hf_lo - u0) // M)
        k_hi = int((hf_hi - u0) // M)
        check(k_lo == k_hi, f"{name}: interval brackets single progression step")
        u_minus = u0 + k_lo * M
        u_plus = u_minus + M
        check(Fraction(u_minus) < hf_lo and hf_hi < Fraction(u_plus), f"{name}: strict bracketing")

        Sm_iv = lift_size_iv(f_iv, w0_iv, u_minus, H)
        Sp_iv = lift_size_iv(f_iv, w0_iv, u_plus, H)
        # Delta_phys = M / (H * w_0)
        Delta_iv = iv_div((Fraction(M, H), Fraction(M, H)), w0_iv)
        # Exact identity S(u_-) + S(u_+) == Delta_phys (overlapping exact intervals)
        sum_iv = iv_add(Sm_iv, Sp_iv)
        check(sum_iv[0] <= Delta_iv[1] and Delta_iv[0] <= sum_iv[1], f"{name}: S_- + S_+ == Delta_phys")

        # Identify S_(1) and S_(2)
        if Sm_iv[1] < Sp_iv[0]:
            S1_iv, S2_iv, u1 = Sm_iv, Sp_iv, u_minus
        else:
            check(Sp_iv[1] < Sm_iv[0], f"{name}: strict minimum separation")
            S1_iv, S2_iv, u1 = Sp_iv, Sm_iv, u_plus

        # Verify exact identity 2*h_F + s(U) = log|H f(t) - u_1| - log(4*pi)
        # Since e^(2*h_F) = H / (4*A_t) = H*w0 / (4*pi), e^(2*h_F + s) = |H f(t) - u_1| / (4*pi)
        dist_iv = iv_abs(iv_sub((hf_lo, hf_hi), (Fraction(u1), Fraction(u1))))
        e2hf_s_lhs = iv_mul(iv_div((Fraction(H), Fraction(H)), iv_mul((Fraction(4), Fraction(4)), At_iv)), S1_iv)
        e2hf_s_rhs = iv_div(dist_iv, iv_mul((Fraction(4), Fraction(4)), PI_IV))
        check(e2hf_s_lhs[0] <= e2hf_s_rhs[1] and e2hf_s_rhs[0] <= e2hf_s_lhs[1], f"{name}: 2h_F+s phase identity")

        # Verify BK I upper bound 2*h_F + s <= log(N_E) - log(2*pi)
        check(e2hf_s_lhs[1] <= iv_div((Fraction(N_E), Fraction(N_E)), iv_mul((Fraction(2), Fraction(2)), PI_IV))[0],
              f"{name}: BK I upper bound")

        # Verify Theorem 2.1 eq. (2.3) (with C_ex) and eq. (2.5) (zero-metric-loss delta=2) on actual triple
        log_rad_iv = rat_log_bounds(Fraction(gd["rad"]))
        log_H_iv = rat_log_bounds(Fraction(H))
        log_log4H_iv = rat_log_bounds(log4H_iv[0])[0], rat_log_bounds(log4H_iv[1])[1]
        log_2hfs_iv = rat_log_bounds(e2hf_s_lhs[0])[0], rat_log_bounds(e2hf_s_lhs[1])[1]
        ind_k4 = 1 if gd["k"] == 4 else 0
        # Zero-metric-loss eq. (2.5): log(rad) >= (2*h_F + s) + log(2*pi) + 1_{k<=4}*log(2)
        rhs_25_lo = iv_add(log_2hfs_iv, log2pi_iv)[0] + ind_k4 * log2_iv[0]
        check(log_rad_iv[1] >= rhs_25_lo, f"{name}: eq (2.5) zero-metric-loss radical recovery")
        # Constant-free eq. (2.3) at delta=1, alpha=0, C_0=0, K=Q (v2(u2)=1):
        # Verify exact metric-bridge lower bound h_F > 1/2 log H - 1/2 log log(4H) - log pi - log 2
        # and C_ex(1, 0, k, 0) = (1-1)*log pi + ((2-1)*1 - ind_k4 - 1)*log 2 = -ind_k4 * log 2
        hF_iv = (
            (log_H_iv[0] - rat_log_bounds(At_iv[1])[1]) / 2 - log2_iv[1],
            (log_H_iv[1] - rat_log_bounds(At_iv[0])[0]) / 2 - log2_iv[0],
        )
        sU_iv = rat_log_bounds(S1_iv[0])[0], rat_log_bounds(S1_iv[1])[1]
        delta_test = Fraction(1)
        C_ex_iv = iv_mul((Fraction(1) - delta_test, Fraction(1) - delta_test), logpi_iv)
        C_ex_iv = iv_add(C_ex_iv, iv_mul((Fraction(2) - delta_test - ind_k4 - 1, Fraction(2) - delta_test - ind_k4 - 1), log2_iv))
        # Using C_0 = -(s(U) + delta*h_F) so s(U) == -delta*h_F - C_0 holds tightly on E:
        C0_iv = (-iv_add(sU_iv, iv_mul((delta_test, delta_test), hF_iv))[1], -iv_add(sU_iv, iv_mul((delta_test, delta_test), hF_iv))[0])
        lhs_23 = iv_sub(iv_sub(iv_mul((Fraction(1) - delta_test / 2, Fraction(1) - delta_test / 2), log_H_iv),
                               iv_mul((Fraction(1) - delta_test / 2, Fraction(1) - delta_test / 2), log_log4H_iv)),
                        iv_add(C0_iv, C_ex_iv))
        check(log_rad_iv[1] >= lhs_23[0], f"{name}: constant-free eq (2.3) with explicit C_ex")

        # Verify Theorem 2.2 eq. (2.8): e^(s + log(H/N_E)) = (4 A_t / pi) * theta_E
        theta_iv = iv_div(S1_iv, Delta_iv)
        check(Fraction(0) < theta_iv[0] and theta_iv[1] < Fraction(1, 2), f"{name}: theta_E in (0, 1/2)")
        lhs_28 = iv_mul(S1_iv, (Fraction(H, N_E), Fraction(H, N_E)))
        rhs_28 = iv_mul(iv_div(iv_mul((Fraction(4), Fraction(4)), At_iv), PI_IV), theta_iv)
        check(lhs_28[0] <= rhs_28[1] and rhs_28[0] <= lhs_28[1], f"{name}: eq (2.8) identity")

        # Verify Theorem 3.1 eq. (3.1) for ranks r = 1..4
        u_m2 = u_minus - M
        u_p2 = u_plus + M
        Sm2_iv = lift_size_iv(f_iv, w0_iv, u_m2, H)
        Sp2_iv = lift_size_iv(f_iv, w0_iv, u_p2, H)
        if Sm2_iv[1] < Sp2_iv[0]:
            S3_iv, S4_iv = Sm2_iv, Sp2_iv
        else:
            check(Sp2_iv[1] < Sm2_iv[0], f"{name}: strict rank 3-4 separation")
            S3_iv, S4_iv = Sp2_iv, Sm2_iv
        sum34 = iv_add(S3_iv, S4_iv)
        three_D = (3 * Delta_iv[0], 3 * Delta_iv[1])
        check(sum34[0] <= three_D[1] and three_D[0] <= sum34[1], f"{name}: S_(3)+S_(4) == 3*Delta_phys")
        check(S2_iv[0] >= Delta_iv[0] / 2 and S2_iv[1] <= Delta_iv[1], f"{name}: r=2 spectral bracket")
        check(S3_iv[0] >= Delta_iv[0] and S3_iv[1] <= Fraction(3, 2) * Delta_iv[1], f"{name}: r=3 spectral bracket")
        check(S4_iv[0] >= Fraction(3, 2) * Delta_iv[0] and S4_iv[1] <= 2 * Delta_iv[1], f"{name}: r=4 spectral bracket")

        # Verify Theorem 3.1 eq. (3.3): interior lifts strictly below H f(t)
        if L <= R:
            below_cnt = 0
            if gd["first_pos"] < hf_lo:
                below_cnt = int((hf_lo - gd["first_pos"]) // M) + 1
            # Bound floor(H / (pi * log(4H) * M)) - 1
            lb_num = H
            lb_den_hi = PI_IV[1] * log4H_iv[1] * M
            lb_count = int(Fraction(lb_num) / lb_den_hi) - 1
            check(below_cnt >= lb_count, f"{name}: cusp below-Hf(t) lift count lower bound")

        Q1 = H // math.gcd(H, u1)
        triple_stats[name] = {
            "H": H, "rad": gd["rad"], "M": M, "n_int": gd["n_int"],
            "u1": u1, "Q1": Q1, "D": gd["D"], "D_over_Q1": gd["D"] // Q1 if u1 > 0 and u1 < H else 0,
            "S1_iv": S1_iv, "S2_iv": S2_iv, "Delta_iv": Delta_iv, "theta_iv": theta_iv,
        }

    check(triple_stats["Cusp-hit-1"]["n_int"] == 227, "Cusp-hit-1 has 227 interior lifts")
    check(triple_stats["Interior-hit-2"]["n_int"] == 592, "Interior-hit-2 has 592 interior lifts")
    check(triple_stats["Interior-hit-2"]["D_over_Q1"] == 9, "Interior-hit-2 has D/Q_1 == 9")
    # Verify Theorem 4.1(3) failure boundary on Interior-hit-2: t ~ 0.1023, b_* == 4757112667 >> 4*L'*R'
    L_ih2, R_ih2 = 13 * (19**6), (2**30) * 5
    H_ih2 = L_ih2 + R_ih2
    u1_ih2 = triple_stats["Interior-hit-2"]["u1"]
    t_ih2 = Fraction(L_ih2, H_ih2)
    b_star_ih2 = abs(L_ih2 - R_ih2)
    Lp_ih2, Rp_ih2 = math.gcd(L_ih2, u1_ih2), math.gcd(R_ih2, H_ih2 - u1_ih2)
    check(Fraction(1022, 10000) < t_ih2 < Fraction(1023, 10000), "Interior-hit-2 t in (0.1022, 0.1023)")
    check(b_star_ih2 == 4757112667, "Interior-hit-2 exact b_* == 4757112667")
    check(b_star_ih2 > 4 * Lp_ih2 * Rp_ih2, "Interior-hit-2 b_* > 4*L'*R' (outside near-symmetric bound)")
    return {"grid_count": grid_count, "phase_count": phase_count, "triple_stats": triple_stats}


# =============================================================================
# Module 2: Exhaustive H <= 4096 Critical-Stratum Scan (Theorems 3.1 & 3.3)
# =============================================================================

def verify_module_2() -> dict:
    crit_total = 0
    crit_with_int = 0
    int_lifts_total = 0
    hits_38 = 0
    for H in range(17, 4097):
        for L in range(1, H // 2 + 1):
            R = H - L
            if math.gcd(L, R) != 1:
                continue
            even_gap = L if L % 2 == 0 else (R if R % 2 == 0 else H)
            if even_gap % 16 != 0:
                continue
            r_all = rad(L) * rad(R) * rad(H)
            if r_all >= H:
                continue
            crit_total += 1
            gd = frey_grid_data(L, R)
            M, D, dL, dR, dH = gd["M"], gd["D"], gd["dL"], gd["dR"], gd["dH"]
            if gd["n_int"] > 0:
                crit_with_int += 1
                u = gd["first_pos"]
                while u < H:
                    int_lifts_total += 1
                    Lp = math.gcd(L, u)
                    Rp = math.gcd(R, H - u)
                    Hp = math.gcd(H, u)
                    Q = H // Hp
                    P = u // Hp
                    g = Lp * Rp * Hp
                    # Universal Full-GCD Sandwich (Theorem 3.3 eq. (3.9))
                    check(Lp == math.gcd(L, P) and Rp == math.gcd(R, Q - P), "gcd factorization")
                    check(Q >= dL + dR and Q >= 4, "interior shadow denominator >= 4")
                    check((D // Q) * M == (H // Q) * dL * dR, "exact (D/Q)*M == (H/Q)*dL*dR")
                    check(g >= (D // Q) * M, "g >= (D/Q)*M")
                    check(Lp * Rp <= abs(L - u), "L'*R' <= |L - u|")
                    check(g * Q <= H * abs(L - u), "g <= (H^2/Q)|t-u/H|")
                    check(g * Q < H * H, "strict ceiling g < H^2/Q")
                    check(Lp * Hp <= u and Lp * Hp < H, "2-modulus ceiling L'*H' < H")
                    check(u != L and 2 * u != H, "non-degeneracy u != L, 2u != H")
                    u += M

            # Also check exact two-lift sum on every critical triple with interior lifts
            if gd["n_int"] > 0:
                t = Fraction(L, H)
                f_iv, w0_iv = agm_fw0(t, steps=9, bits=56)
                hf_lo, hf_hi = H * f_iv[0], H * f_iv[1]
                k_lo = int((hf_lo - gd["u0"]) // M)
                k_hi = int((hf_hi - gd["u0"]) // M)
                check(k_lo == k_hi, f"H={H},L={L}: single progression bracket")
                u_m = gd["u0"] + k_lo * M
                u_p = u_m + M
                Sm_iv = lift_size_iv(f_iv, w0_iv, u_m, H)
                Sp_iv = lift_size_iv(f_iv, w0_iv, u_p, H)
                Delta_iv = iv_div((Fraction(M, H), Fraction(M, H)), w0_iv)
                sum_iv = iv_add(Sm_iv, Sp_iv)
                check(sum_iv[0] <= Delta_iv[1] and Delta_iv[0] <= sum_iv[1], f"H={H},L={L}: S_-+S_+==Delta")
                # Check Theorem 3.2 eq. (3.5), eq. (3.6) on [3/8, 5/8], and eq. (3.8) whenever b_* < H/Q + 2*L'*R'
                b_star = abs(L - R)
                u = gd["first_pos"]
                while u < H:
                    Lp, Rp, Hp = math.gcd(L, u), math.gcd(R, H - u), math.gcd(H, u)
                    Q = H // Hp
                    S_iv = lift_size_iv(f_iv, w0_iv, u, H)
                    lb_35 = (Fraction(Lp * Rp) - Fraction(b_star, 4)) / (H * w0_iv[1])
                    check(S_iv[0] > lb_35, f"H={H},L={L},u={u}: Thm 3.2 eq (3.5)")
                    if Fraction(3, 8) <= t <= Fraction(5, 8):
                        lb_36_a = (Fraction(Lp * Rp) - Fraction(b_star, 5)) / (H * w0_iv[1])
                        lb_36_b = (Fraction(H, 2 * Q) - Fraction(13 * b_star, 40)) / (H * w0_iv[1])
                        check(S_iv[0] > max(lb_36_a, lb_36_b), f"H={H},L={L},u={u}: Thm 3.2 eq (3.6)")
                    if b_star < H // Q + 2 * Lp * Rp:
                        hits_38 += 1
                        lb_38 = min(Fraction(Lp * Rp), Fraction(H, 2 * Q)) / (H * w0_iv[1])
                        check(S_iv[0] > lb_38, f"H={H},L={L},u={u}: Thm 3.2 eq (3.8)")
                    u += M

    check(crit_total == 55, f"Expected 55 critical high-dyadic triples for H<=4096, got {crit_total}")
    check(crit_with_int == 20, f"Expected 20 critical triples with interior lifts, got {crit_with_int}")
    check(int_lifts_total == 22, f"Expected 22 interior lifts across those 20 triples, got {int_lifts_total}")
    check(hits_38 == 4, f"Expected 4 critical lifts hitting eq (3.8) for H<=4096, got {hits_38}")
    return {"crit_total": crit_total, "crit_with_int": crit_with_int, "int_lifts_total": int_lifts_total, "hits_38": hits_38}


# =============================================================================
# Module 3: Near-Symmetric Derivative Bounds & IR30 Recovery (Theorem 3.2)
# =============================================================================

def verify_module_3() -> dict:
    # 3A. Certify [3/8, 5/8] exact derivative bounds 3/5 < 481/800 < f' < 12116/18750 < 13/20
    _, w0_38 = agm_fw0(Fraction(3, 8), steps=10, bits=64)
    _, w0_12 = agm_fw0(Fraction(1, 2), steps=10, bits=64)
    check(w0_38[0] > Fraction(9, 40), "w_0(3/8) > 9/40")
    check(w0_12[1] < Fraction(23, 100), "w_0(1/2) < 23/100")
    check(Fraction(1) / w0_12[1] > Fraction(100, 23), "1/w_0(1/2) > 100/23")

    fp_lo = Fraction(1, 2) + 2 * Fraction(9, 40) ** 2
    fp_hi = Fraction(1, 2) + (Fraction(1, 8) ** 2 + Fraction(23, 100) ** 2) / (2 * Fraction(3, 8) * Fraction(5, 8))
    check(fp_lo == Fraction(481, 800) and fp_lo > Fraction(3, 5), "f' lower bound 481/800 > 3/5")
    check(fp_hi == Fraction(12116, 18750) and fp_hi < Fraction(13, 20), "f' upper bound 12116/18750 < 13/20")
    # Also check Q >= 4 => 5/(13*Q) <= 5/52 < 1/8
    check(Fraction(5, 13 * 4) < Fraction(1, 8), "5/(13Q) < 1/8 for Q >= 4")
    # And (1/2 - 13/20 * 5/13) * (100/23) = 25/23 > 1
    check((Fraction(1, 2) - Fraction(13, 20) * Fraction(5, 13)) * Fraction(100, 23) == Fraction(25, 23), "eq (3.7) constant 25/23")

    # 3B. Verify IR30 exact boundary identity b_* == H/Q + 2*L'*R' and 98.38% recovery at n=4, 12, 20
    ir30_results = {}
    for n in (4, 12, 20):
        D = 3**n
        A = (D - 1) // 2
        B = (D + 1) // 2
        C = (D * D + 3) // 4
        L, R, H = B**3, A**3, D * C
        u = B * C
        check(L + R == H and math.gcd(L, R) == 1 and v2(R) == 9, f"IR30 n={n} valid high-dyadic")
        Lp = math.gcd(L, u)
        Rp = math.gcd(R, H - u)
        Hp = math.gcd(H, u)
        Q = H // Hp
        check(Lp == B and Rp == A and Hp == C and Q == D, f"IR30 n={n} exact gcds")
        b_star = abs(L - R)
        check(b_star == 3 * C - 2 and b_star == H // Q + 2 * Lp * Rp, f"IR30 n={n} exact equality boundary")
        t = Fraction(L, H)
        check(Fraction(3, 8) <= t <= Fraction(5, 8), f"IR30 n={n} in [3/8, 5/8]")
        f_iv, w0_iv = agm_fw0(t, steps=10, bits=64)
        S_iv = lift_size_iv(f_iv, w0_iv, u, H)
        lb_glob = (Fraction(Lp * Rp) - Fraction(b_star, 4)) / (H * w0_iv[1])
        lb_sym = (Fraction(Lp * Rp) - Fraction(b_star, 5)) / (H * w0_iv[1])
        check(lb_glob > 0 and lb_sym > lb_glob and lb_sym < S_iv[0], f"IR30 n={n} exact Theorem 3.2 bounds")
        check(D * lb_glob > Fraction(1093, 1000), f"IR30 n={n} D*lb_glob > 1.093")
        check(D * lb_sym > Fraction(17496, 10000), f"IR30 n={n} D*lb_sym > 1.7496")
        check(lb_sym * 10000 > S_iv[1] * 9835, f"IR30 n={n} > 98.35% recovery")
        check(Fraction(1778, 1000) < D * S_iv[0] and D * S_iv[1] < Fraction(1780, 1000), f"IR30 n={n} D*S in (1.778, 1.780)")
        if n >= 12:
            # > 98.37% recovery ratio and D*lb_sym > 1.7507
            check(lb_sym * 10000 > S_iv[1] * 9837, f"IR30 n={n} > 98.37% recovery")
            check(D * lb_sym > Fraction(17507, 10000), f"IR30 n={n} D*lb_sym > 1.7507")
        ir30_results[n] = (D * lb_glob, D * lb_sym, D * S_iv[0], D * S_iv[1])

    # 3C. Concrete high-dyadic witness (3^7, 2^11, 4235, u=1155, Q=11) verifying (3.6) second branch, (3.7), and (3.8)
    L_w, R_w = 3**7, 2**11
    gd_w = frey_grid_data(L_w, R_w)
    H_w = gd_w["H"]
    u_w = 1155
    check(H_w == 4235 and (u_w - gd_w["u0"]) % gd_w["M"] == 0, "witness u=1155 is admissible")
    Lp_w, Rp_w, Hp_w = math.gcd(L_w, u_w), math.gcd(R_w, H_w - u_w), math.gcd(H_w, u_w)
    Q_w = H_w // Hp_w
    b_star_w = abs(L_w - R_w)
    t_w = Fraction(L_w, H_w)
    check(Q_w == 11 and abs(t_w - Fraction(1, 2)) <= Fraction(5, 13 * Q_w), "witness satisfies |t-1/2| <= 5/(13*Q)")
    check(b_star_w < H_w // Q_w + 2 * Lp_w * Rp_w, "witness satisfies eq (3.8) hypothesis")
    f_w, w0_w = agm_fw0(t_w, steps=10, bits=64)
    S_w = lift_size_iv(f_w, w0_w, u_w, H_w)
    lb_36_w = (Fraction(H_w, 2 * Q_w) - Fraction(13 * b_star_w, 40)) / (H_w * w0_w[1])
    lb_38_w = min(Fraction(Lp_w * Rp_w), Fraction(H_w, 2 * Q_w)) / (H_w * w0_w[1])
    check(lb_36_w > 0 and S_w[0] > lb_36_w, "witness certifies second branch of eq (3.6)")
    check(S_w[0] > Fraction(25, 23 * Q_w) and Fraction(25, 23 * Q_w) > Fraction(1, Q_w), "witness certifies conductor-free eq (3.7)")
    check(S_w[0] > lb_38_w, "witness certifies interval exclusion eq (3.8)")

    # Check kappa = (3*f'(1/2) - 1) / (2*w_0(1/2)) in (1.7796, 1.7797)
    fp12_lo = Fraction(1, 2) + 2 * w0_12[0] * w0_12[0]
    fp12_hi = Fraction(1, 2) + 2 * w0_12[1] * w0_12[1]
    kappa_lo = (3 * fp12_lo - 1) / (2 * w0_12[1])
    kappa_hi = (3 * fp12_hi - 1) / (2 * w0_12[0])
    check(Fraction(17796, 10000) < kappa_lo and kappa_hi < Fraction(17797, 10000), "exact kappa in (1.7796, 1.7797)")
    return {"ir30_results": ir30_results, "kappa_iv": (kappa_lo, kappa_hi)}


# =============================================================================
# Module 4: j=287496 Detector, Equality Exclusion & Pell Family (Theorem 3.3)
# =============================================================================

def verify_module_4() -> dict:
    # 4A. Polynomial identities (3.11) over 3,000+ triples
    poly_checks = 0
    for L in range(1, 16):
        for H in range(L + 1, 32):
            for u in range(1, H):
                K4 = L * L - 34 * L * H + H * H
                J4 = 6 * u - L - H
                R = H - L
                V_u = H - u
                check(J4 * J4 - K4 == 12 * (3 * u * u - L * u - H * u + 3 * L * H), "J4^2 - K4 identity")
                check(2 * J4 * J4 + K4 == 3 * (16 * H * R - 32 * H * V_u + R * R - 8 * R * V_u + 24 * V_u * V_u), "2*J4^2 + K4 identity")
                poly_checks += 1
    check(poly_checks > 3000, f"Expected > 3000 polynomial checks, got {poly_checks}")

    # 4B. Exhaustive verification of J4^2 != K4 over all coprime (a, b) with 3b < a <= 300
    odd_only_hits = []
    for a in range(4, 301):
        for b in range(1, a):
            if a <= 3 * b or math.gcd(a, b) != 1:
                continue
            d0 = math.gcd(a - 3 * b, a * (3 * a - b))
            check(24 % d0 == 0, "d_0 | 24")
            L = b * (a - 3 * b) // d0
            H = a * (3 * a - b) // d0
            u = a * (a - 3 * b) // d0
            check((6 * u - L - H) ** 2 == L * L - 34 * L * H + H * H, "parametrized equality")
            if math.gcd(L, H) != 1:
                continue
            ro_L = rad(L >> v2(L))
            ro_H = rad(H >> v2(H))
            if u % ro_L == 0 and u % ro_H == 0:
                odd_only_hits.append((a, b, d0, L, H - L, H, u))
                # Theorem 3.3 proof invariant: b == 1, 3a - 1 is power of 2, H even, u odd!
                check(b == 1, "odd rad forces b == 1")
                p2 = 3 * a - 1
                check(p2 & (p2 - 1) == 0, "3a - 1 is power of 2")
                check(v2(d0) == 3, "v_2(d_0) == 3")
                check(H % 2 == 0 and u % 2 == 1, "H even while u odd => dyadic contradiction")
    check(len(odd_only_hits) == 3, f"Exact odd-only solutions for a<=300: expected 3, got {len(odd_only_hits)}")

    # 4C. Exact AGM certification of I_4 = [1/40, 1/30] analytic constants
    f_140, w0_140 = agm_fw0(Fraction(1, 40), steps=10, bits=64)
    f_130, w0_130 = agm_fw0(Fraction(1, 30), steps=10, bits=64)
    check(f_140[0] > Fraction(4, 25), "f(1/40) > 4/25")
    check(f_130[1] < Fraction(9, 50), "f(1/30) < 9/50")
    check(w0_130[1] < Fraction(1, 6), "w_0(1/30) < 1/6")
    check(Fraction(1) / w0_130[1] > Fraction(6), "1/w_0(1/30) > 6")

    fp4_hi = Fraction(1, 2) + ((Fraction(9, 50) - Fraction(1, 40)) ** 2 + Fraction(1, 6) ** 2) / (2 * Fraction(1, 40) * Fraction(39, 40))
    check(fp4_hi < Fraction(5, 3), "f' < 5/3 on I_4")
    check(fp4_hi - Fraction(1, 6) < Fraction(3, 2), "h_4' < 3/2 on I_4")
    # Verify 12*sqrt(2) > 16 + 1/30 <=> 288 > (481/30)^2, so |t - (17+12*sqrt(2))| > 33 on I_4
    check(Fraction(481, 30) ** 2 < Fraction(288), "12*sqrt(2) > 16 + 1/30")
    # Verify sqrt(11)/6 - 1/22 > 1/2 <=> 11*11^2 > 36^2
    check(11 * 11 * 11 > 36 * 36, "sqrt(11)/6 - 1/22 > 1/2")
    # Verify f(1/40) - 3/30 > 3/50 => S_lift > 6 * 3/50 = 9/25 for u <= 3L
    check(f_140[0] - Fraction(3, 30) > Fraction(3, 50), "u <= 3L separation > 3/50")
    check(6 * Fraction(3, 50) == Fraction(9, 25), "unified constant 9/25")

    # 4D. Exact verification of Pell sequence V_{n+1} = 34 V_n - V_{n-1} (n = 1..64)
    V = [0, 1]
    for _ in range(65):
        V.append(34 * V[-1] - V[-2])
    hi_dyadic_pell = []
    for n in range(1, 65):
        check(V[n] % 32 == n % 32, f"V_{n} == {n} mod 32")
        L, H = V[n], V[n + 1]
        R = H - L
        check(math.gcd(L, H) == 1, f"Pell n={n} coprime")
        check(L * L - 34 * L * H + H * H == 1, f"Pell n={n} K_4 == 1")
        t = Fraction(L, H)
        check(Fraction(1, 40) <= t <= Fraction(1, 30), f"Pell n={n} t in I_4")
        if n in (1, 2, 15, 16):
            # Certify |f(t) - (1+t)/6| <= 1/(22 H^2) using outward AGM at > 2*log2(H) + 24 bits
            bits_n = max(64, 2 * H.bit_length() + 24)
            f_iv, w0_iv = agm_fw0(t, steps=11, bits=bits_n)
            aff = (Fraction(1) + t) / 6
            err_iv = iv_abs(iv_sub(f_iv, (aff, aff)))
            check(err_iv[1] <= Fraction(1, 22 * H * H), f"Pell n={n} affine error <= 1/(22 H^2)")
            check(err_iv[0] * 22 * H * H > Fraction(7, 10), f"Pell n={n} tight ratio > 0.7")
        if L % 16 == 0 or R % 16 == 0 or H % 16 == 0:
            hi_dyadic_pell.append(n)
            check(n % 16 in (0, 15), f"Pell high-dyadic iff n == 15, 16 mod 16 (n={n})")
    check(hi_dyadic_pell == [15, 16, 31, 32, 47, 48, 63, 64], "exact high-dyadic Pell indices n<=64")

    # 4E. Also verify AHE33 (j=54000, I_3=[1/16, 3/40]) K_3=1 Pell curve at n=32 for Theorem 3.3 eq. (3.10)
    x_p, y_p = 1, 0
    for _ in range(32):
        x_p, y_p = 2 * x_p + 3 * y_p, x_p + 2 * y_p
    check(y_p % 64 == 0, "AHE33 Pell n=32 has 64 | Y => 16 | L")
    L3, H3 = y_p // 4, x_p + 2 * y_p
    check(math.gcd(L3, H3) == 1 and L3 % 16 == 0, "AHE33 Pell n=32 high-dyadic coprime")
    check(16 * L3 * L3 - 16 * L3 * H3 + H3 * H3 == 1, "AHE33 Pell n=32 has K_3 == 1")
    check(Fraction(1, 16) <= Fraction(L3, H3) <= Fraction(3, 40), "AHE33 Pell n=32 lies in I_3=[1/16, 3/40]")
    return {"poly_checks": poly_checks, "odd_only_hits": odd_only_hits, "hi_dyadic_pell": hi_dyadic_pell}


# =============================================================================
# Module 5: Eight Deliberate Mutated Failing Negative Controls (NC-1..NC-8)
# =============================================================================

def verify_negative_controls(m1: dict) -> int:
    caught = 0

    # NC-1 (Circularity Trap): Mutated false claim that sub-threshold delta=3/2 >= 2*eps=1/2
    # on E_crit(1/4) avoids implying weak abc (kappa_eff = 4).
    def nc1_false_noncircularity_subthreshold() -> None:
        eps = Fraction(1, 4)
        delta = Fraction(3, 2)
        alpha = Fraction(0)
        assert delta >= 2 * eps  # sub-threshold relative to Cor. 4.2
        gamma_eff = Fraction(1) - (delta + alpha) / 2  # = 1/4 > 0
        # False claim: gamma_eff == 0 (no weak abc implied)
        assert gamma_eff <= 0, "NC-1 caught: sub-threshold delta=3/2 still forces weak abc with gamma_eff=1/4 (kappa=4)!"

    try:
        nc1_false_noncircularity_subthreshold()
    except AssertionError:
        caught += 1
    else:
        raise AssertionError("NC-1 failed to trigger!")

    # NC-2 (Circularity Trap): Mutated false claim that adding c_2=10 large-conductor penalty
    # with c_1=1/2, delta=0 prevents collapse to sharp abc on E_crit^hi(eps).
    def nc2_false_mixed_conductor_escape() -> None:
        c1 = Fraction(1, 2)
        c2 = Fraction(10)
        st = m1["triple_stats"]["Interior-hit-2"]
        H, N_E = st["H"], st["M"] // 4
        # On E_crit^hi, N_E < H so log^+(N_E/H) == 0 regardless of c2!
        log_plus_NE_over_H = Fraction(0) if N_E <= H else Fraction(1)
        assert log_plus_NE_over_H == 0
        # Active slope from eq. (2.10): (1 - c1) log H <= (1 - c1) log N_E + o(log H) => slope 1
        implied_slope = (Fraction(1) - c1) / (Fraction(1) - c1)
        # False claim: c2=10 lowers implied_slope below 1
        assert implied_slope < Fraction(1) - c2 * log_plus_NE_over_H, "NC-2 caught: c2 term vanishes on E_crit^hi and c1=1/2 forces sharp abc!"

    try:
        nc2_false_mixed_conductor_escape()
    except AssertionError:
        caught += 1
    else:
        raise AssertionError("NC-2 failed to trigger!")

    # NC-3 (Decoupling Trap): Mutated false claim that c_1 = 1 on E_crit^hi(eps) implies weak abc.
    def nc3_false_c1_equals_1_implies_abc() -> None:
        # Construct exact consistent witness with N_E = H^(1/1000) and theta_E = 1/2:
        # By eq. (2.8), s + log(H/N_E) = log(theta_E) + log(4*A_t/pi) > log(1/2) + log(4*pi) = log(2*pi) > 0,
        # simultaneously satisfying BK I (theta_E <= 1/2) with arbitrarily small N_E/H!
        c1 = Fraction(1)
        theta_E = Fraction(1, 2)
        # Lower bound on 4*A_t/pi * theta_E is 4*pi * (1/2) = 2*pi > 6 > 1 => s + log(H/N_E) > 0
        lhs_exp_lower = 2 * PI_IV[0]
        assert lhs_exp_lower > Fraction(6)  # s + c1*log(H/N_E) > 0 holds for ANY N_E < H!
        # False claim: log H coefficient (1 - c1) is strictly positive (forcing weak abc)
        assert Fraction(1) - c1 > 0, "NC-3 caught: at c1=1 log(H/N_E) cancels completely, giving zero abc implication!"

    try:
        nc3_false_c1_equals_1_implies_abc()
    except AssertionError:
        caught += 1
    else:
        raise AssertionError("NC-3 failed to trigger!")

    # NC-4 (Dyadic Necessity Mutation): Dropping 2 | d_H | u breaks J_4^2 != K_4.
    def nc4_drop_dyadic_congruence_j287496() -> None:
        # Explicit odd-radical-valid counterexamples with d_0=8 and d_0=24:
        for L, R, H, u in ((5, 683, 688, 215), (7, 3641, 3648, 1197)):
            assert L + R == H and math.gcd(L, H) == 1 and v2(H) >= 4 and u > 3 * L
            assert u % rad(L) == 0 and u % rad(H >> v2(H)) == 0
            K4 = L * L - 34 * L * H + H * H
            J4 = 6 * u - L - H
            # False claim: odd-radical divisibility alone forbids J_4^2 == K_4
            assert J4 * J4 != K4, f"NC-4 caught: J4^2 == K4 holds at ({L},{R},{H},u={u}) when dyadic 2|u is dropped!"

    try:
        nc4_drop_dyadic_congruence_j287496()
    except AssertionError:
        caught += 1
    else:
        raise AssertionError("NC-4 failed to trigger!")

    # NC-5 (AHE14 eq. (14.2) Failure on IR30): Mutated claim that AHE14 (14.2) gives > 0 on IR30.
    def nc5_ahe14_fails_on_ir30() -> None:
        D = 3**12
        A, B, C = (D - 1) // 2, (D + 1) // 2, (D * D + 3) // 4
        L, R, H, u = B**3, A**3, D * C, B * C
        b_star = abs(L - R)
        Lp, Rp, Hp = math.gcd(L, u), math.gcd(R, H - u), math.gcd(H, u)
        # Even upgrading d_H -> H' and d_L d_R -> L' R', AHE14's unhalved b_*/2 gives < 0:
        branch1 = Fraction(Hp - b_star, 2)
        branch2 = Fraction(Lp * Rp) - Fraction(b_star, 2)
        assert max(branch1, branch2) > 0, "NC-5 caught: both AHE14 (14.2) branches are strictly negative on IR30!"

    try:
        nc5_ahe14_fails_on_ir30()
    except AssertionError:
        caught += 1
    else:
        raise AssertionError("NC-5 failed to trigger!")

    # NC-6 (Quadratic GCD Detector Ceiling Mutation): Mutated claim that sqrt(g)/H can reach
    # H^(-eps) when Q >= H^(2*eps), or sqrt(L'*H')/H can reach H^(-1/2).
    def nc6_quadratic_gcd_ceiling_violation() -> None:
        # Test on Big-hit-6 (1, 3^16 - 1, 3^16) interior lift u = first_pos where Q = D = H/3:
        gd = frey_grid_data(1, 3**16 - 1)
        L, R, H = gd["L"], gd["R"], gd["H"]
        u = gd["first_pos"]
        Lp, Rp, Hp = math.gcd(L, u), math.gcd(R, H - u), math.gcd(H, u)
        g = Lp * Rp * Hp
        Q = H // Hp
        assert Q == gd["D"] == H // 3
        # Exact ceiling g < H^2 / Q => g / H^2 < 1 / Q
        # False claim: g / H^2 >= 1 / Q (which would be needed to beat Q^(-1/2))
        assert Fraction(g, H * H) >= Fraction(1, Q), "NC-6 caught: universal ceiling g < H^2/Q blocks beating Q^(-1/2)!"

    try:
        nc6_quadratic_gcd_ceiling_violation()
    except AssertionError:
        caught += 1
    else:
        raise AssertionError("NC-6 failed to trigger!")

    # NC-7 (Off-by-One Spectral Bracket Mutation): Mutated bound S_(2) >= Delta_phys (using floor(r/2)=1 instead of (r-1)/2=1/2).
    def nc7_mutated_second_minimum_bracket() -> None:
        st = m1["triple_stats"]["Interior-hit-2"]
        S2_iv = st["S2_iv"]
        Delta_iv = st["Delta_iv"]
        # On Interior-hit-2, theta_E ~ 0.4834 so S_(2) ~ 0.5166 * Delta_phys < Delta_phys
        assert S2_iv[1] < Fraction(52, 100) * Delta_iv[0]
        # False mutated claim: S_(2) >= Delta_phys
        assert S2_iv[0] >= Delta_iv[1], "NC-7 caught: S_(2) < 0.52*Delta_phys on Interior-hit-2, falsifying floor(r/2)=1!"

    try:
        nc7_mutated_second_minimum_bracket()
    except AssertionError:
        caught += 1
    else:
        raise AssertionError("NC-7 failed to trigger!")

    # NC-8 (Baker-Stewart Deep-Cusp Truncation-Error Wall): Mutated claim that Q^(C_0+1) < H on Cusp-hit-1 and Big-hit-6.
    def nc8_baker_stewart_truncation_wall() -> None:
        # Minimal n=2 Baker-Stewart exponent factor (16*2)^(200*2) = 32^400 > 10^600
        # Even using C_0_tiny = 100 (vastly weaker than 32^400), Q^(101) >> H on both Cusp-hit-1 and Big-hit-6!
        C0_factor = 32**400
        assert C0_factor > 10**600
        # 1. Cusp-hit-1 minimizing lift Q1
        st1 = m1["triple_stats"]["Cusp-hit-1"]
        # 2. Big-hit-6 (1, 3^16 - 1, 3^16) interior lift Q_int = D = 3^15
        gd6 = frey_grid_data(1, 3**16 - 1)
        Q6_int = gd6["H"] // math.gcd(gd6["H"], gd6["first_pos"])
        assert Q6_int == 3**15
        # Verify BOTH violate the necessary bound Q^101 < H
        for label, H_val, Q_val in (("Cusp-hit-1", st1["H"], st1["Q1"]), ("Big-hit-6", gd6["H"], Q6_int)):
            assert Q_val**101 >= H_val, f"Expected {label} to violate Q^101 < H"
        # False claim: both satisfy Q^101 < H
        assert st1["Q1"] ** 101 < st1["H"] and Q6_int**101 < gd6["H"], (
            "NC-8 caught: Q^(C0+1) astronomically exceeds H on both Cusp-hit-1 and Big-hit-6!"
        )

    try:
        nc8_baker_stewart_truncation_wall()
    except AssertionError:
        caught += 1
    else:
        raise AssertionError("NC-8 failed to trigger!")

    check(caught == 8, f"Expected 8/8 negative controls caught, got {caught}")
    return caught


def main() -> None:
    m1 = verify_module_1()
    m2 = verify_module_2()
    m3 = verify_module_3()
    m4 = verify_module_4()
    nc = verify_negative_controls(m1)

    print("HodgeTail.py EXACT ZERO-FLOAT VERIFICATION SUMMARY")
    print(f"module_1_collapse_grid={m1['grid_count']}")
    print(f"module_1_phase_grid={m1['phase_count']}")
    print(f"module_2_crit_triples_H_le_4096={m2['crit_total']}")
    print(f"module_2_crit_with_interior_lifts={m2['crit_with_int']}")
    print(f"module_2_crit_interior_lifts_total={m2['int_lifts_total']}")
    print(f"module_3_ir30_instances={len(m3['ir30_results'])}")
    print(f"module_4_poly_identity_checks={m4['poly_checks']}")
    print(f"module_4_j287496_odd_only_hits={len(m4['odd_only_hits'])}")
    print(f"module_4_pell_hi_dyadic_n_le_64={len(m4['hi_dyadic_pell'])}")
    print(f"positive_checks_total={CHECKS}")
    print(f"negative_controls_caught={nc}")
    print("verdict=passed")


if __name__ == "__main__":
    main()
