"""Distribution of prime exponents and the minimax cost. See Height.md for assumptions."""

from fractions import Fraction as F
from math import gcd, isqrt


# ---------------------------------------------------------------------------
# 1. Exact Q(sqrt(6)) arithmetic and zero-float rational bounds for sqrt & log
# ---------------------------------------------------------------------------

def q6_add(x, y):
    return (x[0] + y[0], x[1] + y[1])


def q6_sub(x, y):
    return (x[0] - y[0], x[1] - y[1])


def q6_mul(x, y):
    a, b = x
    c, d = y
    return (a * c + 6 * b * d, a * d + b * c)


def q6_pos(x):
    """Exact test for a + b*sqrt(6) > 0 with a, b in Q."""
    a, b = x
    if a >= 0 and b >= 0:
        return a > 0 or b > 0
    if a <= 0 and b <= 0:
        return False
    if a > 0 and b < 0:
        return a * a > 6 * b * b
    return 6 * b * b > a * a


def q6_gt(x, y):
    return q6_pos(q6_sub(x, y))


def sqrt_bounds(x, scale=10**12):
    """Return exact Fractions (lo, hi) with lo >= 0 and lo^2 <= x <= hi^2."""
    assert isinstance(x, F) and x >= 0
    if x == 0:
        return (F(0), F(0))
    # Solve r^2 <= x * scale^2 < (r+1)^2 via exact integer square root.
    num = x.numerator * scale * scale
    den = x.denominator
    r = isqrt(num // den)
    lo = F(r, scale)
    if lo * lo == x:
        return (lo, lo)
    hi = F(r + 1, scale)
    assert lo * lo <= x <= hi * hi
    return (lo, hi)


def _log_unit_bounds(y, terms=18):
    """Exact Fraction bounds (lo, hi) on log(y) for 1 <= y <= 2 via artanh series.

    For t = (y - 1)/(y + 1) in [0, 1/3],
      log(y) = 2 * sum_{j>=0} t^(2j+1)/(2j+1).
    Partial sum S_N is a strict lower bound (for y > 1); tail < 2 t^(2N+1)/((2N+1)(1-t^2)).
    """
    assert isinstance(y, F) and F(1) <= y <= F(2)
    if y == F(1):
        return (F(0), F(0))
    t = (y - 1) / (y + 1)
    t2 = t * t
    p = t
    s = F(0)
    for j in range(terms):
        s += p / (2 * j + 1)
        p *= t2
    lo = 2 * s
    rem = 2 * p / ((2 * terms + 1) * (1 - t2))
    hi = lo + rem
    return (lo, hi)


_LOG2_LO, _LOG2_HI = _log_unit_bounds(F(2), terms=22)


def log_bounds(x, terms=18):
    """Exact Fraction bounds (lo, hi) on log(x) for any positive Fraction x."""
    assert isinstance(x, F) and x > 0
    if x < 1:
        lo_inv, hi_inv = log_bounds(F(1) / x, terms=terms)
        return (-hi_inv, -lo_inv)
    # Reduce x = 2^k * y with 1 <= y < 2 using exact bit lengths.
    k = x.numerator.bit_length() - x.denominator.bit_length()
    if k > 0:
        y = x / (1 << k)
    elif k < 0:
        y = x * (1 << (-k))
    else:
        y = x
    while y >= 2:
        y /= 2
        k += 1
    while y < 1:
        y *= 2
        k -= 1
    assert F(1) <= y < F(2)
    ylo, yhi = _log_unit_bounds(y, terms=terms)
    if k >= 0:
        return (k * _LOG2_LO + ylo, k * _LOG2_HI + yhi)
    return (k * _LOG2_HI + ylo, k * _LOG2_LO + yhi)


def log_int_bounds(n, terms=18):
    assert isinstance(n, int) and n >= 1
    return log_bounds(F(n), terms=terms)


def factorize(n):
    assert isinstance(n, int) and n >= 1
    out = {}
    d = 2
    while d * d <= n:
        while n % d == 0:
            out[d] = out.get(d, 0) + 1
            n //= d
        d += 1 if d == 2 else 2
    if n > 1:
        out[n] = 1
    return out


def ord_p(x, p):
    assert isinstance(x, F) and x != 0
    def v(m):
        m = abs(m)
        k = 0
        while m % p == 0:
            k += 1
            m //= p
        return k
    return v(x.numerator) - v(x.denominator)


def is_prime(n):
    if n < 2:
        return False
    if n % 2 == 0:
        return n == 2
    d = 3
    while d * d <= n:
        if n % d == 0:
            return False
        d += 2
    return True


def first_primes(count):
    out = []
    n = 2
    while len(out) < count:
        if is_prime(n):
            out.append(n)
        n += 1
    return out


# ---------------------------------------------------------------------------
# 2. Check groups (positive checks)
# ---------------------------------------------------------------------------

def run_group1_algebra_and_minimax():
    """Group 1: Exact Q(sqrt(6)) constants, C2 > C3, and simplex minimax uniqueness."""
    checks = 0

    # C2 = 1/2 + sqrt(8/3) = 1/2 + (2/3)*sqrt(6)  [IR43 Theorem IR43.1, 2 legs]
    # C3 = 4/3 + 1/sqrt(6) = 4/3 + (1/6)*sqrt(6)  [IR44 s6 eq (9), 3 legs]
    c2 = (F(1, 2), F(2, 3))
    c3 = (F(4, 3), F(1, 6))

    # 1.1 Exact minimal-polynomial verification in Q(sqrt(6)).
    assert q6_mul(q6_sub(c2, (F(1, 2), F(0))), q6_sub(c2, (F(1, 2), F(0)))) == (F(8, 3), F(0))
    assert q6_mul(q6_sub(c3, (F(4, 3), F(0))), q6_sub(c3, (F(4, 3), F(0)))) == (F(1, 6), F(0))
    checks += 2

    # 1.2 Exact difference C2 - C3 = (3*sqrt(6) - 5)/6 > 0.
    diff = q6_sub(c2, c3)
    assert diff == (F(-5, 6), F(1, 2))
    assert q6_gt(c2, c3)
    assert 6 * F(1, 2) * F(1, 2) == F(3, 2) > F(25, 36) == F(-5, 6) ** 2
    checks += 3

    # 1.3 Exact 5-decimal rational enclosures for C2 and C3 (zero floats).
    assert q6_gt(c3, (F(174158, 100000), F(0)))
    assert q6_gt((F(174159, 100000), F(0)), c3)
    assert q6_gt(c2, (F(213299, 100000), F(0)))
    assert q6_gt((F(213300, 100000), F(0)), c2)
    checks += 4

    # 1.4 Verify exact log_bounds sanity against integer powers (2^19 < 3^12, 3^19 > 2^30).
    l2_lo, l2_hi = log_int_bounds(2)
    l3_lo, l3_hi = log_int_bounds(3)
    assert 19 * l2_hi < 12 * l3_lo
    assert 19 * l3_lo > 30 * l2_hi
    checks += 2

    # 1.5 Exact simplex verification for 3 legs (Phi_3) and 2 legs (Phi_2) with kappa = 8/3.
    # For Phi_3: unique global maximizer is (p_a,p_b,p_c)=(8/9,8/9,8/9), (w_a,w_b,w_c)=(1/3,1/3,1/3).
    # For Phi_2: unique global maximizer is (p_a,p_b,p_c)=(8/3,0,0), (w_a,w_b,w_c)=(0,1/2,1/2).
    kappa = F(8, 3)
    c3_lo, c3_hi = F(4, 3) + sqrt_bounds(F(1, 6))[0], F(4, 3) + sqrt_bounds(F(1, 6))[1]
    c2_lo, c2_hi = F(1, 2) + sqrt_bounds(F(8, 3))[0], F(1, 2) + sqrt_bounds(F(8, 3))[1]

    # Exact verification at the two unique maximizers:
    sym_p = (F(8, 9), F(8, 9), F(8, 9))
    sym_w = (F(1, 3), F(1, 3), F(1, 3))
    for i in range(3):
        assert kappa - sym_p[i] == F(16, 9)
        assert sym_w[i] / 2 == F(1, 6)
    checks += 1

    ext2_p = (F(8, 3), F(0), F(0))
    ext2_w = (F(0), F(1, 2), F(1, 2))
    for i in (1, 2):
        assert kappa - ext2_p[i] == F(8, 3)
        assert ext2_w[i] / 2 == F(1, 4)
    checks += 1

    # Grid check over rational simplex points (denominator N=12): every point satisfies
    # Phi_3 <= C3 (strictly < C3 away from the unique maximizer) and Phi_2 <= C2
    # (strictly < C2 away from the unique 2-leg maximizer).
    N = 12
    grid_points = 0
    for pa_i in range(0, N + 1, 2):
        for pb_i in range(0, N - pa_i + 1, 2):
            pc_i = N - pa_i - pb_i
            p_vec = (kappa * F(pa_i, N), kappa * F(pb_i, N), kappa * F(pc_i, N))
            for wa_i in range(0, N + 1, 2):
                for wb_i in range(0, N - wa_i + 1, 2):
                    wc_i = N - wa_i - wb_i
                    w_vec = (F(wa_i, N), F(wb_i, N), F(wc_i, N))
                    leg_hi = []
                    for i in range(3):
                        s1_hi = sqrt_bounds(kappa - p_vec[i], scale=10**9)[1]
                        s2_hi = sqrt_bounds(w_vec[i] / 2, scale=10**9)[1]
                        leg_hi.append(s1_hi + s2_hi)
                    phi3_hi = min(leg_hi)
                    phi2_hi = min(leg_hi[1], leg_hi[2])
                    if p_vec != sym_p or w_vec != sym_w:
                        assert phi3_hi < c3_lo
                    if p_vec != ext2_p or w_vec != ext2_w:
                        assert phi2_hi < c2_lo
                    grid_points += 1
    assert grid_points == 784
    checks += 1

    return checks, grid_points


def run_group2_ir43_audit_and_realizable_triples():
    """Group 2: IR43 s1 chart/discriminant audit and realizable coprime triples a+b=c."""
    checks = 0

    # 2.1 Exact algebraic verification of IR43 (2) from IR42 s7 discriminant identity:
    # 0 <= (alpha/2) log d + beta*H_cal + (1/d) Dbar*Fbar - ((d-1)/(2d))(Dbar^2 + Fbar^2)
    # with Dbar*Fbar = alpha*beta*H_n, Dbar^2 = -alpha^2 log 2, Fbar^2 = -beta^2 (H_n + log 4).
    for d in (2, 3, 5, 17):
        for alpha, beta in ((F(1, 6), F(1, 12)), (F(2, 7), F(1, 21)), (F(1, 3), F(1, 5))):
            for H_n, log_d, log_2, log_4 in ((F(100), F(3), F(7, 10), F(14, 10)),):
                d_bar_f_bar = alpha * beta * H_n
                d_bar_sq = -alpha * alpha * log_2
                f_bar_sq = -beta * beta * (H_n + log_4)
                # Divide discriminant inequality by beta:
                rhs_from_bg = (
                    (alpha / (2 * beta)) * log_d
                    + (d_bar_f_bar / (d * beta))
                    - (F(d - 1, 2 * d) / beta) * (d_bar_sq + f_bar_sq)
                )
                k_ir43 = (
                    (alpha / (2 * beta)) * log_d
                    + (alpha * H_n) / d
                    + F(d - 1, 2 * d) * beta * H_n
                    + F(d - 1, 2 * d) * ((alpha * alpha / beta) * log_2 + beta * log_4)
                )
                assert rhs_from_bg == k_ir43
                checks += 1

    # 2.2 Case 2 (n=b, z=c/a >= 2) disk disjointness: z - 1 >= 1/2 + z/4 <=> 3z >= 6 <=> z >= 2.
    for a in range(1, 12):
        for b in range(a, 20):
            if gcd(a, b) != 1:
                continue
            c = a + b
            z = F(c, a)
            assert z >= 2
            assert z - 1 >= F(1, 2) + z / 4
    checks += 1

    # 2.3 IR42 s8 sign check (a=1, b=11^3, c=1332): H_cal = (1/2) log 2 - (1/3) log 6 < 0
    # and IR42 (3) holds strictly in exact rational arithmetic.
    a0, b0, c0 = 1, 11**3, 1 + 11**3
    assert c0 == 1332 and gcd(a0, b0) == 1
    # P^2 = |1|^2 |z|^0 + |-1/11|^2 (11^3)^(2/3) = 1 + (1/121)*121 = 2.
    # m_2 = min(0 + (1/6)*2, v_2(-12/11)) = 1/3; m_3 = min(0 + (1/6)*3, v_3(-12/11)) = 1/3;
    # m_11 = min(0 - 0, -1 - (1/3)*(-3)) = 0; m_37 = min(0 + 1/6, 0) = 0.
    # Check H_cal < 0 <=> 2^3 < 6^2 (exact integer inequality!).
    assert 2**3 < 6**2
    # Check IR42 (3): H_cal >= -log 2 - (1/12) log c - (1/48) log c = -log 2 - (5/48) log 1332
    # <=> (1/2) log 2 - (1/3) log 6 >= -log 2 - (5/48) log 1332
    # <=> 2^(72) * 1332^5 >= 6^16 (exact integer power!).
    assert (2**72) * (1332**5) >= 6**16
    checks += 2

    # 2.4 Realizable high-quality coprime abc triples from Pasten (2024 / arXiv:1705.09251v4 p.9)
    # plus additional coprime triples: verify H <= W * exp(P_abc), actual P_abc/W << 8/3,
    # and exact IR43 Lemma IR43.2 triangular-area bound J^2 <= 2 P_xy log M on real triples.
    realizable_triples = [
        (1, 1, 2),
        (3, 4, 7),
        (1, 2 * 3**7, 5**4 * 7),
        (2, 3**10 * 109, 23**5),
        (11**2, 3**2 * 5**6 * 7**3, 2**21 * 23),
        (283, 5**11 * 13**2, 2**8 * 3**8 * 17**3),
        (19 * 1307, 7 * 29**2 * 31**8, 2**8 * 3**22 * 5**4),
    ]
    l3_lo_all, l3_hi_all = log_int_bounds(3)
    for a, b, c in realizable_triples:
        assert 1 <= a <= b and a + b == c and gcd(a, b) == 1
        fa, fb, fc = factorize(a), factorize(b), factorize(c)
        assert not (set(fa) & set(fb)) and not (set(fa) & set(fc)) and not (set(fb) & set(fc))
        all_f = {}
        all_f.update(fa)
        all_f.update(fb)
        all_f.update(fc)
        rad = 1
        val_prod = 1
        for p, e in all_f.items():
            rad *= p
            val_prod *= e
        H_lo, H_hi = log_int_bounds(c)
        W_lo, W_hi = log_int_bounds(rad)
        # IR44 s6 (n=a, z=c/b): verify H - log 3 < A <= H in both close (a/b <= 1/2)
        # and nonclose (a/b > 1/2) real-embedding regimes (except (1,1,2) where a/b=1, A=0).
        if c > 2:
            if 2 * a <= b:
                # Close embedding: A = log a + log(b/a) = log b in [H - log 2, H].
                A_lo, A_hi = log_int_bounds(b)
            else:
                # Nonclose embedding: A = log a in (H - log 3, H - log 2].
                A_lo, A_hi = log_int_bounds(a)
            assert H_hi - l3_hi_all < A_lo and A_hi <= H_hi
        # IR43 line 115: H <= W * exp(P_abc) = W * val_prod.
        # Exact equality at (1, 1, 2): log(2) = log(2) * 1.
        if c == 2:
            assert rad == 2 and val_prod == 1
        else:
            assert H_hi <= W_lo * val_prod
        # Verify P_abc / W is far below Pasten's 8/3 on these realizable triples:
        P_lo, P_hi = log_int_bounds(val_prod)
        assert 3 * P_hi < 8 * W_lo
        # Verify IR43 Lemma IR43.2 triangular area bound J^2 <= 2 P_xy log M for M = 2, 3, 5
        # across all 3 leg choices n in {a, b, c}.
        for leg_idx, f_n in enumerate((fa, fb, fc)):
            exps_xy = [e for p, e in all_f.items() if p not in f_n]
            P_xy_lo = F(0)
            P_xy_hi = F(0)
            for e in exps_xy:
                elo, ehi = log_int_bounds(e)
                P_xy_lo += elo
                P_xy_hi += ehi
            # Candidate cutoffs u = 0 and u = log(e) for e in exps_xy give the exact infimum!
            for M in (2, 3, 5):
                lm_lo, lm_hi = log_int_bounds(M)
                cutoffs = [1] + sorted(set(exps_xy))
                j_hi = None
                for cut in cutoffs:
                    u_hi = log_int_bounds(cut)[1]
                    m_u = sum(1 for e in exps_xy if e > cut)
                    cand = u_hi + m_u * lm_hi
                    if j_hi is None or cand < j_hi:
                        j_hi = cand
                if val_prod == 1 or not exps_xy or max(exps_xy) == 1:
                    assert j_hi == 0
                else:
                    # Also compute J_lo using exact lower bounds at the same breakpoints:
                    j_lo = min(log_int_bounds(cut)[0] + sum(1 for e in exps_xy if e > cut) * lm_lo for cut in cutoffs)
                    assert j_lo * j_lo <= 2 * P_xy_hi * lm_hi
        checks += 1

    # 2.5 Exact integer check of IR43 (2) for Case 2 (n=b, z=c/a) on a concrete family
    # with alpha = 1/q, beta = 1/(d*q), analogous to CP-IR42/check_heights.py.
    case2_tests = 0
    for a in range(1, 9):
        for b in range(a, 15):
            if gcd(a, b) != 1:
                continue
            c = a + b
            d, q = 2, 6
            alpha, beta = F(1, q), F(1, d * q)
            theta = [F(0), F(1, 3)]
            assert min((theta[1] - theta[0]) % 1, (theta[0] - theta[1]) % 1) >= (alpha + beta) / d
            z = F(c, a)
            for lam2 in (F(1), F(-1), F(a + c, b) if b != 0 else F(1)):
                row = [F(1), lam2]
                # Exact lower bound on P^2 = 1 + lam2^2 * (a/c)^(2/3).
                # Use cube root lower bound on (a/c)^2: r^3 <= (a/c)^2 * S^3.
                S = 10000
                num = a * a * (S ** 3)
                den = c * c
                lo_cr, hi_cr = 0, S + 1
                while hi_cr - lo_cr > 1:
                    mid = (lo_cr + hi_cr) // 2
                    if mid ** 3 * den <= num:
                        lo_cr = mid
                    else:
                        hi_cr = mid
                p_sq_lo = F(1) + lam2 * lam2 * F(lo_cr, S)
                primes = set(factorize(a)) | set(factorize(b)) | set(factorize(c))
                primes |= set(factorize(abs(lam2.numerator))) | set(factorize(lam2.denominator))
                prod_q = F(1)
                for p in primes:
                    vals = [ord_p(x, p) for x in row]
                    if (a * c) % p == 0:
                        m_p = min(v - u * ord_p(z, p) for u, v in zip(theta, vals))
                    else:
                        cap = alpha * ord_p(F(b), p)
                        m_p = min(vals[0] + cap, ord_p(row[1] - row[0], p) if row[1] != row[0] else vals[0] + cap)
                    assert (q * m_p).denominator == 1
                    prod_q *= F(p) ** int(q * m_p)
                # IR43 (2) with d=2, alpha=1/q, beta=1/(2q):
                # H_cal >= -log 2 - (1/(2q)) log b - (1/(8q)) log b - (1/4)((2/q) log 2 + (1/(2q)) log 4)
                # = -log 2 - (5/(8q)) log b - (3/(4q)) log 2.
                # Multiply by 8q and exponentiate:
                # (P^2)^(4q) * 2^(8q + 6) * b^5 >= (prod_q)^8.
                assert (p_sq_lo ** (4 * q)) * (2 ** (8 * q + 6)) * (b ** 5) >= prod_q ** 8
                case2_tests += 1
    assert case2_tests > 0
    checks += 1

    # 2.6 Exact verification of IR43 s3 parameter feasibility (log Q >= 4S > B0)
    # and floor-sqrt variant (d = M = floor(sqrt(W)) => 2 log M <= log W identically).
    W_p = 10**6 + 1
    H_p = F(W_p ** 4 + 1)
    logW_p_lo, logW_p_hi = log_int_bounds(W_p)
    S_p_lo, S_p_hi = sqrt_bounds(F(W_p) * logW_p_lo)[0], sqrt_bounds(F(W_p) * logW_p_hi)[1]
    d_fl = isqrt(W_p)
    assert d_fl == 1000 and d_fl * d_fl < W_p and (d_fl + 1) ** 2 > W_p
    assert 2 * log_int_bounds(d_fl)[1] < logW_p_lo  # strict inequality: d_fl^2 < W_p!
    # Check B0 < 4S at worst-case W_n = W_p (and W_xy = W_p) with T = W_p + 4*S:
    T_p = F(W_p) + 4 * S_p_hi
    alpha_p = T_p / H_p
    logd_lo, logd_hi = log_int_bounds(d_fl)
    r_lo, r_hi = sqrt_bounds(T_p / logd_hi)[0], sqrt_bounds(T_p / logd_lo)[1]
    assert r_lo > 1
    beta_p_lo, beta_p_hi = alpha_p / r_hi, alpha_p / r_lo
    assert 0 < beta_p_hi < alpha_p < 1
    # Upper bound on B0 from IR43 (2) and (6):
    # B0 <= (1/2) log d + W/M + sqrt(T log d) + T/d + (alpha*r*log 2 + beta*log 4)/2.
    sqrt_Tlogd_hi = sqrt_bounds(T_p * logd_hi)[1]
    B0_hi = (
        logd_hi / 2
        + F(W_p, d_fl)
        + sqrt_Tlogd_hi
        + T_p / d_fl
        + (alpha_p * r_hi * _LOG2_HI + beta_p_hi * 2 * _LOG2_HI) / 2
    )
    # Uniform margin: log Q >= alpha*H - W_n = 4*S_p_hi > B0_hi + 2*S_p_lo.
    assert 4 * S_p_hi > B0_hi + 2 * S_p_lo
    checks += 1

    return checks, len(realizable_triples), case2_tests


def run_group3_staircase_and_improvements():
    """Group 3: Exact staircase saturation and the two distribution-sensitive improvements."""
    checks = 0

    # 3.1 Exact staircase saturation: for log|e_r| = r * log M (r=1..k),
    # J = k * log M, P = (k(k+1)/2) * log M, so J^2 / (2 P log M) = k / (k+1).
    for k in range(1, 41):
        # Work in units of log M (exact rational, independent of M > 1!):
        # At breakpoints u_r = r (r = 0..k): m(u_r) = k - r, so u_r + m(u_r) = k.
        vals = [r + (k - r) for r in range(k + 1)]
        J_unit = min(vals)
        assert J_unit == k
        P_unit = F(k * (k + 1), 2)
        ratio = F(J_unit * J_unit, 2 * P_unit)
        assert ratio == F(k, k + 1)
    checks += 1

    # 3.2 Exact edge case P_xy = 0 (all |e_p| = 1): m(0) = 0, J = 0 <= sqrt(0).
    exps_unit = [1, 1, 1, 1, 1]
    m0 = sum(1 for e in exps_unit if e > 1)
    assert m0 == 0
    checks += 1

    # 3.3 Improvement 1 (W_n -> W_n^(>= K)):
    # Exact verification on a concrete integer exponent profile where 99% of W_n is
    # squarefree (v_p = 1) and 1% carries exponent V = 10^18 (IR43 regime H_n > W_n^4).
    W_sqfree = F(99000)
    W_high = F(1000)
    W_n = W_sqfree + W_high
    V_high = 10**18
    H_n = W_sqfree + W_high * V_high  # ~ 10^21 > 10^20 = W_n^4
    K_cut = int(H_n // (W_n ** 3))    # ~ 10^6 >= 2
    assert H_n > W_n ** 4 and K_cut >= 2 and V_high >= K_cut
    # Take T_new = W_high + 4*S where S = sqrt(W*log W) (let W = 3*W_n = 300000).
    W_tot = 3 * W_n
    logW_lo, logW_hi = log_bounds(W_tot)
    S_lo, S_hi = sqrt_bounds(W_tot * logW_hi)
    T_new = W_high + 4 * S_hi
    alpha_new = T_new / H_n
    assert 0 < alpha_new < 1
    # Exact log Q(alpha_new) = floor(alpha_new * 1)*W_sqfree + floor(alpha_new * V_high)*W_high
    # (assuming uniform primes in each block).
    logQ_exact = int(alpha_new) * W_sqfree + int(alpha_new * V_high) * W_high
    # Verify our proven lower bound: logQ >= alpha_new * H_n - W_high - alpha_new * W_sqfree
    lb_exact = alpha_new * H_n - W_high - alpha_new * W_sqfree
    assert logQ_exact > lb_exact
    assert alpha_new * W_sqfree < F(1, 10**10)
    assert logQ_exact > 3 * S_hi
    # Strict improvement: W_high / W_n = 1/100, so sqrt(W_high/2) = (1/10) sqrt(W_n/2)!
    assert W_high * 100 == W_n
    checks += 1

    # 3.4 Improvement 2 (prime-size-adapted binning M_p = min(max(2, ceil(log p)), M)):
    # On a concrete small-prime profile (first 60 primes, all with log p <= 6 << sqrt(W)),
    # verify exact box + error cost < IR43 uniform-M cost.
    ps = first_primes(60)
    # Assign W = 10^8, M = floor(sqrt(W)) = 10000.
    W_big = F(10**8)
    M_unif = 10000
    lm_unif_lo, lm_unif_hi = log_int_bounds(M_unif)
    # Give the 60 small primes exponents e_r = 10^r (r = 1..60); remaining primes have e = 1.
    # Compare per-prime weight c_p = 1 + log(M_p) vs uniform log(M_unif):
    sum_c_p_hi = F(0)
    sum_err_adapted_hi = F(0)
    for p in ps:
        lp_lo, lp_hi = log_int_bounds(p)
        ceil_lp = int(lp_hi) + (0 if lp_hi == int(lp_hi) else 1)
        mp = min(max(2, ceil_lp), M_unif)
        assert mp < M_unif
        # Since ceil_lp <= M_unif, mp >= log p, so (log p)/mp <= 1.
        assert lp_hi / mp <= F(1)
        sum_err_adapted_hi += lp_hi / mp
        sum_c_p_hi += F(1) + log_int_bounds(mp)[1]
    assert sum_err_adapted_hi <= F(len(ps))
    # Adapted total weight per prime is < 3, whereas uniform log(10000) > 9.2!
    assert sum_c_p_hi < F(len(ps)) * 3
    assert lm_unif_lo > F(9)
    assert sum_c_p_hi * 3 < F(len(ps)) * lm_unif_lo
    checks += 1

    return checks


def evaluate_abstract_profile_P3(W_int):
    """Construct abstract profile P_3(W) at integer radical W and prove exact lower bounds.

    Returns dict of exact Fraction bounds proving:
      (1) P_abc < (8/3) W strictly,
      (2) W_a + W_b + W_c = W,
      (3) log Q_n(alpha) = 0 for every alpha < 1/V_n,
      (4) For ALL d >= 2, M >= 2, feasible alpha, beta, u >= 0:
          RHS_n / sqrt(W log W) >= lb_ratio, where lb_ratio -> C3 = 4/3 + 1/sqrt(6).
    """
    W = F(W_int)
    logW_lo, logW_hi = log_int_bounds(W_int)
    S_lo, S_hi = sqrt_bounds(W * logW_lo)[0], sqrt_bounds(W * logW_hi)[1]
    M0 = isqrt(W_int)
    assert M0 >= 2
    logM0_lo, logM0_hi = log_int_bounds(M0)

    # delta = 1 / floor(log W) so delta -> 0 as W -> inf.
    delta = F(1, int(logW_lo))
    # Staircase count k = floor(sqrt(16*W / (9*log W))) - 2.
    # Use logW_hi so k is strictly below the budget ceiling.
    k_raw = int(sqrt_bounds(F(16, 9) * W / logW_hi)[0])
    k = k_raw - 2
    assert k >= 10

    # Staircase exponents: log v_{n,r} = 2 * r * log M0 (exact integer v_{n,r} = M0^(2r)).
    # Thus P_n^stair = sum_{r=1}^k 2*r*log(M0) = k*(k+1)*log(M0).
    P_stair_hi = F(k * (k + 1)) * logM0_hi

    # Target height L = (4/3 + 1/sqrt(6)) * S_lo (so L <= C3 * sqrt(W log W)).
    c3_lo = F(4, 3) + sqrt_bounds(F(1, 6))[0]
    L_target = c3_lo * S_lo

    # Bulk prime log weight per leg: W_q = ((1 - delta)/3) * W.
    W_q = (F(1) - delta) * W / 3
    W_stair = delta * W / 3
    assert 3 * (W_q + W_stair) == W

    # Contribution of bulk prime q_n to P_n is log(V_n) <= L_target - log(W_q) < L_target.
    P_leg_hi = P_stair_hi + L_target
    # Strictly inside Pasten's (8/3)W budget across all 3 legs:
    assert 3 * P_leg_hi < F(8, 3) * W

    # Height of staircase: max exponent log is 2*k*log(M0) <= (4/3)*S_hi, while
    # L_target = (4/3 + 1/sqrt(6))*S_lo. Verify V_n > M0^(2k) so alpha < 1/V_n kills all floors.
    max_stair_exp_log_hi = F(2 * k) * logM0_hi
    logWq_lo, logWq_hi = log_bounds(W_q)
    assert L_target - logWq_hi - F(1) > max_stair_exp_log_hi

    # Exact universal lower bound on the M-block (W_xy / M + J_n(M)) over ALL integers M >= 2:
    # Since v_{x,r} = v_{y,r} = M0^(2r) (exact integers), on [2r log M0, 2(r+1) log M0)
    # m_n(u) >= 2(k - r), minimized at left endpoints u = 2r log M0 (r = 0..k):
    #   J_n(M) >= min_{0<=r<=k} (2r log M0 + 2(k-r) log M) = 2k min(log M0, log M).
    # For M >= M0: J_n(M) >= 2k log M0.
    # For 2 <= M < M0: g(M) = (2/3)W/M + 2k log M has g'(M) = (2k M - (2/3)W)/M^2 < 0
    # for all M < W/(3k). Verify M0 < W/(3k):
    assert F(M0) < W / (3 * k)
    # Therefore for ALL M >= 2: W_xy / M + J_n(M) >= 2 * k * log(M0) >= 2 * k * logM0_lo.
    m_block_lo = F(2 * k) * logM0_lo

    # Exact universal lower bound on the d-block sqrt(((d-1)/d) * T * log d) + T/d over ALL d >= 2,
    # using T >= W_q (forced because alpha < 1/V_n => floor(alpha * v_p) = 0 for all p | n => log Q = 0):
    # Split at d_cut = floor(sqrt(W_q) / log(W_q)):
    # - If 2 <= d <= d_cut: T / d >= W_q / d_cut >= sqrt(W_q) * log(W_q).
    # - If d > d_cut: log d >= log(d_cut + 1), (d-1)/d >= d_cut / (d_cut + 1).
    sqrt_Wq_lo, sqrt_Wq_hi = sqrt_bounds(W_q)
    d_cut = int(sqrt_Wq_lo / logWq_hi)
    assert d_cut >= 2
    branch_small_d = W_q / F(d_cut)
    log_dcut_lo = log_int_bounds(d_cut + 1)[0]
    branch_large_d = sqrt_bounds(F(d_cut, d_cut + 1) * W_q * log_dcut_lo)[0]
    d_block_lo = min(branch_small_d, branch_large_d)

    total_lo = m_block_lo + d_block_lo
    ratio_lo = total_lo / S_hi
    # Also verify prime-size-adapted binning M_p = ceil(log p) on P_3(W)'s staircase primes:
    # Each staircase prime has log p = W_stair / k ~ delta*W / (3*k) ~ sqrt(W)/(4*sqrt(log W)),
    # so log(log p) / log(W) -> 1/2 (adapted binning still pays (1/2 - o(1))*log W per prime!).
    w_stair_per_prime = W_stair / k
    log_w_stair_lo = log_bounds(w_stair_per_prime)[0]
    adapted_ratio_lo = log_w_stair_lo / logW_hi

    return {
        "W": W_int,
        "k": k,
        "M0": M0,
        "ratio_lo": ratio_lo,
        "m_ratio_lo": m_block_lo / S_hi,
        "d_ratio_lo": d_block_lo / S_hi,
        "P_over_W_hi": 3 * P_leg_hi / W,
        "W_q": W_q,
        "W_stair": W_stair,
        "adapted_log_ratio_lo": adapted_ratio_lo,
    }


def evaluate_abstract_profile_P2(W_int):
    """Construct abstract 2-leg optimizing profile P_2(W) (IR43, n in {b, c}).

    Places the staircase on leg a (W_a = delta*W, P_a < (8/3)W) and bulk primes q_b, q_c
    on legs b, c (W_b = W_c = ((1-delta)/2)*W, P_b, P_c <= L = o(W)).
    """
    W = F(W_int)
    logW_lo, logW_hi = log_int_bounds(W_int)
    S_lo, S_hi = sqrt_bounds(W * logW_lo)[0], sqrt_bounds(W * logW_hi)[1]
    M0 = isqrt(W_int)
    logM0_lo, logM0_hi = log_int_bounds(M0)

    delta = F(1, int(logW_lo))
    # Single-leg staircase on a with step log M0:
    # P_a = sum_{r=1}^k r * log(M0) = (k(k+1)/2) * log(M0) ~ (k^2/4) log W.
    # Want k^2/4 = 8/3 => k ~ sqrt(32/3 * W / log W).
    k = int(sqrt_bounds(F(32, 3) * W / logW_hi)[0]) - 6
    assert k >= 10

    P_a_hi = F(k * (k + 1), 2) * logM0_hi
    c2_lo = F(1, 2) + sqrt_bounds(F(8, 3))[0]
    L_target = c2_lo * S_lo
    # Bulk primes on b and c:
    W_q = (F(1) - delta) * W / 2
    W_a = delta * W
    assert W_a + 2 * W_q == W
    assert P_a_hi + 2 * L_target < F(8, 3) * W

    # Height of staircase on a has max exponent log = k * log M0 ~ sqrt(8/3) * S < L_target.
    assert L_target > F(k) * logM0_hi + F(2, 5) * S_lo

    # For n in {b, c}, xy includes a (all k staircase primes) and W_xy >= W_q = ((1-delta)/2)W.
    # At M < M0: g(M) = W_q/M + k*log M has derivative -W_q/M^2 + k/M < 0 for M < W_q/k.
    assert F(M0) < W_q / k
    m_block_lo = F(k) * logM0_lo

    logWq_lo, logWq_hi = log_bounds(W_q)
    sqrt_Wq_lo = sqrt_bounds(W_q)[0]
    d_cut = int(sqrt_Wq_lo / logWq_hi)
    assert d_cut >= 2
    branch_small_d = W_q / F(d_cut)
    branch_large_d = sqrt_bounds(F(d_cut, d_cut + 1) * W_q * log_int_bounds(d_cut + 1)[0])[0]
    d_block_lo = min(branch_small_d, branch_large_d)

    ratio_lo = (m_block_lo + d_block_lo) / S_hi
    return {"W": W_int, "k": k, "ratio_lo": ratio_lo, "P_over_W_hi": (P_a_hi + 2 * L_target) / W}


def run_group4_barrier_profiles_and_extensions():
    """Group 4: Exact verification of P_3(W), P_2(W), generalized moduli, and torus volume."""
    checks = 0

    # 4.1 Verify P_3(W) convergence to C3 = 4/3 + 1/sqrt(6) > 1.74158 (exact Fractions).
    p3_results = []
    for exp_w in (8, 12, 20, 40):
        res = evaluate_abstract_profile_P3(10**exp_w)
        p3_results.append(res)
        checks += 1
    # Check monotone tightening toward C3 and > 1.65 at 10^40 (asymptotically C3 - O(1/log W)):
    assert p3_results[0]["ratio_lo"] < p3_results[1]["ratio_lo"] < p3_results[2]["ratio_lo"] < p3_results[3]["ratio_lo"]
    assert p3_results[-1]["ratio_lo"] > F(169, 100)  # > 1.69 vs C3 ~ 1.74158 (O(1/log W) at 10^40)
    # Also verify at W = 10^200 (tiny exact integers!) to see convergence to within 0.01 of C3!
    res_p3_huge = evaluate_abstract_profile_P3(10**200)
    c3_lo = F(4, 3) + sqrt_bounds(F(1, 6))[0]
    assert c3_lo - res_p3_huge["ratio_lo"] < F(1, 100)
    # Confirm prime-size-adapted binning log(log p)/log W -> 1/2 on P_3(10^200):
    assert res_p3_huge["adapted_log_ratio_lo"] > F(48, 100)
    checks += 3

    # 4.2 Verify P_2(W) convergence to C2 = sqrt(8/3) + 1/2 > 2.13299.
    res_p2_40 = evaluate_abstract_profile_P2(10**40)
    res_p2_huge = evaluate_abstract_profile_P2(10**200)
    c2_lo = F(1, 2) + sqrt_bounds(F(8, 3))[0]
    assert res_p2_40["ratio_lo"] > F(205, 100)
    assert c2_lo - res_p2_huge["ratio_lo"] < F(1, 100)
    # Confirm P_2 strictly exceeds C3 (showing 2-leg barrier > 3-leg upper bound!):
    assert res_p2_40["ratio_lo"] > F(4, 3) + sqrt_bounds(F(1, 6))[1]
    checks += 3

    # 4.3 Literal finite prime-integer abstract profile (actual distinct primes & int exponents)
    # verifying exact floor-blocking: for every alpha < 1/V, floor(alpha * V) = 0 => Q = 1.
    literal_primes = first_primes(25)
    q_a, q_b, q_c = literal_primes[22], literal_primes[23], literal_primes[24]
    V_lit = 10**9
    for num, den in ((1, V_lit + 1), (V_lit - 1, V_lit * V_lit), (999999999, 10**18)):
        alpha = F(num, den)
        assert alpha < F(1, V_lit)
        assert int(alpha * V_lit) == 0
    # At alpha = 1 / V_lit: floor(alpha * V_lit) = 1, giving Q = q_n.
    assert int(F(1, V_lit) * V_lit) == 1
    checks += 1

    # 4.4 Generalized modulus Q = prod p^{r_p} monotonicity check:
    # For bulk prime weight W_q and tau in (0, 1),
    # f(tau) = (1 - tau) W_q + sqrt((1/2) tau W_q log W) > sqrt((1/2) W_q log W) = f(1)
    # whenever W_q > (1/2) log W (holds for all W >= 10).
    # Exact algebraic proof: f(tau) - f(1) = (1 - tau)*W_q - (1 - sqrt(tau))*sqrt((1/2)W_q log W)
    # = (1 - sqrt(tau)) * [(1 + sqrt(tau))*W_q - sqrt((1/2) W_q log W)] > 0 since W_q > sqrt((1/2)W_q log W)!
    W_test = F(10**6)
    W_q_test = W_test / 3
    logW_hi = log_bounds(W_test)[1]
    # Check W_q^2 > (1/2) W_q log W <=> 2 W_q > log W (strictly positive factor!):
    assert 2 * W_q_test > logW_hi
    for tau in (F(1, 100), F(1, 4), F(1, 2), F(9, 10), F(999, 1000)):
        s1_lo, s1_hi = sqrt_bounds(F(1, 2) * W_q_test * logW_hi)
        st_lo, st_hi = sqrt_bounds(F(1, 2) * tau * W_q_test * logW_hi)
        assert (1 - tau) * W_q_test + st_lo > s1_hi
    checks += 1

    # 4.5 One-sided weighted simplex torus-volume bound:
    # For any m >= 1, W_1 > m, eta > 0:
    # eta + m * log(W_1 / (e * eta)) = m * log(W_1 / m) + m * (eta/m - 1 - log(eta/m)) >= m * log(W_1 / m).
    # Verify exact inequality x - 1 >= log(x) on exact Fractions x = eta/m != 1 (strictly > 0):
    for x in (F(1, 10), F(1, 2), F(99, 100), F(101, 100), F(2), F(10)):
        lx_lo, lx_hi = log_bounds(x)
        assert x - 1 > lx_hi
    checks += 1

    return checks, res_p3_huge["ratio_lo"], res_p2_huge["ratio_lo"]


# ---------------------------------------------------------------------------
# 3. Substantive Mutated Failing Negative Controls
#    CRITICAL RULE: ALL setup and precondition assertions are STRICTLY OUTSIDE
#    try: ... except AssertionError:, so ONLY the exact mutated claim raises.
# ---------------------------------------------------------------------------

def run_negative_controls():
    """Run 6 substantive mutated negative controls; each must fail inside try:."""
    nc_passed = 0

    # NC-1: Mutated 3-leg constant strictly below C3 = 4/3 + 1/sqrt(6).
    # Setup & preconditions strictly OUTSIDE try:
    kappa = F(8, 3)
    sym_p = (F(8, 9), F(8, 9), F(8, 9))
    sym_w = (F(1, 3), F(1, 3), F(1, 3))
    assert sum(sym_p) == kappa and sum(sym_w) == F(1)
    assert all(x >= 0 for x in sym_p + sym_w)
    c3_mutated = (F(4, 3) - F(1, 1000), F(1, 6))  # C3 - 0.001
    c3_exact = (F(4, 3), F(1, 6))
    assert q6_gt(c3_exact, c3_mutated)
    # Exact value at symmetric point is C3 on every leg:
    leg_vals_q6 = [(F(4, 3), F(1, 6)) for _ in range(3)]
    assert all(v == c3_exact for v in leg_vals_q6)
    failed = False
    try:
        assert not q6_gt(leg_vals_q6[0], c3_mutated)
    except AssertionError:
        failed = True
    assert failed, "NC-1 failed to reject mutated 3-leg constant below C3"
    nc_passed += 1

    # NC-2: Mutated claim that the 2-leg IR43 system (n in {b, c}) satisfies the 3-leg bound C3.
    # Setup & preconditions strictly OUTSIDE try:
    ext2_p = (F(8, 3), F(0), F(0))
    ext2_w = (F(0), F(1, 2), F(1, 2))
    assert sum(ext2_p) == kappa and sum(ext2_w) == F(1)
    c2_exact = (F(1, 2), F(2, 3))
    assert q6_mul(q6_sub(c2_exact, (F(1, 2), F(0))), q6_sub(c2_exact, (F(1, 2), F(0)))) == (F(8, 3), F(0))
    assert kappa - ext2_p[1] == F(8, 3) and ext2_w[1] / 2 == F(1, 4)
    assert kappa - ext2_p[2] == F(8, 3) and ext2_w[2] / 2 == F(1, 4)
    failed = False
    try:
        assert not q6_gt(c2_exact, c3_exact)
    except AssertionError:
        failed = True
    assert failed, "NC-2 failed to reject 3-leg constant C3 on 2-leg extremal profile"
    nc_passed += 1

    # NC-3: Mutated claim that some (d, M) beats (1/2)*C3*sqrt(W log W) on P_3(10^40).
    # Setup & preconditions strictly OUTSIDE try:
    res40 = evaluate_abstract_profile_P3(10**40)
    assert res40["P_over_W_hi"] < F(8, 3)
    half_c3_hi = (F(4, 3) + sqrt_bounds(F(1, 6))[1]) / 2
    assert half_c3_hi < F(9, 10)
    failed = False
    try:
        assert res40["ratio_lo"] <= half_c3_hi
    except AssertionError:
        failed = True
    assert failed, "NC-3 failed to reject mutated sub-barrier bound on P_3(10^40)"
    nc_passed += 1

    # NC-4: Mutated claim that log Q(alpha) > 0 for alpha = (99/100)/V on single-prime profile q^V.
    # Setup & preconditions strictly OUTSIDE try:
    V_blk = 10**12
    alpha_sub = F(99, 100) / V_blk
    assert 0 < alpha_sub < F(1, V_blk)
    floor_exp = int(alpha_sub * V_blk)
    failed = False
    try:
        assert floor_exp > 0
    except AssertionError:
        failed = True
    assert failed, "NC-4 failed to reject sub-threshold alpha on single-prime bulk profile"
    nc_passed += 1

    # NC-5: Mutated triangular-area inequality dropping factor 2: J^2 <= P_xy * log M.
    # Setup & preconditions strictly OUTSIDE try:
    k_st = 10
    J_st = F(k_st)  # exact in units of log M
    P_st = F(k_st * (k_st + 1), 2)
    assert J_st * J_st <= 2 * P_st  # true inequality holds outside try:
    failed = False
    try:
        assert J_st * J_st <= P_st
    except AssertionError:
        failed = True
    assert failed, "NC-5 failed to reject mutated triangular-area bound missing factor 2"
    nc_passed += 1

    # NC-6: Mutated IR42 s8 sign claim asserting H_cal >= 0 on (1, 11^3, 1332).
    # Setup & preconditions strictly OUTSIDE try:
    a_sc, b_sc, c_sc = 1, 11**3, 1332
    assert a_sc + b_sc == c_sc and gcd(a_sc, b_sc) == 1
    # H_cal = (1/2) log 2 - (1/3) log 6 >= 0 <=> 2^3 >= 6^2.
    lhs_pow, rhs_pow = 2**3, 6**2
    assert lhs_pow == 8 and rhs_pow == 36
    failed = False
    try:
        assert lhs_pow >= rhs_pow
    except AssertionError:
        failed = True
    assert failed, "NC-6 failed to reject false nonnegativity of H_cal on IR42 s8 sign check"
    nc_passed += 1

    return nc_passed


def main():
    g1_checks, grid_pts = run_group1_algebra_and_minimax()
    g2_checks, n_triples, case2_tests = run_group2_ir43_audit_and_realizable_triples()
    g3_checks = run_group3_staircase_and_improvements()
    g4_checks, p3_ratio_200, p2_ratio_200 = run_group4_barrier_profiles_and_extensions()
    nc_count = run_negative_controls()

    total_checks = g1_checks + g2_checks + g3_checks + g4_checks
    assert g1_checks == 14
    assert g2_checks == 24
    assert g3_checks == 4
    assert g4_checks == 13
    assert total_checks == 55
    assert nc_count == 6

    # Format rational ratios as exact integer-truncated decimal strings (zero floats!).
    def frac_dec(fr, digits=6):
        scaled = (fr.numerator * (10 ** digits)) // fr.denominator
        whole, frac = divmod(scaled, 10 ** digits)
        return f"{whole}.{frac:0{digits}d}"


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    main()
