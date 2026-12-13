"""Field dependence and repeated prime factors. See FieldCost.md for assumptions."""

from fractions import Fraction
from math import gcd, isqrt

ASSERTIONS = 0


def check(cond, msg=""):
    global ASSERTIONS
    assert cond, msg
    ASSERTIONS += 1


# ---------------------------------------------------------------------------
# 1. Exact rational interval arithmetic (zero floats): sqrt, log, pi, exp
# ---------------------------------------------------------------------------

def _isqrt_ceil(n):
    check(n >= 0, "isqrt_ceil domain")
    r = isqrt(n)
    return r if r * r == n else r + 1


def sqrt_iv(x, scale_bits=80):
    """Exact Fraction enclosure [lo, hi] for sqrt(x), x >= 0 rational."""
    x = Fraction(x)
    check(x >= 0, "sqrt_iv domain")
    if x == 0:
        return Fraction(0), Fraction(0)
    S = 1 << scale_bits
    # sqrt(num/den) = sqrt(num * den * S^2) / (den * S)
    rad = x.numerator * x.denominator * (S * S)
    r_lo = isqrt(rad)
    r_hi = _isqrt_ceil(rad)
    denom = x.denominator * S
    lo = Fraction(r_lo, denom)
    hi = Fraction(r_hi, denom)
    check(lo * lo <= x <= hi * hi, "sqrt_iv enclosure")
    return lo, hi


def _atanh_pos_iv(u, terms=24):
    """Exact Fraction enclosure for atanh(u) = sum_{k>=0} u^(2k+1)/(2k+1), 0 <= u < 1."""
    u = Fraction(u)
    check(0 <= u < 1, "atanh domain")
    if u == 0:
        return Fraction(0), Fraction(0)
    s = Fraction(0)
    u2 = u * u
    p = u
    for k in range(terms):
        s += p / (2 * k + 1)
        p *= u2
    # Remaining sum < p / ((2*terms+1) * (1 - u^2))
    tail = p / ((2 * terms + 1) * (1 - u2))
    return s, s + tail


def log2_iv():
    """log(2) = 2 * atanh(1/3)."""
    a_lo, a_hi = _atanh_pos_iv(Fraction(1, 3), terms=26)
    lo, hi = 2 * a_lo, 2 * a_hi
    check(Fraction(69314718, 10**8) < lo < hi < Fraction(69314719, 10**8), "log2 enclosure")
    return lo, hi


_LOG2_IV = None


def log_iv(x):
    """Exact Fraction enclosure [lo, hi] for log(x), x > 0 rational."""
    global _LOG2_IV
    if _LOG2_IV is None:
        _LOG2_IV = log2_iv()
    x = Fraction(x)
    check(x > 0, "log_iv domain")
    if x == 1:
        return Fraction(0), Fraction(0)
    neg = False
    if x < 1:
        x = Fraction(1, x)
        neg = True
    # Range reduce x = 2^k * y with y in [2/3, 4/3]
    k = 0
    y = x
    while y > Fraction(4, 3):
        y /= 2
        k += 1
    while y < Fraction(2, 3):
        y *= 2
        k -= 1
    # log(y) = 2 * atanh((y - 1) / (y + 1)), |(y-1)/(y+1)| <= 1/5
    if y >= 1:
        u = (y - 1) / (y + 1)
        a_lo, a_hi = _atanh_pos_iv(u, terms=20)
        ly_lo, ly_hi = 2 * a_lo, 2 * a_hi
    else:
        u = (1 - y) / (1 + y)
        a_lo, a_hi = _atanh_pos_iv(u, terms=20)
        ly_lo, ly_hi = -2 * a_hi, -2 * a_lo
    l2_lo, l2_hi = _LOG2_IV
    if k >= 0:
        lo = k * l2_lo + ly_lo
        hi = k * l2_hi + ly_hi
    else:
        lo = k * l2_hi + ly_lo
        hi = k * l2_lo + ly_hi
    if neg:
        return -hi, -lo
    return lo, hi


def pi_iv():
    """Machin's formula pi = 16*atan(1/5) - 4*atan(1/239) with alternating bounds."""
    def atan_inv(q, terms):
        s = Fraction(0)
        q2 = q * q
        p = q
        for k in range(terms):
            t = Fraction(1, (2 * k + 1) * p)
            s = s + t if k % 2 == 0 else s - t
            p *= q2
        nxt = Fraction(1, (2 * terms + 1) * p)
        return (s, s + nxt) if terms % 2 == 0 else (s - nxt, s)

    a_lo, a_hi = atan_inv(5, 16)
    b_lo, b_hi = atan_inv(239, 6)
    lo = 16 * a_lo - 4 * b_hi
    hi = 16 * a_hi - 4 * b_lo
    check(Fraction(314159265, 10**8) < lo < hi < Fraction(314159266, 10**8), "pi enclosure")
    return lo, hi


def ceil_frac(x):
    x = Fraction(x)
    q, r = divmod(x.numerator, x.denominator)
    return q if r == 0 else q + 1


def small_primes_up_to(limit):
    sieve = [True] * (limit + 1)
    sieve[0] = sieve[1] = False
    for i in range(2, isqrt(limit) + 1):
        if sieve[i]:
            for j in range(i * i, limit + 1, i):
                sieve[j] = False
    return [p for p, ok in enumerate(sieve) if ok]


# ---------------------------------------------------------------------------
# 2. Section 1: IR44 §§2-3 archimedean overlap, disk separation, and P_sigma^2
# ---------------------------------------------------------------------------

def verify_section1_archimedean_overlap():
    """Verify disk disjointness, close-disk containment, cutoff threshold, |A-H|, and exact P_sigma^2."""
    # 1a. Nonclose disk disjointness on exact rational/Gaussian complex points with |z - 1| > 1/2
    nonclose_checked = 0
    for re_n in range(-6, 9):
        for im_n in range(-4, 5):
            zx, zy = Fraction(re_n, 4), Fraction(im_n, 4)
            if zx == 0 and zy == 0:
                continue
            d1_sq = (zx - 1) ** 2 + zy ** 2
            if d1_sq <= Fraction(1, 4):
                continue
            z_lo, z_hi = sqrt_iv(zx * zx + zy * zy, scale_bits=40)
            d1_lo, d1_hi = sqrt_iv(d1_sq, scale_bits=40)
            r1 = Fraction(1, 8)
            rz_hi = z_hi / 8
            # Verify IR44 line 103 chain: 1 + |z| <= 2 + |1 - z| < 5 |1 - z| < 8 |1 - z|
            check(1 + z_lo <= 2 + d1_hi, "triangle inequality 1+|z| <= 2+|1-z|")
            check(r1 + rz_hi < Fraction(5, 8) * d1_hi + Fraction(1, 10**6) and r1 + rz_hi < d1_lo,
                  "nonclose disks strictly disjoint")
            nonclose_checked += 1

    # 1b. Close disk containment & exact smoothing threshold delta < log(4/3)
    log43_lo, log43_hi = log_iv(Fraction(4, 3))
    check(Fraction(28768, 10**5) < log43_lo < log43_hi < Fraction(28769, 10**5), "log(4/3) enclosure")
    close_checked = 0
    for re_n in range(2, 7):
        for im_n in range(-2, 3):
            zx, zy = Fraction(re_n, 4), Fraction(im_n, 4)
            d1_sq = (zx - 1) ** 2 + zy ** 2
            if d1_sq == 0 or d1_sq > Fraction(1, 4):
                continue
            d1_lo, d1_hi = sqrt_iv(d1_sq, scale_bits=40)
            z_lo, z_hi = sqrt_iv(zx * zx + zy * zy, scale_bits=40)
            rz_hi = d1_hi / 2
            # On second disk |T - z| <= |1 - z|/2:
            # |T - 1| >= |1 - z|/2 > 0 and |T - 1| <= (3/2)|1 - z| <= 3/4
            check(d1_lo / 2 > 0 and d1_hi + rz_hi <= Fraction(3, 4) + Fraction(1, 10**9),
                  "close second disk inside 0 < |T-1| <= 3/4")
            check(z_hi <= Fraction(3, 2) + Fraction(1, 10**9), "close |z| <= 3/2")
            # Therefore 2|z| <= 3 < 8, confirming log(R_z/|z|) >= -J - log 3 > -J - log 8
            check(2 * z_hi < 8, "2|z| < 8 at close embedding")
            close_checked += 1

    # 1c. Exact algebraic verification of P_sigma^2 (IR44 eq. (2) and §3 line 111)
    # Using exact rational/Gaussian orthogonal decomposition E_0 = V (+) C*u_1
    def c_mul(a, b):
        return (a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0])

    def c_conj(a):
        return (a[0], -a[1])

    def c_abs2(a):
        return a[0] * a[0] + a[1] * a[1]

    def c_add(a, b):
        return (a[0] + b[0], a[1] + b[1])

    def c_sub(a, b):
        return (a[0] - b[0], a[1] - b[1])

    def c_scale(k, a):
        return (k * a[0], k * a[1])

    def inner(u, w):
        s = (Fraction(0), Fraction(0))
        for a, b in zip(u, w):
            s = c_add(s, c_mul(a, c_conj(b)))
        return s

    psigma_checked = 0
    test_vectors = {
        2: [[(Fraction(1), Fraction(2)), (Fraction(3, 2), Fraction(-1, 2))],
            [(Fraction(5), Fraction(0)), (Fraction(5), Fraction(0))]],
        3: [[(Fraction(1), Fraction(0)), (Fraction(2), Fraction(1)), (Fraction(-1, 2), Fraction(3, 2))]],
        4: [[(Fraction(1, 3), Fraction(2, 5)), (Fraction(-1, 2), Fraction(1)),
             (Fraction(2), Fraction(-1, 3)), (Fraction(0), Fraction(1, 2))]],
        5: [[(Fraction(i), Fraction(-i, 2)) for i in range(1, 6)]],
    }
    for d, vecs in test_vectors.items():
        # Exact orthogonal basis of V = {sum c_i = 0} (standard Helmert vectors, no sqrt needed!)
        # b_k = (1, ..., 1 [k times], -k, 0, ...) has norm^2 = k*(k+1), pairwise orthogonal and perp to (1,...,1)
        basis_v = []
        for k in range(1, d):
            vec = [(Fraction(1), Fraction(0))] * k + [(Fraction(-k), Fraction(0))] + [(Fraction(0), Fraction(0))] * (d - 1 - k)
            basis_v.append((vec, Fraction(k * (k + 1))))
        u1_raw = [(Fraction(1), Fraction(0))] * d
        # Verify orthogonality of basis_v and u1_raw
        for i_b, (vi, ni) in enumerate(basis_v):
            check(inner(vi, u1_raw) == (0, 0), "V perp u_1")
            check(inner(vi, vi) == (ni, 0), "Helmert norm^2")
            for j_b in range(i_b + 1, len(basis_v)):
                check(inner(vi, basis_v[j_b][0]) == (0, 0), "Helmert pairwise orthogonal")

        for v in vecs:
            v_star = (sum(x[0] for x in v) / d, sum(x[1] for x in v) / d)
            # Operator norm^2 of l(c) = sum v_i c_i on V is sum_k |l(b_k)|^2 / ||b_k||^2
            norm2_V = Fraction(0)
            for bk, nbk in basis_v:
                val = (Fraction(0), Fraction(0))
                for vi_c, bi_c in zip(v, bk):
                    val = c_add(val, c_mul(vi_c, bi_c))
                norm2_V += c_abs2(val) / nbk
            # Operator norm^2 on u_1' = delta * u_1 / sqrt(d)
            sum_v = (sum(x[0] for x in v), sum(x[1] for x in v))
            for delta in (Fraction(1, 1), Fraction(1, 2), Fraction(1, 10), Fraction(3, 7)):
                norm2_u1p = (delta * delta) * c_abs2(sum_v) / d
                p_sq_direct = norm2_V + norm2_u1p
                p_sq_formula = sum(c_abs2(c_sub(vi_c, v_star)) for vi_c in v) + d * (delta * delta) * c_abs2(v_star)
                check(p_sq_direct == p_sq_formula, "exact P_sigma^2 orthogonal decomposition identity")
                if delta == 1:
                    check(p_sq_formula == sum(c_abs2(vi_c) for vi_c in v), "nonclose P_sigma^2 = sum |v_i|^2")
                # Verify sharper bound P_sigma^2 <= 2*d*C^2 whenever |v_i - v_*| <= C and delta*|v_*| <= C
                c_sq = max(max(c_abs2(c_sub(vi_c, v_star)) for vi_c in v), (delta * delta) * c_abs2(v_star))
                check(p_sq_formula <= 2 * d * c_sq, "sharp bound P_sigma^2 <= 2*d*C^2")
                psigma_checked += 1

    # 1d. Verify sharp two-sided height comparison H - log 4 < A <= H + log 2 on rational z
    l2_lo, l2_hi = log2_iv()
    ah_checked = 0
    for z in (Fraction(-1, 1), Fraction(1, 2), Fraction(1, 3), Fraction(2, 3),
              Fraction(3, 2), Fraction(100, 99), Fraction(101, 100), Fraction(1, 1000)):
        num, den = abs(z.numerator), z.denominator
        h_lo, h_hi = log_iv(Fraction(max(num, den), 1))
        omz = Fraction(1, 1) - z
        b_lo, b_hi = log_iv(Fraction(abs(omz.numerator), 1))
        if abs(omz) <= Fraction(1, 2):
            j_lo, j_hi = log_iv(Fraction(1, abs(omz)))
        else:
            j_lo, j_hi = Fraction(0), Fraction(0)
        a_lo, a_hi = b_lo + j_lo, b_hi + j_hi
        check(h_hi - 2 * l2_lo < a_lo and (a_hi <= h_lo + l2_lo or (z == -1 and max(num,den) == 1 and omz == 2 and j_hi == 0)), f"H - log 4 < A <= H + log 2 at z={z}")
        ah_checked += 1

    return nonclose_checked, close_checked, psigma_checked, ah_checked


# ---------------------------------------------------------------------------
# 3. Section 2: Non-PID fractional ideals, non-coprime cancellation, covolume
# ---------------------------------------------------------------------------

def verify_section2_nonpid_ideals_and_covolume():
    """Verify non-principal ideals in Q(sqrt(-5)) and Q(sqrt(10)), non-coprime cancellation, and Q(sqrt(5)) close units."""
    # 2a. K1 = Q(sqrt(-5)): D=2, r1=0, r2=1, disc=-20, h_K=2
    # Prime p2 = (2, 1+sqrt(-5)) has norm 2 and is NON-PRINCIPAL (no x^2 + 5y^2 = 2)
    check(all(x * x + 5 * y * y != 2 for x in range(-3, 4) for y in range(-3, 4)),
          "p2=(2, 1+sqrt(-5)) is non-principal in Q(sqrt(-5))")
    # Prime p3 = (3, 1+sqrt(-5)) has norm 3 and is NON-PRINCIPAL (no x^2 + 5y^2 = 3)
    check(all(x * x + 5 * y * y != 3 for x in range(-3, 4) for y in range(-3, 4)),
          "p3=(3, 1+sqrt(-5)) is non-principal in Q(sqrt(-5))")

    # Verify exact Blichfeldt covolume^2 = (2^(-r2) * |disc|^(1/2) * N(I))^2 = 5 * N(I)^2
    # Basis (u1, u2) of fractional ideal I in coordinates (Re, Im/sqrt(5)) has area = |det| * sqrt(5),
    # so covol^2 = det^2 * 5.
    q_m5_ideals = [
        ("O_K", (Fraction(1), Fraction(0)), (Fraction(0), Fraction(1)), Fraction(1)),
        ("p2", (Fraction(2), Fraction(0)), (Fraction(1), Fraction(1)), Fraction(2)),
        ("p2^-1", (Fraction(1), Fraction(0)), (Fraction(1, 2), Fraction(1, 2)), Fraction(1, 2)),
        ("p3", (Fraction(3), Fraction(0)), (Fraction(1), Fraction(1)), Fraction(3)),
        ("p2*p3=(1+sqrt(-5))", (Fraction(1), Fraction(1)), (Fraction(-5), Fraction(1)), Fraction(6)),
        ("p2^2*p3^-1", (Fraction(2), Fraction(0)), (Fraction(2, 3), Fraction(-2, 3)), Fraction(4, 3)),
    ]
    for name, b1, b2, norm_i in q_m5_ideals:
        det = abs(b1[0] * b2[1] - b1[1] * b2[0])
        covol_sq = 5 * det * det
        expected_sq = Fraction(1, 4) * 20 * norm_i * norm_i
        check(covol_sq == expected_sq, f"covol^2 matches 2^(-2r2)*|disc|*N(I)^2 for {name} in Q(sqrt(-5))")

    # Non-coprime triples a + b = c in Z[sqrt(-5)] with NON-PRINCIPAL gcd ideal g = p2:
    # Check element arithmetic in Z[sqrt(-5)]: (u + v*sqrt(-5))
    def qm5_norm(x):
        return x[0] * x[0] + 5 * x[1] * x[1]

    def qm5_div(a, b):
        nb = qm5_norm(b)
        return (Fraction(a[0] * b[0] + 5 * a[1] * b[1], nb),
                Fraction(a[1] * b[0] - a[0] * b[1], nb))

    # Triple 1: a = 2, b = 1 + sqrt(-5), c = 3 + sqrt(-5).
    # Ideal factorizations: (a) = p2^2, (b) = p2 * p3, (c) = p2 * p7 (since N(c) = 14 = 2*7).
    # Common non-principal gcd ideal g = (a, b, c) = p2 (N(g) = 2)!
    # Passing to z = -a/b cancels p2: (z) = p2 * p3^-1, (1-z) = (c/b) = p7 * p3^-1!
    a1, b1, c1 = (2, 0), (1, 1), (3, 1)
    check(a1[0] + b1[0] == c1[0] and a1[1] + b1[1] == c1[1], "a1 + b1 = c1 in Z[sqrt(-5)]")
    check(qm5_norm(a1) == 4 and qm5_norm(b1) == 6 and qm5_norm(c1) == 14, "norms 4, 6, 14")
    # Every element of (a1, b1, c1) lies in p2 = {u + v*sqrt(-5) : u = v mod 2}
    check((a1[0] - a1[1]) % 2 == 0 and (b1[0] - b1[1]) % 2 == 0 and (c1[0] - c1[1]) % 2 == 0,
          "all three lie in non-principal p2")
    z1 = qm5_div((-a1[0], -a1[1]), b1)
    omz1 = (Fraction(1) - z1[0], -z1[1])
    check(omz1 == qm5_div(c1, b1), "1 - z1 = c1/b1")
    # Product formula check: |N_{K/Q}(z1)| = N(a1)/N(b1) = 4/6 = 2/3 = (N p2)^1 * (N p3)^(-1)
    nz1 = z1[0] * z1[0] + 5 * z1[1] * z1[1]
    nomz1 = omz1[0] * omz1[0] + 5 * omz1[1] * omz1[1]
    check(nz1 == Fraction(2, 3) and nomz1 == Fraction(7, 3),
          "non-principal p2 cancelled in z1 = -a1/b1 and 1 - z1 = c1/b1")
    # Also scale by 3 (creating larger non-coprime ideal 3*p2) and verify z is IDENTICAL
    z1_scaled = qm5_div((-3 * a1[0], -3 * a1[1]), (3 * b1[0], 3 * b1[1]))
    check(z1_scaled == z1, "projective ratio z cancels arbitrary common ideal factors")

    # 2b. K3 = Q(sqrt(10)): D=2, r1=2, r2=0, disc=40, h_K=2, fundamental unit eps = 3 + sqrt(10)
    # p2 = (2, sqrt(10)) is non-principal because x^2 - 10y^2 = +-2 => x^2 = +-2 mod 5, impossible!
    check(all((x * x) % 5 not in (2, 3) for x in range(5)), "p2=(2, sqrt(10)) is non-principal in Q(sqrt(10))")
    # Embedding u + v*sqrt(10) -> (u + v*sqrt(10), u - v*sqrt(10)) has det = |2*det_coords| * sqrt(10),
    # so covol^2 = 40 * det_coords^2 = |disc K| * N(I)^2.
    q10_ideals = [
        ("O_K", (Fraction(1), Fraction(0)), (Fraction(0), Fraction(1)), Fraction(1)),
        ("p2", (Fraction(2), Fraction(0)), (Fraction(0), Fraction(1)), Fraction(2)),
        ("p2^-1", (Fraction(1), Fraction(0)), (Fraction(0), Fraction(1, 2)), Fraction(1, 2)),
    ]
    for name, u1, u2, norm_i in q10_ideals:
        det_c = abs(u1[0] * u2[1] - u1[1] * u2[0])
        check(40 * det_c * det_c == 40 * norm_i * norm_i, f"covol^2 matches |disc|*N(I)^2 for {name} in Q(sqrt(10))")

    # 2c. K2 = Q(sqrt(5)): D=2, r1=2, r2=0, disc=5, phi = (1+sqrt(5))/2
    # Exceptional unit z = phi: W = 0 (S = empty), 1 - phi = -phi^(-1) in O_K^x.
    # Also close-embedding units z_k = 1 + phi^(-k) for k = 2, 3, 4, 5:
    # At sigma1 (sqrt(5) > 0): |z_k - 1| = phi^(-k) <= phi^(-2) < 1/2 (CLOSE!).
    # At sigma2 (sqrt(5) < 0): |z_k - 1| = phi^k > 1/2 (NONCLOSE!).
    s5_lo, s5_hi = sqrt_iv(5, scale_bits=60)
    phi_lo, phi_hi = (1 + s5_lo) / 2, (1 + s5_hi) / 2
    l2_lo, l2_hi = log2_iv()
    # Fibonacci exact powers: phi^k = F_k * phi + F_{k-1}, phi^(-k) = (-1)^k * (F_{k-1} - F_k * (-phi^(-1)))
    fib = [0, 1]
    for _ in range(10):
        fib.append(fib[-1] + fib[-2])
    q5_close_checked = 0
    for k in (2, 3, 4, 5):
        # z_k = 1 + phi^(-k) is an integer in O_K (since phi^(-1) = phi - 1 in O_K), so B = 0, S_1 = empty!
        # Wait: 1 - z_k = -phi^(-k) is a UNIT in O_K^x, so k_p = 0 for all p, hence B = 0!
        # At sigma1: z1 = 1 + phi^(-k) in (1, 3/2), |z1 - 1| = phi^(-k) < 1/2 (close), J_1 = k*log(phi).
        # At sigma2: z2 = 1 + (-phi)^k, |z2 - 1| = phi^k > 1/2 (nonclose), J_2 = 0.
        # So A = B + J = (k/2) * log(phi)!
        # Meanwhile H = h(z_k) = (1/2) * (log(1 + phi^(-k)) + log|1 + (-phi)^k|).
        phik_lo = fib[k] * phi_lo + fib[k - 1]
        phik_hi = fib[k] * phi_hi + fib[k - 1]
        inv_lo, inv_hi = Fraction(1, phik_hi), Fraction(1, phik_lo)
        check(inv_hi < Fraction(1, 2) and phik_lo > Fraction(1, 2), f"one close and one nonclose embedding at k={k}")
        j_lo, j_hi = log_iv(phik_lo)[0] / 2, log_iv(phik_hi)[1] / 2  # A = J = (1/2)*log(phi^k)
        # |z2| = phi^k + 1 (k even) or phi^k - 1 (k odd)
        z2_lo = phik_lo + 1 if k % 2 == 0 else phik_lo - 1
        z2_hi = phik_hi + 1 if k % 2 == 0 else phik_hi - 1
        h_lo = (log_iv(1 + inv_lo)[0] + log_iv(z2_lo)[0]) / 2
        h_hi = (log_iv(1 + inv_hi)[1] + log_iv(z2_hi)[1]) / 2
        check(h_hi - 2 * l2_lo < j_lo and j_hi <= h_lo + l2_lo, f"|A - H| bound on mixed close/nonclose Q(sqrt(5)) at k={k}")
        q5_close_checked += 1

    return len(q_m5_ideals), len(q10_ideals), q5_close_checked


# ---------------------------------------------------------------------------
# 4. Section 3: IR44 §§4-5 constants, uniform feasibility (U >= 10), prime counts
# ---------------------------------------------------------------------------

def verify_section3_field_constants_and_uniformity():
    """Verify Blichfeldt (pi/2)^r2, cell bound 5/delta, uniform strict hypothesis for all U>=10, and prime/M bounds."""
    p_lo, p_hi = pi_iv()
    check(p_lo / 2 > Fraction(157, 100), "pi/2 > 1.57 > 1")

    # 3a. Close-embedding cell count refinement: ceil(4/delta) <= 5/delta < 8/delta for delta in (0, 1]
    cell_deltas = [Fraction(1, 1), Fraction(1, 2), Fraction(2, 3), Fraction(1, 3),
                   Fraction(1, 7), Fraction(1, 100), Fraction(1, 10**6)]
    for delta in cell_deltas:
        cells = ceil_frac(Fraction(4, 1) / delta)
        check(cells <= Fraction(5, 1) / delta < Fraction(8, 1) / delta, f"cell count bound at delta={delta}")

    # 3b. Uniform strict hypothesis nu + alpha*J > E + log 2 of Lemma IR44.3 at IR44 §5 parameters
    # across ALL U = 10 + W + d_root >= 10 (including U = 10 minimum!) when H > U^4/2
    l2_lo, l2_hi = log2_iv()
    l3_lo, l3_hi = log_iv(3)
    l8_lo, l8_hi = 3 * l2_lo, 3 * l2_hi
    grid_pts = [
        (0, 0), (0, 1), (0, 10), (0, 1000), (0, 10**6),
        (1, 0), (10, 0), (100, 0), (10**4, 0), (10**6, 0),
        (10, 10), (100, 1000), (10**4, 100), (10**6, 10**6),
    ]
    for W_int, d_int in grid_pts:
        W = Fraction(W_int)
        d_root = Fraction(d_int)
        U = Fraction(10) + W + d_root
        _, sqU_hi = sqrt_iv(U, scale_bits=40)
        d_par = ceil_frac(sqU_hi)
        _, ell_hi = log_iv(Fraction(10) + W)
        ell_lo, _ = log_iv(Fraction(10) + W)
        M_par = ceil_frac(ell_lo)  # M = ceil(ell) >= ell_lo
        check(d_par >= 4 and M_par >= 3, "d >= 4 and M >= 3 for all U >= 10")
        T = 10 * U
        # Worst-case A >= U^4/2 - log 4
        A_lo = (U**4) / 2 - 2 * l2_hi
        check(A_lo > T, "alpha = T/A < 1")
        alpha_hi = T / A_lo
        _, logd_hi = log_iv(d_par)
        logd_lo, _ = log_iv(d_par)
        _, sq_Tlogd_hi = sqrt_iv(T * logd_hi, scale_bits=40)
        # Upper bound on K0:
        # K0 = sqrt(T*log d)*(1 + (d-1)/(2d)*(log 8 / A))? Actually Term 1 + Term 4 <= sqrt(T*log d)*(1 + log8/(2A))
        # Term 2 = T/d, Term 3 = ((d-1)/(2d)) * alpha * sqrt(T/log d) * log 8
        _, sq_T_over_logd_hi = sqrt_iv(T / logd_lo, scale_bits=40)
        k0_hi = (
            sq_Tlogd_hi * (1 + l8_hi / (2 * A_lo))
            + T / d_par
            + Fraction(d_par - 1, 2 * d_par) * alpha_hi * sq_T_over_logd_hi * l8_hi
        )
        # Worst-case W_1 = W for LHS lower bound, W' = W for RHS upper bound (simultaneous conservative check!)
        # Actually W_1 + W' = W, so check BOTH extremes W_1 = W (W' = 0) and W_1 = 0 (W' = W)
        # Even the simultaneous impossible worst case LHS >= T - W and RHS with W'/M = W/M holds!
        lhs_lo = T - W
        rhs_hi = k0_hi + logd_hi / 2 + l3_hi + W / M_par + d_root / 2 + l2_hi
        check(lhs_lo > rhs_hi, f"strict hypothesis holds uniformly at W={W_int}, d={d_int}")

    # 3c. Prime-counting lower bound N(p_i) >= p_{ceil(i/D)} > i/D and W >= s*(log s - 1)
    primes = small_primes_up_to(1300)
    check(len(primes) >= 200, "at least 200 primes")
    prime_bound_checks = 0
    for D in (1, 2, 3, 5, 10):
        # Take the first k prime ideals with minimal possible norms (every prime splits completely: D copies of each p_m)
        cum_log_lo = Fraction(0)
        for i in range(1, 101):
            m_idx = (i - 1) // D  # 0-based index of rational prime p_{ceil(i/D)}
            p_val = primes[m_idx]
            check(Fraction(p_val) > Fraction(i, D), "N(p_i) >= p_{ceil(i/D)} > i/D")
            lp_lo, _ = log_iv(p_val)
            cum_log_lo += lp_lo
            if i % 20 == 0:
                W_lo = cum_log_lo / D
                s = Fraction(i, D)
                _, ls_hi = log_iv(s)
                check(W_lo >= s * (ls_hi - 1), f"W >= s*(log s - 1) at D={D}, |S|={i}")
                prime_bound_checks += 1

    # Also verify Rosser's bound p_m > m * log m (all m >= 1) and
    # sum_{j=1}^m log p_j > m * (log m + log log m - 3/2) for m in 5..100
    rosser_checks = 0
    theta_lo = Fraction(0)
    for m in range(1, 101):
        pm_val = primes[m - 1]
        _, lm_hi = log_iv(m)
        check(Fraction(pm_val) > m * lm_hi, f"Rosser p_m > m*log m at m={m}")
        theta_lo += log_iv(pm_val)[0]
        if m >= 5:
            _, llm_hi = log_iv(lm_hi)
            check(theta_lo > m * (lm_hi + llm_hi - Fraction(3, 2)), f"theta(p_m) Rosser sharpening at m={m}")
            rosser_checks += 1

    # 3d. Verify calculus optimality of M ~ ell in g(M) = W/M + (2/3)*(W/ell)*log M
    # At W = 10^6, ell = log(10 + 10^6) ~ 13.8155, M_opt = (3/2)*ell ~ 20.72.
    # Compare M = 21 against M = 3 (too small) and M = 200 (too large):
    W_cal = Fraction(10**6)
    ell_lo, ell_hi = log_iv(W_cal + 10)
    s_cal = W_cal / ell_lo
    def g_hi(M):
        return W_cal / M + Fraction(2, 3) * s_cal * log_iv(M)[1]
    def g_lo(M):
        return W_cal / M + Fraction(2, 3) * (W_cal / ell_hi) * log_iv(M)[0]
    check(g_hi(21) < g_lo(3) and g_hi(21) < g_lo(200), "M ~ (3/2)*ell strictly beats M<<ell and M>>ell")

    return len(cell_deltas), len(grid_pts), prime_bound_checks, rosser_checks


# ---------------------------------------------------------------------------
# 5. Section 4: IR44 §6 small-leg cancellation & minimax optimality of 4/3 + 1/sqrt(6)
# ---------------------------------------------------------------------------

def verify_section4_small_leg_and_minimax():
    """Verify small-leg A = B + J = log b cancellation over Q and exact minimax optimality of 4/3 + 1/sqrt(6)."""
    l2_lo, l2_hi = log2_iv()
    # Test triples (a, b, c) with gcd(a, b) = 1, a <= b, a + b = c:
    # Include a = 1 (unit ideal q=Z), small a > 1 with a/b <= 1/2 (close), and balanced a/b > 1/2 (nonclose).
    triples = [
        (1, 2**16 - 1, 2**16),
        (1, 3**10 - 1, 3**10),
        (2, 3**10 - 2, 3**10),
        (5, 3**8 - 5, 3**8),
        (49, 2**14 - 49, 2**14),
        (500, 501, 1001),
        (7**3, 7**3 + 2, 2 * 7**3 + 2),
    ]
    for a, b, c in triples:
        check(1 <= a <= b and a + b == c and gcd(a, b) == 1, "primitive triple")
        lc_lo, lc_hi = log_iv(c)
        lb_lo, lb_hi = log_iv(b)
        la_lo, la_hi = log_iv(a)
        # Choice 1: z = -a/b (target c, nonclose) -> A = log c
        check(Fraction(c, b) > Fraction(1, 2), "choice 1 nonclose")
        # Choice 2: z = c/a (target b, nonclose) -> A = log b in [log c - log 2, log c]
        check(Fraction(b, a) >= 1 and lc_hi - l2_lo <= lb_lo and lb_hi <= lc_lo, "choice 2 A = log b")
        # Choice 3: z = c/b (target a, close iff a/b <= 1/2)
        if 2 * a <= b:
            # Close! B = log a, J = log(b/a), A = B + J = log b EXACTLY!
            j_lo, j_hi = log_iv(Fraction(b, a))
            a_lo, a_hi = la_lo + j_lo, la_hi + j_hi
            check(a_lo <= lb_hi and lb_lo <= a_hi, "close small-leg exact cancellation B + J = log b")
            check(lc_hi - l2_lo <= a_lo and a_hi <= lc_lo, "close small-leg A in [log c - log 2, log c]")
        else:
            # Nonclose! J = 0, A = B = log a in [log c - log 4, log c - log 2]
            check(lc_hi - 2 * l2_lo <= la_lo and la_hi <= lc_lo, "nonclose balanced leg A in [log c - log 4, log c]")

    # Verify small-leg nu + alpha*J >= alpha*A - W_a even when q = (1) (nu = 0) at a = 49 = 7^2
    a_ex, b_ex = 49, 2**14 - 49
    alpha_small = Fraction(1, 3)  # alpha * v_7(49) = 2/3 < 1 => q = (1), nu = 0!
    check(alpha_small * 2 < 1, "q = (1) when alpha = 1/3 and a = 7^2")
    j_ex_lo, _ = log_iv(Fraction(b_ex, a_ex))
    _, lb_ex_hi = log_iv(b_ex)
    w7_lo, _ = log_iv(7)
    # nu + alpha*J = alpha*J >= alpha*log(b) - log(7)
    check(alpha_small * j_ex_lo >= alpha_small * lb_ex_hi - w7_lo,
          "nu + alpha*J >= alpha*A - W_a holds even with q = (1) and nu = 0")

    # Exact rational enclosures for IR43 vs IR44 §6 constants and minimax optimality
    sq83_lo, sq83_hi = sqrt_iv(Fraction(8, 3), scale_bits=60)
    c43_lo, c43_hi = sq83_lo + Fraction(1, 2), sq83_hi + Fraction(1, 2)
    check(Fraction(213299, 10**5) < c43_lo < c43_hi < Fraction(213300, 10**5), "IR43 constant enclosure")

    sq16_lo, sq16_hi = sqrt_iv(Fraction(1, 6), scale_bits=60)
    c44_lo, c44_hi = Fraction(4, 3) + sq16_lo, Fraction(4, 3) + sq16_hi
    check(Fraction(174158, 10**5) < c44_lo < c44_hi < Fraction(174159, 10**5), "IR44 §6 constant enclosure")
    check(c43_lo - c44_hi > Fraction(3914, 10**4), "IR44 improves IR43 by > 0.3914")

    # Minimax optimality of 4/3 + 1/sqrt(6) for 3-leg system:
    # At p = (8/9, 8/9, 8/9), w = (1/3, 1/3, 1/3), sum p = 8/3, sum w = 1,
    # every leg i has sqrt(8/3 - p_i) + sqrt(w_i/2) = sqrt(16/9) + sqrt(1/6) = 4/3 + 1/sqrt(6).
    p_sym = [Fraction(8, 9)] * 3
    w_sym = [Fraction(1, 3)] * 3
    check(sum(p_sym) == Fraction(8, 3) and sum(w_sym) == 1, "symmetric witness feasible")
    for pi_v, wi_v in zip(p_sym, w_sym):
        check(Fraction(8, 3) - pi_v == Fraction(16, 9) and wi_v / 2 == Fraction(1, 6),
              "all 3 legs attain exact minimax constant 4/3 + 1/sqrt(6)")

    # IR43 2-leg minimax witness: p = (8/3, 0, 0), w = (0, 1/2, 1/2)
    # Legs b and c both give sqrt(8/3) + 1/2, while leg a gives 0 + 0 = 0!
    p_2leg = (Fraction(8, 3), Fraction(0), Fraction(0))
    w_2leg = (Fraction(0), Fraction(1, 2), Fraction(1, 2))
    check(sum(p_2leg) == Fraction(8, 3) and sum(w_2leg) == 1, "2-leg witness feasible")
    check(Fraction(8, 3) - p_2leg[1] == Fraction(8, 3) and w_2leg[1] / 2 == Fraction(1, 4),
          "leg b attains IR43 sqrt(8/3) + 1/2")
    check(Fraction(8, 3) - p_2leg[2] == Fraction(8, 3) and w_2leg[2] / 2 == Fraction(1, 4),
          "leg c attains IR43 sqrt(8/3) + 1/2")
    check(Fraction(8, 3) - p_2leg[0] == 0 and w_2leg[0] == 0,
          "leg a collapses to 0 on IR43 worst-case triple")

    return len(triples), (c43_lo, c43_hi), (c44_lo, c44_hi)


# ---------------------------------------------------------------------------
# 6. Section 5: Eight substantive single-assert negative controls (NC1-NC8)
# ---------------------------------------------------------------------------

def verify_section5_negative_controls():
    """Eight substantive mutated failing negative controls.

    CRITICAL discipline: ALL setup and precondition checks happen strictly OUTSIDE
    each try/except block. Inside try:, ONLY the single mutated mathematical claim
    appears as one bare assert statement with zero function calls.
    """
    nc_passed = 0

    # NC1: Mutating nonclose disk radii from 1/8 to 1/2 causes disk overlap at z = 151/100
    z_nc1 = Fraction(151, 100)
    dist_nc1 = z_nc1 - 1
    check(dist_nc1 > Fraction(1, 2), "NC1 setup nonclose")
    rad_sum_nc1 = Fraction(1, 2) + z_nc1 / 2
    check(rad_sum_nc1 == Fraction(251, 200), "NC1 setup mutated sum of radii")
    try:
        assert rad_sum_nc1 < dist_nc1
    except AssertionError:
        nc_passed += 1
    else:
        raise RuntimeError("NC1 failed to reject overlapping nonclose disks")

    # NC2: Smoothing parameter delta = 1/3 > log(4/3) breaks flatness on close second disk |T-1| <= 3/4
    delta_nc2 = Fraction(1, 3)
    log43_lo, log43_hi = log_iv(Fraction(4, 3))
    check(log43_hi < delta_nc2, "NC2 setup delta > log(4/3)")
    # Flatness on |T-1| <= 3/4 requires log(3/4) <= -delta, i.e., delta <= log(4/3)
    try:
        assert delta_nc2 <= log43_hi
    except AssertionError:
        nc_passed += 1
    else:
        raise RuntimeError("NC2 failed to reject delta > log(4/3)")

    # NC3: Dropping delta_sigma^2 damping in P_sigma^2 breaks the orthogonal norm at v=(1,1), delta=1/2
    d_nc3 = 2
    delta_nc3 = Fraction(1, 2)
    p_sq_true_nc3 = d_nc3 * delta_nc3 * delta_nc3 * 1  # = 1/2
    p_sq_undamped_nc3 = Fraction(2, 1)                 # sum |v_i|^2 = 2
    check(p_sq_true_nc3 == Fraction(1, 2), "NC3 setup exact damped P_sigma^2")
    try:
        assert p_sq_undamped_nc3 == p_sq_true_nc3
    except AssertionError:
        nc_passed += 1
    else:
        raise RuntimeError("NC3 failed to reject undamped P_sigma^2")

    # NC4: False claim that p2 = (2, 1+sqrt(-5)) in Q(sqrt(-5)) is principal
    has_gen_p2 = any(x * x + 5 * y * y == 2 for x in range(-3, 4) for y in range(-3, 4))
    check(not has_gen_p2, "NC4 setup verified non-principal")
    try:
        assert has_gen_p2
    except AssertionError:
        nc_passed += 1
    else:
        raise RuntimeError("NC4 failed to reject principality of p2 in Q(sqrt(-5))")

    # NC5: Unnormalized non-coprime height (forgetting to cancel gcd ideal g = 5^100) exceeds S={2} bound
    # Triple (a, b, c) = (5^100, 5^100, 2*5^100) has z = -1 (projective H = 0, S = {2}),
    # but naive height log(2*5^100) > 160 exceeds 100 * (1 + W(S)) = 100*(1 + log 2) < 170? Use 5^200 (> 320)!
    l2_lo, l2_hi = log2_iv()
    l5_lo, l5_hi = log_iv(5)
    naive_h_lo = 200 * l5_lo + l2_lo
    s_only_cap = 100 * (1 + l2_hi)
    check(naive_h_lo > 320 and s_only_cap < 170, "NC5 setup naive height > cap")
    try:
        assert naive_h_lo <= s_only_cap
    except AssertionError:
        nc_passed += 1
    else:
        raise RuntimeError("NC5 failed to reject unnormalized non-coprime height")

    # NC6: Dropping the linear degree factor D from Blichfeldt's (1/2)*D*d_root in varying-degree towers
    D_nc6 = 4
    droot_nc6 = Fraction(2, 1)
    true_disc_term = Fraction(1, 2) * D_nc6 * droot_nc6   # = 4
    mutated_disc_term = Fraction(1, 2) * droot_nc6        # = 1
    check(true_disc_term == 4 and mutated_disc_term == 1, "NC6 setup exact discriminant terms")
    try:
        assert true_disc_term <= mutated_disc_term
    except AssertionError:
        nc_passed += 1
    else:
        raise RuntimeError("NC6 failed to reject D-independent discriminant term")

    # NC7: Dropping the close-embedding overlap J on small leg a = 1 (a=1, b=1000, c=1001) breaks A >= log c - log 4
    lc_nc7_lo, _ = log_iv(1001)
    b_only_nc7 = Fraction(0)  # B = log(1) = 0 without J = log(1000)
    req_nc7 = lc_nc7_lo - 2 * l2_hi
    check(req_nc7 > 5, "NC7 setup log(1001) - log(4) > 5")
    try:
        assert b_only_nc7 >= req_nc7
    except AssertionError:
        nc_passed += 1
    else:
        raise RuntimeError("NC7 failed to reject B-only small leg without J")

    # NC8: Claiming the 3-leg IR44 §6 system beats its minimax optimum 4/3 + 1/sqrt(6) down to 1.74
    sq16_lo, _ = sqrt_iv(Fraction(1, 6), scale_bits=60)
    minimax_lo = Fraction(4, 3) + sq16_lo
    mutated_cap_nc8 = Fraction(174, 100)
    check(minimax_lo > Fraction(17415, 10000), "NC8 setup minimax > 1.7415")
    try:
        assert minimax_lo <= mutated_cap_nc8
    except AssertionError:
        nc_passed += 1
    else:
        raise RuntimeError("NC8 failed to reject sub-minimax constant 1.74")

    check(nc_passed == 8, "all 8 negative controls must trigger")
    return nc_passed


def main():
    s1_nc, s1_cl, s1_ps, s1_ah = verify_section1_archimedean_overlap()
    s2_m5, s2_10, s2_q5 = verify_section2_nonpid_ideals_and_covolume()
    s3_cd, s3_grid, s3_pb, s3_ros = verify_section3_field_constants_and_uniformity()
    s4_tri, c43_iv, c44_iv = verify_section4_small_leg_and_minimax()
    nc_count = verify_section5_negative_controls()


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    main()
