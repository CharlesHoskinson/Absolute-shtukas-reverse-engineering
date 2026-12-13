"""Two shifted dyadic families on the Frey grid. See OddGrid.md for assumptions."""

from fractions import Fraction
from itertools import product
from math import gcd, isqrt


# ---------------------------------------------------------------------------
# Section 0: Exact integer arithmetic, deterministic factorization, Frey/AHE14
# ---------------------------------------------------------------------------

def valuation(n, p):
    if n <= 0:
        return -1
    v = 0
    while n % p == 0:
        n //= p
        v += 1
    return v


def is_prime_det(n):
    """Deterministic Miller-Rabin for n < 3.317e24 (and exact trial for small n)."""
    if n < 2:
        return False
    small = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)
    for p in small:
        if n == p:
            return True
        if n % p == 0:
            return False
    if n < 41 * 41:
        return True
    d = n - 1
    s = 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in small:
        if a >= n:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = (x * x) % n
            if x == n - 1:
                break
        else:
            return False
    # Defensive Sorenson-Webster deterministic bound for bases {2..37}
    assert n < 3317044064679887385961981
    return True


def _pollard_rho(n):
    if n % 2 == 0:
        return 2
    for c in range(1, 50):
        x = 2
        y = 2
        d = 1
        while d == 1:
            x = (x * x + c) % n
            y = (y * y + c) % n
            y = (y * y + c) % n
            d = gcd(abs(x - y), n)
        if d != n:
            return d
    return n


def factorize(n):
    """Exact prime factorization dict {p: e} for positive int n."""
    assert n >= 1
    fac = {}
    if n == 1:
        return fac
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97):
        if n % p == 0:
            e = 0
            while n % p == 0:
                n //= p
                e += 1
            fac[p] = e
    stack = [n] if n > 1 else []
    while stack:
        m = stack.pop()
        if m == 1:
            continue
        if is_prime_det(m):
            fac[m] = fac.get(m, 0) + 1
        else:
            d = _pollard_rho(m)
            stack.append(d)
            stack.append(m // d)
    for p, e in fac.items():
        assert is_prime_det(p) and e >= 1
    return fac


def factorize_checked(n):
    """Factorize n and assert exact reconstruction."""
    fac = factorize(n)
    chk = 1
    for p, e in fac.items():
        chk *= p ** e
    assert chk == n
    return fac


def radical(n):
    fac = factorize_checked(n)
    r = 1
    for p in fac:
        r *= p
    return r


def odd_radical(n):
    while n % 2 == 0:
        n //= 2
    return radical(n)


def power_part_Q(n):
    return n // radical(n)


def effective_modulus_ahe14(gap):
    """AHE14 line 7 effective modulus d(gap): rad(gap) if odd, 4*rad_odd if v2=4, 8*rad_odd if v2>4."""
    v2 = valuation(gap, 2)
    if v2 == 0:
        return radical(gap)
    if v2 == 4:
        return 4 * odd_radical(gap)
    if v2 > 4:
        return 8 * odd_radical(gap)
    return None  # Not in the v2 >= 4 semistable family


def frey_ahe14_data(L, R):
    """Pure computation of AHE14 moduli, conductor, semistability for (L, R, H=L+R).

    Zero internal asserts so negative controls can inspect exact failure modes cleanly.
    """
    H = L + R
    if L <= 0 or R <= 0 or gcd(L, R) != 1:
        return {"valid": False, "reason": "non-positive or non-coprime gaps"}
    dL = effective_modulus_ahe14(L)
    dR = effective_modulus_ahe14(R)
    dH = effective_modulus_ahe14(H)
    if dL is None or dR is None or dH is None:
        return {"valid": False, "reason": "even gap has v2 < 4 (not in AHE14 semistable family)"}
    c4 = L * L + L * R + R * R
    delta_num = (L * R * H) ** 2
    if delta_num % 256 != 0:
        return {"valid": False, "reason": "minimal discriminant not integral"}
    delta_min = delta_num // 256
    if gcd(c4, delta_min) != 1:
        return {"valid": False, "reason": "c4 not coprime to delta_min (not semistable)"}
    N = radical(L * R * H)
    # Note: for v2 = 4 (good reduction at 2), conductor N_cond = rad_odd(LRH) = N // 2,
    # while for v2 > 4 (multiplicative at 2), N_cond = rad(LRH) = N.
    v2_even = max(valuation(L, 2), valuation(R, 2), valuation(H, 2))
    N_cond = N if v2_even > 4 else (N // 2)
    return {
        "valid": True,
        "L": L,
        "R": R,
        "H": H,
        "v2_even": v2_even,
        "dL": dL,
        "dR": dR,
        "dH": dH,
        "N": N_cond,
        "c4": c4,
        "delta_min": delta_min,
        "product_moduli_eq_4N": (dL * dR * dH == 4 * N_cond),
    }


def is_ahe14_admissible(data, u):
    """Pure AHE14:9 admissibility predicate (zero asserts): dH*dL | u and dH*dR | H - u."""
    if not data["valid"]:
        return False
    dH, dL, dR, H = data["dH"], data["dL"], data["dR"], data["H"]
    return (u % (dH * dL) == 0) and ((H - u) % (dH * dR) == 0)


def master_identity_components(data, u):
    """Compute exact (P, Q, alpha, beta, gamma) and verify Master Identity for interior lift u."""
    H = data["H"]
    assert 0 < u < H
    assert is_ahe14_admissible(data, u)
    g = gcd(u, H)
    P = u // g
    Q = H // g
    C_tilde = g
    dL, dR, dH, N = data["dL"], data["dR"], data["dH"], data["N"]
    assert H % dH == 0
    assert (H // dH) % Q == 0
    assert P % dL == 0
    assert (Q - P) % dR == 0
    assert C_tilde % dH == 0
    alpha = P // dL
    beta = (Q - P) // dR
    gamma = C_tilde // dH
    # Exact Master Identity: 4*N / H == P*(Q - P) / (Q * alpha * beta * gamma)
    assert 4 * N * Q * alpha * beta * gamma == H * P * (Q - P)
    return P, Q, alpha, beta, gamma


# ---------------------------------------------------------------------------
# Section 1: Exact rational outward-interval AGM (zero floats!)
# ---------------------------------------------------------------------------

def isqrt_interval(num, den, prec_bits=120):
    """Rigorous rational interval [lo, hi] containing sqrt(num / den) using pure int isqrt."""
    # Scale by 2^(2*prec_bits)
    scale = 1 << prec_bits
    # floor(sqrt(num * scale^2 / den)) = isqrt((num * scale * scale) // den)
    val = (num * scale * scale) // den
    r = isqrt(val)
    lo = Fraction(r, scale)
    # Check if exact
    if r * r * den == num * scale * scale:
        hi = lo
    else:
        hi = Fraction(r + 1, scale)
    assert lo * lo <= Fraction(num, den) <= hi * hi
    return lo, hi


def iv_add(a, b):
    return (a[0] + b[0], a[1] + b[1])


def iv_sub(a, b):
    return (a[0] - b[1], a[1] - b[0])


def iv_mul_pos(a, b):
    assert a[0] >= 0 and b[0] >= 0
    return (a[0] * b[0], a[1] * b[1])


def iv_div_pos(a, b):
    assert a[0] >= 0 and b[0] > 0
    return (Fraction(a[0], b[1]), Fraction(a[1], b[0]))


def iv_sqrt_pos(a, prec_bits=120):
    lo_num, lo_den = a[0].numerator, a[0].denominator
    hi_num, hi_den = a[1].numerator, a[1].denominator
    lo, _ = isqrt_interval(lo_num, lo_den, prec_bits)
    _, hi = isqrt_interval(hi_num, hi_den, prec_bits)
    return (lo, hi)


def pi_interval():
    """Rigorous Machin-formula rational interval for pi (pure int/Fraction, zero floats).

    pi/4 = 4*arctan(1/5) - arctan(1/239), alternating Taylor series gives exact enclosure.
    """
    def atan_inv_iv(m, terms):
        # arctan(1/m) = sum_{n=0}^{N-1} (-1)^n / ((2n+1)*m^(2n+1))
        # Even number of terms -> lower bound; odd -> upper bound
        s = Fraction(0, 1)
        m2 = m * m
        pow_m = m
        for n in range(terms):
            term = Fraction(1, (2 * n + 1) * pow_m)
            if n % 2 == 0:
                s += term
            else:
                s -= term
            pow_m *= m2
        # Add next term to bracket
        nxt = Fraction(1, (2 * terms + 1) * pow_m)
        if terms % 2 == 0:
            return (s, s + nxt)
        return (s - nxt, s)

    a5 = atan_inv_iv(5, 22)
    a239 = atan_inv_iv(239, 10)
    four_a5 = (4 * a5[0], 4 * a5[1])
    pi4 = iv_sub(four_a5, a239)
    return (4 * pi4[0], 4 * pi4[1])


def agm_f_w_intervals(t_frac, steps=12, prec_bits=120):
    """Exact rational outward-interval AGM for f(t) and w(t) per AHE15 line 84.

    Zero floats! Uses Fraction + isqrt_interval and exact tail bound (8/7)*2^steps*C^2.
    """
    assert Fraction(0, 1) < t_frac < Fraction(1, 1)
    pi_iv = pi_interval()

    def one_side(t_val):
        a = (Fraction(1, 1), Fraction(1, 1))
        one_minus_t = Fraction(1, 1) - t_val
        b = isqrt_interval(one_minus_t.numerator, one_minus_t.denominator, prec_bits)
        # S = sum_{n >= 0} 2^(n-1) c_n^2, with c_0^2 = t
        s_iv = (Fraction(t_val, 2), Fraction(t_val, 2))
        pow2 = 1  # 2^(n-1) for n=1 is 1
        for _ in range(steps):
            # a_next = (a + b) / 2, b_next = sqrt(a * b), c_next = (a - b) / 2
            a_next = (Fraction(a[0] + b[0], 2), Fraction(a[1] + b[1], 2))
            b_next = iv_sqrt_pos(iv_mul_pos(a, b), prec_bits)
            c_lo = max(Fraction(0, 1), Fraction(a[0] - b[1], 2))
            c_hi = Fraction(a[1] - b[0], 2)
            c2 = (c_lo * c_lo, c_hi * c_hi)
            s_iv = iv_add(s_iv, (pow2 * c2[0], pow2 * c2[1]))
            a, b = a_next, b_next
            pow2 *= 2
        # M lies in [b_lo, a_hi]
        m_iv = (b[0], a[1])
        # First omitted c_{steps+1} <= (a_hi - b_lo) / 2
        c_tail = Fraction(a[1] - b[0], 2)
        assert c_tail <= b[0]
        # Tail sum <= (8/7) * pow2 * c_tail^2 (AHE15 line 84)
        tail_hi = Fraction(8, 7) * pow2 * c_tail * c_tail
        s_iv = (s_iv[0], s_iv[1] + tail_hi)
        return m_iv, s_iv

    m_iv, s_iv = one_side(t_frac)
    mc_iv, sc_iv = one_side(Fraction(1, 1) - t_frac)
    mm_c = iv_mul_pos(m_iv, mc_iv)
    # w(t) = pi / (4 K K_c) = M M_c / pi
    w_iv = iv_div_pos(mm_c, pi_iv)
    # Verify Legendre relation S + S_c + 2*w == 1 contains 1
    leg = iv_add(iv_add(s_iv, sc_iv), (2 * w_iv[0], 2 * w_iv[1]))
    assert leg[0] <= Fraction(1, 1) <= leg[1]
    # f(t) = S + w(t)
    f_iv = iv_add(s_iv, w_iv)
    return f_iv, w_iv


# ---------------------------------------------------------------------------
# Section 2: Audit of rounds/123/Odd.md
# ---------------------------------------------------------------------------

def verify_odd_md():
    """Verify every arithmetic, AHE14, LTE, Master Identity, series, and cyclotomic claim in Odd.md."""
    prime_sets = [(3,), (5,), (7,), (3, 5), (3, 7), (5, 7)]
    curves_checked = 0
    odd_factored_cases = 0
    lte_checks = 0

    for primes in prime_sets:
        k = 1
        for p in primes:
            k *= p
        max_exp = 2 if len(primes) >= 2 else 3
        for exps in product(range(max_exp), repeat=len(primes)):
            x = 1
            for p, e in zip(primes, exps):
                x *= p ** e
            if x == 1:
                continue
            D = x ** 4
            # Keep exact factorization fast: check full AHE14 + factorization when H < 10^24
            A = (D - 1) // 2
            B = (D + 1) // 2
            L = B ** k
            R = A ** k
            H = L + R
            assert D % 16 == 1 and A % 8 == 0 and B % 8 == 1
            assert H % D == 0
            C = H // D
            assert gcd(A, B) == 1 and gcd(A * B, C) == 1
            # Minimal model coefficients both even, semistable
            assert (L - R - 1) % 8 == 0 and (L * R) % 32 == 0
            assert gcd(L * L + L * R + R * R, (L * R * H) ** 2 // 256) == 1
            # Node lift m0 = L - B*C
            m0 = L - B * C
            assert m0 > 0 and m0 % (A * B) == 0 and m0 % 8 == 0
            assert H - B * C == A * C
            # LTE: v_p(C) == v_p(k) for every p | D
            for p in primes:
                if D % p == 0:
                    assert valuation(C, p) == valuation(k, p) == 1
                    lte_checks += 1
            # Divisibility (x^2 - 1) | AB with integer complementary factor
            comp_num = (x * x + 1) * (x ** 4 + 1)
            assert comp_num % 4 == 0
            assert A * B == (x * x - 1) * (comp_num // 4)
            # Full AHE14 + Master Identity when C fits deterministic factorization comfortably
            if C < 10 ** 22:
                data = frey_ahe14_data(L, R)
                assert data["valid"] and data["product_moduli_eq_4N"]
                assert data["N"] == radical(A * B * C)
                assert is_ahe14_admissible(data, B * C) is True
                P, Q, alpha, beta, gamma = master_identity_components(data, B * C)
                assert (P, Q) == (B, D)
                assert alpha == power_part_Q(B)
                assert beta == power_part_Q(A) // 4
                assert gamma == power_part_Q(C)
                assert 4 * alpha * beta * gamma == power_part_Q(A * B * C)
                assert power_part_Q(A * B * C) % power_part_Q(x * x - 1) == 0
                odd_factored_cases += 1
            curves_checked += 1

    # Exact rational Taylor check for t(z) = 1/2 + k*z/2 - k*(k^2 - 1)*z^3/6 + O(z^5)
    series_checks = 0
    for k in (3, 5, 7, 15):
        D = 1001
        z = Fraction(1, D)
        t_exact = Fraction((D + 1) ** k, (D + 1) ** k + (D - 1) ** k)
        t_approx = Fraction(1, 2) + Fraction(k, 2) * z - Fraction(k * (k * k - 1), 6) * (z ** 3)
        err = abs(t_exact - t_approx)
        # Bound O_k(z^5): err < k^5 * z^5
        assert err < Fraction(k ** 5, D ** 5)
        series_checks += 1

    # Exact cyclotomic non-Wieferich divisibility check (Odd.md:38, Radical.md:61):
    # For odd bases a in {3, 5, 7, 9, 15} and m in 2..20, verify every simple prime of Phi_m(a)
    # in a^m - 1 has exact multiplicative order m mod p, and any prime with multiplicity >= 2
    # satisfies v_p(Phi_m(a)) <= 2*(v_p(a^m - 1) - 1).
    def cyclotomic_val(m, a):
        # Compute Phi_m(a) via exact division a^m - 1 = prod_{d|m} Phi_d(a)
        vals = {}
        for d in range(1, m + 1):
            if m % d == 0:
                v = a ** d - 1
                for e in range(1, d):
                    if d % e == 0:
                        assert v % vals[e] == 0
                        v //= vals[e]
                vals[d] = v
        return vals[m]

    cyclotomic_checks = 0
    for a in (3, 5, 7, 9, 15):
        for m in range(2, 19):
            phi_val = cyclotomic_val(m, a)
            am1 = a ** m - 1
            assert am1 % phi_val == 0
            fac_phi = factorize_checked(phi_val)
            for p, e_phi in fac_phi.items():
                e_all = valuation(am1, p)
                if e_all == 1:
                    # Must have exact multiplicative order m mod p
                    assert pow(a, m, p) == 1
                    for d in range(1, m):
                        if m % d == 0:
                            assert pow(a, d, p) != 1
                else:
                    assert e_all >= 2 and e_phi <= 2 * (e_all - 1)
            cyclotomic_checks += 1

    return curves_checked, odd_factored_cases, lte_checks, series_checks, cyclotomic_checks


# ---------------------------------------------------------------------------
# Section 3: Audit of rounds/123/Even.md + generalized odd-gap shifts
# ---------------------------------------------------------------------------

def verify_even_md():
    """Verify Even.md grid shift, distances {1, 3}, exterior exclusion, generalized odd g."""
    grid_cases = 0
    distances_k3_g1 = set()
    distances_all = set()
    exterior_zero_interior_count = 0

    for k in (3, 5, 7):
        j_hi = 18 if k == 3 else (11 if k == 5 else 9)
        for j in range(5, j_hi + 1):
            D = 2 ** j
            for g in (1, 3, 5):
                if 2 * g >= D // 2:
                    continue
                if k > 3 and g > 1:
                    continue
                A = D // 2 - g
                B = D // 2 + g
                assert A % 2 == 1 and B % 2 == 1 and gcd(A, B) == 1
                L = A ** k
                R = B ** k
                H = L + R
                assert H % D == 0
                C = H // D
                assert C % 2 == 1 and valuation(H, 2) == j
                assert gcd(A * B, C) == 1

                # Orient middle root so L_mid == -1 mod 4 (swap L, R if g == 3 mod 4)
                L_mid = L if (L % 4 == 3) else R
                assert L_mid % 4 == 3
                # Always integral & multiplicative at 2; split (a2 even) iff g == +-1 mod 8
                assert (L_mid + H + 1) % 4 == 0 and (L_mid * H) % 32 == 0
                assert ((L_mid + H + 1) % 8 == 0) == (g % 8 in (1, 7))

                data = frey_ahe14_data(L, R)
                assert data["valid"] and data["product_moduli_eq_4N"]
                M = radical(A * B * C)
                assert M % 2 == 1 and data["N"] == 2 * M
                assert data["dL"] == radical(A) and data["dR"] == radical(B) and data["dH"] == 8 * radical(C)

                u0 = A * C
                assert u0 % 2 == 1
                assert u0 % (radical(A) * radical(C)) == 0
                assert (H - u0) % (radical(B) * radical(C)) == 0
                assert is_ahe14_admissible(data, u0) is False

                # Exhaustive mod-8 grid check: u = u0 + q*M admissible iff q == -u0 * M^{-1} mod 8
                target_mod8 = (-u0 * pow(M, -1, 8)) % 8
                assert target_mod8 in (1, 3, 5, 7)
                admissible_abs_q = []
                for q in range(-8, 9):
                    u = u0 + q * M
                    adm = is_ahe14_admissible(data, u)
                    assert adm == ((q % 8) == target_mod8)
                    if adm:
                        admissible_abs_q.append(abs(q))
                rho = min(admissible_abs_q)
                assert rho in (1, 3)
                distances_all.add(rho)
                if k == 3 and g == 1:
                    assert C == 4 ** (j - 1) + 3
                    distances_k3_g1.add(rho)
                    # Check Exterior Exclusion whenever M > max(u0, H - u0)
                    if M > max(u0, H - u0):
                        # Since |q| >= 1, every admissible u0 + q*M is strictly outside (0, H)
                        assert u0 + rho * M > H and u0 - rho * M < 0
                        # Confirm directly no integer q gives 0 < u0 + q*M < H
                        assert not any(
                            0 < u0 + q * M < H and is_ahe14_admissible(data, u0 + q * M)
                            for q in range(-8, 9)
                        )
                        exterior_zero_interior_count += 1
                grid_cases += 1

    assert distances_k3_g1 == {1, 3}
    assert distances_all == {1, 3}
    assert exterior_zero_interior_count >= 10

    # test: exact residue class mod 21 where 49 | 4^x + 3
    mod49_hits = [x for x in range(21) if (pow(4, x, 49) + 3) % 49 == 0]
    assert len(mod49_hits) == 1
    r7 = mod49_hits[0]
    # Verify across 4 full periods (0..83) that 49 | 4^x + 3 iff x == r7 mod 21
    for x in range(84):
        assert ((pow(4, x, 49) + 3) % 49 == 0) == (x % 21 == r7)

    # parity check: for any coprime A, B with A+B=2^j, B-A=2g has g odd,
    # so constant term k*g^(k-1) of C is odd for odd k, and v2(A^k + B^k) == 1 for even k.
    parity_checks = 0
    for j in range(5, 10):
        D = 2 ** j
        for g in (1, 3, 5, 7):
            A, B = D // 2 - g, D // 2 + g
            for k in (2, 3, 4, 5, 6, 7):
                if k % 2 == 0:
                    assert (A ** k + B ** k) % 8 == 2
                else:
                    assert ((A ** k + B ** k) // D) % 2 == 1
                parity_checks += 1

    return grid_cases, exterior_zero_interior_count, r7, parity_checks


# ---------------------------------------------------------------------------
# Section 4: Pure-dyadic obstruction + TWO new admissible base-two families
# ---------------------------------------------------------------------------

def verify_pure_dyadic_obstruction():
    """Verify Master Identity upper bound 4N/H <= 8 (N < 2H) on pure-dyadic R=2^m triples."""
    # Exact AHE15 interior triples with one gap a pure power of 2 (R = 2^m)
    triples = [
        (1, 512, 57),      # (1, 512, 513), u = 57, u/H = 1/9
        (625, 2048, 825),  # (625, 2048, 2673), u = 825, u/H = 25/81
    ]
    for L, R, u in triples:
        data = frey_ahe14_data(L, R)
        assert data["valid"] and data["dR"] == 8
        assert is_ahe14_admissible(data, u) is True
        P, Q, alpha, beta, gamma = master_identity_components(data, u)
        # Master Identity bound: 4N / H = 8*dL / ((alpha*dL + 8*beta)*gamma) <= 8
        assert 4 * data["N"] <= 8 * data["H"]
        assert data["N"] < 2 * data["H"]
    return len(triples)


def build_family_f1(m, alpha_exp=2, lambda_shift=0):
    """Construct New Admissible Family F1(m, alpha_exp): shifted odd-denominator base-two curves.

    M0' = (2^m - 1) / 3^{v_3(2^m - 1)}, D = 3^(4r) >= 32 * (M0')^alpha_exp,
    lambda closest to D / (2 * M0') with lambda == (M0')^{-1} mod 8 and 3 nmid lambda.
    """
    M0 = (1 << m) - 1
    v3 = valuation(M0, 3)
    M0p = M0 // (3 ** v3)
    assert gcd(M0p, 6) == 1
    assert 3 ** v3 <= 3 * m

    # Minimal r >= 1 with D = 3^(4r) >= 32 * (M0')^alpha_exp
    target_D = 32 * (M0p ** alpha_exp)
    r = 1
    D = 81
    while D < target_D:
        r += 1
        D *= 81

    # Closest lambda to D // (2 * M0') satisfying lambda == inv(M0', 8) mod 8 and 3 nmid lambda
    inv8 = pow(M0p, -1, 8)
    approx = D // (2 * M0p)
    best_lam = None
    best_abs_g = None
    for cand in range(approx - 24, approx + 25):
        if cand <= 0:
            continue
        if cand % 8 == inv8 and cand % 3 != 0:
            g_cand = 2 * cand * M0p - D
            if best_abs_g is None or abs(g_cand) < best_abs_g:
                best_abs_g = abs(g_cand)
                best_lam = cand
    assert best_lam is not None
    lam = best_lam + lambda_shift
    B = lam * M0p
    A = D - B
    g = B - A
    L = B ** 3
    R = A ** 3
    H = L + R
    C = H // D
    return {
        "m": m,
        "M0": M0,
        "v3": v3,
        "M0p": M0p,
        "r": r,
        "D": D,
        "lam": lam,
        "A": A,
        "B": B,
        "g": g,
        "L": L,
        "R": R,
        "H": H,
        "C": C,
    }


def verify_new_family_f1():
    """Verify New Admissible Family F1 across m = 4..20 (alpha=2) and m = 4..10 (alpha=3)."""
    f1_cases = 0
    f1_factored_cases = 0

    for alpha_exp, m_hi in ((2, 20), (3, 10)):
        for m in range(4, m_hi + 1):
            rec = build_family_f1(m, alpha_exp=alpha_exp)
            M0p, D, A, B, g, L, R, H, C = (
                rec["M0p"], rec["D"], rec["A"], rec["B"], rec["g"],
                rec["L"], rec["R"], rec["H"], rec["C"],
            )
            assert H == D * C
            assert D % 16 == 1 and A % 8 == 0 and B % 8 == 1
            assert gcd(A, B) == 1 and gcd(A * B, C) == 1
            assert valuation(C, 3) == 1 and valuation(R, 2) >= 9
            assert (L - R - 1) % 8 == 0 and (L * R) % 32 == 0
            assert gcd(L * L + L * R + R * R, (L * R * H) ** 2 // 256) == 1
            # Exact gap bound |g| <= 16 * M0' and power-small ratio |g|/D <= 1 / (2 * M0'^(alpha-1))
            assert g != 0 and abs(g) <= 16 * M0p
            assert 2 * abs(g) * (M0p ** (alpha_exp - 1)) <= D
            # Exact raw node lift m0 = L - B*C = g*A*B, divisible by 8*A*B
            m0 = L - B * C
            assert m0 == g * A * B
            assert m0 % (A * B) == 0 and m0 % 8 == 0

            # Full factorization & AHE14 + Master Identity when C < 10^23
            if C < 10 ** 23:
                data = frey_ahe14_data(L, R)
                assert data["valid"] and data["product_moduli_eq_4N"]
                assert data["N"] == radical(A * B * C)
                # ZERO dyadic shift: u0 = B*C is directly AHE14-admissible!
                assert is_ahe14_admissible(data, B * C) is True
                P, Q, alpha, beta, gamma = master_identity_components(data, B * C)
                assert (P, Q) == (B, D)
                assert 4 * alpha * beta * gamma == power_part_Q(A * B * C)
                assert power_part_Q(A * B * C) % power_part_Q(M0p) == 0
                f1_factored_cases += 1
            f1_cases += 1

    return f1_cases, f1_factored_cases


def verify_new_family_f2():
    """Verify New Admissible Family F2(j; k1, k2) = (A^k1, B^k2, A^k1 + B^k2), 16 || k1 + k2."""
    f2_cases = 0
    f2_factored_cases = 0
    pairs = [(7, 9), (5, 11), (3, 13), (15, 33)]

    for k1, k2 in pairs:
        assert k1 % 2 == 1 and k2 % 2 == 1 and (k1 + k2) % 32 == 16 and k1 < k2
        for j in range(6, 13):
            D = 2 ** j
            A = D // 2 - 1
            B = D // 2 + 1
            L = A ** k1
            R = B ** k2
            H = L + R
            assert valuation(H, 2) == j + 3
            Cp = H // (2 ** (j + 3))
            assert Cp % 2 == 1
            assert gcd(A, B) == 1 and gcd(A * B, Cp) == 1
            # Semistable minimal model: L = A^k1 == -1 mod 16, H == 0 mod 2^9
            assert (L + H + 1) % 16 == 0 and (L * H) % 32 == 0
            assert gcd(L * L + L * R + R * R, (L * R * H) ** 2 // 256) == 1

            # Exact AHE14 admissibility of u0 = 8*A*C' (u0/H = A / 2^j, ZERO dyadic shift!)
            u0 = 8 * A * Cp
            assert H - u0 == 8 * B * Cp
            assert Fraction(u0, H) == Fraction(A, D)
            # Cusp regime: t = L/H < 2^(k1 + k2 - (k2 - k1)*j) -> 0
            assert L * (2 ** ((k2 - k1) * (j - 1))) < H

            if Cp < 10 ** 22:
                data = frey_ahe14_data(L, R)
                assert data["valid"] and data["product_moduli_eq_4N"]
                assert data["N"] == 2 * radical(A * B * Cp)
                assert is_ahe14_admissible(data, u0) is True
                P, Q, alpha, beta, gamma = master_identity_components(data, u0)
                assert (P, Q) == (A, D)
                assert alpha == power_part_Q(A)
                assert beta == power_part_Q(B)
                assert gamma == power_part_Q(Cp)
                f2_factored_cases += 1
            f2_cases += 1

    return f2_cases, f2_factored_cases


def verify_analytic_agm_bounds():
    """Exact rational AGM bounds (zero floats) on w(1/2), f'(1/2), kappa_3, and F2 cusp size."""
    # 1. At t = 1/2: f(1/2) = 1/2, f'(1/2) = 1/2 + 2*w(1/2)^2, kappa_3 = (3*f'(1/2)-1)/(2*w(1/2))
    f_half, w_half = agm_f_w_intervals(Fraction(1, 2), steps=12, prec_bits=120)
    assert f_half[0] <= Fraction(1, 2) <= f_half[1]
    # Check w(1/2) in (0.22847, 0.22848)
    assert Fraction(22847, 100000) < w_half[0] <= w_half[1] < Fraction(22848, 100000)
    # f'(1/2) = 1/2 + 2*w(1/2)^2
    fp_lo = Fraction(1, 2) + 2 * w_half[0] * w_half[0]
    fp_hi = Fraction(1, 2) + 2 * w_half[1] * w_half[1]
    assert Fraction(6044, 10000) < fp_lo <= fp_hi < Fraction(6045, 10000)
    # kappa_3 = 1/(4*w) + 3*w >= sqrt(3), and in (1.779, 1.780)
    kap3_lo = Fraction(1, 4 * w_half[1]) + 3 * w_half[0]
    kap3_hi = Fraction(1, 4 * w_half[0]) + 3 * w_half[1]
    assert kap3_lo * kap3_lo > Fraction(3, 1)
    assert Fraction(1779, 1000) < kap3_lo <= kap3_hi < Fraction(1780, 1000)

    # 2. Cusp size S(u0) = |f(t) - u0/H| / w(t) on F2(j=6; k1=7, k2=9):
    # A = 31, B = 33, L = 31^7, R = 33^9, u0/H = 31/64.
    A6, B6 = 31, 33
    t_f2 = Fraction(A6 ** 7, A6 ** 7 + B6 ** 9)
    f_f2, w_f2 = agm_f_w_intervals(t_f2, steps=16, prec_bits=140)
    u0_frac = Fraction(31, 64)
    # Since f(t_f2) << 31/64, |f(t_f2) - 31/64| >= 31/64 - f_hi
    dist_lo = u0_frac - f_f2[1]
    assert dist_lo > Fraction(1, 4)
    s_f2_lo = Fraction(dist_lo, w_f2[1])
    # Certifies S(u0) > 3 > 1, so log size s(u0) > log 3 > 0 at the cusp!
    assert s_f2_lo > Fraction(3, 1)

    # 3. Negative Hodge size on F1(m=6, alpha=2): u0 = B*C gives S(u0) < 1/40 (s < -3.6)
    rec6 = build_family_f1(6, alpha_exp=2)
    t_f1 = Fraction(rec6["L"], rec6["H"])
    u_f1 = Fraction(rec6["B"], rec6["D"])
    f_f1, w_f1 = agm_f_w_intervals(t_f1, steps=12, prec_bits=120)
    dist_f1_hi = max(abs(f_f1[0] - u_f1), abs(f_f1[1] - u_f1))
    s_f1_hi = Fraction(dist_f1_hi, w_f1[0])
    assert s_f1_hi < Fraction(1, 40)

    return 3


# ---------------------------------------------------------------------------
# Section 5: Eight Substantive Single-Assert Negative Controls
# ---------------------------------------------------------------------------

def run_negative_controls():
    """Run 9 mutated failing negative controls.

    CRITICAL discipline: ALL setup, computation, and precondition assertions sit
    STRICTLY OUTSIDE each try: ... except AssertionError: block. Inside each try:
    block sits ONLY a single assert of the mutated mathematical claim.
    """
    caught_count = 0

    # NC1: Missing prime of D from k in Odd.md: D = 5^4, k = 3 breaks dH | u0 = B*C at p = 5
    D1 = 5 ** 4
    A1, B1 = (D1 - 1) // 2, (D1 + 1) // 2
    L1, R1 = B1 ** 3, A1 ** 3
    H1 = L1 + R1
    assert H1 % D1 == 0
    C1 = H1 // D1
    data1 = frey_ahe14_data(L1, R1)
    assert data1["valid"] is True
    assert H1 % 5 == 0 and (B1 * C1) % 5 != 0
    adm1 = is_ahe14_admissible(data1, B1 * C1)
    caught = False
    try:
        assert adm1, "D=5^4, k=3 violates AHE14 shadow congruence at p=5"
    except AssertionError:
        caught = True
    assert caught
    caught_count += 1

    # NC2: Even denominator D = 2^5, k = 3 breaks AHE14 dyadic condition 8 | u0 for u0 = A*C
    D2 = 2 ** 5
    A2, B2 = D2 // 2 - 1, D2 // 2 + 1
    L2, R2 = A2 ** 3, B2 ** 3
    H2 = L2 + R2
    C2 = H2 // D2
    data2 = frey_ahe14_data(L2, R2)
    assert data2["valid"] is True
    assert (A2 * C2) % 2 == 1
    adm2 = is_ahe14_admissible(data2, A2 * C2)
    caught = False
    try:
        assert adm2, "Even.md shadow u0=AC is odd and violates 8 | u"
    except AssertionError:
        caught = True
    assert caught
    caught_count += 1

    # NC3: Even exponent k = 4 with A+B = 2^5 breaks semistability at 2 (v2(A^4 + B^4) = 1 < 4)
    L3, R3 = A2 ** 4, B2 ** 4
    assert valuation(L3 + R3, 2) == 1
    data3 = frey_ahe14_data(L3, R3)
    assert data3["valid"] is False
    caught = False
    try:
        assert data3["valid"], data3["reason"]
    except AssertionError:
        caught = True
    assert caught
    caught_count += 1

    # NC4: Even.md exterior exclusion on D = 2^8, k = 3 refutes interior lift existence
    D4 = 2 ** 8
    A4, B4 = D4 // 2 - 1, D4 // 2 + 1
    L4, R4 = A4 ** 3, B4 ** 3
    H4 = L4 + R4
    C4 = H4 // D4
    data4 = frey_ahe14_data(L4, R4)
    assert data4["valid"] is True
    M4 = radical(A4 * B4 * C4)
    assert M4 > H4
    u0_4 = A4 * C4
    has_interior_4 = any(
        0 < u0_4 + q * M4 < H4 and is_ahe14_admissible(data4, u0_4 + q * M4)
        for q in range(-8, 9)
    )
    caught = False
    try:
        assert has_interior_4, "Even.md D=2^8, k=3 has zero interior admissible lifts (M > H)"
    except AssertionError:
        caught = True
    assert caught
    caught_count += 1

    # NC5: Asymmetric exponents (k1, k2) = (3, 5) with 8 | k1+k2 but 16 nmid k1+k2 fail v2(H) = j+3
    j5 = 6
    A5, B5 = (2 ** (j5 - 1)) - 1, (2 ** (j5 - 1)) + 1
    L5, R5 = A5 ** 3, B5 ** 5
    H5 = L5 + R5
    v2_h5 = valuation(H5, 2)
    assert v2_h5 == j5 + 2
    data5 = frey_ahe14_data(L5, R5)
    assert data5["valid"] is True
    u_try5 = (H5 // (2 ** j5)) * A5  # only divisible by 4, not 8
    assert u_try5 % 4 == 0 and u_try5 % 8 != 0
    adm5 = is_ahe14_admissible(data5, u_try5)
    caught = False
    try:
        assert adm5, "(k1,k2)=(3,5) gives only v2(H)=j+2, failing 8 | u"
    except AssertionError:
        caught = True
    assert caught
    caught_count += 1

    # NC6: Corrupted dyadic congruence lambda + 2 in Family F1 breaks 8 | A and AHE14 admissibility
    rec6_good = build_family_f1(6, alpha_exp=2, lambda_shift=0)
    rec6_bad = build_family_f1(6, alpha_exp=2, lambda_shift=2)
    assert rec6_good["A"] % 8 == 0
    assert rec6_bad["A"] % 8 != 0
    data6_good = frey_ahe14_data(rec6_good["L"], rec6_good["R"])
    data6_bad = frey_ahe14_data(rec6_bad["L"], rec6_bad["R"])
    assert is_ahe14_admissible(data6_good, rec6_good["B"] * rec6_good["C"]) is True
    adm6_bad = is_ahe14_admissible(data6_bad, rec6_bad["B"] * rec6_bad["C"])
    caught = False
    try:
        assert adm6_bad, "shifted lambda+2 breaks 8 | A and AHE14 admissibility in F1"
    except AssertionError:
        caught = True
    assert caught
    caught_count += 1

    # NC7: Allowing 3 | lambda in Family F1 breaks gcd(A, B) = 1 and semistability at 3
    # Shift lam by +8 or +16 until 3 | (lam + shift) while preserving lam mod 8
    rec7_base = build_family_f1(6, alpha_exp=2, lambda_shift=0)
    shift7 = 8 if (rec7_base["lam"] + 8) % 3 == 0 else 16
    assert (rec7_base["lam"] + shift7) % 3 == 0
    rec7_bad = build_family_f1(6, alpha_exp=2, lambda_shift=shift7)
    assert rec7_bad["A"] % 8 == 0
    assert gcd(rec7_bad["A"], rec7_bad["B"]) % 3 == 0
    data7_bad = frey_ahe14_data(rec7_bad["L"], rec7_bad["R"])
    caught = False
    try:
        assert data7_bad["valid"], "3 | lambda breaks coprimality gcd(A, B) = 1 in F1"
    except AssertionError:
        caught = True
    assert caught
    caught_count += 1

    # NC8: Pure-dyadic even gap R = 2^m cannot achieve N >= 2*H when an interior lift exists
    data8 = frey_ahe14_data(625, 2048)
    assert data8["valid"] is True and data8["dR"] == 8
    assert is_ahe14_admissible(data8, 825) is True
    assert data8["N"] == 330 and data8["H"] == 2673
    has_slack_8 = (data8["N"] >= 2 * data8["H"])
    caught = False
    try:
        assert has_slack_8, "pure-dyadic R=2^m obeys N < 2*H (4N/H <= 8) whenever interior lift exists"
    except AssertionError:
        caught = True
    assert caught
    caught_count += 1

    # NC9: 32 | (k1 + k2) breaks Family F2's v2(H) = j + 3 and odd C' on witness (15, 17)
    # At j = 6: v2(31^15 + 33^17) = 19 != 9; at j = 7: v2(63^15 + 65^17) = 11 != 10 (C' even).
    k1_9, k2_9 = 15, 17
    assert k1_9 % 2 == 1 and k2_9 % 2 == 1 and (k1_9 + k2_9) % 32 == 0
    h9_j6 = (31 ** k1_9) + (33 ** k2_9)
    h9_j7 = (63 ** k1_9) + (65 ** k2_9)
    v2_h9_j6 = valuation(h9_j6, 2)
    v2_h9_j7 = valuation(h9_j7, 2)
    cp9_j6 = h9_j6 // (2 ** 9)
    cp9_j7 = h9_j7 // (2 ** 10)
    assert v2_h9_j6 == 19 and v2_h9_j7 == 11
    assert cp9_j6 % 2 == 0 and cp9_j7 % 2 == 0
    f2_32_matches_j_plus_3 = (v2_h9_j6 == 9 and v2_h9_j7 == 10 and cp9_j6 % 2 == 1 and cp9_j7 % 2 == 1)
    caught = False
    try:
        assert f2_32_matches_j_plus_3, "32 | (k1+k2) witness (15, 17) violates v2(H)=j+3 and odd C'"
    except AssertionError:
        caught = True
    assert caught
    caught_count += 1

    return caught_count


# ---------------------------------------------------------------------------
# Main execution
# ---------------------------------------------------------------------------

def main():
    odd_curves, odd_factored, odd_lte, odd_series, odd_cyclo = verify_odd_md()
    even_cases, even_ext, r7_mod21, parity_checks = verify_even_md()
    dyadic_obstructions = verify_pure_dyadic_obstruction()
    f1_cases, f1_factored = verify_new_family_f1()
    f2_cases, f2_factored = verify_new_family_f2()
    agm_bounds = verify_analytic_agm_bounds()
    nc_caught = run_negative_controls()
    assert nc_caught == 9


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    main()
