#!/usr/bin/env python3
"""Exact arithmetic verification for Sieve.

Covers:
1. Certified exact rational interval logarithm (stdlib int + Fraction only).
2. Full-interval exact squarefree progression sieve from rounds/025/Family.md
   (both odd and even e, exact integer/rational verification of every sieve
   step, squarefree certification, exact B depth ord_ell(B) = e, witness
   depths (D, e, D), strict band cutoff C0 * h^(1/5) < D, radical bounds,
   and total band estimates).
3. Exact replay of rounds/024/Family.md (all 6 survivor counts and first
   survivor), rounds/024/Growing.md & growing-review.md (concrete sieves and
   all 16 large-scale envelopes with corrected vs uncorrected leading
   coefficients), and rounds/023/prior.md & sieve-review.md (exact Hensel
   lifts and full-interval squarefree sieve at k = 1).
4. rounds/025/Status.md anti-Hint checks (basis-change sign invariance and
   strict radical slack on B).
5. Explicit negative controls (wrong cutoffs, uncorrected scale, perturbed B
   valuations, non-squarefree candidate, and wrong Hint sign) asserted to fail.
"""

from fractions import Fraction
from math import gcd, isqrt


class VerificationError(Exception):
    """Raised when a mathematical verification invariant fails."""

    def __init__(self, code: str, detail: str) -> None:
        super().__init__(f"{code}: {detail}")
        self.code = code
        self.detail = detail


ASSERTION_COUNT = 0
NEGATIVE_CONTROL_COUNT = 0


def check(cond: bool, code: str, detail: str) -> None:
    """Assert a verification condition with exact error tagging."""
    global ASSERTION_COUNT
    if not cond:
        raise VerificationError(code, detail)
    ASSERTION_COUNT += 1


# ---------------------------------------------------------------------------
# Section 1: Exact arithmetic & certified rational interval logarithm
# ---------------------------------------------------------------------------


def iroot(n: int, k: int) -> int:
    """Exact integer floor of n^(1/k) for n >= 0, k >= 1."""
    check(n >= 0 and k >= 1, "iroot_domain", f"n={n}, k={k}")
    if n < 2 or k == 1:
        return n
    if k == 2:
        r = isqrt(n)
    else:
        r = 1 << ((n.bit_length() + k - 1) // k)
        while True:
            t = ((k - 1) * r + n // (r ** (k - 1))) // k
            if t >= r:
                break
            r = t
        while (r + 1) ** k <= n:
            r += 1
        while r ** k > n:
            r -= 1
    check(r ** k <= n < (r + 1) ** k, "iroot_cert", f"r={r}, n={n}, k={k}")
    return r


def p_adic_val(n: int, p: int) -> int:
    """Exact p-adic valuation ord_p(n) for nonzero integer n and prime p >= 2."""
    check(n != 0 and p >= 2, "val_domain", f"n={n}, p={p}")
    v = 0
    m = abs(n)
    while m % p == 0:
        m //= p
        v += 1
    return v


def _ln_series_pos(u: Fraction, bits: int) -> tuple[Fraction, Fraction]:
    """Certified exact rational interval (lo, hi) for ln(u) with 1 < u <= 3/2.

    Uses ln(u) = 2 * sum_{j >= 0} y^(2j+1) / (2j+1), y = (u-1)/(u+1) in (0, 1/5].
    Every term is strictly positive and the tail is strictly bounded by
        2 * y^(2K+1) / ((2K+1) * (1 - y^2)).
    """
    check(u > 1 and u <= Fraction(3, 2), "ln_range", f"u={u}")
    y = (u - 1) / (u + 1)
    yn = y.numerator
    yd = y.denominator
    # Scale factor S = 2^P for fast, exact integer-bracketed accumulation.
    P = bits + 32
    S = 1 << P
    # Number of terms K so y^(2K+1) <= (1/5)^(2K+1) < 2^(-(bits + 16)).
    # Since log2(5) > 2.32, 2K+1 >= (bits+16)/2.3 + 2 suffices.
    K = (bits + 32) // 4 + 4

    lo_acc = 0
    hi_acc = 0
    y_pow_n = yn
    y_pow_d = yd
    yn2 = yn * yn
    yd2 = yd * yd

    for j in range(K):
        denom_int = (2 * j + 1) * y_pow_d
        num_scaled = 2 * y_pow_n * S
        q_term, r_term = divmod(num_scaled, denom_int)
        lo_acc += q_term
        hi_acc += q_term + (1 if r_term else 0)
        y_pow_n *= yn2
        y_pow_d *= yd2

    # Exact upper bound on remainder: 2 * y^(2K+1) / ((2K+1) * (1 - y^2)).
    # 1 - y^2 = (yd^2 - yn^2) / yd^2.
    rem_num = 2 * y_pow_n * yd2 * S
    rem_den = (2 * K + 1) * y_pow_d * (yd2 - yn2)
    rem_q, rem_r = divmod(rem_num, rem_den)
    hi_acc += rem_q + (1 if rem_r else 0) + 1

    lo = Fraction(lo_acc, S)
    hi = Fraction(hi_acc, S)
    check(lo < hi and hi - lo < Fraction(1, 1 << bits), "ln_width", f"u={u}")
    return lo, hi


_LN2_CACHE: dict[int, tuple[Fraction, Fraction]] = {}


def ln2_interval(bits: int = 256) -> tuple[Fraction, Fraction]:
    """Certified exact interval for ln(2) = 2*ln(4/3) + ln(9/8)."""
    if bits in _LN2_CACHE:
        return _LN2_CACHE[bits]
    lo1, hi1 = _ln_series_pos(Fraction(4, 3), bits + 4)
    lo2, hi2 = _ln_series_pos(Fraction(9, 8), bits + 4)
    res = (2 * lo1 + lo2, 2 * hi1 + hi2)
    check(res[1] - res[0] < Fraction(1, 1 << bits), "ln2_width", "ln2")
    _LN2_CACHE[bits] = res
    return res


def ln_interval(x: Fraction | int, bits: int = 256) -> tuple[Fraction, Fraction]:
    """Certified exact rational interval (lo, hi) satisfying lo <= ln(x) <= hi."""
    fx = Fraction(x)
    check(fx > 0, "ln_pos", f"x={fx}")
    if fx == 1:
        return (Fraction(0), Fraction(0))

    # Reduce x = 2^m * u with u in [2/3, 4/3].
    m = fx.numerator.bit_length() - fx.denominator.bit_length()
    u = fx * Fraction(1, 1 << m) if m >= 0 else fx * (1 << (-m))
    while u > Fraction(4, 3):
        u /= 2
        m += 1
    while u < Fraction(2, 3):
        u *= 2
        m -= 1
    check(Fraction(2, 3) <= u <= Fraction(4, 3), "ln_reduce", f"u={u}")

    work_bits = bits + max(8, abs(m).bit_length() + 4)
    if u == 1:
        u_lo, u_hi = Fraction(0), Fraction(0)
    elif u > 1:
        u_lo, u_hi = _ln_series_pos(u, work_bits)
    else:
        inv_lo, inv_hi = _ln_series_pos(1 / u, work_bits)
        u_lo, u_hi = -inv_hi, -inv_lo

    if m == 0:
        lo, hi = u_lo, u_hi
    else:
        l2_lo, l2_hi = ln2_interval(work_bits)
        if m > 0:
            lo = m * l2_lo + u_lo
            hi = m * l2_hi + u_hi
        else:
            lo = m * l2_hi + u_lo
            hi = m * l2_lo + u_hi

    check(lo <= hi and hi - lo < Fraction(1, 1 << bits), "ln_cert", f"x={fx}")
    return lo, hi


def interval_add(
    a: tuple[Fraction, Fraction], b: tuple[Fraction, Fraction]
) -> tuple[Fraction, Fraction]:
    return (a[0] + b[0], a[1] + b[1])


def interval_sub(
    a: tuple[Fraction, Fraction], b: tuple[Fraction, Fraction]
) -> tuple[Fraction, Fraction]:
    return (a[0] - b[1], a[1] - b[0])


def interval_scale(
    c: Fraction | int, a: tuple[Fraction, Fraction]
) -> tuple[Fraction, Fraction]:
    fc = Fraction(c)
    if fc >= 0:
        return (fc * a[0], fc * a[1])
    return (fc * a[1], fc * a[0])


def interval_div_pos(
    a: tuple[Fraction, Fraction], b: tuple[Fraction, Fraction]
) -> tuple[Fraction, Fraction]:
    """Exact interval quotient a / b for a[0] > 0, b[0] > 0."""
    check(a[0] > 0 and b[0] > 0, "idiv_pos", f"a={a}, b={b}")
    return (a[0] / b[1], a[1] / b[0])


def floor_div_ln(num: Fraction, ell: int) -> int:
    """Certified exact floor(num / ln(ell)) using adaptive rational intervals."""
    check(ell >= 2 and num > 0, "floor_div_ln_dom", f"num={num}, ell={ell}")
    bits = 128
    while bits <= 2048:
        lo, hi = ln_interval(ell, bits)
        q_lo = num / hi
        q_hi = num / lo
        f_lo = q_lo.numerator // q_lo.denominator
        f_hi = q_hi.numerator // q_hi.denominator
        if f_lo == f_hi:
            check(f_lo * hi < num < (f_lo + 1) * lo, "floor_div_ln_cert", f"ell={ell}")
            return f_lo
        bits *= 2
    raise VerificationError("floor_div_ln_precision", f"ell={ell}, num={num}")


def sieve_primes(limit: int) -> list[int]:
    """Exact sieve of Eratosthenes returning all primes <= limit."""
    if limit < 2:
        return []
    is_p = bytearray(b"\x01") * (limit + 1)
    is_p[0] = is_p[1] = 0
    for i in range(2, isqrt(limit) + 1):
        if is_p[i]:
            is_p[i * i :: i] = bytes(len(is_p[i * i :: i]))
    return [i for i, v in enumerate(is_p) if v]


def is_prime_exact(n: int) -> bool:
    """Deterministic primality check by exact trial division."""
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


def factor_exact(n: int, small_primes: list[int]) -> list[tuple[int, int]]:
    """Exact prime factorization of n > 0 using trial division."""
    check(n >= 1, "factor_dom", f"n={n}")
    factors: list[tuple[int, int]] = []
    rem = n
    for p in small_primes:
        if p * p > rem:
            break
        if rem % p == 0:
            e = 0
            while rem % p == 0:
                rem //= p
                e += 1
            factors.append((p, e))
    d = (small_primes[-1] + 2) if small_primes else 3
    if d % 2 == 0:
        d += 1
    while d * d <= rem:
        if rem % d == 0:
            e = 0
            while rem % d == 0:
                rem //= d
                e += 1
            factors.append((d, e))
        d += 2
    if rem > 1:
        factors.append((rem, 1))
    prod_val = 1
    for p, e in factors:
        check(is_prime_exact(p), "factor_prime", f"p={p}")
        prod_val *= p ** e
    check(prod_val == n, "factor_prod", f"n={n}")
    return factors


def certify_squarefree_cbrt(n: int, primes_up_to_cbrt: list[int]) -> bool:
    """Deterministic exact squarefree test using the n^(1/3) lemma.

    Removes all prime factors p <= B where B^3 >= remaining cofactor r.
    If no p^2 | n for p <= B, then r is squarefree iff r is not a perfect square.
    """
    check(n >= 1, "sqfree_dom", f"n={n}")
    rem = n
    max_p = primes_up_to_cbrt[-1] if primes_up_to_cbrt else 1
    for p in primes_up_to_cbrt:
        if p * p * p > rem:
            break
        if rem % p == 0:
            rem //= p
            if rem % p == 0:
                return False
    check(max_p ** 3 >= rem or rem == 1, "sqfree_bound", f"max_p={max_p}, rem={rem}")
    if rem > 1:
        s = isqrt(rem)
        if s * s == rem:
            return False
    return True


def sqrt_mod_prime_power(u: int, ell: int, exp: int) -> list[int]:
    """All roots of x^2 == u (mod ell^exp) for odd prime ell and ell nmid u."""
    check(ell >= 3 and ell % 2 == 1 and exp >= 1, "sqrt_mod_dom", f"ell={ell}")
    q = ell ** exp
    u_mod = u % q
    check(u_mod % ell != 0, "sqrt_mod_unit", f"u={u}, ell={ell}")
    # Euler's criterion modulo ell.
    leg = pow(u_mod % ell, (ell - 1) // 2, ell)
    if leg != 1:
        check(leg == ell - 1, "euler_crit", f"leg={leg}")
        return []
    # Find a root modulo ell (small odd prime ell in our sieve, or Tonelli-Shanks).
    r = next(t for t in range(1, ell) if (t * t - u_mod) % ell == 0)
    # Hensel lift to ell^exp.
    mod = ell
    while mod < q:
        next_mod = min(mod * mod, q)
        inv_2r = pow((2 * r) % next_mod, -1, next_mod)
        r = (r - (r * r - u_mod) * inv_2r) % next_mod
        mod = next_mod
    r2 = (q - r) % q
    roots = sorted({r, r2})
    check(len(roots) == 2, "sqrt_mod_two", f"roots={roots}")
    for x in roots:
        check((x * x - u_mod) % q == 0, "sqrt_mod_check", f"x={x}, q={q}")
    return roots


def self_test_primitives() -> None:
    """Verify exact arithmetic primitives on known identities."""
    # ln(1) = 0
    check(ln_interval(1) == (Fraction(0), Fraction(0)), "ln1", "ln(1)")
    # ln(2) known 16-digit bracket
    l2_lo, l2_hi = ln2_interval(256)
    check(
        Fraction(6931471805599453, 10**16) < l2_lo
        and l2_hi < Fraction(6931471805599454, 10**16),
        "ln2_digits",
        "ln(2) digits",
    )
    # ln(a*b) = ln(a) + ln(b)
    la = ln_interval(7, 200)
    lb = ln_interval(11, 200)
    lab = ln_interval(77, 200)
    sum_ab = interval_add(la, lb)
    check(sum_ab[0] <= lab[1] and lab[0] <= sum_ab[1], "ln_add", "ln(7*11)")
    # e bracket: ln(2.718281828459045) < 1 < ln(2.718281828459046)
    e_lo = ln_interval(Fraction(2718281828459045, 10**15), 200)
    e_hi = ln_interval(Fraction(2718281828459046, 10**15), 200)
    check(e_lo[1] < 1 < e_hi[0], "ln_euler_e", "ln(e)=1")
    # iroot checks
    check(iroot(27, 3) == 3 and iroot(26, 3) == 2 and iroot(28, 3) == 3, "iroot3", "3")
    check(iroot(10**12 * 27**3, 6) == 519, "iroot6", "519^6 <= 19683e12 < 520^6")


# ---------------------------------------------------------------------------
# Section 2: rounds/025/Family.md scale, cutoff, sieve & survivor verification
# ---------------------------------------------------------------------------


def family25_e(ell: int, C0: Fraction, margin: int = 12) -> int:
    """Compute e = floor(2 D^4 / (3 C0^5 ln(ell))) - margin for D = ell - 1."""
    D = ell - 1
    num = Fraction(2 * D**4, 3) / (C0**5)
    return floor_div_ln(num, ell) - margin


def verify_family25_cutoff(
    ell: int,
    C0: Fraction,
    e: int,
    require_full_band: bool = False,
    bits: int = 256,
) -> dict:
    """Verify exact height, strict cutoff, band count, and sieve positivity
    for rounds/025/Family.md at (ell, C0, e)."""
    check(ell >= 3 and is_prime_exact(ell), "ell_prime", f"ell={ell}")
    check(C0 > 0, "C0_pos", f"C0={C0}")
    check(e >= 1, "e_pos", f"e={e}")

    D = ell - 1
    ln_ell = ln_interval(ell, bits)
    ln_1e6 = ln_interval(10**6, bits)
    ln_2 = ln2_interval(bits)

    # log N = (3/2)(e+1) log ell + log(10^6)
    log_N = interval_add(interval_scale(Fraction(3 * (e + 1), 2), ln_ell), ln_1e6)
    log_N_half = interval_sub(log_N, ln_2)

    # Strict cutoff: C0 * h^(1/5) < D  <=>  C0^5 * log N < D^4
    limit_val = Fraction(D**4, 1) / (C0**5)
    check(
        log_N[1] < limit_val,
        "cutoff_upper_violated",
        f"ell={ell}, C0={C0}, e={e}: log N exceeds D^4/C0^5",
    )

    # Family.md line 41 margin check (holds whenever e <= floor(2D^4/(3 C0^5 ln ell)) - 12):
    # (33/2) log ell > log(10^6) holds for all odd primes ell >= 3 since 3^33 > 10^12.
    check(ell**33 > 10**12, "margin_dominates_1e6", f"ell={ell}")
    line41_rhs_lo = limit_val - Fraction(33, 2) * ln_ell[1] + ln_1e6[0]
    line41_rhs_hi = limit_val - Fraction(33, 2) * ln_ell[0] + ln_1e6[1]
    check(
        log_N[1] < limit_val and line41_rhs_hi < limit_val,
        "line41_strict",
        f"ell={ell}: line41_rhs < D^4/C0^5",
    )
    # Exact check of Family.md line 41 whenever e uses margin >= 12.
    # Strict interval proof: upper bound of LHS < lower bound of RHS.
    if e <= family25_e(ell, C0, margin=12):
        check(
            log_N[1] < line41_rhs_lo,
            "line41_bound",
            f"ell={ell}, e={e}: log N <= D^4/C0^5 - (33/2) log ell + log(10^6)",
        )

    # Check whether the full band 4 <= k <= D-2 is guaranteed for all n in (N/2, N].
    h_min_lo = D * log_N_half[0]
    h_max_hi = D * log_N[1]
    full_band = (D >= 6) and ((D - 2) ** 5 <= C0**5 * h_min_lo)
    if require_full_band:
        check(
            full_band,
            "full_band_required",
            f"ell={ell}, C0={C0}, e={e}: D-2 not guaranteed <= C0*h^(1/5)",
        )

    # Exact positivity of Family.md line 31 sieve lower bound:
    # (10^6/36 - 600)*sqrt(q) - 80001 = (244600/9)*sqrt(q) - 80001 > 0
    # <=> 244600^2 * q > (9 * 80001)^2 <=> q >= 9 (always true for ell >= 3, e >= 1).
    check(
        244600**2 * (ell**2) > (9 * 80001) ** 2,
        "sieve_lower_pos",
        f"ell={ell}, e={e}",
    )

    # Exact band total coefficient identities (Family.md lines 71-72) for r = D/2 - 2:
    r_full = D // 2 - 2
    if r_full >= 0:
        check(
            Fraction(r_full * 2, D) == Fraction(1) - Fraction(4, D),
            "band_index_coeff",
            f"D={D}",
        )
        check(
            Fraction(-5 * r_full, 3 * D) == Fraction(-5, 6) + Fraction(10, 3 * D),
            "band_deg_coeff",
            f"D={D}",
        )

    return {
        "ell": ell,
        "D": D,
        "C0": C0,
        "e": e,
        "log_N": log_N,
        "log_N_half": log_N_half,
        "h_min_lo": h_min_lo,
        "h_max_hi": h_max_hi,
        "full_band": full_band,
        "r_full": r_full,
    }


def verify_family25_survivor(
    n: int,
    ell: int,
    C0: Fraction,
    e: int,
    primes_up_to_cbrt: list[int],
    full_factor_primes: list[int],
) -> dict:
    """Verify every arithmetic, valuation, radical, and cutoff property of a
    concrete Family.md survivor n."""
    D = ell - 1
    q = ell ** (e + 1)
    N_sq = 10**12 * q**3

    # 1. Interval membership N/2 < n <= N (exact integer squaring).
    check(
        4 * n * n > N_sq and n * n <= N_sq,
        "interval_membership",
        f"n={n} not in (N/2, N]",
    )

    # 2. Parity and congruence modulo q.
    check(n % 2 == 1, "parity", f"n={n} even")
    check(
        n % q == (1 + ell**e) % q,
        "congruence_mod_q",
        f"n={n}, q={q}, expected {(1 + ell**e) % q}, got {n % q}",
    )
    check(n % ell == 1 and (n - 2) % ell == ell - 1, "ell_units", f"n={n}")

    # 3. Deterministic exact squarefree check on BOTH n and n - 2.
    check(
        certify_squarefree_cbrt(n, primes_up_to_cbrt),
        "not_squarefree",
        f"n={n} is not squarefree",
    )
    check(
        certify_squarefree_cbrt(n - 2, primes_up_to_cbrt),
        "not_squarefree",
        f"n-2={n-2} is not squarefree",
    )

    # Full prime factorizations of n and n-2 to verify EVERY base prime witness.
    fac_n = factor_exact(n, full_factor_primes)
    fac_nm2 = factor_exact(n - 2, full_factor_primes)
    check(all(exp == 1 for _, exp in fac_n), "not_squarefree", f"fac_n={fac_n}")
    check(all(exp == 1 for _, exp in fac_nm2), "not_squarefree", f"fac_nm2={fac_nm2}")

    # 4. Exact primitive triple A + B = C.
    A = (n - 2) ** D
    C = n**D
    B = C - A
    check(A > 0 and B > 0 and C > 0 and A + B == C, "triple_pos", f"n={n}")
    check(gcd(n, n - 2) == 1, "bases_coprime", f"n={n}")
    check(
        gcd(A, C) == 1 and gcd(A, B) == 1 and gcd(B, C) == 1,
        "triple_primitive",
        f"n={n}",
    )

    # 5. Exact B depth ord_ell(B) == e and exact leading residue B == -2*ell^e (mod ell^(e+1)).
    v_ell_B = p_adic_val(B, ell)
    check(
        v_ell_B == e,
        "wrong_B_valuation",
        f"ord_{ell}(B)={v_ell_B}, expected {e}",
    )
    check(
        (B + 2 * ell**e) % q == 0,
        "B_leading_residue",
        f"B mod q != -2*ell^e mod q",
    )
    check(A % ell != 0 and C % ell != 0, "AC_ell_units", f"n={n}")

    # 6. Exact witness depths (D, e, D) across EVERY prime divisor of n-2 and n.
    for p, _ in fac_nm2:
        check(p > 2 and p != ell, "p_nm2_odd", f"p={p}")
        check(
            p_adic_val(A, p) == D and B % p != 0 and C % p != 0,
            "wrong_witness_depth",
            f"p={p}, ord_p(A)={p_adic_val(A, p)} != {D}",
        )
    for p, _ in fac_n:
        check(p > 2 and p != ell, "p_n_odd", f"p={p}")
        check(
            p_adic_val(C, p) == D and A % p != 0 and B % p != 0,
            "wrong_witness_depth",
            f"p={p}, ord_p(C)={p_adic_val(C, p)} != {D}",
        )

    # 7. Real ordering and mean-value bound: B < A, B/C < 2D/n <=> B*n < 2*D*C.
    check(B < A, "B_smaller_summand", f"n={n}")
    check(B * n < 2 * D * C, "B_mvt_bound", f"n={n}")

    # 8. Exact dyadic valuation ord_2(B) >= 3 and radical bounds (Family.md line 62, Status.md line 10).
    v2_B = p_adic_val(B, 2)
    check(v2_B >= 3, "ord2_B_ge_3", f"v2_B={v2_B}")
    P = n * (n - 2)
    B_div_ell = B // (ell ** (e - 1))
    check(B_div_ell * (ell ** (e - 1)) == B, "B_div_exact", f"n={n}")
    # Since 2^v2_B | B with v2_B >= 3 and ell^e | B, rad(B) <= B / (2^(v2_B-1) * ell^(e-1)) < B / ell^(e-1).
    B_rad_upper_tight = B // ((1 << (v2_B - 1)) * (ell ** (e - 1)))
    check(B_rad_upper_tight < B_div_ell, "rad_B_strict_slack", f"n={n}")

    # Exact integer inequality for Status.md line 10:
    # R_* <= 2*P*B/ell^(e-1) implies (R_*/C)^3 < (40000 * D * ell^2)^3 * n.
    check(
        (2 * P * B) ** 3 < (40000 * D * (ell**2) * (ell ** (e - 1)) * C) ** 3 * n,
        "status_radical_upper",
        f"n={n}",
    )

    # 9. Exact height and strict band cutoff on THIS survivor's actual h = D * ln(n).
    ln_n = ln_interval(n, 200)
    ln_ell = ln_interval(ell, 200)
    ln_1e6 = ln_interval(10**6, 200)
    h_lo, h_hi = D * ln_n[0], D * ln_n[1]
    check(
        C0**5 * h_hi < D**5,
        "cutoff_upper_violated",
        f"n={n}: C0*h^(1/5) >= D",
    )

    # Exact even weights in [4, C0 * h^(1/5)].
    # Certify max even k with k^5 <= C0^5 * h.
    k_lo = 0
    k_hi = 0
    for k in range(4, D, 2):
        if k**5 <= C0**5 * h_lo:
            k_lo = k
        if k**5 <= C0**5 * h_hi:
            k_hi = k
    check(k_lo == k_hi, "k_max_cert", f"k_lo={k_lo}, k_hi={k_hi}")
    r_actual = 0 if k_lo < 4 else (k_lo - 4) // 2 + 1
    check(k_lo <= D - 2, "band_strict_below_D", f"k_max={k_lo}, D={D}")

    # 10. Exact Family.md line 64-65 inequality:
    # log(2*B/(ell^(e-1)*C)) < log(4D) - log n - (e-1) log ell
    #                        <= -(5/3) log n + log(4D) + 2 log ell + (2/3) log(10^6).
    ln_4D = ln_interval(4 * D, 200)
    lhs_log = interval_sub(
        ln_interval(2 * B, 200),
        interval_add(interval_scale(e - 1, ln_ell), ln_interval(C, 200)),
    )
    mid_log = interval_sub(
        ln_4D,
        interval_add(ln_n, interval_scale(e - 1, ln_ell)),
    )
    rhs_log = interval_add(
        interval_sub(ln_4D, interval_scale(Fraction(5, 3), ln_n)),
        interval_add(interval_scale(2, ln_ell), interval_scale(Fraction(2, 3), ln_1e6)),
    )
    check(lhs_log[1] < mid_log[0], "deg_bound_step1", f"n={n}")
    # Since n is odd and N is either irrational or even, n < N strictly, so mid_log[1] < rhs_log[0].
    check(mid_log[1] < rhs_log[0], "deg_bound_step2", f"n={n}")
    # Also check exact tight bracket for (e-1) log ell vs (2/3) log n (strict interval inequalities):
    ln_5e5 = ln_interval(5 * 10**5, 200)
    em1_ln = interval_scale(e - 1, ln_ell)
    low_em1 = interval_sub(
        interval_scale(Fraction(2, 3), ln_n),
        interval_add(interval_scale(Fraction(2, 3), ln_1e6), interval_scale(2, ln_ell)),
    )
    high_em1 = interval_sub(
        interval_scale(Fraction(2, 3), ln_n),
        interval_add(interval_scale(Fraction(2, 3), ln_5e5), interval_scale(2, ln_ell)),
    )
    check(low_em1[1] < em1_ln[0] and em1_ln[1] < high_em1[0], "e_log_l_bracket", f"n={n}")

    return {
        "n": n,
        "p_A": fac_nm2[0][0],
        "p_C": fac_n[0][0],
        "num_factors_nm2": len(fac_nm2),
        "num_factors_n": len(fac_n),
        "v_ell_B": v_ell_B,
        "v2_B": v2_B,
        "k_max_even": k_lo,
        "r_actual": r_actual,
    }


def run_exact_family25_sieve(
    ell: int,
    C0: Fraction,
    expected_e: int,
    require_full_band: bool = False,
    sample_count: int = 6,
) -> dict:
    """Run the full-interval exact squarefree progression sieve of
    rounds/025/Family.md and verify every step of the proof."""
    e = family25_e(ell, C0, margin=12)
    check(e == expected_e, "family25_e_match", f"ell={ell}, C0={C0}: e={e} != {expected_e}")
    cutoff_info = verify_family25_cutoff(ell, C0, e, require_full_band=require_full_band)

    D = ell - 1
    q = ell ** (e + 1)
    step = 2 * q
    r2q = 1 + ell**e + q
    check(r2q % 2 == 1 and r2q % q == (1 + ell**e) % q, "r2q_check", f"r2q={r2q}")

    # Exact integer endpoints of (N/2, N] where N^2 = 10^12 * q^3.
    N_sq = 10**12 * q**3
    n_hi = isqrt(N_sq)
    n_lo = isqrt(N_sq // 4) + 1
    check(n_hi * n_hi <= N_sq < (n_hi + 1) ** 2, "n_hi_cert", f"n_hi={n_hi}")
    check(4 * (n_lo - 1) ** 2 <= N_sq < 4 * n_lo * n_lo, "n_lo_cert", f"n_lo={n_lo}")

    # First progression element >= n_lo.
    rem = (r2q - n_lo) % step
    n_first = n_lo + rem
    check(n_first >= n_lo and n_first % step == r2q, "n_first_cert", f"n_first={n_first}")
    L = (n_hi - n_first) // step + 1 if n_first <= n_hi else 0
    check(L > 0, "candidates_pos", f"L={L}")
    # Family.md line 21: L >= N/(4q) - 1 <=> 16*(L+1)^2 >= 10^12 * q.
    check(16 * (L + 1) ** 2 >= 10**12 * q, "cand_lower_bound", f"L={L}, q={q}")

    # Exact split Y = floor(y) where y = N^(1/3), so Y^6 <= N^2 < (Y+1)^6.
    Y = iroot(N_sq, 6)
    max_p = isqrt(n_hi)
    primes = sieve_primes(max_p)

    # Sieve flags (1 = survivor, 0 = excluded).
    flags = bytearray(b"\x01") * L

    # --- Small primes p <= y (p != 2, ell) ---
    small_excl_union = 0
    inv_sq_sum = Fraction(0)
    for p in primes:
        if p > Y:
            break
        if p == 2 or p == ell:
            continue
        p2 = p * p
        inv_p2_step = pow(step, -1, p2)
        excl_p = 0
        for delta in (0, 2):
            start = ((delta - n_first) * inv_p2_step) % p2
            if start < L:
                cnt = (L - 1 - start) // p2 + 1
                excl_p += cnt
                flags[start::p2] = bytes(cnt)
        # Family.md line 21 per-prime bound: excl_p <= 2N/(4qp^2) + 2
        if excl_p > 2:
            check(
                (2 * p2 * (excl_p - 2)) ** 2 <= 10**12 * q,
                "small_prime_excl_bound",
                f"p={p}, excl_p={excl_p}",
            )
        small_excl_union += excl_p
        inv_sq_sum += Fraction(1, p2)

    # Family.md line 23: 2 * sum_{m >= 3} m^-2 <= 8/9.
    check(2 * inv_sq_sum < Fraction(8, 9), "small_prime_series", f"sum={2*inv_sq_sum}")
    # Family.md small-prime combined bound:
    # small_excl_union <= (8/9)*(N/(4q)) + 2*y = (2001800/9)*sqrt(q).
    check(
        (9 * small_excl_union) ** 2 <= 2001800**2 * q,
        "small_prime_total_bound",
        f"small_excl_union={small_excl_union}",
    )

    # --- Large primes p > y (p != ell) ---
    large_hits = 0
    for p in primes:
        if p <= Y or p == ell:
            continue
        p2 = p * p
        inv_p2_step = pow(step, -1, p2)
        for delta in (0, 2):
            start = ((delta - n_first) * inv_p2_step) % p2
            if start < L:
                cnt = (L - 1 - start) // p2 + 1
                large_hits += cnt
                flags[start::p2] = bytes(cnt)

    # Independent verification of Family.md lines 25-27 large-prime root-class bound:
    # For each 1 <= m <= Y with ell nmid m and delta in {0, 2}, count positive
    # integers p <= floor(sqrt(N/m)) in the <= 2 square-root classes mod q.
    root_class_count = 0
    # Also sum 4*(1 + sqrt(N/m)/q) with exact 2^64-scaled ceiling.
    scale64 = 1 << 64
    scale256 = 1 << 256
    sum_4_formula_scaled = 0
    for m in range(1, Y + 1):
        # Upper bound for sqrt(N/m) = (N^2 / m^2)^(1/4):
        # (u_m / 2^64) >= sqrt(N/m).
        val_scaled = iroot((N_sq * scale256) // (m * m), 4) + 1
        sum_4_formula_scaled += 4 * (q * scale64 + val_scaled)
        if m % ell == 0:
            continue
        inv_m = pow(m, -1, q)
        p_cap = iroot(N_sq // (m * m), 4)
        for delta in (0, 2):
            u = ((r2q - delta) * inv_m) % q
            roots = sqrt_mod_prime_power(u, ell, e + 1)
            for a in roots:
                if a <= p_cap:
                    root_class_count += (p_cap - a) // q + 1

    # Chain of exact inequalities from Family.md lines 25-27:
    # large_hits <= root_class_count <= sum_{m <= Y} 4*(1 + sqrt(N/m)/q) <= 4*N/y^2 + 8*N/(q*y).
    check(
        large_hits <= root_class_count,
        "large_hits_vs_roots",
        f"large_hits={large_hits}, root_class_count={root_class_count}",
    )
    check(
        root_class_count * q * scale64 <= sum_4_formula_scaled,
        "roots_vs_4_formula",
        f"root_class_count={root_class_count}",
    )
    # 4*N/y^2 + 8*N/(q*y) = 400*sqrt(q) + 80000.
    # Verify sum_4_formula_scaled / (q * scale64) <= 400*sqrt(q) + 80000.
    lhs_large_num = sum_4_formula_scaled - 80000 * q * scale64
    if lhs_large_num > 0:
        check(
            lhs_large_num * lhs_large_num <= (400 * q * scale64) ** 2 * q,
            "large_formula_bound",
            f"ell={ell}, e={e}",
        )

    # Exact survivor count vs Family.md line 31 guaranteed lower bound:
    # survivors >= (244600/9)*sqrt(q) - 80001.
    surv_count = sum(flags)
    lb_floor = isqrt(244600**2 * q) // 9 - 80001
    check(
        surv_count > 0 and (9 * (surv_count + 80001)) ** 2 > 244600**2 * q,
        "survivor_lower_bound",
        f"surv_count={surv_count}, lb_floor={lb_floor}",
    )

    # Select sample survivors across the interval (first, middle, last) and verify each.
    surv_indices: list[int] = []
    # First few
    for idx, val in enumerate(flags):
        if val:
            surv_indices.append(idx)
            if len(surv_indices) >= max(2, sample_count // 2):
                break
    # Middle
    mid = L // 2
    for idx in range(mid, L):
        if flags[idx]:
            if idx not in surv_indices:
                surv_indices.append(idx)
            break
    # Last few
    tail: list[int] = []
    for idx in range(L - 1, -1, -1):
        if flags[idx]:
            if idx not in surv_indices:
                tail.append(idx)
            if len(tail) >= max(2, sample_count - len(surv_indices)):
                break
    surv_indices.extend(reversed(tail))

    verified_samples = []
    for idx in surv_indices:
        n_val = n_first + idx * step
        info = verify_family25_survivor(n_val, ell, C0, e, primes, primes)
        if require_full_band:
            check(
                info["r_actual"] == D // 2 - 2,
                "survivor_full_band",
                f"n={n_val}: r={info['r_actual']} != {D // 2 - 2}",
            )
        verified_samples.append(info)

    return {
        "ell": ell,
        "D": D,
        "C0": C0,
        "e": e,
        "q": q,
        "n_lo": n_lo,
        "n_hi": n_hi,
        "Y": Y,
        "candidates": L,
        "small_excl_union": small_excl_union,
        "large_hits": large_hits,
        "root_class_count": root_class_count,
        "survivors": surv_count,
        "lb_floor": lb_floor,
        "first_survivor": verified_samples[0],
        "last_survivor": verified_samples[-1],
        "verified_samples": len(verified_samples),
        "full_band": cutoff_info["full_band"],
    }


# ---------------------------------------------------------------------------
# Section 3: rounds/024/Family.md, rounds/024/Growing.md, rounds/023/prior.md
# ---------------------------------------------------------------------------


def verify_excessive_depth_free(n: int, D: int, ell: int, U: int) -> None:
    """Verify no prime p > D (p != ell) satisfies p^ceil(p/D) | n or n-2."""
    # Only primes with p^ceil(p/D) <= U can divide n or n-2 (since p^ceil(p/D) >= 2^(p/D)).
    limit = D * U.bit_length()
    for p in sieve_primes(limit):
        if p <= D or p == ell:
            continue
        exp = (p + D - 1) // D
        b = p**exp
        if b > U:
            continue
        check(
            n % b != 0 and (n - 2) % b != 0,
            "excessive_depth_found",
            f"n={n}, p={p}, p^{exp} divides base",
        )


def run_family24_checks() -> dict:
    """Exact verification of rounds/024/Family.md & family-review.md:
    all 6 survivor counts, first survivor, exact B depth ord_ell(B) = e,
    witness depths (D, e, D) at (3, ell, 5), and no excessive depths."""
    expected_counts = {
        (5, 11): (115, 14030),
        (7, 29): (818, 686870),
        (9, 19): (348, 125749),
    }
    results = {}
    for (D, ell), exp_pair in expected_counts.items():
        got_counts = []
        for idx_e, e in enumerate((ell, ell * ell)):
            q = ell ** (e + 1)
            # Least positive root modulo ell of x^D - (x-2)^D == 0.
            r0 = next(t for t in range(1, ell) if (pow(t, D, ell) - pow(t - 2, D, ell)) % ell == 0)
            check(r0 != 0 and r0 != 2, "root_nontrivial", f"D={D}, ell={ell}, r0={r0}")
            # Derivative F'(r0) = D*(r0^(D-1) - (r0-2)^(D-1)) must be an ell-unit.
            deriv = (D * (pow(r0, D - 1, ell) - pow(r0 - 2, D - 1, ell))) % ell
            check(deriv != 0, "root_simple", f"D={D}, ell={ell}, r0={r0}")
            # Hensel lift r0 to unique root modulo q = ell^(e+1).
            r = r0
            mod = ell
            while mod < q:
                next_mod = min(mod * mod, q)
                f_val = (pow(r, D, next_mod) - pow(r - 2, D, next_mod)) % next_mod
                fp_val = (D * (pow(r, D - 1, next_mod) - pow(r - 2, D - 1, next_mod))) % next_mod
                r = (r - f_val * pow(fp_val, -1, next_mod)) % next_mod
                mod = next_mod
            # Shift by ell^e modulo q to get exact valuation e.
            r = (r + ell**e) % q
            # Combine with r == 5 (mod 450).
            M = 450 * q
            r = r + q * (((5 - r) * pow(q, -1, 450)) % 450)
            check(r % 450 == 5, "mod_450", f"r={r}")
            # Exact valuation check via modular exponentiation (fast even for e = 841).
            f_mod_qe = (pow(r, D, ell**e) - pow(r - 2, D, ell**e)) % (ell**e)
            f_mod_q = (pow(r, D, q) - pow(r - 2, D, q)) % q
            check(f_mod_qe == 0 and f_mod_q != 0, "wrong_B_valuation", f"D={D}, ell={ell}, e={e}")

            J = e * e
            U = 2 * M * J
            flags = bytearray(b"\x01") * J
            for p in sieve_primes(D * U.bit_length()):
                if p <= D or p == ell:
                    continue
                b = p ** ((p + D - 1) // D)
                if b > U:
                    continue
                inv_M = pow(M, -1, b)
                for delta in (0, 2):
                    start = ((delta - r) * inv_M - J) % b
                    if start < J:
                        flags[start::b] = bytes(len(flags[start::b]))

            cnt = sum(flags)
            check(cnt == exp_pair[idx_e], "family24_count", f"D={D}, ell={ell}, e={e}: {cnt}")
            got_counts.append(cnt)

            # Inspect first and last survivors in detail.
            first_i = next(i for i, v in enumerate(flags) if v)
            last_i = len(flags) - 1 - next(i for i, v in enumerate(reversed(flags)) if v)
            first_n = r + M * (J + first_i)
            last_n = r + M * (J + last_i)
            if (D, ell, e) == (5, 11, 11):
                check(first_n == 171146259327429455, "first_survivor_D5", f"got {first_n}")

            for cand_n in (first_n, last_n):
                check(M * J < cand_n <= U, "family24_range", f"cand_n={cand_n}")
                check(cand_n % 2 == 1 and gcd(cand_n, cand_n - 2) == 1, "family24_coprime", "")
                # Witness depths at 3, ell, 5: ord_3(n-2) = 1 -> ord_3(A) = D;
                # ord_5(n) = 1 -> ord_5(C) = D; ord_ell(F(n)) = e.
                check(p_adic_val(cand_n - 2, 3) == 1, "witness_3", f"n={cand_n}")
                check(p_adic_val(cand_n, 5) == 1, "witness_5", f"n={cand_n}")
                check(cand_n % ell != 0 and (cand_n - 2) % ell != 0, "ell_unit_24", "")
                fb_e = (pow(cand_n, D, ell**e) - pow(cand_n - 2, D, ell**e)) % (ell**e)
                fb_q = (pow(cand_n, D, q) - pow(cand_n - 2, D, q)) % q
                check(fb_e == 0 and fb_q != 0, "wrong_B_valuation", f"D={D}, ell={ell}, e={e}")
                verify_excessive_depth_free(cand_n, D, ell, U)

        results[(D, ell)] = tuple(got_counts)
    return results


def growing24_e(ell: int, C0: Fraction, margin: int = 12, original_buggy_scale: bool = False) -> int:
    """Compute e for rounds/024/Growing.md (corrected scale by default)."""
    D = ell - 1
    denom = (2 * C0) ** 5 if original_buggy_scale else C0**5
    num = Fraction(D**4, 1) / denom
    return floor_div_ln(num, ell) - margin


def verify_growing24_envelope(
    ell: int,
    C0: Fraction,
    e: int,
    require_full_band: bool = False,
    bits: int = 256,
) -> dict:
    """Verify exact Growing.md / growing-review.md height envelope, strict cutoff,
    and sieve discard proportion bound using exact rational interval arithmetic."""
    D = ell - 1
    check(ell >= 3 and is_prime_exact(ell) and C0 > 0 and e >= 1, "grow_dom", f"ell={ell}")

    ln_ell = ln_interval(ell, bits)
    ln_900 = ln_interval(900, bits)
    ln_450 = ln_interval(450, bits)
    ln_e = ln_interval(e, bits)
    ln_2 = ln2_interval(bits)

    # U = 2 * M * J = 900 * ell^(e+1) * e^2;  MJ = 450 * ell^(e+1) * e^2.
    log_U = interval_add(
        ln_900,
        interval_add(interval_scale(e + 1, ln_ell), interval_scale(2, ln_e)),
    )
    log_MJ = interval_add(
        ln_450,
        interval_add(interval_scale(e + 1, ln_ell), interval_scale(2, ln_e)),
    )

    # Strict cutoff: C0^5 * log U < D^4  <=>  C0 * h^(1/5) < D.
    limit_val = Fraction(D**4, 1) / (C0**5)
    check(
        log_U[1] < limit_val,
        "cutoff_upper_violated",
        f"Growing.md ell={ell}, C0={C0}, e={e}: C0^5 * log U >= D^4",
    )

    # Discarded proportion bound: 2/D + 2*D*log2(U)/e^2 < 1.
    log2_U = interval_div_pos(log_U, ln_2)
    disc_hi = Fraction(2, D) + Fraction(2 * D, e * e) * log2_U[1]
    check(
        disc_hi < 1,
        "growing_discard_bound",
        f"ell={ell}, C0={C0}: discard_hi={disc_hi.numerator}/{disc_hi.denominator}",
    )

    full_band = (D >= 6) and ((D - 2) ** 5 <= C0**5 * D * log_MJ[0])
    if require_full_band:
        check(full_band, "growing_full_band", f"ell={ell}, C0={C0}")

    # Exact rational interval for (2*h^(1/5)/D)^5 = 32 * h / D^5 = 32 * log(n) / D^4.
    coeff5_lo = Fraction(32, D**4) * log_MJ[0]
    coeff5_hi = Fraction(32, D**4) * log_U[1]

    return {
        "ell": ell,
        "D": D,
        "C0": C0,
        "e": e,
        "log_MJ": log_MJ,
        "log_U": log_U,
        "disc_hi": disc_hi,
        "full_band": full_band,
        "coeff5_interval": (coeff5_lo, coeff5_hi),
    }


def run_growing24_concrete_sieve(ell: int, C0: Fraction) -> dict:
    """Run concrete progression sieve for rounds/024/Growing.md (corrected scale)
    and verify exact survivors, B depth, witnesses (3, ell, 5), and cutoff."""
    e = growing24_e(ell, C0, margin=12)
    env = verify_growing24_envelope(ell, C0, e, require_full_band=True)
    D = ell - 1
    q = ell ** (e + 1)
    M = 450 * q
    J = e * e
    U = 2 * M * J

    # r == 1 + ell^e (mod q), r == 5 (mod 450).
    r = (1 + ell**e) % q
    r = r + q * (((5 - r) * pow(q, -1, 450)) % 450)
    check(r % 450 == 5 and r % q == (1 + ell**e) % q, "grow_r", f"r={r}")

    flags = bytearray(b"\x01") * J
    for p in sieve_primes(D * U.bit_length()):
        if p <= D or p == ell:
            continue
        b = p ** ((p + D - 1) // D)
        if b > U:
            continue
        inv_M = pow(M, -1, b)
        for delta in (0, 2):
            start = ((delta - r) * inv_M - J) % b
            if start < J:
                flags[start::b] = bytes(len(flags[start::b]))

    surv_cnt = sum(flags)
    check(surv_cnt > 0, "grow_survivors_pos", f"ell={ell}, C0={C0}")
    first_i = next(i for i, v in enumerate(flags) if v)
    n_surv = r + M * (J + first_i)
    check(M * J < n_surv <= U, "grow_range", f"n={n_surv}")
    check(n_surv % 2 == 1 and gcd(n_surv, n_surv - 2) == 1, "grow_coprime", "")
    check(p_adic_val(n_surv - 2, 3) == 1 and p_adic_val(n_surv, 5) == 1, "grow_w35", "")
    # Exact B depth ord_ell(n^D - (n-2)^D) == e and exact leading residue -2*ell^e (mod q).
    fb_q = (pow(n_surv, D, q) - pow(n_surv - 2, D, q)) % q
    check(fb_q == (-2 * ell**e) % q, "wrong_B_valuation", f"ell={ell}, e={e}")
    verify_excessive_depth_free(n_surv, D, ell, U)
    # Check actual survivor height strictly satisfies C0^5 * ln(n) < D^4.
    ln_n = ln_interval(n_surv, 200)
    check(C0**5 * ln_n[1] < D**4, "cutoff_upper_violated", f"n={n_surv}")

    return {
        "ell": ell,
        "D": D,
        "C0": C0,
        "e": e,
        "J": J,
        "survivors": surv_cnt,
        "first_n": n_surv,
        "disc_hi": env["disc_hi"],
    }


def run_large_scale_envelopes() -> dict:
    """Verify all 16 large-scale envelopes for BOTH rounds/024/Growing.md
    (corrected vs original scale) and rounds/025/Family.md."""
    ells = (101, 251, 1009, 100003)
    C0s = (Fraction(1, 2), Fraction(1), Fraction(2), Fraction(4))
    growing_checked = 0
    family25_checked = 0
    coeff_table = {}

    for ell in ells:
        for C0 in C0s:
            # 1. Growing.md corrected scale
            e_g = growing24_e(ell, C0, margin=12)
            env_g = verify_growing24_envelope(ell, C0, e_g, require_full_band=True)
            growing_checked += 1

            # 2. Family.md (round 25) scale
            e_f = family25_e(ell, C0, margin=12)
            env_f = verify_family25_cutoff(ell, C0, e_f, require_full_band=True)
            # Verify Family.md line 45 gap: 0 < D - C0 * h^(1/5) < 18 * C0^5 * log(ell) / D^3.
            D = ell - 1
            ln_ell = ln_interval(ell, 200)
            check(D**5 - C0**5 * env_f["h_max_hi"] > 0, "f25_gap_pos", f"ell={ell}")
            gap_upper = Fraction(18, D**3) * (C0**5) * ln_ell[1]
            if gap_upper < D:
                check(
                    (D - gap_upper) ** 5 < C0**5 * env_f["h_min_lo"],
                    "f25_gap_explicit_O",
                    f"ell={ell}, C0={C0}",
                )
            # Verify leading total degree coefficient at large ell is close to -5/6:
            # r * (-(log N) - (e-1)*log ell) / h_max_hi
            r_full = D // 2 - 2
            num_deg_lo = r_full * (env_f["log_N_half"][0] + (e_f - 1) * ln_ell[0])
            num_deg_hi = r_full * (env_f["log_N"][1] + (e_f - 1) * ln_ell[1])
            ratio_lo = num_deg_lo / env_f["h_max_hi"]
            ratio_hi = num_deg_hi / env_f["h_min_lo"]
            # Must converge to 5/6 as ell grows: check within 1/10 at ell >= 101 and 1/10000 at ell = 100003.
            tol = Fraction(1, 10000) if ell == 100003 else Fraction(1, 10)
            check(
                abs(ratio_lo - Fraction(5, 6)) < tol and abs(ratio_hi - Fraction(5, 6)) < tol,
                "f25_total_deg_coeff",
                f"ell={ell}, C0={C0}",
            )
            family25_checked += 1

            # 3. growing-review.md line 36 leading coefficient comparison at ell = 100003.
            if ell == 100003:
                target_corr = Fraction(2, 1) / C0
                c5_lo, c5_hi = env_g["coeff5_interval"]
                eps = Fraction(1, 10**6)
                check(
                    (target_corr - eps) ** 5 < c5_lo and c5_hi < (target_corr + eps) ** 5,
                    "corr_coeff_match",
                    f"C0={C0}: replacement coeff != 2/C0",
                )
                # Original (uncorrected) scale gives 1/C0 instead of 2/C0.
                e_orig = growing24_e(ell, C0, margin=12, original_buggy_scale=True)
                env_orig = verify_growing24_envelope(ell, C0, e_orig, require_full_band=False)
                target_orig = Fraction(1, 1) / C0
                o5_lo, o5_hi = env_orig["coeff5_interval"]
                check(
                    (target_orig - eps) ** 5 < o5_lo and o5_hi < (target_orig + eps) ** 5,
                    "orig_coeff_match",
                    f"C0={C0}: original coeff != 1/C0",
                )
                coeff_table[C0] = (target_orig, target_corr)

    return {
        "growing_checked": growing_checked,
        "family25_checked": family25_checked,
        "coeff_table_100003": coeff_table,
    }


def run_prior23_checks() -> dict:
    """Exact replay of rounds/023/prior.md and sieve-review.md:
    D = 5, ell = 11, F(x) = x^5 - (x-2)^5, root lifting through 11^132,
    exact sieve lower bounds for k = 1 (218954) and k = 11 (48147011176),
    and full-interval squarefree sieve at k = 1."""
    ell = 11
    D = 5
    # Verify F(5) = 2882 == 99 (mod 121) and F'(5) = 2720 == 3 (mod 11).
    F5 = 5**5 - 3**5
    Fp5 = 5 * (5**4 - 3**4)
    check(F5 == 2882 and F5 % 121 == 99, "prior23_F5", f"F5={F5}")
    check(Fp5 == 2720 and Fp5 % 11 == 3, "prior23_Fp5", f"Fp5={Fp5}")

    # Hensel lift root r == 5 (mod 11) through modulus 11^132 and test all 10 nonroot lifts
    # for k in (1, 11, 121).
    r_lift = 5
    mod = 11
    target_mod = 11**132
    while mod < target_mod:
        next_mod = min(mod * mod, target_mod)
        fv = (pow(r_lift, D, next_mod) - pow(r_lift - 2, D, next_mod)) % next_mod
        fpv = (D * (pow(r_lift, D - 1, next_mod) - pow(r_lift - 2, D - 1, next_mod))) % next_mod
        r_lift = (r_lift - fv * pow(fpv, -1, next_mod)) % next_mod
        mod = next_mod
    check(
        (pow(r_lift, D, target_mod) - pow(r_lift - 2, D, target_mod)) % target_mod == 0,
        "prior23_lift132",
        "lift through 11^132",
    )

    for k_exp in (1, 11, 121):
        Q = 11**k_exp
        q = 11 * Q
        r_base = r_lift % q
        # Exactly 10 of the 11 lifts r_base + j*Q (mod q) have exact valuation k_exp.
        nonroot_count = 0
        for j in range(11):
            cand = (r_base + j * Q) % q
            val_Q = (pow(cand, D, Q) - pow(cand - 2, D, Q)) % Q
            val_q = (pow(cand, D, q) - pow(cand - 2, D, q)) % q
            check(val_Q == 0, "prior23_val_Q", f"k={k_exp}, j={j}")
            if val_q != 0:
                nonroot_count += 1
        check(nonroot_count == 10, "prior23_ten_lifts", f"k={k_exp}: {nonroot_count}")

    # Exact sieve lower bounds from sieve-review.md line 17:
    # k = 1 -> t = 11 -> floor((10^6/36 - 600)*11 - 80001) = 218954
    # k = 11 -> t = 11^6 -> floor((10^6/36 - 600)*11^6 - 80001) = 48147011176
    lb_k1 = (244600 * 11) // 9 - 80001
    lb_k11 = (244600 * (11**6)) // 9 - 80001
    check(lb_k1 == 218954, "prior23_lb_k1", f"got {lb_k1}")
    check(lb_k11 == 48147011176, "prior23_lb_k11", f"got {lb_k11}")

    # Full-interval exact squarefree sieve at k = 1 (q = 121, N = 1_331_000_000):
    # r = 5 (already odd, F(5) == 99 mod 121 so ord_11 F(5) = 1!).
    q = 121
    step = 2 * q
    r2q = 5
    N = 10**6 * (11**3)
    n_lo = N // 2 + 1
    n_hi = N
    n_first = n_lo + ((r2q - n_lo) % step)
    L = (n_hi - n_first) // step + 1
    flags = bytearray(b"\x01") * L
    primes = sieve_primes(isqrt(n_hi))
    for p in primes:
        if p == 2 or p == 11:
            continue
        p2 = p * p
        inv_s = pow(step, -1, p2)
        for delta in (0, 2):
            start = ((delta - n_first) * inv_s) % p2
            if start < L:
                flags[start::p2] = bytes(len(flags[start::p2]))
    surv_k1 = sum(flags)
    check(surv_k1 >= lb_k1, "prior23_surv_k1", f"surv={surv_k1} < {lb_k1}")
    first_n = n_first + next(i for i, v in enumerate(flags) if v) * step
    check(
        certify_squarefree_cbrt(first_n, primes)
        and certify_squarefree_cbrt(first_n - 2, primes),
        "prior23_first_sqfree",
        f"n={first_n}",
    )
    B_first = first_n**5 - (first_n - 2) ** 5
    check(p_adic_val(B_first, 11) == 1, "prior23_first_val", f"n={first_n}")

    return {
        "lb_k1": lb_k1,
        "lb_k11": lb_k11,
        "surv_k1": surv_k1,
        "first_n_k1": first_n,
    }


# ---------------------------------------------------------------------------
# Section 4: rounds/025/Status.md anti-Hint check & explicit negative controls
# ---------------------------------------------------------------------------


def verify_status_index_invariance(a: int, t: int, c: int, use_sum: bool = True) -> None:
    """Verify basis-change invariance of the index exponent under z -> p^c z,
    which maps (a, t) -> (a - c, t + c) (rounds/025/Status.md line 10)."""
    if use_sum:
        before = a + t
        after = (a - c) + (t + c)
    else:
        # Hint.md's erroneous subtraction sign:
        before = a - t
        after = (a - c) - (t + c)
    check(
        before == after,
        "basis_change_sign_error",
        f"use_sum={use_sum}, a={a}, t={t}, c={c}: {before} != {after}",
    )


def assert_fails_with(expected_code: str, fn, *args, **kwargs) -> str:
    """Execute a negative control and assert it fails with expected_code."""
    global NEGATIVE_CONTROL_COUNT
    try:
        fn(*args, **kwargs)
    except VerificationError as exc:
        check(
            exc.code == expected_code,
            "neg_ctrl_wrong_code",
            f"expected {expected_code}, got {exc.code}: {exc.detail}",
        )
        NEGATIVE_CONTROL_COUNT += 1
        return f"REJECTED as expected [{exc.code}]: {exc.detail}"
    raise VerificationError(
        "neg_ctrl_unexpected_pass",
        f"Negative control unexpectedly passed (expected {expected_code})",
    )


def run_status_and_negative_controls(sieve_ref: dict) -> list[str]:
    """Run Status.md invariance tests and 5 explicit negative controls."""
    # Positive Status.md basis-change invariance across 7 * 9 * 11 = 693 cases.
    for j in range(7):
        for a in range(-4, 5):
            t = j - a
            for c in range(-5, 6):
                verify_status_index_invariance(a, t, c, use_sum=True)

    logs: list[str] = []

    # NC1: Wrong cutoff in rounds/025/Family.md (omitting the -12 margin).
    # Without -12, e_bad + 1 > 2*D^4 / (3*C0^5*ln(ell)), so log N > D^4/C0^5 => C0*h^(1/5) > D!
    e_f25_bad = family25_e(101, Fraction(1), margin=0)
    logs.append(
        "NC1 (Family.md wrong cutoff, margin=0): "
        + assert_fails_with("cutoff_upper_violated", verify_family25_cutoff, 101, Fraction(1), e_f25_bad)
    )

    # NC2a: Wrong cutoff in rounds/024/Growing.md (omitting the -12 margin).
    e_g24_bad = growing24_e(101, Fraction(1), margin=0)
    logs.append(
        "NC2a (Growing.md wrong cutoff, margin=0): "
        + assert_fails_with("cutoff_upper_violated", verify_growing24_envelope, 101, Fraction(1), e_g24_bad)
    )

    # NC2b: Uncorrected Growing.md scale (2*C0)^5 failing the replacement 2/C0 leading coefficient.
    def check_replacement_coeff_on_original() -> None:
        C0 = Fraction(2)
        e_orig = growing24_e(100003, C0, margin=12, original_buggy_scale=True)
        env = verify_growing24_envelope(100003, C0, e_orig, require_full_band=False)
        target_corr = Fraction(2, 1) / C0  # 1, whereas original gives 1/2
        eps = Fraction(1, 10)
        check(
            (target_corr - eps) ** 5 < env["coeff5_interval"][0],
            "uncorrected_scale_too_weak",
            f"C0=2 original scale gives coeff ~ 1/2 < 1 - 1/10",
        )

    logs.append(
        "NC2b (Growing.md uncorrected (2*C0)^5 scale): "
        + assert_fails_with("uncorrected_scale_too_weak", check_replacement_coeff_on_original)
    )

    # NC3: Perturbed B valuation on a genuine Family.md survivor (ell=7, C0=2, e=1, q=49).
    # We test TWO perturbations:
    #   (3a) Shift survivor n to exact root mod q (n' == 1 mod q, ord_7(F(n')) >= 2 > e=1).
    #   (3b) Shift survivor n by 2*ell^0 = 2 (wait: keep odd and n' == 1 + 2*ell^0 -> ord_7(F(n')) = 0 != e=1).
    ell_ref = sieve_ref["ell"]  # 7
    C0_ref = sieve_ref["C0"]    # 2
    e_ref = sieve_ref["e"]      # 1
    q_ref = sieve_ref["q"]      # 49
    D_ref = ell_ref - 1
    n_good = sieve_ref["first_survivor"]["n"]

    def check_B_valuation_only(n_cand: int, ell_c: int, e_c: int) -> None:
        D_c = ell_c - 1
        B_c = n_cand**D_c - (n_cand - 2) ** D_c
        v = p_adic_val(B_c, ell_c)
        check(v == e_c, "wrong_B_valuation", f"n={n_cand}: ord_{ell_c}(B)={v} != {e_c}")

    # (3a) Subtract ell^e (if odd, subtract ell^e + q so n_pert stays odd and == 1 mod q):
    # Note n_good == 1 + ell^e (mod q) and n_good is odd; ell^e is odd, q is odd, so ell^e + q is even!
    n_exact_root = n_good - (ell_ref**e_ref + q_ref)
    check(n_exact_root % 2 == 1 and n_exact_root % q_ref == 1, "nc3a_setup", "")
    logs.append(
        "NC3a (Perturbed B valuation, exact root mod q => ord_ell(B) >= e+1): "
        + assert_fails_with("wrong_B_valuation", check_B_valuation_only, n_exact_root, ell_ref, e_ref)
    )

    # (3b) Shift by +(ell - 1) (even shift => stays odd, residue mod ell becomes 0 => ord_ell(B) = 0):
    # Note: for D = ell - 1, Fermat's Little Theorem gives F(x) == 0 (mod ell) for all x != 0, 2 (mod ell),
    # so hitting ord_ell(B) = 0 requires ell | n or ell | (n - 2).
    n_nonroot = n_good + (ell_ref - 1)
    check(n_nonroot % 2 == 1 and n_nonroot % ell_ref == 0, "nc3b_setup", "")
    logs.append(
        "NC3b (Perturbed B valuation, ell | n => ord_ell(B) = 0): "
        + assert_fails_with("wrong_B_valuation", check_B_valuation_only, n_nonroot, ell_ref, e_ref)
    )

    # (3c) At e = 2 (ell = 5, q = 125): lift with error at ell^1 instead of ell^2 => ord_5(B) = 1 != 2.
    n_lower_val = 1 + 5 + 125  # odd, == 1 + 5 (mod 125), so ord_5(F(n)) = 1 != 2
    logs.append(
        "NC3c (Perturbed B valuation at e=2, ord_5(B)=1 != 2): "
        + assert_fails_with("wrong_B_valuation", check_B_valuation_only, n_lower_val, 5, 2)
    )

    # NC4: Non-squarefree candidate in (N/2, N] that STILL satisfies parity, congruence mod q,
    # and exact B depth ord_7(B) = 1, but has 3^2 | n (eliminated by squarefree sieve).
    step_ref = 2 * q_ref
    inv_step_9 = pow(step_ref, -1, 9)
    delta_steps = ((-n_good) * inv_step_9) % 9
    n_nonsq = n_good + delta_steps * step_ref
    if n_nonsq > sieve_ref["n_hi"]:
        n_nonsq -= 9 * step_ref
    check(n_nonsq % 9 == 0 and n_nonsq % 2 == 1 and n_nonsq % q_ref == (1 + ell_ref**e_ref) % q_ref, "nc4_setup", "")
    # Confirm it passes B valuation on its own, then MUST fail verify_family25_survivor!
    check_B_valuation_only(n_nonsq, ell_ref, e_ref)
    primes_ref = sieve_primes(isqrt(sieve_ref["n_hi"]))
    logs.append(
        "NC4 (Non-squarefree candidate with 3^2 | n and valid ord_7(B)=1): "
        + assert_fails_with(
            "not_squarefree",
            verify_family25_survivor,
            n_nonsq,
            ell_ref,
            C0_ref,
            e_ref,
            primes_ref,
            primes_ref,
        )
    )

    # NC5: Wrong Hint.md subtraction sign fails basis-change invariance (Status.md line 10).
    logs.append(
        "NC5 (Hint.md subtraction sign under basis rescaling z -> p*z): "
        + assert_fails_with("basis_change_sign_error", verify_status_index_invariance, 1, 1, 1, False)
    )

    return logs


def main() -> None:
    self_test_primitives()
    print("=== Section 1: Exact arithmetic & certified rational ln primitives PASSED ===")

    # Section 2: Full-interval exact squarefree progression sieves (rounds/025/Family.md)
    # Covers odd e (exact integer N), even e (irrational N), smallest prime ell=3,
    # and nonempty exact weight bands r = D/2 - 2 >= 1 (ell = 7, 11).
    f25_cases = [
        # (ell, C0, expected_e, require_full_band)
        (3, Fraction(14, 15), 1, False),   # smallest odd prime, e=1 (odd), q=9
        (3, Fraction(12, 13), 2, False),   # e=2 (even -> irrational N), q=27
        (5, Fraction(3, 2), 1, False),     # e=1 (odd), q=25
        (5, Fraction(37, 25), 2, False),   # e=2 (even -> irrational N), q=125
        (7, Fraction(2, 1), 1, True),      # e=1 (odd), q=49, nonempty band k in {4}, r=1 exact!
        (7, Fraction(99, 50), 2, True),    # e=2 (even -> irrational N), q=343, nonempty band r=1 exact!
        (11, Fraction(29, 10), 1, True),   # e=1 (odd), q=121, nonempty band k in {4,6,8}, r=3 exact!
    ]
    print("\n=== Section 2: rounds/025/Family.md exact full-interval squarefree sieves ===")
    f25_results = {}
    for ell, C0, exp_e, req_fb in f25_cases:
        res = run_exact_family25_sieve(ell, C0, exp_e, require_full_band=req_fb)
        f25_results[(ell, exp_e)] = res
        fs = res["first_survivor"]
        print(
            f"  ell={ell:2d} D={res['D']:2d} C0={str(C0):>5s} e={res['e']} q={res['q']:3d} "
            f"cand={res['candidates']:7d} surv={res['survivors']:7d} (LB>={res['lb_floor']:6d}) "
            f"first_n={fs['n']} ord_ell(B)={fs['v_ell_B']} ord_2(B)={fs['v2_B']} "
            f"r={fs['r_actual']} full_band={res['full_band']}"
        )

    # Section 3a: rounds/024/Family.md exact replay
    print("\n=== Section 3a: rounds/024/Family.md exact progression checks ===")
    f24_res = run_family24_checks()
    for (D, ell), counts in f24_res.items():
        print(f"  (D={D}, ell={ell}) counts={counts} (exact match; ord_ell(B)=e & witnesses 3,ell,5 verified)")

    # Section 3b: rounds/024/Growing.md concrete sieves (corrected scale)
    print("\n=== Section 3b: rounds/024/Growing.md concrete sieves (corrected scale) ===")
    for ell, C0 in ((7, Fraction(3, 2)), (11, Fraction(2)), (13, Fraction(2))):
        gr = run_growing24_concrete_sieve(ell, C0)
        print(
            f"  ell={gr['ell']:2d} D={gr['D']:2d} C0={str(gr['C0']):>3s} e={gr['e']:3d} J={gr['J']:5d} "
            f"surv={gr['survivors']:5d} first_n_digits={len(str(gr['first_n']))} "
            f"ord_ell(B)={gr['e']} full_band=True"
        )

    # Section 3c: Large-scale exact rational envelopes (16 Growing.md + 16 Family.md)
    print("\n=== Section 3c: Large-scale exact rational envelopes (ell in {101,251,1009,100003}) ===")
    env_res = run_large_scale_envelopes()
    print(
        f"  Growing.md envelopes verified: {env_res['growing_checked']}/16 | "
        f"Family.md envelopes verified: {env_res['family25_checked']}/16"
    )
    print("  ell=100003 leading loss coeff (original vs corrected):")
    for C0, (orig_c, corr_c) in env_res["coeff_table_100003"].items():
        print(f"    C0={str(C0):>3s}: original -> {orig_c}, corrected -> {corr_c}")

    # Section 3d: rounds/023/prior.md & sieve-review.md exact replay
    print("\n=== Section 3d: rounds/023/prior.md & sieve-review.md (D=5, ell=11) ===")
    p23 = run_prior23_checks()
    print(
        f"  lift through 11^132 verified; k=1 LB={p23['lb_k1']} (exact surv={p23['surv_k1']}, "
        f"first_n={p23['first_n_k1']}); k=11 LB={p23['lb_k11']}"
    )

    # Section 4: Status.md anti-Hint & explicit negative controls
    print("\n=== Section 4: Status.md invariance & explicit negative controls ===")
    nc_logs = run_status_and_negative_controls(f25_results[(7, 1)])
    for line in nc_logs:
        print(f"  {line}")

    print(
        f"\nSUMMARY: verdict=passed assertions={ASSERTION_COUNT} "
        f"negative_controls={NEGATIVE_CONTROL_COUNT}"
    )


if __name__ == "__main__":
    main()
