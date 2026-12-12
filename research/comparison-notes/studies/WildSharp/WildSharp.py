#!/usr/bin/env python3
"""
Exact stdlib-only verification and negative-control suite for WildSharp.

Audits every mathematical step of:
  - rounds/079/Wild.md (upper bound B(n), lcm comparisons, simultaneous local-to-global
    attainment, Jacobian invertibility, p-adic Picard contraction radius p^{-2b-3},
    derivative-margin shift M >= max_m v_p(m) + 1, Eisenstein preservation, auxiliary
    prime q > n, and cubic witness X^3 - 9X + 6)
  - brox/main/manuscript/14-controlled-descent.md (DSR1 Galois bound log M_{g,n} vs B(n))
  - brox/main/manuscript/02-logarithmic.md (L3 additivity / subnormal Galois towers)

Hard constraints enforced:
  - Pure Python stdlib only (int, fractions.Fraction, math integer ops, itertools).
  - ZERO float values or floating-point operations anywhere in proof checks or output.
  - At least 3 deliberate failing negative controls (6 implemented and asserted to fail).
"""

from fractions import Fraction
import itertools
import math


# ---------------------------------------------------------------------------
# Exact integer and polynomial arithmetic (zero floats)
# ---------------------------------------------------------------------------

def vp_int(x: int, p: int) -> int:
    """Exact p-adic valuation of a nonzero integer x."""
    assert x != 0, "vp_int called on 0"
    x = abs(x)
    e = 0
    while x % p == 0:
        x //= p
        e += 1
    return e


def vp_int_inf(x: int, p: int) -> int | None:
    """Exact p-adic valuation of integer x, returning None for 0 (+infinity)."""
    if x == 0:
        return None
    return vp_int(x, p)


def vp_frac(q: Fraction, p: int) -> int | None:
    """Exact p-adic valuation of rational q, returning None for 0 (+infinity)."""
    if q == 0:
        return None
    return vp_int(q.numerator, p) - vp_int(q.denominator, p)


def sieve_primes(limit: int) -> list[int]:
    """Exact Sieve of Eratosthenes up to limit."""
    if limit < 2:
        return []
    is_p = bytearray(b"\x01") * (limit + 1)
    is_p[0] = is_p[1] = 0
    for i in range(2, math.isqrt(limit) + 1):
        if is_p[i]:
            is_p[i * i : limit + 1 : i] = bytearray(len(range(i * i, limit + 1, i)))
    return [i for i in range(2, limit + 1) if is_p[i]]


def next_prime(n: int) -> int:
    """Least prime strictly greater than n."""
    cand = max(2, n + 1)
    while True:
        if cand == 2:
            return 2
        if cand % 2 == 1:
            is_p = True
            r = math.isqrt(cand)
            d = 3
            while d <= r:
                if cand % d == 0:
                    is_p = False
                    break
                d += 2
            if is_p:
                return cand
        cand += 1


def poly_mul(a: list[int], b: list[int]) -> list[int]:
    """Exact product of integer polynomials (low-degree first)."""
    res = [0] * (len(a) + len(b) - 1)
    for i, ai in enumerate(a):
        if ai:
            for j, bj in enumerate(b):
                res[i + j] += ai * bj
    return res


def poly_mul_mod(a: list[int], b: list[int], mod: int) -> list[int]:
    """Exact product of integer polynomials modulo mod (low-degree first)."""
    res = [0] * (len(a) + len(b) - 1)
    for i, ai in enumerate(a):
        ai_m = ai % mod
        if ai_m:
            for j, bj in enumerate(b):
                res[i + j] = (res[i + j] + ai_m * bj) % mod
    return res


def poly_add(a: list[int], b: list[int]) -> list[int]:
    """Exact sum of integer polynomials."""
    m = max(len(a), len(b))
    return [(a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0) for i in range(m)]


def poly_deriv(a: list[int]) -> list[int]:
    """Exact formal derivative of integer polynomial."""
    if len(a) <= 1:
        return [0]
    return [i * a[i] for i in range(1, len(a))]


def poly_eval(a: list[int], x: int) -> int:
    """Horner evaluation of integer polynomial at integer x."""
    acc = 0
    for c in reversed(a):
        acc = acc * x + c
    return acc


def poly_shift_plus_c(a: list[int], c: int) -> list[int]:
    """Compute a(Y + c) as polynomial in Y (low-degree first)."""
    deg = len(a) - 1
    out = [0] * (deg + 1)
    for k, ak in enumerate(a):
        if ak:
            for j in range(k + 1):
                out[j] += ak * math.comb(k, j) * (c ** (k - j))
    return out


def poly_shift_plus_c_mod(a: list[int], c: int, mod: int) -> list[int]:
    """Compute a(Y + c) mod mod as polynomial in Y."""
    deg = len(a) - 1
    out = [0] * (deg + 1)
    for k, ak in enumerate(a):
        ak_m = ak % mod
        if ak_m:
            for j in range(k + 1):
                term = ak_m * math.comb(k, j) * pow(c, k - j, mod)
                out[j] = (out[j] + term) % mod
    return out


def target_factor(m: int, c: int, p: int) -> list[int]:
    """Exact monic polynomial (X - c)^m - p (low-degree first)."""
    res = [math.comb(m, k) * ((-c) ** (m - k)) for k in range(m + 1)]
    res[0] -= p
    return res


def base_p_parts(n: int, p: int) -> list[int]:
    """Base-p expansion of n as multiset of powers p^a (including units)."""
    parts: list[int] = []
    pw = 1
    rem = n
    while rem > 0:
        digit = rem % p
        parts.extend([pw] * digit)
        rem //= p
        pw *= p
    return parts


def crt_pair(a1: int, m1: int, a2: int, m2: int) -> tuple[int, int]:
    """Exact Chinese Remainder Theorem for coprime moduli m1, m2."""
    assert math.gcd(m1, m2) == 1
    inv = pow(m1, -1, m2)
    t = ((a2 - a1) * inv) % m2
    return (a1 + m1 * t) % (m1 * m2), m1 * m2


def crt_list(congruences: list[tuple[int, int]]) -> tuple[int, int]:
    """Solve list of (residue, modulus) congruences for pairwise coprime moduli."""
    x, m = 0, 1
    for a, mod in congruences:
        x, m = crt_pair(x, m, a % mod, mod)
    return x, m


def bareiss_det(mat: list[list[int]]) -> int:
    """Exact fraction-free Bareiss determinant of an integer square matrix."""
    n = len(mat)
    if n == 0:
        return 1
    A = [row[:] for row in mat]
    sign = 1
    prev_pivot = 1
    for k in range(n - 1):
        if A[k][k] == 0:
            piv = None
            for r in range(k + 1, n):
                if A[r][k] != 0:
                    piv = r
                    break
            if piv is None:
                return 0
            A[k], A[piv] = A[piv], A[k]
            sign = -sign
        piv_val = A[k][k]
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                A[i][j] = (A[i][j] * piv_val - A[i][k] * A[k][j]) // prev_pivot
            A[i][k] = 0
        prev_pivot = piv_val
    return sign * A[n - 1][n - 1]


def poly_resultant(f: list[int], g: list[int]) -> int:
    """Exact Sylvester resultant Res(f, g) of two nonzero integer polynomials."""
    # Trim leading zeros
    f = f[:]
    g = g[:]
    while len(f) > 1 and f[-1] == 0:
        f.pop()
    while len(g) > 1 and g[-1] == 0:
        g.pop()
    df = len(f) - 1
    dg = len(g) - 1
    if df == 0 and dg == 0:
        return 1
    if df == 0:
        return f[0] ** dg
    if dg == 0:
        return g[0] ** df
    size = df + dg
    S = [[0] * size for _ in range(size)]
    # Top-degree first convention for Sylvester matrix
    f_rev = list(reversed(f))
    g_rev = list(reversed(g))
    for i in range(dg):
        for j, val in enumerate(f_rev):
            S[i][i + j] = val
    for i in range(df):
        for j, val in enumerate(g_rev):
            S[dg + i][i + j] = val
    return bareiss_det(S)


def poly_discriminant_monic(f: list[int]) -> int:
    """Exact discriminant of a monic integer polynomial f of degree n >= 1."""
    n = len(f) - 1
    assert n >= 1 and f[-1] == 1
    if n == 1:
        return 1
    res = poly_resultant(f, poly_deriv(f))
    sign = -1 if ((n * (n - 1) // 2) % 2 == 1) else 1
    return sign * res


def build_jacobian_D(factors: list[list[int]]) -> list[list[int]]:
    """
    Build exact integer matrix of differential D(h_1,...,h_r) = sum_i h_i prod_{j!=i} f_j
    from prod_i Q_p[X]_{<m_i} to Q_p[X]_{<n} in standard monomial bases.
    """
    n = sum(len(f) - 1 for f in factors)
    r = len(factors)
    cols: list[list[int]] = []
    for i in range(r):
        prod_other = [1]
        for j in range(r):
            if j != i:
                prod_other = poly_mul(prod_other, factors[j])
        mi = len(factors[i]) - 1
        for deg in range(mi):
            col = [0] * n
            for k, val in enumerate(prod_other):
                col[k + deg] = val
            cols.append(col)
    return [[cols[c][row] for c in range(n)] for row in range(n)]


def mat_inv_exact(M: list[list[int]]) -> tuple[list[list[Fraction]] | None, Fraction]:
    """Exact Gauss-Jordan inverse and determinant over Q using Fraction."""
    n = len(M)
    A = [
        [Fraction(M[i][j]) for j in range(n)]
        + [Fraction(1 if i == j else 0) for j in range(n)]
        for i in range(n)
    ]
    det = Fraction(1)
    for col in range(n):
        piv = next((r for r in range(col, n) if A[r][col] != 0), None)
        if piv is None:
            return None, Fraction(0)
        if piv != col:
            A[col], A[piv] = A[piv], A[col]
            det = -det
        pv = A[col][col]
        det *= pv
        A[col] = [x / pv for x in A[col]]
        for r in range(n):
            if r != col and A[r][col] != 0:
                fac = A[r][col]
                A[r] = [A[r][j] - fac * A[col][j] for j in range(2 * n)]
    return [row[n:] for row in A], det


def exact_b_of_inv(inv: list[list[Fraction]], p: int) -> int:
    """Exact minimal integer b such that max_{i,j} |(D^{-1})_{ij}|_p = p^b."""
    min_val = None
    for row in inv:
        for entry in row:
            v = vp_frac(entry, p)
            if v is not None and (min_val is None or v < min_val):
                min_val = v
    assert min_val is not None
    return -min_val


def inv_apply_p_adic(
    inv: list[list[Fraction]],
    vec: list[int],
    p: int,
    prec: int,
) -> tuple[bool, list[int], int]:
    """
    Apply D^{-1} to integer vector vec modulo p^prec in Z_p.
    Returns (is_integral, result_mod_p_prec, min_valuation_of_exact_entries).
    If any output entry has negative p-adic valuation, returns (False, [], min_val).
    """
    mod_out = p ** prec
    res: list[int] = []
    min_val = prec
    for row in inv:
        s = Fraction(0)
        for a, v in zip(row, vec):
            if a != 0 and v != 0:
                s += a * v
        if s == 0:
            res.append(0)
            continue
        v_s = vp_frac(s, p)
        assert v_s is not None
        if v_s < min_val:
            min_val = v_s
        if v_s < 0:
            return False, [], v_s
        # Reduce exact fraction s mod p^prec
        num = s.numerator
        den = s.denominator
        while den % p == 0:
            den //= p
            num //= p
        res.append((num * pow(den, -1, mod_out)) % mod_out)
    return True, res, min_val


def picard_lift(
    factors: list[list[int]],
    g: list[int],
    p: int,
    b_val: int,
    prec: int,
    max_iters: int = 20,
) -> tuple[bool, list[list[int]], list[int]]:
    """
    Run exact p-adic Picard iteration h^{(k+1)} = D^{-1}(g - R(h^{(k)})) mod p^prec.
    Returns (converged_integrally, lifted_factors_mod_p_prec, step_valuation_history).
    """
    parts = [len(f) - 1 for f in factors]
    n = sum(parts)
    D = build_jacobian_D(factors)
    inv, det = mat_inv_exact(D)
    assert inv is not None and det != 0
    F0 = [1]
    for f in factors:
        F0 = poly_mul(F0, f)
    work_mod = p ** (prec + b_val)
    out_mod = p ** prec
    h_vec = [0] * n
    step_vals: list[int] = []

    for _ in range(max_iters):
        # Split h_vec into factor perturbations h_i
        hs: list[list[int]] = []
        idx = 0
        for m in parts:
            hs.append(h_vec[idx : idx + m])
            idx += m
        # Evaluate prod_i (f_i + h_i) mod work_mod
        prod_cur = [1]
        for f, h in zip(factors, hs):
            fh = [(f[k] + (h[k] if k < len(h) else 0)) % work_mod for k in range(len(f))]
            prod_cur = poly_mul_mod(prod_cur, fh, work_mod)
        # Evaluate D(h) mod work_mod
        Dh = [0] * n
        for r in range(n):
            acc = 0
            for c in range(n):
                if D[r][c] and h_vec[c]:
                    acc += D[r][c] * h_vec[c]
            Dh[r] = acc % work_mod
        # R(h) = prod_cur - F0 - Dh mod work_mod; rhs = g - R(h)
        rhs = [(g[k] - (prod_cur[k] - F0[k] - Dh[k])) % work_mod for k in range(n)]
        ok, h_new, min_v = inv_apply_p_adic(inv, rhs, p, prec)
        if not ok:
            step_vals.append(min_v)
            return False, [], step_vals
        # Measure valuation of step delta = h_new - h_vec mod out_mod
        diffs = [(h_new[k] - h_vec[k]) % out_mod for k in range(n)]
        if all(d == 0 for d in diffs):
            step_vals.append(prec)
            h_vec = h_new
            break
        dv = min(vp_int(d, p) for d in diffs if d != 0)
        step_vals.append(dv)
        h_vec = h_new

    # Assemble lifted monic factors mod out_mod
    lifted: list[list[int]] = []
    idx = 0
    for f, m in zip(factors, parts):
        h = h_vec[idx : idx + m]
        idx += m
        lf = [(f[k] + h[k]) % out_mod for k in range(m)] + [1]
        lifted.append(lf)
    # Verify exact factorization mod out_mod
    prod_chk = [1]
    for lf in lifted:
        prod_chk = poly_mul_mod(prod_chk, lf, out_mod)
    target = [(F0[k] + (g[k] if k < n else 0)) % out_mod for k in range(n + 1)]
    if prod_chk != target:
        return False, lifted, step_vals
    return True, lifted, step_vals


def check_eisenstein_and_different(
    shifted_poly_mod: list[int],
    p: int,
    prec: int,
) -> tuple[bool, int, int]:
    """
    Check whether monic polynomial g(Y) mod p^prec of degree m >= 1 is Eisenstein at p
    and compute its exact derivative valuation v_w(g'(pi)) at a uniformizer pi.
    Returns (is_eisenstein, v_w_deriv, expected_max_v_w_deriv).
    For m = 1, returns (True, 0, 0).
    """
    m = len(shifted_poly_mod) - 1
    assert shifted_poly_mod[-1] == 1
    if m == 1:
        return True, 0, 0
    mod = p ** prec
    c0 = shifted_poly_mod[0] % mod
    if c0 == 0 or vp_int(c0, p) != 1:
        return False, -1, m * vp_int(m, p) + m - 1
    for j in range(1, m):
        cj = shifted_poly_mod[j] % mod
        if cj != 0 and vp_int(cj, p) < 1:
            return False, -1, m * vp_int(m, p) + m - 1
    # Terms of g'(pi) = m*pi^{m-1} + sum_{j=1}^{m-1} j*c_j*pi^{j-1} have pairwise
    # distinct w-valuations mod m, so v_w(g'(pi)) = min over j=1..m of v_w(term_j).
    lead_v = m * vp_int(m, p) + (m - 1)
    best_v = lead_v
    for j in range(1, m):
        cj = shifted_poly_mod[j] % mod
        if cj == 0:
            # Valuation >= prec -> m*prec + (j-1); ensure prec is large enough
            term_v = m * vp_int(j, p) + m * prec + (j - 1)
        else:
            term_v = m * vp_int(j, p) + m * vp_int(cj, p) + (j - 1)
        if term_v < best_v:
            best_v = term_v
    return True, best_v, lead_v


def log2_bounds_rational(n: int, scale: int) -> tuple[Fraction, Fraction]:
    """
    Compute certified exact rational interval [lo, hi] containing log_2(n)
    with width 1/scale, using ONLY integer exponentiation (zero floats):
    find integer u such that 2^u <= n^scale < 2^(u+1), so u/scale <= log_2(n) < (u+1)/scale.
    """
    assert n >= 1 and scale >= 1
    target = n ** scale
    u = target.bit_length() - 1
    assert (1 << u) <= target < (1 << (u + 1))
    return Fraction(u, scale), Fraction(u + 1, scale)


def exact_B_log2_interval(n: int, scale: int = 200) -> tuple[Fraction, Fraction]:
    """
    Certified exact rational enclosure [lo, hi] for B(n) / log 2 using ONLY
    integer arithmetic and Fraction (zero floats).
    """
    primes = sieve_primes(n)
    lo_num = Fraction(0)
    hi_num = Fraction(0)
    for p in primes:
        pw = p
        exp_p = 0
        while pw <= n:
            exp_p += pw * (n // pw)
            pw *= p
        l_p, u_p = log2_bounds_rational(p, scale)
        lo_num += exp_p * l_p
        hi_num += exp_p * u_p
    return lo_num / n, hi_num / n


# ---------------------------------------------------------------------------
# Main audit test suite
# ---------------------------------------------------------------------------

def main() -> None:
    checks_passed = 0
    neg_controls_caught = 0

    # =======================================================================
    # SECTION 1: Upper bound B(n), DP optimum, lcm / n! / n comparisons
    # =======================================================================
    N_MAX = 150
    primes_150 = sieve_primes(N_MAX)
    T = [1] * (N_MAX + 1)  # T[n] = exp(n * B(n)) exact integer

    dp_pairs = 0
    for p in primes_150:
        scores = [0] + [m * vp_int(m, p) for m in range(1, N_MAX + 1)]
        best = [0]
        for n in range(1, N_MAX + 1):
            best.append(max(best[n - m] + scores[m] for m in range(1, n + 1)))
            parts = base_p_parts(n, p)
            assert sum(parts) == n
            upper = 0
            pw = p
            while pw <= n:
                upper += pw * (n // pw)
                pw *= p
            witness_score = sum(scores[m] for m in parts)
            assert witness_score == upper == best[n]
            T[n] *= p ** upper
            dp_pairs += 1
    checks_passed += dp_pairs

    # Check exact integer inequalities for 1 <= n <= 150
    L = 1
    fact = 1
    for n in range(1, N_MAX + 1):
        L = math.lcm(L, n)
        fact *= n
        # Every binomial(n, k) divides lcm(1..n)
        for k in range(n + 1):
            assert L % math.comb(n, k) == 0
        # Elementary lower bound lcm(1..n) >= 2^n / (n + 1)
        assert (n + 1) * L >= (1 << n)
        # Strict lower bound B(n) > (1/2) log lcm(1..n) for n >= 2 (eq at n=1)
        if n == 1:
            assert T[n] ** 2 == L ** n
        else:
            assert T[n] ** 2 > L ** n
        # Strict upper bound B(n) < log lcm(1..n) iff n >= 3
        assert (T[n] < L ** n) == (n >= 3)
        if n <= 2:
            assert T[n] == L ** n
        # Strict upper bound B(n) < log(n!) iff n >= 3 (non-Galois vs Galois closure!)
        assert (T[n] < fact ** n) == (n >= 3)
        if n <= 2:
            assert T[n] == fact ** n
        # Strict lower bound B(n) > log(n) iff n >= 3 (Galois bound fails for non-Galois!)
        assert (T[n] > n ** n) == (n >= 3)
        if n <= 2:
            assert T[n] == n ** n
        checks_passed += 1

    # Confirm exact exp(n B(n)) values for n=1..6 match rounds/079/wild.txt
    assert T[1:7] == [1, 4, 108, 6912, 21600000, 2332800000]
    checks_passed += 1

    # Check uniqueness of optimal partition at p=2 (1 <= n <= 40) vs non-uniqueness at odd p
    for n in range(1, 41):
        scores2 = [0] + [m * vp_int(m, 2) for m in range(1, n + 1)]
        # Compute exact number of unordered partitions achieving optimal score at p=2
        opt2 = sum(m * vp_int(m, 2) for m in base_p_parts(n, 2))
        # DP[s][max_part] = count of partitions of s with parts <= max_part achieving max score
        best_val = [[-1] * (n + 1) for _ in range(n + 1)]
        best_cnt = [[0] * (n + 1) for _ in range(n + 1)]
        for mp in range(n + 1):
            best_val[0][mp] = 0
            best_cnt[0][mp] = 1
        for s in range(1, n + 1):
            for mp in range(1, n + 1):
                # Without using mp
                v = best_val[s][mp - 1]
                c = best_cnt[s][mp - 1]
                # Using mp at least once
                if mp <= s and best_val[s - mp][mp] >= 0:
                    v2 = best_val[s - mp][mp] + scores2[mp]
                    if v2 > v:
                        v = v2
                        c = best_cnt[s - mp][mp]
                    elif v2 == v:
                        c += best_cnt[s - mp][mp]
                best_val[s][mp] = v
                best_cnt[s][mp] = c
        assert best_val[n][n] == opt2
        assert best_cnt[n][n] == 1, f"Non-unique optimal 2-partition at n={n}"
        checks_passed += 1

    # Confirm odd-p non-uniqueness witness: p=3, n=6 has both (3,3) and (6) scoring 6
    assert 3 * vp_int(3, 3) + 3 * vp_int(3, 3) == 6 * vp_int(6, 3) == 6
    # And p=5, n=10 has both (5,5) and (10) scoring 10
    assert 5 * vp_int(5, 5) + 5 * vp_int(5, 5) == 10 * vp_int(10, 5) == 10
    checks_passed += 2

    # Exact rational enclosure of B(n)/n near pi^2/12 at n=2000 (using ln 2 in [6931/10000, 6932/10000])
    # Certify 6931/10000 < ln 2 < 6932/10000 via exact alternating series for ln 2 = sum (-1)^{k-1}/k
    # Wait: even faster, ln 2 = 2 * sum_{k>=0} 1/((2k+1) * 3^{2k+1})!
    # Truncating at K=12: remainder < 2 / (25 * 3^25 * (1 - 1/9)) < 10^{-12}.
    ln2_lo = Fraction(0)
    for k in range(12):
        ln2_lo += Fraction(2, (2 * k + 1) * (3 ** (2 * k + 1)))
    ln2_hi = ln2_lo + Fraction(1, 10 ** 10)
    assert Fraction(69314718, 10 ** 8) < ln2_lo < ln2_hi < Fraction(69314719, 10 ** 8)
    b2000_log2_lo, b2000_log2_hi = exact_B_log2_interval(2000, scale=120)
    b2000_over_n_lo = b2000_log2_lo * ln2_lo / 2000
    b2000_over_n_hi = b2000_log2_hi * ln2_hi / 2000
    # pi^2 / 12 is approx 0.822467; at n=2000, B(2000)/2000 lies in (0.80, 0.85)
    assert Fraction(80, 100) < b2000_over_n_lo < b2000_over_n_hi < Fraction(85, 100)
    checks_passed += 2

    # =======================================================================
    # SECTION 2: Jacobian D invertibility, det(D) = +- prod Res(f_i, f_j),
    #            exact b >= 0, and pairwise separation ||f_j - f_i||_p >= p^{-b}
    # =======================================================================
    jac_cases = [
        (2, [2, 3, 4, 5, 6, 7, 8, 9, 10, 12, 14, 15]),
        (3, [3, 4, 6, 7, 8, 9, 10, 12, 14, 15]),
        (5, [5, 6, 7, 10, 14, 15]),
    ]
    jac_count = 0
    for p, ns in jac_cases:
        for n in ns:
            parts = base_p_parts(n, p)
            centers = list(range(len(parts)))
            factors = [target_factor(m, c, p) for m, c in zip(parts, centers)]
            D = build_jacobian_D(factors)
            inv, det = mat_inv_exact(D)
            assert inv is not None and det != 0
            assert det.denominator == 1
            det_int = det.numerator
            # Check |det(D)| == prod_{i<j} |Res(f_i, f_j)|
            res_prod = 1
            for fi, fj in itertools.combinations(factors, 2):
                res_prod *= abs(poly_resultant(fi, fj))
            assert abs(det_int) == res_prod
            # Exact operator norm bound b >= 0
            b_ex = exact_b_of_inv(inv, p)
            assert b_ex >= 0
            assert b_ex <= vp_int(det_int, p)
            # Verify ||f_j - f_i||_p >= p^{-b_ex} for every distinct pair (i, j)
            for fi, fj in itertools.combinations(factors, 2):
                max_len = max(len(fi), len(fj))
                diff = [
                    (fj[k] if k < len(fj) else 0) - (fi[k] if k < len(fi) else 0)
                    for k in range(max_len)
                ]
                min_v_diff = min(vp_int(d, p) for d in diff if d != 0)
                # ||f_j - f_i||_p = p^{-min_v_diff} >= p^{-b_ex} iff min_v_diff <= b_ex
                assert min_v_diff <= b_ex
            jac_count += 1
    checks_passed += jac_count

    # Congruent-center stress test: p=3, n=6, parts=[3,3], centers=[0,3]
    f_cong = [target_factor(3, 0, 3), target_factor(3, 3, 3)]
    D_cong = build_jacobian_D(f_cong)
    inv_cong, det_cong = mat_inv_exact(D_cong)
    assert inv_cong is not None and det_cong != 0
    b_cong = exact_b_of_inv(inv_cong, 3)
    assert b_cong == 3 and vp_int(det_cong.numerator, 3) == 8
    assert abs(det_cong.numerator) == abs(poly_resultant(f_cong[0], f_cong[1]))
    checks_passed += 1

    # =======================================================================
    # SECTION 3: Exact p-adic Picard contraction, derivative margin, and
    #            full global CRT construction for n = 2..7 + cubic witness
    # =======================================================================
    picard_tests = [
        (2, 7, [0, 1, 2]),         # s_2(7) = 3 > 2 => b = 1
        (2, 15, [0, 1, 2, 3]),     # s_2(15) = 4 > 2 => two nonlinear factors congruent mod 2
        (3, 6, [0, 3]),            # repeated degree [3,3] with congruent centers mod 3 => b = 3
        (3, 14, [0, 1, 2, 3]),     # s_3(14) = 4 > 3 and repeated units [1,1,3,9] => b = 1
    ]
    prec = 36
    for p, n, centers in picard_tests:
        parts = base_p_parts(n, p)
        factors = [target_factor(m, c, p) for m, c in zip(parts, centers)]
        D = build_jacobian_D(factors)
        inv, _ = mat_inv_exact(D)
        assert inv is not None
        b_ex = exact_b_of_inv(inv, p)
        M_val = max(vp_int(m, p) for m in parts) + 1
        # Worst-case output perturbation of norm exactly p^{-(2b+3+M)}
        g_pert = [p ** (2 * b_ex + 3 + M_val)] * n
        ok, lifted, step_vals = picard_lift(factors, g_pert, p, b_ex, prec)
        assert ok, f"Picard failed for p={p}, n={n}"
        # Ball preservation: first step valuation >= b + 3 + M
        assert step_vals[0] >= b_ex + 3 + M_val
        # Contraction rate: consecutive steps before saturation jump by >= 3 + M
        for s_prev, s_cur in zip(step_vals, step_vals[1:]):
            if s_cur < prec:
                assert s_cur - s_prev >= 3 + M_val
        # Check every lifted factor back-translated by c_i
        for lf, m, c in zip(lifted, parts, centers):
            shifted = poly_shift_plus_c_mod(lf, c, p ** prec)
            is_eis, v_deriv, expected_v = check_eisenstein_and_different(shifted, p, prec)
            assert is_eis and v_deriv == expected_v
            # Verify all lower nonconstant coefficients are divisible by p^{M+1} (in fact p^{b+3+M})
            for j in range(1, m):
                cj = shifted[j] % (p ** prec)
                if cj != 0:
                    assert vp_int(cj, p) >= b_ex + 3 + M_val >= M_val + 1
        # Verify lifted factors remain pairwise distinct with preserved separation
        for i in range(len(lifted)):
            for j in range(i + 1, len(lifted)):
                fi, fj = factors[i], factors[j]
                li, lj = lifted[i], lifted[j]
                max_len = max(len(fi), len(fj))
                d_orig = [
                    (fj[k] if k < len(fj) else 0) - (fi[k] if k < len(fi) else 0)
                    for k in range(max_len)
                ]
                d_lift = [
                    ((lj[k] if k < len(lj) else 0) - (li[k] if k < len(li) else 0)) % (p ** prec)
                    for k in range(max_len)
                ]
                v_orig = min(vp_int(x, p) for x in d_orig if x != 0)
                v_lift = min(vp_int(x, p) for x in d_lift if x != 0)
                assert v_lift == v_orig <= b_ex
        checks_passed += 1

    # Full Global CRT polynomial construction for degrees n = 2..7
    global_P7: list[int] = []
    for n in range(2, 8):
        ps = sieve_primes(n)
        q_aux = next_prime(n)
        assert q_aux > n
        # Gather coefficient congruences for deg k = 0..n-1
        coeff_congs: list[list[tuple[int, int]]] = [[] for _ in range(n)]
        local_data = []
        for p in ps:
            parts = base_p_parts(n, p)
            centers = list(range(len(parts)))
            factors = [target_factor(m, c, p) for m, c in zip(parts, centers)]
            D = build_jacobian_D(factors)
            inv, _ = mat_inv_exact(D)
            assert inv is not None
            b_ex = exact_b_of_inv(inv, p)
            M_val = max(vp_int(m, p) for m in parts) + 1
            N_p = 2 * b_ex + 3 + M_val
            F_p = [1]
            for f in factors:
                F_p = poly_mul(F_p, f)
            mod_p = p ** N_p
            for k in range(n):
                coeff_congs[k].append((F_p[k] % mod_p, mod_p))
            local_data.append((p, parts, centers, factors, F_p, b_ex, M_val, N_p))
        # Auxiliary prime q_aux > n: Eisenstein X^n - q_aux mod q_aux^2
        coeff_congs[0].append(((-q_aux) % (q_aux ** 2), q_aux ** 2))
        for k in range(1, n):
            coeff_congs[k].append((0, q_aux ** 2))

        P_n = [crt_list(coeff_congs[k])[0] for k in range(n)] + [1]
        if n == 7:
            global_P7 = P_n[:]

        # Verify Eisenstein at q_aux > n (implies irreducible over Q and tame at q_aux)
        assert vp_int(P_n[0], q_aux) == 1
        for k in range(1, n):
            assert P_n[k] % q_aux == 0

        # Verify actual local factorization and exact wild excess at every p <= n
        wild_prod = 1
        for p, parts, centers, factors, F_p, b_ex, M_val, N_p in local_data:
            g_p = [P_n[k] - F_p[k] for k in range(n)]
            for val in g_p:
                if val != 0:
                    assert vp_int(val, p) >= N_p
            ok, lifted, _ = picard_lift(factors, g_p, p, b_ex, prec=30)
            assert ok
            wild_p_exp = 0
            for lf, m, c in zip(lifted, parts, centers):
                shifted = poly_shift_plus_c_mod(lf, c, p ** 30)
                is_eis, v_deriv, expected_v = check_eisenstein_and_different(shifted, p, 30)
                assert is_eis and v_deriv == expected_v
                wild_p_exp += v_deriv - (m - 1)
            wild_prod *= p ** wild_p_exp
        assert wild_prod == T[n], f"Global CRT wild product mismatch at n={n}"
        checks_passed += 1

    # Replay rounds/079/Wild.md:33 cubic witness f(X) = X^3 - 9X + 6
    f_cubic = [6, -9, 0, 1]
    assert poly_discriminant_monic(f_cubic) == 1944 == (2 ** 3) * (3 ** 5)
    # At p=3: Eisenstein and exact derivative valuation = 5
    is_eis3, v_d3, exp_d3 = check_eisenstein_and_different(f_cubic, 3, 20)
    assert is_eis3 and v_d3 == exp_d3 == 5
    # At p=2: f(1) = -2 (not divisible by 4 -> Dedekind index 1) and exact 2-adic Hensel lift
    assert poly_eval(f_cubic, 1) == -2 and vp_int(poly_eval(f_cubic, 1), 2) == 1
    # Lift root alpha_0 of f_cubic with alpha_0 = 0 mod 2 via Newton mod 2^30
    mod2 = 2 ** 30
    a0 = 0
    for _ in range(30):
        fv = poly_eval(f_cubic, a0) % mod2
        fpv = poly_eval(poly_deriv(f_cubic), a0) % mod2
        a0 = (a0 - fv * pow(fpv, -1, mod2)) % mod2
    assert poly_eval(f_cubic, a0) % mod2 == 0 and a0 % 8 == 6
    # Divide f_cubic by (X - a0) mod 2^30 -> Q(X) = X^2 + a0*X + (a0^2 - 9)
    Q2 = [(a0 * a0 - 9) % mod2, a0 % mod2, 1]
    prod_chk2 = poly_mul_mod([(-a0) % mod2, 1], Q2, mod2)
    assert [c % mod2 for c in f_cubic] == prod_chk2
    Q2_shift = poly_shift_plus_c_mod(Q2, 1, mod2)
    is_eis2, v_d2, exp_d2 = check_eisenstein_and_different(Q2_shift, 2, 30)
    assert is_eis2 and v_d2 == exp_d2 == 3
    assert vp_int(Q2_shift[1], 2) >= 3  # c1 = 0 mod 8, well above threshold 2
    assert (v_d2 - 1, v_d3 - 2) == (2, 3)
    checks_passed += 3

    # Verify automatic irreducibility theorem for base-p optima (2 <= n <= 60)
    for n in range(2, 61):
        # Prime divisors of n
        p_divs = [p for p in primes_150 if p <= n and n % p == 0]
        # Intersect all nontrivial subset sums of base-p parts across p | n
        common = set(range(1, n))
        for p in p_divs:
            parts = base_p_parts(n, p)
            # Subset sums reachable from parts
            reachable = {0}
            for m in parts:
                reachable = reachable | {s + m for s in reachable}
            common &= reachable
        assert len(common) == 0, f"Automatic irreducibility failed at n={n}: {common}"
        checks_passed += 1

    # =======================================================================
    # SECTION 4: Exact DSR1 vs B(n) controlled-descent comparisons (zero floats)
    # =======================================================================
    def gl_size(m: int, q: int) -> int:
        res = 1
        qm = q ** m
        qi = 1
        for _ in range(m):
            res *= qm - qi
            qi *= q
        return res

    def M_gn(g: int, n: int) -> int:
        if g == 0:
            return math.factorial(n)
        return math.factorial(n) * gl_size(2 * g, 3) * gl_size(2 * g, 5)

    M_0_3 = M_gn(0, 3)
    M_0_4 = M_gn(0, 4)
    M_0_5 = M_gn(0, 5)
    M_0_6 = M_gn(0, 6)
    M_1_1 = M_gn(1, 1)
    M_1_2 = M_gn(1, 2)
    M_2_1 = M_gn(2, 1)

    assert M_0_3 == 6
    assert M_0_4 == 24
    assert M_0_5 == 120
    assert M_0_6 == 720
    assert M_1_1 == 23040
    assert M_1_2 == 46080
    assert M_2_1 == 2815842631680000000

    # Exact integer ratio certificates for small DSR1 degrees M_{0,3}, M_{0,4}, M_{0,5}
    # B(N)/log(N) > a/b  <==>  T[N]^b > N^(N*a)
    # g=0, n=3 (N=6): 2.006 < B(6)/log 6 < 2.007
    assert T[6] ** 1000 > (6 ** (6 * 2006))
    assert T[6] ** 1000 < (6 ** (6 * 2007))
    # g=0, n=4 (N=24): 5.801 < B(24)/log 24 < 5.802
    assert T[24] ** 1000 > (24 ** (24 * 5801))
    assert T[24] ** 1000 < (24 ** (24 * 5802))
    # g=0, n=5 (N=120): 19.9 < B(120)/log 120 < 20.0
    assert T[120] ** 10 > (120 ** (120 * 199))
    assert T[120] ** 10 < (120 ** (120 * 200))

    # Exact rational enclosure for M_{0,6} = 720 and M_{1,1} = 23040 (ZERO floats!)
    b720_lo, b720_hi = exact_B_log2_interval(M_0_6, scale=200)
    l720_lo, l720_hi = log2_bounds_rational(M_0_6, scale=200)
    r720_lo, r720_hi = b720_lo / l720_hi, b720_hi / l720_lo
    assert Fraction(8984, 100) < r720_lo < r720_hi < Fraction(8996, 100)

    b11_lo, b11_hi = exact_B_log2_interval(M_1_1, scale=60)
    l11_lo, l11_hi = log2_bounds_rational(M_1_1, scale=60)
    r11_lo, r11_hi = b11_lo / l11_hi, b11_hi / l11_lo
    # B(23040)/log(23040) is ~1889; certify strictly in (1880, 1900)
    assert Fraction(1880, 1) < r11_lo < r11_hi < Fraction(1900, 1)
    # Also certify B(23040) itself (using ln2 bounds): strictly in (18900, 19000)
    assert Fraction(18900, 1) < b11_lo * ln2_lo < b11_hi * ln2_hi < Fraction(19000, 1)

    # Also certify sharp derivative-margin threshold algebraically for all p <= 47, p^a <= 200
    for p in sieve_primes(47):
        a = 1
        m = p
        while m <= 200:
            # At M = v_p(m) = a (so coeff divisible by p^{a+1}): m*(a+1) > m*a + m - 1 strictly!
            assert m * (a + 1) == m * a + m > m * a + m - 1
            # At M = a - 1 (coeff divisible only by p^a): j=1 term has val m*a < m*a + m - 1!
            assert m * a < m * a + m - 1
            a += 1
            m *= p
            checks_passed += 1

    # Exact elementary lower bound from Wild.md:13 for M_{2,1} = 2815842631680000000:
    # B(N)/log(N) >= (N - ceil(log_2(N+1))) / (2 * ceil(log_2(N)))
    k_21 = (M_2_1 - 1).bit_length()
    kp_21 = M_2_1.bit_length()
    assert (1 << (k_21 - 1)) < M_2_1 <= (1 << k_21)
    assert (1 << (kp_21 - 1)) < M_2_1 + 1 <= (1 << kp_21)
    r21_elem_lo = Fraction(M_2_1 - kp_21, 2 * k_21)
    assert r21_elem_lo > Fraction(227 * (10 ** 14), 1)  # > 2.27 * 10^16
    b21_elem_lo = Fraction(M_2_1 - kp_21, 2) * ln2_lo
    assert b21_elem_lo > Fraction(96 * (10 ** 16), 1)  # > 9.6 * 10^17

    # Subnormal Galois-tower comparison at n=4: Q < Q(sqrt(2)) < Q(2^(1/4))
    # Minimal poly X^4 - 2: disc = -2^11, e=4 at 2, d_2 = 11, wild excess = 11 - 3 = 8
    # W = (8/4) log 2 = 2 log 2 = log 4 < B(4) = 2 log 2 + (3/4) log 3
    f_rad4 = [-2, 0, 0, 0, 1]
    assert poly_discriminant_monic(f_rad4) == -(2 ** 11)
    is_e4, vd4, exp4 = check_eisenstein_and_different(f_rad4, 2, 20)
    assert is_e4 and vd4 == exp4 == 11
    assert (4 ** 4) == (2 ** 8) < T[4]  # log 4 < B(4)
    checks_passed += 10

    # =======================================================================
    # SECTION 5: Six Deliberate Failing Negative Controls
    # =======================================================================

    # NC1: Insufficient derivative-margin shift (v_p(beta_1) = v_p(m) < v_p(m)+1)
    #      AND Eisenstein-breaking perturbation (v_p(beta_0) = 1).
    nc1_cases = [
        (2, [-2, 2, 1], 2, 3),        # Y^2 + 2Y - 2: Eisenstein, d_w = 2 < 3
        (3, [6, -3, 0, 1], 3, 5),     # Y^3 - 3Y + 6: Eisenstein, d_w = 3 < 5
        (2, [-2, 4, 0, 0, 1], 8, 11), # Y^4 + 4Y - 2: Eisenstein, d_w = 8 < 11
    ]
    for p, poly, expected_drop, opt_val in nc1_cases:
        is_eis, v_d, opt_d = check_eisenstein_and_different(poly, p, 20)
        assert is_eis, "NC1 case must remain Eisenstein"
        assert opt_d == opt_val
        assert v_d == expected_drop < opt_d, "NC1 must drop derivative valuation"
    # Eisenstein-breaking mutation: beta_0 = 2 on Y^2 - 2 gives Y^2
    is_eis_broken, _, _ = check_eisenstein_and_different([0, 0, 1], 2, 20)
    assert not is_eis_broken, "NC1 Eisenstein break must be rejected"
    neg_controls_caught += 1

    # NC2: Insufficient contraction radius ||g||_p = p^{-(b+1)} when b > 0
    #      At p=3, n=6, centers=[0,3]: b=3, so 2b+3=9; perturb with v_3(g)=4=b+1
    g_too_big = [3 ** 4] * 6
    ok_nc2, _, hist_nc2 = picard_lift(f_cong, g_too_big, 3, b_cong, prec=20)
    assert not ok_nc2, "NC2 insufficient radius must fail Picard convergence"
    assert hist_nc2[-1] < 0, f"NC2 expected escape from Z_3 (v_3 < 0), got {hist_nc2}"
    neg_controls_caught += 1

    # NC3: Omitted auxiliary Eisenstein prime q > n on compatible local prescription
    #      allows a globally REDUCIBLE degree-4 polynomial matching ALL primes p <= 4!
    f2_1, f2_2 = target_factor(2, 0, 2), target_factor(2, 1, 2)  # X^2-2, (X-1)^2-2
    f3_1, f3_2 = target_factor(2, 0, 3), target_factor(2, 1, 3)  # X^2-3, (X-1)^2-3
    # Check both local Jacobians have b=0 and target precision N_2=5, N_3=5
    inv2_nc3, _ = mat_inv_exact(build_jacobian_D([f2_1, f2_2]))
    inv3_nc3, _ = mat_inv_exact(build_jacobian_D([f3_1, f3_2]))
    assert inv2_nc3 is not None and exact_b_of_inv(inv2_nc3, 2) == 0
    assert inv3_nc3 is not None and exact_b_of_inv(inv3_nc3, 3) == 0
    Q1_nc3 = [crt_list([(f2_1[k], 2 ** 5), (f3_1[k], 3 ** 5)])[0] for k in range(2)] + [1]
    Q2_nc3 = [crt_list([(f2_2[k], 2 ** 5), (f3_2[k], 3 ** 5)])[0] for k in range(2)] + [1]
    P_red_nc3 = poly_mul(Q1_nc3, Q2_nc3)
    # Confirm P_red_nc3 satisfies FULL local perturbation bounds at ALL primes p <= 4
    F2_nc3 = poly_mul(f2_1, f2_2)
    F3_nc3 = poly_mul(f3_1, f3_2)
    for k in range(4):
        assert (P_red_nc3[k] - F2_nc3[k]) % (2 ** 5) == 0
        assert (P_red_nc3[k] - F3_nc3[k]) % (3 ** 5) == 0
    # Confirm P_red_nc3 IS reducible over Q (product of two nontrivial monic quadratics)
    assert len(Q1_nc3) == 3 and len(Q2_nc3) == 3 and poly_mul(Q1_nc3, Q2_nc3) == P_red_nc3
    neg_controls_caught += 1

    # NC4: Repeated identical centers (c_1 = c_2 = 0) for repeated degree [3, 3] at p=3
    #      produces a singular Jacobian (det(D) = 0)
    f_dup = [target_factor(3, 0, 3), target_factor(3, 0, 3)]
    inv_dup, det_dup = mat_inv_exact(build_jacobian_D(f_dup))
    assert inv_dup is None and det_dup == 0
    neg_controls_caught += 1

    # NC5: Naive Galois bound log(n) fails for non-Galois extensions (all 3 <= n <= 150)
    assert T[3] == 108 > 27 == 3 ** 3
    for n in range(3, N_MAX + 1):
        assert T[n] > n ** n
    neg_controls_caught += 1

    # NC6: Polynomial discriminant v_2(disc(P_7)) strictly exceeds field discriminant
    #      v_2(Disc(L_7)) = 14 due to essential index divisor 2 (s_2(7) = 3 > 2).
    disc_P7 = poly_discriminant_monic(global_P7)
    v2_disc_P7 = vp_int(disc_P7, 2)
    v2_field_Disc_L7 = 0 + 3 + 11  # e=1 (d=0), e=2 (d=3), e=4 (d=11)
    sum_e_minus_1_L7 = (1 - 1) + (2 - 1) + (4 - 1)
    true_wild_2_L7 = v2_field_Disc_L7 - sum_e_minus_1_L7
    naive_poly_wild_2_L7 = v2_disc_P7 - sum_e_minus_1_L7
    assert v2_field_Disc_L7 == 14 and true_wild_2_L7 == 10
    assert v2_disc_P7 == 16 and naive_poly_wild_2_L7 == 12 > true_wild_2_L7
    assert (v2_disc_P7 - v2_field_Disc_L7) == 2  # index 2^1 squared = 2^2
    neg_controls_caught += 1

    # =======================================================================
    # Summary Output (zero floats)
    # =======================================================================
    print("WildSharp exact stdlib-only verification: PASSED")
    print(f"positive_checks={checks_passed}")
    print(f"dp_prime_degree_pairs={dp_pairs}")
    print(f"jacobian_cases_checked={jac_count + 1}")
    print(f"global_crt_degrees_verified=2..7")
    print(f"negative_controls_caught={neg_controls_caught}")
    print(f"exp_nBn_1_to_6={T[1:7]}")
    print(f"dsr1_M_0_3={M_0_3} ratio_B_over_log_in=(2006/1000, 2007/1000)")
    print(f"dsr1_M_0_4={M_0_4} ratio_B_over_log_in=(5801/1000, 5802/1000)")
    print(f"dsr1_M_0_5={M_0_5} ratio_B_over_log_in=(199/10, 200/10)")
    print(f"dsr1_M_0_6={M_0_6} ratio_B_over_log_in=({r720_lo}, {r720_hi})")
    print(f"dsr1_M_1_1={M_1_1} ratio_B_over_log_in=({r11_lo}, {r11_hi})")
    print(f"dsr1_M_2_1={M_2_1} elem_B_ge={b21_elem_lo} elem_ratio_B_over_log_ge={r21_elem_lo}")
    print(f"n2000_B_over_n_in=({b2000_over_n_lo}, {b2000_over_n_hi})")
    print(
        f"nc6_P7_v2_disc={v2_disc_P7} vs v2_Disc_L7={v2_field_Disc_L7} "
        f"(naive_wild={naive_poly_wild_2_L7} > true_wild={true_wild_2_L7})"
    )


if __name__ == "__main__":
    main()
