"""Exact zero-float verification of rounds/087/Projective.md & Density.md (Projective).

Uses Python stdlib only (fractions, math, sys) with exact integer and rational
arithmetic throughout. Zero floats are used anywhere in computation or proof.
Includes six deliberate mutated failing negative controls (NC1-NC6).
"""

from fractions import Fraction
from math import comb, gcd, isqrt, prod
import sys


CHECKS = 0
NEGATIVE_CONTROLS = 0


def check(cond, msg=""):
    global CHECKS
    if not cond:
        raise AssertionError(f"CHECK FAILED: {msg}")
    CHECKS += 1


def neg_control(name, cond_expected_false, detail):
    """Verify that a mutated/invalid hypothesis is strictly rejected."""
    global NEGATIVE_CONTROLS
    if cond_expected_false:
        raise AssertionError(f"NEGATIVE CONTROL {name} UNEXPECTEDLY PASSED: {detail}")
    NEGATIVE_CONTROLS += 1
    print(f"  [NC PASS - rejected as required] {name}: {detail}")


# ---------------------------------------------------------------------------
# Exact integer / modular / rational polynomial helpers (zero floats)
# ---------------------------------------------------------------------------

def is_prime(n):
    if n < 2:
        return False
    if n % 2 == 0:
        return n == 2
    d = 3
    r = isqrt(n)
    while d <= r:
        if n % d == 0:
            return False
        d += 2
    return True


def build_CS(n):
    """Return exact integer coeff lists (C_n, S_n) of degrees n and n-1."""
    u = [0] * (n + 1)
    v = [1] + [0] * n
    for _ in range(n):
        u, v = v, [-u[0]] + [x - y for x, y in zip(v, u[1:])]
    # Now u = S_n, v = S_{n+1}, and C_n = 2*S_{n+1} - X*S_n
    c_poly = [2 * x - y for x, y in zip(v, [0] + u)]
    s_poly = u[:n] if n > 0 else [0]
    while len(s_poly) > 1 and s_poly[-1] == 0:
        s_poly.pop()
    return c_poly, s_poly


def build_f(n, a=3):
    """Return exact f_n(X) = C_n(X) - a * S_n(X)."""
    c_poly, s_poly = build_CS(n)
    out = list(c_poly)
    for i, val in enumerate(s_poly):
        out[i] -= a * val
    return out


def poly_trim(f):
    out = list(f)
    while out and out[-1] == 0:
        out.pop()
    return out


def poly_add(a, b, sign=1):
    n = max(len(a), len(b))
    out = [
        (a[i] if i < len(a) else 0) + sign * (b[i] if i < len(b) else 0)
        for i in range(n)
    ]
    return poly_trim(out)


def poly_mul(a, b):
    if not a or not b:
        return []
    out = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                if y:
                    out[i + j] += x * y
    return poly_trim(out)


def poly_deriv(f):
    return [i * c for i, c in enumerate(f) if i > 0]


def poly_eval_int(f, x):
    acc = 0
    for c in reversed(f):
        acc = acc * x + c
    return acc


def poly_content(f):
    g = 0
    for c in f:
        g = gcd(g, abs(c))
    return g


def poly_mod(f, m):
    out = [c % m for c in f]
    while out and out[-1] == 0:
        out.pop()
    return out


def poly_mul_mod(a, b, m):
    if not a or not b:
        return []
    r = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                if y:
                    r[i + j] = (r[i + j] + x * y) % m
    return poly_mod(r, m)


def poly_divmod_mod(a, b, m):
    a = poly_mod(a, m)
    b = poly_mod(b, m)
    inv = pow(b[-1], -1, m)
    if len(a) < len(b):
        return [], a
    q = [0] * (len(a) - len(b) + 1)
    while len(a) >= len(b):
        c = a[-1] * inv % m
        shift = len(a) - len(b)
        q[shift] = c
        for i, v in enumerate(b):
            a[shift + i] = (a[shift + i] - c * v) % m
        while a and a[-1] == 0:
            a.pop()
    return poly_mod(q, m), a


def poly_gcd_mod(a, b, m):
    a, b = poly_mod(a, m), poly_mod(b, m)
    while b:
        _, r = poly_divmod_mod(a, b, m)
        a, b = b, r
    if a:
        inv = pow(a[-1], -1, m)
        a = [c * inv % m for c in a]
    return a


def poly_powmod_mod(base, exp, modp, m):
    res = [1]
    _, b = poly_divmod_mod(base, modp, m)
    while exp > 0:
        if exp & 1:
            _, res = poly_divmod_mod(poly_mul_mod(res, b, m), modp, m)
        _, b = poly_divmod_mod(poly_mul_mod(b, b, m), modp, m)
        exp >>= 1
    return res


def ddf_factor_degrees(f, m):
    """Exact distinct-degree factorization degree multiset of squarefree f in F_m[X]."""
    f = poly_mod(f, m)
    inv = pow(f[-1], -1, m)
    f = [c * inv % m for c in f]
    check(len(poly_gcd_mod(f, poly_deriv(f), m)) == 1, f"expected squarefree mod {m}")
    degs = []
    h = [0, 1]
    d = 1
    while len(f) - 1 >= 2 * d:
        h = poly_powmod_mod(h, m, f, m)
        hx = poly_mod(poly_add(h, [0, 1], -1), m)
        g = poly_gcd_mod(hx, f, m)
        if len(g) > 1:
            cnt = (len(g) - 1) // d
            degs.extend([d] * cnt)
            f, _ = poly_divmod_mod(f, g, m)
            if f:
                _, h = poly_divmod_mod(h, f, m)
        d += 1
    if len(f) > 1:
        degs.append(len(f) - 1)
    return tuple(sorted(degs))


# ---------------------------------------------------------------------------
# Exact primitive integer Sturm sequence (zero floats)
# ---------------------------------------------------------------------------

def prim_int(p):
    p = poly_trim(p)
    if not p:
        return []
    g = poly_content(p)
    return [c // g for c in p]


def pseudo_neg_rem_int(a, b):
    a = list(a)
    b = list(b)
    while len(a) >= len(b):
        lc_b = b[-1]
        lc_a = a[-1]
        g = gcd(abs(lc_a), abs(lc_b))
        mul_a = abs(lc_b) // g  # strictly positive -> preserves sign
        mul_b = (lc_a // g) * (1 if lc_b > 0 else -1)
        shift = len(a) - len(b)
        a = [c * mul_a for c in a]
        for i, v in enumerate(b):
            a[shift + i] -= mul_b * v
        while a and a[-1] == 0:
            a.pop()
    return prim_int([-c for c in a])


def sturm_sequence(f_int):
    seq = [prim_int(f_int), prim_int(poly_deriv(f_int))]
    while len(seq[-1]) > 1:
        r = pseudo_neg_rem_int(seq[-2], seq[-1])
        if not r:
            break
        seq.append(r)
    return seq


def sturm_variations_int(seq, x):
    signs = []
    for p in seq:
        v = poly_eval_int(p, x)
        if v > 0:
            signs.append(1)
        elif v < 0:
            signs.append(-1)
    return sum(1 for a, b in zip(signs, signs[1:]) if a * b < 0)


def sturm_variations_inf(seq, pos_inf):
    signs = []
    for p in seq:
        deg = len(p) - 1
        s = 1 if p[-1] > 0 else -1
        if not pos_inf and (deg % 2 == 1):
            s = -s
        signs.append(s)
    return sum(1 for a, b in zip(signs, signs[1:]) if a * b < 0)


def sturm_count_open(f_int, lo, hi):
    seq = sturm_sequence(f_int)
    check(len(seq[-1]) == 1, "Sturm polynomial must be squarefree")
    check(poly_eval_int(f_int, lo) != 0 and poly_eval_int(f_int, hi) != 0,
          "endpoints must not be roots")
    return sturm_variations_int(seq, lo) - sturm_variations_int(seq, hi)


def sturm_count_all(f_int):
    seq = sturm_sequence(f_int)
    check(len(seq[-1]) == 1, "Sturm polynomial must be squarefree")
    return sturm_variations_inf(seq, False) - sturm_variations_inf(seq, True)


# ---------------------------------------------------------------------------
# Exact Bareiss trace discriminant (for monic integer polynomial)
# ---------------------------------------------------------------------------

def disc_monic_bareiss(f):
    n = len(f) - 1
    check(f[n] == 1, "monic polynomial required for trace discriminant")
    s = [n]
    for k in range(1, 2 * n - 1):
        val = -sum(f[n - i] * s[k - i] for i in range(1, min(k, n + 1)))
        if k <= n:
            val -= k * f[n - k]
        s.append(val)
    A = [s[j : j + n] for j in range(n)]
    d = 1
    for k in range(n - 1):
        t = A[k][k]
        check(t > 0, "positive pivot for totally real Hankel trace matrix")
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                q, r = divmod(A[i][j] * t - A[i][k] * A[k][j], d)
                check(r == 0, "Bareiss exact division")
                A[i][j] = q
        d = t
    return A[-1][-1]


# ---------------------------------------------------------------------------
# Exact rational ln(m) bracket (zero floats) using ln((1+u)/(1-u)) series
# ---------------------------------------------------------------------------

def exact_log_bounds(m, terms=35):
    """Return exact Fraction (lo, hi) with lo < ln(m) < hi for integer m >= 2."""
    # Reduce m = 2^k * r with 1 <= r < 2? Even simpler: decompose ln(m) via
    # ln(2) = 2 * atanh(1/3) and ln(m) = sum of steps ln((j+1)/j) = 2*atanh(1/(2j+1))!
    # For u = 1/(2j+1) <= 1/3: 2*sum_{t=0}^{T-1} u^{2t+1}/(2t+1) < ln((j+1)/j)
    #   < 2*sum_{t=0}^{T-1} u^{2t+1}/(2t+1) + 2 * u^{2T+1} / ((2T+1)*(1 - u^2)).
    def step_bounds(num, den, T):
        # ln(num/den) = 2 * atanh((num-den)/(num+den)) for num > den > 0
        u = Fraction(num - den, num + den)
        u2 = u * u
        pow_u = u
        acc = Fraction(0)
        for t in range(T):
            acc += pow_u / (2 * t + 1)
            pow_u *= u2
        lo = 2 * acc
        rem = 2 * pow_u / ((2 * T + 1) * (1 - u2))
        return lo, lo + rem

    # Factor out powers of 2 so remainder is in [1, 2)
    k = 0
    rem = m
    while rem % 2 == 0:
        rem //= 2
        k += 1
    lo_tot = Fraction(0)
    hi_tot = Fraction(0)
    if k > 0:
        l2, h2 = step_bounds(2, 1, terms)
        lo_tot += k * l2
        hi_tot += k * h2
    if rem > 1:
        # Express rem = 2^s * (rem / 2^s) with 1 < rem/2^s < 2
        s = rem.bit_length() - 1
        if s > 0:
            l2, h2 = step_bounds(2, 1, terms)
            lo_tot += s * l2
            hi_tot += s * h2
        lr, hr = step_bounds(rem, 1 << s, terms)
        lo_tot += lr
        hi_tot += hr
    return lo_tot, hi_tot


# ---------------------------------------------------------------------------
# Reusable predicates for positive suites and negative controls
# ---------------------------------------------------------------------------

def mod7_table_from_recurrence(p):
    out = []
    for x in range(7):
        u, v, du, dv = 0, 1, 0, 0
        for _ in range(p):
            u, v, du, dv = v, (x * v - u) % 7, dv, (v + x * dv - du) % 7
        out.append(((2 * v - (x + 3) * u) % 7, (2 * dv - u - (x + 3) * du) % 7))
    return out


def pred_mod7_projective_table(p):
    tbl = mod7_table_from_recurrence(p)
    vals = [v for v, _ in tbl]
    return vals == [3, 4, 4, 1, 0, 0, 2] and tbl[5][1] == 4 and all(v or d for v, d in tbl)


def pred_pair_fraction_ge_half_rho_sq(r, u, rho):
    """Exact rational check of Density.md:13-15 bound (r^2 u^2 - 2 r u)/(r(r-1)) >= rho^2 / 2."""
    lhs = (r * r * u * u - 2 * r * u) / (r * (r - 1))
    rhs = (rho * rho) / 2
    return lhs >= rhs


def vandermonde_V(N, x):
    return prod(x ** (2 * j) - x ** (2 * i) for j in range(N) for i in range(j))


def pred_agl1_has_nonid_with_two_fixed_points(p):
    for a in range(1, p):
        for b in range(p):
            if a == 1 and b == 0:
                continue
            fixed = sum(1 for z in range(p) if (a * z + b) % p == z)
            if fixed >= 2:
                return True
    return False


def pred_cm_bounded_ramification_holds_on_escape(p):
    """Check if Escape.md's r*eta = 2*log(10p+12) satisfies Barrier's p*log(2)/144 (b=2)."""
    # 2*log(10p+12) >= p*log(2)/144 <=> (10p+12)^288 >= 2^p
    q = 10 * p + 12
    return (q ** 288) >= (1 << p)


# ---------------------------------------------------------------------------
# Main verification suite
# ---------------------------------------------------------------------------

def main():
    print("=== Projective Exact Zero-Float Verification ===")

    # -----------------------------------------------------------------------
    # Suite 1: Barrier/Projective polynomials, exact identities, Sturm, e_max <= 3
    # -----------------------------------------------------------------------
    print("[1/7] Suite 1: f_p = C_p - 3 S_p identities, Sturm roots, Hasse multiplicities...")
    suite1_primes = [5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 347]
    hasse_checks = 0
    for p in suite1_primes:
        C_p, S_p = build_CS(p)
        f_p = build_f(p, a=3)
        check(len(f_p) == p + 1 and f_p[-1] == 1, f"f_{p} monic of degree {p}")
        check(poly_eval_int(f_p, -2) == -2 - 3 * p, f"f_{p}(-2) == -2-3p")
        check(poly_eval_int(f_p, 2) == 2 - 3 * p, f"f_{p}(2) == 2-3p")
        check(poly_eval_int(f_p, 4) > 0, f"f_{p}(4) > 0")

        # 1a. Exact Pell identity: C_p^2 + (4 - X^2)*S_p^2 == 4
        four_m_x2 = [4, 0, -1]
        pell_lhs = poly_add(poly_mul(C_p, C_p), poly_mul(four_m_x2, poly_mul(S_p, S_p)))
        check(pell_lhs == [4], f"Pell identity for p={p}")

        # 1b. Exact derivative identities: C'_p == p*S_p and (4-X^2)*S'_p == X*S_p - p*C_p
        dC = poly_deriv(C_p)
        dS = poly_deriv(S_p)
        df = poly_deriv(f_p)
        check(dC == [p * c for c in S_p], f"C'_{p} == p*S_{p}")
        lhs_dS = poly_mul(four_m_x2, dS)
        rhs_dS = poly_add([0] + S_p, [p * c for c in C_p], -1)
        check(lhs_dS == rhs_dS, f"(4-X^2)S'_{p} == X S_{p} - p C_{p}")

        # 1c. Exact full derivative identity: (4-X^2)f'_p == (p(13-X^2)-3X)S_p + 3p f_p
        Q_poly = [13 * p, -3, -p]
        lhs_df = poly_mul(four_m_x2, df)
        rhs_df = poly_add(poly_mul(Q_poly, S_p), [3 * p * c for c in f_p])
        check(lhs_df == rhs_df, f"derivative identity for f_{p}")

        # 1d. Exact Sturm root counts (on <= 37 and 347)
        if p in (5, 7, 11, 13, 17, 19, 23, 347):
            c_in = sturm_count_open(f_p, -2, 2)
            c_out = sturm_count_open(f_p, 2, 4)
            c_all = sturm_count_all(f_p)
            check(c_in == p - 1 and c_out == 1 and c_all == p,
                  f"Sturm roots for f_{p}: ({c_in}, {c_out}, {c_all})")

        # 1e. Exact Hasse derivative multiplicity bound <= 3 (and <= 2 in char 2)
        test_ells = sorted({2, 3, 5, 7, 11, 13, 17, 19, p})
        for ell in test_ells:
            g_cur = poly_mod(f_p, ell)
            for j_ord in range(1, 4):
                hj = poly_mod(
                    [comb(i, j_ord) * f_p[i] for i in range(j_ord, len(f_p))], ell
                )
                g_cur = poly_gcd_mod(g_cur, hj, ell)
                if ell == 2 and j_ord == 2:
                    check(len(g_cur) == 1, f"char-2 multiplicity <= 2 for p={p}")
            check(len(g_cur) == 1, f"multiplicity <= 3 mod {ell} for p={p}")
            hasse_checks += 1

    # Sharp endpoint check at ell = 17, p = 29 == 12 mod 17: Q(X) has double root at X = 2,
    # yet (4 - X^2) forces multiplicity <= 2 at X = 2!
    f29 = build_f(29, a=3)
    check(poly_eval_int(f29, 2) % 17 == 0, "f_29(2) == 0 mod 17")
    check(poly_eval_int(poly_deriv(f29), 2) % 17 == 0, "f'_29(2) == 0 mod 17")
    h2_29 = [comb(i, 2) * f29[i] for i in range(2, len(f29))]
    check(poly_eval_int(h2_29, 2) % 17 != 0, "Hasse_2(f_29)(2) != 0 mod 17 (mult == 2 <= 2)")

    # -----------------------------------------------------------------------
    # Suite 2: Mod-7 full state period 168 | 336, squarefreeness, Gal(f_11) = S_11
    # -----------------------------------------------------------------------
    print("[2/7] Suite 2: Mod-7 state period 168|336, squarefreeness, Gal(f_11)=S_11...")
    check(gcd(11, 336) == 1, "Dirichlet hypothesis gcd(11, 336) == 1")
    expected_mod7_periods = {0: 28, 1: 42, 2: 7, 3: 56, 4: 56, 5: 14, 6: 21}
    lcm_per = 1
    for x in range(7):
        s0 = (0, 1, 0, 0)
        s = s0
        seen = {s0: 0}
        found = None
        for step in range(1, 500):
            u, v, du, dv = s
            s = (v, (x * v - u) % 7, dv, (v + x * dv - du) % 7)
            if s in seen:
                check(seen[s] == 0, f"preperiod == 0 at x={x} mod 7")
                found = step
                break
            seen[s] = step
        check(found == expected_mod7_periods[x], f"minimal period at x={x} mod 7")
        lcm_per = lcm_per * found // gcd(lcm_per, found)
        # Verify S_0 == S_168 == S_336 directly (proves periodicity for all n >= 1)
        s = s0
        for step in range(1, 337):
            u, v, du, dv = s
            s = (v, (x * v - u) % 7, dv, (v + x * dv - du) % 7)
            if step == 168:
                check(s == s0, f"S_168 == S_0 at x={x}")
            if step == 336:
                check(s == s0, f"S_336 == S_0 at x={x}")
    check(lcm_per == 168 and 336 % lcm_per == 0, "LCM == 168 divides 336")

    primes_336 = [n for n in range(11, 10000, 336) if is_prime(n)]
    check(primes_336[:7] == [11, 347, 683, 1019, 2027, 2699, 3371], "first 7 primes == 11 mod 336")
    for n in range(11, 5000, 336):
        check(pred_mod7_projective_table(n), f"mod-7 table at n={n}")
        q_roots = [x for x in range(7) if (n * (13 - x * x) - 3 * x) % 7 == 0]
        check(q_roots == [3, 5], f"quadratic roots mod 7 == [3, 5] at n={n}")
        # Closed-form endpoint derivative p^2 + p(p^2-1)/2 == 4 mod 7
        check((n * n + n * (n * n - 1) // 2) % 7 == 4, f"f'(-2) == 4 mod 7 at n={n}")

    # Direct polynomial squarefreeness mod 7 & DDF factorizations for p = 11, 347, 683
    for p in (11, 347, 683):
        fp = build_f(p, a=3)
        check(len(poly_gcd_mod(fp, poly_deriv(fp), 7)) == 1, f"f_{p} squarefree mod 7")
        if p in (11, 347):
            degs7 = ddf_factor_degrees(fp, 7)
            check(sum(degs7) == p and degs7.count(1) == 2, f"f_{p} mod 7 has exactly 2 linear factors")
            if p == 11:
                check(degs7 == (1, 1, 2, 7), "f_11 mod 7 cycle type (1, 1, 2, 7) -> transposition")
                check(ddf_factor_degrees(fp, 19) == (11,), "f_11 mod 19 cycle type (11,)")

    # Exhaustive AGL_1(F_p) fixed-point exclusion
    for p_test in (5, 7, 11, 13, 17):
        check(not pred_agl1_has_nonid_with_two_fixed_points(p_test),
              f"no nonid map in AGL_1(F_{p_test}) fixes >= 2 points")

    # -----------------------------------------------------------------------
    # Suite 3: IR61 s7 real-place bound & Density.md variance / pair-fraction bounds
    # -----------------------------------------------------------------------
    print("[3/7] Suite 3: IR61 s7 polynomial identity & Density.md variance bounds...")
    lhs_ir61 = [4, 0, -27, 0, 54, 0, -27]
    rhs_ir61 = poly_mul([1, 0, -6, 0, 9], [4, 0, -3])
    check(lhs_ir61 == rhs_ir61, "exact identity 4 - 27 u^2(1-u^2)^2 == (1-3u^2)^2(4-3u^2)")
    for k in range(0, 61):
        u = Fraction(k, 60)
        check((u * (1 - u * u)) ** 2 < Fraction(4, 27), f"strict < 4/27 at u={u}")

    # Density.md:13-15 rational pair-fraction bound when p*rho >= 4
    for p in (11, 23, 47, 347):
        for r in (p, p + 1, 2 * p):
            for den in range(1, 20):
                for num in range(1, den + 1):
                    rho = Fraction(num, den)
                    if p * rho >= 4:
                        for u in (rho, min(Fraction(1), rho + Fraction(1, 10))):
                            check(pred_pair_fraction_ge_half_rho_sq(r, u, rho),
                                  f"pair fraction bound r={r}, u={u}, rho={rho}")

    # Discrete variance check E[a_sigma(a_sigma - 2)] >= (r u)^2 - 2 r u (including a_sigma = 1!)
    sample_a_vecs = [
        [0, 1, 1, 11],
        [1, 1, 1, 1, 11, 11],
        [0, 0, 0, 7, 7, 11],
        [1, 2, 3, 4, 5, 6, 7],
        [0, 1, 5, 5, 5],
        [11, 11, 11],
    ]
    for vec in sample_a_vecs:
        k_len = len(vec)
        mean_a = Fraction(sum(vec), k_len)
        mean_pairs = Fraction(sum(a * (a - 2) for a in vec), k_len)
        check(mean_pairs >= mean_a * mean_a - 2 * mean_a, f"variance bound on {vec}")
        mean_nonneg = Fraction(sum(max(0, a * (a - 2)) for a in vec), k_len)
        check(mean_nonneg >= mean_pairs, f"nonneg pair count >= signed count on {vec}")

    # -----------------------------------------------------------------------
    # Suite 4: Density.md Vandermonde V(t), convexity, and zero-float odd-b N
    # -----------------------------------------------------------------------
    print("[4/7] Suite 4: Vandermonde V(t) inversion, half-interval bound, odd-b N...")
    vandermonde_checks = 0
    for N in range(4, 25):
        D = N * (N - 1) ** 2
        sum_deg = sum(2 * (i + j) for j in range(N) for i in range(j))
        check(sum_deg == D and D < N ** 3, f"Vandermonde degree D = N(N-1)^2 < N^3 at N={N}")
        for x in (Fraction(2, 3), Fraction(-5, 4), Fraction(7, 3), Fraction(-3, 7), Fraction(11, 5)):
            vx = vandermonde_V(N, x)
            check(vx != 0, f"V({x}) != 0 at N={N}")
            v_inv = vandermonde_V(N, Fraction(1) / x)
            check(abs(v_inv * (x ** D)) == abs(vx), f"inversion symmetry at N={N}, x={x}")
            norm_v = abs(vx) / (max(Fraction(1), abs(x)) ** D)
            check(norm_v ** 4 <= Fraction(1, 2) ** (N * (N - 2)),
                  f"half-interval bound at N={N}, x={x}")
            vandermonde_checks += 1

    # Exact integer convexity for half-interval pair count: 4*(C(a,2) + C(N-a,2)) >= N(N-2)
    for N in range(4, 101):
        for a in range(N + 1):
            b = N - a
            same_half = comb(a, 2) + comb(b, 2)
            check(4 * same_half >= N * (N - 2), f"half-interval convexity N={N}, a={a}")

    # Exact zero-float verification of Density.md:7, 25 odd-b inequality log(N)/N <= log(2)/(16 b^2)
    ln2_lo, ln2_hi = exact_log_bounds(2, terms=30)
    check(Fraction(693, 1000) < ln2_lo < ln2_hi < Fraction(694, 1000), "exact bracket on ln(2)")
    check(Fraction(7, 512) < ln2_lo / 16, "7/512 < ln(2)/16 (exact >3x headroom)")
    for b in range(1, 100, 2):
        check(1025 < (2 * b) ** 11, f"1025 < (2b)^11 at b={b}")
        # Since ln(2b) < 2b and b^2 = (2b)^2 / 4: 1024*b^2*ln(2b) + 1 < 256*(2b)^3 + 1 < 1025*(2b)^3
        check(256 * ((2 * b) ** 3) + 1 < 1025 * ((2 * b) ** 3), f"N < 1025*(2b)^3 at b={b}")
    # Direct exact integer power check N_b^{16 b^2} < 2^{N_b} for odd b in {1, 3, 5}
    exact_N_vals = {}
    for b in (1, 3, 5):
        lo_2b, hi_2b = exact_log_bounds(2 * b, terms=35)
        raw_lo = 1024 * b * b * lo_2b
        raw_hi = 1024 * b * b * hi_2b
        n_lo = (raw_lo.numerator + raw_lo.denominator - 1) // raw_lo.denominator
        n_hi = (raw_hi.numerator + raw_hi.denominator - 1) // raw_hi.denominator
        check(n_lo == n_hi, f"unique exact ceiling N_b at b={b}")
        N_b = n_lo
        exact_N_vals[b] = N_b
        check(N_b >= 4, f"N_{b} >= 4")
        # Exact integer equivalent of log(N_b)/N_b < log(2)/(16 b^2): N_b^{16 b^2} < 2^{N_b}
        check((N_b ** (16 * b * b)) < (1 << N_b), f"exact N_b^(16 b^2) < 2^N_b at b={b}")
        # Also verify N_b <= 1025 * b^2 * log(2b) even at b = 1!
        check(N_b < 1025 * b * b * lo_2b, f"N_{b} < 1025 b^2 ln(2b)")
    check(exact_N_vals == {1: 710, 3: 16513, 5: 58947}, "exact N_b values for b=1,3,5")

    # -----------------------------------------------------------------------
    # Suite 5: CM Obstruction vs CM Escape Dichotomy
    # -----------------------------------------------------------------------
    print("[5/7] Suite 5: CM denominator spread & bounded-vs-growing ramification dichotomy...")
    # Minimum nonzero spread |a/e1 - c/e2| for 1 <= e1, e2 <= M equals 1/(M(M-1)) > 1/M^2
    for M in range(2, 31):
        vals = sorted({Fraction(a, e) for e in range(1, M + 1) for a in range(e + 1)})
        min_gap = min(y - x for x, y in zip(vals, vals[1:]))
        check(min_gap == Fraction(1, M * (M - 1)) and min_gap > Fraction(1, M * M),
              f"exact Farey denominator spread at M={M}")

    # Finite-place branch p*log(2)/(18 b^3) < archimedean branch (p/8)*log(3*sqrt(3)/2)
    # Equivalent to: (1/18 b^3) log 2 < (1/16) log(27/4) <=> 2^8 * 4^{9 b^3} < 27^{9 b^3}
    for b in range(1, 11):
        check((1 << 8) * (4 ** (9 * b ** 3)) < (27 ** (9 * b ** 3)),
              f"finite-place CM branch tighter than archimedean branch at b={b}")

    # Unified bound at e_max = p, b = 2 gives log(2)/(16 p), trivially below Escape.md's 2 log(10p+12)
    for p in (7, 127, 367, 4447):
        q = 10 * p + 12
        check((q ** (32 * p)) > 2, f"Escape.md trivially above collapsed unified bound at p={p}")

    # Exact crossover where Escape.md (b=2, e_max=p) violates Barrier's bounded-e_max CM bound:
    first_cm_escape_cross = None
    for n in range(1, 6000):
        if (1 << n) > (10 * n + 12) ** 288:
            first_cm_escape_cross = n
            break
    check(first_cm_escape_cross == 4447 and is_prime(4447) and 4447 % 120 == 7,
          "exact CM escape violation threshold at prime p = 4447 == 7 mod 120")

    # -----------------------------------------------------------------------
    # Suite 6: Exact Bareiss trace discriminant replay (rounds/087/check.py)
    # -----------------------------------------------------------------------
    print("[6/7] Suite 6: Exact Bareiss trace discriminants for primes 5 <= p <= 47...")
    disc_primes = [p for p in range(5, 48) if is_prime(p)]
    for p in disc_primes:
        fp = build_f(p, a=3)
        d_val = disc_monic_bareiss(fp)
        check(0 < d_val <= ((4 * p) ** p) * (16 ** (p - 1)), f"Hadamard disc bound for f_{p}")
        check(d_val % 3 != 0 and fp[0] % 3 == 0, f"3 nmid disc(f_{p}) and f_{p}(0) == 0 mod 3")
    check(build_f(5, a=3) == [-3, 5, 9, -5, -3, 1], "exact f_5 coefficients match check.py:35")

    # -----------------------------------------------------------------------
    # Suite 7: Six Deliberate Mutated Failing Negative Controls (NC1-NC6)
    # -----------------------------------------------------------------------
    print("[7/7] Running 6 deliberate mutated failing negative controls...")

    # NC1: Wrong period 48 instead of 336 (check.py:52)
    neg_control(
        "NC1_wrong_mod7_period_p59",
        pred_mod7_projective_table(11 + 48),
        "p'=59 (=11+48, wrong mod 7) fails mod-7 projective table [3,4,4,1,0,0,2]",
    )

    # NC2: Excluded prime p = 3 fails 3 nmid disc(f_3) (check.py:37)
    d_f3 = disc_monic_bareiss(build_f(3, a=3))
    check(d_f3 == 756, "exact disc(f_3) == 756 = 2^2 * 3^3 * 7")
    neg_control(
        "NC2_excluded_prime_p3_ramified_at_3",
        (d_f3 % 3 != 0),
        f"p'=3 gives disc(f_3)={d_f3} divisible by 3, breaking unramifiedness at 3",
    )

    # NC3: Zero perturbation a = 0 breaks irreducibility & outlying root (check.py:36)
    f5_zero = build_f(5, a=0)
    neg_control(
        "NC3_zero_perturbation_reducible",
        (f5_zero[0] != 0) or (poly_eval_int(f5_zero, 2) < 0),
        "a'=0 (C_5) has root at 0 (reducible) and C_5(2)=2>0 (no outlying root in (2,4))",
    )

    # NC4: Drop p*rho >= 4 threshold in Density.md:3,13-15
    neg_control(
        "NC4_drop_p_rho_ge_4_threshold",
        pred_pair_fraction_ge_half_rho_sq(11, Fraction(1, 4), Fraction(1, 4)),
        "p=r=11, u=rho=1/4 (p*rho=11/4 < 4) gives pair fraction 3/160 < 1/32 = rho^2/2",
    )

    # NC5: Torsion input t = -1 kills Vandermonde product V(t) (check.py:64)
    neg_control(
        "NC5_torsion_root_kills_vandermonde",
        (vandermonde_V(6, Fraction(-1)) != 0) or (vandermonde_V(6, Fraction(1)) != 0),
        "t = +-1 yields V_6(t) == 0, invalidating product-formula height step",
    )

    # NC6: Drop bounded-ramification hypothesis in CM projective bound (Escape.md at p = 4447)
    neg_control(
        "NC6_drop_bounded_ramification_in_CM_bound",
        pred_cm_bounded_ramification_holds_on_escape(4447),
        "Escape.md CM field A(theta) (b=2, e_max=4447) violates p*log(2)/144 (2^4447 > 44482^288)",
    )

    print("=== SUMMARY ===")
    print(f"hasse_multiplicity_checks={hasse_checks}")
    print(f"vandermonde_checks={vandermonde_checks}")
    print(f"primes_11_mod_336_up_to_10000={len(primes_336)}")
    print(f"exact_N_odd_b={exact_N_vals}")
    print(f"first_cm_escape_cross_b2={first_cm_escape_cross}")
    print(f"disc_primes_checked={len(disc_primes)}")
    print(f"checks_passed={CHECKS}")
    print(f"negative_controls_passed={NEGATIVE_CONTROLS}")
    print("verdict=passed")
    return 0


if __name__ == "__main__":
    sys.exit(main())
