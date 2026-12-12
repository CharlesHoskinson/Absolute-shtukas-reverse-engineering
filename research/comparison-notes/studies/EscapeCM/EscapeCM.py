"""Exact zero-float verification of rounds/088/Escape.md (EscapeCM).

Uses Python stdlib only (fractions, math, sys) with exact integer and rational
arithmetic throughout. Zero floats are used anywhere in computation or proof.
Includes six deliberate mutated failing negative controls (NC1-NC6).
"""

from fractions import Fraction
from math import comb, gcd, isqrt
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


def factorize(n):
    fac = {}
    d = 2
    while d * d <= n:
        while n % d == 0:
            fac[d] = fac.get(d, 0) + 1
            n //= d
        d += 1 if d == 2 else 2
    if n > 1:
        fac[n] = fac.get(n, 0) + 1
    return fac


def v_p(n, ell):
    if n == 0:
        raise ValueError("v_p(0) is undefined")
    n = abs(n)
    k = 0
    while n % ell == 0:
        n //= ell
        k += 1
    return k


def cheb_C(n):
    """Return exact integer coefficients [c_0, ..., c_n] of C_n(X)."""
    if n == 0:
        return [2]
    if n == 1:
        return [0, 1]
    a, b = [2], [0, 1]
    for _ in range(2, n + 1):
        nxt = [0] + b
        for i, v in enumerate(a):
            nxt[i] -= v
        a, b = b, nxt
    return b


def build_g(p, q):
    """Build exact g(X) = q*(C_p(X) + C_{p-1}(X)) - 1 as integer coeff list."""
    cp = cheb_C(p)
    cm = cheb_C(p - 1) + [0]
    g = [q * (a + b) for a, b in zip(cp, cm)]
    g[0] -= 1
    return g


def build_H(p, q):
    """Build exact sparse H(T) = q*T^{2p} + q*T^{2p-1} - T^p + q*T + q."""
    H = [0] * (2 * p + 1)
    H[0] = q
    H[1] = q
    H[p] = -1
    H[2 * p - 1] = q
    H[2 * p] = q
    return H


def poly_deriv(f):
    return [i * c for i, c in enumerate(f) if i > 0]


def poly_eval_int(f, x):
    acc = 0
    for c in reversed(f):
        acc = acc * x + c
    return acc


def poly_eval_mod(f, x, m):
    acc = 0
    for c in reversed(f):
        acc = (acc * x + c) % m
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


def poly_add_mod(a, b, sign, m):
    n = max(len(a), len(b))
    r = [
        ((a[i] if i < len(a) else 0) + sign * (b[i] if i < len(b) else 0)) % m
        for i in range(n)
    ]
    return poly_mod(r, m)


def poly_divmod_mod(a, b, m):
    a = poly_mod(a, m)
    b = poly_mod(b, m)
    if not b:
        raise ZeroDivisionError("division by zero polynomial")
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
        hx = poly_add_mod(h, [0, 1], -1, m)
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
    p = list(p)
    while p and p[-1] == 0:
        p.pop()
    if not p:
        return []
    g = poly_content(p)
    return [c // g for c in p]


def pseudo_neg_rem_int(a, b):
    """Negative pseudo-remainder scaling only by positive integers to preserve sign."""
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


def sturm_sign_variations_at_int(seq, x):
    signs = []
    for p in seq:
        v = poly_eval_int(p, x)
        if v > 0:
            signs.append(1)
        elif v < 0:
            signs.append(-1)
    return sum(1 for a, b in zip(signs, signs[1:]) if a * b < 0)


def sturm_sign_variations_at_inf(seq, pos_inf):
    signs = []
    for p in seq:
        deg = len(p) - 1
        s = 1 if p[-1] > 0 else -1
        if not pos_inf and (deg % 2 == 1):
            s = -s
        signs.append(s)
    return sum(1 for a, b in zip(signs, signs[1:]) if a * b < 0)


def sturm_root_count_open_interval(f_int, lo, hi):
    """Exact count of distinct real roots of squarefree f_int in (lo, hi)."""
    seq = sturm_sequence(f_int)
    check(len(seq[-1]) == 1, "Sturm polynomial must be squarefree")
    check(poly_eval_int(f_int, lo) != 0 and poly_eval_int(f_int, hi) != 0,
          "endpoints must not be roots")
    return sturm_sign_variations_at_int(seq, lo) - sturm_sign_variations_at_int(seq, hi)


def sturm_root_count_all_real(f_int):
    seq = sturm_sequence(f_int)
    check(len(seq[-1]) == 1, "Sturm polynomial must be squarefree")
    return sturm_sign_variations_at_inf(seq, False) - sturm_sign_variations_at_inf(seq, True)


# ---------------------------------------------------------------------------
# Exact Bareiss determinant, Sylvester resultant, discriminant, companion matrix
# ---------------------------------------------------------------------------

def det_bareiss_int(mat):
    n = len(mat)
    M = [list(row) for row in mat]
    sign = 1
    prev = 1
    for k in range(n - 1):
        if M[k][k] == 0:
            swap = None
            for r in range(k + 1, n):
                if M[r][k] != 0:
                    swap = r
                    break
            if swap is None:
                return 0
            M[k], M[swap] = M[swap], M[k]
            sign = -sign
        piv = M[k][k]
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                num = M[i][j] * piv - M[i][k] * M[k][j]
                check(num % prev == 0, "Bareiss exact division")
                M[i][j] = num // prev
            M[i][k] = 0
        prev = piv
    return sign * M[n - 1][n - 1]


def resultant_int(f, g):
    m = len(f) - 1
    n = len(g) - 1
    N = m + n
    M = [[0] * N for _ in range(N)]
    for i in range(n):
        for j in range(m + 1):
            M[i][i + j] = f[m - j]
    for i in range(m):
        for j in range(n + 1):
            M[n + i][i + j] = g[n - j]
    return det_bareiss_int(M)


def discriminant_int(f):
    n = len(f) - 1
    r = resultant_int(f, poly_deriv(f))
    sign = 1 if (n * (n - 1) // 2) % 2 == 0 else -1
    check(r % f[-1] == 0, "resultant divisible by leading coefficient")
    return sign * (r // f[-1])


def mat_mul_Q(A, B):
    n = len(A)
    return [[sum(A[i][k] * B[k][j] for k in range(n)) for j in range(n)] for i in range(n)]


def mat_pow_Q(A, e):
    n = len(A)
    res = [[Fraction(1 if i == j else 0) for j in range(n)] for i in range(n)]
    b = A
    while e > 0:
        if e & 1:
            res = mat_mul_Q(res, b)
        b = mat_mul_Q(b, b)
        e >>= 1
    return res


def charpoly_Q(A):
    """Exact characteristic polynomial via Faddeev-LeVerrier over Q."""
    n = len(A)
    c = [Fraction(0)] * (n + 1)
    c[n] = Fraction(1)
    B = [[Fraction(0)] * n for _ in range(n)]
    for k in range(1, n + 1):
        M = A if k == 1 else mat_mul_Q(A, B)
        tr = sum(M[i][i] for i in range(n))
        ck = -tr / k
        c[n - k] = ck
        B = [[M[i][j] + (ck if i == j else Fraction(0)) for j in range(n)] for i in range(n)]
    return c


# ---------------------------------------------------------------------------
# Exact lower convex hull (Newton polygon) using exact integer cross products
# ---------------------------------------------------------------------------

def newton_polygon_segments(poly_int, ell):
    """Return list of ((x0, y0), (x1, y1), Fraction(dy, dx)) for lower hull."""
    pts = [(i, v_p(c, ell)) for i, c in enumerate(poly_int) if c != 0]
    hull = []
    for pt in pts:
        while len(hull) >= 2:
            x1, y1 = hull[-2]
            x2, y2 = hull[-1]
            x3, y3 = pt
            # Cross product (x2-x1)*(y3-y1) - (y2-y1)*(x3-x1) <= 0 => pop hull[-1]
            if (x2 - x1) * (y3 - y1) - (y2 - y1) * (x3 - x1) <= 0:
                hull.pop()
            else:
                break
        hull.append(pt)
    segs = []
    for p0, p1 in zip(hull, hull[1:]):
        segs.append((p0, p1, Fraction(p1[1] - p0[1], p1[0] - p0[0])))
    return segs


# ---------------------------------------------------------------------------
# Predicates reused by BOTH positive tests and negative controls
# ---------------------------------------------------------------------------

def pred_eisenstein_reciprocal_at_2(g):
    """True iff g^{rev}(Y) = Y^p g(1/Y) is primitive and Eisenstein at 2."""
    if not g or len(g) < 2:
        return False
    if poly_content(g) != 1:
        return False
    # Leading coeff of g^{rev} is g[0]; must be odd
    if g[0] % 2 == 0:
        return False
    # All lower coeffs of g^{rev} are g[1..p]; must be even
    if any(c % 2 != 0 for c in g[1:]):
        return False
    # Constant coeff of g^{rev} is g[-1]; must have v_2 == 1
    if g[-1] == 0 or v_p(g[-1], 2) != 1:
        return False
    return True


def pred_integrality_at_5(q):
    """True iff leading coeff q is a 5-adic unit (no roots at infinity mod 5)."""
    return q % 5 != 0


def mod5_table_from_recurrence(n, q=None):
    if q is None:
        q = 10 * n + 12
    out = []
    for x in range(5):
        u, v, d, e = 2, x, 0, 1
        for _ in range(1, n):
            u, v, d, e = v, (x * v - u) % 5, e, (v + x * e - d) % 5
        out.append(((q * (u + v) - 1) % 5, (q * (d + e)) % 5))
    return out


def pred_exactly_two_simple_mod5_roots(n, q=None):
    if q is None:
        q = 10 * n + 12
    if not pred_integrality_at_5(q):
        return False
    tbl = mod5_table_from_recurrence(n, q)
    simple = [x for x, (val, der) in enumerate(tbl) if val == 0 and der != 0]
    mult = [x for x, (val, der) in enumerate(tbl) if val == 0 and der == 0]
    return len(simple) == 2 and len(mult) == 0


def pred_chord_peak_bound(p, q):
    """Exact integer version of q * 4 / (2p - 1) > 1."""
    return 4 * q > 2 * p - 1


def pred_barrier_house_excludes_cm(p, q):
    """Exact integer version of q^{1/p} < sqrt(2) <=> q^2 < 2^p."""
    return q * q < (1 << p)


def pred_agl1_has_nonid_with_two_fixed_points(p):
    """Exhaustive check over AGL_1(F_p) = {z -> a*z + b : a != 0}."""
    for a in range(1, p):
        for b in range(p):
            if a == 1 and b == 0:
                continue
            fixed = sum(1 for z in range(p) if (a * z + b) % p == z)
            if fixed >= 2:
                return True
    return False


# ---------------------------------------------------------------------------
# Main verification suite
# ---------------------------------------------------------------------------

def main():
    print("=== EscapeCM Exact Zero-Float Verification ===")

    # -----------------------------------------------------------------------
    # 1. Chebyshev C_n(X), Laurent substitution H(T), and integral P_beta(T)
    # -----------------------------------------------------------------------
    print("[1/7] Chebyshev recurrence, Laurent identity H(T), and P_beta(T)...")
    for n in range(0, 60):
        c = cheb_C(n)
        check(len(c) == n + 1, f"deg C_{n}")
        if n >= 1:
            check(c[-1] == 1, f"C_{n} monic")
        if n % 2 == 1:
            check(c[0] == 0, f"C_{n}(0) == 0")
        else:
            expected_c0 = 2 if (n // 2) % 2 == 0 else -2
            check(c[0] == expected_c0, f"C_{n}(0) == {expected_c0}")
        # Parity: C_n(-X) = (-1)^n C_n(X)
        for k, coeff in enumerate(c):
            if (n - k) % 2 == 1:
                check(coeff == 0, f"parity C_{n} coeff {k}")

    poly_sample_primes = [7, 127, 367, 487]
    for p in poly_sample_primes:
        q = 10 * p + 12
        g = build_g(p, q)
        H = build_H(p, q)
        # Verify T^p * g(T + T^{-1}) == H(T) exactly via binomial expansion
        laurent = [0] * (2 * p + 1)
        for i, coeff in enumerate(g):
            if coeff == 0:
                continue
            for j in range(i + 1):
                laurent[p + i - 2 * j] += coeff * comb(i, j)
        check(laurent == H, f"Laurent substitution T^p g(T+1/T) == H(T) for p={p}")
        nonzero_terms = [(i, t) for i, t in enumerate(H) if t != 0]
        check(nonzero_terms == [(0, q), (1, q), (p, -1), (2 * p - 1, q), (2 * p, q)],
              f"sparse H(T) terms for p={p}")

    # Verify exact bivariate identity P_beta(z*theta) == q*H(theta) mod (z^p - q)
    # P_beta(T) = T^{2p} + z*T^{2p-1} - T^p + q*z^{p-1}*T + q^2
    # Substitute T = z*theta and reduce z^p -> q:
    #   (z*theta)^{2p}        = z^{2p} theta^{2p}        -> q^2 theta^{2p}
    #   z*(z*theta)^{2p-1}    = z^{2p} theta^{2p-1}      -> q^2 theta^{2p-1}
    #   -(z*theta)^p          = -z^p theta^p             -> -q  theta^p
    #   q*z^{p-1}*(z*theta)   = q*z^p theta              -> q^2 theta
    #   q^2                   = q^2                      -> q^2
    for p in [7, 127, 367]:
        q = 10 * p + 12
        H = build_H(p, q)
        # Terms of P_beta(T) as (deg_T, deg_z, coeff)
        P_beta_terms = [
            (2 * p, 0, 1),
            (2 * p - 1, 1, 1),
            (p, 0, -1),
            (1, p - 1, q),
            (0, 0, q * q),
        ]
        # Substitute T = z*theta and reduce z^k -> q^(k//p) * z^(k%p)
        reduced = {}
        for deg_T, deg_z, coeff in P_beta_terms:
            tot_z = deg_z + deg_T
            quot_p, rem_p = divmod(tot_z, p)
            key = (deg_T, rem_p)
            reduced[key] = reduced.get(key, 0) + coeff * (q ** quot_p)
        # Must have zero remainder z-degree and match q * H(theta) identically
        for (deg_T, rem_p), val in reduced.items():
            check(rem_p == 0, f"P_beta z-degree vanishes for p={p}")
            check(val == q * H[deg_T], f"P_beta(z*theta) == q*H(theta) at deg {deg_T}, p={p}")
        check(len(reduced) == 5, f"P_beta has 5 terms for p={p}")

    # -----------------------------------------------------------------------
    # 2. Arithmetic of p == 7 mod 120, q = 10p+12, Eisenstein at 2
    # -----------------------------------------------------------------------
    print("[2/7] Arithmetic of p == 7 mod 120 (up to 20000) and Eisenstein at 2...")
    check(gcd(7, 120) == 1, "Dirichlet hypothesis gcd(7, 120) == 1")
    primes_20000 = [n for n in range(7, 20001, 120) if is_prime(n)]
    check(primes_20000[:11] == [7, 127, 367, 487, 607, 727, 967, 1087, 1327, 1447, 1567],
          "matches rounds/088/check.txt prime list")
    nonsqfree_q_primes = []
    for p in primes_20000:
        q = 10 * p + 12
        check(p % 2 == 1 and p % 120 == 7, f"p={p} mod 120")
        check(q % 4 == 2 and v_p(q, 2) == 1, f"v_2(q) == 1 for p={p}")
        check(q % 5 == 2 and pred_integrality_at_5(q), f"q == 2 mod 5 for p={p}")
        check(q % 3 == 1, f"q == 1 mod 3 for p={p}")
        check(gcd(q, p) == 1, f"gcd(q, p) == 1 for p={p}")
        check((1 << p) > q, f"2^p > q for p={p}")
        fac = factorize(q)
        if any(e >= 2 for e in fac.values()):
            nonsqfree_q_primes.append((p, q, fac))
        for ell, a in fac.items():
            check(1 <= a < p, f"1 <= v_{ell}(q) < p for p={p}")
            check(gcd(a, p) == 1, f"gcd(v_{ell}(q), p) == 1 for p={p}")
        # Peak bound 4q > 20(2p-1) > 2p-1
        check(pred_chord_peak_bound(p, q), f"chord peak bound for p={p}")
        check(4 * q > 20 * (2 * p - 1), f"strong peak bound > 20 for p={p}")
    check([t[0] for t in nonsqfree_q_primes] == [7927, 13807, 19687],
          "non-squarefree q primes <= 20000")

    for p in poly_sample_primes:
        q = 10 * p + 12
        g = build_g(p, q)
        check(g[0] == -2 * q - 1, f"g(0) == -2q - 1 for p={p}")
        check(all(c % q == 0 for c in g[1:]), f"q divides g[1..p] for p={p}")
        check(pred_eisenstein_reciprocal_at_2(g), f"Eisenstein at 2 for p={p}")
        # Also T^p - q is Eisenstein at 2
        tp_q = [-q] + [0] * (p - 1) + [1]
        check(v_p(tp_q[0], 2) == 1 and tp_q[-1] == 1 and all(c == 0 for c in tp_q[1:-1]),
              f"T^p - q Eisenstein at 2 for p={p}")

    # -----------------------------------------------------------------------
    # 3. Real roots in (-2, 2) via exact Sturm + algebraic IR61 s7 bound
    # -----------------------------------------------------------------------
    print("[3/7] Exact Sturm root counts in (-2, 2) and IR61 s7 real bound...")
    for p in poly_sample_primes:
        q = 10 * p + 12
        g = build_g(p, q)
        check(poly_eval_int(g, 2) == 4 * q - 1 and poly_eval_int(g, 2) > 0, f"g(2) = 4q-1 > 0 for p={p}")
        check(poly_eval_int(g, -2) == -1, f"g(-2) = -1 < 0 for p={p}")
    for p in [7, 127, 367]:
        q = 10 * p + 12
        g = build_g(p, q)
        cnt_open = sturm_root_count_open_interval(g, -2, 2)
        cnt_all = sturm_root_count_all_real(g)
        check(cnt_open == p and cnt_all == p, f"Sturm count == {p} in (-2, 2) and R")

    # Exact zero-float polynomial identity:
    # 4 - 27*u^2*(1 - u^2)^2 == (1 - 3*u^2)^2 * (4 - 3*u^2)
    # LHS coeffs in u^0..u^6: 4 - 27*(u^2 - 2u^4 + u^6) = [4, 0, -27, 0, 54, 0, -27]
    lhs_ir61 = [4, 0, -27, 0, 54, 0, -27]
    # RHS: (1 - 6u^2 + 9u^4) * (4 - 3u^2)
    a_poly = [1, 0, -6, 0, 9]
    b_poly = [4, 0, -3]
    rhs_ir61 = [0] * 7
    for i, x in enumerate(a_poly):
        for j, y in enumerate(b_poly):
            rhs_ir61[i + j] += x * y
    check(lhs_ir61 == rhs_ir61, "exact algebraic identity for IR61 s7 max 2/(3*sqrt(3))")
    # Verify on rational grid u in [0, 1]
    for k in range(0, 61):
        u = Fraction(k, 60)
        val_sq = (u * (1 - u * u)) ** 2
        check(val_sq < Fraction(4, 27), f"strict < 4/27 at rational u={u}")

    # -----------------------------------------------------------------------
    # 4. Mod-5 full state period, Hensel lifting, mod-5 squarefreeness, Gal(g_7)
    # -----------------------------------------------------------------------
    print("[4/7] Mod-5 state-space period, Hensel lifts, mod-5 squarefreeness, Gal(g_7)...")
    expected_periods = {0: 20, 1: 30, 2: 5, 3: 10, 4: 15}
    for x in range(5):
        s0 = (2 % 5, x % 5, 0, 1)
        s = s0
        seen = {s0: 1}
        found_period = None
        for step in range(2, 200):
            u, v, d, e = s
            s = (v, (x * v - u) % 5, e, (v + x * e - d) % 5)
            if s in seen:
                check(seen[s] == 1, f"preperiod == 0 at x={x}")
                found_period = step - seen[s]
                break
            seen[s] = step
        check(found_period == expected_periods[x], f"minimal period at x={x}")
        # Verify S_1(x) == S_61(x) == S_121(x) (inductive proof for all n >= 1)
        s = s0
        for step in range(1, 121):
            u, v, d, e = s
            s = (v, (x * v - u) % 5, e, (v + x * e - d) % 5)
            if step == 60:
                check(s == s0, f"S_61 == S_1 at x={x}")
            if step == 120:
                check(s == s0, f"S_121 == S_1 at x={x}")

    # Verify projected table matches Escape.md:21 and check.py:36-37
    target_table = [(0, 1), (0, 4), (2, 0), (4, 1), (1, 4)]
    check(mod5_table_from_recurrence(7) == target_table, "mod-5 table at p=7")
    for i in range(1, 121):
        check(mod5_table_from_recurrence(i) == mod5_table_from_recurrence(i + 120),
              f"table({i}) == table({i+120})")

    for p in poly_sample_primes:
        q = 10 * p + 12
        g = build_g(p, q)
        dg = poly_deriv(g)
        direct_tbl = [(poly_eval_mod(g, x, 5), poly_eval_mod(dg, x, 5)) for x in range(5)]
        check(direct_tbl == target_table, f"direct poly mod-5 table at p={p}")
        check(pred_exactly_two_simple_mod5_roots(p, q), f"2 simple mod-5 roots at p={p}")
        # Direct mod-5 squarefreeness
        check(len(poly_gcd_mod(g, dg, 5)) == 1, f"g mod 5 squarefree at p={p}")

    # Exact 5-adic Hensel lifting to 5^6 for p=7 and p=127
    for p in [7, 127]:
        q = 10 * p + 12
        g = build_g(p, q)
        dg = poly_deriv(g)
        lifted = []
        for r0 in (0, 1):
            r = r0
            mod = 5
            for _ in range(5):
                next_mod = mod * 5
                fv = poly_eval_mod(g, r, next_mod)
                dfv = poly_eval_mod(dg, r, 5)
                check(dfv != 0, "nonzero derivative mod 5")
                check(fv % mod == 0, "current Hensel lift exact")
                t = (-(fv // mod) * pow(dfv, -1, 5)) % 5
                r = (r + t * mod) % next_mod
                mod = next_mod
            check(mod == 5 ** 6, "lifted to 5^6")
            check(poly_eval_mod(g, r, 5 ** 6) == 0, f"Hensel root mod 5^6 for p={p}, r0={r0}")
            check(r % 5 == r0, f"Hensel root reduces to {r0}")
            lifted.append(r)
        check(lifted[0] != lifted[1], f"distinct Hensel roots for p={p}")

    # Bonus unconditional proof that g mod 5 is squarefree for ALL p == 7 mod 120:
    # H(z) = 2 z^{2p} + 2 z^{2p-1} - z^p + 2 z + 2 == 0 in F_5, p == 2 mod 5
    # z*H'(z) = 3 z^{2p} + z^{2p-1} + 3 z^p + 2 z == 0 in F_5
    # Setting u = z^p and clearing 1/z:
    #   A(u) = (2z+2) u^2 + (4z) u + (2z^2+2z) = 0
    #   B(u) = (3z+1) u^2 + (3z) u + (2z^2)    = 0
    a2, a1, a0 = [2, 2], [0, 4], [0, 2, 2]
    b2, b1, b0 = [1, 3], [0, 3], [0, 0, 2]
    t1 = poly_add_mod(poly_mul_mod(a2, b0, 5), poly_mul_mod(a0, b2, 5), -1, 5)
    t2 = poly_add_mod(poly_mul_mod(a2, b1, 5), poly_mul_mod(a1, b2, 5), -1, 5)
    t3 = poly_add_mod(poly_mul_mod(a1, b0, 5), poly_mul_mod(a0, b1, 5), -1, 5)
    res_z = poly_add_mod(poly_mul_mod(t1, t1, 5), poly_mul_mod(t2, t3, 5), -1, 5)
    check(res_z == [0, 0, 4, 3, 4, 3, 4], "exact resultant Res_u(A, B) in F_5[z]")
    m_z = [1, 2, 1, 2, 1]  # z^4 + 2z^3 + z^2 + 2z + 1
    check(poly_mul_mod([0, 0, 4], m_z, 5) == res_z, "Res_u(A, B) == 4*z^2*m(z)")
    # Verify m(z) is irreducible over F_5 via DDF
    check(ddf_factor_degrees(m_z, 5) == (4,), "m(z) irreducible of degree 4 over F_5")
    # In F_5[z]/(m(z)), verify ord(z) == 13 and unique common root u has u^13 == 4 != 1
    def f625_mul(x, y):
        _, r = poly_divmod_mod(poly_mul_mod(x, y, 5), m_z, 5)
        return r

    def f625_pow(x, e):
        res = [1]
        b = poly_divmod_mod(x, m_z, 5)[1]
        while e > 0:
            if e & 1:
                res = f625_mul(res, b)
            b = f625_mul(b, b)
            e >>= 1
        return res

    check(f625_pow([0, 1], 13) == [1] and f625_pow([0, 1], 1) != [1], "ord(z) == 13 in F_625^*")
    coef_u = poly_divmod_mod(
        poly_add_mod(poly_mul_mod(b2, a1, 5), poly_mul_mod(a2, b1, 5), -1, 5), m_z, 5
    )[1]
    const_u = poly_divmod_mod(
        poly_add_mod(poly_mul_mod(b2, a0, 5), poly_mul_mod(a2, b0, 5), -1, 5), m_z, 5
    )[1]
    check(coef_u != [], "linear elimination coeff nonzero in F_5[z]/(m)")
    neg_const_u = [(-c) % 5 for c in const_u]
    u_root = f625_mul(neg_const_u, f625_pow(coef_u, 623))
    u_sq = f625_mul(u_root, u_root)
    val_A = poly_add_mod(
        poly_add_mod(f625_mul(a2, u_sq), f625_mul(a1, u_root), 1, 5),
        poly_divmod_mod(a0, m_z, 5)[1], 1, 5
    )
    val_B = poly_add_mod(
        poly_add_mod(f625_mul(b2, u_sq), f625_mul(b1, u_root), 1, 5),
        poly_divmod_mod(b0, m_z, 5)[1], 1, 5
    )
    check(val_A == [] and val_B == [], "u_root satisfies A(u) == B(u) == 0")
    check(f625_pow(u_root, 13) == [4], "u_root^13 == -1 != 1 in F_625^*")
    check(f625_pow(u_root, 26) == [1], "ord(u_root) == 26")

    # Splitting group certificate for p = 7: Gal(g_7 / Q) = S_7
    g7 = build_g(7, 82)
    check(ddf_factor_degrees(g7, 5) == (1, 1, 5), "p=7 mod 5 cycle type (1,1,5)")
    check(ddf_factor_degrees(g7, 23) == (7,), "p=7 mod 23 cycle type (7,)")
    check(ddf_factor_degrees(g7, 31) == (1, 6), "p=7 mod 31 cycle type (1,6)")
    check(ddf_factor_degrees(g7, 499) == (1, 1, 1, 1, 1, 2), "p=7 mod 499 transposition")
    # Also check mod-5 factorization degrees for p=127 and p=367 sum to p with two 1s
    for p, expected_degs in [(127, (1, 1, 9, 22, 94)), (367, (1, 1, 2, 33, 330))]:
        degs = ddf_factor_degrees(build_g(p, 10 * p + 12), 5)
        check(degs == expected_degs and sum(degs) == p, f"p={p} mod 5 factor degrees")

    # Exhaustive AGL_1(F_p) fixed-point lemma for small primes
    for p_test in (7, 11, 13, 17, 19):
        check(not pred_agl1_has_nonid_with_two_fixed_points(p_test),
              f"no nonid map in AGL_1(F_{p_test}) fixes >= 2 points")

    # -----------------------------------------------------------------------
    # 5. Newton polygons, projective height, basis integrality, discriminants
    # -----------------------------------------------------------------------
    print("[5/7] Newton polygons (including non-squarefree q), heights, discriminants...")
    for p in primes_20000:
        q = 10 * p + 12
        fac = factorize(q)
        # Sparse Newton polygon points for H(T) at each ell | q:
        # nonzero terms of H(T) are at degrees 0, 1, p, 2p-1, 2p with coeffs q, q, -1, q, q
        exp_p_eta = 1
        for ell, a in fac.items():
            # Build sparse point list directly for speed across all p <= 20000
            pts = [(0, a), (1, a), (p, 0), (2 * p - 1, a), (2 * p, a)]
            hull = []
            for pt in pts:
                while len(hull) >= 2:
                    x1, y1 = hull[-2]
                    x2, y2 = hull[-1]
                    x3, y3 = pt
                    if (x2 - x1) * (y3 - y1) - (y2 - y1) * (x3 - x1) <= 0:
                        hull.pop()
                    else:
                        break
                hull.append(pt)
            check(hull == [(0, a), (p, 0), (2 * p, a)], f"Newton hull at p={p}, ell={ell}")
            slope1 = Fraction(0 - a, p - 0)
            slope2 = Fraction(a - 0, 2 * p - p)
            check(slope1 == Fraction(-a, p) and slope2 == Fraction(a, p),
                  f"exact valuations +-a/p at p={p}, ell={ell}")
            # Projective height contribution at ell: -min(-a/p, +a/p) * log(ell) = (a/p)*log(ell)
            exp_p_eta *= ell ** a
        check(exp_p_eta == q, f"exp(p*eta) == q for p={p}")
        # Also verify full polynomial Newton polygon function on p=7, 127, 367
        if p in (7, 127, 367):
            H = build_H(p, q)
            for ell, a in fac.items():
                segs = newton_polygon_segments(H, ell)
                check(segs == [
                    ((0, a), (p, 0), Fraction(-a, p)),
                    ((p, 0), (2 * p, a), Fraction(a, p)),
                ], f"full Newton polygon of H at p={p}, ell={ell}")

    # Exact integer crossover: (p/4)log(3*sqrt(3)/2) > 2*log(10p+12) <=> 27^p > 4^p*(10p+12)^16
    first_tr_cross = None
    for n in range(1, 200):
        if (27 ** n) > (4 ** n) * ((10 * n + 12) ** 16):
            first_tr_cross = n
            break
    check(first_tr_cross == 53, "exact TR-vs-CM crossover at n = 53")
    for p in primes_20000:
        if p >= 127:
            check((27 ** p) > (4 ** p) * ((10 * p + 12) ** 16), f"CM beats TR bound at p={p}")
        else:
            check((27 ** p) < (4 ** p) * ((10 * p + 12) ** 16), f"at p=7 CM constant still above TR")

    # Exact p = 7 integrality of q*theta^j (-7 <= j <= 7) and exact discriminants
    p7, q7 = 7, 82
    d7 = 2 * p7
    H7 = build_H(p7, q7)
    C_T = [[Fraction(0)] * d7 for _ in range(d7)]
    for i in range(1, d7):
        C_T[i][i - 1] = Fraction(1)
    for i in range(d7):
        C_T[i][d7 - 1] = Fraction(-H7[i], H7[d7])

    C_Tinv = [[Fraction(0)] * d7 for _ in range(d7)]
    for i in range(d7 - 1):
        C_Tinv[i][i + 1] = Fraction(1)
    C_Tinv[0][0] = Fraction(-1)
    C_Tinv[p7 - 1][0] = Fraction(1, q7)
    C_Tinv[d7 - 2][0] = Fraction(-1)
    C_Tinv[d7 - 1][0] = Fraction(-1)
    I_prod = mat_mul_Q(C_T, C_Tinv)
    check(all(I_prod[i][j] == (1 if i == j else 0) for i in range(d7) for j in range(d7)),
          "C_T * C_Tinv == I")

    def is_q_theta_pow_integral(j):
        M = mat_pow_Q(C_T, j) if j >= 0 else mat_pow_Q(C_Tinv, -j)
        Mq = [[q7 * M[r][c] for c in range(d7)] for r in range(d7)]
        cp = charpoly_Q(Mq)
        return all(x.denominator == 1 for x in cp)

    for j in range(-p7, p7 + 1):
        check(is_q_theta_pow_integral(j), f"q*theta^{j} is algebraic integer for p=7")

    # Exact trace matrix determinant disc(L_0) = det(Tr(q*theta^j * q*theta^k))_{-7<=j,k<7}
    # Precompute Tr(theta^m) for m in [-14, 12]
    tr_pow = {}
    for m in range(-2 * p7, 2 * p7):
        M = mat_pow_Q(C_T, m) if m >= 0 else mat_pow_Q(C_Tinv, -m)
        tr_pow[m] = sum(M[i][i] for i in range(d7))

    gram = []
    for j in range(-p7, p7):
        row = []
        for k in range(-p7, p7):
            entry = (q7 * q7) * tr_pow[j + k]
            check(entry.denominator == 1, f"Tr(q*theta^{j} * q*theta^{k}) is integer")
            row.append(entry.numerator)
        gram.append(row)
    disc_L0 = det_bareiss_int(gram)
    disc_g7 = discriminant_int(g7)
    disc_H7 = discriminant_int(H7)
    check(disc_L0 == q7 * q7 * disc_H7, "exact identity disc(L_0) == q^2 * disc(H_7)")
    check(disc_H7 < 0, "disc(H_7) < 0 matches r_2 = 7 totally imaginary pairs")
    check(v_p(disc_g7, 2) == p7 - 1 and v_p(disc_g7, 41) == p7 - 1,
          "disc(g_7) ramification exponents p-1 at 2 and 41")
    check(v_p(disc_H7, 2) == 2 * (p7 - 1) and v_p(disc_H7, 41) == 2 * (p7 - 1),
          "disc(H_7) ramification exponents 2(p-1) at 2 and 41")
    hadamard_L0 = (2 * p7) ** (2 * p7) * (q7 ** (4 * p7))
    check(abs(disc_L0) < hadamard_L0, "strict Hadamard bound |disc(L_0)| < (2p)^(2p) q^(4p)")

    # -----------------------------------------------------------------------
    # 6. Direct IR60 integral tower K_0 < K_1 = Q(z) < K_2 = Q(z, beta)
    # -----------------------------------------------------------------------
    print("[6/7] IR60 integral tower signature, house bounds, and CM distinction...")
    # T^p - q has exactly 1 real root -> K_1 has mixed signature (1, (p-1)/2) -> K_2 never CM
    for p in [7, 127, 367]:
        q = 10 * p + 12
        tp_q = [-q] + [0] * (p - 1) + [1]
        check(sturm_root_count_all_real(tp_q) == 1, f"T^{p} - {q} has exactly 1 real root")
        # Monomials z^i beta^j for 0 <= i < p, 0 <= j < 2p: house exponent = (i+j)/p
        exps = [Fraction(i + j, p) for i in range(p) for j in range(2 * p)]
        check(len(exps) == 2 * p * p, f"2p^2 spanning monomials for p={p}")
        check(max(exps) == Fraction(3 * p - 2, p) and max(exps) < 3,
              f"max house exponent (3p-2)/p < 3 for p={p}")
        mean_exp = sum(exps) / len(exps)
        check(mean_exp == Fraction(3, 2) - Fraction(1, p),
              f"exact mean exponent 3/2 - 1/p for p={p}")

    # Exact Barrier.md house threshold q^{1/p} < sqrt(2) <=> q^2 < 2^p
    first_house_ok = None
    for n in range(1, 50):
        if pred_barrier_house_excludes_cm(n, 10 * n + 12):
            first_house_ok = n
            break
    check(first_house_ok == 15, "Barrier house bound holds starting at n = 15")
    # Exact IR60 cost crossover (p/2)log 2 > 2 log(10p+12) <=> 2^p > (10p+12)^4
    first_ir60_cross = None
    for n in range(1, 100):
        if (1 << n) > (10 * n + 12) ** 4:
            first_ir60_cross = n
            break
    check(first_ir60_cross == 34, "IR60 non-CM beats CM lower bound starting at n = 34")
    for p in primes_20000:
        q = 10 * p + 12
        if p >= 127:
            check(pred_barrier_house_excludes_cm(p, q), f"house < sqrt(2) at p={p}")
            check((1 << p) > q ** 4, f"non-CM IR60 beats CM lower bound at p={p}")

    # -----------------------------------------------------------------------
    # 7. Six Deliberate Mutated Failing Negative Controls (NC1 - NC6)
    # -----------------------------------------------------------------------
    print("[7/7] Running 6 deliberate mutated failing negative controls...")

    # NC1: Mutate q = 82 -> q' = 80 (v_2 = 4 != 1) breaks Eisenstein at 2
    g7_mut_q80 = build_g(7, 80)
    neg_control(
        "NC1_broken_eisenstein_at_2",
        pred_eisenstein_reciprocal_at_2(g7_mut_q80),
        "p=7, q'=80 (v_2=4 != 1) rejected by Eisenstein-at-2 check",
    )

    # NC2: Mutate p = 7 -> p' = 13 (13 != 7 mod 120) has only 1 simple root mod 5
    # Also verify check.py:38's table(11) != table(7)
    check(mod5_table_from_recurrence(11) != target_table, "table(11) != table(7) as in check.py:38")
    neg_control(
        "NC2_wrong_congruence_p13_mod5",
        pred_exactly_two_simple_mod5_roots(13),
        "p'=13 has only 1 simple root in F_5 ({1}), failing 2-root lifting check",
    )

    # NC3: Mutate q = 82 -> q' = 1 at p = 7 breaks chord bound AND Sturm real-root count
    g7_mut_q1 = build_g(7, 1)
    sturm_mut_q1 = sturm_root_count_open_interval(g7_mut_q1, -2, 2)
    check(sturm_mut_q1 == 5, "mutated C_7 + C_6 - 1 has only 5 roots in (-2, 2)")
    neg_control(
        "NC3_weak_q1_breaks_real_roots",
        pred_chord_peak_bound(7, 1) or (sturm_mut_q1 == 7),
        f"p=7, q'=1 fails chord bound (4 <= 13) and Sturm count ({sturm_mut_q1} != 7)",
    )

    # NC4: Shift basis exponent window outside [-p, p] (j = 8 and j = -8 at p = 7)
    neg_control(
        "NC4_shifted_basis_nonintegral",
        is_q_theta_pow_integral(8) or is_q_theta_pow_integral(-8),
        "q*theta^8 and q*theta^{-8} fail integrality (denominator 82 in charpoly)",
    )

    # NC5: Mutate q = 82 -> q' = 80 (5 | q') breaks integrality at 5 and Hensel lifting
    neg_control(
        "NC5_5_divides_q_breaks_mod5_lifting",
        pred_exactly_two_simple_mod5_roots(7, q=80),
        "p=7, q'=80 (5 | q') fails integrality-at-5 and degree-preserving mod-5 reduction",
    )

    # NC6: Small-p boundary for Barrier.md house-only CM exclusion (p=7: 82^2=6724 > 128=2^7)
    # and affine 2-fixed-point impossibility in AGL_1(F_7)
    neg_control(
        "NC6_p7_house_boundary_and_agl1_fixed_pts",
        pred_barrier_house_excludes_cm(7, 82) or pred_agl1_has_nonid_with_two_fixed_points(7),
        "house < sqrt(2) fails at p=7 (82^2=6724 > 2^7=128) and AGL_1(F_7) has no nonid map fixing >=2 pts",
    )

    print("=== SUMMARY ===")
    print(f"primes_checked_up_to_20000={len(primes_20000)}")
    print(f"nonsqfree_q_primes={[t[0] for t in nonsqfree_q_primes]}")
    print(f"disc_g7={disc_g7}")
    print(f"disc_H7={disc_H7}")
    print(f"disc_L0={disc_L0}")
    print(f"hadamard_L0={hadamard_L0}")
    print(f"first_house_lt_sqrt2={first_house_ok}")
    print(f"first_ir60_crossover={first_ir60_cross}")
    print(f"first_tr_vs_cm_crossover={first_tr_cross}")
    print(f"checks_passed={CHECKS}")
    print(f"negative_controls_passed={NEGATIVE_CONTROLS}")
    print("verdict=passed")
    return 0


if __name__ == "__main__":
    sys.exit(main())
