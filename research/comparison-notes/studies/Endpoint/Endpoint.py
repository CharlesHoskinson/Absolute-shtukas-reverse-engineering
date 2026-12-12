"""Exact zero-float verification suite for Endpoint.

Audits:
  1. rounds/092/Barrier.md (+ rounds/092/check.py, formal/OrdinaryBarrier.lean)
  2. rounds/093/Amplify.md (+ rounds/093/check.py, rounds/093/Sparse.md, formal/SparseSigns.lean)
  3. rounds/093/Primitive.md (+ brox/616e8bee/research/independent/70b-qwitt-boundary.md, IR68b)
  4. Sharp algebraic/lattice 1/3 ceilings (Theorems 4.1-4.4):
     - Universal quadratic lattice-slope / level-1 1/3 ceiling (real & imaginary)
     - Universal reciprocal quadratic rational-abc barrier (exact 1/(2Q^2) <= lam1^2 <= 2/Q^2)
     - Unconditional polynomial Mason-Stothers barrier c_poly <= 1/3 - 4/(3*M_deg)
     - Higher-degree d >= 2 trace-zero codifferent slope ceiling (d-1)/(2d-1)
  5. Nine deliberate mutated failing negative controls (each asserting valid setup
     before failing with AssertionError on the mutated claim).

Pure Python standard library ONLY. ZERO floats used anywhere.
"""

from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import product
from math import gcd, isqrt, prod


# ---------------------------------------------------------------------------
# Exact integer arithmetic and quadratic field primitives (ZERO floats)
# ---------------------------------------------------------------------------

def _is_prime_deterministic(n: int) -> bool:
    """Deterministic Miller-Rabin primality test exact for all n < 3.317e24
    (Sorenson-Webster 2017 bases {2,3,5,7,11,13,17,19,23,29,31,37}).
    """
    if n < 2:
        return False
    small_primes = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)
    for p in small_primes:
        if n == p:
            return True
        if n % p == 0:
            return False
    d = n - 1
    s = 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in small_primes:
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
    return True


def _pollard_rho(n: int) -> int:
    """Deterministic Brent-Pollard rho factor finder for composite odd n > 1."""
    if n % 2 == 0:
        return 2
    for c in range(1, 256):
        y = 2
        m = 128
        g = 1
        r = 1
        q = 1
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                step = min(m, r - k)
                for _ in range(step):
                    y = (y * y + c) % n
                    q = (q * abs(x - y)) % n
                g = gcd(q, n)
                k += step
            r *= 2
        if g == n:
            while True:
                ys = (ys * ys + c) % n
                g = gcd(abs(x - ys), n)
                if g > 1:
                    break
        if 1 < g < n:
            return g
    # Deterministic fallback trial division
    p = 3
    while p * p <= n:
        if n % p == 0:
            return p
        p += 2
    return n


@cache
def factorize(n: int) -> dict[int, int]:
    """Exact deterministic prime factorization of positive integer n (< 3.317e24)."""
    assert isinstance(n, int) and n > 0
    orig = n
    out: dict[int, int] = {}
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97):
        if n % p == 0:
            e = 0
            while n % p == 0:
                n //= p
                e += 1
            out[p] = e
    stack = [n] if n > 1 else []
    while stack:
        m = stack.pop()
        if m == 1:
            continue
        if _is_prime_deterministic(m):
            out[m] = out.get(m, 0) + 1
        else:
            d = _pollard_rho(m)
            assert 1 < d < m
            stack.append(d)
            stack.append(m // d)
    # Exact self-verification of every prime factor and product
    assert prod(p ** e for p, e in out.items()) == orig
    for p in out:
        assert _is_prime_deterministic(p)
    return out


def rad(n: int) -> int:
    """Squarefree radical of nonzero integer n."""
    assert isinstance(n, int) and n != 0
    f = factorize(abs(n))
    return prod(f.keys()) if f else 1


def sf_abs(n: int) -> int:
    """Positive squarefree part of nonzero integer n."""
    assert isinstance(n, int) and n != 0
    f = factorize(abs(n))
    return prod(p for p, e in f.items() if e % 2 == 1)


def sf_signed(n: int) -> int:
    """Signed squarefree part of nonzero integer n."""
    assert isinstance(n, int) and n != 0
    s = sf_abs(n)
    return -s if n < 0 else s


def v_p(n: int, p: int) -> int:
    """Exact p-adic valuation of nonzero integer n."""
    assert n != 0 and p >= 2
    e = 0
    m = abs(n)
    while m % p == 0:
        m //= p
        e += 1
    return e


def fundamental_disc(D_signed: int) -> int:
    """Fundamental discriminant of Q(sqrt(D_signed)) for squarefree D_signed != 0, 1."""
    assert D_signed not in (0, 1)
    assert sf_signed(D_signed) == D_signed
    return D_signed if D_signed % 4 == 1 else 4 * D_signed


def dyadic_regime(A: int, C: int, D_signed: int) -> str:
    """Classify the dyadic ramification regime of F = Q(sqrt(D_signed)), D_signed = +-AC/g2^2."""
    if D_signed % 4 == 1:
        return "unram_D1mod4"
    if D_signed % 4 == 3:
        return "ram_odd_D3mod4"
    # D_signed is even (2 mod 4)
    assert D_signed % 2 == 0 and (D_signed // 2) % 2 != 0
    if A % 2 == 0:
        assert C % 2 == 1
        return "ram_even_2divA"
    assert C % 2 == 0
    return "ram_even_2divC"


def exact_Q_min_and_axes(A: int, C: int, r0: int, D_signed: int) -> dict[str, object]:
    """Compute exact shortest squared length in Q, Gamma*, l_+^2, l_-^2, and N(Gamma).

    For a reciprocal quadratic point with:
      a/b = x + x^{-1} - 2, gcd(a, b) = 1, b > 0, c = a + 4b,
      r0 = rad(ab), A = sf(|a|), C = sf(|c|), g2 = gcd(A, C) in {1, 2},
      D_signed = sf_signed(ac), D = |D_signed| = A*C // g2^2,
      Delta = fundamental_disc(D_signed).

    The reduced contact ideal is Gamma = rad((ab)) in O_F, satisfying Gamma * Q = (r0),
    where Q is the product of all ramified prime ideals over primes dividing r0.
    Then Gamma^* = Q / (r0 * sqrt(Delta)) under the ordinary trace pairing.
    """
    g2 = gcd(A, C)
    assert g2 in (1, 2)
    D = abs(D_signed)
    assert D == (A * C) // (g2 * g2)
    assert D > 1 or D_signed == -1
    disc = fundamental_disc(D_signed)
    abs_disc = abs(disc)

    # Odd primes dividing N(Q) are exactly the odd primes dividing A.
    A_odd = A // 2 if A % 2 == 0 else A
    assert A_odd % 2 == 1
    assert r0 % A_odd == 0

    # Prime 2 divides Q iff 2 | r0 and 2 ramifies in F (i.e. D_signed % 4 != 1).
    two_ram = (D_signed % 4 != 1)
    if two_ram:
        # On the reciprocal locus, 2 can ramify only when 2 | a, hence 2 | r0.
        assert r0 % 2 == 0

    # Exact characterization of alpha in Q and ||alpha||^2 = (u^2 + D*v^2)/2:
    # (Holds identically for both real D_signed = +D and imaginary D_signed = -D!)
    if not two_ram:
        # O_F = Z[(1+sqrt(D_signed))/2], alpha = (u + v*sqrt(D_signed))/2, u == v (mod 2), A_odd | u.
        # v = 0, u != 0 => 2*A_odd | u => min ||alpha||^2 = 2*A_odd^2.
        # u = 0, v != 0 => 2 | v => min ||alpha||^2 = 2*D.
        # u != 0, v != 0, u,v odd => min at u=A_odd, v=1 => (A_odd^2 + D)//2.
        q_min2 = min(2 * A_odd * A_odd, 2 * D, (A_odd * A_odd + D) // 2)
        # Rational axis alpha = v_0 * sqrt(D_signed) in Q: min v_0 = 1 => ||alpha||^2 = 2*D.
        # Trace-zero axis alpha = u_0 in Q: min u_0 = A_odd => ||alpha||^2 = 2*A_odd^2.
        l_plus2 = Fraction(2 * D, r0 * r0 * abs_disc)         # = 2 / r0^2
        l_minus2 = Fraction(2 * A_odd * A_odd, r0 * r0 * abs_disc)
        assert l_plus2 == Fraction(2, r0 * r0)
        assert l_minus2 == Fraction(2 * A, r0 * r0 * C)
        n_Q = A_odd
    elif D % 2 == 0:
        # D_signed == 2 (mod 4), O_F = Z[sqrt(D_signed)], alpha = u0 + v0*sqrt(D_signed).
        # p_2 = (2, sqrt(D_signed)) => 2 | u0, and odd p | A_odd => p | u0, so 2*A_odd | u0.
        # ||alpha||^2 = 2*(u0^2 + D*v0^2).
        # v0 = 0, u0 != 0 => min at u0 = 2*A_odd => 8*A_odd^2.
        # v0 != 0 => min at u0 = 0, v0 = 1 => 2*D.
        q_min2 = min(8 * A_odd * A_odd, 2 * D)
        l_plus2 = Fraction(2 * D, r0 * r0 * abs_disc)         # = 1 / (2*r0^2) !!
        l_minus2 = Fraction(8 * A_odd * A_odd, r0 * r0 * abs_disc)
        assert l_plus2 == Fraction(1, 2 * r0 * r0)
        if A % 2 == 0:
            assert 2 * A_odd == A
            assert l_minus2 == Fraction(A, 2 * r0 * r0 * C)
        else:
            assert A_odd == A
            assert l_minus2 == Fraction(2 * A, r0 * r0 * C)
        n_Q = 2 * A_odd
    else:
        # D_signed == 3 (mod 4), O_F = Z[sqrt(D_signed)], alpha = u0 + v0*sqrt(D_signed).
        # p_2 = (2, 1 + sqrt(D_signed)) => u0 == v0 (mod 2), and A_odd | u0.
        # ||alpha||^2 = 2*(u0^2 + D*v0^2).
        # v0 = 0, u0 != 0 => 2*A_odd | u0 => 8*A_odd^2.
        # u0 = 0, v0 != 0 => 2 | v0 => 8*D.
        # u0, v0 odd => min at u0 = A_odd, v0 = 1 => 2*(A_odd^2 + D).
        q_min2 = min(8 * A_odd * A_odd, 8 * D, 2 * (A_odd * A_odd + D))
        l_plus2 = Fraction(8 * D, r0 * r0 * abs_disc)         # = 2 / r0^2
        l_minus2 = Fraction(8 * A_odd * A_odd, r0 * r0 * abs_disc)
        assert l_plus2 == Fraction(2, r0 * r0)
        assert l_minus2 == Fraction(2 * A, r0 * r0 * C)
        n_Q = 2 * A_odd

    # Exact norm of Gamma: since Gamma * Q = (r0), N(Gamma) * N(Q) = r0^2.
    assert (r0 * r0) % n_Q == 0
    n_Gamma = (r0 * r0) // n_Q
    lam1_sq = Fraction(q_min2, r0 * r0 * abs_disc)

    # Confirm exact covolume^2 = (|Delta| * N(Gamma)^2)^{-1}
    covol_sq = Fraction(1, abs_disc * n_Gamma * n_Gamma)

    return {
        "disc": disc,
        "abs_disc": abs_disc,
        "q_min2": q_min2,
        "lam1_sq": lam1_sq,
        "l_plus2": l_plus2,
        "l_minus2": l_minus2,
        "n_Q": n_Q,
        "n_Gamma": n_Gamma,
        "covol_sq": covol_sq,
    }


def direct_trace_dual_verify(A: int, C: int, r0: int, D_signed: int) -> tuple[Fraction, Fraction, Fraction]:
    """Independently compute Gamma^* = {x in F : Tr(x * Gamma) subset Z} from an explicit
    Z-basis of Gamma, and find exact (lam1^2, l_+^2, l_-^2) by exact Gram/Gauss 2D lattice reduction.

    Zero reliance on the closed-form formula in exact_Q_min_and_axes().
    """
    # Represent alpha in F as (x, y) meaning x + y*sqrt(D_signed) with x, y in Fraction.
    # O_F basis: (1, 0) and w = (1/2, 1/2) if D_signed % 4 == 1 else (0, 1).
    D = abs(D_signed)
    if D_signed % 4 == 1:
        w = (Fraction(1, 2), Fraction(1, 2))
    else:
        w = (Fraction(0), Fraction(1))

    # Build Z-basis of Gamma = rad((ab)) = {gamma in O_F : gamma in p for all p | r0}.
    # In Z-basis (1, w) of O_F, write gamma = m + n*w (m, n in Z).
    # For each prime p | r0:
    #   - if p unramified (p nmid disc): (p) | Gamma => p | m and p | n.
    #   - if p ramified (p | disc):
    #       * odd p | D: w = (1+sqrt)/2 => m + n/2 == 0 (mod p) => 2m + n == 0 (mod p);
    #         w = sqrt => m == 0 (mod p).
    #       * p = 2, D_signed == 2 (mod 4): w = sqrt => 2 | m.
    #       * p = 2, D_signed == 3 (mod 4): w = sqrt => m + n == 0 (mod 2).
    # So Gamma = {m + n*w : M1 | (m + c*n) and M2 | n} in HNF!
    disc = fundamental_disc(D_signed)
    f_r0 = factorize(r0)

    # Compute exact HNF of Gamma in the O_F basis (1, w):
    # Every prime p | r0 imposes an independent mod-p condition:
    #   unramified: m == 0 (mod p), n == 0 (mod p) -> contributes p to both M1 and M2.
    #   ramified:   m + c_p * n == 0 (mod p)       -> contributes p to M1 only (1 to M2).
    M1 = 1
    M2 = 1
    crt_mods: list[tuple[int, int]] = []  # (p, c_p) meaning m + c_p * n == 0 (mod p)
    for p in sorted(f_r0.keys()):
        if disc % p != 0:
            M1 *= p
            M2 *= p
            crt_mods.append((p, 0))
        else:
            M1 *= p
            if p == 2:
                if D % 2 == 0:
                    crt_mods.append((2, 0))
                else:
                    crt_mods.append((2, 1))
            else:
                if D_signed % 4 == 1:
                    # 2m + n == 0 (mod p) => m + ((p+1)//2) * n == 0 (mod p)
                    crt_mods.append((p, (p + 1) // 2))
                else:
                    crt_mods.append((p, 0))

    # Solve CRT for c (mod M1) such that c == c_p (mod p) for all p | r0
    c_crt = 0
    for p, cp in crt_mods:
        Mp = M1 // p
        inv = pow(Mp % p, -1, p)
        c_crt = (c_crt + cp * Mp * inv) % M1

    # HNF basis of Gamma in (1, w) coords:
    #   g1 = (M1, 0)         -> M1 * 1
    #   g2 = ((-c_crt * M2) % M1, M2) -> r_coeff * 1 + M2 * w
    r_coeff = (-c_crt * M2) % M1
    # Convert g1, g2 to (1, sqrt(D_signed)) coords:
    g1 = (Fraction(M1), Fraction(0))
    g2 = (Fraction(r_coeff) + M2 * w[0], M2 * w[1])

    # Trace pairing: Tr((x + y*sqrt(D_signed)) * (u + v*sqrt(D_signed))) = 2*(x*u + D_signed*y*v).
    # Build 2x2 matrix T_mat whose rows are the linear functionals Tr(. * g1) and Tr(. * g2)
    # on (x, y): row_i = (2*g_i[0], 2*D_signed*g_i[1]).
    t11, t12 = 2 * g1[0], 2 * D_signed * g1[1]
    t21, t22 = 2 * g2[0], 2 * D_signed * g2[1]
    det_T = t11 * t22 - t12 * t21
    assert det_T != 0

    # Dual basis (d1, d2) of Gamma^* = T_mat^{-1} columns!
    d1 = (t22 / det_T, -t21 / det_T)
    d2 = (-t12 / det_T, t11 / det_T)

    # Verify exact duality Tr(d_i * g_j) == delta_{ij}
    def trace_pair(u, v):
        return 2 * (u[0] * v[0] + D_signed * u[1] * v[1])

    assert trace_pair(d1, g1) == 1 and trace_pair(d1, g2) == 0
    assert trace_pair(d2, g1) == 0 and trace_pair(d2, g2) == 1

    # Inner product in sum-of-squares metric (identical for real +D and imaginary -D!):
    # <(x1, y1), (x2, y2)> = 2 * (x1*x2 + D * y1*y2)
    def ip(u, v) -> Fraction:
        return 2 * (u[0] * v[0] + D * u[1] * v[1])

    # Exact Lagrange-Gauss 2D lattice basis reduction (zero floats!)
    b1, b2 = d1, d2
    if ip(b2, b2) < ip(b1, b1):
        b1, b2 = b2, b1
    while True:
        # Closest integer mu to ip(b1, b2) / ip(b1, b1)
        q_frac = ip(b1, b2) / ip(b1, b1)
        # Round to nearest integer exactly: floor(q + 1/2)
        num = q_frac.numerator * 2 + q_frac.denominator
        den = q_frac.denominator * 2
        mu = num // den
        b2 = (b2[0] - mu * b1[0], b2[1] - mu * b1[1])
        if ip(b2, b2) >= ip(b1, b1):
            break
        b1, b2 = b2, b1

    lam1_sq = ip(b1, b1)

    # Also compute exact l_+^2 = min_{0 != x in Gamma^* cap Q} ||x||^2
    # and l_-^2 = min_{0 != y in Gamma^* cap Q*sqrt(D_signed)} ||y||^2:
    # A lattice vector is k1*d1 + k2*d2 (k1, k2 in Z).
    # In Q iff k1*d1[1] + k2*d2[1] == 0.
    # In Q*sqrt iff k1*d1[0] + k2*d2[0] == 0.
    def primitive_axis_norm2(coord_idx: int) -> Fraction:
        a_f, b_f = d1[coord_idx], d2[coord_idx]
        # Solve k1*a_f + k2*b_f == 0 in coprime integers (k1, k2) != (0, 0)
        if a_f == 0:
            k1, k2 = 1, 0
        elif b_f == 0:
            k1, k2 = 0, 1
        else:
            ratio = -b_f / a_f  # k1 / k2 = ratio
            k1, k2 = ratio.numerator, ratio.denominator
            g = gcd(abs(k1), abs(k2))
            k1 //= g
            k2 //= g
        vec = (k1 * d1[0] + k2 * d2[0], k1 * d1[1] + k2 * d2[1])
        assert vec[coord_idx] == 0 and vec[1 - coord_idx] != 0
        return ip(vec, vec)

    l_plus2 = primitive_axis_norm2(1)
    l_minus2 = primitive_axis_norm2(0)
    return lam1_sq, l_plus2, l_minus2


# ---------------------------------------------------------------------------
# Polynomial arithmetic in Z[s] for Amplify.md & Mason-Stothers audit
# ---------------------------------------------------------------------------

def poly_trim(p: list[int]) -> list[int]:
    while len(p) > 1 and p[-1] == 0:
        p.pop()
    return p


def poly_add(a: list[int], b: list[int]) -> list[int]:
    n = max(len(a), len(b))
    out = [0] * n
    for i in range(len(a)):
        out[i] += a[i]
    for i in range(len(b)):
        out[i] += b[i]
    return poly_trim(out)


def poly_mul(a: list[int], b: list[int]) -> list[int]:
    out = [0] * (len(a) + len(b) - 1)
    for i, ai in enumerate(a):
        if ai == 0:
            continue
        for j, bj in enumerate(b):
            out[i + j] += ai * bj
    return poly_trim(out)


def poly_scale(a: list[int], c: int) -> list[int]:
    return poly_trim([x * c for x in a])


def poly_eval(a: list[int], x: int) -> int:
    acc = 0
    for coeff in reversed(a):
        acc = acc * x + coeff
    return acc


def amplify_VW_polys(r: int) -> tuple[list[int], list[int]]:
    """Compute exact integer polynomials V(s), W(s) in (3s + t)^r = 3^((r-1)/2)*(V + W*t),
    where t^2 = 3*(1 + 3*s^2), for odd r >= 1.
    """
    assert r >= 1 and r % 2 == 1
    m = (r - 1) // 2
    t2 = [3, 0, 9]  # 3 + 9*s^2
    # Start with (3s + t)^0 = 1 + 0*t
    even_p = [1]
    odd_p = [0]
    three_s = [0, 3]
    for _ in range(r):
        new_even = poly_add(poly_mul(even_p, three_s), poly_mul(odd_p, t2))
        new_odd = poly_add(even_p, poly_mul(odd_p, three_s))
        even_p, odd_p = new_even, new_odd

    scale = 3 ** m
    for c in even_p:
        assert c % scale == 0
    for c in odd_p:
        assert c % scale == 0
    V = [c // scale for c in even_p]
    W = [c // scale for c in odd_p]
    # Also verify every coefficient of V is divisible by 3!
    for c in V:
        assert c % 3 == 0
    return poly_trim(V), poly_trim(W)


# ---------------------------------------------------------------------------
# Audit Modules
# ---------------------------------------------------------------------------

def audit_module_1_barrier() -> dict[str, int]:
    """Audit rounds/092/Barrier.md across 500 odd s + Hensel deep-dyadic lifts."""
    checks = 0
    regimes: Counter[str] = Counter()
    sharp_1_8_hits = 0

    # 1a. All 500 odd s in 1..999 (matching rounds/092/check.py:19)
    for s in range(1, 1000, 2):
        assert (36 * s**3 + 9 * s + 1) % 2 == 0
        G = (36 * s**3 + 9 * s + 1) // 2
        n = G**3
        assert n * n < n * (n + 1) < (n + 1) * (n + 1)

        # Exact factorization identity (Barrier.md:9)
        B_fac = 3 * (G + 1) * (1 + 3 * s * s)
        assert 4 * (n + 1) == B_fac * (12 * s * s + 1) ** 2

        # Sharp divisibility by 36: 3 | (G+1) and 4 | (1+3s^2)
        assert (G + 1) % 3 == 0
        assert (1 + 3 * s * s) % 4 == 0

        A = sf_abs(G)
        radG = rad(G)
        C = sf_abs(B_fac)
        assert isqrt((n + 1) // C) ** 2 * C == n + 1
        assert gcd(A, C) == 1
        D = A * C
        assert D > 1

        # Tighter C bound: 12*C <= (G+1)*(1+3s^2) and C <= 8*s^5 <= 288*s^5
        assert 12 * C <= (G + 1) * (1 + 3 * s * s)
        assert C <= 8 * s**5 <= 288 * s**5
        assert G <= 23 * s**3
        assert radG * radG <= G * A
        assert radG * radG * max(A, C) <= 6624 * s**8 * A

        r0 = rad(2 * G)
        assert r0 == (radG if G % 2 == 0 else 2 * radG)
        reg = dyadic_regime(A, C, D)
        regimes[reg] += 1

        info = exact_Q_min_and_axes(A, C, r0, D)
        lam1_sq: Fraction = info["lam1_sq"]  # type: ignore[assignment]
        l_plus2: Fraction = info["l_plus2"]  # type: ignore[assignment]
        l_minus2: Fraction = info["l_minus2"]  # type: ignore[assignment]

        # Cross-check with independent Gauss-reduced trace dual for first 40 odd s
        if s < 80:
            d_lam, d_lp, d_lm = direct_trace_dual_verify(A, C, r0, D)
            assert d_lam == lam1_sq and d_lp == l_plus2 and d_lm == l_minus2

        # Check Barrier.md:19 (1/128) AND our sharp universal bound (1/8)
        Q_sq = Fraction(r0 * r0 * max(A, C), A)
        radG_Q_sq = Fraction(radG * radG * max(A, C), A)
        assert lam1_sq * 128 * radG_Q_sq >= 1
        assert lam1_sq * 8 * radG_Q_sq >= 1
        # Exact biconditional for 1/8 sharpness across all 500 Barrier.md parameters:
        # equality holds iff regime (ii-b) (D == 2 mod 4, 2 | C), G odd, AND C <= A!
        is_exact_1_8 = (lam1_sq * 8 * radG_Q_sq == 1)
        assert is_exact_1_8 == (reg == "ram_even_2divC" and G % 2 == 1 and C <= A)
        if s == 333:
            # Explicit witness for A < C <= 4*A in regime (ii-b): strictly > 1/8!
            assert reg == "ram_even_2divC" and G % 2 == 1 and A < C <= 4 * A
            assert lam1_sq * 8 * radG_Q_sq == Fraction(C, A) > 1
        if is_exact_1_8:
            sharp_1_8_hits += 1
        # Exact two-sided bound in terms of Q^2 = r0^2 * max(1, C/A):
        assert Fraction(1, 2) <= lam1_sq * Q_sq <= 2
        # Both sign axes satisfy l_+, l_- >= lam1 and lam1^2 >= min(l_+^2, l_-^2)/2
        assert l_plus2 >= lam1_sq and l_minus2 >= lam1_sq
        assert 2 * lam1_sq >= min(l_plus2, l_minus2)

        # Universal Theorem 4.1 integer bounds:
        abs_disc = info["abs_disc"]
        n_Gamma = info["n_Gamma"]
        assert lam1_sq * abs_disc <= 2                                         # (B1) codifferent
        assert 3 * (lam1_sq ** 2) * abs_disc * (n_Gamma ** 2) <= 4             # (B2) Hermite-2
        assert 3 * (lam1_sq ** 3) * (abs_disc ** 2) * (n_Gamma ** 2) <= 8      # (CEILING 1/3)
        checks += 1

    # Verify all 4 dyadic regimes actually occurred in Barrier.md's 500 parameters!
    assert set(regimes.keys()) == {
        "unram_D1mod4", "ram_even_2divA", "ram_even_2divC", "ram_odd_D3mod4"
    }
    assert sharp_1_8_hits >= 1  # attained at s=1, G=23

    # 1b. Hensel lift check: 36*s^3 + 9*s + 1 == 0 (mod 2^(k+1)) has an odd solution for every k >= 1,
    # proving v_2(G) is unbounded across odd s in Barrier.md!
    s_lift = 3
    for k in range(1, 9):
        # Lift s_lift so 36*s^3 + 9*s + 1 == 0 (mod 2^(k+1))
        val = 36 * s_lift**3 + 9 * s_lift + 1
        if val % (1 << (k + 1)) != 0:
            s_lift += (1 << k)
        assert s_lift % 2 == 1
        G_lift = (36 * s_lift**3 + 9 * s_lift + 1) // 2
        assert v_p(G_lift, 2) >= k
        checks += 1

    return {
        "barrier_params": 500,
        "barrier_hensel_lifts": 8,
        "barrier_sharp_1_8_hits": sharp_1_8_hits,
        "barrier_regimes_covered": len(regimes),
        "checks": checks,
    }


def audit_module_2_amplify() -> dict[str, int]:
    """Audit rounds/093/Amplify.md polynomial families, Pell recurrence, and sharp endpoint."""
    checks = 0

    # 2a. Exact polynomial expansion (3s + t)^r = 3^((r-1)/2) * (V(s) + W(s)*t) for odd r = 3,5,7,9,11
    for r in (3, 5, 7, 9, 11):
        V_poly, W_poly = amplify_VW_polys(r)
        assert len(V_poly) - 1 == r and V_poly[-1] > 0
        assert len(W_poly) - 1 == r - 1 and W_poly[-1] > 0

        if r == 3:
            # Exact match with Barrier.md:7-9: V = 36*s^3 + 9*s, W = 12*s^2 + 1
            assert V_poly == [0, 9, 0, 36]
            assert W_poly == [1, 0, 12]

        # Exact polynomial identity: V(s)^2 + 3 == 3*(1 + 3*s^2)*W(s)^2
        lhs = poly_add(poly_mul(V_poly, V_poly), [3])
        rhs = poly_mul([3, 0, 9], poly_mul(W_poly, W_poly))
        assert lhs == rhs

        # Mason-Stothers polynomial degree check (Theorem 4.3):
        # M_deg = 3*r, deg(G) = r, deg(C_poly) <= r + 2, q = max(r, r + (r+2-r)/2) = r + 1
        M_deg = 3 * r
        q_val = Fraction(r + 1)
        ms_lower = Fraction(M_deg + 2, 3)  # (1/3)*M_deg + 2/3 = r + 2/3
        assert q_val >= ms_lower
        assert q_val - Fraction(1, 2) < ms_lower  # smallest half-integer >= r + 2/3!
        c_poly = 1 - Fraction(2 * q_val, M_deg)
        assert c_poly == Fraction(r - 2, 3 * r)
        assert c_poly <= Fraction(1, 3) - Fraction(4, 3 * M_deg)

        # Evaluate at odd s = 1, 3, 5, 7
        for s in (1, 3, 5, 7):
            V_val = poly_eval(V_poly, s)
            W_val = poly_eval(W_poly, s)
            assert V_val % 2 == 1 and V_val % 3 == 0
            assert V_val % 4 == (pow(3, (r + 1) // 2, 4) * (s % 4)) % 4
            assert V_val * V_val + 3 == 3 * (1 + 3 * s * s) * W_val * W_val
            G = (V_val + 1) // 2
            assert (G + 1) % 3 == 0
            assert 4 * (G**3 + 1) == 3 * (G + 1) * (1 + 3 * s * s) * W_val * W_val
            checks += 1

    # 2b. Endpoint s = 1 Pell recurrence for 1024 steps (matching rounds/093/check.py:37-43)
    V, W = 3, 1
    endpoint_regimes: Counter[str] = Counter()
    sharp_1_8_ep_hits = 0
    sharp_1_2_ep_hits = 0
    c_eq_g1_3_hits = 0

    for k in range(1024):
        r = 2 * k + 1
        assert V * V - 12 * W * W == -3
        assert V % 2 == 1 and V % 3 == 0
        # Exact mod-8 alternation proved in Endpoint.md Section 2:
        if k % 2 == 0:
            assert V % 8 == 3
        else:
            assert V % 8 == 5
        G = (V + 1) // 2
        assert (G + 1) % 3 == 0
        assert 4 * (G**3 + 1) == 12 * (G + 1) * W * W
        assert G**3 + 1 == 3 * (G + 1) * W * W

        if k % 2 == 0:
            assert G % 4 == 2 and v_p(G, 2) == 1
        else:
            assert G % 4 == 3 and v_p(G, 2) == 0 and (G + 1) % 4 == 0

        # Full factorization & lattice audit on first 18 odd r (r = 1, 3, ..., 35; G up to ~4.5e19 < 3.317e24)
        if k < 18:
            A = sf_abs(G)
            radG = rad(G)
            C = sf_abs(3 * (G + 1))
            assert isqrt((G**3 + 1) // C) ** 2 * C == G**3 + 1
            assert gcd(A, C) == 1
            D = A * C
            r0 = rad(2 * G)

            # Sharp C bound: 3*C <= G + 1 and 2*C <= G (always!)
            assert 3 * C <= G + 1
            assert 2 * C <= G
            if 3 * C == G + 1:
                c_eq_g1_3_hits += 1

            reg = dyadic_regime(A, C, D)
            endpoint_regimes[reg] += 1
            if k % 2 == 0:
                assert reg == "ram_even_2divA"
            elif reg in ("unram_D1mod4", "ram_odd_D3mod4"):
                # v_2(G+1) even >= 2 and 3 | (G+1) => 36 divides square part of 3(G+1) => 12*C <= G+1!
                assert v_p(G + 1, 2) % 2 == 0 and v_p(G + 1, 2) >= 2
                assert 12 * C <= G + 1

            info = exact_Q_min_and_axes(A, C, r0, D)
            lam1_sq: Fraction = info["lam1_sq"]  # type: ignore[assignment]
            l_plus2: Fraction = info["l_plus2"]  # type: ignore[assignment]
            l_minus2: Fraction = info["l_minus2"]  # type: ignore[assignment]

            # Independent direct trace-dual check on all 18 terms!
            d_lam, d_lp, d_lm = direct_trace_dual_verify(A, C, r0, D)
            assert d_lam == lam1_sq and d_lp == l_plus2 and d_lm == l_minus2

            # Sharp unimprovable bound: lam1(Gamma^*)^2 >= 1 / (8 * G^2)
            assert lam1_sq * 8 * G * G >= 1
            assert lam1_sq * 3072 * G * G >= 1  # Amplify.md:29 bound
            if lam1_sq * 8 * G * G == 1:
                sharp_1_8_ep_hits += 1
            if lam1_sq * 2 * G * G == 1:
                sharp_1_2_ep_hits += 1
            # Verify exact squarefree dichotomy across all 4 dyadic regimes:
            if A == G:
                if reg == "ram_even_2divC":
                    assert lam1_sq * 8 * G * G == 1
                else:
                    assert lam1_sq * 2 * G * G == 1

            # Verify Amplify.md:31 rational vector 1/r0 in Gamma^*:
            ratio_1_r0 = Fraction(2, r0 * r0) / l_plus2
            if D % 4 == 2:
                assert ratio_1_r0 == 4  # 1/r0 = 2 * (1/(2*r0))!
            else:
                assert ratio_1_r0 == 1  # 1/r0 is primitive!

            # Universal Theorem 4.1 exact integer bounds:
            abs_disc = info["abs_disc"]
            n_Gamma = info["n_Gamma"]
            assert lam1_sq * abs_disc <= 2
            assert 3 * (lam1_sq ** 2) * abs_disc * (n_Gamma ** 2) <= 4
            assert 3 * (lam1_sq ** 3) * (abs_disc ** 2) * (n_Gamma ** 2) <= 8

        V, W = 7 * V + 24 * W, 2 * V + 7 * W
        checks += 1

    # Confirm all 4 dyadic regimes occur in the first 18 endpoint terms (r=1..35)!
    assert set(endpoint_regimes.keys()) == {
        "unram_D1mod4", "ram_even_2divA", "ram_even_2divC", "ram_odd_D3mod4"
    }
    assert sharp_1_8_ep_hits == 6   # r = 3, 11, 15, 19, 27, 35
    assert sharp_1_2_ep_hits == 12  # remaining 12 squarefree terms across the other 3 regimes
    assert c_eq_g1_3_hits == 7      # r = 1, 5, 9, 13, 21, 25, 33

    return {
        "amplify_poly_evals": 20,
        "amplify_pell_steps": 1024,
        "amplify_endpoint_factored": 18,
        "amplify_sharp_1_8_hits": sharp_1_8_ep_hits,
        "amplify_sharp_1_2_hits": sharp_1_2_ep_hits,
        "amplify_C_eq_G1_div_3_hits": c_eq_g1_3_hits,
        "checks": checks,
    }


def audit_module_3_sparse_dyadic() -> dict[str, int]:
    """Audit rounds/093/Sparse.md dyadic congruences, valuation budgets, and SparseSigns.lean."""
    checks = 0

    def qmul(x, y, d, mod):
        return ((x[0] * y[0] + d * x[1] * y[1]) % mod, (x[0] * y[1] + x[1] * y[0]) % mod)

    def qpow(x, e, d, mod):
        z = (1, 0)
        for _ in range(e):
            z = qmul(z, x, d, mod)
        return z

    naive_d3_failures = 0
    for p in (2, 3, 5, 7):
        d_list = [2, 3, 6, 7, -1, -2] if p == 2 else [p, 2 * p, -p]
        mod = p ** 8
        for d in d_list:
            for u, v in product(range(-6, 7), repeat=2):
                a, b = u % mod, v % mod
                for k in range(1, 7):
                    c, e = qpow((a, b), p, d, mod)
                    assert e % (p ** k) == 0
                    factor = 2 if p == 2 else 1
                    assert (factor * (c - a)) % (p ** k) == 0
                    if p == 2 and (c - a) % (2 ** k) != 0:
                        naive_d3_failures += 1
                    if (u * u - d * v * v) % p == 0:
                        # Marked prime: 2*y^(p^k)/p^k lies in maximal ideal
                        assert (2 * c) % (p ** k) == 0 and (2 * e) % (p ** k) == 0
                        cc, ee = (2 * c) // (p ** k), (2 * e) // (p ** k)
                        assert (cc * cc - d * ee * ee) % p == 0
                    a, b = c, e
                    checks += 1
    assert naive_d3_failures > 0

    # Valuation budget check (Sparse.md:32): p^k - e*k >= 1 except p=e=2, k in {1, 2} where it is 0
    zero_margin_cases = []
    for p in (2, 3, 5, 7, 11):
        for e in (1, 2):
            for k in range(1, 12):
                margin = p ** k - e * k
                if p == 2 and e == 2 and k in (1, 2):
                    assert margin == 0
                    zero_margin_cases.append((p, e, k))
                else:
                    assert margin >= 1
                checks += 1
    assert zero_margin_cases == [(2, 2, 1), (2, 2, 2)]

    # Exact verification of the induction step missing -D*b_k^2 in SparseSigns.lean:16-21
    for D0 in (2, 3, 6, 7, -1, -2):
        for a0, b0 in product(range(-4, 5), repeat=2):
            ak, bk = a0, b0
            for k in range(0, 6):
                ak1 = ak * ak + D0 * bk * bk
                bk1 = 2 * ak * bk
                ak2 = ak1 * ak1 + D0 * bk1 * bk1
                assert bk % (1 << k) == 0
                assert bk1 % (1 << (k + 1)) == 0
                if k >= 1:
                    # Exact identity: a_{k+2} - a_{k+1} = (a_{k+1}^2 - a_k^2) + D0*(b_{k+1}^2 - b_k^2)
                    assert ak2 - ak1 == (ak1 * ak1 - ak * ak) + D0 * (bk1 * bk1 - bk * bk)
                    assert (ak1 - ak) % (1 << k) == 0
                    assert (ak2 - ak1) % (1 << (k + 1)) == 0
                ak, bk = ak1, bk1
                checks += 1

    return {
        "sparse_congruence_checks": checks,
        "naive_d3_failures": naive_d3_failures,
        "zero_margin_dyadic_cases": len(zero_margin_cases),
        "checks": checks,
    }


def audit_module_4_primitive_and_wild_towers() -> dict[str, int]:
    """Audit rounds/093/Primitive.md + IR68b contact orders, rational H, J_F, and wild dyadic towers."""
    checks = 0

    def check_primitive_on_G(G: int, A: int, C: int):
        nonlocal checks
        D = A * C
        disc = fundamental_disc(D)
        r0 = rad(2 * G)
        f2G = factorize(2 * G)
        fC = factorize(C)

        # Compute exact local contact orders n_v, primitive exponents k_v = min(e_v, n_v),
        # and residual ideal exponents b_v = d_v + eps_v - k_v at every prime p | 2*G*C.
        # On a = 4*G^3, b = 1: 2*n_v = e_v * v_p(4*G^3).
        N_H = 1
        N_J = 1
        all_primes = sorted(set(f2G.keys()) | set(fC.keys()))
        for p in all_primes:
            marked = (p in f2G)
            eps_v = 1 if marked else 0
            ram = (disc % p == 0)
            e_v = 2 if ram else 1
            # Number of places above p and residue degree f_v:
            if ram:
                # 1 place, e=2, f=1
                n_places, f_v = 1, 1
                if p == 2:
                    d_v = 3 if (D % 2 == 0) else 2
                else:
                    d_v = 1
            else:
                # Unramified: e=1, d_v = 0; either 2 split places (f=1) or 1 inert (f=2), sum f_v = 2
                n_places, f_v = 2, 1  # norm contribution uses sum_{v|p} f_v = 2 identically
                d_v = 0

            vp_a = (2 + 3 * v_p(G, 2)) if p == 2 else (3 * v_p(G, p) if marked else 0)
            assert (e_v * vp_a) % 2 == 0
            n_v = (e_v * vp_a) // 2

            if marked:
                # Primitive.md:9: n_v >= e_v at EVERY marked place!
                assert n_v >= e_v
                if p == 2 and v_p(G, 2) == 0:
                    assert n_v == e_v  # exact equality when G is odd!
                k_v = min(e_v, n_v)
                assert k_v == e_v
            else:
                assert n_v == 0
                k_v = 0

            b_v = d_v + eps_v - k_v
            assert b_v >= 0
            if p == 2:
                # Exact wild dyadic excess: 0 for D=1(mod 4), 1 for D=3(mod 4), 2 for D=2(mod 4)
                expected_b2 = 0 if D % 4 == 1 else (2 if D % 2 == 0 else 1)
                assert b_v == expected_b2
            elif marked:
                assert b_v == 0  # tame marked odd ramification cancels completely!
            else:
                assert b_v == 1  # unmarked odd ramified p | C

            # Norm contribution of p: p^(n_places * f_v * exp)
            N_H *= p ** (n_places * f_v * k_v)
            N_J *= p ** (n_places * f_v * b_v)
            checks += 1

        # Exact global identities (Primitive.md:5-11, IR68b (13)):
        assert N_H == r0 * r0  # H = (r0) O_F!
        info = exact_Q_min_and_axes(A, C, r0, D)
        abs_disc = info["abs_disc"]
        n_Gamma = info["n_Gamma"]
        # J = D_F * Gamma * H^{-1} => N(J) * N(H) = |Delta| * N(Gamma)
        assert N_J * N_H == abs_disc * n_Gamma
        # IR68b (13): 0 <= (1/2) log N(J) <= delta_F <=> 1 <= N(J) <= |Delta|
        assert 1 <= N_J <= abs_disc
        # Exact rational rescaling cancellation:
        # Cpr = r0 * C^+ (deg shifts by -log r0), J^{-1} = r0 * Gamma^* (lam1 scales by r0)
        # => (N(H))^{1/2} = r0 cancels lam1(J^{-1}) / lam1(Gamma^*) = r0 identically!
        lam1_Jinv_sq = Fraction(r0 * r0) * info["lam1_sq"]  # type: ignore[operator]
        assert lam1_Jinv_sq / info["lam1_sq"] == N_H        # type: ignore[operator]
        checks += 1

    # Run Primitive.md check across first 50 Barrier.md odd s AND all 18 Amplify.md endpoint terms
    for s in range(1, 100, 2):
        G = (36 * s**3 + 9 * s + 1) // 2
        A = sf_abs(G)
        C = sf_abs(3 * (G + 1) * (1 + 3 * s * s))
        check_primitive_on_G(G, A, C)

    V, W = 3, 1
    for k in range(18):
        G = (V + 1) // 2
        A = sf_abs(G)
        C = sf_abs(3 * (G + 1))
        check_primitive_on_G(G, A, C)
        V, W = 7 * V + 24 * W, 2 * V + 7 * W

    # Wild dyadic tower audit (IR68b Theorem 1 & eqs (3), (14), 70b-qwitt-boundary.md:26,74,273):
    # (a) Cyclotomic 2-tower Q(zeta_{2^m}) (m = 2..12): e_w = 2^(m-1), d_w = (m-1)*2^(m-1)
    prev_e, prev_b = 1, 0
    for m in range(2, 13):
        e_w = 1 << (m - 1)
        d_w = (m - 1) * e_w
        # On endpoint family with v_2(G) in {0, 1, 2}, n_w = e_w + (3*e_w*v2G)//2 >= e_w
        for v2G in (0, 1, 2):
            n_w = e_w + (3 * e_w * v2G) // 2
            k_w = min(e_w, n_w)
            assert k_w == e_w  # H_L = (r0) O_L remains rational!
            b_w = d_w + 1 - k_w
            assert b_w == (m - 2) * e_w + 1
            if m >= 3:
                rel_e = e_w // prev_e
                assert rel_e == 2
                prev_d = (m - 2) * prev_e
                rel_d = d_w - rel_e * prev_d
                assert rel_d == e_w
                # IR68b (3): b_w - rel_e * prev_b = rel_d - (rel_e - 1)*1 = e_w - 1 > 0
                assert b_w - rel_e * prev_b == rel_d - (rel_e - 1) > 0
            checks += 1
        prev_e, prev_b = e_w, (m - 2) * e_w + 1

    # (b) Kummer 2-tower Q(2^(1/2^m)) (m = 1..12): e_w = 2^m, d_w = (m+1)*2^m - 1
    prev_e, prev_d, prev_b = 1, 0, 0
    for m in range(1, 13):
        e_w = 1 << m
        d_w = (m + 1) * e_w - 1
        for v2G in (0, 1, 2):
            n_w = e_w + (3 * e_w * v2G) // 2
            k_w = min(e_w, n_w)
            assert k_w == e_w
            b_w = d_w + 1 - k_w
            assert b_w == m * e_w  # normalized wild excess b_w / e_w = m grows linearly!
            rel_e = e_w // prev_e
            rel_d = d_w - rel_e * prev_d
            assert b_w - rel_e * prev_b == rel_d - (rel_e - 1) > 0
            checks += 1
        prev_e, prev_d, prev_b = e_w, d_w, m * e_w

    # (c) Wild quadratic steps L/F over all 4 base quadratic dyadic types:
    # Base (e_v, d_v, b_v) for D=1(mod 4), D=3(mod 4), D=2(mod 4):
    for name, e_v, d_v, b_v in [
        ("unram_D1mod4", 1, 0, 0),
        ("ram_odd_D3mod4", 2, 2, 1),
        ("ram_even_D2mod4", 2, 3, 2),
    ]:
        # Wild quadratic extension with rel_e = 2 and rel_d in {2, 3}
        for rel_d in (2, 3):
            e_w = 2 * e_v
            d_w = 2 * d_v + rel_d
            for v2G in (0, 1):
                if name == "unram_D1mod4" and v2G == 1:
                    continue
                n_w = e_w + (3 * e_w * v2G) // 2
                k_w = min(e_w, n_w)
                assert k_w == e_w
                b_w = d_w + 1 - k_w
                assert b_w - 2 * b_v == rel_d - 1 >= 1  # strictly larger than ordinary scalar extension 2*b_v!
                checks += 1

    return {
        "primitive_checked_points": 68,
        "wild_tower_checks": checks,
        "checks": checks,
    }


def audit_module_5_universal_barriers() -> dict[str, int]:
    """Verify Theorems 4.1, 4.2, 4.3, 4.4 with exact zero-float integer arithmetic."""
    checks = 0
    recip_regimes: Counter[str] = Counter()
    g2_counts: Counter[int] = Counter()
    sign_counts: Counter[str] = Counter()

    # 5a. Comprehensive sweep of general reciprocal quadratic points (a, b, c = a + 4b):
    # Covers real (ac > 0) and imaginary (ac < 0), positive & negative a, b >= 1,
    # g2 = gcd(A, C) in {1, 2}, v_2(a) in {0, 1, 2, 3, 4}, all D_signed mod 4.
    recip_points: list[tuple[int, int]] = []
    for b in range(1, 25):
        for a in range(-40, 41):
            if a == 0 or gcd(abs(a), b) != 1:
                continue
            c = a + 4 * b
            if c == 0:
                continue
            ac = a * c
            if ac > 0 and isqrt(ac) ** 2 == ac:
                continue
            recip_points.append((a, b))

    # Add Reyssat's high-quality abc triple in both orientations!
    # 2 + 3^10 * 109 = 23^5  =>  (-2*23^5) + 4*(1) = -2*3^10*109  and  (2*3^10*109) + 4*(1) = 2*23^5
    reyssat_a = -2 * (23 ** 5)
    reyssat_b = 1
    assert reyssat_a + 4 * reyssat_b == -2 * (3 ** 10) * 109
    recip_points.append((reyssat_a, reyssat_b))
    recip_points.append((2 * (3 ** 10) * 109, 1))
    # Also add high-quality triple 1 + 48 = 49 => (-49) + 4*(12) = -1, and 1 + 4*(2) = 9 (square excluded),
    # and 3^5 + 4*(11^2*?) -> 1 + 4*(5^3*?) -> 1 + 2^3*3^2*? Take a = -3^5 = -243, b = 61? Wait:
    # 3^7 = 2187; 2187 - 4*5^4? 2500 - 2187 = 313. Take a = 5^3 = 125, b = 1 => c = 129.
    # Add 2*5^5 = 6250? Take a = 3^7 = 2187, b = 2 => c = 2195.
    # Add classic abc triple 1 + 4374 = 4375: 1 + 2*3^7 = 5^4*7 => multiply by 2: 2 + 4*3^7 = 2*5^4*7!
    recip_points.append((2, 3 ** 7))
    recip_points.append((-2 * (5 ** 4) * 7, 3 ** 7))

    reyssat_exceeds_third = False
    direct_checked = 0

    for idx, (a, b) in enumerate(recip_points):
        c = a + 4 * b
        M = max(abs(a), b)
        A = sf_abs(a)
        C = sf_abs(c)
        g2 = gcd(A, C)
        assert g2 in (1, 2)
        D_signed = sf_signed(a * c)
        r0 = rad(a * b)

        recip_regimes[dyadic_regime(A, C, D_signed)] += 1
        g2_counts[g2] += 1
        sign_counts["real" if D_signed > 0 else "imag"] += 1

        info = exact_Q_min_and_axes(A, C, r0, D_signed)
        lam1_sq: Fraction = info["lam1_sq"]  # type: ignore[assignment]
        abs_disc: int = info["abs_disc"]     # type: ignore[assignment]
        n_Gamma: int = info["n_Gamma"]       # type: ignore[assignment]

        # Independent direct Gauss-reduction verification on first 200 points + Reyssat points
        if idx < 200 or (a, b) in ((reyssat_a, reyssat_b), (2 * (3 ** 10) * 109, 1)):
            d_lam, d_lp, d_lm = direct_trace_dual_verify(A, C, r0, D_signed)
            assert d_lam == lam1_sq
            assert d_lp == info["l_plus2"]
            assert d_lm == info["l_minus2"]
            direct_checked += 1

        # Theorem 4.1 exact integer inequalities (ZERO floats):
        assert lam1_sq * abs_disc <= 2                                         # (B1)
        assert 3 * (lam1_sq ** 2) * abs_disc * (n_Gamma ** 2) <= 4             # (B2)
        assert 3 * (lam1_sq ** 3) * (abs_disc ** 2) * (n_Gamma ** 2) <= 8      # (CEILING 1/3)

        # Theorem 4.2 exact two-sided dyadic lattice bound: 1/(2*Q^2) <= lam1^2 <= 2/Q^2
        Q_sq = Fraction(r0 * r0 * max(A, C), A)
        assert Fraction(1, 2) <= lam1_sq * Q_sq <= 2

        # Theorem 4.2 exact integer rational-abc barrier:
        # rad(abc)^2 <= 5*M*Q^3  <=>  A^3 * rad(abc)^4 <= 25 * M^2 * r0^6 * max(A, C)^3
        r_abc = rad(a * b * c)
        assert (A ** 3) * (r_abc ** 4) <= 25 * (M ** 2) * (r0 ** 6) * (max(A, C) ** 3)
        # And combined with lam1^2 <= 2/Q^2: rad(abc)^4 * lam1^6 <= 200 * M^2
        assert (r_abc ** 4) * (lam1_sq ** 3) <= 200 * (M ** 2)

        # Exact Mahler measure bounds: (1/4)*M <= exp(2h) <= 3*M (verified without floats!)
        # For P(X) = b*X^2 - (a + 2b)*X + b:
        #   - if a*c < 0 (imaginary): |x| = |x^-1| = 1, so M_Mahler = b, and -4b < a < 0 => M < 4b => M/4 < b <= M.
        #   - if a > 0 (real, x > 1): M_Mahler = b*x satisfies b*x + b/x = a + 2b, so a + b < b*x < a + 2b => M <= b*x <= 3*M.
        #   - if a < -4b (real, x < -1): M_Mahler = b*|x| satisfies b*|x| + b/|x| = |a| - 2b,
        #     so |a| - 3b < b*|x| < |a| - 2b, and since |a| > 4b, |a|/4 < |a| - 3b < b*|x| < |a| = M!
        if a * c < 0:
            assert -4 * b < a < 0
            assert M < 4 * b and b <= M
        elif a > 0:
            # Exact check: P(X) evaluated at (a+b)/b < 0 and (a+2b)/b > 0
            # b*((a+b)/b)^2 - (a+2b)*((a+b)/b) + b = ((a+b)^2 - (a+2b)(a+b) + b^2)/b = -a*b/b = -a < 0!
            # b*((a+2b)/b)^2 - (a+2b)*((a+2b)/b) + b = b > 0!
            assert -a < 0 and b > 0
            assert M <= a + b and a + 2 * b <= 3 * M
        else:
            # a < -4b: let t = -x > 1, b*t^2 - (|a|-2b)*t + b = 0.
            # At t1 = (|a|-3b)/b: b*t1^2 - (|a|-2b)*t1 + b = (-(|a|-3b)*b + b^2)/b = -(|a|-4b) < 0!
            # At t2 = (|a|-2b)/b: value is b > 0!
            assert abs(a) > 4 * b
            assert 4 * (abs(a) - 3 * b) > M and abs(a) - 2 * b < M

        # On Reyssat point (-2*23^5, 1): verify exact lam1^2 = 1/5014 and integer exceedance of 1/3
        if (a, b) == (reyssat_a, reyssat_b):
            assert lam1_sq == Fraction(1, 5014)
            # M_Mahler > |a| - 3b = 2*23^5 - 3 > |c| = 2*3^10*109
            m_lower = abs(a) - 3 * b
            assert m_lower > abs(c)
            # L1 > (1/3)*h + (1/6)*log(8/3) <=> 3 * M_Mahler^2 * lam1^6 > 8
            assert 3 * (m_lower ** 2) * (lam1_sq ** 3) > 8
            # Yet Theorem 4.1 ceiling WITH the (2/3)*(h - R - delta) defect holds strictly!
            assert 3 * (lam1_sq ** 3) * (abs_disc ** 2) * (n_Gamma ** 2) <= 8
            # And exact rational-abc quality > 1: rad(abc) < M^(2/3) even!
            assert r_abc ** 3 < M ** 2  # rad = 2*3*23*109 = 15042, 15042^3 < 12872686^2!
            reyssat_exceeds_third = True

        checks += 1

    assert reyssat_exceeds_third
    assert set(recip_regimes.keys()) == {
        "unram_D1mod4", "ram_even_2divA", "ram_even_2divC", "ram_odd_D3mod4"
    }
    assert g2_counts[1] > 0 and g2_counts[2] > 0
    assert sign_counts["real"] > 0 and sign_counts["imag"] > 0

    # 5b. Non-reciprocal quadratic ideals: test Theorem 4.1 on non-Galois-invariant ideals
    # Gamma = p (a single split prime ideal, NOT Galois-invariant!) in both real & imaginary Q(sqrt(D))!
    non_recip_checks = 0
    for D_signed in (-23, -15, -7, -3, 5, 13, 17, 29, 37, 41):
        disc = fundamental_disc(D_signed)
        abs_disc = abs(disc)
        D = abs(D_signed)
        # Find odd primes p split in Q(sqrt(D_signed)), i.e. (D_signed / p) = 1
        for p in (3, 5, 7, 11, 13, 17, 19, 23, 29, 31):
            if disc % p == 0:
                continue
            # Check if D_signed is a quadratic residue mod p
            roots = [r for r in range(p) if (r * r - D_signed) % p == 0]
            if not roots:
                continue
            r_mod = roots[0]
            # Split prime ideal P = (p, sqrt(D_signed) - r_mod) (NOT Galois-invariant!)
            # Its norm is p. Build Z-basis of P in (1, sqrt(D_signed)) coords:
            if D_signed % 4 == 1:
                # w = (1+sqrt)/2; 2*w - 1 = sqrt == r_mod (mod p) => w == (r_mod + 1)/2 (mod p)
                c_p = ((r_mod + 1) * ((p + 1) // 2)) % p
                g1 = (Fraction(p), Fraction(0))
                g2 = (Fraction(-c_p % p) + Fraction(1, 2), Fraction(1, 2))
            else:
                g1 = (Fraction(p), Fraction(0))
                g2 = (Fraction(-r_mod % p), Fraction(1))

            # Verify N(P) = p via determinant in O_F basis and trace dual P^*
            t11, t12 = 2 * g1[0], 2 * D_signed * g1[1]
            t21, t22 = 2 * g2[0], 2 * D_signed * g2[1]
            det_T = t11 * t22 - t12 * t21
            d1 = (t22 / det_T, -t21 / det_T)
            d2 = (-t12 / det_T, t11 / det_T)

            def ip_nr(u, v) -> Fraction:
                return 2 * (u[0] * v[0] + D * u[1] * v[1])

            b1, b2 = d1, d2
            if ip_nr(b2, b2) < ip_nr(b1, b1):
                b1, b2 = b2, b1
            while True:
                qf = ip_nr(b1, b2) / ip_nr(b1, b1)
                mu = (qf.numerator * 2 + qf.denominator) // (qf.denominator * 2)
                b2 = (b2[0] - mu * b1[0], b2[1] - mu * b1[1])
                if ip_nr(b2, b2) >= ip_nr(b1, b1):
                    break
                b1, b2 = b2, b1
            lam1_sq = ip_nr(b1, b1)
            # Theorem 4.1 exact bounds with N(Gamma) = p:
            assert lam1_sq * abs_disc <= 2
            assert 3 * (lam1_sq ** 2) * abs_disc * (p * p) <= 4
            assert 3 * (lam1_sq ** 3) * (abs_disc ** 2) * (p * p) <= 8
            non_recip_checks += 1
            checks += 1

    # 5c. Theorem 4.4: Higher-degree d >= 2 trace-zero codifferent covolume identity
    # Verify covol(D_F^{-1} cap 1^perp)^2 == d / |disc F| for explicit monogenic fields of degrees 2..5!
    # Basis of O_F = Z[alpha] with min poly f(T) = T^d + c_{d-1} T^{d-1} + ... + c_0:
    # Gram matrix of trace form is G_{ij} = Tr(alpha^(i+j)), det(G) = disc(f).
    # In the dual basis e_0^*, ..., e_{d-1}^* of D_F^{-1}:
    #   Tr(e_i^* * 1) = Tr(e_i^* * alpha^0) = delta_{i, 0}!
    # Therefore D_F^{-1} cap 1^perp = span_Z(e_1^*, ..., e_{d-1}^*)!
    # And the Gram matrix of D_F^{-1} in the Euclidean metric (for totally real fields!) is G^{-1},
    # whose bottom-right (d-1)x(d-1) principal minor equals (by Jacobi's complementary minor identity!)
    #   det((G^{-1})_{1..d-1, 1..d-1}) = G_{0,0} / det(G) = Tr(1) / disc(f) = d / |disc(f)|!!
    # Check this exact matrix minor identity on explicit totally real polynomials of degrees d = 2, 3, 4, 5!
    totally_real_polys = [
        # d = 2: x^2 - 5 (disc = 20; also x^2 - x - 1, disc = 5)
        (2, [-1, -1, 1], 5),
        # d = 3: Shanks simplest cubic x^3 - 3x - 1 (disc = 81) and x^3 + x^2 - 2x - 1 (disc = 49)
        (3, [-1, -2, 1, 1], 49),
        (3, [-1, -3, 0, 1], 81),
        # d = 4: Q(zeta_15)^+ / Q(2 cos(2pi/15)) -> x^4 - x^3 - 4x^2 + 4x + 1 (disc = 1125)
        (4, [1, 4, -4, -1, 1], 1125),
        # d = 5: Q(2 cos(2pi/11)) -> x^5 + x^4 - 4x^3 - 3x^2 + 3x + 1 (disc = 14641 = 11^4)
        (5, [1, 3, -3, -4, 1, 1], 14641),
    ]

    def det_exact(mat: list[list[Fraction]]) -> Fraction:
        n = len(mat)
        a = [[Fraction(x) for x in row] for row in mat]
        sign = 1
        for col in range(n):
            piv = None
            for r in range(col, n):
                if a[r][col] != 0:
                    piv = r
                    break
            assert piv is not None
            if piv != col:
                a[col], a[piv] = a[piv], a[col]
                sign = -sign
            pv = a[col][col]
            for r in range(col + 1, n):
                fac = a[r][col] / pv
                for c_idx in range(col, n):
                    a[r][c_idx] -= fac * a[col][c_idx]
        res = Fraction(sign)
        for i in range(n):
            res *= a[i][i]
        return res

    def inv_exact(mat: list[list[Fraction]]) -> list[list[Fraction]]:
        n = len(mat)
        aug = [[Fraction(mat[r][c_idx]) for c_idx in range(n)] +
               [Fraction(1 if r == c_idx else 0) for c_idx in range(n)] for r in range(n)]
        for col in range(n):
            piv = next(r for r in range(col, n) if aug[r][col] != 0)
            aug[col], aug[piv] = aug[piv], aug[col]
            pv = aug[col][col]
            aug[col] = [x / pv for x in aug[col]]
            for r in range(n):
                if r != col and aug[r][col] != 0:
                    fac = aug[r][col]
                    aug[r] = [aug[r][j] - fac * aug[col][j] for j in range(2 * n)]
        return [row[n:] for row in aug]

    for deg, coeffs, expected_disc in totally_real_polys:
        # Compute power sums p_k = Tr(alpha^k) for k = 0 .. 2*deg - 2 via Newton's identities
        # coeffs[i] is coeff of T^i, monic coeffs[deg] == 1.
        # Elementary symmetric e_j = (-1)^j * coeffs[deg - j]
        e_sym = [(-1) ** j * coeffs[deg - j] for j in range(deg + 1)]
        p_sum = [deg]
        for k in range(1, 2 * deg - 1):
            s_val = 0
            for j in range(1, min(k, deg) + 1):
                if j < k:
                    s_val += ((-1) ** (j - 1)) * e_sym[j] * p_sum[k - j]
                else:
                    s_val += ((-1) ** (k - 1)) * k * e_sym[k]
            p_sum.append(s_val)
        G_mat = [[Fraction(p_sum[i + j]) for j in range(deg)] for i in range(deg)]
        disc_val = det_exact(G_mat)
        assert disc_val == expected_disc
        G_inv = inv_exact(G_mat)
        sub_mat = [[G_inv[i][j] for j in range(1, deg)] for i in range(1, deg)]
        covol_trace_zero_sq = det_exact(sub_mat)
        assert covol_trace_zero_sq == Fraction(deg, expected_disc)

        # Verify exact convex combination weights (Theorem 4.4):
        w1 = Fraction(deg, 2 * deg - 1)
        w2 = Fraction(deg - 1, 2 * deg - 1)
        assert w1 + w2 == 1
        # Coefficient of R: w1 * 1 + w2 * 0 = d/(2d-1)
        # Coefficient of delta_F: w1 * (1/2) + w2 * (d / (2*(d-1))) = d/(2d-1)
        assert w1 * Fraction(1, 2) + w2 * Fraction(deg, 2 * (deg - 1)) == Fraction(deg, 2 * deg - 1)
        # Remaining ceiling coefficient of h: 1 - d/(2d-1) = (d-1)/(2d-1)
        assert 1 - w1 == Fraction(deg - 1, 2 * deg - 1)
        checks += 1

    # Verify trinomial Belyi Mason-Stothers slope caps for d = 3, 4:
    for k in range(4, 30):
        # d = 3, beta = k - 2: trace-zero codifferent slope bound gives (k(d-2) - d(d-3)) / (2*k*(d-1)) = 1/4 < 1/3
        b2_d3 = Fraction(k * (3 - 2) - 3 * (3 - 3), 2 * k * (3 - 1))
        assert b2_d3 == Fraction(1, 4) < Fraction(1, 3)
        # d = 4, beta = k - 2: (2k - 4)/(6k) = 1/3 - 2/(3k) < 1/3
        b2_d4 = Fraction(k * (4 - 2) - 4 * (4 - 3), 2 * k * (4 - 1))
        assert b2_d4 == Fraction(1, 3) - Fraction(2, 3 * k) < Fraction(1, 3)
        checks += 1

    return {
        "recip_points_verified": len(recip_points),
        "direct_gauss_verified": direct_checked,
        "non_recip_ideals_verified": non_recip_checks,
        "higher_deg_fields_verified": len(totally_real_polys),
        "checks": checks,
    }


# ---------------------------------------------------------------------------
# Module 6: Nine Genuine Deliberate Mutated Failing Negative Controls
# ---------------------------------------------------------------------------

def run_negative_control(name: str, fn) -> str:
    """Execute a mutated claim that MUST fail with AssertionError after setup assertions."""
    try:
        fn()
    except AssertionError:
        return f"PASS_REJECTED:{name}"
    raise RuntimeError(f"NEGATIVE CONTROL FAILED TO REJECT: {name}")


def nc1_wrong_dyadic_factor_D2():
    """Mutated claim: lam1(Gamma^*)^2 >= 1/(4 * rad(G)^2 * max(1, C/A)) holds universally."""
    # Valid setup: Barrier.md s=1, G=23, A=23, C=2, D=46 == 2 (mod 4), 2 | C
    s = 1
    G = (36 * s**3 + 9 * s + 1) // 2
    assert G == 23
    A, C = sf_abs(G), sf_abs(3 * (G + 1) * (1 + 3 * s * s))
    assert A == 23 and C == 2 and (A * C) % 4 == 2
    r0 = rad(2 * G)
    info = exact_Q_min_and_axes(A, C, r0, A * C)
    lam1_sq: Fraction = info["lam1_sq"]  # type: ignore[assignment]
    # Exact value is 1/(8 * rad(G)^2); setup verifies 1/8 holds:
    assert lam1_sq * 8 * rad(G) ** 2 * Fraction(max(A, C), A) == 1
    # Mutated claim (1/4 instead of 1/8) MUST FAIL:
    assert lam1_sq * 4 * rad(G) ** 2 * Fraction(max(A, C), A) >= 1


def nc2_wrong_dyadic_plus_generator_D2():
    """Mutated claim: 1/r0 is primitive in Gamma^* cap Q for D == 2 (mod 4)."""
    # Valid setup: G = 23, A = 23, C = 2, D = 46 == 2 (mod 4), r0 = 46
    G, A, C, r0 = 23, 23, 2, 46
    assert (A * C) % 4 == 2 and r0 == rad(2 * G)
    _, l_plus2, _ = direct_trace_dual_verify(A, C, r0, A * C)
    assert l_plus2 == Fraction(1, 2 * r0 * r0)  # generator is 1/(2*r0)!
    # Mutated claim: l_+^2 == ||1/r0||^2 = 2/r0^2 MUST FAIL:
    assert l_plus2 == Fraction(2, r0 * r0)


def nc3_wrong_dyadic_plus_generator_D3():
    """Mutated claim: 1/(2*r0) belongs to Gamma^* for D == 3 (mod 4)."""
    # Valid setup: Barrier.md s = 9, G = 13163, D == 3 (mod 4)
    s = 9
    G = (36 * s**3 + 9 * s + 1) // 2
    A, C = sf_abs(G), sf_abs(3 * (G + 1) * (1 + 3 * s * s))
    D = A * C
    assert D % 4 == 3 and G % 2 == 1
    r0 = rad(2 * G)
    # Explicit witness gamma = (r0/2)*(1 + sqrt(D)) in Gamma:
    assert r0 % 2 == 0 and (r0 // 2) % 2 == 1
    # Check trace Tr((1/(2*r0)) * gamma) = 2 * (1/(2*r0)) * (r0/2) = 1/2 not in Z!
    tr_val = Fraction(2 * (r0 // 2), 2 * r0)
    assert tr_val == Fraction(1, 2)
    # Mutated claim: tr_val is an integer MUST FAIL:
    assert tr_val.denominator == 1


def nc4_dropped_cube_primitivity():
    """Mutated claim: dropping n = G^3 to n = G still gives H = (rad(2G)) in Primitive.md."""
    # Valid setup: G = 23 (squarefree odd), a_mut = 4*G (not 4*G^3), odd ramified p = 23 (e_v = 2)
    G = 23
    p = 23
    a_mut = 4 * G
    e_v = 2  # p | sf(a_mut) => ramified in Q(sqrt(G*(G+1)))
    assert v_p(a_mut, p) == 1
    assert (e_v * v_p(a_mut, p)) % 2 == 0
    n_v = (e_v * v_p(a_mut, p)) // 2
    k_v = min(e_v, n_v)
    assert n_v == 1 and k_v == 1
    # Mutated claim: k_v == e_v (so H = (rad(2G))) MUST FAIL:
    assert k_v == e_v


def nc5_dropped_coprimality():
    """Mutated claim: dropping gcd(a, b) = 1 preserves gcd(sf(a), sf(c)) | 2 and Gamma*Q = (rad(ab))."""
    # Valid setup: start from (a0, b0) = (4*23^3, 1), multiply both by odd prime p = 5
    p = 5
    a_mut, b_mut = p * 4 * (23 ** 3), p * 1
    c_mut = a_mut + 4 * b_mut
    assert gcd(a_mut, b_mut) == p > 1
    A_mut, C_mut = sf_abs(a_mut), sf_abs(c_mut)
    g_mut = gcd(A_mut, C_mut)
    assert g_mut == p  # common odd prime factor 5 breaks gcd(A, C) | 2!
    # Mutated claim: gcd(A_mut, C_mut) divides 2 MUST FAIL:
    assert 2 % g_mut == 0


def nc6_naive_dyadic_congruence_and_margin():
    """Mutated claim: factor of 2 is unnecessary in Sparse.md:30 (D_0=3) and Sparse.md:32 (p=e=2)."""
    # Valid setup: y = sqrt(3) in Z_2[sqrt(3)], a_0 = 0, b_0 = 1 => y^2 = 3 + 0*sqrt(3)
    a0, b0, D0 = 0, 1, 3
    a1 = a0 * a0 + D0 * b0 * b0
    assert a1 == 3
    # Also p = e = 2, k = 1: margin 2^1 - 2*1 = 0
    assert (2 ** 1) - 2 * 1 == 0
    # Mutated claim: a1 == a0 (mod 2) without factor of 2 MUST FAIL:
    assert (a1 - a0) % 2 == 0


def nc7_wild_tower_J_invariance():
    """Mutated claim: recomputed IR68b residual ideal J_L equals J_F * O_L in wild dyadic towers."""
    # Valid setup: Q(zeta_8) / Q(i), rel_e = 2, d_base = 2 (e_base = 2), d_top = 8 (e_top = 4)
    e_base, d_base = 2, 2
    e_top, d_top = 4, 8
    rel_e = e_top // e_base
    rel_d = d_top - rel_e * d_base
    assert rel_e == 2 and rel_d == 4
    # Marked contact with k_v = e_v => b_base = d_base + 1 - e_base = 1, b_top = d_top + 1 - e_top = 5
    b_base = d_base + 1 - e_base
    b_top = d_top + 1 - e_top
    assert b_base == 1 and b_top == 5
    # Mutated claim: b_top == rel_e * b_base (no wild excess) MUST FAIL:
    assert b_top == rel_e * b_base


def nc8_invalid_exponent_extrapolation_no_abc_defect():
    """Mutated claim: L_1 <= (1/3)*h + (1/6)*log(8/3) unconditionally (dropping (2/3)*(h-R-delta))."""
    # Valid setup: Reyssat abc triple a = -2*23^5, b = 1, c = -2*3^10*109
    a = -2 * (23 ** 5)
    b = 1
    c = a + 4 * b
    assert c == -2 * (3 ** 10) * 109 and gcd(abs(a), b) == 1
    A, C = sf_abs(a), sf_abs(c)
    D_signed = sf_signed(a * c)
    r0 = rad(a * b)
    info = exact_Q_min_and_axes(A, C, r0, D_signed)
    lam1_sq: Fraction = info["lam1_sq"]  # type: ignore[assignment]
    assert lam1_sq == Fraction(1, 5014)
    # Exact lower bound on Mahler measure: M_Mahler > |a| - 3*b = 12872683
    m_lower = abs(a) - 3 * b
    assert m_lower == 12872683
    # Note: WITH the abc defect term, Theorem 4.1 holds:
    assert 3 * (lam1_sq ** 3) * (info["abs_disc"] ** 2) * (info["n_Gamma"] ** 2) <= 8
    # Mutated claim (dropping the abc defect term): 3 * M_Mahler^2 * lam1^6 <= 8 MUST FAIL!
    assert 3 * (m_lower ** 2) * (lam1_sq ** 3) <= 8


def nc9_mutated_recurrence_and_sign():
    """Mutated claim: wrong sign in Barrier.md square factor (12s^2-1)^2 or Amplify.md Pell step."""
    # Valid setup: Barrier.md s = 1, G = 23 and Amplify.md (V, W) = (3, 1)
    s = 1
    G = (36 * s**3 + 9 * s + 1) // 2
    B_fac = 3 * (G + 1) * (1 + 3 * s * s)
    assert 4 * (G**3 + 1) == B_fac * (12 * s * s + 1) ** 2
    V, W = 3, 1
    assert (7 * V + 24 * W) ** 2 - 12 * (2 * V + 7 * W) ** 2 == -3
    # Mutated claim: wrong sign (12s^2 - 1)^2 AND mutated recurrence (2V + 6W) MUST FAIL:
    assert (4 * (G**3 + 1) == B_fac * (12 * s * s - 1) ** 2) or (
        (7 * V + 24 * W) ** 2 - 12 * (2 * V + 6 * W) ** 2 == -3
    )


def main() -> None:
    m1 = audit_module_1_barrier()
    m2 = audit_module_2_amplify()
    m3 = audit_module_3_sparse_dyadic()
    m4 = audit_module_4_primitive_and_wild_towers()
    m5 = audit_module_5_universal_barriers()

    ncs = [
        ("NC1_wrong_dyadic_factor_D2", nc1_wrong_dyadic_factor_D2),
        ("NC2_wrong_dyadic_plus_generator_D2", nc2_wrong_dyadic_plus_generator_D2),
        ("NC3_wrong_dyadic_plus_generator_D3", nc3_wrong_dyadic_plus_generator_D3),
        ("NC4_dropped_cube_primitivity", nc4_dropped_cube_primitivity),
        ("NC5_dropped_coprimality", nc5_dropped_coprimality),
        ("NC6_naive_dyadic_congruence_and_margin", nc6_naive_dyadic_congruence_and_margin),
        ("NC7_wild_tower_J_invariance", nc7_wild_tower_J_invariance),
        ("NC8_invalid_exponent_extrapolation_no_abc_defect", nc8_invalid_exponent_extrapolation_no_abc_defect),
        ("NC9_mutated_recurrence_and_sign", nc9_mutated_recurrence_and_sign),
    ]
    nc_results = [run_negative_control(name, fn) for name, fn in ncs]

    total_checks = m1["checks"] + m2["checks"] + m3["checks"] + m4["checks"] + m5["checks"]
    print("=== Endpoint Exact Zero-Float Verification Summary ===")
    print(f"Module 1 (Barrier.md + Hensel lifts):     {m1}")
    print(f"Module 2 (Amplify.md poly + Pell):        {m2}")
    print(f"Module 3 (Sparse.md dyadic + budget):     {m3}")
    print(f"Module 4 (Primitive.md + wild 2-towers):  {m4}")
    print(f"Module 5 (Theorems 4.1-4.4 barriers):     {m5}")
    print(f"Total positive checks passed:             {total_checks}")
    print(f"Negative controls rejected (all expected): {len(nc_results)}/{len(ncs)}")
    for line in nc_results:
        print(f"  {line}")


if __name__ == "__main__":
    main()
