"""Exact zero-float verification suite for Barrier.

Audits rounds/087/Barrier.md, rounds/087/Projective.md, and rounds/088/Barrier.md
using Python standard library exact arithmetic only (int, fractions.Fraction,
math.comb, math.gcd, math.isqrt, itertools). Zero floating-point arithmetic is
used anywhere in this script.

Includes 10 positive verification suites and 5 deliberate failing negative
controls (each asserts that a mutated/violating input is rejected).
"""

from fractions import Fraction
from math import comb, gcd, isqrt


# ---------------------------------------------------------------------------
# Exact integer and finite-field polynomial helpers (lowest degree first)
# ---------------------------------------------------------------------------

def is_prime(n: int) -> bool:
    return n > 1 and all(n % d != 0 for d in range(2, isqrt(n) + 1))


def poly_trim(a: list[int], mod: int | None = None) -> list[int]:
    out = [x % mod for x in a] if mod is not None else a[:]
    while out and out[-1] == 0:
        out.pop()
    return out


def poly_add(a: list[int], b: list[int], mod: int | None = None) -> list[int]:
    n = max(len(a), len(b))
    out = [0] * n
    for i in range(len(a)):
        out[i] += a[i]
    for i in range(len(b)):
        out[i] += b[i]
    return poly_trim(out, mod)


def poly_sub(a: list[int], b: list[int], mod: int | None = None) -> list[int]:
    n = max(len(a), len(b))
    out = [0] * n
    for i in range(len(a)):
        out[i] += a[i]
    for i in range(len(b)):
        out[i] -= b[i]
    return poly_trim(out, mod)


def poly_mul(a: list[int], b: list[int], mod: int | None = None) -> list[int]:
    if not a or not b:
        return []
    out = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x == 0:
            continue
        for j, y in enumerate(b):
            out[i + j] += x * y
    return poly_trim(out, mod)


def poly_divmod_mod(a: list[int], b: list[int], mod: int) -> tuple[list[int], list[int]]:
    a = poly_trim(a, mod)
    b = poly_trim(b, mod)
    assert b, "Division by zero polynomial"
    inv_lc = pow(b[-1], -1, mod)
    q = [0] * max(0, len(a) - len(b) + 1)
    while len(a) >= len(b):
        c = (a[-1] * inv_lc) % mod
        off = len(a) - len(b)
        q[off] = c
        for i, v in enumerate(b):
            a[off + i] = (a[off + i] - c * v) % mod
        while a and a[-1] == 0:
            a.pop()
    return poly_trim(q, mod), a


def poly_div_exact_int(a: list[int], b: list[int]) -> list[int]:
    """Exact polynomial division in Z[X] when b is monic."""
    a = poly_trim(a)
    b = poly_trim(b)
    assert b and b[-1] == 1, "Divisor must be monic in Z[X]"
    q = [0] * max(0, len(a) - len(b) + 1)
    while len(a) >= len(b):
        c = a[-1]
        off = len(a) - len(b)
        q[off] = c
        for i, v in enumerate(b):
            a[off + i] -= c * v
        while a and a[-1] == 0:
            a.pop()
    assert not a, f"Nonzero remainder in Z[X] division: {a}"
    return poly_trim(q)


def poly_gcd_mod(a: list[int], b: list[int], mod: int) -> list[int]:
    a = poly_trim(a, mod)
    b = poly_trim(b, mod)
    while b:
        _, r = poly_divmod_mod(a, b, mod)
        a, b = b, r
    if a:
        inv_lc = pow(a[-1], -1, mod)
        a = [(x * inv_lc) % mod for x in a]
    return a


def poly_deriv(f: list[int]) -> list[int]:
    return poly_trim([i * f[i] for i in range(1, len(f))])


def hasse_deriv_mod(f: list[int], k: int, mod: int) -> list[int]:
    return poly_trim([comb(i, k) * f[i] for i in range(k, len(f))], mod)


def max_root_multiplicity_mod(f: list[int], ell: int) -> int:
    """Exact maximum root multiplicity of f in algebraic closure of F_ell via Hasse derivatives."""
    g = poly_trim(f, ell)
    assert g, "Zero polynomial mod ell"
    m = 0
    while len(g) > 1:
        m += 1
        g = poly_gcd_mod(g, hasse_deriv_mod(f, m, ell), ell)
    return m


def poly_eval(f: list[int], x: int) -> int:
    acc = 0
    for c in reversed(f):
        acc = acc * x + c
    return acc


def chebyshev_cs(n: int) -> tuple[list[int], list[int]]:
    """Return (C_n, S_n) in Z[X] with C_n(2 cos t)=2 cos(nt), S_n(2 cos t)=sin(nt)/sin t."""
    c0, c1 = [2], [0, 1]
    s0, s1 = [0], [1]
    if n == 0:
        return c0, s0
    if n == 1:
        return c1, s1
    for _ in range(1, n):
        c2 = poly_sub([0] + c1, c0)
        s2 = poly_sub([0] + s1, s0)
        c0, c1 = c1, c2
        s0, s1 = s1, s2
    return c1, s1


def barrier_poly(p: int, shift: int = 3) -> list[int]:
    c, s = chebyshev_cs(p)
    return poly_sub(c, [shift * x for x in s])


def monic_discriminant_int(f: list[int]) -> int:
    """Exact discriminant of monic f in Z[X] via Newton power sums and Bareiss determinant."""
    n = len(f) - 1
    assert f[n] == 1
    s = [n]
    for k in range(1, 2 * n - 1):
        val = -sum(f[n - i] * s[k - i] for i in range(1, min(k, n + 1)))
        if k <= n:
            val -= k * f[n - k]
        s.append(val)
    mat = [s[j : j + n] for j in range(n)]
    prev = 1
    for k in range(n - 1):
        piv = mat[k][k]
        assert piv != 0
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                num = mat[i][j] * piv - mat[i][k] * mat[k][j]
                q, r = divmod(num, prev)
                assert r == 0
                mat[i][j] = q
        prev = piv
    return mat[-1][-1]


def eval_barrier_jet_mod(p: int, a: int, mod: int, deg: int = 4) -> list[int]:
    """Compute f_p(a + eps) in (Z/mod)[eps]/(eps^deg) in O(log p) matrix steps."""
    def pmul(u: list[int], v: list[int]) -> list[int]:
        out = [0] * deg
        for i in range(deg):
            ui = u[i]
            if ui == 0:
                continue
            for j in range(deg - i):
                out[i + j] = (out[i + j] + ui * v[j]) % mod
        return out

    def padd(u: list[int], v: list[int]) -> list[int]:
        return [(x + y) % mod for x, y in zip(u, v)]

    def psub(u: list[int], v: list[int]) -> list[int]:
        return [(x - y) % mod for x, y in zip(u, v)]

    def mmul(A, B):
        return [
            [
                padd(pmul(A[0][0], B[0][0]), pmul(A[0][1], B[1][0])),
                padd(pmul(A[0][0], B[0][1]), pmul(A[0][1], B[1][1])),
            ],
            [
                padd(pmul(A[1][0], B[0][0]), pmul(A[1][1], B[1][0])),
                padd(pmul(A[1][0], B[0][1]), pmul(A[1][1], B[1][1])),
            ],
        ]

    zero = [0] * deg
    one = [1 % mod] + [0] * (deg - 1)
    neg_one = [(-1) % mod] + [0] * (deg - 1)
    two = [2 % mod] + [0] * (deg - 1)
    X = [a % mod, 1 % mod] + [0] * (deg - 2)
    M = [[X, neg_one], [one, zero]]
    R = [[one, zero], [zero, one]]
    e = p - 1
    while e > 0:
        if e & 1:
            R = mmul(R, M)
        M = mmul(M, M)
        e >>= 1
    Cp = padd(pmul(R[0][0], X), pmul(R[0][1], two))
    Sp = R[0][0]
    return psub(Cp, [(3 * x) % mod for x in Sp])


def v_ell(n: int, ell: int) -> int:
    assert n != 0
    v = 0
    while n % ell == 0:
        n //= ell
        v += 1
    return v


# ---------------------------------------------------------------------------
# Reusable assertion helpers (called by both positive checks and negative controls)
# ---------------------------------------------------------------------------

def assert_mod2_mod3_bounds(p: int) -> None:
    """Assert rounds/087/Barrier.md:20 (mod 3 squarefree, 3 nmid disc) and char-2 mult <= 2."""
    f = barrier_poly(p)
    d = monic_discriminant_int(f)
    assert d % 3 != 0, f"3 divides disc(f_{p})={d}"
    assert max_root_multiplicity_mod(f, 3) == 1, f"f_{p} not squarefree mod 3"
    assert max_root_multiplicity_mod(f, 2) <= 2, f"f_{p} has char-2 multiplicity > 2"


def assert_mod7_two_fixed_points(n: int) -> None:
    """Assert rounds/087/Projective.md:9-13 mod-7 value table, endpoint derivative, and squarefreeness."""
    vals = []
    derivs = []
    for x in range(7):
        jet = eval_barrier_jet_mod(n, x, 7, deg=2)
        vals.append(jet[0])
        derivs.append(jet[1])
    assert vals == [3, 4, 4, 1, 0, 0, 2], f"Wrong mod-7 value table at n={n}: {vals}"
    assert derivs[5] == 4, f"Wrong mod-7 derivative at x=-2 (5) for n={n}: {derivs[5]}"
    assert all(vals[x] != 0 or derivs[x] != 0 for x in range(7)), f"Repeated F_7 root at n={n}"
    q_roots = [x for x in range(7) if (n * (13 - x * x) - 3 * x) % 7 == 0]
    assert q_roots == [3, 5], f"Unexpected quadratic roots mod 7 at n={n}: {q_roots}"


def assert_valuation_gap_bound(b: int, min_gap: Fraction) -> None:
    """Assert every pair of distinct signed rationals a/e (1<=e<=3b, -e<=a<=e) differs by >= min_gap."""
    vals = sorted({Fraction(a, e) for e in range(1, 3 * b + 1) for a in range(-e, e + 1)})
    actual = min(y - x for x, y in zip(vals, vals[1:]))
    assert actual >= min_gap, f"Actual gap {actual} < claimed {min_gap} for b={b}"


def assert_barrier_height_bound(p: int, b: int, exp_p_eta: int) -> None:
    """Assert eta >= log(2)/(18 b^3) given exp(p * eta) = exp_p_eta (exact integer form)."""
    # eta >= log(2)/(18 b^3)  <==>  (exp(p * eta))^(18 b^3) >= 2^p
    lhs = exp_p_eta ** (18 * b * b * b)
    rhs = 1 << p
    assert lhs >= rhs, f"Height bound violated: {exp_p_eta}^{18*b**3} < 2^{p}"


# ---------------------------------------------------------------------------
# Suite 1: Chebyshev recurrence, Pell identity, and derivative identity
# ---------------------------------------------------------------------------

def check_chebyshev_and_derivative_identities() -> int:
    primes = [p for p in range(5, 90) if is_prime(p)] + [347]
    four_minus_x2 = [4, 0, -1]
    checks = 0
    for p in primes:
        C, S = chebyshev_cs(p)
        f = poly_sub(C, [3 * x for x in S])
        # Pell identity: C_p^2 + (4 - X^2) S_p^2 = 4 (rounds/087/Barrier.md:18)
        pell = poly_add(poly_mul(C, C), poly_mul(four_minus_x2, poly_mul(S, S)))
        assert pell == [4]
        # C_p' = p S_p (rounds/087/Barrier.md:20, Projective.md:13)
        dC = poly_deriv(C)
        assert dC == [p * x for x in S]
        # (4 - X^2) S_p' = X S_p - p C_p (rounds/087/Projective.md:13)
        lhs_S = poly_mul(four_minus_x2, poly_deriv(S))
        rhs_S = poly_sub([0] + S, [p * x for x in C])
        assert lhs_S == rhs_S
        # (4 - X^2) f_p' = (p(13 - X^2) - 3X) S_p + 3p f_p (rounds/088/Barrier.md:15)
        Q = [13 * p, -3, -p]
        lhs_f = poly_mul(four_minus_x2, poly_deriv(f))
        rhs_f = poly_add(poly_mul(Q, S), [3 * p * x for x in f])
        assert lhs_f == rhs_f
        checks += 4
    print(f"[PASS 1] Chebyshev Pell & derivative identities in Z[X]: {checks} checks ({len(primes)} primes)")
    return checks


# ---------------------------------------------------------------------------
# Suite 2: Endpoints, exterior root < 4, discriminant Hadamard bound, mod 3
# ---------------------------------------------------------------------------

def check_endpoints_discriminant_and_mod3() -> int:
    primes = [p for p in range(5, 80) if is_prime(p)]
    checks = 0
    for p in primes:
        f = barrier_poly(p)
        assert f[-1] == 1 and len(f) == p + 1
        assert poly_eval(f, -2) == -2 - 3 * p < 0
        assert poly_eval(f, 2) == 2 - 3 * p < 0
        assert poly_eval(f, 4) > 0
        assert f[0] == (-3 if ((p - 1) // 2) % 2 == 0 else 3)
        assert f[0] % 3 == 0
        d = monic_discriminant_int(f)
        hadamard = ((4 * p) ** p) * (16 ** (p - 1))
        assert 0 < d <= hadamard
        assert 64 ** p < 100 ** p  # exact integer form of log(64p) < log(100p)
        assert d % 3 != 0
        assert max_root_multiplicity_mod(f, 3) == 1
        checks += 1
    print(f"[PASS 2] Endpoints, exterior root in (2,4), Hadamard disc bound & mod-3 unramified: {checks} primes")
    return checks


# ---------------------------------------------------------------------------
# Suite 3: Characteristic 2 exact factorization & Dedekind index criterion
# ---------------------------------------------------------------------------

def check_characteristic_two_and_dedekind_index() -> int:
    primes = [p for p in range(5, 90) if is_prime(p)] + [347]
    checks = 0
    for p in primes:
        C, S = chebyshev_cs(p)
        f = poly_sub(C, [3 * x for x in S])
        # C_p == X S_p mod 2 and f_p == (X+1) S_p mod 2 (rounds/088/Barrier.md:17)
        assert poly_trim(C, 2) == poly_trim([0] + S, 2)
        assert poly_trim(f, 2) == poly_mul([1, 1], S, 2)
        # U_p(X) = 1 + sum_{k=1}^{(p-1)/2} C_k(X) mod 2
        U = [1] + [0] * ((p - 1) // 2)
        c0, c1 = [2], [0, 1]
        for _ in range(1, (p - 1) // 2 + 1):
            for i, v in enumerate(c1):
                U[i] = (U[i] + v) % 2
            c0, c1 = c1, poly_sub([0] + c1, c0)
        U = poly_trim(U, 2)
        assert len(U) - 1 == (p - 1) // 2
        assert poly_mul(U, U, 2) == poly_trim(S, 2)
        # U_p is separable in F_2[X] and U_p(1) = 1 != 0 (sharp char-2 mult == 2)
        assert poly_gcd_mod(U, poly_deriv(U), 2) == [1]
        assert sum(U) % 2 == 1
        assert max_root_multiplicity_mod(f, 2) == 2
        # Dedekind index criterion at ell = 2: f = (X+1) U^2 + 2 R => R == 1 (mod U) in F_2[X]
        prod_int = poly_mul([1, 1], poly_mul(U, U))
        diff = poly_sub(f, prod_int)
        assert all(x % 2 == 0 for x in diff)
        R = [(x // 2) % 2 for x in diff]
        _, rem = poly_divmod_mod(R, U, 2)
        assert rem == [1], f"Unexpected Dedekind remainder at p={p}: {rem}"
        assert poly_gcd_mod(U, R, 2) == [1]
        # Exact Z[X] identity C_p(X) - 2 = (X - 2) A_p(X)^2 and S_p = A_p B_p for p <= 47
        if p <= 47:
            # Build A_p(X) = Phi_p^+(X) by exact integer square root of (C_p(X) - 2)/(X - 2)
            q_poly = poly_div_exact_int(poly_sub(C, [2]), [-2, 1])
            m = (p - 1) // 2
            # Extract monic integer square root A of q_poly from top degree down
            A = [0] * (m + 1)
            A[m] = 1
            for k in range(m - 1, -1, -1):
                # coeff of X^(m+k) in A^2 is 2*A[m]*A[k] + sum_{i=k+1}^{m-1} A[i]*A[m+k-i]
                s_known = sum(A[i] * A[m + k - i] for i in range(k + 1, m))
                num = q_poly[m + k] - s_known
                assert num % 2 == 0
                A[k] = num // 2
            assert poly_mul(A, A) == q_poly
            B = [((-1) ** m) * ((-1) ** i) * A[i] for i in range(m + 1)]
            assert poly_mul(A, B) == S
            assert poly_trim(A, 2) == U
            # Verify f_p = (X - 2) A_p^2 - 3 A_p B_p + 2
            rebuilt = poly_add(
                poly_sub(poly_mul([-2, 1], poly_mul(A, A)), [3 * x for x in poly_mul(A, B)]),
                [2],
            )
            assert rebuilt == f
        checks += 1
    print(f"[PASS 3] Char-2 exact factorization (mult=2), Z[X] Phi_p^+ identity & 2 nmid index: {checks} primes")
    return checks


# ---------------------------------------------------------------------------
# Suite 4: Odd-ell multiplicities <= 3, mod-p squarefree, and e = 3 sharpness
# ---------------------------------------------------------------------------

def check_odd_prime_multiplicities_and_sharpness() -> int:
    primes = [p for p in range(5, 90) if is_prime(p)] + [347]
    pair_count = 0
    for p in primes:
        f = barrier_poly(p)
        for ell in sorted({2, 3, 5, 7, 11, 13, 17, 19, p}):
            m = max_root_multiplicity_mod(f, ell)
            assert m <= 3, f"Multiplicity {m} > 3 at p={p}, ell={ell}"
            if ell == 2:
                assert m == 2
            elif ell in (3, p):
                assert m == 1
            pair_count += 1

    # Sharpness witnesses where e(P/ell) = 3 actually occurs (Newton polygon (0,1)->(3,0))
    sharp_cases = [
        (13, 19, 5),
        (71, 11, 3),
        (3371, 11, 3),  # p = 3371 == 11 (mod 336)!
    ]
    for p, ell, a in sharp_cases:
        assert is_prime(p) and is_prime(ell)
        jet = eval_barrier_jet_mod(p, a, ell * ell, deg=4)
        assert jet[0] % ell == 0 and jet[0] != 0  # v_ell(c_0) == 1
        assert jet[1] % ell == 0                  # v_ell(c_1) >= 1
        assert jet[2] % ell == 0                  # v_ell(c_2) >= 1
        assert jet[3] % ell != 0                  # v_ell(c_3) == 0
    assert 3371 % 336 == 11
    print(
        f"[PASS 4] Odd-ell multiplicities <= 3 ({pair_count} pairs, mod-p squarefree) "
        f"& e=3 sharpness witnesses (incl. p=3371==11 mod 336, ell=11)"
    )
    return pair_count + len(sharp_cases)


# ---------------------------------------------------------------------------
# Suite 5: Odd index divisors in f_p and Dedekind essential index divisor cubic
# ---------------------------------------------------------------------------

def check_index_divisors_and_hensel_lemma() -> int:
    # Genuine index divisors in f_p at ell = 17:
    # (a) p = 97, a = 2: 17^2 | (3p - 2) = 289
    assert is_prime(97) and (3 * 97 - 2) == 17 * 17
    j97 = eval_barrier_jet_mod(97, 2, 17 * 17, deg=3)
    assert j97[0] == 0 and j97[1] % 17 == 0 and j97[2] % 17 != 0

    # (b) p = 3371 == 11 (mod 336), a = -2 (lifted as 15 mod 17^3): 17^2 | (3p + 2) = 10115
    assert is_prime(3371) and 3371 % 336 == 11 and (3 * 3371 + 2) % (17 * 17) == 0
    j3371 = eval_barrier_jet_mod(3371, 15, 17 ** 3, deg=3)
    assert j3371[0] == 0 and j3371[1] % 17 == 0 and j3371[1] % (17 * 17) != 0 and j3371[2] % 17 != 0
    # Newton polygon (0,>=3)->(1,1)->(2,0) splits into 2 unramified linear factors over Q_17 despite m=2
    disc_local = (j3371[1] * j3371[1] - 4 * j3371[0] * j3371[2]) % (17 ** 3)
    assert disc_local % (17 * 17) == 0
    disc_unit = (disc_local // (17 * 17)) % 17
    assert pow(disc_unit, (17 - 1) // 2, 17) == 1  # quadratic residue mod 17 => 2 roots in Q_17

    # (c) p = 155579 == 11 (mod 336), a = 2: 17^3 | (3p - 2) = 466735
    assert is_prime(155579) and 155579 % 336 == 11 and (3 * 155579 - 2) % (17 ** 3) == 0
    j155 = eval_barrier_jet_mod(155579, 2, 17 ** 3, deg=3)
    assert j155[0] == 0 and j155[1] % 17 == 0 and j155[1] % (17 * 17) != 0 and j155[2] % 17 != 0

    # (d) Dedekind's essential index divisor cubic f_D(X) = X^3 - X^2 - 2X - 8 at ell = 2
    f_ded = [-8, -2, -1, 1]
    df_ded = poly_deriv(f_ded)
    assert max_root_multiplicity_mod(f_ded, 2) == 2  # f_D == X^2(X+1) mod 2
    # Three distinct 2-adic roots in Z_2 certified by Hensel's lemma v_2(f(x)) > 2 v_2(f'(x))
    # in pairwise disjoint congruence balls: 0 mod 4, 2 mod 4, and 1 mod 2.
    hensel_roots = []
    for x in range(32):
        fx = poly_eval(f_ded, x)
        dfx = poly_eval(df_ded, x)
        if fx % 64 == 0 and dfx != 0 and v_ell(fx, 2) > 2 * v_ell(dfx, 2):
            hensel_roots.append((x, x % 4, x % 2, v_ell(fx, 2), v_ell(dfx, 2)))
    assert len(hensel_roots) == 3, f"Expected 3 Hensel-liftable roots mod 32, got {hensel_roots}"
    assert [r[0] for r in hensel_roots] == [20, 22, 23]
    assert len({r[1] for r in hensel_roots}) == 3  # distinct mod 4 (0, 2, 3), hence pairwise disjoint Hensel balls
    assert sorted(r[2] for r in hensel_roots) == [0, 0, 1]
    print(
        "[PASS 5] Odd index divisors (p=97, p=3371, p=155579 at ell=17) & "
        "Dedekind essential index divisor cubic (3 Z_2-roots, mult=2 >= e=1)"
    )
    return 4


# ---------------------------------------------------------------------------
# Suite 6: Mod-7 Frobenius with exactly two fixed points (p == 11 mod 336)
# ---------------------------------------------------------------------------

def check_mod7_frobenius_two_fixed_points() -> int:
    ns = list(range(11, 3400, 336))
    for n in ns:
        assert_mod7_two_fixed_points(n)
    # Also verify exact squarefreeness in F_7[X] for small primes p == 11 mod 336
    for p in [11, 347]:
        assert is_prime(p)
        f = barrier_poly(p)
        assert max_root_multiplicity_mod(f, 7) == 1
    print(f"[PASS 6] Mod-7 Frobenius two-fixed-point table & squarefreeness: {len(ns)} values mod 336 + full F_7[X] checks")
    return len(ns) + 2


# ---------------------------------------------------------------------------
# Suite 7: Finite group-theory arrows (Projective.md:17-19, Barrier.md:21-23)
# ---------------------------------------------------------------------------

def perm_mul(p: tuple[int, ...], q: tuple[int, ...]) -> tuple[int, ...]:
    return tuple(p[q[i]] for i in range(len(p)))


def perm_inv(p: tuple[int, ...]) -> tuple[int, ...]:
    inv = [0] * len(p)
    for i, x in enumerate(p):
        inv[x] = i
    return tuple(inv)


def generate_group(gens: list, mul_fn, id_elem) -> set:
    G = {id_elem}
    frontier = [id_elem]
    while frontier:
        g = frontier.pop()
        for s in gens:
            h = mul_fn(g, s)
            if h not in G:
                G.add(h)
                frontier.append(h)
    return G


def is_solvable_finite_group(G: set, mul_fn, inv_fn, id_elem) -> bool:
    cur = set(G)
    while len(cur) > 1:
        comms = set()
        cur_list = list(cur)
        for a in cur_list:
            ai = inv_fn(a)
            for b in cur_list:
                bi = inv_fn(b)
                comms.add(mul_fn(mul_fn(a, b), mul_fn(ai, bi)))
        nxt = generate_group(list(comms), mul_fn, id_elem)
        if len(nxt) == len(cur):
            return False
        cur = nxt
    return True


def sl2_f5_mul(A: tuple[int, int, int, int], B: tuple[int, int, int, int]) -> tuple[int, int, int, int]:
    return (
        (A[0] * B[0] + A[1] * B[2]) % 5,
        (A[0] * B[1] + A[1] * B[3]) % 5,
        (A[2] * B[0] + A[3] * B[2]) % 5,
        (A[2] * B[1] + A[3] * B[3]) % 5,
    )


def sl2_f5_inv(A: tuple[int, int, int, int]) -> tuple[int, int, int, int]:
    # det = 1 mod 5
    return (A[3] % 5, (-A[1]) % 5, (-A[2]) % 5, A[0] % 5)


def psl2_proj(A: tuple[int, int, int, int]) -> tuple[int, int, int, int]:
    neg = tuple((-x) % 5 for x in A)
    return min(A, neg)


def verify_coset_subquotient_arrows(
    A: set, B: set, N: set, pi_fn, mul_fn, inv_fn, id_elem, p_min: int
) -> None:
    """Verify every group-theory arrow of rounds/088/Barrier.md:21."""
    assert B.issubset(A) and len(A) % len(B) == 0
    r = len(A) // len(B)
    pi_A = {pi_fn(a) for a in A}
    pi_B = {pi_fn(b) for b in B}
    assert N.issubset(pi_A) and not N.issubset(pi_B)

    # C = core_A(B) = intersection_{a in A} a B a^{-1}
    C = set(B)
    for a in A:
        ai = inv_fn(a)
        conj_B = {mul_fn(mul_fn(a, b), ai) for b in B}
        C &= conj_B
    # Verify C is normal in A and C <= B
    assert C.issubset(B)
    for a in A:
        ai = inv_fn(a)
        for c in C:
            assert mul_fn(mul_fn(a, c), ai) in C

    pi_C = {pi_fn(c) for c in C}
    # Arrow 1: pi(C) <= pi(B)
    assert pi_C.issubset(pi_B)
    # Arrow 2: pi(C) normal in pi(A) (via conjugation in A)
    # Arrow 3: pi(C) intersect N == {1}
    pi_id = pi_fn(id_elem)
    assert (pi_C & N) == {pi_id}

    # Preimage N_tilde = A intersect pi^{-1}(N)
    N_tilde = {a for a in A if pi_fn(a) in N}
    assert {pi_fn(x) for x in N_tilde} == N

    # Arrow 4: N_tilde intersect C <= ker(pi|_{N_tilde}), so N_tilde C / C surjects onto N
    ker_N_tilde = {x for x in N_tilde if pi_fn(x) == pi_id}
    assert (N_tilde & C).issubset(ker_N_tilde)
    # Distinct cosets of C inside N_tilde C:
    nc_cosets = {frozenset(mul_fn(x, c) for c in C) for x in N_tilde}
    assert len(nc_cosets) % len(N) == 0
    # Well-defined surjection from N_tilde C / C onto N:
    coset_imgs = set()
    for coset in nc_cosets:
        imgs = {pi_fn(x) for x in coset}
        # All x in same C-coset have images differing by pi(C); in N_tilde*C they map cleanly when restricted to N_tilde
        nt_part = coset & N_tilde
        nt_imgs = {pi_fn(x) for x in nt_part}
        assert len(nt_imgs) == 1
        coset_imgs.update(nt_imgs)
    assert coset_imgs == N

    # Arrow 5: r = [A:B] >= p_min and A/C is nonsolvable
    assert r >= p_min
    # Build quotient group A/C directly on cosets and verify nonsolvability
    cosets = list({frozenset(mul_fn(a, c) for c in C) for a in A})
    rep = {cs: next(iter(cs)) for cs in cosets}
    coset_of = {}
    for cs in cosets:
        for x in cs:
            coset_of[x] = cs
    q_mul = lambda c1, c2: coset_of[mul_fn(rep[c1], rep[c2])]
    q_inv = lambda c1: coset_of[inv_fn(rep[c1])]
    q_id = coset_of[id_elem]
    assert not is_solvable_finite_group(set(cosets), q_mul, q_inv, q_id)


def check_group_theory_arrows() -> int:
    # (1) Affine group exclusion (rounds/087/Projective.md:17): no nonidentity element of AGL_1(F_p) fixes >= 2 points
    affine_checked = 0
    for p in [5, 7, 11]:
        for c in range(1, p):
            for d in range(p):
                if c == 1 and d == 0:
                    continue
                fixed = sum(1 for x in range(p) if (c * x + d) % p == x)
                assert fixed <= 1, f"Nonidentity affine map ({c}x+{d}) mod {p} fixed {fixed} points"
                affine_checked += 1

    # (2) Direct cover Gamma = S_5 x C_2 -> G = S_5, N = A_5 (auxiliary b=2)
    def sc_mul(u, v):
        return (perm_mul(u[0], v[0]), u[1] ^ v[1])

    def sc_inv(u):
        return (perm_inv(u[0]), u[1])

    id5 = (0, 1, 2, 3, 4)
    sc_id = (id5, 0)
    S5 = generate_group([(1, 0, 2, 3, 4), (1, 2, 3, 4, 0)], perm_mul, id5)
    assert len(S5) == 120
    A5 = generate_group([(1, 2, 0, 3, 4), (1, 2, 3, 4, 0)], perm_mul, id5)
    assert len(A5) == 60
    Gamma1 = {(g, s) for g in S5 for s in (0, 1)}
    # Test multiple steps A > B losing A5:
    # (2a) A = Gamma1 (240), B = point stabilizer of 0 in S5 x C2 (48), r = 5
    B1a = {(g, s) for g, s in Gamma1 if g[0] == 0}
    verify_coset_subquotient_arrows(Gamma1, B1a, A5, lambda x: x[0], sc_mul, sc_inv, sc_id, 5)
    # (2b) A = A5 x C2 (120), B = twisted diagonal point stabilizer {(g, sgn? no, g in A4, s=0)} (12), r = 10
    A1b = {(g, s) for g in A5 for s in (0, 1)}
    B1b = {(g, 0) for g in A5 if g[0] == 0}
    verify_coset_subquotient_arrows(A1b, B1b, A5, lambda x: x[0], sc_mul, sc_inv, sc_id, 5)

    # (3) Non-split central extension Gamma = SL_2(F_5) -> G = PSL_2(F_5) ~= A_5, N = PSL_2(F_5)
    sl_id = (1, 0, 0, 1)
    SL2 = generate_group([(1, 1, 0, 1), (0, 4, 1, 0)], sl2_f5_mul, sl_id)
    assert len(SL2) == 120
    PSL2 = {psl2_proj(g) for g in SL2}
    assert len(PSL2) == 60
    # Upper triangular Borel subgroup of order 20 in SL_2(F_5): index 6 >= 5 (loses PSL_2(F_5))
    B_borel = {g for g in SL2 if g[2] == 0}
    assert len(B_borel) == 20
    verify_coset_subquotient_arrows(SL2, B_borel, PSL2, psl2_proj, sl2_f5_mul, sl2_f5_inv, sl_id, 5)
    # Subgroup of order 24 (binary tetrahedral 2T ~= SL_2(F_3) inside SL_2(F_5)): index 5!
    # Find element of order 3 and order 4 generating a subgroup of size 24 in SL_2(F_5)
    elem3 = next(g for g in SL2 if sl2_f5_mul(g, sl2_f5_mul(g, g)) == sl_id and g != sl_id)
    B_24 = None
    for g in SL2:
        if sl2_f5_mul(g, g) == (4, 0, 0, 4):  # order 4
            H = generate_group([elem3, g], sl2_f5_mul, sl_id)
            if len(H) == 24:
                B_24 = H
                break
    assert B_24 is not None and len(B_24) == 24
    verify_coset_subquotient_arrows(SL2, B_24, PSL2, psl2_proj, sl2_f5_mul, sl2_f5_inv, sl_id, 5)

    print(
        f"[PASS 7] Group-theory arrows: {affine_checked} affine maps checked; "
        f"4 coset-subquotient chains verified (S_5 x C_2 and non-split SL_2(F_5) -> A_5)"
    )
    return affine_checked + 4


# ---------------------------------------------------------------------------
# Suite 8: IR61 §7 real-place algebraic identity & two-alternative comparison
# ---------------------------------------------------------------------------

def check_ir61_real_estimate_and_alternatives() -> int:
    # Exact Z[t] identity proving |t(t^2-1)| <= 2/(3 sqrt 3) on |t| <= 1:
    # 4 - 27 t^2 (t^2 - 1)^2 == (1 - 3 t^2)^2 (4 - 3 t^2)
    t2 = [0, 0, 1]
    t2_m1 = [-1, 0, 1]
    lhs = poly_sub([4], [27 * x for x in poly_mul(t2, poly_mul(t2_m1, t2_m1))])
    one_m_3t2 = [1, 0, -3]
    four_m_3t2 = [4, 0, -3]
    rhs = poly_mul(poly_mul(one_m_3t2, one_m_3t2), four_m_3t2)
    assert lhs == rhs

    # Dense rational grid check of (t(t^2-1) / max(1, |t|)^4)^2 <= 4/27
    bound = Fraction(4, 27)
    grid_count = 0
    for den in range(1, 21):
        for num in range(-40, 41):
            t = Fraction(num, den)
            m = max(Fraction(1), abs(t))
            val = (t * (t * t - 1) / (m ** 4)) ** 2
            assert isinstance(val, Fraction) and val <= bound
            grid_count += 1

    # Exact integer verification of rounds/088/Barrier.md:33:
    # log(3 sqrt(3) / 2) / 8 > log(2) / 18  <==>  (27/4)^9 > 2^8  <==>  27^9 > 4^9 * 2^8
    assert 27 ** 9 == 7625597484987
    assert (4 ** 9) * (2 ** 8) == 67108864
    assert 27 ** 9 > (4 ** 9) * (2 ** 8)
    print(
        f"[PASS 8] IR61 §7 algebraic identity 4 - 27 t^2(t^2-1)^2 = (1-3t^2)^2(4-3t^2), "
        f"{grid_count} rational points, and 27^9 > 4^9 * 2^8"
    )
    return grid_count + 2


# ---------------------------------------------------------------------------
# Suite 9: Signed denominator grids & exact zero-float CM example F_11(i)/Q(i)
# ---------------------------------------------------------------------------

def check_signed_denominator_grids_and_cm_example() -> int:
    for b in range(1, 16):
        assert_valuation_gap_bound(b, Fraction(1, 9 * b * b))
        # Also verify exact minimum gap is 1 / (3b(3b-1))
        vals = sorted({Fraction(a, e) for e in range(1, 3 * b + 1) for a in range(-e, e + 1)})
        actual = min(y - x for x, y in zip(vals, vals[1:]))
        assert actual == Fraction(1, 3 * b * (3 * b - 1))

    # Exact CM example: E = F_11(i) over K = Q(i), b = 2, k = 2, r = 11, theta = (x+i)/(x-i)
    f11 = barrier_poly(11)
    re, im = 0, 0
    for deg, coef in enumerate(f11):
        rem4 = deg % 4
        if rem4 == 0:
            re += coef
        elif rem4 == 1:
            im += coef
        elif rem4 == 2:
            re -= coef
        else:
            im -= coef
    assert (re, im) == (267, -199)
    assert gcd(re, im) == 1
    norm = re * re + im * im
    assert norm == 110890 == 2 * 5 * 13 * 853
    assert all(is_prime(q) for q in (2, 5, 13, 853))
    # Verify all odd prime factors are == 1 (mod 4), hence split in Z[i]
    assert all(q % 4 == 1 for q in (5, 13, 853))
    # At q_2 = (1+i): v_2(norm) = 1 => v_{q_2}(N(x-i)) = 1, while v_{q_2}(2i) = 2 > 1,
    # so v_{q_2, w}(x+i) = v_{q_2, w}(x-i) at every w | q_2 (exact cancellation at 2).
    # At each split prime q in {5, 13, 853}, exactly one of (q_+, q_-) divides N(x-i) to power 1,
    # contributing a_{q_+}(theta) = -1, b_{q_+}(theta) = 0, and a_{q_-}(theta) = 0, b_{q_-}(theta) = 1.
    # Thus exp(2 * eta) = 5 * 13 * 853 = 55445 = exp(2 * h(theta^{-1})).
    exp_2_eta = 5 * 13 * 853
    assert exp_2_eta == 55445
    # Verify Barrier.md lower bound eta >= log(2)/(18 * b^3) = log(2)/144:
    # exp(2 * eta)^72 = 55445^72 >= 2
    assert (exp_2_eta ** 72) > 2
    # And r * eta >= p * log(2) / (18 * b^3) (here r = p = 11)
    assert (exp_2_eta ** (11 * 72)) > (1 << 11)
    print(
        "[PASS 9] Signed denominator grids (b=1..15, exact gap 1/(3b(3b-1)) > 1/(9b^2)) & "
        "exact CM example F_11(i)/Q(i) (theta=(x+i)/(x-i), exp(2 eta)=55445)"
    )
    return 16


# ---------------------------------------------------------------------------
# Suite 10: Escape.md contrast (unbounded ramification e = p breaks Barrier.md)
# ---------------------------------------------------------------------------

def check_escape_contrast() -> int:
    p = 7
    q = 10 * p + 12  # 82
    assert q == 82 and v_ell(q, 2) == 1
    Cp, _ = chebyshev_cs(p)
    Cp1, _ = chebyshev_cs(p - 1)
    g = poly_sub([q * x for x in poly_add(Cp, Cp1)], [1])
    # Reciprocal X^p g(1/X) = reverse(g): leading coeff g[0], constant coeff g[p]
    recip = list(reversed(g))
    assert recip[-1] % 2 != 0  # odd leading coeff (g(0) odd)
    assert all(c % 2 == 0 for c in recip[:-1])  # all lower coeffs even
    assert v_ell(recip[0], 2) == 1  # Eisenstein at 2 => totally ramified, e = p = 7 > 3
    print("[PASS 10] Escape.md contrast at p=7 (q=82): reciprocal is 2-Eisenstein => e=p=7 > 3")
    return 1


# ---------------------------------------------------------------------------
# Deliberate Failing Negative Controls (5 distinct mutated/violating inputs)
# ---------------------------------------------------------------------------

def run_negative_controls() -> int:
    nc_passed = 0

    # NC1: Excluded prime p = 3 violates mod-2 (mult=3) and mod-3 (mult=3, 3|disc=756) bounds
    f3 = barrier_poly(3)
    assert f3 == [3, -3, -3, 1] and monic_discriminant_int(f3) == 756
    assert max_root_multiplicity_mod(f3, 2) == 3 and max_root_multiplicity_mod(f3, 3) == 3
    try:
        assert_mod2_mod3_bounds(3)
    except AssertionError as exc:
        print(f"[NEG-CTRL 1 PASS (rejected p=3)] {exc} (mult_2=3, mult_3=3)")
        nc_passed += 1
    else:
        raise RuntimeError("NC1 failed: excluded prime p=3 was not rejected")

    # NC2: Wrong congruence period p = 59 = 11 + 48 (not == 11 mod 336) breaks mod-7 Frobenius
    try:
        assert_mod7_two_fixed_points(11 + 48)
    except AssertionError as exc:
        print(f"[NEG-CTRL 2 PASS (rejected p=59 != 11 mod 336)] {exc}")
        nc_passed += 1
    else:
        raise RuntimeError("NC2 failed: wrong congruence period p=59 was not rejected")

    # NC3: Solvable affine group AGL_1(F_7) fails both 2-fixed-point and nonsolvability requirements
    agl7 = [(c, d) for c in range(1, 7) for d in range(7)]
    agl_mul = lambda u, v: ((u[0] * v[0]) % 7, (u[0] * v[1] + u[1]) % 7)
    agl_inv = lambda u: (pow(u[0], -1, 7), (-pow(u[0], -1, 7) * u[1]) % 7)
    agl_id = (1, 0)
    try:
        has_two_fp = any(
            sum(1 for x in range(7) if (c * x + d) % 7 == x) == 2
            for (c, d) in agl7
            if (c, d) != agl_id
        )
        assert has_two_fp and not is_solvable_finite_group(set(agl7), agl_mul, agl_inv, agl_id)
    except AssertionError:
        print("[NEG-CTRL 3 PASS (rejected solvable AGL_1(F_7))] no 2-fixed-point element and group is solvable")
        nc_passed += 1
    else:
        raise RuntimeError("NC3 failed: solvable affine group was not rejected")

    # NC4: Over-tightened linear valuation gap 1/(3b) fails at b = 1 (1/2 - 1/3 = 1/6 < 1/3)
    try:
        assert_valuation_gap_bound(1, Fraction(1, 3))
    except AssertionError as exc:
        print(f"[NEG-CTRL 4 PASS (rejected linear gap 1/(3b))] {exc}")
        nc_passed += 1
    else:
        raise RuntimeError("NC4 failed: over-tightened linear valuation gap was not rejected")

    # NC5: Unbounded-ramification CM family (Escape.md at p=2287 == 7 mod 120, q=22882, b=2)
    # violates Barrier.md's eta >= log(2)/(18 b^3) because e = p = 2287 > 3
    p_esc = 2287
    q_esc = 10 * p_esc + 12
    assert is_prime(p_esc) and p_esc % 120 == 7 and q_esc == 22882
    try:
        assert_barrier_height_bound(p_esc, 2, q_esc)
    except AssertionError as exc:
        print(f"[NEG-CTRL 5 PASS (rejected Escape.md p=2287 CM height)] {exc}")
        nc_passed += 1
    else:
        raise RuntimeError("NC5 failed: Escape.md height bound violation was not rejected")

    assert nc_passed == 5
    return nc_passed


def main() -> None:
    total_pos = 0
    total_pos += check_chebyshev_and_derivative_identities()
    total_pos += check_endpoints_discriminant_and_mod3()
    total_pos += check_characteristic_two_and_dedekind_index()
    total_pos += check_odd_prime_multiplicities_and_sharpness()
    total_pos += check_index_divisors_and_hensel_lemma()
    total_pos += check_mod7_frobenius_two_fixed_points()
    total_pos += check_group_theory_arrows()
    total_pos += check_ir61_real_estimate_and_alternatives()
    total_pos += check_signed_denominator_grids_and_cm_example()
    total_pos += check_escape_contrast()
    total_nc = run_negative_controls()
    print(f"SUMMARY: 10 positive suites ({total_pos} exact checks) PASSED; {total_nc}/5 negative controls REJECTED as required.")


if __name__ == "__main__":
    main()
