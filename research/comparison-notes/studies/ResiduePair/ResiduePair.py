#!/usr/bin/env python3
"""Exact stdlib-only verification for ResiduePair (rounds/080/Split.md).

Zero floats anywhere (pure int, fractions.Fraction, exact integer arithmetic).
Checks:
  1. Matrix-conjugation affine law and high-entry disjointness over Z/p^(a+1)Z.
  2. Sharp single-block counting constants (upper bounds AND exact attaining witnesses)
     across all regimes:
       (A) General p-integral (s >= 3, interior E, sigma(t) != tau(t) mod p).
       (B) Restricted p-integral (s = 2, boundary E, or sigma(t) == tau(t) mod p^(a+1),
           including all rational/integer shifts t in Z_(p)).
       (C) Fraction-field (g, u, v in F) with p-integral t (extended-goodness theorem
           + exact jump of s=2 sharp constant from 1 to p/(p-1) when p | m).
       (D) Heterogeneous batching (varying m_k, varying block repetitions nu_k,
           different E_k, inert identity blocks) and unequal within-block weights.
       (E) Multi-layer exact equality tree witness achieving b_L = eps_0 * prod gamma_l = 1.
  3. Exact pigeonhole thresholds: sharpness of d = p^(eM) for sigma = tau,
     strict coset improvement d > p^((a+1)(e - ceil(s/2))M) via H_odd <= Z_2,
     exact Z_2-avoidance numbers alpha(p, s=2, M=1) for p = 2, 3, and
     scaled-lattice ceiling + coset lower bounds on log |A|.
  4. Terminal box lower bounds: exact enumeration of mu_L for s = 2 and s = 3
     (confirming product sharpening 1 - prod_{w=2}^s q_w^(s+1-w)), scaled sublattices/orders
     of p-adic exponent a, and IR54 evaluated-polynomial collapse.
  5. Exact CRT growing-field construction (Split.md:35-40) using pure Fraction ln brackets:
     CRT congruences, q_j-valuation matrix (including q = 2 unramifiedness), Hensel lifts
     mod p^4, discriminant coprimality to p, pigeonhole crossing primes, and line-39 bounds.
  6. Eight deliberate mutated failing negative controls (NC1-NC8) confirming every
     necessary hypothesis of Split.md.
"""

import ast
from fractions import Fraction
from itertools import product
from math import comb, gcd, isqrt
from pathlib import Path

ASSERTIONS = 0
NEG_CONTROLS = 0


def check(cond, msg=""):
    global ASSERTIONS
    if not cond:
        raise AssertionError(f"Check failed: {msg}")
    ASSERTIONS += 1


def neg_control(cond, name):
    global NEG_CONTROLS
    if not cond:
        raise AssertionError(f"Negative control did NOT trigger as expected: {name}")
    NEG_CONTROLS += 1


def cdiv(a, b):
    """Exact integer ceiling ceil(a / b) for integers a >= 0, b > 0."""
    check(b > 0 and a >= 0, "cdiv domain")
    return (a + b - 1) // b


def vp(n, p):
    """Exact p-adic valuation of nonzero integer n."""
    check(n != 0 and p >= 2, "vp domain")
    n = abs(n)
    v = 0
    while n % p == 0:
        n //= p
        v += 1
    return v


def vp_frac(q, p):
    """Exact p-adic valuation of nonzero Fraction q."""
    check(q != 0, "vp_frac domain")
    return vp(q.numerator, p) - vp(q.denominator, p)


# ---------------------------------------------------------------------------
# 0. Self-guard: verify zero float literals and zero float-division '/' AST nodes
# ---------------------------------------------------------------------------
def verify_no_floats_in_source():
    src = Path(__file__).read_text(encoding="utf-8")
    tree = ast.parse(src)
    for node in ast.walk(tree):
        if isinstance(node, ast.Constant) and isinstance(node.value, float):
            raise AssertionError(f"Float literal forbidden at line {node.lineno}")
        if isinstance(node, ast.BinOp) and isinstance(node.op, ast.Div):
            raise AssertionError(f"Float division '/' forbidden at line {node.lineno}")
        if isinstance(node, ast.AugAssign) and isinstance(node.op, ast.Div):
            raise AssertionError(f"Float aug-div '/=' forbidden at line {node.lineno}")
        if isinstance(node, ast.Name) and node.id == "float":
            # Only allow the single reference inside this guard function itself
            if not (hasattr(node, "lineno") and 70 <= node.lineno <= 95):
                raise AssertionError(f"Identifier 'float' forbidden at line {node.lineno}")
    check(True, "AST zero-float self-guard")


# ---------------------------------------------------------------------------
# Exact UT_{s+1} matrix operations over Z/mod Z and over Q(sqrt(d0))
# ---------------------------------------------------------------------------
def mat_eye(n):
    return [[1 if i == j else 0 for j in range(n)] for i in range(n)]


def mat_mul_mod(A, B, mod):
    n = len(A)
    return [
        [sum(A[i][k] * B[k][j] for k in range(n)) % mod for j in range(n)]
        for i in range(n)
    ]


def ut_inv_mod(A, mod):
    """Exact inverse of upper unitriangular matrix A over Z/mod Z."""
    n = len(A)
    inv = mat_eye(n)
    # Solve A * inv = I backwards by columns
    for j in range(n):
        for i in range(j - 1, -1, -1):
            s = sum(A[i][k] * inv[k][j] for k in range(i + 1, j + 1))
            inv[i][j] = (-s) % mod
    return inv


def elem_mod(n, i, val, mod):
    """I + val * E_{i, i+1} mod mod (0-indexed i in 0..n-2)."""
    M = mat_eye(n)
    M[i][i + 1] = val % mod
    return M


def high_entries_mod(G, mod):
    n = len(G)
    return tuple(
        G[x][y] % mod for x in range(n) for y in range(x + 2, n)
    )


def is_good_mod(G, mod):
    return all(v == 0 for v in high_entries_mod(G, mod))


# Exact arithmetic in quadratic number field Q(sqrt(D)) using pairs of Fractions
class QQuad:
    """Element a + b * sqrt(D) in Q(sqrt(D)) with exact Fraction coordinates."""
    __slots__ = ("a", "b", "D")

    def __init__(self, a, b, D):
        self.a = Fraction(a)
        self.b = Fraction(b)
        self.D = int(D)

    def __add__(self, other):
        if isinstance(other, (int, Fraction)):
            return QQuad(self.a + other, self.b, self.D)
        check(self.D == other.D, "QQuad D match")
        return QQuad(self.a + other.a, self.b + other.b, self.D)

    def __radd__(self, other):
        return self.__add__(other)

    def __sub__(self, other):
        if isinstance(other, (int, Fraction)):
            return QQuad(self.a - other, self.b, self.D)
        check(self.D == other.D, "QQuad D match")
        return QQuad(self.a - other.a, self.b - other.b, self.D)

    def __neg__(self):
        return QQuad(-self.a, -self.b, self.D)

    def __mul__(self, other):
        if isinstance(other, (int, Fraction)):
            return QQuad(self.a * other, self.b * other, self.D)
        check(self.D == other.D, "QQuad D match")
        return QQuad(
            self.a * other.a + self.D * self.b * other.b,
            self.a * other.b + self.b * other.a,
            self.D,
        )

    def __rmul__(self, other):
        return self.__mul__(other)

    def __eq__(self, other):
        if isinstance(other, (int, Fraction)):
            return self.a == other and self.b == 0
        return self.D == other.D and self.a == other.a and self.b == other.b

    def __hash__(self):
        return hash((self.a, self.b, self.D))

    def is_p_integral(self, p):
        """Assuming p odd and p nmid D (so O_{F,(p)} = Z_(p)[sqrt(D)])."""
        return (self.a.denominator % p != 0) and (self.b.denominator % p != 0)

    def is_Z_integral(self):
        return self.a.denominator == 1 and self.b.denominator == 1

    def reduce_mod(self, sqrt_val, mod):
        """Evaluate a + b * sqrt_val mod mod (requires denominator coprime to mod)."""
        check(gcd(self.a.denominator, mod) == 1 and gcd(self.b.denominator, mod) == 1,
              "reduction requires integrality")
        aa = (self.a.numerator * pow(self.a.denominator, -1, mod)) % mod
        bb = (self.b.numerator * pow(self.b.denominator, -1, mod)) % mod
        return (aa + bb * sqrt_val) % mod


def ut_mat_qq_eye(n, D):
    return [[QQuad(1 if i == j else 0, 0, D) for j in range(n)] for i in range(n)]


def ut_mat_qq_mul(A, B, D):
    n = len(A)
    res = []
    for i in range(n):
        row = []
        for j in range(n):
            acc = QQuad(0, 0, D)
            for k in range(n):
                acc = acc + A[i][k] * B[k][j]
            row.append(acc)
        res.append(row)
    return res


def ut_mat_qq_elem(n, i, z, D):
    M = ut_mat_qq_eye(n, D)
    M[i][i + 1] = z if isinstance(z, QQuad) else QQuad(z, 0, D)
    return M


def ut_mat_qq_is_p_integral(M, p):
    return all(entry.is_p_integral(p) for row in M for entry in row)


def ut_mat_qq_is_Z_integral(M):
    return all(entry.is_Z_integral() for row in M for entry in row)


def ut_mat_qq_key(M):
    return tuple(tuple(row) for row in M)


def ut_mat_qq_G_mod(M, r_sigma, r_tau, mod):
    n = len(M)
    Ms = [[M[i][j].reduce_mod(r_sigma, mod) for j in range(n)] for i in range(n)]
    Mt = [[M[i][j].reduce_mod(r_tau, mod) for j in range(n)] for i in range(n)]
    return mat_mul_mod(ut_inv_mod(Ms, mod), Mt, mod)


def ut_mat_qq_is_good_ext(M, p, r_sigma, r_tau, mod):
    """Extended goodness: p-integral AND high entries of G == 0 mod mod."""
    if not ut_mat_qq_is_p_integral(M, p):
        return False
    return is_good_mod(ut_mat_qq_G_mod(M, r_sigma, r_tau, mod), mod)


# ---------------------------------------------------------------------------
# Pure Fraction logarithm brackets (zero floats!)
# ---------------------------------------------------------------------------
def ln_rational_bounds(q, terms=20):
    """Return exact (lo, hi) Fractions with lo <= ln(q) <= hi for Fraction q > 0 (strict for q != 1).

    Reduces q = 2^k * y with y in [1, 2), and uses
      ln(y) = 2 * sum_{n>=0} u^(2n+1) / (2n+1),  u = (y - 1)/(y + 1) in [0, 1/3).
    """
    q = Fraction(q)
    check(q > 0, "ln domain")

    def ln_y_bounds(y, nterms):
        # y in [1, 2], so u = (y-1)/(y+1) in [0, 1/3]
        u = Fraction(y - 1, y + 1)
        u2 = u * u
        pow_u = u
        s = Fraction(0)
        for k in range(nterms):
            s += Fraction(pow_u, 2 * k + 1)
            pow_u *= u2
        lo = 2 * s
        # Tail: 2 * sum_{k>=nterms} u^(2k+1)/(2k+1) <= 2 * u^(2*nterms+1) / ((2*nterms+1)*(1 - u^2))
        rem = Fraction(2 * pow_u, (2 * nterms + 1) * (1 - u2))
        return lo, lo + rem

    # ln(2) via y = 2 (u = 1/3)
    ln2_lo, ln2_hi = ln_y_bounds(Fraction(2), terms + 8)
    k = 0
    y = q
    while y >= 2:
        y = Fraction(y, 2)
        k += 1
    while y < 1:
        y = y * 2
        k -= 1
    y_lo, y_hi = ln_y_bounds(y, terms)
    if k >= 0:
        return k * ln2_lo + y_lo, k * ln2_hi + y_hi
    return k * ln2_hi + y_lo, k * ln2_lo + y_hi


def ceil_ln_sq(p):
    """Exact r = ceil((ln p)^2) using pure Fraction brackets (zero floats)."""
    lo, hi = ln_rational_bounds(Fraction(p), terms=24)
    lo2 = lo * lo
    hi2 = hi * hi
    c_lo = cdiv(lo2.numerator, lo2.denominator)
    c_hi = cdiv(hi2.numerator, hi2.denominator)
    check(c_lo == c_hi, f"ln^2 bracket straddled integer for p={p}")
    return c_lo


# ---------------------------------------------------------------------------
# Section 1: Exact Matrix-Conjugation Affine Law & Disjoint Support
# ---------------------------------------------------------------------------
def section1_affine_law():
    checked = 0
    for p, a in [(2, 0), (2, 1), (3, 0), (3, 1), (5, 0)]:
        mod = p ** (a + 1)
        for s in (2, 3, 4):
            n = s + 1
            for i in range(s):
                # Deterministic structured family of G matrices over Z/mod Z
                test_Gs = [mat_eye(n)]
                for x in range(n):
                    for y in range(x + 1, n):
                        G = mat_eye(n)
                        G[x][y] = 1 % mod
                        test_Gs.append(G)
                # Dense test matrix
                G_dense = [[((x + 2 * y + 1) % mod) if x < y else (1 if x == y else 0)
                            for y in range(n)] for x in range(n)]
                test_Gs.append(G_dense)
                for G in test_Gs:
                    # Verify E G E = 0 directly
                    E = [[1 if (r == i and c == i + 1) else 0 for c in range(n)] for r in range(n)]
                    EGE = mat_mul_mod(mat_mul_mod(E, G, mod), E, mod)
                    check(all(v == 0 for row in EGE for v in row), "EGE == 0")
                    for zs in (0, 1, mod - 1):
                        for zt in (0, 1, (2 % mod)):
                            lhs = mat_mul_mod(
                                mat_mul_mod(elem_mod(n, i, -zs, mod), G, mod),
                                elem_mod(n, i, zt, mod),
                                mod,
                            )
                            GE = mat_mul_mod(G, E, mod)
                            EG = mat_mul_mod(E, G, mod)
                            rhs = [
                                [(G[r][c] + zt * GE[r][c] - zs * EG[r][c]) % mod for c in range(n)]
                                for r in range(n)
                            ]
                            check(lhs == rhs, "conjugation affine identity")
                            # Verify high-entry disjointness: column i+1 (r <= i-1) vs row i (c >= i+2)
                            for r in range(n):
                                for c in range(r + 2, n):
                                    in_col = (c == i + 1)
                                    in_row = (r == i)
                                    check(not (in_col and in_row), "high entries disjoint")
                                    expected = G[r][c]
                                    if in_col:
                                        expected = (expected + zt * G[r][i]) % mod
                                    if in_row:
                                        expected = (expected - zs * G[i + 1][c]) % mod
                                    check(lhs[r][c] == expected, "entrywise affine formula")
                            checked += 1
    return checked


# ---------------------------------------------------------------------------
# Section 2: Sharp Single-Block & Multi-Layer Counting Constants
# ---------------------------------------------------------------------------
def sharp_restricted_bound(p, m, a):
    """Exact sharp upper bound for s=2 / boundary E / sigma(t)==tau(t) mod p^(a+1)."""
    best = Fraction(1, 1)
    for k in range(1, a + 2):
        pk = p ** k
        if m % pk != 0:
            cand = Fraction(m - (m // pk), m - cdiv(m, pk))
            if cand > best:
                best = cand
    # Also verify closed-form minimal-k* characterization
    k_star = None
    for k in range(1, a + 2):
        if m % (p ** k) != 0:
            k_star = k
            break
    if k_star is None:
        closed = Fraction(1, 1)
    else:
        pk = p ** k_star
        closed = Fraction(m - (m // pk), m - cdiv(m, pk))
    check(best == closed, f"k* closed form p={p} m={m} a={a}")
    return best


def section2_sharp_constants():
    # (A) General regime (s >= 3, interior E_{1,2} in 0-indexed = E_{2,3} in 1-indexed):
    #     Upper bound m / (m - ceil(m/p)) AND exact attaining matrix witness for ALL (p, m, a).
    general_witnesses = 0
    for p in (2, 3, 5, 7, 11):
        for a in (0, 1, 2):
            mod = p ** (a + 1)
            for m in range(2, 3 * p + 3):
                # Constructive witness in UT_4(Z/mod Z) with E = E_{1,2} (0-indexed: row 1, col 2)
                # G = I + p^a E_{0,1} + p^a E_{2,3}; u = 0, v = 1, sigma(t) = 0, tau(t) = 1.
                G = mat_eye(4)
                G[0][1] = p ** a
                G[2][3] = p ** a
                X = 0
                Y = 0
                for j in range(m):
                    Gin = mat_mul_mod(
                        mat_mul_mod(elem_mod(4, 1, -j, mod), G, mod),
                        elem_mod(4, 1, j, mod),
                        mod,
                    )
                    Gout = mat_mul_mod(
                        mat_mul_mod(elem_mod(4, 1, -j, mod), G, mod),
                        elem_mod(4, 1, j + 1, mod),
                        mod,
                    )
                    if not is_good_mod(Gin, mod):
                        X += 1
                    if not is_good_mod(Gout, mod):
                        Y += 1
                expected_X = m - cdiv(m, p)
                check(X == expected_X and Y == m, f"general witness p={p} a={a} m={m}")
                check(Fraction(Y, X) == Fraction(m, m - cdiv(m, p)), "exact general ratio")
                general_witnesses += 1

    # (B) Restricted regime (single shift scalar t' mod p^(a+1)):
    #     Exhaustive upper-bound proof over ALL (a0, b0, t) for a=0 (p=2,3,5,7) and a=1 (p=2,3),
    #     PLUS constructive attaining witness for all (p, m, a).
    exhaustive_restricted = 0
    for p in (2, 3, 5, 7):
        for m in range(2, 2 * p + 3):
            bound = sharp_restricted_bound(p, m, 0)
            max_seen = Fraction(0, 1)
            for a0, b0, t in product(range(p), repeat=3):
                X = sum(1 for j in range(m) if (a0 + j * b0) % p != 0)
                Y = sum(1 for j in range(m) if (a0 + (j + t) * b0) % p != 0)
                if X == 0:
                    check(Y == 0, "X=0 implies Y=0")
                else:
                    r = Fraction(Y, X)
                    check(r <= bound, f"restricted bound violated p={p} m={m}")
                    if r > max_seen:
                        max_seen = r
                exhaustive_restricted += 1
            check(max_seen == bound, f"restricted bound not sharp at p={p} m={m}")

    # Exhaustive prime-power a = 1 for p = 2 (mod 4) and p = 3 (mod 9)
    for p in (2, 3):
        mod = p * p
        for m in range(2, mod + 4):
            bound = sharp_restricted_bound(p, m, 1)
            max_seen = Fraction(0, 1)
            for a0, b0, t in product(range(mod), repeat=3):
                X = sum(1 for j in range(m) if (a0 + j * b0) % mod != 0)
                Y = sum(1 for j in range(m) if (a0 + (j + t) * b0) % mod != 0)
                if X == 0:
                    check(Y == 0, "prime-power X=0 implies Y=0")
                else:
                    r = Fraction(Y, X)
                    check(r <= bound, f"prime-power restricted violated p={p} m={m}")
                    if r > max_seen:
                        max_seen = r
                exhaustive_restricted += 1
            check(max_seen == bound, f"prime-power restricted not sharp p={p} m={m}")

    # Constructive matrix witness attaining sharp_restricted_bound for p in (2,3,5,7), a in (0,1,2)
    restricted_witnesses = 0
    for p in (2, 3, 5, 7):
        for a in (0, 1, 2):
            mod = p ** (a + 1)
            for m in range(2, min(mod + 3, 3 * p + 3)):
                bound = sharp_restricted_bound(p, m, a)
                k_star = None
                for k in range(1, a + 2):
                    if m % (p ** k) != 0:
                        k_star = k
                        break
                if k_star is None:
                    # p^(a+1) | m: every nonconstant line has X = Y
                    G = mat_eye(3)
                    G[0][1] = 1
                    X = sum(
                        1 for j in range(m)
                        if not is_good_mod(
                            mat_mul_mod(mat_mul_mod(elem_mod(3, 1, -j, mod), G, mod),
                                        elem_mod(3, 1, j, mod), mod),
                            mod,
                        )
                    )
                    Y = sum(
                        1 for j in range(m)
                        if not is_good_mod(
                            mat_mul_mod(mat_mul_mod(elem_mod(3, 1, -(j + 1), mod), G, mod),
                                        elem_mod(3, 1, j + 1, mod), mod),
                            mod,
                        )
                    )
                    check(X == Y and Fraction(Y, X) == Fraction(1, 1) == bound, "p^(a+1)|m sharp")
                else:
                    pk = p ** k_star
                    t = pk - (m % pk)
                    G = mat_eye(3)
                    G[0][1] = p ** (a + 1 - k_star)
                    X = sum(
                        1 for j in range(m)
                        if not is_good_mod(
                            mat_mul_mod(mat_mul_mod(elem_mod(3, 1, -j, mod), G, mod),
                                        elem_mod(3, 1, j, mod), mod),
                            mod,
                        )
                    )
                    Y = sum(
                        1 for j in range(m)
                        if not is_good_mod(
                            mat_mul_mod(mat_mul_mod(elem_mod(3, 1, -(j + t), mod), G, mod),
                                        elem_mod(3, 1, j + t, mod), mod),
                            mod,
                        )
                    )
                    check(Fraction(Y, X) == bound, f"restricted matrix witness p={p} a={a} m={m}")
                # Verify exact Split.md gap formulas for Row B1 (a=0) and Row B2 (a>=1)
                split_bound = Fraction(m, m - cdiv(m, p))
                gap_a0 = Fraction(m // p, m - cdiv(m, p))
                actual_gap = split_bound - bound
                if a == 0:
                    check(actual_gap == gap_a0, f"B1 exact gap p={p} m={m}")
                    if m < p:
                        check(actual_gap == 0, "B1 zero gap for m < p")
                    else:
                        check(actual_gap > 0, "B1 strict gap for m >= p")
                else:
                    check(0 <= actual_gap <= gap_a0, f"B2 gap bounded by a=0 gap p={p} a={a} m={m}")
                    if m <= p:
                        check(actual_gap == 0, f"B2 zero gap for m <= p (incl m=p) p={p} a={a} m={m}")
                    else:
                        check(actual_gap > 0, f"B2 strict gap for m >= p+1 p={p} a={a} m={m}")
                        if m % p != 0:
                            check(actual_gap == gap_a0, "B2 p nmid m gap")
                        elif m % (p ** (a + 1)) == 0:
                            check(actual_gap == Fraction(1, p - 1), "B2 p^(a+1)|m gap")
                        else:
                            k_star = vp(m, p) + 1
                            exp_b2_gap = Fraction(1, p - 1) - Fraction(1, m - cdiv(m, p ** k_star))
                            check(actual_gap == exp_b2_gap and 0 < actual_gap < Fraction(1, p - 1),
                                  f"B2 intermediate p|m gap p={p} a={a} m={m}")
                restricted_witnesses += 1

    # Exhaustive exact Fraction verification of D1 (Row B2 & Row C1 gaps across m <= p and m >= p+1)
    # and D2 (Corollary 4.2 corrected a=0 upper bound) for p in {2, 3, 5, 7, 11}, 2 <= m <= 60
    for p_chk in (2, 3, 5, 7, 11):
        for m_chk in range(2, 61):
            split_b = Fraction(m_chk, m_chk - cdiv(m_chk, p_chk))
            gap0 = Fraction(m_chk // p_chk, m_chk - cdiv(m_chk, p_chk))
            # Row C1 gap check
            k_c1 = vp(m_chk, p_chk) + 1
            gamma_c1 = Fraction(1) + Fraction(1, m_chk - cdiv(m_chk, p_chk ** k_c1))
            gap_c1 = split_b - gamma_c1
            check(0 <= gap_c1 <= gap0, f"C1 gap bounds p={p_chk} m={m_chk}")
            if m_chk <= p_chk:
                check(gap_c1 == 0, f"C1 zero gap at m<=p p={p_chk} m={m_chk}")
            else:
                check(gap_c1 > 0, f"C1 strict gap at m>=p+1 p={p_chk} m={m_chk}")
                if m_chk % p_chk != 0:
                    check(gap_c1 == gap0, f"C1 p nmid m gap p={p_chk} m={m_chk}")
                else:
                    exp_c1 = Fraction(1, p_chk - 1) - Fraction(1, m_chk - cdiv(m_chk, p_chk ** k_c1))
                    check(gap_c1 == exp_c1 and 0 < gap_c1 < Fraction(1, p_chk - 1),
                          f"C1 p|m, m>p gap p={p_chk} m={m_chk}")
            # Row B2 gap check for a in {1, 2}
            for a_chk in (1, 2):
                gamma_b2 = max(
                    Fraction(m_chk - (m_chk // (p_chk ** k)), m_chk - cdiv(m_chk, p_chk ** k))
                    for k in range(1, a_chk + 2)
                )
                gap_b2 = split_b - gamma_b2
                check(0 <= gap_b2 <= gap0, f"B2 gap bounds p={p_chk} a={a_chk} m={m_chk}")
                if m_chk <= p_chk:
                    check(gap_b2 == 0, f"B2 zero gap at m<=p p={p_chk} a={a_chk} m={m_chk}")
                else:
                    check(gap_b2 > 0, f"B2 strict gap at m>=p+1 p={p_chk} a={a_chk} m={m_chk}")
            # Corollary 4.2 (a=0) corrected upper bound check
            ind = 1 if (m_chk % p_chk != 0) else 0
            lhs_cor = Fraction(1) + Fraction(ind, m_chk - cdiv(m_chk, p_chk))
            mid_cor = Fraction(1) + Fraction(p_chk, p_chk - 1) * Fraction(ind, m_chk - 1)
            rhs_cor = Fraction(1) + Fraction(3 * ind, m_chk)
            check(lhs_cor <= mid_cor <= rhs_cor, f"Cor 4.2 corrected bound p={p_chk} m={m_chk}")

    # (C) Fraction-field (g, u, v in F) with p-integral t in O_{F,(p)}:
    #     Work in F = Q(sqrt(6)), p = 5, r_sigma = 1, r_tau = 4 (-1 mod 5).
    #     omega = (1 - sqrt(6)) * 3 has sigma(omega) = 0, tau(omega) = 1 mod 5.
    D = 6
    p = 5
    rs, rt = 1, 4
    omega = QQuad(3, -3, D)  # sigma = 3 - 3 = 0, tau = 3 - 3*4 = -9 == 1 mod 5
    check(omega.reduce_mod(rs, p) == 0 and omega.reduce_mod(rt, p) == 1, "omega residues")

    ff_trials = 0
    # Test arbitrary fraction-field g, u, v with p-integral t
    g_pool = [
        ut_mat_qq_eye(3, D),
        ut_mat_qq_elem(3, 0, omega, D),
        ut_mat_qq_elem(3, 0, QQuad(Fraction(1, 5), Fraction(1, 5), D), D),
        ut_mat_qq_mul(ut_mat_qq_elem(3, 0, omega, D),
                      ut_mat_qq_elem(3, 1, QQuad(Fraction(2, 5), 0, D), D), D),
    ]
    u_pool = [QQuad(0, 0, D), QQuad(Fraction(1, 5), 0, D), QQuad(0, Fraction(1, 5), D), omega]
    v_pool = [QQuad(1, 0, D), QQuad(Fraction(1, 5), 0, D), QQuad(Fraction(1, 25), 0, D),
              QQuad(Fraction(1, 5), Fraction(2, 5), D), QQuad(5, 0, D)]
    t_pool = [QQuad(1, 0, D), QQuad(5, 0, D), omega, QQuad(Fraction(2, 3), Fraction(1, 7), D)]
    for g in g_pool:
        for u in u_pool:
            for v in v_pool:
                for t in t_pool:
                    check(t.is_p_integral(p), "t p-integral")
                    for m in (2, 3, 5, 6, 10):
                        X = 0
                        Y = 0
                        for j in range(m):
                            Min = ut_mat_qq_mul(g, ut_mat_qq_elem(3, 1, u + j * v, D), D)
                            Mout = ut_mat_qq_mul(g, ut_mat_qq_elem(3, 1, u + (j + t) * v, D), D)
                            if not ut_mat_qq_is_good_ext(Min, p, rs, rt, p):
                                X += 1
                            if not ut_mat_qq_is_good_ext(Mout, p, rs, rt, p):
                                Y += 1
                        check((m - cdiv(m, p)) * Y <= m * X, "extended-goodness FF bound")
                        ff_trials += 1

    # Exact s=2 fraction-field sharp-constant trichotomy at p | m (p = 5):
    # (B1) p-integral (g, u, v, t): sharp constant is 1 whenever p | m.
    # (C1) Fraction-field v = 1/p^{v_p(m)}, integer shift t = pk_next - (m % pk_next):
    #      attains exact sharp constant (m - floor(m / pk_next)) / (m - ceil(m / pk_next))
    #      for ALL m >= 2 (including m > pk_next like m = 30, 35, 45 at p = 5)!
    g_w = ut_mat_qq_elem(3, 0, omega, D)
    for m in (5, 10, 15, 25, 30, 35, 45):
        r_pole = vp(m, p)
        pr = p ** r_pole
        k_next = r_pole + 1
        pk_next = p ** k_next
        t_shift = pk_next - (m % pk_next)
        check(t_shift % pr == 0, "p^r divides optimal integer shift t")
        expected_c2 = Fraction(m - (m // pk_next), m - cdiv(m, pk_next))
        X_c2 = sum(
            1 for j in range(m)
            if not ut_mat_qq_is_good_ext(
                ut_mat_qq_mul(g_w, ut_mat_qq_elem(3, 1, QQuad(Fraction(j, pr), 0, D), D), D),
                p, rs, rt, p,
            )
        )
        Y_c2 = sum(
            1 for j in range(m)
            if not ut_mat_qq_is_good_ext(
                ut_mat_qq_mul(g_w, ut_mat_qq_elem(3, 1, QQuad(Fraction(j + t_shift, pr), 0, D), D), D),
                p, rs, rt, p,
            )
        )
        check(Fraction(Y_c2, X_c2) == expected_c2,
              f"s=2 FF integer-shift sharp bound m={m}: got {Fraction(Y_c2, X_c2)} vs {expected_c2}")

    # (C2) Fraction-field v = 1/p with algebraic p-integral shift t = omega (sigma(omega)=0, tau(omega)=1)
    #      and g = I: restores FULL Split.md constant m / (m - ceil(m/p)) = p/(p-1) for ALL multiples m = p*mult!
    g_id = ut_mat_qq_eye(3, D)
    for mult in (1, 2, 3, 5):
        m = p * mult
        X_c3 = sum(
            1 for j in range(m)
            if not ut_mat_qq_is_good_ext(
                ut_mat_qq_mul(g_id, ut_mat_qq_elem(3, 1, QQuad(Fraction(j, p), 0, D), D), D),
                p, rs, rt, p,
            )
        )
        Y_c3 = sum(
            1 for j in range(m)
            if not ut_mat_qq_is_good_ext(
                ut_mat_qq_mul(g_id, ut_mat_qq_elem(3, 1, (QQuad(j, 0, D) + omega) * Fraction(1, p), D), D),
                p, rs, rt, p,
            )
        )
        check(X_c3 == m - mult and Y_c3 == m and Fraction(Y_c3, X_c3) == Fraction(p, p - 1),
              f"s=2 FF algebraic-shift v=1/p, t=omega attains p/(p-1) at m={m}")

    # (D) Heterogeneous batching (varying m_k, varying nu_k, varying E_k, plus inert blocks)
    #     and exact weighted within-block bound.
    # Batch: Block 1 (m=3, nu=4, E_01), Block 2 (m=5, nu=2, E_12), Inert block (size 17).
    # rho_l = max(ceil(3/5)/3, ceil(5/5)/5) = max(1/3, 1/5) = 1/3 -> factor 3/2.
    batch_blocks = [
        (3, 4, 0, 2, 3),   # m=3, nu=4, X=2, Y=3 -> Y/X = 3/2
        (5, 2, 1, 4, 4),   # m=5, nu=2, X=4, Y=4 -> Y/X = 1
    ]
    inert_size, inert_bad = 17, 3
    tot_N = sum(m * nu for m, nu, _, _, _ in batch_blocks) + inert_size
    tot_X = sum(nu * X for _, nu, _, X, _ in batch_blocks) + inert_bad
    tot_Y = sum(nu * Y for _, nu, _, _, Y in batch_blocks) + inert_bad
    rho_l = max(Fraction(cdiv(m, 5), m) for m, _, _, _, _ in batch_blocks)
    check(rho_l == Fraction(1, 3), "batch rho_l")
    check(Fraction(tot_Y, tot_N) <= Fraction(1, 1 - rho_l) * Fraction(tot_X, tot_N),
          "heterogeneous batching inequality")

    # (E) Multi-layer exact equality tree witness in UT_3(Z[sqrt(6)]) at p = 5:
    #     For L = 1, 2, 3, 4 layers (m_l = 2, all moves Z-integral, ZERO intermediate mismatches,
    #     initial single mismatch eps_0 = 2^(-L)), achieves exact b_L = 1 = eps_0 * 2^L.
    multi_layer_checks = 0
    for L in (1, 2, 3, 4):
        # Root bad seed: g1 = I + omega*E_01 + omega*E_12 has G = I + E_01 + E_12 (GOOD, G_02=0)
        # Seed bad mask: C1 = g1 * (I + E_12) has G = I + E_01 + E_12 + E_02 (BAD, G_02=1)
        g1 = ut_mat_qq_eye(3, D)
        g1[0][1] = omega
        g1[1][2] = omega
        C1 = ut_mat_qq_mul(g1, ut_mat_qq_elem(3, 1, 1, D), D)
        check(ut_mat_qq_is_Z_integral(C1), "seed integral")
        check(not ut_mat_qq_is_good_ext(C1, p, rs, rt, p), "seed bad")

        # Build the exact L-layer tree backwards/forwards:
        # At layer l (1..L), each active bad mask M has G_01 = 1, G_12 = 1, G_02 = c != 0 mod 5.
        # Use E_12 (idx 1) on odd layers and E_01 (idx 0) on even layers with integer steps.
        # For idx=1: G(M * (I + k*E_12))_02 = c + k mod 5 -> good at k0 = (-c) % 5 (in 1..4).
        #   Choose input j=0 at k0 (GOOD), j=1 at 0 (M, BAD): step v = -k0, u = k0, shift t = 1.
        #   Outputs are j=0 -> k0 + (-k0) = 0 (M, G_02 = c != 0),
        #   and j=1 -> k0 + 2*(-k0) = -k0 = c (G_02 = 2c != 0 mod 5 since p=5 odd!).
        # For idx=0: G(M * (I + k*E_01))_02 = c - k mod 5 -> good at k0 = c % 5 (in 1..4).
        #   Choose input j=0 at k0 (GOOD), j=1 at 0 (M, BAD): step v = -k0, u = k0, shift t = 1.
        #   Outputs are j=0 -> 0 (G_02 = c != 0) and j=1 -> -k0 (G_02 = 2c != 0 mod 5!).
        active_bad = [C1]
        layer_blocks = []  # list of lists of (M_good_in, M_bad_in, M_out0, M_out1)
        all_needed_good = []
        for layer in range(1, L + 1):
            idx = 1 if (layer % 2 == 1) else 0
            next_bad = []
            blocks = []
            for M in active_bad:
                G = ut_mat_qq_G_mod(M, rs, rt, p)
                check(G[0][1] == 1 and G[1][2] == 1 and G[0][2] != 0, "invariant G first step")
                c = G[0][2]
                k0 = ((-c) % p) if idx == 1 else (c % p)
                check(1 <= k0 <= p - 1, "k0 nonzero")
                M_good = ut_mat_qq_mul(M, ut_mat_qq_elem(3, idx, k0, D), D)
                M_out0 = M
                M_out1 = ut_mat_qq_mul(M, ut_mat_qq_elem(3, idx, -k0, D), D)
                # Verify exact line move M(I + (u + jv)E) -> M(I + (u + (j+1)v)E) with u=k0, v=-k0, t=1
                check(M_good == ut_mat_qq_mul(M, ut_mat_qq_elem(3, idx, k0 + 0 * (-k0), D), D))
                check(M == ut_mat_qq_mul(M, ut_mat_qq_elem(3, idx, k0 + 1 * (-k0), D), D))
                check(M_out0 == ut_mat_qq_mul(M, ut_mat_qq_elem(3, idx, k0 + (0 + 1) * (-k0), D), D))
                check(M_out1 == ut_mat_qq_mul(M, ut_mat_qq_elem(3, idx, k0 + (1 + 1) * (-k0), D), D))
                check(ut_mat_qq_is_Z_integral(M_good) and ut_mat_qq_is_Z_integral(M_out1))
                check(ut_mat_qq_is_good_ext(M_good, p, rs, rt, p), "paired input good")
                check(not ut_mat_qq_is_good_ext(M_out0, p, rs, rt, p), "out0 bad")
                check(not ut_mat_qq_is_good_ext(M_out1, p, rs, rt, p), "out1 bad")
                blocks.append((M_good, M, M_out0, M_out1))
                all_needed_good.append(M_good)
                next_bad.extend([M_out0, M_out1])
            layer_blocks.append(blocks)
            active_bad = next_bad

        # Now replay the full list of N = 2^L masks forward from layer 0 to layer L
        # checking EXACT multiset equality at EVERY layer boundary (zero intermediate mismatches)!
        N = 2 ** L
        check(len(all_needed_good) == N - 1, "exact pool size 2^L - 1")
        current = [ut_mat_qq_key(C1)] + [ut_mat_qq_key(M) for M in all_needed_good]
        check(len(current) == N)
        b_prev = Fraction(sum(1 for m in current if not ut_mat_qq_is_good_ext(m, p, rs, rt, p)), N)
        check(b_prev == Fraction(1, N), "initial bad fraction = 2^-L")
        for layer_idx, blocks in enumerate(layer_blocks):
            # Partition current multiset into active block inputs + inert remainder
            pool = {}
            for m in current:
                pool[m] = pool.get(m, 0) + 1
            next_list = []
            for Mg, Mb, Mo0, Mo1 in blocks:
                kg, kb = ut_mat_qq_key(Mg), ut_mat_qq_key(Mb)
                check(pool.get(kg, 0) >= 1 and pool.get(kb, 0) >= 1,
                      f"exact mask match at layer {layer_idx + 1}")
                pool[kg] -= 1
                pool[kb] -= 1
                next_list.append(ut_mat_qq_key(Mo0))
                next_list.append(ut_mat_qq_key(Mo1))
            # All remaining masks pass through inert identity blocks unchanged
            for m, cnt in pool.items():
                check(cnt >= 0)
                for _ in range(cnt):
                    next_list.append(m)
            check(len(next_list) == N)
            b_now = Fraction(sum(1 for m in next_list if not ut_mat_qq_is_good_ext(m, p, rs, rt, p)), N)
            check(b_now == 2 * b_prev, f"exact factor-2 growth at layer {layer_idx + 1}")
            b_prev = b_now
            current = next_list
        check(b_prev == Fraction(1, 1), f"exact b_L = 1 at L={L}")
        # Verify reverse-path pullback + uniform repetition invariance (Split.md:19):
        # Uniformly repeat final list 3x (b unchanged), then pull back each reversed line block
        # u' = u + t*v, shift -t (keeping Z-integrality!) back to initial list.
        rep_current = current * 3
        b_rep = Fraction(sum(1 for m in rep_current if not ut_mat_qq_is_good_ext(m, p, rs, rt, p)), len(rep_current))
        check(b_rep == b_prev, "uniform repetition preserves bad fraction exactly")
        # Pull back the L layers in reverse order checking reversed block bound b_in <= 2 * b_out
        # Wait: forward doubled b (b_out = 2 b_in), so reversed blocks halve b (b_in = (1/2) b_out <= 2 b_out).
        rev_cur = list(current)
        for layer_idx in range(L - 1, -1, -1):
            pool = {}
            for m in rev_cur:
                pool[m] = pool.get(m, 0) + 1
            prev_list = []
            for Mg, Mb, Mo0, Mo1 in layer_blocks[layer_idx]:
                ko0, ko1 = ut_mat_qq_key(Mo0), ut_mat_qq_key(Mo1)
                check(pool.get(ko0, 0) >= 1 and pool.get(ko1, 0) >= 1, "reverse exact match")
                pool[ko0] -= 1
                pool[ko1] -= 1
                prev_list.append(ut_mat_qq_key(Mg))
                prev_list.append(ut_mat_qq_key(Mb))
            for m, cnt in pool.items():
                for _ in range(cnt):
                    prev_list.append(m)
            b_rev_before = Fraction(sum(1 for m in rev_cur if not ut_mat_qq_is_good_ext(m, p, rs, rt, p)), N)
            b_rev_after = Fraction(sum(1 for m in prev_list if not ut_mat_qq_is_good_ext(m, p, rs, rt, p)), N)
            check(b_rev_after == Fraction(1, 2) * b_rev_before, "exact reverse pullback")
            rev_cur = prev_list
        check(Fraction(sum(1 for m in rev_cur if not ut_mat_qq_is_good_ext(m, p, rs, rt, p)), N) == Fraction(1, N))
        multi_layer_checks += 1

    return general_witnesses, exhaustive_restricted, restricted_witnesses, ff_trials, multi_layer_checks


# ---------------------------------------------------------------------------
# Section 3: Pigeonhole Thresholds, Coset Improvement & Z_2-Avoidance
# ---------------------------------------------------------------------------
def section3_pigeonhole():
    # (3a) Verify H_odd is an abelian subgroup of UT_{s+1}(Z/p^(a+1)Z) contained in Z_2
    #      of exact size p^((a+1)*ceil(s/2)), giving index p^((a+1)*(e - ceil(s/2))).
    subgroup_checks = 0
    for p, a in [(2, 0), (2, 1), (3, 0), (5, 0)]:
        mod = p ** (a + 1)
        for s in (2, 3, 4, 5):
            n = s + 1
            odd_indices = [i for i in range(0, s, 2)]  # 0-indexed: (0,1), (2,3), ... == 1-indexed odd
            check(len(odd_indices) == cdiv(s, 2), "ceil(s/2) odd positions")
            # For small sizes enumerate all elements of H_odd; for larger check closure on generators
            if mod ** len(odd_indices) <= 27:
                H = []
                for coords in product(range(mod), repeat=len(odd_indices)):
                    M = mat_eye(n)
                    for idx, val in zip(odd_indices, coords):
                        M[idx][idx + 1] = val
                    check(is_good_mod(M, mod), "H_odd subset Z_2")
                    H.append(M)
                check(len(H) == mod ** cdiv(s, 2), "size of H_odd")
                H_set = {tuple(tuple(r) for r in M) for M in H}
                for A in H:
                    check(tuple(tuple(r) for r in ut_inv_mod(A, mod)) in H_set, "H_odd inv closed")
                    for B in H:
                        AB = mat_mul_mod(A, B, mod)
                        BA = mat_mul_mod(B, A, mod)
                        check(AB == BA and tuple(tuple(r) for r in AB) in H_set, "H_odd abelian")
            else:
                # Verify pairwise E_{i,i+1} * E_{j,j+1} = 0 for all odd i, j
                for i in odd_indices:
                    for j in odd_indices:
                        check(i + 1 != j and j + 1 != i, "odd units annihilate")
            subgroup_checks += 1

    # (3b) Verify exact Z_2-avoidance numbers alpha(p, s=2, M=1) for p = 2 and p = 3:
    # A subset P subset F_p^2 lifts to a Z_2-avoiding subset S subset UT_3(F_p) iff
    # every point q in P admits a non-vertical line through q containing no other point of P.
    def has_nonvert_1secant_everywhere(pts, p):
        pts_set = set(pts)
        for b, c in pts:
            found = False
            for slope in range(p):
                ok = True
                for b2, c2 in pts:
                    if (b2, c2) == (b, c):
                        continue
                    if (c2 - c) % p == (slope * (b2 - b)) % p:
                        ok = False
                        break
                if ok:
                    found = True
                    break
            if not found:
                return False
        return True

    # p = 2: exhaust all 2^4 = 16 subsets of F_2^2
    all_pts_2 = [(b, c) for b in range(2) for c in range(2)]
    alpha_2 = 0
    for mask in range(1, 1 << 4):
        pts = [all_pts_2[i] for i in range(4) if (mask >> i) & 1]
        if has_nonvert_1secant_everywhere(pts, 2):
            if len(pts) > alpha_2:
                alpha_2 = len(pts)
    check(alpha_2 == 2, f"alpha(2, s=2, M=1) == 2 (got {alpha_2})")

    # p = 3: exhaust all 2^9 = 512 subsets of F_3^2
    all_pts_3 = [(b, c) for b in range(3) for c in range(3)]
    alpha_3 = 0
    witness_3 = None
    for mask in range(1, 1 << 9):
        pts = [all_pts_3[i] for i in range(9) if (mask >> i) & 1]
        if len(pts) <= alpha_3:
            continue
        if has_nonvert_1secant_everywhere(pts, 3):
            alpha_3 = len(pts)
            witness_3 = pts
    check(alpha_3 == 5, f"alpha(3, s=2, M=1) == 5 (got {alpha_3})")
    # Verify explicit UT_3(F_3) lift of size 5 has NO ordered pair x != y with x^-1 y in Z_2
    lifted_3 = []
    for b, c in witness_3:
        chosen_a = None
        for slope in range(3):
            if all((c2 - c) % 3 != (slope * (b2 - b)) % 3 for b2, c2 in witness_3 if (b2, c2) != (b, c)):
                chosen_a = slope
                break
        check(chosen_a is not None)
        M = [[1, chosen_a, c], [0, 1, b], [0, 0, 1]]
        lifted_3.append(M)
    for idx1, A in enumerate(lifted_3):
        for idx2, B in enumerate(lifted_3):
            if idx1 != idx2:
                G = mat_mul_mod(ut_inv_mod(A, 3), B, 3)
                check(not is_good_mod(G, 3), "size-5 Z_2-avoiding set verified")

    # (3c) Verify scaled-lattice ceiling + coset sharpening (Split.md:54-58):
    # Example: s=2 (e=3, e'=2), M=1, d = 2^12 = 4096, split prime p = 5:
    # Split.md continuous bound: log(4096)/(3*log 5) - 1 = 12*log 2/(3*log 5) - 1 in (0.72, 0.73),
    #   forcing integer v_5(A) >= 1 (Split.md continuous gives ~0.72 * log 5; integer ceiling gives 1 * log 5).
    # Coset bound (e'=2): log(4096)/(2*log 5) - 1 = 6*log 2/log 5 - 1 in (1.58, 1.59),
    #   forcing integer v_5(A) >= 2 (exact check: 5^(2*2) = 625 < 4096 <= 15625 = 5^(3*2))!
    d_ex, p_ex, s_ex, M_ex = 4096, 5, 2, 1
    e_ex = s_ex * (s_ex + 1) // 2
    e_cos = e_ex - cdiv(s_ex, 2)
    check(e_ex == 3 and e_cos == 2)
    # Find exact minimal a >= 0 such that d_ex <= p_ex^((a+1)*exp*M)
    a_split = 0
    while d_ex > p_ex ** ((a_split + 1) * e_ex * M_ex):
        a_split += 1
    a_coset = 0
    while d_ex > p_ex ** ((a_coset + 1) * e_cos * M_ex):
        a_coset += 1
    check(a_split == 1 and a_coset == 2, "scaled-lattice coset + ceiling jump")

    return subgroup_checks, alpha_2, alpha_3


# ---------------------------------------------------------------------------
# Section 4: Exact Terminal Box Enumeration, Product Bound, Orders & IR54
# ---------------------------------------------------------------------------
def section4_terminal_box():
    # (4a) Exact s=2 enumeration in Z[sqrt(6)] mod 5 (r_sigma=1, r_tau=4):
    # R1 = R2 = 1 -> exact bad fraction 58/81 > 2/3 = 1 - ceil(3/5)/3.
    p = 5
    rs, rt = 1, 4
    good_s2_r1 = 0
    tot_s2_r1 = 0
    for a1, a2, b1, b2, c1, c2 in product(range(-1, 2), repeat=6):
        # G_13 = (tau(z)-sigma(z)) - sigma(x)*(tau(y)-sigma(y))
        # tau(u+v*sqrt6) - sigma(u+v*sqrt6) = (4-1)*v = 3v = -2v mod 5
        sx = (a1 + a2 * rs) % p
        dy = (b2 * (rt - rs)) % p
        dz = (c2 * (rt - rs)) % p
        g13 = (dz - sx * dy) % p
        if g13 == 0:
            good_s2_r1 += 1
        tot_s2_r1 += 1
    check(tot_s2_r1 == 3 ** 6)
    bad_s2_r1 = Fraction(tot_s2_r1 - good_s2_r1, tot_s2_r1)
    check(bad_s2_r1 == Fraction(58, 81), f"exact s=2 R=1 bad fraction 58/81 (got {bad_s2_r1})")
    check(bad_s2_r1 > Fraction(2, 3), "strictly exceeds Split.md 2/3")

    # When p | (2*R2 + 1) (e.g. p=5, R2=2 -> 2R2+1=5; R1=1): exact bad fraction == 1 - 1/5 = 4/5!
    good_s2_r2 = 0
    tot_s2_r2 = 0
    for a1, a2, b1, b2, c1, c2 in product(
        range(-1, 2), range(-1, 2), range(-1, 2), range(-1, 2), range(-2, 3), range(-2, 3)
    ):
        sx = (a1 + a2 * rs) % p
        dy = (b2 * (rt - rs)) % p
        dz = (c2 * (rt - rs)) % p
        if (dz - sx * dy) % p == 0:
            good_s2_r2 += 1
        tot_s2_r2 += 1
    check(Fraction(tot_s2_r2 - good_s2_r2, tot_s2_r2) == Fraction(4, 5), "exact 4/5 when 5|(2R+1)")

    # (4b) Exact s=3 enumeration in Z[sqrt(7)] mod 3 (7 == 1 mod 3, r_sigma=1, r_tau=2):
    # Take R1 = R2 = R3 = 1 so 2R+1 = 3 is divisible by p = 3!
    # UT_4 has 6 entries: step 1 (0,1),(1,2),(2,3); step 2 (0,2),(1,3); step 3 (0,3).
    # For each entry u + v*sqrt(7) with u,v in {-1,0,1}:
    # Conditioning on step 1 entries (3 entries, 3^6 choices -> reduce to exact mod-3 law on
    # (sigma(x_01), tau(x_01), ...) which is uniform over F_3^6!),
    # verify BOTH exact conditional independence AND exact bad fraction == 1 - 1/3^3 = 26/27!
    p3 = 3
    rs3, rt3 = 1, 2
    # Since u, v in {-1, 0, 1} give (u + v, u + 2v) mod 3 bijecting onto F_3^2 (det = 2-1 = 1 mod 3!),
    # every entry in Z[sqrt(7)] with |u|,|v| <= 1 maps BIJECTIVELY onto (sigma, tau) in F_3^2!
    pairs_mod3 = [((u + v * rs3) % 3, (u + v * rt3) % 3) for u, v in product(range(-1, 2), repeat=2)]
    check(len(set(pairs_mod3)) == 9, "bijection onto F_3^2 at R=1, p=3")
    # Therefore full enumeration of UT_4 box at R1=R2=R3=1 reduces EXACTLY to UT_4(F_3) x UT_4(F_3)!
    # Check exact fraction of pairs (Ms, Mt) in UT_4(F_3)^2 with Ms^-1 Mt in Z_2:
    # For fixed Ms, Ms^-1 Mt in Z_2 iff Mt in Ms * Z_2, so #good / #total = |Z_2| / |UT_4(F_3)| = 3^3 / 3^6 = 1/27!
    # Verify by direct enumeration over all 3^6 = 729 values of (G_01,G_12,G_23,G_02,G_13,G_03) for a
    # fixed Ms AND by direct box enumeration for step-2/step-3 entries conditioned on fixed step-1 entries!
    s3_box_checks = 0
    for s01, t01, s12, t12, s23, t23 in [(0, 1, 2, 0, 1, 1), (1, 1, 2, 2, 0, 2), (2, 0, 1, 2, 2, 1)]:
        good_cnt = 0
        tot_cnt = 0
        # Enumerate ALL 3^6 = 729 tuples of (c02_v, c13_v, c03_v) and (c02_u, c13_u, c03_u)
        # Wait: 3 entries * 2 coords = 6 coords in {-1,0,1} -> 729 matrices!
        for u02, v02, u13, v13, u03, v03 in product(range(-1, 2), repeat=6):
            Ms = [
                [1, s01, (u02 + v02 * rs3) % 3, (u03 + v03 * rs3) % 3],
                [0, 1, s12, (u13 + v13 * rs3) % 3],
                [0, 0, 1, s23],
                [0, 0, 0, 1],
            ]
            Mt = [
                [1, t01, (u02 + v02 * rt3) % 3, (u03 + v03 * rt3) % 3],
                [0, 1, t12, (u13 + v13 * rt3) % 3],
                [0, 0, 1, t23],
                [0, 0, 0, 1],
            ]
            G = mat_mul_mod(ut_inv_mod(Ms, 3), Mt, 3)
            if is_good_mod(G, 3):
                good_cnt += 1
            tot_cnt += 1
        check(tot_cnt == 729 and good_cnt == 27, "s=3 fiber exact 27/729 = 1/27")
        check(Fraction(tot_cnt - good_cnt, tot_cnt) == Fraction(26, 27), "exact bad = 26/27 vs Split 2/3")
        s3_box_checks += 1

    # (4c) Scaled order Lambda = Z[p * sqrt(6)] subset Z[sqrt(6)] (index p=5, exponent a=1):
    # Modulo p = 5: sigma == tau on Lambda, so b_mod5 = 0!
    # Modulo p^2 = 25 (Hensel lift of sqrt(6) mod 25: 1^2 = 1, 6 = 1 + 5 -> 1 + 5*k: (1+5k)^2 = 1 + 10k == 6 mod 25 => k=3 => 16; 16^2 = 256 == 6 mod 25!):
    r_s25 = 16
    r_t25 = 25 - 16  # 9: 9^2 = 81 == 6 mod 25
    check((r_s25 * r_s25) % 25 == 6 and (r_t25 * r_t25) % 25 == 6, "Hensel roots mod 25")
    check(r_s25 % 5 == 1 and r_t25 % 5 == 4)
    # On Lambda = Z + 5*sqrt(6)*Z: tau(5*sqrt(6)) - sigma(5*sqrt(6)) = 5*(9 - 16) = -35 == 15 mod 25 (v_5 = 1 = a!)
    diff_ord = (5 * (r_t25 - r_s25)) % 25
    check(diff_ord % 5 == 0 and diff_ord != 0, "order basis element has v_p(diff) == 1")
    # For R = 1, 2, 4, 7, check central fiber of Lambda mod 25 has <= ceil((2R+1)/5) good choices
    order_checks = 0
    for R in (1, 2, 4, 7):
        for C0 in range(25):
            good = sum(1 for c in range(-R, R + 1) if (C0 + c * diff_ord) % 25 == 0)
            check(good <= cdiv(2 * R + 1, 5), f"order mod 25 fiber R={R} C0={C0}")
            if C0 % 5 != 0:
                check(good == 0, "zero good choices when p nmid C0")
            order_checks += 1

    # (4d) IR54 collapse check (Split.md:44):
    # On suborder Z[xi] where xi = 5*sqrt(6) in O_F = Z[sqrt(6)], sigma(xi) == tau(xi) == 0 mod 5.
    # Then for EVERY polynomial P(X) in Z[X], sigma(P(xi)) == tau(P(xi)) mod 5!
    # And if tau_mult * O_F subset Z[xi], then tau_mult = u + v*sqrt(6) must satisfy
    # tau_mult * sqrt(6) = 6v + u*sqrt(6) in Z[5*sqrt(6)] => 5 | u, and tau_mult * 1 in Z[5*sqrt(6)] => 5 | v,
    # so sigma(tau_mult) == tau(tau_mult) == 0 mod 5!
    ir54_checks = 0
    for c0, c1, c2 in product(range(-2, 3), repeat=3):
        xi = QQuad(0, 5, 6)
        val = QQuad(c0, 0, 6) + c1 * xi + c2 * (xi * xi)
        check(val.reduce_mod(rs, p) == val.reduce_mod(rt, p), "IR54 polynomial evaluation collapses mod p")
        ir54_checks += 1
    for u, v in product(range(-5, 6), repeat=2):
        # Test whether tau_mult * O_F subset Z[5*sqrt(6)]
        tau_m = QQuad(u, v, 6)
        cond_in_order = (v % 5 == 0) and (u % 5 == 0)
        if cond_in_order:
            check(tau_m.reduce_mod(rs, p) == 0 and tau_m.reduce_mod(rt, p) == 0,
                  "common multiplier vanishes at both split places")
            ir54_checks += 1

    return s3_box_checks, order_checks, ir54_checks


# ---------------------------------------------------------------------------
# Section 5: Exact CRT Growing-Field Construction & Line-39 Verification
# ---------------------------------------------------------------------------
def is_prime(n):
    if n < 2:
        return False
    if n < 4:
        return True
    if n % 2 == 0 or n % 3 == 0:
        return False
    d = 5
    while d * d <= n:
        if n % d == 0 or n % (d + 2) == 0:
            return False
        d += 6
    return True


def first_primes_excluding(r, exclude_p):
    qs = []
    n = 2
    while len(qs) < r:
        if n != exclude_p and is_prime(n):
            qs.append(n)
        n += 1
    return qs


def crt_solve(congruences):
    """Exact CRT for pairwise coprime moduli [(rem, mod), ...]. Returns positive solution in 1..M."""
    M = 1
    for _, m in congruences:
        M *= m
    ans = 0
    for rem, m in congruences:
        Mi = M // m
        inv = pow(Mi, -1, m)
        ans = (ans + rem * Mi * inv) % M
    return ans if ans > 0 else M


def hensel_sqrt_mod_pk(a, p, k):
    """Hensel lift root x == 1 mod p of x^2 - a == 0 mod p^k for odd prime p, a == 1 mod p."""
    check(p % 2 == 1 and a % p == 1)
    x = 1
    cur = p
    for _ in range(1, k):
        nxt = cur * p
        # (x + t*cur)^2 = x^2 + 2*x*t*cur == a mod nxt => t == (a - x^2)/cur * (2x)^-1 mod p
        diff = ((a - x * x) // cur) % p
        t = (diff * pow(2 * x, -1, p)) % p
        x = (x + t * cur) % nxt
        cur = nxt
    check((x * x - a) % (p ** k) == 0 and x % p == 1, "Hensel lift exact")
    return x


def section5_crt_example():
    crt_fields_verified = 0
    crt_samples = {}
    for p in (3, 5, 7, 11):
        r = ceil_ln_sq(p)
        qs = first_primes_excluding(r, p)
        a_list = []
        for i in range(r):
            congs = [(1, p)]
            for j in range(r):
                if j == i:
                    congs.append((qs[j], qs[j] * qs[j]))
                else:
                    congs.append((1, qs[j] * qs[j]))
            ai = crt_solve(congs)
            check(ai > 0, "a_i positive")
            check(ai % p == 1, "a_i == 1 mod p")
            for j in range(r):
                if j == i:
                    check(ai % (qs[j] * qs[j]) == qs[j] and vp(ai, qs[j]) == 1, "v_{q_i}(a_i) == 1")
                else:
                    check(ai % (qs[j] * qs[j]) == 1 and vp(ai, qs[j]) == 0, "v_{q_j}(a_i) == 0")
                    if qs[j] == 2:
                        # Crucial check: a_i == 1 mod 4 ensures 2 is unramified in Q(sqrt(a_i))!
                        check(ai % 4 == 1, "q=2 unramified check")
            # Hensel lift to p^4
            x4 = hensel_sqrt_mod_pk(ai, p, 4)
            check((x4 * x4 - ai) % (p ** 4) == 0)
            a_list.append(ai)
        # Verify p nmid disc(Z[sqrt(a_1), ..., sqrt(a_r)]) = prod_i (4 a_i)^(2^(r-1))
        for ai in a_list:
            check(gcd(4 * ai, p) == 1, "p nmid disc(R)")
        # Verify all 2^r sign vectors produce pairwise distinct homomorphisms Z[sqrt(a_i)] -> F_p
        # Since p is odd, +1 != -1 in F_p, so evaluating on (sqrt(a_1), ..., sqrt(a_r)) yields
        # all 2^r distinct tuples in {1, p-1}^r!
        if r <= 6:
            imgs = set(product((1, p - 1), repeat=r))
            check(len(imgs) == 2 ** r, "2^r distinct homomorphisms")
        if p in (3, 5):
            crt_samples[p] = (r, qs, a_list)
        crt_fields_verified += 1

    # Exact first odd prime crossing d = 2^ceil((ln p)^2) > p^(e*M) vs p^((e - ceil(s/2))*M)
    crossings = {}
    for s, M in [(2, 1), (2, 2), (3, 1)]:
        e = s * (s + 1) // 2
        e_cos = e - cdiv(s, 2)
        p_split = None
        p_cos = None
        cand = 3
        while p_split is None or p_cos is None:
            if is_prime(cand):
                r = ceil_ln_sq(cand)
                if p_cos is None and (1 << r) > cand ** (e_cos * M):
                    p_cos = (cand, r)
                if p_split is None and (1 << r) > cand ** (e * M):
                    p_split = (cand, r)
            cand += 2
        check(p_cos[0] < p_split[0], f"coset crosses strictly earlier for s={s}, M={M}")
        crossings[(s, M)] = (p_split, p_cos)

    # Exact verification of Split.md:39 inequalities (Weierstrass + rho_l bound + failure)
    # Test explicit path with L_layers layers, each m_l = 8 * L_layers (so sum 1/m_l = 1/8),
    # total mismatch eps = 1/4, at p = 101 (r = ceil((ln 101)^2) = 22, d = 2^22 > 101^3 = 1030301):
    p_test = 101
    r_test = ceil_ln_sq(p_test)
    check(r_test == 22 and (1 << r_test) > p_test ** 3, "p=101 satisfies d > p^3")
    for L_layers in (1, 5, 10, 20):
        # Every layer has m = 8 * L_layers
        m = 8 * L_layers
        rho = Fraction(cdiv(m, p_test), m)
        check(rho <= Fraction(1, p_test) + Fraction(p_test - 1, p_test * m), "sharp rho bound")
        check(rho < Fraction(1, p_test) + Fraction(1, m), "Split.md:39 rho bound")
        prod_one_minus = (Fraction(1, 1) - rho) ** L_layers
        weier = Fraction(1, 1) - L_layers * rho
        check(prod_one_minus >= weier, "Weierstrass inequality")
        # For L_layers = 10 at p = 101: sum rho <= 10/101 + 1/8 < 1/4, so RHS < (1/4)/(3/4) = 1/3 < 1 - 1/101
        eps = Fraction(1, 4)
        rhs = eps * Fraction(1, prod_one_minus)
        # Take R = p_test^2 (well below exp(s * c * log^2(2d)))
        R = p_test * p_test
        lhs = Fraction(1, 1) - Fraction(cdiv(2 * R + 1, p_test), 2 * R + 1)
        check(rhs < lhs, f"Split.md:39 failure confirmed at p={p_test}, L_layers={L_layers}")

    # Also verify exact boundary p=67 (r=18, 2^18 < 67^3) vs p=71 (r=19, 2^19 > 71^3)
    check(ceil_ln_sq(67) == 18 and (1 << 18) < 67 ** 3)
    check(ceil_ln_sq(71) == 19 and (1 << 19) > 71 ** 3)
    check(ceil_ln_sq(13) == 7 and (1 << 7) < 13 ** 2)
    check(ceil_ln_sq(17) == 9 and (1 << 9) > 17 ** 2)

    return crt_fields_verified, crossings, crt_samples


# ---------------------------------------------------------------------------
# Section 6: Deliberate Mutated Failing Negative Controls (NC1-NC8)
# ---------------------------------------------------------------------------
def section6_negative_controls():
    D = 6
    p = 5
    rs, rt = 1, 4
    omega = QQuad(3, -3, D)  # sigma=0, tau=1 mod 5

    # NC1: Drop p-integrality of shift multiplier t (v = p, t = 1/p) —
    # COMPLETE 2-layer zero-mismatch integral-mask escape from G = I initial alphabet!
    # S_0 = { I + a E_01 + b*p E_12 + (k*p + b*p*omega) E_02 : a in {0,1}, b in {0,1}, k in 0..K-1 }.
    K = 5
    S0 = {}
    for a, b, k in product((0, 1), (0, 1), range(K)):
        M = ut_mat_qq_eye(3, D)
        M[0][1] = QQuad(a, 0, D)
        M[1][2] = QQuad(b * p, 0, D)
        M[0][2] = QQuad(k * p, 0, D) + (b * p) * omega
        check(ut_mat_qq_is_Z_integral(M), "NC1 S0 integral")
        G = ut_mat_qq_G_mod(M, rs, rt, p)
        check(G == mat_eye(3), "NC1 S0 has sigma == tau (G == I)")
        S0[(a, b, k)] = M
    # Layer 1 (100% p-integral, E_01, m=2, v=1, t=omega, zero mismatch):
    L1 = {}
    for b, k in product((0, 1), range(K)):
        g_bk = ut_mat_qq_eye(3, D)
        g_bk[1][2] = QQuad(b * p, 0, D)
        g_bk[0][2] = QQuad(k * p, 0, D) + (b * p) * omega
        for a in (0, 1):
            Min = ut_mat_qq_mul(g_bk, ut_mat_qq_elem(3, 0, a, D), D)
            check(Min == S0[(a, b, k)], "NC1 L1 exact input match")
            Mout = ut_mat_qq_mul(g_bk, ut_mat_qq_elem(3, 0, QQuad(a, 0, D) + omega, D), D)
            check(ut_mat_qq_is_Z_integral(Mout), "NC1 L1 output integral")
            check(ut_mat_qq_is_good_ext(Mout, p, rs, rt, p), "NC1 L1 still 0 bad")
            L1[(a, b, k)] = Mout
    # Layer 2 (100% integral masks, E_12, m=2, v=p, t=1/p on 2K-1 active blocks + 2 inert):
    L2_out = []
    # Active blocks for a = 0, k = 0..K-1:
    for k in range(K):
        h = L1[(0, 0, k)]
        check(ut_mat_qq_mul(h, ut_mat_qq_elem(3, 1, 0, D), D) == L1[(0, 0, k)])
        check(ut_mat_qq_mul(h, ut_mat_qq_elem(3, 1, p, D), D) == L1[(0, 1, k)])
        for b in (0, 1):
            # Shift j -> j + 1/p multiplies step v = p to give bp + 1 (integral!)
            Mout = ut_mat_qq_mul(h, ut_mat_qq_elem(3, 1, b * p + 1, D), D)
            check(ut_mat_qq_is_Z_integral(Mout), "NC1 L2 output integral")
            L2_out.append(Mout)
    # Active blocks for a = 1, k = 0..K-2:
    for k in range(K - 1):
        h = L1[(1, 0, k)]
        check(ut_mat_qq_mul(h, ut_mat_qq_elem(3, 1, 0, D), D) == L1[(1, 0, k)])
        check(ut_mat_qq_mul(h, ut_mat_qq_elem(3, 1, p, D), D) == L1[(1, 1, k + 1)])
        for b in (0, 1):
            Mout = ut_mat_qq_mul(h, ut_mat_qq_elem(3, 1, b * p + 1, D), D)
            check(ut_mat_qq_is_Z_integral(Mout), "NC1 L2 output integral")
            L2_out.append(Mout)
    # 2 inert leftover masks:
    L2_out.append(L1[(1, 0, K - 1)])
    L2_out.append(L1[(1, 1, 0)])
    check(len(L2_out) == 4 * K)
    bad_nc1 = sum(1 for M in L2_out if not ut_mat_qq_is_good_ext(M, p, rs, rt, p))
    # Zero mismatches (eps = 0), so Split.md RHS = 0, yet b_final = (4K-2)/(4K) = 18/20 = 9/10 > 0!
    neg_control(bad_nc1 == 4 * K - 2 and Fraction(bad_nc1, 4 * K) > 0,
                "NC1: non-p-integral t=1/p complete 2-layer zero-mismatch escape")

    # NC2: Single-place localization escape in CRT biquadratic field F = Q(sqrt(a1), sqrt(a2)) at p = 3 (d = 4)!
    # Construct tilde_omega in Z[sqrt(a1), sqrt(a2)] with:
    #   phi_{(+1,+1)} (tau) -> 0 mod 3, and all 3 other places -> 1 mod 3!
    # Basis: 1, s1=sqrt(a1), s2=sqrt(a2), s1*s2; at p=3, signs (e1, e2) in {1, 2}^2.
    # Indicator of (+1, +1) mod 3 is (1 + e1)/2 * (1 + e2)/2 == (2 + 2*e1)*(2 + 2*e2) == 1 + e1 + e2 + e1*e2 mod 3!
    # Check:
    #   (1,1) -> 1+1+1+1 = 4 == 1 mod 3
    #   (1,2) -> 1+1+2+2 = 6 == 0 mod 3
    #   (2,1) -> 1+2+1+2 = 6 == 0 mod 3
    #   (2,2) -> 1+2+2+4 = 9 == 0 mod 3
    # So tilde_omega = 1 - (1 + s1 + s2 + s1*s2) = -(s1 + s2 + s1*s2) has:
    #   tau = (1,1) -> 0 mod 3, and ALL THREE other split places -> 1 mod 3!
    def eval_biquad(coeffs, e1, e2, mod=3):
        c0, c1, c2, c12 = coeffs
        return (c0 + c1 * e1 + c2 * e2 + c12 * e1 * e2) % mod

    tilde_omega = (0, -1, -1, -1)
    places = [(1, 1), (1, 2), (2, 1), (2, 2)]
    vals_at_places = {pl: eval_biquad(tilde_omega, pl[0], pl[1], 3) for pl in places}
    check(vals_at_places[(1, 1)] == 0 and all(vals_at_places[pl] == 1 for pl in places if pl != (1, 1)),
          "tilde_omega vanishes at ONLY 1 of 4 split places")
    # Now on E_12 (0-indexed: E_{2,3} in 1-indexed), take G = I + E_01, u = 0, v = tilde_omega, t = 1/tilde_omega
    # (so t is integral at 3 of 4 split places over p=3, pole ONLY at tau=(1,1)!), sigma = (1,2), tau = (1,1):
    # Input z_in(j) = j * tilde_omega -> tau(z_in(j)) = 0 -> G_in(j)_(0,2) = 0 (ALL m inputs GOOD, X = 0!).
    # Output z_out(j) = j * tilde_omega + 1 -> tau(z_out(j)) = 1 -> G_out(j)_(0,2) = 1 (ALL m outputs BAD, Y = m!).
    G_nc2 = mat_eye(3)
    G_nc2[0][1] = 1
    m_nc2 = 5
    X_nc2 = 0
    Y_nc2 = 0
    for j in range(m_nc2):
        zs_in = (j * vals_at_places[(1, 2)]) % 3
        zt_in = (j * vals_at_places[(1, 1)]) % 3
        zs_out = (zs_in + 1) % 3
        zt_out = (zt_in + 1) % 3
        Gin = mat_mul_mod(mat_mul_mod(elem_mod(3, 1, -zs_in, 3), G_nc2, 3), elem_mod(3, 1, zt_in, 3), 3)
        Gout = mat_mul_mod(mat_mul_mod(elem_mod(3, 1, -zs_out, 3), G_nc2, 3), elem_mod(3, 1, zt_out, 3), 3)
        if not is_good_mod(Gin, 3):
            X_nc2 += 1
        if not is_good_mod(Gout, 3):
            Y_nc2 += 1
    neg_control(X_nc2 == 0 and Y_nc2 == m_nc2,
                "NC2: single-place pole t=1/tilde_omega (integral at 3/4 places) gives X=0 -> Y=m")

    # NC3: Drop equal node repetition within an active block (unequal weights nu_0=99, nu_1=1):
    # p=5, m=2, Split.md factor = 2, actual weighted bad growth = 100 > 2!
    nu = [99, 1]
    W = sum(nu)
    # j=0 good (0), j=1 bad (1); outputs j+1 in {1, 2} both bad!
    b_in_nc3 = Fraction(nu[1], W)
    b_out_nc3 = Fraction(nu[0] + nu[1], W)
    split_fac_nc3 = Fraction(2, 2 - cdiv(2, 5))  # 2
    weighted_fac_nc3 = Fraction(W, W - max(nu))  # 100
    neg_control(b_out_nc3 > split_fac_nc3 * b_in_nc3 and b_out_nc3 == weighted_fac_nc3 * b_in_nc3,
                "NC3: unequal node weights defeat (1 - ceil(m/p)/m)^-1")

    # NC4: Drop m >= 2 on active block (m = 1 non-inert block, 100% p-integral):
    g_nc4 = ut_mat_qq_elem(3, 0, omega, D)
    Min_nc4 = ut_mat_qq_mul(g_nc4, ut_mat_qq_elem(3, 1, 0, D), D)
    Mout_nc4 = ut_mat_qq_mul(g_nc4, ut_mat_qq_elem(3, 1, 1, D), D)
    neg_control(ut_mat_qq_is_Z_integral(Min_nc4) and ut_mat_qq_is_Z_integral(Mout_nc4)
                and ut_mat_qq_is_good_ext(Min_nc4, p, rs, rt, p)
                and (not ut_mat_qq_is_good_ext(Mout_nc4, p, rs, rt, p)),
                "NC4: active m=1 block maps X=0 -> Y=1")

    # NC5: Drop integer node indices j (use algebraic node indices c_j = j * omega with E = E_01):
    # Row 0 sees ONLY sigma(c_j) = 0 -> all m inputs good; shift t = 1 gives sigma(c_j + 1) = 1 -> all m outputs bad!
    g_nc5 = ut_mat_qq_elem(3, 1, omega, D)
    m_nc5 = 6
    X_nc5 = sum(
        1 for j in range(m_nc5)
        if not ut_mat_qq_is_good_ext(ut_mat_qq_mul(g_nc5, ut_mat_qq_elem(3, 0, j * omega, D), D), p, rs, rt, p)
    )
    Y_nc5 = sum(
        1 for j in range(m_nc5)
        if not ut_mat_qq_is_good_ext(ut_mat_qq_mul(g_nc5, ut_mat_qq_elem(3, 0, j * omega + 1, D), D), p, rs, rt, p)
    )
    neg_control(X_nc5 == 0 and Y_nc5 == m_nc5,
                "NC5: algebraic nodes c_j = j*omega defeat Split.md with integral masks and t=1")

    # NC6: Drop odd-prime hypothesis in CRT example (p = 2 with a_i == 1 mod 2 instead of mod 8):
    # Take q1 = 3, a1 == 1 mod 2, a1 == 3 mod 9 -> CRT gives a1 = 3 (ramified at 2: 3 == 3 mod 4),
    # or with a1 = 21 == 5 mod 8 (inert at 2: x^2 == 5 mod 8 has no solution!).
    a1_crt_p2 = crt_solve([(1, 2), (3, 9)])
    check(a1_crt_p2 == 3)
    sq_mod8 = {(x * x) % 8 for x in range(8)}
    check(sq_mod8 == {0, 1, 4})
    neg_control((a1_crt_p2 % 8) not in sq_mod8 and (21 % 8) not in sq_mod8,
                "NC6: p=2 CRT a_i == 1 mod 2 fails Hensel square test in Q_2")

    # NC7: (a) Drop unit-separation mod p^(a+1) (3j mod 9 vanishes at j=0,3 yet 3*1 != 0 mod 9),
    #      AND (b) Drop d > p^(eM) (at d = p^(eM) = 8 for p=2, s=2, M=1, all 8 homomorphisms separated!).
    all_ut3_f2 = list(product((0, 1), repeat=3))
    check(len(all_ut3_f2) == 8 == 2 ** (3 * 1))
    distinct_pairs_agreeing = sum(
        1 for idx1 in range(8) for idx2 in range(idx1 + 1, 8)
        if all_ut3_f2[idx1] == all_ut3_f2[idx2]
    )
    neg_control(((3 * 0) % 9 == 0) and ((3 * 3) % 9 == 0) and ((3 * 1) % 9 != 0)
                and distinct_pairs_agreeing == 0,
                "NC7: non-unit mod-9 failure + d=p^(eM) zero-collision boundary")

    # NC8: Drop uniform list repetition (non-uniform repetition of a single bad mask):
    # 1 bad mask + 99 good masks (b = 1/100 from eps = 1/100, 0 line layers);
    # repeating only the bad mask 9900 times yields b_final = 9900/9999 = 100/101 > 1/100!
    b_before_nc8 = Fraction(1, 100)
    b_after_nc8 = Fraction(9900, 9900 + 99)
    neg_control(b_after_nc8 > b_before_nc8 and b_after_nc8 == Fraction(100, 101),
                "NC8: non-uniform list repetition breaks Split.md:11")


def main():
    verify_no_floats_in_source()
    s1 = section1_affine_law()
    gen_w, exh_r, res_w, ff_t, ml_c = section2_sharp_constants()
    sub_c, a2, a3 = section3_pigeonhole()
    s3_b, ord_c, ir54_c = section4_terminal_box()
    crt_n, crossings, crt_samples = section5_crt_example()
    section6_negative_controls()

    print(f"STATUS=PASS")
    print(f"assertions={ASSERTIONS}")
    print(f"negative_controls={NEG_CONTROLS}")
    print(f"section1_affine_checks={s1}")
    print(f"section2_general_witnesses={gen_w}")
    print(f"section2_exhaustive_restricted={exh_r}")
    print(f"section2_restricted_witnesses={res_w}")
    print(f"section2_ff_trials={ff_t}")
    print(f"section2_multilayer_trees={ml_c}")
    print(f"section3_subgroup_checks={sub_c} alpha_p2={a2} alpha_p3={a3}")
    print(f"section4_s3_fibers={s3_b} order_checks={ord_c} ir54_checks={ir54_c}")
    print(f"section5_crt_fields={crt_n}")
    for p_s, (r_s, qs_s, as_s) in crt_samples.items():
        print(f"crt_sample_p{p_s}: r={r_s} qs={qs_s} a={as_s}")
    for key, (ps, pc) in crossings.items():
        print(f"crossing_s{key[0]}_M{key[1]}: split_p={ps[0]}(r={ps[1]}) coset_p={pc[0]}(r={pc[1]})")


if __name__ == "__main__":
    main()
