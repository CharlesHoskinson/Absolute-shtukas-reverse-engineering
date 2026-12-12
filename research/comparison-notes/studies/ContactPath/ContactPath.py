"""Exact stdlib-only verification suite for ContactPath.

Verifies:
  1. Line-by-line algebraic and combinatorial identities of rounds/080/Contact.md.
  2. Zero-curvature identity, chain-rule Term-3 vanishing, exact degree-1
     classification, and weight-cascade degree collapse for polynomial horizontal
     curves in UT_{s+1}.
  3. Lowest-degree (d=2) counterexamples (Type I, Type IIa, Type IIb, universal
     integral family gamma_D, and end-to-end transcendental central-shift paths
     over Z[X,Z] and Q(X)).
  4. Generalized mass recurrence and parallel batching across degrees and primes
     (char 0 and char p sharp N_zero(m, D, p), exact causal vs coarse bounds,
     and exact rational exponential bounds).
  5. Denominator and valuation risks D1-D4 (Chen factorial denominators, char-p
     Frobenius and cascade breakdowns, Z/p^(a+1)Z Vandermonde valuation loss,
     non-integral shift escape, and Carnot pullback degree amplification).
  6. Six deliberate mutated failing negative controls (NC1-NC6).

Zero floats. Zero external packages. Exact int and fractions.Fraction only.
"""

from fractions import Fraction
from itertools import product
import math


# ---------------------------------------------------------------------------
# 1. Exact multivariate polynomial engine over Q: Q[X, Y, Z]
#    Represented as dict[(dx, dy, dz), Fraction] with nonzero values only.
# ---------------------------------------------------------------------------

class QPoly:
    __slots__ = ("terms",)

    def __init__(self, terms=None):
        d = {}
        if terms is None:
            pass
        elif isinstance(terms, QPoly):
            d = dict(terms.terms)
        elif isinstance(terms, (int, Fraction)):
            c = Fraction(terms)
            if c != 0:
                d[(0, 0, 0)] = c
        else:
            for k, v in terms.items():
                c = Fraction(v)
                if c != 0:
                    d[k] = d.get(k, Fraction(0)) + c
                    if d[k] == 0:
                        del d[k]
        self.terms = d

    def is_zero(self):
        return not self.terms

    def __bool__(self):
        return bool(self.terms)

    def __eq__(self, other):
        if not isinstance(other, QPoly):
            other = QPoly(other)
        return self.terms == other.terms

    def __neg__(self):
        return QPoly({k: -v for k, v in self.terms.items()})

    def __add__(self, other):
        if not isinstance(other, QPoly):
            other = QPoly(other)
        res = dict(self.terms)
        for k, v in other.terms.items():
            nv = res.get(k, Fraction(0)) + v
            if nv == 0:
                res.pop(k, None)
            else:
                res[k] = nv
        out = QPoly.__new__(QPoly)
        out.terms = res
        return out

    def __radd__(self, other):
        return self.__add__(other)

    def __sub__(self, other):
        if not isinstance(other, QPoly):
            other = QPoly(other)
        res = dict(self.terms)
        for k, v in other.terms.items():
            nv = res.get(k, Fraction(0)) - v
            if nv == 0:
                res.pop(k, None)
            else:
                res[k] = nv
        out = QPoly.__new__(QPoly)
        out.terms = res
        return out

    def __rsub__(self, other):
        return QPoly(other).__sub__(self)

    def __mul__(self, other):
        if not isinstance(other, QPoly):
            other = QPoly(other)
        if not self.terms or not other.terms:
            return QPoly()
        res = {}
        for (ax, ay, az), av in self.terms.items():
            for (bx, by, bz), bv in other.terms.items():
                key = (ax + bx, ay + by, az + bz)
                res[key] = res.get(key, Fraction(0)) + av * bv
        res = {k: v for k, v in res.items() if v != 0}
        out = QPoly.__new__(QPoly)
        out.terms = res
        return out

    def __rmul__(self, other):
        return self.__mul__(other)

    def __pow__(self, e):
        assert isinstance(e, int) and e >= 0
        res = QPoly(1)
        base = self
        while e > 0:
            if e & 1:
                res = res * base
            base = base * base
            e >>= 1
        return res

    def deriv_var(self, idx):
        """Partial derivative w.r.t. var idx (0=X, 1=Y, 2=Z)."""
        res = {}
        for k, v in self.terms.items():
            deg = k[idx]
            if deg > 0:
                nk = list(k)
                nk[idx] = deg - 1
                res[tuple(nk)] = v * deg
        out = QPoly.__new__(QPoly)
        out.terms = res
        return out

    def dX(self):
        return self.deriv_var(0)

    def dY(self):
        return self.deriv_var(1)

    def dZ(self):
        return self.deriv_var(2)

    def integrate_Z(self):
        """Exact antiderivative in Z vanishing at Z=0."""
        res = {}
        for (dx, dy, dz), v in self.terms.items():
            res[(dx, dy, dz + 1)] = v / Fraction(dz + 1)
        out = QPoly.__new__(QPoly)
        out.terms = res
        return out

    def deg_Z(self):
        if not self.terms:
            return -1
        return max(dz for (_, _, dz) in self.terms.keys())

    def denom_lcm(self):
        lcm = 1
        for v in self.terms.values():
            lcm = math.lcm(lcm, v.denominator)
        return lcm

    def eval_Z(self, z_val):
        """Substitute Z = z_val (int, Fraction, or QPoly in X, Y, Z)."""
        zp = z_val if isinstance(z_val, QPoly) else QPoly(z_val)
        if not self.terms:
            return QPoly()
        max_dz = self.deg_Z()
        pows = [QPoly(1)]
        for _ in range(max_dz):
            pows.append(pows[-1] * zp)
        # Group by dz to reduce multiplications
        by_dz = {}
        for (dx, dy, dz), v in self.terms.items():
            by_dz.setdefault(dz, {})[(dx, dy, 0)] = v
        acc = QPoly()
        for dz, cdict in by_dz.items():
            acc = acc + QPoly(cdict) * pows[dz]
        return acc

    def __repr__(self):
        return f"QPoly({self.terms})"


QX = QPoly({(1, 0, 0): Fraction(1)})
QY = QPoly({(0, 1, 0): Fraction(1)})
QZ = QPoly({(0, 0, 1): Fraction(1)})
Q0 = QPoly()
Q1 = QPoly(1)


# ---------------------------------------------------------------------------
# 2. Exact multivariate polynomial engine over F_p: F_p[X, Y, Z]
# ---------------------------------------------------------------------------

class FpPoly:
    __slots__ = ("p", "terms")

    def __init__(self, p, terms=None):
        self.p = p
        d = {}
        if terms is None:
            pass
        elif isinstance(terms, FpPoly):
            assert terms.p == p
            d = dict(terms.terms)
        elif isinstance(terms, int):
            c = terms % p
            if c != 0:
                d[(0, 0, 0)] = c
        else:
            for k, v in terms.items():
                c = v % p
                if c != 0:
                    nv = (d.get(k, 0) + c) % p
                    if nv == 0:
                        d.pop(k, None)
                    else:
                        d[k] = nv
        self.terms = d

    def is_zero(self):
        return not self.terms

    def __bool__(self):
        return bool(self.terms)

    def __eq__(self, other):
        if isinstance(other, int):
            other = FpPoly(self.p, other)
        assert self.p == other.p
        return self.terms == other.terms

    def __neg__(self):
        p = self.p
        return FpPoly(p, {k: (-v) % p for k, v in self.terms.items()})

    def __add__(self, other):
        p = self.p
        if isinstance(other, int):
            other = FpPoly(p, other)
        assert other.p == p
        res = dict(self.terms)
        for k, v in other.terms.items():
            nv = (res.get(k, 0) + v) % p
            if nv == 0:
                res.pop(k, None)
            else:
                res[k] = nv
        out = FpPoly.__new__(FpPoly)
        out.p = p
        out.terms = res
        return out

    def __sub__(self, other):
        p = self.p
        if isinstance(other, int):
            other = FpPoly(p, other)
        assert other.p == p
        res = dict(self.terms)
        for k, v in other.terms.items():
            nv = (res.get(k, 0) - v) % p
            if nv == 0:
                res.pop(k, None)
            else:
                res[k] = nv
        out = FpPoly.__new__(FpPoly)
        out.p = p
        out.terms = res
        return out

    def __mul__(self, other):
        p = self.p
        if isinstance(other, int):
            other = FpPoly(p, other)
        assert other.p == p
        if not self.terms or not other.terms:
            return FpPoly(p)
        res = {}
        for (ax, ay, az), av in self.terms.items():
            for (bx, by, bz), bv in other.terms.items():
                key = (ax + bx, ay + by, az + bz)
                res[key] = (res.get(key, 0) + av * bv) % p
        res = {k: v for k, v in res.items() if v != 0}
        out = FpPoly.__new__(FpPoly)
        out.p = p
        out.terms = res
        return out

    def __pow__(self, e):
        assert isinstance(e, int) and e >= 0
        res = FpPoly(self.p, 1)
        base = self
        while e > 0:
            if e & 1:
                res = res * base
            base = base * base
            e >>= 1
        return res

    def deriv_var(self, idx):
        p = self.p
        res = {}
        for k, v in self.terms.items():
            deg = k[idx]
            c = (v * deg) % p
            if deg > 0 and c != 0:
                nk = list(k)
                nk[idx] = deg - 1
                res[tuple(nk)] = c
        out = FpPoly.__new__(FpPoly)
        out.p = p
        out.terms = res
        return out

    def dX(self):
        return self.deriv_var(0)

    def dZ(self):
        return self.deriv_var(2)

    def deg_Z(self):
        if not self.terms:
            return -1
        return max(dz for (_, _, dz) in self.terms.keys())

    def eval_Z(self, z_val):
        p = self.p
        zp = z_val if isinstance(z_val, FpPoly) else FpPoly(p, z_val)
        if not self.terms:
            return FpPoly(p)
        max_dz = self.deg_Z()
        pows = [FpPoly(p, 1)]
        for _ in range(max_dz):
            pows.append(pows[-1] * zp)
        by_dz = {}
        for (dx, dy, dz), v in self.terms.items():
            by_dz.setdefault(dz, {})[(dx, dy, 0)] = v
        acc = FpPoly(p)
        for dz, cdict in by_dz.items():
            acc = acc + FpPoly(p, cdict) * pows[dz]
        return acc


# ---------------------------------------------------------------------------
# 3. Exact upper-unitriangular matrix & Maurer-Cartan engine
# ---------------------------------------------------------------------------

def mat_zero(n, zero):
    return [[zero for _ in range(n)] for _ in range(n)]


def mat_id(n, zero, one):
    return [[one if i == j else zero for j in range(n)] for i in range(n)]


def mat_elem(n, i, j, val, zero, one):
    M = mat_id(n, zero, one)
    M[i][j] = val
    return M


def mat_add(A, B):
    n = len(A)
    return [[A[i][j] + B[i][j] for j in range(n)] for i in range(n)]


def mat_sub(A, B):
    n = len(A)
    return [[A[i][j] - B[i][j] for j in range(n)] for i in range(n)]


def mat_mul(A, B, zero):
    n = len(A)
    out = mat_zero(n, zero)
    for i in range(n):
        for k in range(n):
            aik = A[i][k]
            if aik:
                for j in range(n):
                    bkj = B[k][j]
                    if bkj:
                        out[i][j] = out[i][j] + aik * bkj
    return out


def mat_scale(A, scalar):
    n = len(A)
    return [[A[i][j] * scalar for j in range(n)] for i in range(n)]


def mat_comm(A, B, zero):
    return mat_sub(mat_mul(A, B, zero), mat_mul(B, A, zero))


def ut_inv(A, zero, one):
    """Exact inverse of an upper-unitriangular matrix (no divisions)."""
    n = len(A)
    inv = mat_id(n, zero, one)
    for i in range(n - 1, -1, -1):
        for j in range(i + 1, n):
            s = zero
            for k in range(i + 1, j + 1):
                if A[i][k] and inv[k][j]:
                    s = s + A[i][k] * inv[k][j]
            inv[i][j] = -s
    return inv


def mat_apply(A, fn):
    return [[fn(e) for e in row] for row in A]


def mc_form(g, deriv_fn, zero, one):
    return mat_mul(ut_inv(g, zero, one), mat_apply(g, deriv_fn), zero)


def high_entries(M):
    """All superdiagonal entries at distance >= 2."""
    n = len(M)
    return [(i, j, M[i][j]) for i in range(n) for j in range(i + 2, n)]


def is_horizontal_matrix(g, deriv_fn, zero, one):
    th = mc_form(g, deriv_fn, zero, one)
    return all(e.is_zero() for _, _, e in high_entries(th))


def mat_deg_Z(M):
    return max((e.deg_Z() for row in M for e in row), default=-1)


def mat_weight_deg_Z(M, w):
    n = len(M)
    return max((M[i][i + w].deg_Z() for i in range(n - w)), default=-1)


def mat_denom_lcm(M):
    lcm = 1
    for row in M:
        for e in row:
            lcm = math.lcm(lcm, e.denom_lcm())
    return lcm


def chen_integrate_horizontal_curve(v_list):
    """Given v_list = [v_0(Z), ..., v_{s-1}(Z)] in QPoly, solve D_Z gamma = gamma V
    with gamma(0) = I and V = sum v_i E_{i,i+1} in UT_{s+1}(QPoly)."""
    s = len(v_list)
    n = s + 1
    gamma = mat_id(n, Q0, Q1)
    for w in range(1, s + 1):
        for a in range(n - w):
            c = a + w
            # D_Z gamma_{a,c} = gamma_{a,c-1} * v_{c-1}
            integrand = gamma[a][c - 1] * v_list[c - 1]
            gamma[a][c] = integrand.integrate_Z()
    return gamma


def v_p(n, p):
    assert n != 0
    n = abs(n)
    k = 0
    while n % p == 0:
        n //= p
        k += 1
    return k


def n_zero_char_p(m, D, p):
    """Exact sharp upper bound on roots in {0,...,m-1} of a nonzero degree<=D poly over F_p."""
    if D >= p:
        return m
    return D * (m // p) + min(D, m % p)


def poly_from_roots_Q(roots):
    p = Q1
    for r in roots:
        p = p * (QZ - QPoly(r))
    return p


def exp_rational_lower_bound(x, terms=12):
    """Exact rational lower bound for exp(x) (x >= 0) via Taylor partial sum."""
    assert x >= 0
    s = Fraction(0)
    term = Fraction(1)
    for k in range(terms):
        s += term
        term = term * x / Fraction(k + 1)
    return s


def exp_rational_upper_bound(x, terms=14):
    """Exact rational upper bound for exp(x) (0 <= x < terms) via Taylor + geometric tail."""
    assert 0 <= x < terms
    s = Fraction(0)
    term = Fraction(1)
    for k in range(terms):
        s += term
        term = term * x / Fraction(k + 1)
    # Remainder <= term * (1 / (1 - x / terms))
    rem = term / (Fraction(1) - x / Fraction(terms))
    return s + rem


# ---------------------------------------------------------------------------
# Reusable verifier predicates (used by BOTH positive tests & negative controls)
# ---------------------------------------------------------------------------

def verify_block_bound_char0(g, gamma_Z, u, v, t, m, D, deriv_fn):
    """Verify horizontal curve block inequality (m - D)*y <= m*x over char 0."""
    assert m > D >= 0, f"admission floor failed: m={m} <= D={D}"
    # Check horizontality in Z
    V_Z = mc_form(gamma_Z, lambda e: e.dZ(), Q0, Q1)
    assert all(e.is_zero() for _, _, e in high_entries(V_Z)), "curve is not horizontal in Z"
    x = 0
    y = 0
    for j in range(m):
        z_in = u + QPoly(j) * v
        z_out = u + (QPoly(j) + t) * v
        g_in = mat_mul(g, mat_apply(gamma_Z, lambda e: e.eval_Z(z_in)), Q0)
        g_out = mat_mul(g, mat_apply(gamma_Z, lambda e: e.eval_Z(z_out)), Q0)
        if not is_horizontal_matrix(g_in, deriv_fn, Q0, Q1):
            x += 1
        if not is_horizontal_matrix(g_out, deriv_fn, Q0, Q1):
            y += 1
    assert (m - D) * y <= m * x, (
        f"block bound violated: (m-D)*y={(m-D)*y} > m*x={m*x} (m={m}, D={D}, x={x}, y={y})"
    )
    return x, y


def verify_block_bound_char_p(p, g, gamma_Z, u, v, t, m, D):
    """Verify char-p horizontal curve block inequality (m - N_zero)*y <= m*x."""
    zero, one = FpPoly(p, 0), FpPoly(p, 1)
    assert D < p and m > D, f"char-p admission failed: D={D}, p={p}, m={m}"
    V_Z = mc_form(gamma_Z, lambda e: e.dZ(), zero, one)
    assert all(e.is_zero() for _, _, e in high_entries(V_Z)), "curve not horizontal in Z"
    # Check degree guard on Phi(Z)
    Phi_Z = mat_add(
        mat_mul(ut_inv(gamma_Z, zero, one), mat_mul(mc_form(g, lambda e: e.dX(), zero, one), gamma_Z, zero), zero),
        mc_form(gamma_Z, lambda e: e.dX(), zero, one),
    )
    for _, _, e in high_entries(Phi_Z):
        assert e.deg_Z() < p, f"degree guard violated: deg_Z(Phi)={e.deg_Z()} >= p={p}"
    n0 = n_zero_char_p(m, D, p)
    x = 0
    y = 0
    for j in range(m):
        z_in = u + FpPoly(p, j) * v
        z_out = u + (FpPoly(p, j) + t) * v
        g_in = mat_mul(g, mat_apply(gamma_Z, lambda e: e.eval_Z(z_in)), zero)
        g_out = mat_mul(g, mat_apply(gamma_Z, lambda e: e.eval_Z(z_out)), zero)
        if not is_horizontal_matrix(g_in, lambda e: e.dX(), zero, one):
            x += 1
        if not is_horizontal_matrix(g_out, lambda e: e.dX(), zero, one):
            y += 1
    assert (m - n0) * y <= m * x, (
        f"char-p block bound violated: (m-n0)*y={(m-n0)*y} > m*x={m*x}"
    )
    return x, y, n0


def verify_left_mult_block(g, gamma_Z, u, v, t, m, D):
    """Check whether LEFT multiplication gamma(z) * g obeys the same block bound."""
    x = 0
    y = 0
    for j in range(m):
        z_in = u + QPoly(j) * v
        z_out = u + (QPoly(j) + t) * v
        g_in = mat_mul(mat_apply(gamma_Z, lambda e: e.eval_Z(z_in)), g, Q0)
        g_out = mat_mul(mat_apply(gamma_Z, lambda e: e.eval_Z(z_out)), g, Q0)
        if not is_horizontal_matrix(g_in, lambda e: e.dX(), Q0, Q1):
            x += 1
        if not is_horizontal_matrix(g_out, lambda e: e.dX(), Q0, Q1):
            y += 1
    assert (m - D) * y <= m * x, (
        f"left-mult block bound violated: (m-D)*y={(m-D)*y} > m*x={m*x}"
    )
    return x, y


def verify_vandermonde_zero_mod_pk(coeffs, nodes, p, k):
    """Test whether vanishing at D+1 nodes forces coeffs == 0 mod p^k."""
    mod = p ** k
    D = len(coeffs) - 1
    assert len(nodes) == D + 1
    for z in nodes:
        val = 0
        zp = 1
        for c in coeffs:
            val = (val + c * zp) % mod
            zp = (zp * z) % mod
        assert val == 0, "polynomial does not vanish at test node"
    assert all(c % mod == 0 for c in coeffs), (
        f"Vandermonde vanishing failed mod {p}^{k}: nonzero coeffs {coeffs} vanish on {nodes}"
    )


# ---------------------------------------------------------------------------
# SUITE 1: Audit of rounds/080/Contact.md
# ---------------------------------------------------------------------------

def suite_1_audit_contact_md():
    checks = 0
    # 1a. Affine Maurer-Cartan identity & E theta(g) E = 0 across s = 2..5
    for s in (2, 3, 4, 5):
        n = s + 1
        # Build generic nonconstant g in UT_{s+1}(Q[X, Y])
        g = mat_id(n, Q0, Q1)
        for r in range(n):
            for c in range(r + 1, n):
                g[r][c] = QPoly(r + 2 * c) + QPoly(c - r) * QX + QPoly(r + 1) * QX * QY
        th_g = mc_form(g, lambda e: e.dX(), Q0, Q1)
        # Nonconstant z = u(X,Y) + t(X,Y)*v(X,Y) with dX(z) != 0
        z = (Q1 + QX * QY) + (QY + QPoly(2) * QX) * (QPoly(3) + QX)
        dz = z.dX()
        assert not dz.is_zero()
        for i in range(s):
            E = mat_zero(n, Q0)
            E[i][i + 1] = Q1
            # Verify E * theta(g) * E == 0
            EtE = mat_mul(mat_mul(E, th_g, Q0), E, Q0)
            assert all(e.is_zero() for row in EtE for e in row)
            checks += 1
            # Verify theta(g(I + zE)) == theta(g) + z*(theta(g)E - E theta(g)) + (dX z)E
            lhs = mc_form(mat_mul(g, mat_elem(n, i, i + 1, z, Q0, Q1), Q0), lambda e: e.dX(), Q0, Q1)
            rhs = mat_add(mat_add(th_g, mat_scale(mat_comm(th_g, E, Q0), z)), mat_scale(E, dz))
            assert lhs == rhs
            checks += 1
            # Verify high entries independent of dz (affine in z)
            th_no_dz = mat_add(th_g, mat_scale(mat_comm(th_g, E, Q0), z))
            assert high_entries(lhs) == high_entries(th_no_dz)
            checks += 1

        # 1b. Centrality of I + y E_{1, s+1} and theta(g(I + y E_{1,s+1})) = theta(g) + (dX y) E_{1,s+1}
        y = QX * QX + QPoly(3) * QX * QY + QPoly(5)
        C = mat_elem(n, 0, s, y, Q0, Q1)
        assert mat_mul(g, C, Q0) == mat_mul(C, g, Q0)
        th_gC = mc_form(mat_mul(g, C, Q0), lambda e: e.dX(), Q0, Q1)
        E_cen = mat_zero(n, Q0)
        E_cen[0][s] = y.dX()
        assert th_gC == mat_add(th_g, E_cen)
        checks += 2

    # 1c. Formal polynomial box fiber test (Contact.md:27-29)
    # Vary central coeff c of X in {-R,...,R} while ALL other entries depend on X
    for s in (2, 3):
        n = s + 1
        g0 = mat_id(n, Q0, Q1)
        for r in range(n):
            for c in range(r + 1, n):
                if (r, c) != (0, s):
                    g0[r][c] = QPoly(r + 1) + QPoly(c) * QX + QPoly(r + c) * QX * QX
        # Put a fixed X-dependent part in central entry (missing linear X term)
        g0[0][s] = QPoly(7) + QPoly(2) * QX * QX
        th0_cen = mc_form(g0, lambda e: e.dX(), Q0, Q1)[0][s]
        for R in (1, 2, 5, 10):
            horiz = 0
            for coeff in range(-R, R + 1):
                g_c = mat_mul(g0, mat_elem(n, 0, s, QPoly(coeff) * QX, Q0, Q1), Q0)
                th_c = mc_form(g_c, lambda e: e.dX(), Q0, Q1)
                assert th_c[0][s] == th0_cen + QPoly(coeff)
                if all(e.is_zero() for _, _, e in high_entries(th_c)):
                    horiz += 1
            assert horiz <= 1
            assert Fraction(2 * R + 1 - horiz, 2 * R + 1) >= Fraction(2 * R, 2 * R + 1)
            checks += 1
        # Same fiber test mod p
        for p in (2, 3, 5, 7):
            for R in (1, 3, 8):
                for base_val in range(p):
                    good = sum(1 for c in range(-R, R + 1) if (base_val + c) % p == 0)
                    ceil_bound = (2 * R + 1 + p - 1) // p
                    assert good <= ceil_bound
                    checks += 1

    # 1d. IR54 sec 3 Hermite parameter bound m_l >= L_0 / sigma_l^2 and (1-1/m)^(-1) <= exp(2/m)
    for s in (2, 3, 4):
        L0 = 4 * s * s
        W0 = math.comb(s + 2, 3)
        for q in (1000, 10000):
            for sig_num, sig_den in ((1, 4), (1, 10), (1, 50), (W0, q)):
                sigma = Fraction(sig_num, sig_den)
                if sigma < Fraction(W0, q) or sigma > Fraction(1, 4):
                    continue
                nu = (sigma * q).numerator // (sigma * q).denominator
                assert nu >= W0 >= 4
                # m = ceil(L0 * q / (sigma * nu))
                ratio = Fraction(L0 * q, 1) / (sigma * nu)
                m = (ratio.numerator + ratio.denominator - 1) // ratio.denominator
                bound = Fraction(L0, 1) / (sigma * sigma)
                assert Fraction(m, 1) >= bound
                assert m >= 256
                # Exact rational check: (1 - 1/m)^(-1) <= exp(2/m)
                lhs = Fraction(m, m - 1)
                rhs_lb = exp_rational_lower_bound(Fraction(2, m), terms=8)
                assert lhs < rhs_lb
                checks += 1
    return checks


# ---------------------------------------------------------------------------
# SUITE 2: Zero-Curvature ODE, Term-3 Vanishing, Degree-1 Classification,
#          and Weight-Cascade Degree Collapse
# ---------------------------------------------------------------------------

def suite_2_horizontal_curves_and_cascade():
    checks = 0

    # 2a. Zero-curvature ODE D_Z Phi = partial_c V + [Phi, V] and chain-rule Term-3 vanishing
    #     even with NONCONSTANT z = u(X,Y) + (j + t(X,Y))*v(X,Y)
    test_velocities = [
        # s=2, r=0 (nonconstant coeffs)
        [Q1 + QX, QX + QPoly(2) * QY],
        # s=2, r=1 (nonconstant coeffs)
        [Q1 + QX * QZ, QY + (QPoly(2) + QX) * QZ],
        # s=2, r=2 (nonconstant coeffs)
        [QX + QZ + QX * QZ * QZ, Q1 + QY * QZ + (QX + Q1) * QZ * QZ],
        # s=3, r=0 (nonconstant coeffs)
        [Q1, QX, QY],
        # s=3, r=1 (nonconstant coeffs)
        [Q1 + QZ, QX + QY * QZ, QPoly(2) + QX * QZ],
        # s=4, r=0 (nonconstant coeffs)
        [Q1, QX, QY, Q1 + QX],
        # s=4, r=1 (constant coeffs -> dX V == 0)
        [Q1 + QPoly(2) * QZ, QPoly(3) - QZ, Q1 + QZ, QPoly(2) + QPoly(3) * QZ],
    ]

    for v_list in test_velocities:
        s = len(v_list)
        n = s + 1
        r = max(v.deg_Z() for v in v_list)
        gamma = chen_integrate_horizontal_curve(v_list)
        # Verify horizontality in Z: gamma^(-1) D_Z gamma == V
        V_mat = mat_zero(n, Q0)
        for i, vi in enumerate(v_list):
            V_mat[i][i + 1] = vi
        assert mc_form(gamma, lambda e: e.dZ(), Q0, Q1) == V_mat
        checks += 1

        # Verify deg_Z(gamma^(-1)) == deg_Z(gamma) for horizontal curve with gamma(0)=I
        g_inv = ut_inv(gamma, Q0, Q1)
        assert mat_deg_Z(g_inv) == mat_deg_Z(gamma)
        checks += 1

        # Build nonconstant g in UT_{s+1}(Q[X, Y])
        g = mat_id(n, Q0, Q1)
        for a in range(n):
            for c in range(a + 1, n):
                g[a][c] = QPoly(a + 1) * QX + QPoly(c) * QY
        U = mat_mul(g, gamma, Q0)
        Phi = mc_form(U, lambda e: e.dX(), Q0, Q1)
        # Verify zero-curvature identity: D_Z Phi == dX(V) + [Phi, V]
        lhs_zc = mat_apply(Phi, lambda e: e.dZ())
        rhs_zc = mat_add(mat_apply(V_mat, lambda e: e.dX()), mat_comm(Phi, V_mat, Q0))
        assert lhs_zc == rhs_zc
        checks += 1

        # Verify exact degree bounds on Phi_2 vs naive total degree
        d1_list = [gamma[i][i + 1].deg_Z() if not v_list[i].is_zero() else 0 for i in range(s)]
        d_entry = mat_deg_Z(gamma)
        d_eff = max(
            max(d1_list),
            max(
                (d1_list[i] + d1_list[i + 1] for i in range(s - 1) if v_list[i] and v_list[i + 1]),
                default=0,
            ),
        )
        assert d_eff <= min(d_entry, 2 * (r + 1))
        deg_phi2 = mat_weight_deg_Z(Phi, 2)
        assert deg_phi2 <= d_eff
        dV_is_zero = all(vi.dX().is_zero() for vi in v_list)
        if dV_is_zero:
            assert deg_phi2 <= r + 1
            assert mat_deg_Z(Phi) <= (s - 1) * (r + 1)
        else:
            assert mat_deg_Z(Phi) <= min(2 * d_entry, s * (r + 1))
        checks += 1

        # Verify Chain-Rule Term-3 Vanishing for NONCONSTANT z = u + (j+t)*v with dX(z) != 0
        if s <= 3 and r <= 1:
            z_nc = (Q1 + QX) + (QY + QPoly(2) * QX) * (QPoly(3) + QX * QY)
            assert not z_nc.dX().is_zero()
            gamma_eval = mat_apply(gamma, lambda e: e.eval_Z(z_nc))
            th_full = mc_form(mat_mul(g, gamma_eval, Q0), lambda e: e.dX(), Q0, Q1)
            Phi_eval = mat_apply(Phi, lambda e: e.eval_Z(z_nc))
            assert high_entries(th_full) == high_entries(Phi_eval)
            checks += 1

    # 2b. Exact Degree-1 Classification (s = 3, 4, 5):
    #     Non-adjacent multi-direction degree-1 horizontal curve has deg(Phi_3) = 2 > 1,
    #     yet TWO distinct horizontal nodes force ALL high entries to vanish!
    for s in (3, 4, 5):
        n = s + 1
        # Non-adjacent support: even indices 0, 2, ... (1-based: 1, 3, ...)
        v_nonadj = [((QX + QPoly(i + 1)) if i % 2 == 0 else Q0) for i in range(s)]
        gamma_na = chen_integrate_horizontal_curve(v_nonadj)
        assert mat_deg_Z(gamma_na) == 1
        # Check N^2 == 0
        N = mat_sub(gamma_na, mat_id(n, Q0, Q1))
        N2 = mat_mul(N, N, Q0)
        assert all(e.is_zero() for row in N2 for e in row)
        # Check that deg(Phi_3) ACTUALLY reaches 2 when g = I + X E_{23}
        g_test = mat_elem(n, 1, 2, QX, Q0, Q1)
        Phi_na = mc_form(mat_mul(g_test, gamma_na, Q0), lambda e: e.dX(), Q0, Q1)
        assert mat_weight_deg_Z(Phi_na, 2) == 1
        assert mat_weight_deg_Z(Phi_na, 3) == 2  # Strictly > d = 1!
        # Verify the affine block bound (D = 1, m = 2) STILL HOLDS despite deg(Phi_3) = 2!
        x, y = verify_block_bound_char0(g_test, gamma_na, Q0, Q1, QPoly(2) + QX, 2, 1, lambda e: e.dX())
        assert x == 1 and y == 2  # At Z=0 horizontal, at Z=1 nonhorizontal; (2-1)*2 == 2*1
        checks += 3

    # Verify adjacent degree-1 curve I + Z(E_12 + E_23) is NOT horizontal
    gamma_adj = mat_id(3, Q0, Q1)
    gamma_adj[0][1] = QZ
    gamma_adj[1][2] = QZ
    V_adj = mc_form(gamma_adj, lambda e: e.dZ(), Q0, Q1)
    assert V_adj[0][2] == -QZ  # Nonzero high entry!
    checks += 1

    # 2c. Sharp naive degree realization: deg(Phi_s) == s*(r+1) AND cascade collapse D_eff < deg(Phi_s)
    # Example in UT_4 (s=3, r=0): V = E_12 + X E_23 + Y E_34
    # Here d = 3, deg(Phi_3) = 3, yet D_eff = 2 -> only 3 horizontal nodes (not 4!) suffice!
    v_s3 = [Q1, QX, QY]
    gamma_s3 = chen_integrate_horizontal_curve(v_s3)
    assert mat_deg_Z(gamma_s3) == 3
    Phi_s3 = mc_form(gamma_s3, lambda e: e.dX(), Q0, Q1)
    assert mat_weight_deg_Z(Phi_s3, 2) == 2
    assert mat_weight_deg_Z(Phi_s3, 3) == 3
    assert Phi_s3[0][3] == -Fraction(1, 3) * QY * (QZ ** 3)
    # Verify block bound with D = 2 (STRICTLY < deg(Phi_3) = 3) at m = 3, forward AND reverse!
    verify_block_bound_char0(mat_id(4, Q0, Q1), gamma_s3, Q0, Q1, QPoly(3) + QX, 3, 2, lambda e: e.dX())
    verify_block_bound_char0(mat_id(4, Q0, Q1), gamma_s3, QPoly(3) + QX, Q1, -(QPoly(3) + QX), 3, 2, lambda e: e.dX())
    # Also check s=3, r=0 with V = E_12 + X E_23 + X^2 E_34 where Phi_2 != 0 has deg 2 while Phi_3 == 0:
    gamma_s3b = chen_integrate_horizontal_curve([Q1, QX, QX * QX])
    Phi_s3b = mc_form(gamma_s3b, lambda e: e.dX(), Q0, Q1)
    assert mat_weight_deg_Z(Phi_s3b, 2) == 2 and Phi_s3b[0][3].is_zero()
    # And check cascade collapse on s=4, r=1 (d = 8, naive deg(Phi_4) = 8, D_eff = 4):
    # Pick g = I and V = (1+Z)E_12 + (1+Z)E_23 + (1+Z)E_34 + (1+Z)E_45 (dX V = 0, so Phi = 0)
    # vs g = I + X E_23 (dX V = 0 -> D_2 = r+1 = 2, even though deg(Phi_4) = (4-1)*2 = 6!)
    gamma_s4_c = chen_integrate_horizontal_curve([Q1 + QZ, Q1 + QZ, Q1 + QZ, Q1 + QZ])
    assert mat_deg_Z(gamma_s4_c) == 8
    g_s4 = mat_elem(5, 1, 2, QX, Q0, Q1)
    Phi_s4_c = mc_form(mat_mul(g_s4, gamma_s4_c, Q0), lambda e: e.dX(), Q0, Q1)
    assert mat_weight_deg_Z(Phi_s4_c, 2) == 2  # r + 1 = 2!
    assert mat_weight_deg_Z(Phi_s4_c, 4) == 6  # (s - 1)*(r + 1) = 6!
    # Yet D = 2 (NOT 6!) governs the block inequality at m = 3:
    verify_block_bound_char0(g_s4, gamma_s4_c, Q0, Q1, QPoly(3), 3, 2, lambda e: e.dX())
    checks += 6

    # Sharp naive degree realization up to s = 5, r = 0, 1:
    # V = E_12 + X E_23 + Y E_34 + E_45 + ... (with r = 0 and r = 1)
    for s in (2, 3, 4, 5):
        for r in (0, 1):
            # v_0 = Z^r, v_1 = X*Z^r, v_2 = Z^r, ... so partial_c V = Z^r E_{23}
            # gives nonzero leading coeff at EVERY weight w = 2..s
            vs = [(QX if i == 1 else QPoly(i + 1)) * (QZ ** r) for i in range(s)]
            gam = chen_integrate_horizontal_curve(vs)
            assert mat_deg_Z(gam) == s * (r + 1)
            Ph = mc_form(gam, lambda e: e.dX(), Q0, Q1)
            assert mat_weight_deg_Z(Ph, 2) == 2 * (r + 1)
            # Check naive degree at top weight s (when s=2..5, alternating signs never cancel if coeffs distinct)
            assert mat_weight_deg_Z(Ph, s) == s * (r + 1)
            checks += 2

    return checks


# ---------------------------------------------------------------------------
# SUITE 3: Lowest-Degree (d=2) Counterexamples & Universal Sharp Family
# ---------------------------------------------------------------------------

def suite_3_counterexamples():
    checks = 0

    # 3a. Type I (s=2, d=2, r=1, partial_c gamma = 0):
    #     gamma(Z) = I + Z(Z-1) E_12, g = I + X E_23
    g_t1 = mat_elem(3, 1, 2, QX, Q0, Q1)
    gam_t1 = mat_elem(3, 0, 1, QZ * (QZ - Q1), Q0, Q1)
    # Check at m = 2, t = 2: x = 0, y = 2 (breaks affine bound!)
    x2, y2 = 0, 0
    for j in range(2):
        if not is_horizontal_matrix(mat_mul(g_t1, mat_apply(gam_t1, lambda e: e.eval_Z(j)), Q0), lambda e: e.dX(), Q0, Q1):
            x2 += 1
        if not is_horizontal_matrix(mat_mul(g_t1, mat_apply(gam_t1, lambda e: e.eval_Z(j + 2)), Q0), lambda e: e.dX(), Q0, Q1):
            y2 += 1
    assert x2 == 0 and y2 == 2
    # Check at m = 3, t = 2: x = 1, y = 3 -> violates (m-1)y <= mx (6 > 3), sharp for D=2 ((3-2)*3 == 3*1)
    x3, y3 = verify_block_bound_char0(g_t1, gam_t1, Q0, Q1, QPoly(2), 3, 2, lambda e: e.dX())
    assert x3 == 1 and y3 == 3 and (3 - 1) * y3 > 3 * x3 and (3 - 2) * y3 == 3 * x3
    checks += 2

    # 3b. Type IIa (s=2, d=2, r=0, 1-parameter horizontal subgroup exp(Z(E_12 + X E_23)), denom 2):
    gam_t2a = chen_integrate_horizontal_curve([Q1, QX])
    assert gam_t2a[0][2] == Fraction(1, 2) * QX * QZ * QZ
    assert mat_denom_lcm(gam_t2a) == 2
    g_t2a = mat_elem(3, 1, 2, -Fraction(1, 2) * QX, Q0, Q1)
    Phi_t2a = mc_form(mat_mul(g_t2a, gam_t2a, Q0), lambda e: e.dX(), Q0, Q1)
    assert Phi_t2a[0][2] == -Fraction(1, 2) * QZ * (QZ - Q1)
    # At m = 2, t = 2: x = 0, y = 2
    in_h = [is_horizontal_matrix(mat_mul(g_t2a, mat_apply(gam_t2a, lambda e: e.eval_Z(j)), Q0), lambda e: e.dX(), Q0, Q1) for j in (0, 1)]
    out_h = [is_horizontal_matrix(mat_mul(g_t2a, mat_apply(gam_t2a, lambda e: e.eval_Z(j + 2)), Q0), lambda e: e.dX(), Q0, Q1) for j in (0, 1)]
    assert in_h == [True, True] and out_h == [False, False]
    # At m = 3, t = 2: sharp for D = 2
    x3, y3 = verify_block_bound_char0(g_t2a, gam_t2a, Q0, Q1, QPoly(2), 3, 2, lambda e: e.dX())
    assert x3 == 1 and y3 == 3
    checks += 3

    # 3c. Type IIb & Universal Integral Family gamma_D(Z) in UT_3(Z[X, Z]) for D = 2..5
    #     ZERO denominators! Exact horizontality! Exact equality (m-D)*y == m*x!
    for D in (2, 3, 4, 5):
        q = poly_from_roots_Q(range(D))
        qp = q.dZ()
        gam_D = mat_id(3, Q0, Q1)
        gam_D[0][1] = QZ
        gam_D[1][2] = -QX * qp
        gam_D[0][2] = QX * (q - QZ * qp)
        # Zero denominators!
        assert mat_denom_lcm(gam_D) == 1
        assert mat_deg_Z(gam_D) == D
        # Exact horizontality in Z!
        V_D = mc_form(gam_D, lambda e: e.dZ(), Q0, Q1)
        assert V_D[0][2].is_zero()
        # Exact Maurer-Cartan central entry equals q(Z) = prod_{k=0}^{D-1}(Z-k)
        Phi_D = mc_form(gam_D, lambda e: e.dX(), Q0, Q1)
        assert Phi_D[0][2] == q
        # Total breakdown at m = D, t = D: x = 0, y = D
        in_bad = sum(not is_horizontal_matrix(mat_apply(gam_D, lambda e: e.eval_Z(j)), lambda e: e.dX(), Q0, Q1) for j in range(D))
        out_bad = sum(not is_horizontal_matrix(mat_apply(gam_D, lambda e: e.eval_Z(j + D)), lambda e: e.dX(), Q0, Q1) for j in range(D))
        assert in_bad == 0 and out_bad == D
        # Exact sharpness (m - D)*y == m*x for m = D+1 .. D+5
        for m in range(D + 1, D + 6):
            xm, ym = verify_block_bound_char0(mat_id(3, Q0, Q1), gam_D, Q0, Q1, QPoly(D), m, D, lambda e: e.dX())
            assert xm == m - D and ym == m and (m - D) * ym == m * xm
            checks += 1
        checks += 3

    # 3d. End-to-End Transcendental Central-Shift Counterexample CE-E2E-1:
    #     8 layers, d = 2, m = 2, epsilon = 0, PURE Z[X, Z] (zero denominators!), t = +-1:
    #     (I, I) in UT_3(Z)^2  -->  (I + 4*X*E_13, I + 4*X*E_13)
    def gadget_d2_pure_Z(pair, edge_i, w_poly):
        assert pair[0] == pair[1]
        M = pair[0]
        # Layer A: p_1(Z) = w * Z * (Z - 1), j in {0, 1}, t = -1 -> outputs (2w, 0)
        p1 = w_poly * QZ * (QZ - Q1)
        gam1 = mat_elem(3, edge_i, edge_i + 1, p1, Q0, Q1)
        assert mat_denom_lcm(gam1) == 1 and mat_deg_Z(gam1) == 2
        assert mc_form(gam1, lambda e: e.dZ(), Q0, Q1)[0][2].is_zero()
        in1 = [mat_mul(M, mat_apply(gam1, lambda e: e.eval_Z(j)), Q0) for j in (0, 1)]
        assert in1 == pair
        out1 = [mat_mul(M, mat_apply(gam1, lambda e: e.eval_Z(j - 1)), Q0) for j in (0, 1)]
        # Free reordering: swap (2w, 0) -> (0, 2w)
        reord = [out1[1], out1[0]]
        # Layer B: p_2(Z) = w * (-Z^2 + 3*Z), j in {0, 1}, t = +1 -> outputs (2w, 2w)
        p2 = w_poly * (QPoly(3) * QZ - QZ * QZ)
        gam2 = mat_elem(3, edge_i, edge_i + 1, p2, Q0, Q1)
        assert mat_denom_lcm(gam2) == 1 and mat_deg_Z(gam2) == 2
        assert mc_form(gam2, lambda e: e.dZ(), Q0, Q1)[0][2].is_zero()
        in2 = [mat_mul(M, mat_apply(gam2, lambda e: e.eval_Z(j)), Q0) for j in (0, 1)]
        assert in2 == reord
        out2 = [mat_mul(M, mat_apply(gam2, lambda e: e.eval_Z(j + 1)), Q0) for j in (0, 1)]
        expected = mat_mul(M, mat_elem(3, edge_i, edge_i + 1, QPoly(2) * w_poly, Q0, Q1), Q0)
        assert out2 == [expected, expected]
        return out2

    I3 = mat_id(3, Q0, Q1)
    cur = [I3, I3]
    assert all(is_horizontal_matrix(g, lambda e: e.dX(), Q0, Q1) for g in cur)
    cur = gadget_d2_pure_Z(cur, 0, QX)
    cur = gadget_d2_pure_Z(cur, 1, Q1)
    cur = gadget_d2_pure_Z(cur, 0, -QX)
    cur = gadget_d2_pure_Z(cur, 1, -Q1)
    target_4X = mat_elem(3, 0, 2, QPoly(4) * QX, Q0, Q1)
    assert cur == [target_4X, target_4X]
    assert all(mc_form(g, lambda e: e.dX(), Q0, Q1)[0][2] == QPoly(4) for g in cur)
    checks += 4

    # 3e. CE-E2E-2: Over Q[X,Z] (denom 2 only), 8 layers, d=2, m=2, t=+-1:
    #     (I, I) --> (I + X E_13, I + X E_13) with theta = E_13
    def gadget_d2_half(pair, edge_i, w_poly):
        assert pair[0] == pair[1]
        M = pair[0]
        half_w = Fraction(1, 2) * w_poly
        p1 = half_w * QZ * (QZ - Q1)
        gam1 = mat_elem(3, edge_i, edge_i + 1, p1, Q0, Q1)
        assert mat_deg_Z(gam1) == 2 and mc_form(gam1, lambda e: e.dZ(), Q0, Q1)[0][2].is_zero()
        assert [mat_mul(M, mat_apply(gam1, lambda e: e.eval_Z(j)), Q0) for j in (0, 1)] == pair
        out1 = [mat_mul(M, mat_apply(gam1, lambda e: e.eval_Z(j - 1)), Q0) for j in (0, 1)]
        reord = [out1[1], out1[0]]
        p2 = half_w * (QPoly(3) * QZ - QZ * QZ)
        gam2 = mat_elem(3, edge_i, edge_i + 1, p2, Q0, Q1)
        assert mat_deg_Z(gam2) == 2 and mc_form(gam2, lambda e: e.dZ(), Q0, Q1)[0][2].is_zero()
        assert [mat_mul(M, mat_apply(gam2, lambda e: e.eval_Z(j)), Q0) for j in (0, 1)] == reord
        out2 = [mat_mul(M, mat_apply(gam2, lambda e: e.eval_Z(j + 1)), Q0) for j in (0, 1)]
        expected = mat_mul(M, mat_elem(3, edge_i, edge_i + 1, w_poly, Q0, Q1), Q0)
        assert out2 == [expected, expected]
        return out2

    cur2 = [I3, I3]
    cur2 = gadget_d2_half(cur2, 0, QX)
    cur2 = gadget_d2_half(cur2, 1, Q1)
    cur2 = gadget_d2_half(cur2, 0, -QX)
    cur2 = gadget_d2_half(cur2, 1, -Q1)
    target_X = mat_elem(3, 0, 2, QX, Q0, Q1)
    assert cur2 == [target_X, target_X]
    assert all(mc_form(g, lambda e: e.dX(), Q0, Q1)[0][2] == Q1 for g in cur2)
    checks += 4

    # 3f. CE-E2E-3: Pure Z[X, Z], 4 layers, d = 3, m = 2, t = 2:
    #     p_3(Z) = Z(Z-1)(7 - 2Z) sends (0,0) -> (6,6)
    p3_int = QZ * (QZ - Q1) * (QPoly(7) - QPoly(2) * QZ)
    assert p3_int.eval_Z(0) == Q0 and p3_int.eval_Z(1) == Q0
    assert p3_int.eval_Z(2) == QPoly(6) and p3_int.eval_Z(3) == QPoly(6)
    cur3 = [I3, I3]
    for edge_i, w_poly in ((0, QX), (1, Q1), (0, -QX), (1, -Q1)):
        M = cur3[0]
        gam3 = mat_elem(3, edge_i, edge_i + 1, w_poly * p3_int, Q0, Q1)
        assert mat_denom_lcm(gam3) == 1 and mat_deg_Z(gam3) == 3
        assert mc_form(gam3, lambda e: e.dZ(), Q0, Q1)[0][2].is_zero()
        assert [mat_mul(M, mat_apply(gam3, lambda e: e.eval_Z(j)), Q0) for j in (0, 1)] == cur3
        cur3 = [mat_mul(M, mat_apply(gam3, lambda e: e.eval_Z(j + 2)), Q0) for j in (0, 1)]
    target_36X = mat_elem(3, 0, 2, QPoly(36) * QX, Q0, Q1)
    assert cur3 == [target_36X, target_36X]
    checks += 4

    return checks


# ---------------------------------------------------------------------------
# SUITE 4: Mass Recurrence & Parallel Batching Across Degrees and Primes
# ---------------------------------------------------------------------------

def suite_4_mass_recurrence():
    checks = 0

    # 4a. Exhaustive char-p sharp root count & block inequality across primes and degrees
    #     Test ALL polynomials of degree <= D over F_p and ALL shifts t in F_p!
    exhaustive_configs = [
        (3, 1), (3, 2),
        (5, 1), (5, 2), (5, 3),
        (7, 1), (7, 2),
    ]
    for p, D in exhaustive_configs:
        for m in range(D + 1, 2 * p + 3):
            n0 = n_zero_char_p(m, D, p)
            max_zeros_seen = 0
            # Exhaust all coefficient tuples (c_0, ..., c_D) in F_p^{D+1}
            for coeffs in product(range(p), repeat=D + 1):
                if all(c == 0 for c in coeffs):
                    continue
                # Precompute values on F_p
                vals = []
                for r in range(p):
                    v = 0
                    rp = 1
                    for c in coeffs:
                        v = (v + c * rp) % p
                        rp = (rp * r) % p
                    vals.append(v)
                x = sum(1 for j in range(m) if vals[j % p] != 0)
                zeros = m - x
                if zeros > max_zeros_seen:
                    max_zeros_seen = zeros
                for t in range(p):
                    y = sum(1 for j in range(m) if vals[(j + t) % p] != 0)
                    assert (m - n0) * y <= m * x
            assert max_zeros_seen == n0  # Exact sharpness of N_zero(m, D, p)!
            checks += 1

    # Verify strict improvement of N_zero(m, D, p) over D * ceil(m/p) when 0 < (m % p) < D
    for p in (5, 7, 11, 13):
        for D in range(2, min(p, 5)):
            m = p + 1  # m % p == 1 < D
            n0 = n_zero_char_p(m, D, p)
            coarse = D * ((m + p - 1) // p)
            assert n0 == D + 1 < 2 * D == coarse
            checks += 1

    # 4b. Concrete multi-layer interleaved path mass-recurrence simulation (exact Fractions)
    #     Includes heterogeneous parallel blocks (varying m_k, nu_k, D_k), inert blocks,
    #     uniform repetitions, reorderings, and concrete permutation mismatches eps_r.
    def list_bad_frac(lst):
        bad = sum(1 for g in lst if not is_horizontal_matrix(g, lambda e: e.dX(), Q0, Q1))
        return Fraction(bad, len(lst))

    # Build a concrete 3-layer path with exact matrices in UT_3(Q[X]):
    # Start with N = 12 horizontal masks: 12 copies of I3 (b_0 = 0)
    I3 = mat_id(3, Q0, Q1)
    bad_mask = mat_elem(3, 0, 2, QX, Q0, Q1)  # theta = E_13 (nonhorizontal)
    L0_list = [I3] * 12
    b0 = list_bad_frac(L0_list)
    assert b0 == 0

    # Permutation mismatch eps_0 = 3/12 = 1/4: replace 3 copies with sharp inputs for Layer 1
    # Layer 1 partitions 12 masks into 3 parallel blocks:
    #   Block 1 (m=3, nu=1, D=2, active): gamma_2(Z) at j=0,1,2 -> 1 nonhorizontal input (j=2), 3 outputs (t=2)
    #   Block 2 (m=4, nu=1, D=1, active): I + Z E_12 on g = I + X E_23 -> 3 nonhorizontal inputs (j=1,2,3)?
    #     Wait: to use only 3 mismatches total, let Block 2 have 2 mismatches (out of 5?):
    #     Actually, let's partition 12 = 3 (active D=2,m=3,nu=1) + 4 (active D=1,m=4,nu=1, all horizontal!) + 5 (inert!)
    #     On Block 1 (m=3, D=2): inputs gamma_2(0), gamma_2(1), gamma_2(2) -> 2 horiz, 1 nonhoriz!
    #       Notice gamma_2(0), gamma_2(1) are ALREADY horizontal; only gamma_2(2) is nonhorizontal!
    #       Wait: permutation mismatch replaces masks (not just nonhorizontal ones), so replacing 3 masks costs eps_0 = 3/12 = 1/4.
    q2 = poly_from_roots_Q((0, 1))
    gam2 = mat_id(3, Q0, Q1)
    gam2[0][1] = QZ
    gam2[1][2] = -QX * q2.dZ()
    gam2[0][2] = QX * (q2 - QZ * q2.dZ())

    L0_tilde = [mat_apply(gam2, lambda e: e.eval_Z(j)) for j in range(3)] + [I3] * 9
    eps_0 = Fraction(sum(1 for a, b in zip(L0_list, L0_tilde) if a != b), len(L0_list))
    assert eps_0 == Fraction(3, 12)  # All 3 replaced masks differ from I3
    b0_tilde = list_bad_frac(L0_tilde)
    assert b0_tilde == Fraction(1, 12) <= b0 + eps_0

    # Layer 1: Block 1 (indices 0..2, m=3, D=2, t=2 -> lambda=3),
    #          Block 2 (indices 3..6, m=4, D=1, t=2 on I3 -> lambda=4/3),
    #          Block 3 (indices 7..11, inert -> lambda=1)
    # Worst multiplier Lambda_1 = max(3, 4/3, 1) = 3
    Lambda_1 = Fraction(3, 1)
    gam_lin = mat_elem(3, 0, 1, QZ, Q0, Q1)
    L1 = (
        [mat_apply(gam2, lambda e: e.eval_Z(j + 2)) for j in range(3)]
        + [mat_apply(gam_lin, lambda e: e.eval_Z(j + 2)) for j in range(4)]
        + L0_tilde[7:12]
    )
    b1 = list_bad_frac(L1)
    assert b1 == Fraction(3, 12) == Lambda_1 * b0_tilde  # Exact block-level sharpness!

    # Uniform repetition x2 (leaves b invariant) + reordering (leaves b invariant)
    L1_rep = L1 + L1
    assert list_bad_frac(L1_rep) == b1
    # Reorder so the 6 nonhorizontal masks are spread into Layer 2 blocks
    L1_reord = list(reversed(L1_rep))
    assert list_bad_frac(L1_reord) == b1

    # Permutation mismatch eps_1 = 2/24 = 1/12
    L1_tilde = list(L1_reord)
    # Replace indices 0, 1 with nonhorizontal bad_mask (both were horizontal I3)
    assert is_horizontal_matrix(L1_tilde[0], lambda e: e.dX(), Q0, Q1)
    assert is_horizontal_matrix(L1_tilde[1], lambda e: e.dX(), Q0, Q1)
    L1_tilde[0] = bad_mask
    L1_tilde[1] = bad_mask
    eps_1 = Fraction(2, 24)
    b1_tilde = list_bad_frac(L1_tilde)
    assert b1_tilde == b1 + eps_1 == Fraction(8, 24)

    # Layer 2: 6 parallel blocks of (m=4, nu=1, D=1, lambda=4/3) using linear move I + Z E_12, t=3
    #          Every mask in L1_tilde is treated as basepoint of a 4-node block? No, group consecutive 4s:
    #          Just use inert blocks on indices 0..19 and one active (m=4, D=1, t=1) block on indices 20..23
    #          Wait: to make the active block valid, match its inputs to g*(I + j E_12):
    #          Instead, put g*(I + j E_12) on indices 20..23 via eps_1!
    g_h = mat_elem(3, 1, 2, QX, Q0, Q1)
    L1_tilde2 = list(L1_reord)
    L1_tilde2[0] = bad_mask
    for j in range(4):
        L1_tilde2[20 + j] = mat_mul(g_h, mat_elem(3, 0, 1, QPoly(j), Q0, Q1), Q0)
    eps_1b = Fraction(sum(1 for a, b in zip(L1_reord, L1_tilde2) if a != b), len(L1_reord))
    b1_tilde2 = list_bad_frac(L1_tilde2)
    assert b1_tilde2 <= b1 + eps_1b

    Lambda_2 = Fraction(4, 3)  # max(1 for inert, 4/(4-1)=4/3 for active m=4, D=1)
    L2 = L1_tilde2[:20] + [mat_mul(g_h, mat_elem(3, 0, 1, QPoly(j + 1), Q0, Q1), Q0) for j in range(4)]
    b2 = list_bad_frac(L2)
    assert b2 <= Lambda_2 * b1_tilde2

    # Final mismatch eps_2 = 1/24
    L2_tilde = list(L2)
    L2_tilde[2] = bad_mask
    eps_2 = Fraction(sum(1 for a, b in zip(L2, L2_tilde) if a != b), len(L2))
    b_final = list_bad_frac(L2_tilde)

    b_causal = b0 * Lambda_1 * Lambda_2 + eps_0 * Lambda_1 * Lambda_2 + eps_1b * Lambda_2 + eps_2
    b_coarse = (b0 + eps_0 + eps_1b + eps_2) * Lambda_1 * Lambda_2
    assert b_final <= b_causal < b_coarse
    checks += 6

    # 4c. Exact equality attainment of the causal mass recurrence (strictly sharper than coarse!)
    #     Abstract exact mass test + concrete realization:
    #     Layer 1 (m=3, D=1 -> Lambda_1 = 3/2), Layer 2 (m=4, D=1 -> Lambda_2 = 4/3)
    #     Take b0 = 0, eps_0 = 2/6 = 1/3 (2 bad out of 6 = 2 blocks of m=3, 1 bad in each?
    #     For sharp Layer 1: block of m=3 with x=2 bad, y=3 bad -> 2/3 -> 1, so wait:
    #     Take N=12: 1 active block of m=3 (x=2, y=3) + 9 inert I3 -> b0_tilde=2/12=1/6, b1=3/12=1/4 = (3/2)*(1/6)
    #     Then eps_1 = 1/12 (add 1 bad mask at the END, no Layer 2) -> b_final = 1/4 + 1/12 = 1/3
    #     Causal RHS = (1/6)*(3/2) + 1/12 = 1/3 == b_final!
    #     Coarse RHS = (1/6 + 1/12)*(3/2) = 3/8 > 1/3!
    S0 = [I3] * 12
    # Start with 2 mismatches in block 0..2: g_h*(I + j E_12) for j=0,1,2 (wait: j=0 is horiz, j=1,2 nonhoriz;
    # to have eps_0 == 2/12 EXACTLY, take g_base = I3 on j=0 -> wait, g_h != I3!
    # So instead start S0 with g_h on index 0 and I3 on indices 1..11 — STILL 100% horizontal (b0 = 0)!)
    S0_horiz = [g_h] + [I3] * 11
    assert list_bad_frac(S0_horiz) == 0
    S0_t = [mat_mul(g_h, mat_elem(3, 0, 1, QPoly(j), Q0, Q1), Q0) for j in range(3)] + [I3] * 9
    e0 = Fraction(sum(1 for a, b in zip(S0_horiz, S0_t) if a != b), 12)
    assert e0 == Fraction(2, 12)  # Indices 1, 2 only!
    assert list_bad_frac(S0_t) == Fraction(2, 12)
    S1 = [mat_mul(g_h, mat_elem(3, 0, 1, QPoly(j + 1), Q0, Q1), Q0) for j in range(3)] + [I3] * 9
    assert list_bad_frac(S1) == Fraction(3, 12)
    S1_t = list(S1)
    S1_t[11] = bad_mask
    e1 = Fraction(1, 12)
    bf = list_bad_frac(S1_t)
    L1_mult = Fraction(3, 2)
    causal_exact = Fraction(0) * L1_mult + e0 * L1_mult + e1
    coarse_exact = (Fraction(0) + e0 + e1) * L1_mult
    assert bf == causal_exact == Fraction(1, 3)
    assert causal_exact < coarse_exact == Fraction(3, 8)
    checks += 3

    # 4d. Exact rational analytic exponential bound (1 - D/m)^(-1) <= exp(2*D/m) for all 0 < D/m <= 1/2
    for D in (1, 2, 3, 4, 5):
        for m in range(2 * D, 2 * D + 12):
            x = Fraction(D, m)
            assert Fraction(m, m - D) < exp_rational_lower_bound(2 * x, terms=10)
            checks += 1

    # 4e. Pullback Hermite ratio check: if m_l >= (r+1)*L0/sigma_l^2 and D_l <= 2*(r+1),
    #     then D_l / m_l <= 2*sigma_l^2 / L0 (INDEPENDENT of r!)
    for s in (2, 3, 4):
        L0 = 4 * s * s
        for r in (0, 1, 2, 5, 10):
            D_l = 2 * (r + 1)
            for sig in (Fraction(1, 4), Fraction(1, 16), Fraction(1, 64)):
                m_min_frac = Fraction((r + 1) * L0, 1) / (sig * sig)
                m_l = (m_min_frac.numerator + m_min_frac.denominator - 1) // m_min_frac.denominator
                assert Fraction(D_l, m_l) <= Fraction(2, L0) * sig * sig <= Fraction(1, 128)
                assert Fraction(m_l, m_l - D_l) < exp_rational_lower_bound(Fraction(4, L0) * sig * sig, terms=8)
                checks += 1

    return checks


# ---------------------------------------------------------------------------
# SUITE 5: Denominator & Valuation Risk Checks (D1-D4)
# ---------------------------------------------------------------------------

def suite_5_denominator_and_valuation_risks():
    checks = 0

    # 5a. Risk D1: Chen iterated-integral factorial denominators
    for s in (2, 3, 4, 5):
        for r in (0, 1, 2):
            v_mon = [QZ ** r for _ in range(s)]
            gam_mon = chen_integrate_horizontal_curve(v_mon)
            for w in range(1, s + 1):
                entry = gam_mon[0][w]
                expected_den = ((r + 1) ** w) * math.factorial(w)
                assert entry == Fraction(1, expected_den) * (QZ ** (w * (r + 1)))
                for p in (2, 3, 5, 7):
                    vp_actual = v_p(entry.denom_lcm(), p)
                    vp_expected = w * v_p(r + 1, p) + v_p(math.factorial(w), p)
                    assert vp_actual == vp_expected
                    checks += 1
            # For r = 0, exact LCM of all denominators in exp(Z V) is s!
            if r == 0:
                assert mat_denom_lcm(gam_mon) == math.factorial(s)
                checks += 1
        # General non-monomial velocity v_i(Z) = 1 + Z + Z^2 (r = 2): check Q_w(r) LCM divisibility
        v_gen = [Q1 + QZ + QZ * QZ for _ in range(s)]
        gam_gen = chen_integrate_horizontal_curve(v_gen)
        q_bound = 1
        for w in range(1, s + 1):
            step_lcm = 1
            for k in range(1, w * 3 + 1):
                step_lcm = math.lcm(step_lcm, k)
            q_bound *= step_lcm
            entry_den = gam_gen[0][w].denom_lcm()
            assert q_bound % entry_den == 0
            checks += 1

    # 5b. Risk D2: Positive-characteristic breakdowns (p = 2, 3, 5, 7)
    for p in (2, 3, 5, 7):
        z0, z1 = FpPoly(p, 0), FpPoly(p, 1)
        Xp = FpPoly(p, {(1, 0, 0): 1})
        Yp = FpPoly(p, {(0, 1, 0): 1})
        Zp = FpPoly(p, {(0, 0, 1): 1})

        # (i) Frobenius horizontal curve: gamma(Z) = I + X*(Z^(p^2) - Z^p) E_13
        gam_frob = mat_elem(3, 0, 2, Xp * ((Zp ** (p * p)) - (Zp ** p)), z0, z1)
        # Strictly horizontal in Z (D_Z gamma == 0!)
        assert mc_form(gam_frob, lambda e: e.dZ(), z0, z1) == mat_zero(3, z0)
        # At ALL integer nodes j = 0..3p-1: horizontal (x = 0); at j + Y: nonhorizontal (y = 3p)
        m_test = 3 * p
        in_bad = sum(
            not is_horizontal_matrix(mat_apply(gam_frob, lambda e: e.eval_Z(j)), lambda e: e.dX(), z0, z1)
            for j in range(m_test)
        )
        out_bad = sum(
            not is_horizontal_matrix(mat_apply(gam_frob, lambda e: e.eval_Z(FpPoly(p, j) + Yp)), lambda e: e.dX(), z0, z1)
            for j in range(m_test)
        )
        assert in_bad == 0 and out_bad == m_test
        checks += 2

        # (ii) Degree-p curve gamma(Z) = I + (Z^p - Z) E_12, g = I + X E_23
        gam_dp = mat_elem(3, 0, 1, (Zp ** p) - Zp, z0, z1)
        g_p = mat_elem(3, 1, 2, Xp, z0, z1)
        assert mc_form(gam_dp, lambda e: e.dZ(), z0, z1)[0][2].is_zero()
        in_bad2 = sum(
            not is_horizontal_matrix(mat_mul(g_p, mat_apply(gam_dp, lambda e: e.eval_Z(j)), z0), lambda e: e.dX(), z0, z1)
            for j in range(m_test)
        )
        out_bad2 = sum(
            not is_horizontal_matrix(mat_mul(g_p, mat_apply(gam_dp, lambda e: e.eval_Z(FpPoly(p, j) + Yp)), z0), lambda e: e.dX(), z0, z1)
            for j in range(m_test)
        )
        assert in_bad2 == 0 and out_bad2 == m_test
        checks += 2

        # (iii) Weight-3 cascade breakdown at deg(Phi_3) = p in UT_4(F_p(X)[Z])
        gam_w3 = mat_elem(4, 0, 3, Xp * (Zp ** p), z0, z1)
        assert mc_form(gam_w3, lambda e: e.dZ(), z0, z1) == mat_zero(4, z0)
        Phi_w3 = mc_form(gam_w3, lambda e: e.dX(), z0, z1)
        assert Phi_w3[0][2].is_zero() and Phi_w3[1][3].is_zero()  # Phi_2 == 0!
        assert Phi_w3[0][3].dZ().is_zero()  # D_Z Phi_3 == 0!
        assert Phi_w3[0][3] == (Zp ** p) and not Phi_w3[0][3].is_zero()  # Yet nonconstant!
        checks += 1

    # (iv) Positive char-p verification when D < p AND deg_Z(Phi) < p:
    for p in (5, 7):
        z0, z1 = FpPoly(p, 0), FpPoly(p, 1)
        Xp = FpPoly(p, {(1, 0, 0): 1})
        Yp = FpPoly(p, {(0, 1, 0): 1})
        Zp = FpPoly(p, {(0, 0, 1): 1})
        # Type IIb integral curve gamma_2 reduced mod p (deg 2 < p)
        gam2_p = mat_id(3, z0, z1)
        gam2_p[0][1] = Zp
        gam2_p[1][2] = Xp * (z1 - FpPoly(p, 2) * Zp)
        gam2_p[0][2] = -Xp * Zp * Zp
        for m in range(3, 2 * p + 2):
            x, y, n0 = verify_block_bound_char_p(p, mat_id(3, z0, z1), gam2_p, z0, z1, Yp, m, 2)
            assert x == m - n0 and y == m  # Exact sharpness over F_p!
            checks += 1

    # 5c. Risk D3: Prime-power ring Z/p^(a+1)Z Vandermonde determinant & valuation loss
    # (i) Superfactorial Vandermonde determinant det V(0, 1, ..., D) = prod_{k=1}^D k!
    for D in range(1, 7):
        det_v = 1
        for r in range(D + 1):
            for c in range(r + 1, D + 1):
                det_v *= (c - r)
        superfact = 1
        for k in range(1, D + 1):
            superfact *= math.factorial(k)
        assert det_v == superfact
        for p in (2, 3, 5, 7):
            assert v_p(det_v, p) == sum(v_p(math.factorial(k), p) for k in range(1, D + 1))
            if p > D:
                assert v_p(det_v, p) == 0
            else:
                assert v_p(det_v, p) > 0
            checks += 1

    # (ii) Exhaustive Unit-Vandermonde verification for p > D over Z/p^k Z
    for p, k, D in ((3, 2, 2), (5, 2, 2), (3, 3, 2)):
        mod = p ** k
        # Nodes 0, 1, ..., D are pairwise incongruent mod p since p > D
        nodes = tuple(range(D + 1))
        for coeffs in product(range(mod), repeat=D + 1):
            vanishes = all(
                sum(coeffs[r] * (z ** r) for r in range(D + 1)) % mod == 0
                for z in nodes
            )
            if vanishes:
                assert all(c == 0 for c in coeffs)
        checks += 1

    # (iii) Explicit valuation-loss polynomials over Z/p^k Z when p <= D
    #       (p=2, D=2, mod 4): 2*Z*(Z-1) vanishes at ALL integers mod 4
    #       (p=3, D=3, mod 9): 3*Z*(Z-1)*(Z-2) vanishes at ALL integers mod 9
    #       (p=2, D=4, mod 16): 2*Z*(Z-1)*(Z-2)*(Z-3) vanishes at ALL integers mod 16
    val_loss_cases = [
        (2, 2, 4, (0, -2, 2)),                # 2*Z*(Z-1)
        (3, 3, 9, (0, 6, -9, 3)),             # 3*Z*(Z-1)*(Z-2) = 3Z^3 - 9Z^2 + 6Z
        (2, 4, 16, (0, -12, 22, -12, 2)),     # 2*Z*(Z-1)*(Z-2)*(Z-3)
    ]
    for p, D, mod, coeffs in val_loss_cases:
        assert any(c % mod != 0 for c in coeffs)
        for j in range(mod):
            val = sum(coeffs[r] * (j ** r) for r in range(len(coeffs))) % mod
            assert val == 0
        checks += 1

    # (iv) Non-integral shift escape (v = p, t = 1/p) extending Split.md:43 to degree d = 2
    for p in (3, 5, 7):
        # gamma(Z) = I + Z^2 E_23, g = I + E_12, u = 0, v = p, t = 1/p
        # Input offsets: z_in = j*p => z_in^2 = j^2 * p^2 == 0 mod p (all inputs == g mod p!)
        # Output offsets: z_out = (j + 1/p)*p = j*p + 1 => z_out^2 == 1 mod p (all outputs != g mod p!)
        for j in range(2 * p):
            z_in = Fraction(j * p, 1)
            z_out = (Fraction(j, 1) + Fraction(1, p)) * Fraction(p, 1)
            assert z_in.denominator == 1 and z_out.denominator == 1
            assert (z_in.numerator ** 2) % p == 0
            assert (z_out.numerator ** 2) % p == 1
        checks += 1

    # 5d. Risk D4: Carnot-weight pullback degree amplification
    #     For horizontal curve gamma(Z) of velocity degree r, Carnot-weight-w entry has Z-deg <= w*(r+1),
    #     so any monomial of Carnot weight M = sum w_k in entries of gamma(Z) has Z-deg <= M*(r+1).
    for r in (0, 1, 2):
        vs = [(QPoly(i + 1)) * (QZ ** r) for i in range(3)]  # UT_4 (s=3)
        gam = chen_integrate_horizontal_curve(vs)
        for a1, c1, a2, c2 in ((0, 1, 1, 3), (0, 2, 1, 4), (0, 3, 0, 1)):
            if c1 > 3 or c2 > 3:
                continue
            w1 = c1 - a1
            w2 = c2 - a2
            prod_poly = gam[a1][c1] * gam[a2][c2]
            assert prod_poly.deg_Z() == (w1 + w2) * (r + 1)
            checks += 1

    return checks


# ---------------------------------------------------------------------------
# SUITE 6: Six Deliberate Mutated Failing Negative Controls (NC1-NC6)
# ---------------------------------------------------------------------------

def suite_6_negative_controls():
    nc_passed = 0

    def must_fail(name, fn):
        nonlocal nc_passed
        try:
            fn()
        except AssertionError:
            nc_passed += 1
            return
        raise RuntimeError(f"NEGATIVE CONTROL FAILED TO REJECT: {name}")

    # NC1: Dropped horizontality in Z (Term-3 escape): gamma(Z) = I + Z E_13, g = I, t = X
    def nc1():
        gam_nonh = mat_elem(3, 0, 2, QZ, Q0, Q1)
        # Even if we skip the horizontality check and test the block inequality directly:
        x = sum(not is_horizontal_matrix(mat_apply(gam_nonh, lambda e: e.eval_Z(j)), lambda e: e.dX(), Q0, Q1) for j in range(5))
        y = sum(not is_horizontal_matrix(mat_apply(gam_nonh, lambda e: e.eval_Z(QPoly(j) + QX)), lambda e: e.dX(), Q0, Q1) for j in range(5))
        assert (5 - 1) * y <= 5 * x  # Must fail: 4*5 = 20 > 0!
    must_fail("NC1_dropped_horizontality_term3_escape", nc1)

    # Also verify verify_block_bound_char0 rejects gamma(Z) = I + Z E_13 at the horizontality gate
    must_fail(
        "NC1b_horizontality_gate",
        lambda: verify_block_bound_char0(mat_id(3, Q0, Q1), mat_elem(3, 0, 2, QZ, Q0, Q1), Q0, Q1, QX, 5, 1, lambda e: e.dX()),
    )

    # NC2a: Dropped degree adaptation (apply original Contact.md D=1 affine bound to d=2 curve at m=3)
    def nc2a():
        q2 = poly_from_roots_Q((0, 1))
        gam2 = mat_id(3, Q0, Q1)
        gam2[0][1] = QZ
        gam2[1][2] = -QX * q2.dZ()
        gam2[0][2] = QX * (q2 - QZ * q2.dZ())
        # Passes m=3 > D=1 and horizontality; FAILS numerical inequality (3-1)*3 = 6 > 3*1 = 3!
        verify_block_bound_char0(mat_id(3, Q0, Q1), gam2, Q0, Q1, QPoly(2), 3, 1, lambda e: e.dX())
    must_fail("NC2a_unadapted_affine_bound_on_deg2_m3", nc2a)

    # NC2b: Dropped admission floor m > D (at m = 2, D = 2 -> b_in = 0, b_out = 1, breaks affine bound m=2, D=1)
    def nc2b():
        q2 = poly_from_roots_Q((0, 1))
        gam2 = mat_id(3, Q0, Q1)
        gam2[0][1] = QZ
        gam2[1][2] = -QX * q2.dZ()
        gam2[0][2] = QX * (q2 - QZ * q2.dZ())
        # Passes m=2 > D=1 and horizontality; FAILS numerical inequality (2-1)*2 = 2 > 2*0 = 0!
        verify_block_bound_char0(mat_id(3, Q0, Q1), gam2, Q0, Q1, QPoly(2), 2, 1, lambda e: e.dX())
    must_fail("NC2b_unadapted_affine_bound_on_deg2_m2_zero_to_one", nc2b)

    # NC3: Dropped left-vs-right invariance (left multiplication gamma(z) * g with g = I + E_23, t = X)
    def nc3():
        g_const = mat_elem(3, 1, 2, Q1, Q0, Q1)
        gam_lin = mat_elem(3, 0, 1, QZ, Q0, Q1)
        verify_left_mult_block(g_const, gam_lin, Q0, Q1, QX, 4, 1)
    must_fail("NC3_left_multiplication_breaks_left_horizontality", nc3)

    # NC4a & NC4b: Dropped char-0 / deg<p guard (Frobenius horizontal curve over F_3(X, Y))
    def nc4a():
        p = 3
        z0, z1 = FpPoly(p, 0), FpPoly(p, 1)
        Xp = FpPoly(p, {(1, 0, 0): 1})
        Yp = FpPoly(p, {(0, 1, 0): 1})
        Zp = FpPoly(p, {(0, 0, 1): 1})
        gam_frob = mat_elem(3, 0, 2, Xp * ((Zp ** 9) - (Zp ** 3)), z0, z1)
        verify_block_bound_char_p(p, mat_id(3, z0, z1), gam_frob, z0, z1, Yp, 9, 1)
    must_fail("NC4a_frobenius_curve_degree_guard_over_F3", nc4a)

    def nc4b():
        # Bypass degree guard explicitly to verify the numerical block inequality ITSELF fails!
        p = 3
        z0, z1 = FpPoly(p, 0), FpPoly(p, 1)
        Xp = FpPoly(p, {(1, 0, 0): 1})
        Yp = FpPoly(p, {(0, 1, 0): 1})
        Zp = FpPoly(p, {(0, 0, 1): 1})
        gam_frob = mat_elem(3, 0, 2, Xp * ((Zp ** 9) - (Zp ** 3)), z0, z1)
        assert mc_form(gam_frob, lambda e: e.dZ(), z0, z1) == mat_zero(3, z0)  # Horizontal in Z!
        x = sum(not is_horizontal_matrix(mat_apply(gam_frob, lambda e: e.eval_Z(j)), lambda e: e.dX(), z0, z1) for j in range(9))
        y = sum(not is_horizontal_matrix(mat_apply(gam_frob, lambda e: e.eval_Z(FpPoly(p, j) + Yp)), lambda e: e.dX(), z0, z1) for j in range(9))
        n0 = n_zero_char_p(9, 1, p)  # 3
        assert (9 - n0) * y <= 9 * x  # Fails: (9-3)*9 = 54 > 0!
    must_fail("NC4b_frobenius_curve_numerical_block_violation_over_F3", nc4b)

    # NC5: Dropped p > D unit-Vandermonde guard over Z/4Z (p = 2 = D)
    must_fail(
        "NC5_nonunit_vandermonde_mod_4",
        lambda: verify_vandermonde_zero_mod_pk((0, -2, 2), (0, 1, 2), 2, 2),
    )

    # NC6: (a) Dropped x <= 1/2 guard in (1-x)^(-1) <= exp(2x) at x = 4/5 (exact rational refutation!)
    def nc6a():
        x = Fraction(4, 5)
        lhs = Fraction(1, 1) / (Fraction(1, 1) - x)  # 5
        rhs_ub = exp_rational_upper_bound(2 * x, terms=14)  # < 5
        assert lhs <= rhs_ub
    must_fail("NC6a_exp_2x_fails_at_x_4_over_5", nc6a)

    # NC6b: Mutated mass recurrence dropping multiplicative amplification on early mismatch eps_0
    def nc6b():
        # Concrete sharp path from Suite 4c: b0 = 0, eps_0 = 2/12, Lambda_1 = 3/2, eps_1 = 1/12
        # Actual b_final = 1/3, whereas unamplified b0 + eps_0 + eps_1 = 3/12 = 1/4 < 1/3!
        b_final_actual = Fraction(1, 3)
        mutated_rhs = Fraction(0) + Fraction(2, 12) + Fraction(1, 12)
        assert b_final_actual <= mutated_rhs
    must_fail("NC6b_unamplified_mismatch_recurrence", nc6b)

    return nc_passed


def main():
    c1 = suite_1_audit_contact_md()
    c2 = suite_2_horizontal_curves_and_cascade()
    c3 = suite_3_counterexamples()
    c4 = suite_4_mass_recurrence()
    c5 = suite_5_denominator_and_valuation_risks()
    nc = suite_6_negative_controls()
    total_pos = c1 + c2 + c3 + c4 + c5
    print(f"Suite 1 (Contact.md line-by-line audit):        {c1} checks PASSED")
    print(f"Suite 2 (Zero-curvature & weight cascade):      {c2} checks PASSED")
    print(f"Suite 3 (d=2 counterexamples & gamma_D):        {c3} checks PASSED")
    print(f"Suite 4 (Mass recurrence across deg & primes):  {c4} checks PASSED")
    print(f"Suite 5 (Denominator & valuation risks D1-D4):  {c5} checks PASSED")
    print(f"Suite 6 (Deliberate failing negative controls): {nc} controls REJECTED as expected")
    print(f"TOTAL: positive_checks={total_pos} negative_controls={nc} verdict=passed")


if __name__ == "__main__":
    main()
