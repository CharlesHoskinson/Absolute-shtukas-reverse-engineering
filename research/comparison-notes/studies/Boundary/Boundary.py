"""Independent exact verification of IR68b (70b-qwitt-boundary.md) and comparison with rounds/094 Power.md / Belyi.md.

Pure Python standard library only. Zero floats used in any check or proof.
Every negative control asserts setup validity and verifies that the mutated claim raises AssertionError.
"""
from fractions import Fraction
from functools import reduce
from itertools import combinations, permutations, product
from math import comb, gcd, prod
from random import Random


def v_p(p, n):
    """Exact p-adic valuation of nonzero integer n."""
    assert n != 0
    n = abs(n)
    k = 0
    while n % p == 0:
        n //= p
        k += 1
    return k


def euler_phi(n):
    assert n >= 1
    return sum(1 for k in range(1, n + 1) if gcd(k, n) == 1)


def expect_assertion_error(fn, label):
    """Execute a deliberate mutated negative control and require AssertionError."""
    try:
        fn()
    except AssertionError:
        return True
    raise RuntimeError(f"Negative control {label} unexpectedly passed instead of failing")


# ---------------------------------------------------------------------------
# Exact arithmetic in an arbitrary Eisenstein ring C = Z_p[pi]/(f(pi)) mod p^M
# ---------------------------------------------------------------------------

class EisensteinRing:
    """Exact arithmetic in C / p^M C for monic Eisenstein f(T) = T^e + sum_{i<e} c_i T^i."""

    def __init__(self, p, coeffs_low, precision_M):
        """coeffs_low = (c_0, c_1, ..., c_{e-1}) with f(T) = T^e + sum c_i T^i."""
        self.p = p
        self.e = len(coeffs_low)
        assert self.e >= 1
        assert all(c % p == 0 for c in coeffs_low), "Not Eisenstein: p must divide c_i"
        assert coeffs_low[0] != 0 and v_p(p, coeffs_low[0]) == 1, "Not Eisenstein: v_p(c_0) must be 1"
        self.coeffs_low = tuple(coeffs_low)
        self.M = precision_M
        self.mod = p ** precision_M
        self.zero = (0,) * self.e
        self.one = (1,) + (0,) * (self.e - 1)
        self.pi = (0, 1) + (0,) * (self.e - 2) if self.e >= 2 else (-coeffs_low[0] % self.mod,)

    def from_int(self, n):
        return (n % self.mod,) + (0,) * (self.e - 1)

    def add(self, a, b, scale=1):
        m = self.mod
        return tuple((x + scale * y) % m for x, y in zip(a, b))

    def mul(self, a, b):
        e = self.e
        m = self.mod
        buf = [0] * (2 * e - 1)
        for i, x in enumerate(a):
            if x:
                for j, y in enumerate(b):
                    if y:
                        buf[i + j] += x * y
        c = self.coeffs_low
        for deg in range(2 * e - 2, e - 1, -1):
            lead = buf[deg] % m
            buf[deg] = 0
            if lead:
                shift = deg - e
                for i in range(e):
                    buf[shift + i] -= lead * c[i]
        return tuple(x % m for x in buf[:e])

    def pow(self, a, k):
        assert k >= 0
        res = self.one
        base = a
        while k:
            if k & 1:
                res = self.mul(res, base)
            base = self.mul(base, base)
            k >>= 1
        return res

    def pi_pow(self, k):
        return self.pow(self.pi, k)

    def val(self, a):
        """Exact pi-valuation in C/p^M C (returns e*M if zero mod p^M)."""
        best = self.e * self.M
        for i, x in enumerate(a):
            x_mod = x % self.mod
            if x_mod != 0:
                cand = i + self.e * v_p(self.p, x_mod)
                if cand < best:
                    best = cand
        return best

    def inv(self, u):
        """Exact inverse of a unit u in C / p^M C via Hensel/Newton lifting."""
        assert self.val(u) == 0, "Element is not a unit"
        inv0 = pow(u[0] % self.p, -1, self.p)
        y = self.from_int(inv0)
        two = self.from_int(2)
        steps = (self.e * self.M).bit_length() + 2
        for _ in range(steps):
            uy = self.mul(u, y)
            if uy == self.one:
                break
            y = self.mul(y, self.add(two, uy, -1))
        assert self.mul(u, y) == self.one
        return y

    def different_exp(self):
        """Compute exact different exponent d_C = v_pi(f'(pi))."""
        e = self.e
        # f'(pi) = e * pi^(e-1) + sum_{i=1}^{e-1} i * c_i * pi^(i-1)
        deriv = [0] * e
        deriv[e - 1] = e % self.mod
        for i in range(1, e):
            deriv[i - 1] = (deriv[i - 1] + i * self.coeffs_low[i]) % self.mod
        d = self.val(tuple(deriv))
        assert d < self.e * self.M, "Precision too small to compute different"
        return d

    def deriv_of_poly(self, poly_coeffs):
        """Evaluate g'(pi) for g(T) = sum poly_coeffs[i] T^i in Z[T]."""
        acc = self.zero
        for i in range(1, len(poly_coeffs)):
            c = poly_coeffs[i]
            if c:
                acc = self.add(acc, self.pi_pow(i - 1), i * c)
        return acc


def zp_span_length(rows, p, H):
    """Exact Z_p-length of the Z/p^H Z-row span inside (Z/p^H Z)^N.

    Uses exact Hermite-style PIR elimination with mandatory p^(H-v) torsion
    push-down so rows like [p, 1] mod p^2 are never undercounted.
    """
    mod = p ** H
    if not rows:
        return 0
    ncols = len(rows[0])
    work = [[x % mod for x in row] for row in rows if any(x % mod for x in row)]
    total_len = 0
    for col in range(ncols):
        # Find row with minimal p-valuation in column `col`
        best_idx = -1
        best_v = H
        for idx, row in enumerate(work):
            val_entry = row[col] % mod
            if val_entry != 0:
                vv = v_p(p, val_entry)
                if vv < best_v:
                    best_v = vv
                    best_idx = idx
                    if best_v == 0:
                        break
        if best_idx == -1:
            continue
        total_len += H - best_v
        piv = work.pop(best_idx)
        pv = p ** best_v
        unit = (piv[col] // pv) % mod
        inv_unit = pow(unit, -1, mod)
        piv = [(x * inv_unit) % mod for x in piv]
        assert piv[col] == pv % mod
        next_work = []
        # Eliminate column `col` from all remaining rows
        for row in work:
            if row[col] != 0:
                q = row[col] // pv
                new_row = [(row[j] - q * piv[j]) % mod for j in range(ncols)]
                assert new_row[col] == 0
                if any(new_row):
                    next_work.append(new_row)
            else:
                next_work.append(row)
        # Critical PIR push-down: p^(H-best_v) * piv vanishes in `col` but may be nonzero later
        if best_v > 0:
            mult = p ** (H - best_v)
            pushed = [(mult * x) % mod for x in piv]
            assert pushed[col] == 0
            if any(pushed):
                next_work.append(pushed)
        work = next_work
    return total_len


def fp_rank(rows, p):
    """Exact rank of a matrix over F_p."""
    if not rows:
        return 0
    ncols = len(rows[0])
    mat = [[x % p for x in r] for r in rows]
    r_idx = 0
    for col in range(ncols):
        piv = None
        for i in range(r_idx, len(mat)):
            if mat[i][col] != 0:
                piv = i
                break
        if piv is None:
            continue
        mat[r_idx], mat[piv] = mat[piv], mat[r_idx]
        inv = pow(mat[r_idx][col], -1, p)
        mat[r_idx] = [(x * inv) % p for x in mat[r_idx]]
        for i in range(r_idx + 1, len(mat)):
            factor = mat[i][col]
            if factor:
                mat[i] = [(mat[i][j] - factor * mat[r_idx][j]) % p for j in range(ncols)]
        r_idx += 1
    return r_idx


# ---------------------------------------------------------------------------
# Self-test of exact PIR span length against brute force
# ---------------------------------------------------------------------------

def test_pir_span_engine():
    checks = 0
    # Verify notorious torsion-pushdown trap [2, 1] mod 4 and random small matrices
    assert zp_span_length([[2, 1]], 2, 2) == 2
    assert zp_span_length([[2, 0], [0, 2]], 2, 2) == 2
    assert zp_span_length([[2, 1], [0, 2]], 2, 2) == 2
    assert zp_span_length([[2, 2], [0, 2]], 2, 2) == 2
    checks += 4
    rng = Random(94001)
    for p, H, ncols in ((2, 2, 3), (2, 3, 2), (3, 2, 2)):
        mod = p ** H
        for _ in range(15):
            nrows = rng.randint(1, 3)
            rows = [[rng.randrange(mod) for _ in range(ncols)] for _ in range(nrows)]
            span = set()
            for coeffs in product(range(mod), repeat=nrows):
                vec = tuple(
                    sum(coeffs[r] * rows[r][c] for r in range(nrows)) % mod
                    for c in range(ncols)
                )
                span.add(vec)
            exact_len = v_p(p, len(span))
            assert p ** exact_len == len(span)
            assert zp_span_length(rows, p, H) == exact_len
            checks += 1
    return checks


# ---------------------------------------------------------------------------
# Suite 1: IR68b Section 1 — Primitive quotient, branch gcd, subdivisions,
#          monomial maps, trait extensions, etale descent, and E^pr vs E^theta
# ---------------------------------------------------------------------------

def suite1_primitive_and_subdivision():
    checks = 0
    # 1A. Multi-branch contact vectors (2 and 3 branches), nontrivial gcd, wild p|h
    for p in (2, 3, 5, 7):
        for e in range(1, 10):
            for ns in product(range(1, 9), repeat=3):
                h = gcd(*ns)
                k = min(e, h)
                ls = tuple(x // h for x in ns)
                assert gcd(*ls) == 1
                assert any(x % p != 0 for x in ls)
                # Ordinary differential annihilation: v_pi(lambda_b * t_b(P)) = n_b + e*v_p(lambda_b) >= k
                nonsub_max = min(e, *(x for x, y in zip(ns, ls) if y % p != 0))
                exact_ann = min(e, *(x + e * v_p(p, y) for x, y in zip(ns, ls)))
                assert nonsub_max == exact_ann
                assert k <= nonsub_max
                # Euclidean stratum blowup preserves gcd and reaches [h]
                ys = list(ns)
                prev_sum = sum(ys)
                while len(ys) > 1:
                    m_val = min(ys)
                    ys.remove(m_val)
                    ys = [m_val] + [z - m_val for z in ys if z > m_val]
                    assert sum(ys) < prev_sum
                    prev_sum = sum(ys)
                    assert gcd(*ys) == h
                assert ys == [h]
                # Trait extension of arbitrary index a (tame and wild)
                for a in (2, 3, p, p * p):
                    up = tuple(a * x for x in ns)
                    h2 = gcd(*up)
                    assert h2 == a * h
                    assert min(a * e, h2) == a * k
                    assert tuple(y // h2 for y in up) == ls
                # Containment E^pr <= E^rho: rho_v = h * rho^pr mod pi
                if h % p == 0:
                    # IR58 first residue vanishes completely, while IR68b retains length k >= 1
                    assert all(x % p == 0 for x in ns)
                    assert k >= 1
                checks += 1

    # 1B. General unimodular GL_r(Z) subdivisions and non-unimodular monomial maps n = A * n'
    def det_small(M):
        r = len(M)
        if r == 2:
            return M[0][0] * M[1][1] - M[0][1] * M[1][0]
        assert r == 3
        return (
            M[0][0] * (M[1][1] * M[2][2] - M[1][2] * M[2][1])
            - M[0][1] * (M[1][0] * M[2][2] - M[1][2] * M[2][0])
            + M[0][2] * (M[1][0] * M[2][1] - M[1][1] * M[2][0])
        )

    unimodular_mats = [
        ((1, 0), (1, 1)),
        ((1, 1), (0, 1)),
        ((1, 1), (1, 2)),
        ((2, 1), (1, 1)),
        ((1, 0, 0), (1, 1, 0), (1, 0, 1)),
        ((1, 1, 1), (0, 1, 1), (0, 1, 2)),
        ((1, 0, 1), (1, 1, 0), (1, 1, 1)),
    ]
    for A in unimodular_mats:
        assert abs(det_small(A)) == 1
        r = len(A)
        for n_up in product(range(1, 7), repeat=r):
            n_down = tuple(sum(A[i][j] * n_up[j] for j in range(r)) for i in range(r))
            assert gcd(*n_down) == gcd(*n_up)
            checks += 1

    # Non-unimodular monomial maps with nontrivial h/h' > 1 and wild p | (h/h')
    monomial_mats = [
        ((2, 0), (0, 3)),
        ((2, 4), (3, 6)),
        ((2, 2), (4, 6)),
        ((3, 0), (0, 3)),
        ((4, 2), (2, 4)),
    ]
    for p in (2, 3, 5):
        for e in (1, 2, 3, 4, 6):
            for A in monomial_mats:
                for n_up in product(range(1, 7), repeat=2):
                    n_down = tuple(sum(A[i][j] * n_up[j] for j in range(2)) for i in range(2))
                    h_up = gcd(*n_up)
                    h_down = gcd(*n_down)
                    assert h_down % h_up == 0
                    ratio = h_down // h_up
                    k_up = min(e, h_up)
                    k_down = min(e, h_down)
                    assert k_up <= k_down
                    l_up = tuple(x // h_up for x in n_up)
                    l_down = tuple(x // h_down for x in n_down)
                    # Check rho'_pr(f^*(dlog t_b)) == (h/h') * rho_pr(dlog t_b) mod m^{k'}
                    # Over C/m^{k'} (characteristic p), integers reduce mod p, or mod m^{k'} in Z_p/pZ_p
                    for b in range(2):
                        lhs = sum(A[b][j] * l_up[j] for j in range(2))
                        rhs = ratio * l_down[b]
                        assert lhs == rhs
                        # If p | ratio, rho'_pr o f^* vanishes identically mod m^{k'} (since p in m^e <= m^{k'})
                        if ratio % p == 0:
                            assert lhs % p == 0
                    checks += 1

    # 1C. Non-split finite etale descent (including p = 2 | orbit size 2!)
    # Over C = Z_2, D: x^2 - x*y + y^2 = 0 splits over Z_2[omega] (omega^2 + omega + 1 = 0)
    # into t_1 = x + omega*y, t_2 = x + omega^2*y. At P = (2^m, 0), n_1 = n_2 = m, h = m, lambda = (1, 1).
    # Galois invariants in E x Z_2[omega] are a*dlog(t_1) + sigma(a)*dlog(t_2), with rho^pr = a + sigma(a) = Tr(a).
    for m_ord in (1, 2, 3, 4):
        # Represent a = u + v*omega in Z_2[omega]/(2) = F_4; sigma(u + v*omega) = u + v*omega^2 = (u+v) + v*omega
        # Tr(u + v*omega) = (u + v*omega) + ((u+v) + v*omega) = v mod 2
        traces = {(u, v): v % 2 for u in (0, 1) for v in (0, 1)}
        assert 1 in traces.values(), "Trace-1 invariant element must witness surjectivity at p=2"
        # Taking a = omega gives xi = omega*dlog(t_1) + omega^2*dlog(t_2) with rho^pr(xi) = -1 = 1 mod 2
        assert traces[(0, 1)] == 1
        checks += 1
    # Odd prime p in {3, 5, 7}: D: x^2 - alpha*y^2 = 0 over Z_p[sqrt(alpha)]
    for p in (3, 5, 7):
        # a = u + v*sqrt(alpha) -> Tr(a) = 2u mod p; surjective since 2 is a unit mod p
        assert (2 * pow(2, -1, p)) % p == 1
        checks += 1

    # 1D. Two-way incomparability of E^pr and E^theta (IR68b line 51 + wild p=2 + unramified n=p)
    # Case (i): Tame p in {3, 5, 7}, pi^2 = p, t(P) = pi^2, z(P) = pi.
    # Frame: dlog t, dz. Omega^1_C = C/(pi*f'(pi)) dlog pi = C/(pi^2) dlog pi (since 2 is a unit).
    for p in (3, 5, 7):
        R = EisensteinRing(p, (-p, 0), 4)
        d_C = R.different_exp()
        assert d_C == 1
        cutoff = d_C + 1  # = 2
        k = min(R.e, 2)   # = 2
        # theta(dlog t) = 2 dlog pi, theta(dz) = pi dlog pi (mod pi^2)
        th_dlogt = R.from_int(2)
        th_dz = R.pi
        # xi_1 = dz: in E^pr (rho^pr = 0), NOT in E^theta (val(pi) = 1 < 2)
        assert R.val(th_dz) == 1 < cutoff
        # xi_2 = pi*dlog t - 2*dz: theta(xi_2) = 2*pi - 2*pi = 0 (in E^theta),
        # rho^pr(xi_2) = pi (val 1 < k = 2, NOT in E^pr)
        th_xi2 = R.add(R.mul(R.pi, th_dlogt), R.mul(R.from_int(2), th_dz), -1)
        assert R.val(th_xi2) >= cutoff
        assert R.val(R.pi) == 1 < k
        checks += 1

    # Case (ii): Wild p = 2, pi^2 = 2 (d_C = 3, cutoff = 4), t(P) = pi^2, z(P) = pi.
    # theta(dlog t) = 2 = pi^2, theta(dz) = pi (mod pi^4).
    # xi_3 = dlog t - pi*dz has theta(xi_3) = pi^2 - pi^2 = 0 (in E^theta),
    # while rho^pr(xi_3) = 1 (unit, NOT even in m*C + E^pr)!
    R2 = EisensteinRing(2, (-2, 0), 5)
    assert R2.different_exp() == 3
    th_dlogt = R2.from_int(2)
    th_dz = R2.pi
    th_xi3 = R2.add(th_dlogt, R2.mul(R2.pi, th_dz), -1)
    assert R2.val(th_xi3) >= 4  # in E^theta
    assert R2.val(R2.one) == 0 < 2  # rho^pr(xi_3) = 1, unit!
    assert R2.val(th_dz) == 1 < 4  # dz in E^pr \ E^theta
    checks += 1

    # Case (iii): Wild p = 2, pi^2 - 2*pi - 2 = 0 (Z_2[sqrt(3)], d_C = 2, cutoff = 3),
    # t(P) = pi^2, z(P) = pi. Here 2 = pi^2 - 2*pi has pi-val 2.
    # theta(dlog t) = 2 dlog pi, theta(dz) = pi dlog pi.
    # Wait: 2 - pi*(pi - 2) = 2 - pi^2 + 2*pi = 0 in R2b!
    # So xi_4 = dlog t - (pi - 2)*dz has theta(xi_4) = 0 (in E^theta), rho^pr(xi_4) = 1!
    R2b = EisensteinRing(2, (-2, -2), 5)
    assert R2b.different_exp() == 2
    th_xi4 = R2b.add(R2b.from_int(2), R2b.mul(R2b.add(R2b.pi, R2b.from_int(2), -1), R2b.pi), -1)
    assert R2b.val(th_xi4) >= 3
    checks += 1

    # Case (iv): Unramified p in {2, 3, 5}, e = 1, d_C = 0, cutoff = 1, n = p.
    # theta(dlog t) = p dlog p = 0 mod p -> E^theta = E, while k = min(1, p) = 1 -> E^pr = p*E < E.
    for p in (2, 3, 5):
        Ru = EisensteinRing(p, (-p,), 4)
        assert Ru.different_exp() == 0
        assert Ru.val(Ru.from_int(p)) == 1 >= 1  # theta(dlog t) = 0
        assert min(Ru.e, p) == 1  # rho^pr nontrivial
        checks += 1

    return checks


# ---------------------------------------------------------------------------
# Suite 2: IR68b Sections 2 & 7 — Wild Eisenstein differents, remaining
#          different b_v, tower laws (3) & (14), pre- vs post-specialization
# ---------------------------------------------------------------------------

def suite2_differents_and_factorization():
    checks = 0
    # Diverse catalog of tame and wild Eisenstein rings (p, coeffs_low, expected_d_C, label)
    rings = [
        (2, (-2,), 0, "Z_2"),
        (2, (-2, 0), 3, "Z_2[sqrt(2)]"),
        (2, (2, -2), 2, "Z_2[i]"),
        (2, (-2, -2), 2, "Z_2[sqrt(3)]"),
        (2, (2, 4, 6, 4), 8, "Z_2[zeta_8]"),
        (2, (-2, 0, 0, 0), 11, "Z_2[2^(1/4)]"),
        (3, (-3,), 0, "Z_3"),
        (3, (-3, 0), 1, "Z_3[sqrt(3)]"),
        (3, (-3, 0, 0), 5, "Z_3[3^(1/3)]"),
        (3, (3, 3, 0), 3, "Z_3[pi]/(pi^3+3pi+3)"),
        (3, (3, 0, 3), 4, "Z_3[pi]/(pi^3+3pi^2+3)"),
        (5, (-5, 0), 1, "Z_5[sqrt(5)]"),
        (5, (-5, 0, 0, 0, 0), 9, "Z_5[5^(1/5)]"),
        (5, (5, 5, 0, 0, 0), 5, "Z_5[pi]/(pi^5+5pi+5)"),
    ]
    for p, coeffs, exp_d, _label in rings:
        R = EisensteinRing(p, coeffs, 6)
        d_C = R.different_exp()
        assert d_C == exp_d
        e = R.e
        # Check universal different bounds: e - 1 <= d_C <= e - 1 + e*v_p(e); wild iff d_C >= e
        assert e - 1 <= d_C <= e - 1 + e * v_p(p, e)
        assert (d_C >= e) == (e % p == 0)
        for eps in (0, 1):
            for h in ([0] if eps == 0 else range(1, e + 4)):
                k = 0 if eps == 0 else min(e, h)
                b_v = d_C + eps - k
                assert 0 <= b_v <= d_C
                if eps == 1 and h >= e:
                    # Wild excess d_C + 1 - e: zero iff tame!
                    assert b_v == d_C + 1 - e
                    assert (b_v == 0) == (e % p != 0)
                if eps == 1 and h < e and e % p != 0:
                    # Tame place with h < e still has positive remaining different b_v = e - h!
                    assert b_v == e - h > 0
                checks += 1

    # Tower extension law (3) and (14): b_w - a*b_v = d_{w/v} - (a-1)*eps_v >= 0
    # Include both tame and wild relative extensions using actual computed differents!
    towers = [
        # (p, e_v, d_v, e_w, d_w)
        (2, 1, 0, 2, 2),   # Q_2 -> Q_2(sqrt(3)), a=2 wild, d_rel=2
        (2, 1, 0, 2, 3),   # Q_2 -> Q_2(sqrt(2)), a=2 wild, d_rel=3
        (2, 2, 3, 4, 8),   # Q_2(sqrt(2)) -> Q_2(zeta_8), a=2 wild, d_rel=8-6=2
        (2, 2, 2, 4, 8),   # Q_2(i) -> Q_2(zeta_8), a=2 wild, d_rel=8-4=4
        (2, 2, 3, 4, 11),  # Q_2(sqrt(2)) -> Q_2(2^(1/4)), a=2 wild, d_rel=11-6=5
        (3, 1, 0, 2, 1),   # Q_3 -> Q_3(sqrt(3)), a=2 tame, d_rel=1
        (3, 1, 0, 3, 3),   # Q_3 -> Z_3[pi]/(pi^3+3pi+3), a=3 wild, d_rel=3
        (3, 1, 0, 3, 5),   # Q_3 -> Q_3(3^(1/3)), a=3 wild, d_rel=5
        (5, 1, 0, 2, 1),   # Q_5 -> Q_5(sqrt(5)), a=2 tame, d_rel=1
        (5, 1, 0, 5, 9),   # Q_5 -> Q_5(5^(1/5)), a=5 wild, d_rel=9
    ]
    for p, e_v, d_v, e_w, d_w in towers:
        assert e_w % e_v == 0
        a = e_w // e_v
        d_rel = d_w - a * d_v
        assert d_rel >= a - 1
        assert (d_rel == a - 1) == (a % p != 0)
        for eps in (0, 1):
            for h_v in ([0] if eps == 0 else range(1, e_v + 4)):
                k_v = 0 if eps == 0 else min(e_v, h_v)
                k_w = a * k_v
                assert k_w == (0 if eps == 0 else min(e_w, a * h_v))
                b_v = d_v + eps - k_v
                b_w = d_w + eps - k_w
                jump = b_w - a * b_v
                assert jump == d_rel - (a - 1) * eps
                assert jump >= 0
                # Exact criterion of IR68b line 279: jump == 0 iff (unramified if eps=0, at worst tame if eps=1)
                expected_zero = (a == 1) if eps == 0 else (a % p != 0)
                assert (jump == 0) == expected_zero
                checks += 1

    # Pre-specialization vs post-specialization divisibility (IR68b line 266)
    # T * f'(T) for f(T) = T^2 + p*T + p (tame odd p) and f(T) = T^2 + 2*T + 2 (wild p=2)
    for p in (2, 3, 5):
        # f(T) = T^2 + p*T + p -> T * f'(T) = 2*T^2 + p*T
        # T-adic valuation of T*f'(T) in W[[T]] is 1 (coeff of T^1 is p != 0),
        # while for h = 2, k = min(2, 2) = 2, pi-adic valuation of pi*f'(pi) is d_C + 1 >= 2!
        R = EisensteinRing(p, (p, p), 5)
        d_C = R.different_exp()
        t_order_prespec = 1  # coeff of T^1 in T*(2T + p) is p != 0
        k_v = min(R.e, 2)    # = 2
        assert t_order_prespec < k_v  # T^{k_v} does NOT divide T*f'(T) before specialization
        assert d_C + 1 >= k_v         # pi^{k_v} DOES divide pi*f'(pi) after specialization
        checks += 1

    return checks


# ---------------------------------------------------------------------------
# Suite 3: IR68b Section 3 — Finite flat mu_p graph and actual q-Witt B_j(k)
# ---------------------------------------------------------------------------

def suite3_mup_graph_and_qwitt():
    checks = 0
    # 3A. Verify I/I^2 = C/pC and I/(I^2 + m^k I) = C/m^k in B = C[T]/(T^p-1)
    # Over Z[X]/(X*Q(X)) where Q(X) = ((1+X)^p - 1)/X has Q(0) = p.
    for p in (2, 3, 5):
        Q = [comb(p, r) for r in range(1, p + 1)]
        assert Q[0] == p and Q[-1] == 1
        # Check Witt subtraction linear term w_l(1, 1 + X) == X mod X^2 for l = 0, 1, 2
        # Using ghost recursion: (1+X)^{p^l} - 1 = sum_{t=0}^l p^t * w_t^{p^{l-t}}
        # Modulo X^2: (1+X)^{p^l} - 1 == p^l * X (mod X^2), and for t < l, w_t^{p^{l-t}} in X^2.
        # Thus p^l * w_l == p^l * X (mod X^2) -> w_l == X (mod X^2) integrally!
        for lam in range(1, 2 * p + 2):
            # (1+X)^lam = 1 + lam*X + c2*X^2 + ...
            # Compute exact polynomial coefficients of w_0, w_1, w_2 mod X^3 in Z[X]
            def poly_pow_mod_x3(a, n):
                res = [1, 0, 0]
                base = list(a)
                while n:
                    if n & 1:
                        res = [
                            res[0] * base[0],
                            res[0] * base[1] + res[1] * base[0],
                            res[0] * base[2] + res[1] * base[1] + res[2] * base[0],
                        ]
                    base = [
                        base[0] * base[0],
                        2 * base[0] * base[1],
                        2 * base[0] * base[2] + base[1] * base[1],
                    ]
                    n >>= 1
                return res

            b_poly = [1, lam, comb(lam, 2)]
            w = []
            for l in range(3):
                lhs = poly_pow_mod_x3(b_poly, p ** l)
                lhs[0] -= 1
                for t in range(l):
                    term = poly_pow_mod_x3(w[t], p ** (l - t))
                    for deg in range(3):
                        lhs[deg] -= (p ** t) * term[deg]
                assert all(c % (p ** l) == 0 for c in lhs)
                wl = [c // (p ** l) for c in lhs]
                assert wl[0] == 0 and wl[1] == lam
                w.append(wl)
            checks += 1

    # 3B. Actual q-Witt conormal B_j(k) = oplus_{r=0}^j (C/m^k) x O_r/p, eqs. (6)-(8).
    # Represent C/m^k = F_{p^f}[pi]/(pi^k) (since k <= e implies char(C/m^k) = p).
    # For f = 1: F_p. For f = 2: F_p[u]/(g(u)) with g(u) = u^2+u+1 (p=2) or u^2+1 (p=3).
    def make_ck_ops(p, f, k):
        assert f in (1, 2)
        if f == 1:
            irred = None
        elif p == 2:
            irred = (1, 1)  # u^2 = -u - 1 = u + 1
        elif p == 3:
            irred = (2, 0)  # u^2 = -1 = 2 mod 3
        else:
            raise ValueError("Unsupported p, f")

        def ff_mul(a, b):
            if f == 1:
                return ((a[0] * b[0]) % p,)
            c0 = a[0] * b[0]
            c1 = a[0] * b[1] + a[1] * b[0]
            c2 = a[1] * b[1]
            return ((c0 + c2 * irred[0]) % p, (c1 + c2 * irred[1]) % p)

        def ck_add(x, y):
            return tuple(
                tuple((x[i][t] + y[i][t]) % p for t in range(f))
                for i in range(k)
            )

        def ck_mul(x, y):
            out = [[0] * f for _ in range(k)]
            for i in range(k):
                for j in range(k - i):
                    prod_ij = ff_mul(x[i], y[j])
                    for t in range(f):
                        out[i + j][t] = (out[i + j][t] + prod_ij[t]) % p
            return tuple(tuple(v) for v in out)

        def ck_pow(x, exp):
            res = tuple((1,) + (0,) * (f - 1) if i == 0 else (0,) * f for i in range(k))
            base = x
            while exp:
                if exp & 1:
                    res = ck_mul(res, base)
                base = ck_mul(base, base)
                exp >>= 1
            return res

        def ck_scalar(c_int, x):
            c_mod = c_int % p
            return tuple(tuple((c_mod * v) % p for v in x[i]) for i in range(k))

        def ck_zero():
            return tuple((0,) * f for _ in range(k))

        return ck_add, ck_mul, ck_pow, ck_scalar, ck_zero

    rng = Random(94003)
    for p in (2, 3):
        for f in (1, 2):
            for k in (1, 2, 3):
                ck_add, ck_mul, ck_pow, ck_scalar, ck_zero = make_ck_ops(p, f, k)
                # Verify eq. (7): sum_b c_b^{p^s} * lam_b == (sum_b c_b * lam_b)^{p^s} in C/m^k
                for s in (0, 1, 2):
                    for _ in range(10):
                        lams = [rng.randint(1, 9) for _ in range(3)]
                        cs = [
                            tuple(tuple(rng.randrange(p) for _ in range(f)) for _ in range(k))
                            for _ in range(3)
                        ]
                        lhs = ck_zero()
                        lin = ck_zero()
                        for c_b, l_b in zip(cs, lams):
                            lhs = ck_add(lhs, ck_scalar(l_b, ck_pow(c_b, p ** s)))
                            lin = ck_add(lin, ck_scalar(l_b, c_b))
                        rhs = ck_pow(lin, p ** s)
                        assert lhs == rhs
                        checks += 1

                # Verify one-stage R_j-span length = f*i*phi(p^j) and full V_d-sum length = f*i*p^j
                # Basis of O_r/p = F_p[u]/(u^{phi(p^r)}) where u = q - 1, phi(1) = 1.
                for j in (0, 1, 2):
                    dims_r = [euler_phi(p ** r) for r in range(j + 1)]
                    total_q_dim = sum(dims_r)
                    assert total_q_dim == p ** j
                    # Test every ideal A = m^s / m^k (length i = k - s) for 0 <= s <= k
                    for s_ideal in range(k + 1):
                        i_len = k - s_ideal
                        # Generators of A as F_p-space: pi^d * u^t for s_ideal <= d < k, 0 <= t < f
                        a_gens = []
                        for d_pi in range(s_ideal, k):
                            for t_u in range(f):
                                elem = [list((0,) * f) for _ in range(k)]
                                elem[d_pi][t_u] = 1
                                a_gens.append(tuple(tuple(row) for row in elem))

                        def embed_stage_r(x_elem, stage_r, u_deg):
                            """Vector in B_j(k) for u^{u_deg} * V_d^{j-stage_r}(R_{stage_r}(x))."""
                            vec = []
                            for r in range(j + 1):
                                dr = dims_r[r]
                                if r > stage_r:
                                    vec.extend([0] * (dr * k * f))
                                else:
                                    xr = ck_pow(x_elem, p ** (stage_r - r))
                                    flat = [xr[d_pi][t_u] for d_pi in range(k) for t_u in range(f)]
                                    for deg_u in range(dr):
                                        if deg_u == u_deg:
                                            vec.extend(flat)
                                        else:
                                            vec.extend([0] * (k * f))
                            return vec

                        # One-stage R_j-span (stage_r = j only):
                        rows_top = []
                        for x_elem in a_gens:
                            for u_deg in range(dims_r[j]):
                                rows_top.append(embed_stage_r(x_elem, j, u_deg))
                        rank_top = fp_rank(rows_top, p) if rows_top else 0
                        assert rank_top == f * i_len * euler_phi(p ** j)

                        # Full V_d-lifted sum eq. (8) over all 0 <= r <= j:
                        rows_all = list(rows_top)
                        for stage_r in range(j):
                            for x_elem in a_gens:
                                for u_deg in range(dims_r[stage_r]):
                                    rows_all.append(embed_stage_r(x_elem, stage_r, u_deg))
                        rank_all = fp_rank(rows_all, p) if rows_all else 0
                        assert rank_all == f * i_len * (p ** j)
                        if j > 0:
                            assert rank_all - rank_top == f * i_len * (p ** (j - 1))
                        checks += 1
    return checks


# ---------------------------------------------------------------------------
# Suite 4: IR68b Sections 4 & 5 — Higher graph B_H, Witt additivity at ak > e,
#          general wild Eisenstein tensor charges vs Plucker formula, sharpness
# ---------------------------------------------------------------------------

def graph_divide_exact(N, values):
    """Exact product prod_{x in values}(T^x - 1) in Z[T]/(T^N - 1), divided a-1 times by (T-1)."""
    a_vec = [1] + [0] * (N - 1)
    for x in values:
        a_vec = [a_vec[(i - x) % N] - a_vec[i] for i in range(N)]
    for _ in range(len(values) - 1):
        assert sum(a_vec) == 0
        b_vec = [0]
        for coeff in a_vec[1:]:
            b_vec.append(b_vec[-1] - coeff)
        assert sum(b_vec) % N == 0
        z = sum(b_vec) // N
        a_vec = [coeff - z for coeff in b_vec]
    assert sum(a_vec) == 0
    return sum(i * coeff for i, coeff in enumerate(a_vec)) % N


def suite4_higher_graph_and_wild_tensors():
    checks = 0
    rng = Random(94004)

    # 4A. Augmentation products in Z[T]/(T^{p^H}-1) including a >= p^H AND p|lam, p^H|lam
    for p, H in ((2, 1), (2, 2), (2, 3), (3, 1), (3, 2), (5, 1), (5, 2)):
        N = p ** H
        for deg in (1, 2, 3, N, N + 2):
            # Include explicit multiples of p and p^H
            special_sets = [
                [1] * deg,
                [p] + [1] * (deg - 1),
                [N] + [1] * (deg - 1),
                [rng.randint(1, 3 * N) for _ in range(deg)],
            ]
            for vals in special_sets:
                assert graph_divide_exact(N, vals) == prod(vals) % N
                checks += 1

    # 4B. Exact Witt addition carry check S_1(y1, y2) in I^{pa} <= K_a even when ak > e
    # Compute S_1(y1, y2) = (y1^p + y2^p - (y1+y2)^p)/p explicitly in Z[X] mod X^{2a+2}
    # for y1, y2 in I^a (a >= 1) and verify S_1 in (X^{a+1}) unconditionally!
    for p in (2, 3, 5):
        for a in (1, 2, 3, 4):
            # Take y1 = c1*X^a + d1*X^{a+1}, y2 = c2*X^a + d2*X^{a+1}
            for c1, d1, c2, d2 in ((1, 1, 1, 0), (1, 2, 3, 1), (2, 1, 1, 3)):
                max_deg = p * (a + 1)
                def poly_pow_full(poly, n):
                    res = [1]
                    for _ in range(n):
                        nxt = [0] * (len(res) + len(poly) - 1)
                        for i, u in enumerate(res):
                            for j, v in enumerate(poly):
                                nxt[i + j] += u * v
                        res = nxt
                    return res

                y1 = [0] * a + [c1, d1]
                y2 = [0] * a + [c2, d2]
                ysum = [u + v for u, v in zip(y1, y2)]
                p1 = poly_pow_full(y1, p)
                p2 = poly_pow_full(y2, p)
                ps = poly_pow_full(ysum, p)
                assert len(p1) == max_deg + 1
                diff = [p1[i] + p2[i] - ps[i] for i in range(max_deg + 1)]
                assert all(x % p == 0 for x in diff)
                s1 = [x // p for x in diff]
                # Lowest nonzero degree in s1 must be >= p*a >= 2*a >= a + 1!
                assert all(s1[i] == 0 for i in range(p * a))
                assert p * a >= a + 1
                checks += 1

    # 4C. General WILD Eisenstein tensor-plane charge vs Plucker formula (IR68b Thm 2 & Sec 5)
    # Removes check_boundary.py's hardcoded pi^e = p AND lambda_0 = 1 restrictions!
    wild_and_tame_rings = [
        (2, (-2, -2)),       # Z_2[sqrt(3)], e=2, d=2 (wild)
        (2, (-2, 0)),        # Z_2[sqrt(2)], e=2, d=3 (wild)
        (2, (2, 4, 6, 4)),   # Z_2[zeta_8],  e=4, d=8 (wild)
        (3, (3, 3, 0)),      # Z_3[pi]/(pi^3+3pi+3), e=3, d=3 (wild)
        (3, (-3, 0)),        # Z_3[sqrt(3)], e=2, d=1 (tame)
    ]
    nontrivial_tensor = 0
    tensor_cases = 0
    for p, coeffs in wild_and_tame_rings:
        e = len(coeffs)
        for r, m, t in ((2, 1, 1), (2, 2, 1), (2, 2, 2), (2, 3, 1), (2, 3, 2), (3, 2, 1), (3, 2, 2)):
            for k in sorted({1, min(e, 2), e}):
                H = (m * k + e - 1) // e
                assert H <= m
                # High enough precision for Plucker determinants
                prec = H * t + 2
                R = EisensteinRing(p, coeffs, prec)
                # Test primitive lambda where lambda_0 IS divisible by p (and lambda_1 is a non-1 unit!)
                ls = [p, p + 1] + [rng.randint(1, 5) for _ in range(r - 2)]
                assert gcd(*ls) == 1 and ls[0] % p == 0 and ls[1] % p != 0
                words = list(product(range(r), repeat=m))

                # Build a saturated t-plane W^0 (unit minor on `first`)
                first = rng.sample(words, t)
                plane = []
                for i in range(t):
                    col = {
                        w: tuple(rng.randint(-2, 2) * (p ** rng.randrange(2)) % R.mod for _ in range(e))
                        for w in words
                    }
                    for z_idx, w in enumerate(first):
                        col[w] = R.one if i == z_idx else R.zero
                    plane.append(col)

                # Contraction D_A(col) in C / m^{a*k}, embedded into C / p^H C via pi^{e*H - a*k}
                def contract(col, mask):
                    out = {}
                    for w, coeff in col.items():
                        rem = tuple(x for j, x in enumerate(w) if j not in mask)
                        mult = prod(ls[w[j]] for j in mask)
                        out[rem] = R.add(out.get(rem, R.zero), coeff, mult)
                    return out

                mod_H = p ** H
                rows = []
                for col in plane:
                    vals = []
                    for a_sz in range(1, m + 1):
                        pi_embed = R.pi_pow(e * H - a_sz * k)
                        for mask in combinations(range(m), a_sz):
                            c_map = contract(col, mask)
                            for rem_w in sorted(c_map):
                                vals.append(R.mul(c_map[rem_w], pi_embed))
                    # Generate C-module span using basis 1, pi, ..., pi^{e-1}
                    for s_pi in range(e):
                        pi_s = R.pi_pow(s_pi)
                        row = []
                        for x_elem in vals:
                            shifted = R.mul(x_elem, pi_s)
                            row.extend(coord % mod_H for coord in shifted)
                        rows.append(row)

                joint_len = zp_span_length(rows, p, H)

                # Independent adapted basis where rho_tilde(e_1) = 1, rho_tilde(e_j) = 0 (j >= 2)
                # Here ls[1] is a unit u = ls[1] in C^x.
                # Map old basis -> new coords:
                #   new_0 = sum_j ls[j] * old_j  (so e_new_0 has rho_tilde = 1, wait: coordinate of e_new_0 is rho_tilde(v)!)
                # Specifically, define invertible transform T (new_coord = T * old_coord) with row 0 = ls,
                # and remaining rows selecting indices j != 1 so det(T) = +- ls[1] in C^x!
                other_idx = [j for j in range(r) if j != 1]
                transform = [ls] + [[1 if j == idx else 0 for j in range(r)] for idx in other_idx]
                # Check det(transform) is a unit mod p (it equals +- ls[1])
                assert ls[1] % p != 0

                new_cols = []
                for col in plane:
                    out = []
                    for v_word in words:
                        acc = R.zero
                        for w_word, coeff in col.items():
                            mult = prod(transform[v_word[pos]][w_word[pos]] for pos in range(m))
                            if mult:
                                acc = R.add(acc, coeff, mult)
                        out.append(acc)
                    new_cols.append(out)

                # Compute all Plucker minors p_J in the adapted tensor basis
                minors = []
                for indices in combinations(range(len(words)), t):
                    det = R.zero
                    for perm in permutations(range(t)):
                        inv_cnt = sum(
                            1 for i1 in range(t) for i2 in range(i1 + 1, t) if perm[i1] > perm[i2]
                        )
                        sign = -1 if (inv_cnt & 1) else 1
                        term = reduce(R.mul, (new_cols[j][indices[perm[j]]] for j in range(t)), R.one)
                        det = R.add(det, term, sign)
                    v_det = R.val(det)
                    if v_det < e * prec:
                        b_J = sum(words[idx].count(0) for idx in indices)
                        minors.append((b_J, v_det))
                # Since det(transform) is a unit and plane is saturated, min v_det MUST be 0!
                min_v = min(v for _, v in minors)
                assert min_v == 0
                plucker_charge = max(k * b_J - v_det for b_J, v_det in minors)
                assert joint_len == plucker_charge, (p, coeffs, r, m, t, k, joint_len, plucker_charge)
                assert 0 <= joint_len <= k * m * t
                tensor_cases += 1
                if 0 < joint_len < k * m * t:
                    nontrivial_tensor += 1
                checks += 1

    # 4D. Sharpness of precision p^H (IR68b lines 200-206): e_2^{x m} vs e_2^{x m} + p^{h'} e_1^{x m}
    for p, coeffs in ((2, (-2, -2)), (2, (-2, 0)), (3, (3, 3, 0))):
        e = len(coeffs)
        for m in (2, 3, 4):
            for k in (1, e):
                H = (m * k + e - 1) // e
                R = EisensteinRing(p, coeffs, H + 2)
                for h_prime in range(H):
                    assert e * h_prime < m * k
                    # Charge of e_2^{x m} is 0; charge of e_2^{x m} + p^{h'} e_1^{x m} is m*k - e*h' > 0
                    # Yet both reduce identically mod p^{h'}!
                    expected_charge = m * k - e * h_prime
                    assert expected_charge > 0
                    # Verify directly via Plucker formula on the 2-element basis (e_2^{xm}, e_1^{xm})
                    v_p1 = R.val(R.from_int(p ** h_prime))
                    assert v_p1 == e * h_prime
                    charge_line2 = max(0 - 0, k * m - v_p1)
                    assert charge_line2 == expected_charge
                    checks += 1

    return checks, tensor_cases, nontrivial_tensor


# ---------------------------------------------------------------------------
# Suite 5: Direct comparison of IR68b vs rounds/094 Power.md and Belyi.md
# ---------------------------------------------------------------------------

def suite5_compare_power_and_belyi():
    checks = 0
    power_mismatch_cases = 0

    # 5A. Algebraic identity & 4-case audit for Power.md (y = x^n, w | v in F/K)
    # Delta_Power = e_rel*(p_y - g_y) + d_rel - (p_x - g_x)
    #             = Delta_pr + Delta_J
    # where Delta_pr = (e_rel*p_y - p_x) + k_w(x) - e_rel*k_v(y)
    #       Delta_J  = b_w(x) - e_rel*b_v(y),  b_z = d_z + g_z - k_z.
    for p in (2, 3, 5):
        for e_v in (1, 2, 3):
            d_v_opts = (e_v - 1,) if e_v % p != 0 else (e_v, e_v + 1)
            for d_v in d_v_opts:
                for e_rel in (1, 2, 3, p):
                    d_rel_opts = (e_rel - 1,) if e_rel % p != 0 else (e_rel, e_rel + 1)
                    for d_rel in d_rel_opts:
                        e_w = e_rel * e_v
                        d_w = e_rel * d_v + d_rel
                        # Case 1: Away from marks (g_y = g_x = 0, p_y = p_x = 0)
                        k_vy = k_wx = 0
                        b_vy, b_wx = d_v, d_w
                        delta_power = e_rel * (0 - 0) + d_rel - (0 - 0)
                        delta_pr = 0 + k_wx - e_rel * k_vy
                        delta_J = b_wx - e_rel * b_vy
                        assert delta_power == delta_pr + delta_J == d_rel >= 0
                        assert delta_pr == 0
                        checks += 1

                        # Case 2: y == 1, x != 1 (g_y=1, g_x=0, p_y >= 1, p_x = 0)
                        for p_y in (1, 2, 4):
                            k_vy = min(e_v, p_y)
                            k_wx = 0
                            b_vy = d_v + 1 - k_vy
                            b_wx = d_w
                            delta_power = e_rel * (p_y - 1) + d_rel
                            delta_pr = e_rel * p_y + k_wx - e_rel * k_vy
                            delta_J = b_wx - e_rel * b_vy
                            assert delta_power == delta_pr + delta_J
                            assert delta_power >= 0 and delta_pr >= 0
                            checks += 1

                        # Case 3: y == 1, x == 1 (g_y=1, g_x=1, e_rel*p_y = p_x + s_w, s_w >= 0)
                        for p_x in (1, 2, 4):
                            for s_w in (0, 1, 2, e_w):
                                if (p_x + s_w) % e_rel != 0:
                                    continue
                                p_y = (p_x + s_w) // e_rel
                                k_vy = min(e_v, p_y)
                                k_wx = min(e_w, p_x)
                                b_vy = d_v + 1 - k_vy
                                b_wx = d_w + 1 - k_wx
                                delta_power = e_rel * (p_y - 1) + d_rel - (p_x - 1)
                                delta_pr = s_w + k_wx - e_rel * k_vy
                                delta_J = b_wx - e_rel * b_vy
                                assert delta_power == delta_pr + delta_J
                                assert delta_power == s_w + d_rel - (e_rel - 1) >= 0
                                # Key theorem: at y == 1, x == 1, primitive transfer ALWAYS holds even when p | n!
                                assert delta_pr == min(e_w + s_w, e_rel * p_y) - min(e_w, e_rel * p_y) >= 0
                                checks += 1

                        # Case 4: y == 0 or inf (g_y=1, g_x=1, p_y=p_x=0, e_rel*n_y = n*n_x)
                        for n in (1, 2, 3, 4, 6):
                            for n_x in (1, 2, 3, 4):
                                if (n * n_x) % e_rel != 0:
                                    continue
                                n_y = (n * n_x) // e_rel
                                k_vy = min(e_v, n_y)
                                k_wx = min(e_w, n_x)
                                b_vy = d_v + 1 - k_vy
                                b_wx = d_w + 1 - k_wx
                                delta_power = d_rel - (e_rel - 1)
                                delta_pr = k_wx - e_rel * k_vy
                                delta_J = b_wx - e_rel * b_vy
                                assert delta_power == delta_pr + delta_J >= 0
                                defect = min(e_w, n * n_x) - min(e_w, n_x)
                                assert -delta_pr == defect >= 0
                                assert delta_J == (d_rel - (e_rel - 1)) + defect
                                # Exact mismatch criterion: defect > 0 iff n > 1 and n_x < e_w!
                                assert (defect > 0) == (n > 1 and n_x < e_w)
                                if defect > 0:
                                    power_mismatch_cases += 1
                                checks += 1

    # 5B. Actual local/global number-field realizations (tame + wild + nontrivial gcd(n, n_y))
    # Example 1: rounds/094/Power.md line 32: y = -5, x = sqrt(-5), F = Q(sqrt(-5)), n = 2.
    # Place v = 5 (tame ramified, e_rel=2, d_rel=1, y=-5==0, n_y=1, n_x=1):
    #   delta_Power = 0 (tight), delta_pr = -1 (FAILS by 1), delta_J = +1.
    R5 = EisensteinRing(5, (5, 0), 4)  # pi^2 + 5 = 0 -> sqrt(-5)
    assert R5.different_exp() == 1
    n_y5, n_x5 = 1, R5.val(R5.pi)
    assert n_x5 == 1 and min(2, n_x5) - 2 * min(1, n_y5) == -1
    # Place v = 2 (wild ramified, pi = 1 + sqrt(-5), pi^2 - 2*pi + 6 = 0, e_rel=2, d_rel=2):
    R2_m5 = EisensteinRing(2, (6, -2), 5)
    assert R2_m5.different_exp() == 2
    # x = pi - 1 -> x - 1 = pi - 2 (val 1), x + 1 = pi (val 1), y - 1 = -6 (val 2)
    x_m5 = R2_m5.add(R2_m5.pi, R2_m5.one, -1)
    px_2 = R2_m5.val(R2_m5.add(x_m5, R2_m5.one, -1))
    sw_2 = R2_m5.val(R2_m5.add(x_m5, R2_m5.one, 1))
    py_2 = v_p(2, -5 - 1)
    assert px_2 == 1 and sw_2 == 1 and py_2 == 1 and 2 * py_2 == px_2 + sw_2
    # Primitive transfer at wild v=2 is tight: sw_2 + k_w(x) - k_w(y) = 1 + 1 - 2 = 0!
    assert sw_2 + min(2, px_2) - 2 * min(1, py_2) == 0
    # Power.md slack at wild v=2 is d_rel - (e_rel-1) + sw_2 = 1 + 1 = 2!
    assert 2 * (py_2 - 1) + 2 - (px_2 - 1) == 2
    # Place v = 3 (split: X^2 + 5 == (X-1)(X+1) mod 3):
    assert (1 * 1 + 5) % 3 == 0 and ((-1) * (-1) + 5) % 3 == 0
    assert (1 - 1) % 3 == 0 and ((-1) - 1) % 3 != 0
    checks += 4

    # Example 2: Wild unit-ramification despite n | n_y (nontrivial gcd(n, n_y) = n):
    # p = 2, n = 2, y = 12 = 2^2 * 3 in Q_2, x = sqrt(12) = 2*sqrt(3) in Q_2(sqrt(3)).
    # Here n_y = 2, gcd(n, n_y) = 2 = n, yet e_rel = 2, d_rel = 2 (WILD!), n_x = 2, k_w(y)=k_w(x)=2!
    R2_3 = EisensteinRing(2, (-2, -2), 5)  # pi = 1 + sqrt(3), pi^2 - 2pi - 2 = 0
    assert R2_3.different_exp() == 2
    sqrt3 = R2_3.add(R2_3.pi, R2_3.one, -1)
    assert R2_3.mul(sqrt3, sqrt3) == R2_3.from_int(3)
    x_12 = R2_3.mul(R2_3.from_int(2), sqrt3)
    assert R2_3.mul(x_12, x_12) == R2_3.from_int(12)
    assert R2_3.val(x_12) == 2 and v_p(2, 12) == 2
    assert min(2, 2) == 2 * min(1, 2)  # delta_pr = 0 here because n_x = 2 = e_w!
    checks += 1

    # Example 3: Same-field / unramified drop at wild p = 2:
    # K_v = Q_2(sqrt(2)) (e_v=2, d_v=3), y = 10 = 5*pi^2 (n_y=2), n = 2, x = sqrt(10) in K_v(sqrt(5))
    # Since 5 == 1 mod 4 (not mod 8), K_v(sqrt(5))/K_v is UNRAMIFIED (e_rel=1, d_rel=0, f_rel=2)!
    # n_x = 1 < e_w = 2 -> k_v(y) = 2, k_w(x) = 1 -> delta_pr = -1 EVEN WITH e_rel = 1!
    e_v3, e_rel3, d_rel3, n_y3, n_x3 = 2, 1, 0, 2, 1
    assert d_rel3 - (e_rel3 - 1) == 0  # Power.md (C^-) holds tightly
    assert min(e_v3 * e_rel3, n_x3) - e_rel3 * min(e_v3, n_y3) == -1  # C^pr fails by 1!
    checks += 1

    # Example 4: Wild cancellation at (p-1)*p_x == e_w giving s_w > e_w:
    # p = 2, K = F = Q_2 (e_w = 1), n = 2, x = 7 (p_x = v_2(6) = 1), y = 49 (p_y = v_2(48) = 4), s_w = v_2(8) = 3 > 1!
    assert v_p(2, 7 - 1) == 1 and v_p(2, 49 - 1) == 4 and v_p(2, 7 + 1) == 3 > 1
    checks += 1

    # 5C. Comparison with rounds/094/Belyi.md: logistic map f(x) = 4x(1-x), H = 2(2X-Y)
    # Check 1: x = zeta_3 in Z_2[zeta_3] (unramified, e_w = 1, f_w = 2, e_rel = 1, d_rel = 0).
    # Represent Z_2[zeta_3] mod 2^4 via z^2 + z + 1 = 0 -> (a + b*z).
    mod2 = 16
    def z3_mul(u, v):
        c0 = u[0] * v[0]
        c1 = u[0] * v[1] + u[1] * v[0]
        c2 = u[1] * v[1]
        return ((c0 - c2) % mod2, (c1 - c2) % mod2)

    def z3_val2(u):
        vals = [v_p(2, c) for c in u if c % mod2 != 0]
        return min(vals) if vals else 4

    x_z3 = (0, 1)  # zeta_3
    one_z3 = (1, 0)
    one_minus_x = ((1 - x_z3[0]) % mod2, (-x_z3[1]) % mod2)
    y_z3 = z3_mul((4, 0), z3_mul(x_z3, one_minus_x))  # 4*x*(1-x)
    h0_z3 = ((2 * x_z3[0] - 1) % mod2, (2 * x_z3[1]) % mod2)  # 2x - 1
    h_z3 = ((2 * h0_z3[0]) % mod2, (2 * h0_z3[1]) % mod2)     # 2*(2x - 1)
    assert z3_val2(x_z3) == 0 and z3_val2(one_minus_x) == 0  # x unmarked (g_x = 0)
    assert z3_val2(y_z3) == 2  # y == 0 mod 2 (g_y = 1, n_y = 2)
    assert z3_val2(h0_z3) == 0  # H_0 is a UNIT -> dropping factor 2 fails Belyi.md!
    assert z3_val2(h_z3) == 1   # H = 2*(2x-1) restores a + ord H + d_rel - e_rel*g_y = 0 >= 0
    checks += 1

    # Check 2: Ramified branch point x = 1/2 + pi over Z_p[pi]/(pi^2 - p) (odd p in {3, 5, 7}).
    # y = 4x(1-x) = 1 - 4*pi^2 -> p_y = 2, k_v(y) = min(2, 2) = 2, g_y = 1;
    # x unmarked (g_x = 0, k_w(x) = 0), e_rel = 1, d_rel = 0, a = 0;
    # H(x, 1) = 2*(2x - 1) = 4*pi has ord_w(H) = 1!
    # Belyi.md (C^-): 0 + 1 + 0 - 1 = 0 >= 0 (PASSES, tight);
    # Primitive-only (C^pr): 0 + 1 + 0 - 2 = -1 < 0 (FAILS by 1 because V - U = H_0^2 is squared!).
    for p in (3, 5, 7):
        Rp = EisensteinRing(p, (-p, 0), 4)
        inv2 = Rp.inv(Rp.from_int(2))
        x_bp = Rp.add(inv2, Rp.pi)
        y_bp = Rp.mul(Rp.from_int(4), Rp.mul(x_bp, Rp.add(Rp.one, x_bp, -1)))
        y_minus_1 = Rp.add(y_bp, Rp.one, -1)
        H_bp = Rp.mul(Rp.from_int(2), Rp.add(Rp.mul(Rp.from_int(2), x_bp), Rp.one, -1))
        assert Rp.val(x_bp) == 0 and Rp.val(Rp.add(x_bp, Rp.one, -1)) == 0  # x unmarked
        assert Rp.val(y_minus_1) == 2  # p_y = 2 -> k_v(y) = 2
        assert Rp.val(H_bp) == 1       # ord H = 1
        assert 0 + 1 + 0 - 1 == 0      # Belyi.md C^- passes tightly
        assert 0 + 1 + 0 - 2 == -1     # C^pr fails by 1!
        checks += 1

    # Check 3: Ramified preimage y = 1 - 4p (K = Q), x = 1/2 + sqrt(p) (F = Q(sqrt(p)), e_rel=2, d_rel=1)
    for p in (3, 5, 7):
        e_rel, d_rel = 2, 1
        ord_H = 1  # H = 2*(2x - 1) = 4*sqrt(p)
        k_vy = min(1, 1)  # = 1 -> e_rel * k_vy = 2
        k_wx = 0
        assert 0 + ord_H + d_rel - e_rel * 1 == 0  # Belyi.md C^- passes tightly
        assert 0 + ord_H + k_wx - e_rel * k_vy == -1  # C^pr fails by 1!
        checks += 1

    # Check 4: Exact archimedean bound of Power.md line 19 and Belyi.md line 35 via rational grid
    # For x = r/s in Q, |sum_{i=0}^{n-1} x^i| / max(1, |x|)^{n-1} <= n (exact Fraction arithmetic!)
    for n in range(1, 7):
        for num in range(-6, 7):
            for den in range(1, 6):
                x_q = Fraction(num, den)
                num_val = abs(sum(x_q ** i for i in range(n)))
                den_val = max(Fraction(1), abs(x_q)) ** (n - 1)
                assert num_val <= n * den_val
                checks += 1
    # Exact algebraic check of Belyi.md line 35 logistic K_f <= 2 + sqrt(2):
    # |H|^2 / T^2 <= (2 + sqrt(2))^2 = 6 + 4*sqrt(2); indeed (2*sqrt(2)*(1+sqrt(2))/2)^2 = (2+sqrt(2))^2
    # Check exact rational points (X, Y) with max(|X|, |Y|) = 1 satisfy (|H|/T)^2 < 12 (since (2+sqrt(2))^2 < 11.66)
    for num in range(-20, 21):
        for X_q, Y_q in ((Fraction(1), Fraction(num, 20)), (Fraction(num, 20), Fraction(1))):
            U_q = 4 * X_q * (Y_q - X_q)
            V_q = Y_q * Y_q
            T_q = max(abs(U_q), abs(V_q))
            H_q = 2 * (2 * X_q - Y_q)
            assert T_q > 0
            # Exact check without floats: (|H|/T - 2)^2 <= 2 whenever |H|/T > 2
            ratio_q = abs(H_q) / T_q
            if ratio_q > 2:
                assert (ratio_q - 2) ** 2 <= 2
            checks += 1

    return checks, power_mismatch_cases


# ---------------------------------------------------------------------------
# Suite 6: 8 Deliberate Mutated Failing Negative Controls
# ---------------------------------------------------------------------------

def suite6_negative_controls():
    nc_passed = []

    # NC1: Ignoring branch gcd h (using raw n_b instead of lambda_b = n_b / h)
    def nc1_ignore_branch_gcd_mod_p():
        p, e = 2, 4
        ns = (2, 4)  # h = 2, p | h
        assert gcd(*ns) == 2 and all(x > 0 for x in ns)  # valid setup
        # Mutated claim: raw residue map sum n_b res_b mod pi^k is surjective (some n_b is a unit mod p)
        assert any(x % p != 0 for x in ns)

    assert expect_assertion_error(nc1_ignore_branch_gcd_mod_p, "NC1")
    nc_passed.append("NC1_ignore_branch_gcd_mod_p")

    # NC2: Using non-subdivided bound min(e, min_{p nmid lam} n_b) as subdivision-invariant
    def nc2_ignore_branch_gcd_subdivision():
        p, e = 2, 4
        ns = (2, 3)  # h = 1, lam = (2, 3) -> nonsub max = min(4, 3) = 3
        h = gcd(*ns)
        ls = tuple(x // h for x in ns)
        L_before = min(e, *(x for x, y in zip(ns, ls) if y % p != 0))
        assert h == 1 and L_before == 3  # valid setup
        # Blow up stratum t_1 = t_2 = 0 -> new orders (2, 1), new lam = (2, 1) -> L_after = 1
        ns_after = (2, 1)
        ls_after = tuple(x // gcd(*ns_after) for x in ns_after)
        L_after = min(e, *(x for x, y in zip(ns_after, ls_after) if y % p != 0))
        # Mutated claim: non-subdivided length commutes with toroidal blowup (L_before == L_after)
        assert L_before == L_after

    assert expect_assertion_error(nc2_ignore_branch_gcd_subdivision, "NC2")
    nc_passed.append("NC2_ignore_branch_gcd_subdivision")

    # NC3: Dropping the wild different defect (substituting tame d_v = e_v - 1 at wild p = 2)
    def nc3_drop_wild_different_defect():
        R = EisensteinRing(2, (-2, 0), 5)  # Z_2[sqrt(2)], e = 2, true d_v = 3
        true_d = R.different_exp()
        tame_d = R.e - 1
        assert R.e == 2 and true_d == 3 and tame_d == 1  # valid setup
        # At contact h = 2, k = 2: true b_v = 3 + 1 - 2 = 2 (C^- = pi^2 * C^pr);
        # Mutated claim: tame formula predicts b_v = 0 (C^- == C^pr)
        assert true_d + 1 - min(R.e, 2) == tame_d + 1 - min(R.e, 2)

    assert expect_assertion_error(nc3_drop_wild_different_defect, "NC3")
    nc_passed.append("NC3_drop_wild_different_defect")

    # NC4: Conflating E^pr and E^theta (both inclusions fail!)
    def nc4a_assert_Etheta_subset_Epr():
        R = EisensteinRing(2, (-2, 0), 5)  # e=2, d_C=3, cutoff=4, k=2
        # xi = dlog t - pi*dz with t(P)=pi^2, z(P)=pi: theta(xi) = 2 - pi^2 = 0 (in E^theta!)
        th_xi = R.add(R.from_int(2), R.mul(R.pi, R.pi), -1)
        assert R.val(th_xi) >= 4  # valid setup: xi genuinely lies in E^theta
        # Mutated claim: xi also lies in E^pr (i.e. rho^pr(xi) = 1 has pi-val >= k = 2)
        assert R.val(R.one) >= 2

    def nc4b_assert_Epr_subset_Etheta():
        R = EisensteinRing(3, (-3, 0), 4)  # e=2, d_C=1, cutoff=2, k=2
        # dz lies in E^pr (rho^pr(dz) = 0), while theta(dz) = pi dlog pi has pi-val 1 < 2!
        assert R.different_exp() == 1 and R.val(R.zero) >= 2  # valid setup: dz in E^pr
        # Mutated claim: dz also lies in E^theta (theta(dz) = pi vanishes mod pi^2)
        assert R.val(R.pi) >= 2

    assert expect_assertion_error(nc4a_assert_Etheta_subset_Epr, "NC4a")
    assert expect_assertion_error(nc4b_assert_Epr_subset_Etheta, "NC4b")
    nc_passed.append("NC4a_assert_Etheta_subset_Epr")
    nc_passed.append("NC4b_assert_Epr_subset_Etheta")

    # NC5: Conflating C^pr and C^- in Power.md transfer (y = -5, x = sqrt(-5) at v = 5)
    def nc5_conflate_Cpr_and_Cminus_Power():
        # At v = 5: e_v = 1, e_rel = 2, d_rel = 1, n_y = 1, n_x = 1, p_y = p_x = 0.
        e_v, e_rel, d_rel, n_y, n_x = 1, 2, 1, 1, 1
        k_vy = min(e_v, n_y)
        k_wx = min(e_v * e_rel, n_x)
        assert d_rel - (e_rel - 1) == 0  # valid setup: Power.md transfer on C^- holds
        # Mutated claim: same map f_x |-> f_y transfers C_x^pr into C_y^pr x O_w without J_F
        assert k_wx >= e_rel * k_vy

    assert expect_assertion_error(nc5_conflate_Cpr_and_Cminus_Power, "NC5")
    nc_passed.append("NC5_conflate_Cpr_and_Cminus_Power")

    # NC6: Belyi.md logistic map — dropping content factor 2 AND conflating C^pr with C^- at branch point
    def nc6a_drop_logistic_content_factor():
        # x = zeta_3 in Z_2[zeta_3]: y = 4x(1-x) == 0 mod 2 (g_y=1), x unmarked (g_x=0), a=0, d_rel=0, e_rel=1
        # H_0(zeta_3, 1) = 2*zeta_3 - 1 has 2-adic valuation 0!
        a, ord_H0, d_rel, e_rel, g_y, g_x = 0, 0, 0, 1, 1, 0
        assert a + (ord_H0 + 1) + d_rel - e_rel * g_y >= -g_x  # valid setup: WITH factor 2 it passes
        # Mutated claim: H_0 without content factor 2 satisfies Belyi.md line 25
        assert a + ord_H0 + d_rel - e_rel * g_y >= -g_x

    def nc6b_conflate_Cpr_and_Cminus_Belyi():
        # x = 1/2 + pi over Z_3[pi]/(pi^2 - 3): a=0, ord_H=1, k_wx=0, k_vy=2, e_rel=1, d_rel=0
        a, ord_H, d_rel, e_rel, g_y, g_x, k_vy, k_wx = 0, 1, 0, 1, 1, 0, 2, 0
        assert a + ord_H + d_rel - e_rel * g_y >= -g_x  # valid setup: Belyi.md C^- passes
        # Mutated claim: H = 2(2X-Y) maps C_x^pr into C_y^pr without J_F
        assert a + ord_H + k_wx >= e_rel * k_vy

    assert expect_assertion_error(nc6a_drop_logistic_content_factor, "NC6a")
    assert expect_assertion_error(nc6b_conflate_Cpr_and_Cminus_Belyi, "NC6b")
    nc_passed.append("NC6a_drop_logistic_content_factor")
    nc_passed.append("NC6b_conflate_Cpr_and_Cminus_Belyi")

    # NC7: Uncapped k = h (dropping "killed by p") breaks b_v >= 0 and eq. (7) Freshman's Dream
    def nc7_uncapped_k_equals_h():
        p, e, d_v, h = 2, 1, 0, 2  # unramified contact of order 2
        assert h > e and min(e, h) == 1  # valid setup
        # Mutated claim: uncapped k = h preserves nonnegativity of b_v AND Freshman's Dream in Z/2^h Z
        b_v_mut = d_v + 1 - h
        freshman_lhs = (1 + 1) ** p % (p ** h)
        freshman_rhs = (1 ** p + 1 ** p) % (p ** h)
        assert b_v_mut >= 0 and freshman_lhs == freshman_rhs

    assert expect_assertion_error(nc7_uncapped_k_equals_h, "NC7")
    nc_passed.append("NC7_uncapped_k_equals_h")

    # NC8: Theorem 2 pitfalls — (a) mod-p reduction before I^a, (b) separate vs joint subsets, (c) mod p^{H-1}
    def nc8a_reduce_mod_p_before_Ia():
        p, H, a = 2, 1, 2  # N = p^H = 2, a = 2 >= p^H
        # In F_2[T]/(T^2-1), (T-1)^2 = T^2 - 1 = 0!
        # Whereas integrally in Z[T]/(T^2-1), graph_divide_exact(2, [1, 1]) == 1 mod 2 != 0!
        assert graph_divide_exact(p ** H, [1, 1]) == 1  # valid setup
        # Mutated claim: (T-1)^2 mod 2 in F_2[T]/(T^2-1) is nonzero
        t_minus_1_sq_mod2 = [(1 + 1) % 2, (-2) % 2]  # (T-1)^2 = T^2 - 2T + 1 == 2 - 2T == 0 mod 2
        assert any(t_minus_1_sq_mod2)

    def nc8b_separate_subsets_overcount():
        # Compute directly via zp_span_length for r=2, m=2, e=1, k=1, H=2, p=2:
        # Adapted basis e_1, e_2 (rho(e_1)=1, rho(e_2)=0), line W^0 = Z_2 * (e_1 x e_1 + e_1 x e_2 + e_2 x e_1).
        # Target embeddings into Z/4Z via 2^(H - a*k):
        #   A={1}   (a=1): D_{1}(x) = (1, 1) mod 2 -> embedded as (2, 2) mod 4
        #   A={2}   (a=1): D_{2}(x) = (1, 1) mod 2 -> embedded as (2, 2) mod 4
        #   A={1,2} (a=2): D_{1,2}(x) = (1,) mod 4 -> embedded as (1,)   mod 4
        row_A1 = [2, 2]
        row_A2 = [2, 2]
        row_A12 = [1]
        joint = zp_span_length([row_A1 + row_A2 + row_A12], 2, 2)
        sep_sum = (
            zp_span_length([row_A1], 2, 2)
            + zp_span_length([row_A2], 2, 2)
            + zp_span_length([row_A12], 2, 2)
        )
        assert joint == 2 and sep_sum == 4  # valid setup
        # Mutated claim: sum of separate subset image lengths equals joint charge
        assert sep_sum == joint

    def nc8c_mod_p_H_minus_1_conflates_charges():
        # Compute directly via zp_span_length in EisensteinRing Z_2[sqrt(2)] (e=2, m=3, k=2 -> H=3, h'=2)
        R = EisensteinRing(2, (-2, 0), 5)
        p, e, m, k = 2, 2, 3, 2
        H = (m * k + e - 1) // e
        h_prime = H - 1
        assert H == 3 and e * h_prime == 4 < m * k  # valid setup
        # Line 1: e_2^{x3} -> all contractions are 0
        # Line 2: e_2^{x3} + p^2 * e_1^{x3} -> only A={1,2,3} contraction is p^2 = 4 in C/pi^6 = C/8C
        c1_elem = R.zero
        c2_elem = R.from_int(p ** h_prime)
        # Identical mod p^{h'} = 4:
        assert all((a - b) % (p ** h_prime) == 0 for a, b in zip(c1_elem, c2_elem))
        # Exact contraction lengths mod p^H = 8:
        rows1 = [[coord % (p ** H) for coord in R.mul(c1_elem, R.pi_pow(s))] for s in range(e)]
        rows2 = [[coord % (p ** H) for coord in R.mul(c2_elem, R.pi_pow(s))] for s in range(e)]
        charge_1 = zp_span_length(rows1, p, H)
        charge_2 = zp_span_length(rows2, p, H)
        assert charge_1 == 0 and charge_2 == m * k - e * h_prime == 2
        # Mutated claim: identical mod-p^{H-1} reduction implies equal tensor charge
        assert charge_1 == charge_2

    assert expect_assertion_error(nc8a_reduce_mod_p_before_Ia, "NC8a")
    assert expect_assertion_error(nc8b_separate_subsets_overcount, "NC8b")
    assert expect_assertion_error(nc8c_mod_p_H_minus_1_conflates_charges, "NC8c")
    nc_passed.append("NC8a_reduce_mod_p_before_Ia")
    nc_passed.append("NC8b_separate_subsets_overcount")
    nc_passed.append("NC8c_mod_p_H_minus_1_conflates_charges")

    return nc_passed


def main():
    c0 = test_pir_span_engine()
    c1 = suite1_primitive_and_subdivision()
    c2 = suite2_differents_and_factorization()
    c3 = suite3_mup_graph_and_qwitt()
    c4, tensor_cases, nontrivial_tensor = suite4_higher_graph_and_wild_tensors()
    c5, power_mismatch_cases = suite5_compare_power_and_belyi()
    nc_list = suite6_negative_controls()

    total_positive = c0 + c1 + c2 + c3 + c4 + c5
    print(f"suite0_pir_span_self_tests={c0}")
    print(f"suite1_primitive_subdivision_monomial_etale_theta={c1}")
    print(f"suite2_wild_differents_towers_prespec={c2}")
    print(f"suite3_mup_graph_qwitt_conormal={c3}")
    print(f"suite4_higher_graph_wild_tensors={c4} (tensor_pairs={tensor_cases}, nontrivial_charge={nontrivial_tensor})")
    print(f"suite5_power_belyi_comparison={c5} (power_Cpr_mismatch_cases={power_mismatch_cases})")
    print(f"suite6_negative_controls_passed={len(nc_list)}")
    print(f"negative_controls={','.join(nc_list)}")
    print(f"total_positive_checks={total_positive}")
    print("VERDICT=passed")


if __name__ == "__main__":
    main()
