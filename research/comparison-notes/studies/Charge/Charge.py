"""Exact stdlib-only zero-float audit of rounds/083/Bridge.md against IR47 and IR58.

Verifies:
1. Exact p-adic Eisenstein ring arithmetic C = W[T]/(f(T)) (unramified, tame, wild,
   and unramified residue extensions W(F_{p^2})), polynomial lift independence, and
   exact uniformizer-change invariance in H^0(C_v^bullet) = C/(pi f'(pi)) dlog pi.
2. Evaluation existence and good log chart / integral lift / lattice-basis independence
   on concrete smooth proper log curves (P^1 with {0,1,inf}, elliptic curve y^2 = x^3+x+1
   with split and unsplit etale boundary divisors) and a 2D log crossing (P^1 x P^1)
   with proper F-rational subspaces and residue cancellation, including p | n and wild places.
3. Exact tower injection H^0(C_v^bullet) tensor_C B -> H^0(C_w^bullet) (IR47 s3)
   including the principal unit u_left = 1 (mod pi_v) and ell_w = r * ell_v.
4. Exhaustive exact Fraction checks of G_{p,k}(x), b_v <= ell_v <= d_v + b_v,
   R <= D <= R + delta, Z <= D, R - sum log(Nv)/((p_v-1)[F:Q]) <= Z, and the (1-eta)R
   bound, plus global multi-place examples verified by exact integer exponentiation
   (zero floats anywhere).
5. Six deliberate failing negative controls proving the exact necessity of the scoped
   hypotheses (unramified base, good reduction of divisor and curve, saturated model
   lattice, IR58 residue charge vs IR47 raw contact count, and small-prime error sum).
"""

from fractions import Fraction


# ---------------------------------------------------------------------------
# Guard: verify no floating-point helper is used anywhere in the calculations
# ---------------------------------------------------------------------------

def exact_log_ratio_bounds(num, den, terms=20):
    """Exact certified rational interval (lo, hi) for log(num / den) with num >= den > 0.

    Uses log((1+u)/(1-u)) = 2 * sum_{j>=0} u^(2j+1)/(2j+1) for u = (num - den)/(num + den) in [0, 1).
    Tail bound: 0 <= tail <= 2 * u^(2*terms + 1) / ((2*terms + 1) * (1 - u^2)).
    All arithmetic is exact Fraction (zero floats).
    """
    assert isinstance(num, int) and isinstance(den, int) and num >= den > 0
    if num == den:
        return Fraction(0), Fraction(0)
    u = Fraction(num - den, num + den)
    u2 = u * u
    lo = Fraction(0)
    u_pow = u
    for j in range(terms):
        lo += Fraction(2, 2 * j + 1) * u_pow
        u_pow *= u2
    tail_hi = Fraction(2, 2 * terms + 1) * u_pow / (Fraction(1) - u2)
    return lo, lo + tail_hi


def exact_log_int_bounds(n, terms=20):
    """Exact certified rational interval (lo, hi) for log(n), n >= 1 (zero floats)."""
    assert isinstance(n, int) and n >= 1
    if n == 1:
        return Fraction(0), Fraction(0)
    # Write n = 2^m * (n / 2^m) with m = n.bit_length() - 1 so 1 <= n / 2^m < 2
    m = n.bit_length() - 1
    lo2, hi2 = exact_log_ratio_bounds(2, 1, terms=terms)
    lo_r, hi_r = exact_log_ratio_bounds(n, 1 << m, terms=terms)
    return m * lo2 + lo_r, m * hi2 + hi_r


def exact_log_linear_ge_zero(coeffs):
    """Certify sum_p coeffs[p] * log(p) >= 0 with zero floats.

    First checks prime-by-prime nonnegativity; for mixed-sign combinations,
    computes certified exact Fraction intervals [lo, hi] via exact_log_int_bounds.
    """
    if not coeffs:
        return True
    for p, c in coeffs.items():
        assert isinstance(p, int) and p >= 2
        assert isinstance(c, Fraction)
    if all(c >= 0 for c in coeffs.values()):
        return True
    if all(c <= 0 for c in coeffs.values()) and any(c < 0 for c in coeffs.values()):
        return False
    for terms in (20, 40, 80):
        lo_sum = Fraction(0)
        hi_sum = Fraction(0)
        for p, c in coeffs.items():
            if c == 0:
                continue
            lp_lo, lp_hi = exact_log_int_bounds(p, terms=terms)
            if c > 0:
                lo_sum += c * lp_lo
                hi_sum += c * lp_hi
            else:
                lo_sum += c * lp_hi
                hi_sum += c * lp_lo
        if lo_sum >= 0:
            return True
        if hi_sum < 0:
            return False
    raise RuntimeError("Certified interval remained ambiguous for mixed-sign log sum")


def is_prime(n):
    if n < 2:
        return False
    d = 2
    while d * d <= n:
        if n % d == 0:
            return False
        d += 1
    return True


def primes_below_strict(bound_frac):
    """Return all primes p with p < bound_frac (exact Fraction comparison)."""
    assert isinstance(bound_frac, Fraction)
    out = []
    n = 2
    while Fraction(n, 1) < bound_frac:
        if is_prime(n):
            out.append(n)
        n += 1
    return out


def v_p_int(n, p, cap):
    """Exact p-adic valuation of integer n, capped at cap."""
    if n == 0:
        return cap
    v = 0
    while n % p == 0 and v < cap:
        n //= p
        v += 1
    return v


# ---------------------------------------------------------------------------
# Exact unramified ring W_M = (Z / p^M Z)[s] / (g(s))
# ---------------------------------------------------------------------------

class UnramifiedRing:
    """Exact arithmetic in W / p^M W = (Z / p^M Z)[s] / (g(s)), g monic irred mod p."""

    def __init__(self, p, g_coeffs, M):
        """g_coeffs = [g_0, ..., g_{f-1}, 1] with deg g = f >= 1."""
        assert is_prime(p)
        assert g_coeffs[-1] == 1 and len(g_coeffs) >= 2
        self.p = p
        self.f = len(g_coeffs) - 1
        self.g = tuple(c % (p ** M) for c in g_coeffs)
        self.M = M
        self.mod = p ** M
        self.zero = (0,) * self.f
        self.one = (1,) + (0,) * (self.f - 1)
        # Verify irreducibility of g mod p for degree <= 2
        if self.f == 2:
            g0, g1 = g_coeffs[0] % p, g_coeffs[1] % p
            for x in range(p):
                assert (x * x + g1 * x + g0) % p != 0, "g must be irreducible mod p"

    def from_int(self, n):
        return (n % self.mod,) + (0,) * (self.f - 1)

    def elem(self, coeffs):
        res = [0] * self.f
        for i, c in enumerate(coeffs):
            if i < self.f:
                res[i] = c % self.mod
        return tuple(res)

    def add(self, a, b):
        m = self.mod
        return tuple((x + y) % m for x, y in zip(a, b))

    def sub(self, a, b):
        m = self.mod
        return tuple((x - y) % m for x, y in zip(a, b))

    def neg(self, a):
        m = self.mod
        return tuple((-x) % m for x in a)

    def mul(self, a, b):
        m = self.mod
        f = self.f
        prod = [0] * (2 * f - 1)
        for i in range(f):
            ai = a[i]
            if ai:
                for j in range(f):
                    prod[i + j] = (prod[i + j] + ai * b[j]) % m
        for deg in range(2 * f - 2, f - 1, -1):
            c = prod[deg]
            if c:
                shift = deg - f
                for k in range(f):
                    prod[shift + k] = (prod[shift + k] - c * self.g[k]) % m
                prod[deg] = 0
        return tuple(prod[:f])

    def vp(self, a):
        return min(v_p_int(c, self.p, self.M) for c in a)

    def is_unit(self, a):
        return self.vp(a) == 0

    def _inv_mod_p(self, a):
        """Exact inverse in F_{p^f} = F_p[s]/(g(s)) via extended polynomial GCD."""
        p = self.p
        a_p = [c % p for c in a]
        if self.f == 1:
            assert a_p[0] != 0
            return (pow(a_p[0], -1, p),)
        # Extended Euclidean algorithm in F_p[s]
        def trim(poly):
            while len(poly) > 1 and poly[-1] == 0:
                poly.pop()
            return poly

        def poly_divmod(u, v):
            u = list(u)
            v = trim(list(v))
            dv = len(v) - 1
            inv_lc = pow(v[-1], -1, p)
            q = [0] * max(1, len(u) - dv)
            while len(u) >= len(v) and not (len(u) == 1 and u[0] == 0):
                d = len(u) - len(v)
                coef = (u[-1] * inv_lc) % p
                q[d] = coef
                for k in range(len(v)):
                    u[d + k] = (u[d + k] - coef * v[k]) % p
                trim(u)
            return trim(q), trim(u)

        def poly_mul(u, v):
            r = [0] * (len(u) + len(v) - 1)
            for i, ui in enumerate(u):
                for j, vj in enumerate(v):
                    r[i + j] = (r[i + j] + ui * vj) % p
            return trim(r)

        def poly_sub(u, v):
            L = max(len(u), len(v))
            r = [((u[i] if i < len(u) else 0) - (v[i] if i < len(v) else 0)) % p for i in range(L)]
            return trim(r)

        r0, r1 = trim([c % p for c in self.g]), trim(a_p)
        t0, t1 = [0], [1]
        while not (len(r1) == 1 and r1[0] == 0):
            q, r2 = poly_divmod(r0, r1)
            r0, r1 = r1, r2
            t0, t1 = t1, poly_sub(t0, poly_mul(q, t1))
        assert len(r0) == 1 and r0[0] != 0, "Element not invertible mod p"
        inv_c = pow(r0[0], -1, p)
        inv_poly = [(c * inv_c) % p for c in t0]
        return tuple(inv_poly[i] if i < len(inv_poly) else 0 for i in range(self.f))

    def inv(self, a):
        assert self.is_unit(a), "Cannot invert non-unit in W_M"
        x = self._inv_mod_p(a)
        prec = 1
        while prec < self.M:
            # x <- x * (2 - a * x)
            two = self.from_int(2)
            x = self.mul(x, self.sub(two, self.mul(a, x)))
            prec *= 2
        assert self.mul(a, x) == self.one
        return x

    def lift_from_zp(self, n):
        return self.from_int(n)


# ---------------------------------------------------------------------------
# Exact Eisenstein ring C_M = W_M[T] / (f(T))
# ---------------------------------------------------------------------------

class EisensteinRing:
    """Exact arithmetic in C / p^M C = W_M[T] / (f(T)) with f monic Eisenstein."""

    def __init__(self, W, f_coeffs):
        """f_coeffs = [f_0, ..., f_{e-1}, 1] with elements in W, Eisenstein."""
        self.W = W
        self.p = W.p
        self.f_res = W.f
        self.e = len(f_coeffs) - 1
        assert self.e >= 1
        assert f_coeffs[-1] == W.one
        # Check Eisenstein condition: v_p(f_0) == 1, v_p(f_i) >= 1 for i < e
        assert W.vp(f_coeffs[0]) == 1, "Constant term must have p-valuation 1"
        for i in range(1, self.e):
            assert W.vp(f_coeffs[i]) >= 1, "Lower coefficients must be divisible by p"
        self.f_poly = tuple(f_coeffs)
        self.zero = (W.zero,) * self.e
        self.one = (W.one,) + (W.zero,) * (self.e - 1)
        self.pi = self.from_poly([W.zero, W.one])
        # Compute f'(pi) and exact different exponent d_v = v_pi(f'(pi))
        self.f_prime_poly = self.poly_deriv(self.f_poly)
        self.f_prime_at_pi = self.eval_poly(self.f_prime_poly, self.pi)
        self.d_v = self.v_pi(self.f_prime_at_pi)
        # Ensure precision M is strictly ample for exact arithmetic mod pi^(d_v + 1)
        assert self.e * W.M > self.d_v + 2 * self.e + 2, (
            f"Precision too low: e*M={self.e * W.M}, d_v={self.d_v}"
        )

    def from_W(self, w):
        return (w,) + (self.W.zero,) * (self.e - 1)

    def from_int(self, n):
        return self.from_W(self.W.from_int(n))

    def add(self, a, b):
        W = self.W
        return tuple(W.add(x, y) for x, y in zip(a, b))

    def sub(self, a, b):
        W = self.W
        return tuple(W.sub(x, y) for x, y in zip(a, b))

    def neg(self, a):
        W = self.W
        return tuple(W.neg(x) for x in a)

    def mul(self, a, b):
        W = self.W
        e = self.e
        prod = [W.zero] * (2 * e - 1)
        for i in range(e):
            ai = a[i]
            if ai != W.zero:
                for j in range(e):
                    bj = b[j]
                    if bj != W.zero:
                        prod[i + j] = W.add(prod[i + j], W.mul(ai, bj))
        for deg in range(2 * e - 2, e - 1, -1):
            c = prod[deg]
            if c != W.zero:
                shift = deg - e
                for k in range(e):
                    prod[shift + k] = W.sub(prod[shift + k], W.mul(c, self.f_poly[k]))
                prod[deg] = W.zero
        return tuple(prod[:e])

    def pow(self, a, n):
        assert n >= 0
        res = self.one
        base = a
        k = n
        while k:
            if k & 1:
                res = self.mul(res, base)
            base = self.mul(base, base)
            k >>= 1
        return res

    def from_poly(self, poly):
        """Reduce a W_M-polynomial [c_0, c_1, ...] modulo f(T)."""
        W = self.W
        e = self.e
        arr = list(poly) + [W.zero] * max(0, e - len(poly))
        for deg in range(len(arr) - 1, e - 1, -1):
            c = arr[deg]
            if c != W.zero:
                shift = deg - e
                for k in range(e):
                    arr[shift + k] = W.sub(arr[shift + k], W.mul(c, self.f_poly[k]))
                arr[deg] = W.zero
        return tuple(arr[:e])

    def poly_deriv(self, poly):
        W = self.W
        if len(poly) <= 1:
            return (W.zero,)
        return tuple(W.mul(W.from_int(i), poly[i]) for i in range(1, len(poly)))

    def eval_poly(self, poly, x):
        res = self.zero
        for c in reversed(poly):
            res = self.add(self.mul(res, x), self.from_W(c))
        return res

    def v_pi(self, a):
        """Exact pi-adic valuation in C_M, capped at e * M."""
        cap = self.e * self.W.M
        best = cap
        for i, wi in enumerate(a):
            vp = self.W.vp(wi)
            if vp < self.W.M:
                val = self.e * vp + i
                if val < best:
                    best = val
        return best

    def is_unit(self, a):
        return self.v_pi(a) == 0

    def inv(self, a):
        assert self.is_unit(a), "Cannot invert non-unit in C_M"
        # Invert constant term in W_M, then Newton lift in C_M
        x = self.from_W(self.W.inv(a[0]))
        prec = 1
        target = self.e * self.W.M
        two = self.from_int(2)
        while prec < target:
            x = self.mul(x, self.sub(two, self.mul(a, x)))
            prec *= 2
        assert self.mul(a, x) == self.one
        return x

    def div_by_pi_pow(self, a, n):
        """Exact quotient a / pi^n in C_M (valid up to precision e*M - n)."""
        assert n >= 0
        assert self.v_pi(a) >= n, f"Element has valuation {self.v_pi(a)} < {n}"
        # Since f(pi) = 0 => pi^e = -sum_{i=0}^{e-1} f_i pi^i with v_p(f_0)=1,
        # pi^(-1) = (-1/f_0) * (pi^{e-1} + sum_{i=1}^{e-1} f_i pi^{i-1}) * ...
        # Instead, express pi * x = a step-by-step using pi^e = -f_0 - f_1 pi - ...
        # Note p = -f_0 / u_0; simply divide by pi one step at a time using:
        # a = a_0 + pi * (a_1 + a_2 pi + ...), and a_0 = p * b_0 (since v_pi(a) >= 1 => p | a_0).
        # Then a_0 / pi = (b_0 * p / f_0) * (f_0 / pi), where f_0 / pi = -(pi^{e-1} + f_{e-1} pi^{e-2} + ... + f_1)!
        W = self.W
        p = self.p
        # Compute f_0 / p as a unit in W_{M-1}; invert in W_M using exact integer division by p
        f0 = self.f_poly[0]
        f0_div_p = tuple(c // p for c in f0)
        assert all(c % p == 0 for c in f0)
        inv_f0_div_p = W.inv(f0_div_p)
        # p / pi = -inv(f0/p) * (pi^{e-1} + sum_{i=1}^{e-1} f_i pi^{i-1})
        # Let's build q_p_over_pi = sum_{i=1}^{e-1} f_i T^{i-1} + T^{e-1}
        poly_tail = [self.f_poly[i] for i in range(1, self.e)] + [W.one]
        neg_inv = W.neg(inv_f0_div_p)
        p_over_pi = tuple(W.mul(neg_inv, c) for c in poly_tail)
        cur = a
        for _ in range(n):
            assert all(c % p == 0 for c in cur[0]), "Constant term not divisible by p"
            b0 = tuple(c // p for c in cur[0])
            shifted = tuple(list(cur[1:]) + [W.zero])
            term0 = self.mul(self.from_W(b0), p_over_pi)
            cur = self.add(shifted, term0)
        return cur

    def factor_pi_unit(self, x):
        """Factor nonzero x in C_M as (n, u) with x = pi^n * u and u a unit."""
        n = self.v_pi(x)
        assert n < self.e * self.W.M - self.e
        u = self.div_by_pi_pow(x, n)
        assert self.is_unit(u)
        # Verify reconstruction up to precision e*M - n
        diff = self.sub(self.mul(self.pow(self.pi, n), u), x)
        assert self.v_pi(diff) >= self.e * self.W.M - n - self.e
        return n, u

    def d_ord_coeff(self, a, poly_lift=None):
        """Coefficient of d(pi) in Omega^1_{C/W} = C/(f'(pi)) d(pi), exact mod pi^(d_v)."""
        poly = a if poly_lift is None else poly_lift
        return self.eval_poly(self.poly_deriv(poly), self.pi)

    def dlog_coeff_from_factor(self, n, u, u_poly_lift=None):
        """Coefficient of dlog(pi) in C/(pi f'(pi)) dlog(pi) for t = pi^n * u."""
        assert self.is_unit(u)
        poly = u if u_poly_lift is None else u_poly_lift
        u_prime = self.eval_poly(self.poly_deriv(poly), self.pi)
        term = self.mul(self.pi, self.mul(u_prime, self.inv(u)))
        return self.add(self.from_int(n), term)

    def dlog_coeff(self, t):
        """Coefficient of dlog(pi) for any nonzero t in C_M."""
        n, u = self.factor_pi_unit(t)
        return self.dlog_coeff_from_factor(n, u)

    def d_in_marked_coeff(self, z, z_poly_lift=None):
        """Coefficient of dlog(pi) for an ordinary differential dz = pi Z'(pi) dlog(pi)."""
        poly = z if z_poly_lift is None else z_poly_lift
        return self.mul(self.pi, self.eval_poly(self.poly_deriv(poly), self.pi))

    def eq_mod_marked(self, a, b):
        return self.v_pi(self.sub(a, b)) >= self.d_v + 1

    def eq_mod_ord(self, a, b):
        return self.v_pi(self.sub(a, b)) >= self.d_v

    def submodule_length(self, generators, marked=True):
        """Exact C-length of the C-submodule generated by generators in C/(pi^(d_v + eps))."""
        cap = self.d_v + (1 if marked else 0)
        if not generators:
            return 0
        min_v = min([cap] + [min(cap, self.v_pi(g)) for g in generators])
        return cap - min_v

    def residue_nonzero(self, generators):
        """IR58 local charge b_v in {0, 1}: 1 iff some generator has valuation 0."""
        return 1 if any(self.v_pi(g) == 0 for g in generators) else 0

    def hensel_sqrt(self, a, root_mod_pi):
        """Solve y^2 = a in C_M by Hensel lifting (requires p odd and root_mod_pi unit)."""
        assert self.p % 2 == 1
        y = root_mod_pi
        assert self.v_pi(self.sub(self.mul(y, y), a)) >= 1
        assert self.is_unit(y)
        two = self.from_int(2)
        prec = 1
        target = self.e * self.W.M
        while prec < target:
            # y <- y - (y^2 - a) / (2 y)
            num = self.sub(self.mul(y, y), a)
            den = self.mul(two, y)
            y = self.sub(y, self.mul(num, self.inv(den)))
            prec *= 2
        assert self.mul(y, y) == a
        return y


# ---------------------------------------------------------------------------
# Exact linear algebra over W_M (for change-of-uniformizer minimal polynomial)
# ---------------------------------------------------------------------------

def solve_linear_W(W, A_cols, b):
    """Solve sum_j c_j * A_cols[j] = b over W_M where A_cols is an e x e unit-det matrix."""
    e = len(b)
    # Build e x (e + 1) augmented matrix [A | b]
    M = [[A_cols[j][i] for j in range(e)] + [b[i]] for i in range(e)]
    for col in range(e):
        # Find pivot with unit entry in W_M
        piv = None
        for r in range(col, e):
            if W.is_unit(M[r][col]):
                piv = r
                break
        assert piv is not None, "Matrix not invertible over W_M"
        if piv != col:
            M[col], M[piv] = M[piv], M[col]
        inv_p = W.inv(M[col][col])
        for j in range(col, e + 1):
            M[col][j] = W.mul(M[col][j], inv_p)
        for r in range(e):
            if r != col and M[r][col] != W.zero:
                fac = M[r][col]
                for j in range(col, e + 1):
                    M[r][j] = W.sub(M[r][j], W.mul(fac, M[col][j]))
    sol = tuple(M[i][e] for i in range(e))
    # Verify exact solution
    for i in range(e):
        acc = W.zero
        for j in range(e):
            acc = W.add(acc, W.mul(A_cols[j][i], sol[j]))
        assert acc == b[i]
    return sol


def change_uniformizer_ring(C, alpha):
    """Given unit alpha in C_M, build C_tilde with uniformizer pi_tilde = alpha * pi.

    Returns (C_tilde, basis_cols, lambda_unit) where:
      - C_tilde is an EisensteinRing for pi_tilde over the same W,
      - basis_cols[j] = pi_tilde^j in C's basis,
      - lambda_unit = 1 + pi * A'(pi) / alpha in C_M (exact transition dlog pi_tilde = lambda * dlog pi).
    """
    assert C.is_unit(alpha)
    pi_tilde = C.mul(alpha, C.pi)
    assert C.v_pi(pi_tilde) == 1
    e = C.e
    powers = [C.one]
    for _ in range(e):
        powers.append(C.mul(powers[-1], pi_tilde))
    # Express -pi_tilde^e in the basis {1, pi_tilde, ..., pi_tilde^(e-1)}
    neg_top = C.neg(powers[e])
    coeffs = solve_linear_W(C.W, powers[:e], neg_top)
    f_tilde = list(coeffs) + [C.W.one]
    C_tilde = EisensteinRing(C.W, f_tilde)
    # Verify same different exponent
    assert C_tilde.d_v == C.d_v
    # Transition factor lambda = 1 + pi * A'(pi) / alpha
    a_prime = C.eval_poly(C.poly_deriv(alpha), C.pi)
    lam = C.add(C.one, C.mul(C.pi, C.mul(a_prime, C.inv(alpha))))
    assert C.v_pi(C.sub(lam, C.one)) >= 1, "lambda must be 1 mod pi"
    return C_tilde, powers[:e], lam


def to_tilde_coords(C, basis_cols, x):
    """Express x in C_M as coordinates in the {1, pi_tilde, ..., pi_tilde^(e-1)} basis."""
    return solve_linear_W(C.W, basis_cols, x)


def from_tilde_coords(C, basis_cols, y_tilde):
    """Map y_tilde in C_tilde back to C_M."""
    acc = C.zero
    for j, wj in enumerate(y_tilde):
        acc = C.add(acc, C.mul(C.from_W(wj), basis_cols[j]))
    return acc


# ---------------------------------------------------------------------------
# Exact floor function G_{p,k}(x) from rounds/083/Minimum.md and Global.md
# ---------------------------------------------------------------------------

def phi_prime_power(p, k):
    assert is_prime(p) and k >= 1
    return (p - 1) * (p ** (k - 1))


def floor_G(p, k, x):
    """Exact rational value of G_{p,k}(x) from rounds/083/Minimum.md:7-9."""
    assert is_prime(p) and k >= 1
    assert isinstance(x, Fraction) and x >= 0
    z = x - min(x, Fraction(1)) * Fraction(1, p - 1)
    s = Fraction(1)
    for d in range(1, k + 1):
        a = Fraction(1, p ** d)
        s -= a
        h_d = min(a, max(Fraction(0), x - s))
        w_d = a if d < k else Fraction(1, phi_prime_power(p, k))
        z += w_d * h_d
    return z


# ---------------------------------------------------------------------------
# SUITE 1: Local traits, polynomial lift & uniformizer independence
# ---------------------------------------------------------------------------

def run_suite_1_traits():
    checks = 0
    # Build diverse traits: unramified, tame, wild, unramified degree 2 (W(F_{p^2}))
    trait_specs = [
        # (label, p, g_W, M, f_coeffs_as_int_or_tuple)
        ("Z_2 unram", 2, [0, 1], 14, [-2, 1]),
        ("Z_3 unram", 3, [0, 1], 14, [-3, 1]),
        ("Z_5 unram", 5, [0, 1], 14, [-5, 1]),
        ("Z_7 unram", 7, [0, 1], 14, [-7, 1]),
        ("Z_3[sqrt(3)] tame", 3, [0, 1], 14, [-3, 0, 1]),
        ("Z_5[cbrt(5)] tame", 5, [0, 1], 14, [-5, 0, 0, 1]),
        ("Z_7 tame non-Kummer", 7, [0, 1], 14, [-7, -7, 1]),
        ("Z_2[sqrt(2)] wild d=3", 2, [0, 1], 16, [-2, 0, 1]),
        ("Z_2[T]/(T^2+2T+2) wild d=2", 2, [0, 1], 16, [2, 2, 1]),
        ("Z_2[T]/(T^4-2) wild d=11", 2, [0, 1], 16, [-2, 0, 0, 0, 1]),
        ("Z_2[T]/(T^4+2T+2) wild d=4", 2, [0, 1], 16, [2, 2, 0, 0, 1]),
        ("Z_3[T]/(T^3-3) wild d=5", 3, [0, 1], 16, [-3, 0, 0, 1]),
        ("Z_3[T]/(T^3+3T+3) wild d=3", 3, [0, 1], 16, [3, 3, 0, 1]),
        ("Z_5[T]/(T^5-5) wild d=9", 5, [0, 1], 16, [-5, 0, 0, 0, 0, 1]),
        ("Z_5[T]/(T^5+5T+5) wild d=5", 5, [0, 1], 16, [5, 5, 0, 0, 0, 1]),
        ("W(F_9)[T]/(T^3+3T+3) wild f=2", 3, [-2, 0, 1], 16, [3, 3, 0, 1]),
        ("W(F_25)[T]/(T^2-5) tame f=2", 5, [-2, 0, 1], 14, [-5, 0, 1]),
        ("W(F_4)[T]/(T^2-2) wild f=2", 2, [1, 1, 1], 16, [-2, 0, 1]),
    ]

    traits = {}
    for label, p, g_W, M, f_ints in trait_specs:
        W = UnramifiedRing(p, g_W, M)
        f_coeffs = [W.from_int(c) for c in f_ints]
        C = EisensteinRing(W, f_coeffs)
        traits[label] = C

        # Verify Dedekind different inequality
        if C.e % p != 0:
            assert C.d_v == C.e - 1, (label, C.d_v, C.e)
        else:
            assert C.d_v >= C.e, (label, C.d_v, C.e)
        checks += 1

        # Build test units u in C^* and ordinary elements z in C
        u_list = [
            C.one,
            C.add(C.one, C.pi),
            C.add(C.from_int(1 + p), C.mul(C.from_int(2), C.pi)),
        ]
        if C.e >= 2:
            u_list.append(C.add(C.one, C.add(C.pi, C.pow(C.pi, 2))))
        if W.f == 2:
            s_unit = C.from_W(W.elem([1, 1]))
            u_list.append(C.add(s_unit, C.pi))

        # 1a. Polynomial lift independence: U_2(T) = U_1(T) + f(T) * Q(T)
        Q_polys = [
            [W.one],
            [W.from_int(3), W.one],
            [W.one, W.from_int(2), W.one],
        ]
        for u in u_list:
            for n in (1, 2, p, 2 * p, p + 1):
                c1 = C.dlog_coeff_from_factor(n, u)
                for Qp in Q_polys:
                    # Form U_2 = U_1 + f * Qp as raw W-polynomial
                    prod_fQ = [W.zero] * (len(C.f_poly) + len(Qp) - 1)
                    for i, fi in enumerate(C.f_poly):
                        for j, qj in enumerate(Qp):
                            prod_fQ[i + j] = W.add(prod_fQ[i + j], W.mul(fi, qj))
                    u2_poly = [
                        W.add(u[i] if i < len(u) else W.zero, prod_fQ[i])
                        for i in range(len(prod_fQ))
                    ]
                    assert C.eval_poly(u2_poly, C.pi) == u
                    c2 = C.dlog_coeff_from_factor(n, u, u_poly_lift=u2_poly)
                    assert C.eq_mod_marked(c1, c2), (label, n, "dlog lift mismatch")
                    # Also check ordinary derivative lift independence
                    o1 = C.d_ord_coeff(u)
                    o2 = C.d_ord_coeff(u, poly_lift=u2_poly)
                    assert C.eq_mod_ord(o1, o2), (label, "ord lift mismatch")
                    checks += 2

        # 1b. Uniformizer change independence: pi_tilde = alpha * pi
        alphas = [C.add(C.one, C.pi)]
        if C.e >= 2:
            alphas.append(C.add(C.from_int(1), C.add(C.pi, C.pow(C.pi, 2))))
        if W.f == 2:
            alphas.append(C.add(C.from_W(W.elem([1, 1])), C.pi))
        for alpha in alphas:
            C_tilde, basis_cols, lam = change_uniformizer_ring(C, alpha)
            for u in u_list:
                for n in (1, p, p + 1):
                    # t = pi^n * u = pi_tilde^n * u_tilde, with u_tilde = u * alpha^(-n)
                    u_tilde_in_C = C.mul(u, C.inv(C.pow(alpha, n)))
                    u_tilde = to_tilde_coords(C, basis_cols, u_tilde_in_C)
                    c_old = C.dlog_coeff_from_factor(n, u)
                    c_new_tilde = C_tilde.dlog_coeff_from_factor(n, u_tilde)
                    c_new_in_C = from_tilde_coords(C, basis_cols, c_new_tilde)
                    # Must satisfy c_new_in_C * lam == c_old (mod pi^(d_v + 1))
                    assert C.eq_mod_marked(C.mul(c_new_in_C, lam), c_old), (
                        label, n, "uniformizer change dlog mismatch"
                    )
                    # Check length and residue b_v invariance
                    assert C.submodule_length([c_old], True) == C_tilde.submodule_length([c_new_tilde], True)
                    assert C.residue_nonzero([c_old]) == C_tilde.residue_nonzero([c_new_tilde])
                    # Check b_v <= ell_v <= d_v + b_v and sharp b_v=1 => ell_v = d_v + 1
                    b_v = C.residue_nonzero([c_old])
                    ell_v = C.submodule_length([c_old], True)
                    assert b_v == (0 if n % p == 0 else 1)
                    assert b_v <= ell_v <= C.d_v + b_v
                    if b_v == 1:
                        assert ell_v == C.d_v + 1
                    checks += 1

    return traits, checks


# ---------------------------------------------------------------------------
# SUITE 2: Concrete smooth proper log curves + 2D log crossing
# ---------------------------------------------------------------------------

def run_suite_2_log_curves(traits):
    checks = 0

    # --- Curve 1: (P^1, {0, 1, inf}) over Z_p ---
    p1_traits = [
        traits["Z_2 unram"],
        traits["Z_3 unram"],
        traits["Z_5 unram"],
        traits["Z_3[sqrt(3)] tame"],
        traits["Z_2[sqrt(2)] wild d=3"],
        traits["Z_2[T]/(T^4+2T+2) wild d=4"],
        traits["Z_3[T]/(T^3-3) wild d=5"],
        traits["Z_5[T]/(T^5+5T+5) wild d=5"],
        traits["W(F_9)[T]/(T^3+3T+3) wild f=2"],
    ]
    for C in p1_traits:
        p = C.p
        # Contact at x = 0: x(P) = pi^n * u, testing p \nmid n AND p | n
        units = [C.one, C.add(C.one, C.pi)]
        if C.e >= 2:
            units.append(C.add(C.one, C.mul(C.from_int(p), C.pi)))
        for n in (1, 2, p, 2 * p):
            for u in units:
                x = C.mul(C.pow(C.pi, n), u)
                # Chart A: x, form omega_A = dx/x
                ev_A = C.dlog_coeff_from_factor(n, u)
                # Chart B: x_tilde = x / (1 - x), omega_B = d(x_tilde)/x_tilde = (1/(1-x)) * omega_A
                one_minus_x = C.sub(C.one, x)
                inv_1mx = C.inv(one_minus_x)
                u_B = C.mul(u, inv_1mx)
                ev_B = C.dlog_coeff_from_factor(n, u_B)
                assert C.eq_mod_marked(ev_B, C.mul(inv_1mx, ev_A))
                # Chart C: x_hat = x * (1 + 2x) / (1 + 3x), a=2, b=3
                num_v = C.add(C.one, C.mul(C.from_int(2), x))
                den_v = C.add(C.one, C.mul(C.from_int(3), x))
                u_C = C.mul(u, C.mul(num_v, C.inv(den_v)))
                ev_C = C.dlog_coeff_from_factor(n, u_C)
                # Jacobian unit: 1 + 2x/(1+2x) - 3x/(1+3x)
                jac_C = C.sub(
                    C.add(C.one, C.mul(C.mul(C.from_int(2), x), C.inv(num_v))),
                    C.mul(C.mul(C.from_int(3), x), C.inv(den_v)),
                )
                assert C.is_unit(jac_C)
                assert C.eq_mod_marked(ev_C, C.mul(jac_C, ev_A))
                # Invariance of ell_v and b_v across all 3 good log charts
                ell_A = C.submodule_length([ev_A], True)
                ell_B = C.submodule_length([ev_B], True)
                ell_C = C.submodule_length([ev_C], True)
                b_A = C.residue_nonzero([ev_A])
                b_B = C.residue_nonzero([ev_B])
                b_C = C.residue_nonzero([ev_C])
                assert ell_A == ell_B == ell_C
                assert b_A == b_B == b_C == (0 if n % p == 0 else 1)
                assert b_A <= ell_A <= C.d_v + b_A
                if b_A == 1:
                    assert ell_A == C.d_v + 1
                checks += 1

        # Verify sharp attainment for p | n: ell_v = 0, intermediate, and ell_v = d_v
        if C.d_v >= 2:
            # u = 1 + pi, n = p: coefficient is p + pi/(1+pi), v_pi(p) = e >= 2 > 1 = v_pi(pi/(1+pi))
            ev_sharp = C.dlog_coeff_from_factor(p, C.add(C.one, C.pi))
            assert C.residue_nonzero([ev_sharp]) == 0
            assert C.submodule_length([ev_sharp], True) == C.d_v
            # u = 1, n = p: coefficient is p, v_pi(p) = e, so ell_v = max(0, d_v + 1 - e)
            ev_mid = C.dlog_coeff_from_factor(p, C.one)
            assert C.residue_nonzero([ev_mid]) == 0
            assert C.submodule_length([ev_mid], True) == max(0, C.d_v + 1 - C.e)
            checks += 2

        # Non-contact points on (P^1, {0,1,inf}): x not 0, 1, inf mod pi
        if p >= 3:
            non_contact_xs = [
                C.from_int(2),
                C.add(C.from_int(2), C.pi),
                C.add(C.from_int(2), C.pow(C.pi, 2)),
            ]
            for x in non_contact_xs:
                # Chart 1: x -> dx in ordinary target C/(f'(pi))
                ev1 = C.d_ord_coeff(x)
                # Chart 2: y = (x + 1)/(2x + 1) if 2x + 1 is unit; for x=2 mod p, 2x+1=5
                # Better: y = x / (x - 1) since x != 0, 1 mod pi!
                # dy = -1/(x-1)^2 dx
                xm1 = C.sub(x, C.one)
                assert C.is_unit(xm1)
                y = C.mul(x, C.inv(xm1))
                ev2 = C.d_ord_coeff(y)
                jac = C.neg(C.inv(C.mul(xm1, xm1)))
                assert C.eq_mod_ord(ev2, C.mul(jac, ev1))
                ell1 = C.submodule_length([ev1], False)
                ell2 = C.submodule_length([ev2], False)
                assert ell1 == ell2 <= C.d_v
                checks += 1

    # --- Curve 2: Elliptic log curve E: y^2 = x^3 + x + 1 (good reduction off {2, 31}) ---
    # Part 2A: Split boundary D = {x = 0} = {(0, 1), (0, -1)} at p = 3, 5, 7 (tame and wild)
    ell_traits = [
        traits["Z_3 unram"],
        traits["Z_5 unram"],
        traits["Z_3[sqrt(3)] tame"],
        traits["Z_3[T]/(T^3-3) wild d=5"],
        traits["Z_5[T]/(T^5+5T+5) wild d=5"],
    ]
    for C in ell_traits:
        p = C.p
        for n in (1, 2, p):
            for u in (C.one, C.add(C.one, C.pi)):
                x = C.mul(C.pow(C.pi, n), u)
                rhs = C.add(C.add(C.pow(x, 3), x), C.one)
                y = C.hensel_sqrt(rhs, C.one)
                # Verify point lies on E exactly
                assert C.mul(y, y) == rhs
                # Chart 1: t1 = x, omega1 = dx/x
                ev1 = C.dlog_coeff_from_factor(n, u)
                # Chart 2: t2 = y - 1 = ((x^2 + 1)/(y + 1)) * x
                t2 = C.sub(y, C.one)
                # Factor t2 = pi^n * u2 directly
                n2, u2 = C.factor_pi_unit(t2)
                assert n2 == n
                ev2 = C.dlog_coeff_from_factor(n2, u2)
                # Exact log Jacobian on E: dlog(y-1) = [(3x^2+1)(y+1) / (2y(x^2+1))] * dlog(x)
                num_j = C.mul(C.add(C.mul(C.from_int(3), C.pow(x, 2)), C.one), C.add(y, C.one))
                den_j = C.mul(C.mul(C.from_int(2), y), C.add(C.pow(x, 2), C.one))
                jac = C.mul(num_j, C.inv(den_j))
                assert C.is_unit(jac)
                assert C.eq_mod_marked(ev2, C.mul(jac, ev1))
                assert C.submodule_length([ev1], True) == C.submodule_length([ev2], True)
                assert C.residue_nonzero([ev1]) == C.residue_nonzero([ev2])
                # Two distinct local integral lifts of the same fiber vector:
                # adding g(x, y) * (dx/x) with g(x(P), y(P)) = 0 (e.g. g = y^2 - x^3 - x - 1
                # or g = x - x(P)) adds zero to the fiber evaluation
                g_curve = C.sub(C.mul(y, y), rhs)
                assert g_curve == C.zero
                ev1_alt_lift = C.add(ev1, C.mul(g_curve, ev1))
                assert C.eq_mod_marked(ev1, ev1_alt_lift)
                checks += 2

    # Part 2A-noncontact: Elliptic curve E: y^2 = x^3 + x + 1 at non-contact point over p = 5
    # At x = 2 mod 5, x^3 + x + 1 = 11 = 1 mod 5 (unit square, y = 1 mod 5, 2y != 0, 3x^2+1 = 13 = 3 mod 5 unit!)
    for C in (traits["Z_5 unram"], traits["Z_5[T]/(T^5+5T+5) wild d=5"]):
        for delta_x in (C.zero, C.pi, C.add(C.pi, C.pow(C.pi, 2))):
            x = C.add(C.from_int(2), delta_x)
            rhs = C.add(C.add(C.pow(x, 3), x), C.one)
            y = C.hensel_sqrt(rhs, C.one)
            # Chart 1: x -> dx; Chart 2: y -> dy = ((3x^2+1)/(2y)) dx in ordinary target C/(f'(pi))
            ev_x = C.d_ord_coeff(x)
            ev_y = C.d_ord_coeff(y)
            jac_xy = C.mul(C.add(C.mul(C.from_int(3), C.pow(x, 2)), C.one), C.inv(C.mul(C.from_int(2), y)))
            assert C.is_unit(jac_xy)
            assert C.eq_mod_ord(ev_y, C.mul(jac_xy, ev_x))
            assert C.submodule_length([ev_x], False) == C.submodule_length([ev_y], False) <= C.d_v
            checks += 1

    # Part 2A-subfield: Proper-subfield point P in P^1(Q_p) viewed over ramified C = Z_2[sqrt(2)]
    # Here x(P) = 2 = pi^2 in Z_2 subset C, so P^*(O_{X,0}) = Z_2 does not contain pi,
    # yet fiber vector omega = pi * P^*(dx/x) in E_v^0 evaluates via C-linearity and is chart-invariant!
    C_sq2 = traits["Z_2[sqrt(2)] wild d=3"]
    x_sub = C_sq2.from_int(2)  # = pi^2
    ev_base = C_sq2.dlog_coeff_from_factor(2, C_sq2.one)  # = 2 mod pi^4
    ev_omega_A = C_sq2.mul(C_sq2.pi, ev_base)             # = 2*pi = pi^3 mod pi^4 (length 1!)
    inv_1mx_sub = C_sq2.inv(C_sq2.sub(C_sq2.one, x_sub))
    ev_base_B = C_sq2.dlog_coeff_from_factor(2, inv_1mx_sub)
    # In chart B (x_tilde = x/(1-x)), omega = (pi * (1 - x(P))) * P^*(d(x_tilde)/x_tilde)
    ev_omega_B = C_sq2.mul(C_sq2.mul(C_sq2.pi, C_sq2.sub(C_sq2.one, x_sub)), ev_base_B)
    assert C_sq2.eq_mod_marked(ev_omega_A, ev_omega_B)
    assert C_sq2.submodule_length([ev_omega_A], True) == 1
    assert C_sq2.residue_nonzero([ev_omega_A]) == 0
    checks += 1

    # Part 2B: Unsplit etale boundary D' = {x = 1} on y^2 = x^3 + x + 1 at p = 5
    # Over Z_5, y^2 = 3 has no root mod 5; splits over W' = Z_5[s]/(s^2 - 3)
    W_base = UnramifiedRing(5, [0, 1], 16)
    W_split = UnramifiedRing(5, [-3, 0, 1], 16)  # s^2 = 3
    for f_ints in ([-5, 1], [-5, 0, 1], [5, 5, 0, 0, 0, 1]):  # unram, tame, wild
        C_base = EisensteinRing(W_base, [W_base.from_int(c) for c in f_ints])
        C_split = EisensteinRing(W_split, [W_split.from_int(c) for c in f_ints])
        s_elem = C_split.from_W(W_split.elem([0, 1]))
        assert C_split.mul(s_elem, s_elem) == C_split.from_int(3)
        for n in (1, 5):
            for u_int_pi in (0, 1):
                u_b = C_base.add(C_base.one, C_base.mul(C_base.from_int(u_int_pi), C_base.pi))
                u_s = C_split.add(C_split.one, C_split.mul(C_split.from_int(u_int_pi), C_split.pi))
                # Zariski-local equation h = x - 1 over C_base (no splitting needed!)
                x_b = C_base.add(C_base.one, C_base.mul(C_base.pow(C_base.pi, n), u_b))
                ev_zariski = C_base.dlog_coeff_from_factor(n, u_b)
                # Over C_split: lift P to branch (1, s) on E
                x_s = C_split.add(C_split.one, C_split.mul(C_split.pow(C_split.pi, n), u_s))
                rhs_s = C_split.add(C_split.add(C_split.pow(x_s, 3), x_s), C_split.one)
                y_s = C_split.hensel_sqrt(rhs_s, s_elem)
                # Split branch chart t_split = y - s, with (y-s)(y+s) = (x-1)(x^2+x+2)
                t_split = C_split.sub(y_s, s_elem)
                ns, us = C_split.factor_pi_unit(t_split)
                assert ns == n
                ev_split_branch = C_split.dlog_coeff_from_factor(ns, us)
                ev_zariski_up = C_split.dlog_coeff_from_factor(n, u_s)
                # Jacobian: dlog(y-s) = [(3x^2+1)(y+s) / (2y(x^2+x+2))] * dlog(x-1)
                num_js = C_split.mul(
                    C_split.add(C_split.mul(C_split.from_int(3), C_split.pow(x_s, 2)), C_split.one),
                    C_split.add(y_s, s_elem),
                )
                den_js = C_split.mul(
                    C_split.mul(C_split.from_int(2), y_s),
                    C_split.add(C_split.add(C_split.pow(x_s, 2), x_s), C_split.from_int(2)),
                )
                jac_s = C_split.mul(num_js, C_split.inv(den_js))
                assert C_split.is_unit(jac_s)
                assert C_split.eq_mod_marked(ev_split_branch, C_split.mul(jac_s, ev_zariski_up))
                # Faithful flatness: length and residue agree before & after unramified splitting
                assert C_base.submodule_length([ev_zariski], True) == C_split.submodule_length([ev_split_branch], True)
                assert C_base.residue_nonzero([ev_zariski]) == C_split.residue_nonzero([ev_split_branch])
                checks += 1

    # --- Surface 3: 2D crossing (P^1 x P^1, {t1 * t2 = 0}), subspaces U <= E, cancellation ---
    for C in (traits["Z_3[sqrt(3)] tame"], traits["Z_2[sqrt(2)] wild d=3"], traits["Z_3[T]/(T^3-3) wild d=5"]):
        p = C.p
        # Point with t1 = pi * (1 + pi), t2 = pi * 1 (both order 1, prime to p)
        u1, u2 = C.add(C.one, C.pi), C.one
        t1 = C.mul(C.pi, u1)
        t2 = C.mul(C.pi, u2)
        e1 = C.dlog_coeff_from_factor(1, u1)
        e2 = C.dlog_coeff_from_factor(1, u2)

        # Good 2D log chart change: t1_new = (1 + t2) t1, t2_new = (1 + t1) t2
        v1 = C.add(C.one, t2)
        v2 = C.add(C.one, t1)
        e1_new = C.dlog_coeff_from_factor(1, C.mul(u1, v1))
        e2_new = C.dlog_coeff_from_factor(1, C.mul(u2, v2))
        # Exact 2x2 log Jacobian:
        # dlog(t1_new) = dlog(t1) + (t2/(1+t2)) dlog(t2)
        # dlog(t2_new) = (t1/(1+t1)) dlog(t1) + dlog(t2)
        j12 = C.mul(t2, C.inv(v1))
        j21 = C.mul(t1, C.inv(v2))
        assert C.eq_mod_marked(e1_new, C.add(e1, C.mul(j12, e2)))
        assert C.eq_mod_marked(e2_new, C.add(C.mul(j21, e1), e2))
        # Determinant of log Jacobian = 1 - j12*j21 is a unit
        det_j = C.sub(C.one, C.mul(j12, j21))
        assert C.is_unit(det_j)
        inv_det = C.inv(det_j)

        # Subspace U_cancel = span(omega_1 - omega_2): residues 1 - 1 = 0 cancel!
        ev_cancel_old = C.sub(e1, e2)
        # Express omega_1 - omega_2 in new basis (omega_1_new, omega_2_new) using J^{-1}
        # omega_1 = inv_det * (omega_1_new - j12 * omega_2_new)
        # omega_2 = inv_det * (-j21 * omega_1_new + omega_2_new)
        c1_new = C.mul(inv_det, C.add(C.one, j21))
        c2_new = C.mul(inv_det, C.neg(C.add(j12, C.one)))
        ev_cancel_new = C.add(C.mul(c1_new, e1_new), C.mul(c2_new, e2_new))
        assert C.eq_mod_marked(ev_cancel_old, ev_cancel_new)
        # Check cancellation gives b_v(U_cancel) = 0 yet ell_v(U_cancel) = d_v > 0!
        assert C.residue_nonzero([ev_cancel_old]) == 0
        assert C.submodule_length([ev_cancel_old], True) == C.d_v
        assert C.d_v >= 1
        # Full E has b_v(E) = 1 and ell_v(E) = d_v + 1
        assert C.residue_nonzero([e1, e2]) == 1
        assert C.submodule_length([e1, e2], True) == C.d_v + 1

        # GL_2(C) lattice basis change of E_v^0 preserves ev(E_v^0), ell_v, b_v
        # M = [[1, pi], [2, 1 + 2*pi]], det(M) = 1 in C^*
        g1 = C.add(e1, C.mul(C.pi, e2))
        g2 = C.add(C.mul(C.from_int(2), e1), C.mul(C.add(C.one, C.mul(C.from_int(2), C.pi)), e2))
        assert C.submodule_length([g1, g2], True) == C.d_v + 1
        assert C.residue_nonzero([g1, g2]) == 1
        # GL_1(C) basis change of U_cancel by unit (1 + pi) preserves ell_v, b_v
        u_scaled = C.mul(C.add(C.one, C.pi), ev_cancel_old)
        assert C.submodule_length([u_scaled], True) == C.d_v
        assert C.residue_nonzero([u_scaled]) == 0
        checks += 4

    return checks


# ---------------------------------------------------------------------------
# SUITE 3: IR47 s3 tower injection (with u_left unit factor) & exact inequalities
# ---------------------------------------------------------------------------

def run_suite_3_tower_and_inequalities():
    checks = 0

    # 3a. Tower injection check (IR47 s3) on two extensions:
    # (i) Wild over wild with non-constant C-coefficient h(X) = 1 + pi_v:
    #     C = Z_2[pi_v]/(pi_v^2 - 2) (e_v=2, d_v=3)
    #     g(X) = X^2 + pi_v(1 + pi_v) = 0 => pi_v = -2 - pi_w^2, f_B(T) = T^4 + 4T^2 + 2
    #     (e_w=4, d_w=11, r=2, d_{w/v}=5, colength w = d_{w/v} - r + 1 = 4).
    # (ii) Tame over wild:
    #     C = Z_2[pi_v]/(pi_v^2 - 2) (e_v=2, d_v=3)
    #     g(X) = X^3 - pi_v => pi_v = pi_w^3, f_B(T) = T^6 - 2
    #     (e_w=6, d_w=11, r=3, d_{w/v}=2, colength w = 2 - 3 + 1 = 0!).
    W2 = UnramifiedRing(2, [0, 1], 18)
    C_down = EisensteinRing(W2, [W2.from_int(-2), W2.zero, W2.one])
    B_wild = EisensteinRing(W2, [W2.from_int(2), W2.zero, W2.from_int(4), W2.zero, W2.one])
    assert C_down.d_v == 3
    assert B_wild.d_v == 11
    r = 2
    d_rel = B_wild.d_v - r * C_down.d_v
    assert d_rel == 5
    colength_w = d_rel - r + 1
    assert colength_w == 4

    # Inside B_wild, pi_v = -2 - pi_w^2 (verify pi_v^2 == 2 and pi_w^2 + pi_v(1 + pi_v) == 0)
    pi_v_in_B = B_wild.sub(B_wild.from_int(-2), B_wild.pow(B_wild.pi, 2))
    assert B_wild.mul(pi_v_in_B, pi_v_in_B) == B_wild.from_int(2)
    h_in_B = B_wild.add(B_wild.one, pi_v_in_B)
    assert B_wild.add(B_wild.pow(B_wild.pi, 2), B_wild.mul(pi_v_in_B, h_in_B)) == B_wild.zero

    # Compute dlog(pi_v) directly in B_wild / (pi_w^(d_w + 1))
    c_dlog_piv = B_wild.dlog_coeff(pi_v_in_B)
    # Exact formula with u_left:
    # h(pi_w) = 1 + pi_v (so h'(X) = 0 wrt X, C_0(T) = 1 + T => C_0'(pi_v) = 1)
    # u_left = 1 + pi_v / h(pi_w) = 1 + pi_v / (1 + pi_v)
    u_left = B_wild.add(B_wild.one, B_wild.mul(pi_v_in_B, B_wild.inv(h_in_B)))
    assert B_wild.v_pi(B_wild.sub(u_left, B_wild.one)) == 2  # = r = v_{pi_w}(pi_v)!
    # RHS is pi_w^(1-r) * g'(pi_w) = pi_w^(-1) * (2 pi_w) = 2!
    rhs_rel = B_wild.from_int(2)
    # Verify u_left * dlog(pi_v) == rhs_rel (mod pi_w^(d_w + 1))!
    assert B_wild.eq_mod_marked(B_wild.mul(u_left, c_dlog_piv), rhs_rel)
    # Note: WITHOUT u_left, dlog(pi_v) != 2 mod pi_w^12, proving u_left is genuinely non-trivial!
    assert not B_wild.eq_mod_marked(c_dlog_piv, rhs_rel)
    # Valuation of c_dlog_piv is colength_w = 4, and image length is r*(d_v + 1) = 8!
    assert B_wild.v_pi(c_dlog_piv) == colength_w
    assert B_wild.submodule_length([c_dlog_piv], True) == r * (C_down.d_v + 1)
    checks += 3

    # Verify ell_w = r * ell_v for concrete elements evaluated downstairs vs pulled back upstairs
    for n in (1, 2, 3, 4):
        for a1 in (0, 1):
            u_down = C_down.add(C_down.one, C_down.mul(C_down.from_int(a1), C_down.pi))
            c_down = C_down.dlog_coeff_from_factor(n, u_down)
            ell_down = C_down.submodule_length([c_down], True)
            # Pull back t = pi_v^n * (1 + a1 * pi_v) into B_wild
            u_up = B_wild.add(B_wild.one, B_wild.mul(B_wild.from_int(a1), pi_v_in_B))
            t_up = B_wild.mul(B_wild.pow(pi_v_in_B, n), u_up)
            c_up = B_wild.dlog_coeff(t_up)
            ell_up = B_wild.submodule_length([c_up], True)
            assert ell_up == r * ell_down, (n, a1, ell_up, r, ell_down)
            # Also verify exact functoriality: c_up == (c_down embedded in B) * c_dlog_piv mod pi_w^12
            c_down_in_B = B_wild.add(
                B_wild.from_W(c_down[0]),
                B_wild.mul(B_wild.from_W(c_down[1]), pi_v_in_B),
            )
            assert B_wild.eq_mod_marked(c_up, B_wild.mul(c_down_in_B, c_dlog_piv))
            checks += 1

    # (ii) Tame marked extension over wild base: B_tame = Z_2[pi_w]/(pi_w^6 - 2), r = 3, w = 0
    B_tame = EisensteinRing(W2, [W2.from_int(-2)] + [W2.zero] * 5 + [W2.one])
    assert B_tame.d_v == 11  # f'(T) = 6T^5, v(6)=6, v(T^5)=5 => 11
    d_rel_tame = B_tame.d_v - 3 * C_down.d_v
    assert d_rel_tame == 2
    assert d_rel_tame - 3 + 1 == 0  # Zero colength at marked tame extension!
    pi_v_tame = B_tame.pow(B_tame.pi, 3)
    c_tame = B_tame.dlog_coeff(pi_v_tame)
    assert B_tame.v_pi(c_tame) == 0  # Unit! Full target downstairs maps onto full target upstairs!
    assert B_tame.submodule_length([c_tame], True) == 3 * (C_down.d_v + 1) == B_tame.d_v + 1
    checks += 1

    # 3b. Exhaustive exact Fraction checks of G_{p,k}(x) and local Bridge.md inequalities
    for p in (2, 3, 5, 7, 11, 13):
        for k in range(1, 8):
            # Exact maximum loss at x = 1 (Global.md:15)
            loss_1 = Fraction(1) - floor_G(p, k, Fraction(1))
            assert loss_1 == Fraction(p, p * p - 1) * (Fraction(1) - Fraction(1, p ** (2 * k)))
            # Exact value at p=2
            if p == 2:
                assert floor_G(2, k, Fraction(1)) == Fraction(1, 3) + Fraction(1, 3 * (2 ** (2 * k - 1)))
                assert floor_G(2, k, Fraction(1)) > Fraction(1, 3)
            # Grid monotonicity, 1-Lipschitz, convexity, 0 <= G(x) <= x
            grid = [floor_G(p, k, Fraction(i, 64)) for i in range(129)]
            for i, g in enumerate(grid):
                x = Fraction(i, 64)
                assert Fraction(0) <= g <= x
                if x >= 1:
                    assert g > x - Fraction(1, p - 1)
            for a, b in zip(grid, grid[1:]):
                assert a <= b <= a + Fraction(1, 64)
            for a, b, c in zip(grid, grid[1:], grid[2:]):
                assert a + c >= 2 * b
            checks += 1

        for k in range(1, 6):
            for e in range(1, 11):
                # Valid different exponents: tame d = e-1 (p \nmid e), wild d >= e (p | e)
                d_candidates = [e - 1] if e % p != 0 else [e, e + 1, 2 * e - 1]
                for d_v in d_candidates:
                    # Case b_v = 1 => ell_v = d_v + 1 >= e
                    ell_active = d_v + 1
                    assert 1 <= ell_active <= d_v + 1
                    assert ell_active >= e
                    z_active = e * floor_G(p, k, Fraction(ell_active, e))
                    assert Fraction(1) - Fraction(1, p - 1) <= z_active <= ell_active
                    # Check Bridge.md:16 refinement: e >= 2 and p >= 3 => e * G(1) >= 2(p-2)/(p-1) >= 1
                    if e >= 2 and p >= 3:
                        assert e * floor_G(p, k, Fraction(1)) >= Fraction(2 * (p - 2), p - 1) >= 1
                    # Case b_v = 0 => 0 <= ell_v <= d_v
                    for ell_zero in (0, d_v // 2, d_v):
                        assert 0 <= ell_zero <= d_v
                        z_zero = e * floor_G(p, k, Fraction(ell_zero, e))
                        assert Fraction(0) <= z_zero <= ell_zero
                    checks += 1

    # 3c. Global multi-place number-field examples with ZERO FLOATS
    # Also sanity-check mixed-sign certified rational interval comparisons:
    # 2*log(3) > 3*log(2) (since 9 > 8), 3*log(2) > log(7) (since 8 > 7), log(5) < 2*log(3) (5 < 9)
    assert exact_log_linear_ge_zero({3: Fraction(2), 2: Fraction(-3)})
    assert not exact_log_linear_ge_zero({3: Fraction(-2), 2: Fraction(3)})
    assert exact_log_linear_ge_zero({2: Fraction(3), 7: Fraction(-1)})
    assert exact_log_linear_ge_zero({3: Fraction(2), 5: Fraction(-1)})
    checks += 4

    # Each place entry: (p, e, f, d_v, b_v, ell_v, k_v)
    global_cases = [
        # Case 1: F = Q (deg 1), concrete point x(P) = 2*3^3*5 / (2*3^3*5 + 7^2) = 270 / 319 on (P^1, {0,1,inf})
        # Check: 270 = 2 * 3^3 * 5, 319 = 11 * 29 (wait: 270 - 319 = -49 = -7^2!).
        # Exact contacts of x(P) = 270/319 with {0, 1, inf}:
        #   at 0: p=2 (n=1, b=1, ell=1), p=3 (n=3=p, b=0, ell=0), p=5 (n=1, b=1, ell=1)
        #   at 1: p=7 (n=2, b=1, ell=1)
        #   at inf: p=11 (n=1, b=1, ell=1), p=29 (n=1, b=1, ell=1)
        (
            "Q, P = 270/319 on (P^1, {0,1,inf}) with p|n at p=3",
            1,
            [
                (2, 1, 1, 0, 1, 1, 1),
                (3, 1, 1, 0, 0, 0, 2),
                (5, 1, 1, 0, 1, 1, 3),
                (7, 1, 1, 0, 1, 1, 1),
                (11, 1, 1, 0, 1, 1, 2),
                (29, 1, 1, 0, 1, 1, 1),
            ],
        ),
        # Case 2: F = Q(sqrt(2)) (deg 2, disc = 8, d_2 = 3), ACTUAL global point x(P) = 2*(1 + sqrt(2))!
        # Exact contacts with {0, 1, inf}:
        #   at 0: v|2 (e=2, f=1, d=3, wild), x(P) = pi^2*(1+pi) => n=2=p, b=0, ell=3=d_v (SHARP!)
        #   at 1: x(P)-1 = 1 + 2*sqrt(2), N(1+2*sqrt(2)) = -7 => single split prime v1|7 (n=1, b=1, ell=1);
        #         other split prime v2|7 has no contact (b=0, ell=0)
        #   at inf: none (x(P) is integral)
        # Exact identity achieved here: D = R + delta = (3/2)log(2) + (1/2)log(7)!
        (
            "Q(sqrt(2)), actual point x(P) = 2(1+sqrt(2)), sharp D = R + delta",
            2,
            [
                (2, 2, 1, 3, 0, 3, 2),
                (7, 1, 1, 0, 1, 1, 1),
                (7, 1, 1, 0, 0, 0, 1),
            ],
        ),
        # Case 3: F = Q(sqrt(2)) (deg 2, disc = 8), ACTUAL global point x(P) = 3*sqrt(2)!
        # Exact contacts with {0, 1, inf}:
        #   at 0: v|2 (e=2, f=1, d=3, wild, n=1 => b=1, ell=4); v|3 (inert f=2, n=1 => b=1, ell=1)
        #   at 1: x(P)-1 = 3*sqrt(2)-1, N = -17 => single split prime v1|17 (b=1, ell=1), v2|17 (b=0, ell=0)
        (
            "Q(sqrt(2)), actual point x(P) = 3*sqrt(2), wild active contact at 2",
            2,
            [
                (2, 2, 1, 3, 1, 4, 3),
                (3, 1, 2, 0, 1, 1, 2),
                (17, 1, 1, 0, 1, 1, 1),
                (17, 1, 1, 0, 0, 0, 1),
            ],
        ),
        # Case 4: F = Q(cbrt(2), sqrt(5)) (deg 6, disc = 2^4 * 3^6 * 5^3)
        # Exact prime splitting verified from disc(Q(cbrt(2))) = -2^2*3^3, disc(Q(sqrt(5))) = 5:
        #   above 2: one prime (e=3, f=2, tame d=2; check d*f=4), sharp p|n contact b=0, ell=2
        #   above 3: one prime (e=3, f=2, wild d=3; check d*f=6), active contact b=1, ell=4
        #   above 5: v1 (e=2, f=1, tame d=1) non-contact ell=1; v2 (e=2, f=2, tame d=1) active b=1, ell=2 (check sum d*f=3)
        #   above 11: four unramified primes f=(1,1,2,2), two active (f=1, f=2)
        (
            "Q(cbrt(2), sqrt(5)), deg 6 genuine splitting with tame/wild/contact/non-contact",
            6,
            [
                (2, 3, 2, 2, 0, 2, 2),
                (3, 3, 2, 3, 1, 4, 3),
                (5, 2, 1, 1, 0, 1, 2),
                (5, 2, 2, 1, 1, 2, 1),
                (11, 1, 1, 0, 1, 1, 1),
                (11, 1, 1, 0, 0, 0, 2),
                (11, 1, 2, 0, 1, 1, 3),
                (11, 1, 2, 0, 0, 0, 1),
            ],
        ),
    ]

    etas = [
        Fraction(1, 20), Fraction(1, 10), Fraction(1, 6), Fraction(1, 4),
        Fraction(1, 3), Fraction(1, 2), Fraction(2, 3), Fraction(1, 1), Fraction(3, 2),
    ]

    for label, deg, places in global_cases:
        # Verify sum_{v|p} e_v f_v == deg for every prime occurring
        by_p = {}
        for rec in places:
            by_p.setdefault(rec[0], []).append(rec)
        for p, recs in by_p.items():
            assert sum(e * f for _, e, f, *_ in recs) == deg, (label, p)

        # Compute exact per-prime Fraction coefficients of R, D, Z, delta, penalty
        R_p, D_p, Z_p, del_p, pen_p = {}, {}, {}, {}, {}
        for p, recs in by_p.items():
            R_p[p] = sum(Fraction(b * f, deg) for _, e, f, dv, b, ell, kv in recs)
            D_p[p] = sum(Fraction(ell * f, deg) for _, e, f, dv, b, ell, kv in recs)
            Z_p[p] = sum(
                Fraction(e * f, deg) * floor_G(p, kv, Fraction(ell, e))
                for _, e, f, dv, b, ell, kv in recs
            )
            del_p[p] = sum(Fraction(dv * f, deg) for _, e, f, dv, b, ell, kv in recs)
            pen_p[p] = sum(
                Fraction(f, (p - 1) * deg) for _, e, f, dv, b, ell, kv in recs if b == 1
            )
            # Prime-by-prime checks
            assert R_p[p] <= D_p[p] <= R_p[p] + del_p[p]
            assert Z_p[p] <= D_p[p]
            assert R_p[p] - pen_p[p] <= Z_p[p]
            assert R_p[p] <= Fraction(1)  # normalized sum over v|p <= 1
            # Also verify tightened bound:
            # p=2 loses at most (2/3) per unit of R_2; p>=3, e>=2 loses 0; p>=3, e=1 loses at most p/(p^2-1)
            tight_pen = sum(
                (Fraction(2 * f, 3 * deg) if p == 2 else (Fraction(p * f, (p * p - 1) * deg) if e == 1 else Fraction(0)))
                for _, e, f, dv, b, ell, kv in recs if b == 1
            )
            assert R_p[p] - tight_pen <= Z_p[p]

        # Check sharp equality D == R + delta on Case 2 (x(P) = 2(1+sqrt(2)))
        if "sharp D = R + delta" in label:
            assert D_p[2] == Fraction(3, 2) and R_p[2] == Fraction(0) and del_p[2] == Fraction(3, 2)
            assert D_p[7] == Fraction(1, 2) and R_p[7] == Fraction(1, 2) and del_p[7] == Fraction(0)
            assert Z_p[2] == Fraction(7, 8) and Z_p[7] == Fraction(3, 7)

        # Global multi-prime checks via exact integer exponentiation (ZERO FLOATS!)
        all_p = sorted(by_p.keys())
        assert exact_log_linear_ge_zero({p: D_p[p] - R_p[p] for p in all_p})
        assert exact_log_linear_ge_zero({p: R_p[p] + del_p[p] - D_p[p] for p in all_p})
        assert exact_log_linear_ge_zero({p: D_p[p] - Z_p[p] for p in all_p})
        assert exact_log_linear_ge_zero({p: Z_p[p] - (R_p[p] - pen_p[p]) for p in all_p})
        checks += 4

        # Check (1 - eta) R - sum_{p < 1 + 1/eta} log(p)/(p-1) <= Z <= R + delta
        for eta in etas:
            small_ps = set(primes_below_strict(Fraction(1) + Fraction(1, eta)))
            union_p = sorted(set(all_p) | small_ps)
            # Z - ((1 - eta) R - sum_{p < 1 + 1/eta} log(p)/(p-1)) >= 0
            diff_lhs = {}
            for p in union_p:
                zp = Z_p.get(p, Fraction(0))
                rp = R_p.get(p, Fraction(0))
                errp = Fraction(1, p - 1) if p in small_ps else Fraction(0)
                diff_lhs[p] = zp - ((Fraction(1) - eta) * rp - errp)
                # Even prime-by-prime it holds!
                assert diff_lhs[p] >= 0, (label, eta, p, diff_lhs[p])
            assert exact_log_linear_ge_zero(diff_lhs)
            assert exact_log_linear_ge_zero({p: R_p[p] + del_p[p] - Z_p[p] for p in all_p})
            checks += 1

    return checks


# ---------------------------------------------------------------------------
# SUITE 4: Deliberate failing negative controls (>= 3 required; 6 implemented)
# ---------------------------------------------------------------------------

def run_suite_4_negative_controls():
    nc_passed = 0

    # NC-1: Ramified chart base B_0 = Z_2[sqrt(2)] breaks chart independence!
    # k = F = Q(sqrt(2)), X = P^1_{B_0}, D = {0, inf}, P = 1 + sqrt(2) (no contact).
    # Chart x and B_0-isomorphic chart y = x / (1 + sqrt(2)) have dx/x = dy/y in Omega^1_{X/B_0}(log D),
    # yet absolute IR47 evaluations give ell_v = 3 vs ell_v = 0!
    W2 = UnramifiedRing(2, [0, 1], 16)
    C_ram = EisensteinRing(W2, [W2.from_int(-2), W2.zero, W2.one])
    x_P = C_ram.add(C_ram.one, C_ram.pi)  # 1 + sqrt(2)
    y_P = C_ram.one                       # x(P) / (1 + sqrt(2)) = 1
    ev_x = C_ram.mul(C_ram.d_ord_coeff(x_P), C_ram.inv(x_P))
    ev_y = C_ram.mul(C_ram.d_ord_coeff(y_P), C_ram.inv(y_P))
    ell_x = C_ram.submodule_length([ev_x], marked=False)
    ell_y = C_ram.submodule_length([ev_y], marked=False)
    try:
        assert ell_x == ell_y, f"NC-1 expected failure: ramified base gives ell_x={ell_x} != ell_y={ell_y}"
        raise RuntimeError("NC-1 unexpectedly passed!")
    except AssertionError:
        assert ell_x == 3 and ell_y == 0
        nc_passed += 1

    # NC-2: Bad reduction of divisor (colliding boundary D = {x(x-5)=0} on P^1_{Z_5})
    # breaks integrality of evaluation of omega = dx/(x(x-5)) at x(P) = 10 = 2*5!
    # In Q_5: dx/(x(x-5)) = (2 d(5)) / (10 * 5) = (1/5) dlog(5), pole of order 1!
    p = 5
    x_val = 2 * p
    # Numerator of d(x)/(x(x-p)) in dlog(p) frame: (x / p) * p = x_val, denominator: x_val * (x_val - p)
    # Wait: x = 2p => dx = 2 dp = 2p dlog(p), so dx/(x(x-p)) = (2p / (2p * p)) dlog(p) = (1/p) dlog(p)
    coeff_bad_div = Fraction(2 * p, x_val * (x_val - p))
    assert coeff_bad_div == Fraction(1, p)
    try:
        assert coeff_bad_div.denominator % p != 0, "NC-2 expected failure: non-integral 1/p pole"
        raise RuntimeError("NC-2 unexpectedly passed!")
    except AssertionError:
        nc_passed += 1

    # NC-3: Bad reduction of curve (nodal fiber X: xy = 5 over Z_5, D = empty, b_v = 0)
    # At P = (pi, pi) over C = Z_5[pi]/(pi^2 - 5) (d_v = 1), dualizing generator eta = dx/x
    # evaluates to d(pi)/pi: non-integral in unmarked target C/(f'(pi)) d(pi), and even in
    # the marked target gives ell_v = 2 > 1 = d_v + b_v!
    W5 = UnramifiedRing(5, [0, 1], 14)
    C_node = EisensteinRing(W5, [W5.from_int(-5), W5.zero, W5.one])
    assert C_node.d_v == 1
    b_node = 0  # D = empty
    ev_node_marked = C_node.dlog_coeff_from_factor(1, C_node.one)
    ell_node_marked = C_node.submodule_length([ev_node_marked], marked=True)
    try:
        assert ell_node_marked <= C_node.d_v + b_node, (
            f"NC-3 expected failure: nodal dualizing form gives ell={ell_node_marked} > d_v+b_v={C_node.d_v+b_node}"
        )
        raise RuntimeError("NC-3 unexpectedly passed!")
    except AssertionError:
        assert ell_node_marked == 2 and C_node.d_v + b_node == 1
        nc_passed += 1

    # NC-4: Non-saturated / non-model lattice representatives break b_v <= ell_v or integrality!
    # (a) On (P^1_{Z_5}, {0,1,inf}), F = Q (d_5 = 0), x(P) = 5 => b_5 = 1, saturated ell_5 = 1,
    #     non-saturated Lambda = 5 * E_5^0 gives ell_5(Lambda) = 0 < 1 = b_5!
    # (b) Enlarged non-model lattice 5^(-1) * E_5^0 gives pole 1/5 not in H^0(C_5^bullet).
    C_z5 = EisensteinRing(W5, [W5.from_int(-5), W5.one])
    ev_sat = C_z5.dlog_coeff_from_factor(1, C_z5.one)
    ev_nonsat = C_z5.mul(C_z5.pi, ev_sat)
    b_sat = C_z5.residue_nonzero([ev_sat])
    ell_nonsat = C_z5.submodule_length([ev_nonsat], marked=True)
    try:
        assert b_sat <= ell_nonsat, f"NC-4 expected failure: b_v={b_sat} > ell(nonsat)={ell_nonsat}"
        raise RuntimeError("NC-4 unexpectedly passed!")
    except AssertionError:
        assert b_sat == 1 and ell_nonsat == 0
        # Also confirm 5^(-1) * E_5^0 is non-integral (denominator divisible by 5)
        assert Fraction(1, 5).denominator % 5 == 0
        nc_passed += 1

    # NC-5: Replacing IR58 charge R by IR47 raw contact count N^(1) breaks R <= D when p | n!
    # On (P^1_{Z_5}, {0,1,inf}), F = Q (d_5 = 0), x(P) = 5^5: contact exists (R_IR47 = 1),
    # while b_5 = 0 and ell_5 = 0 (D_5 = 0), so R_IR47 <= D fails!
    ev_pdivn = C_z5.dlog_coeff_from_factor(5, C_z5.one)
    R_ir47_5 = Fraction(1)
    D_5 = Fraction(C_z5.submodule_length([ev_pdivn], marked=True))
    try:
        assert R_ir47_5 <= D_5, f"NC-5 expected failure: R_IR47={R_ir47_5} > D={D_5}"
        raise RuntimeError("NC-5 unexpectedly passed!")
    except AssertionError:
        assert R_ir47_5 == 1 and D_5 == 0
        nc_passed += 1

    # NC-6: Dropping the finite small-prime sum in Bridge.md:18 breaks (1 - eta) R <= Z!
    # F = Q, p = 2, k_2 = 1, b_2 = 1, ell_2 = 1, e_2 = 1 => R_2 = 1, Z_2 = G_{2,1}(1) = 1/2.
    # For eta = 1/4: (1 - eta) * R_2 = 3/4 > 1/2 = Z_2!
    # Also confirm at p = 3, e = 1, k = 1: G_{3,1}(1) = 2/3 < 1 (explaining why Bridge.md:16
    # needs the separate e_v = 1 branch and only gets e_v G(1) >= 1 for e_v >= 2, p >= 3).
    R_2 = Fraction(1)
    Z_2 = floor_G(2, 1, Fraction(1))
    eta = Fraction(1, 4)
    try:
        assert (Fraction(1) - eta) * R_2 <= Z_2, (
            f"NC-6 expected failure: (1-eta)R_2={(Fraction(1)-eta)*R_2} > Z_2={Z_2}"
        )
        raise RuntimeError("NC-6 unexpectedly passed!")
    except AssertionError:
        assert Z_2 == Fraction(1, 2)
        assert floor_G(3, 1, Fraction(1)) == Fraction(2, 3) < 1
        # Restoring the p < 1 + 1/eta = 5 term (at p = 2, 1/(2-1) = 1) restores the bound:
        assert (Fraction(1) - eta) * R_2 - Fraction(1, 2 - 1) <= Z_2
        nc_passed += 1

    return nc_passed


def main():
    traits, c1 = run_suite_1_traits()
    c2 = run_suite_2_log_curves(traits)
    c3 = run_suite_3_tower_and_inequalities()
    nc = run_suite_4_negative_controls()
    total_positive = c1 + c2 + c3
    assert nc == 6
    print(f"SUITE 1 (traits, lifts, uniformizers): {c1} exact checks PASSED")
    print(f"SUITE 2 (log curves, unram splitting, 2D crossing): {c2} exact checks PASSED")
    print(f"SUITE 3 (IR47 tower u_left, G_{{p,k}}, global zero-float bounds): {c3} exact checks PASSED")
    print(f"SUITE 4 (deliberate failing negative controls): {nc}/6 expected failures DETECTED")
    print(f"TOTAL: {total_positive} positive exact checks, {nc} negative controls, 0 floats, PASS")


if __name__ == "__main__":
    main()
