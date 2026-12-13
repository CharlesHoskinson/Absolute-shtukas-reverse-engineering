"""Exact stdlib-only audit and falsification suite for rounds/103/Orbit.md (Orbit).

Pure standard library (int, fractions.Fraction, itertools). Zero floats.
Audits:
  Suite 0: Independent self-check of HowellMod2k against level-by-level Z/2^m Z elimination.
  Suite 1: Unit factor z_k in R_{k-1}^x (k = 1..6, exact theorem z_k == q^(2^(k-2)) mod 2),
           Verschiebung V cancellation & injectivity mod 2, exact ghost identities,
           mod-2 M_{k-1} additivity of gamma_k, exact kernel equality ker(top_k|_{I_k}) == V(gamma_k(S[q])),
           and Degree.md V-filtration graded deficits b_{i,h}.
  Suite 2: Full scalar filtration L_k across rational & nonrational Eisenstein extensions
           (f = 1, 2, 3, 4; arbitrary nonrational u_b in U; all ramification strata;
           explicit uniformizer change pi' = pi * (1 + t*pi)), exact Eisenstein different
           d = v_pi(P'(pi)), intrinsic span S, recurrence (2), sharpened bounds,
           and exact sharpness (equality iff 2 nmid e or d == e).
  Suite 3: Direct projected plane E_j(K) vs scalar formula r * sum_{k<j} L_k for independent
           Frobenius orbits (r = 1, 2; j = 1, 2; f_0 = 2, 3, 4; residue jumps f > f_0;
           nonrational Eisenstein twists).
  Suite 4: Substantive mutated failing negative controls (all setup assertions strictly
           outside try: ... except AssertionError: blocks).
"""

from fractions import Fraction
from itertools import product


# ---------------------------------------------------------------------------
# Exact integer / 2-adic / linear algebra helpers over Z/2^m Z and F_2
# ---------------------------------------------------------------------------

def nu2(x):
    """Exact 2-adic valuation of a nonzero integer."""
    assert x != 0
    return (x & -x).bit_length() - 1


def phi2(k):
    """Euler totient phi(2^k), with phi(1) = 1."""
    return 1 if k == 0 else (1 << (k - 1))


def q_power_mod_phi(h, exp):
    """Return (pos, sign) for q^exp in O_h = Z_2[q]/Phi_{2^h}(q)."""
    if h == 0:
        return 0, 1
    half = 1 << (h - 1)
    r = exp & ((1 << h) - 1)
    if r < half:
        return r, 1
    return r - half, -1


def f2_rank(rows):
    """Exact rank over F_2 using integer bitmasks."""
    basis = {}
    for row in rows:
        x = 0
        for idx, val in enumerate(row):
            if val & 1:
                x |= 1 << idx
        while x:
            lead = x.bit_length() - 1
            if lead in basis:
                x ^= basis[lead]
            else:
                basis[lead] = x
                break
    return len(basis)


def f2_subspace_basis(rows):
    """Canonical reduced row-echelon basis (dict lead -> bitmask) over F_2."""
    basis = {}
    for row in rows:
        x = 0
        for idx, val in enumerate(row):
            if val & 1:
                x |= 1 << idx
        while x:
            lead = x.bit_length() - 1
            if lead in basis:
                x ^= basis[lead]
            else:
                basis[lead] = x
                break
    leads = sorted(basis.keys(), reverse=True)
    for i, hi in enumerate(leads):
        v = basis[hi]
        for lo in leads[i + 1:]:
            if (v >> lo) & 1:
                v ^= basis[lo]
        basis[hi] = v
    return basis


def eliminate_length_mod2k(rows, ncols, m):
    """Independent level-by-level Gaussian elimination over Z / 2^m Z for cross-checking."""
    mod = 1 << m
    mask = mod - 1
    mat = [[x & mask for x in row] for row in rows]
    start = 0
    total = 0
    for level in range(m):
        div = 1 << level
        next_div = div << 1
        while start < len(mat):
            pivot = None
            for i in range(start, len(mat)):
                row = mat[i]
                for c in range(ncols):
                    if row[c] & (next_div - 1):
                        pivot = (i, c)
                        break
                if pivot is not None:
                    break
            if pivot is None:
                break
            i, c = pivot
            mat[start], mat[i] = mat[i], mat[start]
            unit = mat[start][c] >> level
            inv = pow(unit, -1, 1 << (m - level))
            mat[start] = [(x * inv) & mask for x in mat[start]]
            piv = mat[start]
            for j in range(start + 1, len(mat)):
                t = mat[j][c] >> level
                if t:
                    mat[j] = [(x - t * y) & mask for x, y in zip(mat[j], piv)]
            total += m - level
            start += 1
    return total


class HowellMod2k:
    """Exact Howell normal form over Z / 2^m Z for exact length and membership."""

    def __init__(self, ncols, m):
        assert m >= 1
        self.ncols = ncols
        self.m = m
        self.mod = 1 << m
        self.mask = self.mod - 1
        self.pivots = {}  # col -> (val, row) with row[col] == 1 << val

    def clone(self):
        out = HowellMod2k(self.ncols, self.m)
        out.pivots = {col: (val, list(r)) for col, (val, r) in self.pivots.items()}
        return out

    def add_row(self, row):
        mask = self.mask
        m = self.m
        pivots = self.pivots
        ncols = self.ncols
        queue = [[x & mask for x in row]]
        while queue:
            cur = queue.pop()
            for c in range(ncols):
                v = cur[c]
                if not v:
                    continue
                vr = (v & -v).bit_length() - 1
                if c not in pivots:
                    inv = pow(v >> vr, -1, 1 << (m - vr))
                    cur = [(x * inv) & mask for x in cur]
                    pivots[c] = (vr, cur)
                    if vr > 0:
                        shift = m - vr
                        extra = [(x << shift) & mask for x in cur]
                        if any(extra):
                            queue.append(extra)
                    break
                vc, pc = pivots[c]
                if vr < vc:
                    inv = pow(v >> vr, -1, 1 << (m - vr))
                    cur = [(x * inv) & mask for x in cur]
                    pivots[c] = (vr, cur)
                    if vr > 0:
                        shift = m - vr
                        extra = [(x << shift) & mask for x in cur]
                        if any(extra):
                            queue.append(extra)
                    mult = 1 << (vc - vr)
                    cur = [(x - mult * y) & mask for x, y in zip(pc, cur)]
                else:
                    mult = v >> vc
                    cur = [(x - mult * y) & mask for x, y in zip(cur, pc)]

    def add_rows(self, rows):
        for r in rows:
            self.add_row(r)

    def length(self):
        m = self.m
        return sum(m - val for val, _ in self.pivots.values())

    def contains(self, row):
        mask = self.mask
        pivots = self.pivots
        cur = [x & mask for x in row]
        for c in range(self.ncols):
            v = cur[c]
            if not v:
                continue
            if c not in pivots:
                return False
            vc, pc = pivots[c]
            vr = (v & -v).bit_length() - 1
            if vr < vc:
                return False
            mult = v >> vc
            cur = [(x - mult * y) & mask for x, y in zip(cur, pc)]
        return True


def run_suite_0():
    """Verify HowellMod2k against independent level-by-level elimination and brute-force membership."""
    test_mats = [
        (3, 3, [[2, 1, 0], [4, 2, 2], [0, 4, 2]]),
        (4, 3, [[2, 3, 0, 1], [4, 2, 2, 0], [0, 4, 6, 2], [2, 1, 4, 3]]),
        (3, 4, [[4, 2, 1], [8, 0, 6], [2, 6, 4]]),
        (4, 2, [[2, 1, 0, 0], [0, 2, 1, 0], [0, 0, 2, 1]]),
    ]
    checks = 0
    for ncols, m, rows in test_mats:
        hw = HowellMod2k(ncols, m)
        hw.add_rows(rows)
        len_hw = hw.length()
        len_el = eliminate_length_mod2k(rows, ncols, m)
        assert len_hw == len_el, (ncols, m, len_hw, len_el)
        # Verify Howell closure property: every row and 2^(m-v)*pivot is contained
        for r in rows:
            assert hw.contains(r)
        # Brute-force enumerate span when small (4 rows, mod <= 8)
        if m <= 3 and len(rows) <= 3:
            mod = 1 << m
            span = set()
            for coeffs in product(range(mod), repeat=len(rows)):
                vec = tuple(sum(c * rows[i][j] for i, c in enumerate(coeffs)) % mod for j in range(ncols))
                span.add(vec)
            assert len(span) == (1 << len_hw)
            for v in span:
                assert hw.contains(v)
        checks += 1
    return checks


# ---------------------------------------------------------------------------
# Exact arithmetic in unramified U = Z_2[t]/(g(t)) and Eisenstein C = U[pi]/(pi^e - 2 u(pi))
# ---------------------------------------------------------------------------

def poly_mod_g_mul(a, b, g_tail, mod):
    """Multiply two polynomials mod g(t) = t^f + sum_{i<f} g_tail[i] t^i, mod `mod`."""
    f = len(g_tail)
    tmp = [0] * (2 * f - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                if y:
                    tmp[i + j] += x * y
    for deg in range(2 * f - 2, f - 1, -1):
        c = tmp[deg]
        if c:
            shift = deg - f
            for i, gi in enumerate(g_tail):
                if gi:
                    tmp[shift + i] -= c * gi
    return tuple(x % mod for x in tmp[:f])


def poly_mod_g_is_irreducible_f2(g_tail):
    """Verify g(t) = t^f + sum g_tail[i] t^i is irreducible over F_2."""
    f = len(g_tail)
    if f == 1:
        return True
    g_bits = (1 << f) | sum(((c & 1) << i) for i, c in enumerate(g_tail))

    def f2_mul_mod(a, b):
        res = 0
        while b:
            if b & 1:
                res ^= a
            b >>= 1
            a <<= 1
            if a & (1 << f):
                a ^= g_bits
        return res

    def f2_gcd(a, b):
        while b:
            da, db = a.bit_length(), b.bit_length()
            if da < db:
                a, b = b, a
                da, db = db, da
            a ^= b << (da - db)
        return a

    cur = 2  # t
    for d in range(1, f + 1):
        cur = f2_mul_mod(cur, cur)
        if d <= f // 2:
            if f2_gcd(cur ^ 2, g_bits) != 1:
                return False
    return cur == 2


def u_inv_mod(a, g_tail, mod):
    """Invert a unit a in U / mod U where mod is a power of 2."""
    f = len(g_tail)
    assert any(x & 1 for x in a)

    def u_mul(x, y, md):
        return poly_mod_g_mul(x, y, g_tail, md)

    # Inverse in F_2[t]/(g) via a^(2^f - 2)
    exp = (1 << f) - 2
    inv = (1,) + (0,) * (f - 1)
    base = tuple(x & 1 for x in a)
    while exp:
        if exp & 1:
            inv = u_mul(inv, base, 2)
        base = u_mul(base, base, 2)
        exp >>= 1
    prec = 2
    while prec < mod:
        prec = min(prec * prec, mod)
        prod_ai = u_mul(a, inv, prec)
        two_minus = ((2 - prod_ai[0]) % prec,) + tuple((-x) % prec for x in prod_ai[1:])
        inv = u_mul(inv, two_minus, prec)
    assert u_mul(a, inv, mod) == (1,) + (0,) * (f - 1)
    return inv


def lift_frobenius_root(g_tail, m):
    """Compute phi(t) in U / 2^m U by Hensel lifting g(x) = 0 starting from t^2 mod 2."""
    f = len(g_tail)
    mod = 1 << m
    if f == 1:
        return ((-g_tail[0]) % mod,)

    def u_sub(a, b, md):
        return tuple((x - y) % md for x, y in zip(a, b))

    def u_mul(a, b, md):
        return poly_mod_g_mul(a, b, g_tail, md)

    def u_eval(coeffs, x, md):
        res = (0,) * f
        for c in reversed(coeffs):
            res = u_mul(res, x, md)
            res = ((res[0] + c) % md,) + res[1:]
        return res

    g_full = list(g_tail) + [1]
    gp = [i * g_full[i] for i in range(1, f + 1)]
    t_elem = (0, 1) + (0,) * (f - 2)
    x = u_mul(t_elem, t_elem, 2)
    prec = 2
    while prec < mod:
        nxt = min(prec * prec, mod)
        val = u_eval(g_full, x, nxt)
        der = u_eval(gp, x, nxt)
        inv_der = u_inv_mod(der, g_tail, nxt)
        step = u_mul(val, inv_der, nxt)
        x = u_sub(x, step, nxt)
        prec = nxt
    assert u_eval(g_full, x, mod) == (0,) * f
    return x


class EisensteinRing:
    """Exact arithmetic in C = U[pi] / (pi^e - 2 u(pi)) mod 2^m.

    U = Z_2[t] / (t^f + sum_{i<f} g_tail[i] t^i) with g irreducible mod 2.
    u_coeffs is a list of length e of f-tuples in Z (coefficients u_b in U), with u_0 in U^x.
    Basis of C: t^a * pi^b at index b * f + a (0 <= b < e, 0 <= a < f).
    """

    def __init__(self, g_tail, e, u_coeffs, m):
        assert poly_mod_g_is_irreducible_f2(g_tail)
        assert e >= 1 and len(u_coeffs) == e and m >= 1
        self.g_tail = tuple(g_tail)
        self.f = len(g_tail)
        self.e = e
        self.dim = e * self.f
        self.m = m
        self.mod = 1 << m
        self.mask = self.mod - 1
        self.u_coeffs = tuple(tuple(c) for c in u_coeffs)
        assert any(c & 1 for c in self.u_coeffs[0]), "u_0 must be a unit in U"
        self.u_elem = tuple(x & self.mask for tup in self.u_coeffs for x in tup)
        self.one = (1,) + (0,) * (self.dim - 1)
        self.zero = (0,) * self.dim
        self.pi = self.basis_elem(0, 1) if e > 1 else tuple((2 * x) & self.mask for x in self.u_elem)
        self._phi_t = lift_frobenius_root(self.g_tail, m)
        self._phi_u_basis = self._build_phi_u_basis()

    def _build_phi_u_basis(self):
        f = self.f
        mod = self.mod
        out = [(1,) + (0,) * (f - 1)]
        for _ in range(1, f):
            out.append(poly_mod_g_mul(out[-1], self._phi_t, self.g_tail, mod))
        return tuple(out)

    def u_mul(self, a, b):
        return poly_mod_g_mul(a, b, self.g_tail, self.mod)

    def phi_u(self, a, steps=1):
        """Apply arithmetic Frobenius phi^steps to an element a in U / 2^m U."""
        cur = tuple(x & self.mask for x in a)
        f = self.f
        mask = self.mask
        basis = self._phi_u_basis
        for _ in range(steps):
            nxt = [0] * f
            for i, coeff in enumerate(cur):
                if coeff:
                    bi = basis[i]
                    for j in range(f):
                        nxt[j] += coeff * bi[j]
            cur = tuple(x & mask for x in nxt)
        return cur

    def basis_elem(self, a, b):
        """Return t^a * pi^b in C / 2^m C (0 <= a < f, 0 <= b < e)."""
        arr = [0] * self.dim
        arr[b * self.f + a] = 1
        return tuple(arr)

    def from_u(self, a):
        return tuple(x & self.mask for x in a) + (0,) * (self.dim - self.f)

    def add(self, x, y):
        mask = self.mask
        return tuple((a + b) & mask for a, b in zip(x, y))

    def sub(self, x, y):
        mask = self.mask
        return tuple((a - b) & mask for a, b in zip(x, y))

    def scale_int(self, c, x):
        mask = self.mask
        return tuple((c * a) & mask for a in x)

    def mul_by_pi(self, x):
        f = self.f
        e = self.e
        mask = self.mask
        out = [0] * self.dim
        for b in range(e - 1):
            src = b * f
            dst = (b + 1) * f
            for a in range(f):
                out[dst + a] = x[src + a]
        top = x[(e - 1) * f:]
        if any(top):
            for b in range(e):
                prod = self.u_mul(top, self.u_coeffs[b])
                dst = b * f
                for a in range(f):
                    out[dst + a] = (out[dst + a] + 2 * prod[a]) & mask
        return tuple(out)

    def mul_u_scalar(self, alpha, x):
        f = self.f
        out = []
        for b in range(self.e):
            block = x[b * f:(b + 1) * f]
            out.extend(self.u_mul(alpha, block))
        return tuple(out)

    def mul(self, x, y):
        f = self.f
        e = self.e
        mask = self.mask
        blocks = [[0] * f for _ in range(2 * e - 1)]
        for i in range(e):
            xi = x[i * f:(i + 1) * f]
            if not any(xi):
                continue
            for j in range(e):
                yj = y[j * f:(j + 1) * f]
                if not any(yj):
                    continue
                prod = self.u_mul(xi, yj)
                blk = blocks[i + j]
                for a in range(f):
                    blk[a] = (blk[a] + prod[a]) & mask
        for deg in range(2 * e - 2, e - 1, -1):
            top = blocks[deg]
            if any(top):
                shift = deg - e
                for b in range(e):
                    prod = self.u_mul(top, self.u_coeffs[b])
                    blk = blocks[shift + b]
                    for a in range(f):
                        blk[a] = (blk[a] + 2 * prod[a]) & mask
        return tuple(v & mask for b in range(e) for v in blocks[b])

    def pow(self, x, exp):
        res = self.one
        base = x
        while exp:
            if exp & 1:
                res = self.mul(res, base)
            base = self.mul(base, base)
            exp >>= 1
        return res

    def v_pi(self, x):
        f = self.f
        e = self.e
        best = None
        for b in range(e):
            for a in range(f):
                v = x[b * f + a] & self.mask
                if v:
                    cand = b + e * nu2(v)
                    if best is None or cand < best:
                        best = cand
        assert best is not None
        assert best < e * self.m
        return best

    def different_formula(self):
        """Closed Eisenstein derivative valuation formula from Orbit.md:55."""
        e = self.e
        terms = [e - 1 + e * nu2(e)]
        for b in range(1, e):
            ub = self.u_coeffs[b]
            vals = [nu2(c) for c in ub if c != 0]
            if vals:
                v2_ub = min(vals)
                terms.append(e + b - 1 + e * nu2(b) + e * v2_ub)
        residues = [t % e for t in terms]
        assert len(residues) == len(set(residues))
        return min(terms)

    def different_direct(self):
        """Direct computation of v_pi(P'(pi)) in C for P(T) = T^e - 2 sum u_b T^b."""
        e = self.e
        d_est = self.different_formula()
        need_m = d_est // e + 3
        ring = self if self.m >= need_m else EisensteinRing(self.g_tail, e, self.u_coeffs, need_m)
        acc = ring.scale_int(e, ring.pow(ring.pi, e - 1))
        pi_pow = ring.one
        for b in range(1, e):
            term = ring.mul_u_scalar(ring.u_coeffs[b], pi_pow)
            acc = ring.sub(acc, ring.scale_int(2 * b, term))
            pi_pow = ring.mul_by_pi(pi_pow)
        return ring.v_pi(acc)

    def least_odd_unit_s(self):
        for b in range(1, self.e, 2):
            if any(c & 1 for c in self.u_coeffs[b]):
                return b
        return None

    def span_S_and_intrinsic_check(self):
        """Build S in C/2C both by Orbit.md:43 generators and intrinsically; return codim h."""
        e = self.e
        f = self.f
        c = (e + 1) // 2
        ring2 = EisensteinRing(self.g_tail, e, self.u_coeffs, 2)
        pi_pows = [ring2.one]
        for _ in range(1, 2 * e):
            pi_pows.append(ring2.mul_by_pi(pi_pows[-1]))

        gen_rows = []
        for b in range(e):
            base = pi_pows[2 * b] if 2 * b < e else ring2.mul(ring2.u_elem, pi_pows[2 * b - e])
            for a in range(f):
                alpha = tuple(int(i == a) for i in range(f))
                vec = ring2.mul_u_scalar(alpha, base)
                gen_rows.append([x & 1 for x in vec])

        int_rows = []
        for b in range(e):
            for a in range(f):
                x = ring2.basis_elem(a, b)
                sq = ring2.mul(x, x)
                if b < c:
                    int_rows.append([v & 1 for v in sq])
                else:
                    assert all((v & 1) == 0 for v in sq)
                    int_rows.append([(v >> 1) & 1 for v in sq])

        b_gen = f2_subspace_basis(gen_rows)
        b_int = f2_subspace_basis(int_rows)
        assert b_gen == b_int
        dim_f2 = len(b_gen)
        assert dim_f2 % f == 0
        h = e - (dim_f2 // f)
        return h, b_gen


def change_uniformizer_eisenstein(g_tail, e, u_coeffs, unit_mult_coeffs, m):
    """Compute Eisenstein coefficients u'_b in U/2^m U for pi' = pi * sum_b w_b pi^b (w_0 in U^x).

    Solves (pi')^e = 2 * sum_{b=0}^{e-1} u'_b (pi')^b in C / 2^(m+1) C over U!
    """
    ring = EisensteinRing(g_tail, e, u_coeffs, m + 1)
    f = ring.f
    mod = ring.mod
    w = ring.zero
    pi_p = ring.one
    for wb in unit_mult_coeffs:
        w = ring.add(w, ring.mul_u_scalar(wb, pi_p))
        pi_p = ring.mul_by_pi(pi_p)
    pi_new = ring.mul(ring.pi, w)
    # Build powers 1, pi', ..., (pi')^e in C / 2^(m+1) C
    pows = [ring.one]
    for _ in range(e):
        pows.append(ring.mul(pows[-1], pi_new))
    # Build e x e matrix M over U / 2^(m+1) U whose column j is pows[j] in the 1, pi, ..., pi^(e-1) basis
    # Solve M * [c_0, ..., c_{e-1}]^T = pows[e] over U / 2^(m+1) U by Gaussian elimination over local ring U
    # Note M is lower-triangular mod 2 with diagonal entries w_0^j in U^x, so pivot at (j, j) is always a unit!
    mat = [[pows[col][row * f:(row + 1) * f] for col in range(e)] for row in range(e)]
    rhs = [pows[e][row * f:(row + 1) * f] for row in range(e)]

    def u_sub(a, b):
        return tuple((x - y) % mod for x, y in zip(a, b))

    for col in range(e):
        inv_piv = u_inv_mod(mat[col][col], g_tail, mod)
        for j in range(col, e):
            mat[col][j] = poly_mod_g_mul(mat[col][j], inv_piv, g_tail, mod)
        rhs[col] = poly_mod_g_mul(rhs[col], inv_piv, g_tail, mod)
        for row in range(e):
            if row != col and any(mat[row][col]):
                fac = mat[row][col]
                for j in range(col, e):
                    mat[row][j] = u_sub(mat[row][j], poly_mod_g_mul(fac, mat[col][j], g_tail, mod))
                rhs[row] = u_sub(rhs[row], poly_mod_g_mul(fac, rhs[col], g_tail, mod))

    # Every coefficient rhs[b] must be divisible by 2; divide by 2 to get u'_b mod 2^m!
    u_new = []
    for b in range(e):
        assert all((x & 1) == 0 for x in rhs[b])
        u_new.append(tuple((x >> 1) % (1 << m) for x in rhs[b]))
    # Verify (pi')^e == 2 * sum u'_b (pi')^b mod 2^(m+1)
    chk = ring.zero
    for b in range(e):
        chk = ring.add(chk, ring.scale_int(2, ring.mul_u_scalar(u_new[b], pows[b])))
    assert chk == pows[e]
    return u_new


# ---------------------------------------------------------------------------
# Exact q-Witt ghost construction for M_k(C) and scalar image I_k
# ---------------------------------------------------------------------------

def ghost_vec_tau(ring, elem, level, target_k, q_exp=0, v_shift=0):
    dim = ring.dim
    total_cols = dim * (1 << target_k)
    out = [0] * total_cols
    mask = ring.mask
    max_h = min(level, target_k)
    cur = ring.pow(elem, 1 << (level - max_h))
    pows = [None] * (max_h + 1)
    pows[max_h] = cur
    for h in range(max_h - 1, -1, -1):
        cur = ring.mul(cur, cur)
        pows[h] = cur
    scale = 1 << v_shift
    for h in range(max_h + 1):
        off_q = 0 if h == 0 else (1 << (h - 1))
        pos, sign = q_power_mod_phi(h, q_exp)
        base = (off_q + pos) * dim
        coeff = (sign * scale) & mask
        gh = pows[h]
        for idx, val in enumerate(gh):
            if val:
                out[base + idx] = (out[base + idx] + coeff * val) & mask
    return out


def ghost_vec_tilde_tau(ring, alpha_u, k):
    dim = ring.dim
    total_cols = dim * (1 << k)
    out = [0] * total_cols
    for h in range(k + 1):
        off_q = 0 if h == 0 else (1 << (h - 1))
        gh_u = ring.phi_u(alpha_u, k - h)
        base = off_q * dim
        for a, val in enumerate(gh_u):
            out[base + a] = val
    return out


def ghost_mul(ring, vec1, vec2, k):
    dim = ring.dim
    total_cols = dim * (1 << k)
    out = [0] * total_cols
    mask = ring.mask
    for h in range(k + 1):
        off_q = 0 if h == 0 else (1 << (h - 1))
        rk = phi2(h)
        for i in range(rk):
            b1 = vec1[(off_q + i) * dim:(off_q + i + 1) * dim]
            if not any(b1):
                continue
            for j in range(rk):
                b2 = vec2[(off_q + j) * dim:(off_q + j + 1) * dim]
                if not any(b2):
                    continue
                pos, sign = q_power_mod_phi(h, i + j)
                prod = ring.mul(b1, b2)
                dst = (off_q + pos) * dim
                if sign == 1:
                    for idx in range(dim):
                        out[dst + idx] = (out[dst + idx] + prod[idx]) & mask
                else:
                    for idx in range(dim):
                        out[dst + idx] = (out[dst + idx] - prod[idx]) & mask
    return out


def ghost_apply_V(ring, vec_prev, k):
    assert k >= 1
    dim = ring.dim
    mask = ring.mask
    prev_len = dim * (1 << (k - 1))
    assert len(vec_prev) == prev_len
    return [(2 * x) & mask for x in vec_prev] + [0] * prev_len


def ghost_poly_q(ring, poly_coeffs, k):
    dim = ring.dim
    total_cols = dim * (1 << k)
    out = [0] * total_cols
    mask = ring.mask
    for h in range(k + 1):
        off_q = 0 if h == 0 else (1 << (h - 1))
        for deg, c in enumerate(poly_coeffs):
            if c:
                pos, sign = q_power_mod_phi(h, deg)
                idx = (off_q + pos) * dim
                out[idx] = (out[idx] + sign * c) & mask
    return out


def build_two_Mk_howell(ring, k):
    """Build exact Howell basis of 2 M_k(C) inside prod_{h=0}^k (C tensor O_h) mod 2^{k+1}."""
    assert ring.m == k + 1
    ncols = ring.dim * (1 << k)
    hw = HowellMod2k(ncols, k + 1)
    basis_elems = [ring.basis_elem(a, b) for b in range(ring.e) for a in range(ring.f)]
    for i in range(k + 1):
        v_shift = k + 1 - i
        for elem in basis_elems:
            for q_exp in range(phi2(i)):
                hw.add_row(ghost_vec_tau(ring, elem, i, k, q_exp=q_exp, v_shift=v_shift))
    old = hw.length()
    expected_old = ring.e * ring.f * ((k - 1) * (1 << k) + 1)
    assert old == expected_old, (old, expected_old)
    return hw, old


def compute_Lk(g_tail, e, u_coeffs, k):
    ring = EisensteinRing(g_tail, e, u_coeffs, k + 1)
    hw, old = build_two_Mk_howell(ring, k)
    basis_elems = [ring.basis_elem(a, b) for b in range(e) for a in range(ring.f)]
    for elem in basis_elems:
        for q_exp in range(1 << k):
            hw.add_row(ghost_vec_tau(ring, elem, k + 1, k, q_exp=q_exp, v_shift=0))
    return hw.length() - old


def compute_degree_filtration_deficits(g_tail, e, u_coeffs, k):
    """Verify rounds/104/Degree.md:30-39 V-filtration graded pieces D_{k+1, h} for 0 <= h <= k.

    Filters I_k = (F M_{k+1} + 2 M_k) / 2 M_k by F_h = (I_k cap (V^(k-h) M_h + 2 M_k) / 2 M_k),
    using exact dimension formula dim(A cap B) = dim(A) + dim(B) - dim(A + B) inside M_k / 2 M_k!
    Returns list of graded dimensions dim_{F_2}(D_{k+1, h}) for h = 0..k.
    """
    ring = EisensteinRing(g_tail, e, u_coeffs, k + 1)
    hw_2mk, old = build_two_Mk_howell(ring, k)
    basis_elems = [ring.basis_elem(a, b) for b in range(e) for a in range(ring.f)]

    # Build I_k = (F M_{k+1} + 2 M_k) / 2 M_k
    hw_ik = hw_2mk.clone()
    for elem in basis_elems:
        for q_exp in range(1 << k):
            hw_ik.add_row(ghost_vec_tau(ring, elem, k + 1, k, q_exp=q_exp, v_shift=0))
    Lk = hw_ik.length() - old

    # For each h = 0..k, compute dim(I_k cap V^(k-h) M_h mod 2 M_k)
    # Note dim((V^(k-h) M_h + 2 M_k) / 2 M_k) == e * f * 2^h (by V-injectivity mod 2).
    cum_dims = []
    for h in range(k + 1):
        hw_vh = hw_2mk.clone()
        hw_sum = hw_ik.clone()
        for i in range(h + 1):
            v_shift = k - i
            for elem in basis_elems:
                for q_exp in range(phi2(i)):
                    row = ghost_vec_tau(ring, elem, i, k, q_exp=q_exp, v_shift=v_shift)
                    hw_vh.add_row(row)
                    hw_sum.add_row(row)
        dim_vh = hw_vh.length() - old
        assert dim_vh == e * ring.f * (1 << h)
        dim_sum = hw_sum.length() - old
        dim_inter = Lk + dim_vh - dim_sum
        cum_dims.append(dim_inter)
    assert cum_dims[-1] == Lk
    graded = [cum_dims[0]] + [cum_dims[h] - cum_dims[h - 1] for h in range(1, k + 1)]
    return graded, Lk


# ---------------------------------------------------------------------------
# Exact prime-base unit z_k in R_{k-1} = Z_2[q] / (q^{2^{k-1}} - 1)
# ---------------------------------------------------------------------------

def solve_zk_in_R(k):
    """Solve V(z_k) = tau_k(2) - 2 in R_{k-1} = Z_2[q]/(q^{2^{k-1}} - 1)."""
    assert k >= 1
    deg = 1 << (k - 1)
    targets = [(1 << ((1 << (k - h)) - 1)) - 1 for h in range(k)]
    coeffs = []
    for r in range(deg):
        num = targets[0]
        for h in range(1, k):
            half = 1 << (h - 1)
            full = 1 << h
            if r % full == 0:
                num += half * targets[h]
            elif r % half == 0:
                num -= half * targets[h]
        assert num % deg == 0
        coeffs.append(num // deg)
    for h in range(k):
        rk = phi2(h)
        acc = [0] * rk
        for r, c in enumerate(coeffs):
            pos, sign = q_power_mod_phi(h, r)
            acc[pos] += sign * c
        assert acc == [targets[h]] + [0] * (rk - 1)
    assert targets[k - 1] == 1
    return coeffs


def invert_in_R_mod2m(poly, deg, m):
    """Invert a unit polynomial in (Z/2^m Z)[q] / (q^deg - 1) via Hensel lifting."""
    assert deg >= 1 and (deg & (deg - 1)) == 0
    assert sum(poly) % 2 == 1
    mod = 1 << m

    def r_mul(a, b, md):
        out = [0] * deg
        for i, x in enumerate(a):
            if x:
                for j, y in enumerate(b):
                    if y:
                        out[(i + j) % deg] += x * y
        return [v % md for v in out]

    inv = [1] + [0] * (deg - 1)
    base = [x & 1 for x in poly]
    exp = deg - 1
    while exp:
        if exp & 1:
            inv = r_mul(inv, base, 2)
        base = r_mul(base, base, 2)
        exp >>= 1
    assert r_mul(poly, inv, 2) == [1] + [0] * (deg - 1)

    prec = 2
    while prec < mod:
        nxt = min(prec * prec, mod)
        prod = r_mul(poly, inv, nxt)
        two_minus = [(2 - prod[0]) % nxt] + [(-v) % nxt for v in prod[1:]]
        inv = r_mul(inv, two_minus, nxt)
        prec = nxt
    assert r_mul(poly, inv, mod) == [1] + [0] * (deg - 1)
    return inv


# ---------------------------------------------------------------------------
# Suite 1: Unit z_k, V-cancellation, V-injectivity mod 2, exact kernel equality,
#          and Degree.md V-filtration graded pieces
# ---------------------------------------------------------------------------

def run_suite_1():
    checks = 0
    # 1A: Exact z_k in R_{k-1}^x for k = 1..6, plus exact theorem z_k == q^(2^(k-2)) mod 2 (k >= 2)
    for k in range(1, 7):
        deg = 1 << (k - 1)
        zk = solve_zk_in_R(k)
        assert sum(zk) % 2 == 1
        zk_inv = invert_in_R_mod2m(zk, deg, k + 3)
        assert len(zk_inv) == deg
        expected_mod2 = [1] if k == 1 else [int(i == (1 << (k - 2))) for i in range(deg)]
        assert [c & 1 for c in zk] == expected_mod2
        # Verify z_k^2 == 1 mod 2 R_{k-1}
        sq_mod2 = [0] * deg
        for i, x in enumerate(zk):
            if x & 1:
                for j, y in enumerate(zk):
                    if y & 1:
                        sq_mod2[(i + j) % deg] ^= 1
        assert sq_mod2 == [1] + [0] * (deg - 1)
        if k <= 4:
            ring_z2 = EisensteinRing([0], 1, [(1,)], k + 3)
            tau_2 = ghost_vec_tau(ring_z2, (2,), k, k)
            two_vec = ghost_poly_q(ring_z2, [2], k)
            lhs = [(a - b) & ring_z2.mask for a, b in zip(tau_2, two_vec)]
            rhs = ghost_apply_V(ring_z2, ghost_poly_q(ring_z2, zk, k - 1), k)
            assert lhs == rhs
        checks += 1

    # 1B: Nonrational Eisenstein rings: V-identities, V-injectivity mod 2,
    #     gamma_k additivity mod 2M_{k-1}, exact ker(top_k|_{I_k}) == V(gamma_k(S[q])),
    #     and Degree.md graded pieces D_{k+1, h}
    suite1_rings = [
        ("f1_e3_tame", (0,), 3, [(1,), (0,), (1,)], 3),
        ("f1_e4_wild_d4", (0,), 4, [(1,), (1,), (0,), (0,)], 3),
        ("f1_e4_wild_d11", (0,), 4, [(1,), (0,), (0,), (0,)], 3),
        ("f2_e2_nonrat_d2", (1, 1), 2, [(0, 1), (1, 1)], 2),
        ("f2_e2_nonrat_d3", (1, 1), 2, [(1, 1), (2, 0)], 2),
        ("f2_e3_nonrat_tame", (1, 1), 3, [(0, 1), (1, 0), (1, 1)], 2),
        ("f2_e4_nonrat_d4", (1, 1), 4, [(0, 1), (0, 1), (1, 1), (0, 0)], 2),
        ("f2_e4_nonrat_d6", (1, 1), 4, [(1, 1), (2, 0), (0, 1), (1, 1)], 2),
        ("f2_e6_nonrat_d8", (1, 1), 6, [(0, 1), (0, 0), (1, 1), (0, 1), (0, 0), (1, 0)], 2),
        ("f3_e2_nonrat_d2", (1, 1, 0), 2, [(0, 1, 1), (0, 0, 1)], 2),
        ("f3_e4_nonrat_d6", (1, 1, 0), 4, [(0, 1, 0), (0, 2, 0), (1, 0, 1), (0, 1, 1)], 2),
    ]

    for label, g_tail, e, u_coeffs, max_k in suite1_rings:
        f = len(g_tail)
        c = (e + 1) // 2
        d = EisensteinRing(g_tail, e, u_coeffs, 2).different_formula()
        for k in range(1, max_k + 1):
            m = k + 1
            ring = EisensteinRing(g_tail, e, u_coeffs, m)
            ring_hi = EisensteinRing(g_tail, e, u_coeffs, k + 2)
            zk = solve_zk_in_R(k)
            zk_vec_hi = ghost_poly_q(ring_hi, zk, k - 1)
            phi_2k_poly = [1] + [0] * ((1 << (k - 1)) - 1) + [1]
            phi_2k_hi = ghost_poly_q(ring_hi, phi_2k_poly, k)

            # (i) Exact ghost identities for all 0 <= b < e (mod 2^(k+2))
            pi_pows_hi = [ring_hi.one]
            for _ in range(1, 2 * e):
                pi_pows_hi.append(ring_hi.mul_by_pi(pi_pows_hi[-1]))
            for b in range(e):
                if 2 * b < e:
                    lhs = ghost_mul(ring_hi, phi_2k_hi, ghost_vec_tau(ring_hi, pi_pows_hi[2 * b], k, k), k)
                    rhs = ghost_apply_V(ring_hi, ghost_vec_tau(ring_hi, ring_hi.pow(pi_pows_hi[2 * b], 2), k - 1, k - 1), k)
                    assert lhs == rhs
                else:
                    y = ring_hi.mul(ring_hi.u_elem, pi_pows_hi[2 * b - e])
                    two_y = ring_hi.scale_int(2, y)
                    assert two_y == pi_pows_hi[2 * b]
                    lhs = ghost_vec_tau(ring_hi, two_y, k, k)
                    t1 = [(2 * v) & ring_hi.mask for v in ghost_vec_tau(ring_hi, y, k, k)]
                    t2 = ghost_apply_V(
                        ring_hi,
                        ghost_mul(ring_hi, zk_vec_hi, ghost_vec_tau(ring_hi, ring_hi.mul(y, y), k - 1, k - 1), k - 1),
                        k,
                    )
                    rhs = [(a + b2) & ring_hi.mask for a, b2 in zip(t1, t2)]
                    assert lhs == rhs
                checks += 1

            # (ii) Exact semilinearity of V
            alpha_u = (0, 1) + (0,) * (f - 2) if f >= 2 else (1,)
            w_prev = ghost_vec_tau(ring_hi, ring_hi.pi, k - 1, k - 1, q_exp=1 if k >= 2 else 0)
            lhs_semi = ghost_mul(ring_hi, ghost_vec_tilde_tau(ring_hi, alpha_u, k), ghost_apply_V(ring_hi, w_prev, k), k)
            rhs_semi = ghost_apply_V(
                ring_hi,
                ghost_mul(ring_hi, ghost_vec_tilde_tau(ring_hi, ring_hi.phi_u(alpha_u, 1), k - 1), w_prev, k - 1),
                k,
            )
            assert lhs_semi == rhs_semi
            checks += 1

            # (iii) Direct V-injectivity mod 2
            hw_2mk, old_k = build_two_Mk_howell(ring, k)
            hw_v = hw_2mk.clone()
            basis_elems = [ring.basis_elem(a, b) for b in range(e) for a in range(f)]
            for i in range(k):
                for elem in basis_elems:
                    for q_exp in range(phi2(i)):
                        hw_v.add_row(ghost_vec_tau(ring, elem, i, k, q_exp=q_exp, v_shift=k - i))
            assert hw_v.length() - old_k == e * f * (1 << (k - 1))
            checks += 1

            # (iv) Exact additivity of gamma_k mod 2 M_{k-1}(C) on nonrational sums & u-expansions
            ring_prev = EisensteinRing(g_tail, e, u_coeffs, k)
            hw_2mk_prev, _ = build_two_Mk_howell(ring_prev, k - 1)
            x_test = ring_prev.from_u(alpha_u)
            y_test = ring_prev.pi
            xy_sum = ring_prev.add(x_test, y_test)
            g_sum = ghost_vec_tau(ring_prev, ring_prev.mul(xy_sum, xy_sum), k - 1, k - 1)
            g_x = ghost_vec_tau(ring_prev, ring_prev.mul(x_test, x_test), k - 1, k - 1)
            g_y = ghost_vec_tau(ring_prev, ring_prev.mul(y_test, y_test), k - 1, k - 1)
            diff_add = [(a - b1 - b2) & ring_prev.mask for a, b1, b2 in zip(g_sum, g_x, g_y)]
            assert hw_2mk_prev.contains(diff_add)

            y_hi = ring_prev.mul(ring_prev.u_elem, ring_prev.pow(ring_prev.pi, 2 * c - e))
            g_yhi = ghost_vec_tau(ring_prev, ring_prev.mul(y_hi, y_hi), k - 1, k - 1)
            g_exp = [0] * (ring_prev.dim * (1 << (k - 1)))
            for b in range(e):
                cb = y_hi[b * f:(b + 1) * f]
                if any(cb):
                    term = ghost_mul(
                        ring_prev,
                        ghost_vec_tilde_tau(ring_prev, ring_prev.phi_u(cb, 1), k - 1),
                        ghost_vec_tau(ring_prev, ring_prev.pow(ring_prev.pi, 2 * b), k - 1, k - 1),
                        k - 1,
                    )
                    g_exp = [(a + b1) & ring_prev.mask for a, b1 in zip(g_exp, term)]
            diff_u = [(a - b1) & ring_prev.mask for a, b1 in zip(g_yhi, g_exp)]
            assert hw_2mk_prev.contains(diff_u)
            checks += 2

            # (v) Exact kernel equality: ker(top_k|_{I_k}) == V(gamma_k(S[q]))
            hw_ik = hw_2mk.clone()
            for elem in basis_elems:
                for q_exp in range(1 << k):
                    hw_ik.add_row(ghost_vec_tau(ring, elem, k + 1, k, q_exp=q_exp, v_shift=0))
            Lk = hw_ik.length() - old_k

            hw_v_s = hw_2mk.clone()
            pi_pows_k = [ring.one]
            for _ in range(1, 2 * e):
                pi_pows_k.append(ring.mul_by_pi(pi_pows_k[-1]))
            for b in range(e):
                s_base = pi_pows_k[2 * b] if 2 * b < e else ring.mul(ring.u_elem, pi_pows_k[2 * b - e])
                for a in range(f):
                    au = tuple(int(i == a) for i in range(f))
                    s_elem = ring.mul_u_scalar(au, s_base)
                    s_sq = ring.mul(s_elem, s_elem)
                    for q_exp in range(1 << (k - 1)):
                        v_img = ghost_apply_V(ring, ghost_vec_tau(ring, s_sq, k - 1, k - 1, q_exp=q_exp), k)
                        assert hw_ik.contains(v_img)
                        hw_v_s.add_row(v_img)
            ker_dim_from_S = hw_v_s.length() - old_k
            assert Lk - f * c * phi2(k) == ker_dim_from_S
            checks += 1

            # (vi) Degree.md:30-39 V-filtration graded pieces D_{k+1, h}
            graded, Lk_chk = compute_degree_filtration_deficits(g_tail, e, u_coeffs, k)
            assert Lk_chk == Lk
            b_sum = 0
            for h_idx, dim_dh in enumerate(graded):
                assert dim_dh % f == 0
                norm_dim = dim_dh // f
                # (U/2) tensor O_h subset D_{k+1, h} subset span(1, pi^2, ..., pi^(2c-2)) tensor O_h
                assert phi2(h_idx) <= norm_dim <= c * phi2(h_idx)
                b_sum += c * phi2(h_idx) - norm_dim
            assert b_sum == c * (1 << k) - Lk // f
            assert 2 * b_sum <= (2 * c - 2 * e + d) * (1 << k)
            checks += 1

    return checks


# ---------------------------------------------------------------------------
# Suite 2: Full scalar filtration across all ramification strata & nonrational twists
# ---------------------------------------------------------------------------

def classify_stratum(e, d):
    if e == 1:
        return "unramified"
    if e % 2 == 1:
        return "odd_tame"
    if d == e:
        return "minimal_wild_d_eq_e"
    if 2 * d < 3 * e:
        return "intermediate_wild"
    if 2 * d == 3 * e:
        return "boundary_wild_3e_over_2"
    if d < 2 * e:
        return "deep_wild_lt_2e"
    return "deep_wild_ge_2e"


def audit_scalar_ring(g_tail, e, u_coeffs, max_k, strata_counts):
    f = len(g_tail)
    c = (e + 1) // 2
    ring_meta = EisensteinRing(g_tail, e, u_coeffs, 2)
    d = ring_meta.different_formula()
    d_direct = ring_meta.different_direct()
    assert d == d_direct
    h, _ = ring_meta.span_S_and_intrinsic_check()
    s = ring_meta.least_odd_unit_s()

    if e % 2 == 1:
        assert h == 0 and d == e - 1
    else:
        if s is None:
            assert h == e // 2
        else:
            assert h == (s - 1) // 2
        if 2 * d < 3 * e:
            assert s is not None and d == e + s - 1 and 2 * h == d - e

    stratum = classify_stratum(e, d)
    strata_counts[stratum] = strata_counts.get(stratum, 0) + 1

    Ls = []
    checks = 0
    for k in range(max_k + 1):
        Lk = compute_Lk(g_tail, e, u_coeffs, k)
        Ls.append(Lk)
        if k == 0:
            assert Lk == f * c
        else:
            prev = Ls[k - 1]
            deficit = f * c * phi2(k) + prev - Lk
            assert 0 <= deficit <= f * h * (1 << (k - 1))
            assert Lk >= f * (c + 1) * (1 << (k - 1))
            if k == 1 and e % 2 == 0 and s is not None and 2 * s <= e + 2:
                assert Lk == f * (2 * c - h)

        assert Lk <= f * c * (1 << k)
        rhs = f * (2 * e - d) * (1 << k)
        assert 2 * Lk >= rhs
        if e < d and 2 * d < 3 * e:
            assert 2 * Lk >= rhs + f * (d - e)
        is_sharp_class = (e % 2 == 1) or (d == e)
        assert (2 * Lk == rhs) == is_sharp_class
        if is_sharp_class:
            assert Lk == f * c * (1 << k)
        checks += 1

    return checks, Ls, d, h


def run_suite_2():
    strata_counts = {}
    total_rings = 0
    total_checks = 0

    # 2A: Rational base f = 1, all 45 odd-bit patterns for e = 1..8 (exact match to rounds/103/check.py)
    for e in range(1, 9):
        for bits in product((0, 1), repeat=e // 2):
            u = [(1,)] + [(0,)] * (e - 1)
            for idx, bit in enumerate(bits):
                u[2 * idx + 1] = (bit,)
            c_cnt, Ls, d, _ = audit_scalar_ring((0,), e, u, 3, strata_counts)
            total_rings += 1
            total_checks += c_cnt
            if (e, [x[0] for x in u]) == (4, [1, 0, 0, 0]):
                assert (d, Ls) == (11, [2, 3, 6, 12])
            if (e, [x[0] for x in u]) == (4, [1, 1, 0, 0]):
                assert (d, Ls) == (4, [2, 4, 8, 16])
            if (e, [x[0] for x in u]) == (6, [1, 0, 0, 1, 0, 0]):
                assert (d, Ls) == (8, [3, 5, 10, 20])
            if (e, [x[0] for x in u]) == (8, [1, 0, 0, 1, 0, 0, 0, 0]):
                assert (d, Ls) == (10, [4, 7, 14, 27])
            if (e, [x[0] for x in u]) == (8, [1, 0, 0, 0, 0, 1, 0, 0]):
                assert (d, Ls) == (12, [4, 6, 12, 24])
            if (e, [x[0] for x in u]) == (8, [1, 0, 0, 0, 0, 0, 0, 0]):
                assert (d, Ls) == (31, [4, 6, 11, 22])

    # 2B: Rational base f = 1 with general coefficients (non-1 u_0, even u_{2m}, higher 2-adic vals)
    extra_f1 = [
        (2, [(3,), (2,)]),
        (2, [(5,), (3,)]),
        (4, [(3,), (2,), (1,), (0,)]),
        (4, [(3,), (0,), (1,), (0,)]),
        (4, [(5,), (0,), (3,), (3,)]),
        (4, [(7,), (4,), (2,), (2,)]),
        (6, [(3,), (2,), (1,), (0,), (1,), (0,)]),
        (6, [(5,), (0,), (1,), (3,), (1,), (1,)]),
        (6, [(3,), (0,), (1,), (0,), (0,), (3,)]),
        (8, [(3,), (0,), (1,), (3,), (1,), (0,), (1,), (0,)]),
        (8, [(5,), (2,), (1,), (2,), (1,), (0,), (1,), (0,)]),
        (8, [(3,), (0,), (1,), (0,), (0,), (0,), (0,), (0,)]),
    ]
    for e, u in extra_f1:
        c_cnt, _, _, _ = audit_scalar_ring((0,), e, u, 3, strata_counts)
        total_rings += 1
        total_checks += c_cnt

    # 2C: Nonrational Eisenstein coefficients over U = Z_2[t]/(g(t)) for f = 2, 3, 4 (including k = 3 at f = 2, e = 4!)
    nonrat_cases = [
        # f = 2, g(t) = t^2 + t + 1
        ((1, 1), 1, [(0, 1)], 3),
        ((1, 1), 2, [(0, 1), (1, 1)], 3),
        ((1, 1), 2, [(1, 1), (2, 2)], 3),
        ((1, 1), 3, [(0, 1), (1, 1), (0, 1)], 3),
        ((1, 1), 4, [(0, 1), (1, 1), (0, 1), (1, 0)], 3),
        ((1, 1), 4, [(1, 1), (0, 2), (1, 1), (0, 1)], 3),
        ((1, 1), 4, [(0, 1), (0, 2), (1, 1), (2, 0)], 3),
        ((1, 1), 4, [(0, 1), (0, 0), (0, 1), (0, 0)], 3),
        ((1, 1), 4, [(1, 1), (0, 0), (0, 0), (0, 0)], 3),
        ((1, 1), 5, [(0, 1), (1, 1), (0, 1), (1, 0), (1, 1)], 2),
        ((1, 1), 6, [(0, 1), (0, 1), (1, 1), (0, 0), (0, 1), (1, 0)], 2),
        ((1, 1), 6, [(1, 1), (0, 2), (0, 1), (1, 1), (1, 0), (0, 1)], 2),
        ((1, 1), 6, [(0, 1), (2, 0), (1, 1), (0, 2), (0, 1), (0, 1)], 2),
        ((1, 1), 6, [(0, 1), (0, 0), (0, 1), (0, 0), (1, 1), (0, 0)], 2),
        ((1, 1), 8, [(0, 1), (0, 0), (1, 1), (0, 1), (0, 0), (1, 1), (0, 1), (0, 0)], 2),
        ((1, 1), 8, [(1, 1), (0, 2), (0, 1), (0, 0), (1, 0), (0, 1), (0, 0), (1, 1)], 2),
        ((1, 1), 8, [(0, 1), (0, 2), (0, 1), (0, 0), (0, 0), (0, 0), (0, 0), (0, 1)], 2),
        ((1, 1), 8, [(0, 1), (0, 2), (1, 1), (0, 0), (0, 0), (0, 0), (0, 0), (0, 0)], 2),
        # f = 3, g(t) = t^3 + t + 1
        ((1, 1, 0), 1, [(0, 1, 1)], 2),
        ((1, 1, 0), 2, [(0, 1, 0), (0, 0, 1)], 2),
        ((1, 1, 0), 2, [(0, 1, 1), (0, 2, 0)], 2),
        ((1, 1, 0), 3, [(0, 0, 1), (0, 1, 0), (1, 0, 1)], 2),
        ((1, 1, 0), 4, [(0, 1, 1), (0, 0, 1), (0, 1, 0), (1, 1, 1)], 2),
        ((1, 1, 0), 4, [(0, 1, 0), (2, 0, 2), (0, 1, 1), (0, 0, 1)], 2),
        ((1, 1, 0), 4, [(1, 0, 1), (0, 0, 2), (0, 1, 0), (0, 0, 0)], 2),
        ((1, 1, 0), 6, [(0, 1, 1), (0, 2, 0), (0, 0, 1), (1, 0, 1), (0, 1, 0), (0, 0, 0)], 2),
        # f = 4, g(t) = t^4 + t + 1 AND g(t) = Phi_5(t)
        ((1, 1, 0, 0), 2, [(0, 1, 0, 1), (0, 0, 1, 1)], 2),
        ((1, 1, 0, 0), 2, [(0, 0, 1, 0), (0, 2, 0, 2)], 2),
        ((1, 1, 0, 0), 3, [(0, 1, 1, 0), (0, 0, 1, 0), (1, 0, 0, 1)], 2),
        ((1, 1, 0, 0), 4, [(0, 1, 0, 0), (0, 0, 0, 1), (0, 1, 0, 1), (0, 0, 0, 0)], 2),
        ((1, 1, 0, 0), 4, [(0, 1, 1, 0), (0, 0, 0, 2), (0, 1, 0, 0), (0, 0, 1, 0)], 2),
        ((1, 1, 1, 1), 2, [(0, 1, 0, 0), (0, 0, 1, 0)], 2),
        ((1, 1, 1, 1), 4, [(0, 0, 1, 0), (0, 2, 0, 0), (0, 0, 0, 1), (0, 0, 0, 0)], 2),
    ]
    for g_tail, e, u, max_k in nonrat_cases:
        c_cnt, _, _, _ = audit_scalar_ring(g_tail, e, u, max_k, strata_counts)
        total_rings += 1
        total_checks += c_cnt

    # 2D: Uniformizer-invariance checks: pi' = pi * (w_0 + w_1 pi + ...) in nonrational rings
    unif_tests = [
        ((1, 1), 4, [(0, 1), (0, 2), (1, 1), (0, 1)], [(1, 1), (0, 1)]),   # d=6, nonrat twist
        ((1, 1), 4, [(0, 1), (0, 0), (0, 0), (0, 0)], [(0, 1), (1, 0)]),   # d=11 radical -> non-radical poly!
        ((1, 1), 6, [(1, 1), (0, 2), (0, 1), (1, 1), (1, 0), (0, 1)], [(0, 1), (1, 1)]),  # d=8 intermediate
    ]
    unif_checks = 0
    for g_tail, e, u_orig, w_mult in unif_tests:
        u_new = change_uniformizer_eisenstein(g_tail, e, u_orig, w_mult, 6)
        assert u_new != u_orig  # genuinely changed Eisenstein polynomial
        r_old = EisensteinRing(g_tail, e, u_orig, 6)
        r_new = EisensteinRing(g_tail, e, u_new, 6)
        assert r_old.different_formula() == r_new.different_formula()
        h_old, _ = r_old.span_S_and_intrinsic_check()
        h_new, _ = r_new.span_S_and_intrinsic_check()
        assert h_old == h_new
        for k in range(3):
            assert compute_Lk(g_tail, e, u_orig, k) == compute_Lk(g_tail, e, u_new, k)
            unif_checks += 1

    return total_rings, total_checks, unif_checks, strata_counts


# ---------------------------------------------------------------------------
# Suite 3: Direct projected plane E_j(K) vs r * sum_{k<j} L_k (with residue jumps & r>=1)
# ---------------------------------------------------------------------------

def direct_plane_Ej(g_tail, e, u_coeffs, j, chart_A):
    """Directly compute E_j(K) for plane L = im([I_r; A]) in C^n by projecting M_j(C)^n via Pi = [-A, I_m]."""
    m_rows = len(chart_A)
    r_cols = len(chart_A[0])
    n = m_rows + r_cols
    ring = EisensteinRing(g_tail, e, u_coeffs, j)
    f = ring.f
    dim = ring.dim
    mask = ring.mask

    zero_u = (0,) * f
    one_u = (1,) + (0,) * (f - 1)
    pi_mat = []
    for row_idx in range(m_rows):
        row_u = [tuple((-x) & mask for x in chart_A[row_idx][s]) for s in range(r_cols)]
        row_u += [one_u if t == row_idx else zero_u for t in range(m_rows)]
        pi_mat.append(row_u)

    ncols = m_rows * dim * (1 << j)
    hw = HowellMod2k(ncols, j)
    basis_elems = [ring.basis_elem(a, b) for b in range(e) for a in range(f)]

    for i in range(j + 1):
        v_shift = j - i
        scale = 1 << v_shift
        for elem in basis_elems:
            pows = [None] * (i + 1)
            cur = elem
            pows[i] = cur
            for h in range(i - 1, -1, -1):
                cur = ring.mul(cur, cur)
                pows[h] = cur
            for s in range(n):
                proj_th = []
                for t in range(m_rows):
                    coeff_u = pi_mat[t][s]
                    if any(coeff_u):
                        proj_th.append((t, [ring.mul_u_scalar(coeff_u, pows[h]) for h in range(i + 1)]))
                if not proj_th:
                    continue
                for q_exp in range(phi2(i)):
                    row_vec = [0] * ncols
                    for h in range(i + 1):
                        off_q = 0 if h == 0 else (1 << (h - 1))
                        pos, sign = q_power_mod_phi(h, q_exp)
                        c_sc = (sign * scale) & mask
                        q_block = (off_q + pos) * (m_rows * dim)
                        for t, gh_list in proj_th:
                            dst = q_block + t * dim
                            gh = gh_list[h]
                            for idx, val in enumerate(gh):
                                if val:
                                    row_vec[dst + idx] = (row_vec[dst + idx] + c_sc * val) & mask
                    hw.add_row(row_vec)

    full = ncols
    return e * f * m_rows * ((1 << j) - 1) - j * full + hw.length()


def residual_orbit_dim(g_tail, chart_A, j):
    """Exact kappa_0-dimension of sum_{a=0}^j phi^{-a}(W_bar) in kappa_0^n for L = im([I_r; A])."""
    f = len(g_tail)
    m_rows = len(chart_A)
    r_cols = len(chart_A[0])
    ring2 = EisensteinRing(g_tail, 1, [(1,)], 2)
    one_u = (1,) + (0,) * (f - 1)
    zero_u = (0,) * f

    cols = []
    for s in range(r_cols):
        col = [one_u if t == s else zero_u for t in range(r_cols)]
        col += [tuple(x & 1 for x in chart_A[t][s]) for t in range(m_rows)]
        cols.append(col)

    f2_rows = []
    for a in range(j + 1):
        steps = (f - (a % f)) % f
        for col in cols:
            twisted_col = [ring2.phi_u(entry, steps) for entry in col]
            for b in range(f):
                beta = tuple(int(i == b) for i in range(f))
                vec = []
                for entry in twisted_col:
                    vec.extend(ring2.u_mul(beta, entry))
                f2_rows.append([x & 1 for x in vec])
    rk_f2 = f2_rank(f2_rows)
    assert rk_f2 % f == 0
    return rk_f2 // f


def lift_embedding_f2_to_f4(g_f4, m):
    """Lift a root of t_0^2 + t_0 + 1 = 0 into U = Z_2[t]/(g_f4(t)) mod 2^m."""
    f = len(g_f4)
    assert f == 4
    root2 = None
    for bits in range(1, 1 << f):
        cand = tuple((bits >> i) & 1 for i in range(f))
        sq = poly_mod_g_mul(cand, cand, g_f4, 2)
        val = ((sq[0] + cand[0] + 1) & 1,) + tuple((sq[i] + cand[i]) & 1 for i in range(1, f))
        if val == (0,) * f:
            root2 = cand
            break
    assert root2 is not None
    x = root2
    prec = 2
    mod = 1 << m
    while prec < mod:
        nxt = min(prec * prec, mod)
        sq = poly_mod_g_mul(x, x, g_f4, nxt)
        fx = ((sq[0] + x[0] + 1) % nxt,) + tuple((sq[i] + x[i]) % nxt for i in range(1, f))
        der = ((2 * x[0] + 1) % nxt,) + tuple((2 * x[i]) % nxt for i in range(1, f))
        inv = u_inv_mod(der, g_f4, nxt)
        step = poly_mod_g_mul(fx, inv, g_f4, nxt)
        x = tuple((a - b) % nxt for a, b in zip(x, step))
        prec = nxt
    sq = poly_mod_g_mul(x, x, g_f4, mod)
    chk = ((sq[0] + x[0] + 1) % mod,) + tuple((sq[i] + x[i]) % mod for i in range(1, f))
    assert chk == (0,) * f
    return x


def embed_chart_f2_to_f4(chart_A, zeta3_in_f4, mod):
    out = []
    for row in chart_A:
        new_row = []
        for c0, c1 in row:
            elem = tuple(((c0 if i == 0 else 0) + c1 * zeta3_in_f4[i]) % mod for i in range(4))
            new_row.append(elem)
        out.append(new_row)
    return out


def run_suite_3():
    checks = 0
    g2 = (1, 1)
    g3 = (1, 1, 0)
    g4_prim = (1, 1, 0, 0)
    g4_phi5 = (1, 1, 1, 1)

    chart_f2_r1 = [[(0, 1)]]
    assert residual_orbit_dim(g2, chart_f2_r1, 1) == 2

    chart_f2_r2 = [
        [(0, 1), (0, 0)],
        [(0, 0), (0, 1)],
    ]
    assert residual_orbit_dim(g2, chart_f2_r2, 1) == 4

    zeta3_f4 = lift_embedding_f2_to_f4(g4_prim, 6)
    chart_f2_r1_in_f4 = embed_chart_f2_to_f4(chart_f2_r1, zeta3_f4, 64)
    assert residual_orbit_dim(g4_prim, chart_f2_r1_in_f4, 1) == 2

    plane_tests = [
        ("f2_r1_j1_e1_unram", g2, chart_f2_r1, g2, chart_f2_r1, 1, [(0, 1)], 1),
        ("f2_r1_j1_e2_d2", g2, chart_f2_r1, g2, chart_f2_r1, 2, [(0, 1), (1, 1)], 1),
        ("f2_r1_j1_e2_d3", g2, chart_f2_r1, g2, chart_f2_r1, 2, [(1, 1), (2, 0)], 1),
        ("f2_r1_j1_e3_tame", g2, chart_f2_r1, g2, chart_f2_r1, 3, [(0, 1), (1, 0), (1, 1)], 1),
        ("f2_r1_j1_e4_d4", g2, chart_f2_r1, g2, chart_f2_r1, 4, [(0, 1), (1, 1), (0, 1), (0, 0)], 1),
        ("f2_r1_j1_e4_d6", g2, chart_f2_r1, g2, chart_f2_r1, 4, [(0, 1), (0, 2), (1, 1), (0, 1)], 1),
        ("f2_r1_j1_e4_d11", g2, chart_f2_r1, g2, chart_f2_r1, 4, [(1, 1), (0, 0), (0, 0), (0, 0)], 1),
        ("f2_r2_j1_e2_d2", g2, chart_f2_r2, g2, chart_f2_r2, 2, [(0, 1), (1, 1)], 1),
        ("f2_r2_j1_e3_tame", g2, chart_f2_r2, g2, chart_f2_r2, 3, [(1, 1), (0, 1), (1, 0)], 1),
        ("f2_r2_j1_e4_d6", g2, chart_f2_r2, g2, chart_f2_r2, 4, [(0, 1), (0, 0), (1, 1), (1, 1)], 1),
        ("f2_to_f4_r1_j1_e1", g2, chart_f2_r1, g4_prim, chart_f2_r1_in_f4, 1, [(0, 1, 0, 1)], 1),
        ("f2_to_f4_r1_j1_e2_d2", g2, chart_f2_r1, g4_prim, chart_f2_r1_in_f4, 2, [(0, 1, 0, 1), (0, 0, 1, 1)], 1),
        ("f2_to_f4_r1_j1_e2_d3", g2, chart_f2_r1, g4_prim, chart_f2_r1_in_f4, 2, [(0, 1, 1, 0), (0, 2, 0, 0)], 1),
        ("f2_to_f4_r1_j1_e3_tame", g2, chart_f2_r1, g4_prim, chart_f2_r1_in_f4, 3, [(0, 0, 1, 0), (1, 0, 0, 1), (0, 1, 0, 0)], 1),
    ]

    chart_f3_r1 = [
        [(0, 1, 0)],
        [(0, 0, 1)],
    ]
    assert residual_orbit_dim(g3, chart_f3_r1, 2) == 3
    plane_tests.extend([
        ("f3_r1_j2_e1_unram", g3, chart_f3_r1, g3, chart_f3_r1, 1, [(0, 1, 1)], 2),
        ("f3_r1_j2_e2_d2", g3, chart_f3_r1, g3, chart_f3_r1, 2, [(0, 1, 0), (0, 0, 1)], 2),
        ("f3_r1_j2_e2_d3", g3, chart_f3_r1, g3, chart_f3_r1, 2, [(0, 1, 1), (0, 2, 0)], 2),
        ("f3_r1_j2_e3_tame", g3, chart_f3_r1, g3, chart_f3_r1, 3, [(0, 0, 1), (0, 1, 0), (1, 0, 1)], 2),
        ("f3_r1_j2_e4_d4", g3, chart_f3_r1, g3, chart_f3_r1, 4, [(0, 1, 1), (0, 0, 1), (0, 1, 0), (0, 0, 0)], 2),
        ("f3_r1_j2_e4_d6", g3, chart_f3_r1, g3, chart_f3_r1, 4, [(0, 1, 0), (2, 0, 0), (0, 1, 1), (0, 0, 1)], 2),
        ("f3_r1_j2_e4_d11", g3, chart_f3_r1, g3, chart_f3_r1, 4, [(0, 1, 1), (0, 0, 0), (0, 0, 0), (0, 0, 0)], 2),
    ])

    chart_f4_r1 = [
        [(0, 1, 0, 0)],
        [(0, 0, 1, 0)],
        [(0, 0, 0, 1)],
    ]
    assert residual_orbit_dim(g4_phi5, chart_f4_r1, 2) == 3
    plane_tests.extend([
        ("f4_phi5_r1_j2_e2_d2_nonrat", g4_phi5, chart_f4_r1, g4_phi5, chart_f4_r1, 2, [(0, 1, 0, 0), (0, 0, 1, 0)], 2),
        ("f4_phi5_r1_j2_e2_d3_nonrat", g4_phi5, chart_f4_r1, g4_phi5, chart_f4_r1, 2, [(0, 0, 1, 0), (0, 2, 0, 0)], 2),
        ("f4_phi5_r1_j2_e3_tame_nonrat", g4_phi5, chart_f4_r1, g4_phi5, chart_f4_r1, 3, [(0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1)], 2),
    ])

    for label, g_base, chart_base, g_up, chart_up, e, u_coeffs, j in plane_tests:
        f0 = len(g_base)
        f = len(g_up)
        r = len(chart_up[0])
        assert residual_orbit_dim(g_base, chart_base, j) == (j + 1) * r
        Ej_base = direct_plane_Ej(g_base, 1, [(1,) + (0,) * (f0 - 1)], j, chart_base)
        base_norm = Fraction(Ej_base, f0 * (1 << j))
        assert base_norm == Fraction(r * ((1 << j) - 1), 1 << j)
        Ej_up = direct_plane_Ej(g_up, e, u_coeffs, j, chart_up)
        Ls = [compute_Lk(g_up, e, u_coeffs, k) for k in range(j)]
        assert Ej_up == r * sum(Ls)
        d = EisensteinRing(g_up, e, u_coeffs, 2).different_formula()
        up_norm = Fraction(Ej_up, e * f * (1 << j))
        decrease = base_norm - up_norm
        bound = Fraction(r * ((1 << j) - 1) * d, 2 * e * (1 << j))
        disc_charge = Fraction(r * d, 2 * e)
        assert 0 <= decrease <= bound
        is_sharp = (e % 2 == 1) or (d == e)
        assert (decrease == bound) == is_sharp
        if e >= 2:
            assert decrease < disc_charge
        else:
            assert decrease == 0 and disc_charge == 0
        checks += 1

    return checks


# ---------------------------------------------------------------------------
# Suite 4: Substantive mutated failing negative controls
#          CRITICAL: ALL setup assertions placed STRICTLY OUTSIDE try: blocks!
# ---------------------------------------------------------------------------

def run_suite_4():
    nc_caught = 0
    nc_details = []

    # NC-1a: Violated Frobenius independence via f_0 <= j (f_0 = 2, j = 2 => phi^{-2}W == W)
    g2 = (1, 1)
    chart_f2_r1 = [[(0, 1)]]
    orb_dim_1a = residual_orbit_dim(g2, chart_f2_r1, 2)
    assert orb_dim_1a == 2 < 3
    Ej_1a = direct_plane_Ej(g2, 2, [(0, 1), (1, 1)], 2, chart_f2_r1)
    scalar_1a = sum(compute_Lk(g2, 2, [(0, 1), (1, 1)], k) for k in range(2))
    assert Ej_1a != scalar_1a
    caught = False
    try:
        assert Ej_1a == scalar_1a
    except AssertionError:
        caught = True
    assert caught
    nc_caught += 1
    nc_details.append(f"NC-1a(f0<=j): orb_dim={orb_dim_1a}<3, Ej={Ej_1a} != r*sum(Lk)={scalar_1a}")

    # NC-1b: Violated Frobenius independence via rational-reduction plane (f_0 = 4, j = 1, A = 1)
    g4_phi5 = (1, 1, 1, 1)
    chart_rat = [[(1, 0, 0, 0)]]
    orb_dim_1b = residual_orbit_dim(g4_phi5, chart_rat, 1)
    assert orb_dim_1b == 1 < 2
    Ej_1b = direct_plane_Ej(g4_phi5, 2, [(0, 1, 0, 0), (0, 0, 1, 0)], 1, chart_rat)
    scalar_1b = compute_Lk(g4_phi5, 2, [(0, 1, 0, 0), (0, 0, 1, 0)], 0)
    assert Ej_1b == 0 and scalar_1b > 0
    caught = False
    try:
        assert Ej_1b == scalar_1b
    except AssertionError:
        caught = True
    assert caught
    nc_caught += 1
    nc_details.append(f"NC-1b(dep_plane): orb_dim={orb_dim_1b}<2, Ej={Ej_1b} != r*L0={scalar_1b}")

    # NC-2: Dropping unit factor z_2 (falsely replacing z_2 by 1) breaks tau_2(2y) == V(z_2 tau_1(y^2)) mod 2 M_2
    ring2_nc = EisensteinRing((1, 1), 2, [(0, 1), (1, 1)], 3)
    hw_2m2, _ = build_two_Mk_howell(ring2_nc, 2)
    zk2 = solve_zk_in_R(2)
    assert [c & 1 for c in zk2] == [0, 1]
    y_nc2 = ring2_nc.u_elem
    tau_2y = ghost_vec_tau(ring2_nc, ring2_nc.scale_int(2, y_nc2), 2, 2)
    zk2_vec = ghost_poly_q(ring2_nc, zk2, 1)
    v_with_z = ghost_apply_V(ring2_nc, ghost_mul(ring2_nc, zk2_vec, ghost_vec_tau(ring2_nc, ring2_nc.mul(y_nc2, y_nc2), 1, 1), 1), 2)
    v_no_z = ghost_apply_V(ring2_nc, ghost_vec_tau(ring2_nc, ring2_nc.mul(y_nc2, y_nc2), 1, 1), 2)
    diff_with_z = [(a - b) & ring2_nc.mask for a, b in zip(tau_2y, v_with_z)]
    diff_no_z = [(a - b) & ring2_nc.mask for a, b in zip(tau_2y, v_no_z)]
    assert hw_2m2.contains(diff_with_z)
    caught = False
    try:
        assert hw_2m2.contains(diff_no_z)
    except AssertionError:
        caught = True
    assert caught
    nc_caught += 1
    nc_details.append("NC-2(drop_z2): tau_2(2u) - V(tau_1(u^2)) not in 2 M_2(C) while V(z_2 tau_1(u^2)) matches")

    # NC-3: Tightening 2 L_k >= f(2e - d) 2^k by +1 fails on sharp nonrational d = e field
    u_nc3 = [(0, 1), (1, 1), (0, 1), (0, 0)]
    d_nc3 = EisensteinRing((1, 1), 4, u_nc3, 2).different_formula()
    L2_nc3 = compute_Lk((1, 1), 4, u_nc3, 2)
    assert d_nc3 == 4 and 2 * L2_nc3 == 2 * (2 * 4 - d_nc3) * (1 << 2)
    caught = False
    try:
        assert 2 * L2_nc3 >= 2 * (2 * 4 - d_nc3) * (1 << 2) + 1
    except AssertionError:
        caught = True
    assert caught
    nc_caught += 1
    nc_details.append(f"NC-3(tighten_bound): sharp d=e=4, f=2, k=2 has 2*L2={2*L2_nc3} == rhs")

    # NC-4: False equality claim for intermediate wild d > e (e=6, f=2, d=8 < 9)
    u_nc4 = [(1, 1), (0, 2), (0, 1), (1, 1), (1, 0), (0, 1)]
    d_nc4 = EisensteinRing((1, 1), 6, u_nc4, 2).different_formula()
    L2_nc4 = compute_Lk((1, 1), 6, u_nc4, 2)
    rhs_nc4 = 2 * (2 * 6 - d_nc4) * (1 << 2)
    assert 6 < d_nc4 < 9 and 2 * L2_nc4 > rhs_nc4
    caught = False
    try:
        assert 2 * L2_nc4 == rhs_nc4
    except AssertionError:
        caught = True
    assert caught
    nc_caught += 1
    nc_details.append(f"NC-4(false_eq_d>e): e=6, f=2, d={d_nc4}, 2*L2={2*L2_nc4} > rhs={rhs_nc4}")

    # NC-5a: False h = (d - e)/2 at e=2 leading-term boundary d = 3 = 3e/2
    ring_nc5a = EisensteinRing((1, 1), 2, [(0, 1), (0, 2)], 2)
    d_nc5a = ring_nc5a.different_formula()
    h_nc5a, _ = ring_nc5a.span_S_and_intrinsic_check()
    assert d_nc5a == 3 and 2 * d_nc5a == 3 * 2 and h_nc5a == 1
    caught = False
    try:
        assert 2 * h_nc5a == d_nc5a - 2
    except AssertionError:
        caught = True
    assert caught
    nc_caught += 1
    nc_details.append(f"NC-5a(e2_boundary): e=2, d={d_nc5a}=3e/2, 2h={2*h_nc5a} != d-e={d_nc5a-2}")

    # NC-5b: False h = (d - e)/2 above 3e/2 via nonrational even coefficient u_2 = t (e=4, d=9)
    ring_nc5b = EisensteinRing((1, 1), 4, [(0, 1), (0, 0), (0, 1), (0, 0)], 2)
    d_nc5b = ring_nc5b.different_formula()
    h_nc5b, _ = ring_nc5b.span_S_and_intrinsic_check()
    assert d_nc5b == 9 and 2 * d_nc5b > 3 * 4 and h_nc5b == 2
    caught = False
    try:
        assert 2 * h_nc5b == d_nc5b - 4
    except AssertionError:
        caught = True
    assert caught
    nc_caught += 1
    nc_details.append(f"NC-5b(even_u2_deep): e=4, d={d_nc5b}>3e/2, 2h={2*h_nc5b} != d-e={d_nc5b-4}")

    # NC-6: False claim that ramification index e alone determines L_k (nonrational f=2, e=4)
    L1_rad = compute_Lk((1, 1), 4, [(0, 1), (0, 0), (0, 0), (0, 0)], 1)
    L1_min = compute_Lk((1, 1), 4, [(0, 1), (0, 1), (0, 0), (0, 0)], 1)
    assert L1_rad == 6 and L1_min == 8
    caught = False
    try:
        assert L1_rad == L1_min
    except AssertionError:
        caught = True
    assert caught
    nc_caught += 1
    nc_details.append(f"NC-6(e_not_enough): e=4, f=2, L1(radical)={L1_rad} != L1(d=e)={L1_min}")

    # NC-7: Naive additivity tau_1((x+y)^2) == tau_1(x^2) + tau_1(y^2) fails in M_1(C) without mod 2 M_1(C)
    ring_nc7 = EisensteinRing((1, 1), 2, [(0, 1), (1, 1)], 2)
    hw_2m1_nc7, _ = build_two_Mk_howell(ring_nc7, 1)
    x7 = ring_nc7.from_u((0, 1))
    y7 = ring_nc7.pi
    xy7 = ring_nc7.add(x7, y7)
    g_lhs7 = ghost_vec_tau(ring_nc7, ring_nc7.mul(xy7, xy7), 1, 1)
    g_rhs7 = [(a + b) & ring_nc7.mask for a, b in zip(
        ghost_vec_tau(ring_nc7, ring_nc7.mul(x7, x7), 1, 1),
        ghost_vec_tau(ring_nc7, ring_nc7.mul(y7, y7), 1, 1),
    )]
    diff7 = [(a - b) & ring_nc7.mask for a, b in zip(g_lhs7, g_rhs7)]
    assert hw_2m1_nc7.contains(diff7)
    caught = False
    try:
        assert g_lhs7 == g_rhs7
    except AssertionError:
        caught = True
    assert caught
    nc_caught += 1
    nc_details.append("NC-7(naive_sq_add): tau_1((t+pi)^2) != tau_1(t^2)+tau_1(pi^2) in M_1(C) (only mod 2 M_1(C))")

    return nc_caught, nc_details


def main():
    s0_checks = run_suite_0()
    s1_checks = run_suite_1()
    s2_rings, s2_checks, s2_unif, strata_counts = run_suite_2()
    s3_checks = run_suite_3()
    nc_caught, nc_details = run_suite_4()
    total_positive = s0_checks + s1_checks + s2_checks + s2_unif + s3_checks

    print(f"suite0_howell_crosschecks={s0_checks}")
    print(f"suite1_V_z_kernel_degree_checks={s1_checks}")
    print(f"suite2_scalar_rings={s2_rings}")
    print(f"suite2_scalar_layer_checks={s2_checks}")
    print(f"suite2_uniformizer_invariance_checks={s2_unif}")
    print(f"suite3_direct_plane_checks={s3_checks}")
    print(f"total_positive_checks={total_positive}")
    print(f"negative_controls_caught={nc_caught}")
    print("strata_counts=" + ",".join(f"{k}:{v}" for k, v in sorted(strata_counts.items())))
    for line in nc_details:
        print("  " + line)
    print("Orbit exact zero-float verification PASSED.")


if __name__ == "__main__":
    main()
