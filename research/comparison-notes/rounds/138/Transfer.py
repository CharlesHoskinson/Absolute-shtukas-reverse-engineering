"""Exact pure-stdlib verification and falsification suite for Transfer.

Audits IR77-U (79a-uniform-transport.md), IR77 review (79b-transport-review.md),
IR79a (81a-transfer-models.md), CP-S05 (f43f023d/81a & 81c), IR48/IR49
boundary-contact transfers, and IR43/IR44 (45/46) height transfers under:
  1. IR79a section 4 parameter cutoff counterexample and repair (328e4725 & CP-S05),
  2. Hermite denominators, non-unit tau clearing, Taylor correction & repairs,
  3. Base change and ramified/unramified field extensions (conservation law),
  4. Boundary contacts, normal crossings, and IR43/IR44 surface transfer,
  5. IR77-U profile bounds, midpoint curvature, A1 margins, and constant DAG,
  6. Eight substantive mutated failing negative controls (bare single-assert).

Uses Python standard library exact arithmetic only (int, Fraction, math).
Zero floats and zero floating-point division anywhere.
"""

from fractions import Fraction
from itertools import product
from math import comb, factorial, gcd, isqrt


def fdiv(a: Fraction, b: Fraction) -> Fraction:
    """Exact Fraction division without using the '/' operator."""
    assert b != 0
    return a * Fraction(b.denominator, b.numerator)


def lcm_int(a: int, b: int) -> int:
    return a // gcd(a, b) * b


def is_prime(n: int) -> bool:
    if n < 2:
        return False
    d = 2
    while d * d <= n:
        if n % d == 0:
            return False
        d += 1
    return True


def sqrt_interval(x: Fraction, digits: int = 80) -> tuple[Fraction, Fraction]:
    """Exact rational enclosure [lo, hi] for sqrt(x) with hi - lo = 10^(-digits)."""
    assert x >= 0
    scale = 10 ** digits
    scaled_num = x.numerator * (scale * scale) // x.denominator
    m = isqrt(scaled_num)
    lo = Fraction(m, scale)
    if lo * lo == x:
        return lo, lo
    hi = Fraction(m + 1, scale)
    assert lo * lo <= x < hi * hi
    return lo, hi


def poly_add(p: list[Fraction], q: list[Fraction]) -> list[Fraction]:
    n = max(len(p), len(q))
    res = [Fraction(0)] * n
    for i in range(len(p)):
        res[i] += p[i]
    for i in range(len(q)):
        res[i] += q[i]
    while len(res) > 1 and res[-1] == 0:
        res.pop()
    return res


def poly_scale(p: list[Fraction], c: Fraction) -> list[Fraction]:
    if c == 0:
        return [Fraction(0)]
    return [a * c for a in p]


def poly_eval_frac(p: list[Fraction], x: Fraction) -> Fraction:
    acc = Fraction(0)
    for coeff in reversed(p):
        acc = acc * x + coeff
    return acc


def mat_inv_frac(mat: list[list[Fraction]]) -> list[list[Fraction]]:
    """Exact Gauss-Jordan inverse over Q."""
    n = len(mat)
    aug = [row[:] + [Fraction(1 if i == j else 0) for j in range(n)] for i, row in enumerate(mat)]
    for col in range(n):
        piv = None
        for r in range(col, n):
            if aug[r][col] != 0:
                piv = r
                break
        assert piv is not None
        if piv != col:
            aug[col], aug[piv] = aug[piv], aug[col]
        pv = aug[col][col]
        aug[col] = [val * Fraction(1, 1) for val in aug[col]]
        inv_pv = Fraction(pv.denominator, pv.numerator)
        aug[col] = [val * inv_pv for val in aug[col]]
        for r in range(n):
            if r != col and aug[r][col] != 0:
                factor = aug[r][col]
                aug[r] = [aug[r][c] - factor * aug[col][c] for c in range(2 * n)]
    return [row[n:] for row in aug]


def build_hermite_R_poly(m_nodes: int, nu: int) -> tuple[list[list[list[Fraction]]], list[list[Fraction]], list[list[Fraction]]]:
    """Build exact R_Z = Phi * trans_Z * Phi^{-1} as a matrix of polynomials in Q[Z]."""
    n = m_nodes * nu
    phi = [
        [Fraction(comb(i, h) * (j ** (i - h))) if i >= h else Fraction(0) for i in range(n)]
        for j in range(m_nodes)
        for h in range(nu)
    ]
    phi_inv = mat_inv_frac(phi)
    # trans_Z[r][c] = comb(c, r) * Z^(c - r) for c >= r
    # (Phi * trans_Z)[row][c] = sum_{r <= c} phi[row][r] * comb(c, r) * Z^(c - r)
    # So R_Z[row][col] = sum_c (Phi * trans_Z)[row][c] * phi_inv[c][col]
    r_poly: list[list[list[Fraction]]] = []
    for row in range(n):
        row_polys: list[list[Fraction]] = []
        for col in range(n):
            coeffs = [Fraction(0)] * n
            for c in range(n):
                pinv_val = phi_inv[c][col]
                if pinv_val == 0:
                    continue
                for r in range(c + 1):
                    p_val = phi[row][r]
                    if p_val == 0:
                        continue
                    deg = c - r
                    coeffs[deg] += p_val * comb(c, r) * pinv_val
            while len(coeffs) > 1 and coeffs[-1] == 0:
                coeffs.pop()
            row_polys.append(coeffs)
        r_poly.append(row_polys)
    return r_poly, phi, phi_inv


def quad_mul(a: tuple[int, int], b: tuple[int, int], d_rad: int) -> tuple[int, int]:
    """Multiply elements a0 + a1*sqrt(d_rad) in Z[sqrt(d_rad)]."""
    return (a[0] * b[0] + d_rad * a[1] * b[1], a[0] * b[1] + a[1] * b[0])


def quad_pow(a: tuple[int, int], e: int, d_rad: int) -> tuple[int, int]:
    res = (1, 0)
    base = a
    exp = e
    while exp > 0:
        if exp & 1:
            res = quad_mul(res, base, d_rad)
        base = quad_mul(base, base, d_rad)
        exp >>= 1
    return res


def quad_add(a: tuple[int, int], b: tuple[int, int]) -> tuple[int, int]:
    return (a[0] + b[0], a[1] + b[1])


def quad_scale(a: tuple[int, int], c: int) -> tuple[int, int]:
    return (a[0] * c, a[1] * c)


def det_frac(mat: list[list[Fraction]]) -> Fraction:
    """Exact determinant over Q via Gaussian elimination."""
    n = len(mat)
    a = [row[:] for row in mat]
    sign = 1
    det = Fraction(1)
    for col in range(n):
        piv = None
        for r in range(col, n):
            if a[r][col] != 0:
                piv = r
                break
        if piv is None:
            return Fraction(0)
        if piv != col:
            a[col], a[piv] = a[piv], a[col]
            sign = -sign
        pv = a[col][col]
        det *= pv
        inv_pv = Fraction(pv.denominator, pv.numerator)
        for r in range(col + 1, n):
            if a[r][col] != 0:
                factor = a[r][col] * inv_pv
                for c in range(col, n):
                    a[r][c] -= factor * a[col][c]
    return det * sign


def rank_mod_p(mat: list[list[int]], p: int) -> int:
    a = [[x % p for x in row] for row in mat]
    if not a:
        return 0
    rows = len(a)
    cols = len(a[0])
    r = 0
    for j in range(cols):
        piv = None
        for i in range(r, rows):
            if a[i][j] != 0:
                piv = i
                break
        if piv is None:
            continue
        if piv != r:
            a[r], a[piv] = a[piv], a[r]
        inv = pow(a[r][j], -1, p)
        a[r] = [(x * inv) % p for x in a[r]]
        for i in range(r + 1, rows):
            f = a[i][j]
            if f:
                a[i] = [(x - f * y) % p for x, y in zip(a[i], a[r])]
        r += 1
        if r == rows:
            break
    return r


def matmul_mod(a: list[list[int]], b: list[list[int]], mod_n: int) -> list[list[int]]:
    bt = list(zip(*b))
    return [[sum(x * y for x, y in zip(row, col)) % mod_n for col in bt] for row in a]


def kron_mod(a: list[list[int]], b: list[list[int]], mod_n: int) -> list[list[int]]:
    return [
        [(x * y) % mod_n for x in row_a for y in row_b]
        for row_a in a
        for row_b in b
    ]


# ---------------------------------------------------------------------------
# MODULE 1: IR79a section 4 cutoff counterexample (328e4725 and CP-S05) & A2->A3
# ---------------------------------------------------------------------------

def check_ir79a_cutoff_and_a2() -> dict[str, int]:
    band_counterexamples = 0
    band_pairs = 0
    for m in range(1, 9):
        for s in range(2, 13):
            band_pairs += 1
            k_min = (m * s + 2) // 2  # ceil((m*s + 1)/2)
            k_max = m * s
            assert k_min <= k_max
            for k in range(k_min, k_max + 1):
                # Line 139 condition: 4 * omega * A >= 2*m*s + 2
                assert 4 * k >= 2 * m * s + 2
                # Retained base-factor exponent excess: 4 * omega * A > 2*m*s + 1
                assert 4 * k > 2 * m * s + 1
                # Line 163 cutoff weight / P: 2 * omega * A strictly misses 2*m*s + 2
                assert 2 * k < 2 * m * s + 2
                band_counterexamples += 1
            # Repair k_rep = m*s + 1 passes both cutoff and base-factor excess
            k_rep = m * s + 1
            assert 2 * k_rep >= 2 * m * s + 2
            assert 4 * k_rep > 2 * m * s + 1

    # Exact harmonic block verification: 1 + j/2 <= H_{2^j} <= 1 + j for j=1..10
    harmonic_checks = 0
    h_cur = Fraction(1, 1)
    prev_n = 1
    for j in range(1, 11):
        lim = 1 << j
        for idx in range(prev_n + 1, lim + 1):
            h_cur += Fraction(1, idx)
        prev_n = lim
        assert Fraction(1, 1) + Fraction(j, 2) <= h_cur <= Fraction(1, 1) + Fraction(j, 1)
        harmonic_checks += 1

    # Full parameter-tuple counterexamples satisfying ALL of 81a section 4 (lines 96-139)
    # Case A: original 328e4725/81a-transfer-models.md (q_0 = r * 2^(r+3) * r! * nu / H_l, h_* = r*l^2/(M_0*A))
    # Case B: CP-S05 f43f023d/81a-transfer-models.md (R79-A: q_0 = 5*r^2*nu / H_l, h_* = r*(2l-2+2^(1-l))/(M_0*A))
    full_tuple_counterexamples = 0
    for mode, j_pow in [("328e4725", 4098), ("cp_s05_r79a", 1282)]:
        r = 1
        nu = 1
        c0 = 1
        c_coh = 8 * (3 ** (r - 1)) * c0
        a_blk = 2
        b_blk = 2
        m_param = 2
        qy = 0
        qz = 0
        delta = Fraction(1, 2)
        l_val = 1 << j_pow
        s_val = l_val + 1
        n_bary = r * l_val + 1
        # Exact harmonic enclosure for H_{2^j}: [1 + j/2, 1 + j]
        h_lo = Fraction(1, 1) + Fraction(j_pow, 2)
        h_hi = Fraction(1, 1) + Fraction(j_pow, 1)
        # M_0 = nu * N / H_l in [M0_lo, M0_hi]
        m0_lo = fdiv(Fraction(nu * n_bary, 1), h_hi)
        m0_hi = fdiv(Fraction(nu * n_bary, 1), h_lo)
        if mode == "328e4725":
            q0_hi = fdiv(Fraction(r * (2 ** (r + 3)) * factorial(r) * nu, 1), h_lo)
        else:
            q0_hi = fdiv(Fraction(5 * r * r * nu, 1), h_lo)
        # Verify first term of (A2) < 1/(2*r!) strictly
        first_term_hi = c_coh * (2 ** (2 * r)) * (q0_hi + q0_hi ** r)
        assert first_term_hi < Fraction(1, 2 * factorial(r))
        # Choose A_min = 10^6 * l^3 (any positive integer multiple clearing denom(M_0) only lowers h_* and omega)
        a_min = (10 ** 6) * (l_val ** 3)
        if mode == "328e4725":
            h_star_hi = fdiv(Fraction(r * l_val * l_val, 1), m0_lo * a_min)
            m0_h_star_hi = Fraction(r * l_val * l_val, a_min)
        else:
            # 2l - 2 + 2^(1-l) < 2l
            h_star_hi = fdiv(Fraction(2 * r * l_val, 1), m0_lo * a_min)
            m0_h_star_hi = Fraction(2 * r * l_val, a_min)
        assert r * l_val * h_star_hi <= Fraction(1, 2)
        z_star_hi = 2 * m0_hi + r * nu
        g_hi = z_star_hi * ((2 + 2 * z_star_hi) ** (r - 1))
        gp_hi = r * ((2 + 2 * z_star_hi) ** (r - 1))
        # Note G * h_* = (2 M_0 + 1) * (num / (M_0 * A)) <= (2 + 1/M0_lo) * (num / A)
        g_h_star_hi = (2 + fdiv(Fraction(1, 1), m0_lo)) * m0_h_star_hi
        a2_lhs_hi = first_term_hi + c_coh * (gp_hi * m0_h_star_hi + 4 * r * l_val * g_h_star_hi)
        assert a2_lhs_hi < Fraction(1, 2 * factorial(r))
        # Choose ell_0 = ceil(1 + M0_hi) >= 2 and k = A * omega = m_param * s_val
        ell_0 = 2 + (m0_hi.numerator // m0_hi.denominator)
        assert ell_0 - 1 >= m0_hi
        k_ce = m_param * s_val
        omega_hi = Fraction(k_ce, a_min)
        # Line 139 tests ALL PASS:
        assert 4 * k_ce >= 2 * m_param * s_val + 2
        b_y_lo = a_min * (a_blk * ell_0 + 1)
        b_z_lo = a_min * (b_blk * ell_0 - 1)
        assert b_y_lo >= s_val * (2 * m_param * s_val + 1)
        assert b_z_lo >= s_val * (2 * m_param * s_val + 1)
        assert omega_hi * (6 * a_blk + 2 * s_val * qy) <= delta
        assert omega_hi * (6 * b_blk + 2 * s_val * qz) <= delta
        # Line 163 cutoff STRICTLY FAILS line 143:
        assert 2 * k_ce < 2 * m_param * s_val + 2
        # Repair k_rep = m_param * s_val + 1 passes line 139, excess, and line 143 cutoff:
        k_rep = m_param * s_val + 1
        omega_rep_hi = Fraction(k_rep, a_min)
        assert omega_rep_hi * (6 * a_blk + 2 * s_val * qy) <= delta
        assert omega_rep_hi * (6 * b_blk + 2 * s_val * qz) <= delta
        assert 2 * k_rep >= 2 * m_param * s_val + 2
        assert 4 * k_rep > 2 * m_param * s_val + 1
        full_tuple_counterexamples += 1

    # Exact (A2) => (A3) building-block checks
    b_vec_checks = 0
    for r in range(1, 5):
        for l_val in range(1, 9):
            n_bary = r * l_val + 1
            h_l = sum((Fraction(1, j) for j in range(1, l_val + 1)), Fraction(0))
            mean = fdiv(h_l, Fraction(n_bary, 1))
            b_row = [Fraction(1, j) - mean for j in range(1, l_val + 1)]
            b_rest = [-mean] * (n_bary - l_val)
            b_all = b_row + b_rest
            assert sum(b_all, Fraction(0)) == 0
            assert max(abs(x) for x in b_all) <= 1
            assert sum((x * x for x in b_all), Fraction(0)) < 2
            b_vec_checks += 1

    # R79-A exact mesh sum & moment constant checks (brox/f43f023d/81c lines 80-96)
    r79a_checks = 0
    for l_val in range(1, 25):
        lhs_mesh = sum((Fraction(j, 1 << (l_val - j)) for j in range(1, l_val + 1)), Fraction(0))
        rhs_mesh = Fraction(2 * l_val - 2, 1) + Fraction(1, 1 << (l_val - 1))
        assert lhs_mesh == rhs_mesh
        # Also verify p >= 2 is bounded above by p = 2
        for p in (2, 3, 5, 7):
            p_mesh = sum((Fraction(j, p ** (l_val - j)) for j in range(1, l_val + 1)), Fraction(0))
            assert p_mesh <= rhs_mesh
            assert p_mesh <= Fraction(l_val * (l_val + 1), 2) <= Fraction(l_val * l_val, 1)
            r79a_checks += 1
    # Exact integer proof of 2 * (2*e)^(1/r) * (r!)^(1/r) < 5 * r for r >= 2 (using e < 3)
    for r in range(2, 20):
        # Compare r-th powers: 2^r * 2 * 3 * r! < (5*r)^r
        assert (1 << (r + 1)) * 3 * factorial(r) < (5 * r) ** r
        r79a_checks += 1

    # Derivative bound g'(x) <= G' and g(x) <= 2^(2r)*(x + x^r)
    g_bound_checks = 0
    for r in range(1, 7):
        z_max = Fraction(4, 1)
        gp_bound = r * ((2 + 2 * z_max) ** (r - 1))
        for num in range(0, 41):
            x = Fraction(num, 10)
            gx = x * ((2 + 2 * x) ** (r - 1))
            assert gx <= (2 ** (2 * r)) * (x + x ** r)
            if r == 1:
                gpx = Fraction(1, 1)
            else:
                gpx = ((2 + 2 * x) ** (r - 2)) * (2 + 2 * r * x)
            assert gpx <= gp_bound
            g_bound_checks += 1

    # Exact simplex cell volume ratios (81a line 187)
    simplex_cell_checks = 0
    for r, l_val, p, a_val in product((1, 2), (1, 2), (2, 3, 5), (4, 6, 8)):
        d_val = a_val * (p ** l_val)
        weights = [j * (p ** j) for _ in range(r) for j in range(1, l_val + 1)]
        ways = [1] + [0] * d_val
        vol = Fraction(1, 1)
        for w in weights:
            vol *= Fraction(w, d_val)
            for idx in range(w, d_val + 1):
                ways[idx] += ways[idx - w]
        vol *= sum(ways) * factorial(r * l_val)
        h_orig = Fraction(r * l_val * l_val, a_val)
        h_r79a = Fraction(r * (2 * l_val - 2), a_val) + Fraction(r, a_val * (1 << (l_val - 1)))
        assert Fraction(1, 1) <= vol <= (Fraction(1, 1) + h_r79a) ** (r * l_val)
        assert vol <= (Fraction(1, 1) + h_orig) ** (r * l_val)
        if r * l_val * h_r79a <= Fraction(1, 2):
            assert vol - Fraction(1, 1) <= 2 * r * l_val * h_r79a
        simplex_cell_checks += 1

    # Cohomology induction bound (81a lines 147-159)
    coh_induction_checks = 0
    for a_dim in range(1, 7):
        for b_deg in range(0, 11):
            lhs = 1 + 2 * (3 ** (a_dim - 1)) * sum((1 + k) ** (a_dim - 1) for k in range(1, b_deg + 1))
            rhs = (3 ** a_dim) * ((1 + b_deg) ** a_dim)
            assert lhs <= rhs
            coh_induction_checks += 1

    return {
        "ir79a_band_pairs": band_pairs,
        "ir79a_band_counterexamples": band_counterexamples,
        "ir79a_harmonic_checks": harmonic_checks,
        "ir79a_full_tuple_counterexamples": full_tuple_counterexamples,
        "ir79a_b_vec_checks": b_vec_checks,
        "ir79a_r79a_checks": r79a_checks,
        "ir79a_g_bound_checks": g_bound_checks,
        "ir79a_simplex_cell_checks": simplex_cell_checks,
        "ir79a_coh_induction_checks": coh_induction_checks,
    }


# ---------------------------------------------------------------------------
# MODULE 2: Hermite denominators, non-unit tau clearing, Taylor & buffer repair
# ---------------------------------------------------------------------------

def check_hermite_denominators_and_clearing() -> dict[str, int]:
    hermite_blocks = 0
    tau_clearing_checks = 0
    quad_clearing_checks = 0
    row_identity_checks = 0
    taylor_congruence_checks = 0
    repair_congruence_checks = 0
    discrepancy_checks = 0
    sharp_den_4_2 = 0

    for m_nodes, nu in [(2, 1), (2, 2), (2, 3), (3, 1), (3, 2), (3, 3), (4, 1), (4, 2)]:
        n = m_nodes * nu
        r_poly, phi, phi_inv = build_hermite_R_poly(m_nodes, nu)
        # Verify R_0 == I_n and exact denominator divides ((M-1)!)^(2*nu - 1) | (M!)^(2*nu)
        sharp_bound = factorial(m_nodes - 1) ** (2 * nu - 1)
        paper_bound = factorial(m_nodes) ** (2 * nu)
        assert paper_bound % sharp_bound == 0
        exact_den = 1
        for i in range(n):
            for j in range(n):
                p = r_poly[i][j]
                assert len(p) <= n
                assert poly_eval_frac(p, Fraction(0)) == Fraction(1 if i == j else 0)
                for c in p:
                    exact_den = lcm_int(exact_den, c.denominator)
        assert sharp_bound % exact_den == 0
        if (m_nodes, nu) == (4, 1):
            assert exact_den == 6 == sharp_bound
        if (m_nodes, nu) == (4, 2):
            assert exact_den == 108 and sharp_bound == 216 and exact_den % 27 == 0
            sharp_den_4_2 = exact_den
        hermite_blocks += 1

        # Verify cleared matrices A_t = tau^(n-1) * R_{t/tau} over Q (including non-unit tau divisible by ell)
        for tau, t in [(5, 7), (7, -3), (11, 2), (10, 13), (-6, 5)]:
            a_mat = [
                [poly_eval_frac(r_poly[i][j], Fraction(t, tau)) * (tau ** (n - 1)) for j in range(n)]
                for i in range(n)
            ]
            b_mat = [
                [poly_eval_frac(r_poly[i][j], Fraction(-t, tau)) * (tau ** (n - 1)) for j in range(n)]
                for i in range(n)
            ]
            # Every entry of A_t and B_t has denominator dividing sharp_bound (NO tau in denominator!)
            for i in range(n):
                for j in range(n):
                    assert sharp_bound % a_mat[i][j].denominator == 0
                    assert sharp_bound % b_mat[i][j].denominator == 0
            # Exact product A_t * B_t == tau^(2*(n-1)) * I_n
            target_diag = Fraction(tau ** (2 * (n - 1)), 1)
            for i in range(n):
                for j in range(n):
                    dot = sum((a_mat[i][k] * b_mat[k][j] for k in range(n)), Fraction(0))
                    assert dot == (target_diag if i == j else Fraction(0))
            tau_clearing_checks += 1

        # Verify exact non-unit tau clearing in quadratic integer rings Z[sqrt(D)] (D in {-1, -3, 2, 5})
        if n <= 6:
            for d_rad in (-1, -3, 2, 5):
                # Take non-unit tau = ell * (1 + sqrt(D)) for ell = 5 >= m_nodes
                ell = 5
                tau_q = (ell, ell)
                t_q = (3, 1)
                # Evaluate sharp_bound * A_t = sum_{deg=0}^{n-1} (sharp_bound * coeff_deg) * t^deg * tau^(n-1-deg)
                # All entries are strictly in Z[sqrt(D)] (integrality at all places over ell!)
                a_q: list[list[tuple[int, int]]] = []
                b_q: list[list[tuple[int, int]]] = []
                t_pows = [quad_pow(t_q, k, d_rad) for k in range(n)]
                mt_pows = [quad_pow((-t_q[0], -t_q[1]), k, d_rad) for k in range(n)]
                tau_pows = [quad_pow(tau_q, k, d_rad) for k in range(n)]
                for i in range(n):
                    row_a = []
                    row_b = []
                    for j in range(n):
                        acc_a = (0, 0)
                        acc_b = (0, 0)
                        p = r_poly[i][j]
                        for deg, coeff in enumerate(p):
                            c_scaled = coeff * sharp_bound
                            assert c_scaled.denominator == 1
                            ci = c_scaled.numerator
                            term_a = quad_scale(quad_mul(t_pows[deg], tau_pows[n - 1 - deg], d_rad), ci)
                            term_b = quad_scale(quad_mul(mt_pows[deg], tau_pows[n - 1 - deg], d_rad), ci)
                            acc_a = quad_add(acc_a, term_a)
                            acc_b = quad_add(acc_b, term_b)
                        row_a.append(acc_a)
                        row_b.append(acc_b)
                    a_q.append(row_a)
                    b_q.append(row_b)
                # Check A_q * B_q == sharp_bound^2 * tau^(2*(n-1)) * I_n in Z[sqrt(D)]
                rhs_diag = quad_scale(quad_pow(tau_q, 2 * (n - 1), d_rad), sharp_bound * sharp_bound)
                for i in range(n):
                    for j in range(n):
                        acc = (0, 0)
                        for k in range(n):
                            acc = quad_add(acc, quad_mul(a_q[i][k], b_q[k][j], d_rad))
                        assert acc == (rhs_diag if i == j else (0, 0))
                # Check congruence preservation mod ell^3 when multiplying a middle congruence by A_q, B_q
                mod_m = ell ** 3
                mid_diff = [[(mod_m * ((i + 2 * j + 1) % 3), mod_m * ((i - j) % 2)) for j in range(n)] for i in range(n)]
                for i in range(n):
                    for j in range(n):
                        # (B_q * mid_diff * A_q)[i][j] must be 0 mod ell^3 in both Z[sqrt(D)] coords
                        acc = (0, 0)
                        for k1 in range(n):
                            for k2 in range(n):
                                prod1 = quad_mul(b_q[i][k1], mid_diff[k1][k2], d_rad)
                                acc = quad_add(acc, quad_mul(prod1, a_q[k2][j], d_rad))
                        assert acc[0] % mod_m == 0 and acc[1] % mod_m == 0
                quad_clearing_checks += 1

        # Exact row derivative identity: [Z^a] R_{t+Z}[j*nu + h, :] == comb(h+a, a) * R_t[j*nu + h + a, :]
        t_test = Fraction(2, 1)
        r_at_t = [[poly_eval_frac(r_poly[i][j], t_test) for j in range(n)] for i in range(n)]
        for j_node in range(m_nodes):
            for h_ord in range(nu):
                for a_ord in range(nu - h_ord):
                    row_idx = j_node * nu + h_ord
                    next_idx = j_node * nu + h_ord + a_ord
                    scale_c = comb(h_ord + a_ord, a_ord)
                    for col in range(n):
                        p = r_poly[row_idx][col]
                        # [Z^a] p(t + Z) = sum_{d >= a} p[d] * comb(d, a) * t^(d - a)
                        deriv_val = sum(
                            (p[d] * comb(d, a_ord) * (t_test ** (d - a_ord)) for d in range(a_ord, len(p))),
                            Fraction(0),
                        )
                        assert deriv_val == scale_c * r_at_t[next_idx][col]
                    row_identity_checks += 1

        # Taylor correction R_tilde_t: det == 1 and congruence mod ell^bs for ell >= m_nodes
        for ell in (5, 7):
            if ell < m_nodes:
                continue
            b_s = 3
            mod_m = ell ** b_s
            t_val = 2
            t0_val = t_val + ell * 9
            r_tilde = [[Fraction(0)] * n for _ in range(n)]
            for a_ord in range(b_s):
                c_a = 1 if a_ord == 0 else pow(t0_val - t_val, a_ord, mod_m)
                for i in range(n):
                    for j in range(n):
                        p = r_poly[i][j]
                        deriv_val = sum(
                            (p[d] * comb(d, a_ord) * (t_val ** (d - a_ord)) for d in range(a_ord, len(p))),
                            Fraction(0),
                        )
                        r_tilde[i][j] += c_a * deriv_val
            assert det_frac(r_tilde) == Fraction(1, 1)
            r_t0 = [[poly_eval_frac(r_poly[i][j], Fraction(t0_val, 1)) for j in range(n)] for i in range(n)]
            for i in range(n):
                for j in range(n):
                    diff_ij = r_tilde[i][j] - r_t0[i][j]
                    assert diff_ij.denominator % ell != 0
                    assert diff_ij.numerator % mod_m == 0
            taylor_congruence_checks += 1

            # Buffered repair congruence Pi^{-1} R_tilde_t Pi == I (mod ell^bs) for t0 = 0, t = ell * 3
            t_rep = ell * 3
            r_rep = [[Fraction(0)] * n for _ in range(n)]
            for a_ord in range(b_s):
                c_a = 1 if a_ord == 0 else pow(-t_rep, a_ord, mod_m)
                for i in range(n):
                    for j in range(n):
                        p = r_poly[i][j]
                        deriv_val = sum(
                            (p[d] * comb(d, a_ord) * (t_rep ** (d - a_ord)) for d in range(a_ord, len(p))),
                            Fraction(0),
                        )
                        r_rep[i][j] += c_a * deriv_val
            # Reduce r_rep mod ell^bs (valid since den coprime to ell)
            r_rep_mod = [
                [(val.numerator * pow(val.denominator, -1, mod_m)) % mod_m for val in row]
                for row in r_rep
            ]
            # Arbitrary permutation Pi (modeling arbitrary boundary completion) and exact inverse
            perm = [(i * 5 + 1) % n if gcd(5, n) == 1 else (i + 1) % n for i in range(n)]
            pi_mat = [[1 if perm[j] == i else 0 for j in range(n)] for i in range(n)]
            pi_inv = [[pi_mat[j][i] for j in range(n)] for i in range(n)]
            conj = matmul_mod(pi_inv, matmul_mod(r_rep_mod, pi_mat, mod_m), mod_m)
            for i in range(n):
                for j in range(n):
                    assert conj[i][j] == (1 if i == j else 0)
            repair_congruence_checks += 1

    # Discrepancy composition and scalar-clearing invariance at certificate prime p = 17
    p_cert = 17
    b_dim = 2
    v_dim = 4
    id_v = [[1 if i == j else 0 for j in range(v_dim)] for i in range(v_dim)]
    id_b = [[1 if i == j else 0 for j in range(b_dim)] for i in range(b_dim)]

    def make_sections(xs: list[int]) -> list[list[int]]:
        out = [[0] * (len(xs) * b_dim) for _ in range(len(xs) * v_dim)]
        for idx, x in enumerate(xs):
            sec = [[1, 0], [0, 1], [x % p_cert, (x * x) % p_cert], [(3 * x + 1) % p_cert, (x + 7) % p_cert]]
            for r in range(v_dim):
                for c in range(b_dim):
                    out[idx * v_dim + r][idx * b_dim + c] = sec[r][c]
        return out

    def disc_mat(rmat: list[list[int]], f0: list[list[int]], f1: list[list[int]]) -> list[list[int]]:
        lhs = matmul_mod(kron_mod(rmat, id_v, p_cert), f0, p_cert)
        rhs = matmul_mod(f1, kron_mod(rmat, id_b, p_cert), p_cert)
        return [[(lhs[i][j] - rhs[i][j]) % p_cert for j in range(len(lhs[0]))] for i in range(len(lhs))]

    for d_len in (4, 6):
        x_in = [i % 3 for i in range(d_len)]
        p0_perm = [(i + 1) % d_len for i in range(d_len)]
        p0 = [[1 if p0_perm[j] == i else 0 for j in range(d_len)] for i in range(d_len)]
        y_mid = [0] * d_len
        for i, dst in enumerate(p0_perm):
            y_mid[dst] = x_in[i]
        y_mid[0] = (y_mid[0] + 1) % p_cert  # 1 mismatched index in P0
        f0 = make_sections(x_in)
        f1 = make_sections(y_mid)
        delta_p0 = disc_mat(p0, f0, f1)
        rk_p0 = rank_mod_p(delta_p0, p_cert)
        stack_e: list[list[int]] = []
        for label in range(1, 5):
            q_perm = [(i + label) % d_len for i in range(d_len)]
            # Non-trivial unit clearing scalar c_clear in F_p^*
            c_clear = (2 * label + 1) % p_cert
            q_mat = [[c_clear if q_perm[j] == i else 0 for j in range(d_len)] for i in range(d_len)]
            z_out = [0] * d_len
            for i, dst in enumerate(q_perm):
                z_out[dst] = y_mid[i]
            z_out[label % d_len] = (z_out[label % d_len] + 2) % p_cert
            f2 = make_sections(z_out)
            r_tot = matmul_mod(q_mat, p0, p_cert)
            delta_tot = disc_mat(r_tot, f0, f2)
            e_common = matmul_mod(kron_mod(q_mat, id_v, p_cert), delta_p0, p_cert)
            e_indiv = matmul_mod(disc_mat(q_mat, f1, f2), kron_mod(p0, id_b, p_cert), p_cert)
            for i in range(len(delta_tot)):
                for j in range(len(delta_tot[0])):
                    assert delta_tot[i][j] == (e_common[i][j] + e_indiv[i][j]) % p_cert
            # Scalar clearing invariance: rank(Delta(c * R)) == rank(Delta(R)) for c in F_p^*
            r_scaled = [[(3 * val) % p_cert for val in row] for row in r_tot]
            assert rank_mod_p(disc_mat(r_scaled, f0, f2), p_cert) == rank_mod_p(delta_tot, p_cert)
            assert rank_mod_p(e_indiv, p_cert) <= rank_mod_p(disc_mat(q_mat, f1, f2), p_cert)
            stack_e.extend(e_common)
            discrepancy_checks += 1
        assert rank_mod_p(stack_e, p_cert) == rk_p0

    return {
        "hermite_blocks": hermite_blocks,
        "hermite_sharp_den_4_2": sharp_den_4_2,
        "tau_clearing_checks": tau_clearing_checks,
        "quad_clearing_checks": quad_clearing_checks,
        "row_identity_checks": row_identity_checks,
        "taylor_congruence_checks": taylor_congruence_checks,
        "repair_congruence_checks": repair_congruence_checks,
        "discrepancy_checks": discrepancy_checks,
    }


# ---------------------------------------------------------------------------
# MODULE 3: Base change, ramified/unramified extensions, conservation law & IR48.2
# ---------------------------------------------------------------------------

def check_base_change_and_ramification() -> dict[str, int]:
    # Concrete finite extensions L/Q specified by exact prime-splitting data:
    # Each entry: (name, deg, disc_abs, prime_data: dict[p -> list of (e, f, diff_exp)])
    # Verified: sum e*f == deg, and prod p^(sum diff_exp * f) == disc_abs.
    extensions = [
        # Unramified at 2, 3; tamely ramified at 5 (disc = 5)
        ("Q(sqrt(5))/Q", 2, 5, {
            2: [(1, 2, 0)],
            3: [(1, 2, 0)],
            5: [(2, 1, 1)],
            11: [(1, 1, 0), (1, 1, 0)],
        }),
        # Wildly ramified at 2 (disc = -4): 2 = p^2, e=2, f=1, v_p(D) = 2 > e-1 = 1
        ("Q(i)/Q", 2, 4, {
            2: [(2, 1, 2)],
            3: [(1, 2, 0)],
            5: [(1, 1, 0), (1, 1, 0)],
        }),
        # Wildly ramified at 2 (disc = 8): 2 = p^2, e=2, f=1, v_p(D) = 3 > e-1 = 1
        ("Q(sqrt(2))/Q", 2, 8, {
            2: [(2, 1, 3)],
            3: [(1, 2, 0)],
            7: [(1, 1, 0), (1, 1, 0)],
        }),
        # Tamely ramified at 3 (disc = -3): 3 = p^2, e=2, f=1, v_p(D) = 1 = e-1
        ("Q(sqrt(-3))/Q", 2, 3, {
            2: [(1, 2, 0)],
            3: [(2, 1, 1)],
            7: [(1, 1, 0), (1, 1, 0)],
        }),
        # Non-Galois cubic Q(2^(1/3))/Q (disc = -108 = -2^2 * 3^3):
        # At 2: tame e=3, f=1, v(D)=2=e-1; at 3: wild e=3, f=1, v(D)=3 > e-1=2
        ("Q(2^(1/3))/Q", 3, 108, {
            2: [(3, 1, 2)],
            3: [(3, 1, 3)],
            5: [(1, 1, 0), (1, 2, 0)],
            7: [(1, 3, 0)],
        }),
        # Non-Galois partially ramified cubic Q[x]/(x^3 - x - 1) (disc = -23):
        # At 23: p1^2 * p2 with (e=2, f=1, v(D)=1) and (e=1, f=1, v(D)=0)
        ("Q[x]/(x^3-x-1)/Q", 3, 23, {
            2: [(1, 3, 0)],
            5: [(1, 1, 0), (1, 2, 0)],
            23: [(2, 1, 1), (1, 1, 0)],
        }),
        # Elementary abelian degree-8 biquadratic+quadratic Q(sqrt(17), sqrt(41), sqrt(73))/Q:
        # Unramified at 2 (all 3 primes = 1 mod 8 -> 2 splits completely into 8 places!),
        # tamely ramified at 17, 41, 73 with e=2, f=1 (4 places) or f=2 (2 places), always sum f = 4, v(D)=1
        ("Q(sqrt(17),sqrt(41),sqrt(73))/Q", 8, (17 ** 4) * (41 ** 4) * (73 ** 4), {
            2: [(1, 1, 0)] * 8,
            17: [(2, 2, 1)] * 2,
            41: [(2, 2, 1)] * 2,
            73: [(2, 2, 1)] * 2,
        }),
    ]

    # At each ramified prime a nonsquare among the other radicands gives residue degree two.
    radicands = (17, 41, 73)
    for p in radicands:
        assert any(pow(q, (p - 1) // 2, p) == p - 1 for q in radicands if q != p)

    ext_checks = 0
    conservation_checks = 0
    wild_excess_witnesses = 0

    for name, deg, disc_abs, pdata in extensions:
        # 1. Verify Dedekind identity sum e*f == deg and discriminant norm prod p^(sum diff*f) == disc_abs
        disc_prod = 1
        for p, factors in pdata.items():
            assert sum(e * f for e, f, _ in factors) == deg
            # Normalized local weight conservation: sum_{w|p} (e*f / deg) == 1
            assert sum((Fraction(e * f, deg) for e, f, _ in factors), Fraction(0)) == Fraction(1, 1)
            for e, f, d_exp in factors:
                # Serre local different bound: e - 1 <= d_exp <= e - 1 + v_w(e)
                # Compute v_p(e)
                vp_e = 0
                tmp = e
                while tmp % p == 0:
                    vp_e += 1
                    tmp //= p
                vw_e = e * vp_e
                assert e - 1 <= d_exp <= e - 1 + vw_e
                disc_prod *= p ** (d_exp * f)
        assert disc_prod == disc_abs
        ext_checks += 1

        # 2. Verify exact Ramification-Truncation Conservation Law and height invariance per prime p
        # Take arbitrary positive contact orders n_p in {1, 2, 5}
        for p, factors in pdata.items():
            for n_p in (1, 2, 5):
                # Untruncated height coefficient of log(p):
                # Downstairs: n_p. Upstairs: (1/deg) * sum_{w|p} (e * n_p) * f = n_p
                h_down = Fraction(n_p, 1)
                h_up = sum((Fraction(e * n_p * f, deg) for e, f, _ in factors), Fraction(0))
                assert h_up == h_down
                # Normalized simulation-prime congruence error exponent at ell = p with modulus p^b_s:
                # At each w|p, v_w(p^b_s) / e(w/p) = (e * b_s) / e = b_s, weighted sum = b_s
                b_s = 7
                err_up = sum((Fraction(e * f, deg) * Fraction(e * b_s, e) for e, f, _ in factors), Fraction(0))
                assert err_up == Fraction(b_s, 1)
                # Truncated count N^(1) coefficient of log(p):
                n1_down = Fraction(1, 1)
                n1_up = sum((Fraction(f, deg) for _, f, _ in factors), Fraction(0))
                n1_drop = n1_down - n1_up
                tame_drop = sum((Fraction((e - 1) * f, deg) for e, f, _ in factors), Fraction(0))
                diff_coeff = sum((Fraction(d_exp * f, deg) for _, f, d_exp in factors), Fraction(0))
                assert n1_drop == tame_drop
                assert Fraction(0, 1) <= n1_drop <= diff_coeff
                # Equality n1_up == n1_down iff unramified at p
                is_unram = all(e == 1 for e, _, _ in factors)
                assert (n1_drop == 0) == is_unram
                conservation_checks += 1
            # Count wild excess witnesses (diff_coeff > tame_drop)
            tame_c = sum((Fraction((e - 1) * f, deg) for e, f, _ in factors), Fraction(0))
            diff_c = sum((Fraction(d_exp * f, deg) for _, f, d_exp in factors), Fraction(0))
            if diff_c > tame_c:
                wild_excess_witnesses += 1

    # 3. Verify IR48.2 degree-8 auxiliary extension arithmetic (50-one-coordinate.md:123-164)
    ir48_primes = [17, 41, 73, 89, 97, 113, 137, 193, 233]
    assert len(ir48_primes) == 9
    for p in ir48_primes:
        assert is_prime(p) and p % 8 == 1
    # Case 2 dyadic 3-partition inequality: D/2 + t - (D + 2t)/3 - D/128 - 2 > 2 for D >= 128, t >= 1
    ir48_partition_checks = 0
    for d_deg in (128, 129, 256, 512, 1024):
        for t_dyadic in (1, 10, 128, d_deg):
            dim_lb = Fraction(d_deg, 2) + Fraction(t_dyadic, 1) - Fraction(d_deg + 2 * t_dyadic, 3) - Fraction(d_deg, 128) - Fraction(2, 1)
            assert dim_lb > Fraction(2, 1)
            ir48_partition_checks += 1
    # Exact multiplicative bound for delta_L - delta_F <= log(8) + log(2) + 3*log(233)
    # In Case 1 (3 odd primes <= 233, e=2 tame): exp(delta_L - delta_F) <= (137*193*233)^(1/2) < 233^3 < 8*2*233^3
    # In Case 2 (dyadic only, e|4): exp(delta_L - delta_F) <= 2^(1 - 1/4) * 4 < 2 * 8 < 8*2*233^3
    c_star_exp = 8 * 2 * (233 ** 3)
    assert 137 * 193 * 233 < c_star_exp * c_star_exp
    assert (2 ** 3) * (4 ** 4) < (c_star_exp ** 4)

    return {
        "base_change_extensions": ext_checks,
        "ramification_conservation_checks": conservation_checks,
        "wild_excess_witnesses": wild_excess_witnesses,
        "ir48_partition_checks": ir48_partition_checks,
    }


# ---------------------------------------------------------------------------
# MODULE 4: Boundary contacts, normal crossings & IR43/IR44 surface transfer
# ---------------------------------------------------------------------------

def check_boundary_contacts_and_ir44() -> dict[str, int]:
    # 1. IR48 principalization inequality J_pi >= B at k-fold normal crossings: v + w - 1 >= min(v, m0*w)
    princ_checks = 0
    for m0 in range(2, 10):
        for v in range(1, 20):
            for w in range(1, 10):
                assert v + w - 1 >= min(v, m0 * w)
                princ_checks += 1

    # 2. IR49 toroidal crossing indicator inequality: I(E') - I(B2) <= I(B1)
    toroidal_checks = 0
    for ib1 in (0, 1):
        for ib2 in (0, 1):
            ie_prime = max(ib1, ib2)
            assert ie_prime - ib2 <= ib1
            toroidal_checks += 1

    # 3. IR44 local blowup valuation identity: |e| + k - 2*(-e)_+ == e + k (46-number-fields.md:91-95)
    blowup_val_checks = 0
    for e_val in range(-20, 21):
        k_range = [0] if e_val != 0 else list(range(0, 21))
        for k_val in k_range:
            lhs = abs(e_val) + k_val - 2 * max(-e_val, 0)
            assert lhs == e_val + k_val
            blowup_val_checks += 1

    # 4. IR44 section 3 archimedean disk disjointness (nonclose) & containment (close) over Q(i) grid
    nonclose_checks = 0
    close_checks = 0
    for re_n in range(-8, 13):
        for im_n in range(-8, 9):
            zr = Fraction(re_n, 4)
            zi = Fraction(im_n, 4)
            if (zr == 0 and zi == 0) or (zr == 1 and zi == 0):
                continue
            abs_z_sq = zr * zr + zi * zi
            dist1_sq = (zr - 1) * (zr - 1) + zi * zi
            if dist1_sq > Fraction(1, 4):
                # Nonclose: |z - 1| > 1/2 => R_1 + R_z = (1 + |z|)/8 < |1 - z|
                # Check (1 + |z|)^2 < 64 * |1 - z|^2 via rational sqrt enclosure
                az_lo, az_hi = sqrt_interval(abs_z_sq, 40)
                d1_lo, d1_hi = sqrt_interval(dist1_sq, 40)
                assert Fraction(1, 8) + az_hi * Fraction(1, 8) < d1_lo
                nonclose_checks += 1
            else:
                # Close: |z - 1| <= 1/2 => R_z = |1 - z|/2, disk lies in {0 < |T-1| <= 3/4} and |z| <= 3/2
                az_lo, az_hi = sqrt_interval(abs_z_sq, 40)
                d1_lo, d1_hi = sqrt_interval(dist1_sq, 40)
                r_z_hi = d1_hi * Fraction(1, 2)
                assert d1_hi + r_z_hi <= Fraction(3, 4)
                assert d1_lo - r_z_hi > Fraction(0, 1)
                assert az_hi <= Fraction(3, 2)
                # R_z / |z| >= |1 - z| / 3 > |1 - z| / 8
                assert fdiv(d1_lo * Fraction(1, 2), az_hi) > d1_lo * Fraction(1, 8)
                close_checks += 1

    # 5. IR44 line 228 prime-norm ordering bound: N_i >= 1 + i / D > i / D
    # Test on worst-case split prime-norm multiset (every prime p has D primes of norm p)
    norm_order_checks = 0
    small_primes = [p for p in range(2, 101) if is_prime(p)]
    for d_deg in (1, 2, 3, 4, 8):
        # Maximal possible density: D copies of every prime p, plus floor(D/2) copies of p^2, etc.
        norms: list[int] = []
        for p in small_primes:
            norms.extend([p] * d_deg)
            f_exp = 2
            while p ** f_exp <= 100 and d_deg >= f_exp:
                norms.extend([p ** f_exp] * (d_deg // f_exp))
                f_exp += 1
        norms.sort()
        for idx, n_val in enumerate(norms, start=1):
            assert Fraction(n_val, 1) >= Fraction(1, 1) + Fraction(idx, d_deg)
            norm_order_checks += 1

    return {
        "ir48_princ_checks": princ_checks,
        "ir49_toroidal_checks": toroidal_checks,
        "ir44_blowup_val_checks": blowup_val_checks,
        "ir44_nonclose_checks": nonclose_checks,
        "ir44_close_checks": close_checks,
        "ir44_norm_order_checks": norm_order_checks,
    }


# ---------------------------------------------------------------------------
# MODULE 5: IR77-U profiles, displacement exponents, midpoint curvature & DAG
# ---------------------------------------------------------------------------

def check_ir77u_profiles_geometry_and_dag() -> dict[str, int]:
    # 1. Rectangular offset degree protection (w-1)*r0 <= w and displacement exponent <= w - 7/8 < w - 3/4
    rect_and_disp_checks = 0
    for s in range(2, 12):
        r0 = Fraction(8 * s + 1, 8 * s)
        for w in range(1, s + 1):
            assert (w - 1) * r0 <= w
            for j in range(1, w + 1):
                exp_val = Fraction(w - j, 1) + (j - 1) * r0
                assert exp_val <= Fraction(w, 1) - Fraction(7, 8) < Fraction(w, 1) - Fraction(3, 4)
                rect_and_disp_checks += 1

    # 2. Balanced cyclic factorization and omitted-root inequality (79a:201, 208)
    balanced_checks = 0
    for s in range(2, 7):
        for step in range(s * 3):
            old = [1] * s
            for t in range(step):
                old[t % s] += 1
            new = old[:]
            new[step % s] += 1
            for lo in range(s):
                for hi in range(lo + 1, s + 1):
                    for missing in range(lo, hi):
                        assert sum(new[lo:hi]) - new[missing] <= sum(old[lo:hi])
                        balanced_checks += 1

    # 3. Midpoint curvature (79b:59-71): exact rational isqrt enclosures
    curvature_checks = 0
    a_h = Fraction(1, 100)
    for g0 in (2, 3, 11, 101, 10 ** 6):
        for t2 in (Fraction(1, 1), Fraction(1, 2), Fraction(1, 7), Fraction(1, 10 ** 6), Fraction(1, 10 ** 20)):
            l_lo, l_hi = sqrt_interval(1 + t2, 60)
            m_lo, m_hi = sqrt_interval(g0 * g0 + t2, 60)
            am_lo, am_hi = sqrt_interval((1 + a_h) * (1 + a_h) + t2, 60)
            z2_lo, z2_hi = sqrt_interval(1 + 4 * t2, 60)
            e_gap_lo = (l_lo - 1 + m_lo - g0) * Fraction(1, 2)
            e_gap_hi = (l_hi - 1 + m_hi - g0) * Fraction(1, 2)
            assert e_gap_lo >= t2 * Fraction(1, 6)
            assert e_gap_hi <= t2 * Fraction(1, 2)
            assert (l_hi - 1) + Fraction(g0, 2) * (m_hi - g0) <= 5 * e_gap_lo
            assert l_hi + a_h - am_lo <= e_gap_lo * Fraction(1, 10)
            assert (1 + z2_hi) * Fraction(1, 2) - l_lo <= t2 * Fraction(1, 2)
            curvature_checks += 1

    # 4. IR79a (A1) numerical margin checks (81a:53-58), pure rational with R_* >= 10^6
    a1_margin_checks = 0
    for r_star in (10 ** 6, 10 ** 9, 10 ** 12):
        # Worst-case values allowed by (A1): lam = beta = zeta = 1/R_*, C_mask = C_dim = R_*
        c0_inv = 10000 * r_star * r_star
        assert c0_inv <= r_star ** 3
        t_inv = c0_inv * 100 * (1005 + r_star)
        assert t_inv <= r_star ** 5
        e_gap_inv = 6 * (t_inv ** 2)
        assert e_gap_inv <= r_star ** 11
        # Check (A1) line 56-58 with B = R_*^1000 + 1 and rational upper bound log(x) <= x
        # Wait: use exact log(R_*) <= R_*^(1/2) (true since R_* >= 10^6) and log(4) < 2, log(2) < 1
        b_min = r_star ** 1000 + 1
        # log(4) < 2 < beta*lam*B/4 = B / (4 * R_*^2)
        assert 2 * 4 * (r_star ** 2) < b_min
        # G0*log(C_dim) + |MT_0| <= 2*R_* * R_* + 4*R_* < 19 * c0 * B
        assert (2 * r_star * r_star + 4 * r_star) * c0_inv < 19 * b_min
        # L_c + |MT_0| + s_A*log(C_dim) + (2w + e_gap)*log(2) <= R_*^3 + 4*R_* + 4*R_*^2 + 9*R_* < 85 * e_gap * B
        assert (r_star ** 3 + 4 * r_star * r_star + 13 * r_star) * e_gap_inv < 85 * b_min
        a1_margin_checks += 1

    # 5. IR77-U line 38 constant-ordering DAG topological sort check (strict acyclicity)
    dag_edges = [
        ("geom_s_rho_zeta", "packet_a0_beta_kappa"),
        ("geom_s_rho_zeta", "C1"),
        ("C1", "c2"),
        ("c2", "c1"),
        ("packet_a0_beta_kappa", "C2"),
        ("c2", "C2"),
        ("packet_a0_beta_kappa", "C7_C8"),
        ("C1", "C7_C8"),
        ("C2", "C6"),
        ("C7_C8", "C6"),
        ("C1", "c3_c4"),
        ("c1", "c3_c4"),
        ("packet_a0_beta_kappa", "c3_c4"),
        ("c3_c4", "D0"),
        ("C2", "D0"),
        ("C6", "D0"),
        ("C7_C8", "C3"),
        ("D0", "C3"),
        ("C3", "C4_C5_u0"),
        ("C6", "C4_C5_u0"),
        ("D0", "C4_C5_u0"),
    ]
    nodes = sorted({u for edge in dag_edges for u in edge})
    indeg = {u: 0 for u in nodes}
    adj: dict[str, list[str]] = {u: [] for u in nodes}
    for u, v in dag_edges:
        adj[u].append(v)
        indeg[v] += 1
    queue = [u for u in nodes if indeg[u] == 0]
    order: list[str] = []
    while queue:
        cur = queue.pop(0)
        order.append(cur)
        for nxt in adj[cur]:
            indeg[nxt] -= 1
            if indeg[nxt] == 0:
                queue.append(nxt)
    assert len(order) == len(nodes)
    pos = {u: idx for idx, u in enumerate(order)}
    # Verify explicitly that C6 precedes D0 and C7_C8 precedes C6 and C3 (79a:38, 79b:15)
    assert pos["C7_C8"] < pos["C6"] < pos["D0"] < pos["C3"] < pos["C4_C5_u0"]

    return {
        "rect_and_disp_checks": rect_and_disp_checks,
        "balanced_checks": balanced_checks,
        "curvature_checks": curvature_checks,
        "a1_margin_checks": a1_margin_checks,
        "dag_nodes_ordered": len(order),
    }


# ---------------------------------------------------------------------------
# MODULE 6: 8 substantive mutated failing negative controls (ZERO calls in try:)
# ---------------------------------------------------------------------------

def run_negative_controls() -> dict[str, int]:
    nc_passed = 0

    # NC1: Unrepaired IR79a line 139 (4*omega*A >= 2ms + 2) fails line 143/163 agreement cutoff (2*omega*A >= 2ms + 2)
    m_nc1 = 2
    s_nc1 = 3
    k_nc1 = m_nc1 * s_nc1  # k = A*omega = 6
    line139_lhs = 4 * k_nc1
    required_w = 2 * m_nc1 * s_nc1 + 2
    cutoff_w = 2 * k_nc1
    assert line139_lhs >= required_w  # Precondition: passes line 139!
    caught_nc1 = False
    try:
        assert cutoff_w >= required_w
    except AssertionError:
        caught_nc1 = True
    assert caught_nc1
    nc_passed += 1

    # NC2: Hermite matrix at small simulation prime ell = 3 <= M - 1 (M=4, nu=2) has a genuine 3-adic pole
    r_poly_42, _, _ = build_hermite_R_poly(4, 2)
    den_42 = 1
    for row in r_poly_42:
        for p in row:
            for c in p:
                den_42 = lcm_int(den_42, c.denominator)
    assert den_42 == 108
    ell_small = 3
    den_mod_ell_nc2 = den_42 % ell_small
    caught_nc2 = False
    try:
        assert den_mod_ell_nc2 != 0
    except AssertionError:
        caught_nc2 = True
    assert caught_nc2
    nc_passed += 1

    # NC3: Uncleared R_{t/tau} with non-unit tau = 5 at simulation prime ell = 5 > M-1 (M=3, nu=2) has a 5-adic pole
    r_poly_32, _, _ = build_hermite_R_poly(3, 2)
    n_32 = 6
    ell_nc3 = 5
    tau_nc3 = 5
    t_nc3 = 1
    uncleared_den = 1
    cleared_den = 1
    for i in range(n_32):
        for j in range(n_32):
            v_unc = poly_eval_frac(r_poly_32[i][j], Fraction(t_nc3, tau_nc3))
            v_clr = v_unc * (tau_nc3 ** (n_32 - 1))
            uncleared_den = lcm_int(uncleared_den, v_unc.denominator)
            cleared_den = lcm_int(cleared_den, v_clr.denominator)
    assert cleared_den % ell_nc3 != 0  # Precondition: cleared matrix is 5-integral
    unc_mod_ell_nc3 = uncleared_den % ell_nc3
    caught_nc3 = False
    try:
        assert unc_mod_ell_nc3 != 0
    except AssertionError:
        caught_nc3 = True
    assert caught_nc3
    nc_passed += 1

    # NC4: Truncated Taylor correction (b_s = 3 < deg = 5 at M=3, nu=2) fails congruence mod ell^bs
    # when shift t0 - t is NOT divisible by ell
    r_poly_nc4 = r_poly_32
    n_nc4 = n_32
    ell_nc4 = 5
    bs_nc4 = 3
    mod_nc4 = ell_nc4 ** bs_nc4
    t_nc4 = 2
    t0_bad = t_nc4 + 1  # Not divisible by 5!
    assert (t0_bad - t_nc4) % ell_nc4 != 0
    assert bs_nc4 < n_nc4
    max_bad_rem = 0
    for i in range(n_nc4):
        for j in range(n_nc4):
            p = r_poly_nc4[i][j]
            val_tilde = Fraction(0)
            for a_ord in range(bs_nc4):
                c_a = 1 if a_ord == 0 else pow(t0_bad - t_nc4, a_ord, mod_nc4)
                deriv_val = sum(
                    (p[d] * comb(d, a_ord) * (t_nc4 ** (d - a_ord)) for d in range(a_ord, len(p))),
                    Fraction(0),
                )
                val_tilde += c_a * deriv_val
            diff_val = val_tilde - poly_eval_frac(p, Fraction(t0_bad, 1))
            assert diff_val.denominator % ell_nc4 != 0
            rem = (diff_val.numerator * pow(diff_val.denominator, -1, mod_nc4)) % mod_nc4
            if rem > max_bad_rem:
                max_bad_rem = rem
    caught_nc4 = False
    try:
        assert max_bad_rem == 0
    except AssertionError:
        caught_nc4 = True
    assert caught_nc4
    nc_passed += 1

    # NC5: Naive invariance N^(1)(D,P;L) == N^(1)(D,P;F) fails under ramified extension Q(sqrt(2))/Q at p=2
    n1_down_nc5 = Fraction(1, 1)
    n1_up_nc5 = Fraction(1, 2)  # 2 = p^2 with e=2, f=1 -> f/deg = 1/2
    delta_diff_nc5 = Fraction(3, 2)  # v_p(D) = 3 -> 3/2
    assert n1_down_nc5 - n1_up_nc5 <= delta_diff_nc5  # Conservation law holds
    caught_nc5 = False
    try:
        assert n1_up_nc5 == n1_down_nc5
    except AssertionError:
        caught_nc5 = True
    assert caught_nc5
    nc_passed += 1

    # NC6: Tame different formula e - 1 undercounts wild ramification in Q(2^(1/3))/Q at p = 3
    wild_diff_exp_nc6 = 3
    tame_bound_nc6 = 2  # e - 1 = 3 - 1 = 2
    assert wild_diff_exp_nc6 <= tame_bound_nc6 + 3  # Serre wild bound e - 1 + v_w(e) = 5 holds
    caught_nc6 = False
    try:
        assert wild_diff_exp_nc6 <= tame_bound_nc6
    except AssertionError:
        caught_nc6 = True
    assert caught_nc6
    nc_passed += 1

    # NC7: Increasing TWO balanced allowances at once breaks omitted-root degree inequality (79a:208)
    old_nc7 = [1, 1, 1]
    new_bad_nc7 = [2, 2, 1]  # Two roots bumped instead of one
    omitted_sum_nc7 = sum(new_bad_nc7) - new_bad_nc7[2]  # 5 - 1 = 4
    old_sum_nc7 = sum(old_nc7)  # 3
    caught_nc7 = False
    try:
        assert omitted_sum_nc7 <= old_sum_nc7
    except AssertionError:
        caught_nc7 = True
    assert caught_nc7
    nc_passed += 1

    # NC8: IR43 disjoint-disk radii (1/2, |z|/4) overlap at close embedding z = 5/4 (|z-1| = 1/4 <= 1/2)
    z_close_nc8 = Fraction(5, 4)
    dist_nc8 = abs(z_close_nc8 - 1)
    assert dist_nc8 <= Fraction(1, 2)  # Precondition: close embedding
    sum_radii_nc8 = Fraction(1, 2) + z_close_nc8 * Fraction(1, 4)  # 1/2 + 5/16 = 13/16
    caught_nc8 = False
    try:
        assert sum_radii_nc8 <= dist_nc8
    except AssertionError:
        caught_nc8 = True
    assert caught_nc8
    nc_passed += 1

    assert nc_passed == 8
    return {"negative_controls_passed": nc_passed}


def main() -> None:
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    c1 = check_ir79a_cutoff_and_a2()
    c2 = check_hermite_denominators_and_clearing()
    c3 = check_base_change_and_ramification()
    c4 = check_boundary_contacts_and_ir44()
    c5 = check_ir77u_profiles_geometry_and_dag()
    c6 = run_negative_controls()
    all_counts = {}
    for d in (c1, c2, c3, c4, c5, c6):
        all_counts.update(d)
    total_positive = (
        c1["ir79a_band_counterexamples"]
        + c1["ir79a_harmonic_checks"]
        + c1["ir79a_full_tuple_counterexamples"]
        + c1["ir79a_b_vec_checks"]
        + c1["ir79a_r79a_checks"]
        + c1["ir79a_g_bound_checks"]
        + c1["ir79a_simplex_cell_checks"]
        + c1["ir79a_coh_induction_checks"]
        + c2["hermite_blocks"]
        + c2["tau_clearing_checks"]
        + c2["quad_clearing_checks"]
        + c2["row_identity_checks"]
        + c2["taylor_congruence_checks"]
        + c2["repair_congruence_checks"]
        + c2["discrepancy_checks"]
        + c3["base_change_extensions"]
        + c3["ramification_conservation_checks"]
        + c3["ir48_partition_checks"]
        + c4["ir48_princ_checks"]
        + c4["ir49_toroidal_checks"]
        + c4["ir44_blowup_val_checks"]
        + c4["ir44_nonclose_checks"]
        + c4["ir44_close_checks"]
        + c4["ir44_norm_order_checks"]
        + c5["rect_and_disp_checks"]
        + c5["balanced_checks"]
        + c5["curvature_checks"]
        + c5["a1_margin_checks"]
        + c5["dag_nodes_ordered"]
    )
    print("Transfer exact pure-stdlib audit complete")
    for key, val in all_counts.items():
        print(f"{key}={val}")
    print(f"total_positive_checks={total_positive}")
    print(f"total_negative_controls={c6['negative_controls_passed']}")
    print("verdict=counterexample")


if __name__ == "__main__":
    main()
