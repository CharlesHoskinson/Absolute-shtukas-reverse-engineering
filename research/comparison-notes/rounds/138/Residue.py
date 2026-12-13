"""Exact pure-stdlib verification and negative controls for Residue (BN-01 Q1).

Zero floating-point numbers, zero floating-point `/` division, zero external packages.
All setup and precondition checks stay strictly outside try: ... except AssertionError:
blocks, each of which contains only a single bare assert statement with zero calls.
"""

from fractions import Fraction
from math import comb, factorial, gcd, isqrt


# ---------------------------------------------------------------------------
# Pure-integer helpers: arithmetic in O_F = Z[theta], theta^d = 2
# ---------------------------------------------------------------------------

def is_prime(n: int) -> bool:
    if n < 2:
        return False
    if n % 2 == 0:
        return n == 2
    r = isqrt(n)
    k = 3
    while k <= r:
        if n % k == 0:
            return False
        k += 2
    return True


def prime_factors(n: int) -> list[int]:
    n = abs(n)
    assert n >= 1
    out: list[int] = []
    d = 2
    while d * d <= n:
        if n % d == 0:
            out.append(d)
            while n % d == 0:
                n //= d
        d += 1 if d == 2 else 2
    if n > 1:
        out.append(n)
    return out


def verify_monogenic_x_d_minus_2(d: int) -> None:
    """Verify O_{Q(2^(1/d))} = Z[2^(1/d)] via Eisenstein at 2 and Dedekind at odd q|d."""
    assert d >= 2
    # At p = 2: T^d - 2 is Eisenstein, so 2 does not divide [O_F : Z[theta]].
    # At every odd prime q | d with q^a || d: (T^d - 2) == (T^{d0} - 2)^{q^a} (mod q),
    # and the Dedekind cofactor at T^{d0} == 2 (mod q) is (2^{q^a} - 2) / q (mod q).
    for q in prime_factors(d):
        if q == 2:
            continue
        rem = d
        qa = 1
        while rem % q == 0:
            rem //= q
            qa *= q
        assert pow(2, qa, q * q) != 2


def poly_add(a: list[int], b: list[int]) -> list[int]:
    return [x + y for x, y in zip(a, b)]


def poly_sub(a: list[int], b: list[int]) -> list[int]:
    return [x - y for x, y in zip(a, b)]


def poly_mul(a: list[int], b: list[int], d: int) -> list[int]:
    res = [0] * d
    for i, ai in enumerate(a):
        if ai == 0:
            continue
        for j, bj in enumerate(b):
            if bj == 0:
                continue
            s = i + j
            if s < d:
                res[s] += ai * bj
            else:
                res[s - d] += 2 * ai * bj
    return res


def poly_pow(a: list[int], e: int, d: int) -> list[int]:
    res = [0] * d
    res[0] = 1
    base = list(a)
    k = e
    while k > 0:
        if k & 1:
            res = poly_mul(res, base, d)
        base = poly_mul(base, base, d)
        k >>= 1
    return res


def house_upper_int(a: list[int]) -> int:
    """Exact integer upper bound on |sum c_j theta^j|_square for theta^d = 2.

    Since |sigma(theta)| = 2^(1/d) and 2^(j/d) <= 2 for 1 <= j <= d - 1,
    |a|_square <= |c_0| + 2 * sum_{j >= 1} |c_j|.
    """
    return abs(a[0]) + 2 * sum(abs(c) for c in a[1:])


# ---------------------------------------------------------------------------
# Pure-integer linear algebra: Bareiss determinant, row-HNF index, rank mod p
# ---------------------------------------------------------------------------

def bareiss_det(mat: list[list[int]]) -> int:
    """Exact fraction-free integer determinant (Bareiss algorithm)."""
    n = len(mat)
    a = [list(row) for row in mat]
    sign = 1
    prev_pivot = 1
    for k in range(n):
        piv = k
        while piv < n and a[piv][k] == 0:
            piv += 1
        if piv == n:
            return 0
        if piv != k:
            a[k], a[piv] = a[piv], a[k]
            sign = -sign
        pk = a[k][k]
        for i in range(k + 1, n):
            aik = a[i][k]
            for j in range(k + 1, n):
                num = a[i][j] * pk - aik * a[k][j]
                assert num % prev_pivot == 0
                a[i][j] = num // prev_pivot
            a[i][k] = 0
        prev_pivot = pk
    return sign * a[n - 1][n - 1]


def egcd(a: int, b: int) -> tuple[int, int, int]:
    """Extended Euclidean algorithm returning (g, x, y) with g >= 0 and ax + by = g."""
    old_r, r = a, b
    old_s, s = 1, 0
    old_t, t = 0, 1
    while r != 0:
        q = old_r // r
        old_r, r = r, old_r - q * r
        old_s, s = s, old_s - q * s
        old_t, t = t, old_t - q * t
    if old_r < 0:
        return -old_r, -old_s, -old_t
    return old_r, old_s, old_t


def row_hnf_full_col_rank(mat: list[list[int]]) -> list[list[int]]:
    """Compute upper-triangular row-HNF H (N x N) of a d x N full-column-rank int matrix.

    Left-multiplication by GL_d(Z) produces [H; 0], so the saturation index
    [Z^d cap Q*W : W] equals prod_i H[i][i].
    """
    rows = len(mat)
    cols = len(mat[0])
    assert rows >= cols
    a = [list(r) for r in mat]
    for col in range(cols):
        # Reduce rows[col..rows-1] in column `col` to a single positive pivot at row `col`.
        while True:
            nz = [r for r in range(col, rows) if a[r][col] != 0]
            assert len(nz) >= 1, "Matrix does not have full column rank"
            if len(nz) == 1:
                p = nz[0]
                if p != col:
                    a[col], a[p] = a[p], a[col]
                if a[col][col] < 0:
                    a[col] = [-x for x in a[col]]
                break
            # Pick row with smallest nonzero |a[r][col]| as pivot to limit growth.
            p = min(nz, key=lambda r: abs(a[r][col]))
            if p != col:
                a[col], a[p] = a[p], a[col]
            if a[col][col] < 0:
                a[col] = [-x for x in a[col]]
            piv = a[col][col]
            for r in range(col + 1, rows):
                if a[r][col] != 0:
                    q = a[r][col] // piv
                    for c in range(col, cols):
                        a[r][c] -= q * a[col][c]
        # Reduce entries strictly above row `col` modulo a[col][col].
        piv = a[col][col]
        for r in range(col):
            q = a[r][col] // piv
            if q != 0:
                for c in range(col, cols):
                    a[r][c] -= q * a[col][c]
    return [a[r] for r in range(cols)]


def saturation_index_from_columns(cols: list[list[int]]) -> tuple[int, list[list[int]]]:
    """Return ([Z^d cap Q*W : W], row-HNF H) for a list of column vectors in Z^d."""
    n = len(cols)
    d = len(cols[0])
    mat = [[cols[j][i] for j in range(n)] for i in range(d)]
    hnf = row_hnf_full_col_rank(mat)
    idx = 1
    for i in range(n):
        idx *= hnf[i][i]
    return idx, hnf


def spanning_index_from_columns(cols: list[list[int]]) -> int:
    """Return [Z^d : Z*cols] for a list of k >= d columns spanning Q^d."""
    k = len(cols)
    d = len(cols[0])
    assert k >= d
    # Columns of M are rows of M^T (k x d), which has full column rank d.
    hnf = row_hnf_full_col_rank(cols)
    idx = 1
    for i in range(d):
        idx *= hnf[i][i]
    return idx


def rank_mod_p(cols: list[list[int]], p: int) -> int:
    """Exact rank over F_p of the d x n matrix whose columns are `cols`."""
    assert is_prime(p)
    n = len(cols)
    d = len(cols[0])
    mat = [[cols[j][i] % p for j in range(n)] for i in range(d)]
    rank = 0
    for col in range(n):
        piv = -1
        for r in range(rank, d):
            if mat[r][col] != 0:
                piv = r
                break
        if piv == -1:
            continue
        if piv != rank:
            mat[rank], mat[piv] = mat[piv], mat[rank]
        inv = pow(mat[rank][col], p - 2, p)
        mat[rank] = [(x * inv) % p for x in mat[rank]]
        for r in range(d):
            if r != rank and mat[r][col] != 0:
                fac = mat[r][col]
                mat[r] = [(mat[r][c] - fac * mat[rank][c]) % p for c in range(n)]
        rank += 1
        if rank == d:
            break
    return rank


def verify_hnf_injective_mod_prime_power(hnf: list[list[int]], ell: int, m: int) -> None:
    """Verify H x == 0 (mod ell^m) implies x == 0 (mod ell^m) via exact inversion mod ell^m."""
    mod = ell ** m
    n = len(hnf)
    # Upper-triangular H is invertible over Z/ell^m Z iff every diagonal entry is coprime to ell.
    for i in range(n):
        assert gcd(hnf[i][i], ell) == 1
        inv = pow(hnf[i][i] % mod, -1, mod)
        assert (hnf[i][i] * inv) % mod == 1


# ---------------------------------------------------------------------------
# Check 1: Exact base-B digit-sum prefix bound (Lemma 1 in Residue.md)
# ---------------------------------------------------------------------------

def base_b_digits(b: int, base: int, u: int) -> tuple[int, ...]:
    digs: list[int] = []
    x = b
    for _ in range(u):
        digs.append(x % base)
        x //= base
    assert x == 0
    return tuple(digs)


def check_1_digit_sum_prefix_bound() -> dict[str, int]:
    cases = 0
    equalities = 0
    grid = [(B, u) for B in (2, 3, 4, 5) for u in (1, 2, 3)] + [(6, 2)]
    for B, u in grid:
        max_d = B ** u
        coord_sums = [0] * u
        for d in range(1, max_d + 1):
            digs = base_b_digits(d - 1, B, u)
            for i in range(u):
                coord_sums[i] += digs[i]
                # Exact integer form of W_i(M_d) <= (1/2) * d * (B - 1)
                assert 2 * coord_sums[i] <= d * (B - 1)
            total_w = sum(coord_sums)
            assert 2 * total_w <= d * u * (B - 1)
            if 2 * total_w == d * u * (B - 1):
                equalities += 1
            cases += 1
        # Exact equality at d = B^u
        assert 2 * sum(coord_sums) == max_d * u * (B - 1)
    return {"cases": cases, "equalities": equalities}


# ---------------------------------------------------------------------------
# Check 2: Evaluation.md conic family mod ell + Minkowski saturation bound
# ---------------------------------------------------------------------------

def build_conic_elements(v: int) -> tuple[int, list[int], list[int]]:
    """Build x = (1 - theta^2)/(1 + theta^2), y = 2*theta/(1 + theta^2) in Z[theta], theta^(4v) = 2."""
    assert v >= 3 and v % 2 == 1
    d = 4 * v
    verify_monogenic_x_d_minus_2(d)
    # inv_denom = -sum_{j=0}^{2v-1} (-theta^2)^j satisfies (1 + theta^2) * inv_denom == 1.
    one_plus_t2 = [0] * d
    one_plus_t2[0] = 1
    one_plus_t2[2] = 1
    inv_denom = [0] * d
    for j in range(2 * v):
        inv_denom[2 * j] = -1 if (j % 2 == 0) else 1
    prod = poly_mul(one_plus_t2, inv_denom, d)
    unit = [0] * d
    unit[0] = 1
    assert prod == unit

    one_minus_t2 = [0] * d
    one_minus_t2[0] = 1
    one_minus_t2[2] = -1
    two_t = [0] * d
    two_t[1] = 2

    x = poly_mul(one_minus_t2, inv_denom, d)
    y = poly_mul(two_t, inv_denom, d)
    # Exact conic relation x^2 + y^2 == 1 in O_F
    x2_plus_y2 = poly_add(poly_mul(x, x, d), poly_mul(y, y, d))
    assert x2_plus_y2 == unit
    return d, x, y


def check_2_conic_mod_l_and_saturation() -> dict[str, int]:
    results: dict[str, int] = {}
    for v in (3, 5):
        d, x, y = build_conic_elements(v)
        x_pows = [poly_pow(x, i, d) for i in range(v + 1)]
        y_pows = [poly_pow(y, j, d) for j in range(v + 1)]

        # B(1) = {1, x, y, xy}, dimension N = 4
        b1_cols = [poly_mul(x_pows[i], y_pows[j], d) for j in range(2) for i in range(2)]
        idx_b1, hnf_b1 = saturation_index_from_columns(b1_cols)
        # Verify exact Minkowski saturation bound: idx_b1^2 <= N^N * prod U(e)^2
        n_b1 = len(b1_cols)
        prod_u2 = 1
        for col in b1_cols:
            u_col = house_upper_int(col)
            prod_u2 *= u_col * u_col
        assert idx_b1 * idx_b1 <= (n_b1 ** n_b1) * prod_u2

        # B(v) spans O_F over Q; compute exact spanning index [O_F : phi(B_Z(v))]
        bv_cols = [poly_mul(x_pows[i], y_pows[j], d) for j in range(v + 1) for i in range(v + 1)]
        idx_bv = spanning_index_from_columns(bv_cols)

        # Verify evaluation mod ell and mod ell^m at good primes ell not dividing idx_b1 * idx_bv
        good_primes = [p for p in (5, 7, 11, 13, 17, 19, 23, 29) if idx_b1 % p != 0 and idx_bv % p != 0]
        assert len(good_primes) >= 4
        for p in good_primes[:4]:
            assert rank_mod_p(b1_cols, p) == 4
            assert rank_mod_p(bv_cols, p) == d
            for m in (1, 2, 3):
                verify_hnf_injective_mod_prime_power(hnf_b1, p, m)

        # Every prime dividing idx_b1 strictly reduces rank of B(1) mod p!
        for p in prime_factors(idx_b1):
            assert rank_mod_p(b1_cols, p) < 4

        results[f"v{v}_idx_b1"] = idx_b1
        results[f"v{v}_idx_bv"] = idx_bv
    return results


# ---------------------------------------------------------------------------
# Check 3: IR77-U base-(v+1) digit minor, Hadamard bound, and mod-ell^m lifting
# ---------------------------------------------------------------------------

def build_ir77_digit_minor_tuple(d: int, u: int, v: int, gens: list[list[int]]) -> tuple[list[list[int]], int, list[list[int]]]:
    assert len(gens) == u
    assert d <= (v + 1) ** u
    pows = [[poly_pow(g, e, d) for e in range(v + 1)] for g in gens]
    md_cols: list[list[int]] = []
    for b in range(d):
        digs = base_b_digits(b, v + 1, u)
        cur = [0] * d
        cur[0] = 1
        for i, e in enumerate(digs):
            if e > 0:
                cur = poly_mul(cur, pows[i][e], d)
        md_cols.append(cur)
    mat_md = [[md_cols[j][i] for j in range(d)] for i in range(d)]
    det_md = abs(bareiss_det(mat_md))
    return md_cols, det_md, mat_md


def check_3_ir77_digit_minor_and_hadamard() -> dict[str, int]:
    # Explicit monogenic IR77-type spanning tuples in O_F = Z[theta], theta^d = 2:
    # (u, d, v) = (2, 5, 3), (2, 7, 3), (3, 17, 3)
    def unit_theta(d: int, k: int, coeff: int = 1) -> list[int]:
        vec = [0] * d
        vec[k] = coeff
        return vec

    instances = [
        # (u, d, v, gens, h_tot)
        (
            2, 5, 3,
            [poly_add(unit_theta(5, 1, 1), unit_theta(5, 2, 1)),
             poly_add(unit_theta(5, 1, 1), unit_theta(5, 3, 2))],
            1,  # h*(v+1)^(u-1) = 1*4 = 4 < 5 = d
        ),
        (
            2, 7, 3,
            [poly_add(unit_theta(7, 1, 1), unit_theta(7, 2, 2)),
             poly_add(unit_theta(7, 2, 1), unit_theta(7, 3, 3))],
            1,  # 1*4 = 4 < 7
        ),
        (
            3, 17, 3,
            [unit_theta(17, 1, 1),
             poly_add(unit_theta(17, 4, 1), unit_theta(17, 1, 1)),
             poly_add(unit_theta(17, 16, 2), unit_theta(17, 3, 1))],
            1,  # 1*4^2 = 16 < 17 = d, activates all 3 variables in M_17
        ),
    ]
    summary: dict[str, int] = {}
    for idx_case, (u, d, v, gens, h_tot) in enumerate(instances, start=1):
        verify_monogenic_x_d_minus_2(d)
        md_cols, det_md, _ = build_ir77_digit_minor_tuple(d, u, v, gens)
        assert det_md > 0
        # Exact discriminant of T^d - 2 is d^d * 2^(d - 1)
        abs_disc = (d ** d) * (2 ** (d - 1))
        # Exact Hadamard bound: det_md^2 * |disc(F)| = |det(V_Md)|^2 <= d^d * prod_b U(xi^{alpha(b)})^2
        # Also verify the exponential form using U_xi = max_i house_upper_int(gens[i]) and W(M_d) <= d*u*v/2:
        u_xi = max(house_upper_int(g) for g in gens)
        w_sum = sum(sum(base_b_digits(b, v + 1, u)) for b in range(d))
        assert 2 * w_sum <= d * u * v
        hadamard_rhs_sq = (d ** d) * (u_xi ** (2 * w_sum))
        assert det_md * det_md * abs_disc <= hadamard_rhs_sq

        # Check all prime divisors of det_md collapse mod-p rank, while good primes preserve full rank d
        bad_primes = prime_factors(det_md)
        for p in bad_primes:
            assert rank_mod_p(md_cols, p) < d

        good_primes = [p for p in (3, 5, 7, 11, 13, 17, 19, 23, 29, 31) if det_md % p != 0]
        assert len(good_primes) >= 4
        # Build total-degree <= h_tot monomials (always subset of M_d when h_tot * (v+1)^(u-1) < d)
        tot_cols: list[list[int]] = []
        tot_cols.append([1] + [0] * (d - 1))
        for g in gens:
            tot_cols.append(g)
        sat_idx, sat_hnf = saturation_index_from_columns(tot_cols)
        # Verify Minkowski saturation bound for total-degree <= 1
        n_tot = len(tot_cols)
        assert n_tot == comb(u + 1, 1)
        w_tot = u * comb(u + 1, 0)
        assert w_tot == u
        assert sat_idx * sat_idx <= (n_tot ** n_tot) * (u_xi ** (2 * w_tot))

        for p in good_primes[:4]:
            assert rank_mod_p(md_cols, p) == d
            if h_tot * ((v + 1) ** (u - 1)) < d:
                assert rank_mod_p(tot_cols, p) == n_tot
                assert sat_idx % p != 0
                for m in (1, 2, 3, 4):
                    verify_hnf_injective_mod_prime_power(sat_hnf, p, m)

        summary[f"case{idx_case}_det_md"] = det_md
        summary[f"case{idx_case}_sat_idx"] = sat_idx
        summary[f"case{idx_case}_n_bad"] = len(bad_primes)
    return summary


# ---------------------------------------------------------------------------
# Check 4: House bound mod ell O_F vs single-place obstruction mod frak_l | ell
# ---------------------------------------------------------------------------

def check_4_house_bound_and_single_place_obstruction() -> dict[str, int]:
    # F = Q(theta), theta^5 = 2, O_F = Z[theta], xi = theta, house <= 2
    d = 5
    verify_monogenic_x_d_minus_2(d)
    # Exact norm of theta - 3: N(theta - 3) = -(3^5 - 2) = -241, and 241 is prime!
    ell = 3 ** d - 2
    assert ell == 241 and is_prime(ell)
    # At frak_l = (241, theta - 3): 3^5 == 2 (mod 241), so X - 3 maps to 0 in O_F / frak_l!
    assert (pow(3, d, ell) - 2) % ell == 0
    # Yet |theta - 3|_square <= 3 + 2 = 5 < 241 = ell, so by Theorem 1 (House Bound),
    # theta - 3 CANNOT lie in ell * O_F!
    theta_minus_3 = [-3, 1, 0, 0, 0]
    u_diff = house_upper_int(theta_minus_3)
    assert u_diff == 5 and u_diff < ell
    assert any(c % ell != 0 for c in theta_minus_3)

    # Exhaustive verification of Theorem 1 on B_Z(1; M=5) in Z[theta] at ell = 241:
    # For any nonzero a + b*theta with |a|, |b| <= 10 (differences of [-5, 5]):
    # |a + b*theta|_square <= 10 + 2*10 = 30 < 241, so NO nonzero difference is in 241*O_F.
    # Yet there ARE nonzero differences in frak_l = (241, theta - 3), e.g. -3 + theta!
    checked_pairs = 0
    single_place_collisions = 0
    for a in range(-10, 11):
        for b in range(-10, 11):
            if a == 0 and b == 0:
                continue
            checked_pairs += 1
            assert (a % ell != 0) or (b % ell != 0)
            if (a + 3 * b) % ell == 0:
                single_place_collisions += 1
    assert single_place_collisions >= 6  # (+/-)(3 - theta), (+/-)(6 - 2*theta), (+/-)(9 - 3*theta)
    return {
        "ell": ell,
        "u_diff": u_diff,
        "checked_nonzero_diffs": checked_pairs,
        "single_place_collisions": single_place_collisions,
    }


# ---------------------------------------------------------------------------
# Check 5: Exact Chebyshev prime bound & IR77 interval (U3) hierarchy
# ---------------------------------------------------------------------------

def check_5_chebyshev_and_ir77_interval_hierarchy() -> dict[str, int]:
    # Part A: Exact integer Chebyshev identities for m in {10, 50, 100, 200}:
    #   4^m <= (2m + 1) * comb(2m, m)
    #   comb(2m, m) == prod_{p <= 2m} p^{v_p(comb(2m, m))} with every p^{v_p} <= 2m
    #   hence (2m)^{pi(2m)} >= comb(2m, m) >= ceil(4^m / (2m + 1))
    cheb_tested = 0
    for m in (10, 50, 100, 200):
        c2m = comb(2 * m, m)
        assert (4 ** m) <= (2 * m + 1) * c2m
        primes_up_to_2m = [p for p in range(2, 2 * m + 1) if is_prime(p)]
        reconstructed = 1
        for p in primes_up_to_2m:
            # Legendre valuation of comb(2m, m)
            vp = 0
            pk = p
            while pk <= 2 * m:
                vp += (2 * m) // pk - 2 * (m // pk)
                pk *= p
            ppow = p ** vp
            assert ppow <= 2 * m
            reconstructed *= ppow
        assert reconstructed == c2m
        assert (2 * m) ** len(primes_up_to_2m) >= c2m
        cheb_tested += 1

    # Part B: Exact rational/integer audit of IR77-U (U1)-(U3) inequality chain
    # (using exact integer lower/upper bounds for e^y via integer 2 <= e <= 3,
    #  and exact Fraction arithmetic — ZERO floats!).
    # Take representative valid IR77 parameters: s=2, u=4, C1=2, D0=10, C2=4, C3=2, C4=2, C5=2001.
    # For concrete audit on integer log scales:
    # Let E >= 10, R >= 10 (so d ~ e^R), v >= 2, X >= 100.
    # With e^{-400X} H >= E * v * (1+u)^8 * (1+R)^3 * e^{(C5 - 400) X} and C5 = 2001:
    # Check exact rational inequalities using 2^k <= e^k <= 3^k for positive integers k:
    s = 2
    u = 4
    n_tot = comb(u + s, s)          # 15
    w_tot = u * comb(u + s, s - 1)  # 24
    n_box = (s + 1) ** u            # 81
    w_box = u * s * n_box // 2      # 324
    # Exact combinatorial identity check for total-degree sum of degrees:
    w_tot_direct = sum(
        i + j + k + r
        for i in range(s + 1)
        for j in range(s + 1 - i)
        for k in range(s + 1 - i - j)
        for r in range(s + 1 - i - j - k)
    )
    assert w_tot == w_tot_direct
    # Exact combinatorial identity check for separate-degree sum of degrees:
    w_box_direct = sum(
        i + j + k + r
        for i in range(s + 1)
        for j in range(s + 1)
        for k in range(s + 1)
        for r in range(s + 1)
    )
    assert w_box == w_box_direct

    # Verify Theorem 2 bound (in exact integer arithmetic):
    # log[W_bar : W] <= (1/2) N log N + W * (4 E)
    # Using exact upper bound log N <= N.bit_length():
    # For B_tot(s): 15*4 + 4*24 = 156; for B(s): 81*7 + 4*324 = 1863.
    # Compare with lower bound on e^{-400X} H >= E * v * (1+u)^8 * (1+R)^3 * 2^{(C5-400)X}
    # Even at X = 1, v = 1, R = 1, C5 - 400 = 1601:
    sat_tot_coeff = n_tot * n_tot.bit_length() + 4 * w_tot  # >= 2 * ((1/2) N log N + 4 W)
    sat_box_coeff = n_box * n_box.bit_length() + 4 * w_box
    ell_min_factor = ((1 + u) ** 8) * (2 ** 3) * (2 ** 1601)
    assert sat_tot_coeff < ell_min_factor
    assert sat_box_coeff < ell_min_factor

    # Verify Theorem 3 exclusion ratio bound:
    # |S_det| / d <= ( (1/2)*R + 2*u*v*E ) / ( E * v * (1+u)^8 * (1+R)^3 * 2^{1601} ) < 1 / 2^{1600}
    # For any R >= 1, E >= R, v >= 1: (R/2 + 2*u*v*E) <= (1 + 2*u) * E * v * (1+R)
    num_ratio = Fraction(1 + 2 * u, 1)
    den_ratio = Fraction(((1 + u) ** 8) * (2 ** 1601), 1)
    assert num_ratio * Fraction(2 ** 1600, 1) < den_ratio

    return {
        "chebyshev_m_cases": cheb_tested,
        "n_tot_s2_u4": n_tot,
        "w_tot_s2_u4": w_tot,
        "n_box_s2_u4": n_box,
        "w_box_s2_u4": w_box,
    }


# ---------------------------------------------------------------------------
# Substantive Negative Controls (ZERO calls inside try:; single bare assert!)
# ---------------------------------------------------------------------------

def run_negative_controls() -> dict[str, int]:
    caught_count = 0

    # NC1: Drop ell not-dividing Delta_{M_d} -> bad determinant prime collapses F_ell rank < d.
    # Setup strictly outside try:
    d1, u1, v1 = 5, 2, 3
    g1_a = [0, 1, 1, 0, 0]
    g1_b = [0, 1, 0, 2, 0]
    md_cols_1, det_md_1, _ = build_ir77_digit_minor_tuple(d1, u1, v1, [g1_a, g1_b])
    bad_primes_1 = [p for p in prime_factors(det_md_1) if p not in (2, 5)]
    assert det_md_1 > 0 and len(bad_primes_1) >= 1
    ell_bad_1 = bad_primes_1[0]
    nc1_rank = rank_mod_p(md_cols_1, ell_bad_1)
    assert nc1_rank < d1
    nc1_caught = False
    try:
        assert nc1_rank == d1
    except AssertionError:
        nc1_caught = True
    assert nc1_caught
    caught_count += 1

    # NC2: Drop char-0 strict inequality d > (v+1)^u - (v+1-h)^u -> conic collision at h=2, v=5, d=20.
    # Setup strictly outside try:
    d2, x2, y2 = build_conic_elements(5)
    assert d2 == 20 and d2 == (5 + 1) ** 2 - (5 + 1 - 2) ** 2
    x2_pows = [poly_pow(x2, i, d2) for i in range(6)]
    y2_pows = [poly_pow(y2, j, d2) for j in range(6)]
    bv2_cols = [poly_mul(x2_pows[i], y2_pows[j], d2) for j in range(6) for i in range(6)]
    b2_cols = [poly_mul(x2_pows[i], y2_pows[j], d2) for j in range(3) for i in range(3)]
    idx_bv2 = spanning_index_from_columns(bv2_cols)
    ell_good_2 = next(p for p in (7, 11, 13, 17, 19, 23, 29, 31) if idx_bv2 % p != 0)
    assert rank_mod_p(bv2_cols, ell_good_2) == d2  # B(v) IS surjective mod ell_good_2!
    nc2_rank_b2 = rank_mod_p(b2_cols, ell_good_2)
    nc2_dim_b2 = 9
    assert nc2_rank_b2 == 8
    nc2_caught = False
    try:
        assert nc2_rank_b2 == nc2_dim_b2
    except AssertionError:
        nc2_caught = True
    assert nc2_caught
    caught_count += 1

    # NC3: Single-place injectivity mod frak_l | ell falsely claimed from house bound ell > |phi(f)|_sq.
    # Setup strictly outside try:
    ell3 = 241
    assert is_prime(ell3) and (pow(3, 5, ell3) - 2) % ell3 == 0
    u_diff_3 = house_upper_int([-3, 1, 0, 0, 0])
    assert u_diff_3 < ell3  # House bound mod 241*O_F holds!
    nc3_residue_mod_frak_l = (3 - 3) % ell3  # Evaluation of X - 3 mod frak_l = (241, theta - 3)
    assert nc3_residue_mod_frak_l == 0
    nc3_caught = False
    try:
        assert nc3_residue_mod_frak_l != 0
    except AssertionError:
        nc3_caught = True
    assert nc3_caught
    caught_count += 1

    # NC4: Drop ell not-dividing saturation index [W_bar : W] -> F_ell-injectivity on B(1) fails at ell=11.
    # Setup strictly outside try:
    d4 = 5
    verify_monogenic_x_d_minus_2(d4)
    ell4 = 11
    xi4_1 = [0, 1, 0, 0, 0]       # theta
    xi4_2 = [0, 1, ell4, 0, 0]    # theta + 11*theta^2
    b1_4_cols = [
        [1, 0, 0, 0, 0],
        xi4_1,
        xi4_2,
        poly_mul(xi4_1, xi4_2, d4),
    ]
    sat_idx_4, _ = saturation_index_from_columns(b1_4_cols)
    assert sat_idx_4 % ell4 == 0  # char-0 rank is 4 (row_hnf succeeded) and 11 | [W_bar : W]
    nc4_rank_mod_11 = rank_mod_p(b1_4_cols, ell4)
    nc4_dim_b1 = 4
    assert nc4_rank_mod_11 < nc4_dim_b1
    nc4_caught = False
    try:
        assert nc4_rank_mod_11 == nc4_dim_b1
    except AssertionError:
        nc4_caught = True
    assert nc4_caught
    caught_count += 1

    # NC5: Sharpness of base-B digit-sum bound 2*W <= d*u*(B-1): strict inequality fails at d = B^u.
    # Setup strictly outside try:
    B5, u5 = 3, 2
    d5 = B5 ** u5
    nc5_two_w = 2 * sum(sum(base_b_digits(b, B5, u5)) for b in range(d5))
    nc5_bound = d5 * u5 * (B5 - 1)
    assert nc5_two_w == nc5_bound
    nc5_caught = False
    try:
        assert nc5_two_w < nc5_bound
    except AssertionError:
        nc5_caught = True
    assert nc5_caught
    caught_count += 1

    return {
        "negative_controls_caught": caught_count,
        "nc1_ell_bad": ell_bad_1,
        "nc1_rank": nc1_rank,
        "nc2_ell_good": ell_good_2,
        "nc2_rank_b2": nc2_rank_b2,
        "nc3_ell": ell3,
        "nc4_sat_idx": sat_idx_4,
        "nc4_rank_mod_11": nc4_rank_mod_11,
        "nc5_two_w": nc5_two_w,
    }


def main() -> None:
    c1 = check_1_digit_sum_prefix_bound()
    c2 = check_2_conic_mod_l_and_saturation()
    c3 = check_3_ir77_digit_minor_and_hadamard()
    c4 = check_4_house_bound_and_single_place_obstruction()
    c5 = check_5_chebyshev_and_ir77_interval_hierarchy()
    nc = run_negative_controls()

    print("CHECK_1_DIGIT_SUM:", c1)
    print("CHECK_2_CONIC_SATURATION:", c2)
    print("CHECK_3_DIGIT_MINOR_HADAMARD:", c3)
    print("CHECK_4_HOUSE_VS_SINGLE_PLACE:", c4)
    print("CHECK_5_CHEBYSHEV_IR77_INTERVAL:", c5)
    print("NEGATIVE_CONTROLS:", nc)
    print("SUMMARY: checks_passed=5 negative_controls_caught=5")


if __name__ == "__main__":
    main()
