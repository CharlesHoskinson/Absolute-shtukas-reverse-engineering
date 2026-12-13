"""Simultaneous character profiles and destabilizing subbundles. See Semistable.md for assumptions."""

from fractions import Fraction
from itertools import combinations, product
import math


# ---------------------------------------------------------------------------
# Pure exact linear algebra and rank utilities (ZERO asserts inside helpers)
# ---------------------------------------------------------------------------


def mat_rank_q(rows):
    """Exact rank over Q of a matrix given as list of rows of int/Fraction."""
    if not rows or not rows[0]:
        return 0
    m = len(rows)
    n = len(rows[0])
    M = [[Fraction(x) for x in r] for r in rows]
    rk = 0
    for col in range(n):
        piv = None
        for r in range(rk, m):
            if M[r][col] != 0:
                piv = r
                break
        if piv is None:
            continue
        M[rk], M[piv] = M[piv], M[rk]
        pv = M[rk][col]
        M[rk] = [x / pv for x in M[rk]]
        for r in range(m):
            if r != rk and M[r][col] != 0:
                fac = M[r][col]
                M[r] = [M[r][c] - fac * M[rk][c] for c in range(n)]
        rk += 1
    return rk


def submat_rank(A, cols):
    """Exact rank over Q of the column submatrix A|_cols."""
    if not cols:
        return 0
    return mat_rank_q([[row[c] for c in cols] for row in A])


def full_spark_matrix(r, d):
    """Construct an explicit r x d full-spark Vandermonde matrix over Q."""
    return [[Fraction((c + 1) ** i) for c in range(d)] for i in range(r)]


def sparse_full_spark_matrix(r, support, d):
    """Construct an r x d matrix full-spark on `support` and 0 off `support`."""
    supp_pos = {col: idx + 1 for idx, col in enumerate(support)}
    rows = []
    for i in range(r):
        row = []
        for c in range(d):
            if c in supp_pos:
                row.append(Fraction(supp_pos[c] ** i))
            else:
                row.append(Fraction(0))
        rows.append(row)
    return rows


def all_proper_subsets(d):
    """All nonempty proper subsets I of {0, ..., d-1}."""
    res = []
    for ell in range(1, d):
        for comb in combinations(range(d), ell):
            res.append(comb)
    return res


def s031_slack_map(d, mats, weights):
    """Return dict I -> (lhs - rhs) = sum_j a_j rk(A_j|_I) - (|I|/d)*tau."""
    ranks = [submat_rank(A, range(d)) for A in mats]
    tau = sum(Fraction(r) * Fraction(a) for r, a in zip(ranks, weights))
    slacks = {}
    for I in all_proper_subsets(d):
        lhs = sum(Fraction(a) * submat_rank(A, I) for A, a in zip(mats, weights))
        rhs = Fraction(len(I), d) * tau
        slacks[I] = lhs - rhs
    return ranks, tau, slacks


def check_s031_pure(d, mats, weights):
    """Pure boolean predicate (no asserts): True iff (S03.1) holds for all I."""
    _, _, slacks = s031_slack_map(d, mats, weights)
    return all(val >= 0 for val in slacks.values())


def find_destabilizing_subset(d, mats, weights):
    """Return (I, rank_I, norm_deg_I, slope_excess) for most-violated subset, or None."""
    _, tau, slacks = s031_slack_map(d, mats, weights)
    best = None
    for I, slack in slacks.items():
        if slack < 0:
            # mu(E_I)/l0 - mu(E)/l0 = (-lhs/|I|) - (-tau/d) = -slack / |I| > 0
            excess = -slack / Fraction(len(I))
            cand = (excess, -len(I), I, slack)
            if best is None or cand > best:
                best = cand
    if best is None:
        return None
    excess, _, I, slack = best
    norm_deg_I = -(Fraction(len(I), d) * tau + slack)
    return (I, len(I), norm_deg_I, excess)


def circ_dist_mod_N(a, b, N):
    """Exact circular distance in Z/NZ between integers a and b."""
    diff = (a - b) % N
    return min(diff, N - diff)


def min_circ_sep_int(n_list, N):
    """Return m = min_{i != j} d_{Z/NZ}(n_i, n_j) for len(n_list) >= 2."""
    m = N
    d = len(n_list)
    for i in range(d):
        for j in range(i + 1, d):
            dist = circ_dist_mod_N(n_list[i], n_list[j], N)
            if dist < m:
                m = dist
    return m


def check_no_char_collision_pure(N, n_list, max_deg):
    """Pure boolean predicate: True iff monomials t^j e_i (0 <= j <= max_deg)
    have distinct mu_N characters (j - n_i) mod N across distinct indices i."""
    seen = {}
    for i, ni in enumerate(n_list):
        for j in range(max_deg + 1):
            ch = (j - ni) % N
            if ch in seen and seen[ch][0] != i:
                return False
            if ch not in seen:
                seen[ch] = (i, j)
    return True


def check_bundle_slope_semistable_pure(subbundle_slope, bundle_slope):
    """Pure boolean predicate: True iff subbundle_slope <= bundle_slope."""
    return Fraction(subbundle_slope) <= Fraction(bundle_slope)


def check_budget_feasible_pure(ranks, weights, tau_max):
    """Pure boolean predicate: True iff sum_j r_j a_j <= tau_max and all a_j >= 0."""
    ws = [Fraction(a) for a in weights]
    return all(a >= 0 for a in ws) and sum(Fraction(r) * a for r, a in zip(ranks, ws)) <= Fraction(tau_max)


def check_bundle_slope_destabilizes_pure(subbundle_slope, bundle_slope):
    """Pure boolean predicate: True iff subbundle_slope > bundle_slope."""
    return Fraction(subbundle_slope) > Fraction(bundle_slope)


def check_s032_identity_pure(d, ranks, flip_self_sign=False):
    """Pure boolean predicate checking the exact symbolic polynomial identity
    (1/(2d))*c1^2 - ch2 == sum_j l_j J_j -/+ sum_j r_j(d-r_j)/(2d) J_j^2
                           + (1/d) sum_{i<j} r_i r_j J_i J_j
    coefficient-by-coefficient over Q."""
    k = len(ranks)
    # Represent quadratic form coefficients in basis {l_j J_j, J_i J_j (i<=j)}
    # From ch1 = -sum r_j J_j, ch2 = -sum l_j J_j + sum (r_j/2) J_j^2:
    lhs_lJ = [Fraction(1) for _ in range(k)]
    lhs_JJ = {}
    for i in range(k):
        for j in range(i, k):
            if i == j:
                # (1/(2d)) * r_i^2 - r_i/2
                lhs_JJ[(i, i)] = Fraction(ranks[i] * ranks[i], 2 * d) - Fraction(ranks[i], 2)
            else:
                # (1/(2d)) * 2 * r_i * r_j
                lhs_JJ[(i, j)] = Fraction(ranks[i] * ranks[j], d)

    # S03.2 formula RHS:
    rhs_lJ = [Fraction(1) for _ in range(k)]
    rhs_JJ = {}
    sign_self = Fraction(1) if flip_self_sign else Fraction(-1)
    for i in range(k):
        for j in range(i, k):
            if i == j:
                rhs_JJ[(i, i)] = sign_self * Fraction(ranks[i] * (d - ranks[i]), 2 * d)
            else:
                rhs_JJ[(i, j)] = Fraction(ranks[i] * ranks[j], d)

    return lhs_lJ == rhs_lJ and lhs_JJ == rhs_JJ


def nullspace_basis_q(rows):
    """Return a basis of the right nullspace of matrix `rows` over Q."""
    if not rows:
        return []
    m = len(rows)
    n = len(rows[0])
    M = [[Fraction(x) for x in r] for r in rows]
    piv_cols = []
    rk = 0
    for col in range(n):
        piv = None
        for r in range(rk, m):
            if M[r][col] != 0:
                piv = r
                break
        if piv is None:
            continue
        M[rk], M[piv] = M[piv], M[rk]
        pv = M[rk][col]
        M[rk] = [x / pv for x in M[rk]]
        for r in range(m):
            if r != rk and M[r][col] != 0:
                fac = M[r][col]
                M[r] = [M[r][c] - fac * M[rk][c] for c in range(n)]
        piv_cols.append(col)
        rk += 1
    piv_set = set(piv_cols)
    free_cols = [c for c in range(n) if c not in piv_set]
    basis = []
    for fc in free_cols:
        vec = [Fraction(0)] * n
        vec[fc] = Fraction(1)
        for r, pc in enumerate(piv_cols):
            vec[pc] = -M[r][fc]
        basis.append(vec)
    return basis


# ---------------------------------------------------------------------------
# Exact rational Simplex LP solver (pure Fraction, Bland's rule)
# Solves: max c^T x  s.t.  A x <= b, x >= 0 (with b >= 0 so x = 0 is feasible)
# Returns (opt_val, primal_x, dual_y) with exact certification.
# ---------------------------------------------------------------------------


def simplex_max_exact(c, A, b):
    """Solve max c^T x s.t. A x <= b, x >= 0 (requires b >= 0) over Q.
    Returns (opt_val, x, y) where y >= 0 satisfies A^T y >= c and b^T y == c^T x.
    """
    m = len(A)
    n = len(c)
    # Tableau has m rows (constraints) + 1 objective row; n + m variables + RHS
    # Initial basis: slack variables n, n+1, ..., n+m-1
    T = []
    for i in range(m):
        row = [Fraction(A[i][j]) for j in range(n)]
        slacks = [Fraction(1) if j == i else Fraction(0) for j in range(m)]
        T.append(row + slacks + [Fraction(b[i])])
    # Objective row: -c for decision vars, 0 for slacks, 0 for RHS
    obj = [-Fraction(c[j]) for j in range(n)] + [Fraction(0)] * (m + 1)
    T.append(obj)
    basis = [n + i for i in range(m)]

    max_iters = 5000
    for _ in range(max_iters):
        # Bland's rule: smallest index column with negative reduced cost
        enter = None
        for col in range(n + m):
            if T[m][col] < 0:
                enter = col
                break
        if enter is None:
            break
        # Minimum ratio test (Bland's tie-break: smallest basis var index)
        leave = None
        best_ratio = None
        for i in range(m):
            aij = T[i][enter]
            if aij > 0:
                ratio = T[i][n + m] / aij
                if (
                    leave is None
                    or ratio < best_ratio
                    or (ratio == best_ratio and basis[i] < basis[leave])
                ):
                    best_ratio = ratio
                    leave = i
        if leave is None:
            raise ValueError("Unbounded LP")
        # Pivot on (leave, enter)
        piv = T[leave][enter]
        T[leave] = [val / piv for val in T[leave]]
        for i in range(m + 1):
            if i != leave and T[i][enter] != 0:
                fac = T[i][enter]
                T[i] = [T[i][col] - fac * T[leave][col] for col in range(n + m + 1)]
        basis[leave] = enter
    else:
        raise RuntimeError("Simplex iteration limit reached")

    x = [Fraction(0)] * n
    for i in range(m):
        if basis[i] < n:
            x[basis[i]] = T[i][n + m]
    # Dual variables are the final reduced costs in the slack columns
    y = [T[m][n + i] for i in range(m)]
    opt_val = T[m][n + m]
    return opt_val, x, y


def solve_s031_lp(d, mats, obj_c, tau_max):
    """Maximize obj_c^T a over P_{Delta}(mats) with total weight <= tau_max.
    Constraints in A a <= b form:
      row 0: sum_j r_j a_j <= tau_max
      rows 1..2^d-2: sum_j (|I|*r_j - d*rk(A_j|_I)) a_j <= 0
    Returns (opt_val, a_star, lam_star, y_subsets_dict, subsets, ranks).
    """
    k = len(mats)
    ranks = [submat_rank(A, range(d)) for A in mats]
    subsets = all_proper_subsets(d)
    A_lp = [[Fraction(r) for r in ranks]]
    b_lp = [Fraction(tau_max)]
    for I in subsets:
        ell = len(I)
        row = [Fraction(ell * ranks[j] - d * submat_rank(mats[j], I)) for j in range(k)]
        A_lp.append(row)
        b_lp.append(Fraction(0))
    opt_val, a_star, y_all = simplex_max_exact(obj_c, A_lp, b_lp)
    lam_star = y_all[0]
    y_subsets = {I: y_all[idx + 1] for idx, I in enumerate(subsets) if y_all[idx + 1] > 0}
    return opt_val, a_star, lam_star, y_subsets, subsets, ranks


def verify_s031_lp_certificate(d, mats, obj_c, tau_max, opt_val, a_star, lam_star, y_subsets):
    """Independently verify primal feasibility, dual feasibility, strong duality,
    and complementary slackness of an S03.1 LP solution."""
    k = len(mats)
    ranks, tau, slacks = s031_slack_map(d, mats, a_star)
    assert all(a >= 0 for a in a_star), "Primal nonnegativity failed"
    assert tau <= tau_max, "Separation budget exceeded"
    assert all(s >= 0 for s in slacks.values()), "S03.1 primal constraint violated"
    assert lam_star >= 0, "Dual lambda < 0"
    assert all(y >= 0 for y in y_subsets.values()), "Dual y_I < 0"
    # Dual feasibility: lam * r_j - sum_I y_I * (d*rk(A_j|_I) - |I|*r_j) >= c_j
    for j in range(k):
        lhs = lam_star * ranks[j]
        for I, yI in y_subsets.items():
            cIj = Fraction(d * submat_rank(mats[j], I) - len(I) * ranks[j])
            lhs -= yI * cIj
        assert lhs >= Fraction(obj_c[j]), f"Dual feasibility failed at j={j}"
        # Complementary slackness for primal var a_j
        if a_star[j] > 0:
            assert lhs == Fraction(obj_c[j]), f"Complementary slackness failed at j={j}"
    # Complementary slackness for constraints
    if lam_star > 0:
        assert tau == tau_max, "Budget complementary slackness failed"
    for I, yI in y_subsets.items():
        assert yI > 0 and slacks[I] == 0, f"Subset complementary slackness failed at I={I}"
    # Strong duality
    primal_obj = sum(Fraction(c) * a for c, a in zip(obj_c, a_star))
    dual_obj = lam_star * Fraction(tau_max)
    assert primal_obj == opt_val == dual_obj, "Strong duality gap nonzero"
    return True


def find_edmonds_basis_certificate(d, mats, weights):
    """Construct an exact rational Edmonds polymatroid basis-load certificate:
    probability distributions p^(j) over column bases B of A_j such that
    sum_j a_j sum_{B: i in B} p^(j)_B == tau / d for every coordinate i in [d].
    Uses exact Phase-I Simplex over Q (zero floats).
    """
    k = len(mats)
    ranks = [submat_rank(A, range(d)) for A in mats]
    tau = sum(Fraction(r) * Fraction(a) for r, a in zip(ranks, weights))
    active = [j for j in range(k) if weights[j] > 0]
    bases_per_j = {}
    for j in active:
        rj = ranks[j]
        Blist = [B for B in combinations(range(d), rj) if submat_rank(mats[j], B) == rj]
        assert Blist, f"Matrix {j} has no basis of rank {rj}"
        bases_per_j[j] = Blist

    # Variables: p_{j, B} >= 0 for j in active, B in bases_per_j[j].
    # Equalities:
    #   (1) for each j in active: sum_B p_{j,B} = 1  (|active| eqs)
    #   (2) for each i in 0..d-1: sum_j a_j sum_{B: i in B} p_{j,B} = tau/d  (d eqs)
    # Solve feasibility via Phase-I LP:
    #   Add nonnegative artificial variables s_e >= 0 for each equality e (RHS >= 0)
    #   Minimize sum s_e  <=>  Maximize -sum s_e  s.t.  M p + s <= rhs  (wait: exact equality!)
    # Cleaner: split each equality M p = rhs into M p + s = rhs, s >= 0,
    # and enforce M p <= rhs in simplex_max_exact! Then max (1^T (M p)) s.t. M p <= rhs, p >= 0
    # achieves sum(rhs) IFF M p == rhs! (Because M p <= rhs => 1^T M p <= 1^T rhs, equality iff M p == rhs!)
    # Wait: that trick works with ZERO artificial variables because every entry of M and rhs is >= 0!
    var_index = []
    for j in active:
        for B in bases_per_j[j]:
            var_index.append((j, B))
    nv = len(var_index)
    A_eq = []
    b_eq = []
    # Probability normalization equations
    for j in active:
        row = [Fraction(1) if vj == j else Fraction(0) for vj, _ in var_index]
        A_eq.append(row)
        b_eq.append(Fraction(1))
    # Coordinate load equations
    target_load = tau / Fraction(d)
    for i in range(d):
        row = [
            Fraction(weights[vj]) if i in vB else Fraction(0)
            for vj, vB in var_index
        ]
        A_eq.append(row)
        b_eq.append(target_load)
    # Objective: maximize sum_e (A_eq p)_e subject to A_eq p <= b_eq, p >= 0
    c_obj = [sum(A_eq[e][v] for e in range(len(A_eq))) for v in range(nv)]
    target_sum = sum(b_eq)
    opt_val, p_vec, _ = simplex_max_exact(c_obj, A_eq, b_eq)
    assert opt_val == target_sum, f"Edmonds basis decomposition failed: {opt_val} != {target_sum}"

    # Verify exact certificate independently
    cert = {j: {} for j in active}
    for (j, B), pv in zip(var_index, p_vec):
        assert pv >= 0
        if pv > 0:
            cert[j][B] = pv
    for j in active:
        assert sum(cert[j].values()) == Fraction(1)
    for i in range(d):
        load_i = sum(
            Fraction(weights[j]) * sum(pv for B, pv in cert[j].items() if i in B)
            for j in active
        )
        assert load_i == target_load, f"Coordinate load mismatch at i={i}"
    return cert


# ---------------------------------------------------------------------------
# Verification Suites
# ---------------------------------------------------------------------------


def run_suite_1_characters():
    """Suite 1: Circle packing, mu_N-eigensection non-collision at deg <= m-1,
    and sharpness collision at deg = m."""
    circle_checks = 0
    noncollision_checks = 0
    sharpness_checks = 0

    # 1a & 1b & 1c: Test equally spaced AND unevenly spaced character tuples
    for d in range(2, 8):
        # Equally spaced: N = d, n = (0, 1, ..., d-1)
        N = d
        n_eq = tuple(range(d))
        m = min_circ_sep_int(n_eq, N)
        assert Fraction(m, N) == Fraction(1, d)
        circle_checks += 1
        assert check_no_char_collision_pure(N, n_eq, m - 1)
        noncollision_checks += 1
        assert not check_no_char_collision_pure(N, n_eq, m)
        sharpness_checks += 1

    # Exhaustive check over non-uniform configurations for small (d, N)
    for d, N in [(2, 7), (2, 12), (3, 7), (3, 10), (3, 12), (4, 9), (4, 12), (5, 11), (6, 13)]:
        # Fix n_0 = 0 by rotation invariance; sample all strictly increasing tuples
        # with distinct mod-N values (for small N) or structured non-uniform tuples
        if math.comb(N - 1, d - 1) <= 250:
            tuples = [(0,) + comb for comb in combinations(range(1, N), d - 1)]
        else:
            # Structured non-uniform families covering tight gaps m=1,2,...
            tuples = []
            for gap in range(1, N // d + 1):
                # Pack first d-1 closely at spacing `gap`
                cand = tuple(i * gap for i in range(d))
                if cand[-1] < N:
                    tuples.append(cand)
                # Wrapped-around closest pair (0, ..., N - gap)
                cand_w = tuple(i * gap for i in range(d - 1)) + (N - gap,)
                if len(set(cand_w)) == d:
                    tuples.append(cand_w)
        for n_list in tuples:
            m = min_circ_sep_int(n_list, N)
            assert m >= 1
            # Circle packing: m / N <= 1 / d
            assert Fraction(m, N) <= Fraction(1, d)
            circle_checks += 1
            # Non-collision for deg <= m-1 (proves H^0(P^1_t, V_t((m-1)infty)) = 0)
            assert check_no_char_collision_pure(N, n_list, m - 1)
            noncollision_checks += 1
            # Sharpness at deg = m (a closest pair collides in character)
            assert not check_no_char_collision_pure(N, n_list, m)
            sharpness_checks += 1

    return {
        "circle_checks": circle_checks,
        "noncollision_checks": noncollision_checks,
        "sharpness_checks": sharpness_checks,
    }


def run_suite_2_s031_and_s032():
    """Suite 2: Reproduce check_support.js full-spark check, verify S03.2 symbolic
    Chern-character identity + IR42 §8 sign check, and check non-full-spark
    self-semistable matrices with Edmonds basis certificates."""
    # 2a: Exact reproduction of check_support.js:18-20
    js_rank_checks = 0
    for d in range(2, 101):
        for r in range(1, d + 1):
            for ell in range(0, d + 1):
                assert d * min(r, ell) >= r * ell
                js_rank_checks += 1
    assert js_rank_checks == 343398

    # 2b: Exact symbolic S03.2 identity across d in 2..8 and multi-rank tuples
    s032_identity_checks = 0
    for d in range(2, 9):
        for k in range(1, 5):
            for ranks in product(range(1, d + 1), repeat=k):
                if k == 4 and d > 4:
                    continue
                assert check_s032_identity_pure(d, ranks, flip_self_sign=False)
                s032_identity_checks += 1

    # Exact IR42 §8 sign check (44-two-modifications.md:255-259) with ZERO floats:
    # a=1, b=11^3=1331, c=1332, d=2, theta=(0, 1/3), lambda=(1, -1/11), alpha=1/6, beta=1/12
    a, b = 1, 11 ** 3
    c = a + b
    assert c == 1332 and math.gcd(a, b) == 1
    theta = (Fraction(0), Fraction(1, 3))
    lam = (Fraction(1), Fraction(-1, 11))
    alpha, beta = Fraction(1, 6), Fraction(1, 12)
    # Separation check: ||theta_2 - theta_1||_{R/Z} = 1/3 >= (alpha+beta)/2 = 1/8
    sep = min(abs(theta[1] - theta[0]), 1 - abs(theta[1] - theta[0]))
    assert sep == Fraction(1, 3) >= (alpha + beta) / 2
    # P^2 = |lam_1|^2 |z|^{-2 theta_1} + |lam_2|^2 |z|^{-2 theta_2}
    # Here |z| = 1/11^3, so |z|^{-2/3} = 11^2, |lam_2|^2 = 1/11^2 -> P^2 = 1 + 1 = 2!
    P_sq = Fraction(1) + (lam[1] ** 2) * Fraction(11 ** 2)
    assert P_sq == Fraction(2)
    # Valuations m_p:
    # p = 11 (divides ab): v_11(z) = -3.
    #   i=1: v_11(1) - 0*(-3) = 0; i=2: v_11(-1/11) - (1/3)*(-3) = -1 + 1 = 0 => m_11 = 0.
    m_11 = min(Fraction(0) - theta[0] * (-3), Fraction(-1) - theta[1] * (-3))
    assert m_11 == Fraction(0)
    # p | c = 1332 = 2^2 * 3^2 * 37 (p does not divide ab):
    #   lam_2 - lam_1 = -12/11 = -(2^2 * 3)/11.
    #   p=2: min(0 + (1/6)*2, 2) = 1/3; p=3: min(0 + (1/6)*2, 1) = 1/3; p=37: min(0 + 1/6, 0) = 0.
    assert 1332 == (2 ** 2) * (3 ** 2) * 37
    diff_lam = lam[1] - lam[0]
    assert diff_lam == Fraction(-12, 11)
    m_2 = min(Fraction(0) + alpha * 2, Fraction(2))
    m_3 = min(Fraction(0) + alpha * 2, Fraction(1))
    m_37 = min(Fraction(0) + alpha * 1, Fraction(0))
    assert m_2 == Fraction(1, 3) and m_3 == Fraction(1, 3) and m_37 == Fraction(0)
    # H_cal = (1/2) log(2) - (1/3) log(6) < 0 <=> 2^3 < 6^2 (exact integer check!)
    assert 2 ** 3 < 6 ** 2
    ir42_sign_checks = 1

    # 2c: Non-full-spark self-semistable matrices + Edmonds basis certificates
    non_fs_self_checks = 0
    # Block-diagonal rank-2 on d=4: [[1,1,0,0],[0,0,1,1]]
    A_blk = [[1, 1, 0, 0], [0, 0, 1, 1]]
    assert submat_rank(A_blk, (0, 1)) == 1 < 2  # genuinely NOT full spark
    assert check_s031_pure(4, [A_blk], [Fraction(1, 2)])
    find_edmonds_basis_certificate(4, [A_blk], [Fraction(1, 2)])
    non_fs_self_checks += 1

    # Block-diagonal rank-3 on d=6: three blocks of size 2
    A_blk6 = [
        [1, 1, 0, 0, 0, 0],
        [0, 0, 1, 1, 0, 0],
        [0, 0, 0, 0, 1, 1],
    ]
    assert submat_rank(A_blk6, (0, 1)) == 1 < 2  # NOT full spark
    assert check_s031_pure(6, [A_blk6], [Fraction(1, 3)])
    find_edmonds_basis_certificate(6, [A_blk6], [Fraction(1, 3)])
    non_fs_self_checks += 1

    # Regular cyclic sparse rank-1 families on d=3..6, support size s=1..d-1
    for d in range(3, 7):
        for s in range(1, d):
            cyc_mats = []
            for start in range(d):
                supp = [(start + t) % d for t in range(s)]
                cyc_mats.append(sparse_full_spark_matrix(1, supp, d))
            weights = [Fraction(1, d) for _ in range(d)]
            assert check_s031_pure(d, cyc_mats, weights)
            find_edmonds_basis_certificate(d, cyc_mats, weights)
            non_fs_self_checks += 1

    return {
        "js_rank_checks": js_rank_checks,
        "s032_identity_checks": s032_identity_checks,
        "ir42_sign_checks": ir42_sign_checks,
        "non_fs_self_checks": non_fs_self_checks,
    }


def run_suite_3_strongest_profiles():
    """Suite 3: Exact strongest multiplicity profiles with Farkas/LP duality
    and Edmonds polymatroid basis-load certificates (Theorems 2, 3B, 3C, 4)."""
    thm3b_cases = 0
    thm3b_nonuniform_cases = 0
    thm3b_self_semistable_cases = 0
    thm3c_flag_cases = 0
    thm4_multi_cases = 0
    edmonds_certs = 0

    # 3a: Theorem 3B — Exhaustive verification over 3 <= d <= 6, 1 <= r <= k < d, 1 <= s <= d-1
    for d in range(3, 7):
        tau_max = Fraction(1)  # optimal equally spaced characters Delta = 1/d
        for k in range(1, d):
            supp = list(range(k))
            for r in range(1, k + 1):
                A = sparse_full_spark_matrix(r, supp, d)
                # Compute s=1 optimum first to verify universal dominance
                B1 = full_spark_matrix(1, d)
                a_star_s1_expected = Fraction(k, d * r) * tau_max
                for s in range(1, d):
                    B = full_spark_matrix(s, d)
                    # Closed-form formula from Theorem 3B:
                    # worst deficit-to-surplus ratio rho(A; B)
                    best_rho = None
                    best_I = None
                    for I in all_proper_subsets(d):
                        delta_I = Fraction(r * len(I), d) - Fraction(submat_rank(A, I))
                        sigma_I = Fraction(min(s, len(I))) - Fraction(s * len(I), d)
                        assert sigma_I > 0
                        rho_I = delta_I / sigma_I
                        if best_rho is None or rho_I > best_rho:
                            best_rho = rho_I
                            best_I = I
                    assert best_rho > 0
                    a_formula = tau_max / (Fraction(r) + Fraction(s) * best_rho)
                    b_formula = best_rho * a_formula
                    # Check exact phase transition at s = d - k!
                    if s <= d - k:
                        assert Fraction(r) * a_formula == Fraction(k, d) * tau_max
                    else:
                        assert Fraction(r) * a_formula == Fraction(d - s, d) * tau_max
                        assert Fraction(r) * a_formula < Fraction(k, d) * tau_max
                    # Universal dominance of s=1 balancer
                    assert a_formula <= a_star_s1_expected

                    # Verify closed-form 2-constraint Farkas dual certificate directly
                    delta_star = Fraction(r * len(best_I), d) - Fraction(submat_rank(A, best_I))
                    sigma_star = Fraction(min(s, len(best_I))) - Fraction(s * len(best_I), d)
                    denom = Fraction(r) * sigma_star + Fraction(s) * delta_star
                    lam_cf = sigma_star / denom
                    # Note: S03.1 LP uses c_{I,j} = d*rk - |I|*r, so y_LP = (s / d) / denom
                    y_cf = Fraction(s, d) / denom
                    verify_s031_lp_certificate(
                        d, [A, B], [1, 0], tau_max,
                        a_formula, [a_formula, b_formula], lam_cf, {best_I: y_cf},
                    )

                    # Cross-check against exact rational Simplex LP solver
                    opt_val, a_lp, lam_lp, y_lp, _, _ = solve_s031_lp(d, [A, B], [1, 0], tau_max)
                    assert opt_val == a_formula
                    assert a_lp == [a_formula, b_formula]
                    verify_s031_lp_certificate(d, [A, B], [1, 0], tau_max, opt_val, a_lp, lam_lp, y_lp)
                    thm3b_cases += 1

                # Also verify Edmonds basis certificate for s=1 optimum on every (d, k, r)
                find_edmonds_basis_certificate(d, [A, B1], [a_star_s1_expected, Fraction(d - k, d)])
                edmonds_certs += 1

    # 3a-extra: Theorem 3B on NON-UNIFORM structured target matrices (parallel cols, no zero cols!)
    nonuniform_targets = [
        # d=5, rank 2, NO zero columns, 4 parallel cols {0,1,2,3}, col 4 indep:
        # tight at I*={0,1,2,3}: delta=3/5, sigma=1/5 -> rho=3 -> a*=1/5, b*=3/5
        (5, [[1, 1, 1, 1, 0], [0, 0, 0, 0, 1]], Fraction(1, 5), (0, 1, 2, 3)),
        # d=6, rank 3, NO zero columns, 4 parallel cols {0,1,2,3}, cols 4,5 indep:
        # tight at I*={0,1,2,3}: delta=1, sigma=1/3 -> rho=3 -> a*=1/6, b*=1/2
        (6, [[1, 1, 1, 1, 0, 0], [0, 0, 0, 0, 1, 0], [0, 0, 0, 0, 0, 1]], Fraction(1, 6), (0, 1, 2, 3)),
        # d=5, rank 3, sparse + parallel cols (e1, e1, e2, e3, 0):
        # I={4} gives rho=3/4 (a<=4/15), but I*={0,1,4} gives rho=2 -> a*=1/5, b*=2/5!
        (5, [[1, 1, 0, 0, 0], [0, 0, 1, 0, 0], [0, 0, 0, 1, 0]], Fraction(1, 5), (0, 1, 4)),
    ]
    for d, A, expected_opt, expected_I in nonuniform_targets:
        B1 = full_spark_matrix(1, d)
        r = submat_rank(A, range(d))
        opt_val, a_lp, lam_lp, y_lp, _, _ = solve_s031_lp(d, [A, B1], [1, 0], Fraction(1))
        # Compare with closed-form Theorem 3B (s=1):
        # tau_max * min(1/r, min_{rk(A|_I) < r} (d - |I|) / (d * (r - rk(A|_I))))
        inner_vals = [
            Fraction(d - len(I), d * (r - submat_rank(A, I)))
            for I in all_proper_subsets(d)
            if submat_rank(A, I) < r
        ]
        cf_val = min([Fraction(1, r)] + inner_vals)
        assert opt_val == cf_val == expected_opt
        assert expected_I in y_lp
        verify_s031_lp_certificate(d, [A, B1], [1, 0], Fraction(1), opt_val, a_lp, lam_lp, y_lp)
        find_edmonds_basis_certificate(d, [A, B1], a_lp)
        edmonds_certs += 1
        thm3b_nonuniform_cases += 1

    # 3a-self: Theorem 3B self-semistable boundary cases (rho* <= 0), verifying the exact
    # capped formula a*(A; B1) = tau_max * min(1/r, min_{rk(A|_I) < r} (d-|I|)/(d*(r-rk(A|_I))))
    self_semistable_specs = [
        # (d, A, expected_rho_max, expected_inner_min_or_None)
        # d=4, r=2 full-spark: rho* = -2/3 < 0, inner min = 3/4 > 1/2 = 1/r!
        (4, full_spark_matrix(2, 4), Fraction(-2, 3), Fraction(3, 4)),
        # d=4, r=1 full-spark: rho* = -1 < 0, inner index set is EMPTY!
        (4, full_spark_matrix(1, 4), Fraction(-1), None),
        # d=5, r=3 full-spark: rho* = -1/2 < 0, inner min = 2/5 > 1/3 = 1/r!
        (5, full_spark_matrix(3, 5), Fraction(-1, 2), Fraction(2, 5)),
        # d=4, r=2 block-diagonal [[1,1,0,0],[0,0,1,1]]: rho* = 0, inner min = 1/2 == 1/r!
        (4, [[1, 1, 0, 0], [0, 0, 1, 1]], Fraction(0), Fraction(1, 2)),
    ]
    for d, A, exp_rho, exp_inner in self_semistable_specs:
        B1 = full_spark_matrix(1, d)
        r = submat_rank(A, range(d))
        rho_max = max(
            (Fraction(r * len(I), d) - Fraction(submat_rank(A, I))) / (Fraction(1) - Fraction(len(I), d))
            for I in all_proper_subsets(d)
        )
        assert rho_max == exp_rho and rho_max <= 0
        inner_vals = [
            Fraction(d - len(I), d * (r - submat_rank(A, I)))
            for I in all_proper_subsets(d)
            if submat_rank(A, I) < r
        ]
        if exp_inner is None:
            assert inner_vals == []
        else:
            assert min(inner_vals) == exp_inner
        cf_val = min([Fraction(1, r)] + inner_vals)
        assert cf_val == Fraction(1, r)
        opt_val, a_lp, lam_lp, y_lp, _, _ = solve_s031_lp(d, [A, B1], [1, 0], Fraction(1))
        assert opt_val == cf_val == Fraction(1, r)
        assert a_lp == [Fraction(1, r), Fraction(0)]
        verify_s031_lp_certificate(d, [A, B1], [1, 0], Fraction(1), opt_val, a_lp, lam_lp, y_lp)
        find_edmonds_basis_certificate(d, [A, B1], a_lp)
        edmonds_certs += 1
        thm3b_self_semistable_cases += 1

    # 3b: Theorem 3C — Nested flag of rank-1 supports S_1 subset ... subset S_k = [d]
    flag_specs = [
        (4, [(0,), (0, 1), (0, 1, 2, 3)], [5, 3, 1]),
        (5, [(0,), (0, 1), (0, 1, 2), (0, 1, 2, 3, 4)], [9, 6, 4, 1]),
        (6, [(0, 1), (0, 1, 2, 3), (0, 1, 2, 3, 4, 5)], [7, 4, 2]),
        (6, [(0,), (0, 1), (0, 1, 2), (0, 1, 2, 3), (0, 1, 2, 3, 4), (0, 1, 2, 3, 4, 5)], [12, 10, 7, 5, 2, 1]),
    ]
    for d, flag, obj_c in flag_specs:
        mats = [sparse_full_spark_matrix(1, S, d) for S in flag]
        sizes = [len(S) for S in flag]
        # Dominant profile a*_m = (s_m - s_{m-1}) / d
        prev = 0
        a_dom = []
        for sm in sizes:
            a_dom.append(Fraction(sm - prev, d))
            prev = sm
        # Explicit Abel-summation dual certificate:
        # y_{S_m^c} = (c_m - c_{m+1}) / d  for m=0..k-2;
        # lam = (1/d) * sum_j c_j * (s_j - s_{j-1})
        y_abel = {}
        for m in range(len(flag) - 1):
            diff_c = Fraction(obj_c[m] - obj_c[m + 1])
            assert diff_c > 0
            Im = tuple(i for i in range(d) if i not in flag[m])
            y_abel[Im] = diff_c / Fraction(d)
        lam_abel = sum(Fraction(obj_c[m]) * a_dom[m] for m in range(len(flag)))
        opt_expected = lam_abel
        verify_s031_lp_certificate(d, mats, obj_c, Fraction(1), opt_expected, a_dom, lam_abel, y_abel)
        # Cross-check with Simplex
        opt_lp, a_lp, lam_lp, y_lp, _, _ = solve_s031_lp(d, mats, obj_c, Fraction(1))
        assert opt_lp == opt_expected and a_lp == a_dom
        find_edmonds_basis_certificate(d, mats, a_dom)
        edmonds_certs += 1
        thm3c_flag_cases += 1

    # 3c: Theorem 4 — Simultaneous multirow LPs with multi-subset binding duals
    # Case M1 (d=5, k=3): A1 rank 2 on {0,1,2}, A2 rank 2 on {1,2,3}, A3 rank 1 full-support
    A1_m1 = [[1, 0, 1, 0, 0], [0, 1, 1, 0, 0]]
    A2_m1 = [[0, 1, 0, 1, 0], [0, 0, 1, 1, 0]]
    A3_m1 = [[1, 1, 1, 1, 1]]
    mats_m1 = [A1_m1, A2_m1, A3_m1]

    # M1a: Symmetric target objective c = (1, 1, 0) -> unique opt a* = (1/5, 1/5, 1/5), val = 2/5
    opt_m1a, a_m1a, lam_m1a, y_m1a, _, _ = solve_s031_lp(5, mats_m1, [1, 1, 0], Fraction(1))
    assert opt_m1a == Fraction(2, 5) and a_m1a == [Fraction(1, 5), Fraction(1, 5), Fraction(1, 5)]
    verify_s031_lp_certificate(5, mats_m1, [1, 1, 0], Fraction(1), opt_m1a, a_m1a, lam_m1a, y_m1a)
    # Explicit 1-subset dual check: lam=2/5, y_{(4,)}=1/10
    verify_s031_lp_certificate(5, mats_m1, [1, 1, 0], Fraction(1), Fraction(2, 5), a_m1a, Fraction(2, 5), {(4,): Fraction(1, 10)})
    find_edmonds_basis_certificate(5, mats_m1, a_m1a)
    edmonds_certs += 1
    thm4_multi_cases += 1

    # M1b: Asymmetric target objective c = (3, 2, 0) -> unique opt a* = (1/5, 1/5, 1/5), val = 1,
    # certified by 2 binding subsets {(4,): 1/10, (3, 4): 1/5} and lam = 1!
    opt_m1b, a_m1b, lam_m1b, y_m1b, _, _ = solve_s031_lp(5, mats_m1, [3, 2, 0], Fraction(1))
    assert opt_m1b == Fraction(1) and a_m1b == [Fraction(1, 5), Fraction(1, 5), Fraction(1, 5)]
    verify_s031_lp_certificate(5, mats_m1, [3, 2, 0], Fraction(1), opt_m1b, a_m1b, lam_m1b, y_m1b)
    verify_s031_lp_certificate(
        5, mats_m1, [3, 2, 0], Fraction(1), Fraction(1), a_m1b,
        Fraction(1), {(4,): Fraction(1, 10), (3, 4): Fraction(1, 5)},
    )
    thm4_multi_cases += 1

    # Case M2 (d=6, k=4): Three overlapping sparse rank-2 blocks + rank-1 balancer
    # A1 on {0,1,2}, A2 on {2,3,4}, A3 on {0,3,4}, A4 full-support rank-1 (col 5 uncovered by A1..A3)
    mats_m2 = [
        sparse_full_spark_matrix(2, [0, 1, 2], 6),
        sparse_full_spark_matrix(2, [2, 3, 4], 6),
        sparse_full_spark_matrix(2, [0, 3, 4], 6),
        full_spark_matrix(1, 6),
    ]
    obj_m2 = [5, 4, 3, 0]
    opt_m2, a_m2, lam_m2, y_m2, _, _ = solve_s031_lp(6, mats_m2, obj_m2, Fraction(1))
    assert opt_m2 == Fraction(23, 12)
    assert a_m2 == [Fraction(1, 4), Fraction(1, 6), Fraction(0), Fraction(1, 6)]
    verify_s031_lp_certificate(6, mats_m2, obj_m2, Fraction(1), opt_m2, a_m2, lam_m2, y_m2)
    verify_s031_lp_certificate(
        6, mats_m2, obj_m2, Fraction(1), Fraction(23, 12), a_m2,
        Fraction(23, 12), {(5,): Fraction(1, 4), (3, 5): Fraction(1, 6)},
    )
    assert len(y_m2) >= 2  # genuinely multi-subset dual certificate
    find_edmonds_basis_certificate(6, mats_m2, a_m2)
    edmonds_certs += 1
    thm4_multi_cases += 1

    # 3d: Theorem 2 — Multi-subset Farkas infeasibility with NO single failing subset
    # d=5, A1 rank 4 on {0,2,3,4} (zero on col 1), A2 rank 2 full-spark on {0,1,2,3} (zero on col 4)
    A1_inf = [
        [1, 0, 0, 0, 0],
        [0, 0, 1, 0, 0],
        [0, 0, 0, 1, 0],
        [0, 0, 0, 0, 1],
    ]
    A2_inf = [
        [1, 0, 1, 1, 0],
        [0, 1, 1, 2, 0],
    ]
    assert submat_rank(A1_inf, range(5)) == 4
    assert submat_rank(A2_inf, range(5)) == 2
    # Check EVERY proper nonempty subset I has max(c_{I,1}, c_{I,2}) > 0!
    farkas_subset_checks = 0
    for I in all_proper_subsets(5):
        c1 = 5 * submat_rank(A1_inf, I) - 4 * len(I)
        c2 = 5 * submat_rank(A2_inf, I) - 2 * len(I)
        assert max(c1, c2) >= 1, f"Unexpected nonpositive subset {I}: {(c1, c2)}"
        farkas_subset_checks += 1
    assert farkas_subset_checks == 30
    # Verify exact 2-subset Farkas certificate y_{(1,4)} = 1, y_{(4,)} = 2:
    # c_{(1,4)} = (-3, 1), c_{(4,)} = (1, -2) -> 1*(-3,1) + 2*(1,-2) = (-1, -3) < (0, 0)
    c_14 = (5 * submat_rank(A1_inf, (1, 4)) - 4 * 2, 5 * submat_rank(A2_inf, (1, 4)) - 2 * 2)
    c_4 = (5 * submat_rank(A1_inf, (4,)) - 4 * 1, 5 * submat_rank(A2_inf, (4,)) - 2 * 1)
    assert c_14 == (-3, 1) and c_4 == (1, -2)
    farkas_vec = (1 * c_14[0] + 2 * c_4[0], 1 * c_14[1] + 2 * c_4[1])
    assert farkas_vec == (-1, -3) and farkas_vec[0] < 0 and farkas_vec[1] < 0
    # Confirm LP max(a1 + a2) == 0 on P_{1/5}(A1_inf, A2_inf)
    opt_inf, a_inf, _, _, _, _ = solve_s031_lp(5, [A1_inf, A2_inf], [1, 1], Fraction(1))
    assert opt_inf == Fraction(0) and a_inf == [Fraction(0), Fraction(0)]
    # Check 101 nonzero rational profiles (a1, a2) -> every one destabilized by E_{(4,)} or E_{(1,4)}
    infeas_grid_destab = 0
    for num in range(0, 101):
        a1 = Fraction(num, 100)
        a2 = Fraction(100 - num, 100)
        _, _, slacks = s031_slack_map(5, [A1_inf, A2_inf], [a1, a2])
        assert slacks[(4,)] < 0 or slacks[(1, 4)] < 0
        infeas_grid_destab += 1

    return {
        "thm3b_cases": thm3b_cases,
        "thm3b_nonuniform_cases": thm3b_nonuniform_cases,
        "thm3b_self_semistable_cases": thm3b_self_semistable_cases,
        "thm3c_flag_cases": thm3c_flag_cases,
        "thm4_multi_cases": thm4_multi_cases,
        "edmonds_certs": edmonds_certs,
        "farkas_subset_checks": farkas_subset_checks,
        "infeas_grid_destab": infeas_grid_destab,
        "saved_m1": (mats_m1, a_m1b, Fraction(1), {(4,): Fraction(1, 10), (3, 4): Fraction(1, 5)}),
        "saved_m2": (mats_m2, obj_m2, opt_m2, a_m2, y_m2),
        "saved_inf": (A1_inf, A2_inf),
    }


def run_suite_4_destabilizing_subbundles(saved):
    """Suite 4: Explicit destabilizing subbundles for minimal strict relaxations
    of (a) S03.1 facets, (b) circular separation Delta_theta < tau/d (non-wrapped
    and wrapped), (c) sharpness non-necessity control, and (d) character multiplicity."""
    facet_relax_checks = 0
    sep_relax_checks = 0
    sharpness_ctrl_checks = 0
    char_mult_checks = 0

    eps = Fraction(1, 1000000)

    # 4a-1: Minimal relaxations of Theorem 3B optima (both budget-preserving & fixed-balancer)
    for d in range(3, 7):
        B1 = full_spark_matrix(1, d)
        for k in range(1, d):
            for r in range(1, k + 1):
                A = sparse_full_spark_matrix(r, list(range(k)), d)
                a_star = Fraction(k, d * r)
                b_star = Fraction(d - k, d)
                I_star = tuple(range(k, d))  # S^c, size d - k
                # Budget-preserving relaxation: (a* + eps, b* - r*eps)
                a_bp = [a_star + eps, b_star - r * eps]
                assert a_bp[1] >= 0
                assert r * a_bp[0] + a_bp[1] == Fraction(1)
                _, _, slacks_bp = s031_slack_map(d, [A, B1], a_bp)
                assert slacks_bp[I_star] == -Fraction(r) * eps < 0
                excess_bp = -slacks_bp[I_star] / Fraction(len(I_star))
                assert excess_bp == Fraction(r, d - k) * eps > 0
                dest_bp = find_destabilizing_subset(d, [A, B1], a_bp)
                assert dest_bp is not None and dest_bp[3] >= excess_bp > 0
                facet_relax_checks += 1
                # Fixed-balancer relaxation: (a* + eps, b*)
                a_fb = [a_star + eps, b_star]
                _, _, slacks_fb = s031_slack_map(d, [A, B1], a_fb)
                delta_star = Fraction(r * (d - k), d)
                assert slacks_fb[I_star] == -delta_star * eps < 0
                excess_fb = -slacks_fb[I_star] / Fraction(len(I_star))
                assert excess_fb == Fraction(r, d) * eps > 0
                dest_fb = find_destabilizing_subset(d, [A, B1], a_fb)
                assert dest_fb is not None and dest_fb[3] >= excess_fb > 0
                facet_relax_checks += 1

    # 4a-2: Minimal relaxations of Theorem 4 multi-matrix optima (M1b and M2)
    mats_m1, a_m1b, z_m1b, y_m1b = saved["saved_m1"]
    obj_m1b = [3, 2, 0]
    y_sum_m1b = sum(y_m1b.values())
    # Test multiple budget-preserving improving directions v with c^T v > 0, r^T v <= 0
    for v in [
        (Fraction(1), Fraction(0), Fraction(-2)),
        (Fraction(0), Fraction(1), Fraction(-2)),
        (Fraction(1), Fraction(-1), Fraction(0)),
        (Fraction(2), Fraction(-1), Fraction(-2)),
    ]:
        assert sum(obj_m1b[j] * v[j] for j in range(3)) > 0
        assert 2 * v[0] + 2 * v[1] + v[2] <= 0
        a_pert = [a_m1b[j] + eps * v[j] for j in range(3)]
        assert all(x >= 0 for x in a_pert)
        _, _, slacks = s031_slack_map(5, mats_m1, a_pert)
        # Theorem 4 guarantees at least one I in supp(y_m1b) destabilizes with quantitative bound!
        gap = sum(Fraction(obj_m1b[j]) * a_pert[j] for j in range(3)) - z_m1b
        assert gap > 0
        # Remember LP used c_I = d * slack, so max_{I in I*} (-d*slack_I) >= gap / sum(y_I)
        best_I = min(y_m1b.keys(), key=lambda I: slacks[I])
        assert slacks[best_I] < 0
        assert -Fraction(5) * slacks[best_I] >= gap / y_sum_m1b
        excess = -slacks[best_I] / Fraction(len(best_I))
        assert excess >= gap / (Fraction(5 * len(best_I)) * y_sum_m1b) > 0
        facet_relax_checks += 1

    mats_m2, obj_m2, z_m2, a_m2, y_m2 = saved["saved_m2"]
    y_sum_m2 = sum(y_m2.values())
    for v in [
        (Fraction(1), Fraction(0), Fraction(0), Fraction(-2)),
        (Fraction(0), Fraction(1), Fraction(0), Fraction(-2)),
        (Fraction(0), Fraction(0), Fraction(1), Fraction(-2)),
        (Fraction(1), Fraction(-1), Fraction(0), Fraction(0)),
    ]:
        assert sum(obj_m2[j] * v[j] for j in range(4)) > 0
        assert 2 * v[0] + 2 * v[1] + 2 * v[2] + v[3] <= 0
        a_pert = [a_m2[j] + eps * v[j] for j in range(4)]
        assert all(x >= 0 for x in a_pert)
        _, _, slacks = s031_slack_map(6, mats_m2, a_pert)
        gap = sum(Fraction(obj_m2[j]) * a_pert[j] for j in range(4)) - z_m2
        assert gap > 0
        best_I = min(y_m2.keys(), key=lambda I: slacks[I])
        assert slacks[best_I] < 0
        assert -Fraction(6) * slacks[best_I] >= gap / y_sum_m2
        facet_relax_checks += 1

    # 4b: Minimal circular-separation relaxations Delta_theta < tau / d (while S03.1 holds!)
    # Both non-wrapped (n_{i1} - n_{i2} = m) and wrapped (n_{i1} - n_{i2} = m - N) cases!
    for d in range(2, 7):
        N = 3 * d
        # Non-wrapped (normalized theta_i in [0, 1), i.e. 0 <= n_i < N):
        # n = (0, 2, 3, ..., 3*(d-1)-1) -> min gap m = 2, Delta = 2/(3d) < 1/d
        n_nw = [0, 2] + [3 * i for i in range(2, d)]
        assert all(0 <= ni < N for ni in n_nw)
        m_nw = min_circ_sep_int(n_nw, N)
        assert m_nw == 2 and n_nw[1] - n_nw[0] == m_nw
        Delta_nw = Fraction(m_nw, N)
        tau_rel = d * Delta_nw + eps  # minimal strict relaxation of tau <= d*Delta
        assert tau_rel <= Fraction(1)
        # Single full-spark rank-1 modification A1 = (1, ..., 1) satisfies ALL of S03.1:
        A1 = full_spark_matrix(1, d)
        assert check_s031_pure(d, [A1], [tau_rel])
        # Explicit destabilizer W = O_C * (t^m e_1 - e_0):
        # Verify mu_N equivariance: char(t^m e_1) = m - n_1 = 2 - 2 = 0 == 0 - n_0 = char(e_0) mod N
        assert (m_nw - n_nw[1]) % N == (0 - n_nw[0]) % N
        # In X_i frame: t^m e_1 - e_0 = t^{m - n_1} X_1 - t^{-n_0} X_0 = t^0 (X_1 - X_0) -> A1(X_1 - X_0) = 0!
        assert m_nw - n_nw[1] == -n_nw[0]
        assert A1[0][1] * 1 + A1[0][0] * (-1) == 0
        # Normalized slope of W is -m/N = -Delta_nw > -tau_rel/d = mu(E)/l0!
        assert -Delta_nw > -tau_rel / Fraction(d)
        assert (-Delta_nw) - (-tau_rel / Fraction(d)) == eps / Fraction(d)
        sep_relax_checks += 1

        # Wrapped case (normalized theta_i in [0, 1), i.e. 0 <= n_i < N):
        # n_0 = 0, n_{d-1} = N - 2 (n_0 - n_{d-1} = m - N = 2 - N)
        # IR42 two-modification aligned full-spark case: A1 = (1,...,1) at T=1,
        # A2 = (1, ..., z) at T=z (with z = -2/3, so lam_{d-1} = z * lam_0 != 0!).
        n_w = [3 * i for i in range(d - 1)] + [N - 2]
        assert all(0 <= ni < N for ni in n_w)
        m_w = min_circ_sep_int(n_w, N)
        assert m_w == 2 and n_w[0] - n_w[d - 1] == m_w - N
        Delta_w = Fraction(m_w, N)
        alpha_w = (d * Delta_w + eps) / 2
        beta_w = (d * Delta_w + eps) / 2
        z_val = Fraction(-2, 3)
        A2_w = [[Fraction(1) if i < d - 1 else z_val for i in range(d)]]
        assert check_s031_pure(d, [A1, A2_w], [alpha_w, beta_w])
        # Section s(t) = t^2 e_0 - e_{d-1}:
        # Check mu_N equivariance: (2 - 0) mod N == (0 - (N-2)) mod N
        assert (m_w - n_w[0]) % N == (0 - n_w[d - 1]) % N
        # In X_i frame: t^2 X_0 - t^{-(N-2)} X_{d-1} = t^{-(N-2)} (T X_0 - X_{d-1})!
        assert (m_w - n_w[0]) - (-n_w[d - 1]) == N  # exact T = t^N factor!
        # Check A1 at T=1 (a_1 <= 1 => T == 1 mod J_1): 1*1 - 1 = 0
        assert alpha_w <= 1 and beta_w <= 1
        assert A1[0][0] * 1 + A1[0][d - 1] * (-1) == 0
        # Check A2 at T=z (a_2 <= 1 => T == z mod J_2): z*1 - z = 0
        assert A2_w[0][0] * z_val + A2_w[0][d - 1] * (-1) == 0
        # Normalized slope of W = V is -Delta_w > -(alpha_w + beta_w)/d!
        assert (-Delta_w) - (-(alpha_w + beta_w) / Fraction(d)) == eps / Fraction(d)
        sep_relax_checks += 1

    # 4c: Sharpness non-necessity control for Delta_theta < tau/d:
    # d=2, theta=(0,0) (Delta=0), A1=(1,1) on D (alpha=1/2), A2=(1,-1) on F (beta=1/2)
    # Basis u1 = e1 - e2 (in ker A1, A2(u1)=2), u2 = e1 + e2 (in ker A2, A1(u2)=2)
    # => E = O(-F)*u1 + O(-D)*u2, summand slopes (-beta, -alpha) = (-1/2, -1/2) => semistable!
    A1_sh = [[Fraction(1), Fraction(1)]]
    A2_sh = [[Fraction(1), Fraction(-1)]]
    u1, u2 = [Fraction(1), Fraction(-1)], [Fraction(1), Fraction(1)]
    assert A1_sh[0][0] * u1[0] + A1_sh[0][1] * u1[1] == 0
    assert A2_sh[0][0] * u1[0] + A2_sh[0][1] * u1[1] == 2
    assert A1_sh[0][0] * u2[0] + A1_sh[0][1] * u2[1] == 2
    assert A2_sh[0][0] * u2[0] + A2_sh[0][1] * u2[1] == 0
    # Equal multiplicities: max(-beta, -alpha) == -(alpha+beta)/2 => semistable
    al, be = Fraction(1, 2), Fraction(1, 2)
    assert max(-be, -al) == -(al + be) / 2
    sharpness_ctrl_checks += 1
    # Any tiny asymmetry alpha = 1/2 + eps, beta = 1/2 - eps immediately destabilizes via O(-F)*u1!
    al2, be2 = Fraction(1, 2) + eps, Fraction(1, 2) - eps
    assert -be2 > -(al2 + be2) / 2 and (-be2) - (-(al2 + be2) / 2) == eps
    sharpness_ctrl_checks += 1

    # 4d: Repeated normalized character theta_i = theta in [0, 1) (equal n_i in {0..N-1})
    # with multiplicity mu > sum_j rank(A_j|_{I_theta}) => degree-0 constant destabilizer
    for mu in [3, 4, 5]:
        d = mu + 1
        N_cm = 6
        # Normalized representatives: first mu indices share n_i = 1 (theta = 1/6 in [0, 1)), last has n_d = 4
        n_cm = [1] * mu + [4]
        assert all(0 <= ni < N_cm for ni in n_cm)
        assert len(set(n_cm[:mu])) == 1  # equal normalized n_i on I_theta => deg 0 in e_i-frame!
        # Generic distinct nonzero lambda_i for IR42 (k=2, r1=r2=1)
        A1_cm = [[Fraction(1) for _ in range(d)]]
        A2_cm = [[Fraction(i + 2) for i in range(d)]]  # all distinct, nonzero
        stacked_sub = [[A1_cm[0][i] for i in range(mu)], [A2_cm[0][i] for i in range(mu)]]
        ns = nullspace_basis_q(stacked_sub)
        assert len(ns) == mu - 2 >= 1
        v = ns[0]
        assert any(x != 0 for x in v)
        # Since n_i = 1 on all of I_theta, sum v_i X_i = t^1 * (sum v_i e_i) spans O_C * (sum v_i e_i) of deg 0!
        assert sum(A1_cm[0][i] * v[i] for i in range(mu)) == 0
        assert sum(A2_cm[0][i] * v[i] for i in range(mu)) == 0
        char_mult_checks += 1

    return {
        "facet_relax_checks": facet_relax_checks,
        "sep_relax_checks": sep_relax_checks,
        "sharpness_ctrl_checks": sharpness_ctrl_checks,
        "char_mult_checks": char_mult_checks,
    }


def run_suite_5_negative_controls(saved):
    """Suite 5: 8 substantive mutated failing negative controls.
    CRITICAL DISCIPLINE: ALL setup & precondition assertions are STRICTLY OUTSIDE
    each `try: ... except AssertionError:` block; ONLY a single `assert` invoking
    a pure no-assert predicate appears inside `try:`.
    """
    nc_caught = 0

    # --- NC1: Mutated Theorem 3B profile pushed 1/10000 past facet optimum ---
    A_nc1 = sparse_full_spark_matrix(2, [0, 1, 2], 5)
    B_nc1 = full_spark_matrix(1, 5)
    a_ok_nc1 = [Fraction(3, 10), Fraction(2, 5)]
    a_mut_nc1 = [Fraction(3, 10) + Fraction(1, 10000), Fraction(2, 5) - Fraction(2, 10000)]
    assert check_s031_pure(5, [A_nc1, B_nc1], a_ok_nc1)
    assert 2 * a_mut_nc1[0] + a_mut_nc1[1] == Fraction(1)
    caught_1 = False
    try:
        assert check_s031_pure(5, [A_nc1, B_nc1], a_mut_nc1), "NC1: mutated profile violates S03.1"
    except AssertionError:
        caught_1 = True
    assert caught_1
    nc_caught += 1

    # --- NC2: Mutated mu_N-eigensection degree bound m-1 -> m ---
    N_nc2, n_nc2 = 12, (0, 3, 6, 9)
    m_nc2 = min_circ_sep_int(n_nc2, N_nc2)
    assert m_nc2 == 3
    assert check_no_char_collision_pure(N_nc2, n_nc2, m_nc2 - 1)
    caught_2 = False
    try:
        assert check_no_char_collision_pure(N_nc2, n_nc2, m_nc2), "NC2: deg m admits cross-index collision"
    except AssertionError:
        caught_2 = True
    assert caught_2
    nc_caught += 1

    # --- NC3: Mutated Farkas-infeasible d=5, k=2 pair claiming nonzero profile ---
    A1_inf, A2_inf = saved["saved_inf"]
    assert all(
        max(5 * submat_rank(A1_inf, I) - 4 * len(I), 5 * submat_rank(A2_inf, I) - 2 * len(I)) >= 1
        for I in all_proper_subsets(5)
    )
    a_mut_nc3 = [Fraction(1, 6), Fraction(1, 6)]
    caught_3 = False
    try:
        assert check_s031_pure(5, [A1_inf, A2_inf], a_mut_nc3), "NC3: Farkas-infeasible pair fails S03.1"
    except AssertionError:
        caught_3 = True
    assert caught_3
    nc_caught += 1

    # --- NC4: Mutated rank-s balancer claiming s=4 attains s=1 optimum when s > d-k ---
    A_nc4 = sparse_full_spark_matrix(2, [0, 1, 2], 5)
    B1_nc4 = full_spark_matrix(1, 5)
    B4_nc4 = full_spark_matrix(4, 5)
    assert check_s031_pure(5, [A_nc4, B1_nc4], [Fraction(3, 10), Fraction(2, 5)])
    assert check_s031_pure(5, [A_nc4, B4_nc4], [Fraction(1, 10), Fraction(1, 5)])
    a_mut_nc4 = [Fraction(3, 10), Fraction(1, 10)]  # 2*(3/10) + 4*(1/10) = 1
    assert 2 * a_mut_nc4[0] + 4 * a_mut_nc4[1] == Fraction(1)
    caught_4 = False
    try:
        assert check_s031_pure(5, [A_nc4, B4_nc4], a_mut_nc4), "NC4: s=4 balancer cannot support a=3/10"
    except AssertionError:
        caught_4 = True
    assert caught_4
    nc_caught += 1

    # --- NC5: Mutated circular separation ceiling (Delta_theta = 2/9 < 1/3 = tau/d) ---
    N_nc5, n_nc5 = 9, (0, 2, 5)
    m_nc5 = min_circ_sep_int(n_nc5, N_nc5)
    assert m_nc5 == 2
    A1_nc5 = full_spark_matrix(1, 3)
    assert check_s031_pure(3, [A1_nc5], [Fraction(1)])  # S03.1 still holds!
    sub_slope_nc5 = Fraction(-m_nc5, N_nc5)  # -2/9
    bun_slope_nc5 = Fraction(-1, 3)          # -1/3
    assert (m_nc5 - n_nc5[1]) % N_nc5 == (0 - n_nc5[0]) % N_nc5
    caught_5 = False
    try:
        assert check_bundle_slope_semistable_pure(sub_slope_nc5, bun_slope_nc5), (
            "NC5: Delta < tau/d destabilizes via W = O(-m)"
        )
    except AssertionError:
        caught_5 = True
    assert caught_5
    nc_caught += 1

    # --- NC6: Mutated S03.2 Chern-character discriminant sign flip ---
    assert check_s032_identity_pure(4, (2, 1), flip_self_sign=False)
    caught_6 = False
    try:
        assert check_s032_identity_pure(4, (2, 1), flip_self_sign=True), (
            "NC6: flipped self-intersection sign violates S03.2"
        )
    except AssertionError:
        caught_6 = True
    assert caught_6
    nc_caught += 1

    # --- NC7: Mutated unguarded Theorem 3B inner minimum on self-semistable rho* < 0 ---
    # For d=4, r=2 full-spark A (rho* = -2/3 < 0), the unguarded inner minimum is 3/4 > 1/2 = 1/r,
    # violating the separation budget r*a <= tau_max = 1!
    A_nc7 = full_spark_matrix(2, 4)
    B1_nc7 = full_spark_matrix(1, 4)
    unguarded_min_nc7 = min(
        Fraction(4 - len(I), 4 * (2 - submat_rank(A_nc7, I)))
        for I in all_proper_subsets(4)
        if submat_rank(A_nc7, I) < 2
    )
    assert unguarded_min_nc7 == Fraction(3, 4)
    assert check_budget_feasible_pure([2, 1], [Fraction(1, 2), Fraction(0)], Fraction(1))
    assert check_s031_pure(4, [A_nc7, B1_nc7], [Fraction(1, 2), Fraction(0)])
    caught_7 = False
    try:
        assert check_budget_feasible_pure([2, 1], [unguarded_min_nc7, Fraction(0)], Fraction(1)), (
            "NC7: unguarded inner minimum 3/4 violates budget 2*a <= 1 for rho* < 0"
        )
    except AssertionError:
        caught_7 = True
    assert caught_7
    nc_caught += 1

    # --- NC8: Unnormalized characters theta=(0,1,2), N=1 refute deg-0 destabilizer claim ---
    # All 3 indices satisfy theta_i = 0 mod 1, yet n=(0,1,2) gives kernel vector v=(1,-2,1)
    # -> e_1 - 2*T*e_2 + T^2*e_3, whose saturation in O_C^3 is pi^* O(-2) of slope -2 < -2/9!
    N_nc8, n_nc8 = 1, (0, 1, 2)
    assert all(ni % N_nc8 == 0 for ni in n_nc8)  # all theta_i == 0 mod 1
    assert not all(0 <= ni < N_nc8 for ni in n_nc8)  # violates [0, 1) normalization
    A1_nc8 = [[Fraction(1), Fraction(1), Fraction(1)]]
    A2_nc8 = [[Fraction(1), Fraction(2), Fraction(3)]]
    ns_nc8 = nullspace_basis_q([A1_nc8[0], A2_nc8[0]])
    assert len(ns_nc8) == 1
    v_nc8 = ns_nc8[0]
    assert all(x != 0 for x in v_nc8)
    # Degree in t of sum v_i t^{n_i} e_i (since v_i != 0 for all i) is max(n_i) - min(n_i) = 2:
    deg_pole_nc8 = max(n_nc8) - min(n_nc8)
    assert deg_pole_nc8 == 2
    sub_slope_nc8 = Fraction(-deg_pole_nc8, N_nc8)  # -2
    bun_slope_nc8 = -Fraction(2, 3) / Fraction(3)   # -(alpha+beta)/d = -2/9 (alpha=beta=1/3)
    assert sub_slope_nc8 == Fraction(-2) and bun_slope_nc8 == Fraction(-2, 9)
    caught_8 = False
    try:
        assert check_bundle_slope_destabilizes_pure(sub_slope_nc8, bun_slope_nc8), (
            "NC8: unnormalized theta=(0,1,2) line has slope -2 < -2/9 and does not destabilize"
        )
    except AssertionError:
        caught_8 = True
    assert caught_8
    nc_caught += 1

    return {"negative_controls_caught": nc_caught}


def main():
    r1 = run_suite_1_characters()
    r2 = run_suite_2_s031_and_s032()
    r3 = run_suite_3_strongest_profiles()
    r4 = run_suite_4_destabilizing_subbundles(r3)
    r5 = run_suite_5_negative_controls(r3)

    summary = {
        "circle_checks": r1["circle_checks"],
        "noncollision_checks": r1["noncollision_checks"],
        "sharpness_checks": r1["sharpness_checks"],
        "js_rank_checks": r2["js_rank_checks"],
        "s032_identity_checks": r2["s032_identity_checks"],
        "ir42_sign_checks": r2["ir42_sign_checks"],
        "non_fs_self_checks": r2["non_fs_self_checks"],
        "thm3b_cases": r3["thm3b_cases"],
        "thm3b_nonuniform_cases": r3["thm3b_nonuniform_cases"],
        "thm3b_self_semistable_cases": r3["thm3b_self_semistable_cases"],
        "thm3c_flag_cases": r3["thm3c_flag_cases"],
        "thm4_multi_cases": r3["thm4_multi_cases"],
        "edmonds_certs": r3["edmonds_certs"],
        "farkas_subset_checks": r3["farkas_subset_checks"],
        "infeas_grid_destab": r3["infeas_grid_destab"],
        "facet_relax_checks": r4["facet_relax_checks"],
        "sep_relax_checks": r4["sep_relax_checks"],
        "sharpness_ctrl_checks": r4["sharpness_ctrl_checks"],
        "char_mult_checks": r4["char_mult_checks"],
        "negative_controls_caught": r5["negative_controls_caught"],
    }
    total_positive = sum(v for k, v in summary.items() if k != "negative_controls_caught")
    summary["total_positive_checks"] = total_positive


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    main()
