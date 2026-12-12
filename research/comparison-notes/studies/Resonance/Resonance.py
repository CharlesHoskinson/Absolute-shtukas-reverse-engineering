"""Exact modular-arithmetic replay of rounds/024/FirstNode.md and node-review.md.

Task: Resonance (Kind C).
Uses Python standard library exact arithmetic ONLY (int, fractions.Fraction, pow(..., mod)).
No floating-point arithmetic, no Decimal, no sympy.

Replays:
  1. A164 first-column corrected node matrix S^(n) inversion and Sherman-Morrison Lagrange
     identity c_j = f_j - delta_j * f_1 / (1 + delta_1) (exact rational & mod p^N).
  2. Pairwise-distinct residue ratio theorem f_j / delta_j == -(u / n) * (j / (j - 1)) mod p
     at r = lambda_n, unique last-column cancellation u == -(n - 1) mod p, zero-last-entry
     Hensel robustness, and projected quotient lattice basis consistency.
  3. Sharp resonance example at k=6, p=11, M=7, d=1+u*11^4 (all 10 candidates u=1..10,
     unique sharp witness u=6, d=87847, exact valuations, auxiliary unit eta_0 invariance,
     and companion minors-review.md example d=1+11^5=161052).
  4. Direct 2x2 exterior minor verification (Minors.md) across bottom valuations nu = 0,
     intermediate nu, critical boundary nu = T - 3 (strict dominance against analytic wedge
     order >= T + 1), beyond-threshold nu >= T - 2, nu = infinity, precision-threshold
     invariance, and H = X* - r Z* wedge invariance.
  5. Exact rational and mod-11 verification of AP19 (b_6, r_6, alpha, beta, psi_0, U),
     AP48b ((2^6 - 1) B_4 and depleted-polylogarithm sum S), AP20 (D_6^0, A_6^{-1}, D_6^1, D_6),
     plus the k=4, p=7 non-good-prime check (7 | denom(b_4)).
  6. Global triple modular check for (A, B, C) = (60, 11^87847 - 60, 11^87847): positivity,
     primitivity, active odd witnesses 3, 7, 11 with depths 1, 1, 87847 (all 11-units).
  7. Full 9-prime sweep matching rounds/024/check.py & rounds/024/results.txt exactly
     (13,370 instances; gap counts {1: 9366, 0: 3557, 2: 430, 3: 17}), all 17 sharp (g=3)
     witnesses with good-prime/AP48b classification, nontrivial eta_0 sweep, and Minors.md
     closed-range verification (g in {0, 1} when p > 2k+1 or d != 1 mod p).
  8. Verification of the k-independent bound b <= 3 min(nu, d) + 3 (FirstNode.md) including
     the exact tight boundary d = M, nu = T - 2 = d - 2 where 3 min(nu, d) + 3 = 3d - 3.
  9. Five explicit NEGATIVE CONTROLS asserted to break the sharp resonance condition.
"""

from collections import Counter
from fractions import Fraction
from math import comb, factorial, gcd, lcm, prod

INF = 10**9

ASSERTION_COUNT = 0


def check(cond: bool, msg: str) -> None:
    """Record and enforce an exact assertion."""
    global ASSERTION_COUNT
    ASSERTION_COUNT += 1
    assert cond, f"Assertion #{ASSERTION_COUNT} failed: {msg}"


# =============================================================================
# Section 1: Exact Arithmetic Primitives (int, Fraction, pow(..., mod))
# =============================================================================

def v_p_int(z: int, p: int) -> int:
    """Exact p-adic valuation of an integer (INF for 0)."""
    if z == 0:
        return INF
    z = abs(z)
    m = 0
    while z % p == 0:
        m += 1
        z //= p
    return m


def v_p_frac(q: Fraction, p: int) -> int:
    """Exact p-adic valuation of a Fraction (INF for 0)."""
    if q == 0:
        return INF
    return v_p_int(q.numerator, p) - v_p_int(q.denominator, p)


def frac_mod(q: Fraction, mod: int) -> int:
    """Exact reduction of a rational with gcd(denom, mod) == 1 modulo mod."""
    check(gcd(q.denominator, mod) == 1, f"Denominator {q.denominator} not coprime to {mod}")
    return (q.numerator * pow(q.denominator, -1, mod)) % mod


def ppow_mod(p: int, exp: int, precision: int) -> int:
    """Compute p^exp mod p^precision without forming huge integers."""
    check(exp >= 0, f"Negative exponent {exp} in ppow_mod")
    if exp >= precision:
        return 0
    return p ** exp


def bernoulli_numbers(n_max: int) -> list[Fraction]:
    """Compute exact Bernoulli numbers B_0, ..., B_{n_max} from first principles."""
    B: list[Fraction] = [Fraction(1, 1)]
    for m in range(1, n_max + 1):
        s = Fraction(0, 1)
        for k in range(m):
            s += Fraction(comb(m + 1, k), 1) * B[k]
        B.append(-s / Fraction(m + 1, 1))
    return B


def node_matrix_mod(n: int, p: int, Q: int, eta0: int = 1, include_correction: bool = True) -> list[list[int]]:
    """Construct the n x n A164 column-normalized node matrix S^(n) modulo Q = p^N.

    Columns j = 1..n (0-indexed col = j-1), rows i = 0..n-1:
      S[i][j-1] = j^(-i) + (p^(p-2-i) * eta0^(p-1) if j == 1 and include_correction else 0) mod Q.
    """
    eta_pow = pow(eta0, p - 1, Q)
    mat: list[list[int]] = []
    for i in range(n):
        row: list[int] = []
        corr = (pow(p, p - 2 - i, Q) * eta_pow) % Q if include_correction else 0
        for j in range(1, n + 1):
            val = pow(j, -i, Q)
            if j == 1:
                val = (val + corr) % Q
            row.append(val)
        mat.append(row)
    return mat


def invert_matrix_mod(A: list[list[int]], p: int, Q: int) -> list[list[int]]:
    """Exact Gauss-Jordan inversion over Z/QZ for a matrix invertible modulo p."""
    n = len(A)
    aug = [list(A[i]) + [1 if i == j else 0 for j in range(n)] for i in range(n)]
    for i in range(n):
        piv = next((r for r in range(i, n) if aug[r][i] % p != 0), None)
        check(piv is not None, f"Matrix singular mod {p} at column {i}")
        aug[i], aug[piv] = aug[piv], aug[i]
        inv_piv = pow(aug[i][i], -1, Q)
        pivot_row = [(b * inv_piv) % Q for b in aug[i]]
        aug[i] = pivot_row
        for r in range(n):
            if r == i:
                continue
            factor = aug[r][i]
            if factor:
                aug[r] = [(b - factor * c) % Q for b, c in zip(aug[r], pivot_row)]
    inv = [row[n:] for row in aug]
    # Verify A * inv == I mod Q
    for i in range(n):
        for j in range(n):
            dot = sum(A[i][m] * inv[m][j] for m in range(n)) % Q
            check(dot == (1 if i == j else 0), f"Inverse check failed at ({i},{j})")
    return inv


def mat_vec_mod(A: list[list[int]], v: list[int], Q: int) -> list[int]:
    """Matrix-vector product modulo Q."""
    return [sum(a * b for a, b in zip(row, v)) % Q for row in A]


def lagrange_exact(n: int, j: int, x: Fraction) -> Fraction:
    """Exact rational Lagrange polynomial L_j(x) for nodes 1, 1/2, ..., 1/n."""
    xj = Fraction(1, j)
    res = Fraction(1, 1)
    for m in range(1, n + 1):
        if m == j:
            continue
        xm = Fraction(1, m)
        res *= (x - xm) / (xj - xm)
    return res


def delta_exact(n: int, j: int, p: int, eta0: int = 1) -> Fraction:
    """Exact rational delta_j = p^(p-2) * eta0^(p-1) * L_j(1/p)."""
    return Fraction(p ** (p - 2) * (eta0 ** (p - 1)), 1) * lagrange_exact(n, j, Fraction(1, p))


def lagrange_mod(n: int, j: int, x_mod: int, Q: int) -> int:
    """Modular Lagrange polynomial L_j(x) mod Q for nodes 1, 1/2, ..., 1/n."""
    xj = pow(j, -1, Q)
    acc = 1
    for m in range(1, n + 1):
        if m == j:
            continue
        xm = pow(m, -1, Q)
        acc = (acc * (x_mod - xm) * pow(xj - xm, -1, Q)) % Q
    return acc


def delta_mod(n: int, j: int, p: int, Q: int, eta0: int = 1) -> int:
    """Modular delta_j = p^(p-1-n) * eta0^(p-1) * prod_{m!=j} (1 - p/m)/(1/j - 1/m) mod Q."""
    lam = p - 1 - n
    xj = pow(j, -1, Q)
    acc = (pow(p, lam, Q) * pow(eta0, p - 1, Q)) % Q
    for m in range(1, n + 1):
        if m == j:
            continue
        xm = pow(m, -1, Q)
        num = (1 - p * xm) % Q
        den_inv = pow(xj - xm, -1, Q)
        acc = (acc * num * den_inv) % Q
    return acc


def sherman_morrison_coeffs_exact(n: int, p: int, d: int, eta0: int = 1) -> tuple[list[Fraction], list[Fraction], list[Fraction]]:
    """Compute exact rational f_j, delta_j, and c_j = f_j - delta_j * f_1 / (1 + delta_1)."""
    x = Fraction(1, d)
    f = [lagrange_exact(n, j, x) for j in range(1, n + 1)]
    delta = [delta_exact(n, j, p, eta0) for j in range(1, n + 1)]
    mult = f[0] / (Fraction(1, 1) + delta[0])
    c = [f[j] - delta[j] * mult for j in range(n)]
    return f, delta, c


def sherman_morrison_coeffs_mod(n: int, p: int, d: int, Q: int, eta0: int = 1) -> tuple[list[int], list[int], list[int]]:
    """Compute modular f_j, delta_j, and c_j = f_j - delta_j * f_1 / (1 + delta_1) mod Q."""
    x_mod = pow(d, -1, Q)
    f = [lagrange_mod(n, j, x_mod, Q) for j in range(1, n + 1)]
    delta = [delta_mod(n, j, p, Q, eta0) for j in range(1, n + 1)]
    mult = (f[0] * pow(1 + delta[0], -1, Q)) % Q
    c = [(f[j] - delta[j] * mult) % Q for j in range(n)]
    return f, delta, c


def weighted_minimum_B(coeffs: list[int], p: int) -> int:
    """Compute B_n = min_{1 <= j <= n} (n - j + v_p(c_j))."""
    n = len(coeffs)
    return min((n - j) + v_p_int(c, p) for j, c in enumerate(coeffs, 1))


def weighted_minimum_B_exact(coeffs: list[Fraction], p: int) -> int:
    """Compute B_n = min_{1 <= j <= n} (n - j + v_p(c_j)) from exact Fractions."""
    n = len(coeffs)
    return min((n - j) + v_p_frac(c, p) for j, c in enumerate(coeffs, 1))


def firstnode_formula_B(n: int, p: int, d: int, Q: int, eta0: int = 1) -> tuple[int, int]:
    """Closed formula for (B_n, e_n) from rounds/024/FirstNode.md and Minors.md."""
    i = d % p
    check(i != 0, f"p={p} must not divide d={d}")
    r = v_p_int(d - i, p)
    if i != 1:
        B_n = min(n - i, r) if i <= n else 0
        return B_n, 0
    lam = p - 1 - n
    u_n = min(r, lam)
    e_n = 0
    if r == lam:
        x_mod = pow(d, -1, Q)
        f1 = lagrange_mod(n, 1, x_mod, Q)
        fn = lagrange_mod(n, n, x_mod, Q)
        d1 = delta_mod(n, 1, p, Q, eta0)
        dn = delta_mod(n, n, p, Q, eta0)
        # Vanishing of f_n - delta_n * f_1 / (1 + delta_1) mod p^(r+1)
        # Equivalent (since 1 + delta_1 is a p-unit) to f_n * (1 + delta_1) - delta_n * f_1 == 0 mod p^(r+1)
        crit = (fn * (1 + d1) - dn * f1) % (p ** (r + 1))
        e_n = 1 if crit == 0 else 0
    B_n = min(n - 1, u_n + e_n)
    return B_n, e_n


def direct_minors_b(
    k: int,
    p: int,
    d: int,
    nu: int | None,
    precision: int,
    eta0: int = 1,
    u_t: int = 1,
    u_C: int = 1,
    U_mod: int = 1,
    x_pert: list[int] | None = None,
    z_pert: list[int] | None = None,
    r_shift_mod: int = 0,
    r_shift_val: int | None = None,
) -> tuple[int, int, int]:
    """Direct 2x2 exterior minor calculation of (s, b, min_wedge_order) from Minors.md.

    Tracks leading p-powers symbolically so large d (e.g. d = 87847) uses exact small
    modular arithmetic mod Q = p^precision.
      X* = p^d * (-U * u_t * E_M(1/d) + x_pert)
      Z* = p^(2d) * (3 * 2^(k-1) * U * u_t^2 * E_M(1/(2d))) + p^(M+nu) * u_C * E_M(inf) + p^w * z_pert
    Optionally tests H = X* - r Z* with r = p^r_shift_val * r_shift_mod (requires r_shift_val >= d).
    If nu is None, sets C = 0 (pure analytic Z*, nu = infinity).
    """
    M = k + 1
    Q = p ** precision
    S = node_matrix_mod(M, p, Q, eta0=eta0, include_correction=True)
    S_inv = invert_matrix_mod(S, p, Q)

    x_pt = pow(d, -1, Q)
    y_pt = pow(2 * d, -1, Q)
    E_x = [pow(x_pt, i, Q) for i in range(M)]
    E_y = [pow(y_pt, i, Q) for i in range(M)]
    E_inf = [0] * (M - 1) + [1]

    c_X = (-U_mod * u_t) % Q
    X_scaled = [(c_X * v) % Q for v in E_x]
    if x_pert is not None:
        X_scaled = [(a + b) % Q for a, b in zip(X_scaled, x_pert)]

    c_Zan = (3 * pow(2, k - 1, Q) * U_mod * u_t * u_t) % Q
    Zan_scaled = [(c_Zan * v) % Q for v in E_y]

    if nu is None:
        w = 2 * d
        Z_scaled = list(Zan_scaled)
    else:
        w = min(2 * d, M + nu)
        p_an = ppow_mod(p, 2 * d - w, precision)
        p_bot = ppow_mod(p, M + nu - w, precision)
        Z_scaled = [(p_an * a + p_bot * u_C * b) % Q for a, b in zip(Zan_scaled, E_inf)]

    if z_pert is not None:
        Z_scaled = [(a + b) % Q for a, b in zip(Z_scaled, z_pert)]

    # Optional H = X* - r Z* where v_p(r) = r_shift_val >= d
    if r_shift_val is not None and r_shift_mod != 0:
        exp_diff = r_shift_val + w - d
        check(exp_diff >= 0, "r Z* must have raw order >= d")
        p_diff = ppow_mod(p, exp_diff, precision)
        X_scaled = [(a - p_diff * r_shift_mod * b) % Q for a, b in zip(X_scaled, Z_scaled)]

    x_coords = mat_vec_mod(S_inv, X_scaled, Q)
    z_coords = mat_vec_mod(S_inv, Z_scaled, Q)

    # Check coordinates have not hit precision floor on minimal entries
    s_rel = min(v_p_int(x_coords[i], p) - (i + 1) for i in range(M))
    check(s_rel + M < precision - 1, f"Insufficient precision {precision} for s_rel={s_rel}")
    s = d + s_rel

    min_rel_wedge = INF
    for i in range(M):
        for j in range(i + 1, M):
            minor = (x_coords[i] * z_coords[j] - x_coords[j] * z_coords[i]) % Q
            v_m = v_p_int(minor, p)
            if v_m < precision:
                rel = v_m - (i + 1) - (j + 1)
                if rel < min_rel_wedge:
                    min_rel_wedge = rel
    check(min_rel_wedge < INF, f"All 2x2 minors vanished mod p^{precision}")
    check(min_rel_wedge + 2 * M - 1 < precision, f"Precision {precision} tight for wedge {min_rel_wedge}")
    wedge_order = d + w + min_rel_wedge
    b = wedge_order - s
    return s, b, wedge_order


# =============================================================================
# Section 2: Algebraic Identities & Structural Theorems
# =============================================================================

def verify_structural_identities() -> None:
    print("=== Section 2: Structural Identities (Sherman-Morrison, Ratio Theorem, Hensel Zero, Projection) ===")
    # 2a. Sherman-Morrison exact equality, valuation laws, and pairwise-distinct ratios at r = lambda_n
    ratio_cases_checked = 0
    for p, k in [(7, 4), (11, 6), (11, 8), (13, 6), (13, 8), (17, 10)]:
        M = k + 1
        prec = 2 * M + 4
        Q = p ** prec
        for n in (M, M - 1):
            lam = p - 1 - n
            # Check projected lattice containment when n == M - 1
            if n == M - 1:
                S_proj = node_matrix_mod(M - 1, p, Q, eta0=1, include_correction=True)
                S_proj_inv = invert_matrix_mod(S_proj, p, Q)
                # Projected M-th weighted column is p^M * E_{M-1}(1/M)
                E_M_proj = [pow(M, -i, Q) for i in range(M - 1)]
                unweighted_coords = mat_vec_mod(S_proj_inv, E_M_proj, Q)
                # Express p^M E_{M-1}(1/M) in basis {p^j S_j}_{j=1..M-1}: coeffs are p^(M-j) * unweighted_coords[j-1]
                for j in range(1, M):
                    # Must be strictly divisible by p^(M-j) >= p, hence p-integral
                    val_coeff = (M - j) + v_p_int(unweighted_coords[j - 1], p)
                    check(val_coeff >= M - j >= 1, f"Projected column M not in span at p={p}, k={k}, j={j}")

            # Check Sherman-Morrison and ratio theorem at r = lam across all u = 1..p-1 and eta0 in {1, 2, p-1}
            for eta0 in (1, 2, p - 1):
                S = node_matrix_mod(n, p, Q, eta0=eta0, include_correction=True)
                S_inv = invert_matrix_mod(S, p, Q)
                for u in range(1, p):
                    d = 1 + u * (p ** lam)
                    E_x = [pow(d, -i, Q) for i in range(n)]
                    c_mat = mat_vec_mod(S_inv, E_x, Q)
                    f_mod, d_mod, c_sm = sherman_morrison_coeffs_mod(n, p, d, Q, eta0=eta0)
                    check(c_mat == c_sm, f"Sherman-Morrison mismatch at p={p}, n={n}, d={d}, eta0={eta0}")

                    # Valuations of f_j, delta_j, c_1
                    check(v_p_int(f_mod[0], p) == 0, "f_1 must be a p-unit")
                    check(v_p_int(c_sm[0], p) == 0, "c_1 must be a p-unit")
                    mult = (f_mod[0] * pow(1 + d_mod[0], -1, Q)) % Q
                    check(mult % p == 1, f"First-column multiplier f_1/(1+delta_1) != 1 mod {p}")
                    for j in range(1, n):
                        check(v_p_int(f_mod[j], p) == lam, f"v_p(f_{j+1}) != {lam}")
                    for j in range(n):
                        check(v_p_int(d_mod[j], p) == lam, f"v_p(delta_{j+1}) != {lam}")

                    # Pairwise-distinct residue ratio theorem:
                    # (f_j / delta_j) mod p == (-(u / n) * j / (j - 1)) mod p for 2 <= j <= n
                    ratios = []
                    C0 = (-u * pow(n, -1, p)) % p
                    for j in range(2, n + 1):
                        fj_unit = (f_mod[j - 1] // (p ** lam)) % p
                        dj_unit = (d_mod[j - 1] // (p ** lam)) % p
                        check(fj_unit != 0 and dj_unit != 0, "Leading units must be nonzero")
                        ratio = (fj_unit * pow(dj_unit, -1, p)) % p
                        expected_ratio = (C0 * j * pow(j - 1, -1, p)) % p
                        check(ratio == expected_ratio, f"Ratio mismatch at p={p}, n={n}, j={j}, u={u}")
                        ratios.append(ratio)
                    # All n-1 ratios for j=2..n are pairwise distinct nonzero residues mod p
                    check(len(set(ratios)) == n - 1, "Ratios f_j/delta_j not pairwise distinct mod p")
                    # At most one j >= 2 can have v_p(c_j) > lam
                    cancellations = [j for j in range(2, n + 1) if v_p_int(c_sm[j - 1], p) > lam]
                    check(len(cancellations) <= 1, f"More than one cancellation: {cancellations}")
                    # Last-column cancellation iff u == -(n - 1) mod p
                    last_cancels = (n in cancellations)
                    check(last_cancels == (u == (-(n - 1)) % p), f"Last-column cancellation rule failed at p={p}, n={n}, u={u}")
                    ratio_cases_checked += 1

    # 2b. Hensel-lifted vanishing last coefficient check (node-review.md: "even if the last coefficient is exactly zero")
    # At p=11, k=6, n=6 (lam=4): Hensel-lift d = 1 + 6*11^4 + ... so c_6 == 0 mod 11^18
    p, k, M, n, lam = 11, 6, 7, 6, 4
    prec = 22
    Q = p ** prec
    d_lift = 1 + 6 * (p ** 4)
    for step in range(5, 19):
        # Solve c_6(d_lift + t * p^step) == 0 mod p^(step+1)
        found = None
        for digit in range(p):
            cand = d_lift + digit * (p ** step)
            _, _, c_cand = sherman_morrison_coeffs_mod(n, p, cand, Q, eta0=1)
            if v_p_int(c_cand[n - 1], p) >= step + 1:
                found = cand
                break
        check(found is not None, f"Hensel lift failed at step {step}")
        d_lift = found
    _, _, c_lift_6 = sherman_morrison_coeffs_mod(6, p, d_lift, Q, eta0=1)
    _, _, c_lift_7 = sherman_morrison_coeffs_mod(7, p, d_lift, Q, eta0=1)
    vals_6_lift = [v_p_int(c, p) for c in c_lift_6]
    vals_7_lift = [v_p_int(c, p) for c in c_lift_7]
    check(vals_6_lift[5] >= 19, f"Expected Hensel-lifted v_11(c_6) >= 19, got {vals_6_lift[5]}")
    check(vals_6_lift[:5] == [0, 4, 4, 4, 4], f"Unexpected earlier valuations on Hensel lift: {vals_6_lift}")
    B6_lift = weighted_minimum_B(c_lift_6, p)
    B7_lift = weighted_minimum_B(c_lift_7, p)
    check(B6_lift == 5 and B7_lift == 3 and (1 + B6_lift - B7_lift) == 3, "Hensel near-zero c_6 broke B_6=5, g=3")

    print(f"  Verified {ratio_cases_checked} (p, n, eta0, u) Sherman-Morrison & residue-ratio instances.")
    print(f"  Verified projected quotient lattice basis containment for all 6 (p, k) pairs.")
    print(f"  Verified Hensel-lifted c_6 == 0 mod 11^19: valuations={vals_6_lift}, B_6={B6_lift}, B_7={B7_lift}, g=3.")


# =============================================================================
# Section 3: Exact Replay of the Sharp Example (k=6, p=11, M=7, u=6, d=87847)
# =============================================================================

def verify_sharp_example() -> None:
    print("\n=== Section 3: Sharp Resonance Example (k=6, p=11, M=7) ===")
    k, p, M = 6, 11, 7
    lam_M = p - 1 - M
    lam_Mm1 = p - 1 - (M - 1)
    check(lam_M == 3 and lam_Mm1 == 4, f"Expected lambda=(3,4), got ({lam_M},{lam_Mm1})")

    prec = 20
    Q = p ** prec
    S7 = node_matrix_mod(7, p, Q, eta0=1)
    S7_inv = invert_matrix_mod(S7, p, Q)
    S6 = node_matrix_mod(6, p, Q, eta0=1)
    S6_inv = invert_matrix_mod(S6, p, Q)

    sharp_us: list[int] = []
    earlier_cancel_us: dict[int, int] = {}
    no_cancel_us: list[int] = []

    for u in range(1, p):
        d = 1 + u * (p ** 4)
        # 1. Exact rational Lagrange interpolation (Fraction)
        f7_ex, d7_ex, c7_ex = sherman_morrison_coeffs_exact(7, p, d, eta0=1)
        f6_ex, d6_ex, c6_ex = sherman_morrison_coeffs_exact(6, p, d, eta0=1)

        # 2. Direct modular matrix inversion
        c7_mat = mat_vec_mod(S7_inv, [pow(d, -i, Q) for i in range(7)], Q)
        c6_mat = mat_vec_mod(S6_inv, [pow(d, -i, Q) for i in range(6)], Q)

        # Cross-check exact Fractions against modular matrix inverse
        check([frac_mod(c, Q) for c in c7_ex] == c7_mat, f"Exact vs modular mismatch at n=7, u={u}")
        check([frac_mod(c, Q) for c in c6_ex] == c6_mat, f"Exact vs modular mismatch at n=6, u={u}")

        # Exact residues at n=6 claimed in node-review.md:13
        f6_res = frac_mod(f6_ex[5] / Fraction(p ** 4, 1), p)
        d6_res = frac_mod(d6_ex[5] / Fraction(p ** 4, 1), p)
        mult_res = frac_mod(f6_ex[0] / (Fraction(1, 1) + d6_ex[0]), p)
        check(f6_res == (2 * u) % p, f"Expected f_6/11^4 == 2u mod 11, got {f6_res} vs {(2*u)%p}")
        check(d6_res == 1, f"Expected delta_6/11^4 == 1 mod 11, got {d6_res}")
        check(mult_res == 1, f"Expected f_1/(1+delta_1) == 1 mod 11, got {mult_res}")

        vals7 = tuple(v_p_frac(c, p) for c in c7_ex)
        vals6 = tuple(v_p_frac(c, p) for c in c6_ex)
        B7 = weighted_minimum_B_exact(c7_ex, p)
        B6 = weighted_minimum_B_exact(c6_ex, p)
        g = 1 + B6 - B7

        # Cross-check closed formula
        B7_f, e7_f = firstnode_formula_B(7, p, d, Q, eta0=1)
        B6_f, e6_f = firstnode_formula_B(6, p, d, Q, eta0=1)
        check(B7 == B7_f == 3 and e7_f == 0, f"n=7 mismatch at u={u}: B7={B7}, formula={B7_f}")
        check(B6 == B6_f, f"n=6 mismatch at u={u}: B6={B6}, formula={B6_f}")
        check(vals7 == (0, 3, 3, 3, 3, 3, 3), f"Unexpected n=7 valuations at u={u}: {vals7}")

        if u == 6:
            check(d == 87847, f"Expected d=87847, got {d}")
            check(e6_f == 1, "Expected e_6 = 1 at u = 6")
            check(vals6 == (0, 4, 4, 4, 4, 5), f"Expected n=6 valuations (0,4,4,4,4,5), got {vals6}")
            check(B7 == 3 and B6 == 5, f"Expected B_7=3, B_6=5, got ({B7},{B6})")
            s = d - M + B7
            s_prime = d - M + 1 + B6
            check(s == d - 4 == 87843 and s_prime == d - 1 == 87846 and g == 3, "Wrong s, s', g at u=6")
            sharp_us.append(u)
        else:
            check(e6_f == 0 and B6 == 4 and g == 2, f"Expected B_6=4, g=2 for u={u} != 6, got B_6={B6}, g={g}")
            canc = [j for j in range(2, 7) if vals6[j - 1] > 4]
            if canc:
                check(len(canc) == 1 and canc[0] < 6, f"Unexpected cancellation at u={u}: {canc}")
                earlier_cancel_us[u] = canc[0]
            else:
                check(vals6 == (0, 4, 4, 4, 4, 4), f"Unexpected n=6 valuations at u={u}: {vals6}")
                no_cancel_us.append(u)

    check(sharp_us == [6], f"Expected unique sharp u=6, got {sharp_us}")
    # Verify predicted earlier cancellations: j=2->u=8, j=3->u=7, j=4->u=1, j=5->u=4
    check(earlier_cancel_us == {1: 4, 4: 5, 7: 3, 8: 2}, f"Earlier cancellations mismatch: {earlier_cancel_us}")
    check(no_cancel_us == [2, 3, 5, 9, 10], f"No-cancellation list mismatch: {no_cancel_us}")

    # Auxiliary unit eta_0 invariance across all 10 mod-11 units and higher 11-adic lifts
    eta_tested = 0
    high_v6_witnesses: list[tuple[int, int]] = []
    for a in range(1, p):
        for b_digit in range(p):
            eta0 = a + p * b_digit
            check(pow(eta0, p - 1, p) == 1, f"Fermat check failed for eta0={eta0}")
            _, d6_m, c6_m = sherman_morrison_coeffs_mod(6, p, 87847, Q, eta0=eta0)
            _, _, c7_m = sherman_morrison_coeffs_mod(7, p, 87847, Q, eta0=eta0)
            check((d6_m[5] // (p ** 4)) % p == 1, f"delta_6/11^4 != 1 mod 11 for eta0={eta0}")
            B6_e = weighted_minimum_B(c6_m, p)
            B7_e = weighted_minimum_B(c7_m, p)
            check(B7_e == 3 and B6_e == 5 and (1 + B6_e - B7_e) == 3, f"eta0={eta0} broke sharp example")
            v_c6 = v_p_int(c6_m[5], p)
            check(v_c6 >= 5, f"Expected v_11(c_6) >= 5 for eta0={eta0}")
            if v_c6 >= 6:
                high_v6_witnesses.append((eta0, v_c6))
            eta_tested += 1

    # Companion minors-review.md:19-23 check: d = 1 + 11^5 = 161052
    d_comp = 1 + p ** 5
    check(d_comp == 161052, "1 + 11^5 != 161052")
    _, _, c7_comp = sherman_morrison_coeffs_exact(7, p, d_comp, eta0=1)
    _, _, c6_comp = sherman_morrison_coeffs_exact(6, p, d_comp, eta0=1)
    vals7_comp = tuple(v_p_frac(c, p) for c in c7_comp)
    vals6_comp = tuple(v_p_frac(c, p) for c in c6_comp)
    check(vals7_comp == (0, 3, 3, 3, 3, 3, 3), f"minors-review n=7 mismatch: {vals7_comp}")
    check(vals6_comp == (0, 4, 4, 4, 4, 4), f"minors-review n=6 mismatch: {vals6_comp}")
    B7_c = weighted_minimum_B_exact(c7_comp, p)
    B6_c = weighted_minimum_B_exact(c6_comp, p)
    check(B7_c == 3 and B6_c == 4 and (1 + B6_c - B7_c) == 2, "minors-review B/g mismatch")

    print(f"  Sharp witness: k={k}, p={p}, M={M}, u=6, d=87847.")
    print(f"  Exact valuations at u=6: n=7 -> (0,3,3,3,3,3,3) [B_7=3, s=87843]; n=6 -> (0,4,4,4,4,5) [B_6=5, s'=87846]; g=3.")
    print(f"  Other u in 1..10: earlier cancellations {earlier_cancel_us}, none {no_cancel_us}; all give B_6=4, g=2.")
    print(f"  Auxiliary unit invariance: all {eta_tested} choices eta_0 = a + 11*b (1<=a<=10, 0<=b<=10) preserve B_7=3, B_6=5, g=3")
    print(f"    (including {len(high_v6_witnesses)} lifts where v_11(c_6) >= 6, still pinned at B_6=5 by v_11(c_5)=4).")
    print(f"  Companion minors-review check (d=1+11^5=161052): B_7={B7_c}, B_6={B6_c}, g=2.")


# =============================================================================
# Section 4: Direct 2x2 Exterior Minor Checks (Minors.md & FirstNode.md)
# =============================================================================

def verify_direct_minors() -> None:
    print("\n=== Section 4: Direct 2x2 Exterior Minors at Sharp Example (k=6, p=11, d=87847) ===")
    k, p, M, d = 6, 11, 7, 87847
    T = 2 * d - M  # 175687
    prec = 20
    Q = p ** prec

    # Exact U = 2^6 * alpha / 6! = 64 / 17 mod 11^prec (see Section 5)
    U_mod = frac_mod(Fraction(64, 17), Q)

    # 4a0. Row-factor normalization check (Minors.md:7, minors-review.md:7, A164 odd-primes.md:49)
    # R_j = (-1)^(j+1) * (k)_j * (2d)^j; Gamma_j = (-2)^j * (k)_j; g(m)_j = (-1)^(j+1) * (k)_j * (2d/m)^j
    for j in range(M):
        falling_kj = factorial(k) // factorial(k - j)
        R_j = Fraction(((-1) ** (j + 1)) * falling_kj * ((2 * d) ** j), 1)
        Gamma_j = Fraction(((-2) ** j) * falling_kj, 1)
        check(v_p_frac(R_j, p) == 0, f"Row factor R_{j} not a {p}-unit")
        check(Gamma_j / R_j == -Fraction(1, d ** j), f"Gamma_{j}/R_{j} != -d^(-{j})")
        for m_node in range(1, M + 1):
            g_mj = Fraction(((-1) ** (j + 1)) * falling_kj * ((2 * d) ** j), m_node ** j)
            check(g_mj / R_j == Fraction(1, m_node ** j), f"g({m_node})_{j}/R_{j} != {m_node}^(-{j})")
        g_pj = Fraction(((-1) ** (j + 1)) * falling_kj * ((2 * d) ** j), p ** j)
        check(g_pj / R_j == Fraction(1, p ** j), f"g(p)_{j}/R_{j} != p^(-{j})")

    # 4a. Primitive bottom nu = 0: check all units u_C in 1..10 and eta_0 in 1..10
    for eta0 in range(1, p):
        for u_C in range(1, p):
            s, b, _ = direct_minors_b(k, p, d, nu=0, precision=prec, eta0=eta0, u_t=1, u_C=u_C, U_mod=U_mod)
            check(s == d - 4 and b == 3, f"2x2 minor failed at nu=0, eta0={eta0}, u_C={u_C}: s={s}, b={b}")

    # 4b. Pure analytic wedge (nu = None): verify order >= T + 1 (FirstNode.md:7, node-review.md:9)
    s_an, b_an, _ = direct_minors_b(k, p, d, nu=None, precision=prec, eta0=1, u_t=1, u_C=0, U_mod=U_mod)
    check(s_an == d - 4, f"Expected s={d-4}, got {s_an}")
    check(b_an >= T + 1, f"Expected analytic wedge order >= T+1={T+1}, got {b_an}")

    # 4c. Intermediate and critical boundary nu = T - 3 (so nu + g = T): strict dominance for EVERY unit u_C!
    for nu in (1, 2, 5, 100, T - 4, T - 3):
        for u_C in range(1, p):
            s, b, _ = direct_minors_b(k, p, d, nu=nu, precision=prec, eta0=1, u_t=1, u_C=u_C, U_mod=U_mod)
            check(s == d - 4 and b == nu + 3, f"Expected b=nu+3={nu+3} at nu={nu}, u_C={u_C}, got {b}")

    # 4d. Beyond threshold nu = T - 2 and equal-wedge-order nu = b_an - 3 (= T + 2)
    b_at_Tm2 = {}
    for u_C in range(1, p):
        _, b_val, _ = direct_minors_b(k, p, d, nu=T - 2, precision=prec, eta0=1, u_t=1, u_C=u_C, U_mod=U_mod)
        b_at_Tm2[u_C] = b_val
        check(b_val <= 3 * min(T - 2, d) + 3, f"Bound failed at nu=T-2, u_C={u_C}")
    b_at_eq_wedge = {}
    nu_eq = b_an - 3
    for u_C in range(1, p):
        _, b_val, _ = direct_minors_b(k, p, d, nu=nu_eq, precision=prec, eta0=1, u_t=1, u_C=u_C, U_mod=U_mod)
        b_at_eq_wedge[u_C] = b_val
        check(b_val <= 3 * min(nu_eq, d) + 3, f"Bound failed at nu={nu_eq}, u_C={u_C}")
    # Because 2d == 2 mod 11^4 puts the leading analytic minor on (2,7) while the bottom minor lives on (1,7),(5,7),(6,7),
    # the two leading 2-forms are independent mod 11, so b == b_an for every unit u_C even at equal wedge order!
    check(set(b_at_eq_wedge.values()) == {b_an}, f"Unexpected b values at equal wedge order nu={nu_eq}: {b_at_eq_wedge}")

    # 4d2. Separated equal-depth check (Minors.md:46): k=6, p=11, d=9 (d=9, 2d=7 avoid 1..6 mod 11)
    d_sep = 9
    T_sep = 2 * d_sep - M  # 11
    _, b_an_sep, _ = direct_minors_b(k, p, d_sep, nu=None, precision=prec, eta0=1, u_t=1, u_C=0, U_mod=U_mod)
    check(b_an_sep == T_sep + 1, f"Separated analytic wedge expected T+1={T_sep+1}, got {b_an_sep}")
    sep_eq = [
        direct_minors_b(k, p, d_sep, nu=T_sep, precision=prec, eta0=1, u_t=1, u_C=u_C, U_mod=U_mod)[1]
        for u_C in range(1, p)
    ]
    check(sep_eq.count(T_sep + 1) == p - 2 and sep_eq.count(T_sep + 2) == 1, f"Separated equal-depth mismatch: {sep_eq}")

    # 4e. Precision threshold invariance (Minors.md:24: perturbations of order 2M - 3 = 11 leave s, b unchanged)
    thresh = 2 * M - 3  # 11
    x_pert = [(pow(p, thresh, Q) * (i + 3)) % Q for i in range(M)]
    z_pert = [(pow(p, thresh, Q) * (2 * i + 5)) % Q for i in range(M)]
    s_p, b_p, _ = direct_minors_b(
        k, p, d, nu=0, precision=prec, eta0=1, u_t=1, u_C=1, U_mod=U_mod, x_pert=x_pert, z_pert=z_pert
    )
    check(s_p == d - 4 and b_p == 3, f"Precision threshold perturbation changed (s, b): ({s_p}, {b_p})")

    # 4f. H = X* - r Z* wedge invariance (v_p(r) = d)
    for r_unit in (1, 4, 9):
        s_h, b_h, _ = direct_minors_b(
            k, p, d, nu=0, precision=prec, eta0=1, u_t=1, u_C=1, U_mod=U_mod,
            r_shift_mod=r_unit, r_shift_val=d
        )
        check(s_h == d - 4 and b_h == 3, f"H = X* - rZ* changed (s, b) at r_unit={r_unit}: ({s_h}, {b_h})")

    print(f"  Verified row-factor scaling R_j, Gamma_j/R_j = -d^(-j), and g(m)_j/R_j = m^(-j) for 0<=j<=6.")
    print(f"  Verified 100 (eta_0, u_C) pairs at nu=0: all give s={d-4}, b=3 via direct 2x2 minors.")
    print(f"  Pure analytic wedge order b_an = {b_an} = T + {b_an - T} (confirms >= T+1 = {T+1}; 2d == 2 mod 11^4 collides with node 2).")
    print(f"  Critical boundary nu = T - 3 = {T - 3}: all 10 units u_C give strict dominance b = T = {T}.")
    print(f"  Equal-wedge-order nu = b_an - 3 = {nu_eq}: all 10 units u_C give b = {b_an} (leading analytic & bottom 2-forms independent mod 11).")
    print(f"  Separated equal-depth check (k=6, p=11, d=9, T={T_sep}): b_an={b_an_sep}, at nu=T nine units give T+1 and one gives T+2.")
    print(f"  Verified precision-threshold (p^{thresh}) perturbation invariance and H = X* - r Z* invariance.")


# =============================================================================
# Section 5: AP19, AP48b, AP20 Exact Rational & Modular Verification
# =============================================================================

def verify_ap_constants() -> None:
    print("\n=== Section 5: AP19, AP48b, AP20 Constants at k=6, p=11 (and k=4, p=7 check) ===")
    B = bernoulli_numbers(10)
    check(B[2] == Fraction(1, 6), f"B_2={B[2]}")
    check(B[4] == Fraction(-1, 30), f"B_4={B[4]}")
    check(B[6] == Fraction(1, 42), f"B_6={B[6]}")
    check(B[8] == Fraction(-1, 30), f"B_8={B[8]}")

    k, p = 6, 11
    # AP19b: b_k = -4^k B_{k+2} / (2 * k! * (k+2)), r_k = 2^(-k-1) - 1
    b6 = -Fraction(4 ** k, 2 * factorial(k) * (k + 2)) * B[k + 2]
    r6 = Fraction(1, 2 ** (k + 1)) - Fraction(1, 1)
    alpha = Fraction(1, 1) / (b6 * (Fraction(1, 1) - r6))
    beta = Fraction(1, 1) / (b6 * (Fraction(1, 1) + 2 * r6))
    psi0 = alpha - beta
    U = Fraction(2 ** k, factorial(k)) * alpha
    iso_scalar = -Fraction(2 ** (k - 2), factorial(k))

    check(b6 == Fraction(8, 675), f"b_6={b6}")
    check(r6 == Fraction(-127, 128), f"r_6={r6}")
    check(alpha == Fraction(720, 17), f"alpha={alpha}")
    check(beta == Fraction(-600, 7), f"beta={beta}")
    check(psi0 == Fraction(15240, 119), f"psi_0={psi0}")

    check(frac_mod(b6, p) == 2, f"b_6 mod 11 = {frac_mod(b6, p)}")
    check(frac_mod(r6, p) == 7, f"r_6 mod 11 = {frac_mod(r6, p)}")
    check(frac_mod(alpha, p) == 10, f"alpha mod 11 = {frac_mod(alpha, p)}")
    check(frac_mod(beta, p) == 7, f"beta mod 11 = {frac_mod(beta, p)}")
    check(frac_mod(psi0, p) == 3, f"psi_0 mod 11 = {frac_mod(psi0, p)}")
    check(frac_mod(U, p) == 7 and v_p_frac(U, p) == 0, f"U mod 11 = {frac_mod(U, p)}")
    check(frac_mod(iso_scalar, p) == 10 and v_p_frac(iso_scalar, p) == 0, f"iso_scalar mod 11 = {frac_mod(iso_scalar, p)}")

    # AP48b: m = p - k - 1 = 4, (2^k - 1) * B_m == -63/30 == 10 mod 11 (nonzero unit)
    m = p - k - 1
    check(m == 4, f"m={m}")
    ap48b_val = Fraction(2 ** k - 1, 1) * B[m]
    check(ap48b_val == Fraction(-63, 30), f"(2^6 - 1) B_4 = {ap48b_val}")
    check(frac_mod(ap48b_val, p) == 10, f"(2^6 - 1) B_4 mod 11 = {frac_mod(ap48b_val, p)}")

    # AP48b third equivalence (depleted polylogarithm test S = (1/2) sum_{a=1}^{p-1} (-1)^a a^{-n} mod p)
    n_tw = k + 1
    S_mod = (pow(2, -1, p) * sum(((-1) ** a) * pow(a, -n_tw, p) for a in range(1, p))) % p
    S_expected = frac_mod((Fraction(1, 1) - Fraction(1, 2 ** k)) * B[m] / Fraction(m, 1), p)
    check(S_mod == S_expected and S_mod != 0, f"AP48b S mismatch: {S_mod} vs {S_expected}")

    # AP20 denominators: D_6^0 = 4 * 6! * (5^8 - 1) * (13^8 - 1), and A_6^{-1} LCD D_6^1
    check(pow(5, k + 2, p) == 4 and pow(5, k + 2, p) != 1, "5^8 mod 11 check failed")
    check(pow(13, k + 2, p) == 3 and pow(13, k + 2, p) != 1, "13^8 mod 11 check failed")
    D6_0 = 4 * factorial(k) * (5 ** (k + 2) - 1) * (13 ** (k + 2) - 1)
    check(D6_0 % p != 0, "11 divides D_6^0")

    # Exact 3x3 matrix A_6 and its inverse A_6^{-1}
    A6 = [
        [b6 * ((Fraction(1, 1) - r6) * (1 if i == j else 0) + r6) for j in range(3)]
        for i in range(3)
    ]
    A6_inv = [
        [
            (Fraction(1, 1) / b6) * (
                (Fraction(1 if i == j else 0, 1) / (Fraction(1, 1) - r6))
                - (r6 / ((Fraction(1, 1) - r6) * (Fraction(1, 1) + 2 * r6)))
            )
            for j in range(3)
        ]
        for i in range(3)
    ]
    for i in range(3):
        for j in range(3):
            entry = sum(A6[i][t] * A6_inv[t][j] for t in range(3))
            check(entry == Fraction(1 if i == j else 0, 1), f"A_6 * A_6^-1 failed at ({i},{j})")
    D6_1 = lcm(*[A6_inv[i][j].denominator for i in range(3) for j in range(3)])
    D6 = D6_0 * D6_1
    check(D6_1 % p != 0 and D6 % p != 0, f"11 divides D_6^1={D6_1} or D_6")

    # Why k=4, p=7 is excluded as a good normalization prime (despite matrix g=3 at u=4, d=197)
    b4 = -Fraction(4 ** 4, 2 * factorial(4) * 6) * B[6]
    check(b4 == Fraction(-4, 189) and v_p_frac(b4, 7) == -1, f"Expected v_7(b_4) = -1, got {b4}")

    print(f"  AP19 (k=6): b_6={b6} (==2 mod 11), r_6={r6} (==7 mod 11), alpha={alpha} (==10), beta={beta} (==7), psi_0={psi0} (==3).")
    print(f"  AP48b (k=6, p=11, m=4): (2^6-1)B_4={ap48b_val} (==10 mod 11), depleted sum S=={S_mod} mod 11 (nonzero -> nu=0).")
    print(f"  AP20 (k=6): 5^8=={pow(5,8,11)} mod 11, 13^8=={pow(13,8,11)} mod 11, D_6^1={D6_1}, v_11(D_6)=0.")
    print(f"  Good-prime boundary check: at k=4, p=7, b_4={b4} has v_7(b_4)=-1 (7 is NOT a good prime for k=4).")


# =============================================================================
# Section 6: Global Triple Check (60, 11^87847 - 60, 11^87847)
# =============================================================================

def verify_global_triple() -> None:
    print("\n=== Section 6: Global Triple (A, B, C) = (60, 11^87847 - 60, 11^87847) ===")
    A = 60
    p_C = 11
    d_C = 87847

    # Positivity: 11^87847 > 11^2 = 121 > 60
    check(A > 0 and d_C > 2 and (p_C ** 2) > A, "Positivity check failed")
    # Primitivity: C = 11^87847, so gcd(A, B, C) = gcd(A, C) = gcd(60, 11^87847) = 1
    check(gcd(A, p_C) == 1, "Primitivity check failed: 11 | A")

    # Witness 1 (channel A): p = 3, depth 1
    v3_A = v_p_int(A, 3)
    C_mod_3 = pow(p_C, d_C, 3)
    B_mod_3 = (C_mod_3 - A) % 3
    check(v3_A == 1 and C_mod_3 == 2 and B_mod_3 == 2, f"Witness 3 failed: v3(A)={v3_A}, C%3={C_mod_3}, B%3={B_mod_3}")

    # Witness 2 (channel B): p = 7, depth 1 (since C == 39 mod 49 -> B == -21 == 28 mod 49)
    C_mod_49 = pow(p_C, d_C, 49)
    B_mod_49 = (C_mod_49 - A) % 49
    check(C_mod_49 == 39, f"Expected 11^87847 == 39 mod 49, got {C_mod_49}")
    check(B_mod_49 == 28 and B_mod_49 % 7 == 0 and B_mod_49 % 49 != 0, f"Witness 7 failed: B mod 49 = {B_mod_49}")
    check(A % 7 != 0 and C_mod_49 % 7 != 0, "Witness 7 must divide B only")
    v7_B = 1

    # Witness 3 (channel C): p = 11, depth 87847
    check(A % 11 == 5 and (-A) % 11 == 6, "11 must divide C only")
    v11_C = d_C

    # Extra channel A odd factor p = 5
    check(v_p_int(A, 5) == 1 and pow(p_C, d_C, 5) == 1 and (pow(p_C, d_C, 5) - A) % 5 == 1, "p=5 check failed")

    # All three witness depths are units mod 11
    witness_depths = (v3_A, v7_B, v11_C)
    check(witness_depths == (1, 1, 87847), f"Witness depths mismatch: {witness_depths}")
    check(all(depth % 11 != 0 for depth in witness_depths), "Not all witness depths are 11-units")
    check(lcm(*witness_depths) % 11 == 1, "lcm of witness depths != 1 mod 11")

    print(f"  Triple (60, 11^87847 - 60, 11^87847): positive, primitive (gcd(60, 11) = 1).")
    print(f"  Odd channel witnesses: 3 || A (d_3=1), 7 || B (11^87847 == 39 mod 49 => B == 28 mod 49, d_7=1), 11^87847 || C (d_11=87847).")
    print(f"  All witness depths {witness_depths} are 11-units (lcm == 1 mod 11).")


# =============================================================================
# Section 7: Full Multi-Prime Sweep (Replaying rounds/024/check.py + Extensions)
# =============================================================================

def verify_multiprime_sweep() -> None:
    print("\n=== Section 7: Full 9-Prime Sweep (Replaying rounds/024/check.py) + Nontrivial eta_0 ===")
    primes = (7, 11, 13, 17, 19, 23, 29, 31, 37)
    B_nums = bernoulli_numbers(20)
    gaps: Counter[int] = Counter()
    sharp_witnesses: list[tuple[int, int, int, int, bool, bool]] = []
    minors_closed_checked = 0

    for p in primes:
        for k in range(4, min(p - 2, 17), 2):
            M = k + 1
            Q = p ** (2 * M + 1)
            inv = {n: invert_matrix_mod(node_matrix_mod(n, p, Q, eta0=1), p, Q) for n in (M - 1, M)}
            d_list = (
                [i + p ** r for i in range(1, p) for r in range(1, M + 2)]
                + [1 + j * (p ** (p - M)) for j in range(1, p) if p - M <= M]
            )
            for d in d_list:
                # Direct matrix inversion
                x_M = [pow(d, -t, Q) for t in range(M)]
                c_M = mat_vec_mod(inv[M], x_M, Q)
                B_M_act = weighted_minimum_B(c_M, p)
                B_M_exp, _ = firstnode_formula_B(M, p, d, Q, eta0=1)
                check(B_M_act == B_M_exp, f"B_M mismatch at p={p}, k={k}, d={d}: {B_M_act} vs {B_M_exp}")

                c_Mm1 = mat_vec_mod(inv[M - 1], x_M[: M - 1], Q)
                B_Mm1_act = weighted_minimum_B(c_Mm1, p)
                B_Mm1_exp, _ = firstnode_formula_B(M - 1, p, d, Q, eta0=1)
                check(B_Mm1_act == B_Mm1_exp, f"B_{{M-1}} mismatch at p={p}, k={k}, d={d}: {B_Mm1_act} vs {B_Mm1_exp}")

                g = 1 + B_Mm1_act - B_M_act
                check(0 <= g <= 3, f"Gap out of bounds at p={p}, k={k}, d={d}: g={g}")
                gaps[g] += 1

                # Verify Minors.md closed resonance range: p > 2k+1 or d != 1 mod p => g in {0, 1}
                if p > 2 * k + 1 or (d % p != 1):
                    check(g in (0, 1), f"Minors.md closed range violated at p={p}, k={k}, d={d}: g={g}")
                    minors_closed_checked += 1

                if g == 3:
                    lam_Mm1 = p - M
                    u = (d - 1) // (p ** lam_Mm1)
                    check(d == 1 + u * (p ** lam_Mm1), f"Sharp g=3 not of form 1 + u*p^lam: p={p}, k={k}, d={d}")
                    check(u == (-(M - 2)) % p, f"Sharp u != -(k-1) mod p at p={p}, k={k}: got {u}")
                    # Check AP19 good-prime status and AP48b primitive-bottom status
                    b_k = -Fraction(4 ** k, 2 * factorial(k) * (k + 2)) * B_nums[k + 2]
                    r_k = Fraction(1, 2 ** (k + 1)) - Fraction(1, 1)
                    good_norm = (
                        v_p_frac(b_k, p) == 0
                        and v_p_frac(Fraction(1, 1) - r_k, p) == 0
                        and v_p_frac(Fraction(1, 1) + 2 * r_k, p) == 0
                        and v_p_frac(Fraction(1, 1) / (b_k * (Fraction(1, 1) - r_k)) - Fraction(1, 1) / (b_k * (Fraction(1, 1) + 2 * r_k)), p) == 0
                    )
                    m_tw = p - k - 1
                    ap48b_prim = (v_p_frac(Fraction(2 ** k - 1, 1) * B_nums[m_tw], p) == 0)
                    sharp_witnesses.append((p, k, u, d, good_norm, ap48b_prim))

    expected_gaps = Counter({1: 9366, 0: 3557, 2: 430, 3: 17})
    check(gaps == expected_gaps, f"Gap count mismatch vs results.txt: {gaps} vs {expected_gaps}")
    check(sum(gaps.values()) == 13370, f"Total sweep count != 13370: {sum(gaps.values())}")
    check(len(sharp_witnesses) == 17, f"Expected 17 sharp witnesses, got {len(sharp_witnesses)}")
    # Confirm (11, 6, 6, 87847) is the FIRST sharp witness with both good normalization and primitive bottom
    good_prim_sharp = [(p, k, u, d) for (p, k, u, d, gn, ap) in sharp_witnesses if gn and ap]
    check(good_prim_sharp[0] == (11, 6, 6, 87847), f"First good+primitive sharp witness != (11,6,6,87847): {good_prim_sharp[0]}")

    # Extended sweep with nontrivial auxiliary units eta_0 in {2, 3, 5}
    eta_sweep_count = 0
    for p in (7, 11, 13, 17, 19):
        for k in range(4, min(p - 2, 13), 2):
            M = k + 1
            Q = p ** (2 * M + 1)
            for eta0 in (2, 3, 5):
                if eta0 % p == 0:
                    continue
                inv = {n: invert_matrix_mod(node_matrix_mod(n, p, Q, eta0=eta0), p, Q) for n in (M - 1, M)}
                for j in range(1, p):
                    for r in (p - 1 - M, p - M):
                        d = 1 + j * (p ** r)
                        x_M = [pow(d, -t, Q) for t in range(M)]
                        B_M_act = weighted_minimum_B(mat_vec_mod(inv[M], x_M, Q), p)
                        B_M_exp, _ = firstnode_formula_B(M, p, d, Q, eta0=eta0)
                        B_Mm1_act = weighted_minimum_B(mat_vec_mod(inv[M - 1], x_M[: M - 1], Q), p)
                        B_Mm1_exp, _ = firstnode_formula_B(M - 1, p, d, Q, eta0=eta0)
                        check(B_M_act == B_M_exp and B_Mm1_act == B_Mm1_exp, f"Nontrivial eta0={eta0} mismatch at p={p}, k={k}, d={d}")
                        check(0 <= 1 + B_Mm1_act - B_M_act <= 3, "Gap out of bounds for nontrivial eta0")
                        eta_sweep_count += 1

    print(f"  Replayed all 13,370 instances across 9 primes: gap counts = {dict(sorted(gaps.items()))} (exact match to results.txt).")
    print(f"  Verified {minors_closed_checked} Minors.md closed-range instances all satisfy g in {{0, 1}}.")
    print(f"  Found all 17 g=3 witnesses; {len(good_prim_sharp)} satisfy AP19 good-prime & AP48b primitive bottom;")
    print(f"    first such witness is (p=11, k=6, u=6, d=87847) [while (p=7, k=4, u=4, d=197) fails AP19 good-prime: 7|denom(b_4)].")
    excluded_sharp = [(p, k, u, d, gn, ap) for (p, k, u, d, gn, ap) in sharp_witnesses if not (gn and ap)]
    print(f"    excluded g=3 witnesses (p, k, u, d, AP19_good, AP48b_prim): {excluded_sharp}")
    print(f"  Verified {eta_sweep_count} additional nontrivial auxiliary-unit (eta_0 in {{2,3,5}}) critical-exponent instances.")


# =============================================================================
# Section 8: Verification of k-Independent Bound b <= 3 min(nu, d) + 3
# =============================================================================

def verify_k_independent_bound() -> None:
    print("\n=== Section 8: Verification of b <= 3 min(nu, d) + 3 (FirstNode.md:35-39) ===")
    # 8a. Exhaustive finite check of the pure algebraic deduction from g <= 3 and AP66.2 (b <= 3d - 3 - s)
    alg_checked = 0
    tight_hits = 0
    for M in range(5, 16, 2):
        for d in range(M, M + 15):
            T = 2 * d - M
            for g in range(4):
                for s in range(0, d - M + 4):
                    for nu in list(range(0, T + 4)) + [INF]:
                        # Upper bound allowed by FirstNode.md + AP66.2
                        ap66_cap = 3 * d - 3 - s
                        if nu <= T - 3:
                            b_max = min(nu + g, ap66_cap)
                        else:
                            b_max = ap66_cap
                        rhs = 3 * min(nu, d) + 3
                        check(b_max <= rhs, f"Algebraic bound failed: M={M}, d={d}, g={g}, s={s}, nu={nu}: {b_max} > {rhs}")
                        if d == M and nu == T - 2 and s == 0:
                            check(ap66_cap == rhs == 3 * d - 3, "Tight boundary d=M, nu=T-2=d-2 failed")
                            tight_hits += 1
                        alg_checked += 1

    # 8b. Direct 2x2 minor checks of b <= 3 min(nu, d) + 3 across diverse (p, k, d, nu)
    minor_bound_checked = 0
    test_configs = [
        (11, 6, 7),       # d = M = 7 (minimum depth, tight boundary!)
        (11, 6, 8),       # d = M + 1
        (11, 6, 12),      # d == 1 mod 11, r = 1
        (11, 6, 13),      # d == 2 mod 11
        (11, 6, 87847),   # sharp g = 3
        (13, 6, 7),       # d = M = 7
        (13, 8, 9),       # d = M = 9
        (13, 8, 1 + 6 * 13**4),  # sharp g = 3 at p=13, k=8 (u = -(8-1) = -7 == 6 mod 13, lam_8 = 4)
    ]
    for p, k, d in test_configs:
        M = k + 1
        T = 2 * d - M
        prec = 2 * M + 6
        nu_list = sorted({v for v in (0, 1, 2, T - 4, T - 3, T - 2, T - 1, T, T + 1) if v >= 0}) + [None]
        for nu in nu_list:
            s, b, _ = direct_minors_b(k, p, d, nu=nu, precision=prec, eta0=1, u_t=1, u_C=1, U_mod=1)
            rhs = 3 * (d if nu is None else min(nu, d)) + 3
            check(0 <= b <= rhs, f"Direct minor bound failed at (p={p},k={k},d={d},nu={nu}): b={b} > {rhs}")
            check(b <= 3 * d - 3 - s, f"AP66.2 bound failed at (p={p},k={k},d={d},nu={nu}): b={b} > {3*d-3-s}")
            minor_bound_checked += 1

    print(f"  Algebraic deduction checked over {alg_checked} (M, d, g, s, nu) tuples ({tight_hits} tight d=M, nu=T-2 boundary hits).")
    print(f"  Direct 2x2 minor check of b <= 3 min(nu, d) + 3 and b <= 3d - 3 - s passed on {minor_bound_checked} instances.")


# =============================================================================
# Section 9: Explicit NEGATIVE CONTROLS
# =============================================================================

def verify_negative_controls() -> None:
    print("\n=== Section 9: Explicit Negative Controls (Asserted to Break Sharp Resonance) ===")
    k, p, M = 6, 11, 7
    prec = 20
    Q = p ** prec

    # NC1: Perturbed multiplier u != 6 at k=6, p=11, d = 1 + u * 11^4
    S7_inv = invert_matrix_mod(node_matrix_mod(7, p, Q, eta0=1), p, Q)
    S6_inv = invert_matrix_mod(node_matrix_mod(6, p, Q, eta0=1), p, Q)
    for u_bad in (1, 2, 3, 4, 5, 7, 8, 9, 10):
        d_bad = 1 + u_bad * (p ** 4)
        x7 = [pow(d_bad, -i, Q) for i in range(7)]
        B7 = weighted_minimum_B(mat_vec_mod(S7_inv, x7, Q), p)
        B6 = weighted_minimum_B(mat_vec_mod(S6_inv, x7[:6], Q), p)
        g = 1 + B6 - B7
        check(g < 3 and g == 2, f"NC1 failed: perturbed u={u_bad} did not break g=3 (got g={g})")

    # NC2: Perturbed exponent r != 4 at k=6, p=11, d = 1 + 6 * 11^r
    nc2_gaps = {}
    for r_bad in (1, 2, 3, 5, 6):
        d_bad = 1 + 6 * (p ** r_bad)
        x7 = [pow(d_bad, -i, Q) for i in range(7)]
        B7 = weighted_minimum_B(mat_vec_mod(S7_inv, x7, Q), p)
        B6 = weighted_minimum_B(mat_vec_mod(S6_inv, x7[:6], Q), p)
        g = 1 + B6 - B7
        nc2_gaps[r_bad] = g
        check(g < 3, f"NC2 failed: perturbed exponent r={r_bad} did not break g=3 (got g={g})")
    check(nc2_gaps == {1: 1, 2: 1, 3: 1, 5: 2, 6: 2}, f"NC2 unexpected gaps: {nc2_gaps}")

    # NC3: Perturbed prime/modulus p = 13 > 2k - 1 = 11 at the same weight k = 6, M = 7
    p_bad = 13
    Q_bad = p_bad ** 18
    S7_bad_inv = invert_matrix_mod(node_matrix_mod(7, p_bad, Q_bad, eta0=1), p_bad, Q_bad)
    S6_bad_inv = invert_matrix_mod(node_matrix_mod(6, p_bad, Q_bad, eta0=1), p_bad, Q_bad)
    max_g_p13 = 0
    for r in range(1, 9):
        for u in range(1, p_bad):
            d_cand = 1 + u * (p_bad ** r)
            x7 = [pow(d_cand, -i, Q_bad) for i in range(7)]
            B7 = weighted_minimum_B(mat_vec_mod(S7_bad_inv, x7, Q_bad), p_bad)
            B6 = weighted_minimum_B(mat_vec_mod(S6_bad_inv, x7[:6], Q_bad), p_bad)
            g = 1 + B6 - B7
            if g > max_g_p13:
                max_g_p13 = g
            check(g < 3, f"NC3 failed: p=13, k=6 attained g={g} >= 3 at r={r}, u={u}")
    # Also test literal d = 87847 at p = 13
    check(87847 % 13 != 0, "13 should not divide 87847")
    x7_lit = [pow(87847, -i, Q_bad) for i in range(7)]
    g_lit = 1 + weighted_minimum_B(mat_vec_mod(S6_bad_inv, x7_lit[:6], Q_bad), p_bad) - weighted_minimum_B(mat_vec_mod(S7_bad_inv, x7_lit, Q_bad), p_bad)
    check(g_lit < 3 and max_g_p13 == 1, f"NC3 unexpected max_g={max_g_p13}, g_lit={g_lit}")

    # NC4: Omitted A164 first-column correction (uncorrected Vandermonde V^(n)) at k=6, p=11, d=87847
    V7_inv = invert_matrix_mod(node_matrix_mod(7, p, Q, include_correction=False), p, Q)
    V6_inv = invert_matrix_mod(node_matrix_mod(6, p, Q, include_correction=False), p, Q)
    x7_sharp = [pow(87847, -i, Q) for i in range(7)]
    B7_uncorr = weighted_minimum_B(mat_vec_mod(V7_inv, x7_sharp, Q), p)
    B6_uncorr = weighted_minimum_B(mat_vec_mod(V6_inv, x7_sharp[:6], Q), p)
    g_uncorr = 1 + B6_uncorr - B7_uncorr
    check(B7_uncorr == 4 and B6_uncorr == 4 and g_uncorr == 1, f"NC4 failed: uncorrected g={g_uncorr}")

    # NC5: Perturbed global triple witness (d = 87848 breaks both 7 | B and d == 1 mod 11; A = 66 breaks primitivity)
    d_pert_global = 87848
    check(d_pert_global % 11 != 1, "NC5: d=87848 should not be 1 mod 11")
    B_pert_mod_7 = (pow(11, d_pert_global, 7) - 60) % 7
    check(B_pert_mod_7 != 0, f"NC5: expected 7 not dividing 11^87848 - 60, got mod 7 = {B_pert_mod_7}")
    check(gcd(66, 11) == 11 > 1, "NC5: A=66 should break primitivity with C=11^87847")

    print("  NC1 (perturbed u in {1..5,7..10} at k=6, p=11): all break e_6=1 and drop g from 3 to 2.")
    print(f"  NC2 (perturbed exponent r in {{1,2,3,5,6}} at u=6): gaps={nc2_gaps}, all break g=3.")
    print(f"  NC3 (perturbed modulus p=13 at k=6): max g = {max_g_p13} across 96 (r,u) pairs (and g={g_lit} at d=87847); g=3 unattainable.")
    print(f"  NC4 (omitted A164 first-column correction at d=87847): B_7={B7_uncorr}, B_6={B6_uncorr}, g={g_uncorr} != 3.")
    print(f"  NC5 (perturbed global triple d=87848 -> B=={B_pert_mod_7} mod 7, d!=1 mod 11; A=66 -> gcd=11): breaks global witness.")


def main() -> None:
    verify_structural_identities()
    verify_sharp_example()
    verify_direct_minors()
    verify_ap_constants()
    verify_global_triple()
    verify_multiprime_sweep()
    verify_k_independent_bound()
    verify_negative_controls()
    print(f"\nALL CHECKS PASSED: {ASSERTION_COUNT} exact assertions verified, 5 negative controls confirmed.")


if __name__ == "__main__":
    main()
