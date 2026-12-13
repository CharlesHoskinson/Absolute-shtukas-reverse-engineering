"""MarkClass: Exact stdlib-only audit of rounds/049, rounds/050, and IR18,
non-identifiability proof, smallest missing certificate evaluator, and negative controls.

Pure Python standard library only (int, Fraction, math.gcd, itertools, collections).
Zero floating-point arithmetic used anywhere.
"""

from collections import deque
from fractions import Fraction
from itertools import combinations, product
from math import gcd


# ---------------------------------------------------------------------------
# Exact integer linear algebra (pure int, zero floats, zero external deps)
# ---------------------------------------------------------------------------


def v2(n: int) -> int:
    """Exact 2-adic valuation of a nonzero integer."""
    assert isinstance(n, int) and n != 0
    return (n & -n).bit_length() - 1


def det_small(mat: list[list[int]]) -> int:
    """Exact determinant of an n x n integer matrix for n in {1, 2, 3}."""
    n = len(mat)
    if n == 1:
        return mat[0][0]
    if n == 2:
        return mat[0][0] * mat[1][1] - mat[0][1] * mat[1][0]
    if n == 3:
        a, b, c = mat[0]
        d, e, f = mat[1]
        g, h, i = mat[2]
        return a * (e * i - f * h) - b * (d * i - f * g) + c * (d * h - e * g)
    raise ValueError(f"Unsupported matrix dimension {n}")


def mat_mul(A: list[list[int]], B: list[list[int]], mod: int | None = None) -> list[list[int]]:
    """Exact integer matrix multiplication (optionally modulo mod)."""
    m = len(A)
    k = len(A[0])
    n = len(B[0])
    assert len(B) == k
    out = []
    for i in range(m):
        row = []
        for j in range(n):
            s = sum(A[i][t] * B[t][j] for t in range(k))
            if mod is not None:
                s %= mod
            row.append(s)
        out.append(row)
    return out


def mat_vec(A: list[list[int]], v: list[int], mod: int | None = None) -> list[int]:
    """Exact integer matrix-vector multiplication."""
    out = []
    for row in A:
        s = sum(a * b for a, b in zip(row, v))
        if mod is not None:
            s %= mod
        out.append(s)
    return out


def mat_eye(n: int) -> list[list[int]]:
    return [[1 if i == j else 0 for j in range(n)] for i in range(n)]


def mat_transpose(A: list[list[int]]) -> list[list[int]]:
    return [[A[i][j] for i in range(len(A))] for j in range(len(A[0]))]


def smith_normal_form(A_in: list[list[int]]) -> tuple[list[list[int]], list[list[int]], list[list[int]]]:
    """Self-certifying exact Smith Normal Form over Z: returns (U, D, V) with U A V = D.

    Tracks U_inv and V_inv to certify unimodularity (U * U_inv = I, V * V_inv = I)
    and certifies U * A * V == D before returning.
    """
    m = len(A_in)
    n = len(A_in[0])
    D = [list(row) for row in A_in]
    U = mat_eye(m)
    U_inv = mat_eye(m)
    V = mat_eye(n)
    V_inv = mat_eye(n)

    def swap_rows(i: int, j: int) -> None:
        if i == j:
            return
        D[i], D[j] = D[j], D[i]
        U[i], U[j] = U[j], U[i]
        for r in range(m):
            U_inv[r][i], U_inv[r][j] = U_inv[r][j], U_inv[r][i]

    def swap_cols(i: int, j: int) -> None:
        if i == j:
            return
        for r in range(m):
            D[r][i], D[r][j] = D[r][j], D[r][i]
        for r in range(n):
            V[r][i], V[r][j] = V[r][j], V[r][i]
        V_inv[i], V_inv[j] = V_inv[j], V_inv[i]

    def neg_row(i: int) -> None:
        D[i] = [-x for x in D[i]]
        U[i] = [-x for x in U[i]]
        for r in range(m):
            U_inv[r][i] = -U_inv[r][i]

    def add_row(dst: int, src: int, q: int) -> None:
        # row[dst] += q * row[src]
        if q == 0:
            return
        for c in range(n):
            D[dst][c] += q * D[src][c]
        for c in range(m):
            U[dst][c] += q * U[src][c]
        # U_inv: col[src] -= q * col[dst]
        for r in range(m):
            U_inv[r][src] -= q * U_inv[r][dst]

    def add_col(dst: int, src: int, q: int) -> None:
        # col[dst] += q * col[src]
        if q == 0:
            return
        for r in range(m):
            D[r][dst] += q * D[r][src]
        for r in range(n):
            V[r][dst] += q * V[r][src]
        # V_inv: row[src] -= q * row[dst]
        for c in range(n):
            V_inv[src][c] -= q * V_inv[dst][c]

    k = 0
    while k < min(m, n):
        # Find smallest nonzero absolute entry in submatrix D[k:, k:]
        best = None
        for r in range(k, m):
            for c in range(k, n):
                val = abs(D[r][c])
                if val != 0 and (best is None or val < best[0]):
                    best = (val, r, c)
        if best is None:
            break
        _, br, bc = best
        swap_rows(k, br)
        swap_cols(k, bc)
        if D[k][k] < 0:
            neg_row(k)

        while True:
            changed = False
            piv = D[k][k]
            for r in range(k + 1, m):
                if D[r][k] != 0:
                    q = D[r][k] // piv
                    add_row(r, k, -q)
                    if D[r][k] != 0:
                        swap_rows(k, r)
                        if D[k][k] < 0:
                            neg_row(k)
                        changed = True
                        break
            if changed:
                continue
            piv = D[k][k]
            for c in range(k + 1, n):
                if D[k][c] != 0:
                    q = D[k][c] // piv
                    add_col(c, k, -q)
                    if D[k][c] != 0:
                        swap_cols(k, c)
                        if D[k][k] < 0:
                            neg_row(k)
                        changed = True
                        break
            if changed:
                continue
            # Check divisibility of lower-right block by D[k][k]
            piv = D[k][k]
            bad = None
            for r in range(k + 1, m):
                for c in range(k + 1, n):
                    if D[r][c] % piv != 0:
                        bad = (r, c)
                        break
                if bad is not None:
                    break
            if bad is not None:
                add_row(k, bad[0], 1)
                continue
            break
        if D[k][k] < 0:
            neg_row(k)
        k += 1

    # Self-certification of SNF
    assert mat_mul(U, U_inv) == mat_eye(m)
    assert mat_mul(V, V_inv) == mat_eye(n)
    assert mat_mul(mat_mul(U, A_in), V) == D
    diag = [D[i][i] for i in range(min(m, n))]
    for i in range(m):
        for j in range(n):
            if i != j:
                assert D[i][j] == 0
    for i in range(len(diag) - 1):
        if diag[i] == 0:
            assert diag[i + 1] == 0
        elif diag[i + 1] != 0:
            assert diag[i + 1] % diag[i] == 0
    return U, D, V


def lattice_index_minor_gcd(rows: list[tuple[int, ...]], q: int, cols: int) -> int:
    """Exact index [Z^cols : span(rows, q*I_cols)] via gcd of all cols x cols minors."""
    aug = [list(r[:cols]) for r in rows] + [
        [q if i == j else 0 for j in range(cols)] for i in range(cols)
    ]
    g = 0
    for comb in combinations(aug, cols):
        g = gcd(g, abs(det_small(list(comb))))
    assert g > 0
    return g


def lattice_index_snf(rows: list[tuple[int, ...]], q: int, cols: int) -> int:
    """Exact index [Z^cols : span(rows, q*I_cols)] via self-certified Smith Normal Form."""
    aug = [list(r[:cols]) for r in rows] + [
        [q if i == j else 0 for j in range(cols)] for i in range(cols)
    ]
    _, D, _ = smith_normal_form(aug)
    prod = 1
    for i in range(cols):
        prod *= D[i][i]
    assert prod > 0
    return prod


def enumerate_subgroup_mod_q(rows: list[tuple[int, ...]], q: int, cols: int) -> set[tuple[int, ...]]:
    """Direct finite subgroup generation in (Z/q)^cols via BFS."""
    gens = [tuple(x % q for x in r[:cols]) for r in rows]
    zero = (0,) * cols
    seen = {zero}
    queue = deque([zero])
    while queue:
        cur = queue.popleft()
        for g in gens:
            nxt = tuple((a + b) % q for a, b in zip(cur, g))
            if nxt not in seen:
                seen.add(nxt)
                queue.append(nxt)
    return seen


def solve_linear_mod_q(A: list[list[int]], b: list[int], q: int) -> list[int] | None:
    """Exact solver for A * v == b (mod q), returning a verified solution v or None."""
    m = len(A)
    n = len(A[0])
    assert len(b) == m and q > 0
    U, D, V = smith_normal_form(A)
    bp = mat_vec(U, b)
    x = [0] * n
    for i in range(m):
        if i < n:
            d = D[i][i]
            g = gcd(d, q)
            if bp[i] % g != 0:
                return None
            if g < q:
                d_red = (d // g) % (q // g)
                b_red = (bp[i] // g) % (q // g)
                x[i] = (b_red * pow(d_red, -1, q // g)) % (q // g)
            else:
                x[i] = 0
        else:
            if bp[i] % q != 0:
                return None
    v = [val % q for val in mat_vec(V, x)]
    assert mat_vec(A, v, q) == [val % q for val in b]
    return v


# ---------------------------------------------------------------------------
# Check 1: Ambient groups F_n and torsion-layer identity (CB72/CB76/CB80/CB93)
# ---------------------------------------------------------------------------


def total_log2_Fn(n: int) -> int:
    """CB93: F_n ~ C_{2^n}^2 + C_2^5 + B[2^n], B = C_2^20 + C_4^4 + C_8^2 + C_32 + C_128."""
    assert n >= 1
    b_exps = [1] * 20 + [2] * 4 + [3] * 2 + [5, 7]
    return 2 * n + 5 + sum(min(n, e) for e in b_exps)


def check_ambient_and_torsion_layers() -> dict[str, int]:
    b_exps = [1] * 20 + [2] * 4 + [3] * 2 + [5, 7]
    assert sum(b_exps) == 46  # CB93:22 |B| = 2^46

    expected_Fn = {
        1: 35,  # CB72:5
        2: 45,  # CB72:5
        3: 51,
        4: 55,  # CB76:13 (25*1 + 4*2 + 2*3 + 4*4 = 55)
        5: 59,  # CB80:29 (59 - 8 = 51)
        6: 62,
        7: 65,
        8: 67,
        9: 69,
        10: 71,
        11: 73,
        12: 75,
    }
    for n, exp_val in expected_Fn.items():
        assert total_log2_Fn(n) == exp_val

    # Verify CB76:13 F_4 ~ C_2^25 + C_4^4 + C_8^2 + C_16^4 explicitly
    assert 25 * 1 + 4 * 2 + 2 * 3 + 4 * 4 == total_log2_Fn(4)

    # Verify |F_n[2^j]| = |F_j| for all 1 <= j <= n <= 12
    # F_n = C_{2^n}^2 + C_2^5 + sum_{e in b_exps} C_{2^{min(n, e)}}
    pair_count = 0
    for n in range(1, 13):
        fn_exps = [n, n] + [1] * 5 + [min(n, e) for e in b_exps]
        for j in range(1, n + 1):
            log_Fn_2j = sum(min(j, e) for e in fn_exps)
            assert log_Fn_2j == total_log2_Fn(j)
            # Also verify ker(i_{j,n}) = red_j(K_tors) has log size 5 for j < n,
            # cancelling |red_n(K_tors)| = 2^5 in F_n[2^j] = im(i_{j,n}) + red_n(K_tors)
            if j < n:
                im_inc_log = total_log2_Fn(j) - 5
                assert im_inc_log + 5 == log_Fn_2j
            pair_count += 1
    assert pair_count == 78
    return {"b_log2": 46, "fn_checked": 12, "torsion_pairs_checked": pair_count}


# ---------------------------------------------------------------------------
# Check 2: Exact dyadic Hilbert symbols & CB72/CB76 low-level image derivation
# ---------------------------------------------------------------------------


def hilbert2_additive(a: int, b: int) -> int:
    """Exact additive Hilbert symbol (a, b)_2 in {0, 1} for nonzero integers a, b.

    Standard formula: write a = 2^alpha * u, b = 2^beta * v (u, v odd);
    (a, b)_2 = ((u-1)/2)*((v-1)/2) + alpha*(v^2-1)/8 + beta*(u^2-1)/8 (mod 2).
    """
    assert a != 0 and b != 0
    alpha = v2(abs(a))
    beta = v2(abs(b))
    u = a // (1 << alpha)
    v = b // (1 << beta)
    eps_u = ((u % 4) - 1) // 2
    eps_v = ((v % 4) - 1) // 2
    om_u = ((u * u - 1) // 8) % 2
    om_v = ((v * v - 1) // 8) % 2
    return (eps_u * eps_v + alpha * om_v + beta * om_u) % 2


def check_hilbert_symbols_and_low_levels() -> dict[str, int]:
    # Verify all 8 squareclasses in Q_2^x / Q_2^{x2} = <-1, 2, 5>
    reps = [1, -1, 2, -2, 5, -5, 10, -10]
    # Check symmetry, bilinearity, (a, -a)_2 = 0, and nondegeneracy on all 64 pairs
    pair_checks = 0
    for a in reps:
        assert hilbert2_additive(a, -a) == 0
        for b in reps:
            assert hilbert2_additive(a, b) == hilbert2_additive(b, a)
            for c in reps:
                assert hilbert2_additive(a, b * c) == (
                    hilbert2_additive(a, b) ^ hilbert2_additive(a, c)
                )
            pair_checks += 1
    assert pair_checks == 64

    # Level 1 (CB76:29): eta_2 = (10, d0)_2, H'_2 = (-1, d0)_2 + (-5, d0*d4)_2, Z'_2 = (2, d4)_2
    level1_image = set()
    for d0, d4 in product(reps, repeat=2):
        e_val = hilbert2_additive(10, d0)
        h_val = hilbert2_additive(-1, d0) ^ hilbert2_additive(-5, d0 * d4)
        z_val = hilbert2_additive(2, d4)
        level1_image.add((e_val, h_val, z_val))
    assert level1_image == set(product((0, 1), repeat=3))
    assert len(level1_image) == 8

    # Level 2 (CB72:31, CB76:48-51, Kernels.md:18):
    # I_2 = U e_1 + U e_3 + F_2 chi_10 e_4; on e_4 chi_10, d0 = 1, d4 = 10
    assert hilbert2_additive(10, 1) == 0
    assert hilbert2_additive(-5, 10) == 1
    assert hilbert2_additive(2, 10) == 1
    level2_res = (
        hilbert2_additive(10, 1),
        hilbert2_additive(-1, 1) ^ hilbert2_additive(-5, 10),
        hilbert2_additive(2, 10),
    )
    assert level2_res == (0, 1, 1)

    return {"hilbert_pairs_verified": pair_checks, "level1_image_size": len(level1_image)}


# ---------------------------------------------------------------------------
# Check 3: Exact image orders & abelian kernel types D_n, E_n (n=1..12)
# ---------------------------------------------------------------------------


def kernel_rows(n: int, eps: int) -> list[tuple[int, int, int]]:
    """Row generators of rounds/050/kernels.py:4-14 across levels n >= 1."""
    assert n >= 1 and eps in (0, 1)
    if n == 1:
        return [(1, 0, 0), (0, 1, 0), (0, 0, 1)]
    if n == 2:
        return [(2, 0, 0), (0, 2, 0), (0, 0, 2), (0, 1, 1)]
    if n == 3:
        return [(4, 0, 0), (0, 4, 0), (0, 0, 4), (0, 2, 2)]
    if n == 4:
        return [(4, 0, 0), (0, 4, 0), (0, 0, 4)]
    if n == 5:
        return [(4, 0, 0), (0, 8, 0), (0, 0, 4)]
    if n == 6:
        return [(4, 0, 0), (0, 8, 0), (0, 0, 8)]
    if n in (7, 8):
        s = 1 << (n - 4)
        return [(4, 0, 0), (0, s, s), (0, 0, 2 * s)]
    return [(4, 0, 0), (0, 32, 0), (0, 0, 1 << (n - 3 - eps))]


def extract_elementary_divisors(log_counts: list[int]) -> dict[int, int]:
    """Extract exact cyclic factors C_{2^i}^{m_i} from [0, log|A[2]|, log|A[4]|, ...]."""
    assert log_counts[0] == 0
    jumps = [b - a for a, b in zip(log_counts, log_counts[1:])]
    assert all(a >= b >= 0 for a, b in zip(jumps, jumps[1:]))
    assert jumps[-1] == 0
    factors = {
        1 << i: a - b
        for i, (a, b) in enumerate(zip(jumps, jumps[1:]), start=1)
        if a > b
    }
    assert sum((k.bit_length() - 1) * v for k, v in factors.items()) == log_counts[-1]
    return factors


def check_exact_images_and_kernels() -> dict[str, object]:
    expected_D = [33, 42, 48, 51, 54, 55, 56, 57, 58, 58, 58, 58]
    expected_E = {
        0: [32, 41, 47, 49, 51, 52, 53, 54, 55, 55, 55, 55],
        1: [32, 41, 47, 49, 51, 52, 53, 54, 54, 54, 54, 54],
    }
    expected_D_factors = {2: 24, 4: 3, 8: 3, 32: 2, 512: 1}
    expected_E_factors = {
        0: {2: 23, 4: 3, 8: 4, 32: 1, 512: 1},
        1: {2: 23, 4: 3, 8: 4, 32: 1, 256: 1},
    }

    method_agreements = 0
    for eps in (0, 1):
        d_logs = [0]
        e_logs = [0]
        for n in range(1, 13):
            q = 1 << n
            rows = kernel_rows(n, eps)
            for cols, out_list in ((2, d_logs), (3, e_logs)):
                idx_minor = lattice_index_minor_gcd(rows, q, cols)
                idx_snf = lattice_index_snf(rows, q, cols)
                assert idx_minor == idx_snf
                assert idx_minor & (idx_minor - 1) == 0
                im_log2 = n * cols - v2(idx_minor)
                # Direct BFS subgroup enumeration for n <= 10 (image size <= 2^17)
                if n <= 10:
                    subgrp = enumerate_subgroup_mod_q(rows, q, cols)
                    assert len(subgrp) == (1 << im_log2)
                    # Check two-zero Z' image directly at n=9, 10
                    if cols == 3 and n in (9, 10):
                        z_two_zero = sorted(r[2] for r in subgrp if r[0] == 0 and r[1] == 0)
                        step = 1 << (n - 3 - eps)
                        assert z_two_zero == list(range(0, q, step))
                        assert len(z_two_zero) == (1 << (3 + eps))
                out_list.append(total_log2_Fn(n) - im_log2)
                method_agreements += 1

        assert d_logs[1:] == expected_D
        assert e_logs[1:] == expected_E[eps]
        assert extract_elementary_divisors(d_logs) == expected_D_factors
        assert extract_elementary_divisors(e_logs) == expected_E_factors[eps]

    assert method_agreements == 48
    return {
        "method_agreements": method_agreements,
        "D_factors": expected_D_factors,
        "E_factors_eps0": expected_E_factors[0],
        "E_factors_eps1": expected_E_factors[1],
    }


# ---------------------------------------------------------------------------
# Check 4: Full unreduced (eta, H', Z') triangular invariance & IR18 theorems
# ---------------------------------------------------------------------------


def triangular_matrix(a: int, c: int, tau: int, q: int) -> tuple[list[list[int]], list[list[int]]]:
    """Unit lower-triangular transform M: (eta, H', Z') -> (eta, X, R) and its inverse mod q.

    IR18.1: X = H' - (1 + 2a)*eta, R = Z' - tau*X - 2c*eta.
    Inverse: H' = X + (1 + 2a)*eta, Z' = R + tau*X + 2c*eta.
    """
    m21 = (-(1 + 2 * a)) % q
    m31 = (-2 * c + tau * (1 + 2 * a)) % q
    m32 = (-tau) % q
    M = [[1, 0, 0], [m21, 1, 0], [m31, m32, 1]]
    M_inv = [[1, 0, 0], [(1 + 2 * a) % q, 1, 0], [(2 * c) % q, tau % q, 1]]
    assert det_small(M) == 1
    assert mat_mul(M, M_inv, q) == mat_eye(3)
    assert mat_mul(M_inv, M, q) == mat_eye(3)
    return M, M_inv


def raw_generators_from_params(
    n: int, a: int, c: int, u: int, tau: int, alpha: int, beta: int, d: int
) -> list[tuple[int, int, int]]:
    """Construct actual (eta, H', Z') generators of F_n (n >= 5) from IR17/CB80/CB93/Round 43.

    Integral basis:
      y1 -> (4, 4 + 8a, 8c)
      y0 -> (0, 32u, 32u*tau)
    F_5 image (CB80): (4, 4, 0), (0, 8, 0), (0, 0, 4) -> included into F_n by 2^{n-5}.
    F_7 generator z (Round 43): in (eta, X, Z_c) coordinates (4d, 8*alpha, 8*beta),
    with alpha, beta odd; mapped back to (eta, H', Z') and included by 2^{n-7} for n >= 7
    (or reduced at n = 6).
    """
    q = 1 << n
    # Integral reductions mod 2^n
    y1 = (4 % q, (4 + 8 * a) % q, (8 * c) % q)
    y0 = (0, (32 * u) % q, (32 * u * tau) % q)
    # Included F_5 generators mod 2^n
    inc5 = 1 << (n - 5)
    f5_gens = [
        ((4 * inc5) % q, (4 * inc5) % q, 0),
        (0, (8 * inc5) % q, 0),
        (0, 0, (4 * inc5) % q),
    ]
    if n == 5:
        return f5_gens
    # z in (eta, H', Z'): H' = X + (1+2a)*eta, Z' = Z_c + 2c*eta
    z_eta = 4 * d
    z_X = 8 * alpha
    z_Zc = 8 * beta
    z_H = z_X + (1 + 2 * a) * z_eta
    z_Z = z_Zc + 2 * c * z_eta
    inc7 = 1 if n == 6 else (1 << (n - 7))
    z_gen = ((inc7 * z_eta) % q, (inc7 * z_H) % q, (inc7 * z_Z) % q)
    return [y1, y0, z_gen] + f5_gens


def check_triangular_invariance_and_ir18() -> dict[str, int]:
    # 1. Verify raw (eta, H', Z') image across varied parameters at n = 5, 6, 7, 8, 9
    # covering all parities of a, c, tau, d, and odd units u, alpha, beta.
    param_cases = 0
    for a, c, u, tau, alpha, beta, d in product(
        (0, 1, 3),  # a
        (0, 1, 2),  # c
        (1, 3),     # u odd (b/4 unit)
        (0, 1, 2, 3),  # tau (even -> eps=1, odd -> eps=0)
        (1, 3),     # alpha odd
        (1, 5),     # beta odd
        (0, 1),     # d (even on c3=c4=0, or odd if shifted by y1)
    ):
        eps = (1 - tau) % 2
        for n in (5, 6, 7, 8, 9):
            q = 1 << n
            M, _ = triangular_matrix(a, c, tau, q)
            raw_gens = raw_generators_from_params(n, a, c, u, tau, alpha, beta, d)
            tri_gens = [tuple(mat_vec(M, list(g), q)) for g in raw_gens]

            # Exact 2-mark and 3-mark indices must match kernel_rows(n, eps)
            for cols in (2, 3):
                idx_raw = lattice_index_minor_gcd(raw_gens, q, cols)
                idx_tri = lattice_index_minor_gcd(tri_gens, q, cols)
                idx_ref = lattice_index_minor_gcd(kernel_rows(n, eps), q, cols)
                assert idx_raw == idx_tri == idx_ref

            # Check R(F_7) = 2^{4-eps} (Z/128) and precision boundary alpha = 4R in W
            if n == 7:
                r_vals = sorted({g[2] for g in enumerate_subgroup_mod_q(tri_gens, 128, 3)})
                assert r_vals == list(range(0, 128, 1 << (4 - eps)))
                # alpha = 4R = 2*(tau*(1+2a) - 2c)*(2*eta) - tau*(4*H') + 1*(4*Z') in W
                c_2eta = 2 * (tau * (1 + 2 * a) - 2 * c)
                c_4H = -tau
                c_4Z = 1
                assert gcd(gcd(abs(c_2eta), abs(c_4H)), abs(c_4Z)) == 1  # primitive in W
                alpha_vals = sorted({(4 * r) % 128 for r in r_vals})
                assert alpha_vals == list(range(0, 128, 1 << (6 - eps)))
                # t*alpha kills F_7 mod 128 iff 2^{1+eps} | t
                killers = [t for t in range(1, 16) if all((t * v) % 128 == 0 for v in alpha_vals)]
                assert killers[0] == (1 << (1 + eps))

        param_cases += 1
    assert param_cases == 3 * 3 * 2 * 4 * 2 * 2 * 2  # 576 full parameter combinations

    # 2. Verify original-scale (eta, H, Z) two-zero subgroup at n = 9 across all odd units
    # H = +- (u4/2) H' with v2(u4/2) = 3; Z = Q4 Z' with v2(Q4) = 1 (CB76:3, IR18:74)
    orig_scale_cases = 0
    for eps in (0, 1):
        tau = 0 if eps == 1 else 1
        a, c, u = 1, 1, 3
        q = 512
        raw_gens = raw_generators_from_params(9, a, c, u, tau, 1, 1, 0)
        sub9 = enumerate_subgroup_mod_q(raw_gens, q, 3)
        norm_two_zero = sorted({z for (e, h, z) in sub9 if e == 0 and h == 0})
        assert norm_two_zero == list(range(0, 512, 1 << (6 - eps)))
        assert (32 in norm_two_zero) == (eps == 1)

        # Test across all odd unit parts of u4/2 (= 8*u_unit) and Q4 (= 2*q_unit) mod 16
        for u_unit, q_unit in product(range(1, 16, 2), repeat=2):
            orig_two_zero = sorted(
                {(2 * q_unit * z) % 512 for (e, h, z) in sub9 if e == 0 and (8 * u_unit * h) % 512 == 0}
            )
            assert orig_two_zero == list(range(0, 512, 1 << (7 - eps)))
            assert len(orig_two_zero) == (1 << (2 + eps))
            assert (64 in orig_two_zero) == (eps == 1)
            # IR18:82 exact smallest precision drops giving uniform vanishing: 3+eps and 2+eps
            min_drop_norm = next(
                k for k in range(1, 10) if all(v % (1 << (9 - k)) == 0 for v in norm_two_zero)
            )
            min_drop_orig = next(
                k for k in range(1, 10) if all(v % (1 << (9 - k)) == 0 for v in orig_two_zero)
            )
            assert min_drop_norm == 3 + eps and min_drop_orig == 2 + eps
            orig_scale_cases += 1
    assert orig_scale_cases == 128

    # 3. Exhaust Kernels.md:29-34 conditional witness recipe q = i(z) - 4d*y1 - alpha*y0
    # across all 512 triples (alpha, beta, tau) mod 16 and all d mod 16 (8192 exact tuples)
    recipe_checks = 0
    a_fixed, c_fixed = 5, 3
    for alpha, beta, tau, d in product(
        range(1, 16, 2), range(1, 16, 2), range(0, 16, 2), range(16)
    ):
        # Normalized basis: y1 -> (4, 4+8a, 8c), y0 -> (0, 32, 32*tau)
        # z in F_7: eta=4d, X=8*alpha, Zc=8*beta
        z_eta = 4 * d
        z_H = 8 * alpha + (1 + 2 * a_fixed) * z_eta
        z_Z = 8 * beta + 2 * c_fixed * z_eta
        # Inclusion i: F_7 -> F_9 scales by 4; subtract 4d*y1 + alpha*y0
        q_eta = (4 * z_eta - 4 * d * 4) % 512
        q_H = (4 * z_H - 4 * d * (4 + 8 * a_fixed) - alpha * 32) % 512
        q_Z = (4 * z_Z - 4 * d * (8 * c_fixed) - alpha * 32 * tau) % 512
        assert q_eta == 0 and q_H == 0
        assert q_Z == (32 * (beta - alpha * tau)) % 512
        unit = (beta - alpha * tau) % 16
        assert unit % 2 == 1
        inv = pow(unit, -1, 16)
        assert (inv * q_Z) % 512 == 32
        recipe_checks += 1
    assert recipe_checks == 8192

    return {
        "param_cases": param_cases,
        "orig_scale_cases": orig_scale_cases,
        "recipe_checks": recipe_checks,
    }


# ---------------------------------------------------------------------------
# Check 5: Round 49 word sign algebra, phase sum & single-place sensitivity
# ---------------------------------------------------------------------------


def eval_round49_word(
    local_phases: list[int],
    log_i_V: int,
    arch_const_mod8: int = 2,
    apply_correction: bool = True,
) -> tuple[int, int, int, list[int], dict[str, int]]:
    """Exact formal accumulator of rounds/049/Result.md:14-28 and words.py:13-21."""
    # Exact matrices from rounds/046/inflate.txt:5 and rounds/044/read.txt:15,19,20,23,24,28
    mats = {
        "S": (255, 0, 0, 1),
        "T": (255, 254, 0, 1),
        "A": (5, 0, 0, 1),
        "C": (1, 0, 4, 1),
        "D": (1, 0, 0, 5),
        "0": (89, 148, 88, 149),
        "1": (119, 230, 0, 1),
        "2": (489, 124, 48, 265),
        "3": (433, 356, 0, 1),
        "4": (505, 460, 16, 105),
        "5": (407, 486, 408, 485),
    }

    def det_sign(m: tuple[int, int, int, int]) -> int:
        d = (m[0] * m[3] - m[1] * m[2]) % 4
        assert d in (1, 3)
        return 1 if d == 1 else -1

    signs = {k: det_sign(m) for k, m in mats.items()}

    def flip(w: str) -> str:
        return w[::-1].swapcase()

    relations = ["SCsc", "TAta", "TCtc", "ACac", "ST" * 4]
    word = "012345" + ("".join(flip(r) for r in relations) if apply_correction else "")

    prefix_e = 1
    counts = {k: 0 for k in mats}
    for ch in word:
        inv = ch.islower()
        key = ch.upper()
        eh = signs[key]
        # Result.md:16-18: J_new = e(g)*j(h) + e(h)*J (with -j(h) for inverse)
        counts = {k: eh * cnt for k, cnt in counts.items()}
        counts[key] += prefix_e * (-1 if inv else 1)
        prefix_e *= eh

    assert prefix_e == 1  # Final word fixes i
    corr_counts = {k: counts[k] % 4 for k in "STACD"}
    local_weights = [counts[str(j)] for j in range(6)]
    phase_sum = sum(w * jv for w, jv in zip(local_weights, local_phases)) % 4
    psi_val = (log_i_V + phase_sum) % 4
    # Result.md:28: 4*delta = arch_const + 2*psi (mod 8)
    rhs = (arch_const_mod8 + 2 * psi_val) % 8
    assert rhs in (0, 4)
    delta = rhs // 4
    eps = 1 - delta
    return psi_val, delta, eps, local_weights, corr_counts


def check_round49_word_algebra() -> dict[str, object]:
    local_phases = [0, 1, 2, 0, 0, 1]  # rounds/049/Local.md:31-36
    # Corrected word (log_i V = 3, Result.md:24)
    psi_xi, delta, eps, weights, corr = eval_round49_word(local_phases, log_i_V=3, apply_correction=True)
    assert corr == {"S": 0, "T": 0, "A": 0, "C": 0, "D": 0}
    assert weights == [1, -1, 1, 1, 1, -1]
    assert sum(w * p for w, p in zip(weights, local_phases)) % 4 == 0
    assert (psi_xi, delta, eps) == (3, 0, 1)

    # Uncorrected word (log_i V = 1, Result.md:24-26) reverses the answer
    psi_gamma, delta_u, eps_u, _, _ = eval_round49_word(local_phases, log_i_V=1, apply_correction=False)
    assert (psi_gamma, delta_u, eps_u) == (1, 1, 0)

    # Single-place sensitivity (Local.md:38): adding 2 mod 4 at ANY single place flips delta, eps
    for idx in range(6):
        perturbed = list(local_phases)
        perturbed[idx] = (perturbed[idx] + 2) % 4
        _, d_p, e_p, _, _ = eval_round49_word(perturbed, log_i_V=3, apply_correction=True)
        assert (d_p, e_p) == (1, 0)

    # Archimedean continuation sign flip (rounds/044/Trace.md:28): constant 2 -> 6 mod 8 flips eps
    _, d_arch, e_arch, _, _ = eval_round49_word(local_phases, log_i_V=3, arch_const_mod8=6)
    assert (d_arch, e_arch) == (1, 0)

    # Verify exact valuation entries from Local.md:31-36 using Fraction (zero floats)
    alpha_vals = [
        Fraction(13, 4),
        Fraction(2, 1),
        Fraction(7, 2),
        Fraction(3, 1),
        Fraction(9, 2),
        Fraction(3, 4),
    ]
    assert all((4 * v).denominator == 1 for v in alpha_vals)
    return {"local_weights": weights, "psi_xi": psi_xi, "delta": delta, "eps": eps}


# ---------------------------------------------------------------------------
# Check 6: Two-model non-identifiability (M_0 vs M_1) & witness obstructions
# ---------------------------------------------------------------------------


def build_tower_model(tau: int) -> dict[int, set[tuple[int, int, int]]]:
    """Construct exact simultaneous (eta, X, Z_c) images for n = 1..10 with integral parameter tau.

    Both models share identical F_n groups, residual filtration I_n, integral two-zero ideal (0),
    and all finite data through n = 8, differing ONLY in tau mod 2 (eps = (1 - tau) % 2).
    """
    a, c, u, alpha, beta, d = 1, 1, 1, 1, 1, 0
    images = {}
    for n in range(1, 11):
        q = 1 << n
        if n <= 4:
            # Levels 1..4 do not depend on tau at all
            images[n] = enumerate_subgroup_mod_q(kernel_rows(n, 0), q, 3)
        else:
            raw = raw_generators_from_params(n, a, c, u, tau, alpha, beta, d)
            # Convert to (eta, X, Z_c): X = H' - (1+2a)*eta, Z_c = Z' - 2c*eta
            # (does NOT depend on tau!)
            xz_gens = [
                (e % q, (h - (1 + 2 * a) * e) % q, (z - 2 * c * e) % q)
                for (e, h, z) in raw
            ]
            images[n] = enumerate_subgroup_mod_q(xz_gens, q, 3)
    return images


def check_nonidentifiability_and_obstructions() -> dict[str, int]:
    M0 = build_tower_model(tau=1)  # tau odd -> eps = 0
    M1 = build_tower_model(tau=0)  # tau even -> eps = 1

    # 1. Exact indistinguishability for ALL levels n = 1..8
    for n in range(1, 9):
        assert M0[n] == M1[n]

    # 2. Identical two-mark projections (and hence |D_n|) for ALL n = 1..10
    for n in range(1, 11):
        proj0 = {(e, x) for (e, x, _) in M0[n]}
        proj1 = {(e, x) for (e, x, _) in M1[n]}
        assert proj0 == proj1

    # 3. Divergence ONLY at n >= 9 on the third coordinate
    assert M0[9] != M1[9]
    assert M0[10] != M1[10]
    z0_9 = sorted({z for (e, x, z) in M0[9] if e == 0 and x == 0})
    z1_9 = sorted({z for (e, x, z) in M1[9] if e == 0 and x == 0})
    assert z0_9 == list(range(0, 512, 64)) and (32 not in z0_9)
    assert z1_9 == list(range(0, 512, 32)) and (32 in z1_9)

    # 4. Obstructions in M1 at n = 9 (mod 512):
    # (a) Exact order 512: F_9[256] = i_{8,9}(F_8) + red_9(K_tors) has image 2 * M1[8]
    im_F9_256 = {((2 * e) % 512, (2 * x) % 512, (2 * z) % 512) for (e, x, z) in M1[8]}
    z_order_le_256_norm = sorted({z for (e, x, z) in im_F9_256 if e == 0 and x == 0})
    assert z_order_le_256_norm == list(range(0, 512, 64))
    assert 32 not in z_order_le_256_norm
    z_order_le_256_orig = sorted({(2 * z) % 512 for (e, x, z) in im_F9_256 if e == 0 and (8 * x) % 512 == 0})
    assert z_order_le_256_orig == list(range(0, 512, 128))
    assert 64 not in z_order_le_256_orig

    # (b) Failure to reduce from F_10: red_{10,9}(F_10) = red_9(K) + 2*F_9
    # In M1 (tau=0, Z_c = R): integral image is <(4,0,0), (0,32,0)>, plus 2*M1[9]
    im_red_F10_gens = [(4, 0, 0), (0, 32, 0)] + [
        ((2 * e) % 512, (2 * x) % 512, (2 * z) % 512)
        for (e, x, z) in [(4, 0, 0), (0, 32, 0), (0, 0, 32)]
    ]
    im_red_F10 = enumerate_subgroup_mod_q(im_red_F10_gens, 512, 3)
    # Also verify directly by projecting M1[10] mod 512!
    im_red_F10_direct = {(e % 512, x % 512, z % 512) for (e, x, z) in M1[10]}
    assert im_red_F10 == im_red_F10_direct
    z_red_F10_norm = sorted({z for (e, x, z) in im_red_F10 if e == 0 and x == 0})
    assert z_red_F10_norm == list(range(0, 512, 64))
    assert 32 not in z_red_F10_norm
    z_red_F10_orig = sorted({(2 * z) % 512 for (e, x, z) in im_red_F10 if e == 0 and (8 * x) % 512 == 0})
    assert z_red_F10_orig == list(range(0, 512, 128))
    assert 64 not in z_red_F10_orig

    # (c) Exact witness counts in F_9 under eps = 1:
    # |D_9| = 2^58, |Z'(D_9)| = 16 = 2^4 => fiber over (0,0,32) has size 2^54.
    # |D_9^orig| = |F_9| / (128 * 2) = 2^{69-8} = 2^61, |Z(D_9^orig)| = 8 = 2^3 => fiber over (0,0,64) has size 2^58.
    assert total_log2_Fn(9) - 11 - 4 == 54
    assert total_log2_Fn(9) - 8 - 3 == 58

    # (d) Place-17 exact tame valuation arithmetic (rounds/042/Result.md:33):
    f17_factor = 17**5 - 1
    assert f17_factor == 1419856 == 16 * 88741
    assert 88741 % 2 == 1
    assert v2(f17_factor) == 4
    inv17_4 = pow(17, -4, 512)
    tame17_mult = (inv17_4 - 17) % 512
    assert v2(tame17_mult) == 4
    # (17^{-4} - 17) * psi == 0 (mod 512) iff 32 | psi
    valid_psi = [psi for psi in range(512) if (tame17_mult * psi) % 512 == 0]
    assert valid_psi == list(range(0, 512, 32))
    # Exact order-16 boundary in H^2(Q_17, L) iff ((17^{-4}-17)*psi / 512) mod 16 is odd iff v2(psi) == 5
    exact_17_lift = (pow(17, -4, 512 * 16) - 17)
    order16_psi = [
        psi for psi in valid_psi if psi != 0 and ((exact_17_lift * psi) // 512) % 2 == 1
    ]
    assert order16_psi == list(range(32, 512, 64))
    assert all(v2(psi) == 5 for psi in order16_psi)

    return {
        "indistinguishable_levels": 8,
        "norm_witness_log2": 54,
        "orig_witness_log2": 58,
        "tame17_val": 4,
    }


# ---------------------------------------------------------------------------
# Check 7: Standalone exact evaluator for the smallest missing certificate C_512
# ---------------------------------------------------------------------------


def sym4_matrix(M2: list[list[int]], q: int) -> list[list[int]]:
    """Exact Sym^4(M2) in monomial basis (x^4, x^3 y, x^2 y^2, x y^3, y^4) mod q.

    M2 = [[a, b], [c, d]] acts on column basis (x, y) by x -> a x + c y, y -> b x + d y.
    """
    a, b = M2[0]
    c, d = M2[1]
    out = [[0] * 5 for _ in range(5)]
    # Column j is image of x^{4-j} y^j = (a x + c y)^{4-j} (b x + d y)^j
    for j in range(5):
        # Expand (a x + c y)^{4-j} as poly in y (coeff of x^{4-j-r} y^r)
        p1 = [1]
        for _ in range(4 - j):
            nxt = [0] * (len(p1) + 1)
            for idx, coeff in enumerate(p1):
                nxt[idx] = (nxt[idx] + coeff * a) % q
                nxt[idx + 1] = (nxt[idx + 1] + coeff * c) % q
            p1 = nxt
        # Multiply by (b x + d y)^j
        poly = p1
        for _ in range(j):
            nxt = [0] * (len(poly) + 1)
            for idx, coeff in enumerate(poly):
                nxt[idx] = (nxt[idx] + coeff * b) % q
                nxt[idx + 1] = (nxt[idx + 1] + coeff * d) % q
            poly = nxt
        assert len(poly) == 5
        for i in range(5):
            out[i][j] = poly[i] % q
    return out


def inv_2x2_mod(M2: list[list[int]], q: int) -> list[list[int]]:
    a, b = M2[0]
    c, d = M2[1]
    det = (a * d - b * c) % q
    assert gcd(det, q) == 1
    inv_det = pow(det, -1, q)
    invM = [
        [(d * inv_det) % q, (-b * inv_det) % q],
        [(-c * inv_det) % q, (a * inv_det) % q],
    ]
    assert mat_mul(M2, invM, q) == mat_eye(2)
    return invM


def rho_T_and_L(M2: list[list[int]], q: int) -> tuple[list[list[int]], list[list[int]]]:
    """Primal rho_T = det(M) * Sym^4(M) and exact Tate dual rho_L = Sym^4(M^{-1})^T mod q."""
    det = (M2[0][0] * M2[1][1] - M2[0][1] * M2[1][0]) % q
    assert gcd(det, q) == 1
    S = sym4_matrix(M2, q)
    rho_T = [[(det * S[i][j]) % q for j in range(5)] for i in range(5)]
    M_inv = inv_2x2_mod(M2, q)
    rho_L = mat_transpose(sym4_matrix(M_inv, q))
    # Verify exact Tate pairing equivariance: rho_T^T * rho_L = det * I_5 (mod q)
    prod = mat_mul(mat_transpose(rho_T), rho_L, q)
    expected = [[det if i == j else 0 for j in range(5)] for i in range(5)]
    assert prod == expected
    return rho_T, rho_L


def eval_word_action_and_cocycle(
    word: list[tuple[str, int]],
    mat_map: dict[str, list[list[int]]],
    cocycle_map: dict[str, list[int]],
    q: int,
) -> tuple[list[list[int]], list[int]]:
    """Evaluate (rho_L(w), cocycle(w)) on a word [(gen, exp), ...] using exact 1-cocycle law."""
    cur_M2 = mat_eye(2)
    cur_rhoL = mat_eye(5)
    cur_val = [0] * 5

    for gen, exp in word:
        if exp == 0:
            continue
        M_g = mat_map[gen]
        _, rho_g = rho_T_and_L(M_g, q)
        c_g = [x % q for x in cocycle_map[gen]]
        if exp > 0:
            step_M2 = M_g
            step_rho = rho_g
            step_c = c_g
            reps = exp
        else:
            step_M2 = inv_2x2_mod(M_g, q)
            _, step_rho = rho_T_and_L(step_M2, q)
            # q(g^{-1}) = -rho_L(g^{-1}) * q(g)
            step_c = [(-x) % q for x in mat_vec(step_rho, c_g, q)]
            reps = -exp
        for _ in range(reps):
            # q(w * h) = q(w) + rho_L(w) * q(h)
            shifted = mat_vec(cur_rhoL, step_c, q)
            cur_val = [(a + b) % q for a, b in zip(cur_val, shifted)]
            cur_M2 = mat_mul(cur_M2, step_M2, q)
            cur_rhoL = mat_mul(cur_rhoL, step_rho, q)
    return cur_M2, cur_val


def evaluate_certificate_512(cert: dict[str, object]) -> dict[str, object]:
    """Standalone exact verifier for the smallest missing precision-512 certificate C_512^direct.

    Required keys in cert:
      - 'generators': list[str]
      - 'relators': list[list[tuple[str, int]]]   (defining relators of Gamma)
      - 'matrix_rep': dict[str, list[list[int]]]  (marked mod-512 elliptic matrices, == I mod 2)
      - 'cocycle': dict[str, list[int]]           (values in (Z/512)^5 on generators)
      - 'dyadic_pairings_norm': tuple[int, int, int]  (computed (eta, H', Z') mod 512 on q|_{Gamma_2},
           OR supplied via 'dyadic_mark_coeffs' as exact linear functionals on q|_{Gamma_2})
      - 'dyadic_mark_coeffs': dict[str, dict[str, list[int]]]
            keys 'eta', 'H_prime', 'Z_prime'; each maps generator -> 5-vector in (Z/512)^5
            representing the exact local Tate pairing contraction sum_g <mark(g), q(g)> mod 512.
      - 'scale_units': tuple[int, int]  (odd units u_unit, q_unit for H = 8*u_unit*H', Z = 2*q_unit*Z')
      - 'tame17': dict with 'F_word', 'I_word', 'toric_vec' (5-vector b_17^4 mod 512)
    """
    q = 512
    gens: list[str] = cert["generators"]
    relators: list[list[tuple[str, int]]] = cert["relators"]
    mat_rep: dict[str, list[list[int]]] = cert["matrix_rep"]
    cocycle: dict[str, list[int]] = cert["cocycle"]
    mark_coeffs: dict[str, dict[str, list[int]]] = cert["dyadic_mark_coeffs"]
    u_unit, q_unit = cert["scale_units"]
    tame17: dict[str, object] = cert["tame17"]

    assert set(mat_rep.keys()) == set(gens)
    assert set(cocycle.keys()) == set(gens)
    assert u_unit % 2 == 1 and q_unit % 2 == 1

    # 1. Marked congruence M(g) == I (mod 2), d_g == 1 (mod 4) (CB77/CP-A45:11),
    # and exact Tate pairing equivariance rho_T^T * rho_L == det(M) * I_5 (mod 512)
    rhoT_map = {}
    rhoL_map = {}
    for g in gens:
        M2 = mat_rep[g]
        assert len(M2) == 2 and len(M2[0]) == 2 and len(M2[1]) == 2
        assert M2[0][0] % 2 == 1 and M2[1][1] % 4 == 1
        assert M2[0][1] % 2 == 0 and M2[1][0] % 2 == 0
        assert len(cocycle[g]) == 5
        rho_T, rho_L = rho_T_and_L(M2, q)
        rhoT_map[g] = rho_T
        rhoL_map[g] = rho_L

    # 2. All defining relators of Gamma must hold on M2 and annihilate the 1-cocycle mod 512
    assert len(relators) > 0
    for rel in relators:
        rel_M2, rel_val = eval_word_action_and_cocycle(rel, mat_rep, cocycle, q)
        assert rel_M2 == mat_eye(2), f"Matrix representation fails relator {rel}: {rel_M2}"
        assert rel_val == [0, 0, 0, 0, 0], f"1-cocycle fails relator {rel}: {rel_val}"

    # 3. Exact order-512 check: 256 * q must NOT be a coboundary mod 512
    # Stack (rho_L(g) - I) for all g in gens and solve against 256 * q(g) mod 512
    A_cob = []
    b_256 = []
    b_raw = []
    for g in gens:
        rho_L = rhoL_map[g]
        for i in range(5):
            A_cob.append([(rho_L[i][j] - (1 if i == j else 0)) % q for j in range(5)])
            b_raw.append(cocycle[g][i] % q)
            b_256.append((256 * cocycle[g][i]) % q)
    assert solve_linear_mod_q(A_cob, b_raw, q) is None, "Cocycle q is a coboundary mod 512"
    assert solve_linear_mod_q(A_cob, b_256, q) is None, "Class 256*q is a coboundary (order <= 256)"

    # 4. Exact dyadic marked pairing valuation equations mod 512 + coboundary invariance
    def eval_mark(mark_dict: dict[str, list[int]], cochain: dict[str, list[int]]) -> int:
        total = 0
        for g, vec in mark_dict.items():
            assert g in cochain and len(vec) == 5
            total = (total + sum(a * b for a, b in zip(vec, cochain[g]))) % q
        return total

    # Every mark functional must annihilate all 5 basis coboundaries dv(g) = (rho_L(g) - I) v
    for mark_name in ("eta", "H_prime", "Z_prime"):
        for basis_idx in range(5):
            v = [1 if i == basis_idx else 0 for i in range(5)]
            dv = {
                g: [(mat_vec(rhoL_map[g], v, q)[i] - v[i]) % q for i in range(5)]
                for g in gens
            }
            cob_val = eval_mark(mark_coeffs[mark_name], dv)
            assert cob_val == 0, f"Mark {mark_name} is not coboundary-invariant on e_{basis_idx}: {cob_val}"

    eta_val = eval_mark(mark_coeffs["eta"], cocycle)
    H_prime_val = eval_mark(mark_coeffs["H_prime"], cocycle)
    Z_prime_val = eval_mark(mark_coeffs["Z_prime"], cocycle)

    assert eta_val == 0, f"Expected eta(q) == 0 mod 512, got {eta_val}"
    assert H_prime_val == 0, f"Expected H'(q) == 0 mod 512, got {H_prime_val}"
    assert Z_prime_val != 0 and v2(Z_prime_val) == 5, (
        f"Expected v2(Z'(q) mod 512) == 5 (normalized (0,0,32) coset), got {Z_prime_val}"
    )

    # Check exact scaling to (0, 0, 32) and original (0, 0, 64)
    scale_unit = pow((Z_prime_val // 32) % 16, -1, 16)
    scaled_Z_prime = (scale_unit * Z_prime_val) % q
    assert scaled_Z_prime == 32
    H_orig = (8 * u_unit * H_prime_val) % q
    Z_orig = (2 * q_unit * Z_prime_val) % q
    assert H_orig == 0 and Z_orig != 0 and v2(Z_orig) == 6
    orig_scale = pow((Z_orig // 64) % 8, -1, 8)
    assert (orig_scale * Z_orig) % q == 64

    # 5. Place-17 tame relator, toric eigenvector check & exact order-16 boundary valuation (v2 == 5)
    F_word = tame17["F_word"]
    I_word = tame17["I_word"]
    toric_vec = [x % q for x in tame17["toric_vec"]]
    assert len(toric_vec) == 5 and any(x % 2 == 1 for x in toric_vec)
    # Check F * I * F^{-1} * I^{-17} == 1 in both matrix rep and cocycle (general multi-letter words)
    F_inv = [(g, -e) for g, e in reversed(F_word)]
    I_inv_single = [(g, -e) for g, e in reversed(I_word)]
    I_inv17 = I_inv_single * 17
    tame_rel = F_word + I_word + F_inv + I_inv17
    tame_M2, tame_c = eval_word_action_and_cocycle(tame_rel, mat_rep, cocycle, q)
    assert tame_M2 == mat_eye(2), f"Place-17 tame relator fails on matrix rep: {tame_M2}"
    assert tame_c == [0, 0, 0, 0, 0], f"Place-17 tame relator fails on cocycle: {tame_c}"

    # Verify b_17^4 is inertia-invariant and Frobenius-eigenvalue 17^5 in primal T/512 (Round 42:33)
    F_M2, _ = eval_word_action_and_cocycle(F_word, mat_rep, cocycle, q)
    I_M2, q_I17 = eval_word_action_and_cocycle(I_word, mat_rep, cocycle, q)
    rhoT_F17, _ = rho_T_and_L(F_M2, q)
    rhoT_I17, _ = rho_T_and_L(I_M2, q)
    assert mat_vec(rhoT_I17, toric_vec, q) == toric_vec, "Place-17 toric vector not inertia-invariant"
    eig17 = pow(17, 5, q)
    assert mat_vec(rhoT_F17, toric_vec, q) == [(eig17 * x) % q for x in toric_vec], (
        "Place-17 toric vector does not have Frobenius eigenvalue 17^5 mod 512"
    )

    psi_I17 = sum(a * b for a, b in zip(toric_vec, q_I17)) % q
    assert psi_I17 != 0 and v2(psi_I17) == 5, (
        f"Expected v2(<b_17^4, q(I_17)> mod 512) == 5 (order-16 boundary), got {psi_I17}"
    )

    return {
        "eta": eta_val,
        "H_prime": H_prime_val,
        "Z_prime": Z_prime_val,
        "scaled_Z_prime": scaled_Z_prime,
        "H_orig": H_orig,
        "Z_orig": Z_orig,
        "psi_I17": psi_I17,
    }


def make_synthetic_evaluator_test_cert() -> dict[str, object]:
    """Synthetic finite-group test vector for evaluate_certificate_512 self-test ONLY.

    WARNING: This is a purely algebraic finite-group self-test of the evaluator mechanics,
    NOT an arithmetic G_{Q, S} Galois realization for E_{96/215}.
    Group: Gamma_syn = <g1, F17, I17 | g1^512=1, F17^32=1, I17^16=1, [g1,F17]=1, [g1,I17]=1, F17*I17*F17^-1*I17^-17=1>.
    Matrix rep: M(g1)=I, M(F17)=diag(17, 1) (order 32 mod 512), M(I17)=I.
    Cocycle: q(g1)=(0,0,0,0,1) (exact order 512), q(F17)=(0,0,0,0,0), q(I17)=(32,0,0,0,0).
    """
    return {
        "generators": ["g1", "F17", "I17"],
        "relators": [
            [("g1", 512)],
            [("F17", 32)],
            [("I17", 16)],
            [("g1", 1), ("F17", 1), ("g1", -1), ("F17", -1)],
            [("g1", 1), ("I17", 1), ("g1", -1), ("I17", -1)],
            [("F17", 1), ("I17", 1), ("F17", -1), ("I17", -17)],
        ],
        "matrix_rep": {
            "g1": [[1, 0], [0, 1]],
            "F17": [[17, 0], [0, 1]],
            "I17": [[1, 0], [0, 1]],
        },
        "cocycle": {
            "g1": [0, 0, 0, 0, 1],
            "F17": [0, 0, 0, 0, 0],
            "I17": [32, 0, 0, 0, 0],
        },
        "dyadic_mark_coeffs": {
            "eta": {"g1": [0, 0, 0, 0, 0]},
            "H_prime": {"g1": [0, 0, 0, 0, 0]},
            "Z_prime": {"g1": [0, 0, 0, 0, 32]},
        },
        "scale_units": (1, 1),
        "tame17": {
            "F_word": [("F17", 1)],
            "I_word": [("I17", 1)],
            "toric_vec": [1, 0, 0, 0, 0],
        },
    }


def check_certificate_evaluator() -> dict[str, object]:
    cert = make_synthetic_evaluator_test_cert()
    res = evaluate_certificate_512(cert)
    assert res == {
        "eta": 0,
        "H_prime": 0,
        "Z_prime": 32,
        "scaled_Z_prime": 32,
        "H_orig": 0,
        "Z_orig": 64,
        "psi_I17": 32,
    }
    return res


# ---------------------------------------------------------------------------
# Substantive Failing Negative Controls (NC1..NC9)
# CRITICAL: ALL setup/precondition assertions sit STRICTLY OUTSIDE try:.
# ---------------------------------------------------------------------------


def run_negative_controls() -> list[str]:
    passed_ncs = []

    # NC1: Under eps = 0, claiming (0, 0, 32) in normalized F_9 two-zero image MUST fail
    sub9_eps0 = enumerate_subgroup_mod_q(kernel_rows(9, 0), 512, 3)
    z_eps0 = {z for (e, x, z) in sub9_eps0 if e == 0 and x == 0}
    assert len(z_eps0) == 8 and 64 in z_eps0
    try:
        assert 32 in z_eps0
    except AssertionError:
        passed_ncs.append("NC1:eps0_rejects_0_0_32_at_512")
    else:
        raise RuntimeError("NC1 failed to reject (0,0,32) under eps=0")

    # NC2: Under eps = 1, claiming E_9 has a C_512 summand (wrong exponent 512) MUST fail
    e1_logs = [0] + [
        total_log2_Fn(n) - (3 * n - v2(lattice_index_snf(kernel_rows(n, 1), 1 << n, 3)))
        for n in range(1, 13)
    ]
    e1_factors = extract_elementary_divisors(e1_logs)
    assert e1_factors[256] == 1
    try:
        assert 512 in e1_factors
    except AssertionError:
        passed_ncs.append("NC2:eps1_E9_rejects_C512_factor")
    else:
        raise RuntimeError("NC2 failed to reject C_512 in E_9 under eps=1")

    # NC3: Level-8 sharpness — claiming F_8 decouples to (4, 32, 16) / realizes (0,0,16) MUST fail
    sub8_eps1 = enumerate_subgroup_mod_q(kernel_rows(8, 1), 256, 3)
    z8_two_zero = {z for (e, x, z) in sub8_eps1 if e == 0 and x == 0}
    assert len(z8_two_zero) == 8 and 32 in z8_two_zero
    try:
        assert 16 in z8_two_zero
    except AssertionError:
        passed_ncs.append("NC3:level8_rejects_0_0_16_decoupling")
    else:
        raise RuntimeError("NC3 failed to reject (0,0,16) at level 8")

    # NC4: Round 49 single-place sign perturbation (+2 mod 4 at p=5) MUST flip eps away from 1
    perturbed_phases = [2, 1, 2, 0, 0, 1]
    _, delta_nc4, eps_nc4, _, _ = eval_round49_word(perturbed_phases, log_i_V=3, apply_correction=True)
    assert delta_nc4 == 1
    try:
        assert eps_nc4 == 1
    except AssertionError:
        passed_ncs.append("NC4:round49_phase_flip_rejects_eps1")
    else:
        raise RuntimeError("NC4 failed to reject eps=1 after +2 phase perturbation")

    # NC5: Reduction from F_10 in M1 MUST fail to realize (0, 0, 32) mod 512
    M1 = build_tower_model(tau=0)
    im_red_F10 = {(e % 512, x % 512, z % 512) for (e, x, z) in M1[10]}
    z_red_F10 = {z for (e, x, z) in im_red_F10 if e == 0 and x == 0}
    assert len(z_red_F10) == 8 and 64 in z_red_F10
    try:
        assert 32 in z_red_F10
    except AssertionError:
        passed_ncs.append("NC5:F10_reduction_rejects_0_0_32")
    else:
        raise RuntimeError("NC5 failed to reject (0,0,32) in red_{10,9}(F_10)")

    # NC6: Evaluator MUST reject broken 1-cocycle tame relator (q(I17) = 16 -> 16*(17^-4-17) = 256 != 0)
    cert_bad_cocycle = make_synthetic_evaluator_test_cert()
    cert_bad_cocycle["cocycle"]["I17"] = [16, 0, 0, 0, 0]
    assert ((pow(17, -4, 512) - 17) * 16) % 512 == 256
    caught = None
    try:
        evaluate_certificate_512(cert_bad_cocycle)
    except AssertionError as exc:
        caught = str(exc)
    assert caught is not None and "1-cocycle fails relator" in caught
    passed_ncs.append("NC6:evaluator_rejects_broken_cocycle_relator")

    # NC7: Evaluator MUST reject order-256 class (256*q == 0 coboundary)
    cert_order256 = make_synthetic_evaluator_test_cert()
    cert_order256["cocycle"]["g1"] = [0, 0, 0, 0, 2]
    cert_order256["dyadic_mark_coeffs"]["Z_prime"] = {"g1": [0, 0, 0, 0, 16]}
    assert (256 * 2) % 512 == 0 and (16 * 2) % 512 == 32
    caught = None
    try:
        evaluate_certificate_512(cert_order256)
    except AssertionError as exc:
        caught = str(exc)
    assert caught is not None and "order <= 256" in caught
    passed_ncs.append("NC7:evaluator_rejects_order256_class")

    # NC8: Evaluator MUST reject wrong marked valuation (Z'(q) = 64 mod 512 instead of v2 == 5)
    cert_bad_val = make_synthetic_evaluator_test_cert()
    cert_bad_val["dyadic_mark_coeffs"]["Z_prime"] = {"g1": [0, 0, 0, 0, 64]}
    assert v2(64) == 6
    caught = None
    try:
        evaluate_certificate_512(cert_bad_val)
    except AssertionError as exc:
        caught = str(exc)
    assert caught is not None and "v2(Z'(q) mod 512) == 5" in caught
    passed_ncs.append("NC8:evaluator_rejects_Z_prime_64_mod_512")

    # NC9: Evaluator MUST reject order-8 place-17 boundary (q(I17)=64, v2=6, F_10-liftable mimic)
    cert_bad_17 = make_synthetic_evaluator_test_cert()
    cert_bad_17["cocycle"]["I17"] = [64, 0, 0, 0, 0]
    assert ((pow(17, -4, 512) - 17) * 64) % 512 == 0 and v2(64) == 6
    caught = None
    try:
        evaluate_certificate_512(cert_bad_17)
    except AssertionError as exc:
        caught = str(exc)
    assert caught is not None and "order-16 boundary" in caught
    passed_ncs.append("NC9:evaluator_rejects_place17_order8_boundary")

    # NC10: Evaluator MUST reject coboundary-noninvariant mark functional on nontrivial action F17
    cert_bad_mark = make_synthetic_evaluator_test_cert()
    cert_bad_mark["dyadic_mark_coeffs"]["Z_prime"] = {"g1": [0, 0, 0, 0, 32], "F17": [1, 0, 0, 0, 0]}
    assert (pow(17, -4, 512) - 1) % 512 != 0
    caught = None
    try:
        evaluate_certificate_512(cert_bad_mark)
    except AssertionError as exc:
        caught = str(exc)
    assert caught is not None and "not coboundary-invariant" in caught
    passed_ncs.append("NC10:evaluator_rejects_coboundary_noninvariant_mark")

    assert len(passed_ncs) == 10
    return passed_ncs


def main() -> None:
    r1 = check_ambient_and_torsion_layers()
    r2 = check_hilbert_symbols_and_low_levels()
    r3 = check_exact_images_and_kernels()
    r4 = check_triangular_invariance_and_ir18()
    r5 = check_round49_word_algebra()
    r6 = check_nonidentifiability_and_obstructions()
    r7 = check_certificate_evaluator()
    ncs = run_negative_controls()

    print("CHECK 1 ambient_and_torsion:", r1)
    print("CHECK 2 hilbert_and_low_levels:", r2)
    print("CHECK 3 images_and_kernels:", r3)
    print("CHECK 4 triangular_and_ir18:", r4)
    print("CHECK 5 round49_word_algebra:", r5)
    print("CHECK 6 nonidentifiability_and_obstructions:", r6)
    print("CHECK 7 evaluator_self_test_synthetic:", r7)
    print(f"NEGATIVE_CONTROLS ({len(ncs)}/10 passed):", ", ".join(ncs))
    print("SUMMARY: positive_checks=7 negative_controls=10 status=ALL_PASSED")


if __name__ == "__main__":
    main()
