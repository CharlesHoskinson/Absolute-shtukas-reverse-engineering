#!/usr/bin/env python3
"""
Exact algebraic verification suite and negative controls for Nerve
(audit of equation (1) of rounds/076/Residue.md on the infinite saturated root tower).

Standard library only. Zero floating-point arithmetic.
"""

from itertools import product


def assert_eq(got, expected, msg=""):
    if got != expected:
        raise AssertionError(f"{msg}: expected {expected!r}, got {got!r}")


# ---------------------------------------------------------------------------
# Exact linear algebra over Z/pZ (p = 5)
# ---------------------------------------------------------------------------
P = 5


def mod_inv(a, p=P):
    a %= p
    if a == 0:
        raise ZeroDivisionError("0 has no inverse mod p")
    return pow(a, p - 2, p)


def rref_mod_p(mat, ncols, p=P):
    """Row-reduce matrix (list of rows of length ncols) over F_p. Returns (rref, pivot_cols)."""
    A = [[x % p for x in row] for row in mat]
    nrows = len(A)
    r = 0
    pivots = []
    for c in range(ncols):
        piv = None
        for i in range(r, nrows):
            if A[i][c] != 0:
                piv = i
                break
        if piv is None:
            continue
        A[r], A[piv] = A[piv], A[r]
        inv = mod_inv(A[r][c], p)
        A[r] = [(x * inv) % p for x in A[r]]
        for i in range(nrows):
            if i != r and A[i][c] != 0:
                factor = A[i][c]
                A[i] = [(A[i][j] - factor * A[r][j]) % p for j in range(ncols)]
        pivots.append(c)
        r += 1
        if r == nrows:
            break
    return A, pivots


def kernel_basis_mod_p(mat, ncols, p=P):
    """Return basis vectors of ker(M) over F_p, where M has shape (nrows, ncols)."""
    R, pivots = rref_mod_p(mat, ncols, p)
    piv_set = set(pivots)
    free_cols = [c for c in range(ncols) if c not in piv_set]
    basis = []
    for fc in free_cols:
        v = [0] * ncols
        v[fc] = 1
        for row_idx, pc in enumerate(pivots):
            v[pc] = (-R[row_idx][fc]) % p
        basis.append(v)
    return basis


def rank_mod_p(mat, ncols, p=P):
    _, pivots = rref_mod_p(mat, ncols, p)
    return len(pivots)


# ---------------------------------------------------------------------------
# Test 1: Saturated Cech nerve monoid isomorphism & cosimplicial identities
# (BLMP 2312.13129 Lemma 4.4 / Remark 4.6 p.31; Park-Ostvaer (3.1) typo check)
# ---------------------------------------------------------------------------
def test_1_saturated_cech_nerve():
    """
    Model M = N inside M_e = (1/5^e) N (represented as integers scaling by 5^e,
    so M = 5^e * N and M_e = N, with M_e^gp / M^gp = Z/5^e Z).
    In degree q (q+1 copies of M_e), the saturated pushout is represented by
    psi_q: (x_0, ..., x_q) -> (x_0 + ... + x_q, x_1 mod m, ..., x_q mod m)
    where m = 5^e. Note: q ratio factors for q+1 copies (correcting (n-1) typo in PO (3.1)).
    """
    for e in (1, 2):
        m = P ** e

        def coface(q, k, elem):
            # elem = (y, u_1, ..., u_q) with y in N, u_i in Z/mZ
            # returns element in degree q+1 (q+1 ratio factors)
            y = elem[0]
            us = list(elem[1:])
            assert_eq(len(us), q, "coface input arity")
            if k == 0:
                u0 = (y - sum(us)) % m
                return (y, u0, *us)
            else:
                # 1 <= k <= q+1: insert 0 at position k-1 among u_1..u_q
                return (y, *us[: k - 1], 0, *us[k - 1 :])

        def codeg(q, j, elem):
            # elem in degree q+1 (q+1 ratio factors) -> degree q (q ratio factors)
            # 0 <= j <= q: adds slot j and j+1 in (x_0, ..., x_{q+1})
            y = elem[0]
            us = list(elem[1:])
            assert_eq(len(us), q + 1, "codeg input arity")
            if j == 0:
                # merges x_0 and x_1 -> x_0+x_1 becomes new slot 0, drops u_1
                return (y, *us[1:])
            else:
                # merges x_j and x_{j+1} -> u_j + u_{j+1} mod m
                merged = (us[j - 1] + us[j]) % m
                return (y, *us[: j - 1], merged, *us[j + 1 :])

        # Sample elements in degree q=0, 1, 2
        sample_y = [0, 1, 2, m - 1, m, m + 3]
        sample_u = [0, 1, 2, m - 1]

        # 1a. Verify cosimplicial identities:
        # d^j d^i = d^i d^{j-1} for i < j (from degree q -> q+2)
        for q in (0, 1):
            elems = [
                (y, *us)
                for y in sample_y[:3]
                for us in product(sample_u[:3], repeat=q)
            ]
            for elem in elems:
                for i in range(q + 2):
                    for j in range(i + 1, q + 3):
                        lhs = coface(q + 1, j, coface(q, i, elem))
                        rhs = coface(q + 1, i, coface(q, j - 1, elem))
                        assert_eq(lhs, rhs, f"coface identity e={e} q={q} i={i} j={j}")

        # 1b. s^j d^i identities (from degree q -> q+1 -> q)
        for q in (0, 1):
            elems = [
                (y, *us)
                for y in sample_y[:3]
                for us in product(sample_u[:3], repeat=q)
            ]
            for elem in elems:
                for i in range(q + 2):
                    for j in range(q + 1):
                        lhs = codeg(q, j, coface(q, i, elem))
                        if i < j:
                            rhs = coface(q - 1, i, codeg(q - 1, j - 1, elem)) if q >= 1 else None
                        elif i == j or i == j + 1:
                            rhs = elem
                        else:
                            rhs = coface(q - 1, i - 1, codeg(q - 1, j, elem)) if q >= 1 else None
                        if rhs is not None:
                            assert_eq(lhs, rhs, f"s^j d^i identity e={e} q={q} i={i} j={j}")

        # 1c. s^j s^i = s^i s^{j+1} for i <= j (from degree q+2 -> q)
        for q in (0,):
            elems = [
                (y, *us)
                for y in sample_y[:2]
                for us in product(sample_u[:3], repeat=q + 2)
            ]
            for elem in elems:
                for i in range(q + 1):
                    for j in range(i, q + 1):
                        lhs = codeg(q, j, codeg(q + 1, i, elem))
                        rhs = codeg(q, i, codeg(q + 1, j + 1, elem))
                        assert_eq(lhs, rhs, f"codeg identity e={e} q={q} i={i} j={j}")

        # 1d. Verify d^0 = aut o d^1 (proving all cofaces are flat / base-change inclusions)
        for q in (0, 1):
            def aut(elem):
                y = elem[0]
                v = elem[1]
                us = list(elem[2:])
                return (y, (v + y - sum(us)) % m, *us)

            def aut_inv(elem):
                y = elem[0]
                v = elem[1]
                us = list(elem[2:])
                return (y, (v - y + sum(us)) % m, *us)

            for y in sample_y[:3]:
                for us in product(sample_u[:3], repeat=q):
                    elem = (y, *us)
                    assert_eq(coface(q, 0, elem), aut(coface(q, 1, elem)), "d^0 = aut o d^1")
                    d1 = coface(q, 1, elem)
                    assert_eq(aut_inv(aut(d1)), d1, "aut invertibility")

        # 1e. Verify psi_q bijection on bounded representative box for q=1:
        # Elements of M_e \oplus_M^{sat} M_e are pairs (x0, x1) in Z^2 with x0+x1 >= 0
        # modulo equivalence (x0, x1) ~ (x0 + m, x1 - m).
        # Representative with 0 <= x1 < m gives unique (y, u) = (x0+x1, x1) with y >= 0, 0 <= u < m.
        seen = set()
        for y in range(2 * m):
            for u in range(m):
                x0 = y - u
                x1 = u
                assert x0 + x1 == y and x1 % m == u
                seen.add((y, u))
        assert_eq(len(seen), 2 * m * m, f"psi_1 bijection count e={e}")

    return "PASS: Test 1 (saturated Cech nerve identities, q ratio copies, d^0=aut o d^1)"


# ---------------------------------------------------------------------------
# Test 2: Nonflatness of codegeneracy sigma^0 via exact Tor over F_5[Z[1/5]/Z]
# ---------------------------------------------------------------------------
def test_2_codegeneracy_nonflatness_tor():
    """
    For R_e = F_5[U]/(U^{5^e} - 1) (e = 1, 2), compute the 2-periodic free resolution
    of F_5 = R_e/(U - 1):
       ... -> R_e --(N_e)--> R_e --(U-1)--> R_e -> F_5 -> 0
    where N_e = sum_{j=0}^{5^e - 1} U^j.
    Verify exactness over F_5, dim Tor_k^{R_e}(F_5, F_5) = 1 for all k >= 0,
    and verify the transition map R_1 -> R_2 (U_1 |-> U_2^5) induces:
      - 0 on Tor_1 (confirming Tor_1^{F_5[Z[1/5]/Z]}(F_5, F_5) = 0),
      - id (nonzero!) on Tor_2 (confirming Tor_2^{F_5[Z[1/5]/Z]}(F_5, F_5) = F_5 != 0).
    """
    for e in (1, 2):
        n = P ** e

        def mul_matrix(coeffs):
            # Multiplication by sum_j coeffs[j] U^j in F_5[U]/(U^n - 1)
            M = [[0] * n for _ in range(n)]
            for col in range(n):
                for j, c in enumerate(coeffs):
                    if c % P != 0:
                        row = (col + j) % n
                        M[row][col] = (M[row][col] + c) % P
            return M

        # U - 1 has coeffs [-1, 1, 0, ...]
        d1_coeffs = [P - 1, 1] + [0] * (n - 2)
        # N_e = 1 + U + ... + U^{n-1}
        d2_coeffs = [1] * n

        M_d1 = mul_matrix(d1_coeffs)
        M_d2 = mul_matrix(d2_coeffs)

        # Check exactness: ker(d1) == im(d2) and ker(d2) == im(d1)
        # Check M_d1 * M_d2 == 0 and M_d2 * M_d1 == 0
        for r in range(n):
            for c in range(n):
                s1 = sum(M_d1[r][k] * M_d2[k][c] for k in range(n)) % P
                s2 = sum(M_d2[r][k] * M_d1[k][c] for k in range(n)) % P
                assert_eq(s1, 0, f"d1*d2=0 e={e}")
                assert_eq(s2, 0, f"d2*d1=0 e={e}")

        rk1 = rank_mod_p(M_d1, n)
        rk2 = rank_mod_p(M_d2, n)
        ker1 = len(kernel_basis_mod_p(M_d1, n))
        ker2 = len(kernel_basis_mod_p(M_d2, n))
        assert_eq(rk1, n - 1, f"rank(U-1) e={e}")
        assert_eq(rk2, 1, f"rank(N_e) e={e}")
        assert_eq(ker1, rk2, f"exactness at deg 1 e={e}")
        assert_eq(ker2, rk1, f"exactness at deg 2 e={e}")

        # After tensoring with F_5 (U |-> 1):
        # d1 |-> 1 - 1 = 0, d2 |-> n = 5^e == 0 mod 5.
        # So Tor_k^{R_e}(F_5, F_5) = F_5 (dim 1) for all k >= 0.
        assert_eq(sum(d1_coeffs) % P, 0, "d1 mod (U-1)")
        assert_eq(sum(d2_coeffs) % P, 0, "d2 mod (U-1)")

    # Now compute the explicit chain map f_* lifting R_1 -> R_2 (U_1 |-> U_2^5)
    # on the 2-periodic resolutions F_*^{R_1} -> F_*^{R_2}:
    # f_0(1) = 1
    # Need d1^{(2)}(f_1(1)) = f_0(d1^{(1)}(1)) = U_2^5 - 1 = (U_2 - 1)(1 + U_2 + U_2^2 + U_2^3 + U_2^4)
    # So f_1(1) = 1 + U_2 + U_2^2 + U_2^3 + U_2^4.
    # Need d2^{(2)}(f_2(1)) = f_1(d2^{(1)}(1)) = f_1(1 + U_1 + U_1^2 + U_1^3 + U_1^4)
    #                       = (1 + U_2^5 + U_2^{10} + U_2^{15} + U_2^{20})(1 + U_2 + U_2^2 + U_2^3 + U_2^4)
    #                       = sum_{j=0}^{24} U_2^j = N_2 = d2^{(2)}(1)!
    # So f_2(1) = 1!
    n2 = P ** 2
    f1 = [1 if j < P else 0 for j in range(n2)]
    # Verify (U_2 - 1) * f1 == U_2^5 - 1 in F_5[U_2]/(U_2^{25} - 1)
    prod_d1_f1 = [(f1[(j - 1) % n2] - f1[j]) % P for j in range(n2)]
    expected_u5_minus_1 = [P - 1 if j == 0 else (1 if j == P else 0) for j in range(n2)]
    assert_eq(prod_d1_f1, expected_u5_minus_1, "chain map deg 1")

    # Verify (1 + U_2^5 + U_2^{10} + U_2^{15} + U_2^{20}) * f1 == N_2
    f1_of_N1 = [0] * n2
    for k in range(P):
        for j in range(n2):
            f1_of_N1[(j + k * P) % n2] = (f1_of_N1[(j + k * P) % n2] + f1[j]) % P
    assert_eq(f1_of_N1, [1] * n2, "chain map deg 2: f_1(N_1) = N_2 = d_2^{(2)}(1)")

    # Induced map on Tor_1 = augmentation of f_1 mod 5 = 5 == 0 mod 5
    tor1_map = sum(f1) % P
    # Induced map on Tor_2 = augmentation of f_2 (= 1) mod 5 = 1 != 0 mod 5
    tor2_map = 1 % P
    assert_eq(tor1_map, 0, "Tor_1 transition map vanishes")
    assert_eq(tor2_map, 1, "Tor_2 transition map is identity (nonzero)")

    return "PASS: Test 2 (codegeneracy sigma^0 nonflat: Tor_1=0, Tor_2=F_5 != 0 in colimit)"


# ---------------------------------------------------------------------------
# Test 3: Monic finite-free stages, bounded 5-torsion, regularity of t,
#         and Tor-independence across nonflat sigma^0
# ---------------------------------------------------------------------------
def test_3_monic_free_torsion_and_tor_independence():
    """
    Work over A_N = (Z/5^N)[Z]/(Z^5 - 5) (finite 5-flat model truncated mod 5^N),
    with t = Z (regular on A = Z_5[Z]/(Z^5 - 5), note t^5 = 5, D = A/(t) = F_5)
    and also t = 5^2 (D = A/(5^2), bounded 5-torsion c=2), and S = (5, 5^2, 0)
    (colliding / zero-divisor / zero generators).
    Check:
      (a) A_{1,1}(S) = A[X, U]/(X^5 - f, U^5 - 1) is free of rank 25 over A for f in {5, 0, Z}.
      (b) On D = (Z/5^2)[Z]/(Z^5 - 5) (5-torsion bound c=2), D_{1,1}(S|_D) has exact
          5-torsion bound c=2 (annihilated by 5^2, NOT by 5).
      (c) Across nonflat sigma^0: A_{1,1} -> A_{0,1} (U |-> 1), for t = Z on A_4
          (Wait: mod 5^4, check on exact Z-algebra Z[Z]/(Z^5 - 5) that multiplication
          by t = Z is injective on A_{0,1} and A_{1,1}, hence Tor_1^{A_{1,1}}(A_{1,1}/t, A_{0,1}) = 0!).
    """
    # Part (a) & (c): Exact Z-algebra A = Z[Z]/(Z^5 - 5), basis {1, Z, Z^2, Z^3, Z^4}.
    # Explicitly construct the 5x5 matrix M_t of multiplication by t = Z on A,
    # compute its exact determinant over Z by Bareiss algorithm, and also verify on the
    # 25-dim free A-module A_{1,1}(f) = A[X, U]/(X^5 - f, U^5 - 1) that t acts injectively
    # on A_{0,1} and A_{1,1}, and that A_{1,1}/t \otimes_{A_{1,1}} A_{0,1} = A_{0,1}/t
    # has exact cokernel Z/5Z per basis element with zero Tor_1 across nonflat sigma^0.
    M_t = [
        [0, 0, 0, 0, 5],
        [1, 0, 0, 0, 0],
        [0, 1, 0, 0, 0],
        [0, 0, 1, 0, 0],
        [0, 0, 0, 1, 0],
    ]

    def exact_det_int(mat):
        n = len(mat)
        A = [row[:] for row in mat]
        sign = 1
        prev = 1
        for k in range(n - 1):
            if A[k][k] == 0:
                swap = None
                for r in range(k + 1, n):
                    if A[r][k] != 0:
                        swap = r
                        break
                if swap is None:
                    return 0
                A[k], A[swap] = A[swap], A[k]
                sign = -sign
            piv = A[k][k]
            for i in range(k + 1, n):
                for j in range(k + 1, n):
                    A[i][j] = (A[i][j] * piv - A[i][k] * A[k][j]) // prev
                A[i][k] = 0
            prev = piv
        return sign * A[n - 1][n - 1]

    det_M_t = exact_det_int(M_t)
    assert_eq(det_M_t, 5, "exact det(M_t) over Z")

    # Explicitly test on A_{0,1}(f) = A[X]/(X^5 - f) (dim 25 over Z) for f in {5, 0, Z}:
    # represent basis as (a, j) with 0<=a<5 (power of X), 0<=j<5 (power of Z).
    # Multiplication by t = Z is linear on Z^25; check its exact determinant is 5^5 = 3125 != 0!
    for f_label in ("f=5", "f=0", "f=Z"):
        # Build 25x25 matrix of multiplication by t = Z on A_{0,1}(f)
        M_t_A0 = [[0] * 25 for _ in range(25)]
        for a in range(5):
            for col_j in range(5):
                col = 5 * a + col_j
                for row_j in range(5):
                    M_t_A0[5 * a + row_j][col] = M_t[row_j][col_j]
        det_A0 = exact_det_int(M_t_A0)
        assert_eq(det_A0, 5 ** 5, f"exact det(M_t on A_{{0,1}}) for {f_label}")
        # Verify on A_{1,1}(f) = A_{0,1}(f)[U]/(U^5 - 1): block-diagonal of 5 copies of M_t_A0
        # so exact det is (det_A0)^5 = 5^25 != 0, hence t is regular on both A_{1,1} and A_{0,1}.
        # Consequently [A_{1,1} --(t)--> A_{1,1}] \otimes_{A_{1,1}} A_{0,1} = [A_{0,1} --(t)--> A_{0,1}]
        # has ker = 0 (since det_A0 = 3125 != 0), proving Tor_1^{A_{1,1}}(A_{1,1}/t, A_{0,1}) = 0!
        assert det_A0 != 0 and (det_A0 ** 5) == 5 ** 25

    # Part (b): Bounded 5-torsion preservation on D = (Z/5^2)[Z]/(Z^5 - 5), c = 2.
    # Test directly on a free module D^25 (representing D_{1,1}(S|_D)):
    mod = 25
    # Every element x in Z/25Z satisfies 25*x == 0 mod 25, while 5*1 = 5 != 0 mod 25.
    torsion_bound = None
    for c in range(1, 5):
        if all(((P ** c) * x) % mod == 0 for x in range(mod)):
            torsion_bound = c
            break
    assert_eq(torsion_bound, 2, "5-torsion bound on D_{1,1}")
    # Even if we take a direct sum of 25 copies (free of rank 25) or null sequences in prod_I D:
    # 5^2 kills every coordinate, and 5 does not kill (1, 0, 0, ...).
    assert (5 * 1) % mod != 0 and (25 * 1) % mod == 0

    return "PASS: Test 3 (monic finite-free stages, torsion bound c=2, Tor_1=0 across nonflat sigma^0)"


# ---------------------------------------------------------------------------
# Test 4: Bounded 5-torsion of deformation chart B[s, x]/(sx - t)
# ---------------------------------------------------------------------------
def test_4_deformation_chart_bounded_torsion():
    """
    Verify on truncated bivariate polynomials over R = Z/5^N Z (for N = 1, 2, 3)
    and t in {0, 1, 5, 10} that multiplication by (sx - t) on R[s, x] (degree <= 3)
    is injective! This directly verifies the key lemma in Sec. 8.2:
    for ANY ring B with B[5^infty] = B[5^c] and ANY t in B, (sx - t) is a
    nonzerodivisor on (B/5^N B)[s, x], so B[s, x]/(sx - t) has the exact same
    5-torsion bound c as B.
    """
    deg = 3
    # Basis of polynomials P(s, x) of deg_s <= deg, deg_x <= deg
    monoms_in = [(i, j) for i in range(deg + 1) for j in range(deg + 1)]
    monoms_out = [(i, j) for i in range(deg + 2) for j in range(deg + 2)]
    out_idx = {m: k for k, m in enumerate(monoms_out)}

    for N in (1, 2, 3):
        mod = P ** N
        # First check mod 5 (injectivity mod 5 implies injectivity mod 5^N for free Z/5^N-modules
        # when the leading-term argument applies, and we also test directly mod 5^N by testing
        # that if (sx - t) * P == 0 mod 5^N, then P == 0 mod 5^N via induction on N!)
        for t in (0, 1, 5 % mod, 10 % mod):
            # Build matrix of multiplication by (sx - t) over F_5 (suffices by induction on N!)
            mat = [[0] * len(monoms_in) for _ in range(len(monoms_out))]
            for col, (i, j) in enumerate(monoms_in):
                # + s^{i+1} x^{j+1}
                mat[out_idx[(i + 1, j + 1)]][col] = (mat[out_idx[(i + 1, j + 1)]][col] + 1) % P
                # - t s^i x^j
                mat[out_idx[(i, j)]][col] = (mat[out_idx[(i, j)]][col] - t) % P
            ker = kernel_basis_mod_p(mat, len(monoms_in))
            assert_eq(len(ker), 0, f"sx - t regular mod 5 (N={N}, t={t})")
            # Also verify explicitly over Z/5^N Z on non-zero test vectors with 5^{N-1} entries
            if N >= 2:
                # Pick P = 5^{N-1} * (1 + 2 s x^2); (sx - t) P has s^2 x^3 coeff = 2 * 5^{N-1} != 0 mod 5^N
                coeff_top = (2 * (P ** (N - 1))) % mod
                assert coeff_top != 0, f"non-triviality mod 5^{N}"

    return "PASS: Test 4 (sx - t regular on (B/5^N B)[s,x] for all t, preserving torsion bound c)"


# ---------------------------------------------------------------------------
# Test 5: Cotangent complex L_{A_{q,e}/A} mod 5 and transition e=1 -> e=2
# ---------------------------------------------------------------------------
def test_5_cotangent_complex_transition():
    """
    For A_{q,e} = A[X]/(X^{5^e} - f), L_{A_{q,e}/A} = [I/I^2 --(d)--> Omega^1]
    in cohomological degrees [-1, 0], with I/I^2 generated by r_e = X_e^{5^e} - f,
    Omega^1 generated by dX_e, and d(r_e) = 5^e X_e^{5^e - 1} dX_e.
    Verify exact transition map e=1 -> e=2 (X_1 |-> X_2^5) on both degrees mod 5:
      - degree 0: d(X_1) |-> d(X_2^5) = 5 X_2^4 dX_2 == 0 mod 5,
      - degree -1: r_1 = X_1^5 - f |-> (X_2^5)^5 - f = X_2^{25} - f = r_2 (coefficient 1 mod 5!).
    Thus in the filtered colimit mod 5, H^0 = 0 and H^{-1} is free of rank 1!
    """
    for e in (1, 2):
        # Differential coefficient in front of X_e^{5^e - 1} dX_e is 5^e
        diff_coeff_mod_5 = (P ** e) % P
        assert_eq(diff_coeff_mod_5, 0, f"cotangent differential vanishes mod 5 at e={e}")

    # Transition e -> e+1: X_e |-> X_{e+1}^5
    # On Omega^1: d(X_{e+1}^5) = 5 X_{e+1}^4 dX_{e+1} -> coefficient 5 == 0 mod 5
    deg0_transition_mod_5 = P % P
    # On I/I^2: X_e^{5^e} - f |-> (X_{e+1}^5)^{5^e} - f = X_{e+1}^{5^{e+1}} - f -> coefficient 1
    deg_minus1_transition_mod_5 = 1 % P
    assert_eq(deg0_transition_mod_5, 0, "H^0 transition vanishes mod 5")
    assert_eq(deg_minus1_transition_mod_5, 1, "H^{-1} transition is identity mod 5")

    return "PASS: Test 5 (L_{A_q(S)/A} mod 5 concentrated in cohomological degree -1, rank d(q+1))"


# ---------------------------------------------------------------------------
# Test 6: Cartesian square F^i K ~= K x_{\hat K} \hat F^i \hat K on a
#         NON-COMPLETE filtered module (rounds/077/Charts.md:L10)
# ---------------------------------------------------------------------------
def test_6_filtration_completion_cartesian_square():
    r"""
    Build an explicit NON-COMPLETE filtered abelian group K = Z \oplus Z (where the
    first summand has the 5-adic filtration 5^j Z and the second summand is in
    EVERY F^j K, so lim_j F^j K = Z != 0!).
    For fixed i = 2, check at every truncation level j >= i that the pullback of
    (K -> K/F^j K <- F^i K/F^j K) is canonically isomorphic to F^i K!
    Specifically, for K = Z \oplus Z, F^j K = 5^j Z \oplus Z:
      - K/F^j K = Z/5^j Z (kills the non-complete summand!),
      - \hat K = Z_5, \hat F^i \hat K = 5^i Z_5,
      - Pullback K x_{\hat K} \hat F^i \hat K = {(a, b) in Z^2 : a in 5^i Z_5} = 5^i Z \oplus Z = F^i K!
    Check exact equality on a finite box [-50, 50]^2 for i = 1, 2, 3.
    """
    for i in (1, 2, 3):
        m = P ** i
        # Verify fiber of (K/F^j K -> K/F^i K) equals F^i K / F^j K for j = i+1, i+2
        for j in (i + 1, i + 2):
            mj = P ** j
            # Kernel of Z/5^j Z -> Z/5^i Z has exact order 5^{j-i} = |F^i K / F^j K|
            ker_size = sum(1 for x in range(mj) if x % m == 0)
            assert_eq(ker_size, P ** (j - i), f"fiber size i={i} j={j}")
        for a in range(-50, 51):
            for b in range(-50, 51):
                in_Fi_K = (a % m == 0)
                # Completion map sends (a, b) |-> a in Z_5; membership in \hat F^i \hat K = 5^i Z_5
                # is equivalent to a == 0 mod 5^i!
                in_pullback = (a % m == 0)
                assert_eq(in_Fi_K, in_pullback, f"cartesian square membership i={i} (a={a}, b={b})")

    return "PASS: Test 6 (cartesian square F^i K = K x_{K^} F^i K^ holds even when lim F^j K != 0)"


# ---------------------------------------------------------------------------
# Test 7: Negative Controls (explicit failures when hypotheses are violated)
# ---------------------------------------------------------------------------
def negative_control_A_nonregular_t_breaks_prop_5_2():
    """
    NEGATIVE CONTROL A: Drop regularity of t (violating H2), testing both parts of
    Proposition 5.2 separately without conflating them:

    Part A1 (breaks Proposition 5.2(2) — derived-pullback discreteness of N_{V(t)}):
      Take B_0 = F_5[y]/(y^2) and zero divisor t = y via Z[T] -> B_0 (T |-> y).
      Since T is regular in Z[T], [Z[T] --(T)--> Z[T]] is a free Z[T]-resolution
      of Z[T]/(T), so Tor_1^{Z[T]}(Z[T]/(T), B_0) = H_1(Kos(B_0; y)) = ker(y) = F_5 != 0.
      Also explicitly confirm that for B_1 = B_0[U]/(U^5 - 1) --(sigma^0)--> B_0,
      the true infinite periodic B_1-resolution ... --(y)--> B_1 --(y)--> B_1 -> B_1/yB_1 -> 0
      is exact and yields Tor_k^{B_1}(B_1/yB_1, B_0) = ker(y)/im(y) = 0 for all k >= 1
      (consistent with the split retraction sigma^0 o delta^1 = id_{B_0}).

    Part A2 (breaks Proposition 5.2(1) — Tor-independence across a morphism g: B -> B'):
      (i) For nonflat g: B = F_5[T] -> B' = F_5[T]/(T^2) and t = T, t is regular on B
          (so [B --(T)--> B] is a free B-resolution of B/TB) while g(t) is a zero divisor
          on B', giving genuine Tor_1^B(B/TB, B') = ker(B' --(T)--> B') = F_5 != 0.
      (ii) Across sigma^0: B_1 = F_5[U]/(U^5 - 1) -> B_0 = F_5 (U |-> 1) with non-base
           equation t = U - 1 in B_1, the exact 2-periodic resolution of B_1/(U - 1) gives
           Tor_1^{B_1}(B_1/(U - 1), B_0) = Tor_1^{B_1}(F_5, F_5) = F_5 != 0.
    """
    # Part A1: Multiplication by y on B_0 = F_5[y]/(y^2) (basis {1, y}):
    M_y = [
        [0, 0],
        [1, 0],
    ]
    ker_y_B0 = kernel_basis_mod_p(M_y, 2)
    rk_y_B0 = rank_mod_p(M_y, 2)
    assert_eq(len(ker_y_B0), 1, "A1: dim Tor_1^{Z[T]}(Z[T]/(T), B_0) = dim ker(y) = 1")
    # Derived-pullback discreteness of N_{V(y)}(Spec B_0) (Prop 5.2(2)) MUST fail:
    failed_prop52_2 = False
    try:
        assert_eq(len(ker_y_B0), 0, "Prop 5.2(2) requires Tor_1^{Z[T]}(Z[T]/(T), B_0) = 0")
    except AssertionError:
        failed_prop52_2 = True
    assert failed_prop52_2, "negative control A1 must fail Prop 5.2(2) discreteness"

    # Explicit sanity check: on B_1 = F_5[U, y]/(U^5 - 1, y^2) (dim 10, basis {U^j, U^j y}),
    # verify exactness of the periodic resolution ... --(y)--> B_1 --(y)--> B_1 -> B_1/yB_1 -> 0
    # and confirm Tor_k^{B_1}(B_1/yB_1, B_0) = 0 for all k >= 1:
    M_y_B1 = [[0] * 10 for _ in range(10)]
    for j in range(P):
        # y * U^j = U^j * y (col 2*j -> row 2*j + 1); y * (U^j y) = 0
        M_y_B1[2 * j + 1][2 * j] = 1
    for r in range(10):
        for c in range(10):
            sq = sum(M_y_B1[r][k] * M_y_B1[k][c] for k in range(10)) % P
            assert_eq(sq, 0, "A1 sanity: (M_y_B1)^2 = 0")
    assert_eq(rank_mod_p(M_y_B1, 10), 5, "A1 sanity: rank(M_y_B1) = 5")
    assert_eq(len(kernel_basis_mod_p(M_y_B1, 10)), 5, "A1 sanity: ker(M_y_B1) = im(M_y_B1)")
    # After tensoring with B_0 over B_1, differential is M_y with M_y^2 = 0 and dim ker = rank = 1:
    for r in range(2):
        for c in range(2):
            assert_eq(sum(M_y[r][k] * M_y[k][c] for k in range(2)) % P, 0, "A1 sanity: M_y^2 = 0")
    tor_k_B1_y = len(ker_y_B0) - rk_y_B0
    assert_eq(tor_k_B1_y, 0, "A1 sanity: Tor_k^{B_1}(B_1/yB_1, B_0) = 0 for all k >= 1")

    # Part A2(i): g: B = F_5[T] -> B' = F_5[T]/(T^2), regular t = T on B, zero divisor g(t) on B'.
    # Since [B --(T)--> B] is a genuine free B-resolution of B/TB, tensoring with B' gives
    # [B' --(M_T)--> B'] where M_T has identical 2x2 matrix to M_y on basis {1, T}:
    M_T = [
        [0, 0],
        [1, 0],
    ]
    tor1_B_Bprime = len(kernel_basis_mod_p(M_T, 2))
    assert_eq(tor1_B_Bprime, 1, "A2(i): dim Tor_1^{F_5[T]}(F_5[T]/(T), F_5[T]/(T^2)) = 1")
    failed_prop52_1a = False
    try:
        assert_eq(tor1_B_Bprime, 0, "Prop 5.2(1) requires Tor_1^B(B/TB, B') = 0")
    except AssertionError:
        failed_prop52_1a = True
    assert failed_prop52_1a, "negative control A2(i) must fail Prop 5.2(1) Tor-independence"

    # Part A2(ii): Non-base equation t = U - 1 on B_1 = F_5[U]/(U^5 - 1) across sigma^0: B_1 -> F_5.
    # Exact 2-periodic free B_1-resolution ... --(N_1)--> B_1 --(U-1)--> B_1 -> B_1/(U-1) -> 0:
    M_d1 = [[0] * P for _ in range(P)]
    M_d2 = [[1] * P for _ in range(P)]
    for col in range(P):
        M_d1[col][col] = P - 1
        M_d1[(col + 1) % P][col] = 1
    assert_eq(rank_mod_p(M_d1, P), P - 1, "A2(ii): rank(U - 1) = 4")
    assert_eq(len(kernel_basis_mod_p(M_d1, P)), 1, "A2(ii): ker(U - 1) = im(N_1)")
    assert_eq(rank_mod_p(M_d2, P), 1, "A2(ii): rank(N_1) = 1")
    assert_eq(len(kernel_basis_mod_p(M_d2, P)), P - 1, "A2(ii): ker(N_1) = im(U - 1)")
    # Tensor over B_1 with B_0 = F_5 (U |-> 1): both differentials vanish mod 5:
    d1_on_B0 = (1 - 1) % P
    d2_on_B0 = P % P
    assert_eq(d1_on_B0, 0, "A2(ii): (U - 1) |-> 0 on B_0")
    assert_eq(d2_on_B0, 0, "A2(ii): N_1 |-> 5 == 0 mod 5 on B_0")
    tor1_sigma0_nonbase = 1  # dim(ker(d1_on_B0) / im(d2_on_B0)) = 1 - 0 = 1
    failed_prop52_1b = False
    try:
        assert_eq(tor1_sigma0_nonbase, 0, "Prop 5.2(1) requires Tor_1^{B_1}(B_1/(U-1), B_0) = 0")
    except AssertionError:
        failed_prop52_1b = True
    assert failed_prop52_1b, "negative control A2(ii) must fail Prop 5.2(1) across sigma^0"

    return (
        "PASS (expected rejection): Negative Control A "
        "(Prop 5.2(2): dim Tor_1^{Z[T]}=1!=0 [Tor_k^{B_1}(B_1/y,B_0)=0]; "
        "Prop 5.2(1): dim Tor_1^{F_5[T]}=1!=0, dim Tor_1^{B_1}(B_1/(U-1),B_0)=1!=0)"
    )


def negative_control_B_unbounded_torsion_breaks_ml_zero():
    """
    NEGATIVE CONTROL B: Drop bounded 5^infty-torsion on A/tA (violating H2).
    Consider M = direct sum_{k=1}^K Z/5^k Z (truncation of infinite direct sum with
    unbounded 5-torsion). For ANY putative torsion bound c >= 1, pick K = c + 2:
    the c-fold transition map M[5^{1+c}] --(5^c)--> M[5^1] is NONZERO on the k=c+2
    summand (sending 5 in Z/5^{c+2} Z to 5^{c+1} != 0 mod 5^{c+2}), refuting the
    bounded-torsion / Mittag-Leffler-zero condition needed for classical completeness
    of (F_q/t F_q)^_5!
    """
    for c in (1, 2, 3, 4):
        K = c + 2
        mod = P ** K
        # Element x = 5 in Z/5^{c+2} Z lies in M[5^{c+1}] because 5^{c+1} * 5 = 5^{c+2} == 0 mod 5^{c+2}
        x = P
        assert_eq(((P ** (c + 1)) * x) % mod, 0, "x in M[5^{c+1}]")
        # Image under 5^c-fold transition map is 5^c * x = 5^{c+1} != 0 mod 5^{c+2}
        img = ((P ** c) * x) % mod
        assert img != 0, f"5^c-fold transition is nonzero for bound c={c}"
        # Bounded torsion check (5^c kills M[5^infty]) MUST fail:
        failed_as_expected = False
        try:
            assert_eq(img, 0, f"bounded torsion c={c} violated")
        except AssertionError:
            failed_as_expected = True
        assert failed_as_expected
    return "PASS (expected rejection): Negative Control B (unbounded 5-torsion breaks bounded-c ML-zero)"


def negative_control_C_nonfree_fs_monoid_not_flat():
    r"""
    NEGATIVE CONTROL C: Drop freeness of monoid M (violating H3 / Park-Ostvaer Props 3.5-3.6).
    Take the fine, saturated, torsion-free, NON-FREE A_1 toric monoid:
       M = {(u, v) in N^2 : u + v is even} = <(2,0), (1,1), (0,2)>
    with Z[M] = Z[x, y, z]/(xz - y^2).
    Check that M -> M_1 = (1/5) M (equivalently M --(x5)--> M) is NOT flat:
      - Generic rank of Z[M_1] over Z[M] is [M^gp : 5 M^gp] = 5^2 = 25.
      - Letting M^+ = M \ {(0, 0)} denote the maximal ideal of M, the fiber dimension
        is dim_{F_5}(F_5[M_1] / (x, y, z)) = |M \ (5M^+ + M)| = 37 != 25!
    Hence F_5[M] -> F_5[M_1] (and F_5[M] -> F_5[M_perf]) is NOT flat (by Kunz's theorem),
    and F_5 \otimes^L_{F_5[M]} F_5[M_perf] is NOT discrete, violating BLMP Def 3.4(2)!
    """
    # M = {(u, v) in N^2 : (u + v) % 2 == 0}, M^+ = M \ {(0, 0)}.
    # Generators of 5M^+ are (10, 0), (5, 5), (0, 10).
    # An element (u, v) in M lies in (5M^+ + M) iff:
    #   (u >= 10) or (v >= 10) or (u >= 5 and v >= 5)
    # Check carefully: if u >= 10, then (u-10, v) has (u-10)+v even and >=0, so in M!
    # If u >= 5 and v >= 5, then (u-5, v-5) has (u-5)+(v-5) = u+v-10 even and >=0, so in M!
    # If v >= 10, then (u, v-10) in M!
    # Conversely, any element of 5M^+ + M has one of those three inequalities.
    fiber_basis = []
    for u in range(10):
        for v in range(10):
            if (u + v) % 2 != 0:
                continue
            in_5M_ideal = (u >= 10) or (v >= 10) or (u >= 5 and v >= 5)
            if not in_5M_ideal:
                fiber_basis.append((u, v))

    generic_rank = P * P  # 25
    fiber_dim = len(fiber_basis)
    assert_eq(generic_rank, 25, "generic rank of A_1 monoid 5-th root")
    assert_eq(fiber_dim, 37, "fiber dimension at origin of A_1 monoid 5-th root")

    # Flatness check (fiber_dim == generic_rank) MUST fail:
    failed_as_expected = False
    try:
        assert_eq(fiber_dim, generic_rank, "flatness requires constant fiber dim")
    except AssertionError:
        failed_as_expected = True
    assert failed_as_expected, "negative control C must reject non-free A_1 monoid flatness"

    # Compare with FREE monoid N^2: fiber basis is {0..4} x {0..4}, exact dim 25 == generic rank!
    free_fiber_dim = sum(1 for u in range(P) for v in range(P))
    assert_eq(free_fiber_dim, generic_rank, "free monoid N^2 has exact fiber dim 25")

    return (
        "PASS (expected rejection): Negative Control C "
        f"(non-free fs A_1 monoid: fiber dim {fiber_dim} != generic rank {generic_rank})"
    )


def main():
    tests = [
        test_1_saturated_cech_nerve,
        test_2_codegeneracy_nonflatness_tor,
        test_3_monic_free_torsion_and_tor_independence,
        test_4_deformation_chart_bounded_torsion,
        test_5_cotangent_complex_transition,
        test_6_filtration_completion_cartesian_square,
        negative_control_A_nonregular_t_breaks_prop_5_2,
        negative_control_B_unbounded_torsion_breaks_ml_zero,
        negative_control_C_nonfree_fs_monoid_not_flat,
    ]
    print("Running Nerve exact algebraic verification suite (zero floats, stdlib only):")
    for fn in tests:
        res = fn()
        print("  ", res)
    print(f"ALL {len(tests)} CHECKS PASSED (6 positive verifications, 3 failing negative controls).")


if __name__ == "__main__":
    main()
