"""Torsion: Exact verification of non-diagonal global torsion lift delays.

Verifies the general lift-precision formula of rounds/025/Finite.md:
    n_min = j + max({0} U {e_i - v_i : v_i < j})
for finitely generated Z_p-modules A -> B with global torsion A0 != 0,
local torsion B0 != 0, and quotient Q = B0 / f(A0) ~= (+) Z / p^{e_i} Z.

Uses Python stdlib exact arithmetic ONLY (int, fractions.Fraction, math.gcd).
Module-level verification only; makes no assertion of arithmetic realization.
"""

from fractions import Fraction
from itertools import product
from math import gcd


# ---------------------------------------------------------------------------
# Exact integer & matrix arithmetic (stdlib only, no floats, no sympy)
# ---------------------------------------------------------------------------

def exact_log_p(n: int, p: int) -> int:
    """Return k >= 0 such that n == p**k, asserting n is an exact p-power."""
    assert n >= 1 and p >= 2, (n, p)
    k = 0
    cur = n
    while cur % p == 0:
        cur //= p
        k += 1
    assert cur == 1, f"{n} is not a pure power of {p}"
    return k


def vp_trunc(val: int, p: int, cap: int) -> int:
    """Truncated p-adic valuation of val in Z / p^cap Z; assigns cap to 0."""
    assert cap >= 0 and p >= 2
    if cap == 0:
        return 0
    mod = p ** cap
    r = val % mod
    if r == 0:
        return cap
    v = 0
    while r % p == 0:
        r //= p
        v += 1
    return v


def mat_eye(n: int) -> list[list[int]]:
    return [[1 if i == j else 0 for j in range(n)] for i in range(n)]


def mat_mul(A: list[list[int]], B: list[list[int]]) -> list[list[int]]:
    m = len(A)
    k = len(B)
    n = len(B[0]) if k > 0 else 0
    if m > 0:
        assert len(A[0]) == k
    out = [[0] * n for _ in range(m)]
    for i in range(m):
        row_i = A[i]
        out_i = out[i]
        for t in range(k):
            a_it = row_i[t]
            if a_it:
                b_t = B[t]
                for j in range(n):
                    out_i[j] += a_it * b_t[j]
    return out


def mat_vec(A: list[list[int]], v: tuple[int, ...] | list[int]) -> list[int]:
    return [sum(a * x for a, x in zip(row, v)) for row in A]


def smith_normal_form(
    R: list[list[int]],
) -> tuple[list[list[int]], list[list[int]], list[list[int]], list[list[int]], list[list[int]]]:
    """Exact unimodular Smith Normal Form over Z: U * R * V = S.

    Returns (S, U, U_inv, V, V_inv) and verifies all matrix invariants.
    """
    m = len(R)
    n = len(R[0]) if m > 0 else 0
    A = [row[:] for row in R]
    U = mat_eye(m)
    U_inv = mat_eye(m)
    V = mat_eye(n)
    V_inv = mat_eye(n)

    def swap_rows(i: int, j: int) -> None:
        if i == j:
            return
        A[i], A[j] = A[j], A[i]
        U[i], U[j] = U[j], U[i]
        for r in range(m):
            U_inv[r][i], U_inv[r][j] = U_inv[r][j], U_inv[r][i]

    def neg_row(i: int) -> None:
        A[i] = [-x for x in A[i]]
        U[i] = [-x for x in U[i]]
        for r in range(m):
            U_inv[r][i] = -U_inv[r][i]

    def add_row(dst: int, src: int, q: int) -> None:
        assert dst != src
        if q == 0:
            return
        for c in range(n):
            A[dst][c] += q * A[src][c]
        for c in range(m):
            U[dst][c] += q * U[src][c]
        for r in range(m):
            U_inv[r][src] -= q * U_inv[r][dst]

    def swap_cols(i: int, j: int) -> None:
        if i == j:
            return
        for r in range(m):
            A[r][i], A[r][j] = A[r][j], A[r][i]
        for r in range(n):
            V[r][i], V[r][j] = V[r][j], V[r][i]
        V_inv[i], V_inv[j] = V_inv[j], V_inv[i]

    def neg_col(i: int) -> None:
        for r in range(m):
            A[r][i] = -A[r][i]
        for r in range(n):
            V[r][i] = -V[r][i]
        V_inv[i] = [-x for x in V_inv[i]]

    def add_col(dst: int, src: int, q: int) -> None:
        assert dst != src
        if q == 0:
            return
        for r in range(m):
            A[r][dst] += q * A[r][src]
        for r in range(n):
            V[r][dst] += q * V[r][src]
        for c in range(n):
            V_inv[src][c] -= q * V_inv[dst][c]

    lim = min(m, n)
    for k in range(lim):
        best_val = None
        best_pos = None
        for r in range(k, m):
            for c in range(k, n):
                val = abs(A[r][c])
                if val > 0 and (best_val is None or val < best_val):
                    best_val = val
                    best_pos = (r, c)
        if best_pos is None:
            break
        swap_rows(k, best_pos[0])
        swap_cols(k, best_pos[1])

        while True:
            if A[k][k] < 0:
                neg_row(k)
            piv = A[k][k]
            assert piv > 0

            reduced = False
            for r in range(k + 1, m):
                if A[r][k] != 0:
                    q = A[r][k] // piv
                    add_row(r, k, -q)
                    assert 0 <= A[r][k] < piv
                    if A[r][k] != 0:
                        swap_rows(k, r)
                        reduced = True
                        break
            if reduced:
                continue

            for c in range(k + 1, n):
                if A[k][c] != 0:
                    q = A[k][c] // piv
                    add_col(c, k, -q)
                    assert 0 <= A[k][c] < piv
                    if A[k][c] != 0:
                        swap_cols(k, c)
                        reduced = True
                        break
            if reduced:
                continue

            bad_row = None
            for r in range(k + 1, m):
                for c in range(k + 1, n):
                    if A[r][c] % piv != 0:
                        bad_row = r
                        break
                if bad_row is not None:
                    break
            if bad_row is not None:
                add_row(k, bad_row, 1)
                continue
            break

    # Verify all SNF invariants exactly
    assert mat_mul(U, U_inv) == mat_eye(m), "U not unimodular"
    assert mat_mul(V, V_inv) == mat_eye(n), "V not unimodular"
    assert mat_mul(mat_mul(U, R), V) == A, "U*R*V != S"
    for i in range(m):
        for j in range(n):
            if i != j:
                assert A[i][j] == 0, f"Off-diagonal nonzero at ({i},{j})"
    prev = None
    for k in range(lim):
        d = A[k][k]
        assert d >= 0
        if prev is not None:
            if prev == 0:
                assert d == 0
            elif d != 0:
                assert d % prev == 0
        prev = d
    return A, U, U_inv, V, V_inv


# ---------------------------------------------------------------------------
# Homomorphism validation & Finite.md SNF quotient model
# ---------------------------------------------------------------------------

def validate_hom(
    p: int, b_exps: tuple[int, ...], a_exps: tuple[int, ...], M: list[list[int]]
) -> None:
    """Assert M defines a valid homomorphism (+) Z/p^{a_k} -> (+) Z/p^{b_i}."""
    m_B = len(b_exps)
    m_A = len(a_exps)
    assert len(M) == m_B
    for i in range(m_B):
        assert b_exps[i] >= 1
        assert len(M[i]) == m_A
        mod_b = p ** b_exps[i]
        for k in range(m_A):
            assert a_exps[k] >= 1
            assert ((p ** a_exps[k]) * M[i][k]) % mod_b == 0, (
                f"Invalid hom at ({i},{k}): p^{a_exps[k]}*{M[i][k]} != 0 mod p^{b_exps[i]}"
            )


class QuotientSNF:
    """Exact presentation Q = B0 / f(A0) ~= (+) Z / p^{e_i} Z via SNF."""

    def __init__(
        self,
        p: int,
        b_exps: tuple[int, ...],
        a_exps: tuple[int, ...],
        M: list[list[int]],
    ) -> None:
        validate_hom(p, b_exps, a_exps, M)
        self.p = p
        self.b_exps = b_exps
        self.a_exps = a_exps
        self.M = [row[:] for row in M]
        self.m_B = len(b_exps)
        self.m_A = len(a_exps)
        self.b_mods = tuple(p ** b for b in b_exps)
        self.a_mods = tuple(p ** a for a in a_exps)

        # Relation matrix R = [diag(p^{b_i}) | M] of size m_B x (m_B + m_A)
        R = []
        for i in range(self.m_B):
            row = [0] * self.m_B + M[i][:]
            row[i] = self.b_mods[i]
            R.append(row)
        S, U, U_inv, V, _ = smith_normal_form(R)
        self.U = U
        self.U_inv = U_inv
        self.V = V
        self.e_exps = tuple(exact_log_p(S[i][i], p) for i in range(self.m_B))
        self.nontrivial_exps = tuple(e for e in self.e_exps if e > 0)
        self.expord_Q = max(self.e_exps, default=0)

    def project(self, tau: tuple[int, ...]) -> list[int]:
        return mat_vec(self.U, tau)

    def formula_delay(self, tau: tuple[int, ...], j: int) -> int:
        """rounds/025/Finite.md line 16: delay = max({0} U {e_i - v_i : v_i < j})."""
        assert j >= 1
        q = self.project(tau)
        delay = 0
        for e_i, q_i in zip(self.e_exps, q):
            v_i = vp_trunc(q_i, self.p, e_i)
            if v_i < j:
                diff = e_i - v_i
                if diff > delay:
                    delay = diff
        return delay

    def formula_n_min(self, tau: tuple[int, ...], j: int) -> int:
        return j + self.formula_delay(tau, j)

    def theta_is_zero(self, tau: tuple[int, ...], j: int) -> bool:
        """Check whether [tau] == 0 in Q / p^j Q."""
        q = self.project(tau)
        for e_i, q_i in zip(self.e_exps, q):
            v_i = vp_trunc(q_i, self.p, e_i)
            if v_i < min(j, e_i):
                return False
        return True

    def construct_global_correction(
        self, tau: tuple[int, ...], j: int, r: int
    ) -> tuple[int, ...]:
        """Construct an explicit a0 in A0 solving p^r tau + f(a0) in p^{j+r} B0."""
        p = self.p
        q = self.project(tau)
        pr = p ** r
        pjr = p ** (j + r)
        s_tilde = [0] * (self.m_B + self.m_A)
        for i in range(self.m_B):
            e_i = self.e_exps[i]
            pe = p ** e_i
            val = pr * q[i]
            if e_i <= j + r:
                assert val % pe == 0, f"Unsolvable at component {i}"
                s_tilde[i] = -(val // pe)
            else:
                assert val % pjr == 0, f"Unsolvable at component {i}"
                s_tilde[i] = 0
        z = mat_vec(self.V, s_tilde)
        a_corr = tuple(z[self.m_B + k] % self.a_mods[k] for k in range(self.m_A))

        # Direct verification of the congruence in B0 (independent of SNF)
        for i in range(self.m_B):
            mod_req = gcd(self.b_mods[i], pjr)
            lhs = pr * tau[i] + sum(self.M[i][k] * a_corr[k] for k in range(self.m_A))
            assert lhs % mod_req == 0, (
                f"Constructed correction failed at coord {i}: {lhs} % {mod_req} != 0"
            )
        return a_corr


# ---------------------------------------------------------------------------
# Independent Brute-Force & Coset Oracles (ZERO SNF!)
# ---------------------------------------------------------------------------

class BruteForceOracle:
    """100% SNF-free brute-force enumeration of f(A0) <= B0."""

    def __init__(
        self,
        p: int,
        b_exps: tuple[int, ...],
        a_exps: tuple[int, ...],
        M: list[list[int]],
    ) -> None:
        validate_hom(p, b_exps, a_exps, M)
        self.p = p
        self.b_exps = b_exps
        self.a_exps = a_exps
        self.M = [row[:] for row in M]
        self.m_B = len(b_exps)
        self.m_A = len(a_exps)
        self.b_mods = tuple(p ** b for b in b_exps)
        self.a_mods = tuple(p ** a for a in a_exps)
        self.max_b = max(b_exps, default=0)

        a_order = 1
        for m in self.a_mods:
            a_order *= m
        self.a_order = a_order

        # Enumerate EVERY element a0 in A0 directly
        img_f: set[tuple[int, ...]] = set()
        for a0 in product(*(range(m) for m in self.a_mods)):
            vec = tuple(
                sum(M[i][k] * a0[k] for k in range(self.m_A)) % self.b_mods[i]
                for i in range(self.m_B)
            )
            img_f.add(vec)
        self.img_f = img_f
        assert a_order % len(img_f) == 0, "First isomorphism theorem failed"
        self.ker_order = a_order // len(img_f)

        # Precompute f(A0) mod p^{min(b_i, n)} for each n in 0..max_b
        self.img_mod: list[set[tuple[int, ...]]] = []
        for n in range(self.max_b + 1):
            pn = p ** n
            mods_n = tuple(gcd(bm, pn) for bm in self.b_mods)
            self.img_mod.append(
                {tuple(w[i] % mods_n[i] for i in range(self.m_B)) for w in img_f}
            )

    def has_strict_lift(self, tau: tuple[int, ...], j: int, r: int) -> bool:
        n = j + r
        n_cap = n if n <= self.max_b else self.max_b
        pr = self.p ** r
        pn = self.p ** n_cap
        target = tuple(
            (-pr * tau[i]) % gcd(self.b_mods[i], pn) for i in range(self.m_B)
        )
        return target in self.img_mod[n_cap]

    def literal_scan_has_lift(self, tau: tuple[int, ...], j: int, r: int) -> bool:
        """Unindexed literal loop over all a0 in A0 (cross-checks img_mod)."""
        pr = self.p ** r
        pjr = self.p ** (j + r)
        mods = tuple(gcd(bm, pjr) for bm in self.b_mods)
        for a0 in product(*(range(m) for m in self.a_mods)):
            if all(
                (pr * tau[i] + sum(self.M[i][k] * a0[k] for k in range(self.m_A)))
                % mods[i]
                == 0
                for i in range(self.m_B)
            ):
                return True
        return False

    def min_delay_with_persistence(self, tau: tuple[int, ...], j: int) -> int:
        """Exact minimal r >= 0; asserts failure below r and persistence above r."""
        found = None
        for r in range(self.max_b + 2):
            ok = self.has_strict_lift(tau, j, r)
            if found is None:
                if ok:
                    found = r
            else:
                assert ok, f"Persistence violated at r={r} > r_min={found}"
        assert found is not None, "No lift found up to max_b + 1"
        return found


class CosetQuotientOracle:
    """100% SNF-free set-theoretic quotient Q = B0 / f(A0) for Finite.md line 18."""

    def __init__(self, oracle: BruteForceOracle) -> None:
        self.p = oracle.p
        self.b_mods = oracle.b_mods
        self.m_B = oracle.m_B
        self.img_f = oracle.img_f
        self.max_b = oracle.max_b

        rep_of: dict[tuple[int, ...], tuple[int, ...]] = {}
        cosets: list[tuple[int, ...]] = []
        all_B0 = list(product(*(range(m) for m in self.b_mods)))
        for b in all_B0:
            if b in rep_of:
                continue
            coset = [
                tuple((b[i] + w[i]) % self.b_mods[i] for i in range(self.m_B))
                for w in self.img_f
            ]
            rep = min(coset)
            cosets.append(rep)
            for elem in coset:
                rep_of[elem] = rep
        self.rep_of = rep_of
        self.cosets = cosets
        self.zero_rep = rep_of[(0,) * self.m_B]
        assert len(cosets) * len(self.img_f) == len(all_B0), "Lagrange failed"

        self.log_ord: dict[tuple[int, ...], int] = {}
        for c in cosets:
            cur = c
            k = 0
            while cur != self.zero_rep:
                cur = rep_of[
                    tuple((self.p * cur[i]) % self.b_mods[i] for i in range(self.m_B))
                ]
                k += 1
                assert k <= self.max_b
            self.log_ord[c] = k
        self.expord_Q = max(self.log_ord.values(), default=0)

        self.pjQ: dict[int, set[tuple[int, ...]]] = {}
        for j in range(1, self.max_b + 3):
            pj = self.p ** j
            self.pjQ[j] = {
                rep_of[tuple((pj * c[i]) % self.b_mods[i] for i in range(self.m_B))]
                for c in cosets
            }

    def min_lift_log_order(self, tau: tuple[int, ...], j: int) -> int:
        """min { log_p ord_Q(q') : q' in [tau] + p^j Q } (Finite.md line 18)."""
        pj_sub = self.pjQ[j]
        best = self.max_b + 1
        for u in pj_sub:
            cand = self.rep_of[
                tuple((tau[i] + u[i]) % self.b_mods[i] for i in range(self.m_B))
            ]
            lo = self.log_ord[cand]
            if lo < best:
                best = lo
        return best


# ---------------------------------------------------------------------------
# Naive / Mutated Formulas (for NEGATIVE CONTROLS)
# ---------------------------------------------------------------------------

def naive_no_global_torsion_delay(
    p: int, b_exps: tuple[int, ...], tau: tuple[int, ...], j: int
) -> int:
    """MUTANT 1: Drops A0 completely (computes delay in B0, ignoring f(A0))."""
    delay = 0
    for b_i, t_i in zip(b_exps, tau):
        v_i = vp_trunc(t_i, p, b_i)
        if v_i < j:
            delay = max(delay, b_i - v_i)
    return delay


def naive_diagonal_diff_delay(
    p: int, b_exps: tuple[int, ...], tau: tuple[int, ...], j: int
) -> int:
    """MUTANT 2: Assumes 2-component equal diagonal global torsion (check.py)."""
    assert len(b_exps) == 2 and b_exps[0] == b_exps[1]
    e = b_exps[0]
    delta = (tau[0] - tau[1]) % (p ** e)
    v = vp_trunc(delta, p, e)
    return 0 if v >= j else e - v


def naive_independent_local_delay(
    p: int,
    b_exps: tuple[int, ...],
    a_exps: tuple[int, ...],
    M: list[list[int]],
    tau: tuple[int, ...],
    j: int,
) -> int:
    """MUTANT 3: Quotients each place B_{0,i}/f_i(A0) independently, then max."""
    delay = 0
    for i in range(len(b_exps)):
        snf_i = QuotientSNF(p, (b_exps[i],), a_exps, [M[i]])
        d_i = snf_i.formula_delay((tau[i],), j)
        if d_i > delay:
            delay = d_i
    return delay


def naive_untruncated_snf_delay(
    snf: QuotientSNF, tau: tuple[int, ...], j: int
) -> int:
    """MUTANT 4: Exact SNF of Q, but omits the v_i < j guard (uses v_i < e_i)."""
    _ = j
    q = snf.project(tau)
    delay = 0
    for e_i, q_i in zip(snf.e_exps, q):
        v_i = vp_trunc(q_i, snf.p, e_i)
        if v_i < e_i:
            delay = max(delay, e_i - v_i)
    return delay


def naive_diagonal_entries_only_delay(
    p: int,
    b_exps: tuple[int, ...],
    a_exps: tuple[int, ...],
    M: list[list[int]],
    tau: tuple[int, ...],
    j: int,
) -> int:
    """MUTANT 5: Zeroes off-diagonal entries of M (i != k) before quotienting."""
    M_diag = [
        [M[i][k] if i == k else 0 for k in range(len(a_exps))]
        for i in range(len(b_exps))
    ]
    snf_d = QuotientSNF(p, b_exps, a_exps, M_diag)
    return snf_d.formula_delay(tau, j)


# ---------------------------------------------------------------------------
# Enumeration helpers
# ---------------------------------------------------------------------------

def valid_col_entries(p: int, b_exp: int, a_exp: int) -> list[int]:
    """All valid m in [0, p^b) with p^a * m == 0 mod p^b."""
    step = p ** max(0, b_exp - a_exp)
    return list(range(0, p ** b_exp, step))


def valid_columns(p: int, b_exps: tuple[int, ...], a_exp: int) -> list[tuple[int, ...]]:
    return list(product(*(valid_col_entries(p, b, a_exp) for b in b_exps)))


def canonical_cyclic_columns(
    p: int, b_exps: tuple[int, ...], a_exp: int
) -> list[tuple[int, ...]]:
    """Deduplicate columns generating the exact same cyclic subgroup of B0."""
    b_mods = tuple(p ** b for b in b_exps)
    a_mod = p ** a_exp
    seen: set[frozenset[tuple[int, ...]]] = set()
    reps: list[tuple[int, ...]] = []
    for col in valid_columns(p, b_exps, a_exp):
        sub = frozenset(
            tuple((t * col[i]) % b_mods[i] for i in range(len(b_exps)))
            for t in range(a_mod)
        )
        if sub not in seen:
            seen.add(sub)
            reps.append(col)
    return reps


def is_diagonal_matrix(M: list[list[int]]) -> bool:
    """Return True iff every nonzero entry lies on the main diagonal i == k."""
    for i, row in enumerate(M):
        for k, val in enumerate(row):
            if i != k and val != 0:
                return False
    return True


def is_equal_diagonal_vector(M: list[list[int]]) -> bool:
    """Return True iff M is a 1-column constant vector (c, c, ..., c)^T."""
    if not M or len(M[0]) != 1:
        return False
    first = M[0][0]
    return all(row[0] == first for row in M)


# ---------------------------------------------------------------------------
# Core case verifier & structured statistics
# ---------------------------------------------------------------------------

class Stats:
    def __init__(self) -> None:
        self.matrices_checked = 0
        self.nondiag_matrices = 0
        self.q_trivial_matrices = 0
        self.q_cyclic_matrices = 0
        self.q_noncyclic_matrices = 0
        self.noninjective_matrices = 0
        self.injective_matrices = 0
        self.cases_checked = 0
        self.cases_by_prime: dict[int, int] = {2: 0, 3: 0, 5: 0, 7: 0}
        self.cases_by_suite: dict[str, int] = {}
        self.cancellation_cases = 0
        self.partial_cancellation_cases = 0
        self.full_cancellation_cases = 0
        self.coset_oracle_cases = 0
        self.constructive_checks = 0
        self.literal_scan_checks = 0
        self.mixed_module_cases = 0
        self.a0_zero_cases = 0
        self.assertions_passed = 0

    def record_matrix(self, snf: QuotientSNF, bf: BruteForceOracle, M: list[list[int]]) -> None:
        self.matrices_checked += 1
        if not is_diagonal_matrix(M) and not is_equal_diagonal_vector(M):
            self.nondiag_matrices += 1
        n_nt = len(snf.nontrivial_exps)
        if n_nt == 0:
            self.q_trivial_matrices += 1
        elif n_nt == 1:
            self.q_cyclic_matrices += 1
        else:
            self.q_noncyclic_matrices += 1
        if bf.ker_order > 1:
            self.noninjective_matrices += 1
        else:
            self.injective_matrices += 1


def check_matrix_all_tau(
    suite_name: str,
    p: int,
    b_exps: tuple[int, ...],
    a_exps: tuple[int, ...],
    M: list[list[int]],
    j_values: list[int],
    stats: Stats,
    run_coset_oracle: bool = False,
) -> None:
    """Exhaust ALL tau in B0 and all j in j_values for one (B0, A0, M)."""
    snf = QuotientSNF(p, b_exps, a_exps, M)
    bf = BruteForceOracle(p, b_exps, a_exps, M)
    coset = CosetQuotientOracle(bf) if run_coset_oracle else None

    stats.record_matrix(snf, bf, M)

    # Check |B0| / |f(A0)| == |Q| via SNF (independent cross-check)
    b_order = 1
    for bm in snf.b_mods:
        b_order *= bm
    q_order_snf = 1
    for e in snf.e_exps:
        q_order_snf *= p ** e
    assert b_order == len(bf.img_f) * q_order_snf
    stats.assertions_passed += 1

    if coset is not None:
        assert len(coset.cosets) == q_order_snf
        assert coset.expord_Q == snf.expord_Q
        stats.assertions_passed += 2

    b_mods = tuple(p ** b for b in b_exps)
    suite_cnt = 0
    for tau in product(*(range(m) for m in b_mods)):
        for j in j_values:
            d_snf = snf.formula_delay(tau, j)
            d_bf = bf.min_delay_with_persistence(tau, j)
            assert d_snf == d_bf, (
                f"MISMATCH p={p} b={b_exps} a={a_exps} M={M} tau={tau} j={j}: "
                f"snf={d_snf} bf={d_bf}"
            )
            assert (d_snf == 0) == snf.theta_is_zero(tau, j)
            assert d_snf <= snf.expord_Q
            snf.construct_global_correction(tau, j, d_snf)
            stats.cases_checked += 1
            stats.cases_by_prime[p] += 1
            stats.constructive_checks += 1
            suite_cnt += 1
            stats.assertions_passed += 3 + len(b_exps)

            if coset is not None:
                d_coset = coset.min_lift_log_order(tau, j)
                assert d_coset == d_snf, (
                    f"COSET MISMATCH p={p} b={b_exps} a={a_exps} M={M} tau={tau} j={j}: "
                    f"coset={d_coset} snf={d_snf}"
                )
                stats.coset_oracle_cases += 1
                stats.assertions_passed += 1

            d_naive = naive_no_global_torsion_delay(p, b_exps, tau, j)
            assert d_snf <= d_naive
            if d_snf < d_naive:
                stats.cancellation_cases += 1
                if d_snf == 0:
                    stats.full_cancellation_cases += 1
                else:
                    stats.partial_cancellation_cases += 1
    stats.cases_by_suite[suite_name] = stats.cases_by_suite.get(suite_name, 0) + suite_cnt


# ---------------------------------------------------------------------------
# Suite 1: Exhaustive 2x1 non-diagonal maps (p = 2, 3, 5)
# ---------------------------------------------------------------------------

def run_suite_1_2x1(stats: Stats) -> None:
    s = "S1_2x1"
    # p = 2: ALL raw valid maps for 1 <= b1 <= b2 <= 3, plus (1,4), (2,4),
    # and ALL canonical cyclic images for (4,4), a=4 (46 distinct subgroups)
    p2_configs = [
        ((1, 1), 1, [1, 2], True),
        ((1, 2), 1, [1, 2, 3], True),
        ((1, 2), 2, [1, 2, 3], True),
        ((1, 3), 1, [1, 2, 3, 4], True),
        ((1, 3), 2, [1, 2, 3, 4], True),
        ((1, 3), 3, [1, 2, 3, 4], True),
        ((2, 2), 1, [1, 2, 3], True),
        ((2, 2), 2, [1, 2, 3], True),
        ((2, 3), 1, [1, 2, 3, 4], True),
        ((2, 3), 2, [1, 2, 3, 4], True),
        ((2, 3), 3, [1, 2, 3, 4], True),
        ((3, 3), 1, [1, 2, 3, 4], False),
        ((3, 3), 2, [1, 2, 3, 4], False),
        ((3, 3), 3, [1, 2, 3, 4], False),
        ((1, 4), 2, [1, 2, 3, 4, 5], False),
        ((1, 4), 4, [1, 2, 3, 4, 5], False),
        ((2, 4), 3, [1, 2, 3, 4, 5], False),
        ((2, 4), 4, [1, 2, 3, 4, 5], False),
    ]
    for b_exps, a_exp, j_vals, use_coset in p2_configs:
        for col in valid_columns(2, b_exps, a_exp):
            check_matrix_all_tau(s, 2, b_exps, (a_exp,), [[col[0]], [col[1]]], j_vals, stats, use_coset)

    for col in canonical_cyclic_columns(2, (4, 4), 4):
        check_matrix_all_tau(s, 2, (4, 4), (4,), [[col[0]], [col[1]]], [1, 2, 3, 4, 5], stats, False)

    # p = 3: ALL raw valid maps for (1,1), (1,2), (2,2), (1,3),
    # plus ALL canonical cyclic images for (2,3) a=1,2,3 and (3,3) a=3 (53 subgroups,
    # strictly subsuming all of rounds/025/check.py at p=3, e=3 plus every non-diag map)
    p3_raw = [
        ((1, 1), 1, [1, 2], True),
        ((1, 2), 1, [1, 2, 3], True),
        ((1, 2), 2, [1, 2, 3], True),
        ((2, 2), 1, [1, 2, 3], True),
        ((2, 2), 2, [1, 2, 3], False),
        ((1, 3), 1, [1, 2, 3, 4], False),
        ((1, 3), 2, [1, 2, 3, 4], False),
        ((1, 3), 3, [1, 2, 3, 4], False),
    ]
    for b_exps, a_exp, j_vals, use_coset in p3_raw:
        for col in valid_columns(3, b_exps, a_exp):
            check_matrix_all_tau(s, 3, b_exps, (a_exp,), [[col[0]], [col[1]]], j_vals, stats, use_coset)

    for a_exp in (1, 2, 3):
        for col in canonical_cyclic_columns(3, (2, 3), a_exp):
            check_matrix_all_tau(s, 3, (2, 3), (a_exp,), [[col[0]], [col[1]]], [1, 2, 3, 4], stats, False)

    for col in canonical_cyclic_columns(3, (3, 3), 3):
        check_matrix_all_tau(s, 3, (3, 3), (3,), [[col[0]], [col[1]]], [1, 2, 3, 4], stats, False)

    # p = 5: ALL raw valid maps for (1,1), (1,2) a=1,2 and ALL canonical cyclic images for (2,2) a=1,2
    for b_exps, a_exp, j_vals, use_coset in [
        ((1, 1), 1, [1, 2], True),
        ((1, 2), 1, [1, 2, 3], False),
        ((1, 2), 2, [1, 2, 3], False),
    ]:
        for col in valid_columns(5, b_exps, a_exp):
            check_matrix_all_tau(s, 5, b_exps, (a_exp,), [[col[0]], [col[1]]], j_vals, stats, use_coset)

    for a_exp in (1, 2):
        for col in canonical_cyclic_columns(5, (2, 2), a_exp):
            check_matrix_all_tau(s, 5, (2, 2), (a_exp,), [[col[0]], [col[1]]], [1, 2, 3], stats, False)


# ---------------------------------------------------------------------------
# Suite 2: Exhaustive 2x2 non-diagonal maps (rank-2 global torsion, p=2,3,5)
# ---------------------------------------------------------------------------

def run_suite_2_2x2(stats: Stats) -> None:
    s = "S2_2x2"
    # p = 2: ALL raw 2x2 matrices for (2,2)<-(2,1), (2,2)<-(2,2), (2,3)<-(2,2)
    for b_exps, a_exps, j_vals, use_coset in [
        ((2, 2), (2, 1), [1, 2, 3], True),
        ((2, 2), (2, 2), [1, 2, 3], True),
        ((2, 3), (2, 2), [1, 2, 3, 4], False),
    ]:
        cols0 = valid_columns(2, b_exps, a_exps[0])
        cols1 = valid_columns(2, b_exps, a_exps[1])
        for c0 in cols0:
            for c1 in cols1:
                M = [[c0[0], c1[0]], [c0[1], c1[1]]]
                check_matrix_all_tau(s, 2, b_exps, a_exps, M, j_vals, stats, use_coset)

    # p = 3: ALL raw 2x2 matrices for (1,2)<-(1,1), (1,2)<-(2,1), and canonical pairs for (2,2)<-(2,1)
    for b_exps, a_exps, j_vals, use_coset in [
        ((1, 2), (1, 1), [1, 2, 3], True),
        ((1, 2), (2, 1), [1, 2, 3], False),
    ]:
        cols0 = valid_columns(3, b_exps, a_exps[0])
        cols1 = valid_columns(3, b_exps, a_exps[1])
        for c0 in cols0:
            for c1 in cols1:
                M = [[c0[0], c1[0]], [c0[1], c1[1]]]
                check_matrix_all_tau(s, 3, b_exps, a_exps, M, j_vals, stats, use_coset)

    c0_3 = canonical_cyclic_columns(3, (2, 2), 2)
    c1_3 = canonical_cyclic_columns(3, (2, 2), 1)
    for c0 in c0_3:
        for c1 in c1_3:
            M = [[c0[0], c1[0]], [c0[1], c1[1]]]
            check_matrix_all_tau(s, 3, (2, 2), (2, 1), M, [1, 2, 3], stats, False)

    # p = 5: ALL raw 2x2 matrices for (1,1)<-(1,1) and canonical pairs for (1,2)<-(2,1)
    cols5_11 = valid_columns(5, (1, 1), 1)
    for c0 in cols5_11:
        for c1 in cols5_11:
            M = [[c0[0], c1[0]], [c0[1], c1[1]]]
            check_matrix_all_tau(s, 5, (1, 1), (1, 1), M, [1, 2], stats, False)

    c0_5 = canonical_cyclic_columns(5, (1, 2), 2)
    c1_5 = canonical_cyclic_columns(5, (1, 2), 1)
    for c0 in c0_5:
        for c1 in c1_5:
            M = [[c0[0], c1[0]], [c0[1], c1[1]]]
            check_matrix_all_tau(s, 5, (1, 2), (2, 1), M, [1, 2, 3], stats, False)


# ---------------------------------------------------------------------------
# Suite 3: Multi-place coupled systems (3-place & 4-component, p=2,3,5)
# ---------------------------------------------------------------------------

def run_suite_3_multiplace(stats: Stats) -> None:
    s = "S3_multiplace"
    # p = 2: 3 places including a real-place Z/2 factor: B0 = Z/2 (+) Z/4 (+) Z/8
    for a_exp in (2, 3):
        for col in valid_columns(2, (1, 2, 3), a_exp):
            M = [[col[0]], [col[1]], [col[2]]]
            check_matrix_all_tau(s, 2, (1, 2, 3), (a_exp,), M, [1, 2, 3, 4], stats, True)

    cols_a2 = valid_columns(2, (1, 2, 3), 2)
    cols_a1 = valid_columns(2, (1, 2, 3), 1)
    for c0 in cols_a2:
        for c1 in cols_a1:
            M = [[c0[0], c1[0]], [c0[1], c1[1]], [c0[2], c1[2]]]
            check_matrix_all_tau(s, 2, (1, 2, 3), (2, 1), M, [1, 2, 3, 4], stats, False)

    # p = 2: B0 = (Z/4)^3, A0 = Z/4 (ALL 64 raw 3x1 maps)
    for col in valid_columns(2, (2, 2, 2), 2):
        M = [[col[0]], [col[1]], [col[2]]]
        check_matrix_all_tau(s, 2, (2, 2, 2), (2,), M, [1, 2, 3], stats, True)

    # p = 2: 4-component non-cyclic local places B0 = (Z/2 (+) Z/4) (+) (Z/2 (+) Z/4)
    c4_a2 = canonical_cyclic_columns(2, (1, 2, 1, 2), 2)
    c4_a1 = canonical_cyclic_columns(2, (1, 2, 1, 2), 1)
    for col in c4_a2:
        M = [[col[0]], [col[1]], [col[2]], [col[3]]]
        check_matrix_all_tau(s, 2, (1, 2, 1, 2), (2,), M, [1, 2, 3], stats, True)
    for c0 in c4_a2[::3]:
        for c1 in c4_a1[::2]:
            M = [[c0[0], c1[0]], [c0[1], c1[1]], [c0[2], c1[2]], [c0[3], c1[3]]]
            check_matrix_all_tau(s, 2, (1, 2, 1, 2), (2, 1), M, [1, 2, 3], stats, False)

    # p = 3: 3 places B0 = Z/3 (+) Z/3 (+) Z/9 (ALL 3x1 for Z/9; ALL canonical 3x2 for (Z/3)^2)
    for col in valid_columns(3, (1, 1, 2), 2):
        M = [[col[0]], [col[1]], [col[2]]]
        check_matrix_all_tau(s, 3, (1, 1, 2), (2,), M, [1, 2, 3], stats, True)

    c3_a1 = canonical_cyclic_columns(3, (1, 1, 2), 1)
    for idx0, c0 in enumerate(c3_a1):
        for c1 in c3_a1[idx0:]:
            M = [[c0[0], c1[0]], [c0[1], c1[1]], [c0[2], c1[2]]]
            check_matrix_all_tau(s, 3, (1, 1, 2), (1, 1), M, [1, 2, 3], stats, False)

    # p = 5: 3 places B0 = (Z/5)^3 (ALL 3x1 for Z/5; ALL canonical 3x2 for (Z/5)^2)
    for col in valid_columns(5, (1, 1, 1), 1):
        M = [[col[0]], [col[1]], [col[2]]]
        check_matrix_all_tau(s, 5, (1, 1, 1), (1,), M, [1, 2], stats, False)

    c5_a1 = canonical_cyclic_columns(5, (1, 1, 1), 1)
    for idx0, c0 in enumerate(c5_a1):
        for c1 in c5_a1[idx0:]:
            M = [[c0[0], c1[0]], [c0[1], c1[1]], [c0[2], c1[2]]]
            check_matrix_all_tau(s, 5, (1, 1, 1), (1, 1), M, [1, 2], stats, False)

    # p = 5: 3 places unequal exponents B0 = Z/5 (+) Z/5 (+) Z/25, ALL canonical 3x1 for A0 = Z/5
    for col in canonical_cyclic_columns(5, (1, 1, 2), 1):
        M = [[col[0]], [col[1]], [col[2]]]
        check_matrix_all_tau(s, 5, (1, 1, 2), (1,), M, [1, 2, 3], stats, False)


# ---------------------------------------------------------------------------
# Suite 4: High-exponent non-diagonal families (p^4, p^5), p=2,3,5,7,
#          Finite.md line 28 examples & A0=0 local-max reduction check
# ---------------------------------------------------------------------------

def run_suite_4_high_exponents(stats: Stats) -> None:
    s = "S4_high_exp"
    suite_cnt = 0

    # 1. Exact Finite.md line 28 examples for p = 2, 3, 5, 7
    for p in (2, 3, 5, 7):
        snf_ex1 = QuotientSNF(p, (4,), (1,), [[0]])
        bf_ex1 = BruteForceOracle(p, (4,), (1,), [[0]])
        assert snf_ex1.formula_n_min((p,), 2) == 5
        assert 2 + bf_ex1.min_delay_with_persistence((p,), 2) == 5
        assert bf_ex1.literal_scan_has_lift((p,), 2, 3)
        assert not bf_ex1.literal_scan_has_lift((p,), 2, 2)
        snf_ex1.construct_global_correction((p,), 2, 3)
        stats.cases_checked += 1
        stats.cases_by_prime[p] += 1
        stats.literal_scan_checks += 2
        stats.constructive_checks += 1
        stats.assertions_passed += 5
        suite_cnt += 1

        snf_ex2 = QuotientSNF(p, (4, 4), (4,), [[1], [1]])
        bf_ex2 = BruteForceOracle(p, (4, 4), (4,), [[1], [1]])
        for x in (0, 1, p, p ** 2, p ** 3, p + 1, p ** 2 + p + 1):
            tau = (x % (p ** 4), x % (p ** 4))
            assert snf_ex2.formula_n_min(tau, 2) == 2
            assert 2 + bf_ex2.min_delay_with_persistence(tau, 2) == 2
            snf_ex2.construct_global_correction(tau, 2, 0)
            stats.cases_checked += 1
            stats.cases_by_prime[p] += 1
            stats.constructive_checks += 1
            stats.assertions_passed += 4
            suite_cnt += 1

    # 2. A0 = 0 reduction check (Finite.md lines 32 & 40): overall delay == max_v local delay
    for p in (2, 3, 5):
        b_exps = (1, 2, 3) if p == 2 else (1, 2, 2)
        M_empty = [[] for _ in b_exps]
        snf_0 = QuotientSNF(p, b_exps, (), M_empty)
        bf_0 = BruteForceOracle(p, b_exps, (), M_empty)
        b_mods = tuple(p ** b for b in b_exps)
        for tau in product(*(range(m) for m in b_mods)):
            for j in range(1, max(b_exps) + 2):
                d_snf = snf_0.formula_delay(tau, j)
                d_bf = bf_0.min_delay_with_persistence(tau, j)
                d_loc = naive_no_global_torsion_delay(p, b_exps, tau, j)
                assert d_snf == d_bf == d_loc
                stats.a0_zero_cases += 1
                stats.cases_checked += 1
                stats.cases_by_prime[p] += 1
                stats.assertions_passed += 2
                suite_cnt += 1

    # 3. High-exponent non-diagonal coupled systems (up to p^4, p^5) for p = 2, 3, 5, 7
    high_systems = [
        (2, (4, 4), (4,), [[1], [3]], [1, 2, 3, 4, 5]),
        (3, (4, 4), (4,), [[1], [2]], [1, 2, 3, 4, 5]),
        (5, (4, 4), (4,), [[2], [3]], [1, 2, 3, 4, 5]),
        (7, (3, 3), (3,), [[2], [5]], [1, 2, 3, 4]),
        (2, (4, 4), (4,), [[2], [4]], [1, 2, 3, 4, 5]),
        (3, (4, 4), (4,), [[3], [9]], [1, 2, 3, 4, 5]),
        (5, (4, 4), (4,), [[5], [25]], [1, 2, 3, 4, 5]),
        (7, (3, 3), (3,), [[7], [49]], [1, 2, 3, 4]),
        (2, (3, 5), (4,), [[1], [2]], [1, 2, 3, 4, 5, 6]),
        (2, (3, 5), (4,), [[2], [6]], [1, 2, 3, 4, 5, 6]),
        (3, (2, 4), (3,), [[1], [3]], [1, 2, 3, 4, 5]),
        (3, (3, 4), (4,), [[3], [6]], [1, 2, 3, 4, 5]),
        (5, (2, 4), (3,), [[1], [5]], [1, 2, 3, 4, 5]),
        (2, (4, 4), (4, 2), [[1, 4], [2, 12]], [1, 2, 3, 4, 5]),
        (2, (3, 5), (3, 2), [[1, 4], [4, 8]], [1, 2, 3, 4, 5]),
        (3, (3, 4), (3, 2), [[1, 3], [3, 18]], [1, 2, 3, 4, 5]),
        (5, (3, 3), (3, 1), [[1, 25], [5, 50]], [1, 2, 3, 4]),
        (2, (1, 3, 4), (3, 2), [[1, 0], [2, 4], [4, 4]], [1, 2, 3, 4, 5]),
        (2, (3, 3, 3), (3, 3), [[1, 0], [0, 1], [1, 2]], [1, 2, 3, 4]),
        (3, (3, 3, 3), (3, 3), [[1, 0], [0, 1], [1, 2]], [1, 2, 3, 4]),
        (3, (2, 3, 4), (3, 2), [[1, 0], [3, 3], [6, 18]], [1, 2, 3, 4, 5]),
        (5, (2, 3, 3), (2, 2), [[1, 0], [5, 5], [10, 15]], [1, 2, 3, 4]),
        (7, (2, 2, 3), (2, 1), [[1, 7], [2, 14], [7, 49]], [1, 2, 3, 4]),
        (2, (3, 3, 4), (3, 2, 2), [[1, 2, 0], [2, 4, 2], [4, 0, 8]], [1, 2, 3, 4, 5]),
        (3, (2, 3, 3), (2, 2, 1), [[1, 3, 0], [3, 6, 9], [6, 3, 18]], [1, 2, 3, 4]),
    ]
    for p, b_exps, a_exps, M, j_vals in high_systems:
        snf = QuotientSNF(p, b_exps, a_exps, M)
        bf = BruteForceOracle(p, b_exps, a_exps, M)
        stats.record_matrix(snf, bf, M)

        b_mods = tuple(p ** b for b in b_exps)
        coord_vals = []
        for b in b_exps:
            vals = {0}
            for e in range(b):
                pe = p ** e
                vals.add(pe)
                if p > 2:
                    vals.add((2 * pe) % (p ** b))
                vals.add((-pe) % (p ** b))
            if b >= 2:
                vals.add((1 + p) % (p ** b))
            coord_vals.append(sorted(vals))
        tau_set = set(product(*coord_vals))
        for k in range(len(a_exps)):
            col_vec = tuple(M[i][k] % b_mods[i] for i in range(len(b_exps)))
            tau_set.add(col_vec)
            tau_set.add(
                tuple((col_vec[i] + (p if i == 0 else 0)) % b_mods[i] for i in range(len(b_exps)))
            )
            tau_set.add(
                tuple((col_vec[i] + (1 if i == 0 else 0)) % b_mods[i] for i in range(len(b_exps)))
            )

        for tau in sorted(tau_set):
            for j in j_vals:
                d_snf = snf.formula_delay(tau, j)
                d_bf = bf.min_delay_with_persistence(tau, j)
                assert d_snf == d_bf, (
                    f"HIGH MISMATCH p={p} b={b_exps} a={a_exps} M={M} tau={tau} j={j}: "
                    f"snf={d_snf} bf={d_bf}"
                )
                assert (d_snf == 0) == snf.theta_is_zero(tau, j)
                assert d_snf <= snf.expord_Q
                snf.construct_global_correction(tau, j, d_snf)
                stats.cases_checked += 1
                stats.cases_by_prime[p] += 1
                stats.constructive_checks += 1
                suite_cnt += 1
                stats.assertions_passed += 3 + len(b_exps)

                d_naive = naive_no_global_torsion_delay(p, b_exps, tau, j)
                if d_snf < d_naive:
                    stats.cancellation_cases += 1
                    if d_snf == 0:
                        stats.full_cancellation_cases += 1
                    else:
                        stats.partial_cancellation_cases += 1
    stats.cases_by_suite[s] = stats.cases_by_suite.get(s, 0) + suite_cnt


# ---------------------------------------------------------------------------
# Suite 5: Full mixed-module A = Z^{r_A} (+) A0 -> B = Z^{r_B} (+) B0 tests
#          (choice-invariance of alpha, y and Fraction rational lift check)
# ---------------------------------------------------------------------------

def run_suite_5_full_mixed_modules(stats: Stats) -> None:
    """Verify Finite.md lines 5-26 on full mixed modules with nonzero free ranks."""
    mixed_cases = [
        (
            2, 2, 2, (3, 3), (3,),
            [[4, 2], [0, 1]],
            [[1, 3], [5, 2]],
            [[1], [5]],
            (1, 0), 2,
        ),
        (
            3, 2, 3, (3, 3, 3), (3, 2),
            [[9, 3], [27, 1], [18, 6]],
            [[1, 0], [2, 1], [4, 2]],
            [[1, 0], [0, 3], [1, 6]],
            (1, 0), 2,
        ),
        (
            5, 2, 2, (3, 3), (3,),
            [[25, 5], [50, 1]],
            [[1, 0], [0, 1]],
            [[5], [25]],
            (1, 0), 2,
        ),
        (
            2, 1, 3, (1, 3, 4), (3, 2),
            [[8], [16], [24]],
            [[1], [2], [4]],
            [[1, 0], [2, 4], [4, 4]],
            (1,), 3,
        ),
    ]

    for p, r_A, r_B, b_exps, a_exps, F_ff, F_tf, F_tt, z0, j in mixed_cases:
        assert any(c % p != 0 for c in z0), "z0 must be primitive"
        fz_free = mat_vec(F_ff, z0)
        pj = p ** j
        w0 = []
        for val in fz_free:
            frac = Fraction(val, pj)
            assert frac.denominator == 1, f"F_ff*z0 not divisible by p^j: {frac}"
            w0.append(frac.numerator)

        b_mods = tuple(p ** b for b in b_exps)
        a_mods = tuple(p ** a for a in a_exps)
        snf = QuotientSNF(p, b_exps, a_exps, F_tt)
        bf = BruteForceOracle(p, b_exps, a_exps, F_tt)

        a_choices = [(0,) * len(a_exps)]
        for k in range(len(a_exps)):
            e_k = tuple(1 if t == k else 0 for t in range(len(a_exps)))
            a_choices.append(e_k)
            a_choices.append(tuple((p * x) % a_mods[t] for t, x in enumerate(e_k)))
        b_choices = [(0,) * len(b_exps)]
        for i in range(len(b_exps)):
            e_i = tuple(1 if t == i else 0 for t in range(len(b_exps)))
            b_choices.append(e_i)

        expected_n_min = None
        for a_lift in a_choices:
            for b_lift in b_choices:
                f_alpha_free = fz_free
                f_alpha_tors = tuple(
                    (
                        sum(F_tf[i][t] * z0[t] for t in range(r_A))
                        + sum(F_tt[i][k] * a_lift[k] for k in range(len(a_exps)))
                    )
                    % b_mods[i]
                    for i in range(len(b_exps))
                )
                for i in range(r_B):
                    assert f_alpha_free[i] - pj * w0[i] == 0
                tau = tuple(
                    (f_alpha_tors[i] - pj * b_lift[i]) % b_mods[i]
                    for i in range(len(b_exps))
                )

                n_snf = snf.formula_n_min(tau, j)
                n_bf = j + bf.min_delay_with_persistence(tau, j)
                assert n_snf == n_bf
                if expected_n_min is None:
                    expected_n_min = n_snf
                else:
                    assert n_snf == expected_n_min, "n_min depended on choice of alpha or y!"

                r_min = n_snf - j
                a_corr = snf.construct_global_correction(tau, j, r_min)
                u_free = [p ** r_min * c for c in z0]
                u_tors = tuple(
                    (p ** r_min * a_lift[k] + a_corr[k]) % a_mods[k]
                    for k in range(len(a_exps))
                )
                for t in range(r_A):
                    assert Fraction(u_free[t], p ** n_snf) == Fraction(z0[t], pj)
                fu_free = mat_vec(F_ff, u_free)
                for i in range(r_B):
                    assert fu_free[i] % (p ** n_snf) == 0
                for i in range(len(b_exps)):
                    fu_ti = (
                        sum(F_tf[i][t] * u_free[t] for t in range(r_A))
                        + sum(F_tt[i][k] * u_tors[k] for k in range(len(a_exps)))
                    ) % b_mods[i]
                    assert fu_ti % gcd(b_mods[i], p ** n_snf) == 0

                if r_min > 0:
                    assert not bf.literal_scan_has_lift(tau, j, r_min - 1)
                    stats.literal_scan_checks += 1

                stats.mixed_module_cases += 1
                stats.assertions_passed += 4 + r_A + 2 * r_B + len(b_exps)


# ---------------------------------------------------------------------------

# ---------------------------------------------------------------------------

def run_witnesses_and_negative_controls(stats: Stats) -> list[dict[str, object]]:
    """Exhibit concrete witnesses and assert all 5 negative controls FAIL."""
    records: list[dict[str, object]] = []

    # W1: Weighted non-diagonal FULL global cancellation (p=3, M=[[1],[2]], tau=(1,2), j=2)
    w1_M = [[1], [2]]
    w1_snf = QuotientSNF(3, (4, 4), (4,), w1_M)
    w1_bf = BruteForceOracle(3, (4, 4), (4,), w1_M)
    d_true = w1_bf.min_delay_with_persistence((1, 2), 2)
    d_snf = w1_snf.formula_delay((1, 2), 2)
    assert d_true == d_snf == 0
    assert w1_bf.literal_scan_has_lift((1, 2), 2, 0)
    a_corr_w1 = w1_snf.construct_global_correction((1, 2), 2, 0)
    d_mut_no_a0 = naive_no_global_torsion_delay(3, (4, 4), (1, 2), 2)
    d_mut_diag = naive_diagonal_diff_delay(3, (4, 4), (1, 2), 2)
    d_mut_donly = naive_diagonal_entries_only_delay(3, (4, 4), (4,), w1_M, (1, 2), 2)
    assert d_mut_no_a0 == 4 and d_mut_no_a0 != d_true, "NEG-CTRL 1a must fail on W1"
    assert d_mut_diag == 4 and d_mut_diag != d_true, "NEG-CTRL 2a must fail on W1"
    assert d_mut_donly == 4 and d_mut_donly != d_true, "NEG-CTRL 5a must fail on W1"
    records.append({
        "id": "W1",
        "desc": "Weighted non-diag full cancellation: p=3, B0=(Z/81)^2, A0=Z/81, M=[[1],[2]], tau=(1,2), j=2",
        "true_n_min": 2 + d_true,
        "snf_n_min": 2 + d_snf,
        "a_corr": a_corr_w1,
        "failed_mutants": f"no_A0={2+d_mut_no_a0}, diag_diff={2+d_mut_diag}, diag_entries={2+d_mut_donly}",
    })

    # W2: Diagonal-diff FALSE cancellation (underestimate) on non-diagonal M=[[1],[2]], tau=(1,1)
    d_true = w1_bf.min_delay_with_persistence((1, 1), 2)
    d_snf = w1_snf.formula_delay((1, 1), 2)
    assert d_true == d_snf == 4
    assert not w1_bf.literal_scan_has_lift((1, 1), 2, 3)
    assert w1_bf.literal_scan_has_lift((1, 1), 2, 4)
    a_corr_w2 = w1_snf.construct_global_correction((1, 1), 2, 4)
    d_mut_diag2 = naive_diagonal_diff_delay(3, (4, 4), (1, 1), 2)
    d_mut_local2 = naive_independent_local_delay(3, (4, 4), (4,), w1_M, (1, 1), 2)
    assert d_mut_diag2 == 0 and d_mut_diag2 != d_true, "NEG-CTRL 2b must fail on W2"
    assert d_mut_local2 == 0 and d_mut_local2 != d_true, "NEG-CTRL 3a must fail on W2"
    records.append({
        "id": "W2",
        "desc": "Weighted non-diag anti-diagonal error: p=3, B0=(Z/81)^2, A0=Z/81, M=[[1],[2]], tau=(1,1), j=2",
        "true_n_min": 2 + d_true,
        "snf_n_min": 2 + d_snf,
        "a_corr": a_corr_w2,
        "failed_mutants": f"diag_diff={2+d_mut_diag2}, indep_local={2+d_mut_local2}",
    })

    # W3: Non-diagonal p-weighted spillover PARTIAL cancellation on single-place error!
    # p=5, B0=(Z/625)^2, A0=Z/625, M=[[5],[25]], tau=(1,0), j=2 -> true n_min=5 (delay=3)
    w3_M = [[5], [25]]
    w3_snf = QuotientSNF(5, (4, 4), (4,), w3_M)
    w3_bf = BruteForceOracle(5, (4, 4), (4,), w3_M)
    assert w3_snf.e_exps == (1, 4)
    d_true = w3_bf.min_delay_with_persistence((1, 0), 2)
    d_snf = w3_snf.formula_delay((1, 0), 2)
    assert d_true == d_snf == 3
    assert not w3_bf.literal_scan_has_lift((1, 0), 2, 2)
    assert w3_bf.literal_scan_has_lift((1, 0), 2, 3)
    a_corr_w3 = w3_snf.construct_global_correction((1, 0), 2, 3)
    d_mut_no_a0_w3 = naive_no_global_torsion_delay(5, (4, 4), (1, 0), 2)
    d_mut_diag_w3 = naive_diagonal_diff_delay(5, (4, 4), (1, 0), 2)
    d_mut_local_w3 = naive_independent_local_delay(5, (4, 4), (4,), w3_M, (1, 0), 2)
    d_mut_donly_w3 = naive_diagonal_entries_only_delay(5, (4, 4), (4,), w3_M, (1, 0), 2)
    assert d_mut_no_a0_w3 == 4 and d_mut_no_a0_w3 != d_true, "NEG-CTRL 1b must fail on W3"
    assert d_mut_diag_w3 == 4 and d_mut_diag_w3 != d_true, "NEG-CTRL 2c must fail on W3"
    assert d_mut_local_w3 == 1 and d_mut_local_w3 != d_true, "NEG-CTRL 3b must fail on W3"
    assert d_mut_donly_w3 == 1 and d_mut_donly_w3 != d_true, "NEG-CTRL 5b must fail on W3"
    records.append({
        "id": "W3",
        "desc": "Single-place spillover partial cancellation: p=5, B0=(Z/625)^2, A0=Z/625, M=[[5],[25]], tau=(1,0), j=2",
        "true_n_min": 2 + d_true,
        "snf_n_min": 2 + d_snf,
        "a_corr": a_corr_w3,
        "failed_mutants": (
            f"no_A0={2+d_mut_no_a0_w3}, diag_diff={2+d_mut_diag_w3}, "
            f"indep_local={2+d_mut_local_w3}, diag_entries={2+d_mut_donly_w3}"
        ),
    })

    # W4: 3-place p=2 real+finite rank-2 full cancellation
    w4_M = [[1, 0], [2, 4], [4, 4]]
    w4_snf = QuotientSNF(2, (1, 3, 4), (3, 2), w4_M)
    w4_bf = BruteForceOracle(2, (1, 3, 4), (3, 2), w4_M)
    d_true = w4_bf.min_delay_with_persistence((1, 6, 0), 2)
    d_snf = w4_snf.formula_delay((1, 6, 0), 2)
    assert d_true == d_snf == 0
    assert w4_bf.literal_scan_has_lift((1, 6, 0), 2, 0)
    a_corr_w4 = w4_snf.construct_global_correction((1, 6, 0), 2, 0)
    d_mut_no_a0_w4 = naive_no_global_torsion_delay(2, (1, 3, 4), (1, 6, 0), 2)
    d_mut_donly_w4 = naive_diagonal_entries_only_delay(2, (1, 3, 4), (3, 2), w4_M, (1, 6, 0), 2)
    assert d_mut_no_a0_w4 == 2 and d_mut_no_a0_w4 != d_true, "NEG-CTRL 1c must fail on W4"
    assert d_mut_donly_w4 == 1 and d_mut_donly_w4 != d_true, "NEG-CTRL 5c must fail on W4"
    records.append({
        "id": "W4",
        "desc": "3-place p=2 real+finite rank-2 full cancellation: B0=Z/2+Z/8+Z/16, A0=Z/8+Z/4, tau=(1,6,0), j=2",
        "true_n_min": 2 + d_true,
        "snf_n_min": 2 + d_snf,
        "a_corr": a_corr_w4,
        "failed_mutants": f"no_A0={2+d_mut_no_a0_w4}, diag_entries={2+d_mut_donly_w4}",
    })

    # W5: 3-place coupled rank-2 system at p=3 (M=[[1,0],[0,1],[1,2]])
    w5_M = [[1, 0], [0, 1], [1, 2]]
    w5_snf = QuotientSNF(3, (3, 3, 3), (3, 3), w5_M)
    w5_bf = BruteForceOracle(3, (3, 3, 3), (3, 3), w5_M)
    assert w5_snf.nontrivial_exps == (3,)
    d_5a = w5_bf.min_delay_with_persistence((1, 1, 1), 2)
    assert d_5a == w5_snf.formula_delay((1, 1, 1), 2) == 3
    a_corr_5a = w5_snf.construct_global_correction((1, 1, 1), 2, 3)
    d_mut_local_5a = naive_independent_local_delay(3, (3, 3, 3), (3, 3), w5_M, (1, 1, 1), 2)
    assert d_mut_local_5a == 0 and d_mut_local_5a != d_5a, "NEG-CTRL 3c must fail on W5a"
    records.append({
        "id": "W5a",
        "desc": "3-place rank-2 coupling defeats indep local lifts: p=3, B0=(Z/27)^3, A0=(Z/27)^2, tau=(1,1,1), j=2",
        "true_n_min": 2 + d_5a,
        "snf_n_min": 2 + d_5a,
        "a_corr": a_corr_5a,
        "failed_mutants": f"indep_local={2+d_mut_local_5a}",
    })

    d_5b = w5_bf.min_delay_with_persistence((1, 1, 3), 2)
    assert d_5b == w5_snf.formula_delay((1, 1, 3), 2) == 0
    a_corr_5b = w5_snf.construct_global_correction((1, 1, 3), 2, 0)
    d_mut_no_a0_5b = naive_no_global_torsion_delay(3, (3, 3, 3), (1, 1, 3), 2)
    d_mut_donly_5b = naive_diagonal_entries_only_delay(3, (3, 3, 3), (3, 3), w5_M, (1, 1, 3), 2)
    assert d_mut_no_a0_5b == 3 and d_mut_no_a0_5b != d_5b, "NEG-CTRL 1d must fail on W5b"
    assert d_mut_donly_5b == 2 and d_mut_donly_5b != d_5b, "NEG-CTRL 5d must fail on W5b"
    records.append({
        "id": "W5b",
        "desc": "3-place rank-2 coupled full cancellation: p=3, B0=(Z/27)^3, A0=(Z/27)^2, tau=(1,1,3), j=2",
        "true_n_min": 2 + d_5b,
        "snf_n_min": 2 + d_5b,
        "a_corr": a_corr_5b,
        "failed_mutants": f"no_A0={2+d_mut_no_a0_5b}, diag_entries={2+d_mut_donly_5b}",
    })

    # W6: Truncation guard v_i < j negative control (p=2, M=[[1],[3]], tau=(4,0), j=2)
    w6_snf = QuotientSNF(2, (4, 4), (4,), [[1], [3]])
    w6_bf = BruteForceOracle(2, (4, 4), (4,), [[1], [3]])
    d_6 = w6_bf.min_delay_with_persistence((4, 0), 2)
    assert d_6 == w6_snf.formula_delay((4, 0), 2) == 0
    assert w6_bf.literal_scan_has_lift((4, 0), 2, 0)
    a_corr_6 = w6_snf.construct_global_correction((4, 0), 2, 0)
    d_mut_untrunc = naive_untruncated_snf_delay(w6_snf, (4, 0), 2)
    assert d_mut_untrunc == 2 and d_mut_untrunc != d_6, "NEG-CTRL 4 must fail on W6"
    records.append({
        "id": "W6",
        "desc": "Truncation v_i < j guard witness: p=2, B0=(Z/16)^2, A0=Z/16, M=[[1],[3]], tau=(4,0), j=2",
        "true_n_min": 2 + d_6,
        "snf_n_min": 2 + d_6,
        "a_corr": a_corr_6,
        "failed_mutants": f"untruncated_snf={2+d_mut_untrunc}",
    })

    stats.literal_scan_checks += 7
    stats.assertions_passed += 37
    return records


def main() -> None:
    stats = Stats()
    run_suite_1_2x1(stats)
    run_suite_2_2x2(stats)
    run_suite_3_multiplace(stats)
    run_suite_4_high_exponents(stats)
    run_suite_5_full_mixed_modules(stats)
    witnesses = run_witnesses_and_negative_controls(stats)

    assert stats.cases_checked > 0
    assert stats.nondiag_matrices > 0
    assert stats.q_trivial_matrices > 0
    assert stats.q_cyclic_matrices > 0
    assert stats.q_noncyclic_matrices > 0
    assert stats.noninjective_matrices > 0
    assert stats.injective_matrices > 0
    assert stats.cancellation_cases > 0
    assert stats.partial_cancellation_cases > 0
    assert stats.full_cancellation_cases > 0
    assert stats.coset_oracle_cases > 0
    assert stats.mixed_module_cases > 0
    assert stats.a0_zero_cases > 0

    print("Torsion VERDICT: passed (0 mismatches)")
    print(
        f"matrices_checked={stats.matrices_checked} nondiag_matrices={stats.nondiag_matrices} "
        f"(Q_trivial={stats.q_trivial_matrices}, Q_cyclic={stats.q_cyclic_matrices}, "
        f"Q_noncyclic={stats.q_noncyclic_matrices}; "
        f"ker_zero={stats.injective_matrices}, ker_nonzero={stats.noninjective_matrices})"
    )
    print(
        f"total_cases={stats.cases_checked} by_prime={stats.cases_by_prime} "
        f"by_suite={stats.cases_by_suite}"
    )
    print(
        f"coset_oracle_cases={stats.coset_oracle_cases} "
        f"constructive_corrections_verified={stats.constructive_checks} "
        f"mixed_module_cases={stats.mixed_module_cases} "
        f"a0_zero_cases={stats.a0_zero_cases} "
        f"literal_scans={stats.literal_scan_checks}"
    )
    print(
        f"global_cancellation_cases={stats.cancellation_cases} "
        f"(full={stats.full_cancellation_cases}, partial={stats.partial_cancellation_cases})"
    )
    print(f"assertions_passed={stats.assertions_passed}")
    print("negative_controls_failed_as_expected=5 (no_A0, diag_diff, indep_local, untruncated_snf, diag_entries)")
    print("witnesses_and_negative_controls:")
    for rec in witnesses:
        print(
            f"  {rec['id']}: true_n_min={rec['true_n_min']} snf_n_min={rec['snf_n_min']} "
            f"a_corr={rec['a_corr']} | failed_mutants: {rec['failed_mutants']} | {rec['desc']}"
        )


if __name__ == "__main__":
    main()
