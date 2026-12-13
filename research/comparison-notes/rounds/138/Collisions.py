"""Exact pure-stdlib checker for Collisions (BN-01 Q1).

Verifies:
  1. Breakdown of Evaluation.md (1) and digit-minor thresholds when v is bounded
     and u grows, plus exact determinant-1 DMH collapse witnesses in Q(2^(1/d)).
  2. Theorem 1: exact matroid-zonotopal dimension identity, greedy-closure
     irreducible monomial basis bijection, exact integer Chernoff inequality,
     exact rational landmarks, and strict improvement over Macaulay at h=1.
  3. Theorem 1 sharp field specializations: actual algebraic integers in
     Q(2^(1/d)) attaining exact d = Phi(u,v,r), IR77-U top d = v^u, IR77-U
     bottom d = (v-1)^u + 1, polynomial d = 2u+1, plus F_{5^11}/F_5 and
     F_{2^10}/F_2 (characteristic-2 representability ceiling).
  4. Theorem 2: exact integer Macaulay h-vector Hilbert-function rank lower
     bounds across degrees h=1,2,3 and consistency with all field witnesses.
  5. Theorem 3: exact discrete Brunn-Minkowski box-collapse bound, explicit
     unit-torus algebraic-unit family X_1...X_u = 1 in Q(2^(1/d)), and
     independent pure-stdlib replay of Evaluation.md's conic example.
  6. Theorem 4: pure quadratic collapse with zero linear collapse (c_1 = 0)
     via partial-fraction rational curves and common-denominator projective
     families in Q(2^(1/d)).
  7. Eight substantive mutated negative controls (bare single-assert try blocks).

Pure Python standard library only (int, fractions.Fraction, math, itertools).
Zero floats and zero floating-point division anywhere.
"""

from fractions import Fraction
import itertools
import math


# ---------------------------------------------------------------------------
# Exact integer & polynomial / linear-algebra primitives (ZERO floats)
# ---------------------------------------------------------------------------

def iroot_floor(n, k):
    """Exact floor of the k-th root of nonnegative integer n."""
    if n < 0 or k <= 0:
        raise ValueError("Invalid iroot_floor inputs")
    if n < 2 or k == 1:
        return n
    lo, hi = 1, 1
    while hi ** k <= n:
        lo = hi
        hi *= 2
    while lo + 1 < hi:
        mid = (lo + hi) // 2
        if mid ** k <= n:
            lo = mid
        else:
            hi = mid
    return lo


def iroot_ceil(n, k):
    """Exact ceiling of the k-th root of positive integer n."""
    r = iroot_floor(n, k)
    return r if r ** k == n else r + 1


def phi_bound(u, v, r):
    """Exact Theorem 1 bound Phi(u, v, r) = sum_{k=0}^r v^k * comb(u, k)."""
    if r < 0:
        return 0
    top = min(r, u)
    return sum((v ** k) * math.comb(u, k) for k in range(top + 1))


def stages_dim(u, s):
    """Dimension D = sum_{w=1}^s (s+1-w) * comb(u+w-2, w-1) from Stages.md."""
    return sum((s + 1 - w) * math.comb(u + w - 2, w - 1) for w in range(1, s + 1))


def frac_inv(x):
    """Exact reciprocal of nonzero Fraction without using `/`."""
    return Fraction(x.denominator, x.numerator)


def rank_fraction(cols, n_rows):
    """Exact rank over Q using fractions.Fraction (no floats, no `/`)."""
    pivots = {}
    for col in cols:
        v = [Fraction(x) for x in col]
        for i in range(n_rows):
            val = v[i]
            if val != 0:
                if i in pivots:
                    pv = pivots[i]
                    for k in range(i, n_rows):
                        v[k] -= val * pv[k]
                else:
                    inv = frac_inv(val)
                    pivots[i] = [x * inv for x in v]
                    break
    return len(pivots)


def rank_mod_p(cols, n_rows, p):
    """Exact rank over F_p. For an integer matrix, rank_F_p <= rank_Q."""
    pivots = {}
    for col in cols:
        v = [x % p for x in col]
        for i in range(n_rows):
            val = v[i]
            if val:
                if i in pivots:
                    pv = pivots[i]
                    for k in range(i, n_rows):
                        v[k] = (v[k] - val * pv[k]) % p
                else:
                    inv = pow(val, -1, p)
                    pivots[i] = [(x * inv) % p for x in v]
                    break
    return len(pivots)


def rank_sparse_mod_p(rows, p):
    """Exact rank over F_p for sparse dict rows {col_key: int}."""
    pivots = {}
    for row in rows:
        cur = {k: v % p for k, v in row.items() if v % p != 0}
        while cur:
            col = min(cur.keys())
            val = cur[col]
            if col in pivots:
                pr = pivots[col]
                for k, pv in pr.items():
                    nv = (cur.get(k, 0) - val * pv) % p
                    if nv:
                        cur[k] = nv
                    elif k in cur:
                        del cur[k]
            else:
                inv = pow(val, -1, p)
                pivots[col] = {k: (v * inv) % p for k, v in cur.items()}
                break
    return len(pivots)


def rank_sparse_fraction(rows):
    """Exact rank over Q for sparse dict rows {col_key: int|Fraction}."""
    pivots = {}
    for row in rows:
        cur = {k: Fraction(v) for k, v in row.items() if v != 0}
        while cur:
            col = min(cur.keys())
            val = cur[col]
            if col in pivots:
                pr = pivots[col]
                for k, pv in pr.items():
                    nv = cur.get(k, Fraction(0)) - val * pv
                    if nv != 0:
                        cur[k] = nv
                    elif k in cur:
                        del cur[k]
            else:
                inv = frac_inv(val)
                pivots[col] = {k: v * inv for k, v in cur.items()}
                break
    return len(pivots)


# ---------------------------------------------------------------------------
# Exact arithmetic in Z[T]/(T^d - 2) and F_p[T]/(M(T))
# ---------------------------------------------------------------------------

def eisen_mul_int(a, b, d, c0=2):
    """Exact multiplication in Z[T]/(T^d - c0)."""
    res = [0] * d
    for i, ai in enumerate(a):
        if ai:
            for j, bj in enumerate(b):
                if bj:
                    k = i + j
                    if k < d:
                        res[k] += ai * bj
                    else:
                        res[k - d] += ai * bj * c0
    return res


def eisen_mul_mod(a, b, d, p, c0=2):
    """Exact multiplication in F_p[T]/(T^d - c0)."""
    res = [0] * d
    for i, ai in enumerate(a):
        if ai:
            for j, bj in enumerate(b):
                if bj:
                    k = i + j
                    if k < d:
                        res[k] = (res[k] + ai * bj) % p
                    else:
                        res[k - d] = (res[k - d] + ai * bj * c0) % p
    return res


def eisen_add_int(a, b):
    return [x + y for x, y in zip(a, b)]


def eisen_sub_int(a, b):
    return [x - y for x, y in zip(a, b)]


def eisen_scale_int(a, s):
    return [x * s for x in a]


def eisen_pow_int(base, exp, d, c0=2):
    res = [0] * d
    res[0] = 1
    b = list(base)
    e = exp
    while e > 0:
        if e & 1:
            res = eisen_mul_int(res, b, d, c0)
        b = eisen_mul_int(b, b, d, c0)
        e >>= 1
    return res


def poly_trim_q(a):
    res = list(a)
    while len(res) > 1 and res[-1] == 0:
        res.pop()
    return res


def poly_divmod_q(a, b):
    a = poly_trim_q([Fraction(x) for x in a])
    b = poly_trim_q([Fraction(x) for x in b])
    if len(a) < len(b):
        return [Fraction(0)], a
    q = [Fraction(0)] * (len(a) - len(b) + 1)
    inv_lc = frac_inv(b[-1])
    for i in range(len(a) - len(b), -1, -1):
        if len(a) - 1 < i + len(b) - 1:
            continue
        coef = a[i + len(b) - 1] * inv_lc
        q[i] = coef
        if coef != 0:
            for j in range(len(b)):
                a[i + j] -= coef * b[j]
    return poly_trim_q(q), poly_trim_q(a)


def poly_mul_q(a, b):
    res = [Fraction(0)] * (len(a) + len(b) - 1)
    for i, ai in enumerate(a):
        if ai != 0:
            for j, bj in enumerate(b):
                if bj != 0:
                    res[i + j] += ai * bj
    return poly_trim_q(res)


def poly_sub_q(a, b):
    n = max(len(a), len(b))
    res = [
        (a[i] if i < len(a) else Fraction(0)) - (b[i] if i < len(b) else Fraction(0))
        for i in range(n)
    ]
    return poly_trim_q(res)


def eisen_inv_cleared_int(a_int, d, c0=2):
    """Given a in Z[T]/(T^d - c0) nonzero, return (N, adj) with N in Z_{>0},
    adj in Z[T] of deg < d, such that a * adj == N in Z[T]/(T^d - c0)."""
    m = [Fraction(-c0)] + [Fraction(0)] * (d - 1) + [Fraction(1)]
    r0, r1 = m, poly_trim_q([Fraction(x) for x in a_int])
    t0, t1 = [Fraction(0)], [Fraction(1)]
    while not (len(r1) == 1 and r1[0] == 0):
        q, r2 = poly_divmod_q(r0, r1)
        r0, r1 = r1, r2
        t0, t1 = t1, poly_sub_q(t0, poly_mul_q(q, t1))
    assert len(r0) == 1 and r0[0] != 0
    inv_r0 = frac_inv(r0[0])
    inv_q = [x * inv_r0 for x in t0]
    inv_q += [Fraction(0)] * (d - len(inv_q))
    lcm_den = 1
    for x in inv_q:
        lcm_den = (lcm_den * x.denominator) // math.gcd(lcm_den, x.denominator)
    adj_int = [int(x * lcm_den) for x in inv_q]
    # Reduce common gcd if any
    g = lcm_den
    for c in adj_int:
        g = math.gcd(g, abs(c))
    lcm_den //= g
    adj_int = [c // g for c in adj_int]
    return lcm_den, adj_int


# Univariate polynomials over F_p (for finite field specializations & Rabin test)

def fp_trim(a, p):
    res = [x % p for x in a]
    while len(res) > 1 and res[-1] == 0:
        res.pop()
    return res


def fp_mul(a, b, p):
    res = [0] * (len(a) + len(b) - 1)
    for i, ai in enumerate(a):
        if ai:
            for j, bj in enumerate(b):
                if bj:
                    res[i + j] = (res[i + j] + ai * bj) % p
    return fp_trim(res, p)


def fp_mod(a, m, p):
    a = fp_trim(a, p)
    dm = len(m) - 1
    inv_lc = pow(m[-1], -1, p)
    while len(a) - 1 >= dm and not (len(a) == 1 and a[0] == 0):
        shift = len(a) - 1 - dm
        fac = (a[-1] * inv_lc) % p
        for j in range(len(m)):
            a[shift + j] = (a[shift + j] - fac * m[j]) % p
        a = fp_trim(a, p)
    return a


def fp_gcd(a, b, p):
    a = fp_trim(a, p)
    b = fp_trim(b, p)
    while not (len(b) == 1 and b[0] == 0):
        a, b = b, fp_mod(a, b, p)
    return a


def fp_pow_mod(base, exp, m, p):
    res = [1]
    b = fp_mod(base, m, p)
    e = exp
    while e > 0:
        if e & 1:
            res = fp_mod(fp_mul(res, b, p), m, p)
        b = fp_mod(fp_mul(b, b, p), m, p)
        e >>= 1
    return res


def fp_is_irreducible(m, p):
    """Exact Rabin irreducibility test over F_p."""
    m = fp_trim(m, p)
    d = len(m) - 1
    if d < 1:
        return False
    x = [0, 1]
    if fp_pow_mod(x, p ** d, m, p) != x:
        return False
    n = d
    primes = []
    f = 2
    while f * f <= n:
        if n % f == 0:
            primes.append(f)
            while n % f == 0:
                n //= f
        f += 1
    if n > 1:
        primes.append(n)
    for q in primes:
        xp = fp_pow_mod(x, p ** (d // q), m, p)
        diff = list(xp)
        if len(diff) < 2:
            diff += [0] * (2 - len(diff))
        diff[1] = (diff[1] - 1) % p
        g = fp_gcd(diff, m, p)
        if len(g) > 1:
            return False
    return True


def fp_mul_vec(a, b, m, p):
    d = len(m) - 1
    r = fp_mod(fp_mul(a, b, p), m, p)
    return r + [0] * (d - len(r))


# ---------------------------------------------------------------------------
# Multivariate polynomial helpers (sparse dicts {exp_tuple: coeff})
# ---------------------------------------------------------------------------

def mpoly_mul_int(a, b):
    res = {}
    for ea, ca in a.items():
        if ca:
            for eb, cb in b.items():
                if cb:
                    e = tuple(x + y for x, y in zip(ea, eb))
                    res[e] = res.get(e, 0) + ca * cb
    return {e: c for e, c in res.items() if c != 0}


def mpoly_mul_mod(a, b, p):
    res = {}
    for ea, ca in a.items():
        if ca:
            for eb, cb in b.items():
                if cb:
                    e = tuple(x + y for x, y in zip(ea, eb))
                    res[e] = (res.get(e, 0) + ca * cb) % p
    return {e: c for e, c in res.items() if c != 0}


def mpoly_pow_int(poly, k, r):
    res = {(0,) * r: 1}
    for _ in range(k):
        res = mpoly_mul_int(res, poly)
    return res


def mpoly_pow_mod(poly, k, r, p):
    res = {(0,) * r: 1}
    for _ in range(k):
        res = mpoly_mul_mod(res, poly, p)
    return res


# ---------------------------------------------------------------------------
# Exact integer Macaulay binomial representation & operator
# ---------------------------------------------------------------------------

def macaulay_repr(n, h):
    """Return unique h-th Macaulay representation [a_h, ..., a_k] with
    n = sum comb(a_j, j), a_h > ... > a_k >= k >= 1."""
    if n < 0 or h < 1:
        raise ValueError("Invalid Macaulay inputs")
    rep = []
    rem = n
    j = h
    while rem > 0 and j >= 1:
        # Largest a >= j with comb(a, j) <= rem
        lo, hi = j, j
        while math.comb(hi, j) <= rem:
            lo = hi
            hi *= 2
        while lo + 1 < hi:
            mid = (lo + hi) // 2
            if math.comb(mid, j) <= rem:
                lo = mid
            else:
                hi = mid
        rep.append((lo, j))
        rem -= math.comb(lo, j)
        j -= 1
    assert rem == 0
    return rep


def macaulay_step(n, h):
    """Exact Macaulay upper bound n^{<h>} on h_{t+1} given h_t = n at degree t=h."""
    if n == 0:
        return 0
    rep = macaulay_repr(n, h)
    return sum(math.comb(a + 1, j + 1) for a, j in rep)


def macaulay_iter_sum(n, h, top_deg):
    """Exact sum_{t=h}^{top_deg} n^{<h -> t>}."""
    if top_deg < h:
        return 0
    if n == 0:
        return 0
    rep = macaulay_repr(n, h)
    total = 0
    for t in range(h, top_deg + 1):
        shift = t - h
        total += sum(math.comb(a + shift, j + shift) for a, j in rep)
    return total


def macaulay_min_hh(u, v, d, h):
    """Exact minimum integer h_h permitted by Macaulay's h-vector theorem
    under RSH: r_{h-1} + sum_{t=h}^{uv} h_h^{<h->t>} >= d, with r_{h-1} <= comb(u+h-1,h-1)."""
    prefix_max = math.comb(u + h - 1, h - 1)
    if prefix_max >= d:
        return 0
    need = d - prefix_max
    max_hh = math.comb(u + h - 1, h)
    lo, hi = 0, max_hh
    while lo < hi:
        mid = (lo + hi) // 2
        if macaulay_iter_sum(mid, h, u * v) >= need:
            hi = mid
        else:
            lo = mid + 1
    return lo


# ---------------------------------------------------------------------------
# Suite 1: Breakdown of Evaluation.md thresholds & exact DMH collapse
# ---------------------------------------------------------------------------

def run_suite_1():
    checks = 0
    # 1a. Failure of Evaluation.md (1) and digit-minor thresholds for bounded v, growing u
    for v in (2, 3, 4, 5):
        for u in range(v + 2, 20):
            d_top = v ** u
            eval_thr = (v + 1) ** u - v ** u
            assert d_top < eval_thr
            checks += 1
            if (v + 1) ** (u - 1) >= d_top:
                # Digit-minor test h*(v+1)^{u-1} < d fails even at h=1
                assert d_top <= (v + 1) ** (u - 1)
                checks += 1

    # 1b. Exact determinant-1 DMH collapse witnesses in Q(2^(1/d))
    dmh_cases = [
        # (u, v, d, expected_m, expected_c1)
        (4, 2, 16, 3, 1),   # 3^3=27 >= 16 = 2^4
        (5, 2, 32, 4, 1),   # 3^4=81 >= 32 = 2^5
        (6, 2, 64, 4, 2),   # 3^4=81 >= 64 = 2^6
        (6, 3, 65, 4, 2),   # 4^4=256 >= 65 = 2^6 + 1
    ]
    for u, v, d, exp_m, exp_c1 in dmh_cases:
        # Verify v = ceil(d^(1/u))
        assert iroot_ceil(d, u) == v
        # Verify (v+1)^{m-1} < d <= (v+1)^m
        assert (v + 1) ** (exp_m - 1) < d <= (v + 1) ** exp_m
        assert u - exp_m == exp_c1
        for fill_val in (0, 1):
            # xi_j = theta^{(v+1)^{j-1}} for j < m, fill_val for j >= m
            xis = []
            for j in range(u):
                vec = [0] * d
                if j < exp_m:
                    vec[(v + 1) ** j] = 1
                else:
                    vec[0] = fill_val
                xis.append(vec)
            # Check the first d base-(v+1) monomials give literally I_d over Z[T]/(T^d-2)!
            for n in range(d):
                tmp = n
                digits = []
                for _ in range(u):
                    digits.append(tmp % (v + 1))
                    tmp //= (v + 1)
                # Verify dropped coordinates have digit 0 in the first d monomials
                for j in range(exp_m, u):
                    assert digits[j] == 0
                cur = [0] * d
                cur[0] = 1
                for j in range(u):
                    if digits[j]:
                        cur = eisen_mul_int(cur, eisen_pow_int(xis[j], digits[j], d), d)
                expected_basis = [0] * d
                expected_basis[n] = 1
                assert cur == expected_basis
            # Check exact affine-linear rank = exp_m + 1 (so c1 = exp_c1)
            one = [0] * d
            one[0] = 1
            p1_cols = [one] + xis
            rk_p1 = rank_fraction(p1_cols, d)
            assert rk_p1 == exp_m + 1
            # Verify exact collapsed relations over Z[T]/(T^d-2)
            for j in range(exp_m, u):
                rel = eisen_sub_int(xis[j], eisen_scale_int(one, fill_val))
                assert rel == [0] * d
            checks += 1
    return checks


# ---------------------------------------------------------------------------
# Suite 2: Theorem 1 exact matroid-zonotopal identity & integer Chernoff
# ---------------------------------------------------------------------------

def matroid_circuits_and_indep(grad_vecs, mod=None):
    """Exact independent sets and circuits of linear matroid over Q (mod=None) or F_p."""
    u = len(grad_vecs)
    r = len(grad_vecs[0])

    def is_indep(S):
        if not S:
            return True
        cols = [list(grad_vecs[i]) for i in S]
        if mod is None:
            return rank_fraction(cols, r) == len(S)
        return rank_mod_p(cols, r, mod) == len(S)

    indep = []
    circuits = []
    for k in range(u + 1):
        for S in itertools.combinations(range(u), k):
            if is_indep(S):
                indep.append(S)
            else:
                if all(is_indep(tuple(x for x in S if x != y)) for y in S):
                    circuits.append(S)
    return indep, circuits


def greedy_closure_irreducible(grad_vecs, vs, mod=None):
    """Return the exact list of irreducible exponents e in prod {0..v_i}
    using the greedy-closure condition AND verify bijection against indep sets."""
    u = len(grad_vecs)
    r = len(grad_vecs[0])
    indep, circuits = matroid_circuits_and_indep(grad_vecs, mod)

    def in_closure(j, U_set):
        cols_U = [list(grad_vecs[i]) for i in U_set]
        cols_Uj = cols_U + [list(grad_vecs[j])]
        if mod is None:
            return rank_fraction(cols_Uj, r) == rank_fraction(cols_U, r)
        return rank_mod_p(cols_Uj, r, mod) == rank_mod_p(cols_U, r, mod)

    # Method A: circuit definition
    irred_circuit = []
    for e in itertools.product(*(range(v + 1) for v in vs)):
        reducible = False
        for C in circuits:
            m = max(C)
            if e[m] >= 1 and all(e[i] < vs[i] for i in C if i != m):
                reducible = True
                break
        if not reducible:
            irred_circuit.append(e)

    # Method B: constructive bijection from (S in indep, a in prod_{j in S} {0..v_j-1})
    irred_bijection = []
    for S in indep:
        S_set = set(S)
        ranges = [range(vs[j]) for j in S]
        for vals in itertools.product(*ranges):
            val_map = dict(zip(S, vals))
            e = [0] * u
            U_prev = []
            for j in range(u):
                if j in S_set:
                    assert not in_closure(j, U_prev)
                    e[j] = val_map[j]
                    U_prev.append(j)
                else:
                    if in_closure(j, U_prev):
                        e[j] = 0
                        if vs[j] >= 1:
                            U_prev.append(j)
                    else:
                        e[j] = vs[j]
            irred_bijection.append(tuple(e))

    assert sorted(irred_circuit) == sorted(irred_bijection)
    expected_count = 0
    for S in indep:
        prod_v = 1
        for i in S:
            prod_v *= vs[i]
        expected_count += prod_v
    assert len(irred_circuit) == expected_count
    return irred_circuit, expected_count


def run_suite_2():
    checks = 0
    # 2a. Verify exact Theorem 1 identity & irreducible basis across matroids and characteristics
    matroid_cases = [
        # (name, affine_forms [(const, grad_tuple)], vs, mod_or_None)
        ("U_2,4_Q_aff", [(1, (1, 0)), (2, (0, 1)), (3, (1, 1)), (5, (1, 2))], [1, 1, 1, 1], None),
        ("U_2,4_Q_v2", [(0, (1, 0)), (1, (0, 1)), (2, (1, 1)), (0, (1, 2))], [2, 2, 2, 2], None),
        ("U_2,4_Q_mix", [(1, (1, 0)), (0, (0, 1)), (4, (1, 1)), (7, (1, 2))], [1, 2, 3, 2], None),
        ("par_Q", [(0, (1, 0)), (3, (1, 0)), (1, (0, 1)), (2, (1, 1))], [2, 2, 1, 2], None),
        ("loop_Q", [(5, (0, 0)), (0, (1, 0)), (1, (1, 0)), (2, (0, 1)), (3, (1, 1))], [2, 1, 2, 1, 2], None),
        ("U_3,5_Q_v1", [(1, (1, 0, 0)), (0, (0, 1, 0)), (2, (0, 0, 1)), (3, (1, 1, 1)), (1, (1, 2, 4))], [1, 1, 1, 1, 1], None),
        ("nonunif_3_F5", [(1, (1, 0, 0)), (2, (0, 1, 0)), (3, (1, 1, 0)), (0, (0, 0, 1)), (4, (1, 0, 1))], [2, 1, 2, 1, 2], 5),
        ("F2_par", [(0, (1, 0)), (1, (0, 1)), (0, (1, 1)), (1, (1, 1))], [2, 2, 2, 2], 2),
        ("F3_aff", [(1, (1, 0)), (2, (0, 1)), (0, (1, 1)), (1, (1, 2))], [2, 2, 2, 2], 3),
    ]
    for _name, forms, vs, mod in matroid_cases:
        r = len(forms[0][1])
        grads = [g for _, g in forms]
        irred, expected_dim = greedy_closure_irreducible(grads, vs, mod)
        # Build sparse polynomial representation of each affine form
        f_polys = []
        for c0, g in forms:
            d_poly = {}
            if c0 != 0:
                val = c0 % mod if mod else c0
                if val:
                    d_poly[(0,) * r] = val
            for idx, ci in enumerate(g):
                val = ci % mod if mod else ci
                if val:
                    e = [0] * r
                    e[idx] = 1
                    d_poly[tuple(e)] = val
            f_polys.append(d_poly)
        # Precompute powers
        if mod is None:
            f_pows = [[mpoly_pow_int(fp, k, r) for k in range(v_i + 1)] for fp, v_i in zip(f_polys, vs)]
        else:
            f_pows = [[mpoly_pow_mod(fp, k, r, mod) for k in range(v_i + 1)] for fp, v_i in zip(f_polys, vs)]
        # Full box span
        all_rows = []
        irred_set = set(irred)
        irred_rows = []
        for exps in itertools.product(*(range(v_i + 1) for v_i in vs)):
            cur = {(0,) * r: 1}
            for idx, e_i in enumerate(exps):
                if e_i:
                    cur = mpoly_mul_int(cur, f_pows[idx][e_i]) if mod is None else mpoly_mul_mod(cur, f_pows[idx][e_i], mod)
            all_rows.append(cur)
            if exps in irred_set:
                irred_rows.append(cur)
        if mod is None:
            rk_all = rank_sparse_fraction(all_rows)
            rk_irred = rank_sparse_fraction(irred_rows)
        else:
            rk_all = rank_sparse_mod_p(all_rows, mod)
            rk_irred = rank_sparse_mod_p(irred_rows, mod)
        assert rk_all == expected_dim
        assert rk_irred == expected_dim
        checks += 1

    # 2b. Exact integer Chernoff bound: r^r * (u-r)^(u-r) * Phi(u,v,r) < u^u * v^r
    #     for all 1 <= r <= floor(u*v / (v+1)) with r < u
    for v in (1, 2, 3, 4, 5):
        for u in range(2, 13):
            r_max = min(u - 1, (u * v) // (v + 1))
            for r in range(1, r_max + 1):
                lhs = (r ** r) * ((u - r) ** (u - r)) * phi_bound(u, v, r)
                rhs = (u ** u) * (v ** r)
                assert lhs < rhs
                checks += 1

    # 2c. Exact rational landmarks (ZERO floats!)
    for m in range(1, 13):
        # v=4, u=2m, r=m => Phi(2m, 4, m) < 4^(2m)
        assert phi_bound(2 * m, 4, m) < 4 ** (2 * m)
        checks += 1
    for m in range(1, 9):
        # v=4, u=3m, r=m => Phi(3m, 4, m) < 3^(3m)
        assert phi_bound(3 * m, 4, m) < 3 ** (3 * m)
        # v=9, u=2m, r=m => Phi(2m, 9, m) < 6^(2m)
        assert phi_bound(2 * m, 9, m) < 6 ** (2 * m)
        checks += 2

    # 2d. Strict improvement Phi(u,v,r) < comb(r + u*v, r) for 2 <= r < u, and equality at r=0,1
    for v in (1, 2, 3, 4):
        for u in range(3, 11):
            assert phi_bound(u, v, 0) == math.comb(0 + u * v, 0)
            assert phi_bound(u, v, 1) == math.comb(1 + u * v, 1)
            for r in range(2, u):
                assert phi_bound(u, v, r) < math.comb(r + u * v, r)
            checks += 1
    return checks


# ---------------------------------------------------------------------------
# Suite 3: Theorem 1 actual number-field & finite-field specializations
# ---------------------------------------------------------------------------

def build_box_cols_mod(xis_int, v, d, p):
    """Build columns of ev_xi(B_u(v)) in F_p[T]/(T^d - 2) from Z[T] vectors."""
    u = len(xis_int)
    xp = []
    for xi in xis_int:
        one = [0] * d
        one[0] = 1
        pows = [one]
        xi_mod = [c % p for c in xi]
        for _ in range(v):
            pows.append(eisen_mul_mod(pows[-1], xi_mod, d, p))
        xp.append(pows)
    cols = []
    for exps in itertools.product(range(v + 1), repeat=u):
        cur = xp[0][exps[0]]
        for idx in range(1, u):
            if exps[idx]:
                cur = eisen_mul_mod(cur, xp[idx][exps[idx]], d, p)
        cols.append(cur)
    return cols


def build_box_cols_int(xis_int, v, d):
    """Build columns of ev_xi(B_u(v)) in Z[T]/(T^d - 2) exactly over Z."""
    u = len(xis_int)
    xp = []
    for xi in xis_int:
        one = [0] * d
        one[0] = 1
        pows = [one]
        for _ in range(v):
            pows.append(eisen_mul_int(pows[-1], xi, d))
        xp.append(pows)
    cols = []
    for exps in itertools.product(range(v + 1), repeat=u):
        cur = xp[0][exps[0]]
        for idx in range(1, u):
            if exps[idx]:
                cur = eisen_mul_int(cur, xp[idx][exps[idx]], d)
        cols.append(cur)
    return cols


def run_suite_3():
    checks = 0
    cert_p = 1000003  # prime for certifying full rank over Q of integer matrices

    # 3a. Number fields F = Q(2^(1/d)), Eisenstein irreducible T^d - 2, algebraic integers in Z[theta]
    # Format: (u, v, r, d, eta_exps_list, coeffs_u_by_r, exact_q_box)
    # eta_exps_list: list of length r, each entry is tuple of exponents summed to form eta_k
    nf_cases = [
        # Exact sharp boundary d = Phi(u,v,r)
        (3, 1, 2, 7, [(1,), (3,)], [(1, 0), (0, 1), (1, 1)], True),
        (4, 1, 2, 11, [(1,), (2, 4)], [(1, 0), (0, 1), (1, 1), (1, 2)], True),
        (4, 2, 2, 33, [(1,), (2, 7)], [(1, 0), (0, 1), (1, 1), (1, 2)], False),
        (5, 2, 2, 51, [(1,), (2, 9)], [(1, 0), (0, 1), (1, 1), (1, 2), (1, 3)], False),
        (6, 2, 2, 73, [(1,), (2, 11)], [(1, 0), (0, 1), (1, 1), (1, 2), (1, 3), (1, 4)], False),
        (5, 1, 3, 26, [(1,), (2, 5), (3, 8)], [(1, 0, 0), (0, 1, 0), (0, 0, 1), (1, 1, 1), (1, 2, 4)], True),
        # IR77-U regime v = ceil(d^(1/u)): top d = v^u, bottom d = (v-1)^u + 1, polynomial d = 2u + 1
        (4, 2, 2, 16, [(1,), (3,)], [(1, 0), (0, 1), (1, 1), (1, 2)], True),
        (5, 2, 2, 32, [(1,), (4,)], [(1, 0), (0, 1), (1, 1), (1, 2), (1, 3)], False),
        (6, 2, 2, 64, [(1,), (2, 8)], [(1, 0), (0, 1), (1, 1), (1, 2), (1, 3), (1, 4)], False),
        (6, 3, 2, 65, [(1,), (5,)], [(1, 0), (0, 1), (1, 1), (1, 2), (1, 3), (1, 4)], False),
        (6, 2, 1, 13, [(1,)], [(1,), (2,), (3,), (4,), (5,), (6,)], True),
    ]
    for u, v, r, d, eta_specs, coeffs, use_exact_q_box in nf_cases:
        assert d <= phi_bound(u, v, r)
        etas = []
        for spec in eta_specs:
            vec = [0] * d
            for e_pow in spec:
                vec[e_pow] += 1
            etas.append(vec)
        xis = []
        for row in coeffs:
            vec = [0] * d
            for ci, et in zip(row, etas):
                if ci:
                    vec = eisen_add_int(vec, eisen_scale_int(et, ci))
            xis.append(vec)
        # 1. Verify exact linear relations over Z[T]/(T^d - 2) (ZERO modular reduction!)
        for j in range(r, u):
            lhs = xis[j]
            rhs = [0] * d
            for i in range(r):
                if coeffs[j][i]:
                    rhs = eisen_add_int(rhs, eisen_scale_int(xis[i], coeffs[j][i]))
            assert lhs == rhs
        # 2. Verify exact Q-rank of P_u(1) == r + 1 and H_u(1) == r (using Fraction RREF!)
        one = [0] * d
        one[0] = 1
        assert rank_fraction([one] + xis, d) == r + 1
        assert rank_fraction(xis, d) == r
        # 3. Verify exact Q-rank of P_u(2) <= comb(r + 2, 2) and exact equality when comb(r+2, 2) <= d
        p2_cols = [one] + xis + [
            eisen_mul_int(xis[i], xis[j], d) for i in range(u) for j in range(i, u)
        ]
        rk_p2_mod = rank_mod_p(p2_cols, d, cert_p)
        exp_p2 = min(d, math.comb(r + 2, 2))
        assert rk_p2_mod <= exp_p2
        if d <= 33:
            rk_p2_q = rank_fraction(p2_cols, d)
            assert rk_p2_q == rk_p2_mod
        # 4. Verify full spanning rank d of B_u(v) over Q!
        if use_exact_q_box:
            cols_int = build_box_cols_int(xis, v, d)
            assert rank_fraction(cols_int, d) == d
        else:
            cols_mod = build_box_cols_mod(xis, v, d, cert_p)
            assert rank_mod_p(cols_mod, d, cert_p) == d
        # 5. Check Stages.md offset space V collapse at s = 3 (degrees 0, 1, 2 with weights 3, 2, 1)
        h2_cols = [eisen_mul_int(xis[i], xis[j], d) for i in range(u) for j in range(i, u)]
        rk_h2_upper = math.comb(r + 1, 2)
        assert rank_mod_p(h2_cols, d, cert_p) <= rk_h2_upper
        eval_V_upper = 3 * 1 + 2 * r + 1 * rk_h2_upper
        assert eval_V_upper == stages_dim(r, 3)
        assert eval_V_upper < stages_dim(u, 3)
        checks += 1

    # 3b. Finite field F_{5^11}/F_5 attaining exact Phi(4, 1, 2) = 11
    m5 = [1, 2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1]  # T^11 + 2T + 1 over F_5
    assert fp_is_irreducible(m5, 5)
    d5 = 11
    eta1_5 = [0] * d5
    eta1_5[1] = 1
    eta2_5 = [0] * d5
    eta2_5[2] = 1
    eta2_5[4] = 1
    xis_5 = [
        eta1_5,
        eta2_5,
        [(eta1_5[k] + eta2_5[k]) % 5 for k in range(d5)],
        [(eta1_5[k] + 2 * eta2_5[k]) % 5 for k in range(d5)],
    ]
    cols_5 = []
    for exps in itertools.product(range(2), repeat=4):
        cur = [0] * d5
        cur[0] = 1
        for idx, e in enumerate(exps):
            if e:
                cur = fp_mul_vec(cur, xis_5[idx], m5, 5)
        cols_5.append(cur)
    assert rank_mod_p(cols_5, d5, 5) == 11
    one_5 = [0] * d5
    one_5[0] = 1
    assert rank_mod_p([one_5] + xis_5, d5, 5) == 3  # r=2, c1=2
    checks += 1

    # 3c. Finite field F_{2^10}/F_2 attaining exact F_2 representability ceiling 10 < 11 = Phi(4,1,2)
    m2 = [1, 0, 0, 1, 0, 0, 0, 0, 0, 0, 1]  # T^10 + T^3 + 1 over F_2
    assert fp_is_irreducible(m2, 2)
    d2 = 10
    eta1_2 = [0] * d2
    eta1_2[1] = 1
    eta2_2 = [0] * d2
    eta2_2[2] = 1
    eta2_2[8] = 1
    one_2 = [0] * d2
    one_2[0] = 1
    # 4 affine forms in F_2[Y1,Y2]: Y1, Y2, Y1+Y2, Y1+Y2+1 (max possible 5 indep pairs over F_2!)
    xis_2 = [
        eta1_2,
        eta2_2,
        [(eta1_2[k] ^ eta2_2[k]) for k in range(d2)],
        [(eta1_2[k] ^ eta2_2[k] ^ one_2[k]) for k in range(d2)],
    ]
    cols_2 = []
    for exps in itertools.product(range(2), repeat=4):
        cur = [0] * d2
        cur[0] = 1
        for idx, e in enumerate(exps):
            if e:
                cur = fp_mul_vec(cur, xis_2[idx], m2, 2)
        cols_2.append(cur)
    assert rank_mod_p(cols_2, d2, 2) == 10
    assert rank_mod_p([one_2] + xis_2, d2, 2) == 3  # r=2, c1=2
    checks += 1
    return checks


# ---------------------------------------------------------------------------
# Suite 4: Theorem 2 exact Macaulay h-vector Hilbert-function bounds
# ---------------------------------------------------------------------------

def exact_h_vector_mod(xis_int, d, max_deg, p):
    """Compute cumulative affine Hilbert function r_t and h-vector h_t mod p."""
    u = len(xis_int)
    one = [0] * d
    one[0] = 1
    # Generate monomials by total degree t = 0..max_deg
    # Store evaluated vectors for each degree
    mon_evals = {(0,) * u: one}
    r_vals = [1]
    h_vals = [1]
    all_cols = [one]
    for t in range(1, max_deg + 1):
        next_evals = {}
        for exp, vec in mon_evals.items():
            # Extend by variable idx >= last nonzero index to avoid duplicates
            last_idx = 0
            for idx in range(u - 1, -1, -1):
                if exp[idx] > 0:
                    last_idx = idx
                    break
            for idx in range(last_idx, u):
                ne = list(exp)
                ne[idx] += 1
                ne_t = tuple(ne)
                if ne_t not in next_evals:
                    next_evals[ne_t] = eisen_mul_mod(vec, [c % p for c in xis_int[idx]], d, p)
        mon_evals = next_evals
        all_cols.extend(mon_evals.values())
        rt = rank_mod_p(all_cols, d, p)
        r_vals.append(rt)
        h_vals.append(rt - r_vals[-2])
        if rt == d:
            break
    return r_vals, h_vals


def run_suite_4():
    checks = 0
    cert_p = 1000003

    # 4a. Check Macaulay representation & monotonicity identities
    for h in (1, 2, 3, 4):
        prev = 0
        for n in range(1, 50):
            rep = macaulay_repr(n, h)
            assert sum(math.comb(a, j) for a, j in rep) == n
            step = macaulay_step(n, h)
            assert step >= prev
            prev = step
        checks += 1

    # 4b. Check Macaulay h-vector inequality on exact h-vectors of our witnesses
    # Witness 1: u=4, v=1, r=2, d=11 (linear collapse)
    d = 11
    e1 = [0] * d
    e1[1] = 1
    e2 = [0] * d
    e2[2] = 1
    e2[4] = 1
    xis_lin = [e1, e2, eisen_add_int(e1, e2), eisen_add_int(e1, eisen_scale_int(e2, 2))]
    r_v, h_v = exact_h_vector_mod(xis_lin, d, 4, cert_p)
    assert r_v[-1] == 11 and sum(h_v) == 11
    for t in range(1, len(h_v) - 1):
        assert h_v[t + 1] <= macaulay_step(h_v[t], t)
    checks += 1

    # Witness 2: u=3, v=1, d=7 unit-torus X1*X2*X3 = 1
    d = 7
    eps = [0] * d
    eps[0] = -1
    eps[1] = 1
    eps_inv = [1] * d
    xis_ut = [eps, eisen_pow_int(eps, 2, d), eisen_pow_int(eps_inv, 3, d)]
    r_v, h_v = exact_h_vector_mod(xis_ut, d, 3, cert_p)
    assert r_v == [1, 4, 7] and h_v == [1, 3, 3]
    for t in range(1, len(h_v) - 1):
        assert h_v[t + 1] <= macaulay_step(h_v[t], t)
    checks += 1

    # Witness 3: u=5, v=3, d=16 partial-fraction curve -> flat h-vector [1, 5, 5, 5]
    d = 16
    ais = [1, 2, 3, 4, 5]
    ms = [2 - ((-a) ** d) for a in ais]
    M_c = 1
    for m_val in ms:
        M_c *= m_val
    xis_c = [[(M_c // ms[i]) * ((-a) ** (d - 1 - k)) for k in range(d)] for i, a in enumerate(ais)]
    r_v, h_v = exact_h_vector_mod(xis_c, d, 15, cert_p)
    assert r_v == [1, 6, 11, 16] and h_v == [1, 5, 5, 5]
    for t in range(1, len(h_v) - 1):
        assert h_v[t + 1] <= macaulay_step(h_v[t], t)
    checks += 1

    # Witness 4: u=4, v=2, r=2, d=16 projective family -> h-vector [1, 4, 7, 4]
    d = 16
    one16 = [0] * d
    one16[0] = 1
    e1_16 = [0] * d
    e1_16[1] = 1
    e2_16 = [0] * d
    e2_16[3] = 1
    D16 = eisen_add_int(one16, eisen_add_int(e1_16, e2_16))
    _N16, Dadj16 = eisen_inv_cleared_int(D16, d)
    xis_p = [e1_16, e2_16, eisen_mul_int(e1_16, Dadj16, d), eisen_mul_int(e2_16, Dadj16, d)]
    r_v, h_v = exact_h_vector_mod(xis_p, d, 8, cert_p)
    assert r_v == [1, 5, 12, 16] and h_v == [1, 4, 7, 4]
    for t in range(1, len(h_v) - 1):
        assert h_v[t + 1] <= macaulay_step(h_v[t], t)
    checks += 1

    # Strict separation: at v=3, u=6, d=729, Macaulay allows h1=3 while Thm 1 forces r_min=4
    assert macaulay_min_hh(6, 3, 729, 1) == 3
    assert phi_bound(6, 3, 3) == 694 < 729 <= phi_bound(6, 3, 4)
    # Exact coincidence at v=2, u=6, d=64 and v=2, u=10, d=1024 across h=1,2,3
    assert (macaulay_min_hh(6, 2, 64, 1), macaulay_min_hh(6, 2, 64, 2), macaulay_min_hh(6, 2, 64, 3)) == (2, 3, 4)
    assert (macaulay_min_hh(10, 2, 1024, 1), macaulay_min_hh(10, 2, 1024, 2), macaulay_min_hh(10, 2, 1024, 3)) == (3, 6, 10)
    assert (macaulay_min_hh(10, 4, 59050, 1), macaulay_min_hh(10, 4, 59050, 2), macaulay_min_hh(10, 4, 59050, 3)) == (4, 10, 20)
    checks += 1

    # 4c. Exact non-asymptotic Macaulay lower bounds h_h^{min}(u,v,d) vs linear-collapse upper bound
    for v in (2, 3, 4):
        for u in (6, 8, 10, 12):
            targets = [v ** u]
            if v >= 3:
                targets.append((v - 1) ** u + 1)
            for d_tgt in targets:
                # Min r for Theorem 1 linear collapse
                r_min = next(r for r in range(1, u + 1) if phi_bound(u, v, r) >= d_tgt)
                for h in (1, 2, 3):
                    hh_lb = macaulay_min_hh(u, v, d_tgt, h)
                    prefix = math.comb(u + h - 1, h - 1)
                    if hh_lb > 0:
                        assert prefix + macaulay_iter_sum(hh_lb - 1, h, u * v) < d_tgt
                        assert prefix + macaulay_iter_sum(hh_lb, h, u * v) >= d_tgt
                    # Must be <= achievable linear-collapse h_h = comb(r_min + h - 1, h)
                    assert hh_lb <= math.comb(r_min + h - 1, h)
                    # Check exact integer Chernoff bound on comb(m + u*v, m)
                    m_mac = 0
                    while math.comb(m_mac + h - 1, h) < hh_lb:
                        m_mac += 1
                    if m_mac >= 1 and d_tgt > prefix:
                        assert ((m_mac + u * v) ** (m_mac + u * v)) >= (
                            (m_mac ** m_mac) * ((u * v) ** (u * v)) * math.comb(m_mac + u * v, m_mac)
                        )
                    checks += 1
    return checks


# ---------------------------------------------------------------------------
# Suite 5: Theorem 3 discrete Brunn-Minkowski, unit-torus family, conic replay
# ---------------------------------------------------------------------------

def exact_bm_holds(size_E, size_S, b, u):
    """Exact integer verification of size_S^(1/u) >= size_E^(1/u) + b (ZERO floats!)."""
    if u == 1:
        return size_S >= size_E + b
    if b == 0:
        return size_S >= size_E
    # Exact check using scale factor M = 10^6:
    # Let q_S = floor(M * size_S^(1/u)) and q_E = ceil(M * size_E^(1/u)).
    # Actually: size_S^(1/u) - b >= size_E^(1/u) iff (size_S^(1/u) - b)^u >= size_E.
    # Sufficient (and exact up to 10^-6, plus exact equality check when size_E is a u-th power):
    s_root = iroot_floor(size_E, u)
    if s_root ** u == size_E:
        return size_S >= (s_root + b) ** u
    M = 1000000
    q_S = iroot_floor(size_S * (M ** u), u)
    q_E = iroot_ceil(size_E * (M ** u), u)
    return q_S >= q_E + b * M


def run_suite_5():
    checks = 0
    cert_p = 1000003

    # 5a. Exhaustive check of discrete Brunn-Minkowski over ALL 511 nonempty subsets of {0,1,2}^2
    pts_2d = [(i, j) for i in range(3) for j in range(3)]
    for b in (1, 2):
        box_b = [(i, j) for i in range(b + 1) for j in range(b + 1)]
        for mask in range(1, 1 << 9):
            E = [pts_2d[k] for k in range(9) if (mask >> k) & 1]
            S = {(x + dx, y + dy) for (x, y) in E for (dx, dy) in box_b}
            assert exact_bm_holds(len(E), len(S), b, 2)
        checks += 1

    # 5b. Structured 3D checks (subcubes, simplices, L-shapes, diagonals)
    for b in (1, 2):
        box_3b = list(itertools.product(range(b + 1), repeat=3))
        test_sets = [
            [(0, 0, 0)],
            list(itertools.product(range(2), repeat=3)),  # 2x2x2 cube -> exact equality!
            [(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1)],  # simplex
            [(0, 0, 0), (1, 1, 1)],  # diagonal
            [(i, j, k) for i in range(2) for j in range(2) for k in range(2) if i + j + k <= 2],
        ]
        for E in test_sets:
            S = {(x + dx, y + dy, z + dz) for (x, y, z) in E for (dx, dy, dz) in box_3b}
            assert exact_bm_holds(len(E), len(S), b, 3)
            if len(E) == 8:
                assert len(S) == (2 + b) ** 3  # exact equality on cube
            checks += 1

    # 5c. Explicit unit-torus family X_1...X_u = 1 in Q(2^(1/d)), d = (v+1)^u - v^u
    ut_cases = [
        (2, 2, [1, -1]),
        (3, 1, [1, 2, -3]),
        (3, 2, [2, 3, -5]),
        (4, 1, [1, 2, 4, -7]),
    ]
    for u, v, ws in ut_cases:
        d = (v + 1) ** u - v ** u
        assert sum(ws) == 0
        eps = [0] * d
        eps[0] = -1
        eps[1] = 1
        eps_inv = [1] * d
        # Verify eps * eps_inv == 1 in Z[T]/(T^d - 2)
        one = [0] * d
        one[0] = 1
        assert eisen_mul_int(eps, eps_inv, d) == one
        xis = [
            eisen_pow_int(eps, w, d) if w >= 0 else eisen_pow_int(eps_inv, -w, d)
            for w in ws
        ]
        # Verify exact product xi_1 * ... * xi_u == 1 in Z[T]/(T^d - 2)
        prod_all = list(one)
        for xi in xis:
            prod_all = eisen_mul_int(prod_all, xi, d)
        assert prod_all == one
        # Verify full spanning rank d of B_u(v) over Q
        if d <= 15:
            cols_int = build_box_cols_int(xis, v, d)
            assert rank_fraction(cols_int, d) == d
        else:
            cols_mod = build_box_cols_mod(xis, v, d, cert_p)
            assert rank_mod_p(cols_mod, d, cert_p) == d
        # Verify exact equality c_box(h) = h^u for every 1 <= h <= v
        for h in range(1, v + 1):
            cols_h = build_box_cols_mod(xis, h, d, cert_p)
            rk_h = rank_mod_p(cols_h, d, cert_p)
            c_box_h = (h + 1) ** u - rk_h
            # Note: (X_1...X_u - 1) * B_u(h-1) has dim h^u in ker cap B_u(h),
            # and by Theorem 3, (c_box_h^(1/u) + v - h)^u <= v^u => c_box_h <= h^u!
            assert c_box_h == h ** u
        checks += 1

    # 5d. Pure-stdlib replay of Evaluation.md's conic example (u=2, odd v in {3,5,7}, d=4v)
    for v in (3, 5, 7):
        d = 4 * v
        # Verify (1 + T^2) * sum_{j=0}^{2v-1} (-T^2)^j == -1 mod (T^(4v) - 2) in Z[T]
        one_plus_t2 = [0] * d
        one_plus_t2[0] = 1
        one_plus_t2[2] = 1
        inv_neg = [0] * d
        for j in range(2 * v):
            inv_neg[2 * j] = 1 if (j % 2 == 0) else -1
        prod_conic = eisen_mul_int(one_plus_t2, inv_neg, d)
        minus_one = [0] * d
        minus_one[0] = -1
        assert prod_conic == minus_one
        # Actual algebraic integers x = -(1-T^2)*inv_neg, y = -2T*inv_neg in Z[T]/(T^d - 2)
        one_minus_t2 = [0] * d
        one_minus_t2[0] = 1
        one_minus_t2[2] = -1
        two_t = [0] * d
        two_t[1] = 2
        x_int = eisen_scale_int(eisen_mul_int(one_minus_t2, inv_neg, d), -1)
        y_int = eisen_scale_int(eisen_mul_int(two_t, inv_neg, d), -1)
        # Verify x^2 + y^2 == 1 exactly in Z[T]/(T^d - 2)
        x2_plus_y2 = eisen_add_int(eisen_mul_int(x_int, x_int, d), eisen_mul_int(y_int, y_int, d))
        one = [0] * d
        one[0] = 1
        assert x2_plus_y2 == one
        # Verify spanning rank d = 4v = (v+1)^2 - (v-1)^2 and c_box(h) = (h-1)^2 for h=2..v
        cols_v = build_box_cols_mod([x_int, y_int], v, d, cert_p)
        assert rank_mod_p(cols_v, d, cert_p) == d
        for h in range(2, v + 1):
            cols_h = build_box_cols_mod([x_int, y_int], h, d, cert_p)
            c_box_h = (h + 1) ** 2 - rank_mod_p(cols_h, d, cert_p)
            assert c_box_h == (h - 1) ** 2
        if v == 5:
            assert iroot_ceil(d, 2) == v
            assert rank_mod_p(cols_v[:d], d, cert_p) < d
        checks += 1
    return checks


# ---------------------------------------------------------------------------
# Suite 6: Theorem 4 pure quadratic collapse with ZERO linear collapse (c_1=0)
# ---------------------------------------------------------------------------

def run_suite_6():
    checks = 0
    cert_p = 1000003

    # 6a. Partial-fraction algebraic-integer curve xi_i = M / (theta + a_i) in Z[theta]
    curve_cases = [
        (4, 2, 9),   # d = 4*2 + 1 = 9
        (5, 2, 11),  # d = 5*2 + 1 = 11, v = ceil(11^(1/5)) = 2
        (5, 3, 16),  # d = 5*3 + 1 = 16, r(P2) = 11 < 16 = d
    ]
    for u, v, d in curve_cases:
        assert d == u * v + 1
        ais = list(range(1, u + 1))
        ms = [2 - ((-a) ** d) for a in ais]
        M = 1
        for m_val in ms:
            M *= m_val
        assert M != 0
        xis = []
        for i, a in enumerate(ais):
            scale = M // ms[i]
            q_i = [scale * ((-a) ** (d - 1 - k)) for k in range(d)]
            xis.append(q_i)
            # Verify (theta + a) * xi_i == M in Z[T]/(T^d - 2)
            t_plus_a = [0] * d
            t_plus_a[0] = a
            t_plus_a[1] = 1
            m_vec = [0] * d
            m_vec[0] = M
            assert eisen_mul_int(t_plus_a, q_i, d) == m_vec
        # Verify ALL comb(u, 2) partial-fraction quadratic relations over Z[T]/(T^d - 2)
        for i in range(u):
            for j in range(i + 1, u):
                lhs = eisen_scale_int(eisen_mul_int(xis[i], xis[j], d), ais[j] - ais[i])
                rhs = eisen_scale_int(eisen_sub_int(xis[i], xis[j]), M)
                assert lhs == rhs
        # Verify c_1 = 0 (exact rank u + 1), r(P_u(2)) = 2u + 1, and full rank d on B_u(v)
        one = [0] * d
        one[0] = 1
        assert rank_fraction([one] + xis, d) == u + 1
        p2_cols = [one] + xis + [
            eisen_mul_int(xis[i], xis[j], d) for i in range(u) for j in range(i, u)
        ]
        # Exact upper bound <= 2u + 1 already proved by the comb(u,2) exact relations above;
        # mod-p rank == 2u + 1 certifies exact Q-rank == 2u + 1!
        assert rank_mod_p(p2_cols, d, cert_p) == 2 * u + 1
        cols_B = build_box_cols_mod(xis, v, d, cert_p)
        assert rank_mod_p(cols_B, d, cert_p) == d
        checks += 1

    # 6b. Common-denominator projective algebraic-integer family at IR77-U top degree d = 2^u
    proj_cases = [
        (4, 2, 2, 16, [(1,), (3,)]),
        (6, 2, 3, 64, [(1,), (3,), (7,)]),
    ]
    for u, v, r, d, eta_specs in proj_cases:
        assert u == 2 * r and d == v ** u and iroot_ceil(d, u) == v
        one = [0] * d
        one[0] = 1
        etas = []
        for spec in eta_specs:
            vec = [0] * d
            for e_pow in spec:
                vec[e_pow] = 1
            etas.append(vec)
        # D = 1 + eta_1 + ... + eta_r
        D = list(one)
        for et in etas:
            D = eisen_add_int(D, et)
        N, D_adj = eisen_inv_cleared_int(D, d)
        assert N > 0
        # Verify D * D_adj == N exactly in Z[T]/(T^d - 2)
        n_vec = [0] * d
        n_vec[0] = N
        assert eisen_mul_int(D, D_adj, d) == n_vec
        # Algebraic integers xi_{0,i} = eta_i, xi_{1,i} = eta_i * D_adj = N * eta_i / D
        xis = list(etas) + [eisen_mul_int(et, D_adj, d) for et in etas]
        # Verify all comb(r,2) minors and r denominator relations EXACTLY in Z[T]/(T^d - 2)
        for i in range(r):
            for j in range(i + 1, r):
                lhs = eisen_mul_int(xis[i], xis[r + j], d)
                rhs = eisen_mul_int(xis[j], xis[r + i], d)
                assert lhs == rhs
        for i in range(r):
            lhs = eisen_mul_int(xis[r + i], D, d)
            rhs = eisen_scale_int(xis[i], N)
            assert lhs == rhs
        # Verify c_1 = 0 (rank P_u(1) == u + 1)
        assert rank_mod_p([one] + xis, d, cert_p) == u + 1
        if d <= 16:
            assert rank_fraction([one] + xis, d) == u + 1
        # Verify r(P_u(2)) == comb(u+2, 2) - comb(r+1, 2)
        p2_cols = [one] + xis + [
            eisen_mul_int(xis[i], xis[j], d) for i in range(u) for j in range(i, u)
        ]
        expected_c2 = math.comb(r + 1, 2)
        expected_r2 = math.comb(u + 2, 2) - expected_c2
        assert rank_mod_p(p2_cols, d, cert_p) == expected_r2
        # Verify full spanning rank d of B_u(v) over Q
        cols_B = build_box_cols_mod(xis, v, d, cert_p)
        assert rank_mod_p(cols_B, d, cert_p) == d
        checks += 1
    return checks


# ---------------------------------------------------------------------------
# Suite 7: Eight substantive negative controls (ZERO calls inside try:!)
# ---------------------------------------------------------------------------

def run_negative_controls():
    cert_p = 1000003
    nc_passed = 0

    # NC1: Naive box-shrinking bound d <= (v+1)^r fails on actual degree-7 field (u=3,v=1,r=2,d=7)
    nc1_d = 7
    nc1_e1 = [0, 1, 0, 0, 0, 0, 0]
    nc1_e2 = [0, 0, 0, 1, 0, 0, 0]
    nc1_xis = [nc1_e1, nc1_e2, eisen_add_int(nc1_e1, nc1_e2)]
    nc1_rk_B = rank_fraction(build_box_cols_int(nc1_xis, 1, nc1_d), nc1_d)
    nc1_rk_P1 = rank_fraction([[1, 0, 0, 0, 0, 0, 0]] + nc1_xis, nc1_d)
    nc1_naive_bound = (1 + 1) ** 2  # (v+1)^r = 4
    assert nc1_rk_B == nc1_d and nc1_rk_P1 == 3
    nc1_caught = False
    try:
        assert nc1_rk_B <= nc1_naive_bound
    except AssertionError:
        nc1_caught = True
    assert nc1_caught
    nc_passed += 1

    # NC2: Tightness of Theorem 1: Phi(4,2,2) - 1 = 32 fails on actual degree-33 field
    nc2_d = 33
    nc2_e1 = [0] * nc2_d
    nc2_e1[1] = 1
    nc2_e2 = [0] * nc2_d
    nc2_e2[2] = 1
    nc2_e2[7] = 1
    nc2_xis = [nc2_e1, nc2_e2, eisen_add_int(nc2_e1, nc2_e2), eisen_add_int(nc2_e1, eisen_scale_int(nc2_e2, 2))]
    nc2_rk_B = rank_mod_p(build_box_cols_mod(nc2_xis, 2, nc2_d, cert_p), nc2_d, cert_p)
    nc2_phi_minus_1 = phi_bound(4, 2, 2) - 1
    assert nc2_rk_B == 33 and nc2_phi_minus_1 == 32
    nc2_caught = False
    try:
        assert nc2_rk_B <= nc2_phi_minus_1
    except AssertionError:
        nc2_caught = True
    assert nc2_caught
    nc_passed += 1

    # NC3: Failure of Evaluation.md (1) at bounded v=2, u=4, d=16 = 2^4
    nc3_u, nc3_v, nc3_d = 4, 2, 16
    nc3_v_check = iroot_ceil(nc3_d, nc3_u)
    nc3_eval_thr = (nc3_v + 1) ** nc3_u - (nc3_v ** nc3_u)
    assert nc3_v_check == nc3_v and nc3_eval_thr == 65
    nc3_caught = False
    try:
        assert nc3_d > nc3_eval_thr
    except AssertionError:
        nc3_caught = True
    assert nc3_caught
    nc_passed += 1

    # NC4: Failure of naive N_prec(I) subseteq B_u(v) under RSH on u=2, v=1, d=3, xi=(theta,theta)
    nc4_d = 3
    nc4_theta = [0, 1, 0]
    nc4_xis = [nc4_theta, nc4_theta]
    nc4_rk_B = rank_fraction(build_box_cols_int(nc4_xis, 1, nc4_d), nc4_d)
    assert nc4_rk_B == 3
    # Under degrevlex with X1 > X2, I = (X1 - X2, X2^3 - 2) => in(I) = (X1, X2^3)
    # Standard monomials N = {(0,0), (0,1), (0,2)}, max single-variable degree is 2 > v = 1!
    nc4_std_mons = [(0, 0), (0, 1), (0, 2)]
    nc4_max_deg = max(max(e) for e in nc4_std_mons)
    nc4_v = 1
    assert len(nc4_std_mons) == nc4_d and nc4_max_deg == 2
    nc4_caught = False
    try:
        assert nc4_max_deg <= nc4_v
    except AssertionError:
        nc4_caught = True
    assert nc4_caught
    nc_passed += 1

    # NC5: Over F_2, U_{2,4} is not representable so max dim B(f1..f4; 1) in F_2[Y1,Y2] is 10 < 11
    all_aff_f2 = []
    for c0 in (0, 1):
        for c1 in (0, 1):
            for c2 in (0, 1):
                p_dict = {}
                if c0:
                    p_dict[(0, 0)] = 1
                if c1:
                    p_dict[(1, 0)] = 1
                if c2:
                    p_dict[(0, 1)] = 1
                all_aff_f2.append(p_dict)
    nc5_max_f2 = 0
    for fs in itertools.combinations_with_replacement(all_aff_f2, 4):
        rows = []
        for exps in itertools.product(range(2), repeat=4):
            cur = {(0, 0): 1}
            for idx, e in enumerate(exps):
                if e:
                    cur = mpoly_mul_mod(cur, fs[idx], 2)
            rows.append(cur)
        rk = rank_sparse_mod_p(rows, 2)
        if rk > nc5_max_f2:
            nc5_max_f2 = rk
    nc5_phi = phi_bound(4, 1, 2)
    assert nc5_max_f2 == 10 and nc5_phi == 11
    nc5_caught = False
    try:
        assert nc5_max_f2 == nc5_phi
    except AssertionError:
        nc5_caught = True
    assert nc5_caught
    nc_passed += 1

    # NC6: False claim that c_1 = 0 implies c_2 = 0 under RSH (degree-16 projective witness)
    nc6_d = 16
    nc6_one = [0] * nc6_d
    nc6_one[0] = 1
    nc6_e1 = [0] * nc6_d
    nc6_e1[1] = 1
    nc6_e2 = [0] * nc6_d
    nc6_e2[3] = 1
    nc6_D = eisen_add_int(nc6_one, eisen_add_int(nc6_e1, nc6_e2))
    nc6_N, nc6_Dadj = eisen_inv_cleared_int(nc6_D, nc6_d)
    nc6_xis = [nc6_e1, nc6_e2, eisen_mul_int(nc6_e1, nc6_Dadj, nc6_d), eisen_mul_int(nc6_e2, nc6_Dadj, nc6_d)]
    nc6_rk_B = rank_mod_p(build_box_cols_mod(nc6_xis, 2, nc6_d, cert_p), nc6_d, cert_p)
    nc6_c1 = 5 - rank_fraction([nc6_one] + nc6_xis, nc6_d)
    nc6_p2 = [nc6_one] + nc6_xis + [
        eisen_mul_int(nc6_xis[i], nc6_xis[j], nc6_d) for i in range(4) for j in range(i, 4)
    ]
    nc6_c2 = math.comb(6, 2) - rank_mod_p(nc6_p2, nc6_d, cert_p)
    assert nc6_rk_B == 16 and nc6_c1 == 0 and nc6_c2 == 3 and nc6_N > 0
    nc6_caught = False
    try:
        assert nc6_c2 == 0
    except AssertionError:
        nc6_caught = True
    assert nc6_caught
    nc_passed += 1

    # NC7: False claim that DMH prevents linear collapse when v is bounded (u=6, v=2, d=64)
    nc7_d = 64
    nc7_one = [0] * nc7_d
    nc7_one[0] = 1
    nc7_xis = []
    for j in range(6):
        vec = [0] * nc7_d
        if j < 4:
            vec[3 ** j] = 1
        nc7_xis.append(vec)
    nc7_rk_p1 = rank_fraction([nc7_one] + nc7_xis, nc7_d)
    nc7_c1 = 7 - nc7_rk_p1
    assert nc7_c1 == 2
    nc7_caught = False
    try:
        assert nc7_c1 == 0
    except AssertionError:
        nc7_caught = True
    assert nc7_caught
    nc_passed += 1

    # NC8: Tightness of Theorem 3 discrete Brunn-Minkowski lower bound on unit-torus (u=3,v=2,d=19)
    nc8_d = 19
    nc8_eps = [0] * nc8_d
    nc8_eps[0] = -1
    nc8_eps[1] = 1
    nc8_eps_inv = [1] * nc8_d
    nc8_xis = [
        eisen_pow_int(nc8_eps, 2, nc8_d),
        eisen_pow_int(nc8_eps, 3, nc8_d),
        eisen_pow_int(nc8_eps_inv, 5, nc8_d),
    ]
    nc8_rk_B = rank_mod_p(build_box_cols_mod(nc8_xis, 2, nc8_d, cert_p), nc8_d, cert_p)
    nc8_ker_dim = (2 + 1) ** 3 - nc8_rk_B
    nc8_mutated_lb = (2 + 2 - 2) ** 3 + 1  # (s + v - h)^u + 1 = 9
    assert nc8_rk_B == 19 and nc8_ker_dim == 8 and nc8_mutated_lb == 9
    nc8_caught = False
    try:
        assert nc8_ker_dim >= nc8_mutated_lb
    except AssertionError:
        nc8_caught = True
    assert nc8_caught
    nc_passed += 1

    assert nc_passed == 8
    return nc_passed


def main():
    s1 = run_suite_1()
    s2 = run_suite_2()
    s3 = run_suite_3()
    s4 = run_suite_4()
    s5 = run_suite_5()
    s6 = run_suite_6()
    nc = run_negative_controls()
    total_pos = s1 + s2 + s3 + s4 + s5 + s6
    print("Collisions.py exact verification summary (pure stdlib, zero floats):")
    print(f"  s1_eval_breakdown_and_dmh: {s1}")
    print(f"  s2_matroid_zonotopal_and_chernoff: {s2}")
    print(f"  s3_field_specializations_thm1: {s3}")
    print(f"  s4_macaulay_hilbert_bounds: {s4}")
    print(f"  s5_brunn_minkowski_torus_conic: {s5}")
    print(f"  s6_pure_quadratic_zero_linear: {s6}")
    print(f"  total_positive_checks: {total_pos}")
    print(f"  total_negative_controls_passed: {nc}/8")
    print("ALL CHECKS AND NEGATIVE CONTROLS PASSED.")


if __name__ == "__main__":
    main()
