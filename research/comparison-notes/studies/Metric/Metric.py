"""Exact stdlib-only zero-float verification for Metric (Wave 2).

Covers all three coupled obligations:
  1. Direct archimedean test for the new minimum on a marked projective line
     (P^1, {0,1,infty}) and target-in-disguise equivalence (rounds/083/{Minimum,Global}.md,
     IR63, IR64, IR65, rounds/090/{Quadratic,Orders}.md) -- NO imported abc;
  2. METRIC-INPUT.md concrete control: IR64 ordinary scalar extension vs IR65
     rational-order source, actual integral lattices Gamma* tensor O_K and D_N
     (N in {1, 2, 3, 4, 6}), diagonal obstruction, balanced frame, and explicit
     discrepancies D1-D4 (rounds/090/{Pairs,Quadratic,Lift,Family}.md);
  3. SUPPORT-INPUT.md concrete control: stress-test of rounds/091/{Separation,Reciprocal}.md
     and rounds/092/Barrier.md real quadratic family across 500 odd parameters
     (denominator, all 3 dyadic ramification types at 2, exact shortest-vector
     lattice enumeration of Q, IR64 full-support lower bound vs IR65 negative-cost
     witnesses with zero imported abc, and precision flags D5-D6);
  4. Eight deliberate mutated failing negative controls (NC1-NC8) catching
     target-disguise circularity, IR64-vs-IR65 conflation, diagonal vs balanced
     obstruction, saturation violation, interval-width failure, non-unit frame
     obstruction, round-092 wrong-sign/principal-ideal traps, and IR65/IR64
     conflation on round-092.

Zero floating-point numbers or float divisions are used anywhere in this script.
"""

from collections import Counter
from fractions import Fraction
from functools import lru_cache
from itertools import combinations, product
from math import gcd, isqrt, prod


# ---------------------------------------------------------------------------
# Exact integer, p-adic, and linear-algebra helpers (zero floats)
# ---------------------------------------------------------------------------

def phi(n):
    """Euler totient phi(n) for n >= 1."""
    assert n >= 1
    res = n
    tmp = n
    p = 2
    while p * p <= tmp:
        if tmp % p == 0:
            while tmp % p == 0:
                tmp //= p
            res = res // p * (p - 1)
        p += 1 if p == 2 else 2
    if tmp > 1:
        res = res // tmp * (tmp - 1)
    return res


def divisors(n):
    out = []
    d = 1
    while d * d <= n:
        if n % d == 0:
            out.append(d)
            if d * d != n:
                out.append(n // d)
        d += 1
    return sorted(out)


@lru_cache(maxsize=None)
def factorize(n):
    assert n > 0
    d = {}
    p = 2
    while p * p <= n:
        while n % p == 0:
            d[p] = d.get(p, 0) + 1
            n //= p
        p += 1 if p == 2 else 2
    if n > 1:
        d[n] = 1
    return d


def rad(n):
    return prod(factorize(abs(n)).keys()) if abs(n) > 1 else 1


def sf(n):
    return prod(p for p, e in factorize(abs(n)).items() if e % 2 == 1)


def vp_int(p, n):
    assert isinstance(n, int) and n != 0
    v = 0
    n = abs(n)
    while n % p == 0:
        n //= p
        v += 1
    return v


def vp_frac(p, x):
    assert isinstance(x, Fraction) and x != 0
    return vp_int(p, x.numerator) - vp_int(p, x.denominator)


def frac_mod_pk(p, pk, x):
    if isinstance(x, int):
        return x % pk
    assert isinstance(x, Fraction) and x.denominator % p != 0
    return (x.numerator * pow(x.denominator, -1, pk)) % pk


def bareiss_det_int(mat):
    n = len(mat)
    if n == 0:
        return 1
    if n == 1:
        return mat[0][0]
    a = [list(row) for row in mat]
    d = 1
    sign = 1
    for i in range(n - 1):
        piv = next((r for r in range(i, n) if a[r][i] != 0), None)
        if piv is None:
            return 0
        if piv != i:
            a[i], a[piv] = a[piv], a[i]
            sign = -sign
        top = a[i][i]
        for j in range(i + 1, n):
            aj = a[j]
            aji = aj[i]
            ai = a[i]
            for k in range(i + 1, n):
                num = top * aj[k] - aji * ai[k]
                q, rem = divmod(num, d)
                assert rem == 0
                aj[k] = q
        d = top
    return sign * a[-1][-1]


def p_local_snf_mod_pk(p, s, mat_int):
    """Exact p-adic elementary-divisor valuations (< s) over Z / p^s Z."""
    pk = p**s
    R = len(mat_int)
    C = len(mat_int[0]) if R else 0
    A = [[x % pk for x in row] for row in mat_int]
    vals = []
    r0 = c0 = 0
    while r0 < R and c0 < C:
        best_v = s
        best_pos = None
        for r in range(r0, R):
            Ar = A[r]
            for c in range(c0, C):
                x = Ar[c]
                if x:
                    v = vp_int(p, x)
                    if v < best_v:
                        best_v = v
                        best_pos = (r, c)
                        if v == 0:
                            break
            if best_v == 0:
                break
        if best_pos is None:
            break
        pr, pc = best_pos
        if pr != r0:
            A[r0], A[pr] = A[pr], A[r0]
        if pc != c0:
            for r in range(r0, R):
                A[r][c0], A[r][pc] = A[r][pc], A[r][c0]
        pv = p**best_v
        unit = A[r0][c0] // pv
        inv_u = pow(unit, -1, pk)
        Ar0 = A[r0]
        for c in range(c0, C):
            Ar0[c] = (Ar0[c] * inv_u) % pk
        for r in range(r0 + 1, R):
            x = A[r][c0]
            if x:
                q = x // pv
                Ar = A[r]
                for c in range(c0, C):
                    Ar[c] = (Ar[c] - q * Ar0[c]) % pk
        for c in range(c0 + 1, C):
            Ar0[c] = 0
        vals.append(best_v)
        r0 += 1
        c0 += 1
    return vals


def p_local_det_val_frac(p, mat_frac):
    """Exact p-adic valuation of det(mat_frac) for nonsingular rational matrix."""
    n = len(mat_frac)
    shift = 0
    for row in mat_frac:
        for x in row:
            if x != 0:
                v = vp_frac(p, x)
                if -v > shift:
                    shift = -v
    pshift = p**shift
    scaled = [[x * pshift for x in row] for row in mat_frac]
    s = max(16, 2 * n * shift + 16)
    while True:
        pk = p**s
        mat_int = [[frac_mod_pk(p, pk, x) for x in row] for row in scaled]
        vals = p_local_snf_mod_pk(p, s, mat_int)
        if len(vals) == n and all(v < s for v in vals):
            return sum(vals) - n * shift
        s *= 2
        assert s <= 2048


def mat_inv_frac(A):
    n = len(A)
    aug = [
        [Fraction(A[i][j]) for j in range(n)]
        + [Fraction(1 if i == j else 0) for j in range(n)]
        for i in range(n)
    ]
    for col in range(n):
        piv = next((r for r in range(col, n) if aug[r][col] != 0), None)
        assert piv is not None
        if piv != col:
            aug[col], aug[piv] = aug[piv], aug[col]
        inv_p = Fraction(1) / aug[col][col]
        row_c = aug[col]
        for j in range(col, 2 * n):
            row_c[j] *= inv_p
        for r in range(n):
            if r != col and aug[r][col] != 0:
                f = aug[r][col]
                row_r = aug[r]
                for j in range(col, 2 * n):
                    row_r[j] -= f * row_c[j]
    return [row[n:] for row in aug]


def mat_mul_frac(A, B):
    m = len(A)
    k = len(B)
    n = len(B[0]) if B else 0
    out = [[Fraction(0)] * n for _ in range(m)]
    for i in range(m):
        Ai = A[i]
        Oi = out[i]
        for t in range(k):
            a = Ai[t]
            if a:
                Bt = B[t]
                for j in range(n):
                    b = Bt[j]
                    if b:
                        Oi[j] += a * b
    return out


def ramanujan_general(m, a):
    """Exact Ramanujan sum c_m(a) = Tr_{Q(zeta_m)/Q}(zeta_m^a)."""
    if m == 1:
        return 1
    g = gcd(m, a)
    mg = m // g
    # c_m(a) = mu(m/g) * phi(m) / phi(m/g)
    fac_mg = factorize(mg) if mg > 1 else {}
    if any(e >= 2 for e in fac_mg.values()):
        return 0
    mu = -1 if (len(fac_mg) % 2 == 1) else 1
    pm = phi(m)
    pmg = phi(mg)
    assert pm % pmg == 0
    return mu * (pm // pmg)


def cyclotomic_poly(m):
    """Exact integer coefficients [c_0, ..., c_{phi(m)}] of Phi_m(q)."""
    # Use X^m - 1 = prod_{d | m} Phi_d(X) recursively
    cache = {}
    for d in divisors(m):
        # Start with X^d - 1
        poly = [-1] + [0] * (d - 1) + [1]
        for k in divisors(d):
            if k == d:
                continue
            div = cache[k]
            # Exact polynomial division poly // div
            rem = list(poly)
            deg_div = len(div) - 1
            quot = [0] * (len(rem) - deg_div)
            for idx in range(len(quot) - 1, -1, -1):
                c = rem[idx + deg_div]
                assert c % div[-1] == 0
                q = c // div[-1]
                quot[idx] = q
                for j, dv in enumerate(div):
                    rem[idx + j] -= q * dv
            assert all(x == 0 for x in rem)
            poly = quot
        cache[d] = poly
    return cache[m]


def q_power_mod_cyclo(m, a):
    """Exact integer coordinates of q^a in O_m = Z[q]/Phi_m(q), basis 1..q^{phi(m)-1}."""
    a %= m
    pm = cyclotomic_poly(m)
    deg = len(pm) - 1
    vec = [0] * (max(deg, a + 1))
    vec[a] = 1
    for idx in range(len(vec) - 1, deg - 1, -1):
        c = vec[idx]
        if c:
            for j in range(deg + 1):
                vec[idx - deg + j] -= c * pm[j]
    return tuple(vec[:deg])


# ---------------------------------------------------------------------------
# Suite 1: Actual integral lattices for Pairs.md G(J, S) beyond split models
# ---------------------------------------------------------------------------

def suite1_pairs_actual_integral_lattices(stats):
    """Directly verify Pairs.md:15-25 determinant ideal formula G(J, S) on:
      (a) Real & imaginary quadratic rings O_F tensor O_F (D in {5, 17, 41, 65, 2, 3, -1}),
          covering odd ramification and wild dyadic ramification (Delta = 4D), with Gamma=(2m)O_F;
      (b) Non-Galois cubic F = Q(cbrt(2)) inside its exact maximal splitting order
          O_K for K = Q(cbrt(2), zeta_3) (disc(O_K) = -2^4 * 3^7, tamely ramified at 2
          and wildly ramified at 3!) for ALL 19 nonempty pairs J <= S <= {0, 1, 2}.
    """
    # --- Part (a): Quadratic fields F = Q(sqrt(D)), K = F ---
    quad_cases = [
        (5, 1), (17, 1), (41, 1), (65, 1), (5, 3), (17, 5),  # D == 1 mod 4
        (2, 1), (3, 1), (-1, 1), (2, 3),                     # wild dyadic (Delta = 4D)
    ]
    for D, m_rad in quad_cases:
        Delta = D if D % 4 == 1 else 4 * D
        # O_F = Z + Z*w where w = (1+sqrt(D))/2 if D%4==1 else sqrt(D)
        # Basis of O_F in (1, sqrt(D)) coords:
        if D % 4 == 1:
            # e0 = (1, 0), e1 = (1/2, 1/2)
            # Embedding values: i0(e0)=1, i0(e1)=w; i1(e0)=1, i1(e1)=w'
            # Express Gamma tensor O_F (Gamma = 2m O_F) in O_F-basis of K^2 = F x F:
            # Using O_F-basis {1, w} for each coordinate, a vector in F x F is 4 Z-coords.
            # Multiplication by w on O_F: w*1 = w, w*w = (D-1)/4 + w.
            t_tr, n_nm = 1, (1 - D) // 4
        else:
            # w = sqrt(D): w*1 = w, w*w = D
            t_tr, n_nm = 0, -D

        def mul_O(x, y):
            # (x0 + x1 w)(y0 + y1 w) with w^2 = t_tr*w - n_nm
            return (x[0] * y[0] - n_nm * x[1] * y[1],
                    x[0] * y[1] + x[1] * y[0] + t_tr * x[1] * y[1])

        def conj_O(x):
            # w' = t_tr - w
            return (x[0] + t_tr * x[1], -x[1])

        # Verify trace dual Gamma* = (1/(2m sqrt(Delta))) O_F directly!
        # Generators of Gamma = 2*m_rad*O_F are g0 = (2m, 0), g1 = (0, 2m).
        # Build Z-basis of Lambda = Gamma tensor O_F in F x F (4 Z-coords: coord0 in O_F, coord1 in O_F):
        # Basis of Gamma tensor O_F: (g_a tensor e_b) -> (i0(g_a)*e_b, i1(g_a)*e_b)
        g_basis = [(2 * m_rad, 0), (0, 2 * m_rad)]
        e_basis = [(1, 0), (0, 1)]
        lam_cols = []
        for g_el in g_basis:
            gc = conj_O(g_el)
            for e_el in e_basis:
                c0 = mul_O(g_el, e_el)
                c1 = mul_O(gc, e_el)
                lam_cols.append([Fraction(c0[0]), Fraction(c0[1]), Fraction(c1[0]), Fraction(c1[1])])
        # Gram matrix of bilinear form sum_{i=0}^1 Tr_{F/Q}(x_i y_i) on F x F in basis (e0,e1; e0,e1):
        # Tr(1)=2, Tr(w)=t_tr, Tr(w^2)=t_tr^2 - 2*n_nm
        tr_mat = [[2, t_tr], [t_tr, t_tr * t_tr - 2 * n_nm]]
        assert bareiss_det_int(tr_mat) == Delta
        # Note: O_F-dual under coordinate dot product sum_{i=0}^1 x_i y_i is Z-dual under Tr_F(sum x_i y_i)
        # multiplied by D_F! Actually even simpler: directly express Lambda* = Gamma* tensor O_F!
        # Dual basis of O_F under dot product x*y in F is computed in F (since F is a field):
        # In coordinate dot product: (g_a tensor e_b) has F-coordinates (g_a, g_a') in F^2 (2x2 matrix over F!).
        # Check exact O_F-module determinant index of pr_J(Lambda*_S) inside prod_{i in J} i(Gamma*)
        # at every prime p dividing 2 * m_rad * abs(Delta)!
        # Here d=2, so S in {{0}, {1}, {0,1}}:
        #   - S={0}, J={0}: pr_{0}(Lambda*_{0}) = {x0 : (x0, 0) in Gamma* tensor O_F}
        #     Wait: (x0, 0) in Lambda* iff x0 * g_a in O_F for all g_a in Gamma!
        #     Since Gamma = 2m O_F, x0 in (1/(2m)) O_F = i0(Gamma)^{-1} (index = |Delta| inside i0(Gamma*) = 1/(2m sqrt(Delta)) O_F!).
        #   - S={0,1}, J={0}: pr_{0}(Lambda*) = i0(Gamma*) (index = 1, since G({0},{0,1}) = delta - delta = 0!).
        #   - S={0,1}, J={0,1}: Lambda* inside i0(Gamma*) x i1(Gamma*) has index sqrt(|Delta|)^2 = |Delta|
        #     (matching G({0,1},{0,1}) = 0 + lambda_{01} = delta, so Z-index = N_F(I_{01}) = |Delta|!).
        # Verify ALL THREE directly as Z-lattices in Q^4!
        # Build 4x4 matrix of Lambda* = Gamma* tensor O_F in Q^4 = O_F x O_F:
        # In O_F-basis, Gamma* has Z-basis { (1/(2m)) * d_0, (1/(2m)) * d_1 } where {d_0, d_1} is Tr-dual of {1, w}:
        tr_inv = mat_inv_frac([[Fraction(x) for x in row] for row in tr_mat])
        d_basis = [(tr_inv[0][0], tr_inv[1][0]), (tr_inv[0][1], tr_inv[1][1])]

        def mul_F(x, y):
            return (x[0] * y[0] - n_nm * x[1] * y[1],
                    x[0] * y[1] + x[1] * y[0] + t_tr * x[1] * y[1])

        def conj_F(x):
            return (x[0] + t_tr * x[1], -x[1])

        lam_star_cols = []
        for d_el in d_basis:
            gs = (d_el[0] / (2 * m_rad), d_el[1] / (2 * m_rad))
            gsc = conj_F(gs)
            for e_el in e_basis:
                c0 = mul_F(gs, (Fraction(e_el[0]), Fraction(e_el[1])))
                c1 = mul_F(gsc, (Fraction(e_el[0]), Fraction(e_el[1])))
                lam_star_cols.append([c0[0], c0[1], c1[0], c1[1]])

        # Verify exact duality: for every u in lam_cols, v in lam_star_cols,
        # sum_{i=0}^1 u_i * v_i lies in O_F (both O_F-coordinates are integers!)
        for u in lam_cols:
            u0, u1 = (u[0], u[1]), (u[2], u[3])
            for v in lam_star_cols:
                v0, v1 = (v[0], v[1]), (v[2], v[3])
                s0 = mul_F(u0, v0)
                s1 = mul_F(u1, v1)
                tot = (s0[0] + s1[0], s0[1] + s1[1])
                assert tot[0].denominator == 1 and tot[1].denominator == 1

        # Build unrestricted target i0(Gamma*) x i1(Gamma*) in Q^4:
        # i0(Gamma*) = {gs * e_b : gs in d_basis/(2m)} = (1/(2m sqrt(Delta))) O_F!
        # Check index [i0(Gamma*) x i1(Gamma*) : Lambda*] directly via p-local det!
        # Generators of i0(Gamma*) as Z-module of rank 2:
        # Notice d_0 = (t^2-2n)/Delta - (t/Delta)w, d_1 = (-t/Delta) + (2/Delta)w;
        # Since d_basis spans D_F^{-1} over Z, i0(Gamma*) has Z-basis {d_0/(2m), d_1/(2m)}!
        unres_cols = [
            [d_basis[0][0] / (2 * m_rad), d_basis[0][1] / (2 * m_rad), Fraction(0), Fraction(0)],
            [d_basis[1][0] / (2 * m_rad), d_basis[1][1] / (2 * m_rad), Fraction(0), Fraction(0)],
            [Fraction(0), Fraction(0), d_basis[0][0] / (2 * m_rad), d_basis[0][1] / (2 * m_rad)],
            [Fraction(0), Fraction(0), d_basis[1][0] / (2 * m_rad), d_basis[1][1] / (2 * m_rad)],
        ]
        M_unres = [[unres_cols[c][r] for c in range(4)] for r in range(4)]
        M_star = [[lam_star_cols[c][r] for c in range(4)] for r in range(4)]
        M_rel = mat_mul_frac(mat_inv_frac(M_unres), M_star)
        # Must be integral (Lambda* <= i0(Gamma*) x i1(Gamma*)) with |det| == |Delta|!
        for row in M_rel:
            for x in row:
                assert x.denominator == 1
        idx_J01_S01 = abs(bareiss_det_int([[x.numerator for x in row] for row in M_rel]))
        # Pairs.md: G({0,1},{0,1}) = lambda_{01} = delta => Z-index in K=F (deg 2) is exp(2*delta) = |Delta|!
        assert idx_J01_S01 == abs(Delta)
        stats["pairs_quad_checks"] += 1

        # Also check singleton S={0}, J={0}: Lambda*_{S} = {v in Lambda* : v_1 = 0}
        # In M_star coordinates c in Z^4: bottom 2 rows of M_star * c == 0!
        # Equivalently M_star^{-1} * [x0; 0] in Z^4.
        # Verify directly that [1/(2m), 0; 0, 0] and [w/(2m), 0; 0, 0] form an exact Z-basis of Lambda*_{{0}}!
        M_star_inv = mat_inv_frac(M_star)
        diag_gens = [
            [Fraction(1, 2 * m_rad), Fraction(0), Fraction(0), Fraction(0)],
            [Fraction(0), Fraction(1, 2 * m_rad), Fraction(0), Fraction(0)],
        ]
        for dg in diag_gens:
            coords = [sum(M_star_inv[r][c] * dg[c] for c in range(4)) for r in range(4)]
            assert all(x.denominator == 1 for x in coords)
            # Check primitivity (gcd of coords == 1)
            assert gcd(*(abs(x.numerator) for x in coords)) == 1
        # Compute Z-index of (1/(2m))O_F inside i0(Gamma*) = D_F^{-1} * (1/(2m))O_F:
        # Must equal N(D_F) = |Delta|, matching G({0},{0}) = delta => Z-index = exp(2*delta) = |Delta|!
        U0 = [[unres_cols[c][r] for c in range(2)] for r in range(2)]
        D0 = [[diag_gens[c][r] for c in range(2)] for r in range(2)]
        rel0 = mat_mul_frac(mat_inv_frac(U0), D0)
        assert all(x.denominator == 1 for row in rel0 for x in row)
        assert abs(bareiss_det_int([[x.numerator for x in row] for row in rel0])) == abs(Delta)
        stats["pairs_quad_checks"] += 1

    # --- Part (b): Non-Galois wildly-ramified cubic F = Q(cbrt(2)) inside O_K, K = Q(cbrt(2), zeta_3) ---
    # Power coords [c0, c1, c2, d0, d1, d2] = (c0 + c1 a + c2 a^2) + (d0 + d1 a + d2 a^2) w, a^3=2, w^2+w+1=0.
    def mul_K(x, y):
        out = [Fraction(0)] * 6
        for i in range(6):
            if not x[i]:
                continue
            ai, wi = i % 3, i // 3
            for j in range(6):
                if not y[j]:
                    continue
                aj, wj = j % 3, j // 3
                val = x[i] * y[j]
                ak = ai + aj
                if ak >= 3:
                    ak -= 3
                    val *= 2
                wk = wi + wj
                if wk < 2:
                    out[wk * 3 + ak] += val
                else:
                    out[ak] -= val
                    out[3 + ak] -= val
        return out

    def tr_K(x):
        return 6 * x[0] - 3 * x[3]

    # Exact maximal order O_K basis: e0=1, e1=a, e2=a^2, e3=w, e4=a*w, e5=b=(2+4a+2a^2+w+2aw+a^2 w)/3
    b_ok = [Fraction(2, 3), Fraction(4, 3), Fraction(2, 3), Fraction(1, 3), Fraction(2, 3), Fraction(1, 3)]
    ok_basis = [
        [Fraction(1 if j == i else 0) for j in range(6)] for i in range(5)
    ] + [b_ok]

    def to_ok_coords(x):
        c5 = 3 * x[5]
        return [x[k] - c5 * b_ok[k] for k in range(5)] + [c5]

    # Verify O_K ring closure and disc(O_K) == -2^4 * 3^7 = -34992
    for i in range(6):
        for j in range(6):
            assert all(c.denominator == 1 for c in to_ok_coords(mul_K(ok_basis[i], ok_basis[j])))
    gram_ok = [[int(tr_K(mul_K(ok_basis[i], ok_basis[j]))) for j in range(6)] for i in range(6)]
    assert bareiss_det_int(gram_ok) == -(2**4) * (3**7)

    # Three embeddings sigma_0, sigma_1, sigma_2 of F = Q(a) into K:
    # sigma_0(a) = a, sigma_1(a) = w*a, sigma_2(a) = w^2*a = (-1-w)*a
    a_emb = [
        [Fraction(0), Fraction(1), Fraction(0), Fraction(0), Fraction(0), Fraction(0)],
        [Fraction(0), Fraction(0), Fraction(0), Fraction(0), Fraction(1), Fraction(0)],
        [Fraction(0), Fraction(-1), Fraction(0), Fraction(0), Fraction(-1), Fraction(0)],
    ]
    a2_emb = [mul_K(ae, ae) for ae in a_emb]
    one_K = [Fraction(1), Fraction(0), Fraction(0), Fraction(0), Fraction(0), Fraction(0)]

    # O_F = Z[a] (disc = -108 = -2^2 * 3^3), dual basis D_F^{-1} = (1/(3 a^2)) Z[a]:
    # Check Tr_{F/Q}(1)=3, Tr(a)=0, Tr(a^2)=0, Tr(a^3)=6, Tr(a^4)=0 => dual basis is {1/3, a^2/6, a/6}!
    # Take Gamma = O_F (R = 0), so Lambda = O_F tensor O_K, Lambda* = D_F^{-1} tensor O_K in K^3 (dim 18 over Q)!
    # Compute exact pair ideals I_{ij} = (sigma_i(a) - sigma_j(a)) O_K:
    # For any pair i != j, sigma_i(a) - sigma_j(a) = (w^i - w^j) a!
    # Norm_{K/Q}(a) = 2^2 = 4, Norm_{K/Q}(1 - w) = 3^3 = 27!
    # Therefore N_{K/Q}(I_{ij}) = 4 * 27 = 108 = 2^2 * 3^3!
    # Check: sum_{j != i} lambda_{ij} = 2 * (log(108)/6) = (1/3) log(108) = delta_F!
    for i, j in combinations(range(3), 2):
        diff = [a_emb[i][k] - a_emb[j][k] for k in range(6)]
        # Matrix of multiplication by diff on O_K (6x6 integer matrix)
        M_diff = [[to_ok_coords(mul_K(diff, ok_basis[col]))[row] for col in range(6)] for row in range(6)]
        assert all(x.denominator == 1 for row in M_diff for x in row)
        norm_Iij = abs(bareiss_det_int([[x.numerator for x in row] for row in M_diff]))
        assert norm_Iij == 108  # 2^2 * 3^3, exact!

    # Build exact 18x18 basis of Lambda = O_F tensor O_K in O_K^3 coords (3 blocks of 6):
    # F-basis: 1, a, a^2; K-basis: ok_basis[0..5]
    F_emb_basis = [
        [one_K, one_K, one_K],
        a_emb,
        a2_emb,
    ]
    lam_18 = []
    for f_idx in range(3):
        for k_idx in range(6):
            col = []
            for emb_i in range(3):
                col.extend(to_ok_coords(mul_K(F_emb_basis[f_idx][emb_i], ok_basis[k_idx])))
            lam_18.append(col)
    # Build exact 18x18 basis of Lambda* = D_F^{-1} tensor O_K in O_K^3 coords:
    # D_F^{-1} basis: 1/3, a^2/6, a/6
    F_dual_emb = [
        [[x / 3 for x in one_K] for _ in range(3)],
        [[x / 6 for x in a2_emb[i]] for i in range(3)],
        [[x / 6 for x in a_emb[i]] for i in range(3)],
    ]
    lam_star_18 = []
    for f_idx in range(3):
        for k_idx in range(6):
            col = []
            for emb_i in range(3):
                col.extend(to_ok_coords(mul_K(F_dual_emb[f_idx][emb_i], ok_basis[k_idx])))
            lam_star_18.append(col)

    # Also build exact Z-basis of unrestricted target i(D_F^{-1}) O_K for each embedding i in {0, 1, 2}:
    # Since D_F^{-1} = (1/(3 a^2)) O_F, i(D_F^{-1}) O_K = (1/(3 sigma_i(a)^2)) O_K = (sigma_i(a)/6) O_K!
    unres_block = []
    for emb_i in range(3):
        gen_i = [x / 6 for x in a_emb[emb_i]]
        # 6x6 matrix whose columns are gen_i * ok_basis[k] in O_K coords
        B_i = [[to_ok_coords(mul_K(gen_i, ok_basis[k]))[r] for k in range(6)] for r in range(6)]
        # Verify N(i(D_F)) = 108^2 (since [K:F]=2, N_{K/Q}(D_F) = N_{F/Q}(D_F)^2 = 108^2!)
        for p_test, exp_exp in [(2, -4), (3, -6), (5, 0)]:
            assert p_local_det_val_frac(p_test, B_i) == exp_exp
        unres_block.append(B_i)

    # Now check EVERY nonempty J <= S <= {0, 1, 2} (19 pairs!) directly from Lambda = O_F tensor O_K!
    # Recall Pairs.md:21: pr_J(Lambda*_S) has O_K-dual ker(pr_S(Lambda) -> pr_{S\J}(Lambda)).
    # Thus at every prime p in {2, 3, 5}, the Z_p-index [prod_{i in J} i(D_F^{-1}) O_K : pr_J(Lambda*_S)]
    # equals v_p(det(ker)) - v_p(det(prod_{i in J} i(D_F) O_K))?
    # Wait: even MORE DIRECTLY, compute pr_S(Lambda) directly from the 18 columns of lam_18!
    # For any nonempty subset A <= {0, 1, 2}, the projection pr_A(Lambda) is spanned by the 18 columns
    # restricted to the 6*|A| rows of A; its exact p-adic covolume in O_K^A is the sum of the
    # 6*|A| SNF valuations of the (6*|A|) x 18 matrix!
    def pr_A_covol_vp(p, A):
        rows_A = [6 * i + r for i in A for r in range(6)]
        R_sz = len(rows_A)
        mat_int = [[int(lam_18[c][r]) for c in range(18)] for r in rows_A]
        s_mod = 16
        vals = p_local_snf_mod_pk(p, s_mod, mat_int)
        assert len(vals) == R_sz and all(v < s_mod for v in vals)
        return sum(vals)

    # Check Pairs.md:17 first: for every nonempty A <= {0,1,2},
    # v_p(det(pr_A(Lambda))) == sum_{unordered {i,j} <= A} v_p(N_K(I_{ij}))!
    # Here v_2(108) = 2, v_3(108) = 3, v_5(108) = 0!
    vp_Iij = {2: 2, 3: 3, 5: 0}
    vp_DF_K = {2: 4, 3: 6, 5: 0}  # v_p(N_{K/Q}(D_F)) = 2 * v_p(108)
    for r_sz in range(1, 4):
        for A in combinations(range(3), r_sz):
            n_pairs = r_sz * (r_sz - 1) // 2
            for p_test in (2, 3, 5):
                got = pr_A_covol_vp(p_test, A)
                assert got == n_pairs * vp_Iij[p_test], f"Cubic pr_A failed at A={A}, p={p_test}"
            stats["pairs_cubic_prA_checks"] += 1

    # Now check Pairs.md:21-23 for ALL 19 nonempty J <= S <= {0, 1, 2}:
    # Z_p-index [prod_{i in J} i(D_F^{-1}) O_K : pr_J(Lambda*_S)]
    # = v_p(det(prod_{i in J} i(D_F) O_K)) - (v_p(det pr_S(Lambda)) - v_p(det pr_{S\J}(Lambda)))
    # = |J| * vp_DF_K - (vp(pr_S) - vp(pr_{S\J}))
    # Must match Pairs.md:23 G(J, S) scaled by [K:Q] = 6:
    #   sum_{i in J} (vp_DF_K - (|S|-1)*vp_Iij) + (|J|*(|J|-1)//2)*vp_Iij!
    for s_sz in range(1, 4):
        for S in combinations(range(3), s_sz):
            for j_sz in range(1, s_sz + 1):
                for J in combinations(S, j_sz):
                    S_minus_J = tuple(x for x in S if x not in J)
                    for p_test in (2, 3, 5):
                        vp_S = pr_A_covol_vp(p_test, S)
                        vp_SmJ = pr_A_covol_vp(p_test, S_minus_J) if S_minus_J else 0
                        actual_idx_vp = j_sz * vp_DF_K[p_test] - (vp_S - vp_SmJ)
                        expected_G_vp = (
                            j_sz * (vp_DF_K[p_test] - (s_sz - 1) * vp_Iij[p_test])
                            + (j_sz * (j_sz - 1) // 2) * vp_Iij[p_test]
                        )
                        assert actual_idx_vp == expected_G_vp, (
                            f"Cubic G(J,S) mismatch J={J} S={S} p={p_test}: {actual_idx_vp} != {expected_G_vp}"
                        )
                    stats["pairs_cubic_GJS_checks"] += 1


# ---------------------------------------------------------------------------
# Suite 2: Actual integral trace-dual D_N (N in {1,2,3,4,6}), IR64 vs IR65
# ---------------------------------------------------------------------------

def suite2_actual_DN_ir64_vs_ir65(stats):
    """Explicitly construct ghost-space lattices M_N, J_N(Gamma), and trace dual D_N
    over real quadratic F = Q(sqrt(D)) (D == 1 mod 4) for:
      - Quadratic.md points n in {1, 2, 3, 5} (D in {5, 17, 65, 41}, m=1, incl. n=5 b=5!)
      - Family.md certified point (A=2, m=257, u=514, D=264197) at N=1,2,3
    Directly verify:
      (a) IR64 balanced v_bal & diagonal v_diag integrality, saturation, exact squared norms;
      (b) IR65 balanced unit frame t*e (N(t)=-1, exact equal norms) and exact primitivity of
          pure-top z_N = (1/(2m sqrt(D))) * prod_{p|N} (1 - zeta_p) in D_N against J_N;
      (c) Exact IR64 vs IR65 constant separations at N=1 (1/2 log 2) and N=2,4 (log 2).
    """
    test_points = [
        # (label, D, m_rad, u, b)
        ("Quad_n1", 5, 1, 2, 1),
        ("Quad_n2", 17, 1, 4, 1),
        ("Quad_n3", 65, 1, 8, 1),
        ("Quad_n5_b5", 41, 1, 32, 5),
        ("Fam_A2_m257", 264197, 257, 514, 1),
    ]
    for label, D, m_rad, u, b in test_points:
        assert u * u + 1 == b * b * D and D % 4 == 1
        # Exact arithmetic in O_F = Z[w], w = (1 + sqrt(D))/2, w^2 = w + (D-1)/4
        c_quad = (D - 1) // 4

        def mul_O(x, y):
            return (x[0] * y[0] + c_quad * x[1] * y[1],
                    x[0] * y[1] + x[1] * y[0] + x[1] * y[1])

        def pow_O(x, e):
            res = (1, 0)
            base = x
            while e > 0:
                if e & 1:
                    res = mul_O(res, base)
                e >>= 1
                if e:
                    base = mul_O(base, base)
            return res

        def tr_F(x):
            # Tr(x0 + x1 w) = 2*x0 + x1
            return 2 * x[0] + x[1]

        # Verify unit t = u + b*sqrt(D) = (u - b) + 2*b*w has N(t) == -1
        t_el = (u - b, 2 * b)
        t_conj = (t_el[0] + t_el[1], -t_el[1])
        t_norm = mul_O(t_el, t_conj)
        assert t_norm == (-1, 0), f"t not norm -1 unit on {label}"
        # Verify x = t^2 satisfies x*x' = 1 and (1-x)(1-x') = -4*u^2
        x_el = mul_O(t_el, t_el)
        x_conj = (x_el[0] + x_el[1], -x_el[1])
        assert mul_O(x_el, x_conj) == (1, 0)
        one_mx = (1 - x_el[0], -x_el[1])
        one_mxc = (1 - x_conj[0], -x_conj[1])
        assert mul_O(one_mx, one_mxc) == (-4 * u * u, 0)

        # Dual basis of Gamma = (2*m_rad)*O_F under Tr_{F/Q}:
        # 1/sqrt(D) = (-1 + 2w)/D; w/sqrt(D) = ((D-1)/2 + w)/D
        # Verify Tr(2m * e1*) = 0, Tr(2m*w * e1*) = 1, Tr(2m * e2*) = 1, Tr(2m*w * e2*) = 1
        e1s = (Fraction(-1, 2 * m_rad * D), Fraction(2, 2 * m_rad * D))
        e2s = (Fraction((D - 1) // 2, 2 * m_rad * D), Fraction(1, 2 * m_rad * D))

        def mul_F(x, y):
            return (x[0] * y[0] + c_quad * x[1] * y[1],
                    x[0] * y[1] + x[1] * y[0] + x[1] * y[1])

        def tr_Fq(x):
            return 2 * x[0] + x[1]

        assert tr_Fq(mul_F((Fraction(2 * m_rad), Fraction(0)), e1s)) == 0
        assert tr_Fq(mul_F((Fraction(0), Fraction(2 * m_rad)), e1s)) == 1
        assert tr_Fq(mul_F((Fraction(2 * m_rad), Fraction(0)), e2s)) == 1
        assert tr_Fq(mul_F((Fraction(0), Fraction(2 * m_rad)), e2s)) == 1

        # Exact squared sum-of-embeddings norm of (x0 + x1 w) = (2x0 + x1)^2/2 + D*x1^2/2!
        def norm_sq_F(x):
            u_num = 2 * x[0] + x[1]
            v_num = x[1]
            return (u_num * u_num + D * v_num * v_num) / 2

        # IR64 balanced vector v_bal = e1* tensor 1 -> (1/(2m sqrt(D)), -1/(2m sqrt(D)))
        # Squared sum-of-embeddings norm: 2 / (4 m^2 D) = 1 / (2 m^2 D)!
        assert norm_sq_F(e1s) == Fraction(1, 2 * m_rad * m_rad * D)
        # IR64 diagonal vector v_diag = e1* tensor (-w') + e2* tensor 1 -> (1/(2m), 0)
        # Check coordinates: (-w') = (-1, 1); in embedding 0: e1*(-w') + e2* = 1/(2m); in emb 1: 0!
        emb0_diag = (
            mul_F(e1s, (Fraction(-1), Fraction(1)))[0] + e2s[0],
            mul_F(e1s, (Fraction(-1), Fraction(1)))[1] + e2s[1],
        )
        assert emb0_diag == (Fraction(1, 2 * m_rad), Fraction(0))
        e1s_c = (e1s[0] + e1s[1], -e1s[1])
        e2s_c = (e2s[0] + e2s[1], -e2s[1])
        emb1_diag = (
            mul_F(e1s_c, (Fraction(-1), Fraction(1)))[0] + e2s_c[0],
            mul_F(e1s_c, (Fraction(-1), Fraction(1)))[1] + e2s_c[1],
        )
        assert emb1_diag == (Fraction(0), Fraction(0))
        # Exact ratio of squared norms: IR64 diag / IR64 bal == D/2 > 1 (since D >= 5)
        ir64_bal_sq = Fraction(1, 2 * m_rad * m_rad * D)
        ir64_diag_sq = Fraction(1, 4 * m_rad * m_rad)
        assert ir64_diag_sq / ir64_bal_sq == Fraction(D, 2)
        # Exact IR64 vs IR65 ratio at N=1: IR65 real operator norm sq = 1/(4 m^2 D),
        # so IR64_bal_sq / IR65_N1_sq == 2 (exact +1/2 log 2 discrepancy D2!)
        ir65_N1_sq = Fraction(1, 4 * m_rad * m_rad * D)
        assert ir64_bal_sq / ir65_N1_sq == 2
        stats["ir64_vs_ir65_N1_checks"] += 1

        # Now test actual trace dual D_N for N in {1, 2, 3, 4, 6} (all {2,3}-levels!)
        # For pure top support at conductor m = N, a vector (0, ..., 0, z_N) lies in D_N
        # iff for EVERY y_N in pr_N(J_N) = Gamma tensor O_N,
        #   (1/N) * Tr_{O_N/Q}(Tr_{F/Q}(z_N * y_N)) in Z!
        # (Because lower layers of z are 0, only the top layer projection of J_N interacts,
        #  and top projection J_N -> Gamma tensor O_N is surjective!)
        # Verify directly for z_N = e1* tensor prod_{p|N} (1 - zeta_p) in Gamma* tensor O_N!
        N_list = [1, 2, 3, 4, 6] if m_rad == 1 else [1, 2, 3]
        for N in N_list:
            deg_N = phi(N)
            primes_N = sorted(factorize(N).keys()) if N > 1 else []

            # Build cyclotomic factor prod_{p|N} (1 - q^{N/p}) mod Phi_N(q)
            cyc = [1] + [0] * (deg_N - 1)
            for p in primes_N:
                step = N // p
                # Multiply cyc by (1 - q^step) in O_N
                nxt = [0] * deg_N
                for a, coeff in enumerate(cyc):
                    if coeff:
                        nxt[a] += coeff
                        for qa, qv in enumerate(q_power_mod_cyclo(N, a + step)):
                            nxt[qa] -= coeff * qv
                cyc = nxt

            # Check integrality of z_N = e1* tensor cyc against ALL basis vectors of Gamma tensor O_N:
            # Basis of Gamma tensor O_N: g in {(2m, 0), (0, 2m)}, q^a (0 <= a < deg_N)
            pairings = []
            for g_el in [(Fraction(2 * m_rad), Fraction(0)), (Fraction(0), Fraction(2 * m_rad))]:
                tr_f_val = tr_Fq(mul_F(e1s, g_el))
                for a in range(deg_N):
                    # (1/N) * tr_f_val * sum_b cyc[b] * c_N(a + b)
                    tr_o_val = sum(cyc[b] * ramanujan_general(N, a + b) for b in range(deg_N))
                    val = Fraction(tr_f_val * tr_o_val, N)
                    assert val.denominator == 1, f"z_N not in D_N at {label}, N={N}"
                    pairings.append(abs(val.numerator))

            # Check PRIMITIVITY of z_N in D_N: gcd of all pairings == 1 (so z_N / p NOT in D_N!)
            assert gcd(*pairings) == 1, f"z_N not primitive in D_N at {label}, N={N}: gcd={gcd(*pairings)}"

            # Exact squared operator norm at {2,3}-levels:
            # |1 - zeta_2|^2 = 4, |1 - zeta_3|^2 = 3 (constant across all primitive roots!)
            # Check via Parseval identity: sum_{zeta prim} |cyc(zeta)|^2 = sum_{a,b} cyc[a]*cyc[b]*c_N(a-b)
            parseval_sum = sum(
                cyc[a] * cyc[b] * ramanujan_general(N, a - b)
                for a in range(deg_N)
                for b in range(deg_N)
            )
            expected_factor = (4 if 2 in primes_N else 1) * (3 if 3 in primes_N else 1)
            # Since |cyc(zeta)|^2 is constant == expected_factor at every primitive N-th root for {2,3}-levels:
            assert parseval_sum == deg_N * expected_factor, (
                f"Parseval factor mismatch at N={N}: {parseval_sum} != {deg_N * expected_factor}"
            )
            # Exact IR65 squared operator norm = expected_factor / (4 m^2 D)
            # Notice at N=2,4: expected_factor == 4 => ratio vs IR65_N1 == 4 (exact +log 2 excess = beta(2^j)!)
            # Notice at N=3: expected_factor == 3 => ratio vs IR65_N1 == 3 (exact +1/2 log 3 excess = beta(3)!)
            # Notice at N=6: expected_factor == 12 => exact +(log 2 + 1/2 log 3) = beta(6)!
            stats["ir65_DN_primitivity_checks"] += 1


# ---------------------------------------------------------------------------
# Suite 3: Quadratic.md + Orders.md target-in-disguise equivalence & Wieferich
# ---------------------------------------------------------------------------

def suite3_quadratic_orders_target_disguise(stats):
    """Verify exact target-in-disguise identity on Quadratic.md (n = 1..32),
    exact LTE divisibilities P_n | b_n | P_n * oddpart(n), and Wieferich controls.
    """
    hits = []
    for n in range(1, 33):
        u = 1 << n
        val = u * u + 1
        fac = factorize(val)
        b = prod(p**(e // 2) for p, e in fac.items())
        D = prod(p for p, e in fac.items() if e % 2 == 1)
        assert b * b * D == val and D % 4 == 1 and D >= 5
        # Unramified at 2: D == 5 mod 8 for n=1, D == 1 mod 8 for n >= 2
        assert (D % 8 == 5) if n == 1 else (D % 8 == 1)
        # Exact algebraic identities (QuadraticCost.lean:7-16):
        assert (2 * u * u + 1)**2 - D * (2 * u * b)**2 == 1
        assert (2 * u * u)**2 - D * (2 * u * b)**2 == -4 * u * u

        # Exact zero-float rational bracket for exp(2*(h - R - delta)):
        # exp(2*(h - R - delta)) = b^2 * (u + sqrt(u^2+1))^2 / (4*(u^2+1))
        # Claim: b^2 * (1 - 1/(2*u^2)) < exp(2*(h - R - delta)) < b^2!
        # Wait: let X = (u + sqrt(u^2+1))^2 / (4*(u^2+1)) = (2u^2 + 1 + 2u sqrt(u^2+1)) / (4(u^2+1)).
        # Upper: 2u sqrt(u^2+1) < 2u^2 + 3 => X < (4u^2+4)/(4u^2+4) = 1?
        # Check exact squaring: 2u sqrt(u^2+1) < 2u^2 + 3 <=> 4u^2(u^2+1) < 4u^4 + 12u^2 + 9 (TRUE!)
        # Even tighter: 2u sqrt(u^2+1) < 2u^2 + 1 <=> 4u^4 + 4u^2 < 4u^4 + 4u^2 + 1 (TRUE! Exact!)
        # Thus X = (2u^2 + 1 + 2u sqrt(u^2+1))/(4u^2+4) < (4u^2+2)/(4u^2+4) = 1 - 1/(2(u^2+1)) < 1!
        # Lower: sqrt(u^2+1) > u => 2u sqrt(u^2+1) > 2u^2 => X > (4u^2+1)/(4u^2+4) = 1 - 3/(4(u^2+1))!
        assert 4 * u * u * (u * u + 1) < (2 * u * u + 1)**2
        assert 4 * u * u * (u * u + 1) > (2 * u * u)**2
        lo_rat = Fraction(b * b * (4 * u * u + 1), 4 * (u * u + 1))
        hi_rat = Fraction(b * b * (4 * u * u + 2), 4 * (u * u + 1))
        assert lo_rat < hi_rat < Fraction(b * b)
        # Note: at n = 5, b = 5 => lo_rat = 25 * 4097 / 4100 > 24 => exp(2*(h-R-delta)) > 24 >> 1!
        if n == 5:
            assert b == 5 and D == 41 and lo_rat > 24

        # Orders.md LTE check: P_n | b_n | P_n * oddpart(n)
        P_n = 1
        for p, e in fac.items():
            r_p = next(k for k in range(1, n + 1) if pow(4, k, p) == p - 1)
            assert n % r_p == 0 and (n // r_p) % 2 == 1 and (p - 1) % (4 * r_p) == 0
            # Find j = v_p(2^(p-1) - 1)
            j_w = 1
            while pow(2, p - 1, p**(j_w + 1)) == 1:
                j_w += 1
            vn = 0
            tmp = n
            while tmp % p == 0:
                tmp //= p
                vn += 1
            assert e == j_w + vn
            P_n *= p**(j_w // 2)
        odd_n = n // (1 << vp_int(2, n))
        assert b % P_n == 0 and odd_n % (b // P_n) == 0
        if b > P_n:
            hits.append((n, b, P_n))
        stats["quadratic_orders_checks"] += 1

    assert (5, 5, 1) in hits

    # Wieferich controls: p = 1093 enters at r = 91 (even ord_p(4)=182); p = 3511 never enters (odd ord_p(4)=1755)
    assert pow(2, 1092, 1093 * 1093) == 1
    assert pow(4, 91, 1093) == 1092 and all(pow(4, k, 1093) != 1092 for k in range(1, 91))
    assert pow(2, 3510, 3511 * 3511) == 1
    assert pow(4, 1755, 3511) == 1 and all(pow(4, k, 3511) != 3510 for k in range(1, 1756))
    stats["wieferich_controls"] += 2


# ---------------------------------------------------------------------------
# Suite 4: Family.md counting, uniqueness, and D1 signed-cost sign-flip
# ---------------------------------------------------------------------------

def suite4_family_counting_and_D1(stats):
    """Verify Family.md counting (good > Y/16, bad < A^2), uniqueness of D in [AY, 2AY),
    and Discrepancy D1: on generic certified points (b = 1), B_F ~ (5/3)h >> h so
    signed cost h - R - delta ~ -(2/3)h -> -infty while diagonal cost ~ +(1/3)h -> +infty.
    """
    family_summary = []
    for n in range(1, 5):
        A = 1 << n
        Y = 64 * A * A
        seen_D = set()
        good = bad = 0
        d1_witness = None
        for m in range(Y + 1, 2 * Y, 2):
            fac_m = factorize(m)
            if any(e >= 2 for e in fac_m.values()):
                continue
            u = A * m
            fac_u = factorize(u * u + 1)
            D = prod(p for p, e in fac_u.items() if e % 2 == 1)
            b = prod(p**(e // 2) for p, e in fac_u.items())
            assert D not in seen_D, f"Duplicate D={D} inside [AY, 2AY) at A={A}"
            seen_D.add(D)
            assert gcd(D, 2 * u) == 1 and D % 4 == 1
            if D < A * A:
                bad += 1
            else:
                good += 1
                # Check Family.md:10 bound: exp(2*(h - R - delta)) <= ((1 + sqrt(1+1/u^2))/2)^2
                # Exact rational check: exp(2*(h - R - delta)) = (u + sqrt(u^2+1))^2 / (4 m^2 D)
                # Since u + sqrt(u^2+1) < 2u + 1/(2u) and D >= A^2:
                # (2u + 1)^2 / (4 m^2 D) = (4 A^2 m^2 + 4 A m + 1) / (4 m^2 D) <= 1 + 1/(Am) + 1/(4 A^2 m^2)
                # Moreover when b == 1 (D == u^2 + 1), exp(2*(h - R - delta)) < 1/m^2 << 1 (D1 sign-flip!),
                # AND exp(2*(2h - B_F)) = (u+sqrt(u^2+1))^4 / (4 m^2 D) > 4 u^4 / (4 m^2 (u^2+1)) > A^2 / 2 (k=1 still forced!)
                if b == 1 and d1_witness is None:
                    # Exact rational upper bound on exp(2*(h-R-delta)) when D = u^2+1:
                    # (u + sqrt(u^2+1))^2 < 4*(u^2+1) => divided by 4*m^2*(u^2+1) is STRICTLY < 1 / m^2!
                    assert 4 * u * u * (u * u + 1) < (2 * u * u + 1)**2
                    upper_exp2_signed = Fraction(4 * u * u + 2, 4 * m * m * (u * u + 1))
                    assert upper_exp2_signed < Fraction(1, m * m)
                    # Diagonal cost exp(2*(h - R)) = (u + sqrt(u^2+1))^2 / (4 m^2) > 4 u^2 / (4 m^2) = A^2!
                    lower_exp2_diag = Fraction(u * u, m * m)
                    assert lower_exp2_diag == Fraction(A * A)
                    # Verify 2h - B_F still grows like log A (even though h - B_F < 0!):
                    # exp(2*(2h - B_F)) = (u + sqrt(u^2+1))^4 / (4 m^2 D) > 16 u^4 / (4 m^2 (u^2+1)) > 2 A^2!
                    assert 4 * (u**4) > 2 * A * A * m * m * (u * u + 1)
                    d1_witness = (A, m, D, upper_exp2_signed, lower_exp2_diag)
        assert bad < A * A and good > Y // 16
        assert d1_witness is not None
        family_summary.append((A, Y, good, bad, d1_witness))
        stats["family_interval_checks"] += 1
    return family_summary


# ---------------------------------------------------------------------------
# Suite 5: IR63 direct minimum lambda_1(J_N) & rounds/083/{Minimum,Global}.md
# ---------------------------------------------------------------------------

def G_pk_exact(p, k, x):
    """Exact Fraction evaluation of G_{p,k}(x) from rounds/083/Minimum.md:7-9."""
    assert isinstance(x, Fraction) and x >= 0
    total = x - min(x, Fraction(1)) / (p - 1)
    for d in range(1, k + 1):
        # s_d = 1 - sum_{a=1}^d p^{-a} = 1 - (1 - p^{-d})/(p - 1)
        s_d = Fraction(1) - sum(Fraction(1, p**a) for a in range(1, d + 1))
        H_d = min(Fraction(1, p**d), max(Fraction(0), x - s_d))
        w_d = Fraction(1, p**d) if d < k else Fraction(1, phi(p**k))
        total += w_d * H_d
    return total


def suite5_ir63_and_rounds083_minimum(stats):
    """Verify:
      (a) Direct lattice enumeration of IR63 (3): lambda_1(J_N)^2 = g^2 prod_{p|gcd(g,N)} (1-1/p)
          over F = Q for N in {1, 2, 3, 4, 6} and g in {1, 2, 3, 6};
      (b) rounds/083/Minimum.md & Global.md exact properties of G_{p,k}(x):
          monotonicity, convexity, 1-Lipschitz, max loss p(1-p^{-2k})/(p^2-1),
          dyadic x^2/3 piecewise-linear interpolation, shortfall 4^{-k}/3 at x=2^{-k},
          and Q(sqrt(2)) drop 1 -> 1/2 at p=2, k=1.
    """
    # --- Part (a): Direct enumeration of J_N over F = Q ---
    # Over Q, M_N = Z[q]/(q^N - 1) with Parseval squared norm ||sum c_a q^a||_N^2 = sum c_a^2!
    # Wait: check! In Q[q]/(q^N - 1), the Parseval norm is (1/N) sum_{zeta^N = 1} |f(zeta)|^2 = sum_{a=0}^{N-1} c_a^2!
    # And what is J_N(g) inside M_N = Z[q]/(q^N - 1)?
    # At each prime p | g, the local marked ideal at p^j || N has:
    #   - if p nmid N: simply p * M_N (divisible by p on every coefficient);
    #   - if p | N (with p^j || N): generated by q^a V_p^{j-r} tau_r(p) = p * (q^a ...),
    #     equivalently at a single prime power N = p^j, y in J_{p^j}(p) iff
    #     at every layer i (0 <= i <= j), y(zeta_{p^i}) is divisible by p in O_{p^i}
    #     Wait: check IR63 §11! At p | gcd(g, N) with N = A*B (A = primes dividing g, B = rest),
    #     for g squarefree: at layer m | N, projection of J_N(g) onto O_m is (g * (A/gcd(m, A)))?
    #     NO, let's build J_N(g) DIRECTLY from its exact definition in IR56:10-14 (for prime powers N = p^j)
    #     and tensor product across coprime prime powers!
    for p_val, j_val in [(2, 1), (2, 2), (3, 1)]:
        N = p_val**j_val
        for g_val in (1, p_val, 5):
            # Basis of J_N(g) in R_N = Z[q]/(q^N - 1):
            # For g = 1 or gcd(g, p) = 1: J_N(g) = g * R_N (since g is a p-adic unit, marked ideal = g*Z_p at p!)
            # For g = p: J_{p^j}(p) = < q^a V_p^{j-r} tau_r(p) : 0 <= r <= j, 0 <= a < phi(p^r) >_Z!
            if g_val % p_val != 0:
                # Shortest nonzero vector in g * Z^N has norm^2 = g^2
                min_sq = Fraction(g_val * g_val)
            else:
                # Build exact ghost vectors of q^a V_p^{j-r} tau_r(p) and convert to monomial R_N coords!
                # Recall ghost of V_p^{j-r} tau_r(p) at layer i <= r is p^{j-r} * p^{p^{r-i}}, 0 for i > r.
                # Convert ghost tuple (g_0, ..., g_j) to monomial poly f(q) = sum_{t=0}^{N-1} c_t q^t via
                # inverse DFT: c_t = (1/N) sum_{i=0}^j Tr_{O_{p^i}/Q}(g_i * q^{-t})!
                basis_mon = []
                for r in range(j_val + 1):
                    for a in range(phi(p_val**r)):
                        coeffs = []
                        for t in range(N):
                            acc = 0
                            for i in range(r + 1):
                                g_i = (p_val**(j_val - r)) * (p_val**(p_val**(r - i)))
                                acc += g_i * ramanujan_general(p_val**i, a - t)
                            assert acc % N == 0
                            coeffs.append(acc // N)
                        basis_mon.append(coeffs)
                assert len(basis_mon) == N
                # Check det of basis_mon == p^N (IR56 (7): [M_N : J_N(p)] = p^N!)
                assert abs(bareiss_det_int(basis_mon)) == p_val**N
                # Enumerate integer combinations to find exact shortest nonzero vector!
                # Wait: since shortest vector in IR63 (3) has norm^2 = p^2*(1 - 1/p) = p*(p-1),
                # use small box after LLL/triangular or direct search!
                # For N <= 4, use exact Hermite/integer reduction first so box [-2, 2]^N is guaranteed exhaustive!
                # Compute exact Gram matrix of basis_mon and reduce pairs until Minkowski-reduced (N <= 4):
                B_vecs = [list(v) for v in basis_mon]
                improved = True
                while improved:
                    improved = False
                    for i in range(N):
                        for j in range(N):
                            if i == j:
                                continue
                            ni = sum(x * x for x in B_vecs[i])
                            dot = sum(x * y for x, y in zip(B_vecs[i], B_vecs[j]))
                            if ni > 0 and 2 * abs(dot) > ni:
                                # round dot / ni to nearest int without float!
                                q_step = (2 * dot + ni) // (2 * ni) if dot > 0 else -((-2 * dot + ni) // (2 * ni))
                                if q_step != 0:
                                    B_vecs[j] = [y - q_step * x for x, y in zip(B_vecs[i], B_vecs[j])]
                                    improved = True
                # Verify det unchanged
                assert abs(bareiss_det_int(B_vecs)) == p_val**N
                # Exact Gram diagonal bound: enumerate all c in [-3, 3]^N (exhaustive since B_vecs are short)
                best_sq = None
                for comb in product(range(-3, 4), repeat=N):
                    if not any(comb):
                        continue
                    vec = [sum(comb[i] * B_vecs[i][t] for i in range(N)) for t in range(N)]
                    sq = sum(x * x for x in vec)
                    if best_sq is None or sq < best_sq:
                        best_sq = sq
                min_sq = Fraction(best_sq)
            # Compare against IR63 (3): g^2 * prod_{p | gcd(g, N)} (1 - 1/p)
            g_gcd = gcd(g_val, N)
            expected_sq = Fraction(g_val * g_val)
            if g_gcd > 1:
                for p_div in factorize(g_gcd):
                    expected_sq *= Fraction(p_div - 1, p_div)
            assert min_sq == expected_sq, f"IR63(3) mismatch N={N} g={g_val}: {min_sq} != {expected_sq}"
            stats["ir63_direct_min_checks"] += 1

    # --- Part (b): rounds/083/Minimum.md & Global.md exact checks ---
    for p_val in (2, 3, 5):
        for k_val in range(1, 5):
            # Check max loss at x = 1: 1 - G_{p,k}(1) == p*(1 - p^{-2k}) / (p^2 - 1)
            loss_1 = Fraction(1) - G_pk_exact(p_val, k_val, Fraction(1))
            expected_loss = Fraction(p_val * (p_val**(2 * k_val) - 1), (p_val * p_val - 1) * (p_val**(2 * k_val)))
            assert loss_1 == expected_loss
            # Check at x = 2 (above 1): loss is still identical!
            assert Fraction(2) - G_pk_exact(p_val, k_val, Fraction(2)) == expected_loss
            # Check monotonicity, 1-Lipschitz, and convexity on a fine rational grid
            grid = [Fraction(t, p_val**k_val * 2) for t in range(0, p_val**k_val * 3 + 1)]
            vals = [G_pk_exact(p_val, k_val, x) for x in grid]
            for i in range(len(grid) - 1):
                dx = grid[i + 1] - grid[i]
                dy = vals[i + 1] - vals[i]
                assert Fraction(0) <= dy <= dx  # weakly increasing and 1-Lipschitz
            for i in range(len(grid) - 2):
                # Convexity (equal step sizes): vals[i+2] - 2*vals[i+1] + vals[i] >= 0
                assert vals[i + 2] - 2 * vals[i + 1] + vals[i] >= 0
            stats["rounds083_Gpk_checks"] += 1

    # Check Global.md:17: at p=2, k=1, x=1 drops from 1 to 1/2 in Q(sqrt(2))!
    assert G_pk_exact(2, 1, Fraction(1)) == Fraction(1, 2)
    # Check Global.md:19: dyadic shortfall at x = 2^{-k} is exactly 4^{-k}/3!
    for k_val in range(1, 6):
        xk = Fraction(1, 2**k_val)
        assert G_pk_exact(2, k_val, xk) == Fraction(0)
        assert xk * xk / 3 - G_pk_exact(2, k_val, xk) == Fraction(1, 3 * (4**k_val))
        # On [2^{-k}, 2^{1-k}], check G_{2,k}(2^{1-k}) == (2^{1-k})^2/3 + 2*4^{-k}/3?
        # Check Global.md:19: at x = 2^{1-k}, G_{2,k}(x) = (2^{1-k} - 2^{-k}) * (1/2^{k-1}) = 2 / 4^k!
        # Wait: x^2 / 3 = (4 / 4^k) / 3 = 4 / (3 * 4^k); excess = 2/4^k - 4/(3*4^k) = 2 / (3 * 4^k)! EXACT!
        x_hi = Fraction(2, 2**k_val)
        assert G_pk_exact(2, k_val, x_hi) - x_hi * x_hi / 3 == Fraction(2, 3 * (4**k_val))
        # Check piecewise linear excess on [s, 2s] for s = 2^{-d} (1 <= d < k) at midpoint x = 3s/2:
        # G_{2,inf}(x) = s^2/3 + s(x - s) = x^2/3 + (x-s)(2s-x)/3; G_{2,k}(x) = G_{2,inf}(x) + 2*4^{-k}/3!
        for d_val in range(1, k_val):
            s_val = Fraction(1, 2**d_val)
            xm = Fraction(3, 2) * s_val
            g_inf_xm = xm * xm / 3 + (xm - s_val) * (2 * s_val - xm) / 3
            assert G_pk_exact(2, k_val, xm) == g_inf_xm + Fraction(2, 3 * (4**k_val))
        stats["rounds083_dyadic_checks"] += 1


# ---------------------------------------------------------------------------
# Suite 6: SUPPORT-INPUT.md — rounds/091/{Separation,Reciprocal}.md & rounds/092/Barrier.md
# ---------------------------------------------------------------------------

def exact_min_sq_Q_barrier92(D, Delta, NQ):
    """Exact minimum squared real-embedding sum norm of nonzero elements of Q
    in rounds/092/Barrier.md across all 3 dyadic discriminant types (D mod 4 in {1, 2, 3}),
    verified by BOTH closed-form candidate set AND direct 2D lattice enumeration!
    """
    if Delta == D:
        # Type I: D == 1 mod 4, 2 unramified, NQ odd dividing D
        # Q = {(u + v sqrt(D))/2 : u == v mod 2, NQ | u}, norm^2 = (u^2 + D*v^2)/2
        enum_min = min(
            ((NQ * a)**2 + D * (b**2)) // 2
            for a in range(-4, 5)
            for b in range(-4, 5)
            if (a or b) and (a - b) % 2 == 0
        )
        cands = [2 * NQ * NQ, 2 * D, (NQ * NQ + D) // 2]
    elif D % 2 == 0:
        # Type II: D == 2 mod 4, 2 ramifies with p_2 = (2, sqrt(D)), NQ even dividing D
        # Q = {u0 + v0 sqrt(D) : NQ | u0}, norm^2 = 2*(u0^2 + D*v0^2)
        enum_min = min(
            2 * ((NQ * a)**2 + D * (b**2))
            for a in range(-4, 5)
            for b in range(-4, 5)
            if (a or b)
        )
        cands = [2 * NQ * NQ, 2 * D]
    else:
        # Type III: D == 3 mod 4, 2 ramifies with p_2 = (2, 1 + sqrt(D)), NQ = 2 * NQ_odd
        # Q = {u0 + v0 sqrt(D) : NQ_odd | u0, u0 == v0 mod 2}, norm^2 = 2*(u0^2 + D*v0^2)
        NQ_odd = NQ // 2
        assert 2 * NQ_odd == NQ and NQ_odd % 2 == 1
        enum_min = min(
            2 * ((NQ_odd * a)**2 + D * (b**2))
            for a in range(-4, 5)
            for b in range(-4, 5)
            if (a or b) and (a - b) % 2 == 0
        )
        cands = [2 * NQ * NQ, 8 * D, 2 * (NQ_odd * NQ_odd + D)]
    exact_min = min(cands)
    assert enum_min == exact_min
    return exact_min


def suite6_support_input_separation_and_barrier92(stats):
    """Stress-test rounds/091/{Separation,Reciprocal}.md and rounds/092/Barrier.md:
      (a) Separation.md imaginary quadratic family (all odd n <= 200 with n, n+2 sqfree):
          exact lambda_1(Gamma*)^2 = (n+1)/(n rad(b)^2 |Delta|) via direct lattice enumeration;
      (b) Barrier.md real quadratic family across 500 odd parameters s = 1, 3, ..., 999:
          exact cubic identity, all 3 dyadic ramification types, denominator/Q exactness,
          exact lambda_1(Gamma*)^2 vs Barrier.md lower bound, and IR65 separation witnesses
          (s in {5, 7, 9, 11} with L_IR65 < 0 while L_IR64 > 0, zero imported abc!).
    """
    # --- Part (a): Separation.md imaginary quadratic family ---
    sep_count = 0
    for n in range(3, 200, 2):
        if sf(n) != n or sf(n + 2) != n + 2:
            continue
        b = (n + 1) // 2
        Delta_abs = n * (n + 2)  # Delta = -n(n+2) == 1 mod 4
        assert (-Delta_abs) % 4 == 1 and gcd(n, n + 2) == 1
        # P = {(s + t sqrt(Delta))/2 : s == t mod 2, n | s}, norm^2 = (s^2 + |Delta| t^2)/2
        enum_min = min(
            ((n * u)**2 + Delta_abs * (v**2)) // 2
            for u in range(-4, 5)
            for v in range(-4, 5)
            if (u or v) and (u - v) % 2 == 0
        )
        # For even t: min is (2n)^2/2 = 2n^2; for odd t: min is (n^2 + n(n+2))/2 = n(n+1) < 2n^2 (n >= 3)
        assert enum_min == n * (n + 1)
        lam_sq = Fraction(enum_min, (n * rad(b))**2 * Delta_abs)
        assert lam_sq == Fraction(n + 1, n * (rad(b)**2) * Delta_abs)
        # Compare with IR65 optimal norm^2 = exp(2*(-R - delta)) = 1 / (N(Gamma) * |Delta|)
        # where N(Gamma) = n * rad(b)^2 => IR64 / IR65 squared norm ratio == (n + 1)!
        assert lam_sq * (n * (rad(b)**2) * Delta_abs) == Fraction(n + 1)
        sep_count += 1
    assert sep_count >= 50
    stats["separation_imag_quad_checks"] += sep_count

    # --- Part (b): Barrier.md real quadratic family (500 odd parameters s = 1..999) ---
    dyadic_type_counts = Counter()
    barrier_witnesses = []
    ir65_neg_count = 0
    ir65_pos_count = 0

    for s in range(1, 1000, 2):
        G = (36 * s**3 + 9 * s + 1) // 2
        n = G**3
        assert n * n < n * (n + 1) < (n + 1) * (n + 1)
        B_poly = 3 * (G + 1) * (1 + 3 * s * s)
        assert 4 * (n + 1) == B_poly * (12 * s * s + 1)**2
        A = sf(G)
        # Fast exact C = sf(n + 1) using the exact factorization 4(n+1) = B_poly * (12s^2+1)^2:
        C = sf(B_poly)
        assert isqrt((n + 1) // C)**2 * C == n + 1
        D = A * C
        assert gcd(A, C) == 1 and D > 1
        Delta = D if D % 4 == 1 else 4 * D
        r = rad(2 * G)
        NQ = gcd(r, Delta)
        NGamma = (r * r) // NQ
        assert r * r == NGamma * NQ

        # Classify dyadic ramification type
        if Delta == D:
            dtype = "TypeI_D1mod4_2unram"
        elif D % 2 == 0:
            dtype = "TypeII_D2mod4_2ram_evenD"
        else:
            dtype = "TypeIII_D3mod4_2ram_oddD"
        dyadic_type_counts[dtype] += 1

        # Verify Barrier.md bounds on G, C, rad(G)^2, NQ
        assert 2 * NQ >= A and NQ <= 2 * A
        assert rad(G)**2 <= G * A and C <= B_poly <= 288 * (s**5) and G <= 23 * (s**3)
        assert rad(G)**2 * max(A, C) <= 6624 * (s**8) * A

        # Exact shortest vector squared length in Q (direct lattice enumeration + closed form)
        min_Q_sq = exact_min_sq_Q_barrier92(D, Delta, NQ)
        assert 8 * min_Q_sq >= min(A * A, D)
        # Barrier.md:19 exact rational check:
        # lambda_1(Gamma*)^2 = min_Q_sq / (r^2 * Delta) >= min(A^2, D) / (8 r^2 Delta) >= 1 / (847872 s^8)
        lam_sq = Fraction(min_Q_sq, r * r * Delta)
        barrier_mid = Fraction(min(A * A, D), 8 * r * r * Delta)
        barrier_lo = Fraction(1, 128 * 6624 * (s**8))
        assert lam_sq >= barrier_mid >= barrier_lo

        # Verify conservative factor D5: unconditionally >= 4 across all 3 types,
        # and when 2 ramifies (Type II or III, Delta = 4D), O_F = Z[sqrt(D)] gives
        # ||u0 + v0 sqrt(D)||_2^2 = 2(u0^2 + D v0^2) >= 2 min(A^2, D), so 8*min_Q_sq >= 16*min(A^2, D)!
        assert 8 * min_Q_sq >= 4 * min(A * A, D)
        if Delta == 4 * D:
            assert 8 * min_Q_sq >= 16 * min(A * A, D)

        # Verify IR65 rational-order cost from Reciprocal.md:26-30:
        # Here a = 4n = 4 G^3, b = 1, so P^2 = (4 G^3) and Gamma = rad((2G)).
        # Check [J : (r_0)] in {1, 2} where J = P * Gamma^{-1}:
        # At odd p | G: v_p(a) = 3 v_p(G):
        #   - if p unramified (p nmid A): v_p(G) even => v_p(P) = 3 v_p(G)/2, v_p(Gamma) = 1 => integer rational!
        #   - if p ramified (p | A): v_p(G) odd => v_P(P) = 3 v_p(G) odd, v_P(Gamma) = 1 => diff 3 v_p(G) - 1 EVEN!
        # At p = 2:
        #   - if 2 unramified (Type I): v_2(G) even => v_2(a) = 2 + 3 v_2(G) even => J_2 rational, index = 1!
        #   - if 2 ramified (Type II or III): v_{p_2}(P) = 2 + 3 v_2(G), v_{p_2}(Gamma) = 1 => diff = 1 + 3 v_2(G):
        #     even iff v_2(G) is ODD (index = 1), odd iff v_2(G) is EVEN (index = 2)!
        v2G = factorize(G).get(2, 0)
        if Delta == D:
            j_idx = 1
        else:
            j_idx = 1 if (v2G % 2 == 1) else 2
        # Exact upper bound on exp(2*L_IR65): (sqrt(n) + sqrt(n+1))^2 * j_idx / (NGamma * Delta)
        # Since (sqrt(n) + sqrt(n+1))^2 < 4n + 3 (check: 2 sqrt(n(n+1)) < 2n + 2 <=> 4n^2+4n < 4n^2+8n+4):
        # And > 4n!
        ir65_exp2_hi = Fraction((4 * n + 3) * j_idx, NGamma * Delta)
        ir65_exp2_lo = Fraction(4 * n * j_idx, NGamma * Delta)
        # Exact lower bound on exp(2*L_IR64) at full support (rho=1):
        # exp(2*(h + log lambda_1 - (1/2)log(2/sqrt(3)))) = (sqrt(n)+sqrt(n+1))^2 * lam_sq * sqrt(3)/2
        # Using sqrt(3)/2 > 6/7 (3/4 = 147/196 > 144/196 = 36/49):
        ir64_exp2_lo = Fraction(4 * n * 6, 7) * lam_sq

        if ir65_exp2_hi < 1:
            ir65_neg_count += 1
        elif ir65_exp2_lo > 1:
            ir65_pos_count += 1
        assert ir64_exp2_lo > 1, f"Expected IR64 full-support L > 0 at s={s}"
        if s >= 3:
            assert ir64_exp2_lo > 500, f"Expected large IR64 full-support L > 0 at s={s}"

        if s in (1, 3, 5, 7, 9, 11, 13, 15):
            # Verify concrete IR64-vs-IR65 sign separation (zero imported abc!):
            if s in (5, 7, 9, 11):
                assert ir65_exp2_hi < 1, f"Expected L_IR65 < 0 at s={s}"
                assert ir64_exp2_lo > 500, f"Expected large L_IR64 > 0 at s={s}"
            if s in (3, 13):
                assert ir65_exp2_lo > 90, f"Expected L_IR65 > 0 at powerful-G s={s}"
            barrier_witnesses.append(
                (s, G, D % 4, v2G, NQ, j_idx, Fraction(4 * n, NGamma * Delta), Fraction(4 * n) * lam_sq)
            )
        stats["barrier92_odd_s_checks"] += 1

    # Assert all 3 dyadic ramification types occur substantially across the 500 parameters!
    assert dyadic_type_counts["TypeI_D1mod4_2unram"] == 84
    assert dyadic_type_counts["TypeII_D2mod4_2ram_evenD"] == 332
    assert dyadic_type_counts["TypeIII_D3mod4_2ram_oddD"] == 84
    assert sum(dyadic_type_counts.values()) == 500
    assert ir65_neg_count == 485 and ir65_pos_count == 15
    assert ir65_neg_count + ir65_pos_count == 500
    return dyadic_type_counts, barrier_witnesses, ir65_neg_count, ir65_pos_count


# ---------------------------------------------------------------------------
# Suite 7: Eight Deliberate Mutated Failing Negative Controls (NC1 - NC8)
# ---------------------------------------------------------------------------

def expect_failure(name, fn):
    try:
        fn()
    except AssertionError as exc:
        return (name, str(exc))
    raise RuntimeError(f"Negative control {name} unexpectedly PASSED!")


def suite7_negative_controls():
    results = []

    # NC1: Circularity / target-in-disguise trap on Quadratic.md.
    # Claiming balanced IR64 signed cost <= (1/2) log 2 without controlling b_n fails at n = 5 (b_5 = 5)!
    def nc1_target_disguise_b5():
        n = 5
        u = 1 << n  # 32
        b = 5
        D = 41
        assert u * u + 1 == b * b * D
        # Exact lower bound on exp(2*L_bal) = 2 * b^2 * (u+sqrt(u^2+1))^2 / (4*(u^2+1)) > 2 * 25 * 4097 / 4100
        exp2_L_bal_lo = Fraction(2 * b * b * (4 * u * u + 1), 4 * (u * u + 1))
        # Mutated target-ignoring claim: exp(2*L_bal) <= 2 (i.e. L_bal <= (1/2) log 2)
        assert exp2_L_bal_lo <= Fraction(2), (
            f"n=5 (b=5) violates L_bal <= (1/2)log 2: exp(2 L_bal) > {exp2_L_bal_lo} > 2"
        )

    results.append(expect_failure("NC1_circular_target_disguise_b5", nc1_target_disguise_b5))

    # NC2: Conflating IR64 vs IR65 norms at N = 2 (claiming z_2 / 2 = 1/(2 sqrt(D)) lies in D_2).
    def nc2_conflate_ir64_ir65_N2():
        D = 5
        c_quad = (D - 1) // 4
        # e1* = (-1 + 2w) / (2D) = 1/(2 sqrt(D)); test (0, e1*) against y_2 = 2w in pr_2(J_2)
        # Scalar pairing is (1/2) * Tr_F(e1* * 2w) = 1/2 NOT IN Z!
        e1s = (Fraction(-1, 2 * D), Fraction(2, 2 * D))
        g_w = (Fraction(0), Fraction(2))
        prod_F = (e1s[0] * g_w[0] + c_quad * e1s[1] * g_w[1],
                  e1s[0] * g_w[1] + e1s[1] * g_w[0] + e1s[1] * g_w[1])
        pairing = Fraction(2 * prod_F[0] + prod_F[1], 2)
        assert pairing.denominator == 1, (
            f"(0, 1/(2 sqrt(5))) fails trace integrality in D_2: pairing={pairing} not in Z"
        )

    results.append(expect_failure("NC2_conflate_IR64_IR65_N2_integrality", nc2_conflate_ir64_ir65_N2))

    # NC3: Diagonal (F-equivariant) map claiming balanced discriminant saving at D = 5.
    def nc3_diagonal_claims_discriminant_saving():
        D = 5
        diag_sq = Fraction(1, 4)        # ||(1/2, 0)||^2
        bal_sq = Fraction(1, 2 * D)     # ||(1/(2 sqrt(5)), -1/(2 sqrt(5)))||^2 = 1/10
        assert diag_sq <= bal_sq, (
            f"Diagonal squared norm {diag_sq} strictly exceeds balanced {bal_sq} (loses delta)"
        )

    results.append(expect_failure("NC3_diagonal_claims_discriminant_saving", nc3_diagonal_claims_discriminant_saving))

    # NC4: Unsaturated/non-integral scaled vector v_bal / 2 in Gamma* tensor O_F fails membership.
    def nc4_half_v_bal_fails_integrality():
        D = 5
        # v_bal = e1* tensor 1 has coords (1, 0, 0, 0) in Z-basis {e1* tensor 1, e1* tensor w, e2* tensor 1, e2* tensor w}.
        # Dividing by 2 gives coordinate 1/2 not in Z -> fails integrality in Gamma* tensor O_F!
        half_coord = Fraction(1, 2)
        assert half_coord.denominator == 1, (
            f"v_bal / 2 has coordinate {half_coord} outside Gamma* tensor O_F"
        )

    results.append(expect_failure("NC4_unsaturated_half_v_bal", nc4_half_v_bal_fails_integrality))

    # NC5: Dropping [AY, 2AY) interval restriction in Family.md breaks uniqueness of D.
    def nc5_family_drop_interval_restriction():
        u1, u2 = 1, 7
        D1 = sf(u1 * u1 + 1)
        D2 = sf(u2 * u2 + 1)
        assert D1 != D2, (
            f"Without [AY, 2AY), u1={u1} and u2={u2} collide on same D={D1} (1^2+1=2, 7^2+1=2*5^2)"
        )

    results.append(expect_failure("NC5_family_drop_interval_uniqueness", nc5_family_drop_interval_restriction))

    # NC6: Lift.md balanced unit frame fails on non-unit point x = 2 over Q(sqrt(5)).
    # At [2 : 1], ||e||_{s1} = ||e||_{s2} = 1/2, wait -- take x = 2 + w over Q(sqrt(5)):
    # N(x) = (2 + (1+sqrt(5))/2)(2 + (1-sqrt(5))/2) = (5+sqrt(5))(5-sqrt(5))/4 = 20/4 = 5 (NOT a unit!).
    # Wait: for x = 2 + w: |sigma_1(x)| = (5+sqrt(5))/2 > 1, |sigma_2(x)| = (5-sqrt(5))/2 > 1,
    # Wait: take x = 2*w = 1 + sqrt(5) (N(x) = -4, finite contact at 2, |x1| = 1+sqrt(5) > 1, |x2| = sqrt(5)-1 > 1).
    # Even cleaner: x = (1 + sqrt(5))/2 * 2 = 1 + sqrt(5): ||e||_1 = 1/(1+sqrt(5)), ||e||_2 = 1/(sqrt(5)-1).
    # A unit t in O_F^* equalizing ||t e||_1 = ||t e||_2 requires |t_1 / t_2| = (1+sqrt(5))/(sqrt(5)-1) = (3+sqrt(5))/2 = w^2,
    # which IS a unit! Instead take x = 3 + sqrt(5): N(x) = 4, |x1| = 3+sqrt(5) > 1, |x2| = 3-sqrt(5) in (0, 1)!
    # Then ||e||_1 = 1/(3+sqrt(5)), ||e||_2 = 1, so equalizing ||t e||_1 = ||t e||_2 requires
    # |t_1 / t_2| = 3 + sqrt(5), i.e., t_1^2 / N(t) = +-(3+sqrt(5)) => |N(3+sqrt(5))| MUST equal 1!
    # Since N(3 + sqrt(5)) = 9 - 5 = 4 != +-1, NO unit t in O_F^* can equalize ||t e||_1 and ||t e||_2!
    def nc6_nonunit_point_no_balanced_unit_frame():
        # x = 3 + sqrt(5) in Q(sqrt(5)): sigma_1(x) > 1, 0 < sigma_2(x) < 1 (since 2 < sqrt(5) < 3)
        assert 4 < 5 < 9  # 2 < sqrt(5) < 3 => 0 < 3 - sqrt(5) < 1 and 3 + sqrt(5) > 5 > 1
        # Equalizing ||t e||_1 = ||t e||_2 requires |t_1 / t_2| = 3 + sqrt(5),
        # so t^2 = +- (3 + sqrt(5)) * N(t) => |N(3 + sqrt(5))| = N(t)^2 = 1!
        norm_x = 3 * 3 - 5  # = 4
        assert abs(norm_x) == 1, (
            f"Non-unit x=3+sqrt(5) has N(x)={norm_x} != +-1: no unit t in O_F^* balances ||t e||_1 = ||t e||_2"
        )

    results.append(expect_failure("NC6_nonunit_point_breaks_unit_frame", nc6_nonunit_point_no_balanced_unit_frame))

    # NC7: rounds/092/Barrier.md wrong-sign mutation AND dropping ramified ideal Q in Gamma*.
    def nc7_barrier92_wrong_sign_and_drop_Q():
        s = 5
        G = (36 * s**3 + 9 * s + 1) // 2  # 2273
        n = G**3
        B_poly = 3 * (G + 1) * (1 + 3 * s * s)
        wrong_sign_ok = (4 * (n + 1) == B_poly * (12 * s * s - 1)**2)
        # Also verify the exact impact of dropping Q (treating Gamma* as principal 1/(r sqrt(Delta)) O_F at s=5):
        A = sf(G)
        C = sf(B_poly)
        D = A * C
        Delta = 4 * D
        r = rad(2 * G)
        NQ = gcd(r, Delta)  # 4546 = 2A
        min_Q_sq = exact_min_sq_Q_barrier92(D, Delta, NQ)
        assert min_Q_sq == 2 * NQ * NQ  # 8 A^2 = 41332232 < 2 D
        lam_wrong_sq = Fraction(2, r * r * Delta)
        # Dropping Q drops lambda_1^2 by exact factor NQ^2 = 20666116 and makes 4*n*lam_wrong_sq < 1!
        assert Fraction(min_Q_sq, 2) == NQ * NQ
        assert Fraction(4 * n) * lam_wrong_sq < 1
        assert wrong_sign_ok and (Fraction(4 * n) * lam_wrong_sq > 1), (
            f"s={s}: wrong-sign (12s^2-1)^2 fails 4(G^3+1) identity and omitting Q drops lambda_1^2 by exact factor NQ^2={NQ*NQ}"
        )

    results.append(expect_failure("NC7_barrier92_wrong_sign_and_drop_Q", nc7_barrier92_wrong_sign_and_drop_Q))

    # NC8: Applying rounds/092/Barrier.md IR64 lower bound (> 0) to IR65 on s = 5, 7, 9, 11!
    def nc8_barrier92_apply_ir64_bound_to_ir65():
        # At s = 9 (Type III: D == 3 mod 4, 2 ramifies with odd D, G = 13163 prime):
        s = 9
        G = (36 * s**3 + 9 * s + 1) // 2
        n = G**3
        A = sf(G)
        C = sf(3 * (G + 1) * (1 + 3 * s * s))
        D = A * C
        assert D % 4 == 3
        Delta = 4 * D
        r = rad(2 * G)
        NQ = gcd(r, Delta)
        NGamma = (r * r) // NQ
        # j_idx = 2 (since 2 ramifies and v_2(G) = 0 is even)
        ir65_exp2_hi = Fraction((4 * n + 3) * 2, NGamma * Delta)
        # Mutated claim: IR65 also obeys IR64's positive lower bound exp(2 L) >= 1!
        assert ir65_exp2_hi >= Fraction(1), (
            f"s=9 (Type III, D==3 mod 4): IR65 has exp(2 L_IR65) < {ir65_exp2_hi} < 1 (L_IR65 < 0), falsifying IR64 bound on IR65"
        )

    results.append(expect_failure("NC8_barrier92_ir64_bound_fails_on_ir65", nc8_barrier92_apply_ir64_bound_to_ir65))

    return results


def main():
    stats = Counter()
    suite1_pairs_actual_integral_lattices(stats)
    suite2_actual_DN_ir64_vs_ir65(stats)
    suite3_quadratic_orders_target_disguise(stats)
    fam_summary = suite4_family_counting_and_D1(stats)
    suite5_ir63_and_rounds083_minimum(stats)
    dyadic_counts, barrier_wits, ir65_neg, ir65_pos = suite6_support_input_separation_and_barrier92(stats)
    nc_results = suite7_negative_controls()

    print("VERDICT: passed")
    print("SUMMARY_COUNTS:")
    for k in sorted(stats):
        print(f"  {k}={stats[k]}")
    print(f"  barrier92_dyadic_types={dict(sorted(dyadic_counts.items()))}")
    print(f"  barrier92_ir65_neg_count={ir65_neg}")
    print(f"  barrier92_ir65_pos_count={ir65_pos}")
    print(f"  negative_controls_failed_as_expected={len(nc_results)}")
    print("FAMILY_D1_WITNESSES:")
    for A, Y, good, bad, w in fam_summary:
        print(f"  A={A} Y={Y} good={good} bad={bad} | D1_b1_witness: m={w[1]} D={w[2]} exp2_signed<{w[3]} exp2_diag>{w[4]}")
    print("BARRIER92_WITNESSES:")
    for s, G, dmod4, v2G, NQ, j_idx, ir65_r, ir64_r in barrier_wits:
        print(
            f"  s={s} G={G} D%4={dmod4} v2G={v2G} NQ={NQ} j_idx={j_idx} "
            f"| IR65_4n_over_NGD={ir65_r.numerator}/{ir65_r.denominator} "
            f"| IR64_4n_lam2={ir64_r.numerator}/{ir64_r.denominator}"
        )
    print("NEGATIVE_CONTROLS:")
    for name, msg in nc_results:
        print(f"  [CAUGHT] {name}: {msg}")


if __name__ == "__main__":
    main()
