#!/usr/bin/env python3
"""Exact stdlib-only zero-float verification for Packing.

Audits rounds/085/Packing.md, rounds/085/Energy.md, rounds/086/Projective.md,
and rounds/086/Bound.md over number fields with complex places (r_2 > 0),
verifies exact homogeneous Farkas dual certificates for strictly sharper
exponents (Theorem A: 8/13 via unweakened Projective.md:7 + per-coord heights
on the same 4 prefixes; Theorem B: 20/33 via K=7 selective free sets; plus
weak-P all-subsets improvements 44/71 and 50/81), certifies the exact universal
discrete-block barrier 20/33 and continuous-splitting barriers (3/5, 7/12),
and executes seven deliberate mutated failing negative controls.

Zero floats are used anywhere; all arithmetic uses int and fractions.Fraction.
"""

from fractions import Fraction as Q
from itertools import combinations, product
import json
from math import comb, factorial, gcd, isqrt, prod

# Exact rational brackets (proved by elementary series / Archimedes / integer powers):
#   223/71 < pi < 22/7  (Archimedes)
#   693/1000 < log(2) < 7/10  (since 2^10 = 1024 < (2718/1000)^7 < e^7)
PI_LO = Q(223, 71)
PI_HI = Q(22, 7)
LOG2_HI = Q(7, 10)
E_LO = Q(2718, 1000)
E_HI = Q(2719, 1000)
SQRT2_LO = Q(1414213, 1000000)
SQRT2_HI = Q(1414214, 1000000)

CHECK_COUNT = 0
NC_COUNT = 0


def check(cond, msg):
    global CHECK_COUNT
    if not cond:
        raise AssertionError(msg)
    CHECK_COUNT += 1


def expect_fail(fn, label):
    global NC_COUNT
    try:
        fn()
    except AssertionError:
        NC_COUNT += 1
        return
    raise RuntimeError(f"Negative control {label} unexpectedly passed!")


def icbrt_floor(n):
    """Exact integer floor(n^(1/3)) for n >= 0."""
    check(n >= 0, "icbrt_floor requires n >= 0")
    lo, hi = 0, 1
    while hi ** 3 <= n:
        hi *= 2
    while lo + 1 < hi:
        mid = (lo + hi) // 2
        if mid ** 3 <= n:
            lo = mid
        else:
            hi = mid
    check(lo ** 3 <= n < (lo + 1) ** 3, "icbrt_floor bracket failure")
    return lo


# ============================================================================
# SECTION 1: Complex-Place Lattice Covolumes, Minkowski Bounds & Ideal Counts
# ============================================================================

def verify_section_1_minkowski_and_ideals():
    # 1.1 Verify exact brackets (all integer inequalities)
    check(SQRT2_LO ** 2 < 2 < SQRT2_HI ** 2, "sqrt(2) rational bracket")
    # e^7 > (2718/1000)^7 > 1024 = 2^10 => log(2) < 7/10
    check(E_LO ** 7 > Q(2 ** 10), "log(2) < 7/10 via e^7 > 2^10")
    # Also e = sum_{k>=0} 1/k!: partial sum to k=10 gives exact rational bracket
    e_part = sum(Q(1, factorial(k)) for k in range(11))
    e_rem_hi = Q(2, factorial(11))
    check(E_LO < e_part and e_part + e_rem_hi < E_HI, "e rational bracket via Taylor")

    # 1.2 Exact covolume^2 = |disc F| / 4^{r_2} on three complex-place fields:
    # (a) F = Q(sqrt(-5)): r_1=0, r_2=1, disc=-20, O_F = Z[sqrt(-5)].
    #     Real/imag embedding matrix for basis (1, sqrt(-5)): [[1, 0], [0, sqrt(5)]], det^2 = 5.
    det_sq_qsqrtm5 = Q(1) * Q(5)
    check(det_sq_qsqrtm5 == Q(20, 4 ** 1), "Q(sqrt(-5)) covolume^2 = 20 / 4^1 = 5")

    # (b) F = Q(cbrt(2)): r_1=1, r_2=1, disc=-108, O_F = Z[theta, theta^2], theta^3=2.
    #     Real/imag matrix rows: [1, theta, theta^2], [1, -theta/2, -theta^2/2],
    #     [0, theta*sqrt(3)/2, -theta^2*sqrt(3)/2].
    #     Factoring out theta^3*sqrt(3) = 2*sqrt(3) from cols/row 3 gives scalar matrix:
    #     [[1, 1, 1], [1, -1/2, -1/2], [0, 1/2, -1/2]], det = 3/2, so det = 3*sqrt(3), det^2 = 27.
    M_cbrt2 = [
        [Q(1), Q(1), Q(1)],
        [Q(1), Q(-1, 2), Q(-1, 2)],
        [Q(0), Q(1, 2), Q(-1, 2)],
    ]
    det_scalar = (
        M_cbrt2[0][0] * (M_cbrt2[1][1] * M_cbrt2[2][2] - M_cbrt2[1][2] * M_cbrt2[2][1])
        - M_cbrt2[0][1] * (M_cbrt2[1][0] * M_cbrt2[2][2] - M_cbrt2[1][2] * M_cbrt2[2][0])
        + M_cbrt2[0][2] * (M_cbrt2[1][0] * M_cbrt2[2][1] - M_cbrt2[1][1] * M_cbrt2[2][0])
    )
    check(det_scalar == Q(3, 2), "Q(cbrt(2)) scalar cofactor det = 3/2")
    det_sq_cbrt2 = (det_scalar ** 2) * (2 ** 2) * 3  # (theta^3)^2 * (sqrt(3))^2 = 4 * 3
    check(det_sq_cbrt2 == Q(108, 4 ** 1), "Q(cbrt(2)) covolume^2 = 108 / 4^1 = 27")

    # (c) F = Q(i, sqrt(5)): r_1=0, r_2=2, disc=400, O_F = Z[phi, i], phi=(1+sqrt(5))/2.
    #     Basis (1, phi, i, i*phi) in (Re tau_1, Im tau_1, Re tau_2, Im tau_2):
    #     det = (phi - phi_bar)^2 = (sqrt(5))^2 = 5 = 2^{-2} * sqrt(400).
    #     Verify via exact 4x4 determinant in Q(sqrt(5)) = pairs (a, b) representing a + b*sqrt(5).
    def q5_add(u, v): return (u[0] + v[0], u[1] + v[1])
    def q5_sub(u, v): return (u[0] - v[0], u[1] - v[1])
    def q5_mul(u, v): return (u[0] * v[0] + 5 * u[1] * v[1], u[0] * v[1] + u[1] * v[0])
    Z0, Z1 = (Q(0), Q(0)), (Q(1), Q(0))
    PHI = (Q(1, 2), Q(1, 2))
    PHIB = (Q(1, 2), Q(-1, 2))
    M_cm = [
        [Z1, PHI, Z0, Z0],
        [Z0, Z0, Z1, PHI],
        [Z1, PHIB, Z0, Z0],
        [Z0, Z0, Z1, PHIB],
    ]
    def det_q5(mat):
        n = len(mat)
        if n == 1:
            return mat[0][0]
        acc = Z0
        for c in range(n):
            sub = [[mat[r][j] for j in range(n) if j != c] for r in range(1, n)]
            term = q5_mul(mat[0][c], det_q5(sub))
            acc = q5_add(acc, term) if c % 2 == 0 else q5_sub(acc, term)
        return acc
    d_cm = det_q5(M_cm)
    check(d_cm == (Q(-5), Q(0)) and abs(d_cm[0]) == Q(5), "Q(i, sqrt(5)) exact 4x4 real/imag |det| = 5")
    check(d_cm[0] ** 2 == Q(400, 4 ** 2), "Q(i, sqrt(5)) covolume^2 = 400 / 4^2 = 25")

    # 1.3 Energy.md:23 Minkowski cylinder volume ratio:
    #   vol_std(K) / (2^d * covol_std(J^{-1})) = (2^{r_1} * pi^{r_2} * c^d) / (2^d * 2^{-r_2})
    #                                          = c^d * (pi/2)^{r_2}.
    # With Energy.md:23 radius factor c=2, ratio >= 2^d * (PI_LO/2)^{r_2} > 1.
    # Even with tight radius factor c=1, ratio >= (PI_LO/2)^{r_2} >= 1!
    for d in range(1, 21):
        for r2 in range(d // 2 + 1):
            r1 = d - 2 * r2
            ratio_c2_lo = Q(2 ** r1) * (PI_LO ** r2) * Q(2 ** d) / (Q(2 ** d) * Q(1, 2 ** r2))
            check(ratio_c2_lo == Q(2 ** d) * ((PI_LO / 2) ** r2), "Minkowski ratio algebra")
            check(ratio_c2_lo > 1, f"Energy.md:23 Minkowski ratio > 1 at d={d}, r2={r2}")
            ratio_c1_lo = (PI_LO / 2) ** r2
            check(ratio_c1_lo >= 1, f"Tight c=1 Minkowski ratio >= 1 at d={d}, r2={r2}")

    # 1.4 Bound.md:12 Minkowski class-number constant M_F / sqrt(|disc F|) <= 1:
    #   (d! / d^d) * (4 / pi)^{r_2} <= (d! / d^d) * (4 / PI_LO)^{r_2} <= 1 for all d >= 1.
    for d in range(1, 41):
        for r2 in range(d // 2 + 1):
            mf_hi = Q(factorial(d), d ** d) * ((Q(4) / PI_LO) ** r2)
            check(mf_hi <= 1, f"Minkowski bound M_F <= sqrt(|disc|) at d={d}, r2={r2}")
    # Also verify elementary induction ratio (d/(d+1))^d * sqrt(4/3) < 1 (squared):
    for d in range(1, 41):
        check(Q(d, d + 1) ** (2 * d) * Q(4, 3) < 1, f"Induction ratio < 1 at d={d}")

    # 1.5 Energy.md:13 uniform Euler factor and exponent-composition / divisor bounds:
    # For any splitting sum e_i f_i = d (f_i >= 1, e_i >= 1) and x = p^{-sigma} in (0, 1):
    #   prod (1 - x^{f_i})^{-1} <= (1 - x)^{-d}.
    x = Q(1, 2)
    for d in range(1, 9):
        # Enumerate all integer partitions of d as f_i (with e_i=1, the worst case since g <= d)
        def gen_parts(rem, maxv):
            if rem == 0:
                yield ()
                return
            for v in range(min(rem, maxv), 0, -1):
                for rest in gen_parts(rem - v, v):
                    yield (v,) + rest
        rhs = (1 - x) ** (-d)
        for part in gen_parts(d, d):
            lhs = prod((1 - x ** f) ** (-1) for f in part)
            check(lhs <= rhs, f"Euler local factor domination at d={d}, part={part}")
    # Exponent composition count comb(S2, k2) <= 2^{S2} and divisor count prod(1+e) <= 2^{sum e}:
    for S2 in range(1, 16):
        for k2 in range(1, S2 + 1):
            check(comb(S2, k2) <= 2 ** S2, "Exponent composition bound")
    for e in range(0, 30):
        check(1 + e <= 2 ** e, "Divisor factor 1+e <= 2^e")


# ============================================================================
# SECTION 2: Complex-Place Packing.md Determinant, Tie-Breaking & Disk Covering
# ============================================================================

def verify_packing_determinant_identities(triple_P, triple_Pp, mul_fn, sub_fn, eq_fn, neg_fn):
    """Verify all six ordered 2x2 minors equal +-Delta (Packing.md:15)."""
    a, b, c = triple_P
    ap, bp, cp = triple_Pp
    # Check a + b = c via c - a = b
    check(eq_fn(sub_fn(c, a), b), "Triple P satisfies a+b=c")
    check(eq_fn(sub_fn(cp, ap), bp), "Triple P' satisfies a'+b'=c'")
    Delta = sub_fn(mul_fn(a, bp), mul_fn(ap, b))
    neg_Delta = neg_fn(Delta)
    for i in range(3):
        for j in range(3):
            if i == j:
                continue
            minor = sub_fn(mul_fn(triple_P[i], triple_Pp[j]), mul_fn(triple_Pp[i], triple_P[j]))
            check(eq_fn(minor, Delta) or eq_fn(minor, neg_Delta),
                  f"2x2 minor ({i},{j}) must equal +-Delta")
    return Delta


def pick_max_min_distinct(mags_sq):
    """Consistent tie-breaking (Packing.md:13): smallest argmax, largest argmin."""
    mx = max(mags_sq)
    mn = min(mags_sq)
    idx_max = next(i for i in range(3) if mags_sq[i] == mx)
    idx_min = next(i for i in range(2, -1, -1) if mags_sq[i] == mn)
    check(idx_max != idx_min, "Tie-breaking must yield distinct max/min indices")
    return idx_max, idx_min


def verify_section_2_complex_packing():
    # --- 2A. Imaginary quadratic nonprincipal F = Q(sqrt(-5)), r_1=0, r_2=1, d=2 ---
    def qm5_add(u, v): return (u[0] + v[0], u[1] + v[1])
    def qm5_sub(u, v): return (u[0] - v[0], u[1] - v[1])
    def qm5_neg(u): return (-u[0], -u[1])
    def qm5_mul(u, v): return (u[0] * v[0] - 5 * u[1] * v[1], u[0] * v[1] + u[1] * v[0])
    def qm5_nrm(u): return u[0] * u[0] + 5 * u[1] * u[1]  # exact |u|_v^2 = N(u)
    def qm5_div(u, v):
        nv = qm5_nrm(v)
        return (Q(u[0] * v[0] + 5 * u[1] * v[1], nv), Q(u[1] * v[0] - u[0] * v[1], nv))

    # Nonprincipal common ideal G=(2, 1+sqrt(-5)), N(G)=2; D1=G^3 (N=8), D2=p3 (N=3), D3=O_F (N=1)
    ns = [n for n in range(1, 140) if gcd(n, 30) == 1 and all(n % (j * j) for j in range(2, 12))]
    check(len(ns) >= 20, "Need at least 20 squarefree n coprime to 30")
    ns = ns[:20]  # 190 pairs
    triples_qm5 = []
    for n in ns:
        a = (Q(4 * n ** 3), Q(0))
        b = (Q(1), Q(1))
        c = qm5_add(a, b)
        mags_sq = [qm5_nrm(a), qm5_nrm(b), qm5_nrm(c)]
        im, in_ = pick_max_min_distinct(mags_sq)
        check((im, in_) == (2, 1), "Q(sqrt(-5)) family has max=c, min=b")
        # Middle-magnitude triangle bound (Packing.md:5): m^2/M^2 <= 4 * (|a|^2|b|^2|c|^2 / M^6)
        M2 = mags_sq[im]
        m2 = mags_sq[in_]
        check(m2 * M2 ** 2 <= 4 * mags_sq[0] * mags_sq[1] * mags_sq[2],
              "Packing.md:5 complex middle-magnitude bound in Q(sqrt(-5))")
        triples_qm5.append((n, (a, b, c), mags_sq, im, in_))

    N_D = 24  # N(D1 * D2 * D3) = N(G^3 * p3 * O_F) = 8 * 3 * 1
    N_J = 2   # N(G) = 2
    for (n, P, msP, imP, inP), (m, Pp, msPp, imPp, inPp) in combinations(triples_qm5, 2):
        Delta = verify_packing_determinant_identities(P, Pp, qm5_mul, qm5_sub, lambda u, v: u == v, qm5_neg)
        ND = qm5_nrm(Delta)
        check(ND > 0, "Delta nonzero")
        # Exact divisibility: N(D1 D2 D3) * N(J) * N(J') = 96 divides N((Delta)) with quotient (n^3 - m^3)^2
        check(ND == Q(N_D * N_J * N_J * (n ** 3 - m ** 3) ** 2),
              "Exact nonprincipal ideal divisibility in Q(sqrt(-5))")
        # Exact Packing.md:17 inequality (with d_v = 2, squared to clear roots):
        #   |z_v(P) - z_v(P')|^{2*d_v} = (|z - z'|^2)^2 >= (N_D * N_J * N_J')^2 / (M_v(P)^4 * M_v(P')^4)
        zP = qm5_div(P[inP], P[imP])
        zPp = qm5_div(Pp[inPp], Pp[imPp])
        diff_sq = qm5_nrm(qm5_sub(zP, zPp))
        lhs = (diff_sq ** 2) * (msP[imP] ** 2) * (msPp[imPp] ** 2)
        rhs = Q(N_D * N_J * N_J) ** 2
        check(lhs == ND ** 2 and lhs >= rhs, "Packing.md:17 exact complex determinant lower bound")

    # Non-collinear complex triple in Q(sqrt(-5))
    P_nc = ((Q(2), Q(1)), (Q(3), Q(-2)), (Q(5), Q(-1)))
    ms_nc = [qm5_nrm(x) for x in P_nc]
    im_nc, in_nc = pick_max_min_distinct(ms_nc)
    check(ms_nc[in_nc] * ms_nc[im_nc] ** 2 <= 4 * ms_nc[0] * ms_nc[1] * ms_nc[2],
          "Non-collinear complex middle-magnitude bound")

    # --- 2B. Equilateral tie case F = Q(omega), omega^2 + omega + 1 = 0, r_1=0, r_2=1 ---
    def qw_sub(u, v): return (u[0] - v[0], u[1] - v[1])
    def qw_neg(u): return (-u[0], -u[1])
    def qw_mul(u, v):
        # (u0 + u1*w)(v0 + v1*w) = (u0*v0 - u1*v1) + (u0*v1 + u1*v0 - u1*v1)*w
        return (u[0] * v[0] - u[1] * v[1], u[0] * v[1] + u[1] * v[0] - u[1] * v[1])
    def qw_nrm(u): return u[0] * u[0] - u[0] * u[1] + u[1] * u[1]
    def qw_div(u, v):
        # inv(v0 + v1*w) = ((v0 - v1) - v1*w) / N(v)
        nv = qw_nrm(v)
        vbar = (v[0] - v[1], -v[1])
        p = qw_mul(u, vbar)
        return (Q(p[0], nv), Q(p[1], nv))

    # P0: 1 + omega = -omega^2 = 1 + omega (a=1, b=omega, c=1+omega -> |a|=|b|=|c|=1!)
    P0 = ((Q(1), Q(0)), (Q(0), Q(1)), (Q(1), Q(1)))
    # P1: 1 + (-1 - omega) = -omega (a=1, b=omega^2=-1-omega, c=-omega -> |a|=|b|=|c|=1!)
    P1 = ((Q(1), Q(0)), (Q(-1), Q(-1)), (Q(0), Q(-1)))
    ms0 = [qw_nrm(x) for x in P0]
    ms1 = [qw_nrm(x) for x in P1]
    check(ms0 == [1, 1, 1] and ms1 == [1, 1, 1], "Equilateral complex tie |a|=|b|=|c|=1")
    im0, in0 = pick_max_min_distinct(ms0)
    im1, in1 = pick_max_min_distinct(ms1)
    check((im0, in0) == (0, 2) and (im1, in1) == (0, 2), "Consistent distinct tie-breaking")
    Delta_w = verify_packing_determinant_identities(P0, P1, qw_mul, qw_sub, lambda u, v: u == v, qw_neg)
    z0 = qw_div(P0[in0], P0[im0])
    z1 = qw_div(P1[in1], P1[im1])
    check(qw_nrm(qw_sub(z0, z1)) == Q(3) == qw_nrm(Delta_w), "Equilateral tie determinant = 3 >= 1")

    # --- 2C. Mixed signature cubic F = Q(theta), theta^3 = 2, r_1=1, r_2=1, d=3 ---
    # Exact arithmetic in Q[theta]/(theta^3 - 2): triples (u, v, w) = u + v*theta + w*theta^2
    def c3_add(x, y): return (x[0] + y[0], x[1] + y[1], x[2] + y[2])
    def c3_sub(x, y): return (x[0] - y[0], x[1] - y[1], x[2] - y[2])
    def c3_neg(x): return (-x[0], -x[1], -x[2])
    def c3_mul(x, y):
        u0, v0, w0 = x; u1, v1, w1 = y
        return (
            u0 * u1 + 2 * (v0 * w1 + w0 * v1),
            u0 * v1 + v0 * u1 + 2 * w0 * w1,
            u0 * w1 + v0 * v1 + w0 * u1,
        )
    def c3_norm(x):
        u, v, w = x
        return u ** 3 + 2 * v ** 3 + 4 * w ** 3 - 6 * u * v * w
    def c3_sigma2_sq_poly(x):
        # Exact algebraic identity: |sigma_2(x)|^2 = N(x) / sigma_1(x)
        #   = (u^2 - 2vw) + (2w^2 - uv)*theta + (v^2 - uw)*theta^2
        u, v, w = x
        return (u * u - 2 * v * w, 2 * w * w - u * v, v * v - u * w)
    def c3_inv(x):
        nx = c3_norm(x)
        s2 = c3_sigma2_sq_poly(x)
        return (Q(s2[0], nx), Q(s2[1], nx), Q(s2[2], nx))

    # Exact rational interval for theta = 2^{1/3} with precision 10^{-12}
    S_PREC = 10 ** 12
    th_lo = Q(icbrt_floor(2 * S_PREC ** 3), S_PREC)
    th_hi = th_lo + Q(1, S_PREC)
    check(th_lo ** 3 < 2 < th_hi ** 3, "Exact rational bracket for 2^(1/3)")

    def iv_add(a, b): return (a[0] + b[0], a[1] + b[1])
    def iv_scale(c, iv): return (c * iv[0], c * iv[1]) if c >= 0 else (c * iv[1], c * iv[0])
    def iv_mul(a, b):
        ps = [a[0] * b[0], a[0] * b[1], a[1] * b[0], a[1] * b[1]]
        return (min(ps), max(ps))
    th_iv = (th_lo, th_hi)
    th2_iv = (th_lo * th_lo, th_hi * th_hi)
    def c3_eval_real_iv(x):
        return iv_add(iv_add((x[0], x[0]), iv_scale(x[1], th_iv)), iv_scale(x[2], th2_iv))
    def c3_abs_sq_real_iv(x):
        r = c3_eval_real_iv(x)
        if r[0] <= 0 <= r[1]:
            return (Q(0), max(r[0] * r[0], r[1] * r[1]))
        return (min(r[0] * r[0], r[1] * r[1]), max(r[0] * r[0], r[1] * r[1]))

    # Two distinct triples in Z[theta] sharing D1 = (theta^2) (N=4) and D2 = (7) (N=343),
    # with J = J' = O_F, using DIFFERENT (max, min) index pairs at the real vs complex place:
    #   Real place v_1: (max=1, mid=0, min=2);  Complex place v_2: (max=2, mid=1, min=0).
    a_c3p = c3_mul((Q(1), Q(0), Q(1)), (Q(0), Q(0), Q(1)))  # (1 + theta^2)*theta^2 = 2*theta + theta^2
    P_c3 = ((Q(0), Q(0), Q(3)), (Q(-7), Q(0), Q(0)), (Q(-7), Q(0), Q(3)))
    Pp_c3 = (a_c3p, (Q(-7), Q(0), Q(0)), c3_add(a_c3p, (Q(-7), Q(0), Q(0))))
    check(gcd(abs(int(c3_norm(P_c3[0]))), abs(int(c3_norm(P_c3[1])))) == 1, "J(P_c3) = O_F")
    check(gcd(abs(int(c3_norm(Pp_c3[0]))), abs(int(c3_norm(Pp_c3[1])))) == 1, "J(Pp_c3) = O_F")
    for tag, T in (("P_c3", P_c3), ("Pp_c3", Pp_c3)):
        for x in T:
            check(c3_mul(x, c3_sigma2_sq_poly(x)) == (c3_norm(x), Q(0), Q(0)),
                  f"Exact product formula identity in Q(cbrt(2)) for {tag}")
        r_ivs = [c3_abs_sq_real_iv(x) for x in T]
        c_ivs = [c3_eval_real_iv(c3_sigma2_sq_poly(x)) for x in T]
        check(r_ivs[1][0] > r_ivs[0][1] and r_ivs[0][0] > r_ivs[2][1],
              f"Q(cbrt(2)) real place strict order max=1, mid=0, min=2 for {tag}")
        check(c_ivs[2][0] > c_ivs[1][1] and c_ivs[1][0] > c_ivs[0][1],
              f"Q(cbrt(2)) complex place strict order max=2, mid=1, min=0 for {tag}")
        # Middle-magnitude bound M^2 <= 4 * mid^2 at BOTH places:
        check(r_ivs[1][1] <= 4 * r_ivs[0][0], f"Real middle-magnitude bound for {tag}")
        check(c_ivs[2][1] <= 4 * c_ivs[1][0], f"Complex middle-magnitude bound for {tag}")

    Delta_c3 = verify_packing_determinant_identities(P_c3, Pp_c3, c3_mul, c3_sub, lambda u, v: u == v, c3_neg)
    ND_c3 = abs(int(c3_norm(Delta_c3)))
    N_D_c3 = 4 * 343  # N((theta^2) * (7)) = 1372
    check(ND_c3 > 0 and ND_c3 % N_D_c3 == 0, "Exact ideal divisibility in Q(cbrt(2))")
    # Exact Packing.md:17 product identity with DIFFERENT pairs at real (1,2) vs complex (2,0):
    #   z_1 = c/b at real place (d_1=1), z_2 = a/c at complex place (d_2=2).
    z1_P = c3_mul(P_c3[2], c3_inv(P_c3[1]))
    z1_Pp = c3_mul(Pp_c3[2], c3_inv(Pp_c3[1]))
    z2_P = c3_mul(P_c3[0], c3_inv(P_c3[2]))
    z2_Pp = c3_mul(Pp_c3[0], c3_inv(Pp_c3[2]))
    dz1_sq_iv = c3_abs_sq_real_iv(c3_sub(z1_P, z1_Pp))
    dz2_sq_iv = c3_eval_real_iv(c3_sigma2_sq_poly(c3_sub(z2_P, z2_Pp)))
    M1P_sq = c3_abs_sq_real_iv(P_c3[1]); M1Pp_sq = c3_abs_sq_real_iv(Pp_c3[1])
    M2P_sq = c3_eval_real_iv(c3_sigma2_sq_poly(P_c3[2])); M2Pp_sq = c3_eval_real_iv(c3_sigma2_sq_poly(Pp_c3[2]))
    # Exact identity: |dz1|^2 * |dz2|^4 * M1(P)^2 * M1(P')^2 * M2(P)^4 * M2(P')^4 = N(Delta)^2 >= N_D^2
    prod_lhs_iv = iv_mul(
        iv_mul(dz1_sq_iv, iv_mul(dz2_sq_iv, dz2_sq_iv)),
        iv_mul(iv_mul(M1P_sq, M1Pp_sq), iv_mul(iv_mul(M2P_sq, M2P_sq), iv_mul(M2Pp_sq, M2Pp_sq)))
    )
    check(prod_lhs_iv[0] <= Q(ND_c3 ** 2) <= prod_lhs_iv[1],
          "Exact mixed-signature product identity matches N(Delta)^2")
    check(prod_lhs_iv[0] >= Q(N_D_c3 ** 2),
          "Packing.md:17 lower bound holds strictly over Q(cbrt(2)) with different real/complex pairs")

    # --- 2D. Totally complex quartic CM field F = Q(i, sqrt(5)), r_1=0, r_2=2, d=4 ---
    # Elements: (a0, a1, b0, b1) representing (a0 + a1*phi) + i*(b0 + b1*phi), phi^2 = phi + 1
    def cm_add(x, y): return tuple(x[k] + y[k] for k in range(4))
    def cm_sub(x, y): return tuple(x[k] - y[k] for k in range(4))
    def cm_neg(x): return tuple(-x[k] for k in range(4))
    def rp_mul(u, v): return (u[0] * v[0] + u[1] * v[1], u[0] * v[1] + u[1] * v[0] + u[1] * v[1])
    def cm_mul(x, y):
        re = (rp_mul((x[0], x[1]), (y[0], y[1]))[0] - rp_mul((x[2], x[3]), (y[2], y[3]))[0],
              rp_mul((x[0], x[1]), (y[0], y[1]))[1] - rp_mul((x[2], x[3]), (y[2], y[3]))[1])
        im = (rp_mul((x[0], x[1]), (y[2], y[3]))[0] + rp_mul((x[2], x[3]), (y[0], y[1]))[0],
              rp_mul((x[0], x[1]), (y[2], y[3]))[1] + rp_mul((x[2], x[3]), (y[0], y[1]))[1])
        return (re[0], re[1], im[0], im[1])
    def cm_modsq_qphi(x):
        # |tau_1(x)|^2 in Q(phi): (a0 + a1*phi)^2 + (b0 + b1*phi)^2
        s1 = rp_mul((x[0], x[1]), (x[0], x[1]))
        s2 = rp_mul((x[2], x[3]), (x[2], x[3]))
        return (s1[0] + s2[0], s1[1] + s2[1])
    def qphi_norm(u):
        # N_{Q(phi)/Q}(u0 + u1*phi) = u0^2 + u0*u1 - u1^2
        return u[0] * u[0] + u[0] * u[1] - u[1] * u[1]
    def cm_norm(x):
        return qphi_norm(cm_modsq_qphi(x))
    def cm_inv(x):
        # 1/x = x_conj_i / |x|^2_{Q(phi)}, then invert in Q(phi)
        m = cm_modsq_qphi(x)
        nm = qphi_norm(m)
        minv = (Q(m[0] + m[1], nm), Q(-m[1], nm))
        re = rp_mul((x[0], x[1]), minv)
        im = rp_mul((-x[2], -x[3]), minv)
        return (re[0], re[1], im[0], im[1])

    # Rational bracket for sqrt(5) -> phi and phi_bar
    s5_lo = Q(isqrt(5 * S_PREC ** 2), S_PREC)
    s5_hi = s5_lo + Q(1, S_PREC)
    check(s5_lo ** 2 < 5 < s5_hi ** 2, "sqrt(5) rational bracket")
    phi_iv = ((1 + s5_lo) / 2, (1 + s5_hi) / 2)
    phib_iv = ((1 - s5_hi) / 2, (1 - s5_lo) / 2)
    def cm_modsq_v1_iv(x):
        m = cm_modsq_qphi(x)
        return iv_add((m[0], m[0]), iv_scale(m[1], phi_iv))
    def cm_modsq_v2_iv(x):
        m = cm_modsq_qphi(x)
        return iv_add((m[0], m[0]), iv_scale(m[1], phib_iv))

    # Two triples over Z[phi, i] sharing D1 = (2) (N=16) and D2 = (7) (N=2401), J = J' = O_F,
    # with DIFFERENT (max, min) index pairs at the two complex places:
    #   Place v1: (max=0, mid=1, min=2);  Place v2: (max=2, mid=1, min=0).
    P_cm = ((Q(0), Q(6), Q(2), Q(0)), (Q(-7), Q(0), Q(0), Q(0)), (Q(-7), Q(6), Q(2), Q(0)))
    Pp_cm = ((Q(0), Q(6), Q(4), Q(0)), (Q(-7), Q(0), Q(0), Q(0)), (Q(-7), Q(6), Q(4), Q(0)))
    check(gcd(int(cm_norm(P_cm[0])), int(cm_norm(P_cm[1]))) == 1, "J(P_cm) = O_F")
    check(gcd(int(cm_norm(Pp_cm[0])), int(cm_norm(Pp_cm[1]))) == 1, "J(Pp_cm) = O_F")
    for tag, T in (("P_cm", P_cm), ("Pp_cm", Pp_cm)):
        v1_ivs = [cm_modsq_v1_iv(x) for x in T]
        v2_ivs = [cm_modsq_v2_iv(x) for x in T]
        check(v1_ivs[0][0] > v1_ivs[1][1] and v1_ivs[1][0] > v1_ivs[2][1],
              f"CM quartic v1 strict order max=0, mid=1, min=2 for {tag}")
        check(v2_ivs[2][0] > v2_ivs[1][1] and v2_ivs[1][0] > v2_ivs[0][1],
              f"CM quartic v2 strict order max=2, mid=1, min=0 for {tag}")
        check(v1_ivs[0][1] <= 4 * v1_ivs[1][0], f"CM quartic v1 middle-magnitude bound for {tag}")
        check(v2_ivs[2][1] <= 4 * v2_ivs[1][0], f"CM quartic v2 middle-magnitude bound for {tag}")

    Delta_cm = verify_packing_determinant_identities(P_cm, Pp_cm, cm_mul, cm_sub, lambda u, v: u == v, cm_neg)
    ND_cm = int(cm_norm(Delta_cm))
    N_D_cm = (2 ** 4) * (7 ** 4)  # D1=(2) (N=16), D2=(7) (N=2401) => N(D1 D2) = 38416
    check(ND_cm > 0 and ND_cm % N_D_cm == 0, "Exact ideal divisibility in Q(i, sqrt(5))")
    z1_cm_P = cm_mul(P_cm[2], cm_inv(P_cm[0]))
    z1_cm_Pp = cm_mul(Pp_cm[2], cm_inv(Pp_cm[0]))
    z2_cm_P = cm_mul(P_cm[0], cm_inv(P_cm[2]))
    z2_cm_Pp = cm_mul(Pp_cm[0], cm_inv(Pp_cm[2]))
    # Exact algebraic identities in Q(phi) (zero rounding error):
    #   |dz_v|^2 * |M_v(P)|^2 * |M_v(P')|^2 == |Delta|^2 in Q(phi) at BOTH v1 (pair (0,2)) and v2 (pair (2,0))!
    mod_Delta_qphi = cm_modsq_qphi(Delta_cm)
    lhs_v1_qphi = rp_mul(cm_modsq_qphi(cm_sub(z1_cm_P, z1_cm_Pp)),
                         rp_mul(cm_modsq_qphi(P_cm[0]), cm_modsq_qphi(Pp_cm[0])))
    lhs_v2_qphi = rp_mul(cm_modsq_qphi(cm_sub(z2_cm_P, z2_cm_Pp)),
                         rp_mul(cm_modsq_qphi(P_cm[2]), cm_modsq_qphi(Pp_cm[2])))
    check(lhs_v1_qphi == mod_Delta_qphi and lhs_v2_qphi == mod_Delta_qphi,
          "Exact Q(phi) norm-square identity at both complex places v1, v2")
    check(qphi_norm(lhs_v1_qphi) == Q(ND_cm) and ND_cm == N_D_cm and ND_cm >= N_D_cm,
          "Packing.md:17 exact sharp equality N(Delta) = N(D1 D2) = 38416 over Q(i, sqrt(5))")
    dz1_cm = cm_modsq_v1_iv(cm_sub(z1_cm_P, z1_cm_Pp))
    dz2_cm = cm_modsq_v2_iv(cm_sub(z2_cm_P, z2_cm_Pp))
    M1P_cm = cm_modsq_v1_iv(P_cm[0]); M1Pp_cm = cm_modsq_v1_iv(Pp_cm[0])
    M2P_cm = cm_modsq_v2_iv(P_cm[2]); M2Pp_cm = cm_modsq_v2_iv(Pp_cm[2])
    prod_cm = iv_mul(iv_mul(dz1_cm, dz2_cm), iv_mul(iv_mul(M1P_cm, M1Pp_cm), iv_mul(M2P_cm, M2Pp_cm)))
    check(prod_cm[0] <= Q(ND_cm) <= prod_cm[1], "Interval cross-check brackets exact N(Delta) = 38416")

    # --- 2E. Covering cells & contradiction margin (Packing.md:19) ---
    def ceil_q(q):
        return (q.numerator + q.denominator - 1) // q.denominator
    for L in (5, 6, 10):
        eL_lo = E_LO ** L
        eL_hi = E_HI ** L
        # Real interval [-r, r] covered by cells of length r*e^{-L}
        n_real_hi = ceil_q(2 * eL_hi)
        check(n_real_hi < 3 * eL_lo, f"Real cover <= 3*e^L at L={L}")
        # Complex disk covered by square grid of side r*e^{-L}/sqrt(2) (diameter r*e^{-L})
        m_grid_hi = ceil_q(2 * SQRT2_HI * eL_hi)
        n_cplx_hi = m_grid_hi ** 2
        check(n_cplx_hi < 9 * (eL_lo ** 2), f"Complex cover <= 9*e^(2L) at L={L}")
        # Isodiametric lower bound: pi*r^2 / ((pi/4)*(r*e^{-L})^2) = 4*e^{2L}
        check(n_cplx_hi > 4 * (eL_lo ** 2), f"Complex cover exceeds isodiametric lower bound 4*e^(2L) at L={L}")
    # Contradiction margin: (B - S) + 2 + log(2) - L <= 2 + LOG2_HI - 5 = -23/10 < 0
    margin_hi = Q(2) + LOG2_HI - Q(5)
    check(margin_hi == Q(-23, 10) and margin_hi < 0, "Packing.md:19 contradiction margin < -2.3")

    # --- 2F. Unit rank mod k-th powers (Projective.md:12) & mod-3 torsion separation (Moment.md:23) ---
    for d in range(1, 13):
        for r2 in range(d // 2 + 1):
            r1 = d - 2 * r2
            for k in (2, 3, 5, 7):
                for wF in (2, 4, 6, 8, 12):
                    if r1 > 0 and wF != 2:
                        continue
                    unit_mod_k = gcd(k, wF) * (k ** (r1 + r2 - 1))
                    check(unit_mod_k <= k ** (r1 + r2) <= k ** d, "Unit mod k-th powers <= k^(r1+r2) <= k^d")
    # Mod-3 torsion exclusion: norms of zeta_m - 1 for m in {2,3,4,6,8,12} are never divisible by 3^phi(m)
    #   Phi_m(1) = p if m=p^a else 1: so N(zeta_m - 1) = Phi_m(1) < 3^{phi(m)} for all m >= 2!
    phi_vals = {2: (2, 1), 3: (3, 2), 4: (2, 2), 6: (1, 2), 8: (2, 4), 12: (1, 4)}
    for m, (norm_z_minus_1, deg) in phi_vals.items():
        check(norm_z_minus_1 < 3 ** deg, f"Root of unity zeta_{m} != 1 cannot satisfy zeta - 1 in 3*O_F")


# ============================================================================
# SECTION 3: Audit of rounds/086/Bound.md Prefix Dichotomy & Sharpness
# ============================================================================

def verify_section_3_bound086_audit():
    # 3.1 Exact crossovers of C_086(alpha) = min(2a/3, max((1+27a)/45, (3+5a)/13))
    a_cross_12 = Q(61, 63)
    check((1 + 27 * a_cross_12) / 45 == (3 + 5 * a_cross_12) / 13, "Crossover (1+27a)/45 = (3+5a)/13 at 61/63")
    a_cross_triv = Q(9, 11)
    check((3 + 5 * a_cross_triv) / 13 == Q(2, 3) * a_cross_triv, "Crossover (3+5a)/13 = 2a/3 at 9/11")
    for num in range(0, 101):
        a = Q(num, 100)
        check(Q(3, 5) * a < (1 + 27 * a) / 45, "Case 0 (3a/5) strictly dominated by (1+27a)/45")

    # 3.2 Exact sharpness witness attaining q = 28/45 in rounds/086/Bound.md
    h, R, d = Q(1), Q(1), Q(0)
    q = Q(28, 45)
    P = 2 * R + d / 2 - 3 * q
    check(P == Q(2, 15), "086 witness P = 2/15")
    A1, A2, A3 = Q(6, 45), Q(6, 45), Q(4, 45)
    B1, B2, B3 = Q(6, 45), Q(6, 45), Q(6, 45)
    C1, C2, C3 = Q(0), Q(0), Q(2, 45)
    m5 = Q(8, 45)
    m1 = Q(1, 45)
    A = A1 + A2 + A3; B = B1 + B2 + B3; C = C1 + C2 + C3
    t = A + B + C + m5
    check(m1 + t == R, "086 witness radical sum = 1")
    check(m1 + 2 * A + 3 * B + 4 * C + 5 * m5 == 3 * h, "086 witness height sum = 3h")
    check(A1 + C1 <= P and A2 + C2 <= P and A3 + C3 <= P, "086 witness even blocks <= P")
    check(B1 <= P and B2 <= P and B3 <= P, "086 witness cube blocks <= P")
    # Check ALL 4 prefixes of 086/Bound.md give max >= 28/45:
    for z in (Q(0), B1, B1 + B2, B1 + B2 + B3):
        check(max(t - A - z, R - h + A + 2 * z) >= q, "086 witness survives all 4 prefixes at q=28/45")
    # Check that the alternative free set {A1, A2, B1} immediately beats 28/45 -> 26/45!
    rad_alt = A1 + A2 + B1
    exc_alt = A1 + A2 + 2 * B1
    check(max(t - rad_alt, R - h + exc_alt) == Q(26, 45) < q,
          "Alternative free set {A1, A2, B1} drops 28/45 witness to 26/45")


# ============================================================================
# SECTION 4: Exact Homogeneous Farkas Certificates for New Sharper Exponents
# ============================================================================

def _vec_add(d_list):
    out = {}
    for d in d_list:
        for k, v in d.items():
            out[k] = out.get(k, Q(0)) + Q(v)
    return out


def _make_per_coord_base(K, ks, reg):
    """Build homogeneous base inequalities A x <= 0 (with x >= 0) and exact slack weights."""
    names = ['h', 'd', 'q']
    for i in (1, 2, 3):
        for e in range(1, K):
            names.append(f'm{i}_{e}')
        names.append(f'rem{i}')
    idx = {s: k for k, s in enumerate(names)}
    nv = len(names)

    def vec(dc):
        v = [Q(0)] * nv
        for k, val in dc.items():
            v[idx[k]] = Q(val)
        return v

    def r_d(i, c=1):
        d = {f'm{i}_{e}': c for e in range(1, K)}
        d[f'rem{i}'] = c
        return d

    def R_d(c=1):
        return _vec_add([r_d(1, c), r_d(2, c), r_d(3, c)])

    rows, sls = [], []
    def add_le(dc, sl):
        rows.append(vec(dc))
        sls.append(Q(sl))

    # 0: R + d <= h (exact, slack 0)
    add_le(_vec_add([R_d(1), {'d': 1, 'h': -1}]), 0)
    # 1: r1 <= r2 (exact, slack 0)
    add_le(_vec_add([r_d(1, 1), r_d(2, -1)]), 0)
    # 2: r2 <= r3 (exact, slack 0)
    add_le(_vec_add([r_d(2, 1), r_d(3, -1)]), 0)
    # 3: q <= r1 + r2 + e (Energy.md:17, slack 1)
    add_le(_vec_add([{'q': 1}, r_d(1, -1), r_d(2, -1)]), 1)
    # 4..6: h_i <= h (Packing.md:3, exact, slack 0)
    for i in (1, 2, 3):
        hd = {f'm{i}_{e}': e for e in range(1, K)}
        hd[f'rem{i}'] = K
        hd['h'] = -1
        add_le(hd, 0)
    # 7: Region split q <= 2r1 (A) or 2r1 <= q (B) (exact, slack 0)
    # 8..: Sharp Projective.md:7 per (k, i in 2,3,1)
    if reg == 'A':
        add_le(_vec_add([{'q': 1}, r_d(1, -2)]), 0)
        for k in ks:
            for i in (2, 3):
                xd = {f'm{i}_{e}': 1 for e in range(2, K) if e % k == 0}
                add_le(_vec_add([xd, R_d(-1), r_d(1, -1), {'q': 2, 'd': Q(-1, 2)}]), 1)
            xd = {f'm1_{e}': 1 for e in range(2, K) if e % k == 0}
            add_le(_vec_add([xd, R_d(-1), r_d(2, -1), {'q': 2, 'd': Q(-1, 2)}]), 1)
    else:
        add_le(_vec_add([r_d(1, 2), {'q': -1}]), 0)
        for k in ks:
            for i in (2, 3):
                xd = {f'm{i}_{e}': 1 for e in range(2, K) if e % k == 0}
                add_le(_vec_add([xd, R_d(-1), r_d(1, 1), {'q': 1, 'd': Q(-1, 2)}]), 1)
            xd = {f'm1_{e}': 1 for e in range(2, K) if e % k == 0}
            # In Region B, max(q, 2*r2) <= 2*r2 + e from q <= r1+r2+e <= 2*r2+e, so slack is 2e!
            add_le(_vec_add([xd, R_d(-1), r_d(2, -1), {'q': 2, 'd': Q(-1, 2)}]), 2)
    return names, idx, vec, R_d, rows, sls


def verify_farkas_leaf(rows, sls, target, sparse_dual, label):
    """Verify y >= 0 and sum y_i * row_i >= target entrywise, returning exact slack sum."""
    nv = len(target)
    comb_vec = [Q(0)] * nv
    sl_sum = Q(0)
    for r_i, num, den in sparse_dual:
        w = Q(num, den)
        check(w > 0, f"{label}: dual weight must be strictly positive")
        check(0 <= r_i < len(rows), f"{label}: row index {r_i} out of range")
        row = rows[r_i]
        for j in range(nv):
            comb_vec[j] += w * row[j]
        sl_sum += w * sls[r_i]
    for j in range(nv):
        check(comb_vec[j] >= target[j], f"{label}: Farkas dual failed at coord {j}")
    return sl_sum


THM_A_DUALS = {
    ('A', 0): [(0,5,1),(1,5,1),(2,4,1),(3,3,1),(8,2,1),(9,2,1),(14,2,1)],
    ('A', 1): [(0,36,17),(1,18,17),(2,30,17),(4,8,17),(5,8,17),(6,8,17),(8,8,17),(9,8,17),(10,8,17),(11,16,17),(12,16,17),(13,2,1),(14,32,17),(15,9,17)],
    ('A', 2): [(0,20,13),(1,36,13),(2,22,13),(4,8,13),(5,8,13),(6,8,13),(8,8,13),(9,8,13),(10,8,13),(11,2,1),(12,16,13),(14,32,13),(15,5,13)],
    ('A', 3): [(0,8,11),(1,26,11),(2,21,11),(3,7,11),(4,9,11),(5,9,11),(6,9,11),(8,9,11),(9,9,11),(10,9,11),(12,2,1),(14,36,11),(15,2,11)],
    ('A', 4): [(1,2,1),(2,3,1),(3,3,1),(4,1,1),(5,1,1),(6,1,1),(8,1,1),(9,1,1),(10,1,1),(14,4,1)],
    ('B', 0): [(0,5,1),(1,1,1),(2,4,1),(3,7,1),(8,2,1),(9,2,1),(14,2,1)],
    ('B', 1): [(0,3,1),(2,5,2),(3,3,1),(5,1,2),(6,1,2),(8,1,2),(9,1,2),(11,1,1),(12,1,1),(13,2,1),(14,2,1),(15,1,1)],
    ('B', 2): [(0,3,1),(2,5,2),(3,5,1),(5,1,2),(6,1,2),(8,1,2),(9,1,2),(11,3,1),(12,1,1),(14,2,1),(15,1,1)],
    ('B', 3): [(0,2,1),(2,7,2),(3,13,2),(4,1,2),(5,1,2),(6,1,2),(8,1,2),(9,1,2),(10,1,2),(12,2,1),(14,2,1),(15,1,2)],
    ('B', 4): [(2,3,1),(3,5,1),(4,1,1),(5,1,1),(6,1,1),(8,1,1),(9,1,1),(10,1,1),(14,4,1)],
}

THM_B_JSON = (
    '{"A":["B",[[1,2],[2,2],[3,2],[1,3],[2,3]],["B",[[3,3],[1,4]],["B",[[1,3],[2,3],[3,3]],["B",[[1,2'
    '],[3,3],[2,4]],["B",[[2,2],[1,2],[3,3],[2,3],[1,4]],["L",[[1,16,3],[2,9,2],[4,1,1],[5,1,1],[6,1,'
    '1],[8,7,3],[9,3,1],[10,5,3],[12,1,2],[14,2,1],[15,2,1],[16,2,1],[18,5,2],[19,7,6],[20,3,2],[21,2'
    ',3],[22,1,6]]],["L",[[1,66,13],[2,59,13],[4,1,1],[5,1,1],[6,14,13],[8,32,13],[9,36,13],[10,25,13'
    '],[12,8,13],[14,2,1],[15,22,13],[16,2,1],[18,34,13],[19,17,13],[20,20,13],[21,7,13],[22,1,13]]]]'
    ',["L",[[1,11,2],[2,9,2],[4,1,1],[5,3,2],[6,3,2],[8,9,2],[9,3,2],[10,3,2],[12,7,2],[16,2,1],[18,9'
    ',2],[19,3,2],[21,1,1]]]],["L",[[1,198,25],[2,4,1],[4,46,25],[5,36,25],[6,26,25],[8,36,25],[9,78,'
    '25],[12,152,25],[15,52,25],[18,138,25],[19,18,25],[20,33,25]]]],["L",[[0,6,1],[1,1,1],[2,5,1],[1'
    '0,9,1],[12,6,1],[19,3,1]]]],["B",[[1,2],[2,2],[3,2]],["B",[[1,2],[3,2],[2,2],[1,3]],["L",[[0,1,1'
    '],[1,7,1],[2,17,4],[4,3,2],[5,5,4],[6,5,4],[8,5,4],[9,5,4],[10,1,2],[11,13,2],[12,5,2],[13,1,1],'
    '[18,2,1],[20,5,1]]],["L",[[0,6,1],[1,1,1],[2,5,1],[8,3,1],[9,3,1],[10,3,1],[13,6,1],[20,3,1]]]],'
    '["L",[[0,6,1],[1,4,1],[2,5,1],[8,3,1],[9,3,1],[10,3,1],[11,3,1],[13,3,1],[18,3,2],[19,3,2]]]]],"'
    'B":["B",[[1,2],[2,2],[3,2],[1,3],[2,3]],["B",[[3,3],[3,5]],["B",[[3,3],[2,3],[1,4]],["B",[[1,2],'
    '[2,2],[3,3],[2,4]],["B",[[2,2],[1,3],[2,3],[3,3],[3,4]],["B",[[3,2],[3,3],[1,3],[2,3],[1,4]],["B'
    '",[[1,2],[3,2],[2,3],[3,4],[1,4],[2,4]],["B",[[2,2],[3,2],[1,2],[3,3],[1,4],[3,4],[2,4]],["L",[['
    '2,9,1],[3,15,1],[4,1,1],[5,1,1],[6,1,1],[8,1,1],[9,1,1],[10,1,1],[14,2,1],[15,2,1],[16,2,1],[18,'
    '2,1],[21,1,1],[22,1,1],[23,1,1],[25,1,1]]],["L",[[2,407,90],[3,403,45],[4,23,45],[5,61,30],[6,29'
    ',18],[8,65,18],[9,9,2],[14,59,45],[15,3,1],[16,23,45],[21,103,45],[22,8,3],[23,161,45],[24,41,45'
    '],[25,52,45]]]],["B",[[1,2],[3,2],[2,3],[2,4],[3,4]],["L",[[3,2,1],[5,13,5],[6,2,1],[8,34,5],[9,'
    '11,5],[14,3,1],[15,4,1],[22,4,1],[23,24,5],[24,8,5],[25,23,5]]],["B",[[3,2],[1,2],[2,3],[2,4],[1'
    ',4]],["L",[[2,64,9],[3,8323,675],[4,559,675],[5,16,9],[6,32,27],[8,1022,675],[9,2588,675],[10,55'
    '9,675],[15,64,27],[16,1118,675],[18,98,75],[21,136,75],[22,1576,675],[23,16,27],[25,196,225],[26'
    ',718,675]]],["L",[[3,2,1],[5,16,5],[6,2,1],[8,44,5],[9,16,5],[15,4,1],[18,12,5],[21,1,1],[22,14,'
    '5],[23,33,5],[26,11,5]]]]]],["B",[[3,2],[2,2],[3,3],[1,3],[2,4]],["L",[[2,2,1],[3,4,1],[5,2,1],['
    '6,2,1],[8,1,1],[9,4,1],[11,3,1],[14,4,1],[15,4,1],[18,2,1],[20,3,1],[22,2,1],[23,1,1],[24,5,1]]]'
    ',["B",[[3,2],[2,2],[3,3],[2,3],[1,4]],["L",[[5,41,16],[6,16,7],[8,23,4],[9,279,112],[14,51,16],['
    '15,32,7],[18,37,16],[22,489,112],[23,207,112],[25,949,112]]],["B",[[3,2],[2,2],[3,3],[2,3],[1,3]'
    '],["L",[[2,1,1],[3,2,1],[5,3,1],[6,3,1],[8,30,7],[9,82,7],[20,36,7],[21,18,7],[22,4,1],[23,6,7],'
    '[24,9,7],[25,6,7],[26,2,7]]],["L",[[2,1,1],[3,2,1],[5,3,1],[6,3,1],[8,4,1],[9,12,1],[20,36,7],[2'
    '1,2,1],[22,34,7],[23,8,7],[24,1,1],[25,4,7],[26,2,7]]]]]]],["B",[[1,2],[1,3],[2,3],[3,3],[1,4]],'
    '["B",[[2,2],[2,3],[3,3]],["B",[[2,2],[1,3],[3,3],[2,3],[2,4]],["L",[[5,16,5],[6,16,5],[8,3,1],[9'
    ',67,5],[22,17,5],[23,16,5],[24,34,5],[25,16,5]]],["L",[[2,1,4],[5,13,4],[6,13,4],[8,25,4],[9,39,'
    '4],[21,1,2],[22,13,6],[23,7,1],[24,6,1],[25,4,3]]]],["L",[[2,103,14],[3,111,7],[4,10,7],[5,3,2],'
    '[6,17,14],[8,51,14],[9,17,14],[14,8,7],[16,10,7],[18,17,7],[20,10,7],[21,5,7],[23,18,7],[24,8,7]'
    ']]],["L",[[5,8,3],[6,3,1],[8,16,3],[9,7,2],[12,7,2],[13,1,1],[14,8,3],[18,11,2],[20,47,6],[22,1,'
    '6],[23,5,2]]]]],["B",[[3,2],[1,2],[3,3],[3,4]],["L",[[2,43,8],[3,11,1],[4,3,4],[5,17,8],[6,11,8]'
    ',[8,47,8],[9,21,8],[12,9,4],[16,3,4],[18,11,4],[19,11,4],[20,3,2],[21,5,4],[22,3,2]]],["B",[[1,2'
    '],[2,2],[3,2],[3,3]],["L",[[2,1,1],[3,3,1],[5,3,1],[6,2,1],[8,15,2],[9,15,2],[12,1,1],[18,1,1],['
    '19,4,1],[20,5,1],[21,3,2],[22,1,2],[23,2,1]]],["L",[[2,137,20],[3,137,10],[4,61,50],[5,183,100],'
    '[6,183,100],[8,183,100],[9,183,100],[12,156,25],[18,287,50],[20,79,50],[23,52,25]]]]]],["B",[[3,'
    '3],[2,3],[1,3]],["B",[[2,2],[3,3]],["B",[[2,2],[3,2],[3,3],[2,3]],["L",[[2,6,1],[3,5,1],[4,1,1],'
    '[5,2,1],[6,2,1],[8,2,1],[9,2,1],[10,7,1],[20,2,1],[21,4,1],[23,4,1]]],["L",[[5,100,31],[6,197,62'
    '],[8,100,31],[9,197,62],[10,15,62],[12,294,31],[18,300,31],[20,5,62],[21,111,31],[22,3,31],[23,1'
    '03,31]]]],["L",[[4,13,80],[5,16,5],[6,4,1],[8,129,20],[12,89,10],[18,8,1],[19,24,5],[22,97,20]]]'
    '],["L",[[5,4,1],[6,4,1],[11,2,1],[12,14,1],[18,12,1],[21,5,1]]]]],["B",[[3,3]],["B",[[2,3],[3,3]'
    '],["B",[[2,2],[1,2],[3,3],[1,3],[2,4]],["L",[[2,104,47],[4,6,47],[5,108,47],[6,310,47],[10,6,47]'
    ',[12,176,47],[14,108,47],[15,432,47],[18,230,47],[19,283,47],[21,2,1],[22,216,47]]],["B",[[2,2],'
    '[3,2],[3,3],[2,4]],["L",[[2,9,4],[4,1,4],[5,11,4],[6,7,1],[8,11,2],[10,1,4],[12,3,1],[15,6,1],[1'
    '8,3,1],[19,23,4],[20,9,2],[21,5,2],[22,5,4],[23,1,1]]],["L",[[2,1262,307],[4,198,307],[5,730,307'
    '],[6,3056,307],[8,2326,307],[10,198,307],[12,466,307],[15,932,307],[18,396,307],[19,2559,307],[2'
    '0,1460,307],[21,1064,307],[23,532,307]]]]],["L",[[2,6,1],[3,31,3],[4,1,1],[5,2,1],[6,8,3],[8,2,1'
    '],[10,1,1],[11,8,3],[12,16,3],[18,16,3],[19,2,3],[20,8,3],[21,2,1]]]],["L",[[4,1,6],[5,4,1],[6,4'
    ',1],[12,46,3],[17,4,1],[18,8,1],[19,1,1],[20,14,3]]]]],["B",[[1,2],[2,2],[3,2]],["B",[[2,2],[3,2'
    '],[1,3]],["B",[[1,2],[1,3]],["B",[[1,2],[3,2],[2,2],[2,3]],["B",[[2,3],[3,3]],["L",[[5,7,2],[6,7'
    ',2],[8,2,1],[9,2,1],[11,17,2],[12,4,1],[18,4,1],[20,15,2],[22,7,2],[23,3,2]]],["L",[[5,4,1],[6,4'
    ',1],[11,10,1],[12,6,1],[18,4,1],[20,8,1],[22,4,1],[23,1,1]]]],["B",[[2,2],[3,2],[2,5]],["B",[[3,'
    '2],[2,2],[1,2],[1,3],[2,4],[2,5]],["B",[[2,2],[3,2],[3,4],[3,5]],["B",[[3,2],[2,3]],["B",[[2,2],'
    '[2,3]],["B",[[2,2],[3,2],[2,4],[3,4]],["L",[[2,2,1],[3,4,1],[5,2,1],[6,2,1],[11,8,1],[12,8,1],[2'
    '2,1,1],[24,4,1],[25,4,1],[26,1,1],[27,1,1],[28,2,1]]],["L",[[2,1,1],[3,2,1],[5,3,1],[6,3,1],[11,'
    '10,1],[12,6,1],[22,2,1],[24,6,1],[25,6,1],[28,1,1]]]],["L",[[0,4,1],[2,22,3],[3,37,3],[5,2,3],[6'
    ',1,1],[11,8,1],[12,4,1],[19,1,1],[22,1,1],[24,2,1],[25,3,1],[27,5,3]]]],["L",[[0,3,1],[2,6,1],[3'
    ',12,1],[5,1,1],[6,1,1],[9,1,1],[11,8,1],[12,4,1],[19,1,1],[22,1,1],[24,3,1],[25,2,1],[26,1,1]]]]'
    ',["B",[[2,2],[3,2],[3,3],[3,5]],["L",[[0,221,53],[2,396,53],[3,759,53],[5,33,53],[6,66,53],[8,13'
    '2,53],[9,99,53],[11,396,53],[19,66,53],[22,132,53],[24,66,53],[25,33,53],[26,66,53]]],["L",[[0,1'
    '2,5],[2,26,5],[3,38,5],[5,6,5],[6,4,1],[8,17,5],[9,3,5],[11,48,5],[19,24,5],[22,12,5],[24,12,5],'
    '[25,9,5],[26,2,5]]]]],["B",[[3,2],[2,2],[1,2],[1,3],[3,5]],["L",[[0,229,136],[3,33,8],[5,759,136'
    '],[6,99,68],[8,99,136],[9,297,68],[11,231,68],[12,99,17],[19,99,34],[20,99,34],[22,99,34],[24,99'
    ',34],[25,99,34]]],["L",[[0,2,7],[5,30,7],[6,30,7],[8,11,7],[9,11,7],[11,68,7],[12,20,7],[19,46,7'
    '],[20,34,7],[22,24,7],[24,1,1],[25,10,7]]]]],["L",[[0,1,1],[2,1,2],[3,3,1],[5,9,2],[6,5,2],[8,1,'
    '2],[9,5,2],[11,7,1],[12,5,1],[19,10,1],[22,3,1],[23,2,1]]]]],["L",[[5,13,4],[6,4,1],[8,3,1],[11,'
    '9,1],[12,4,1],[18,11,8],[19,17,4],[20,17,2],[21,23,8]]]],["B",[[2,2],[3,2],[2,5]],["B",[[3,2],[2'
    ',2],[2,4],[3,5]],["B",[[2,2],[3,2],[3,4]],["B",[[3,2],[2,2],[1,2],[2,4],[3,4],[2,5]],["B",[[3,2]'
    ',[1,3]],["B",[[2,2],[1,3]],["L",[[2,2,1],[3,4,1],[5,2,1],[6,2,1],[11,8,1],[12,8,1],[20,1,1],[22,'
    '4,1],[23,2,1],[24,4,1],[25,1,1],[26,1,1]]],["L",[[0,4,1],[2,22,3],[3,7,1],[5,2,3],[6,1,1],[11,8,'
    '3],[12,4,1],[13,16,3],[20,1,1],[21,1,1],[22,2,1],[23,8,3],[24,1,3],[26,5,3]]]],["L",[[0,160,43],'
    '[2,297,43],[3,396,43],[5,33,43],[6,33,43],[9,66,43],[11,132,43],[12,132,43],[13,198,43],[20,33,4'
    '3],[21,66,43],[22,99,43],[23,33,43],[25,66,43]]]],["L",[[0,1697,764],[2,1221,764],[5,1551,382],['
    '6,1353,764],[8,759,764],[9,627,191],[12,1749,382],[13,4191,764],[19,561,382],[20,1155,382],[22,1'
    '98,191],[23,2145,382],[24,1551,764]]]],["L",[[0,6,1],[2,10,1],[3,16,1],[8,3,1],[9,3,1],[13,4,1],'
    '[20,2,1],[23,1,1]]]],["B",[[3,2],[2,2],[3,3]],["L",[[0,48,13],[2,73,13],[5,27,13],[6,23,13],[9,3'
    '6,13],[11,6,13],[13,118,13],[19,46,13],[20,59,13],[23,46,13]]],["B",[[3,2],[2,2],[2,3]],["L",[[0'
    ',254,53],[2,440,53],[3,528,53],[5,22,53],[6,66,53],[8,165,53],[9,121,53],[13,308,53],[20,154,53]'
    ',[21,44,53],[22,33,53],[24,88,53]]],["L",[[0,6,1],[2,9,1],[3,16,1],[5,1,1],[6,3,1],[8,6,1],[9,4,'
    '1],[22,3,1],[23,3,1],[24,1,1]]]]]],["L",[[0,2,1],[2,2,1],[5,4,1],[6,2,1],[8,1,1],[9,3,1],[12,4,1'
    '],[13,6,1],[19,8,1],[20,3,1],[21,2,1]]]]],["L",[[0,9,1],[2,7,1],[3,14,1],[8,6,1],[9,6,1],[11,1,1'
    '],[18,1,2],[19,11,2]]]]]}'
)

WEAK_P_JSON = (
    '{"weakP_AB":["B",[],["B",[["A1",2],["A2",2],["A3",2],["B1",3],["B2",3],["B3",3]],["L",[[2,5,1],['
    '4,7,1],[6,5,1],[9,5,1],[14,10,1],[15,10,1]]],["B",[["A1",2],["A2",2],["A3",2],["B1",3]],["B",[["'
    'B1",3],["B2",3]],["B",[["A1",2],["B2",3],["B3",3]],["L",[[0,8,3],[2,13,3],[4,13,3],[5,2,1],[6,13'
    ',3],[7,8,3],[9,13,3],[15,2,3],[16,28,3],[17,2,3],[18,22,3]]],["B",[["A1",2],["A2",2],["A3",2],["'
    'B2",3]],["L",[[0,120,7],[2,5,7],[4,5,7],[5,64,7],[6,5,7],[7,10,1],[9,5,7],[10,20,7],[11,10,7],[1'
    '6,2,1],[18,30,7],[19,6,7]]],["L",[[0,16,1],[2,1,1],[4,1,1],[5,10,1],[6,1,1],[7,8,1],[9,1,1],[10,'
    '2,1],[11,1,1],[16,4,1],[18,3,1],[19,1,1]]]]],["L",[[0,262,13],[3,142,13],[5,142,13],[17,71,13]]]'
    '],["B",[["A1",2],["A2",2],["A3",2]],["B",[["A2",2],["A3",2],["B1",3]],["B",[["A1",2],["A2",2],["'
    'B2",3]],["L",[[0,8,1],[2,3,1],[4,3,1],[5,4,1],[6,3,1],[7,6,1],[9,3,1],[10,6,1],[11,2,1],[16,2,1]'
    ',[18,10,1],[19,2,1]]],["L",[[0,20,1],[2,5,1],[4,5,1],[5,12,1],[19,5,1]]]],["L",[[0,262,13],[3,14'
    '2,13],[4,71,13],[6,71,13],[18,71,13]]]],["L",[[0,20,1],[2,5,1],[3,7,1],[4,5,1],[6,5,1],[16,7,2],'
    '[17,3,2]]]]]],["L",[[0,20,1],[1,22,1],[14,5,1]]]],"weakP_ABC":["B",[],["B",[["A1",2],["A2",2],["'
    'A3",2],["B1",3],["B2",3],["B3",3]],["L",[[2,6,1],[4,7,1],[6,6,1],[9,6,1],[14,12,1],[15,12,1]]],['
    '"B",[["A1",2],["A2",2],["A3",2],["B1",3]],["B",[["B1",3],["B2",3]],["B",[["A1",2],["B2",3],["B3"'
    ',3]],["L",[[0,4,3],[2,17,3],[4,17,3],[5,1,1],[6,17,3],[7,4,3],[9,17,3],[15,1,3],[16,35,3],[17,1,'
    '3],[18,32,3]]],["B",[["A1",2],["A2",2],["A3",2],["B2",3]],["L",[[0,12,1],[2,3,1],[4,3,1],[5,1,1]'
    ',[6,3,1],[7,12,1],[9,3,1],[10,2,1],[11,1,1],[16,1,1],[17,5,1],[18,3,1],[19,6,1]]],["L",[[0,52,3]'
    ',[2,5,3],[4,5,3],[5,12,1],[6,5,3],[7,19,3],[9,5,3],[10,1,1],[11,1,2],[16,20,3],[18,3,2],[19,17,6'
    ']]]]],["L",[[0,313,13],[3,162,13],[5,162,13],[17,81,13]]]],["B",[["A1",2],["A2",2],["A3",2]],["B'
    '",[["A1",2],["A2",2],["A3",2],["C1",4]],["B",[["A1",2],["A2",2],["A3",2],["C2",4],["C3",4]],["B"'
    ',[["A1",2],["A2",2],["B1",3]],["B",[["A2",2],["A3",2],["B1",3]],["B",[["A1",2],["A2",2],["A3",2]'
    ',["C1",4],["C3",4]],["B",[["A1",2],["A2",2],["A3",2],["C1",4],["C2",4]],["L",[[0,4,1],[5,10,1],['
    '7,10,1],[9,5,1],[10,4,1],[16,1,1],[18,1,1],[19,3,1],[20,4,1],[21,8,1],[22,2,1],[23,2,1]]],["L",['
    '[0,12,1],[3,10,1],[5,6,1],[7,6,1],[9,3,1],[16,2,1],[18,6,1],[19,6,1],[23,1,1]]]],["L",[[0,12,1],'
    '[3,10,1],[5,6,1],[7,6,1],[9,3,1],[16,2,1],[18,6,1],[19,6,1],[22,1,1]]]],["L",[[0,24,1],[3,12,1],'
    '[4,7,1],[6,6,1],[21,6,1]]]],["L",[[0,24,1],[2,6,1],[3,12,1],[4,7,1],[20,6,1]]]],["L",[[0,313,13]'
    ',[3,81,13],[4,243,26],[6,243,26],[10,81,13],[11,81,26],[16,81,26],[19,81,26]]]],["B",[["A2",2],['
    '"A3",2],["B1",3]],["L",[[0,51,2],[2,15,2],[3,7,1],[4,9,2],[6,9,2],[8,3,1],[16,5,1],[18,5,2],[19,'
    '3,1]]],["L",[[0,24,1],[2,3,1],[3,10,1],[4,6,1],[6,6,1],[16,2,1],[18,1,1],[19,3,1]]]]],["L",[[0,2'
    '4,1],[2,6,1],[3,7,1],[4,6,1],[6,6,1],[16,7,2],[17,5,2]]]]]],["L",[[0,24,1],[1,25,1],[14,6,1]]]]}'
)


def verify_section_4_sharper_exponents():
    # --- 4.1 Theorem A: K=5, k in {2,3}, EXACT SAME 4 prefixes [A, A+B1, A+B1+B2, A+B] ---
    # Proves 13q <= 3h + 5R + (3/2)d + 13e universally!
    K = 5
    A_all = [(1, 2), (2, 2), (3, 2)]
    prefixes = [A_all, A_all + [(1, 3)], A_all + [(1, 3), (2, 3)], A_all + [(1, 3), (2, 3), (3, 3)]]
    max_sl_A = Q(0)
    for reg in ('A', 'B'):
        names, idx, vec, R_d, base_rows, base_sls = _make_per_coord_base(K, (2, 3), reg)
        target = vec(_vec_add([{'q': 13, 'h': -3, 'd': Q(-3, 2)}, R_d(-5)]))
        for case in range(5):
            rows = base_rows[:]
            sls = base_sls[:]
            if case > 0:
                Sprev = set(prefixes[case - 1])
                ld = {'q': 1}
                for i in (1, 2, 3):
                    for e in range(2, K):
                        if (i, e) not in Sprev:
                            ld[f'm{i}_{e}'] = -1
                    ld[f'rem{i}'] = -1
                rows.append(vec(ld)); sls.append(Q(1))
            if case < 4:
                Scur = prefixes[case]
                rd = _vec_add([{'q': 1, 'h': 1}, R_d(-1)])
                for i, e in Scur:
                    rd[f'm{i}_{e}'] = rd.get(f'm{i}_{e}', Q(0)) - (e - 1)
                rows.append(vec(rd)); sls.append(Q(1))
            sl = verify_farkas_leaf(rows, sls, target, THM_A_DUALS[(reg, case)], f"ThmA({reg},{case})")
            if sl > max_sl_A:
                max_sl_A = sl
    check(max_sl_A == Q(13), f"Theorem A exact max slack = 13, got {max_sl_A}")

    # --- 4.2 Theorem B: K=7, k in {2,3,5}, 55-leaf selective free-set decision tree ---
    # Proves 33q <= 3h + 17(R + d) + (1027/31)e universally!
    thmB_trees = json.loads(THM_B_JSON)
    K7 = 7
    leaf_counts = {}
    max_sl_B = {}
    for reg in ('A', 'B'):
        names, idx, vec, R_d, base_rows, base_sls = _make_per_coord_base(K7, (2, 3, 5), reg)
        # Add Packing.md:21 empty-set bound q <= t + e (since R - h <= -d <= 0 <= t)
        ld0 = {'q': 1}
        for i in (1, 2, 3):
            for e in range(2, K7):
                ld0[f'm{i}_{e}'] = -1
            ld0[f'rem{i}'] = -1
        base_rows.append(vec(ld0)); base_sls.append(Q(1))
        target = vec(_vec_add([{'q': 33, 'h': -3, 'd': -17}, R_d(-17)]))
        cnt = 0
        msl = Q(0)

        def walk_B(node, rows, sls, path):
            nonlocal cnt, msl
            if node[0] == 'L':
                sl = verify_farkas_leaf(rows, sls, target, node[1], f"ThmB({reg}:{path})")
                cnt += 1
                if sl > msl:
                    msl = sl
                return
            check(node[0] == 'B', "Invalid tree tag")
            fs = [(int(i), int(e)) for i, e in node[1]]
            for i, e in fs:
                check(i in (1, 2, 3) and e in (2, 3, 4, 5), "ThmB branches only on multiplicities 2..5")
            fs_set = set(fs)
            check(len(fs_set) == len(fs), "Duplicate atom in free set")
            # Left child: q <= t - rad(fs) + e
            ld = {'q': 1}
            for i in (1, 2, 3):
                for e in range(2, K7):
                    if (i, e) not in fs_set:
                        ld[f'm{i}_{e}'] = -1
                ld[f'rem{i}'] = -1
            # Right child: q <= R - h + exc(fs) + e
            rd = _vec_add([{'q': 1, 'h': 1}, R_d(-1)])
            for i, e in fs:
                rd[f'm{i}_{e}'] = rd.get(f'm{i}_{e}', Q(0)) - (e - 1)
            walk_B(node[2], rows + [vec(ld)], sls + [Q(1)], path + 'L')
            walk_B(node[3], rows + [vec(rd)], sls + [Q(1)], path + 'R')

        walk_B(thmB_trees[reg], base_rows, base_sls, '')
        leaf_counts[reg] = cnt
        max_sl_B[reg] = msl

    check(leaf_counts == {'A': 8, 'B': 47}, f"Theorem B leaf counts expected 8+47=55, got {leaf_counts}")
    check(max_sl_B['A'] == Q(507, 25) and max_sl_B['B'] == Q(1027, 31),
          f"Theorem B exact slacks expected 507/25 and 1027/31, got {max_sl_B}")

    # Strict dominance of Theorem B over rounds/084, 085, 086, and Theorem A across (3/5, 1]
    check(Q(20, 33) < Q(8, 13) < Q(50, 81) < Q(44, 71) < Q(28, 45) < Q(68, 105) < Q(46, 71) < Q(2, 3),
          "Exact strict exponent ordering at alpha=1")
    for k in range(61, 101):
        a = Q(k, 100)
        c_B = (3 + 17 * a) / 33
        c_A = min(Q(2, 3) * a, (3 + 5 * a) / 13)
        c_086 = min(Q(2, 3) * a, max((1 + 27 * a) / 45, (3 + 5 * a) / 13))
        c_085 = min(Q(2, 3) * a, (2 + 44 * a) / 71)
        check(c_B < Q(2, 3) * a and c_B < c_085 and c_B < c_086 and c_B < c_A,
              f"Theorem B strictly beats 084/085/086/ThmA at alpha={a}")
    check((3 + 17 * Q(3, 5)) / 33 == Q(2, 5) == Q(2, 3) * Q(3, 5), "Theorem B crosses 2a/3 at alpha=3/5")

    # --- 4.3 Weak-P all-subsets theorems (44/71 in 10 leaves; 50/81 in 15 leaves) ---
    wp_trees = json.loads(WEAK_P_JSON)
    wnames = ['h', 'R', 'd', 'q', 'A1', 'A2', 'A3', 'B1', 'B2', 'B3', 'C1', 'C2', 'C3', 'rem']
    wi = {s: k for k, s in enumerate(wnames)}
    wnv = len(wnames)
    def wv(dc):
        v = [Q(0)] * wnv
        for k, val in dc.items():
            v[wi[k]] = Q(val)
        return v
    wp_base_rows, wp_base_sls = [], []
    def wadd(dc, sl):
        wp_base_rows.append(wv(dc)); wp_base_sls.append(Q(sl))
    wadd({'R': 1, 'd': 1, 'h': -1}, 0)
    wadd({'q': 3, 'R': -2}, 3)
    for i in (1, 2, 3):
        wadd({f'A{i}': 1, f'C{i}': 1, 'R': -2, 'd': Q(-1, 2), 'q': 3}, 2)
        wadd({f'B{i}': 1, 'R': -2, 'd': Q(-1, 2), 'q': 3}, 2)
    wadd({'A1': 1, 'A2': 1, 'A3': 1, 'B1': 1, 'B2': 1, 'B3': 1, 'C1': 1, 'C2': 1, 'C3': 1, 'rem': 1, 'R': -1}, 0)
    wadd({'R': 1, 'h': -3, 'A1': 1, 'A2': 1, 'A3': 1, 'B1': 2, 'B2': 2, 'B3': 2, 'C1': 3, 'C2': 3, 'C3': 3, 'rem': 4}, 0)
    wadd({'A1': 1, 'A2': -1}, 0); wadd({'A2': 1, 'A3': -1}, 0)
    wadd({'B1': 1, 'B2': -1}, 0); wadd({'B2': 1, 'B3': -1}, 0)
    tv_names = ('A1', 'A2', 'A3', 'B1', 'B2', 'B3', 'C1', 'C2', 'C3', 'rem')

    for key, cq, ch, cRd, exp_leaves, exp_sl in (
        ('weakP_AB', 71, 15, 29, 10, Q(71)),
        ('weakP_ABC', 81, 18, 32, 15, Q(81)),
    ):
        target = wv({'q': cq, 'h': -ch, 'R': -cRd, 'd': -cRd})
        cnt = 0; msl = Q(0)
        def walk_w(node, rows, sls, path):
            nonlocal cnt, msl
            if node[0] == 'L':
                sl = verify_farkas_leaf(rows, sls, target, node[1], f"{key}:{path}")
                cnt += 1
                if sl > msl:
                    msl = sl
                return
            fs = [(str(vn), int(e)) for vn, e in node[1]]
            fs_set = {vn for vn, _ in fs}
            ld = {'q': 1}
            for vn in tv_names:
                if vn not in fs_set:
                    ld[vn] = -1
            rd = {'q': 1, 'R': -1, 'h': 1}
            for vn, e in fs:
                rd[vn] = rd.get(vn, Q(0)) - (e - 1)
            walk_w(node[2], rows + [wv(ld)], sls + [Q(1)], path + 'L')
            walk_w(node[3], rows + [wv(rd)], sls + [Q(1)], path + 'R')
        walk_w(wp_trees[key], wp_base_rows, wp_base_sls, '')
        check(cnt == exp_leaves and msl == exp_sl, f"{key}: expected {exp_leaves} leaves & slack {exp_sl}")


# ============================================================================
# SECTION 5: Exact Discrete-Block & Continuous-Splitting Barriers
# ============================================================================

def verify_profile_all_constraints_and_subsets(profile, q, h=Q(1), d=Q(0), ks_max=20, freeable_mults=None):
    """Verify a coordinate-multiplicity profile satisfies ALL Packing/Energy/Projective.md:7 bounds
    and survives EVERY subset of freeable blocks at rate >= q."""
    # profile: dict (i, e) -> Fraction >= 0 for i in {1,2,3}, e >= 1
    r = [Q(0), Q(0), Q(0)]
    hs = [Q(0), Q(0), Q(0)]
    for (i, e), val in profile.items():
        check(i in (1, 2, 3) and e >= 1 and val >= 0, "Valid profile entry")
        r[i - 1] += val
        hs[i - 1] += e * val
    R = sum(r)
    check(r[0] <= r[1] <= r[2], "Sorted radicals r1 <= r2 <= r3")
    check(R + d <= h, "R + delta <= h")
    check(all(hi <= h for hi in hs), "Per-coordinate heights h_i <= h")
    check(q <= r[0] + r[1], "Two-coordinate bound q <= r1 + r2")
    # Sharp Projective.md:7 for ALL k in 2..ks_max, ALL i in {1,2,3}, ALL c != i:
    for i in (1, 2, 3):
        for k in range(2, ks_max + 1):
            x_ik = sum(val for (ii, e), val in profile.items() if ii == i and e >= 2 and e % k == 0)
            for c in (1, 2, 3):
                if c == i:
                    continue
                rhs = R - r[c - 1] + d / 2 + max(q, 2 * r[c - 1])
                check(2 * q <= rhs - x_ik, f"Projective.md:7 violated at i={i}, c={c}, k={k}")
    # Check ALL subsets of freeable repeated blocks:
    t = sum(val for (i, e), val in profile.items() if e >= 2)
    free_blocks = [
        (i, e, val) for (i, e), val in profile.items()
        if e >= 2 and val > 0 and (freeable_mults is None or e in freeable_mults)
    ]
    min_bound = None
    for mask in range(1 << len(free_blocks)):
        rad = Q(0); exc = Q(0)
        for bit, (i, e, val) in enumerate(free_blocks):
            if (mask >> bit) & 1:
                rad += val
                exc += (e - 1) * val
        b = max(t - rad, R - h + exc)
        if min_bound is None or b < min_bound:
            min_bound = b
    check(min_bound >= q, f"Profile beaten by a free subset: {min_bound} < {q}")
    return min_bound


def verify_section_5_barriers():
    # 5.1 Universal All-K Discrete-Block / Single-Prime Barrier at q = 20/33 (alpha=1)
    # 6 nonzero repeated prime powers, ZERO remainder, survives ALL k >= 2 and ALL 2^6 = 64 subsets!
    barrier_20_33 = {
        (1, 3): Q(15, 99), (1, 5): Q(9, 99),
        (2, 1): Q(10, 99), (2, 3): Q(15, 99), (2, 4): Q(11, 99),
        (3, 1): Q(14, 99), (3, 3): Q(15, 99), (3, 4): Q(10, 99),
    }
    mb = verify_profile_all_constraints_and_subsets(barrier_20_33, Q(20, 33), ks_max=30, freeable_mults=None)
    check(mb == Q(20, 33), "Universal barrier attains exact min_F max = 20/33")

    # Verify partial-exponent fixing (1 <= a < e) and mult-1 fixing are strictly dominated on every prime:
    # Fixing p^a (1 <= a < e) pays radical w AND leaves excess (e-a)w > 0, vs fixing p^e paying w and leaving 0.
    # Fixing a mult-1 prime of mass w increases t_fix by w while leaving R - h + L unchanged:
    #   max(t_fix + w, R - h + L) >= max(t_fix, R - h + L).
    for (i, e), w in barrier_20_33.items():
        if e >= 2:
            for a in range(1, e):
                check((e - a) * w > 0, "Partial-exponent fixing strictly dominated by fixing full power")

    # 5.2 Cutoff-specific discrete barrier for k in {2,3} (first unconstrained prime p=5): exact 8/13,
    #     and general prime-cutoff lower-endpoint barrier alpha_p = 9/(2p+1) for primes p >= 5
    #     (note: composite e=6 is already constrained by k=2,3, so k in {2,3,5} jumps directly to p=7).
    barrier_K5 = {
        (1, 4): Q(2, 13), (1, 5): Q(1, 13),
        (2, 1): Q(1, 26), (2, 2): Q(2, 13), (2, 3): Q(2, 13), (2, 5): Q(1, 26),
        (3, 1): Q(1, 26), (3, 2): Q(2, 13), (3, 3): Q(2, 13), (3, 5): Q(1, 26),
    }
    check(verify_profile_all_constraints_and_subsets(barrier_K5, Q(8, 13), ks_max=4, freeable_mults={2, 3, 4}) == Q(8, 13),
          "Exact k in {2,3} (p=5) discrete barrier = 8/13 (even freeing {2,3,4})")

    for p in (5, 7, 11, 13, 17, 19, 23):
        alpha_p = Q(9, 2 * p + 1)
        q_p = Q(2, 3) * alpha_p  # = 6 / (2p+1)
        prof_p = {}
        for i in (1, 2, 3):
            prof_p[(i, 1)] = Q(1, 2 * p + 1)
            prof_p[(i, p)] = Q(2, 2 * p + 1)
        check(verify_profile_all_constraints_and_subsets(prof_p, q_p, ks_max=p - 1, freeable_mults=set(range(2, p))) == q_p,
              f"Lower endpoint barrier at prime cutoff p={p}: alpha={alpha_p}, q={q_p}")

    # 5.3 Weak-P exact extremizers for 44/71 (AB) and 50/81 (ABC)
    # 44/71 extremizer: h=R=1, d=0, q=44/71, P=2-132/71=10/71, Ai=8/71, Bi=10/71, Ci=2/71, rem=10/71, m1=1/71
    q44 = Q(44, 71); P44 = 2 - 3 * q44; t44 = Q(70, 71)
    check(P44 == Q(10, 71), "44/71 weakP P = 10/71")
    atoms44 = [(Q(8, 71), 2)] * 3 + [(Q(10, 71), 3)] * 3
    check(min(max(t44 - sum(a[0] for a in comb), sum((a[1] - 1) * a[0] for a in comb))
              for r_sz in range(7) for comb in combinations(atoms44, r_sz)) == q44,
          "44/71 weakP AB extremizer survives all 2^6 subsets")

    # 50/81 extremizer: h=R=1, d=0, q=50/81, P=12/81, A=(8,8,10)/81, B=(12,12,12)/81, C=(4,4,0)/81, rem=10/81, m1=1/81
    q50 = Q(50, 81); P50 = 2 - 3 * q50; t50 = Q(80, 81)
    check(P50 == Q(12, 81), "50/81 weakP P = 12/81")
    atoms50 = [(Q(8, 81), 2), (Q(8, 81), 2), (Q(10, 81), 2),
               (Q(12, 81), 3), (Q(12, 81), 3), (Q(12, 81), 3),
               (Q(4, 81), 4), (Q(4, 81), 4)]
    check(min(max(t50 - sum(a[0] for a in comb), sum((a[1] - 1) * a[0] for a in comb))
              for r_sz in range(len(atoms50) + 1) for comb in combinations(atoms50, r_sz)) == q50,
          "50/81 weakP ABC extremizer survives all 2^8 subsets")

    # 5.4 Exact Continuous-Splitting Barriers (if prime blocks could be split fractionally):
    # Continuous greedy optimum = max_{c >= 2} g(c), where
    #   g(c) = (1/c) * (R - h + sum_{2<=e<c} (e-1)*m_e + (c-1)*sum_{e>=c} m_e).
    def continuous_opt(m_by_e, R, h):
        return max(
            Q(1, c) * (R - h + sum((e - 1) * v for e, v in m_by_e.items() if 2 <= e < c)
                       + (c - 1) * sum(v for e, v in m_by_e.items() if e >= c))
            for c in range(2, 15)
        )
    # Weak-P continuous barrier: q = 3/5 (r_i=1/3, m_{i,2}=1/15, m_{i,3}=1/5, m_{i,4}=1/15)
    check(continuous_opt({2: Q(1, 5), 3: Q(3, 5), 4: Q(1, 5)}, Q(1), Q(1)) == Q(3, 5),
          "Exact weak-P continuous barrier = 3/5")
    # Sharp Projective.md:7 continuous barrier: q = 7/12 (r_i=1/3, m_{i,2}=1/12, m_{i,3}=1/6, m_{i,4}=1/12)
    prof_7_12 = {
        (1, 2): Q(1, 12), (1, 3): Q(1, 6), (1, 4): Q(1, 12),
        (2, 2): Q(1, 12), (2, 3): Q(1, 6), (2, 4): Q(1, 12),
        (3, 2): Q(1, 12), (3, 3): Q(1, 6), (3, 4): Q(1, 12),
    }
    check(verify_profile_all_constraints_and_subsets(prof_7_12, Q(7, 12), ks_max=20) == Q(7, 12),
          "7/12 profile satisfies all sharp Projective.md:7 bounds and all discrete subsets")
    check(continuous_opt({2: Q(1, 4), 3: Q(1, 2), 4: Q(1, 4)}, Q(1), Q(1)) == Q(7, 12),
          "Exact sharp Projective.md:7 continuous barrier = 7/12")


# ============================================================================
# SECTION 6: Seven Deliberate Mutated Failing Negative Controls
# ============================================================================

def verify_section_6_negative_controls():
    # NC-1: Mutated complex weight d_v = 1 (instead of d_v = 2) in Weil height h(P) over Q(sqrt(-5)).
    # On P_1 = [4 : 1+sqrt(-5) : 5+sqrt(-5)], M_v^2 = 30, N(J) = 2, N(I_1) = 8.
    # True (d_v=2): h_1 <= h <=> N(I_1) <= M_v^2 / N(J) <=> 8 <= 15 (holds).
    # Mutated (d_v=1): h_1 <= h_wrong <=> N(I_1)^2 <= M_v^2 / N(J)^2 <=> 64 <= 15/2 (fails).
    def nc1_wrong_dv_in_height():
        N_I1, M_v_sq, N_J = 8, 30, 2
        assert Q(N_I1 ** 2) <= Q(M_v_sq, N_J ** 2), "NC-1: d_v=1 breaks h_i <= h over Q(sqrt(-5))"
    expect_fail(nc1_wrong_dv_in_height, "NC-1 (d_v=1 breaks h_i <= h)")

    # NC-2: Mutated complex disk covering bound C*e^L (using d_v=1 instead of d_v=2) at L=5
    def nc2_wrong_complex_disk_cover():
        L = 5
        # Any cover of a disk of radius r by cells of diameter <= r*e^{-L} needs >= 4*e^{2L} cells
        claimed_cells_hi = 3 * (E_HI ** L)
        isodiametric_lb = 4 * (E_LO ** (2 * L))
        assert claimed_cells_hi >= isodiametric_lb, "NC-2: 3*e^L cannot cover a complex disk!"
    expect_fail(nc2_wrong_complex_disk_cover, "NC-2 (complex disk cover exponent e^L)")

    # NC-3: Mutated Minkowski covolume 2^{+r_2}*sqrt(|disc F|) (wrong sign on r_2) with tight c=1 at r_2=2
    def nc3_wrong_minkowski_covolume_sign():
        d, r1, r2 = 4, 0, 2
        # True covolume = 2^{-r2} * sqrt(|disc|); mutated = 2^{+r2} * sqrt(|disc|)
        # Body vol = 2^{r1} * pi^{r2} * sqrt(|disc|) must be >= 2^d * covolume_mutated
        vol_hi = Q(2 ** r1) * (PI_HI ** r2)
        mink_mutated = Q(2 ** d) * Q(2 ** r2)
        assert vol_hi >= mink_mutated, "NC-3: wrong 2^{+r2} covolume breaks Minkowski volume test"
    expect_fail(nc3_wrong_minkowski_covolume_sign, "NC-3 (wrong 2^{+r2} covolume sign)")

    # NC-4: Non-distinct tie-breaking on equilateral complex triple 1 + omega + omega^2 = 0 in Q(omega)
    def nc4_broken_tie_breaking():
        P0 = ((Q(1), Q(0)), (Q(0), Q(1)), (Q(1), Q(1)))
        P1 = ((Q(1), Q(0)), (Q(-1), Q(-1)), (Q(0), Q(-1)))
        # Broken tie-breaking picks smallest index for BOTH max and min => idx_max = idx_min = 0
        idx_max, idx_min = 0, 0
        # Then affine coordinate z_v = x_0 / x_0 = 1 identically, so |z_v(P0) - z_v(P1)| = 0 < 1!
        dz = P0[idx_min][0] / P0[idx_max][0] - P1[idx_min][0] / P1[idx_max][0]
        assert dz != 0, "NC-4: non-distinct tie-breaking collapses distinct points to z_v=1"
    expect_fail(nc4_broken_tie_breaking, "NC-4 (non-distinct tie-breaking in Q(omega))")

    # NC-5: Over-claiming exponent below the exact K=7 / all-K discrete barriers:
    #   (a) 33q <= 2h + 18(R+d) fails at (h=1, R=3/5, d=0, q=2/5)
    #   (b) q <= 3/5 at alpha=1 fails at the 6-block all-K barrier (q=20/33)
    def nc5a_overclaim_alpha_slope():
        h, R, d, q = Q(1), Q(3, 5), Q(0), Q(2, 5)
        assert 33 * q <= 2 * h + 18 * (R + d), "NC-5a: 33*(2/5) = 66/5 > 64/5 = 2 + 54/5"
    expect_fail(nc5a_overclaim_alpha_slope, "NC-5a (over-claimed slope 2h+18(R+d))")

    def nc5b_overclaim_below_20_33():
        q_barrier = Q(20, 33)
        assert q_barrier <= Q(3, 5), "NC-5b: discrete all-K barrier 20/33 exceeds 3/5"
    expect_fail(nc5b_overclaim_below_20_33, "NC-5b (over-claimed q <= 3/5 for discrete blocks)")

    # NC-6: Claiming Theorem A's q <= 8/13 under weak P = 2R - 3q and 086/Bound.md's 4 prefixes
    def nc6_weakP_4prefix_cannot_reach_8_13():
        q_086_witness = Q(28, 45)
        assert q_086_witness <= Q(8, 13), "NC-6: 086 witness 28/45 > 8/13"
    expect_fail(nc6_weakP_4prefix_cannot_reach_8_13, "NC-6 (weak-P 4-prefix cannot beat 28/45 to 8/13)")


def main():
    verify_section_1_minkowski_and_ideals()
    verify_section_2_complex_packing()
    verify_section_3_bound086_audit()
    verify_section_4_sharper_exponents()
    verify_section_5_barriers()
    verify_section_6_negative_controls()
    print(f"PASS Packing.py: {CHECK_COUNT} exact zero-float checks passed, {NC_COUNT} negative controls rejected")


if __name__ == "__main__":
    main()
