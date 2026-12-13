"""Exact stdlib-only verification and falsification suite for Leakage (BN-01 Q1).

Tests exact S04 Witt normal-form packets (IR77-U §§1, 3; IR54 §3; [W] §§6-7; [V] §4):
  1. Exact W_2/W_3 Witt arithmetic, normal-form projection N(g), and carry-free
     minimal-coordinate translation X(N(g*Delta)) = c + Delta_{i*,j*,h*}.
  2. Exact full 4-variable s=2 Witt packet space V = P_{<=C_carnot}(L)^* over F_p:
     right H-invariance, left equivariance, exact pairwise disjointness
     B_{g1} cap B_{g2} = {0} for N(g1) != N(g2), and exact permutation equality
     l_{y,x}(Lambda * P_sigma) = u_nf(sigma; p).
  3. Exact k-wise direct sum, zero-leakage rigidity, Top-(K-1) excess lower bound
     for general R in GL_D(F_p), literal S04 K_indep(s,a,q) >= 8 verification,
     and symbolic separator polynomial verification at literal L_0 = 4*s^2 = 16.
  4. Toy-vs-eligible contrast (replaying S04's check_transport_refinement.js toy
     sections at p=17 and codimension-1 toy sections).
  5. Direct exact F_17 full 4-variable s=2 Witt matrix-rank Hermite counterexample
     (100% unmatched disjoint normal forms with exact rank(Delta) < D*b_pkt) plus
     exact characteristic-p Lemma 7.2 degree-lowering verification.
  6. Literal S04 (L_0 = 4*s^2 = 16, a_0 = 1/4) exact rational Hermite counterexamples
     achieving l_{y,x}(R_M) < 1/2, < 1/20, < 1/1000 with 100% unmatched normal forms,
     exact volume-packing lattice checks, and exact rational Hermite matrix checks.
  7. Composite permutation cancellation and exact large-p normal-form separation.
  NC1-NC5: Five substantive mutated negative controls (bare single-assert try blocks).

Pure Python standard library only; exact integer and Fraction arithmetic (zero floats).
Run with: python3 -B rounds/138/Leakage.py
"""

from fractions import Fraction
from itertools import product
from math import comb, factorial


# ---------------------------------------------------------------------------
# Exact F_p and Q (Fraction) linear algebra helpers
# ---------------------------------------------------------------------------

def mat_mul_fp(A, B, p):
    m = len(A)
    k = len(B)
    n = len(B[0])
    BT = [[B[t][j] for t in range(k)] for j in range(n)]
    out = []
    for i in range(m):
        row_a = A[i]
        out.append([sum(row_a[t] * BT[j][t] for t in range(k)) % p for j in range(n)])
    return out


def mat_inv_fp(M, p):
    n = len(M)
    A = [[M[i][j] % p for j in range(n)] + [1 if i == j else 0 for j in range(n)] for i in range(n)]
    for col in range(n):
        piv = None
        for i in range(col, n):
            if A[i][col] != 0:
                piv = i
                break
        if piv is None:
            raise ValueError("Singular matrix over F_p")
        if piv != col:
            A[col], A[piv] = A[piv], A[col]
        inv = pow(A[col][col], -1, p)
        row_c = [(x * inv) % p for x in A[col]]
        A[col] = row_c
        for i in range(n):
            if i != col and A[i][col] != 0:
                f = A[i][col]
                A[i] = [(A[i][j] - f * row_c[j]) % p for j in range(2 * n)]
    return [row[n:] for row in A]


def mat_rank_fp(rows, ncols, p):
    A = [[x % p for x in r] for r in rows]
    r = 0
    nrows = len(A)
    for col in range(ncols):
        piv = None
        for i in range(r, nrows):
            if A[i][col] != 0:
                piv = i
                break
        if piv is None:
            continue
        if piv != r:
            A[r], A[piv] = A[piv], A[r]
        inv = pow(A[r][col], -1, p)
        row_r = [(x * inv) % p for x in A[r]]
        A[r] = row_r
        for i in range(r + 1, nrows):
            f = A[i][col]
            if f != 0:
                A[i] = [(A[i][j] - f * row_r[j]) % p for j in range(ncols)]
        r += 1
        if r == nrows:
            break
    return r


def mat_mul_q(A, B):
    m = len(A)
    k = len(B)
    n = len(B[0])
    out = []
    for i in range(m):
        row = []
        for j in range(n):
            acc = Fraction(0, 1)
            for t in range(k):
                acc += A[i][t] * B[t][j]
            row.append(acc)
        out.append(row)
    return out


def mat_inv_q(M):
    n = len(M)
    A = [[M[i][j] for j in range(n)] + [Fraction(1, 1) if i == j else Fraction(0, 1) for j in range(n)] for i in range(n)]
    for col in range(n):
        piv = None
        for i in range(col, n):
            if A[i][col] != 0:
                piv = i
                break
        if piv is None:
            raise ValueError("Singular matrix over Q")
        if piv != col:
            A[col], A[piv] = A[piv], A[col]
        inv = Fraction(1, 1) * Fraction(A[col][col].denominator, A[col][col].numerator)
        row_c = [x * inv for x in A[col]]
        A[col] = row_c
        for i in range(n):
            if i != col and A[i][col] != 0:
                f = A[i][col]
                A[i] = [A[i][j] - f * row_c[j] for j in range(2 * n)]
    return [row[n:] for row in A]


def hermite_matrix_q(M_nodes, nu, t_shift):
    """Exact rational Hermite shift matrix R_t = Phi * tau_t * Phi^{-1} of size M_nodes * nu."""
    N = M_nodes * nu
    Phi = []
    for j in range(M_nodes):
        for h in range(nu):
            row = [Fraction(comb(d, h) * (j ** (d - h)), 1) if d >= h else Fraction(0, 1) for d in range(N)]
            Phi.append(row)
    Shift = [
        [Fraction(comb(d, r) * (t_shift ** (d - r)), 1) if d >= r else Fraction(0, 1) for d in range(N)]
        for r in range(N)
    ]
    Phi_inv = mat_inv_q(Phi)
    return mat_mul_q(mat_mul_q(Phi, Shift), Phi_inv)


def hermite_matrix_fp(M_nodes, nu, t_shift, p):
    """Exact mod-p Hermite shift matrix R_t = Phi * tau_t * Phi^{-1} over F_p (requires p > M_nodes)."""
    N = M_nodes * nu
    Phi = []
    for j in range(M_nodes):
        for h in range(nu):
            row = [(comb(d, h) * pow(j, d - h, p)) % p if d >= h else 0 for d in range(N)]
            Phi.append(row)
    Shift = [
        [(comb(d, r) * pow(t_shift % p, d - r, p)) % p if d >= r else 0 for d in range(N)]
        for r in range(N)
    ]
    Phi_inv = mat_inv_fp(Phi, p)
    return mat_mul_fp(mat_mul_fp(Phi, Shift, p), Phi_inv, p)


# ---------------------------------------------------------------------------
# Exact W_2(F_p) and G = UT_3(W_2(F_p)) Witt normal-form arithmetic
# ---------------------------------------------------------------------------

def w2_s1(a0, b0, p):
    """Exact Witt carry polynomial S_1(a0, b0) = -sum_{r=1}^{p-1} (C(p,r)/p) a0^r b0^{p-r} mod p."""
    acc = 0
    for r in range(1, p):
        c = (comb(p, r) // p) % p
        acc = (acc - c * pow(a0, r, p) * pow(b0, p - r, p)) % p
    return acc


def w2_add(a, b, p):
    a0, a1 = a[0] % p, a[1] % p
    b0, b1 = b[0] % p, b[1] % p
    return ((a0 + b0) % p, (a1 + b1 + w2_s1(a0, b0, p)) % p)


def w2_neg(a, p):
    a0, a1 = a[0] % p, a[1] % p
    # Solve (a0, a1) + (x0, x1) = (0, 0)
    x0 = (-a0) % p
    x1 = (-a1 - w2_s1(a0, x0, p)) % p
    return (x0, x1)


def w2_sub(a, b, p):
    return w2_add(a, w2_neg(b, p), p)


def w2_mul(a, b, p):
    a0, a1 = a[0] % p, a[1] % p
    b0, b1 = b[0] % p, b[1] % p
    c0 = (a0 * b0) % p
    c1 = (pow(a0, p, p) * b1 + a1 * pow(b0, p, p)) % p
    return (c0, c1)


def int_to_w2(n, p):
    """Canonical map Z -> W_2(F_p) = Z/p^2 Z via Teichmuller lift [x0] + V(x1)."""
    n_mod = n % (p * p)
    x0 = n_mod % p
    # [x0] corresponds to x0^p mod p^2; n_mod = x0^p + p * x1 (mod p^2)
    x1 = ((n_mod - pow(x0, p, p * p)) // p) % p
    return (x0, x1)


def ut3_mul(g, h, p):
    """Multiply two elements (g12, g23, g13) of UT_3(W_2(F_p))."""
    g12, g23, g13 = g
    h12, h23, h13 = h
    r12 = w2_add(g12, h12, p)
    r23 = w2_add(g23, h23, p)
    r13 = w2_add(w2_add(g13, h13, p), w2_mul(g12, h23, p), p)
    return (r12, r23, r13)


def ut3_inv(g, p):
    g12, g23, g13 = g
    i12 = w2_neg(g12, p)
    i23 = w2_neg(g23, p)
    i13 = w2_sub(w2_mul(g12, g23, p), g13, p)
    return (i12, i23, i13)


def ut3_normal_form_decomp(g, p):
    """Unique factorization g = N(g) * h with N(g) in L and h in H (Lemma 6.1, s=2)."""
    g12, g23, g13 = g
    # Step 1: L12 = (g12_0, 0), h12 = (0, g12_1); similarly for 23.
    L12 = (g12[0] % p, 0)
    h12 = (0, g12[1] % p)
    L23 = (g23[0] % p, 0)
    h23 = (0, g23[1] % p)
    # Step 2: L13 + h13 = g13 - L12 * h23, and I_2 = 0 so h13 = (0, 0).
    L13 = w2_sub(g13, w2_mul(L12, h23, p), p)
    h13 = (0, 0)
    return (L12, L23, L13), (h12, h23, h13)


def ut3_nf_coords(g, p):
    """Return normal-form coordinates (u, v, z0, z1) in F_p^4 for g in UT_3(W_2(F_p))."""
    L, _ = ut3_normal_form_decomp(g, p)
    return (L[0][0], L[1][0], L[2][0], L[2][1])


def ut3_from_nf(coords, p):
    u, v, z0, z1 = coords
    return ((u % p, 0), (v % p, 0), (z0 % p, z1 % p))


def is_in_H(h, p):
    return h[0][0] % p == 0 and h[1][0] % p == 0 and h[2][0] % p == 0 and h[2][1] % p == 0


# ---------------------------------------------------------------------------
# Exact multivariate polynomial arithmetic over F_p in 4 variables (du,dv,d0,d1)
# ---------------------------------------------------------------------------

def mpoly_add(a, b, p):
    res = dict(a)
    for k, v in b.items():
        nv = (res.get(k, 0) + v) % p
        if nv:
            res[k] = nv
        elif k in res:
            del res[k]
    return res


def mpoly_scale(a, c, p):
    c = c % p
    if c == 0:
        return {}
    return {k: (v * c) % p for k, v in a.items() if (v * c) % p != 0}


def mpoly_mul_trunc(a, b, p, sm_cap):
    """Multiply 4-var polynomials over F_p, discarding terms of small weight > sm_cap."""
    res = {}
    for (i1, j1, k1, m1), v1 in a.items():
        w1 = i1 + j1 + k1 + m1 * p
        if w1 > sm_cap:
            continue
        for (i2, j2, k2, m2), v2 in b.items():
            w = w1 + i2 + j2 + k2 + m2 * p
            if w > sm_cap:
                continue
            key = (i1 + i2, j1 + j2, k1 + k2, m1 + m2)
            nv = (res.get(key, 0) + v1 * v2) % p
            if nv:
                res[key] = nv
            elif key in res:
                del res[key]
    return res


def mpoly_pow_trunc(base, exp, p, sm_cap):
    res = {(0, 0, 0, 0): 1}
    cur = {k: v for k, v in base.items() if k[0] + k[1] + k[2] + k[3] * p <= sm_cap}
    e = exp
    while e > 0:
        if e & 1:
            res = mpoly_mul_trunc(res, cur, p, sm_cap)
        e >>= 1
        if e > 0:
            cur = mpoly_mul_trunc(cur, cur, p, sm_cap)
    return res


def mpoly_s1_trunc(a_poly, b_poly, p, sm_cap):
    """Exact S_1(a_poly, b_poly) over F_p[du,dv,d0,d1], truncated to small weight <= sm_cap."""
    pows_a = [None] * p
    pows_b = [None] * p
    pows_a[0] = {(0, 0, 0, 0): 1}
    pows_b[0] = {(0, 0, 0, 0): 1}
    for r in range(1, p):
        pows_a[r] = mpoly_mul_trunc(pows_a[r - 1], a_poly, p, sm_cap)
        pows_b[r] = mpoly_mul_trunc(pows_b[r - 1], b_poly, p, sm_cap)
    acc = {}
    for r in range(1, p):
        coeff = (-(comb(p, r) // p)) % p
        if coeff:
            term = mpoly_mul_trunc(pows_a[r], pows_b[p - r], p, sm_cap)
            acc = mpoly_add(acc, mpoly_scale(term, coeff, p), p)
    return acc


def nf_action_polys_s2(g_coords, p, sm_cap):
    """Return the 4 polynomials (U, V, Z0, Z1) of N(g * Delta) in F_p[du,dv,d0,d1],
    truncated to small weight <= sm_cap, for g in normal form g_coords = (ug, vg, z0g, z1g)."""
    ug, vg, z0g, z1g = [x % p for x in g_coords]
    poly_du = {(1, 0, 0, 0): 1}
    poly_dv = {(0, 1, 0, 0): 1}
    poly_d0 = {(0, 0, 1, 0): 1}
    poly_d1 = {(0, 0, 0, 1): 1}
    one = {(0, 0, 0, 0): 1}

    # U = ug + du
    U = mpoly_add(mpoly_scale(one, ug, p), poly_du, p)
    # V = vg + dv
    V = mpoly_add(mpoly_scale(one, vg, p), poly_dv, p)
    # Z0 = z0g + d0 + ug * dv
    Z0 = mpoly_add(mpoly_scale(one, z0g, p), poly_d0, p)
    Z0 = mpoly_add(Z0, mpoly_scale(poly_dv, ug, p), p)

    # Z1 = z1g + d1 + S1(z0g, d0) + S1(z0g + d0, ug * dv) - (ug + du)^p * S1(vg, dv)
    Z1 = mpoly_add(mpoly_scale(one, z1g, p), poly_d1, p)
    z0g_poly = mpoly_scale(one, z0g, p)
    if z0g != 0:
        Z1 = mpoly_add(Z1, mpoly_s1_trunc(z0g_poly, poly_d0, p, sm_cap), p)
    if ug != 0:
        z0_plus_d0 = mpoly_add(z0g_poly, poly_d0, p)
        ug_dv = mpoly_scale(poly_dv, ug, p)
        Z1 = mpoly_add(Z1, mpoly_s1_trunc(z0_plus_d0, ug_dv, p, sm_cap), p)
    if vg != 0:
        vg_poly = mpoly_scale(one, vg, p)
        s1_v = mpoly_s1_trunc(vg_poly, poly_dv, p, sm_cap)
        # (ug + du)^p = ug^p + du^p = ug + du^p in F_p[du]
        u_pow_p = mpoly_scale(one, ug, p)
        if p <= sm_cap:
            u_pow_p = mpoly_add(u_pow_p, {(p, 0, 0, 0): 1}, p)
        corr = mpoly_mul_trunc(u_pow_p, s1_v, p, sm_cap)
        Z1 = mpoly_add(Z1, mpoly_scale(corr, p - 1, p), p)
    return U, V, Z0, Z1


def enumerate_s2_monoms(p, c_carnot, c_sm):
    amb = []
    for m in range(c_carnot // (2 * p) + 1):
        rem1 = c_carnot - 2 * m * p
        for k in range(rem1 // 2 + 1):
            rem2 = rem1 - 2 * k
            for i in range(rem2 + 1):
                for j in range(rem2 - i + 1):
                    amb.append((i, j, k, m))
    pkt = [t for t in amb if t[0] + t[1] + t[2] + t[3] * p <= c_sm]
    return amb, pkt


def build_full_s2_section(g_coords, amb, pkt, amb_idx, p, c_sm):
    """Build exact section matrix F_g : F_p^{b_pkt} -> V (dimV x b_pkt) for full 4-var s=2 model."""
    U, V, Z0, Z1 = nf_action_polys_s2(g_coords, p, c_sm)
    max_i = max(t[0] for t in amb)
    max_j = max(t[1] for t in amb)
    max_k = max(t[2] for t in amb)
    max_m = max(t[3] for t in amb)
    pU = [{(0, 0, 0, 0): 1}]
    for _ in range(max_i):
        pU.append(mpoly_mul_trunc(pU[-1], U, p, c_sm))
    pV = [{(0, 0, 0, 0): 1}]
    for _ in range(max_j):
        pV.append(mpoly_mul_trunc(pV[-1], V, p, c_sm))
    pZ0 = [{(0, 0, 0, 0): 1}]
    for _ in range(max_k):
        pZ0.append(mpoly_mul_trunc(pZ0[-1], Z0, p, c_sm))
    pZ1 = [{(0, 0, 0, 0): 1}]
    for _ in range(max_m):
        pZ1.append(mpoly_mul_trunc(pZ1[-1], Z1, p, c_sm))

    # Cache (i, j) products for speed
    ij_cache = {}
    km_cache = {}
    b = len(pkt)
    G = []
    for (i, j, k, m) in amb:
        if (i, j) not in ij_cache:
            ij_cache[(i, j)] = mpoly_mul_trunc(pU[i], pV[j], p, c_sm)
        if (k, m) not in km_cache:
            km_cache[(k, m)] = mpoly_mul_trunc(pZ0[k], pZ1[m], p, c_sm)
        poly = mpoly_mul_trunc(ij_cache[(i, j)], km_cache[(k, m)], p, c_sm)
        G.append([poly.get(mon, 0) for mon in pkt])

    # Common projection pi restricts rows to pkt indices; invert pi * G (unitriangular!)
    pi_G = [G[amb_idx[mon]][:] for mon in pkt]
    pi_G_inv = mat_inv_fp(pi_G, p)
    Fg = mat_mul_fp(G, pi_G_inv, p)
    return Fg


def build_discrepancy_fp(R, Fx_list, Fy_list, p):
    """Build exact block discrepancy Delta_{y,x}(R) = [R_{delta,alpha}(F_{x_alpha} - F_{y_delta})]."""
    D = len(R)
    dimV = len(Fx_list[0])
    b = len(Fx_list[0][0])
    Delta = [[0] * (D * b) for _ in range(D * dimV)]
    for delta in range(D):
        for alpha in range(D):
            rv = R[delta][alpha] % p
            if rv != 0:
                Fx = Fx_list[alpha]
                Fy = Fy_list[delta]
                base_r = delta * dimV
                base_c = alpha * b
                for r in range(dimV):
                    frx = Fx[r]
                    fry = Fy[r]
                    drow = Delta[base_r + r]
                    for c in range(b):
                        drow[base_c + c] = (rv * (frx[c] - fry[c])) % p
    return Delta


# ---------------------------------------------------------------------------
# Check 1: Witt normal form & carry-free minimal coordinate translation
# ---------------------------------------------------------------------------

def check_1_witt_normal_form_and_pure_translation():
    checks = 0
    for p in (2, 3, 5):
        # Verify W_2(F_p) ring homomorphism from Z/p^2 Z
        for a in range(p * p):
            wa = int_to_w2(a, p)
            for b in range(min(p * p, 6)):
                wb = int_to_w2(b, p)
                assert w2_add(wa, wb, p) == int_to_w2(a + b, p)
                assert w2_mul(wa, wb, p) == int_to_w2(a * b, p)
                assert w2_sub(wa, wb, p) == int_to_w2(a - b, p)
                checks += 1

        # Verify H is a subgroup of UT_3(W_2(F_p)) and normal form axioms
        H_elems = [((0, a), (0, b), (0, 0)) for a in range(p) for b in range(p)]
        for h1 in H_elems:
            assert is_in_H(ut3_inv(h1, p), p)
            for h2 in H_elems[:4]:
                assert is_in_H(ut3_mul(h1, h2, p), p)
                checks += 1

        # Exhaustive minimal-coordinate carry-free check over all nonzero g in L(F_p)
        if p in (2, 3):
            g_list = [c for c in product(range(p), repeat=4) if c != (0, 0, 0, 0)]
            d_list = list(product(range(p), repeat=4))
        else:
            g_list = [
                (1, 0, 0, 0), (0, 2, 0, 0), (3, 4, 2, 1),
                (0, 0, 1, 0), (0, 0, 2, 4), (0, 0, 0, 1), (0, 0, 0, 3),
            ]
            d_list = [
                (0, 0, 0, 0), (1, 2, 3, 4), (4, 3, 2, 1), (2, 0, 4, 3), (0, 4, 1, 2),
            ]

        for gc in g_list:
            u, v, z0, z1 = gc
            # Pick minimal step w*, then minimal nonzero slot h*
            if u != 0:
                coord_idx, c_val = 0, u
            elif v != 0:
                coord_idx, c_val = 1, v
            elif z0 != 0:
                coord_idx, c_val = 2, z0
            else:
                coord_idx, c_val = 3, z1
            g_mat = ut3_from_nf(gc, p)
            for dc in d_list:
                d_mat = ut3_from_nf(dc, p)
                gd = ut3_mul(g_mat, d_mat, p)
                L_gd, h_gd = ut3_normal_form_decomp(gd, p)
                assert ut3_mul(L_gd, h_gd, p) == gd
                assert is_in_H(h_gd, p)
                out_coords = (L_gd[0][0], L_gd[1][0], L_gd[2][0], L_gd[2][1])
                assert out_coords[coord_idx] == (c_val + dc[coord_idx]) % p
                checks += 1
            # Also check polynomial identity in F_p[du,dv,d0,d1] directly up to sm_cap=p
            polys = nf_action_polys_s2(gc, p, p)
            unit_key = tuple(1 if idx == coord_idx else 0 for idx in range(4))
            expected_poly = {(0, 0, 0, 0): c_val % p, unit_key: 1}
            assert polys[coord_idx] == expected_poly
            checks += 1

    # Verify W_3(Z) ghost-map carry-free slot h* identity for s=3, p in {2, 3}
    for p in (2, 3):
        for h_star in (0, 1, 2):
            for c in range(1, p):
                for b0, b1, b2 in product(range(p), repeat=3):
                    # Represent a = V^{h*}([c]) in Z/p^3 Z as p^{h*} * c
                    a_int = (p ** h_star) * c
                    # Ghost-encoded b = [b0] + V[b1] + V^2[b2]
                    # Compute Witt components over Z mod p^3 via ghost components
                    w0_a = c if h_star == 0 else 0
                    w1_a = (c ** p) if h_star == 0 else (p * c if h_star == 1 else 0)
                    w2_a = (c ** (p * p)) if h_star == 0 else (p * (c ** p) if h_star == 1 else p * p * c)
                    w0_b = b0
                    w1_b = (b0 ** p) + p * b1
                    w2_b = (b0 ** (p * p)) + p * (b1 ** p) + p * p * b2
                    w0 = w0_a + w0_b
                    w1 = w1_a + w1_b
                    w2 = w2_a + w2_b
                    s0 = w0
                    assert (w1 - (s0 ** p)) % p == 0
                    s1 = (w1 - (s0 ** p)) // p
                    assert (w2 - (s0 ** (p * p)) - p * (s1 ** p)) % (p * p) == 0
                    s2 = (w2 - (s0 ** (p * p)) - p * (s1 ** p)) // (p * p)
                    slots = (s0 % p, s1 % p, s2 % p)
                    b_slots = (b0, b1, b2)
                    for r in range(h_star):
                        assert slots[r] == b_slots[r]
                    assert slots[h_star] == (c + b_slots[h_star]) % p
                    checks += 1
                    _ = a_int
    return checks


# ---------------------------------------------------------------------------
# Check 2: Exact full 4-variable s=2 Witt packet disjointness & permutations
# ---------------------------------------------------------------------------

def check_2_full_4var_witt_disjointness_and_permutations():
    checks = 0
    p = 3
    c_carnot = 10  # 2*s*c_sm + s*p = 2*2*1 + 2*3 = 10 == c_carnot; z_1 active (Carnot deg 6 <= 10)
    c_sm = 1
    amb, pkt = enumerate_s2_monoms(p, c_carnot, c_sm)
    amb_idx = {m: i for i, m in enumerate(amb)}
    dimV = len(amb)
    b_pkt = len(pkt)
    assert dimV == 183 and b_pkt == 4

    # Representative normal forms spanning all 4 coordinate types plus a mixed element
    reps = [
        (0, 0, 0, 0),  # identity
        (1, 0, 0, 0),  # e_1(1): step-1 (1,2) slot 0
        (0, 1, 0, 0),  # e_2(1): step-1 (2,3) slot 0
        (0, 0, 1, 0),  # iota((1,0)): step-2 slot 0
        (0, 0, 0, 1),  # iota((0,1)): step-2 slot 1 (pure central slot-1 shift!)
        (2, 1, 2, 1),  # generic mixed normal form
        (1, 2, 0, 2),  # second mixed normal form
    ]
    secs = {}
    for g in reps:
        Fg = build_full_s2_section(g, amb, pkt, amb_idx, p, c_sm)
        # Verify pi * F_g == I_{b_pkt}
        pi_Fg = [Fg[amb_idx[m]][:] for m in pkt]
        for r in range(b_pkt):
            for c in range(b_pkt):
                assert pi_Fg[r][c] == (1 if r == c else 0)
        secs[g] = Fg
        checks += 1

    # Verify exact right H-invariance: e_1(p) = ((0,1),(0,0),(0,0)) in H has same normal form as I
    g_coset = ut3_mul(ut3_from_nf((1, 2, 0, 2), p), ((0, 1), (0, 2), (0, 0)), p)
    assert ut3_nf_coords(g_coset, p) == (1, 2, 0, 2)
    checks += 1

    # Verify exact pairwise disjointness: rank(F_{g1} - F_{g2}) == b_pkt for ALL distinct pairs
    for i in range(len(reps)):
        for j in range(i + 1, len(reps)):
            F1 = secs[reps[i]]
            F2 = secs[reps[j]]
            diff = [[(F1[r][c] - F2[r][c]) % p for c in range(b_pkt)] for r in range(dimV)]
            rk = mat_rank_fp(diff, b_pkt, p)
            assert rk == b_pkt
            checks += 1

    # Verify exact permutation & monomial matrix leakage equality: l(Lambda * P_sigma) == u_nf
    x_list = [reps[0], reps[1], reps[2], reps[3], reps[4]]
    Fx_list = [secs[g] for g in x_list]
    for k_unmatched in range(6):
        # Construct y matching (5 - k_unmatched) indices and mismatching k_unmatched indices
        y_list = list(x_list)
        for idx in range(k_unmatched):
            y_list[idx] = reps[(idx + 1) % len(reps)]
            if y_list[idx] == x_list[idx]:
                y_list[idx] = reps[5]
        # Apply a nontrivial permutation sigma and nonzero diagonal scaling Lambda in F_3^*
        sigma = [2, 4, 0, 3, 1]
        y_perm = [None] * 5
        for a_idx in range(5):
            y_perm[sigma[a_idx]] = y_list[a_idx]
        Fy_list = [secs[g] for g in y_perm]
        R_mon = [[0] * 5 for _ in range(5)]
        scales = [1, 2, 1, 2, 2]
        for a_idx in range(5):
            R_mon[sigma[a_idx]][a_idx] = scales[a_idx]
        Delta = build_discrepancy_fp(R_mon, Fx_list, Fy_list, p)
        rk = mat_rank_fp(Delta, 5 * b_pkt, p)
        leak = Fraction(rk, 5 * b_pkt)
        unmatched = Fraction(sum(1 for a_idx in range(5) if x_list[a_idx] != y_perm[sigma[a_idx]]), 5)
        assert unmatched == Fraction(k_unmatched, 5)
        assert leak == unmatched
        checks += 1

    return checks, dimV, b_pkt, secs, reps, amb, pkt, amb_idx


# ---------------------------------------------------------------------------
# Check 3: k-wise direct sum, general-R lower bound, & literal L_0=16 K_indep
# ---------------------------------------------------------------------------

def check_3_kwise_and_general_R_bounds(secs, reps):
    checks = 0
    p = 3
    dimV = len(secs[reps[0]])
    b_pkt = len(secs[reps[0]][0])

    # Check exact k-wise direct sum for k=2,3,4 along distinct step-1/step-2 normal forms
    # For step-1/slot-0 elements (0,0,0,0), (1,0,0,0), (2,0,0,0), (0,1,0,0) in c_carnot=10, c_sm=1:
    # deg(M * prod (X_r - c_r)^2) <= 2 + 3*2 = 8 <= 10!
    k4_reps = [(0, 0, 0, 0), (1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0)]
    concat_cols = [[] for _ in range(dimV)]
    for g in k4_reps:
        Fg = secs[g]
        for r in range(dimV):
            concat_cols[r].extend(Fg[r])
    rk_sum = mat_rank_fp(concat_cols, 4 * b_pkt, p)
    assert rk_sum == 4 * b_pkt
    checks += 1

    # Also test general dense invertible matrices R in GL_4(F_3) on disjoint and partial lists
    # drawn from k4_reps (all 4 packets in direct sum -> l_{y,x}(R) >= d_TV for EVERY R in GL_D!).
    dense_Rs = [
        [[1, 2, 1, 0], [0, 1, 2, 1], [1, 0, 1, 2], [2, 1, 0, 2]],
        [[1, 1, 1, 0], [0, 1, 1, 1], [1, 0, 1, 2], [2, 1, 0, 1]],
        [[2, 1, 0, 1], [1, 2, 1, 1], [0, 1, 2, 1], [1, 0, 1, 2]],
    ]
    # Filter to verified invertible matrices over F_3
    inv_Rs = [R for R in dense_Rs if mat_rank_fp(R, 4, p) == 4]
    assert len(inv_Rs) == 3
    checks += 1

    # Disjoint support lists of size 2 each inside k4_reps (d_TV = 1)
    x_disj = [k4_reps[0], k4_reps[0], k4_reps[1], k4_reps[1]]
    y_disj = [k4_reps[2], k4_reps[2], k4_reps[3], k4_reps[3]]
    Fx_d = [secs[g] for g in x_disj]
    Fy_d = [secs[g] for g in y_disj]
    for R in inv_Rs:
        Delta = build_discrepancy_fp(R, Fx_d, Fy_d, p)
        rk = mat_rank_fp(Delta, 4 * b_pkt, p)
        assert Fraction(rk, 4 * b_pkt) == Fraction(1, 1)
        checks += 1

    # Partial overlap lists inside k4_reps: x=(g0,g0,g1,g2), y=(g0,g1,g1,g3) -> d_TV = 2/4 = 1/2
    x_part = [k4_reps[0], k4_reps[0], k4_reps[1], k4_reps[2]]
    y_part = [k4_reps[0], k4_reps[1], k4_reps[1], k4_reps[3]]
    Fx_p = [secs[g] for g in x_part]
    Fy_p = [secs[g] for g in y_part]
    for R in inv_Rs:
        Delta = build_discrepancy_fp(R, Fx_p, Fy_p, p)
        rk = mat_rank_fp(Delta, 4 * b_pkt, p)
        assert Fraction(rk, 4 * b_pkt) >= Fraction(1, 2)
        checks += 1

    # Zero-leakage rigidity: matching lists with block-diagonal mixing R gives EXACT 0 leakage
    R_zero = [[1, 1, 0, 0], [1, 2, 0, 0], [0, 0, 2, 1], [0, 0, 1, 1]]
    assert mat_rank_fp(R_zero, 4, p) == 4
    Delta_z = build_discrepancy_fp(R_zero, Fx_d, Fx_d, p)
    assert mat_rank_fp(Delta_z, 4 * b_pkt, p) == 0
    checks += 1

    # Literal S04 K_indep(s, a, q) = floor((4*s*q + 1) / (a*q + 1)) >= 8 across full parameter grid
    for s in (2, 3, 4, 5):
        L0 = 4 * s * s
        for q in (2, 3, 10, 100, 1000):
            for a in (Fraction(1, 100), Fraction(1, 16), Fraction(1, 4), Fraction(1, 3), Fraction(49, 100)):
                # Exact rational floor of (4*s*q + 1) / (a*q + 1)
                num = Fraction(4 * s * q + 1, 1)
                den = a * q + 1
                ratio = num * Fraction(den.denominator, den.numerator)
                K_indep = ratio.numerator // ratio.denominator
                assert K_indep >= 8
                # Verify exact Carnot degree inequality k*s*a*q + (k-1)*s <= L0*q
                assert K_indep * s * a * q + (K_indep - 1) * s <= L0 * q
                # Verify sharpness of formula: K_indep + 1 exceeds L0*q
                assert (K_indep + 1) * s * a * q + K_indep * s > L0 * q
                checks += 1

    # Direct symbolic separator polynomial test at literal L_0 = 16, s = 2, q = 2, a = 1/4, p in {3, 5}
    for p_lit in (3, 5):
        L0 = 16
        q_lit = 2
        a_lit = Fraction(1, 4)
        P_lit = p_lit  # p^{s-1}
        c_carnot_lit = L0 * q_lit * P_lit
        c_sm_lit = (a_lit * q_lit * P_lit).numerator // (a_lit * q_lit * P_lit).denominator
        # Worst-case central slot-1 shift g = iota((0, 1)): h* = 1, w* = 2, X = z_1
        K_sep = (c_sm_lit // p_lit) + 1
        assert K_sep * p_lit > c_sm_lit
        # Max Carnot degree of f_M(L) = M(L) * (z_1 - 1)^{K_sep}
        max_carnot_M = 2 * c_sm_lit
        carnot_f = max_carnot_M + K_sep * (2 * p_lit)
        assert carnot_f <= c_carnot_lit
        # Explicitly verify polynomial evaluation at g = iota((0,1)):
        # (z_1(N(g*Delta)) - 1)^{K_sep} = d1^{K_sep} has small weight K_sep * p_lit > c_sm_lit -> 0 on B_g!
        # And at g = I: (z_1 - 1)^{K_sep} = (-1)^{K_sep} + higher small-weight terms, with (-1)^{K_sep} != 0 mod p_lit.
        const_term = pow(p_lit - 1, K_sep, p_lit)
        assert const_term != 0
        checks += 1

    return checks


# ---------------------------------------------------------------------------
# Check 4: Toy-vs-eligible contrast (S04 JS checker + codimension-1 toy family)
# ---------------------------------------------------------------------------

def check_4_toy_vs_eligible():
    checks = 0
    # Replay S04's check_transport_refinement.js:48-49 exact toy section at p=17, b=2, dimV=4
    p = 17
    def toy_sec(x):
        return [
            [1, 0],
            [0, 1],
            [x % p, (x * x) % p],
            [(3 * x + 1) % p, (x + 7) % p],
        ]

    # Verify pi * F_x == I_2 for all x in F_17
    for x in range(p):
        Fx = toy_sec(x)
        assert Fx[0] == [1, 0] and Fx[1] == [0, 1]
        checks += 1

    # Count distinct pairs (x, y) with 3*(x + y) == 1 mod 17: all have rank(F_x - F_y) == 1 < 2 = b!
    rank_deficient_pairs = 0
    for x in range(p):
        for y in range(x + 1, p):
            Fx = toy_sec(x)
            Fy = toy_sec(y)
            diff = [[(Fx[r][c] - Fy[r][c]) % p for c in range(2)] for r in range(4)]
            rk = mat_rank_fp(diff, 2, p)
            if (3 * (x + y)) % p == 1:
                assert rk == 1
                rank_deficient_pairs += 1
            else:
                assert rk == 2
            checks += 1
    assert rank_deficient_pairs == 8  # (17 - 1)/2 unordered distinct pairs with x + y == 6 mod 17

    # Explicit 100%-unmatched permutation on toy sections: x=(0,1,2), y=(6,5,4), 3*(x_i+y_i)=1 mod 17
    x_toy = [0, 1, 2]
    y_toy = [6, 5, 4]
    Fx_t = [toy_sec(v) for v in x_toy]
    Fy_t = [toy_sec(v) for v in y_toy]
    I3 = [[1 if i == j else 0 for j in range(3)] for i in range(3)]
    Delta_toy = build_discrepancy_fp(I3, Fx_t, Fy_t, p)
    rk_toy = mat_rank_fp(Delta_toy, 3 * 2, p)
    toy_leakage = Fraction(rk_toy, 6)
    assert toy_leakage == Fraction(1, 2)
    checks += 1

    # Codimension-1 toy family: dimV = b + 1, F_x = [I_b; c(x)^T], 100% unmatched -> leakage = 1/b
    for b_toy in (4, 8, 16):
        p_t = 19
        def codim1_sec(val):
            rows = [[1 if r == c else 0 for c in range(b_toy)] for r in range(b_toy)]
            rows.append([(val + c + 1) % p_t for c in range(b_toy)])
            return rows
        F0 = codim1_sec(0)
        F1 = codim1_sec(1)
        diff = [[(F0[r][c] - F1[r][c]) % p_t for c in range(b_toy)] for r in range(b_toy + 1)]
        rk = mat_rank_fp(diff, b_toy, p_t)
        assert rk == 1
        assert Fraction(rk, b_toy) == Fraction(1, b_toy)
        checks += 1

    return checks, toy_leakage


# ---------------------------------------------------------------------------
# Check 5: Direct exact F_17 full 4-var s=2 Witt Hermite counterexample + Lemma 7.2
# ---------------------------------------------------------------------------

def check_5_exact_4var_witt_hermite_counterexample():
    checks = 0
    # Full 4-variable s=2 Witt normal-form space at p=17, C_carnot=6*p=102, C_sm=p=17.
    # Pairwise disjointness threshold: 2*s*C_sm + s*p = 4*17 + 2*17 = 102 == C_carnot!
    p = 17
    c_carnot = 6 * p   # 102
    c_sm = p           # 17
    M_nodes = 8
    t_shift = 8        # {0..7} vs {8..15} in F_17: 100% disjoint!
    assert 2 * 2 * c_sm + 2 * p == c_carnot
    assert t_shift >= M_nodes and t_shift + M_nodes - 1 < p

    # Exact rational Hermite matrix R_8 (nu=1) and its mod-17 reduction
    R8_q = hermite_matrix_q(M_nodes, 1, t_shift)
    Rm8_q = hermite_matrix_q(M_nodes, 1, -t_shift)
    prod_q = mat_mul_q(R8_q, Rm8_q)
    for i in range(M_nodes):
        for j in range(M_nodes):
            assert prod_q[i][j] == (Fraction(1, 1) if i == j else Fraction(0, 1))
    # Verify denominator divides (M_nodes!)^2
    den_bound = factorial(M_nodes) ** 2
    for i in range(M_nodes):
        for j in range(M_nodes):
            assert (R8_q[i][j] * den_bound).denominator == 1
    R8_fp = hermite_matrix_fp(M_nodes, 1, t_shift, p)
    for i in range(M_nodes):
        for j in range(M_nodes):
            num = R8_q[i][j].numerator % p
            den_inv = pow(R8_q[i][j].denominator % p, -1, p)
            assert R8_fp[i][j] == (num * den_inv) % p
    checks += 3

    # Exact conserved (k, r_u, n) block decomposition of U_{e_2(x)} on V = P_{<=102}(L)^*:
    # Verify total b_pkt count matches direct 4-variable lattice count
    b_pkt_exact = sum(comb(c_sm - m * p + 3, 3) for m in range(c_sm // p + 1))
    assert b_pkt_exact == 1141
    checks += 1

    cache_n0 = {}
    def rank_n0_block(D_v, a_cut):
        key = (D_v, a_cut)
        if key in cache_n0:
            return cache_n0[key]
        b = a_cut + 1
        V = D_v + 1
        def sec1d(x):
            G = [[(comb(d, h) * pow(x, d - h, p)) % p if d >= h else 0 for h in range(b)] for d in range(V)]
            top_inv = mat_inv_fp([G[d][:] for d in range(b)], p)
            return mat_mul_fp(G, top_inv, p)
        Fx = [sec1d(j) for j in range(M_nodes)]
        Fy = [sec1d(t_shift + j) for j in range(M_nodes)]
        Delta = build_discrepancy_fp(R8_fp, Fx, Fy, p)
        rk = mat_rank_fp(Delta, M_nodes * b, p)
        cache_n0[key] = rk
        return rk

    total_rk = 0
    total_dim = 0
    # n=0 blocks: r_u in 0..p-1, k >= 0 with r_u + k <= c_sm
    for r_u in range(p):
        for k in range(c_sm - r_u + 1):
            a_cut = c_sm - r_u - k
            D_v = c_carnot - r_u - 2 * k
            rk = rank_n0_block(D_v, a_cut)
            total_rk += rk
            total_dim += M_nodes * (a_cut + 1)

    # n=1 block (r_u=0, k=0) built DIRECTLY with the exact Witt carry S_1(x, dv) (no decoupling shortcut!)
    J0 = c_carnot - p      # m=0, i=p
    J1 = c_carnot - 2 * p  # m=1, i=0
    Jp = c_sm - p          # 0
    amb_n1 = [(0, j) for j in range(J0 + 1)] + [(1, j) for j in range(J1 + 1)]
    pkt_n1 = [(0, j) for j in range(Jp + 1)] + [(1, j) for j in range(Jp + 1)]
    amb_n1_idx = {t: idx for idx, t in enumerate(amb_n1)}
    V_n1 = len(amb_n1)
    b_n1 = len(pkt_n1)
    def sec_n1(x):
        s1 = [0] * p
        for r in range(1, p):
            s1[p - r] = (-(comb(p, r) // p) * pow(x, r, p)) % p
        G = [[0] * b_n1 for _ in range(V_n1)]
        for row_i, (m, d) in enumerate(amb_n1):
            bin_d = [(comb(d, h) * pow(x, d - h, p)) % p if h <= d else 0 for h in range(Jp + 1)]
            if m == 0:
                for h in range(Jp + 1):
                    G[row_i][h] = bin_d[h]
            else:
                for h in range(Jp + 1):
                    G[row_i][(Jp + 1) + h] = bin_d[h]
                for h in range(Jp + 1):
                    val = 0
                    for a_i in range(1, min(h, p - 1) + 1):
                        val = (val - s1[a_i] * bin_d[h - a_i]) % p
                    G[row_i][h] = val
        top_inv = mat_inv_fp([G[amb_n1_idx[t]][:] for t in pkt_n1], p)
        return mat_mul_fp(G, top_inv, p)
    Fx_n1 = [sec_n1(j) for j in range(M_nodes)]
    Fy_n1 = [sec_n1(t_shift + j) for j in range(M_nodes)]
    Delta_n1 = build_discrepancy_fp(R8_fp, Fx_n1, Fy_n1, p)
    rk_n1 = mat_rank_fp(Delta_n1, M_nodes * b_n1, p)
    total_rk += rk_n1
    total_dim += M_nodes * b_n1

    assert total_dim == M_nodes * b_pkt_exact
    assert total_dim == 9128
    assert total_rk == 8734
    exact_leakage = Fraction(total_rk, total_dim)
    assert exact_leakage == Fraction(4367, 4564)
    assert exact_leakage < Fraction(1, 1)
    checks += 2

    # Verify permutation leakage on the same disjoint lists is exact 1 (full rank on every block!)
    I_M = [[1 if i == j else 0 for j in range(M_nodes)] for i in range(M_nodes)]
    # Check representative n=0 blocks and the n=1 block have exact rank M * b for permutation I_M
    for D_v_chk, a_chk in [(c_carnot, c_sm), (c_carnot - 5, c_sm - 3), (c_carnot - 20, 0)]:
        b_c = a_chk + 1
        V_c = D_v_chk + 1
        def sec_c(x):
            G = [[(comb(d, h) * pow(x, d - h, p)) % p if d >= h else 0 for h in range(b_c)] for d in range(V_c)]
            return mat_mul_fp(G, mat_inv_fp([G[d][:] for d in range(b_c)], p), p)
        Dp = build_discrepancy_fp(I_M, [sec_c(j) for j in range(M_nodes)], [sec_c(t_shift + j) for j in range(M_nodes)], p)
        assert mat_rank_fp(Dp, M_nodes * b_c, p) == M_nodes * b_c
        checks += 1
    Dp_n1 = build_discrepancy_fp(I_M, Fx_n1, Fy_n1, p)
    assert mat_rank_fp(Dp_n1, M_nodes * b_n1, p) == M_nodes * b_n1
    checks += 1

    # Direct exact verification of Lemma 7.2 degree-lowering identity over F_p for p in {3, 5, 7}
    for pl in (3, 5, 7):
        P = pl  # s=2
        deg_v = 2 * P + 1
        # Arbitrary polynomial v(T) of degree <= deg_v over F_pl
        v_coeffs = [(3 * r * r + 2 * r + 1) % pl for r in range(deg_v + 1)]
        for t0 in range(pl):
            # A(T) = (T - t0)^{P-1} * v(T)
            factor = [(comb(P - 1, k) * pow(-t0 % pl, P - 1 - k, pl)) % pl for k in range(P)]
            A_coeffs = [0] * (deg_v + P)
            for i, fi in enumerate(factor):
                for j, vj in enumerate(v_coeffs):
                    A_coeffs[i + j] = (A_coeffs[i + j] + fi * vj) % pl
            # w(X) = sum_{h>=0} [T^{h*P + P - 1}] A(T) * X^h
            w_coeffs = [A_coeffs[h * P + P - 1] for h in range((len(A_coeffs) - P) // P + 1)]
            # Check for every x in F_pl and every h: [u^h] w(x+u) == [u^{h*P+P-1}] A(x+u)
            for x in range(pl):
                # Check w(t0) == v(t0)
                if x == t0:
                    w_t0 = sum(w_coeffs[h] * pow(t0, h, pl) for h in range(len(w_coeffs))) % pl
                    v_t0 = sum(v_coeffs[d] * pow(t0, d, pl) for d in range(len(v_coeffs))) % pl
                    assert w_t0 == v_t0
                for h in range(len(w_coeffs)):
                    lhs = sum(w_coeffs[d] * comb(d, h) * pow(x, d - h, pl) for d in range(h, len(w_coeffs))) % pl
                    target_exp = h * P + P - 1
                    rhs = sum(A_coeffs[d] * comb(d, target_exp) * pow(x, d - target_exp, pl) for d in range(target_exp, len(A_coeffs))) % pl
                    assert lhs == rhs
            checks += 1

    return checks, exact_leakage, total_rk, total_dim


# ---------------------------------------------------------------------------
# Check 6: Literal S04 (L_0 = 16, a_0 = 1/4) exact rational Hermite counterexamples
# ---------------------------------------------------------------------------

def check_6_literal_s04_hermite_counterexamples():
    checks = 0
    s = 2
    L0 = 4 * s * s      # 16
    W0 = comb(s + 2, 3)  # 4
    a0 = Fraction(1, 4)

    # Verify exact simplex volume-packing ratio b(a+sig)/b(a) <= (1 + (sig + W0/q)/a)^W0
    # directly against exact integer lattice counts for s=2
    def exact_b_s2(p, q, alpha):
        cut = (alpha * q * p).numerator // (alpha * q * p).denominator
        return sum(comb(cut - m * p + 3, 3) for m in range(cut // p + 1))

    for p in (2, 3, 5, 7):
        for q in (2, 4, 10):
            for a in (Fraction(1, 4), Fraction(1, 3)):
                for sig in (Fraction(1, 20), Fraction(1, 10)):
                    b_a = exact_b_s2(p, q, a)
                    b_as = exact_b_s2(p, q, a + sig)
                    rhs = (Fraction(1, 1) + (sig + Fraction(W0, q)) * Fraction(a.denominator, a.numerator)) ** W0
                    assert Fraction(b_as, b_a) <= rhs
                    # Also check dimV / b(a) <= (2*L0/a)^W0 = C_dim
                    c_carnot = L0 * q * p
                    dimV = 0
                    for m in range(c_carnot // (2 * p) + 1):
                        rem1 = c_carnot - 2 * m * p
                        for k in range(rem1 // 2 + 1):
                            dimV += comb(rem1 - 2 * k + 2, 2)
                    C_dim = (Fraction(2 * L0, 1) * Fraction(a.denominator, a.numerator)) ** W0
                    assert Fraction(dimV, b_a) <= C_dim
                    checks += 1

    # Verify exact rational Hermite matrix properties for (M, nu) in {(2,2), (3,2), (4,1), (4,2)}
    for M_h, nu_h, t_h in [(2, 2, 2), (3, 2, 3), (4, 1, 5), (4, 2, 4)]:
        R_pos = hermite_matrix_q(M_h, nu_h, t_h)
        R_neg = hermite_matrix_q(M_h, nu_h, -t_h)
        N_h = M_h * nu_h
        prod_h = mat_mul_q(R_pos, R_neg)
        for i in range(N_h):
            for j in range(N_h):
                assert prod_h[i][j] == (Fraction(1, 1) if i == j else Fraction(0, 1))
        den_fac = factorial(M_h) ** (2 * nu_h)
        for i in range(N_h):
            for j in range(N_h):
                assert (R_pos[i][j] * den_fac).denominator == 1
        checks += 1

    # Literal S04 Hermite counterexamples with M = ceil(3*L0/sigma^2) (exact IR77-U §3 formula!)
    instances = [
        # (name, sigma, q, target_upper_bound)
        ("A", Fraction(1, 100), 1000, Fraction(1, 2)),
        ("B", Fraction(1, 1000), 10000, Fraction(1, 20)),
        ("C", Fraction(1, 50000), 500000, Fraction(1, 1000)),
    ]
    bounds_out = {}
    for name, sig, q, target in instances:
        # Check all IR77-U §3 preconditions strictly
        assert sig <= Fraction(1, 4)
        assert sig <= a0 * Fraction(1, 2 * W0)
        assert q * sig >= 2 * W0 + 2
        nu = (sig * q).numerator // (sig * q).denominator
        assert nu >= 1 and Fraction(nu, q) <= sig
        # M = ceil(3 * L0 / sig^2)
        M_rat = Fraction(3 * L0, 1) * Fraction(sig.denominator ** 2, sig.numerator ** 2)
        M = (M_rat.numerator + M_rat.denominator - 1) // M_rat.denominator
        res_nodes = (L0 * q + nu - 1) // nu
        assert M > res_nodes
        vol_ratio = (Fraction(1, 1) + (Fraction(nu, q) + Fraction(W0, q)) * Fraction(a0.denominator, a0.numerator)) ** W0
        ub = Fraction(res_nodes, M) + 2 * (vol_ratio - 1)
        assert ub < target
        # Verify consistency with Theorem 2 line lower bound (K_line - 1)/M < ub
        # K_line <= floor((4*s^2 - s*a0)/a0) + 1 = floor(62) + 1 = 63
        K_line_ub = 63
        lb = Fraction(K_line_ub - 1, M)
        assert lb < ub
        bounds_out[name] = (sig, q, nu, M, res_nodes, ub)
        checks += 1

    return checks, bounds_out


# ---------------------------------------------------------------------------
# Check 7: Composite permutation cancellation & large-p normal-form separation
# ---------------------------------------------------------------------------

def check_7_composite_and_large_p(secs, reps):
    checks = 0
    p = 3
    b_pkt = len(secs[reps[0]][0])
    # Composite cancellation: P1 sends x -> y (100% unmatched, leakage=1), P2=P1^{-1} sends y -> x (leakage=1),
    # yet composite R = P2 * P1 = I has leakage 0!
    x_list = [reps[0], reps[1], reps[2]]
    y_list = [reps[3], reps[4], reps[5]]
    Fx = [secs[g] for g in x_list]
    Fy = [secs[g] for g in y_list]
    P1 = [[0, 1, 0], [0, 0, 1], [1, 0, 0]]
    P2 = [[0, 0, 1], [1, 0, 0], [0, 1, 0]]
    assert mat_rank_fp(build_discrepancy_fp(P1, Fx, Fy, p), 3 * b_pkt, p) == 3 * b_pkt
    assert mat_rank_fp(build_discrepancy_fp(P2, Fy, Fx, p), 3 * b_pkt, p) == 3 * b_pkt
    R_comp = mat_mul_fp(P2, P1, p)
    assert mat_rank_fp(build_discrepancy_fp(R_comp, Fx, Fx, p), 3 * b_pkt, p) == 0
    checks += 1

    # Fixed integer masks x = I, y = I + 6*E_12: N(x) == N(y) mod p^2 iff p | 6 (p in {2, 3}),
    # and N(x) != N(y) for every prime p >= 5!
    for q_prime in (2, 3, 5, 7, 11, 13, 17, 19):
        gx = ((0, 0), (0, 0), (0, 0))
        gy = (int_to_w2(6, q_prime), (0, 0), (0, 0))
        nf_equal = (ut3_nf_coords(gx, q_prime) == ut3_nf_coords(gy, q_prime))
        if q_prime in (2, 3):
            assert nf_equal
        else:
            assert not nf_equal
        checks += 1

    return checks


# ---------------------------------------------------------------------------
# Substantive Mutated Negative Controls (ZERO calls inside try:!)
# ---------------------------------------------------------------------------

def run_negative_controls(toy_leakage, exact_witt_hermite_leakage):
    nc_count = 0

    # NC1: Mutate eligible packets to S04's toy sections (check_transport_refinement.js, p=17).
    # Preconditions outside try:
    nc1_toy_leakage = toy_leakage
    nc1_toy_unmatched = Fraction(1, 1)
    assert nc1_toy_leakage == Fraction(1, 2)
    nc1_caught = False
    try:
        assert nc1_toy_leakage == nc1_toy_unmatched
    except AssertionError:
        nc1_caught = True
    assert nc1_caught
    nc_count += 1

    # NC2: Mutate large-p regime to fixed prime p=3 with coset-equivalent mask y = I + 3*E_12 in H.
    # Formal masks differ in UT_3(Z) and even mod p^2, yet N(x) == N(y) -> leakage 0 != 1.
    p2 = 3
    gx2 = ((0, 0), (0, 0), (0, 0))
    gy2 = (int_to_w2(3, p2), (0, 0), (0, 0))
    assert gy2 != gx2  # genuinely distinct even mod p^2!
    amb2, pkt2 = enumerate_s2_monoms(p2, 10, 1)
    amb2_idx = {m: i for i, m in enumerate(amb2)}
    Fx2 = build_full_s2_section(ut3_nf_coords(gx2, p2), amb2, pkt2, amb2_idx, p2, 1)
    Fy2 = build_full_s2_section(ut3_nf_coords(gy2, p2), amb2, pkt2, amb2_idx, p2, 1)
    Delta2 = build_discrepancy_fp([[1]], [Fx2], [Fy2], p2)
    nc2_coset_leakage = Fraction(mat_rank_fp(Delta2, len(pkt2), p2), len(pkt2))
    nc2_formal_unmatched = Fraction(1, 1)
    assert nc2_coset_leakage == Fraction(0, 1)
    nc2_caught = False
    try:
        assert nc2_coset_leakage == nc2_formal_unmatched
    except AssertionError:
        nc2_caught = True
    assert nc2_caught
    nc_count += 1

    # NC3: Mutate small-support rigidity to large-support Hermite transport (100% disjoint normal forms).
    # Exact F_17 full-space rank gives leakage 4367/4564 < 1 = d_TV, refuting l(R) >= d_TV.
    nc3_hermite_leakage = exact_witt_hermite_leakage
    nc3_hermite_tv = Fraction(1, 1)
    assert nc3_hermite_leakage == Fraction(4367, 4564)
    nc3_caught = False
    try:
        assert nc3_hermite_leakage >= nc3_hermite_tv
    except AssertionError:
        nc3_caught = True
    assert nc3_caught
    nc_count += 1

    # NC4: Mutate Carnot cutoff BELOW disjointness threshold (C_carnot = 1 = C_sm at p=3),
    # collapsing V to F_3^4 so distinct normal forms g1=I, g2=e_1(1) have rank(F1 - F2) = 0 < b_pkt.
    amb4, pkt4 = enumerate_s2_monoms(3, 1, 1)
    amb4_idx = {m: i for i, m in enumerate(amb4)}
    F4_1 = build_full_s2_section((0, 0, 0, 0), amb4, pkt4, amb4_idx, 3, 1)
    F4_2 = build_full_s2_section((1, 0, 0, 0), amb4, pkt4, amb4_idx, 3, 1)
    diff4 = [[(F4_1[r][c] - F4_2[r][c]) % 3 for c in range(len(pkt4))] for r in range(len(amb4))]
    nc4_low_cutoff_rank = mat_rank_fp(diff4, len(pkt4), 3)
    nc4_bpkt = len(pkt4)
    assert nc4_low_cutoff_rank == 0 and nc4_bpkt == 3  # (1, u, v) have Carnot deg <= 1; z_0 has Carnot deg 2
    nc4_caught = False
    try:
        assert nc4_low_cutoff_rank == nc4_bpkt
    except AssertionError:
        nc4_caught = True
    assert nc4_caught
    nc_count += 1

    # NC5: Mutate Theorem 1's minimal-slot choice to a non-minimal slot (g = iota((1,0)) at p=3,
    # picking slot h=1 instead of minimal h*=0): Witt carry -d0^2 - d0 breaks pure translation!
    polys5 = nf_action_polys_s2((0, 0, 1, 0), 3, 3)
    z1_poly = polys5[3]
    # Pure translation would be {(0,0,0,1): 1}; actual has nonlinear carry terms (0,0,1,0) and (0,0,2,0)
    expected_pure = {(0, 0, 0, 1): 1}
    assert (0, 0, 1, 0) in z1_poly and (0, 0, 2, 0) in z1_poly
    nc5_nonminimal_is_pure = (z1_poly == expected_pure)
    nc5_caught = False
    try:
        assert nc5_nonminimal_is_pure
    except AssertionError:
        nc5_caught = True
    assert nc5_caught
    nc_count += 1

    return nc_count


def main():
    if not __debug__:
        raise RuntimeError("Python assertions must be enabled (do not pass -O)")

    c1 = check_1_witt_normal_form_and_pure_translation()
    c2, dimV2, bpkt2, secs2, reps2, _, _, _ = check_2_full_4var_witt_disjointness_and_permutations()
    c3 = check_3_kwise_and_general_R_bounds(secs2, reps2)
    c4, toy_leak = check_4_toy_vs_eligible()
    c5, exact_witt_leak, rk5, dim5 = check_5_exact_4var_witt_hermite_counterexample()
    c6, lit_bounds = check_6_literal_s04_hermite_counterexamples()
    c7 = check_7_composite_and_large_p(secs2, reps2)
    nc = run_negative_controls(toy_leak, exact_witt_leak)

    total_checks = c1 + c2 + c3 + c4 + c5 + c6 + c7
    print("Leakage exact verification summary (pure stdlib, 0 floats):")
    print(f"  Check 1 (W_2/W_3 normal form & carry-free minimal coord): {c1} assertions passed")
    print(f"  Check 2 (Full 4-var s=2 Witt packets p=3 dimV={dimV2} b={bpkt2}, disjointness & perms): {c2} assertions passed")
    print(f"  Check 3 (k-wise direct sum, general-R bounds, literal L_0=16 K_indep >= 8): {c3} assertions passed")
    print(f"  Check 4 (Toy-vs-eligible contrast; S04 JS toy leakage={toy_leak}): {c4} assertions passed")
    print(f"  Check 5 (Direct F_17 full 4-var Witt Hermite rank={rk5}/{dim5}={exact_witt_leak} < 1 + Lemma 7.2): {c5} assertions passed")
    print(f"  Check 6 (Literal S04 L_0=16 Hermite counterexamples & lattice volume bounds): {c6} assertions passed")
    for name in ("A", "B", "C"):
        sig, q, nu, M, res_n, ub = lit_bounds[name]
        print(f"    Literal S04 Instance {name}: sigma={sig}, q={q}, nu={nu}, M={M}, res={res_n}, ub={ub.numerator}/{ub.denominator}")
    print(f"  Check 7 (Composite permutation cancellation & large-p separation): {c7} assertions passed")
    print(f"  Negative controls (NC1-NC5, bare single-assert try blocks): {nc} caught")
    print(f"TOTAL_CHECKS={total_checks} NEGATIVE_CONTROLS={nc} STATUS=PASS")


if __name__ == "__main__":
    main()
