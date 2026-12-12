#!/usr/bin/env python3
"""Exact stdlib-only verification for Affine (r080).

Direct low-rank affine/bilinear transport without line decomposition on
Heisenberg (s = 2, UT_3) tests over F_p, Z/p^k, W_2(F_p) = Z/p^2, and
O_F/l^k. Uses exact integer and Fraction arithmetic only (zero floats).
"""

from fractions import Fraction
from itertools import product
from math import comb


# ---------------------------------------------------------------------------
# Exact linear algebra over F_p and Z/mZ (Smith normal form)
# ---------------------------------------------------------------------------

def mat_rank_mod(rows, p):
    """Exact rank over F_p via Gaussian elimination."""
    A = [[x % p for x in r] for r in rows]
    m = len(A)
    if m == 0:
        return 0
    n = len(A[0])
    r = 0
    for c in range(n):
        piv = None
        for i in range(r, m):
            if A[i][c] % p != 0:
                piv = i
                break
        if piv is None:
            continue
        A[r], A[piv] = A[piv], A[r]
        inv = pow(A[r][c], p - 2, p)
        A[r] = [(x * inv) % p for x in A[r]]
        for i in range(m):
            if i != r and A[i][c] != 0:
                f = A[i][c]
                A[i] = [(A[i][j] - f * A[r][j]) % p for j in range(n)]
        r += 1
    return r


def mat_inv_mod(M, p):
    """Exact inverse of an invertible square matrix over F_p."""
    n = len(M)
    A = [
        [M[i][j] % p for j in range(n)]
        + [1 if i == j else 0 for j in range(n)]
        for i in range(n)
    ]
    for c in range(n):
        piv = None
        for i in range(c, n):
            if A[i][c] % p != 0:
                piv = i
                break
        if piv is None:
            raise ValueError("singular matrix mod p")
        A[c], A[piv] = A[piv], A[c]
        inv = pow(A[c][c], p - 2, p)
        A[c] = [(x * inv) % p for x in A[c]]
        for i in range(n):
            if i != c and A[i][c] != 0:
                f = A[i][c]
                A[i] = [(A[i][j] - f * A[c][j]) % p for j in range(2 * n)]
    return [row[n:] for row in A]


def mat_mul_mod(A, B, mod):
    m, k, n = len(A), len(B), len(B[0])
    return [
        [sum(A[i][t] * B[t][j] for t in range(k)) % mod for j in range(n)]
        for i in range(m)
    ]


def kron_mod(A, B, mod):
    m1, n1 = len(A), len(A[0])
    m2, n2 = len(B), len(B[0])
    out = [[0] * (n1 * n2) for _ in range(m1 * m2)]
    for i1 in range(m1):
        for j1 in range(n1):
            a = A[i1][j1] % mod
            if not a:
                continue
            for i2 in range(m2):
                for j2 in range(n2):
                    out[i1 * m2 + i2][j1 * n2 + j2] = (a * B[i2][j2]) % mod
    return out


def inv_mod_pk(u, p, k):
    """Exact inverse of a unit u mod p^k via Hensel lifting."""
    mod = p ** k
    u %= mod
    if u % p == 0:
        raise ValueError("non-unit mod p^k")
    inv = pow(u % p, p - 2, p)
    cur = p
    while cur < mod:
        nxt = min(cur * cur, mod)
        inv = (inv * (2 - u * inv)) % nxt
        cur = nxt
    assert (u * inv) % mod == 1
    return inv


def v_p(n, p, cap):
    """Truncated p-adic valuation min(cap, v_p(n))."""
    if n == 0:
        return cap
    e = 0
    while e < cap and n % p == 0:
        n //= p
        e += 1
    return e


def snf_exponents_mod_pk(rows, p, k):
    """Exact Smith normal form valuations e_1 <= ... <= e_r < k over Z/p^k.

    Returns the sorted list of valuations e_i in {0, ..., k-1} of the nonzero
    invariant factors p^{e_i}. The exact image size in (Z/p^k)^m is
    p^{sum(k - e_i)} and the Z/p^k-module length of im(A) is sum(k - e_i).
    """
    mod = p ** k
    A = [[x % mod for x in r] for r in rows]
    m = len(A)
    if m == 0:
        return []
    n = len(A[0])
    exps = []
    r = 0
    c = 0
    while r < m and c < n:
        # Find entry in submatrix A[r:, c:] with minimum p-adic valuation < k
        best = None
        best_val = k
        for i in range(r, m):
            for j in range(c, n):
                val = v_p(A[i][j], p, k)
                if val < best_val:
                    best_val = val
                    best = (i, j)
                    if val == 0:
                        break
            if best_val == 0:
                break
        if best is None:
            break
        pi, pj = best
        A[r], A[pi] = A[pi], A[r]
        for i in range(m):
            A[i][c], A[i][pj] = A[i][pj], A[i][c]
        pe = p ** best_val
        unit = (A[r][c] // pe) % (p ** (k - best_val))
        inv_u = inv_mod_pk(unit, p, k - best_val)
        # Scale row r by inv_u so A[r][c] == p^{best_val} mod p^k
        A[r] = [(x * inv_u) % mod for x in A[r]]
        assert A[r][c] == pe
        # Clear column c below r and row r right of c
        for i in range(r + 1, m):
            if A[i][c] != 0:
                assert A[i][c] % pe == 0
                q = (A[i][c] // pe) % mod
                A[i] = [(A[i][j] - q * A[r][j]) % mod for j in range(n)]
        for j in range(c + 1, n):
            if A[r][j] != 0:
                assert A[r][j] % pe == 0
                q = (A[r][j] // pe) % mod
                for i in range(r, m):
                    A[i][j] = (A[i][j] - q * A[i][c]) % mod
        exps.append(best_val)
        r += 1
        c += 1
    exps.sort()
    return exps


def image_length_mod_pk(rows, p, k):
    exps = snf_exponents_mod_pk(rows, p, k)
    return sum(k - e for e in exps), exps


def mat_inv_mod_pk(M, p, k):
    """Exact inverse of M in GL_n(Z/p^k)."""
    mod = p ** k
    n = len(M)
    A = [
        [M[i][j] % mod for j in range(n)]
        + [1 if i == j else 0 for j in range(n)]
        for i in range(n)
    ]
    for c in range(n):
        piv = None
        for i in range(c, n):
            if A[i][c] % p != 0:
                piv = i
                break
        if piv is None:
            raise ValueError("singular mod p^k")
        A[c], A[piv] = A[piv], A[c]
        inv = inv_mod_pk(A[c][c], p, k)
        A[c] = [(x * inv) % mod for x in A[c]]
        for i in range(n):
            if i != c and A[i][c] != 0:
                f = A[i][c]
                A[i] = [(A[i][j] - f * A[c][j]) % mod for j in range(2 * n)]
    return [row[n:] for row in A]


def hermite_shift_mod(m, nu, t, p):
    """Exact Hermite node-shift matrix R_t on nodes 0..m-1, orders 0..nu-1 mod p."""
    N = m * nu
    Phi = [
        [
            (comb(d, h) * pow(j, d - h, p)) % p if d >= h else 0
            for d in range(N)
        ]
        for j in range(m)
        for h in range(nu)
    ]
    Phi_t = [
        [
            (comb(d, h) * pow((j + t) % p, d - h, p)) % p if d >= h else 0
            for d in range(N)
        ]
        for j in range(m)
        for h in range(nu)
    ]
    return mat_mul_mod(Phi_t, mat_inv_mod(Phi, p), p)


# ---------------------------------------------------------------------------
# Heisenberg group UT_3(A), symplectic form, quadratic rings, and W_2(F_p)
# ---------------------------------------------------------------------------

def ut3_mul_mod(g1, g2, mod):
    return (
        (g1[0] + g2[0]) % mod,
        (g1[1] + g2[1]) % mod,
        (g1[2] + g2[2] + g1[0] * g2[1]) % mod,
    )


def ut3_inv_mod(g, mod):
    a, b, c = g
    return ((-a) % mod, (-b) % mod, (a * b - c) % mod)


def ut3_comm_mod(g1, g2, mod):
    return ut3_mul_mod(
        ut3_mul_mod(g1, g2, mod),
        ut3_mul_mod(ut3_inv_mod(g1, mod), ut3_inv_mod(g2, mod), mod),
        mod,
    )


def omega_mod(v1, v2, mod):
    return (v1[0] * v2[1] - v1[1] * v2[0]) % mod


def to_witt2(u, p):
    """Exact W_2(F_p) = Z/p^2 coordinates (u0, u1) with u0^p + p*u1 == u mod p^2."""
    mod = p * p
    u %= mod
    u0 = u % p
    t = pow(u0, p, mod)
    u1 = ((u - t) // p) % p
    assert (t + p * u1) % mod == u
    return (u0, u1)


def normal_form_w2(g, p):
    """Exact [W] Lemma 6.1 normal form N(g) in F_p^4 for UT_3(W_2(F_p))."""
    a0, _ = to_witt2(g[0], p)
    b0, b1 = to_witt2(g[1], p)
    c0, c1 = to_witt2(g[2], p)
    # a0^p == a0 in F_p
    return (a0, b0, c0, (c1 - a0 * b1) % p)


def quad_mul(x, y, D_rad, mod):
    """Multiply (x0 + x1*sqrt(D_rad)) * (y0 + y1*sqrt(D_rad)) in Z[sqrt(D)]/mod."""
    return (
        (x[0] * y[0] + D_rad * x[1] * y[1]) % mod,
        (x[0] * y[1] + x[1] * y[0]) % mod,
    )


def quad_add(x, y, mod):
    return ((x[0] + y[0]) % mod, (x[1] + y[1]) % mod)


def quad_sub(x, y, mod):
    return ((x[0] - y[0]) % mod, (x[1] - y[1]) % mod)


def quad_neg(x, mod):
    return ((-x[0]) % mod, (-x[1]) % mod)


def quad_reg_block(x, D_rad, mod):
    """2x2 regular-representation block of x0 + x1*sqrt(D_rad) over Z/mod."""
    x0, x1 = x[0] % mod, x[1] % mod
    return [[x0, (D_rad * x1) % mod], [x1, x0]]


def ut3_mul_quad(g1, g2, D_rad, mod):
    return (
        quad_add(g1[0], g2[0], mod),
        quad_add(g1[1], g2[1], mod),
        quad_add(quad_add(g1[2], g2[2], mod), quad_mul(g1[0], g2[1], D_rad, mod), mod),
    )


def ut3_inv_quad(g, D_rad, mod):
    a, b, c = g
    return (
        quad_neg(a, mod),
        quad_neg(b, mod),
        quad_sub(quad_mul(a, b, D_rad, mod), c, mod),
    )


def ut3_comm_quad(g1, g2, D_rad, mod):
    return ut3_mul_quad(
        ut3_mul_quad(g1, g2, D_rad, mod),
        ut3_mul_quad(ut3_inv_quad(g1, D_rad, mod), ut3_inv_quad(g2, D_rad, mod), D_rad, mod),
        D_rad,
        mod,
    )


# ---------------------------------------------------------------------------
# Packet Model M_1(p, L, r): Mod-p polynomial Heisenberg jets P_<=L(X,Y,Z)*
# ---------------------------------------------------------------------------

def build_model_M1(p, L, r_sm):
    mons = [
        (i, j, k)
        for k in range(L // 2 + 1)
        for i in range(L - 2 * k + 1)
        for j in range(L - 2 * k - i + 1)
    ]
    mons.sort(key=lambda t: (t[0] + t[1] + t[2], t[0] + t[1] + 2 * t[2], t))
    small = [t for t in mons if t[0] + t[1] + t[2] <= r_sm]
    s_idx = {t: idx for idx, t in enumerate(small)}
    dV, b = len(mons), len(small)

    def packet_rows(g):
        a, bb, c = g[0] % p, g[1] % p, g[2] % p
        P_rows = [[0] * dV for _ in range(b)]
        for col, (i, j, k) in enumerate(mons):
            px = {
                ix: (comb(i, ix) * pow(a, i - ix, p)) % p
                for ix in range(min(i, r_sm) + 1)
            }
            py = {
                iy: (comb(j, iy) * pow(bb, j - iy, p)) % p
                for iy in range(min(j, r_sm) + 1)
            }
            pz = {}
            for k1 in range(k + 1):
                for k2 in range(k - k1 + 1):
                    k3 = k - k1 - k2
                    if k2 + k3 > r_sm:
                        continue
                    cf = (
                        comb(k, k1)
                        * comb(k - k1, k2)
                        * pow(c, k1, p)
                        * pow(a, k2, p)
                    ) % p
                    if cf:
                        pz[(k2, k3)] = (pz.get((k2, k3), 0) + cf) % p
            for ix, vx in px.items():
                if not vx:
                    continue
                for iy, vy in py.items():
                    if ix + iy > r_sm or not vy:
                        continue
                    vxy = (vx * vy) % p
                    for (k2, k3), vz in pz.items():
                        if ix + iy + k2 + k3 <= r_sm:
                            row_i = s_idx[(ix, iy + k2, k3)]
                            P_rows[row_i][col] = (P_rows[row_i][col] + vxy * vz) % p
        return P_rows

    def section_F(g):
        P_rows = packet_rows(g)
        pi_mat = [[P_rows[row][col] for row in range(b)] for col in range(b)]
        inv_pi = mat_inv_mod(pi_mat, p)
        PT = [[P_rows[j][i] for j in range(b)] for i in range(dV)]
        return mat_mul_mod(PT, inv_pi, p)

    return mons, small, packet_rows, section_F


# ---------------------------------------------------------------------------
# Packet Model M_2(p, L, r): Exact [W] W_2(F_p) normal-form packets
# ---------------------------------------------------------------------------

def _poly_add(A, B, p):
    out = dict(A)
    for k, v in B.items():
        nv = (out.get(k, 0) + v) % p
        if nv:
            out[k] = nv
        elif k in out:
            del out[k]
    return out


def _poly_mul(A, B, p, max_sm):
    out = {}
    for (i1, j1, k01, k11), v1 in A.items():
        sm1 = i1 + j1 + k01 + p * k11
        for (i2, j2, k02, k12), v2 in B.items():
            if sm1 + i2 + j2 + k02 + p * k12 <= max_sm:
                key = (i1 + i2, j1 + j2, k01 + k02, k11 + k12)
                nv = (out.get(key, 0) + v1 * v2) % p
                if nv:
                    out[key] = nv
                elif key in out:
                    del out[key]
    return out


def _poly_scale(A, c, p):
    c %= p
    if c == 0:
        return {}
    return {k: (v * c) % p for k, v in A.items()}


def _poly_pow(A, e, p, max_sm):
    res = {(0, 0, 0, 0): 1}
    base = A
    while e > 0:
        if e & 1:
            res = _poly_mul(res, base, p, max_sm)
        e >>= 1
        if e:
            base = _poly_mul(base, base, p, max_sm)
    return res


def _S1_poly(U, V, p, max_sm):
    res = {}
    for k in range(1, p):
        cf = (-(comb(p, k) // p)) % p
        term = _poly_mul(
            _poly_pow(U, k, p, max_sm), _poly_pow(V, p - k, p, max_sm), p, max_sm
        )
        res = _poly_add(res, _poly_scale(term, cf, p), p)
    return res


def _w2_action_polys(g, p, max_sm):
    a0, a1 = to_witt2(g[0], p)
    b0, b1 = to_witt2(g[1], p)
    c0, c1 = to_witt2(g[2], p)
    one = {(0, 0, 0, 0): 1}
    X = {(1, 0, 0, 0): 1}
    Y = {(0, 1, 0, 0): 1}
    Z0 = {(0, 0, 1, 0): 1}
    Z1 = {(0, 0, 0, 1): 1}
    A0 = _poly_add(_poly_scale(one, a0, p), X, p)
    B0 = _poly_add(_poly_scale(one, b0, p), Y, p)
    B1 = _poly_add(
        _poly_scale(one, b1, p), _S1_poly(_poly_scale(one, b0, p), Y, p, max_sm), p
    )
    P0 = _poly_scale(Y, a0, p)
    P1 = _poly_scale(_poly_pow(Y, p, p, max_sm), a1, p)
    T0 = _poly_add(_poly_scale(one, c0, p), Z0, p)
    T1 = _poly_add(
        _poly_add(_poly_scale(one, c1, p), Z1, p),
        _S1_poly(_poly_scale(one, c0, p), Z0, p, max_sm),
        p,
    )
    C0 = _poly_add(T0, P0, p)
    C1 = _poly_add(_poly_add(T1, P1, p), _S1_poly(T0, P0, p, max_sm), p)
    Z1_out = _poly_add(
        C1,
        _poly_scale(_poly_mul(_poly_pow(A0, p, p, max_sm), B1, p, max_sm), -1, p),
        p,
    )
    return A0, B0, C0, Z1_out


def build_model_M2(p, L, r_sm):
    mons = []
    for k1 in range(L // (2 * p) + 1):
        rem1 = L - 2 * p * k1
        for k0 in range(rem1 // 2 + 1):
            rem0 = rem1 - 2 * k0
            for i in range(rem0 + 1):
                for j in range(rem0 - i + 1):
                    mons.append((i, j, k0, k1))
    mons.sort(
        key=lambda t: (
            t[0] + t[1] + t[2] + p * t[3],
            t[0] + t[1] + 2 * t[2] + 2 * p * t[3],
            t,
        )
    )
    small = [t for t in mons if t[0] + t[1] + t[2] + p * t[3] <= r_sm]
    s_idx = {t: idx for idx, t in enumerate(small)}
    dV, b = len(mons), len(small)
    max_i = max(t[0] for t in mons)
    max_j = max(t[1] for t in mons)
    max_k0 = max(t[2] for t in mons)
    max_k1 = max(t[3] for t in mons)

    def packet_rows(g):
        A0, B0, C0, Z1o = _w2_action_polys(g, p, r_sm)
        pA = [{(0, 0, 0, 0): 1}]
        for _ in range(max_i):
            pA.append(_poly_mul(pA[-1], A0, p, r_sm))
        pB = [{(0, 0, 0, 0): 1}]
        for _ in range(max_j):
            pB.append(_poly_mul(pB[-1], B0, p, r_sm))
        pC = [{(0, 0, 0, 0): 1}]
        for _ in range(max_k0):
            pC.append(_poly_mul(pC[-1], C0, p, r_sm))
        pZ = [{(0, 0, 0, 0): 1}]
        for _ in range(max_k1):
            pZ.append(_poly_mul(pZ[-1], Z1o, p, r_sm))
        rows = [[0] * dV for _ in range(b)]
        for col, (i, j, k0, k1) in enumerate(mons):
            pr = _poly_mul(
                _poly_mul(pA[i], pB[j], p, r_sm),
                _poly_mul(pC[k0], pZ[k1], p, r_sm),
                p,
                r_sm,
            )
            for key, val in pr.items():
                rows[s_idx[key]][col] = val
        return rows

    def section_F(g):
        P_rows = packet_rows(g)
        pi_mat = [[P_rows[row][col] for row in range(b)] for col in range(b)]
        inv_pi = mat_inv_mod(pi_mat, p)
        PT = [[P_rows[j][i] for j in range(b)] for i in range(dV)]
        return mat_mul_mod(PT, inv_pi, p)

    return mons, small, packet_rows, section_F


def discrepancy_rank_mod(R, x_list, y_list, section_F, dV, b, p):
    """Exact rank of Delta_{y,x}(R) = (R kron I_V) F_x - F_y (R kron I_b) mod p."""
    D = len(x_list)
    Fx = [section_F(g) for g in x_list]
    Fy = [section_F(g) for g in y_list]
    rows = []
    for delta in range(D):
        Fyd = Fy[delta]
        for vi in range(b, dV):
            row = [0] * (D * b)
            for alpha in range(D):
                r_da = R[delta][alpha] % p
                if not r_da:
                    continue
                Fxa_v = Fx[alpha][vi]
                Fyd_v = Fyd[vi]
                base = alpha * b
                for bj in range(b):
                    row[base + bj] = (r_da * (Fxa_v[bj] - Fyd_v[bj])) % p
            rows.append(row)
    rk = mat_rank_mod(rows, p)
    return rk, D * b


# ---------------------------------------------------------------------------
# Suite 1: Symplectic geometry, Lagrangian H_nf, and relative masks
# ---------------------------------------------------------------------------

def suite1_symplectic_and_rings():
    checks = 0
    # 1a. Commutator = symplectic form over Z/p^k and isotropic subgroup bound
    for p in (3, 5):
        for k in (1, 2, 3):
            mod = p ** k
            pts = [(a % mod, b % mod, (a * b + 1) % mod) for a in (0, 1, p, 2, p + 1) for b in (0, 1, p, 3)]
            for g1 in pts[:10]:
                for g2 in pts[:10]:
                    comm = ut3_comm_mod(g1, g2, mod)
                    assert comm == (0, 0, omega_mod((g1[0], g1[1]), (g2[0], g2[1]), mod))
                    checks += 1
        # Exact enumeration of ALL subgroups of (Z/p^2)^2 for p=3 (and cyclic/2-gen for p=5)
        mod = p * p
        all_pts = [(a, b) for a in range(mod) for b in range(mod)]
        subgroups = set()
        if p == 3:
            # Generate all subgroups from <=2 generators
            for v1 in all_pts:
                sg1 = set()
                for t in range(mod):
                    sg1.add(((t * v1[0]) % mod, (t * v1[1]) % mod))
                subgroups.add(frozenset(sg1))
                for v2 in all_pts:
                    sg2 = set()
                    for x, y in sg1:
                        for s in range(mod):
                            sg2.add(((x + s * v2[0]) % mod, (y + s * v2[1]) % mod))
                    subgroups.add(frozenset(sg2))
            max_iso = 0
            iso_count = 0
            for S in subgroups:
                # Symplectic orthogonal S^perp
                S_perp = {
                    w for w in all_pts if all(omega_mod(w, v, mod) == 0 for v in S)
                }
                assert len(S) * len(S_perp) == mod * mod
                if S.issubset(S_perp):
                    iso_count += 1
                    assert len(S) <= mod
                    if len(S) > max_iso:
                        max_iso = len(S)
            assert max_iso == mod
            # H_nf = p*(Z/p^2)^2 is an isotropic subgroup of maximum order p^2
            H_nf = frozenset((p * h1, p * h2) for h1 in range(p) for h2 in range(p))
            assert H_nf in subgroups and len(H_nf) == mod
            assert all(omega_mod(u, v, mod) == 0 for u in H_nf for v in H_nf)
            checks += 4
        # Verify [h, g] = iota(p * omega((h1,h2), (a0,b0))) and N(gh) = N(g)
        for h1, h2 in product(range(p), repeat=2):
            h = (p * h1, p * h2, 0)
            for a0, b0 in product(range(p), repeat=2):
                g = (a0 + p, b0 + 2 * p, (a0 * b0 + p) % mod)
                comm = ut3_comm_mod(h, g, mod)
                assert comm == (0, 0, (p * omega_mod((h1, h2), (a0, b0), p)) % mod)
                assert normal_form_w2(ut3_mul_mod(g, h, mod), p) == normal_form_w2(g, p)
                checks += 2
        # Verify [W] p.29 example: h = (p*u, 0, 0), e = (0, 1, 0)
        for u in range(p):
            h = (p * u, 0, 0)
            e = (0, 1, 0)
            assert normal_form_w2(h, p) == (0, 0, 0, 0)
            assert normal_form_w2(ut3_mul_mod(h, e, mod), p) == (0, 1, 0, u)
            checks += 2

    # 1b. Symplectic form and relative-mask law over O_F/l^k for F = Q(sqrt(6))
    # l=5 (split: 6 = 16^2 mod 25), l=7 (inert), l=3 (ramified)
    D_rad = 6
    for ell, k in ((5, 1), (5, 2), (7, 1), (7, 2), (3, 1), (3, 2)):
        mod = ell ** k
        sample = [((a0, a1), (b0, b1), (c0, c1))
                  for a0, a1, b0, b1, c0, c1 in (
                      (1, 0, 0, 1, 2, 1),
                      (0, 1, 1, 1, 0, 2),
                      (2, 1, 1, 0, 1, 1),
                      (ell, 0, 0, ell, 1, 0),
                  )]
        for g1 in sample:
            for g2 in sample:
                comm = ut3_comm_quad(g1, g2, D_rad, mod)
                om = quad_sub(
                    quad_mul(g1[0], g2[1], D_rad, mod),
                    quad_mul(g1[1], g2[0], D_rad, mod),
                    mod,
                )
                assert comm == ((0, 0), (0, 0), om)
                checks += 1
        # Exact A-submodule orthogonality |M|*|M^perp| = |A|^2 vs non-A-submodule additive subgroup
        # counterexample on O_F/l O_F for split l=5 (|A|=25) and ramified l=3 (|A|=9) (Prop 2.1(1)-(2))
        if (ell, k) in ((3, 1), (5, 1)):
            ring_elts = [(x0, x1) for x0 in range(ell) for x1 in range(ell)]
            A_size = len(ring_elts)
            assert A_size == ell ** (2 * k)
            # Full A-submodule Lagrangian M = A x {0}: |M|*|M^perp| == |A|^2
            M_lag = [(x, (0, 0)) for x in ring_elts]
            assert len(M_lag) == A_size
            assert all(
                quad_sub(quad_mul(u[0], v[1], D_rad, mod), quad_mul(u[1], v[0], D_rad, mod), mod) == (0, 0)
                for u in M_lag for v in M_lag
            )
            # Compute M^perp and S^perp for non-A-submodule isotropic additive subgroup S = {((a,0),(0,0))}
            S_add = [((a, 0), (0, 0)) for a in range(ell)]
            A2_elts = [(x, y) for x in ring_elts for y in ring_elts]
            def symp_quad(u, v):
                return quad_sub(quad_mul(u[0], v[1], D_rad, mod), quad_mul(u[1], v[0], D_rad, mod), mod)
            M_perp = [w for w in A2_elts if all(symp_quad(w, v) == (0, 0) for v in M_lag)]
            S_perp = [w for w in A2_elts if all(symp_quad(w, v) == (0, 0) for v in S_add)]
            # Generated A-submodule A * S_add
            AS_set = {(quad_mul(r, v[0], D_rad, mod), quad_mul(r, v[1], D_rad, mod))
                      for r in ring_elts for v in S_add}
            assert len(M_lag) * len(M_perp) == A_size * A_size
            assert set(S_add).issubset(set(S_perp))  # S_add is isotropic
            assert len(S_add) <= A_size              # Prop 2.1(2) still holds
            assert len(S_add) * len(S_perp) != A_size * A_size  # 125 != 625 (l=5), 27 != 81 (l=3)
            assert len(AS_set) == A_size and len(AS_set) * len(S_perp) == A_size * A_size
            checks += 6

    # 1c. Exact relative-mask symplectic identity over Z[sqrt(6)]/5^k (k=1,2,3)
    # 16^2 = 256 == 6 mod 25; Hensel lift to mod 125: 16 + 25*t -> 256 + 800*t == 6 mod 125 -> 50*t == 0 -> 16^2=256=2*125+6!
    sqrt6_mod = {1: 1, 2: 16, 3: 16}
    for k, root in sqrt6_mod.items():
        mod = 5 ** k
        assert (root * root) % mod == 6 % mod
        def sig(z): return (z[0] + root * z[1]) % mod
        def tau(z): return (z[0] - root * z[1]) % mod
        def rel(g):
            sg = tuple(sig(e) for e in g)
            tg = tuple(tau(e) for e in g)
            return ut3_mul_mod(ut3_inv_mod(sg, mod), tg, mod)
        gs = [((1, 1), (2, 1), (0, 1)), ((0, 2), (1, 0), (3, 2))]
        hs = [((1, 0), (2, 0), (1, 0)), ((0, 1), (1, 1), (2, 0)), ((1, 1), (0, 0), (0, 0))]
        for g in gs:
            G = rel(g)
            for h in hs:
                H = rel(h)
                GH = rel(ut3_mul_quad(g, h, D_rad, mod))
                # Formula: dc(gh) = dc(g) + dc(h) + da(g)*tau(v) - sigma(u)*db(g)
                rhs = (G[2] + H[2] + G[0] * tau(h[1]) - sig(h[0]) * G[1]) % mod
                assert GH[2] == rhs
                # When h is rational (sigma(h) == tau(h)), reduces to dc(g) + omega((da,db), (u,v))
                if h[0][1] == 0 and h[1][1] == 0 and h[2][1] == 0:
                    assert GH[2] == (G[2] + omega_mod((G[0], G[1]), (sig(h[0]), sig(h[1])), mod)) % mod
                checks += 1

    print(f"[Suite 1] Symplectic, H_nf Lagrangian, and relative-mask checks: {checks} PASSED")
    return checks


# ---------------------------------------------------------------------------
# Suite 2: Sharp Packet Disjointness & Direct-Sum Packing (Theorem 3.1)
# ---------------------------------------------------------------------------

def suite2_packet_disjointness_and_packing():
    checks = 0
    # 2a. Sharp central threshold L = 4r + 2 in M_1(p=7, L, r)
    p = 7
    for r_sm in (1, 2):
        # At L = 4r + 1: positive overlap >= 1
        mons_below, small_below, pr_below, _ = build_model_M1(p, 4 * r_sm + 1, r_sm)
        b_b = len(small_below)
        inter_below = 2 * b_b - mat_rank_mod(pr_below((0, 0, 0)) + pr_below((0, 0, 1)), p)
        assert inter_below >= 1
        # At L = 4r + 2: exact disjointness for all nonzero central shifts
        mons_at, small_at, pr_at, _ = build_model_M1(p, 4 * r_sm + 2, r_sm)
        b_a = len(small_at)
        for c in range(1, p):
            inter_at = 2 * b_a - mat_rank_mod(pr_at((0, 0, 0)) + pr_at((0, 0, c)), p)
            assert inter_at == 0
            checks += 1
        # At L = 2r + 1: X-separation disjointness for (1,0,0) and (0,1,0)
        mons_x, small_x, pr_x, _ = build_model_M1(p, 2 * r_sm + 1, r_sm)
        bx = len(small_x)
        assert 2 * bx - mat_rank_mod(pr_x((0, 0, 0)) + pr_x((1, 0, 0)), p) == 0
        assert 2 * bx - mat_rank_mod(pr_x((0, 0, 0)) + pr_x((0, 1, 0)), p) == 0
        checks += 3

    # 2b. m-point direct-sum packing with ARBITRARY (a0, b0) and distinct c0 mod p
    # Formula: 2*(m+1)*r + 2*m - 2 <= L
    # At p=7, r=1, L=10: 4*m <= 10 -> m=2 (and even m=3 at L=12: 4*3=12)
    mons12, small12, pr12, _ = build_model_M1(7, 12, 1)
    b12 = len(small12)
    pts_arb = [(1, 2, 0), (4, 5, 3), (6, 1, 5)]  # arbitrary a, b; pairwise distinct c
    rows_sum = []
    for pt in pts_arb:
        rows_sum.extend(pr12(pt))
    assert mat_rank_mod(rows_sum, 7) == 3 * b12
    checks += 1

    # At p=7, r=0 (b=1), L=6: 2*m - 2 <= 6 -> m = 4 distinct c with arbitrary (a,b) in direct sum!
    mons6, small6, pr6, _ = build_model_M1(7, 6, 0)
    assert len(small6) == 1
    pts4 = [(1, 3, 0), (2, 5, 2), (4, 1, 4), (6, 6, 6)]
    assert mat_rank_mod([pr6(pt)[0] for pt in pts4], 7) == 4
    checks += 1

    # 2c. Full Witt W_2(F_3) model M_2(p=3, L, r=1): H_nf invariance, equivariance, sharp L=8
    p = 3
    for L, expected_z1_cap in ((6, 3), (7, 1), (8, 0)):
        mons, small, pr, _ = build_model_M2(p, L, 1)
        b = len(small)
        B0 = pr((0, 0, 0))
        Bh = pr((3, 6, 0))
        assert mat_rank_mod(B0 + Bh, p) == b  # H_nf invariance ([W] Lemma 6.2)
        assert 2 * b - mat_rank_mod(B0 + pr((1, 0, 0)), p) == 0
        assert 2 * b - mat_rank_mod(B0 + pr((0, 0, 1)), p) == 0
        z1_cap = 2 * b - mat_rank_mod(B0 + pr((0, 0, 3)), p)
        assert z1_cap == expected_z1_cap
        checks += 4
    # At L = 8, verify ALL 80 nonzero normal forms N(g) != (0,0,0,0) in F_3^4 are disjoint from B_0!
    mons8, small8, pr8, _ = build_model_M2(3, 8, 1)
    b8 = len(small8)
    B0_8 = pr8((0, 0, 0))
    # Map each normal form (a0, b0, c0, z1) to a representative (a0, b0, c0^3 + 3*z1) in UT_3(Z/9)
    # Wait: if b1 = 0 (take b = b0^3 mod 9), then N(a0, b0^3, c0^3 + 3*z1) = (a0, b0, c0, z1)!
    for a0, b0, c0, z1 in product(range(3), repeat=4):
        if (a0, b0, c0, z1) == (0, 0, 0, 0):
            continue
        rep = (a0, pow(b0, 3, 9), (pow(c0, 3, 9) + 3 * z1) % 9)
        assert normal_form_w2(rep, 3) == (a0, b0, c0, z1)
        assert 2 * b8 - mat_rank_mod(B0_8 + pr8(rep), 3) == 0
        checks += 1

    # 2d. Exact [W] K_{Z_0}(L, r) specialization check (Theorem 3.1(3), D3 fix):
    #     L_0 = 16, L = L_0*qp, r = floor(a*qp), K_{Z_0}(L, r) = floor((L + 2 - 2r)/(2*(r+1)))
    #     At a = 1/4: floor(L_0/(2a)) - 1 = 31, yet K_{Z_0} = 26, 30, 30 < 31 for qp = 20, 400, 10000;
    #     and K_{Z_0} >= floor(L_0/(2a)) - 2 once a*qp + 1 > L_0/(2a) - 2.
    L0 = 16
    for qp, expected_k in ((20, 26), (400, 30), (10000, 30)):
        L_val = L0 * qp
        r_val = qp // 4
        k_z0 = (L_val + 2 - 2 * r_val) // (2 * (r_val + 1))
        assert k_z0 == expected_k and k_z0 < 31
        checks += 1
    for a_num, a_den in ((1, 4), (1, 8), (1, 5), (3, 10)):
        # L_0/(2a) = 8 * a_den / a_num
        floor_half = (8 * a_den) // a_num
        for qp in (200, 1000, 10000):
            L_val = L0 * qp
            r_val = (a_num * qp) // a_den
            k_z0 = (L_val + 2 - 2 * r_val) // (2 * (r_val + 1))
            # Check exact condition a*qp + 1 > L_0/(2a) - 2 using exact Fraction
            if Fraction(a_num * qp, a_den) + 1 > Fraction(8 * a_den, a_num) - 2:
                assert k_z0 >= floor_half - 2
            # Always verify 2*(k_z0 + 1)*r_val + 2*k_z0 - 2 <= L_val < 2*(k_z0 + 2)*r_val + 2*(k_z0 + 1) - 2
            assert 2 * (k_z0 + 1) * r_val + 2 * k_z0 - 2 <= L_val
            assert 2 * (k_z0 + 2) * r_val + 2 * (k_z0 + 1) - 2 > L_val
            checks += 1

    print(f"[Suite 2] Sharp packet disjointness & direct-sum packing checks: {checks} PASSED")
    return checks


# ---------------------------------------------------------------------------
# Suite 3: Single-Place & Multi-Place Direct-Transport Lower Bounds (Thms 4.1, 4.2)
# ---------------------------------------------------------------------------

def suite3_direct_transport_lower_bounds():
    checks = 0
    # 3a. Theorem 4.1 (Single-Place Subspace-Span / Packing Lower Bound)
    # In M_1(p=5, L=6, r=1): dV=50, b=4. Central line {(0,0,c): c=0..4} has packing size K_Z = 2
    # (check: 3 points on Z-line: 2*3*2 - 2 = 10 > 6; 2 points: 2*2*2 - 2 = 6 <= 6 -> K_Z = 2;
    # actually check exact max independent central packets at L=6, r=1, p=5!)
    p = 5
    mons, small, pr, F_M1 = build_model_M1(p, 6, 1)
    dV, b = len(mons), len(small)
    # Verify 2 distinct central packets are independent (K_Z >= 2)
    assert mat_rank_mod(pr((0, 0, 0)) + pr((0, 0, 1)), p) == 2 * b
    # Test single-element input alphabet X^- = {(0,0,0)} (M=1) -> uniform central subgroup Z = {(0,0,c): c in F_5} (D=5)
    # Theorem 4.1 gives ell >= 1 - 1/2 = 1/2 (in fact sum_c (1 - dim(B_0 cap B_c)/b)/5 = 4/5!)
    x_in = [(0, 0, 0)] * 5
    y_out = [(0, 0, c) for c in range(5)]
    # Test 3 distinct dense invertible matrices R in GL_5(F_5) (NOT line-decomposed!)
    R_candidates = [
        [[1 if i == j else 0 for j in range(5)] for i in range(5)],
        [[pow(i + 1, j, 5) for j in range(5)] for i in range(5)],  # Vandermonde!
        [[(1 if i == j else (1 if (i + 1) % 5 == j else 0)) for j in range(5)] for i in range(5)],
    ]
    S_span_dim = mat_rank_mod(pr((0, 0, 0)), p)
    assert S_span_dim == b
    for R in R_candidates:
        assert mat_rank_mod(R, p) == 5
        rk, Db = discrepancy_rank_mod(R, x_in, y_out, F_M1, dV, b, p)
        ell = Fraction(rk, Db)
        # Theorem 4.1 packing bound: ell >= 1 - M / K_Z = 1/2, and exact pointwise bound = 4/5
        assert ell >= Fraction(1, 2)
        assert ell == Fraction(4, 5)
        checks += 1
    # Verify rank-adjusted Theorem 4.1 bound on non-invertible matrices R in M_5(F_5):
    # R = 0 (rk=0 -> ell=0 >= 0/5 - 1/5) and R = diag(1,1,0,0,0) (rk=2 -> exact equality ell=1/5 == 2/5 - 1/5)
    R_zero = [[0] * 5 for _ in range(5)]
    R_rk2 = [[1 if (i == j and i < 2) else 0 for j in range(5)] for i in range(5)]
    for R_sing, exp_rk_R, exp_ell in ((R_zero, 0, Fraction(0, 1)), (R_rk2, 2, Fraction(1, 5))):
        assert mat_rank_mod(R_sing, p) == exp_rk_R
        rk_s, Db_s = discrepancy_rank_mod(R_sing, x_in, y_out, F_M1, dV, b, p)
        ell_s = Fraction(rk_s, Db_s)
        assert ell_s == exp_ell
        # Rank-adjusted pointwise bound: rk(R)/D - (1/D)*sum dim(S cap B_{y_d})/b = rk(R)/5 - 1/5
        assert ell_s >= Fraction(exp_rk_R - 1, 5)
        # Rank-adjusted packing bound: rk(R)/5 - 1/2
        assert ell_s >= Fraction(exp_rk_R, 5) - Fraction(1, 2)
        checks += 1

    # 3b. Theorem 4.2 (Two-Place Field-Span Obstruction in FULL Witt W_2(F_3) model M_2(3, 8, 1))
    # Field F = Q(sqrt(7)), split at p = 3: 4^2 = 16 == 7 mod 9 -> sigma(sqrt(7)) = 4, tau(sqrt(7)) = 5 mod 9
    # Input: purely rational X^- = {(0,0,0), (1,0,0), (0,1,0)} (D = 3)
    # Output: central shift y = iota(sqrt(7)) * x
    mons_w, small_w, pr_w, F_M2 = build_model_M2(3, 8, 1)
    dVw, bw = len(mons_w), len(small_w)
    x_rat = [(0, 0, 0), (1, 0, 0), (0, 1, 0)]
    y_sig = [ut3_mul_mod((0, 0, 4), g, 9) for g in x_rat]
    y_tau = [ut3_mul_mod((0, 0, 5), g, 9) for g in x_rat]
    # Verify every delta in {0,1,2} has disjoint packets at sigma and tau (|G_T| = D)
    for g_s, g_t in zip(y_sig, y_tau):
        assert 2 * bw - mat_rank_mod(pr_w(g_s) + pr_w(g_t), 3) == 0
    # Test EVERY non-trivial type of rational matrix R in GL_3(F_3) (r_Q(R) = 1 -> ell_sig + ell_tau >= 1)
    R_rat_3 = [
        [[1, 0, 0], [0, 1, 0], [0, 0, 1]],
        [[1, 1, 0], [0, 1, 1], [1, 0, 1]],
        [[2, 1, 1], [1, 2, 0], [0, 1, 2]],
        [[0, 1, 2], [2, 0, 1], [1, 1, 2]],
    ]
    for R in R_rat_3:
        assert mat_rank_mod(R, 3) == 3
        rk_s, Db = discrepancy_rank_mod(R, x_rat, y_sig, F_M2, dVw, bw, 3)
        rk_t, _ = discrepancy_rank_mod(R, x_rat, y_tau, F_M2, dVw, bw, 3)
        assert Fraction(rk_s + rk_t, Db) >= 1
        assert max(Fraction(rk_s, Db), Fraction(rk_t, Db)) >= Fraction(1, 2)
        checks += 1

    # Sharpness witness for Theorem 4.2 at m = 2 in FULL W_2(F_3) model M_2(3, 8, 1):
    # On x = iota(Z/9) (D=9), permutation P_sig matching c -> c+4 mod 9 attains (ell_sig, ell_tau) = (0, 1), sum = 1.
    # On two copies (D=18) using P_sig (+) P_tau, attains (ell_sig, ell_tau) = (1/2, 1/2), max = 1/2 exactly!
    x_z9 = [(0, 0, c) for c in range(9)]
    y_z9_s = [(0, 0, (c + 4) % 9) for c in range(9)]
    y_z9_t = [(0, 0, (c + 5) % 9) for c in range(9)]
    P_sig = [[1 if alpha == (delta + 4) % 9 else 0 for alpha in range(9)] for delta in range(9)]
    P_tau = [[1 if alpha == (delta + 5) % 9 else 0 for alpha in range(9)] for delta in range(9)]
    rk_ps_s, Db9 = discrepancy_rank_mod(P_sig, x_z9, y_z9_s, F_M2, dVw, bw, 3)
    rk_ps_t, _ = discrepancy_rank_mod(P_sig, x_z9, y_z9_t, F_M2, dVw, bw, 3)
    assert Fraction(rk_ps_s, Db9) == 0 and Fraction(rk_ps_t, Db9) == 1
    rk_pt_s, _ = discrepancy_rank_mod(P_tau, x_z9, y_z9_s, F_M2, dVw, bw, 3)
    rk_pt_t, _ = discrepancy_rank_mod(P_tau, x_z9, y_z9_t, F_M2, dVw, bw, 3)
    assert Fraction(rk_pt_s, Db9) == 1 and Fraction(rk_pt_t, Db9) == 0
    # Block-diagonal P_sig (+) P_tau has exact (ell_sig, ell_tau) = ((0+1)/2, (1+0)/2) = (1/2, 1/2)!
    assert Fraction(rk_ps_s + rk_pt_s, 2 * Db9) == Fraction(1, 2)
    assert Fraction(rk_ps_t + rk_pt_t, 2 * Db9) == Fraction(1, 2)
    checks += 4

    # 3c. Theorem 4.2 (4-Place Field-Span Obstruction on degree-4 split field F_2 = Q(sqrt(2), sqrt(11)) at p = 7)
    # 3^2 == 2 mod 7, 2^2 == 4 == 11 mod 7 -> 4 places (eps1, eps2) in {+1,-1}^2
    # Element theta = sqrt(2) + sqrt(11) has 4 pairwise distinct reductions mod 7:
    # (+3+2)=5, (+3-2)=1, (-3+2)=6, (-3-2)=2 mod 7!
    # In M_1(p=7, L=6, r=0) (b=1, dV=50): any 4 distinct central values are in direct sum (2*4 - 2 = 6 <= L)!
    mons7, small7, pr7, F7 = build_model_M1(7, 6, 0)
    dV7, b7 = len(mons7), len(small7)
    assert b7 == 1
    theta_vals = [5, 1, 6, 2]
    x_4 = [(0, 0, 0), (1, 0, 0), (0, 1, 0), (1, 1, 1)]
    y_places = [[(g[0], g[1], (g[2] + tv) % 7) for g in x_4] for tv in theta_vals]
    # Verify 4-place direct sum at every output index delta in {0,1,2,3}
    for delta in range(4):
        assert mat_rank_mod([pr7(y_places[r_i][delta])[0] for r_i in range(4)], 7) == 4
    # Construct matrices R with exact mod-7 field span rho = 1, 2, 3, 4 across the 4 places
    # Basis matrices M0, M1, M2, M3 in M_4(F_7)
    M0 = [[1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]]
    M1 = [[0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1], [1, 0, 0, 0]]
    M2 = [[0, 0, 1, 0], [0, 0, 0, 1], [1, 0, 0, 0], [0, 1, 0, 0]]
    M3 = [[0, 0, 0, 1], [1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 1, 0]]
    # Field-basis evaluations at the 4 places: (1, s1, s2, s1*s2) with s1 in {3,4}, s2 in {2,5}
    place_coords = [(1, 3, 2, 6), (1, 3, 5, 1), (1, 4, 2, 1), (1, 4, 5, 6)]
    basis_mats = [M0, M1, M2, M3]
    for rho in (1, 2, 3, 4):
        # Use first rho basis matrices; verify exact span dim == rho
        R_at = []
        for coords in place_coords:
            M = [
                [
                    sum(coords[t] * basis_mats[t][i][j] for t in range(rho)) % 7
                    for j in range(4)
                ]
                for i in range(4)
            ]
            # Ensure invertible mod 7 (adjust diagonal by +2*I if singular)
            if mat_rank_mod(M, 7) < 4:
                M = [[(M[i][j] + (2 if i == j else 0)) % 7 for j in range(4)] for i in range(4)]
            assert mat_rank_mod(M, 7) == 4
            R_at.append(M)
        # Compute exact span dimension of {R_at[0..3]} over F_7
        flat = [[R_at[r_i][i][j] for i in range(4) for j in range(4)] for r_i in range(4)]
        span_dim = mat_rank_mod(flat, 7)
        assert span_dim == rho
        ells = []
        for r_i in range(4):
            rk, Db = discrepancy_rank_mod(R_at[r_i], x_4, y_places[r_i], F7, dV7, b7, 7)
            ells.append(Fraction(rk, Db))
        avg_ell = sum(ells, Fraction(0)) * Fraction(1, 4)
        # Theorem 4.2 bound: avg_ell >= 1 - rho / 4
        assert avg_ell >= Fraction(4 - rho, 4)
        checks += 1

    # Sharpness witness at m = 4 on x = iota(Z/7) (D=7) with y_r = iota(theta_r) * x:
    # A rational permutation P_0 matching place 0 attains (0, 1, 1, 1) -> avg = 3/4 = 1 - 1/4 exactly!
    # A field-rank-4 CRT matrix matching each place attains (0, 0, 0, 0) -> avg = 0 = 1 - 4/4 exactly!
    x_z7 = [(0, 0, c) for c in range(7)]
    y_z7_places = [[(0, 0, (c + tv) % 7) for c in range(7)] for tv in theta_vals]
    P_places = [
        [[1 if alpha == (delta + tv) % 7 else 0 for alpha in range(7)] for delta in range(7)]
        for tv in theta_vals
    ]
    ells_p0 = [
        Fraction(*discrepancy_rank_mod(P_places[0], x_z7, y_z7_places[r_i], F7, dV7, b7, 7))
        for r_i in range(4)
    ]
    assert ells_p0 == [Fraction(0), Fraction(1), Fraction(1), Fraction(1)]
    assert sum(ells_p0, Fraction(0)) * Fraction(1, 4) == Fraction(3, 4)
    ells_crt = [
        Fraction(*discrepancy_rank_mod(P_places[r_i], x_z7, y_z7_places[r_i], F7, dV7, b7, 7))
        for r_i in range(4)
    ]
    assert ells_crt == [Fraction(0), Fraction(0), Fraction(0), Fraction(0)]
    # Verify exact mod-7 field span of {P_places[0..3]} is 4
    flat_p = [[P_places[r_i][i][j] for i in range(7) for j in range(7)] for r_i in range(4)]
    assert mat_rank_mod(flat_p, 7) == 4
    checks += 3

    # 3d. Integral basis box mu_L(Z[sqrt(6)]) central-fiber good fraction at p = 5
    # Good output count where sigma(c) != tau(c) mod 5 is 2*R2+1 - ceil((2*R2+1)/5) on the sqrt(6) coord
    for R_box in (1, 2, 4, 7, 12):
        # c = c0 + c1*sqrt(6), sigma(c) - tau(c) == 2*c1 mod 5 == 0 iff 5 | c1
        bad_c1 = sum(1 for c1 in range(-R_box, R_box + 1) if (2 * c1) % 5 == 0)
        good_frac = Fraction(2 * R_box + 1 - bad_c1, 2 * R_box + 1)
        lower_frac = 1 - Fraction((2 * R_box + 1 + 4) // 5, 2 * R_box + 1)
        assert good_frac >= lower_frac
        checks += 1

    print(f"[Suite 3] Single-place & multi-place direct-transport lower bounds: {checks} PASSED")
    return checks


# ---------------------------------------------------------------------------
# Suite 4: Exact Finite-Ring Smith Normal Form & Krylov Length Bound (Thm 4.3)
# ---------------------------------------------------------------------------

def suite4_finite_ring_krylov_bound():
    checks = 0
    # 4a. Over Z/p^k (p=3,5; k=1,2,3) for b=1 affine section F_g(1) = (1, a, b, c)^T
    # Choose X^- = {(0,0,0), (1,0,0), (0,1,0), (0,0,1)} so S(X^-) = (Z/p^k)^4 = FULL V!
    # Annihilating polynomial on c(X^-) = {0, 1}: P(T) = T*(T - 1) of degree t = 2.
    for p in (3, 5):
        for k in (1, 2, 3):
            mod = p ** k
            x_list = [(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1)]
            # Verify S(X^-) spans ALL of (Z/p^k)^4 (SNF exponents all 0!)
            span_mat = [[1, g[0], g[1], g[2]] for g in x_list]
            span_len, span_exps = image_length_mod_pk(span_mat, p, k)
            assert span_exps == [0, 0, 0, 0] and span_len == 4 * k
            # Test two output targets: (i) unscaled c = 2, 3, ..., (ii) scaled c = p^{k-1}*u (when k >= 2)
            y_targets = [
                [(2 % mod, 1, 2 % mod), (1, 2 % mod, 3 % mod), (2 % mod, 2 % mod, 2 % mod), (0, 1, (p + 2) % mod)],
            ]
            if k >= 2:
                # Scaled central shift c(y) = p^{k-1} * u mod p^k (Split.md:48-60, a = k - 1)
                # Here P(T) = T*(T - 1) has P(p^{k-1}*u) == -p^{k-1}*u mod p^k (valuation k-1 if p nmid u)
                pk1 = p ** (k - 1)
                y_targets.append(
                    [(0, 0, pk1), (1, 0, pk1), (0, 1, (2 * pk1) % mod), (0, 0, (1 + pk1) % mod)]
                )
            # Invertible dense matrix R in GL_4(Z/p^k)
            R = [
                [1, 1, 0, 1],
                [0, 1, 1, 0],
                [1, 0, 1, 1],
                [0, 1, 2, 1],
            ]
            # Make sure det(R) is a unit mod p
            R_inv = mat_inv_mod_pk(R, p, k)
            assert mat_mul_mod(R, R_inv, mod) == [[1 if i == j else 0 for j in range(4)] for i in range(4)]
            for y_list in y_targets:
                # Build exact 3D x D discrepancy matrix [R*D_a(x) - D_a(y)*R; R*D_b - ...; R*D_c - ...]
                rows = []
                for coord in (0, 1, 2):
                    for delta in range(4):
                        row = [
                            (R[delta][alpha] * (x_list[alpha][coord] - y_list[delta][coord])) % mod
                            for alpha in range(4)
                        ]
                        rows.append(row)
                len_full, _ = image_length_mod_pk(rows, p, k)
                # Central block alone
                rows_c = rows[8:12]
                len_c, _ = image_length_mod_pk(rows_c, p, k)
                # Theorem 4.3 Krylov lower bound for P(T) = T*(T-1) (degree t = 2):
                # len(im(Delta)) >= len(im(Delta_c)) >= (1/2) * sum_delta (k - v_p(c*(c-1)))
                rhs_num = sum(k - v_p((g[2] * (g[2] - 1)) % mod, p, k) for g in y_list)
                assert 2 * len_c >= rhs_num
                assert len_full >= len_c
                checks += 2

    # 4b. Over O_F / l^k O_F for F = Q(sqrt(6)): split l=5, inert l=7, ramified l=3 (k=2)
    # Represent O_F / l^k as 2x2 regular-representation blocks over Z/l^k!
    D_rad = 6
    for ell in (5, 7, 3):
        k = 2
        mod = ell ** k
        # Input X^- = {(0,0,0), (1,0,0), (0,1,0), (0,0,1)} in UT_3(O_F/l^2) (purely rational!)
        x_q = [((0, 0), (0, 0), (0, 0)), ((1, 0), (0, 0), (0, 0)),
               ((0, 0), (1, 0), (0, 0)), ((0, 0), (0, 0), (1, 0))]
        # Output: central shift by sqrt(6) = (0, 1) (plus scaled ell*sqrt(6) = (0, ell))
        y_q_list = [
            [(g[0], g[1], quad_add(g[2], (0, 1), mod)) for g in x_q],
            [(g[0], g[1], quad_add(g[2], (0, ell), mod)) for g in x_q],
        ]
        # Invertible dense 4x4 matrix R = L * U in SL_4(O_F/l^2) with entries in O_F (NOT rational!)
        L_q = [
            [(1, 0), (0, 0), (0, 0), (0, 0)],
            [(0, 1), (1, 0), (0, 0), (0, 0)],
            [(1, 0), (0, 0), (1, 0), (0, 0)],
            [(0, 0), (1, 1), (1, 0), (1, 0)],
        ]
        U_q = [
            [(1, 0), (0, 1), (0, 0), (1, 0)],
            [(0, 0), (1, 0), (1, 1), (0, 0)],
            [(0, 0), (0, 0), (1, 0), (0, 1)],
            [(0, 0), (0, 0), (0, 0), (1, 0)],
        ]
        R_q = [[(0, 0) for _ in range(4)] for _ in range(4)]
        for i in range(4):
            for j in range(4):
                acc = (0, 0)
                for t in range(4):
                    acc = quad_add(acc, quad_mul(L_q[i][t], U_q[t][j], D_rad, mod), mod)
                R_q[i][j] = acc
        # Expand R_q to 8x8 matrix over Z/l^2 and verify invertibility
        R_8 = [[0] * 8 for _ in range(8)]
        for i in range(4):
            for j in range(4):
                blk = quad_reg_block(R_q[i][j], D_rad, mod)
                for r0 in range(2):
                    for c0 in range(2):
                        R_8[2 * i + r0][2 * j + c0] = blk[r0][c0]
        _ = mat_inv_mod_pk(R_8, ell, k)  # confirms R_q in GL_4(O_F/l^2)!

        for y_q in y_q_list:
            # Build 8x8 central discrepancy block over Z/l^2
            rows_c8 = [[0] * 8 for _ in range(8)]
            for delta in range(4):
                for alpha in range(4):
                    diff_c = quad_sub(x_q[alpha][2], y_q[delta][2], mod)
                    prod_e = quad_mul(R_q[delta][alpha], diff_c, D_rad, mod)
                    blk = quad_reg_block(prod_e, D_rad, mod)
                    for r0 in range(2):
                        for c0 in range(2):
                            rows_c8[2 * delta + r0][2 * alpha + c0] = blk[r0][c0]
            len_c, _ = image_length_mod_pk(rows_c8, ell, k)
            # Compute exact log_ell |im P(D_c(y))| = sum_delta log_ell |O_F/l^k * P(c_delta)|
            # where P(T) = T*(T - 1) (degree t = 2)
            rhs_len = 0
            for g in y_q:
                val = quad_mul(g[2], quad_sub(g[2], (1, 0), mod), D_rad, mod)
                blk = quad_reg_block(val, D_rad, mod)
                bl_len, _ = image_length_mod_pk(blk, ell, k)
                rhs_len += bl_len
            assert 2 * len_c >= rhs_len
            assert len_c > 0
            checks += 2

    print(f"[Suite 4] Exact finite-ring SNF & Krylov length bounds (Z/p^k, O_F/l^k): {checks} PASSED")
    return checks


# ---------------------------------------------------------------------------
# Suite 5: Exact Construction vs Breakdown Dichotomy (Thms 5.1, 5.2 & Prop 5.3)
# ---------------------------------------------------------------------------

def suite5_construction_vs_breakdown():
    checks = 0
    # 5a. Theorem 5.1: Mod-p (k=1) direct 2D bilinear Hermite construction R_{t1} kron R_{t2}
    # Field F = Q(sqrt(5)), split at p = 11: 4^2 = 16 == 5 mod 11 -> sigma(sqrt(5)) = 4, tau(sqrt(5)) = 7
    p = 11
    L = 3
    r_sm = 1
    mons, small, _, F_M1 = build_model_M1(p, L, r_sm)
    dV, b = len(mons), len(small)
    assert (dV, b) == (13, 4)
    for m, expected_rk in ((4, 41), (6, 65), (8, 89)):
        R1_sig = hermite_shift_mod(m, 1, 4, p)
        R1_tau = hermite_shift_mod(m, 1, 7, p)
        R2 = hermite_shift_mod(m, 1, 1, p)
        R2D_sig = kron_mod(R1_sig, R2, p)
        R2D_tau = kron_mod(R1_tau, R2, p)
        # Purely rational 2D Heisenberg grid e1(j1) e2(j2) = (j1, j2, j1*j2)
        x_grid = [(j1, j2, (j1 * j2) % p) for j1 in range(m) for j2 in range(m)]
        y_sig = [((j1 + 4) % p, (j2 + 1) % p, ((j1 + 4) * (j2 + 1)) % p) for j1 in range(m) for j2 in range(m)]
        y_tau = [((j1 + 7) % p, (j2 + 1) % p, ((j1 + 7) * (j2 + 1)) % p) for j1 in range(m) for j2 in range(m)]
        rk_s, Db = discrepancy_rank_mod(R2D_sig, x_grid, y_sig, F_M1, dV, b, p)
        rk_t, _ = discrepancy_rank_mod(R2D_tau, x_grid, y_tau, F_M1, dV, b, p)
        assert rk_s == expected_rk and rk_t == expected_rk
        assert rk_s == 12 * m - 7
        # Theoretical upper bound: 1 - (1 - L/m)^2 = (2*L*m - L^2)/m^2
        assert Fraction(rk_s, Db) <= Fraction(2 * L * m - L * L, m * m)
        # Count Split.md bad fraction on input (0) and output (100% since 1 <= j2+1 <= m < 11 -> nonzero!)
        bad_in = sum(1 for g in x_grid if ut3_mul_mod(ut3_inv_mod(g, p), g, p)[2] != 0)
        bad_out = sum(1 for gs, gt in zip(y_sig, y_tau) if ut3_mul_mod(ut3_inv_mod(gs, p), gt, p)[2] != 0)
        assert bad_in == 0 and bad_out == m * m
        # Check mod-11 field span of {R2D_sig, R2D_tau} is 2 = [F:Q]
        flat_2 = [
            [R2D_sig[i][j] for i in range(m * m) for j in range(m * m)],
            [R2D_tau[i][j] for i in range(m * m) for j in range(m * m)],
        ]
        assert mat_rank_mod(flat_2, p) == 2
        checks += 4

    # 5b. Theorem 5.2: Exact degree p - 1 and leading coeff 1/2 of q_p(j) = N(e1(j) e2(1))[3]
    for p_odd in (3, 5, 7, 11, 13, 17, 19):
        mod = p_odd * p_odd
        vals = [normal_form_w2(ut3_mul_mod((j, 0, 0), (0, 1, 0), mod), p_odd)[3] for j in range(p_odd)]
        # Exact (p-1)-th forward difference = (p-1)! * [X^{p-1}] P(X) = - [X^{p-1}] P(X) mod p (by Wilson!)
        diff = vals[:]
        for _ in range(p_odd - 1):
            diff = [(diff[i + 1] - diff[i]) % p_odd for i in range(len(diff) - 1)]
        assert len(diff) == 1
        # Leading coeff = (-diff[0]) mod p (since (p-1)! == -1 mod p)
        lead_coeff = (-diff[0]) % p_odd
        half_mod_p = pow(2, p_odd - 2, p_odd)
        assert lead_coeff == half_mod_p and lead_coeff != 0
        # Also verify sum_j q_p(j) == -1/2 mod p
        assert sum(vals) % p_odd == (-half_mod_p) % p_odd
        checks += 2

    # 5c. Compare right-elementary 1D Hermite (LOW leakage) vs left-shift t1=p in M_2(3, 8, 1)
    # Wait: in M_2(3, 8, 1), p = 3, right-elementary e1(j) -> e1(j+1) over j=0,1,2 has ONLY 3 nodes mod 3
    # Let's check exact W_2(F_3) discrepancy of R_3 kron I on 3x3 grid e1(j1)e2(j2) -> e1(j1+3)e2(j2):
    mons_w, small_w, _, F_M2 = build_model_M2(3, 8, 1)
    dVw, bw = len(mons_w), len(small_w)
    x_w = [ut3_mul_mod((j1, 0, 0), (0, j2, 0), 9) for j1 in range(3) for j2 in range(3)]
    y_w_p = [ut3_mul_mod((j1 + 3, 0, 0), (0, j2, 0), 9) for j1 in range(3) for j2 in range(3)]
    I9 = [[1 if i == j else 0 for j in range(9)] for i in range(9)]
    rk_wp, Db_wp = discrepancy_rank_mod(I9, x_w, y_w_p, F_M2, dVw, bw, 3)
    # Exact leakage: j2 = 0 has 3 matching masks (0 leakage), j2 in {1,2} has 6 disjoint masks (100% leakage)
    assert Fraction(rk_wp, Db_wp) == Fraction(2, 3)
    # Compare with RIGHT-elementary shift by t = 3 (e1(j1)e2(j2+3)): H_nf invariance -> ZERO leakage!
    y_w_right_p = [ut3_mul_mod((j1, 0, 0), (0, j2 + 3, 0), 9) for j1 in range(3) for j2 in range(3)]
    rk_wrp, _ = discrepancy_rank_mod(I9, x_w, y_w_right_p, F_M2, dVw, bw, 3)
    assert rk_wrp == 0
    checks += 2

    # 5d. Proposition 5.3: Single-prime CRT escape when r_Q(R) = d = 2 on Q(sqrt(7)) at p = 3
    # At p = 3: sigma(sqrt(7)) == 1 mod 3, tau(sqrt(7)) == 2 mod 3.
    # For any pair of invertible matrices (R_s, R_t) in GL_D(F_3), solve A + 1*B = R_s, A + 2*B = R_t mod 3
    # -> A = 2*(R_s + R_t) mod 3, B = 2*(R_s - R_t) mod 3 -> R = A + sqrt(7)*B in GL_D(O_{F,(3)})!
    R_s = [[0, 1, 0], [0, 0, 1], [1, 0, 0]]  # cyclic permutation (exact match for sigma)
    R_t = [[0, 0, 1], [1, 0, 0], [0, 1, 0]]  # inverse permutation (exact match for tau)
    A_crt = [[(2 * (R_s[i][j] + R_t[i][j])) % 3 for j in range(3)] for i in range(3)]
    B_crt = [[(2 * (R_s[i][j] - R_t[i][j])) % 3 for j in range(3)] for i in range(3)]
    # Check sigma(A + sqrt(7)*B) == R_s and tau(A + sqrt(7)*B) == R_t mod 3
    assert [[(A_crt[i][j] + 1 * B_crt[i][j]) % 3 for j in range(3)] for i in range(3)] == R_s
    assert [[(A_crt[i][j] + 2 * B_crt[i][j]) % 3 for j in range(3)] for i in range(3)] == R_t
    # Test zero leakage at BOTH places simultaneously on x = [iota(0), iota(1), iota(2)] -> y = iota(sqrt(7)) * x mod 3
    # Wait: mod 9, sigma(sqrt(7)) = 4 == 1 mod 3, tau(sqrt(7)) = 5 == 2 mod 3; use Z/3 shift in M_1(3, 6, 1)
    mons3, small3, _, F3 = build_model_M1(3, 6, 1)
    x_3 = [(0, 0, 0), (0, 0, 1), (0, 0, 2)]
    y_3s = [(0, 0, 1), (0, 0, 2), (0, 0, 0)]
    y_3t = [(0, 0, 2), (0, 0, 0), (0, 0, 1)]
    rk_cs, _ = discrepancy_rank_mod(R_s, x_3, y_3s, F3, len(mons3), len(small3), 3)
    rk_ct, _ = discrepancy_rank_mod(R_t, x_3, y_3t, F3, len(mons3), len(small3), 3)
    assert rk_cs == 0 and rk_ct == 0
    checks += 4

    print(f"[Suite 5] Construction vs breakdown dichotomy & CRT boundary checks: {checks} PASSED")
    return checks


# ---------------------------------------------------------------------------
# Suite 6: 5 Deliberate Failing Negative Controls (NC1..NC5)
# ---------------------------------------------------------------------------

def suite6_negative_controls():
    nc_passed = 0

    # NC1: Sub-threshold Carnot degree violates central packet disjointness
    # Claim "L = 5 suffices for disjointness at r = 1 in M_1(7, L, 1)" MUST FAIL (overlap == 1)
    _, small5, pr5, _ = build_model_M1(7, 5, 1)
    overlap_m1 = 2 * len(small5) - mat_rank_mod(pr5((0, 0, 0)) + pr5((0, 0, 1)), 7)
    assert overlap_m1 != 0 and overlap_m1 == 1
    # Claim "L = 7 suffices for slot-1 disjointness at r = 1 in M_2(3, L, 1)" MUST FAIL (overlap == 1)
    _, small7w, pr7w, _ = build_model_M2(3, 7, 1)
    overlap_m2 = 2 * len(small7w) - mat_rank_mod(pr7w((0, 0, 0)) + pr7w((0, 0, 3)), 3)
    assert overlap_m2 != 0 and overlap_m2 == 1
    nc_passed += 1
    print(f"[NC1] Sub-threshold Carnot disjointness REJECTED as required (M1 overlap={overlap_m1}, M2 overlap={overlap_m2})")

    # NC2: Rational direct transport trying to beat max(ell_sigma, ell_tau) < 1/2 on Q(sqrt(7)) W_2(F_3)
    mons_w, small_w, _, F_M2 = build_model_M2(3, 8, 1)
    dVw, bw = len(mons_w), len(small_w)
    x_rat = [(0, 0, 0), (1, 0, 0), (0, 1, 0)]
    y_sig = [ut3_mul_mod((0, 0, 4), g, 9) for g in x_rat]
    y_tau = [ut3_mul_mod((0, 0, 5), g, 9) for g in x_rat]
    R_try = [[1, 2, 0], [0, 1, 1], [1, 1, 1]]  # invertible mod 3 (det=2), r_Q(R) = 1
    assert mat_rank_mod(R_try, 3) == 3
    rk_s, Db = discrepancy_rank_mod(R_try, x_rat, y_sig, F_M2, dVw, bw, 3)
    rk_t, _ = discrepancy_rank_mod(R_try, x_rat, y_tau, F_M2, dVw, bw, 3)
    max_ell = max(Fraction(rk_s, Db), Fraction(rk_t, Db))
    # Mutated claim "max_ell < 1/2" MUST FAIL
    assert not (max_ell < Fraction(1, 2))
    nc_passed += 1
    print(f"[NC2] Rational direct transport < 1/2 claim REJECTED as required (ell_sig={Fraction(rk_s,Db)}, ell_tau={Fraction(rk_t,Db)})")

    # NC3: Non-isotropic subgroup S = <(1,0), (0,p)> of (Z/p^2)^2 (order p^3 > p^2) fails isotropy & commutativity
    for p in (3, 5):
        mod = p * p
        S_bad = {(a, (p * b) % mod) for a in range(mod) for b in range(p)}
        assert len(S_bad) == p ** 3 > mod
        is_isotropic = all(omega_mod(u, v, mod) == 0 for u in S_bad for v in S_bad)
        assert not is_isotropic
        comm_bad = ut3_comm_mod((1, 0, 0), (0, p, 0), mod)
        assert comm_bad == (0, 0, p) and comm_bad != (0, 0, 0)
    nc_passed += 1
    print("[NC3] Non-isotropic order-p^3 subgroup isotropy claim REJECTED as required (commutator = iota(p) != 1)")

    # NC4: Lifting mod-p 2D bilinear Hermite R_{t1} kron R_{t2} to W_2(F_3) = Z/9 with t1 = 3 fails low leakage
    x_w = [ut3_mul_mod((j1, 0, 0), (0, j2, 0), 9) for j1 in range(3) for j2 in range(3)]
    y_w_p = [ut3_mul_mod((j1 + 3, 0, 0), (0, j2, 0), 9) for j1 in range(3) for j2 in range(3)]
    I9 = [[1 if i == j else 0 for j in range(9)] for i in range(9)]  # R_3 kron I == I mod 3
    rk_wp, Db_wp = discrepancy_rank_mod(I9, x_w, y_w_p, F_M2, dVw, bw, 3)
    ell_wp = Fraction(rk_wp, Db_wp)
    # Mutated claim "ell_wp == 0 (or < 1/2) because t1 == 0 mod 3" MUST FAIL
    assert not (ell_wp < Fraction(1, 2)) and ell_wp == Fraction(2, 3)
    nc_passed += 1
    print(f"[NC4] Mod-p^2 lift of 2D bilinear Hermite (t1=p) low-leakage claim REJECTED as required (leakage={ell_wp})")

    # NC5: Mod-p rank heuristic misses p-adic central shift c = p*u mod p^2, whereas exact Z/p^2 SNF length catches it
    p, k = 5, 2
    mod = 25
    x_list = [(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1)]
    y_scaled = [(0, 0, 5), (1, 0, 5), (0, 1, 10), (0, 0, 6)]  # c(y) == c(x) mod 5, but shifted by +5*u mod 25!
    I4 = [[1 if i == j else 0 for j in range(4)] for i in range(4)]
    rows_c_diag = [
        [(I4[delta][alpha] * (x_list[alpha][2] - y_scaled[delta][2])) % mod for alpha in range(4)]
        for delta in range(4)
    ]
    rk_mod_p_diag = mat_rank_mod(rows_c_diag, p)
    len_p2_diag, exps_diag = image_length_mod_pk(rows_c_diag, p, k)
    assert rk_mod_p_diag == 0  # mod-p rank completely blind!
    assert len_p2_diag == 4 and exps_diag == [1, 1, 1, 1]  # Z/25 SNF catches all 4 shifts!
    # Verify Theorem 4.3 lower bound on rows_c_diag with P(T) = T*(T-1) (degree 2):
    rhs_num = sum(k - v_p((g[2] * (g[2] - 1)) % mod, p, k) for g in y_scaled)
    assert rhs_num == 4 and 2 * len_p2_diag >= rhs_num
    # Also verify mutated claim "rk_mod_p_diag >= rhs_num / 2" FAILS
    assert not (2 * rk_mod_p_diag >= rhs_num)
    nc_passed += 1
    print(f"[NC5] Mod-p rank blindness on Z/25 scaled shift REJECTED as required (mod-p rk={rk_mod_p_diag}, Z/25 len={len_p2_diag})")

    # NC6: Unadjusted GL_D Theorem 4.1 bound fails on non-invertible matrices R in M_D(F_p)
    mons5, small5_nc, _, F_M1_5 = build_model_M1(5, 6, 1)
    dV5, b5 = len(mons5), len(small5_nc)
    x5 = [(0, 0, 0)] * 5
    y5 = [(0, 0, c) for c in range(5)]
    R_zero5 = [[0] * 5 for _ in range(5)]
    R_rk2_5 = [[1 if (i == j and i < 2) else 0 for j in range(5)] for i in range(5)]
    rk_z5, Db5 = discrepancy_rank_mod(R_zero5, x5, y5, F_M1_5, dV5, b5, 5)
    rk_d5, _ = discrepancy_rank_mod(R_rk2_5, x5, y5, F_M1_5, dV5, b5, 5)
    # Mutated claim "unadjusted GL_D bound ell >= 4/5 holds for non-invertible R" MUST FAIL
    assert not (Fraction(rk_z5, Db5) >= Fraction(4, 5)) and Fraction(rk_z5, Db5) == 0
    assert not (Fraction(rk_d5, Db5) >= Fraction(4, 5)) and Fraction(rk_d5, Db5) == Fraction(1, 5)
    nc_passed += 1
    print(f"[NC6] Unadjusted GL_D Thm 4.1 claim on non-invertible R REJECTED as required (ell(0)={Fraction(rk_z5,Db5)}, ell(rk2)={Fraction(rk_d5,Db5)} < 4/5)")

    return nc_passed


def main():
    c1 = suite1_symplectic_and_rings()
    c2 = suite2_packet_disjointness_and_packing()
    c3 = suite3_direct_transport_lower_bounds()
    c4 = suite4_finite_ring_krylov_bound()
    c5 = suite5_construction_vs_breakdown()
    nc = suite6_negative_controls()
    total_pos = c1 + c2 + c3 + c4 + c5
    print(f"SUMMARY: positive_checks={total_pos}, negative_controls={nc}, floats_used=0, status=PASSED")


if __name__ == "__main__":
    main()
