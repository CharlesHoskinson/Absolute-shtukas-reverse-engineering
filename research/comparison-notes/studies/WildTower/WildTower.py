"""WildTower exact stdlib verification and negative-control suite.

Pure Python standard library only (int, fractions.Fraction).
Zero floating-point arithmetic anywhere in the computations or assertions.

Verifies:
1. Direct full q-Witt ghost-lattice computation of E_1, E_2 vs top-lattice
   elimination and explicit (C1)/(C1b)/(C2) congruences.
2. Sharp quadratic-step theorem over arbitrary ramified dyadic bases (e_0 >= 2):
   - Stage 1: e_L * G_1(L/K) <= r * ((d + 2) // 4)
   - Stage 2 kernel: len_{C_0}(ker alpha_2) <= r * (d // 4)
   - Stage 2 image:  len_{C_0}(im alpha_2)  <= 2 * r * (d // 2)
   - Combined depth-2 bound: 4 * e_L * Delta_2(L/K) <= 3 * r * (d // 2),
     giving Delta_2(L/K) <= (3/8) * r * v_2(D_{L/K}) < (1/2) * r * v_2(D_{L/K}).
   - Coordinate-free (1+q) A_1(C) <= A_2(C) and z^(d//2) * (1+q) * A_2(L) <= A_2(K) C_L.
3. Depth-two relative wild towers M/L/K (e_M = 4*e_0):
   - Tower additivity of Delta_2, G_1, G_2, and v_2(D),
   - Exact different formula d_{M/K} = 2*d_1 + d_2 verified directly from P'(z),
   - Stepwise and composite depth-2 bounds vs IR71 (18) (3/4) and Parseval (1/2).
4. Exact sharpness / attaining families for Delta_2 = (3/8) r v_2(D),
   simultaneous G_2 = r v_2(D) across L/K, M/L, M/K, exact ker(alpha_2) = d//4
   across higher breaks v = 1..6, and Stage-1 sharpness at d = 2, 4, 8.
5. Explicit counterexamples disproving naive extrapolations:
   - z^(d//2) A_2(M) <= A_2(K) C_M (fails in wild quadratic, wild tower, tame cubic),
   - separate (1/2) r v_2(D) bounds on G_2^sub and G_2^quot,
   - unramified IR71a different floor over prepaid ramified bases.
6. Exact IR71a (l=3, j=2) comparison over ramified e_0=2 bases and M/L/K tower.
7. Nine substantive mutated failing negative controls with all setup assertions
   strictly outside try: ... except AssertionError:.
"""

from fractions import Fraction


# ---------------------------------------------------------------------------
# Exact Z/mod-algebra arithmetic for Eisenstein towers over unramified U_0
# ---------------------------------------------------------------------------


def make_poly_ring(poly_coeffs, mod):
    """Build Z/mod[x]/(x^d + sum_{i=0}^{d-1} poly_coeffs[i] x^i)."""
    d = len(poly_coeffs)

    def mul(a, b):
        res = [0] * (2 * d - 1)
        for i, ai in enumerate(a):
            if ai:
                for j, bj in enumerate(b):
                    if bj:
                        res[i + j] += ai * bj
        for deg in range(2 * d - 2, d - 1, -1):
            c = res[deg] % mod
            if c:
                for k in range(d):
                    res[deg - d + k] -= c * poly_coeffs[k]
        return tuple(x % mod for x in res[:d])

    return d, mul


def extend_ring(dim_base, mul_base, rel_poly, mod):
    """Build C_top = C_base[z]/(z^b + sum_{k=0}^{b-1} rel_poly[k] z^k) mod `mod`."""
    b = len(rel_poly)
    dim_top = dim_base * b

    def add_b(u, v):
        return tuple((x + y) % mod for x, y in zip(u, v))

    def sub_b(u, v):
        return tuple((x - y) % mod for x, y in zip(u, v))

    def mul_top(u, v):
        U = [u[i * dim_base : (i + 1) * dim_base] for i in range(b)]
        V = [v[i * dim_base : (i + 1) * dim_base] for i in range(b)]
        res = [(0,) * dim_base for _ in range(2 * b - 1)]
        for i in range(b):
            if not any(U[i]):
                continue
            for j in range(b):
                if any(V[j]):
                    res[i + j] = add_b(res[i + j], mul_base(U[i], V[j]))
        for deg in range(2 * b - 2, b - 1, -1):
            c = res[deg]
            if any(c):
                for k in range(b):
                    if any(rel_poly[k]):
                        res[deg - b + k] = sub_b(
                            res[deg - b + k], mul_base(c, rel_poly[k])
                        )
        return tuple(x for blk in res[:b] for x in blk)

    def embed(x):
        return tuple(x) + (0,) * (dim_top - dim_base)

    return dim_top, mul_top, embed


def ring_add(a, b, mod):
    return tuple((x + y) % mod for x, y in zip(a, b))


def ring_scale(c, a, mod):
    return tuple((c * x) % mod for x in a)


def ring_pow(mul, dim, elem, exp):
    res = (1,) + (0,) * (dim - 1)
    base = elem
    k = exp
    while k:
        if k & 1:
            res = mul(res, base)
        k >>= 1
        if k:
            base = mul(base, base)
    return res


def uniformizer_valuation(elem, z_elem, mul, dim, f0, e_tot, prec_2):
    """Exact uniformizer valuation v_z(elem) in a DVR C of ramification index e_tot.

    Computes v_z(elem) = e_tot * v_2(elem) + rem using exact multiplication by z
    and divisibility by 2 (valid whenever v_z(elem) < prec_2 * e_tot).
    """
    mod = 1 << prec_2
    assert len(elem) == dim
    cur = tuple(x % mod for x in elem)
    if not any(cur):
        return prec_2 * e_tot
    # Factor out highest power of 2 dividing cur
    v2 = 0
    while all((x & 1) == 0 for x in cur) and v2 < prec_2:
        cur = tuple(x >> 1 for x in cur)
        v2 += 1
    # Now cur != 0 mod 2; find smallest k in 0..e_tot-1 with z^(e_tot - k) * cur == 0 mod 2
    # Equivalently, multiply cur by z repeatedly until all coords are even:
    # if z^t * cur == 0 mod 2 for minimal t in 1..e_tot, then v_z(cur) = e_tot - t!
    # Wait: check! Since v_z(2) = e_tot and 0 <= v_z(cur) < e_tot,
    # v_z(z^t * cur) = t + v_z(cur) >= e_tot iff t >= e_tot - v_z(cur).
    # Note: multiplication mod 2 is completely exact for detecting divisibility by 2!
    test = cur
    for t in range(1, e_tot + 1):
        test = mul(test, z_elem)
        if all((x & 1) == 0 for x in test):
            rem = e_tot - t
            return v2 * e_tot + rem
    raise AssertionError("Element did not become divisible by 2 after e_tot steps")


def rel_eisenstein_different_exact(dim_top, mul_top, emb, z_elem, rel_poly, f0, e_top, prec_2):
    """Compute relative different exponent d = v_z(P'(z)) directly in C_top."""
    mod = 1 << prec_2
    b = len(rel_poly)
    # P(X) = X^b + sum_{k=0}^{b-1} rel_poly[k] X^k
    # P'(z) = b * z^(b-1) + sum_{k=1}^{b-1} k * rel_poly[k] * z^(k-1)
    z_pows = [(1,) + (0,) * (dim_top - 1)]
    for _ in range(b):
        z_pows.append(mul_top(z_pows[-1], z_elem))
    deriv = ring_scale(b, z_pows[b - 1], mod)
    for k in range(1, b):
        term = mul_top(ring_scale(k, emb(rel_poly[k]), mod), z_pows[k - 1])
        deriv = ring_add(deriv, term, mod)
    return uniformizer_valuation(deriv, z_elem, mul_top, dim_top, f0, e_top, prec_2)


# ---------------------------------------------------------------------------
# Engine A: Direct full ghost-lattice projection of M_j(C)^n (HQ1 / IR70)
# ---------------------------------------------------------------------------


def image_length_mod2pow(rows, height):
    """Exact 2-adic length of (span(rows) + 2^height Z^N) / (2^height Z^N)."""
    mod = 1 << height
    mask = mod - 1
    pivots = {}
    for r in rows:
        row = [x & mask for x in r]
        while True:
            best_v = height
            best_c = -1
            for c, x in enumerate(row):
                if x:
                    v = (x & -x).bit_length() - 1
                    if v < best_v:
                        best_v = v
                        best_c = c
                        if v == 0:
                            break
            if best_c == -1:
                break
            if best_c not in pivots:
                u = (row[best_c] >> best_v) & mask
                inv = pow(u, -1, mod)
                row = [(x * inv) & mask for x in row]
                pivots[best_c] = (best_v, row)
                break
            pv, prow = pivots[best_c]
            if best_v < pv:
                u = (row[best_c] >> best_v) & mask
                inv = pow(u, -1, mod)
                row = [(x * inv) & mask for x in row]
                pivots[best_c] = (best_v, row)
                factor = 1 << (pv - best_v)
                row = [(prow[i] - factor * row[i]) & mask for i in range(len(row))]
            else:
                factor = (row[best_c] >> pv) & mask
                row = [(row[i] - factor * prow[i]) & mask for i in range(len(row))]
    return sum(height - v for v, _ in pivots.values())


def compute_E_j_full_ghosts(dim, mul, chart, j):
    """Engine A: Direct projection of M_j(C)^n to prod_{i=0}^j C^m otimes O_i mod 2^j."""
    assert j in (1, 2)
    m = len(chart)
    r = len(chart[0])
    n = m + r
    mod = 1 << j
    mask = mod - 1
    basis = [tuple(int(k == b) for k in range(dim)) for b in range(dim)]
    pows = [basis]
    for _ in range(j):
        pows.append([mul(x, x) for x in pows[-1]])

    def apply_pi(s, z):
        if s < r:
            res = []
            for row_idx in range(m):
                prod = mul(chart[row_idx][s], z)
                res.extend((-x) & mask for x in prod)
            return res
        res = [0] * (m * dim)
        row_idx = s - r
        for k in range(dim):
            res[row_idx * dim + k] = z[k] & mask
        return res

    phi = (1, 1, 2)
    shifts = (0, 1, 2)

    def q_pow(h, a):
        if h == 0:
            return (0, 1)
        if h == 1:
            return (0, -1 if (a & 1) else 1)
        r4 = a & 3
        return (r4 & 1, -1 if r4 >= 2 else 1)

    full = m * dim * (1 << j)
    rows = []
    for i in range(j + 1):
        scale = 1 << (j - i)
        for q_exp in range(phi[i]):
            for s in range(n):
                for b in range(dim):
                    row = [0] * full
                    for h in range(i + 1):
                        vec = apply_pi(s, pows[i - h][b])
                        pos, sign = q_pow(h, q_exp)
                        off = (shifts[h] + pos) * m * dim
                        fac = sign * scale
                        for idx, val in enumerate(vec):
                            if val:
                                row[off + idx] = (row[off + idx] + fac * val) & mask
                    rows.append(row)
    im_len = image_length_mod2pow(rows, j)
    return m * dim * ((1 << j) - 1) - j * full + im_len


# ---------------------------------------------------------------------------
# Engine B: Exact top lattices A_1(C), A_2(C), elementary divisors, ker/im
# ---------------------------------------------------------------------------


def f2_basis(vecs):
    piv = {}
    for x in vecs:
        while x:
            bl = x.bit_length()
            if bl not in piv:
                piv[bl] = x
                break
            x ^= piv[bl]
    return list(piv.values())


def f2_rank(vecs):
    return len(f2_basis(vecs))


def get_A1_and_E1(dim, mul, chart):
    """Return (E1, F_2-basis of A_1(C)/2 C^r as bitmasks of width r*dim)."""
    m = len(chart)
    r = len(chart[0])
    basis = [tuple(int(k == b) for k in range(dim)) for b in range(dim)]
    p1 = [mul(b, b) for b in basis]
    D_mat = [
        [tuple((mul(x, x)[k] - x[k]) & 1 for k in range(dim)) for x in row]
        for row in chart
    ]
    piv = {}  # bit_length -> (img_bits, src_bits)
    ker = []
    for s in range(r):
        for b in range(dim):
            a2 = p1[b]
            img = 0
            shift = 0
            for row_idx in range(m):
                prod = mul(D_mat[row_idx][s], a2)
                for k in range(dim):
                    if prod[k] & 1:
                        img |= 1 << shift
                    shift += 1
            src = 1 << (s * dim + b)
            while img:
                bl = img.bit_length()
                if bl not in piv:
                    piv[bl] = (img, src)
                    break
                pimg, psrc = piv[bl]
                img ^= pimg
                src ^= psrc
            if not img:
                ker.append(src)
    E1 = len(piv)
    ker_basis = f2_basis(ker)
    assert len(ker_basis) == r * dim - E1
    return E1, ker_basis


def get_A2_and_E2(dim, mul, chart):
    """Return (E1, E2, A1_basis, A2_basis, E2_sub, E2_quot).

    A2_basis encodes a + b*q in (C/2)^r x (C/2)^r with bit index (q_exp*r + s)*dim + b.
    """
    m = len(chart)
    r = len(chart[0])
    n = m + r
    E1, A1_basis = get_A1_and_E1(dim, mul, chart)
    basis = [tuple(int(k == b) for k in range(dim)) for b in range(dim)]
    p1 = [mul(b, b) for b in basis]
    p2 = [mul(x, x) for x in p1]

    def apply_pi(s, z):
        if s < r:
            res = []
            for row_idx in range(m):
                prod = mul(chart[row_idx][s], z)
                res.extend((-x) & 1 for x in prod)
            return res
        res = [0] * (m * dim)
        row_idx = s - r
        for k in range(dim):
            res[row_idx * dim + k] = z[k] & 1
        return res

    cols_dim = 2 * m * dim
    num_top = 2 * r * dim
    piv = {}

    def insert_row(row, combo):
        row = [x & 3 for x in row]
        combo = [x & 3 for x in combo]
        while True:
            best_v = 2
            best_c = -1
            for c, x in enumerate(row):
                if x:
                    v = 0 if (x & 1) else 1
                    if v < best_v:
                        best_v = v
                        best_c = c
                        if v == 0:
                            break
            if best_c == -1:
                return combo
            if best_c not in piv:
                if best_v == 0 and row[best_c] == 3:
                    row = [(-x) & 3 for x in row]
                    combo = [(-x) & 3 for x in combo]
                piv[best_c] = (best_v, row, combo)
                return None
            pv, prow, pcombo = piv[best_c]
            if best_v < pv:
                if row[best_c] == 3:
                    row = [(-x) & 3 for x in row]
                    combo = [(-x) & 3 for x in combo]
                piv[best_c] = (best_v, row, combo)
                row = [(prow[i] - 2 * row[i]) & 3 for i in range(cols_dim)]
                combo = [(pcombo[i] - 2 * combo[i]) & 3 for i in range(num_top)]
            else:
                factor = (row[best_c] >> pv) & 3
                row = [(row[i] - factor * prow[i]) & 3 for i in range(cols_dim)]
                combo = [(combo[i] - factor * pcombo[i]) & 3 for i in range(num_top)]

    zero_combo = [0] * num_top
    for s in range(n):
        for b in range(dim):
            v0 = apply_pi(s, p1[b])
            v1 = apply_pi(s, basis[b])
            insert_row([(x << 1) for x in v0] + [(x << 1) for x in v1], zero_combo)
    base_len = sum(2 - v for v, _, _ in piv.values())

    ker_mod2 = []
    for s in range(r):
        for b in range(dim):
            eb, eb2, eb4 = basis[b], p1[b], p2[b]
            d0, d1 = [], []
            for row_idx in range(m):
                B_eb = mul(chart[row_idx][s], eb)
                B_eb2_sq = mul(B_eb, B_eb)
                B_eb4_sq = mul(B_eb2_sq, B_eb2_sq)
                B_times_eb2 = mul(chart[row_idx][s], eb2)
                B_times_eb4 = mul(chart[row_idx][s], eb4)
                for k in range(dim):
                    d0.append((B_eb4_sq[k] - B_times_eb4[k]) & 3)
                    d1.append((B_eb2_sq[k] - B_times_eb2[k]) & 3)
            for q_exp, vec in ((0, d0 + d1), (1, d0 + [(-x) & 3 for x in d1])):
                combo = [0] * num_top
                combo[(q_exp * r + s) * dim + b] = 1
                res = insert_row(vec, combo)
                if res is not None:
                    bits = sum(((x & 1) << i) for i, x in enumerate(res))
                    if bits:
                        ker_mod2.append(bits)

    tot_len = sum(2 - v for v, _, _ in piv.values())
    E2_minus_E1 = tot_len - base_len
    A2_basis = f2_basis(ker_mod2)
    assert len(A2_basis) == num_top - E2_minus_E1

    # Exact (1+q)-filtration split: a + b*q -> c = a - b (mod 2)
    mask_r = (1 << (r * dim)) - 1
    quot_vecs = [((v & mask_r) ^ (v >> (r * dim))) for v in A2_basis]
    dim_quot = f2_rank(quot_vecs)
    dim_sub = len(A2_basis) - dim_quot
    E2_sub = r * dim - dim_sub
    E2_quot = r * dim - dim_quot
    assert E2_sub + E2_quot == E2_minus_E1
    return E1, E1 + E2_minus_E1, A1_basis, A2_basis, E2_sub, E2_quot


def check_explicit_C1_C2_bruteforce(
    dim, mul, chart, A2_basis, include_carry=True, include_c1b=True
):
    """Independent brute-force verification of equations (C1)+(C1b)+(C2) on (C/2)^r x (C/2)^r."""
    m = len(chart)
    r = len(chart[0])
    assert r * dim <= 6  # small exhaustive check

    def bits_to_vec(bits):
        return [
            tuple((bits >> (s * dim + k)) & 1 for k in range(dim)) for s in range(r)
        ]

    def apply_B(vec):
        out = []
        for row in chart:
            acc = (0,) * dim
            for bij, vj in zip(row, vec):
                acc = ring_add(acc, mul(bij, vj), 4)
            out.append(acc)
        return out

    def sq_vec(vec):
        return [mul(x, x) for x in vec]

    def D1(vec):
        bv = apply_B(vec)
        lhs = sq_vec(bv)
        rhs = apply_B(sq_vec(vec))
        return [tuple((x - y) & 3 for x, y in zip(u, v)) for u, v in zip(lhs, rhs)]

    def D2(vec):
        bv = apply_B(vec)
        lhs = sq_vec(sq_vec(bv))
        rhs = apply_B(sq_vec(sq_vec(vec)))
        return [tuple((x - y) & 3 for x, y in zip(u, v)) for u, v in zip(lhs, rhs)]

    def flatten_mod2(vec):
        bits = 0
        pos = 0
        for elem in vec:
            for x in elem:
                if x & 1:
                    bits |= 1 << pos
                pos += 1
        return bits

    # Build im(T_C) = { (B^[2] - B) y1^[2] mod 2 }
    im_T = {0}
    for s in range(r):
        for b in range(dim):
            col = flatten_mod2(D1(bits_to_vec(1 << (s * dim + b))))
            im_T |= {v ^ col for v in im_T}

    # Test every (a, b) in (C/2)^r x (C/2)^r
    N = 1 << (r * dim)
    D1_tab = [D1(bits_to_vec(x)) for x in range(N)]
    D2_tab = [D2(bits_to_vec(x)) for x in range(N)]

    A2_set = {0}
    for v in A2_basis:
        A2_set |= {u ^ v for u in A2_set}

    accepted = set()
    for a in range(N):
        d1a = D1_tab[a]
        d2a = D2_tab[a]
        for b in range(N):
            d1b = D1_tab[b]
            # (C1): D1(a) - D1(b) == 0 mod 2
            diff1 = [
                tuple((x - y) & 3 for x, y in zip(u, v)) for u, v in zip(d1a, d1b)
            ]
            if any((x & 1) for elem in diff1 for x in elem):
                continue
            d2b = D2_tab[b]
            # (C1b): D2(a) + D2(b) == 0 mod 2
            sum2 = [
                tuple((x + y) & 3 for x, y in zip(u, v)) for u, v in zip(d2a, d2b)
            ]
            if include_c1b and any((x & 1) for elem in sum2 for x in elem):
                continue
            half_sum2 = [tuple((x >> 1) & 1 for x in elem) for elem in sum2]
            if include_carry:
                w_ab = [tuple((x >> 1) & 1 for x in elem) for elem in diff1]
                w_sq = sq_vec(w_ab)
                rhs = [
                    tuple((x + y) & 1 for x, y in zip(u, v))
                    for u, v in zip(half_sum2, w_sq)
                ]
            else:
                rhs = half_sum2
            if flatten_mod2(rhs) in im_T:
                accepted.add(a | (b << (r * dim)))
    return accepted, A2_set


# ---------------------------------------------------------------------------
# Module-level algebra helpers for C_L-module elementary divisors & (1+q)
# ---------------------------------------------------------------------------


def mul_block_vec(vec_bits, elem, mul, dim, num_blocks):
    out = 0
    for blk in range(num_blocks):
        v = tuple((vec_bits >> (blk * dim + k)) & 1 for k in range(dim))
        pv = mul(v, elem)
        for k in range(dim):
            if pv[k] & 1:
                out |= 1 << (blk * dim + k)
    return out


def embed_block_vec(vec_bits, emb, dim0, dim1, num_blocks):
    out = 0
    for blk in range(num_blocks):
        v0 = tuple((vec_bits >> (blk * dim0 + k)) & 1 for k in range(dim0))
        v1 = emb(v0)
        for k in range(dim1):
            if v1[k] & 1:
                out |= 1 << (blk * dim1 + k)
    return out


def extend_submodule_C(vecs, emb, mul1, dim0, dim1, num_blocks):
    """Extend a C_0-submodule (as F_2 bitmasks in (C_0/2)^num_blocks) to C_1."""
    basis1 = [tuple(int(k == b) for k in range(dim1)) for b in range(dim1)]
    out = []
    for v in vecs:
        ve = embed_block_vec(v, emb, dim0, dim1, num_blocks)
        for eb in basis1:
            out.append(mul_block_vec(ve, eb, mul1, dim1, num_blocks))
    return f2_basis(out)


def elementary_divisors_C(sub_vecs, full_vecs, z_elem, mul, dim, f0, num_blocks, max_k):
    """Exact C-module elementary divisors of span(full_vecs) / span(sub_vecs)."""
    r_sub = f2_rank(sub_vecs)
    assert f2_rank(sub_vecs + full_vecs) == f2_rank(full_vecs)
    dims = []
    cur = list(full_vecs)
    for _ in range(max_k + 1):
        rk = f2_rank(sub_vecs + cur) - r_sub
        assert rk % f0 == 0
        dims.append(rk // f0)
        cur = [mul_block_vec(v, z_elem, mul, dim, num_blocks) for v in cur]
    assert dims[-1] == 0, f"max_k={max_k} too small; tail dim={dims[-1]}"
    counts = [dims[k] - dims[k + 1] for k in range(len(dims) - 1)]
    edivs = [
        sum(1 for c in counts if c > idx) for idx in range(counts[0] if counts else 0)
    ]
    assert sum(edivs) == dims[0]
    return dims[0], edivs


def mul_by_1pq_mod2(vec_bits, r, dim):
    """Multiply (a + b*q) in (C/2)^r x (C/2)^r by (1 + q): (a - b) + (a + b)*q == (a^b, a^b)."""
    mask = (1 << dim) - 1
    out = 0
    for s in range(r):
        a = (vec_bits >> (s * dim)) & mask
        b = (vec_bits >> ((r + s) * dim)) & mask
        c = a ^ b
        out |= (c << (s * dim)) | (c << ((r + s) * dim))
    return out


def verify_1pq_inclusion(A1_basis, A2_basis, r, dim):
    """Verify (1+q) * A_1(C) <= A_2(C) directly on F_2 bases."""
    rA2 = f2_rank(A2_basis)
    lifted = []
    mask = (1 << dim) - 1
    for v in A1_basis:
        out = 0
        for s in range(r):
            a = (v >> (s * dim)) & mask
            out |= (a << (s * dim)) | (a << ((r + s) * dim))
        lifted.append(out)
    assert f2_rank(A2_basis + lifted) == rA2


def verify_quadratic_step(
    dim0, mul0, e0, f0, z0, dim1, mul1, emb1, z1, rel_poly, chart, prec_2=6
):
    """Verify every inequality and identity of Theorem 1 on a quadratic extension L/K."""
    r = len(chart[0])
    assert len(rel_poly) == 2
    e1 = 2 * e0

    # Exact relative different directly from P'(z_1)
    d_exact = rel_eisenstein_different_exact(
        dim1, mul1, emb1, z1, rel_poly, f0, e1, prec_2
    )
    a0, a1 = rel_poly
    assert uniformizer_valuation(a0, z0, mul0, dim0, f0, e0, prec_2) == 1
    v_a1 = uniformizer_valuation(a1, z0, mul0, dim0, f0, e0, prec_2)
    d_formula = min(2 * v_a1, 2 * e0 + 1)
    assert d_exact == d_formula
    vD = Fraction(d_exact, e1)

    E1_0, E2_0, A1_0, A2_0, sub0, quot0 = get_A2_and_E2(dim0, mul0, chart)
    ch1 = [[emb1(x) for x in row] for row in chart]
    E1_1, E2_1, A1_1, A2_1, sub1, quot1 = get_A2_and_E2(dim1, mul1, ch1)

    # Coordinate-free (1+q) A_1 <= A_2 at both levels
    verify_1pq_inclusion(A1_0, A2_0, r, dim0)
    verify_1pq_inclusion(A1_1, A2_1, r, dim1)

    # Check z^(d//2) * (1+q) * A_2(L) <= A_2(K) C_L
    A2_0_ext = extend_submodule_C(A2_0, emb1, mul1, dim0, dim1, 2 * r)
    rA2_0_ext = f2_rank(A2_0_ext)
    assert rA2_0_ext == 2 * len(A2_0)
    assert f2_rank(A2_0_ext + A2_1) == len(A2_1)

    z_half = ring_pow(mul1, dim1, z1, d_exact // 2)
    shifted_1pq = [
        mul_block_vec(mul_by_1pq_mod2(v, r, dim1), z_half, mul1, dim1, 2 * r)
        for v in A2_1
    ]
    assert f2_rank(A2_0_ext + shifted_1pq) == rA2_0_ext

    # Exact ker(alpha_2) and im(alpha_2) decomposition on C_L = C_0 + z_1 C_0
    mask0 = (1 << dim0) - 1
    im_alpha2 = []
    for v in A2_1:
        proj = 0
        for blk in range(2 * r):
            x1_bits = (v >> (blk * dim1 + dim0)) & mask0
            proj |= x1_bits << (blk * dim0)
        im_alpha2.append(proj)
    rA2_0 = len(A2_0)
    im_len_f2 = f2_rank(A2_0 + im_alpha2) - rA2_0
    assert im_len_f2 % f0 == 0
    im_len = im_len_f2 // f0

    g1_f2 = 2 * E1_0 - E1_1
    g2_f2 = 2 * (E2_0 - E1_0) - (E2_1 - E1_1)
    assert g1_f2 >= 0 and g1_f2 % f0 == 0
    assert g2_f2 >= 0 and g2_f2 % f0 == 0
    g1 = g1_f2 // f0
    g2 = g2_f2 // f0
    ker_len = g2 - im_len
    assert ker_len >= 0

    # Assert EVERY inequality of Theorem 1!
    assert g1 <= r * ((d_exact + 2) // 4), (g1, r, d_exact)
    assert ker_len <= r * (d_exact // 4), (ker_len, r, d_exact)
    assert im_len <= 2 * r * (d_exact // 2), (im_len, r, d_exact)
    assert g1 + g2 <= 3 * r * (d_exact // 2), (g1, g2, r, d_exact)

    G1 = Fraction(g1, e1)
    G2 = Fraction(g2, e1)
    Delta2 = (G1 + G2) * Fraction(1, 4)
    assert Delta2 <= Fraction(3, 8) * r * vD
    assert Delta2 < Fraction(1, 2) * r * vD or d_exact == 0
    # Also verify exact IR71 (18) comparison: Delta2 <= (3/4) r vD and G2 <= 2 r vD
    assert Delta2 <= Fraction(3, 4) * r * vD
    assert G2 <= 2 * r * vD
    # Special case d = 2: proved G2 <= r * vD
    if d_exact == 2:
        assert ker_len == 0
        assert g2 <= r * d_exact

    return {
        "d": d_exact,
        "vD": vD,
        "E0": (E1_0, E2_0),
        "E1": (E1_1, E2_1),
        "g1": g1,
        "g2": g2,
        "ker": ker_len,
        "im": im_len,
        "G1": G1,
        "G2": G2,
        "Delta2": Delta2,
        "g_sub": (2 * sub0 - sub1) // f0,
        "g_quot": (2 * quot0 - quot1) // f0,
        "A2_0_ext": A2_0_ext,
        "A2_1": A2_1,
    }


# ---------------------------------------------------------------------------
# Verification Suites
# ---------------------------------------------------------------------------


def suite_1_engine_cross_checks():
    """Cross-check Engine A (direct full M_j), Engine B (top-lattice), and (C1)/(C2) brute force."""
    checks = 0
    mod = 16

    # 1a) Benchmark cases from rounds/105/Descent.md and rounds/105/search.txt
    _, mul0 = make_poly_ring([-2, 0], mod)  # e0=2, pi0^2 = 2
    pi0 = (0, 1)
    for j_val, expected in ((1, 1), (2, 2)):
        assert compute_E_j_full_ghosts(2, mul0, [[pi0]], j_val) == expected
    E1, E2, _, A2_b, _, _ = get_A2_and_E2(2, mul0, [[pi0]])
    assert (E1, E2) == (1, 2)
    acc, ref = check_explicit_C1_C2_bruteforce(2, mul0, [[pi0]], A2_b, include_carry=True)
    assert acc == ref
    checks += 1

    # Wild quadratic L/K: z^2 + pi0*z + pi0 = 0 (e1=4, d=2)
    e1, mul1, emb1 = extend_ring(2, mul0, [pi0, pi0], mod)
    assert compute_E_j_full_ghosts(e1, mul1, [[emb1(pi0)]], 1) == 1
    assert compute_E_j_full_ghosts(e1, mul1, [[emb1(pi0)]], 2) == 3
    E1_L, E2_L, _, A2_L, _, _ = get_A2_and_E2(e1, mul1, [[emb1(pi0)]])
    assert (E1_L, E2_L) == (1, 3)
    acc, ref = check_explicit_C1_C2_bruteforce(e1, mul1, [[emb1(pi0)]], A2_L, include_carry=True)
    assert acc == ref
    checks += 1

    # 1b) Systematic cross-check over ramified e0 = 2, 3 (f0=1) and e0 = 2 (f0=2),
    # including r = 1, 2 and m = 1, 2!
    for p0 in ([-2, 0], [-2, 2], [-2, 0, 0], [-2, 2, 0]):
        e0, m0 = make_poly_ring(p0, mod)
        pi_b = tuple(int(k == 1) for k in range(e0))
        one = (1,) + (0,) * (e0 - 1)
        one_2pi = tuple((one[k] + 2 * pi_b[k]) % mod for k in range(e0))
        charts = [
            [[pi_b]],
            [[one_2pi]],
            [[pi_b], [one_2pi]],
            [[pi_b, one_2pi]],
            [[pi_b, one], [one_2pi, pi_b]],
        ]
        for ch in charts:
            e1_a = compute_E_j_full_ghosts(e0, m0, ch, 1)
            e2_a = compute_E_j_full_ghosts(e0, m0, ch, 2)
            e1_b, e2_b, _, A2_b, _, _ = get_A2_and_E2(e0, m0, ch)
            assert (e1_a, e2_a) == (e1_b, e2_b)
            if len(ch[0]) * e0 <= 6:
                acc, ref = check_explicit_C1_C2_bruteforce(e0, m0, ch, A2_b, include_carry=True)
                assert acc == ref
            checks += 1

    # f0 = 2, e0 = 2 (dim = 4) and its wild quadratic extension (dim = 8)
    dimU2, mulU2 = make_poly_ring([1, 1], mod)
    dim0, mul0_f2, _ = extend_ring(dimU2, mulU2, [(-2 % mod, 0), (0, 0)], mod)
    w = (0, 1, 0, 0)
    pi_f2 = (0, 0, 1, 0)
    for ch in ([[w]], [[pi_f2]], [[pi_f2], [w]], [[w, pi_f2]]):
        e1_a = compute_E_j_full_ghosts(dim0, mul0_f2, ch, 1)
        e2_a = compute_E_j_full_ghosts(dim0, mul0_f2, ch, 2)
        e1_b, e2_b, _, A2_b, _, _ = get_A2_and_E2(dim0, mul0_f2, ch)
        assert (e1_a, e2_a) == (e1_b, e2_b)
        if len(ch[0]) * dim0 <= 6:
            acc, ref = check_explicit_C1_C2_bruteforce(dim0, mul0_f2, ch, A2_b, include_carry=True)
            assert acc == ref
        checks += 1

    dim1, mul1_f2, emb1_f2 = extend_ring(dim0, mul0_f2, [pi_f2, pi_f2], mod)
    for ch in ([[pi_f2]], [[pi_f2], [w]]):
        ch1 = [[emb1_f2(x) for x in row] for row in ch]
        e1_a = compute_E_j_full_ghosts(dim1, mul1_f2, ch1, 1)
        e2_a = compute_E_j_full_ghosts(dim1, mul1_f2, ch1, 2)
        e1_b, e2_b, _, _, _, _ = get_A2_and_E2(dim1, mul1_f2, ch1)
        assert (e1_a, e2_a) == (e1_b, e2_b)
        checks += 1

    # 1c) Explicit r = 2 non-redundancy of (C1b) on K_0 = Q_2(w) (e0=1, f0=3, w^3+w+1=0), B = [w, w^2]
    dimU3, mulU3 = make_poly_ring([1, 1, 0], mod)
    w3 = (0, 1, 0)
    w3_sq = mulU3(w3, w3)
    w3_5 = ring_pow(mulU3, dimU3, w3, 5)
    ch_c1b = [[w3, w3_sq]]
    e1_a = compute_E_j_full_ghosts(dimU3, mulU3, ch_c1b, 1)
    e2_a = compute_E_j_full_ghosts(dimU3, mulU3, ch_c1b, 2)
    e1_b, e2_b, _, A2_c1b, _, _ = get_A2_and_E2(dimU3, mulU3, ch_c1b)
    assert (e1_a, e2_a) == (e1_b, e2_b)
    acc_full, ref_c1b = check_explicit_C1_C2_bruteforce(
        dimU3, mulU3, ch_c1b, A2_c1b, include_carry=True, include_c1b=True
    )
    acc_no_c1b, _ = check_explicit_C1_C2_bruteforce(
        dimU3, mulU3, ch_c1b, A2_c1b, include_carry=True, include_c1b=False
    )
    assert acc_full == ref_c1b
    assert ref_c1b < acc_no_c1b  # strictly larger when (C1b) is omitted
    # Direct witness vector c = (1, w^5) (a = c, b = 0): satisfies (C1) mod 2, fails (C1b) mod 2
    one3 = (1, 0, 0)
    bc = ring_add(mulU3(w3, one3), mulU3(w3_sq, w3_5), 4)
    d1_lhs = mulU3(bc, bc)
    d1_rhs = ring_add(mulU3(w3, mulU3(one3, one3)), mulU3(w3_sq, mulU3(w3_5, w3_5)), 4)
    d1_c = tuple((x - y) & 3 for x, y in zip(d1_lhs, d1_rhs))
    d2_lhs = ring_pow(mulU3, dimU3, bc, 4)
    d2_rhs = ring_add(
        mulU3(w3, ring_pow(mulU3, dimU3, one3, 4)),
        mulU3(w3_sq, ring_pow(mulU3, dimU3, w3_5, 4)),
        4,
    )
    d2_c = tuple((x - y) & 3 for x, y in zip(d2_lhs, d2_rhs))
    assert all((x & 1) == 0 for x in d1_c)  # (C1) holds mod 2
    assert any((x & 1) == 1 for x in d2_c)  # (C1b) fails mod 2
    checks += 1

    return checks


def suite_2_quadratic_step_theorem():
    """Verify Theorem 3.1 across ramified bases e0 in {2,3,4,5,6}, f0=1,2,3, all break regimes, r=1,2."""
    checks = 0
    prec_2 = 6
    mod = 1 << prec_2

    # 2a) f0 = 1, e0 in {2, 3, 4, 5, 6}, pure and non-pure Eisenstein bases,
    # all breaks v = 1..e0 and v = inf (a1 = 0, odd d = 2*e0 + 1), plus non-trivial a0 units
    for e0 in (2, 3, 4, 5, 6):
        base_polys = [[-2] + [0] * (e0 - 1), [-2, 2] + [0] * (e0 - 2)]
        for p0 in base_polys:
            _, mul0 = make_poly_ring(p0, mod)
            pi0 = tuple(int(k == 1) for k in range(e0))
            pows = [(1,) + (0,) * (e0 - 1)]
            for _ in range(e0):
                pows.append(mul0(pows[-1], pi0))
            z0 = (0,) * e0
            two = (2,) + (0,) * (e0 - 1)
            one_2pi = tuple((int(k == 0) + 2 * pi0[k]) % mod for k in range(e0))
            one_2pie = tuple((int(k == 0) + 2 * pows[e0 - 1][k]) % mod for k in range(e0))
            pi_sum = ring_add(pi0, pows[min(2, e0 - 1)], mod)

            charts = [
                [[pi0]],
                [[pows[e0 - 1]]],
                [[one_2pi]],
                [[one_2pie]],
                [[pi0], [one_2pie]],
                [[pi_sum], [pows[e0 - 1]]],
            ]
            if e0 <= 4:
                charts.append([[pi0, pows[e0 - 1]]])
                charts.append([[pi0, one_2pi], [pows[e0 - 1], pi_sum]])

            # Breaks: v = 1..e0-1, v = e0 (a1 = 2), v = inf (a1 = 0)
            rel_polys = [[pi0, pows[v]] for v in range(1, e0)]
            rel_polys.append([pi0, two])
            rel_polys.append([pi0, z0])
            # Non-trivial constant-term unit: a0 = pi0 * (1 + pi0)
            a0_alt = ring_add(pi0, pows[2 % e0] if e0 >= 3 else two, mod)
            rel_polys.append([a0_alt, pi0])

            for rp in rel_polys:
                e1, mul1, emb1 = extend_ring(e0, mul0, rp, mod)
                z1 = tuple(int(k == e0) for k in range(e1))
                for ch in charts:
                    verify_quadratic_step(
                        e0, mul0, e0, 1, pi0, e1, mul1, emb1, z1, rp, ch, prec_2
                    )
                    checks += 1

    # 2b) f0 = 2 (U_0 = Z_2[w]/(w^2+w+1)), e0 in {2, 3, 4, 5}, pure & Eisenstein bases
    dimU2, mulU2 = make_poly_ring([1, 1], mod)
    for e0 in (2, 3, 4, 5):
        for rel0 in (
            [(-2 % mod, 0)] + [(0, 0)] * (e0 - 1),
            [(-2 % mod, 0), (2, 0)] + [(0, 0)] * (e0 - 2),
        ):
            dim0, mul0, _ = extend_ring(dimU2, mulU2, rel0, mod)
            w = (0, 1) + (0,) * (dim0 - 2)
            pi0 = (0, 0, 1) + (0,) * (dim0 - 3)
            pows = [(1,) + (0,) * (dim0 - 1)]
            for _ in range(e0):
                pows.append(mul0(pows[-1], pi0))
            z0 = (0,) * dim0
            two = (2,) + (0,) * (dim0 - 1)
            one_2pie = tuple((int(k == 0) + 2 * pows[e0 - 1][k]) % mod for k in range(dim0))

            charts = [
                [[w]],
                [[pi0]],
                [[pows[e0 - 1]], [w]],
                [[pi0], [one_2pie]],
                [[ring_add(w, pi0, mod)]],
                [[w, mul0(pi0, w)]],
            ]
            rel_polys = [[pi0, pows[v]] for v in range(1, min(e0, 4))]
            rel_polys.append([pi0, mul0(w, pi0)])
            rel_polys.append([pi0, two])
            rel_polys.append([pi0, z0])

            for rp in rel_polys:
                dim1, mul1, emb1 = extend_ring(dim0, mul0, rp, mod)
                z1 = tuple(int(k == dim0) for k in range(dim1))
                for ch in charts:
                    verify_quadratic_step(
                        dim0, mul0, e0, 2, pi0, dim1, mul1, emb1, z1, rp, ch, prec_2
                    )
                    checks += 1

    # 2c) f0 = 3 (U_0 = Z_2[w]/(w^3+w+1)), e0 in {2, 3}, orbit line & hyperplane
    dimU3, mulU3 = make_poly_ring([1, 1, 0], mod)
    for e0 in (2, 3):
        rel0 = [(-2 % mod, 0, 0)] + [(0, 0, 0)] * (e0 - 1)
        dim0, mul0, _ = extend_ring(dimU3, mulU3, rel0, mod)
        w = (0, 1, 0) + (0,) * (dim0 - 3)
        w2 = mul0(w, w)
        pi0 = (0, 0, 0, 1) + (0,) * (dim0 - 4)
        two = (2,) + (0,) * (dim0 - 1)
        z0 = (0,) * dim0
        charts = [[[w], [w2]], [[w, w2]], [[w], [pi0]]]
        for rp in ([pi0, pi0], [pi0, two], [pi0, z0]):
            dim1, mul1, emb1 = extend_ring(dim0, mul0, rp, mod)
            z1 = tuple(int(k == dim0) for k in range(dim1))
            for ch in charts:
                verify_quadratic_step(
                    dim0, mul0, e0, 3, pi0, dim1, mul1, emb1, z1, rp, ch, prec_2
                )
                checks += 1

    return checks


def suite_3_depth2_wild_towers():
    """Verify Theorem 2 across depth-two relative wild towers M/L/K (e_M = 4*e_0)."""
    checks = 0
    prec_2 = 6
    mod = 1 << prec_2

    # 3a) f0 = 1, e0 in {2, 3, 4, 5, 7}, varying both breaks (v1, v2) and base Eisenstein poly
    tower_configs = [
        (2, [-2, 0], [(1, 1), (1, 2), (1, 3), (2, 1), (2, 2), (1, None), (None, 1)]),
        (2, [-2, 2], [(1, 1), (1, 2), (2, 1), (None, None)]),
        (3, [-2, 0, 0], [(1, 1), (1, 2), (1, 3), (2, 1), (2, 2), (3, 1), (1, None)]),
        (3, [-2, 2, 0], [(1, 1), (1, 2), (2, 1)]),
        (4, [-2, 0, 0, 0], [(1, 1), (1, 2), (2, 1), (2, 2), (3, 2)]),
        (5, [-2, 0, 0, 0, 0], [(1, 1), (1, 2), (1, 3), (2, 1), (2, 2), (2, 3)]),
        (7, [-2, 0, 0, 0, 0, 0, 0], [(1, 1), (1, 2), (1, 3), (2, 1), (2, 2)]),
    ]
    for e0, p0, break_pairs in tower_configs:
        _, mul0 = make_poly_ring(p0, mod)
        pi0 = tuple(int(k == 1) for k in range(e0))
        pows0 = [(1,) + (0,) * (e0 - 1)]
        for _ in range(e0):
            pows0.append(mul0(pows0[-1], pi0))
        z0 = (0,) * e0
        one_2pie = tuple((int(k == 0) + 2 * pows0[e0 - 1][k]) % mod for k in range(e0))

        charts = [[[pi0]], [[pows0[e0 - 1]]], [[pi0], [one_2pie]]]
        if e0 <= 3:
            charts.append([[pi0, pows0[e0 - 1]]])

        for v1, v2 in break_pairs:
            a1 = z0 if v1 is None else (
                (2,) + (0,) * (e0 - 1) if v1 == e0 else pows0[v1]
            )
            rp1 = [pi0, a1]
            e1, mul1, emb1 = extend_ring(e0, mul0, rp1, mod)
            z1 = tuple(int(k == e0) for k in range(e1))
            pows1 = [(1,) + (0,) * (e1 - 1)]
            for _ in range(min(e1, 6)):
                pows1.append(mul1(pows1[-1], z1))
            b1 = (0,) * e1 if v2 is None else pows1[v2]
            rp2 = [z1, b1]
            e2, mul2, emb2 = extend_ring(e1, mul1, rp2, mod)
            z2 = tuple(int(k == e1) for k in range(e2))

            # Verify exact tower law for the different!
            d1 = rel_eisenstein_different_exact(e1, mul1, emb1, z1, rp1, 1, e1, prec_2)
            d2 = rel_eisenstein_different_exact(e2, mul2, emb2, z2, rp2, 1, e2, prec_2)
            d_MK = 2 * d1 + d2
            vD_LK = Fraction(d1, e1)
            vD_ML = Fraction(d2, e2)
            vD_MK = vD_LK + vD_ML
            assert vD_MK == Fraction(d_MK, e2)

            for ch in charts:
                r = len(ch[0])
                res1 = verify_quadratic_step(
                    e0, mul0, e0, 1, pi0, e1, mul1, emb1, z1, rp1, ch, prec_2
                )
                ch1 = [[emb1(x) for x in row] for row in ch]
                res2 = verify_quadratic_step(
                    e1, mul1, e1, 1, z1, e2, mul2, emb2, z2, rp2, ch1, prec_2
                )
                # Direct composite comparison M/K
                E1_0, E2_0 = res1["E0"]
                E1_2, E2_2 = res2["E1"]
                G1_MK = Fraction(E1_0, e0) - Fraction(E1_2, e2)
                G2_MK = Fraction(E2_0 - E1_0, e0) - Fraction(E2_2 - E1_2, e2)
                D2_MK = Fraction(E2_0, 4 * e0) - Fraction(E2_2, 4 * e2)
                assert G1_MK == res1["G1"] + res2["G1"]
                assert G2_MK == res1["G2"] + res2["G2"]
                assert D2_MK == res1["Delta2"] + res2["Delta2"]
                assert D2_MK == (G1_MK + G2_MK) * Fraction(1, 4)

                # Sharp depth-2 tower bound & strict Parseval surplus
                sharp_rhs = Fraction(3 * (2 * (d1 // 2) + (d2 // 2)), 4 * e2) * r
                assert D2_MK <= sharp_rhs <= Fraction(3, 8) * r * vD_MK
                assert Fraction(1, 2) * r * vD_MK - D2_MK >= Fraction(1, 8) * r * vD_MK
                # Minimal-break tower satisfies G2(M/K) <= r * v_2(D_{M/K})
                if d1 == 2 and d2 == 2:
                    assert G2_MK <= r * vD_MK
                # Rank-1 planes have G1(M/L) == 0 after a quadratic step (e_L = 2*e0 even)
                if r == 1:
                    assert res2["G1"] == 0
                checks += 1

    # 3b) f0 = 2, e0 in {2, 3}, depth-two wild towers with mixed & rank-2 planes
    dimU2, mulU2 = make_poly_ring([1, 1], mod)
    for e0 in (2, 3):
        rel0 = [(-2 % mod, 0)] + [(0, 0)] * (e0 - 1)
        dim0, mul0, _ = extend_ring(dimU2, mulU2, rel0, mod)
        w = (0, 1) + (0,) * (dim0 - 2)
        pi0 = (0, 0, 1) + (0,) * (dim0 - 3)
        pows0 = [(1,) + (0,) * (dim0 - 1)]
        for _ in range(e0):
            pows0.append(mul0(pows0[-1], pi0))
        charts = [
            [[pows0[e0 - 1]], [w]],
            [[w, mul0(pi0, w)]],
        ]
        dim1, mul1, emb1 = extend_ring(dim0, mul0, [pi0, pi0], mod)
        z1 = tuple(int(k == dim0) for k in range(dim1))
        for b1_step in (z1, mul1(z1, z1), (0,) * dim1):
            dim2, mul2, emb2 = extend_ring(dim1, mul1, [z1, b1_step], mod)
            z2 = tuple(int(k == dim1) for k in range(dim2))
            for ch in charts:
                r = len(ch[0])
                res1 = verify_quadratic_step(
                    dim0, mul0, e0, 2, pi0, dim1, mul1, emb1, z1, [pi0, pi0], ch, prec_2
                )
                ch1 = [[emb1(x) for x in row] for row in ch]
                res2 = verify_quadratic_step(
                    dim1, mul1, 2 * e0, 2, z1, dim2, mul2, emb2, z2, [z1, b1_step], ch1, prec_2
                )
                D2_MK = res1["Delta2"] + res2["Delta2"]
                vD_MK = res1["vD"] + res2["vD"]
                assert D2_MK <= Fraction(3, 8) * r * vD_MK
                checks += 1

    return checks


def suite_4_sharpness_and_attaining_families():
    """Verify exact equality witnesses for every proved sharp bound."""
    checks = 0
    prec_2 = 6
    mod = 1 << prec_2

    # 4a) Exact attainment of Delta_2 = (3/8) r v_2(D) over ramified dyadic bases (e0 = 3, 5)
    # Family A: f0 = 2, non-unramified plane B = [[pi0^(e0-1)], [w]], d1 = 2
    dimU2, mulU2 = make_poly_ring([1, 1], mod)
    for e0 in (3, 5):
        rel0 = [(-2 % mod, 0)] + [(0, 0)] * (e0 - 1)
        dim0, mul0, _ = extend_ring(dimU2, mulU2, rel0, mod)
        w = (0, 1) + (0,) * (dim0 - 2)
        pi0 = (0, 0, 1) + (0,) * (dim0 - 3)
        pie = ring_pow(mul0, dim0, pi0, e0 - 1)
        dim1, mul1, emb1 = extend_ring(dim0, mul0, [pi0, pi0], mod)
        z1 = tuple(int(k == dim0) for k in range(dim1))
        res = verify_quadratic_step(
            dim0, mul0, e0, 2, pi0, dim1, mul1, emb1, z1, [pi0, pi0], [[pie], [w]], prec_2
        )
        assert res["G1"] == Fraction(1, 2) * res["vD"]
        assert res["G2"] == res["vD"]
        assert res["Delta2"] == Fraction(3, 8) * res["vD"]
        checks += 1

    # Direct sum r = 2 at e0 = 3 attains Delta_2 = (3/8) * 2 * v_2(D)
    rel3 = [(-2 % mod, 0), (0, 0), (0, 0)]
    dim0, mul0, _ = extend_ring(dimU2, mulU2, rel3, mod)
    w = (0, 1, 0, 0, 0, 0)
    pi0 = (0, 0, 1, 0, 0, 0)
    pi2 = mul0(pi0, pi0)
    z0 = (0,) * 6
    ch_r2 = [[pi2, z0], [w, z0], [z0, pi2], [z0, w]]
    dim1, mul1, emb1 = extend_ring(dim0, mul0, [pi0, pi0], mod)
    z1 = tuple(int(k == dim0) for k in range(dim1))
    res_r2 = verify_quadratic_step(
        dim0, mul0, 3, 2, pi0, dim1, mul1, emb1, z1, [pi0, pi0], ch_r2, prec_2
    )
    assert res_r2["Delta2"] == Fraction(3, 8) * 2 * res_r2["vD"]
    checks += 1

    # Family B: f0 = 3, orbit line B = [[w], [w^2]] at e0 = 3, d1 = 2
    dimU3, mulU3 = make_poly_ring([1, 1, 0], mod)
    dim0, mul0, _ = extend_ring(dimU3, mulU3, [(-2 % mod, 0, 0), (0, 0, 0), (0, 0, 0)], mod)
    w = (0, 1, 0, 0, 0, 0, 0, 0, 0)
    w2 = mul0(w, w)
    pi0 = (0, 0, 0, 1, 0, 0, 0, 0, 0)
    dim1, mul1, emb1 = extend_ring(dim0, mul0, [pi0, pi0], mod)
    z1 = tuple(int(k == dim0) for k in range(dim1))
    res_f3 = verify_quadratic_step(
        dim0, mul0, 3, 3, pi0, dim1, mul1, emb1, z1, [pi0, pi0], [[w], [w2]], prec_2
    )
    assert res_f3["Delta2"] == Fraction(3, 8) * res_f3["vD"]
    checks += 1

    # 4b) Simultaneous G_2 = r * v_2(D) across L/K, M/L, and composite M/K
    for e0, v1, v2 in ((5, 1, 1), (5, 1, 2), (7, 1, 1), (7, 1, 2), (7, 1, 3), (7, 2, 1)):
        _, mul0 = make_poly_ring([-2] + [0] * (e0 - 1), mod)
        pi0 = tuple(int(k == 1) for k in range(e0))
        a1 = ring_pow(mul0, e0, pi0, v1)
        e1, mul1, emb1 = extend_ring(e0, mul0, [pi0, a1], mod)
        z1 = tuple(int(k == e0) for k in range(e1))
        b1 = ring_pow(mul1, e1, z1, v2)
        e2, mul2, emb2 = extend_ring(e1, mul1, [z1, b1], mod)
        z2 = tuple(int(k == e1) for k in range(e2))
        r1 = verify_quadratic_step(e0, mul0, e0, 1, pi0, e1, mul1, emb1, z1, [pi0, a1], [[pi0]], prec_2)
        r2 = verify_quadratic_step(e1, mul1, e1, 1, z1, e2, mul2, emb2, z2, [z1, b1], [[emb1(pi0)]], prec_2)
        assert r1["G2"] == r1["vD"]
        assert r2["G2"] == r2["vD"]
        assert r1["G2"] + r2["G2"] == r1["vD"] + r2["vD"]
        checks += 1

    # 4c) Exact ker(alpha_2) = d // 4 saturation and elementary divisors [2v - v//2, v//2]
    # at e0 = 17, y = pi0, v = 1..6 (d = 2..12)
    e0 = 17
    _, mul0 = make_poly_ring([-2] + [0] * (e0 - 1), mod)
    pi0 = tuple(int(k == 1) for k in range(e0))
    for v in range(1, 7):
        a1 = ring_pow(mul0, e0, pi0, v)
        e1, mul1, emb1 = extend_ring(e0, mul0, [pi0, a1], mod)
        z1 = tuple(int(k == e0) for k in range(e1))
        res = verify_quadratic_step(e0, mul0, e0, 1, pi0, e1, mul1, emb1, z1, [pi0, a1], [[pi0]], prec_2)
        assert res["d"] == 2 * v
        assert res["g2"] == 2 * v
        assert res["ker"] == v // 2 == res["d"] // 4
        assert res["im"] == 2 * v - (v // 2)
        tot_len, edivs = elementary_divisors_C(
            res["A2_0_ext"], res["A2_1"], z1, mul1, e1, 1, 2, 2 * v + 1
        )
        expected_edivs = [2 * v] if v == 1 else [2 * v - (v // 2), v // 2]
        assert tot_len == 2 * v and edivs == expected_edivs
        checks += 1

    # 4d) Exact Stage-1 quadratic sharpness e_L * G_1 = r * ((d + 2) // 4)
    # at d = 2 (e0=2, y=pi0) and d = 4, 8 (e0=5, f0=2, r=2, B=[[w, pi0*w]])
    _, mul0_e2 = make_poly_ring([-2, 0], mod)
    pi0_e2 = (0, 1)
    e1_e2, mul1_e2, emb1_e2 = extend_ring(2, mul0_e2, [pi0_e2, pi0_e2], mod)
    r_d2 = verify_quadratic_step(2, mul0_e2, 2, 1, pi0_e2, e1_e2, mul1_e2, emb1_e2, (0, 0, 1, 0), [pi0_e2, pi0_e2], [[pi0_e2]], prec_2)
    assert r_d2["g1"] == 1 == 1 * ((2 + 2) // 4)
    checks += 1

    rel5 = [(-2 % mod, 0)] + [(0, 0)] * 4
    dim0, mul0, _ = extend_ring(dimU2, mulU2, rel5, mod)
    w = (0, 1) + (0,) * (dim0 - 2)
    pi0 = (0, 0, 1) + (0,) * (dim0 - 3)
    ch_s1 = [[w, mul0(pi0, w)]]
    for v_step in (2, 4):
        a1 = ring_pow(mul0, dim0, pi0, v_step)
        dim1, mul1, emb1 = extend_ring(dim0, mul0, [pi0, a1], mod)
        z1 = tuple(int(k == dim0) for k in range(dim1))
        res = verify_quadratic_step(dim0, mul0, 5, 2, pi0, dim1, mul1, emb1, z1, [pi0, a1], ch_s1, prec_2)
        assert res["g1"] == 2 * ((res["d"] + 2) // 4)
        assert res["g1"] < 2 * (res["d"] // 2)  # strictly halves Descent.md bound!
        checks += 1

    # 4e) Rank-2 plane achieves G1 > 0 on BOTH steps of M/L/K (e0=3, f0=2, B=[[w, pi0*w]])
    dim0, mul0, _ = extend_ring(dimU2, mulU2, rel3, mod)
    w = (0, 1, 0, 0, 0, 0)
    pi0 = (0, 0, 1, 0, 0, 0)
    ch_both = [[w, mul0(pi0, w)]]
    dim1, mul1, emb1 = extend_ring(dim0, mul0, [pi0, pi0], mod)
    z1 = tuple(int(k == dim0) for k in range(dim1))
    dim2, mul2, emb2 = extend_ring(dim1, mul1, [z1, z1], mod)
    z2 = tuple(int(k == dim1) for k in range(dim2))
    r1 = verify_quadratic_step(dim0, mul0, 3, 2, pi0, dim1, mul1, emb1, z1, [pi0, pi0], ch_both, prec_2)
    r2 = verify_quadratic_step(dim1, mul1, 6, 2, z1, dim2, mul2, emb2, z2, [z1, z1], [[emb1(w), emb1(mul0(pi0, w))]], prec_2)
    assert r1["g1"] == 1 and r2["g1"] == 1
    checks += 1

    return checks


def suite_5_counterexamples_and_nonquadratic():
    """Verify exact counterexamples to naive extrapolations + non-quadratic (b=3,4) checks."""
    checks = 0
    prec_2 = 6
    mod = 1 << prec_2

    # 5a-i) Disproof of z^(d//2) A_2(L) <= A_2(K) C_L in wild quadratic (e0=3, y=pi0, d=2)
    _, mul0 = make_poly_ring([-2, 0, 0], mod)
    pi0 = (0, 1, 0)
    e1, mul1, emb1 = extend_ring(3, mul0, [pi0, pi0], mod)
    z1 = (0, 0, 0, 1, 0, 0)
    res = verify_quadratic_step(3, mul0, 3, 1, pi0, e1, mul1, emb1, z1, [pi0, pi0], [[pi0]], prec_2)
    tot, edivs = elementary_divisors_C(res["A2_0_ext"], res["A2_1"], z1, mul1, e1, 1, 2, 4)
    assert (tot, edivs) == (2, [2]) and edivs[0] > res["d"] // 2
    assert (res["g_sub"], res["g_quot"]) == (1, 1)  # even 1+1 split: G_2^quot = (1/2) r v_2(D)
    checks += 1

    # 5a-ii) Disproof of z^(d//2) A_2(M) <= A_2(K) C_M in depth-2 wild tower (e0=3, f0=2, d_MK=6)
    dimU2, mulU2 = make_poly_ring([1, 1], mod)
    dim0, mul0, _ = extend_ring(dimU2, mulU2, [(-2 % mod, 0), (0, 0), (0, 0)], mod)
    w = (0, 1, 0, 0, 0, 0)
    pi0 = (0, 0, 1, 0, 0, 0)
    pi2 = mul0(pi0, pi0)
    ch = [[pi2], [w]]
    dim1, mul1, emb1 = extend_ring(dim0, mul0, [pi0, pi0], mod)
    z1 = tuple(int(k == dim0) for k in range(dim1))
    dim2, mul2, emb2 = extend_ring(dim1, mul1, [z1, z1], mod)
    z2 = tuple(int(k == dim1) for k in range(dim2))
    _, _, _, A2_0, _, _ = get_A2_and_E2(dim0, mul0, ch)
    _, _, _, A2_2, _, _ = get_A2_and_E2(dim2, mul2, [[emb2(emb1(pi2))], [emb2(emb1(w))]])
    A2_0_ext = extend_submodule_C(A2_0, lambda x: emb2(emb1(x)), mul2, dim0, dim2, 2)
    tot_t, edivs_t = elementary_divisors_C(A2_0_ext, A2_2, z2, mul2, dim2, 2, 2, 7)
    assert (tot_t, edivs_t) == (5, [4, 1]) and edivs_t[0] == 4 > 6 // 2
    checks += 1

    # 5a-iii) Disproof in tame cubic (e0=2, y=1+2*pi0, z^3 = pi0, d=2)
    _, mul0_e2 = make_poly_ring([-2, 0], mod)
    pi0_e2 = (0, 1)
    y_tame = (1, 2)
    e1_t, mul1_t, emb1_t = extend_ring(2, mul0_e2, [pi0_e2, (0, 0), (0, 0)], mod)
    z1_t = (0, 0, 1, 0, 0, 0)
    d_t = rel_eisenstein_different_exact(e1_t, mul1_t, emb1_t, z1_t, [pi0_e2, (0, 0), (0, 0)], 1, 6, prec_2)
    assert d_t == 2
    _, _, _, A2_0_t, sub0_t, quot0_t = get_A2_and_E2(2, mul0_e2, [[y_tame]])
    _, _, _, A2_1_t, sub1_t, quot1_t = get_A2_and_E2(e1_t, mul1_t, [[emb1_t(y_tame)]])
    A2_0_t_ext = extend_submodule_C(A2_0_t, emb1_t, mul1_t, 2, e1_t, 2)
    tot_tc, edivs_tc = elementary_divisors_C(A2_0_t_ext, A2_1_t, z1_t, mul1_t, e1_t, 1, 2, 4)
    assert (tot_tc, edivs_tc) == (2, [2]) and edivs_tc[0] == 2 > d_t // 2
    assert 3 * sub0_t - sub1_t == 0 and 3 * quot0_t - quot1_t == 2  # G_2^quot = 1 * v_2(D)
    checks += 1

    # 5b) Disproof of separate (1/2) r v_2(D) bound on G_2^sub (and wild quartic / tame checks)
    rel5 = [(-2 % mod, 0)] + [(0, 0)] * 4
    dim0, mul0, _ = extend_ring(dimU2, mulU2, rel5, mod)
    w = (0, 1) + (0,) * (dim0 - 2)
    pi0 = (0, 0, 1) + (0,) * (dim0 - 3)
    pi4 = ring_pow(mul0, dim0, pi0, 4)
    z0 = (0,) * dim0
    ch5 = [[pi4], [w]]
    E1_0, E2_0, _, A2_0_5, sub0_5, quot0_5 = get_A2_and_E2(dim0, mul0, ch5)
    for label, poly, exp_d, exp_gsub, exp_gquot, exp_edivs in (
        ("tame3_d2", [pi0, z0, z0], 2, 2, 0, [2]),
        ("wild4_d4", [pi0, pi0, z0, z0], 4, 3, 1, [3, 1]),
        ("wild4_d6", [pi0, z0, z0, pi0], 6, 3, 2, [4, 1]),
    ):
        b = len(poly)
        dim1, mul1, emb1 = extend_ring(dim0, mul0, poly, mod)
        z1 = tuple(int(k == dim0) for k in range(dim1))
        d_ex = rel_eisenstein_different_exact(dim1, mul1, emb1, z1, poly, 2, b * 5, prec_2)
        assert d_ex == exp_d
        E1_1, E2_1, _, A2_1_5, sub1_5, quot1_5 = get_A2_and_E2(dim1, mul1, [[emb1(pi4)], [emb1(w)]])
        g1 = (b * E1_0 - E1_1) // 2
        g_sub = (b * sub0_5 - sub1_5) // 2
        g_quot = (b * quot0_5 - quot1_5) // 2
        assert (g_sub, g_quot) == (exp_gsub, exp_gquot)
        if label in ("tame3_d2", "wild4_d4"):
            assert g_sub > exp_d // 2  # disproves G_2^sub <= (1/2) r v_2(D)!
        assert g_sub + g_quot <= exp_d
        assert g1 + g_sub + g_quot <= (3 * exp_d) // 2
        A2_0_5_ext = extend_submodule_C(A2_0_5, emb1, mul1, dim0, dim1, 2)
        tot_5, edivs_5 = elementary_divisors_C(A2_0_5_ext, A2_1_5, z1, mul1, dim1, 2, 2, exp_d + 1)
        assert tot_5 == exp_gsub + exp_gquot and edivs_5 == exp_edivs
        assert edivs_5[0] > exp_d // 2  # disproves z^(d//2) A_2(M) <= A_2(K) C_M!
        checks += 1

    # 5c) Additional wild quartic checks on y = pi0 at e0 = 5, 7 (b=4, d=4,6,8,10)
    for e0 in (5, 7):
        _, mul0 = make_poly_ring([-2] + [0] * (e0 - 1), mod)
        pi0 = tuple(int(k == 1) for k in range(e0))
        pi2 = mul0(pi0, pi0)
        z0 = (0,) * e0
        E1_0, E2_0, _, _, _, _ = get_A2_and_E2(e0, mul0, [[pi0]])
        for poly, exp_d in (
            ([pi0, pi0, z0, z0], 4),
            ([pi0, z0, z0, pi0], 6),
            ([pi0, pi2, z0, z0], 8),
            ([pi0, z0, z0, pi2], 10),
        ):
            e1, mul1, emb1 = extend_ring(e0, mul0, poly, mod)
            z1 = tuple(int(k == e0) for k in range(e1))
            d_ex = rel_eisenstein_different_exact(e1, mul1, emb1, z1, poly, 1, 4 * e0, prec_2)
            assert d_ex == exp_d
            E1_1, E2_1, _, _, _, _ = get_A2_and_E2(e1, mul1, [[emb1(pi0)]])
            g1 = 4 * E1_0 - E1_1
            g2 = 4 * (E2_0 - E1_0) - (E2_1 - E1_1)
            assert g1 == 0 and g2 <= exp_d and g1 + g2 <= (3 * exp_d) // 2
            checks += 1

    return checks


def suite_6_ir71a_ramified_comparison():
    """Verify exact IR71a (l=3, j=2, abs min 5/16) over e0=2 bases and M/L/K wild tower."""
    checks = 0
    prec_2 = 6
    mod = 1 << prec_2
    dimU3, mulU3 = make_poly_ring([1, 1, 0], mod)
    abs_min = Fraction(1, 4) + Fraction(1, 16)
    assert abs_min == Fraction(5, 16)

    # 6a) K_pure (pi0^2 = 2, v_2(D_{K/K0}) = 3/2) vs K_eisen (pi0^2 + 2*pi0 + 2 = 0, v_2(D) = 1)
    for bname, rel0, vD_K, expect_d2_min in (
        ("K_pure", [(-2 % mod, 0, 0), (0, 0, 0)], Fraction(3, 2), True),
        ("K_eisen", [(2, 0, 0), (2, 0, 0)], Fraction(1, 1), False),
    ):
        dim0, mul0, _ = extend_ring(dimU3, mulU3, rel0, mod)
        w = (0, 1, 0, 0, 0, 0)
        w2 = mul0(w, w)
        pi0 = (0, 0, 0, 1, 0, 0)
        two = (2, 0, 0, 0, 0, 0)
        z0 = (0,) * 6
        ch = [[w, w2]]  # IR71a l=3 orbit hyperplane (r=2, m=1)
        E1_0, E2_0, _, _, _, _ = get_A2_and_E2(dim0, mul0, ch)
        assert Fraction(E2_0, 4 * dim0) == Fraction(3, 8)
        checks += 1

        for a1, exp_d1, exp_min in (
            (pi0, 2, expect_d2_min),
            (two, 4, True),
            (z0, 5, True),
        ):
            dim1, mul1, emb1 = extend_ring(dim0, mul0, [pi0, a1], mod)
            z1 = tuple(int(k == dim0) for k in range(dim1))
            res = verify_quadratic_step(dim0, mul0, 2, 3, pi0, dim1, mul1, emb1, z1, [pi0, a1], ch, prec_2)
            assert res["d"] == exp_d1
            norm_L = Fraction(res["E1"][1], 4 * dim1)
            assert (norm_L == abs_min) == exp_min
            if exp_min:
                assert vD_K + res["vD"] >= 2  # IR71a absolute different floor k = 2
            else:
                assert vD_K + res["vD"] == Fraction(3, 2) < 2
                assert norm_L == Fraction(3, 8)  # zero gain!
            checks += 1

    # 6b) Depth-two wild tower M/L/K_eisen: delayed gain across steps
    dim0, mul0, _ = extend_ring(dimU3, mulU3, [(2, 0, 0), (2, 0, 0)], mod)
    w = (0, 1, 0, 0, 0, 0)
    w2 = mul0(w, w)
    pi0 = (0, 0, 0, 1, 0, 0)
    ch = [[w, w2]]
    dim1, mul1, emb1 = extend_ring(dim0, mul0, [pi0, pi0], mod)
    z1 = tuple(int(k == dim0) for k in range(dim1))
    z1_sq = mul1(z1, z1)
    ch1 = [[emb1(w), emb1(w2)]]
    r_LK = verify_quadratic_step(dim0, mul0, 2, 3, pi0, dim1, mul1, emb1, z1, [pi0, pi0], ch, prec_2)
    assert r_LK["Delta2"] == 0 and r_LK["vD"] == Fraction(1, 2)

    for b1, exp_d2, exp_norm, exp_min in (
        (z1, 2, Fraction(11, 32), False),
        (z1_sq, 4, Fraction(5, 16), True),
    ):
        dim2, mul2, emb2 = extend_ring(dim1, mul1, [z1, b1], mod)
        z2 = tuple(int(k == dim1) for k in range(dim2))
        r_ML = verify_quadratic_step(dim1, mul1, 4, 3, z1, dim2, mul2, emb2, z2, [z1, b1], ch1, prec_2)
        assert r_ML["d"] == exp_d2
        norm_M = Fraction(r_ML["E1"][1], 4 * dim2)
        assert norm_M == exp_norm
        assert (norm_M == abs_min) == exp_min
        vD_abs = Fraction(1, 1) + r_LK["vD"] + r_ML["vD"]
        assert (vD_abs >= 2) == exp_min
        checks += 1

    return checks


def suite_7_negative_controls():
    """Nine substantive mutated failing negative controls.

    CRITICAL discipline: ALL setup and precondition assertions sit STRICTLY
    OUTSIDE try: ... except AssertionError:. Inside try: sits ONLY the single
    exact mutated mathematical claim assertion expected to raise AssertionError.
    """
    caught = 0
    prec_2 = 6
    mod = 1 << prec_2

    # NC1: Mutate stage-2 halving claim z^(d//2) A_2(L) <= A_2(K) C_L on e0=3, y=pi0, d=2
    _, mul0 = make_poly_ring([-2, 0, 0], mod)
    pi0 = (0, 1, 0)
    e1, mul1, emb1 = extend_ring(3, mul0, [pi0, pi0], mod)
    z1 = (0, 0, 0, 1, 0, 0)
    res1 = verify_quadratic_step(3, mul0, 3, 1, pi0, e1, mul1, emb1, z1, [pi0, pi0], [[pi0]], prec_2)
    assert res1["d"] == 2
    shifted_nc1 = [mul_block_vec(v, z1, mul1, e1, 2) for v in res1["A2_1"]]
    rk_base_nc1 = f2_rank(res1["A2_0_ext"])
    rk_shift_nc1 = f2_rank(res1["A2_0_ext"] + shifted_nc1)
    try:
        assert rk_shift_nc1 == rk_base_nc1  # MUTATED CLAIM: z^1 annihilates A_2(L)/A_2(K)C_L
    except AssertionError:
        caught += 1
    else:
        raise RuntimeError("NC1 failed to trigger AssertionError")

    # NC2: Mutate ker(alpha_2) == 0 for higher break v=2 (d=4) on e0=5, B=[[pi0], [1+2*pi0^4]]
    _, mul0_5 = make_poly_ring([-2, 0, 0, 0, 0], mod)
    pi0_5 = (0, 1, 0, 0, 0)
    pi0_5_sq = mul0_5(pi0_5, pi0_5)
    pi0_5_4 = mul0_5(pi0_5_sq, pi0_5_sq)
    one_2p4 = tuple((int(k == 0) + 2 * pi0_5_4[k]) % mod for k in range(5))
    e1_5, mul1_5, emb1_5 = extend_ring(5, mul0_5, [pi0_5, pi0_5_sq], mod)
    z1_5 = tuple(int(k == 5) for k in range(10))
    res2 = verify_quadratic_step(
        5, mul0_5, 5, 1, pi0_5, e1_5, mul1_5, emb1_5, z1_5, [pi0_5, pi0_5_sq], [[pi0_5], [one_2p4]], prec_2
    )
    assert res2["d"] == 4
    ker_nc2 = res2["ker"]
    try:
        assert ker_nc2 == 0  # MUTATED CLAIM: ker(alpha_2) vanishes at v = 2
    except AssertionError:
        caught += 1
    else:
        raise RuntimeError("NC2 failed to trigger AssertionError")

    # NC3: Mutate sharp depth-2 constant 3/8 down to 1/3 on attaining family e0=3, f0=2
    dimU2, mulU2 = make_poly_ring([1, 1], mod)
    dim0_32, mul0_32, _ = extend_ring(dimU2, mulU2, [(-2 % mod, 0), (0, 0), (0, 0)], mod)
    w32 = (0, 1, 0, 0, 0, 0)
    pi0_32 = (0, 0, 1, 0, 0, 0)
    pi2_32 = mul0_32(pi0_32, pi0_32)
    dim1_32, mul1_32, emb1_32 = extend_ring(dim0_32, mul0_32, [pi0_32, pi0_32], mod)
    z1_32 = tuple(int(k == 6) for k in range(12))
    res3 = verify_quadratic_step(
        dim0_32, mul0_32, 3, 2, pi0_32, dim1_32, mul1_32, emb1_32, z1_32, [pi0_32, pi0_32], [[pi2_32], [w32]], prec_2
    )
    assert res3["Delta2"] == Fraction(3, 8) * res3["vD"]
    try:
        assert res3["Delta2"] <= Fraction(1, 3) * res3["vD"]  # MUTATED CLAIM: tighter constant 1/3
    except AssertionError:
        caught += 1
    else:
        raise RuntimeError("NC3 failed to trigger AssertionError")

    # NC4: Mutate Stage-1 quadratic bound to drop the +2 ceiling: e_L*G_1 <= r*(d//4) on e0=2, d=2
    _, mul0_2 = make_poly_ring([-2, 0], mod)
    pi0_2 = (0, 1)
    e1_2, mul1_2, emb1_2 = extend_ring(2, mul0_2, [pi0_2, pi0_2], mod)
    res4 = verify_quadratic_step(
        2, mul0_2, 2, 1, pi0_2, e1_2, mul1_2, emb1_2, (0, 0, 1, 0), [pi0_2, pi0_2], [[pi0_2]], prec_2
    )
    assert res4["d"] == 2 and res4["g1"] == 1
    try:
        assert res4["g1"] <= 1 * (res4["d"] // 4)  # MUTATED CLAIM: floor(d/4) without +2
    except AssertionError:
        caught += 1
    else:
        raise RuntimeError("NC4 failed to trigger AssertionError")

    # NC5: Mutate tower G_2 bound from 1 to 3/4 on M/L/K (e0=5, v1=v2=1, y=pi0)
    e1_51, mul1_51, emb1_51 = extend_ring(5, mul0_5, [pi0_5, pi0_5], mod)
    z1_51 = tuple(int(k == 5) for k in range(10))
    e2_51, mul2_51, emb2_51 = extend_ring(10, mul1_51, [z1_51, z1_51], mod)
    z2_51 = tuple(int(k == 10) for k in range(20))
    r5_a = verify_quadratic_step(5, mul0_5, 5, 1, pi0_5, 10, mul1_51, emb1_51, z1_51, [pi0_5, pi0_5], [[pi0_5]], prec_2)
    r5_b = verify_quadratic_step(10, mul1_51, 10, 1, z1_51, 20, mul2_51, emb2_51, z2_51, [z1_51, z1_51], [[emb1_51(pi0_5)]], prec_2)
    G2_MK_nc5 = r5_a["G2"] + r5_b["G2"]
    vD_MK_nc5 = r5_a["vD"] + r5_b["vD"]
    assert G2_MK_nc5 == vD_MK_nc5
    try:
        assert G2_MK_nc5 <= Fraction(3, 4) * vD_MK_nc5  # MUTATED CLAIM: G_2 <= (3/4) r v_2(D)
    except AssertionError:
        caught += 1
    else:
        raise RuntimeError("NC5 failed to trigger AssertionError")

    # NC6: Mutate separate G_2^quot <= (1/2) r v_2(D) on e0=17, v=6, y=pi0
    _, mul0_17 = make_poly_ring([-2] + [0] * 16, mod)
    pi0_17 = tuple(int(k == 1) for k in range(17))
    a1_17 = ring_pow(mul0_17, 17, pi0_17, 6)
    e1_17, mul1_17, emb1_17 = extend_ring(17, mul0_17, [pi0_17, a1_17], mod)
    z1_17 = tuple(int(k == 17) for k in range(34))
    res6 = verify_quadratic_step(
        17, mul0_17, 17, 1, pi0_17, e1_17, mul1_17, emb1_17, z1_17, [pi0_17, a1_17], [[pi0_17]], prec_2
    )
    assert res6["d"] == 12 and res6["g_quot"] == 9
    try:
        assert res6["g_quot"] <= res6["d"] // 2  # MUTATED CLAIM: G_2^quot <= (1/2) r v_2(D)
    except AssertionError:
        caught += 1
    else:
        raise RuntimeError("NC6 failed to trigger AssertionError")

    # NC7: Mutate IR71a ramification-index-only criterion (4 | e_L suffices over K_eisen for l=3, j=2)
    dimU3, mulU3 = make_poly_ring([1, 1, 0], mod)
    dim0_ke, mul0_ke, _ = extend_ring(dimU3, mulU3, [(2, 0, 0), (2, 0, 0)], mod)
    w_ke = (0, 1, 0, 0, 0, 0)
    w2_ke = mul0_ke(w_ke, w_ke)
    pi_ke = (0, 0, 0, 1, 0, 0)
    dim1_ke, mul1_ke, emb1_ke = extend_ring(dim0_ke, mul0_ke, [pi_ke, pi_ke], mod)
    _, E2_ke, _, _, _, _ = get_A2_and_E2(dim1_ke, mul1_ke, [[emb1_ke(w_ke), emb1_ke(w2_ke)]])
    norm_ke = Fraction(E2_ke, 4 * dim1_ke)
    assert dim1_ke == 12 and norm_ke == Fraction(3, 8)
    try:
        assert norm_ke == Fraction(5, 16)  # MUTATED CLAIM: 4 | e_L suffices for IR71a min
    except AssertionError:
        caught += 1
    else:
        raise RuntimeError("NC7 failed to trigger AssertionError")

    # NC8: Mutate depth-two congruence (C2) by omitting quadratic carry w(a,b)^[2] on e0=3, y=pi0
    _, _, _, A2_0_nc8, _, _ = get_A2_and_E2(3, mul0, [[pi0]])
    acc_with_carry, ref_nc8 = check_explicit_C1_C2_bruteforce(3, mul0, [[pi0]], A2_0_nc8, include_carry=True)
    assert acc_with_carry == ref_nc8
    acc_no_carry, _ = check_explicit_C1_C2_bruteforce(3, mul0, [[pi0]], A2_0_nc8, include_carry=False)
    try:
        assert acc_no_carry == ref_nc8  # MUTATED CLAIM: omitting carry still computes A_2(K)
    except AssertionError:
        caught += 1
    else:
        raise RuntimeError("NC8 failed to trigger AssertionError")

    # NC9: Mutate Lemma 2.1(2) by omitting (C1b) on r=2 chart K_0=Q_2(w) (e0=1, f0=3), B=[w, w^2]
    w_nc9 = (0, 1, 0)
    w2_nc9 = mulU3(w_nc9, w_nc9)
    ch_nc9 = [[w_nc9, w2_nc9]]
    _, _, _, A2_nc9, _, _ = get_A2_and_E2(dimU3, mulU3, ch_nc9)
    acc_full_nc9, ref_nc9 = check_explicit_C1_C2_bruteforce(
        dimU3, mulU3, ch_nc9, A2_nc9, include_carry=True, include_c1b=True
    )
    assert acc_full_nc9 == ref_nc9
    acc_no_c1b_nc9, _ = check_explicit_C1_C2_bruteforce(
        dimU3, mulU3, ch_nc9, A2_nc9, include_carry=True, include_c1b=False
    )
    try:
        assert acc_no_c1b_nc9 == ref_nc9  # MUTATED CLAIM: omitting (C1b) still computes A_2(K) for r=2
    except AssertionError:
        caught += 1
    else:
        raise RuntimeError("NC9 failed to trigger AssertionError")

    return caught


def main():
    c1 = suite_1_engine_cross_checks()
    c2 = suite_2_quadratic_step_theorem()
    c3 = suite_3_depth2_wild_towers()
    c4 = suite_4_sharpness_and_attaining_families()
    c5 = suite_5_counterexamples_and_nonquadratic()
    c6 = suite_6_ir71a_ramified_comparison()
    nc = suite_7_negative_controls()
    total_pos = c1 + c2 + c3 + c4 + c5 + c6
    assert nc == 9
    print(f"suite_1_engine_cross_checks={c1}")
    print(f"suite_2_quadratic_step_theorem={c2}")
    print(f"suite_3_depth2_wild_towers={c3}")
    print(f"suite_4_sharpness_and_attaining_families={c4}")
    print(f"suite_5_counterexamples_and_nonquadratic={c5}")
    print(f"suite_6_ir71a_ramified_comparison={c6}")
    print(f"total_positive_checks={total_pos}")
    print(f"negative_controls_caught={nc}")
    print("PASS: WildTower exact stdlib zero-float verification complete.")


if __name__ == "__main__":
    main()
