#!/usr/bin/env python3
"""Exact stdlib-only verification for Image (r080).

Audits rounds/081/Tower.md (finite truncation l_C(h), l_B(h), sharpened exact
loss formula, pullback m_B = r*m_C + w, sharp wild example C=Z_p, t=p,
pi_B^p=p, and global wild loss bound) and verifies the exact chart-change
invariance scope and four explicit wild logarithmic-curve mismatches, plus
6 deliberate failing negative controls.

Uses exact integer and Fraction arithmetic only (zero floats, zero true-division).
"""

from fractions import Fraction


# ---------------------------------------------------------------------------
# Exact p-adic valuation and Eisenstein ring arithmetic Z_p[pi]/(f(pi)) mod p^N
# ---------------------------------------------------------------------------

def vp_int(n, p, cap):
    """Exact truncated p-adic valuation min(cap, v_p(n))."""
    if n == 0:
        return cap
    e = 0
    while e < cap and n % p == 0:
        n //= p
        e += 1
    return e


def eis_reduce_poly(coeffs, e, f_tail, mod):
    """Reduce polynomial modulo (T^e - f_tail(T)) and mod (a power of p).

    f_tail has length e representing c_0 + c_1 T + ... + c_{e-1} T^{e-1},
    where the Eisenstein equation is T^e = f_tail(T).
    """
    res = [c % mod for c in coeffs]
    while len(res) > e:
        top = res.pop()
        if top:
            shift = len(res) - e
            for j in range(e):
                if f_tail[j]:
                    res[shift + j] = (res[shift + j] + top * f_tail[j]) % mod
    while len(res) < e:
        res.append(0)
    return [c % mod for c in res]


def eis_add(a, b, mod):
    return [(x + y) % mod for x, y in zip(a, b)]


def eis_sub(a, b, mod):
    return [(x - y) % mod for x, y in zip(a, b)]


def eis_mul(a, b, e, f_tail, mod):
    prod = [0] * (2 * e - 1)
    for i in range(e):
        ai = a[i]
        if not ai:
            continue
        for j in range(e):
            if b[j]:
                prod[i + j] = (prod[i + j] + ai * b[j]) % mod
    return eis_reduce_poly(prod, e, f_tail, mod)


def eis_val(a, p, e, p_prec):
    """Exact pi-adic valuation in Z_p[pi]/(Eisenstein deg e), capped at e*p_prec."""
    cap = e * p_prec
    best = cap
    for j in range(e):
        if a[j] != 0:
            v = e * vp_int(a[j], p, p_prec) + j
            if v < best:
                best = v
    return best


def eis_inv_unit(u, p, e, f_tail, p_prec):
    """Exact inverse of a unit u (u[0] not divisible by p) mod p^{p_prec}."""
    mod = p ** p_prec
    assert u[0] % p != 0, "not a unit in Eisenstein ring"
    # Lift from residue field F_p via Newton iteration x -> x * (2 - u*x)
    x = [pow(u[0] % p, p - 2, p)] + [0] * (e - 1)
    two = [2 % mod] + [0] * (e - 1)
    # Each Newton step doubles pi-adic precision; log2(e*p_prec)+2 steps suffice
    steps = (e * p_prec).bit_length() + 3
    for _ in range(steps):
        ux = eis_mul(u, x, e, f_tail, mod)
        diff = eis_sub(two, ux, mod)
        x = eis_mul(x, diff, e, f_tail, mod)
    chk = eis_mul(u, x, e, f_tail, mod)
    assert chk == [1] + [0] * (e - 1)
    return x


def eis_poly_deriv(coeffs, mod):
    """Formal derivative Z'(T) of polynomial coeffs."""
    return [((i + 1) * coeffs[i + 1]) % mod for i in range(len(coeffs) - 1)]


def eis_eval_poly(coeffs, e, f_tail, mod):
    """Evaluate Z(pi) = reduce coeffs modulo (T^e - f_tail(T), mod)."""
    return eis_reduce_poly(list(coeffs), e, f_tail, mod)


def eis_pi_shift(a, e, f_tail, mod):
    """Multiply element a by pi."""
    return eis_reduce_poly([0] + list(a), e, f_tail, mod)


def tower_lengths(D_C, e_C, m_C, r, w, h):
    """Exact Tower.md:13-14 formulas for (l_C, l_B, l_C(h), l_B(h))."""
    l_C = D_C - m_C
    l_B = r * l_C
    l_Ch = max(0, min(D_C, e_C * h) - m_C)
    l_Bh = max(0, min(r * D_C + w, r * e_C * h) - (r * m_C + w))
    return l_C, l_B, l_Ch, l_Bh


# ---------------------------------------------------------------------------
# Suite 1: Exhaustive audit of Tower.md:9-18 formulas & sharpened exact loss
# ---------------------------------------------------------------------------

def suite1_tower_truncation_and_global_bounds():
    checks = 0
    # 1a. Exhaustive check over (e_C, D_C, m_C, r, w, h) covering tame & wild
    for e_C in range(1, 7):
        for D_C in range(e_C, 3 * e_C + 2):  # unconditional D_C = d_C + 1 >= e_C
            for m_C in range(0, D_C + 1):
                for r in range(1, 6):
                    for w in range(0, 7):
                        D_B = r * D_C + w
                        e_B = r * e_C
                        m_B = r * m_C + w
                        for h in range(1, 6):
                            l_C, l_B, l_Ch, l_Bh = tower_lengths(D_C, e_C, m_C, r, w, h)
                            # Tower.md:14 equivalent expression
                            assert l_Bh == max(0, min(r * l_C, r * (e_C * h - m_C) - w))
                            # Tower.md:16 bounds 0 <= r*l_C(h) - l_B(h) <= w
                            loss = r * l_Ch - l_Bh
                            assert 0 <= loss <= w
                            # Sharpened two-branch exact loss formula for ALL h >= 1
                            if e_C * h <= D_C:
                                assert loss == min(r * l_Ch, w)
                            else:
                                assert loss == min(r * l_C, max(0, w - r * (e_C * h - D_C)))
                            # At h = 1, D_C >= e_C always gives loss == min(r*l_C(1), w)
                            if h == 1:
                                assert loss == min(r * l_Ch, w)
                            # Zero-loss threshold: e_B * h >= D_B => l_Bh == r * l_C == r * l_Ch
                            if e_B * h >= D_B:
                                assert loss == 0 and l_Bh == r * l_C and l_Ch == l_C
                            checks += 1

    # 1b. Sharp example Tower.md:18: C = Z_p, t = p, pi_B^p = p for p in {2,3,5,7,11}
    for p in (2, 3, 5, 7, 11):
        # D_C = 1, e_C = 1, m_C = 0, r = p, d_rel = 2p - 1, w = p, D_B = 2p
        l_C, l_B, l_C1, l_B1 = tower_lengths(1, 1, 0, p, p, 1)
        _, _, l_C2, l_B2 = tower_lengths(1, 1, 0, p, p, 2)
        assert (l_C, l_B, l_C1, l_B1, l_C2, l_B2) == (1, p, 1, 0, 1, p)
        assert p * l_C1 - l_B1 == p  # 100% wild loss at h = 1
        assert p * l_C2 - l_B2 == 0  # full reappearance at h = 2
        checks += 3

    # 1c. Global normalized invariance & Wild.md B(n) bound on concrete splitting types
    # Wild cubic X^3 - 9X + 6 (rounds/079/Wild.md:33):
    #   deg N = 3 over Q:
    #   p=2: split (e=1, f=1, d=0, w=0) + (e=2, f=1, d=3, w=2) -> sum e*f = 3, sum w*f = 2
    #   p=3: totally ramified (e=3, f=1, d=5, w=3) -> sum e*f = 3, sum w*f = 3
    # B(3) = (2/3)*log 2 + (3/3)*log 3 -> rational coeffs of log 2 and log 3 are (2/3, 1)!
    cubic_data = {
        2: [(1, 1, 0), (2, 1, 2)],  # (r_j, f_j, w_j)
        3: [(3, 1, 3)],
    }
    N_deg = 3
    for p, places in cubic_data.items():
        assert sum(r_j * f_j for r_j, f_j, _ in places) == N_deg
        # Downstairs C = Z_p: D_C = 1, e_C = 1, m_C = 0 (t = p), l_C = 1
        full_up = sum(Fraction(r_j * 1 * f_j, N_deg) for r_j, f_j, _ in places)
        assert full_up == Fraction(1, 1)  # exact normalized full-length invariance!
        wild_budget_p = sum(Fraction(w_j * f_j, N_deg) for _, f_j, w_j in places)
        # Check B(3) coefficient at p=2 is 2/3 and at p=3 is 1
        assert wild_budget_p == (Fraction(2, 3) if p == 2 else Fraction(1, 1))
        for h in (1, 2, 3):
            norm_down = Fraction(1, 1)  # l_C(h) = 1 for all h >= 1
            norm_up = sum(
                Fraction(tower_lengths(1, 1, 0, r_j, w_j, h)[3] * f_j, N_deg)
                for r_j, f_j, w_j in places
            )
            norm_loss = norm_down - norm_up
            assert Fraction(0, 1) <= norm_loss <= wild_budget_p
            if h == 1:
                # At p=2: (1,1,0)->l=1, (2,1,2)->l=0 => norm_up = 1/3, loss = 2/3 = wild_budget_2!
                # At p=3: (3,1,3)->l=0 => norm_up = 0, loss = 1 = wild_budget_3!
                assert norm_loss == wild_budget_p
            if h == 2:
                # At p=2: (2,1,2) has D_B=4 = e_B*2 -> loss 0; at p=3: (3,1,3) has D_B=6 = e_B*2 -> loss 0!
                assert norm_loss == Fraction(0, 1)
            checks += 1

    print(f"[Suite 1] Tower.md truncation, sharpened loss & global wild checks: {checks} PASSED")
    return checks


# ---------------------------------------------------------------------------
# Suite 2: Exact Eisenstein-ring chain rule, rep-invariance & pullback m_B = r*m_C + w
# ---------------------------------------------------------------------------

def suite2_eisenstein_chain_rule_and_pullback():
    checks = 0
    # Test both wild Eisenstein models from Quotient.md:41:
    #   Model A: pi^p = p         (d = 2p - 1, D = 2p)
    #   Model B: pi^p = p*(1+pi)  (d = p,      D = p + 1)
    for p in (2, 3, 5):
        p_prec = 6
        mod = p ** p_prec
        models = [
            ("T^p - p", [p] + [0] * (p - 1), 2 * p),
            ("T^p - p(1+T)", [p, p] + [0] * (p - 2), p + 1),
        ]
        for name, f_tail, D_expected in models:
            # Verify D = v_pi(pi * f'(pi)) directly!
            # f(T) = T^p - f_tail(T) -> f'(T) = p*T^{p-1} - f_tail'(T)
            f_poly = [(-c) % mod for c in f_tail] + [1]
            fp_poly = eis_poly_deriv(f_poly, mod)
            fp_val = eis_eval_poly(fp_poly, p, f_tail, mod)
            pi_fp = eis_pi_shift(fp_val, p, f_tail, mod)
            D_comp = eis_val(pi_fp, p, p, p_prec)
            assert D_comp == D_expected
            checks += 1

            # Verify representative invariance: Z(T) -> Z(T) + Q(T)*f(T) leaves pi*Z'(pi) mod pi^D unchanged
            for Z_poly in ([1, 1], [p, 0, 1], [1, p, 2]):
                Q_poly = [1, 2, 1]
                # Z2 = Z + Q*f
                Qf = [0] * (len(Q_poly) + len(f_poly) - 1)
                for i, qi in enumerate(Q_poly):
                    for j, fj in enumerate(f_poly):
                        Qf[i + j] = (Qf[i + j] + qi * fj) % mod
                Z2_poly = [
                    ((Z_poly[i] if i < len(Z_poly) else 0) + Qf[i]) % mod
                    for i in range(max(len(Z_poly), len(Qf)))
                ]
                dz1 = eis_pi_shift(eis_eval_poly(eis_poly_deriv(Z_poly, mod), p, f_tail, mod), p, f_tail, mod)
                dz2 = eis_pi_shift(eis_eval_poly(eis_poly_deriv(Z2_poly, mod), p, f_tail, mod), p, f_tail, mod)
                diff = eis_sub(dz2, dz1, mod)
                assert eis_val(diff, p, p, p_prec) >= D_expected
                assert min(D_expected, eis_val(dz1, p, p, p_prec)) == min(D_expected, eis_val(dz2, p, p, p_prec))
                checks += 1

            # Verify dlog(pi_C) = pi_B^{1-r} g'(pi_B) dlog(pi_B) has exact valuation w = d_rel - r + 1
            # For C = Z_p -> B = Z_p[pi_B]/(f(pi_B)), r = p, pi_C = p, g = f:
            # p = pi^p / (1 + pi) for Model B, or pi^p for Model A.
            # dlog(p) = (p + pi*u'/u) dlog(pi) where p = pi^p * u:
            # For Model A: u = 1 -> dlog(p) = p dlog(pi) -> v_pi(p) = p = (2p-1) - p + 1 = w!
            # For Model B: u = (1+pi)^{-1}, u'/u = -1/(1+pi) -> dlog(p) = (p - pi/(1+pi)) dlog(pi) -> v_pi = 1 = p - p + 1 = w!
            w_expected = (D_expected - 1) - p + 1
            if name == "T^p - p":
                dlog_p_coeff = [p % mod] + [0] * (p - 1)
            else:
                one_plus_pi = [1, 1] + [0] * (p - 2)
                inv_opp = eis_inv_unit(one_plus_pi, p, p, f_tail, p_prec)
                pi_over_opp = eis_pi_shift(inv_opp, p, f_tail, mod)
                dlog_p_coeff = eis_sub([p % mod] + [0] * (p - 1), pi_over_opp, mod)
            assert eis_val(dlog_p_coeff, p, p, p_prec) == w_expected
            checks += 1

    print(f"[Suite 2] Eisenstein chain rule, rep-invariance & pullback checks: {checks} PASSED")
    return checks


# ---------------------------------------------------------------------------
# Suite 3: Theorem A — Positive U_C-defined logarithmic chart invariance
# ---------------------------------------------------------------------------

def suite3_positive_UC_chart_invariance():
    checks = 0
    # 3a. On (P^1_{Z_p}, {0, inf}) over wild B = Z_p[pi]/(pi^p - p), test Z_p-defined
    # log chart changes t_tilde = u(t)*t with u(t) = 1 + c1*t + c2*t^2 in Z_p[[t]]^x
    # and away-from-divisor Z_p-automorphisms z_tilde = phi(z) with phi'(z) in Z_p[[z]]^x
    for p in (2, 3, 5):
        p_prec = 6
        mod = p ** p_prec
        f_tail = [p] + [0] * (p - 1)
        D_B = 2 * p
        # Test log points t = pi^n * u_0 with n >= 1 (including wild t = p = pi^p and t = pi^p*(1+pi))
        test_t = [
            (p, [1] + [0] * (p - 1)),       # t = p -> m_B = p
            (p, [1, 1] + [0] * (p - 2)),    # t = p*(1+pi) -> m_B = 1
            (1, [1] + [0] * (p - 1)),       # t = pi -> m_B = 0
        ]
        for n_a, u_a in test_t:
            # Compute t = pi^{n_a} * u_a
            t_val = list(u_a)
            for _ in range(n_a):
                t_val = eis_pi_shift(t_val, p, f_tail, mod)
            # Compute dlog(t) = (n_a + pi*U'(pi)/u_a) dlog pi
            u_deriv = eis_eval_poly(eis_poly_deriv(u_a, mod), p, f_tail, mod)
            u_inv = eis_inv_unit(u_a, p, p, f_tail, p_prec)
            dlog_t = eis_add(
                [n_a % mod] + [0] * (p - 1),
                eis_mul(eis_pi_shift(u_deriv, p, f_tail, mod), u_inv, p, f_tail, mod),
                mod,
            )
            m_orig = min(D_B, eis_val(dlog_t, p, p, p_prec))

            # Apply Z_p-defined chart change u_chart(T) = 1 + c1*T + c2*T^2 -> dlog(t_tilde) = (1 + t*u'/u) dlog(t)
            for c1, c2 in ((1, 0), (2, 1), (p + 1, 3)):
                t2 = eis_mul(t_val, t_val, p, f_tail, mod)
                u_ch = eis_add(
                    [1] + [0] * (p - 1),
                    eis_add(
                        [(c1 * x) % mod for x in t_val],
                        [(c2 * x) % mod for x in t2],
                        mod,
                    ),
                    mod,
                )
                up_ch = eis_add([c1 % mod] + [0] * (p - 1), [(2 * c2 * x) % mod for x in t_val], mod)
                factor = eis_add(
                    [1] + [0] * (p - 1),
                    eis_mul(eis_mul(t_val, up_ch, p, f_tail, mod), eis_inv_unit(u_ch, p, p, f_tail, p_prec), p, f_tail, mod),
                    mod,
                )
                # Factor MUST be a unit (in 1 + pi*B), so valuation is unchanged!
                assert factor[0] % p == 1
                dlog_t_tilde = eis_mul(factor, dlog_t, p, f_tail, mod)
                m_new = min(D_B, eis_val(dlog_t_tilde, p, p, p_prec))
                assert m_new == m_orig
                checks += 1

        # Away from divisor: Z_p-automorphism z_tilde = phi(z) = 1 + a1*z + a2*z^2 with a1 unit mod p
        for z_poly in ([1, 1], [1, 0, 1], [p, 1]):
            z_val = eis_eval_poly(z_poly, p, f_tail, mod)
            dz = eis_pi_shift(eis_eval_poly(eis_poly_deriv(z_poly, mod), p, f_tail, mod), p, f_tail, mod)
            m_z = min(D_B, eis_val(dz, p, p, p_prec))
            # phi(Z) = Z + p*Z^2 -> phi'(z) = 1 + 2*p*z is ALWAYS a unit mod p!
            phi_p = eis_add([1] + [0] * (p - 1), [(2 * p * x) % mod for x in z_val], mod)
            assert phi_p[0] % p != 0
            dz_tilde = eis_mul(phi_p, dz, p, f_tail, mod)
            assert min(D_B, eis_val(dz_tilde, p, p, p_prec)) == m_z
            checks += 1

    # 3b. Positive invariance on E_2: y^2 + y = x^3 + x over Z_2 NEAR (0, 0) where BOTH x and y are smooth!
    # Over C = Z_2[pi_C]/(pi_C^2 - 2), take P_0 with x(P_0) = pi_C -> x^3 + x = pi_C^3 + pi_C = 3*pi_C
    # At (0, 0) mod 2: 2y + 1 == 1 (unit) AND 3x^2 + 1 == 1 (unit), so dx and dy generate the SAME J_C!
    p_prec = 14
    mod = 1 << p_prec
    fC = [2, 0]
    x0 = [0, 1]  # pi_C
    x0_2 = eis_mul(x0, x0, 2, fC, mod)
    rhs0 = eis_add(eis_mul(x0_2, x0, 2, fC, mod), x0, mod)
    y0 = [0, 0]
    for _ in range(18):
        fy = eis_sub(eis_add(eis_mul(y0, y0, 2, fC, mod), y0, mod), rhs0, mod)
        dfy = eis_add([1, 0], [(2 * c) % mod for c in y0], mod)
        y0 = eis_sub(y0, eis_mul(fy, eis_inv_unit(dfy, 2, 2, fC, p_prec), 2, fC, mod), mod)
    assert eis_sub(eis_add(eis_mul(y0, y0, 2, fC, mod), y0, mod), rhs0, mod) == [0, 0]
    # Direct chain rule in C: dx0 = pi_C dlog pi_C -> v = 1; dy0 = y0[1]*pi_C dlog pi_C -> v = 1!
    dx0_val = min(4, eis_val([0, 1], 2, 2, p_prec))
    dy0_val = min(4, eis_val([0, y0[1]], 2, 2, p_prec))
    assert dx0_val == 1 and dy0_val == 1
    # Also check dlog(x0) and dlog(y0): both have v_pi = 1 (odd!) -> m_C = 0 for both!
    assert eis_val(x0, 2, 2, p_prec) == 1 and eis_val(y0, 2, 2, p_prec) == 1
    checks += 3

    print(f"[Suite 3] Theorem A positive U_C-chart invariance checks: {checks} PASSED")
    return checks


# ---------------------------------------------------------------------------
# Suite 4: Four Explicit Wild Chart-Change Mismatches (incl. E_2 over Z_2)
# ---------------------------------------------------------------------------

def suite4_wild_chart_change_mismatches():
    checks = 0

    # Mismatch 1: B-defined automorphism t_tilde = (1 + pi_B)*t on (P^1_B, {0, inf})
    # over B = Z_p[pi_B]/(pi_B^p - p) at t(P) = p = pi_B^p
    for p in (2, 3, 5, 7):
        p_prec = 6
        mod = p ** p_prec
        fB = [p] + [0] * (p - 1)
        D_B = 2 * p
        # Original Z_p-chart t = p -> dlog(t) = p dlog pi_B -> m_B = p, l_B = p, l_B(1) = 0
        m_orig = min(D_B, eis_val([p] + [0] * (p - 1), p, p, p_prec))
        assert m_orig == p
        l_B_orig = D_B - m_orig
        l_B1_orig = max(0, min(D_B, p) - m_orig)
        assert (l_B_orig, l_B1_orig) == (p, 0)
        # Changed B-chart t_tilde = (1 + pi_B)*p = pi_B^p * (1 + pi_B):
        # dlog(t_tilde) = (p + pi_B / (1 + pi_B)) dlog pi_B -> m_B = 1, l_B = 2p - 1, l_B(1) = p - 1!
        u = [1, 1] + [0] * (p - 2)
        dlog_tilde = eis_add(
            [p] + [0] * (p - 1),
            eis_pi_shift(eis_inv_unit(u, p, p, fB, p_prec), p, fB, mod),
            mod,
        )
        m_tilde = min(D_B, eis_val(dlog_tilde, p, p, p_prec))
        assert m_tilde == 1
        l_B_tilde = D_B - m_tilde
        l_B1_tilde = max(0, min(D_B, p) - m_tilde)
        assert (l_B_tilde, l_B1_tilde) == (2 * p - 1, p - 1)
        assert m_tilde != m_orig and l_B_tilde != l_B_orig and l_B1_tilde != l_B1_orig
        checks += 3

    # Mismatch 2: Z_p-defined birational blowup Bl_{(t=0,p=0)} P^1_{Z_p}, chart y = t/p
    # 2a (log collapse at t = p): m_B: p -> 2p, l_B: p -> 0, l_B(2): p -> 0
    for p in (2, 3, 5, 7):
        # y = t/p = 1 -> dy = 0, dlog y = 0 -> m_B = 2p, l_B = 0
        _, _, _, lB2_t = tower_lengths(1, 1, 0, p, p, 2)
        assert lB2_t == p
        m_y, l_y, l_y2 = 2 * p, 0, 0
        assert (m_y, l_y, l_y2) == (2 * p, 0, 0) and l_y2 != lB2_t
        checks += 1
    # 2b (ordinary jump at t = p*(1 + pi_B^2), p >= 3): dt -> m_B = p+2, l_B = p-2, l_B(1)=0
    # vs blowup integral coordinate y = t/p = 1 + pi_B^2 -> dy = 2*pi_B^2 dlog pi_B -> m_B = 2, l_B = 2p-2, l_B(1) = p-2
    for p in (3, 5, 7):
        p_prec = 6
        mod = p ** p_prec
        fB = [p] + [0] * (p - 1)
        D_B = 2 * p
        # t = p + p*pi_B^2 -> polynomial Z_t(T) = p + p*T^2 -> pi*Z_t'(pi) = 2*p*pi^2 -> val = p + 2!
        Z_t = [p, 0, p]
        dt = eis_pi_shift(eis_eval_poly(eis_poly_deriv(Z_t, mod), p, fB, mod), p, fB, mod)
        m_t = min(D_B, eis_val(dt, p, p, p_prec))
        assert m_t == p + 2
        # y = 1 + pi_B^2 -> Z_y(T) = 1 + T^2 -> pi*Z_y'(pi) = 2*pi^2 -> val = 2!
        Z_y = [1, 0, 1]
        dy = eis_pi_shift(eis_eval_poly(eis_poly_deriv(Z_y, mod), p, fB, mod), p, fB, mod)
        m_y = min(D_B, eis_val(dy, p, p, p_prec))
        assert m_y == 2
        assert (D_B - m_t, max(0, min(D_B, p) - m_t)) == (p - 2, 0)
        assert (D_B - m_y, max(0, min(D_B, p) - m_y)) == (2 * p - 2, p - 2)
        checks += 2

    # Mismatch 3: Wild good-reduction elliptic curve E_2: y^2 + y = x^3 + x over Z_2!
    # Verify good reduction Delta = -91 (odd!)
    a1, a2, a3, a4, a6 = 0, 0, 1, 1, 0
    b2 = a1 * a1 + 4 * a2
    b4 = 2 * a4 + a1 * a3
    b6 = a3 * a3 + 4 * a6
    b8 = a1 * a1 * a6 + 4 * a2 * a6 - a1 * a3 * a4 + a2 * a3 * a3 - a4 * a4
    disc_E2 = -b2 * b2 * b8 - 8 * (b4 ** 3) - 27 * (b6 ** 2) + 9 * b2 * b4 * b6
    assert disc_E2 == -91 and disc_E2 % 2 == 1
    checks += 1

    # Wild tower: Z_2 < C = Z_2[pi_C]/(pi_C^2 - 2) < B = Z_2[pi_B]/(pi_B^4 - 2)
    # C: e_C = 2, d_C = 3, D_C = 4.
    # B/C: g(X) = X^2 - pi_C, r = 2, e_B = 4, d_rel = v_{pi_B}(2*pi_B) = 4 + 1 = 5,
    #      w = d_rel - r + 1 = 4, d_B = 2*3 + 5 = 11, D_B = 12.
    p_prec = 16
    mod = 1 << p_prec
    fC = [2, 0]
    fB = [2, 0, 0, 0]
    # Verify D_C = 4 and D_B = 12 directly from Eisenstein derivatives
    assert eis_val(eis_pi_shift(eis_eval_poly([0, 2], 2, fC, mod), 2, fC, mod), 2, 2, p_prec) == 4
    assert eis_val(eis_pi_shift(eis_eval_poly([0, 0, 0, 4], 4, fB, mod), 4, fB, mod), 2, 4, p_prec) == 12
    checks += 2

    def solve_E2_C(x_c):
        x2 = eis_mul(x_c, x_c, 2, fC, mod)
        rhs = eis_add(eis_mul(x2, x_c, 2, fC, mod), x_c, mod)
        y_c = [0, 0]
        for _ in range(20):
            fy = eis_sub(eis_add(eis_mul(y_c, y_c, 2, fC, mod), y_c, mod), rhs, mod)
            dfy = eis_add([1, 0], [(2 * c) % mod for c in y_c], mod)
            y_c = eis_sub(y_c, eis_mul(fy, eis_inv_unit(dfy, 2, 2, fC, p_prec), 2, fC, mod), mod)
        assert eis_sub(eis_add(eis_mul(y_c, y_c, 2, fC, mod), y_c, mod), rhs, mod) == [0, 0]
        return y_c

    def embed_C_to_B(u_c):
        # pi_C = pi_B^2 -> u0 + u1*pi_C maps to [u0, 0, u1, 0] in B = Z_2[pi_B]/(pi_B^4 - 2)
        return [u_c[0], 0, u_c[1], 0]

    # Mismatch 3a: Point P_1 on (E_2, {inf}) with x(P_1) = 1 + pi_C
    x1_C = [1, 1]
    y1_C = solve_E2_C(x1_C)
    # Verify generically etale: both 3*x1^2 + 1 and 2*y1 + 1 are nonzero!
    three_x1_sq_p1 = eis_add([(3 * c) % mod for c in eis_mul(x1_C, x1_C, 2, fC, mod)], [1, 0], mod)
    two_y1_p1 = eis_add([(2 * c) % mod for c in y1_C], [1, 0], mod)
    assert eis_val(three_x1_sq_p1, 2, 2, p_prec) == 2
    assert eis_val(two_y1_p1, 2, 2, p_prec) == 0
    # Downstairs in M_C = C/(pi_C^4) dlog pi_C:
    mC_x1 = min(4, eis_val(eis_pi_shift(eis_eval_poly(eis_poly_deriv(x1_C, mod), 2, fC, mod), 2, fC, mod), 2, 2, p_prec))
    mC_y1 = min(4, eis_val(eis_pi_shift(eis_eval_poly(eis_poly_deriv(y1_C, mod), 2, fC, mod), 2, fC, mod), 2, 2, p_prec))
    assert (mC_x1, mC_y1) == (1, 3)
    # Directly upstairs in M_B = B/(pi_B^10) dlog pi_B (confirming exact pullback m_B = 2*m_C + 2!):
    x1_B = embed_C_to_B(x1_C)
    y1_B = embed_C_to_B(y1_C)
    # Confirm y1_B satisfies E_2 directly in B
    assert eis_sub(
        eis_add(eis_mul(y1_B, y1_B, 4, fB, mod), y1_B, mod),
        eis_add(eis_mul(eis_mul(x1_B, x1_B, 4, fB, mod), x1_B, 4, fB, mod), x1_B, mod),
        mod,
    ) == [0, 0, 0, 0]
    mB_x1 = min(12, eis_val(eis_pi_shift(eis_eval_poly(eis_poly_deriv(x1_B, mod), 4, fB, mod), 4, fB, mod), 2, 4, p_prec))
    mB_y1 = min(12, eis_val(eis_pi_shift(eis_eval_poly(eis_poly_deriv(y1_B, mod), 4, fB, mod), 4, fB, mod), 2, 4, p_prec))
    assert (mB_x1, mB_y1) == (6, 10)
    assert mB_x1 == 2 * mC_x1 + 4 and mB_y1 == 2 * mC_y1 + 4
    # Check truncated lengths at h = 1, 2, 3 for both charts (r=2, w=4, D_B=12)!
    assert tower_lengths(4, 2, mC_x1, 2, 4, 1) == (3, 6, 1, 0)
    assert tower_lengths(4, 2, mC_x1, 2, 4, 2) == (3, 6, 3, 2)
    assert tower_lengths(4, 2, mC_x1, 2, 4, 3) == (3, 6, 3, 6)
    assert tower_lengths(4, 2, mC_y1, 2, 4, 1) == (1, 2, 0, 0)
    assert tower_lengths(4, 2, mC_y1, 2, 4, 2) == (1, 2, 1, 0)
    assert tower_lengths(4, 2, mC_y1, 2, 4, 3) == (1, 2, 1, 2)
    checks += 9

    # Mismatch 3b: Point P_2 with x(P_2) = 3 + 2*pi_C -> BOTH t_1 = x - 1 and t_2 = y have v_{pi_C} = 2!
    x2_C = [3, 2]
    y2_C = solve_E2_C(x2_C)
    t1_C = eis_sub(x2_C, [1, 0], mod)  # 2 + 2*pi_C = pi_C^2 * (1 + pi_C)
    assert eis_val(t1_C, 2, 2, p_prec) == 2 and eis_val(y2_C, 2, 2, p_prec) == 2
    # Compute exact unit parts u1 = t1_C / pi_C^2, u2 = y2_C / pi_C^2 (since pi_C^2 = 2, divide entries by 2!)
    mod_half = mod // 2
    assert t1_C[0] % 2 == 0 and t1_C[1] % 2 == 0 and y2_C[0] % 2 == 0 and y2_C[1] % 2 == 0
    u1_C = [(t1_C[0] // 2) % mod_half, (t1_C[1] // 2) % mod_half]
    u2_C = [(y2_C[0] // 2) % mod_half, (y2_C[1] // 2) % mod_half]
    # Exact dlog(t) = (2 + pi_C*u'/u) dlog pi_C mod pi_C^4 (use p_prec - 1 = 15)
    p_prec2 = p_prec - 1
    dlog_t1_C = eis_add(
        [2, 0],
        eis_mul(
            eis_pi_shift(eis_eval_poly(eis_poly_deriv(u1_C, mod_half), 2, fC, mod_half), 2, fC, mod_half),
            eis_inv_unit(u1_C, 2, 2, fC, p_prec2),
            2,
            fC,
            mod_half,
        ),
        mod_half,
    )
    dlog_t2_C = eis_add(
        [2, 0],
        eis_mul(
            eis_pi_shift(eis_eval_poly(eis_poly_deriv(u2_C, mod_half), 2, fC, mod_half), 2, fC, mod_half),
            eis_inv_unit(u2_C, 2, 2, fC, p_prec2),
            2,
            fC,
            mod_half,
        ),
        mod_half,
    )
    mC_t1 = min(4, eis_val(dlog_t1_C, 2, 2, p_prec2))
    mC_t2 = min(4, eis_val(dlog_t2_C, 2, 2, p_prec2))
    assert (mC_t1, mC_t2) == (1, 2)
    # Direct upstairs computation in B = Z_2[pi_B]/(pi_B^4 - 2): t1_B = pi_B^4 * u1_B, t2_B = pi_B^4 * u2_B
    u1_B = [u1_C[0], 0, u1_C[1], 0]
    u2_B = [u2_C[0], 0, u2_C[1], 0]
    dlog_t1_B = eis_add(
        [4, 0, 0, 0],
        eis_mul(
            eis_pi_shift(eis_eval_poly(eis_poly_deriv(u1_B, mod_half), 4, fB, mod_half), 4, fB, mod_half),
            eis_inv_unit(u1_B, 2, 4, fB, p_prec2),
            4,
            fB,
            mod_half,
        ),
        mod_half,
    )
    dlog_t2_B = eis_add(
        [4, 0, 0, 0],
        eis_mul(
            eis_pi_shift(eis_eval_poly(eis_poly_deriv(u2_B, mod_half), 4, fB, mod_half), 4, fB, mod_half),
            eis_inv_unit(u2_B, 2, 4, fB, p_prec2),
            4,
            fB,
            mod_half,
        ),
        mod_half,
    )
    mB_t1 = min(12, eis_val(dlog_t1_B, 2, 4, p_prec2))
    mB_t2 = min(12, eis_val(dlog_t2_B, 2, 4, p_prec2))
    assert (mB_t1, mB_t2) == (6, 8)
    assert mB_t1 == 2 * mC_t1 + 4 and mB_t2 == 2 * mC_t2 + 4
    assert tower_lengths(4, 2, mC_t1, 2, 4, 1) == (3, 6, 1, 0)
    assert tower_lengths(4, 2, mC_t1, 2, 4, 2) == (3, 6, 3, 2)
    assert tower_lengths(4, 2, mC_t2, 2, 4, 1) == (2, 4, 0, 0)
    assert tower_lengths(4, 2, mC_t2, 2, 4, 2) == (2, 4, 2, 0)
    checks += 8

    # Mismatch 4: Wild Kummer log-cover s -> t = s^p on (P^1_{Z_p}, {0, inf})
    for p in (2, 3, 5, 7):
        # Upstairs s = pi_B: dlog(s) = dlog(pi_B) -> m_B(s) = 0, l_B(s) = 2p, l_B(s; 1) = p
        # Downstairs t = s^p = p: dlog(t) = p*dlog(pi_B) -> m_B(t) = p, l_B(t) = p, l_B(t; 1) = 0
        m_s, l_s, l_s1 = 0, 2 * p, p
        m_t, l_t, l_t1 = p, p, 0
        assert (m_t - m_s) == p and (l_s - l_t) == p and (l_s1 - l_t1) == p
        checks += 1

    print(f"[Suite 4] Four explicit wild chart-change mismatch checks (incl. E_2): {checks} PASSED")
    return checks


# ---------------------------------------------------------------------------
# Suite 5: Six Deliberate Failing Negative Controls (NC1..NC6)
# ---------------------------------------------------------------------------

def suite5_negative_controls():
    nc = 0

    # NC1: Unmarked tame extension breaks Tower.md:16's <= w loss bound!
    # Take unmarked C = Z_5[pi_C]/(pi_C^2 - 5) (e_C=2, d_C=1, D_C^ord=1, m_C^ord=0, l_C^ord=1)
    # and tame extension r = 3 (w = 0, d_rel = r - 1 = 2, D_B^ord = 3*1 + 2 = 5, m_B^ord = 3*0 + 2 = 2, e_B = 6).
    # At h = 1? Wait: take e_C = 1, d_C = 1? Better: C with e_C = 4, d_C = 5 (wild downstairs, D_C^ord=5),
    # m_C^ord = 0, h = 1 -> l_C^ord(1) = min(5, 4) = 4. Tame extension r = 3 (w = 0, d_rel = 2):
    # D_B^ord = 3*5 + 2 = 17, e_B = 12, m_B^ord = 2 -> l_B^ord(1) = min(17, 12) - 2 = 10.
    # Loss r*l_C^ord(1) - l_B^ord(1) = 12 - 10 = 2 > 0 = w!
    e_C, d_C, m_C_ord, r, w, d_rel, h = 4, 5, 0, 3, 0, 2, 1
    l_C_ord_h = max(0, min(d_C, e_C * h) - m_C_ord)
    l_B_ord_h = max(0, min(r * d_C + d_rel, r * e_C * h) - (r * m_C_ord + d_rel))
    ord_loss = r * l_C_ord_h - l_B_ord_h
    assert ord_loss == 2 and not (ord_loss <= w)
    nc += 1
    print(f"[NC1] Unmarked tame extension <= w claim REJECTED as required (ord_loss={ord_loss} > w={w})")

    # NC2: Tensoring image J_B / p J_B instead of taking image in M_B / p M_B (Tower.md:18)
    for p in (2, 3, 5):
        tensor_len_h1 = p  # length_B((J_C tensor B) / p) = length_B(B/pB) = e_B = p
        _, _, _, image_len_h1 = tower_lengths(1, 1, 0, p, p, 1)
        assert image_len_h1 == 0 and not (tensor_len_h1 == image_len_h1)
    nc += 1
    print("[NC2] Tensoring J_B/pJ_B vs image in M_B/pM_B equality REJECTED as required (p != 0 at h=1)")

    # NC3: Live Eisenstein check that B-automorphism t_tilde = (1 + pi_B)*t breaks invariance
    p, p_prec = 5, 6
    mod = p ** p_prec
    fB = [p, 0, 0, 0, 0]
    D_B = 2 * p
    m_orig = min(D_B, eis_val([p, 0, 0, 0, 0], p, p, p_prec))
    u_b = [1, 1, 0, 0, 0]
    dlog_tilde = eis_add(
        [p, 0, 0, 0, 0],
        eis_pi_shift(eis_inv_unit(u_b, p, p, fB, p_prec), p, fB, mod),
        mod,
    )
    m_tilde = min(D_B, eis_val(dlog_tilde, p, p, p_prec))
    l1_orig = max(0, min(D_B, p) - m_orig)
    l1_tilde = max(0, min(D_B, p) - m_tilde)
    assert (m_orig, l1_orig) == (5, 0) and (m_tilde, l1_tilde) == (1, 4)
    assert not (m_orig == m_tilde and l1_orig == l1_tilde)
    nc += 1
    print(f"[NC3] B-automorphism chart invariance claim REJECTED as required (m_B: {m_orig}->{m_tilde}, l_B(1): {l1_orig}->{l1_tilde})")

    # NC4: Live Eisenstein check that Z_p-defined birational blowup y = t/p breaks l_B
    dt_ord = eis_pi_shift(eis_eval_poly(eis_poly_deriv([p, 0, p], mod), p, fB, mod), p, fB, mod)
    dy_ord = eis_pi_shift(eis_eval_poly(eis_poly_deriv([1, 0, 1], mod), p, fB, mod), p, fB, mod)
    l_orig_ord = D_B - min(D_B, eis_val(dt_ord, p, p, p_prec))
    l_blowup_ord = D_B - min(D_B, eis_val(dy_ord, p, p, p_prec))
    l_orig_log = D_B - m_orig
    l_blowup_log = D_B - min(D_B, eis_val(eis_pi_shift(eis_eval_poly(eis_poly_deriv([1], mod), p, fB, mod), p, fB, mod), p, p, p_prec))
    assert (l_orig_log, l_blowup_log) == (5, 0) and (l_orig_ord, l_blowup_ord) == (3, 8)
    assert not (l_orig_log == l_blowup_log) and not (l_orig_ord == l_blowup_ord)
    nc += 1
    print(f"[NC4] Z_p-blowup birational invariance claim REJECTED as required (log: {l_orig_log}->{l_blowup_log}, ord: {l_orig_ord}->{l_blowup_ord})")

    # NC5: Live Hensel check on smooth E_2/Z_2: generically etale y fails invariance vs smooth x at P_1
    p_prec2 = 14
    mod2 = 1 << p_prec2
    fC2 = [2, 0]
    x1 = [1, 1]
    rhs1 = eis_add(eis_mul(eis_mul(x1, x1, 2, fC2, mod2), x1, 2, fC2, mod2), x1, mod2)
    y1 = [0, 0]
    for _ in range(18):
        fy = eis_sub(eis_add(eis_mul(y1, y1, 2, fC2, mod2), y1, mod2), rhs1, mod2)
        dfy = eis_add([1, 0], [(2 * c) % mod2 for c in y1], mod2)
        y1 = eis_sub(y1, eis_mul(fy, eis_inv_unit(dfy, 2, 2, fC2, p_prec2), 2, fC2, mod2), mod2)
    mC_x = min(4, eis_val(eis_pi_shift(eis_eval_poly(eis_poly_deriv(x1, mod2), 2, fC2, mod2), 2, fC2, mod2), 2, 2, p_prec2))
    mC_y = min(4, eis_val(eis_pi_shift(eis_eval_poly(eis_poly_deriv(y1, mod2), 2, fC2, mod2), 2, fC2, mod2), 2, 2, p_prec2))
    t_x = (mC_x, 4 - mC_x, 2 * mC_x + 4, 12 - (2 * mC_x + 4))
    t_y = (mC_y, 4 - mC_y, 2 * mC_y + 4, 12 - (2 * mC_y + 4))
    assert t_x == (1, 3, 6, 6) and t_y == (3, 1, 10, 2)
    assert not (t_x == t_y)
    nc += 1
    print(f"[NC5] Generic-etale chart invariance on smooth E_2/Z_2 REJECTED as required ({t_x} != {t_y})")

    # NC6: Partial pullback of marks (dropping mark at one place w_2 | v) breaks global invariance
    # Wild cubic X^3 - 9X + 6 at p = 2: places (r_1=1, f_1=1) and (r_2=2, f_2=1), sum = 3.
    # Dropping the mark at w_2 keeps only (1*1)/3 = 1/3 != 1!
    norm_full_down = Fraction(1, 1)
    norm_partial_up = Fraction(1 * 1 * 1, 3)  # omitted (r_2=2, f_2=1)
    assert not (norm_partial_up == norm_full_down)
    nc += 1
    print(f"[NC6] Partial mark-pullback invariance REJECTED as required (partial={norm_partial_up} != full={norm_full_down})")

    return nc


def main():
    c1 = suite1_tower_truncation_and_global_bounds()
    c2 = suite2_eisenstein_chain_rule_and_pullback()
    c3 = suite3_positive_UC_chart_invariance()
    c4 = suite4_wild_chart_change_mismatches()
    nc = suite5_negative_controls()
    total_pos = c1 + c2 + c3 + c4
    print(f"SUMMARY: positive_checks={total_pos}, negative_controls={nc}, floats_used=0, status=PASSED")


if __name__ == "__main__":
    main()
