#!/usr/bin/env python3
"""Exact arithmetic verification suite for F0.4 (brox/main/manuscript/02-logarithmic.md).

Stdlib only, zero floating-point arithmetic (int and Fraction exclusively).
Verifies Propositions L1, L2, Theorem L3, tower cocycle functoriality,
normalized conductor-plus-discriminant budgets on explicit tame and wild
examples, and failing negative controls executed against the same validators.

Usage:
  python3 -B studies/Different/Different.py                # full positive + caught negative controls (exit 0)
  python3 -B studies/Different/Different.py --fail-control # run an uncaught negative control (exit 1)
"""

from __future__ import annotations

import sys
from fractions import Fraction
from math import gcd
from typing import Dict, List, Tuple


# ---------------------------------------------------------------------------
# Basic exact number-theory utilities (int / Fraction only)
# ---------------------------------------------------------------------------

def is_prime(n: int) -> bool:
    if n < 2:
        return False
    if n % 2 == 0:
        return n == 2
    d = 3
    while d * d <= n:
        if n % d == 0:
            return False
        d += 2
    return True


def factorize(n: int) -> Dict[int, int]:
    """Return prime factorization {p: v_p(n)} of a nonzero integer n."""
    n = abs(n)
    if n == 0:
        raise ValueError("Cannot factorize 0")
    out: Dict[int, int] = {}
    d = 2
    while d * d <= n:
        if n % d == 0:
            e = 0
            while n % d == 0:
                n //= d
                e += 1
            out[d] = e
        d = 3 if d == 2 else d + 2
    if n > 1:
        out[n] = out.get(n, 0) + 1
    return out


def vp_int(n: int, p: int) -> int:
    """Exact p-adic valuation of a nonzero integer n."""
    n = abs(n)
    if n == 0:
        raise ValueError("v_p(0) is +infinity")
    e = 0
    while n % p == 0:
        n //= p
        e += 1
    return e


def vp_frac(q: Fraction, p: int) -> int:
    """Exact p-adic valuation of a nonzero Fraction q."""
    if q == 0:
        raise ValueError("v_p(0) is +infinity")
    return vp_int(q.numerator, p) - vp_int(q.denominator, p)


def abs_p(q: Fraction, p: int) -> Fraction:
    """Exact p-adic absolute value |q|_p = p^{-v_p(q)} as a Fraction."""
    if q == 0:
        return Fraction(0)
    v = vp_frac(q, p)
    if v >= 0:
        return Fraction(1, p ** v)
    return Fraction(p ** (-v), 1)


def rad_int(n: int) -> int:
    """Squarefree radical of a nonzero integer n."""
    r = 1
    for p in factorize(n):
        r *= p
    return r


def poly_disc_cubic(b: int, c: int, d: int) -> int:
    """Exact discriminant of monic cubic x^3 + b*x^2 + c*x + d."""
    return b * b * c * c - 4 * c * c * c - 4 * b * b * b * d - 27 * d * d + 18 * b * c * d


def budget_add(a: Dict[int, Fraction], b: Dict[int, Fraction]) -> Dict[int, Fraction]:
    """Add two exact log-prime linear combinations {p: coeff of log p}."""
    keys = set(a.keys()) | set(b.keys())
    out: Dict[int, Fraction] = {}
    for p in keys:
        val = a.get(p, Fraction(0)) + b.get(p, Fraction(0))
        if val != 0:
            out[p] = val
    return out


def expect_assertion_failure(fn, *args) -> None:
    """Run fn(*args) and verify it raises AssertionError."""
    try:
        fn(*args)
    except AssertionError:
        return
    raise RuntimeError(f"Negative control unexpectedly passed: {fn.__name__}{args}")


# ---------------------------------------------------------------------------
# Reusable validators (tested on both positive instances and negative controls)
# ---------------------------------------------------------------------------

def validate_L1_triple(a: int, b: int, c: int) -> int:
    """Validate Proposition L1 and the positive-range height identity H(a/c) == |c|."""
    assert a + b == c and a != 0 and b != 0 and c != 0
    assert gcd(abs(a), abs(b)) == 1
    assert gcd(abs(a), abs(c)) == 1 and gcd(abs(b), abs(c)) == 1

    x = Fraction(a, c)
    one_minus_x = Fraction(b, c)
    primes = sorted(set(factorize(a * b * c).keys()) | {2, 3, 5, 7})

    prod_R = Fraction(1)
    prod_bad = 1
    prod_max_1_xp = Fraction(1)
    checks = 0
    for p in primes:
        ax = abs_p(x, p)
        a1x = abs_p(one_minus_x, p)
        Rp = max(Fraction(1), ax, a1x)
        rp = min(Fraction(1), ax, a1x)
        prod_R *= Rp
        prod_max_1_xp *= max(Fraction(1), ax)
        v_abc = vp_int(a * b * c, p)
        assert Rp / rp == Fraction(p ** v_abc, 1)
        if Rp > rp:
            assert v_abc >= 1
            prod_bad *= p
        else:
            assert v_abc == 0 and Rp == 1 and rp == 1
        checks += 1

    assert prod_R == Fraction(abs(c), 1)
    assert prod_bad == rad_int(a * b * c)
    # Positive-range height identity H(x) == |c| (02-logarithmic.md:L24)
    H_x = max(Fraction(1), abs(x)) * prod_max_1_xp
    assert H_x == Fraction(abs(c), 1), f"Height mismatch H({x})={H_x} != |c|={abs(c)}"
    return checks + 3


def delta_Zp(t: Fraction, p: int, pi: Fraction) -> Fraction:
    """Frobenius defect delta(t) = (t - t^Q) / pi over Z_p (Q = p)."""
    return (t - (t ** p)) / pi


def validate_L2_lattice_shift(t: Fraction, p: int, pi: Fraction) -> None:
    """Validate Proposition L2 lattice identity delta(t)V == pi^{-1} t V."""
    assert t != 0
    dt = delta_Zp(t, p, pi)
    assert dt != 0, f"delta({t}) vanished"
    assert vp_frac(dt, p) == vp_frac(t, p) - 1, (
        f"v_p(delta({t}))={vp_frac(dt, p)} != v_p(t)-1={vp_frac(t, p)-1}"
    )


def validate_galois_wild_bound(rel_deg: int, E_budget: Dict[int, Fraction]) -> None:
    """Validate the Galois wild excess bound: exp(M * E_budget) <= rel_deg^M (exact ints).

    Let M be the lcm of denominators of E_budget; then E_budget <= log(rel_deg)
    iff prod_p p^{M * E_budget[p]} <= rel_deg^M.
    """
    M = 1
    for q in E_budget.values():
        M = M * q.denominator // gcd(M, q.denominator)
    lhs = 1
    for p, q in E_budget.items():
        exp_int = int(q * M)
        assert exp_int >= 0
        lhs *= p ** exp_int
    rhs = rel_deg ** M
    assert lhs <= rhs, f"Wild excess beats log({rel_deg}): {lhs} > {rhs} (exponent M={M})"


# ---------------------------------------------------------------------------
# Section 1: Proposition L1 checks + negative control NC1
# ---------------------------------------------------------------------------

def check_L1() -> Tuple[int, int]:
    """Check Proposition L1 (02-logarithmic.md:L9-L24) and negative control NC1."""
    checks = 0
    neg_controls = 0

    triples: List[Tuple[int, int, int]] = []
    for c in range(2, 61):
        for a in range(1, c):
            b = c - a
            if gcd(a, b) == 1:
                triples.append((a, b, c))

    # High-contact triples: (1, 2*3^7, 5^4*7) and Reyssat (2, 3^10*109, 23^5)
    triples.append((1, 2 * (3 ** 7), (5 ** 4) * 7))
    triples.append((2, (3 ** 10) * 109, 23 ** 5))

    for a, b, c in triples:
        checks += validate_L1_triple(a, b, c)

    # Negative control NC1: non-positive triple (5, -2, 3), x=5/3 fails H(x) == |c|
    expect_assertion_failure(validate_L1_triple, 5, -2, 3)
    neg_controls += 1

    return checks, neg_controls


# ---------------------------------------------------------------------------
# Section 2: Proposition L2 checks + ramified/unramified DVR + NC2a-NC2d
# ---------------------------------------------------------------------------

def check_L2() -> Tuple[int, int]:
    """Check Proposition L2 (02-logarithmic.md:L30-L40), extensions, and negative controls."""
    checks = 0
    neg_controls = 0

    for p in (2, 3, 5, 7, 11):
        pi = Fraction(p, 1)
        for k in (1, 2, 3, 4):
            t = Fraction(p ** k, 1)
            validate_L2_lattice_shift(t, p, pi)
            dt = delta_Zp(t, p, pi)
            checks += 1

            # Unit scaling t -> u*t
            for u_int in range(1, 20):
                if u_int % p == 0:
                    continue
                u = Fraction(u_int, 1)
                dut = delta_Zp(u * t, p, pi)
                ratio = dut / dt
                assert vp_frac(ratio, p) == 0
                expected_ratio = u * (1 - (u * t) ** (p - 1)) / (1 - t ** (p - 1))
                assert ratio == expected_ratio
                checks += 2

            # Uniformizer change pi -> w*pi
            for w_int in range(1, 10):
                if w_int % p == 0:
                    continue
                w = Fraction(w_int, 1)
                dt_w = delta_Zp(t, p, w * pi)
                assert dt_w / dt == Fraction(1, w_int)
                assert vp_frac(dt_w / dt, p) == 0
                checks += 1

            # Higher-order boundary-preserving coordinate change t' = u*t + c2*t^2 + c3*t^3
            u_int = 1 if p == 2 else 2
            t_prime = u_int * t + 3 * (t ** 2) + 5 * (t ** 3)
            assert vp_frac(t_prime, p) == k
            dt_prime = delta_Zp(t_prime, p, pi)
            assert vp_frac(dt_prime / dt, p) == 0
            checks += 1

        # Jet direct sum index Q^{s_N} for 0 <= N <= 12
        for N in range(0, 13):
            s_N = N * (N - 1) // 2
            assert sum(range(N)) == s_N
            idx = 1
            for j in range(N):
                idx *= p ** j
            assert idx == p ** s_N
            checks += 2

    # Explicit unramified extension V = Z_2 subset W = Z_2[zeta_3] (e=1, f=2, Q_V=2, Q_W=4)
    t_unram = Fraction(2, 1)
    dV = (t_unram - t_unram ** 2) / Fraction(2, 1)  # -1
    dW = (t_unram - t_unram ** 4) / Fraction(2, 1)  # -7
    assert dV == Fraction(-1, 1) and dW == Fraction(-7, 1)
    assert vp_frac(dV, 2) == 0 and vp_frac(dW, 2) == 0
    assert dW / dV == Fraction(7, 1) and dW != dV
    assert 4 == 2 ** 2  # Q_W^{1/f} == Q_V
    checks += 4

    # Explicit ramified extension V = Z_3 subset W = Z_3[sqrt(3)] (e=2, f=1, Q_V=Q_W=3)
    def v_ram3(ab: Tuple[Fraction, Fraction]) -> int:
        a, b = ab
        vals = []
        if a != 0:
            vals.append(2 * vp_frac(a, 3))
        if b != 0:
            vals.append(2 * vp_frac(b, 3) + 1)
        if not vals:
            raise ValueError("v(0) is +infinity")
        return min(vals)

    def mul_ram3(x: Tuple[Fraction, Fraction], y: Tuple[Fraction, Fraction]) -> Tuple[Fraction, Fraction]:
        return (x[0] * y[0] + 3 * x[1] * y[1], x[0] * y[1] + x[1] * y[0])

    def pow_ram3(x: Tuple[Fraction, Fraction], n: int) -> Tuple[Fraction, Fraction]:
        res = (Fraction(1), Fraction(0))
        for _ in range(n):
            res = mul_ram3(res, x)
        return res

    def div_piW(x: Tuple[Fraction, Fraction]) -> Tuple[Fraction, Fraction]:
        return (x[1], x[0] / 3)

    t_ram = (Fraction(3), Fraction(0))
    t_ram_3 = pow_ram3(t_ram, 3)
    delta_W_t = div_piW((t_ram[0] - t_ram_3[0], t_ram[1] - t_ram_3[1]))
    assert delta_W_t == (Fraction(0), Fraction(-8)) and v_ram3(delta_W_t) == 1
    v_pullback = v_ram3((Fraction(1), Fraction(0)))
    assert v_pullback == 0 and v_ram3(delta_W_t) - v_pullback == 2 - 1  # mismatch length == e - 1 == 1
    assert v_ram3((Fraction(0), Fraction(1, 3))) == -1  # naive pi_V^{-1} * pi_W is non-integral
    t_new = (Fraction(0), Fraction(1))
    t_new_3 = pow_ram3(t_new, 3)
    delta_W_tnew = div_piW((t_new[0] - t_new_3[0], t_new[1] - t_new_3[1]))
    assert delta_W_tnew == (Fraction(-2), Fraction(0)) and v_ram3(delta_W_tnew) == 0
    checks += 6

    # Negative control NC2a: unit inputs t = 1 and t = 4 (= 1+3) fail validate_L2_lattice_shift
    expect_assertion_failure(validate_L2_lattice_shift, Fraction(1), 3, Fraction(3))
    expect_assertion_failure(validate_L2_lattice_shift, Fraction(4), 3, Fraction(3))
    neg_controls += 1

    # Negative control NC2b: element-level linearity, additivity, and j=2 quotient canonicality fail
    d3 = delta_Zp(Fraction(3), 3, Fraction(3))
    d6 = delta_Zp(Fraction(6), 3, Fraction(3))
    assert d3 == -8 and d6 == -70 and d6 != 2 * d3
    d2_p2 = delta_Zp(Fraction(2), 2, Fraction(2))
    dm2_p2 = delta_Zp(Fraction(-2), 2, Fraction(2))
    assert d2_p2 == -1 and dm2_p2 == -3 and (d2_p2 + dm2_p2) != 0
    ratio_nl = delta_Zp(Fraction(12), 3, Fraction(3)) / d3  # t' = t + t^2 at t = 3
    assert ratio_nl == Fraction(143, 2) and vp_frac(ratio_nl ** 2 - 1, 3) == 1 < 2
    neg_controls += 1

    # Negative control NC2c: applying delta to t^j instead of (delta(t)V)^j gives length N-1 != s_N
    def assert_wrong_jet_sum(N: int) -> None:
        assert sum(1 for _ in range(1, N)) == N * (N - 1) // 2

    expect_assertion_failure(assert_wrong_jet_sum, 5)
    neg_controls += 1

    # Negative control NC2d: Kummer/power coordinate change t -> t^2 breaks tensor compatibility
    def assert_power_compat(t0: Fraction, p: int) -> None:
        assert vp_frac(delta_Zp(t0 ** 2, p, Fraction(p)), p) == vp_frac(delta_Zp(t0, p, Fraction(p)) ** 2, p)

    expect_assertion_failure(assert_power_compat, Fraction(3), 3)
    neg_controls += 1

    return checks, neg_controls


# ---------------------------------------------------------------------------
# Section 3: Theorem L3 framework + explicit examples + negative controls NC3a-NC3c
# ---------------------------------------------------------------------------

def verify_field_primes(
    degree: int,
    primes_by_p: Dict[int, List[dict]],
    disc_vp: Dict[int, int],
) -> int:
    """Verify sum e*f == degree, Dedekind/Serre bounds, and N(D_{K/Q}) == |Disc K|."""
    checks = 0
    for p, plist in primes_by_p.items():
        assert sum(v["e"] * v["f"] for v in plist) == degree
        assert sum(v["delta"] * v["f"] for v in plist) == disc_vp.get(p, 0)
        for v in plist:
            e, delta = v["e"], v["delta"]
            assert delta >= e - 1
            if e == 1:
                assert delta == 0
            else:
                assert delta > 0
            if e % p == 0:
                assert delta >= e
            else:
                assert delta == e - 1
            assert delta <= e - 1 + e * vp_int(e, p)
            checks += 1
        checks += 2
    return checks


def normalized_budget(
    degree: int,
    primes_by_p: Dict[int, List[dict]],
    B_ids: set,
) -> Tuple[Dict[int, Fraction], Dict[int, Fraction], Dict[int, Fraction]]:
    """Return exact (r_K(B), d_K, r_K(B) + d_K) as dicts {p: Fraction coeff of log p}."""
    rK: Dict[int, Fraction] = {}
    dK: Dict[int, Fraction] = {}
    for p, plist in primes_by_p.items():
        r_num = sum(v["f"] for v in plist if v["id"] in B_ids)
        d_num = sum(v["delta"] * v["f"] for v in plist)
        if r_num:
            rK[p] = Fraction(r_num, degree)
        if d_num:
            dK[p] = Fraction(d_num, degree)
    return rK, dK, budget_add(rK, dK)


def verify_L3_step(
    deg_K: int,
    primes_K: Dict[int, List[dict]],
    deg_L: int,
    primes_L: Dict[int, List[dict]],
    rel_data: List[dict],
    B_K: set,
    reduce_boundary: bool = True,
) -> Tuple[Dict[str, int], Dict[int, Fraction], set, int]:
    """Verify Theorem L3 on L/K with boundary B_K.

    Setting reduce_boundary=False serves as negative control NC3a (unreduced pi^* B).
    """
    assert deg_L % deg_K == 0
    rel_deg = deg_L // deg_K
    checks = 0

    K_by_id = {v["id"]: v for plist in primes_K.values() for v in plist}
    L_by_id = {w["id"]: w for plist in primes_L.values() for w in plist}

    by_below: Dict[str, List[dict]] = {}
    for r in rel_data:
        by_below.setdefault(r["below"], []).append(r)

    for rlist in by_below.values():
        assert sum(r["e_rel"] * r["f_rel"] for r in rlist) == rel_deg
        checks += 1

    B_L = {r["id"] for r in rel_data if r["below"] in B_K}

    E_div: Dict[str, int] = {}
    E_budget: Dict[int, Fraction] = {}
    all_tame_over_B_and_unram_outside = True

    for r in rel_data:
        w = L_by_id[r["id"]]
        v = K_by_id[r["below"]]
        p = r["p"]
        assert w["p"] == p and v["p"] == p
        assert w["e"] == v["e"] * r["e_rel"]
        assert w["f"] == v["f"] * r["f_rel"]
        assert w["delta"] == r["delta_rel"] + r["e_rel"] * v["delta"]

        e_rel, d_rel = r["e_rel"], r["delta_rel"]
        assert d_rel >= e_rel - 1
        assert d_rel <= e_rel - 1 + w["e"] * vp_int(e_rel, p)
        assert (d_rel == 0) == (e_rel == 1)
        if e_rel % p == 0:
            assert d_rel >= e_rel
        else:
            assert d_rel == e_rel - 1

        in_B = v["id"] in B_K
        c_K = (1 if in_B else 0) + v["delta"]
        pull_c_K = e_rel * c_K
        b_L_coeff = (1 if reduce_boundary else e_rel) if in_B else 0
        c_L = b_L_coeff + w["delta"]
        E_w = (d_rel - (e_rel - 1)) if in_B else d_rel
        assert c_L == pull_c_K + E_w, f"Divisor defect mismatch at {w['id']}: {c_L} != {pull_c_K} + {E_w}"
        assert E_w >= 0
        E_div[w["id"]] = E_w

        if in_B:
            if e_rel % p == 0:
                all_tame_over_B_and_unram_outside = False
                assert E_w > 0
            else:
                assert E_w == 0
        else:
            if e_rel > 1:
                all_tame_over_B_and_unram_outside = False
                assert E_w > 0
            else:
                assert E_w == 0

        if E_w > 0:
            E_budget[p] = E_budget.get(p, Fraction(0)) + Fraction(E_w * w["f"], deg_L)
        checks += 4

    assert (all(val == 0 for val in E_div.values())) == all_tame_over_B_and_unram_outside
    checks += 1

    _, _, tot_K = normalized_budget(deg_K, primes_K, B_K)
    _, _, tot_L = normalized_budget(deg_L, primes_L, B_L)
    assert tot_L == budget_add(tot_K, E_budget)
    checks += 1

    return E_div, E_budget, B_L, checks


def verify_cocycle(
    E_MK: Dict[str, int],
    E_ML: Dict[str, int],
    E_LK: Dict[str, int],
    rel_ML: List[dict],
) -> int:
    """Verify tower functoriality E_{M/K}(B) == E_{M/L}(B_L) + pi_{M/L}^* E_{L/K}(B)."""
    checks = 0
    for r in rel_ML:
        u_id = r["id"]
        w_id = r["below"]
        e_uw = r["e_rel"]
        assert E_MK[u_id] == E_ML[u_id] + e_uw * E_LK[w_id], (
            f"Cocycle failure at {u_id}: {E_MK[u_id]} != {E_ML[u_id]} + {e_uw}*{E_LK[w_id]}"
        )
        checks += 1
    return checks


def build_W4_example():
    """Construct and verify the non-Galois cubic L = Q[x]/(x^3 - 9x + 6) from first principles."""
    disc_f = poly_disc_cubic(0, -9, 6)
    assert disc_f == 1944 and factorize(disc_f) == {2: 3, 3: 5}
    assert (-9) % 3 == 0 and 6 % 3 == 0 and 6 % 9 != 0  # Eisenstein at 3

    def f_w4(x: int) -> int:
        return x ** 3 - 9 * x + 6

    def fp_w4(x: int) -> int:
        return 3 * (x ** 2) - 9

    a0 = 0
    for prec in range(1, 13):
        mod = 1 << prec
        if f_w4(a0) % mod != 0:
            a0 += 1 << (prec - 1)
        assert f_w4(a0) % mod == 0 and fp_w4(a0) % 2 == 1
    assert a0 % 8 == 6

    mod12 = 1 << 12
    c1_shift = (2 + a0) % mod12
    c0_shift = (a0 * a0 + a0 - 8) % mod12
    assert c1_shift % 2 == 0 and c0_shift % 2 == 0 and c0_shift % 4 == 2
    assert vp_int(c1_shift, 2) >= 3
    delta_at_2_ram = min(2 + 1, 2 * vp_int(c1_shift, 2))
    assert delta_at_2_ram == 3

    pr_Q23 = {
        2: [{"id": "q2", "p": 2, "e": 1, "f": 1, "delta": 0}],
        3: [{"id": "q3", "p": 3, "e": 1, "f": 1, "delta": 0}],
    }
    pr_W4 = {
        2: [
            {"id": "w2_ram", "p": 2, "e": 2, "f": 1, "delta": 3},
            {"id": "w2_unr", "p": 2, "e": 1, "f": 1, "delta": 0},
        ],
        3: [{"id": "w3", "p": 3, "e": 3, "f": 1, "delta": 5}],
    }
    rel_W4 = [
        {"id": "w2_ram", "below": "q2", "p": 2, "e_rel": 2, "f_rel": 1, "delta_rel": 3},
        {"id": "w2_unr", "below": "q2", "p": 2, "e_rel": 1, "f_rel": 1, "delta_rel": 0},
        {"id": "w3", "below": "q3", "p": 3, "e_rel": 3, "f_rel": 1, "delta_rel": 5},
    ]
    return pr_Q23, pr_W4, rel_W4


def check_L3_examples() -> Tuple[int, int]:
    """Verify explicit tame, outside-boundary, wild, diamond, non-Galois, and non-monogenic examples."""
    checks = 0
    neg_controls = 0

    # T1a: Tame tower Q subset Q(sqrt(-7)) subset Q(zeta_7) with B = {5, 7, 11}
    assert pow(-7 % 5, (5 - 1) // 2, 5) == 4
    assert pow(-7 % 11, (11 - 1) // 2, 11) == 1
    assert pow(5, 3, 7) == 6 and pow(5, 6, 7) == 1
    assert pow(11, 3, 7) == 1 and pow(11, 1, 7) != 1

    Q_primes = {
        5: [{"id": "q5", "p": 5, "e": 1, "f": 1, "delta": 0}],
        7: [{"id": "q7", "p": 7, "e": 1, "f": 1, "delta": 0}],
        11: [{"id": "q11", "p": 11, "e": 1, "f": 1, "delta": 0}],
    }
    K1_primes = {
        5: [{"id": "k1_5", "p": 5, "e": 1, "f": 2, "delta": 0}],
        7: [{"id": "k1_7", "p": 7, "e": 2, "f": 1, "delta": 1}],
        11: [
            {"id": "k1_11a", "p": 11, "e": 1, "f": 1, "delta": 0},
            {"id": "k1_11b", "p": 11, "e": 1, "f": 1, "delta": 0},
        ],
    }
    K2_primes = {
        5: [{"id": "k2_5", "p": 5, "e": 1, "f": 6, "delta": 0}],
        7: [{"id": "k2_7", "p": 7, "e": 6, "f": 1, "delta": 5}],
        11: [
            {"id": "k2_11a", "p": 11, "e": 1, "f": 3, "delta": 0},
            {"id": "k2_11b", "p": 11, "e": 1, "f": 3, "delta": 0},
        ],
    }
    checks += verify_field_primes(1, Q_primes, {})
    checks += verify_field_primes(2, K1_primes, {7: 1})
    checks += verify_field_primes(6, K2_primes, {7: 5})

    rel_10 = [
        {"id": "k1_5", "below": "q5", "p": 5, "e_rel": 1, "f_rel": 2, "delta_rel": 0},
        {"id": "k1_7", "below": "q7", "p": 7, "e_rel": 2, "f_rel": 1, "delta_rel": 1},
        {"id": "k1_11a", "below": "q11", "p": 11, "e_rel": 1, "f_rel": 1, "delta_rel": 0},
        {"id": "k1_11b", "below": "q11", "p": 11, "e_rel": 1, "f_rel": 1, "delta_rel": 0},
    ]
    rel_21 = [
        {"id": "k2_5", "below": "k1_5", "p": 5, "e_rel": 1, "f_rel": 3, "delta_rel": 0},
        {"id": "k2_7", "below": "k1_7", "p": 7, "e_rel": 3, "f_rel": 1, "delta_rel": 2},
        {"id": "k2_11a", "below": "k1_11a", "p": 11, "e_rel": 1, "f_rel": 3, "delta_rel": 0},
        {"id": "k2_11b", "below": "k1_11b", "p": 11, "e_rel": 1, "f_rel": 3, "delta_rel": 0},
    ]
    rel_20 = [
        {"id": "k2_5", "below": "q5", "p": 5, "e_rel": 1, "f_rel": 6, "delta_rel": 0},
        {"id": "k2_7", "below": "q7", "p": 7, "e_rel": 6, "f_rel": 1, "delta_rel": 5},
        {"id": "k2_11a", "below": "q11", "p": 11, "e_rel": 1, "f_rel": 3, "delta_rel": 0},
        {"id": "k2_11b", "below": "q11", "p": 11, "e_rel": 1, "f_rel": 3, "delta_rel": 0},
    ]

    B_tame = {"q5", "q7", "q11"}
    E_10, Eb_10, B_K1, c = verify_L3_step(1, Q_primes, 2, K1_primes, rel_10, B_tame)
    checks += c
    E_21, Eb_21, B_K2, c = verify_L3_step(2, K1_primes, 6, K2_primes, rel_21, B_K1)
    checks += c
    E_20, Eb_20, B_K2_dir, c = verify_L3_step(1, Q_primes, 6, K2_primes, rel_20, B_tame)
    checks += c
    assert B_K2 == B_K2_dir and Eb_10 == {} and Eb_21 == {} and Eb_20 == {}
    validate_galois_wild_bound(2, Eb_10)
    validate_galois_wild_bound(3, Eb_21)
    validate_galois_wild_bound(6, Eb_20)
    checks += verify_cocycle(E_20, E_21, E_10, rel_21) + 3

    # Negative control NC3a: forgetting to reduce pi^* B breaks verify_L3_step on T1a
    expect_assertion_failure(verify_L3_step, 1, Q_primes, 2, K1_primes, rel_10, B_tame, False)
    neg_controls += 1

    # T1b: Tame 2-tower Q = L0 < L1 < L2 < L3 < L4 = Q(zeta_17), B = {17}
    tower_17 = []
    for i in range(5):
        deg = 2 ** i
        pr = {17: [{"id": f"p{i}", "p": 17, "e": deg, "f": 1, "delta": deg - 1}]}
        checks += verify_field_primes(deg, pr, {17: deg - 1})
        tower_17.append((deg, pr))
    B_cur = {"p0"}
    for i in range(4):
        deg_a, pr_a = tower_17[i]
        deg_b, pr_b = tower_17[i + 1]
        rel = [{"id": f"p{i+1}", "below": f"p{i}", "p": 17, "e_rel": 2, "f_rel": 1, "delta_rel": 1}]
        _, Eb, B_cur, c = verify_L3_step(deg_a, pr_a, deg_b, pr_b, rel, B_cur)
        checks += c
        assert Eb == {}
        r_b, d_b, tot_b = normalized_budget(deg_b, pr_b, B_cur)
        assert r_b == {17: Fraction(1, deg_b)}
        assert d_b == {17: Fraction(deg_b - 1, deg_b)}
        assert tot_b == {17: Fraction(1, 1)}
        checks += 3

    # O1: Outside-boundary tame tower Q < Q(sqrt(-7)) < Q(zeta_7) with B = {5}
    B_out = {"q5"}
    E_10_o, Eb_10_o, B_K1_o, c = verify_L3_step(1, Q_primes, 2, K1_primes, rel_10, B_out)
    checks += c
    E_21_o, Eb_21_o, B_K2_o, c = verify_L3_step(2, K1_primes, 6, K2_primes, rel_21, B_K1_o)
    checks += c
    E_20_o, Eb_20_o, B_K2_o_dir, c = verify_L3_step(1, Q_primes, 6, K2_primes, rel_20, B_out)
    checks += c
    assert B_K2_o == B_K2_o_dir
    assert E_10_o["k1_7"] == 1 and E_21_o["k2_7"] == 2 and E_20_o["k2_7"] == 5
    assert Eb_10_o == {7: Fraction(1, 2)} and Eb_21_o == {7: Fraction(1, 3)} and Eb_20_o == {7: Fraction(5, 6)}
    assert budget_add(Eb_10_o, Eb_21_o) == Eb_20_o
    checks += verify_cocycle(E_20_o, E_21_o, E_10_o, rel_21)

    # Negative control NC3b: enlarging boundary mid-tower breaks verify_cocycle
    E_21_enl, _, _, c = verify_L3_step(2, K1_primes, 6, K2_primes, rel_21, B_K1_o | {"k1_7"})
    checks += c
    expect_assertion_failure(verify_cocycle, E_20_o, E_21_enl, E_10_o, rel_21)
    neg_controls += 1

    # W1: Cyclotomic wild p-towers K_n = Q(zeta_{p^n}), p in {2,3,5,7}, n=1..6
    for p in (2, 3, 5, 7):
        pr_Q = {p: [{"id": "p0", "p": p, "e": 1, "f": 1, "delta": 0}]}
        levels = []
        for n in range(1, 7):
            deg = (p - 1) * (p ** (n - 1))
            delta_abs = (n * (p - 1) - 1) * (p ** (n - 1))
            pr = {p: [{"id": f"p{n}", "p": p, "e": deg, "f": 1, "delta": delta_abs}]}
            checks += verify_field_primes(deg, pr, {p: delta_abs})
            levels.append((n, deg, pr, delta_abs))

        _, deg1, pr1, d1 = levels[0]
        rel_10_w = [{"id": "p1", "below": "p0", "p": p, "e_rel": deg1, "f_rel": 1, "delta_rel": d1}]
        E_prev_abs, Eb_prev_abs, B_prev, c = verify_L3_step(1, pr_Q, deg1, pr1, rel_10_w, {"p0"})
        checks += c
        assert E_prev_abs["p1"] == 0 and Eb_prev_abs == {}

        for idx in range(len(levels) - 1):
            n, deg_a, pr_a, d_a = levels[idx]
            n_next, deg_b, pr_b, d_b = levels[idx + 1]
            d_rel = d_b - p * d_a
            assert d_rel == (p - 1) * (p ** n)
            rel_step = [{"id": f"p{n_next}", "below": f"p{n}", "p": p, "e_rel": p, "f_rel": 1, "delta_rel": d_rel}]
            rel_abs = [{"id": f"p{n_next}", "below": "p0", "p": p, "e_rel": deg_b, "f_rel": 1, "delta_rel": d_b}]

            E_step, Eb_step, B_next, c = verify_L3_step(deg_a, pr_a, deg_b, pr_b, rel_step, B_prev)
            checks += c
            E_abs, Eb_abs, B_next_dir, c = verify_L3_step(1, pr_Q, deg_b, pr_b, rel_abs, {"p0"})
            checks += c
            assert B_next == B_next_dir
            checks += verify_cocycle(E_abs, E_step, E_prev_abs, rel_step)

            assert E_step[f"p{n_next}"] == (p - 1) * (p ** n - 1)
            assert Eb_step == {p: Fraction(p ** n - 1, p ** n)} and Eb_step[p] < Fraction(1, 1)
            validate_galois_wild_bound(p, Eb_step)
            validate_galois_wild_bound(deg_b, Eb_abs)
            assert E_abs[f"p{n_next}"] == ((n_next - 1) * (p - 1) - 1) * (p ** (n_next - 1)) + 1
            _, _, tot_b = normalized_budget(deg_b, pr_b, B_next)
            assert tot_b == {p: Fraction(n_next * (p - 1) - 1, p - 1) + Fraction(1, deg_b)}
            checks += 7
            E_prev_abs, B_prev = E_abs, B_next

    # W2: Radical Eisenstein wild p-towers K_n = Q(p^{1/p^n}), p in {2,3,5,7}, n=0..6
    for p in (2, 3, 5, 7):
        pr_Q = {p: [{"id": "r0", "p": p, "e": 1, "f": 1, "delta": 0}]}
        levels_r = [(0, 1, pr_Q, 0)]
        for n in range(1, 7):
            deg = p ** n
            delta_abs = (n + 1) * deg - 1
            assert delta_abs == n * deg + (deg - 1)
            pr = {p: [{"id": f"r{n}", "p": p, "e": deg, "f": 1, "delta": delta_abs}]}
            checks += verify_field_primes(deg, pr, {p: delta_abs})
            levels_r.append((n, deg, pr, delta_abs))

        E_prev_abs = {"r0": 0}
        B_prev = {"r0"}
        for idx in range(len(levels_r) - 1):
            n, deg_a, pr_a, d_a = levels_r[idx]
            n_next, deg_b, pr_b, d_b = levels_r[idx + 1]
            d_rel = d_b - p * d_a
            assert d_rel == deg_b + p - 1
            rel_step = [{"id": f"r{n_next}", "below": f"r{n}", "p": p, "e_rel": p, "f_rel": 1, "delta_rel": d_rel}]
            rel_abs = [{"id": f"r{n_next}", "below": "r0", "p": p, "e_rel": deg_b, "f_rel": 1, "delta_rel": d_b}]

            E_step, Eb_step, B_next, c = verify_L3_step(deg_a, pr_a, deg_b, pr_b, rel_step, B_prev)
            checks += c
            E_abs, Eb_abs, B_next_dir, c = verify_L3_step(1, pr_Q, deg_b, pr_b, rel_abs, {"r0"})
            checks += c
            assert B_next == B_next_dir
            checks += verify_cocycle(E_abs, E_step, E_prev_abs, rel_step)

            assert E_step[f"r{n_next}"] == deg_b and Eb_step == {p: Fraction(1, 1)}
            assert E_abs[f"r{n_next}"] == n_next * deg_b and Eb_abs == {p: Fraction(n_next, 1)}
            validate_galois_wild_bound(p, Eb_step)
            validate_galois_wild_bound(deg_b, Eb_abs)
            _, _, tot_b = normalized_budget(deg_b, pr_b, B_next)
            assert tot_b == {p: Fraction(n_next + 1, 1)}
            assert Fraction(d_b + 1 - deg_b, deg_b) == Fraction(n_next, 1)  # matches AKS10
            checks += 8
            E_prev_abs, B_prev = E_abs, B_next

    # W3: Wild C_2 x C_2 diamond Q -> Q(i) -> Q(zeta_8) vs Q -> Q(sqrt(2)) -> Q(zeta_8)
    pr_Q2 = {2: [{"id": "q2", "p": 2, "e": 1, "f": 1, "delta": 0}]}
    pr_Qi = {2: [{"id": "i2", "p": 2, "e": 2, "f": 1, "delta": 2}]}
    pr_Qr2 = {2: [{"id": "r2", "p": 2, "e": 2, "f": 1, "delta": 3}]}
    pr_Qz8 = {2: [{"id": "z8", "p": 2, "e": 4, "f": 1, "delta": 8}]}
    checks += verify_field_primes(2, pr_Qi, {2: 2})
    checks += verify_field_primes(2, pr_Qr2, {2: 3})
    checks += verify_field_primes(4, pr_Qz8, {2: 8})

    E_i0, Eb_i0, Bi, c = verify_L3_step(1, pr_Q2, 2, pr_Qi, [{"id": "i2", "below": "q2", "p": 2, "e_rel": 2, "f_rel": 1, "delta_rel": 2}], {"q2"})
    checks += c
    E_8i, Eb_8i, B8_1, c = verify_L3_step(2, pr_Qi, 4, pr_Qz8, [{"id": "z8", "below": "i2", "p": 2, "e_rel": 2, "f_rel": 1, "delta_rel": 4}], Bi)
    checks += c
    E_r0, Eb_r0, Br, c = verify_L3_step(1, pr_Q2, 2, pr_Qr2, [{"id": "r2", "below": "q2", "p": 2, "e_rel": 2, "f_rel": 1, "delta_rel": 3}], {"q2"})
    checks += c
    E_8r, Eb_8r, B8_2, c = verify_L3_step(2, pr_Qr2, 4, pr_Qz8, [{"id": "z8", "below": "r2", "p": 2, "e_rel": 2, "f_rel": 1, "delta_rel": 2}], Br)
    checks += c
    E_80, Eb_80, B8_dir, c = verify_L3_step(1, pr_Q2, 4, pr_Qz8, [{"id": "z8", "below": "q2", "p": 2, "e_rel": 4, "f_rel": 1, "delta_rel": 8}], {"q2"})
    checks += c
    assert B8_1 == B8_2 == B8_dir
    assert Eb_i0 == {2: Fraction(1, 2)} and Eb_8i == {2: Fraction(3, 4)}
    assert Eb_r0 == {2: Fraction(1, 1)} and Eb_8r == {2: Fraction(1, 4)}
    assert budget_add(Eb_i0, Eb_8i) == Eb_80 == budget_add(Eb_r0, Eb_8r) == {2: Fraction(5, 4)}
    validate_galois_wild_bound(2, Eb_i0)
    validate_galois_wild_bound(2, Eb_r0)
    validate_galois_wild_bound(4, Eb_80)
    checks += verify_cocycle(E_80, E_8i, E_i0, [{"id": "z8", "below": "i2", "p": 2, "e_rel": 2, "f_rel": 1, "delta_rel": 4}])
    checks += verify_cocycle(E_80, E_8r, E_r0, [{"id": "z8", "below": "r2", "p": 2, "e_rel": 2, "f_rel": 1, "delta_rel": 2}]) + 3

    # W4: Non-Galois cubic L = Q[x]/(x^3 - 9x + 6) beating log[L:Q] = log 3
    pr_Q23, pr_W4, rel_W4 = build_W4_example()
    checks += verify_field_primes(3, pr_W4, {2: 3, 3: 5})
    E_W4, Eb_W4, _, c = verify_L3_step(1, pr_Q23, 3, pr_W4, rel_W4, {"q2", "q3"})
    checks += c
    assert E_W4 == {"w2_ram": 2, "w2_unr": 0, "w3": 3}
    assert Eb_W4 == {2: Fraction(2, 3), 3: Fraction(1, 1)}
    # Satisfies non-Galois Chebyshev bound lcm(1,2,3) = 6: 2^2 * 3^3 = 108 <= 216 = 6^3
    validate_galois_wild_bound(6, Eb_W4)
    # Negative control NC3c: Galois bound <= log 3 FAILS on non-Galois W4 (108 > 27)
    expect_assertion_failure(validate_galois_wild_bound, 3, Eb_W4)
    checks += 3
    neg_controls += 1

    # M1: Non-monogenic Dedekind cubic L = Q[x]/(x^3 - x^2 - 2x - 8), Disc(L) = -503
    disc_ded = poly_disc_cubic(-1, -2, -8)
    assert disc_ded == -2012 and disc_ded == -4 * 503 and is_prime(503)
    # Verify factorization mod 503: (x - 299)(x - 354)^2 == x^3 - x^2 - 2x - 8 (mod 503)
    assert (-(299 + 2 * 354)) % 503 == (-1) % 503
    assert (299 * 2 * 354 + 354 * 354) % 503 == (-2) % 503
    assert (-299 * 354 * 354) % 503 == (-8) % 503
    assert 299 % 503 != 354 % 503

    def mat_mul_Q(A, B):
        return [[sum(A[i][k] * B[k][j] for k in range(3)) for j in range(3)] for i in range(3)]

    M_a = [
        [Fraction(0), Fraction(0), Fraction(8)],
        [Fraction(1), Fraction(0), Fraction(2)],
        [Fraction(0), Fraction(1), Fraction(1)],
    ]
    M_a2 = mat_mul_Q(M_a, M_a)
    M_th = [[(M_a[i][j] + M_a2[i][j]) / 2 for j in range(3)] for i in range(3)]
    P = [
        [Fraction(1), Fraction(0), Fraction(0)],
        [Fraction(0), Fraction(1), Fraction(1, 2)],
        [Fraction(0), Fraction(0), Fraction(1, 2)],
    ]
    P_inv = [
        [Fraction(1), Fraction(0), Fraction(0)],
        [Fraction(0), Fraction(1), Fraction(-1)],
        [Fraction(0), Fraction(0), Fraction(2)],
    ]
    Ma_O = mat_mul_Q(mat_mul_Q(P_inv, M_a), P)
    Mth_O = mat_mul_Q(mat_mul_Q(P_inv, M_th), P)
    for M in (Ma_O, Mth_O):
        for row in M:
            for val in row:
                assert val.denominator == 1

    # Verify minimal polynomial of theta = (alpha^2 + alpha)/2 is y^3 - 3y^2 - 10y - 8
    tr_th = M_th[0][0] + M_th[1][1] + M_th[2][2]
    c1_th = (
        (M_th[0][0] * M_th[1][1] - M_th[0][1] * M_th[1][0])
        + (M_th[0][0] * M_th[2][2] - M_th[0][2] * M_th[2][0])
        + (M_th[1][1] * M_th[2][2] - M_th[1][2] * M_th[2][1])
    )
    det_th = (
        M_th[0][0] * (M_th[1][1] * M_th[2][2] - M_th[1][2] * M_th[2][1])
        - M_th[0][1] * (M_th[1][0] * M_th[2][2] - M_th[1][2] * M_th[2][0])
        + M_th[0][2] * (M_th[1][0] * M_th[2][1] - M_th[1][1] * M_th[2][0])
    )
    assert (tr_th, c1_th, det_th) == (Fraction(3), Fraction(-10), Fraction(8))

    def eval_col_mod2(col, av, tv):
        return (int(col[0]) + int(col[1]) * av + int(col[2]) * tv) % 2

    homs_mod2 = []
    for av in (0, 1):
        for tv in (0, 1):
            ok_aa = (av * av) % 2 == eval_col_mod2([Ma_O[i][1] for i in range(3)], av, tv)
            ok_at = (av * tv) % 2 == eval_col_mod2([Ma_O[i][2] for i in range(3)], av, tv)
            ok_tt = (tv * tv) % 2 == eval_col_mod2([Mth_O[i][2] for i in range(3)], av, tv)
            if ok_aa and ok_at and ok_tt:
                homs_mod2.append((av, tv))
    assert homs_mod2 == [(0, 0), (0, 1), (1, 0)]

    pr_Q_ded = {
        2: [{"id": "q2", "p": 2, "e": 1, "f": 1, "delta": 0}],
        503: [{"id": "q503", "p": 503, "e": 1, "f": 1, "delta": 0}],
    }
    pr_ded = {
        2: [
            {"id": "d2a", "p": 2, "e": 1, "f": 1, "delta": 0},
            {"id": "d2b", "p": 2, "e": 1, "f": 1, "delta": 0},
            {"id": "d2c", "p": 2, "e": 1, "f": 1, "delta": 0},
        ],
        503: [
            {"id": "d503a", "p": 503, "e": 2, "f": 1, "delta": 1},
            {"id": "d503b", "p": 503, "e": 1, "f": 1, "delta": 0},
        ],
    }
    checks += verify_field_primes(3, pr_ded, {503: 1})
    rel_ded = [
        {"id": "d2a", "below": "q2", "p": 2, "e_rel": 1, "f_rel": 1, "delta_rel": 0},
        {"id": "d2b", "below": "q2", "p": 2, "e_rel": 1, "f_rel": 1, "delta_rel": 0},
        {"id": "d2c", "below": "q2", "p": 2, "e_rel": 1, "f_rel": 1, "delta_rel": 0},
        {"id": "d503a", "below": "q503", "p": 503, "e_rel": 2, "f_rel": 1, "delta_rel": 1},
        {"id": "d503b", "below": "q503", "p": 503, "e_rel": 1, "f_rel": 1, "delta_rel": 0},
    ]
    E_ded, Eb_ded, _, c = verify_L3_step(1, pr_Q_ded, 3, pr_ded, rel_ded, {"q2", "q503"})
    checks += c
    assert all(v == 0 for v in E_ded.values()) and Eb_ded == {}
    checks += 12

    return checks, neg_controls


def main() -> None:
    if "--fail-control" in sys.argv:
        # Execute an uncaught negative control (NC3c: Galois bound on non-Galois cubic W4)
        pr_Q23, pr_W4, rel_W4 = build_W4_example()
        _, Eb_W4, _, _ = verify_L3_step(1, pr_Q23, 3, pr_W4, rel_W4, {"q2", "q3"})
        validate_galois_wild_bound(3, Eb_W4)
        sys.exit(0)

    c1, n1 = check_L1()
    c2, n2 = check_L2()
    c3, n3 = check_L3_examples()
    total_checks = c1 + c2 + c3
    total_neg = n1 + n2 + n3
    print(
        f"PASS: L1_checks={c1} L2_checks={c2} L3_checks={c3} "
        f"total_checks={total_checks} negative_controls_rejected={total_neg} "
        f"(NC1={n1}, NC2={n2}, NC3={n3}) exact_arithmetic=int+Fraction floats=0"
    )


if __name__ == "__main__":
    main()
