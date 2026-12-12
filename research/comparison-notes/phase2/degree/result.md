# Summing the price of a common scalar

**Conditional model, exact finite cost.** Let L + R = H be primitive and positive. Put N = LRH, and let B be N with all powers of 2 and 3 removed. At each p ≥ 5 dividing N impose the two RA194 full discriminant congruences on **one scalar in one specified local frame**. Charge each exponent dropped from either modulus log p, with natural logarithms. The minimum total charge is

    C = log P,    P = B rad(B),    C/log H = log_H P.

On an infinite family even admitting interior AHE14 lifts, C ≥ (3 − o(1)) log H. Consequently this procedure cannot have uniform o(log H) loss. This is an unconditional calculation for the stated constraints. Imposing them on a geometric comparison is the conditional step.

## Proof and normalization

Use RA194 §§1–2 (local snapshot 7e6ff83c, relative-addition-geometry/82) for the prescribed Legendre coordinates, discriminant D(X) = 27648 X²(1−X)² and centre

    A(X) = 2(1+X)(2X−1)(X−2)/(1−X+X²).

Here A denotes RA194's R, to avoid confusing it with the right gap. One may take the small cross-ratio L/H, R/H or H/L when p divides L, R or H respectively. Each denominator is a unit by coprimality. Use the two lifts in that oriented chart, without claiming that the lifts commute with a change of orientation. In each chart d = v_p(x) = v_p(N). For y = x^p and z = 1−(1−x)^p the depths are pd and d+1, since the linear term px of z strictly dominates all later terms. The divided difference of A is −2 modulo p at small arguments by its Taylor expansion. Thus the centres differ to order precisely d+1. A common integral affine change with unit slope preserves this order. Translating the two centres separately to zero changes the identification of their frames.

The moduli have exponents 2pd and 2(d+1). For scalar cosets to intersect the smaller remaining exponent must be at most d+1. Lowering just the second to d+1 attains the least sum of reductions, namely d+1. Each layer has index p with v_p(p)=1. Multiplying the indices over the distinct active primes gives P. Even requiring a single integer satisfying the resulting numerical congruences adds no finite cost by CRT, if the coordinates are formally identified. CRT supplies neither compatible geometric frames nor a small real lift. There is no factor 1/2 for the half-depth or averaging over endpoints. Equivalently a base extension with ramification e multiplies the pulled-back lengths by e, and summing with residue degrees f and dividing by field degree preserves C by the local degree formula. No 2, 3 or real term is included.

The reduced congruences alone are compatible at zero loss. AHE23 §1 (3185b14c, arithmetic-hodge-extension/12) concerns the reduced pure differential comparison, whose first log derivative p has index p and whose second px(1−x)^(p−1)/z is a unit. Its summed log index is log rad(B). The numerical difference log B records the depth contribution here. There is no justification to charge both quantities additively on a single object. AHE14 (same snapshot, file 07) uses its own real factor 4KK_c/π and reduced lattice. Neither is modified in this calculation.

## Lower bounds

A simple family is L = 1, H = 5^n, R = H−1 with n divisible by 4. It is primitive, passes the dyadic eligibility test and contributes at least (n+1) log 5 from 5 alone.

For a family with actual interior grid points take t = 18m+5 for integers m ≥ 0, k the least power of two strictly exceeding 8t(t+2), and

    L = t^k,    H = (t+2)^k,    R = H−L.

The bases are odd coprime. Since (1+2/t)^k ≥ 1+2k/t, we have L < H/2. The first difference of squares is 4(t+1). Each later squaring adds one factor of 2 since the sum of two odd squares is 2 modulo 8. Thus the 2-part of R is 2k times the 2-part of t+1, at least 4k. Its 3-part is exactly 3 since t+1 ≡ 6 modulo 9 and each later sum of squares is 2 modulo 3. Neither base contains 2 or 3.

Write d_n for AHE14's effective modulus, the odd radical multiplied by 1 for odd n, 4 at dyadic valuation four or 8 above four. Then

    d_L d_R d_H ≤ t(t+2) · 8R/(4k) < H.

Hence D_grid = H/d_H > d_L d_R. Among 1,…,d_L d_R the CRT gives a j divisible by d_L with D_grid−j divisible by d_R. This is an interior lift. Meanwhile B ≥ LRH/(6k(t+1)), log L/log H → 1 and R > H/2. The stated lower bound follows since log(k(t+1)) = o(log H). No claim about the real size of these lifts follows.

## Examples and attempted falsification

| Oriented x at 5 | Sorted (L,R,H) | Full exponents | Layers lost at 5 | P |
|---|---|---|---:|---:|
| 215/96 | (96,119,215) | 10,4 | 2 | 654592225 |
| 80000/533871 | (80000,453871,533871) | 40,10 | 5 | 13813707138034375 |

The products are (5·7·17·43)² and 5⁵·11⁵·13⁴·31². The second point is the smallest certified size in Grid.md, with j/D_grid = 3800/13689. The first has squarefree H, hence D_grid = 1 and no interior point.

Using the 2,442 published interior rows in ../../hodge-grid-4194304.tsv, check.py checks the congruences and counts each triple once. It relies on Grid.md for completeness and interval certification. The subunit column uses triples with at least one recorded upper bound below one.

| Test | All 1,814 triples | 562 subunit triples |
|---|---:|---:|
| P ≥ H | 1811 | 560 |
| P ≥ H² | 1655 | 498 |
| P ≥ H³ | 387 | 109 |
| P ≥ H⁴ | 0 | 0 |

In particular (1,80,81) gives P = 25 < H, refuting a pointwise lower bound of log H without exceptions. All threshold counts use integers. Printed log ratios are diagnostic only. The script also checks exact centre valuations and the first three parameters of the second family. Run from this folder with

    python3 -B check.py

**Next lemma.** Determine the actual transition on the affine splitting torsors induced by a proposed marked transport. In particular decide whether it identifies the two scalar coordinates up to one common integral isometry, or allows an endpoint-dependent displacement cancelling the leading difference. Until that is established this cost is a test of a scalar proposal only.
