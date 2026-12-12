# Review of the weight-eight obstruction

**Verdict.** The proposed argument proves finiteness for primitive positive L + R = H and a single **integer** 0 < u < H agreeing exactly with the round 004 flat coordinate in every active chart at p ≥ 5. The conclusion also holds on the smaller AHE14 grid. The cutoff from the Subspace Theorem is ineffective. No conclusion about a rational coefficient with unbounded denominator or merely reduced residue agreement follows.

## Signs and scaling

Set Z = H+L−3u, C = H²−HL+L², D = (H+L)(2H−L)(H−2L)/2. Here D is integral since at least one factor is even. Write

    P = 5C² + 14Z²C − 35Z⁴ + 16ZD.

For p dividing n in the first column, use x = n/M and w = U/M with the phase 2 orientations.

| n | M | U | σ |
|---|---|---|---|
| L | H | u | +1 |
| R | H | H−u | −1 |
| H | L | u | +1 |

Expansion gives M+n−3U = σZ, M²−Mn+n² = C, and (M+n)(2M−n)(M−2n) = 2σD. Consequently the round 004 Legendre variables are T = 4σZ/M, c = 16C/M², h = 64σD/M³. In particular the reflected R chart changes both odd signs.

Use the local inputs T_flat = −sE₂, c = s²E₄ and h = −s³E₆. Since M is a p-unit and s reduces to −4, λ = −σMs/4 is a unit. Exact matching yields

    Z = λE₂,    C = λ²E₄,    D = λ³E₆.

Hence P equals λ⁴ times the proposed series. This identity is local at each p. It does not require a common q or common λ over the different charts.

## Leading term and nonvanishing

From the divisor sums, the coefficients in degrees 0 through 3 of E₂, E₄, E₆ are respectively

    (1, −24, −72, −96)
    (1, 240, 2160, 6720)
    (1, −504, −16632, −122976).

Multiplication gives

    5E₄² + 14E₂²E₄ − 35E₂⁴ + 16E₂E₆
      = 11612160 q³ + q⁴ A(q),    A ∈ Z[[q]],
    11612160 = 2¹² · 3⁴ · 5 · 7.

For d = v_p(n), the round 004 inversion q = x²/256 + O(x³) gives v_p(q) = 2d. The leading valuation is 6d + 1 at 5 and 7 and 6d elsewhere. The tail has valuation at least 8d, strictly larger even when d = 1 at 5 or 7. Thus, putting B equal to LRH stripped of all 2 and 3 factors, every active p satisfies

    v_p(P) = 6v_p(B) + 1_{p=5 or 7}.

One such p proves P ≠ 0. Together they give the slightly sharper B⁶ gcd(B,35) | P.

## Heights and exceptions

The interior assumption gives |Z| < 2H. Also 0 < C ≤ H² and |D| ≤ 2H³ by the three factors. Therefore if B > 1,

    B⁶ ≤ |P| ≤ (5+56+560+64)H⁴ = 685H⁴.

In particular B ≤ 685^(1/6) H^(2/3), which is ≤ H^(3/4) for H ≥ 685². When B = 1, the latter inequality holds directly, without assuming P ≠ 0. The fixed-place argument of round 001 with S = {2,3} and ε = 1/4 proves finiteness. Explicitly, take X,Y at infinity and at each of 2 and 3 choose two of X,Y,X+Y including the single divisible value if there is one. The product of absolute values is LR times the 2- and 3-adic parts of LRH in absolute value, hence B/H ≤ H^(−1/4). There are finitely many systems of independent pairs, and each resulting proper rational subspace contains at most one positive primitive pair. The argument is symmetric in L and R. Finitely many triples give finitely many interior integers.

As an extra check, B = 1 cannot occur on the high-dyadic grid. Pairwise coprimality forces one gap to be 1 and the other two, if both exceed 1, to be adjacent powers of 2 and 3. For 2^a with a ≥ 4, the adjacent 3^e must be 1 modulo 8, so e is even and 3^e−1 = 2^a. The two powers of 2 given by 3^(e/2)±1 then differ by two, forcing 2 and 4 and thus a = 3.

## Scope and checks

This proof uses the Tate identification from round 004 and the fixed-place theorem from round 001. It supplies no comparison forcing those identifications on a global splitting. Congruence matching to precision at least 6d+2 at every active p would suffice by integrality of P and the strict leading valuation. A much shallower precision cannot simply be substituted into the nonvanishing argument.

A integer check reproduced the coefficients through degree four, including 121927680 at degree four, and all three orientation identities for every 0 < L,u < H ≤ 44. The estimates above are symbolic and do not rely on that finite check.
