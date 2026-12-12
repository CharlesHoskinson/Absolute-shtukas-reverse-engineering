# Fixed polynomial transfers are precisely marked Belyi maps

> **Correction.** Use the [corrected local construction](../101/Correction.md) in place of the bad-prime argument below.

Local deduction pending review. Use the three-marked sup metric and the level-one optimum of [Extraction](Extraction.md). Let f=[U:V] be a nonconstant rational map defined over ℚ of degree n, given by integral binary forms of degree n with no common projective zero. Let D={0,1,∞}. The following conditions are equivalent.

1. f(D)⊂D and every branch value belongs to D.
2. There exists a nonzero rational section H of O(n−1) regular everywhere (a binary form over ℚ) whose multiplication map C_x→C_y, y=f(x), pulls back **every** integral comparison C_y→I_y to an integral comparison C_x→I_x for every algebraic x outside D∪f⁻¹D. The pullback extends the original map to ℚ(x) before composition.

For 1, one can choose H such that it never vanishes at an eligible point. In particular

    L(x) ≤ L(f(x)) + log K_f,
    K_f = max_{max(|X|,|Y|)=1} |H(X,Y)| / max(|U(X,Y)|,|V(X,Y)|),

over complex coordinates. The denominator is strictly positive on this compact set. This transfers the actual map and composes under iteration with additive log costs. It does not imply all comparison methods have to come from Belyi maps.

## Construction, including bad reduction

Let S=f⁻¹D outside D, counting distinct geometric points. Let r be the sum of ramification indices minus one per point over D. Riemann–Hurwitz gives r≤2n−2 and

    #S = 3n−r−#(D∩f⁻¹D) ≥ n−1,

with equality exactly under 1. Take the primitive integral form H₀ cutting out S once, of degree n−1. This exists by Galois invariance. Let H be H₀ times the radical of the product of the three nonzero contents of U,V,U−V. Only prime divisors are needed.

At a finite w of ℚ(x) choose primitive local coordinates X,Y and let a=min(ord U,ord V)≥0 there. A primitive frame of C_y in C_x^n has order −a because the two defining sections generate C_y. Thus multiplication by H has order a+ord H as a map to C_y. At w above v of ℚ(y) let e,d be relative ramification and different exponent, and let g_x,g_y indicate reduced marks. Transitivity shows the required inclusion precisely when

    a+ord H + d − e g_y ≥ −g_x.

If y is unmarked this is immediate. If both are marked use d≥e−1. Otherwise y is marked and x unmarked. Here a+ord H≥1 suffices. If a=0 and the residue prime does not divide the content product, one of U,V,U−V vanishes on reduction. Its primitive factorization over ℤ consists of marked linear factors and irreducible factors of H₀, with multiplicities, by Gauss's lemma. The marked factors are units so H₀ vanishes there. The scalar in H handles the content primes. No assumption on the resultant is needed. At infinity the operator norm of multiplication is |H| max(|X|,|Y|)/max(|U|,|V|). This proves the asserted bound.

## Necessity within this class

Suppose H misses a point of S. Its primitive irreducible factor W in the corresponding one of U,V,U−V is then coprime to H. In affine coordinates W has a root modulo some prime avoiding any prescribed finite set. Indeed for a nonconstant integer polynomial w choose an integer a with w(a)=b≠0. If all prime divisors of all nonzero values were in a finite set of product P, then w(a+bPt)/b is integral and 1 modulo P, yet unbounded, a contradiction. Exclude denominators, contents, resultants with H and with the marked factors, and the resultant of U,V. Lift a root to a rational integer x avoiding the finitely many forbidden points. It is unmarked there, y is marked, a=0 in the local order calculation and H is a unit. A generator of Hom(C_y,I_y) over ℤ attains the exact pole allowance. Pulling it back fails integrality at that prime. Thus H vanishes at every point of S. Its degree forces equality in the count, proving 1.

## Example beyond power maps

For f(x)=4x(1−x), take H=2(2X−Y). Indeed V−U=(2X−Y)², V=Y². With T=max(|U|,|V|), one has |2X−Y|≤√(2T), |Y|≤√T and |X|≤(1+√2)√T/2. Thus K_f≤2+√2. Dropping the factor two fails at the unmarked residue classes over 2 in extensions with residue degree greater than one, for example x a primitive cube root of unity. Here y=4x(1−x) generates the same field, so there is no relative different. A comparison attaining the local pole exists by choosing an element of the fractional Hom ideal outside its product with that prime.

For any fixed finite list of these maps, including the identity, a uniform sublinear estimate for points mapping into ℚ is equivalent to rational abc. Indeed h(f(x))≤n h(x)+O_f(1) by the integral forms and the archimedean triangle inequality. The constants and degrees matter when maps vary. See also the earlier orbit count.
