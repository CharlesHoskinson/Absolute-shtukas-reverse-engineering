# Exactly how much radical extension is needed for the reduced correction?

Local deduction pending review. For n≥1 put M=5^n and E_n=L₁(ζ_n), with [the notation of Kernel](Kernel.md). Allow all integral coefficients in an intermediate field E_n⊆J⊆L_n. Only the unit coefficients of a correction need descend to J. The roots of the contact polynomial can be evaluated in L_n. Use the single-sign unweighted unit norm on a contact-one factor with arbitrary rational unit parameter a/5, where ord(a)=1. D is the depth-two j=1 product of [Round 62](../062/Result.md). Scalar units and changing the sign of the desired match do not affect membership.

**The least degree [J:E_n] that allows D modulo five is five at every n≥2. All six degree-five fields work.** At n=1 there is no match even over L₁. These statements hold after passage to the testing field. The extension degree is measured among intermediate fields with their full rings of integers. The order in [Order](Order.md) has a separate obstruction.

## Approximate radical coefficients

For each n there exists λ_n in E_n of order q_n=5/4−1/(4M) such that in J modulo fifth powers

    [1+a c^M] = [1+λ_n c]                        (c in O_J).           (1)

Consequently the exact norm image modulo five is the image of U_{e(J) q_n}, with e(J) the ramification index. The other factors vanish as in [Round 62](../062/Norm.md). The exponent is integral because e(E_n)=20M. For a representative z at this depth use c=(z−1)/λ_n.

Here are the field calculations justifying (1). Use the transition lemma of [Depth](../062/Depth.md) with gap B−m at an optimal depth m, B=5e/4. The extension E₂/E₁ has input gap 16. For j≥2 the input gap of E_{j+1}/E_j is 25·5^j−209. Indeed over Q₅(ζ_j) the ζ_j gap is 5^j−1. The gap of 6 remains one up the cyclotomic tower. The class of 5 has gap 9 at j=2 and keeps it thereafter since 5^j−1≥24. Thus adjoining H₁ then r₁ to Q₅(ζ_j) uses gaps 1 and 41. The successive changes on the ζ_j gap are multiplication by five and subtraction of 4, then multiplication by five and subtraction of 164. This gives the stated formula.

In a degree-five unit extension of gap b, the digit expansion in [Depth](../062/Depth.md) approximates any nonzero base element by a fifth power with relative error of order at least min(1,4b/e(new)). This follows by summing the pure digit errors and the mixed terms, including when the leading exponent is divisible by five. In E₂/E₁ the bound is 64/500, and in subsequent steps it is at least 4·416/2500. Both exceed 1/20.

Take λ₁=−5a^(1/5) in L₁. Given λ_j choose y in E_{j+1} as above with y⁵ approximating λ_j, and set λ_{j+1}=−5y. Since q_j≥6/5, the replacement error has order strictly greater than 5/4. The identity (1+x⁵)/(1+x)⁵ ≡ 1−5x through order 5/4 holds whenever ord(x)≥1/5, by expansion. Starting at a c^M and using successively the exact first root and these approximate roots, with the exponent on c divided by five at each step, proves (1). This works also when the later roots of a do not belong to J.

## The threshold and descent

D has gap 6 in E₁, preserved in all E_n by the gaps above. In E_n the cutoff in (1) is e(E_n)/(4M)=5. Every norm therefore leaves the gap of D unchanged after subtraction. To verify survival over the tower, the kernel on E_n over K is spanned by r₁,H₁,ζ_n. Use the same character proof as [Kernel](Kernel.md), now with translations in 5 Z₅ and cyclotomic multiplier in 1+M Z₅, taking characters modulo five. In E₁ the three gaps are 121,17,16. In E₂ they are 541,21,416. In E_j for j≥3 they are 1041,21,25·5^j−209 by the transition lemma. They are distinct and greater than six, excluding the difference class from this span. The auxiliary uniformizer introduces no further loss on units from L_n.

For n≥2 the Galois group of L_n/E_n is the product of two cyclic groups of order 5^(n−1), with translations on r_n,H_n. Its six degree-five fields adjoin fifth roots of r₁^i H₁^j for projective pairs (i,j) modulo five. Their input gaps are either 21 or the stated r₁ gap. Thus D retains gap 6, while the cutoff grows to 25. Each field admits a coefficient of integer valuation 25−6=19 by (1), using an optimal representative. This witnesses sufficiency and proves minimality since all extension degrees are powers of five.

There is a useful precision check. The order O_{E_n}[r_n,H_n] only contributes coefficients agreeing with an E_n element modulo order 1/M, as r_n and H_n−1 have order 1/M. The latter follows by Eisenstein translation. This exceeds 1/(4M), so (1) gives the same reduced image as for E_n. Even this enlarged order misses D. The new depth-19 coefficient on a degree-five field has order 19/(100M), strictly below 1/(4M), and cannot be replaced by an E_n coefficient at the required precision.
