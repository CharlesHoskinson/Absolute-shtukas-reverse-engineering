# Rigidity of balanced polynomial shadows at the conductor threshold

The [translated dyadic grid](../123/Even.md) rules out the obvious shadow for the gaps (X−1)ᵏ and (X+1)ᵏ at X=2ⁿ. Could different polynomials keep the same conductor estimate and put the shadow on the grid? The following obstruction applies when the gap sum has exactly the prescribed order at zero and no repeated roots elsewhere. It also specifies what repeated roots would have to accomplish.

## Setup and claim

Work over ℚ with two nonconstant reduced ratios F=P/Q and G=L/R. Think of P/(P+Q) as the proposed shadow fraction and L/(L+R) as the real shape. Assume

* P+Q=cXʳ, c nonzero, r≥1, and Xʳ divides L+R.
* F and G tend to 1 at infinity with error O(X⁻ˢ), s a positive integer.
* Every zero of L is a zero of P and every zero of R is a zero of Q.

Count distinct complex roots. Put t=#roots(PQ), let r₀ be the order of L+R at zero and let e be the sum of multiplicities **in excess of one** of its other roots. Write s₀ for the order of G−1 at infinity.

**Claim.** One has t≥r₀+s₀+e. Suppose the polynomial conductor estimate meets the threshold

    t − r₀ − e ≤ s.                                            (1)

Then s₀=s, every root of PQ occurs in LR, and equality holds in (1). If r₀=r and e=0, then G=Fᵏ with k a positive odd integer. At X=2ⁿ for all sufficiently large n, the proposed shadow fails the dyadic node condition of [AHE14](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/3185b14c88e6aaf33e7a283df496f46a78d64ef6/research/arithmetic-hodge-extension/07-frey-shadow-grid-and-certified-density.md) on the primitive integer gaps.

These are statements about a specified polynomial method. A smaller arithmetic radical at specializations, a different lift, or an additional cancellation in the real period can change the comparison.

## Why this threshold occurs

Put m=deg L=deg R. Clear fixed denominators before specializing. The gcd of L(X) and R(X) at integer X divides a fixed nonzero integer by Bézout. Thus the primitive sum H grows as Xᵐ up to constant factors at large positive X. At X=2ⁿ, the zero at the origin costs only the prime two. Outside fixed primes the radical of the product of gaps and sum is bounded by a constant times X^(t+m−r₀−e), by taking each distinct irreducible factor once. Hence log(N/H)≤(t−r₀−e) log X+O(1) for the semistable Frey normalization.

The distance of the proposed fraction to the period target is O(X⁻ˢ) by analyticity at shape 1/2. In this compact range the metric factor is bounded and 2h=log H+O(1), as in [IR30](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/628bd329fae52d59274ebb1dc54757d0c7f721d0/research/independent/32-cubic-hodge-obstruction.md). Condition (1) compares this guaranteed approximation with the polynomial bound on positive conductor slack. It is sufficient for that comparison, not necessary for a particular sequence of integer values.

## Proof by logarithmic differentiation

Let B be the monic product of the distinct linear factors of PQ. Neither ratio has a zero or pole at zero, since its numerator and denominator are coprime and their sum vanishes there. The polynomials

    U=B F′/F,     V=B G′/G

are nonzero, since the logarithmic derivatives have only simple poles and the characteristic is zero. At infinity deg V≤t−s₀−1. At zero V vanishes to order r₀−1. Every other root of L+R of multiplicity b contributes b−1 zeros of G′/G. In addition V has a zero at each root of B absent from LR. These contributions add even at coincident points since V is a product. Thus if z counts the absent roots,

    t−s₀−1 ≥ deg V ≥ r₀−1+e+z.

This proves the inequality and the equality conditions. In the equality case V is a nonzero constant times X^(r₀−1) times the monic product of the nonzero repeated-root factors of L+R with multiplicities lowered by one.

Now take r₀=r and e=0. Both U and V are divisible by X^(r−1) and have degree at most t−s−1=r−1. Thus G′/G=λF′/F. Residues at any zero of P show λ is a positive rational.

The signed orders of F have gcd one. Otherwise, over ℂ we could write F=Jᵇ with b>1 by dividing all orders by b and choosing J(∞)=1. Each of the b distinct solutions of yᵇ=−1 would have a preimage under J. Indeed the numerator of J−y has the same positive degree as the denominator since y≠1. But the only preimage of −1 under F is zero because P+Q=cXʳ. This is impossible. Therefore integrality of the residues of G′/G forces λ=k integral. The ratio G/Fᵏ is constant and equals 1 at infinity. Evaluating at zero gives (−1)ᵏ=−1.

## The dyadic obstruction

Write F(2ⁿ)=a/b in positive lowest terms. Since P(0)=−Q(0)≠0, their two-adic valuations at 2ⁿ stabilize at the same value. Thus a,b are odd and v₂(a+b) tends to infinity. The primitive gaps are aᵏ,bᵏ. The only proposed numerator for the fraction a/(a+b) is

    u=a (aᵏ+bᵏ)/(a+b).

The alternating quotient is a sum of k odd terms and is odd. Thus u is odd, whereas the grid requires 8∣u once v₂(H)>4. Interchange of the two gaps leaves this obstruction unchanged. [Lean](../../formal/DyadicShadow.lean) checks the divisibility failure for the alternating sum. [Examples](check.py) exercise the polynomial reasoning and the hypotheses.

The remaining equality cases have r₀>r or e>0. They require every available zero of V to be accounted for by the indicated multiplicities. A root of V away from zero and the support is useful only if G actually takes the value −1 there. The classification of these cases remains open.
