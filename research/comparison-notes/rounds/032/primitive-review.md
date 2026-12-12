# Review of the six IR02 primitive values

I obtain the values **4, 28, 4, 0, 28, 4** modulo 32 in [primitive.py](primitive.py) order. I found no discrepancy in the Artin normalization, leading-residue projection, product phases or the separate 540 adjustment of [second.py](second.py). The checks assume the signed inputs of [Phases](Phases.md). They concern the local primitives, leaving the compact trivializers and the rational correction to separate checks.

## Local Artin words

Let τ be the A210 half-nome, e the local ramification index over the rational prime and π=τ^(1/e). At 5 and 43 the squareclass of λ is that of τ, since λτ has leading unit 1/16. Thus π is a uniformizer in the ramified quadratic field. At the split places use τ. The chosen rational F fixes π and all the specified roots of τ. The local inertia generator is I^e since it multiplies π^(1/n) by the chosen primitive nth root. With arithmetic Frobenius and leading y′=π^v G^L the local Artin word is therefore

    F^v I^k,    k=e(v(p−1)/2−L).

Indeed the unit contributes −L and a uniformizer contributes the unit logarithm of −1 by the tame self-pair. The exponent of F is the valuation in K, with residue degree one. At both ramified primes the leading coefficient of r is −1/4 relative to π⁻¹. This checks the use of the same F and the factor e on the inertia exponent.

I computed y′ independently of the local addition routine by expanding (1+r)(1−5r/12)^20 modulo r²−λ and dividing by (119/129)^10 5^20 as in [IR2a](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/37858588decf6b442356d11251ab4ca09700bf19/research/independent/02-quadratic-transfer.md). At 5 and 43 its two rational coefficients contribute opposite valuation parities. At 7 and 17 I Hensel lifted r from −1 and +1 separately. I converted rational p powers to τ powers using τ leading with 215/1536 or 119/3440 respectively. The resulting logs use the least positive primitive generator of the prime field.

| place | v | L | k | F mod 32 | 540 offset | κ₈(μ) | 119 primitive before → after mod 128 |
|---|---:|---:|---:|---:|---:|---:|---:|
| 5 | −41 | 0 | −164 | 4 | 7 | 2 | 64 → 0 |
| 7 first | −9 | 0 | −27 | 28 | 4 | 3 | 32 → 32 |
| 7 second | 10 | 0 | 30 | 4 | 4 | 6 | 64 → 64 |
| 17 first | 11 | 6 | 82 | 0 | 2 | 2 | 0 → 0 |
| 17 second | −10 | 10 | −90 | 28 | 2 | 6 | 0 → 0 |
| 43 | −1 | 13 | −68 | 4 | 7 | 7 | 96 → 0 |

## Residue lifts and Steinberg products

Write N=p²−1 and P=(p^16−1)/(8N). Then P is odd by factoring the geometric sum of eight powers of p², or by the valuation of p^16−1. Any odd prime dividing N sees that sum as 8, so gcd(P,8N)=1. The code looks up the log of z^P to base (H^(1/8))^P. This recovers the projection onto the order-8N subgroup, killing a complementary odd-order subgroup on which all dyadic root extractions are unique. That complement contributes no root-of-unity phase. The only additions after taking original monomial roots are the evaluations of 1−ζ₈^j A. Their inputs already lie in the retained subgroup when they have valuation zero. For a cancelling unit the other seven factors multiply to 8 in residue, so the leading replacement (1−A⁸)/8 has the correct sign.

I replayed both recipes using the idempotent exponent P·(P⁻¹ mod 8N) with logs directly to base H^(1/8). I moved the returned log lifts by multiples of 8N depending on the residue and separately tried all eight choices of H^(1/8). The six pairs of primitive values were unchanged. These tests used capped offline uv with python-flint, numpy and sympy.

The code keeps the unreduced negative λ log before halving and recovers the prescribed u root. Its 17 root enforces the exact μ product. For each [IR2c](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/37858588decf6b442356d11251ab4ca09700bf19/research/independent/03-quadratic-primitive.md) term the correction on h₀ is the desired second root divided by the provisional product. Its eighth power is one. For C=p^v and A,B the two Kummer exponents, the target index Cj+A, the test Σt_j=B and the weighted contribution 4w(C Σj t_j+AB) agree with IR2c. Changing the lifts by exponents n_j of sum zero changes the weighted sum by zero modulo eight after the permutation of indices. The M terms use C⁻¹ modulo sixteen and the same root orientation at both precisions. Changing the sixteenth root over the specified eighth root does not change its Kummer exponent.

## The 540 normalization

In the auxiliary recipe the target tensor is 2 μ⊗540 modulo eight. If the product root for 540 has offset s from the canonical root, the change back is −s. The ordered Steinberg change in the second slot is −Cs κ₈(μ), so the multiplier including the two outer factors of four is −32, as in second.py. I independently multiplied only the formal 5 root by ζ₈^(−s) and recomputed the entire auxiliary recipe, omitting the offset subtraction. This is a direct test because 540 contains 5 once and the eliminated μ vector has zero 5 coefficient. All six recomputations gave the adjusted values in the last column. At 43 reversing the correction would give 64 instead of zero.
