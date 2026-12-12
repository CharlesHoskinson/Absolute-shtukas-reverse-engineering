# The two Artin words in the four-division kernel

Use [Round 30](../030/Result.md), the primitive in [Restriction](../030/Restriction.md), and the global i as generator of the fourth roots. Write δ for a binary vector in the order of [basis.txt](../030/basis.txt), with the first column the least significant bit. On H write h=h_H+χδ. The [exact replay](splitbad.py) gives the following [rows source](splitbad.py).

| word | bit of L−v | J | h_H | mask for χδ |
|---|---|---|---|---|
| g₅ | 1 | 1 | 0 | 0x19e175 |
| g₁₇ | 0 | 0 | 0 | 0x110ddb |

Thus h(g₅)+h(g₁₇) is the parity of δ AND 0x8ecae. This uses the specified realization √1290=215r/4, √25585=215s. The radical signs matter if the column basis is transported by an automorphism.

## Elliptic and rational inputs

The [local words](../030/local.py) are F⁻¹I⁻⁴ and F. Their marked matrices modulo 128 are (25,52,24,53) and (17,0,0,1), both identity modulo four. Use [defect.py](defect.py) for L,v. In the local reference conventions the third-index coordinates (L₃,v₃) modulo 128 are (8,72) and (96,96). The unassigned Frobenius offsets vary by p−1 times (2,8,8,1,1,1) with independent multipliers. For the inverse word a cyclotomic unit also multiplies these changes. At both primes p−1 is divisible by four. The v translation on these offsets therefore vanishes, as do changes of the extra λ bit and W in L. The script checks all six single-step changes.

## Norm primitives

Write τ for the Tate half-nome to distinguish it from t=1−u². Let ω be the local eighth root, iₜ=ω². The leading terms below use the A238 orientation and the signed phases in [Phases](../030/Phases.md) and [Phase](../029/Phase.md) with its [sign check](../029/phase-review.md). Use a=f₀(A₈), b=f₁(A₈), c=f₀(B₈), d=f₁(B₈). The compatible roots are

    √(e/2)=1/c,   √t=√2 d/c,   √u=a/c,   √(t/2)=d/c.

For the first norm take n₁=(1+iu+√t)/(1+i), for the second n₂=1+1/c. Write j₁,j₂ for their signed cochains. Then J=j₁+χ_u χ_t+j₂+floor(q/2) modulo two, where q is the least quartic exponent for the action on √(1/c). The other square-root signs in the cochain definitions do not affect these values.

At five i=−iₜ, r leads with −τ^(−1/2)/4 and s with iₜ τ^(−1/2)/4. All four doubling functions have exponent −1/4, with coefficients i/2,i/2,ω/2,ω/2 respectively. Indeed the two numerators at each point are dominated by the same abscissa square, and the relative sign between the two points is the one checked at 43. Thus u leads with iₜ, √u with −ω and √t with √2. Both binary characters flip. The leading unit n₁ is (2+√2)/(1+i). Its square root lies residually in the field of 625 elements, where inverse Frobenius is exponent 125. Therefore the sign defining j₁ is the residue of n₁^63/(−ω), equal to −1. The second sign is positive because n₂ and d/c both lead with 1. The fourth root of e/2 leads with √(2/ω) τ^(1/8). Inertia to exponent −4 contributes −1, and the ratio under the whole word is −(2/ω)^62=i³. This gives J=1+1+0+1 modulo two.

At seventeen i=iₜ, r leads with −1 and s with 4τ^(1/2). The toric A₈ gives a,b leading with iₜ,iₜ√2. On B₈ the leading terms are 1 and 2τ^(1/4) for c,d. The four displayed roots are fixed since the eighth roots of unity are in the residue field and F fixes the chosen roots of τ. The two norm units lead with −i and 2, both squares modulo 17. The quartic phase is zero since 1/c leads with 1. This gives J=0.

## The 21 squareclasses

At both places put X=√25585. For five, √1290/X is the p-adic unit square root of 258/5117 reducing to iₜ/4. For seventeen √1290 reduces to −215/4. The leading coefficient of X relative to τ^(1/2) is 384 iₜ at five and 860 at seventeen, using τ/p with residue 43/1536 and 7/3440 respectively. The choices of i are 3 and 13 in the two residue fields.

Hensel lift the unit roots and evaluate each cleared column as U+V X. The two terms have opposite valuation parity in units of τ^(1/2), so their leading terms cannot cancel. Restore the denominator and convert powers of p to τ using the preceding residues. The square root of any such monomial has exponent in quarters, on which the inertia part of either word is trivial. Thus its character is exactly the nonsquare bit of the leading coefficient, also for inverse Frobenius. The script checks that the winning term is resolved by the working precision and that precisions 128 and 256 agree on every valuation and residue. It uses the installed pixelrag Python environment with bytecode disabled. These two rows alone do not determine δ or the remaining trace.
