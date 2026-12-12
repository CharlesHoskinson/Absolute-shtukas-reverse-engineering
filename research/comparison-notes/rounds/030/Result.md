# A244 as one binary primitive with a fixed trace offset

Use the [Round 29 global class](../029/Result.md), the signed roots in [Phases](Phases.md), and the [precision-64 lift](Residual.md). All claims are conditional on the stated arithmetic inputs. Choose the compatible root at precision 32 with the same Weil pairing convention, so the orientations are −1,1,1,−1 at 5,7,17,43. Fix the actual local embeddings with the exact marked frames of Phases. Use the A238 lifts g_p=F^v I^k of rec_p(μ), with (v,k) respectively (−1,−4),(1,1),(1,0),(−1,−60). These are words in tame generators, where the arithmetic Frobenius fixes the chosen roots of the half-nome.

Write p₀ for z−12m₄κ₃₂(21) in Q′, with z=4c−β. Construct L in Q as a cochain. Use p₀ for the coordinates other than index three. For that coordinate take

    L₃(g) = [ W₃(g)+32χ₃(g) ]₆₄ + 64 floor([κ₃₂(λ⁻¹)(g)]₃₂ / 16).

Brackets are least nonnegative residues. W is the [binary.py](binary.py) lift before correction. Define the normalized binary two-cocycle O by dL=64m₃ O in Q. The lift theorem gives O=dh for a continuous binary one-cochain on the original G_S. Then the actual digit satisfies

    d/2 mod 2 = 1 + h(g₅)+h(g₇)+h(g₁₇)+h(g₄₃) mod 2.

Any such h works. Its ambiguity is a global quadratic character. The sum is unchanged by reciprocity since μ is a square at 2,3 and infinity. The three characters of squareclasses 2,5,17 have an invertible evaluation matrix on the first three words by [the normalization table](../029/Audit.md). Hence with h normalized to zero there the remaining answer is 1+h(g₄₃). This is a reduction. O is explicit but h and the digit remain unevaluated.

## Compact calculation

Let f be the [twelve-term primitive](Steinberg.md) of 3κ₄(μ) cup κ₄(21). Then

    L + 64m₃ h + 12m₄κ₃₂(21) − 32m₃ f

is a Q-valued cocycle lifting z projected to Q′, by [Split](../029/Split.md). In absolute coordinates one may replace all entries other than index three by any lifts of the actual z values, since the discarded sublattice does not affect the index-three differential modulo 128. This is the adjustment of the initial cochain by the scalar primitive in [Beta](../029/Beta.md).

Take T_p an integral local lift of z, with free part 4P at seven and zero at the other odd places. It exists up to integral torsion. One may adjust cocycle representatives by integral coboundaries to agree pointwise modulo 32. Thus at g_p the compact numerator modulo four, up to a common sign, is

    (L₃−T_{p,3})/32 − f + 2h.

The sum of the four numerators is twice the bit by CB108 and Round 29. Any overall sign leaves its half modulo two unchanged. The local T_p calculation may use a different odd unit for the normalized top at seven if the free discrepancy is divisible by 32 and paired against Y, since the resulting divided free discrepancy pairs to zero modulo four by R₇(Y) divisible by sixteen. Here the top in the marked frame is −1 times the fixed Tate orientation at seven.

## Local arithmetic

The [replay](local.py) uses A210's six parameters and the Kummer basis changes of [image.py](../029/image.py). The following table uses reference offsets, with variations treated below. Write w for the bracketed term of L₃, and j for its last bit. Columns after j are taken modulo four.

| p | w | T₃ mod 128 | j | f | (w−T₃)/32−f |
|---|---:|---:|---:|---:|---:|
| 5 | 8 | 8 | 0 | 2 | 2 |
| 7 | 32 | 64 | 0 | 3 | 0 |
| 17 | 32 | 0 | 1 | 0 | 1 |
| 43 | 40 | 40 | 0 | 3 | 1 |

The last column sums to zero modulo four. Adding 2j gives two.

For T₃ stack D=(ρ(F)−1,ρ(I)−1) vertically. Subtract the free cocycle 4P at seven as in [Quotient](../029/Quotient.md). For the remaining generator column u solve D x=64u modulo 2048. This represents the rational coboundary on x/64, using the odd denominator bound there. The [certificates source](local.py) include a row a with 4a D equal to the third-index row of ρ(g_p)−1 modulo 8192. Thus its value on x/64 is exactly 4a u modulo 128. This also proves additivity of the torsion correction and independence of x. Add the free row at seven, which is −4 times the square of the Tate shear.

The additional phases beyond [Phases](Phases.md) follow from the same Laurent expressions. At 7,17, f₁(B₈) leads with 2t^(1/4), f₀ with 1 and fλ with f₁. Thus the positive RA198 sign gives wμ leading with √2 t^(1/8). At 5,43 the A238 inverse eighth root leads with √2 ζ⁻¹ t^(1/8). It agrees with RA198 since at A₈, fλ leads with −iₜ t^(−1/2)/4 and i f₀ f₁ with its negative, giving the negative sign. At A₁₆ the f₀ leading coefficient is the same as at A₈ with exponent −1/8. These phases imply the root offsets in local.txt, which also pass the actual character filter.

For f the [tame calculation](tame.py) uses monomials in t and a primitive residue generator H of order N=p^d−1 with d=2 for 7,43 and 4 otherwise. Its norm is the least positive primitive generator of the prime field. Prime fourth roots are formed by dividing valuation and discrete log by four before multiplying, keeping unreduced exponents. On t^a H^b the word acts by replacing b by p^v(b+kNa). If 1−ζ^i s has cancelling unit terms, its lead is the lead of (1−s⁴)/4 by factoring. The four auxiliary fourth roots are adjusted to have product exactly the designated root. Leading terms suffice because their quotient is a fourth root of unity. The computed answer for f uses the local fourth root of unity as generator, which leaves the tensor-square value unchanged.

## Offset independence

If the exponents of two reference roots change by x,y, the primitive F_a of Steinberg changes by

    −χ(g)y A(g) + x(B(g)+(χ(g)−1)y).

Indeed one reindexes u_i by i+y and multiplies by fourth roots of unity whose exponents sum to x. Apply the weighted formula there. [All 4096 prime offsets source](tame.py) at each place give three times this law for μ and 21 after the pointwise products. Here B(g_p)=0 for the reference 21 roots. Offsets for 3 and 7 in the global root convention each change f by 2,1,0,1 in place order, exactly the change of (w−T₃)/32. This was checked for every μ offset compatible with its actual quartic value at g_p. In particular no simultaneous choice of locally canonical global roots is assumed.

The unresolved offsets above √2, wλ and wμ have steps 2,8,8. Their changes of the local Frobenius Kummer coordinates are those steps times p−1. Hence p₀ and W do not change. Nor do they change for independent offsets on 3,5,7 by Split. The torsion contribution is linear by the certificate. The [single-step checks source](local.py) show only the λ inverse step remains, changing (w−T₃)/32 by two at 7 and 43. Those are exactly the two places where the added bit j toggles. This proves the stated constant for actual compatible roots.
