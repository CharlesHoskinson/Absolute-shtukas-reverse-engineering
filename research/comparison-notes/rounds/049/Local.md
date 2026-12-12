# The six local comparison exponents

**Local conditional deduction.** Use the [marked phases](../032/Phases.md), [frame choice](../034/frame-review.md) and the six actual F^v I^u words of [Trace](../044/Trace.md). The first and second split embeddings differ by the lower shear of step two. All signs and the inverse λ convention are transported together.

## Evaluating in E8

Let τ be the true half-nome and write a leading term as its τ valuation and a logarithm relative to the residue generator H of [Tame](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/ad742051d4e3005e7faf8f459f7cb9d446658b93/computations/CP-A43/artin.py), of order N=p²−1. For fractional logs use a compatible root of H. At the ramified places use ζ₈=ω⁻¹, at the split places ζ₈=ω. Write i=ζ₈².

[padic.py](padic.py) works over the unramified quadratic ring with a fourth root π of the rational small cusp divided by 16. This differs from τ^(1/4) by a unit of leading coefficient one when aligned that way. The basis 1,π,π²,π³ separates valuations modulo one. Reduce the two coefficients of each unramified entry modulo pⁿ and carry π⁴ by the exact rational relation. A nonzero coefficient supplies the valuation and residue if it precedes the precision cutoff. The code keeps a common power πʲ outside each array. Addition aligns to the smaller j and multiplication adds the shifts. Thus a nonzero leading digit is strictly below the common cutoff j/4+n. Square roots of units use inverse square root iteration starting at the prescribed residue and are checked by squaring. All evaluated leading digits agree for n=20 and 35.

The ramified leads of r,s are −1/4 and ω²/4 times τ^(−1/2). Those of a,c,d are i/2,ω/2,ω/2 times τ^(−1/4). In the split case r leads with −1 then +1, a with i then 1. Both have s leading with 4τ^(1/2), c with 1 and d with 2τ^(1/4). These follow from a=Λ₈^(−2), d=Mμ² and the signed point coordinates. For each of α and B(g) evaluate the entire tower expression before taking its leading term, since individual summands can cancel.

## Miller comparisons from the Tate parameter

Put q=τ². Normalize θ(w) by θ(w)/(1−w) tending to one at 1, so θ(qw)=−θ(w)/w and θ(1/w)=−θ(w)/w. For T of order eight with parameter t and t⁸=qᵏ and a point Z of order 64 with parameter z, write h for the affine abscissa scale and H₀²=h. With the notation of [Miller](../048/Miller.md),

    J(T,Z) = H₀ z^(−k) θ(t/z⁸) / (θ(t) θ(1/z⁸)).

Indeed the divisor and multiplicative periodicity give f(T,Z) proportional to z^(−k) θ(z/t)⁸/θ(z)⁸ and f(Z,T) proportional to θ(t/z)⁸/[θ(t)⁷ θ(t/z⁸)]. The constants follow at the origin from the vertical last step for T and ordinary last step for Z. They are H₀⁸/θ(1/t)⁸ and H₀⁷ θ(1/z⁸)/θ(1/z)⁸ respectively, with the compatible ordinate sign. Taking their ratio gives the displayed identity. A sign on H₀ cancels in M₂,M₃ and disappears in M₁²,M₄². The leading h is 4 at split places and −1/(4τ) at the others by [A238](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/ad742051d4e3005e7faf8f459f7cb9d446658b93/checkpoints/CP-A43-exact-prescribed-boundary-zero.md).

[local49.py](local49.py) uses z=ω₆₄^a τ^(c/32) for column (a,c) of the Tate frame. Reduce theta arguments by q periodicity until the valuation is in [0,2). There the lead is 1 for positive valuation and 1 minus the residue at zero valuation. All required unit differences are nonzero. The ten fourth powers match the corresponding E8 evaluations.

[lines.py](lines.py) independently computes the same comparisons via tangent and vertical factors in residue series. For X the Tate abscissa and D=w d/dw, the centered ordinate is DX/2. The tangent numerator is Δ(DX) DX−ΔX D²X divided by 2 DX. The code expands each term w/(1−w)² and its translates, inverting negative valuations, through degrees 96 and 160 in τ^(1/32). The omitted additive constant cancels in differences. This is a check on the theta method, since reduction of a series could lose a leading digit. [All comparisons source](lines.py) agree at both cutoffs.

## Applying the local words

The six independent radical lifts use the offsets in [primitive.py](../032/primitive.py). For the inverse λ root divide the negative logarithm of λ before reducing. Verify the prescribed log actions individually. For a leading pair (v₀,l), F^v I^u replaces l by p^v(l+uNv₀) modulo N, using the inverse modulo the full root order for negative v. Apply this to a fourth root of the leading term of α. Divide by that root raised to e(g) and by Z(g) of [Result](Result.md). This quotient is already a fourth root of unity, so its leading term determines it exactly, independently of the initial root choice.

| p | place | v | u | valuation of α | j(g) |
|---|---|---:|---:|---:|---:|
| 5 | ramified | −41 | −164 | 13/4 | 0 |
| 7 | first | −9 | −27 | 2 | 1 |
| 7 | second | 10 | 30 | 7/2 | 2 |
| 17 | first | 11 | 82 | 3 | 0 |
| 17 | second | −10 | −90 | 9/2 | 0 |
| 43 | ramified | −1 | −68 | 3/4 | 1 |

Transcript records the leading pairs. A sign error of two at any single place would reverse the bit. The common frame and trace hypotheses therefore remain material review targets.
