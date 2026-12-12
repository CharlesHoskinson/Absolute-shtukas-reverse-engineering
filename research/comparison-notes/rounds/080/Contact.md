# A differential obstruction to introducing fresh mask variables

Local proof pending review. This tests a growing-variable extension of [IR54 §§4–7](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/6f2e1535782ffedb626be25ac1f018493b3d4adf/research/independent/56-polynomial-masks.md), not its fixed-variable statement. The argument concerns actual identities of formal masks before field evaluation. It does not rule out other low-rank maps between packets.

## A weighted counting invariant

Let L be a characteristic-zero field with a derivation ∂. For an upper unitriangular (s+1)-square mask g, s≥2, put θ(g)=g⁻¹∂g. Call the mask horizontal if θ has zero entries on every superdiagonal of distance ≥2. Let b be the fraction of nonhorizontal masks in a finite uniform list. Reordering or uniform repetition does not change b. A permutation matching actual masks except for a fraction ε increases b by at most ε.

Write E=E_{i,i+1}. For all z in L,

    θ(g(I+zE)) = θ(g) + z(θ(g)E−Eθ(g)) + (∂z)E.

Indeed Eθ(g)E=0 by strict upper triangularity. Thus the entries under test are affine in z, even for nonconstant z. Consider an interpolation block on the masks g(I+(u+jv)E) for j=0,…,m−1, each copied ν times. Translate these parameters to u+(j+t)v, with g,u,t,v arbitrary over L. Require m≥2. If v=0 both lists coincide. Otherwise two horizontal input nodes force all nodes on the line to be horizontal. If even one output node is nonhorizontal, at least m−1 input nodes are nonhorizontal. Consequently the output fraction is ≤m/(m−1) times the input fraction. The same argument works in reverse. The [Lean lemmas](../../formal/MaskBox.lean) verify the affine two-zero and integer counting implications.

Batching the blocks in parallel uses the worst multiplier of that layer. If m_l is the minimum node count in layer l, any path of these operations satisfies

    b_final ≤ (b_initial + Σ ε) ∏_l (1−1/m_l)⁻¹.                     (1)

This follows by induction, including paths that interleave different partitions and reorderings. More precisely each mismatch is multiplied only by subsequent factors. The Hermite parameters in IR54 §3 have m_l≥L₀/σ_l². Hence the product is at most exp(2 Σ σ_l²/L₀). Bounded small total layer tolerances and small total permutation mismatch keep the right side strictly below one from horizontal inputs. This is a statement about a construction with these budgets. An upper bound on actual discrepancy alone does not bound its decomposition costs.

## Consequence for the exterior alphabet

Fix all input and unshifted output masks and let K be generated over ℚ by their entries. Suppose a path as above ends at the output list multiplied by I+yE_{1,s+1}. If the right side of (1) with initial fraction zero is less than one, then **y must be algebraic over K**. Otherwise take a transcendence basis including y over K and differentiate with respect to y, extending through the separable algebraic extension. The initial and unshifted output masks have zero derivative. Every shifted output has θ=E_{1,s+1}, a contradiction. No bound on the heights, degrees or spacings of the intermediate shifts is needed.

For several paths with common exterior masks the transcendence degree of their shifts over ℚ is therefore at most s(s+1)/2 times the sum of the two alphabet sizes. This remains true for all ratios of nonzero shifts, so a common multiplier cannot hide independent variables when the list includes that multiplier. For instance a formal family with shifts A, AX₁,…, AX_u for nonzero A and independent X_i requires at least 2u/(s(s+1)) total symbols. This is a necessary condition on that family, without an assumption that the actual helpers realize it.

In particular the enlarged step-two box suggested in the proposed construction can store jX once available. Starting from masks independent of X, reaching a uniform list with a fresh central coefficient varying over −R,…,R and all other coefficients independent of X requires the right side of (1) to be at least 2R/(2R+1). The missing work is creating its distribution.

For a common expansion into an entire formal polynomial box there is a stronger test. Pick any variable X transcendental over the exterior entries, and a derivation killing them with ∂X=1. Hold all coefficients except the coefficient of X in the central entry fixed. The central component of θ changes by exactly one per unit change in that coefficient. Thus at most one choice is horizontal. This rules out most of the box even if other entries depend on X. If the ambient field has u independent variables and the exterior entries generate transcendence degree less than u, some variable outside their algebraic closure exists.

## Limits

On the actual number field every ℚ-derivation into the field vanishes. Factoring by algebraic relations before matching is therefore a concrete way past this obstruction. It is essential to distinguish a permutation matching formal polynomials from one matching only evaluations. IR54 already includes its fixed variables in the initial alphabets. Its path does not violate (1).
