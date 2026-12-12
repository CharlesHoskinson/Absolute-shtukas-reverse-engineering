# Three endpoint tests distinguish the residual from both marks

## Setting

Work on the indexed local span of [RA157](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/7e6ff83ca03c718f100e364259b7736fd7bf13e4/research/relative-addition-geometry/54-formal-boundary-residual-and-secondary-stencil.md) at weight four. Use the three unmodified AT-1 parameters at 5 in [AKS23](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a8adec04d058dcc97df31891845b288eeced5bef/research/grh-comparison/87-three-channel-kummer-compression.md), with [AP171](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/d7b5a1c8e77d223c73793afb0aead2520bb31c1f/research/additive-period-geometry/105-five-finite-gauge-and-exterior-defect.md) depths 1,5,2. Order the rows by increasing depth 1,2,5 only for this calculation. The original isolated label c is retained as the isolated label on each small cusp. In coordinates at 1/λ this is the permutation carrying the old point λ to 1. Keep the two original moving labels a,b, allowing their local signs to switch. These are the fixed labels used for the marked families, not the new heights or triples of the endpoints.

Write η=g_a+g_b+g_c, v=96g_a+119g_b−215g_c, ξ=g_a−g_b, κ=2g_c−g_a−g_b. Thus

    v=−(23/2)ξ−(215/2)κ.

The two marks are η and v. The following three-row detector on the actual classes uses only the top Kummer quotient. It is independent of the higher coordinate evaluation in AP38, of a choice of nonzero cyclotomic constant, and of a logarithmic support comparison.

## From the reference-corrected quotient to a commutator

Let Γ be the absolute Galois group over the algebraic union of the 5-power cyclotomic fields of ℚ₅. Use compatible roots with a fixed Tate generator. Take σ,τ in Γ whose Kummer translations on 5 and 6 are (1,0),(0,1). They exist by [AP161 §3](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/d7b5a1c8e77d223c73793afb0aead2520bb31c1f/research/additive-period-geometry/97-filtered-joint-carrying-and-uniform-matching-bound.md). Equivalently, no nontrivial mod-five rational combination of the two radicals acquires a fifth root in the cyclotomic field by the degree argument of [Round 19](../019/Moment.md), and the closed image is then the full lattice. Let h=στσ^(-1)τ^(-1). It fixes all rational 5-adic radicals in question and belongs to the subgroup J of [Round 19](../019/Infinite.md).

At endpoint i set t=t_i, d=ord₅(t), q=t². On Γ choose Tate top X and bottom Y, with X↦X+χ_q Y for the Kummer translation χ_q. The final twist is trivial there. For a rational cocycle with coefficients in Sym⁴(1), write z₀ and z₁ for the coefficients at X⁴ and X³Y. The cocycle identity gives

    z₁(gh)=z₁(g)+z₁(h)+4χ_q(g)z₀(h).

Consequently its first-bottom value at the commutator is 4 times the determinant of χ_q and z₀ on σ,τ. No choice of a cochain lift enters because h acts trivially. The top quotient of a rational local class has valuation ρd and principal logarithm L in [AP35](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/d7b5a1c8e77d223c73793afb0aead2520bb31c1f/research/additive-period-geometry/18-all-cusp-exterior.md) notation. Its two Kummer coordinates are ρd,L/log₅(6). Hence the desired linear functional is exactly

    D_i(z)=8d Z_i(z)/log₅(6),    Z_i=L−ρ log₅(t).

Using the inverse commutator or an opposite Tate translation convention changes the corresponding sign. In particular the determinant subtracts the actual reference term. AP42a's constant bottom class cannot contribute to this first-bottom coordinate. Changing σ,τ to another simultaneous integral translation basis multiplies the determinant by a unit.

## Three independent columns

Write F=F₄(t) for the odd series, H₂=H₄(t²), H₄'=H₄(t⁴) in AP35 notation (the subscripts 2 and 4 here indicate the input power). Using [AP19](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/d7b5a1c8e77d223c73793afb0aead2520bb31c1f/research/additive-period-geometry/09-eisenstein-arithmetic-lattice.md), the constants are

    b₄=−4/189,    r₄=−31/32,    α=−24,    β=252/5,

where α=1/(b₄(1−r₄)), β=1/(b₄(1+2r₄)). Applying AP35 (35.1) gives

    Z_i(ξ)=±16 F,   Z_i(η)=−252 H₂,   Z_i(κ)=264 H₂−384 H₄'.

For example the isolated raw term is (16/3)(−H₂+H₄'), the moving sum is (H₂−16H₄')/3. Multiplying twice the isolated term minus the moving sum by α gives the last formula. Thus the column change from (±F,H₂,H₄') to (ξ,η,κ) is integral unimodular at five. In particular the denominator in β has canceled before taking elementary divisors.

These three series have orders d, 2d, 4d. For each, the first term has coefficient one, and a term with index m≥2 at input order e≥1 has order ≥me−ord₅(m)>e. Row i contributes an additional ord₅(d)−1 from D_i. The entry orders after the column change to the three series are therefore

    depth 1     0   1   3
    depth 2     1   3   7
    depth 5     5  10  20

The least entry order is zero. The least two-row minor order is 2, attained by the first two columns on the first two rows. The determinant has order 3+3+5=11, with a unique least product by strict rearrangement. These statements are independent of the moving signs. Thus the matrix on the full indexed lattice has Smith exponents (0,2,9). The change from (g_a,g_b,g_c) to (ξ,η,κ) has determinant of absolute value six, a unit.

On the two marked columns (η,v) the least entry order remains zero. Their first two rows give a minor of order 2, because the ξ coefficient of v is a unit and the κ coefficient is divisible by five. Inserting ξ as a third column costs one further factor of five in the determinant since ord₅(215)=1. The three columns (η,v,ξ) have exponents (0,2,10).

## Residual size and meaning

In ℤ₅³ modulo the saturation of the two marked image columns the image of ξ has order of divisibility exactly 10. Indeed the primitive integral row annihilating the two marks is their cross product divided by 5² up to a unit, and evaluation is the three-column determinant divided by 5². For the unit-coordinate representative ξ/(−215) of RA157 the corresponding rational evaluation has valuation 9. This argument uses the specified indexed representative and does not require the formal boundary projector to exist. No simultaneous rational subtraction of the two marked columns can erase ξ on all three tests. The same statement holds for nonzero multiples after changing the test by an invertible row transformation over ℚ₅. Noninvertible operations and independent subtraction coefficients at each endpoint require separate analysis.

This is a local linear separation on actual generic Kummer quotients with fixed labels. The three rows have not been identified with arbitrary maps of supported gauges. A valuation of 9 in this target is a measurement of divisibility, not an independent global degree bound.
