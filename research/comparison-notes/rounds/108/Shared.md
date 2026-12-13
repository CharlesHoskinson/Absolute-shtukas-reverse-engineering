# Tame dyadic depth two in arbitrary rank

Local argument awaiting independent review. Use the fixed plane and metric of [IR71](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/c0777599c9e5f6b68bff51d41717416fa0e3adf7/research/independent/73-absolute-planes.md). Let the dyadic source be arbitrary, let the relative ramification index b be odd and let E be the absolute ramification index upstairs. Then the decrease of the normalized extra index at depth two is at most

    r(b−1)/(2E).

Thus the discriminant pays the full gain. This removes both dimension and congruence restrictions from [the component estimate](../107/Tame.md). Together with IR71 (18) this gives nonincrease of full degree for levels of dyadic valuation two when every relative dyadic extension is tame. [IR73](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/c0777599c9e5f6b68bff51d41717416fa0e3adf7/research/independent/75-free-envelope.md) covers all depths at sources unramified above two.

## One residue layer across all stages

After the unramified step write C for the lower ring, π for its uniformizer, q₀ for the residue cardinality, Π for the split plane quotient with target Cᵐ. For i≥1 let Rᵢ be the additive group of bottom discrepancies Πx₀ from order elements x in Mᵢ(C)ⁿ lying in the plane on every ghost above the bottom. It contains 2ⁱ Cᵐ by Vⁱ. Write

    Lᵢ = (2ⁱ/π) Cᵐ,
    dᵢ = log_(q₀) |(Rᵢ ∩ Lᵢ)/2ⁱ Cᵐ|.

Two facts suffice.

1. **Nesting.** The discrepancies with zero top are exactly 2Rᵢ₋₁ by the top kernel V, with R₀=Cᵐ. Thus multiplication by two embeds the preceding residue group in the next one.
2. **Size.** We have dᵢ ≤ min(m,ir). Indeed Rᵢ is contained in the C-lattice Qᵢ=ΠBᵢ(0)Cⁿ of IR71 (7). Apply that lemma over the algebraic closure to the same lifts and intersect back with Cᵐ, using elementary divisors. By recursion (2), Bᵢ(0) is a product of i integral matrices each followed by diag(Iᵣ,2Iₘ). Write the diagonal as 2I minus the rank r projection onto the first block. Expand at the rightmost projection in each term. The term without projections is divisible by 2ⁱ. For each position of the rightmost projection the sum factors through Cʳ, since the earlier factors can be kept intact. Hence modulo 2ⁱ the image of ΠBᵢ(0) is generated over C by at most ir elements. Its subgroup killed by π has residue dimension at most ir by the elementary divisor theorem. This bounds the cardinality of the indicated additive group even without C-linearity of Rᵢ.

## Which components use the layer?

Write zᵇ=π upstairs. At stage i use [the additive splitting](../107/Tame.md) by the top power zᵏ. For 2^(i−1) k < b ≤ 2ⁱ k, dividing out the successive powers z^(2^s k) gives the base order plus arbitrary Lᵢ corrections in the bottom coordinates before projection, with m replaced by n. Indeed only the generator Vⁱ wraps, and it contributes exactly 2ⁱ/π times any base vector. Scalar division on each ghost preserves the plane equations.

Consequently the gain of that component is exactly dᵢ−dᵢ₋₁, with d₀=0. To see this, take base lifts satisfying all upper equations with bottom discrepancy in Lᵢ. Map their tops to the discrepancy modulo 2Rᵢ₋₁. This is well defined by nesting and is onto the image of Rᵢ ∩ Lᵢ. Its kernel consists of the base admissible tops, since one may subtract a zero-top lift to cancel any discrepancy in 2Rᵢ₋₁. The image has cardinality q₀^(dᵢ−dᵢ₋₁) because Lᵢ=2Lᵢ₋₁ for i≥2. For i=1 the denominator is 2Cᵐ. Residue fields coincide so these logarithms give the lengths in upstairs units.

## Summing

Set h=(b−1)/2 and s=⌈b/2⌉−⌈b/4⌉, so 0≤s≤h. The h first-stage high components each contribute g=d₁. At stage two the s intermediate components each contribute t=d₂−d₁ and the h high components contribute at most 2r each by the top rank bound of round 107. Lower components contribute zero. Since g≤r and g+t≤2r,

    G₁+G₂ ≤ hg + st + 2hr ≤ 4hr = 2r(b−1).

Divide by 4E. The relative different has exponent b−1, proving the claim. At subsequent stages the same telescoping controls components where only the bottom wraps. Components with several wrapped ghosts still require an estimate.

## Checks and failed shortcut

[Lean](../../formal/TameBudget.lean) verifies only the final inequality. [The computation](check.py) works with additive projected generators modulo four, measures d₁ and d₂ by removing the bottom residue layer and compares total indices with direct ghost matrices. The output records g, t and the remaining high gain u for cubic towers.

A possible shortcut bounds g by the residual rank of B^[2]−B. For π²=2 and B=(π,0,0)ᵀ that rank is zero, but the first discrepancy π²−π has valuation one, giving g=1. V sends the earlier discrepancy to a zero-top lift. Its role is to supply the denominator in the quotient, not an injection into top coordinates. The argument above uses the integral Qᵢ bound instead.
