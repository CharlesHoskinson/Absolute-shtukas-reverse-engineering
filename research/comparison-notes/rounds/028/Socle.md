# The extra column detects the sum class

Use the AT-1 fiber, weight four, prime two throughout. The inputs are the [theta comparison and indexed calculation](../027/Marks.md), [A210](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/ad742051d4e3005e7faf8f459f7cb9d446658b93/checkpoints/CP-A36-strict-714-stable-rank.md), [CB93](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a8adec04d058dcc97df31891845b288eeced5bef/research/grh-comparison/79-exact-stable-rank-and-coupled-tail.md), and the synchronized spaces U_n in [Round 27](../027/Result.md). Keep T primal, L its integral Tate dual. Let D be the discrete primal fine group with coefficients T[1/2]/T and let B_f be the kernel of localization in global H²(L). These are in perfect duality, of type 16,8,2,2. We use modified real cohomology.

## A rational class in the fine group

Let z be the global rational sum class η viewed modulo the global integral image and then mapped into H¹(T[1/2]/T). It belongs to D. At two this follows from CB76, at each odd place from the unit valuation coordinate and CB51, and at infinity the rational H¹ is zero. By the global lattice calculation z has order two.

More precisely z is the unique nonzero element of 8D. Put λ=96/215, μ=119/215 and x,y the two marked elliptic basis vectors. The integral representative of 2η reduces, modulo integral torsion, to

    (χ_μ+χ_−1)x⁴ + (χ_λ+χ_−1)y⁴.

The two sign terms are integral torsion reductions by the connecting classes in Marks. Under division by two into discrete cohomology they vanish. This last point uses the map from integral cohomology through rational cohomology, so holds even for nonzero reductions of torsion. The remaining residual is exactly β modulo two from A210, lines 78 and 105. Its discrete image is eight times the class represented by 2β modulo 32. That class has order 16 by A210. Thus z=8x₇₁₄.

## Evaluation by the extra column

Choose g∈U₄ with residual c₁ up to global torsion as in Round 27. Write ∂₁₆ for the connecting map to integral H²(L). Local integrality implies ∂₁₆g∈B_f. Its order is exactly 16 since 8∂₁₆g=∂₂(g mod 2) is nonzero by CB93's stable residual description. In the indicated group type every order-16 character is nonzero on 8D, so

    ⟨∂₁₆g,z⟩ = 1/2 in ℚ₂/ℤ₂.

Here is a direct compatibility check for the evaluation. Choose at each place an integral lift t_v of the localization of the rational class η, including zero at infinity. Lift g to a dual integral cochain and use integral local cocycles lifting its local restrictions, adjusting them by coboundaries to agree modulo 16 with the chosen cochain. The global differential divided by 16 and the local differences divided by 16 give a compact lift of ∂₁₆g. The rational class η pairs with its rationalization, which after subtracting the differential of the global cochain divided by 16 is the local boundary of the negative chosen dual cocycles divided by 16. Compatibility of the compact cup with coefficient reduction gives, up to the overall sign,

    ⟨∂₁₆g,z⟩ = (Σ_v inv_v(t_v cup loc_v g))/16 mod ℤ₂.

The left side is independent of compact lift since z is fine. In the rationalized calculation the real term is zero and all local torsion ambiguities disappear. The right side uses finite evaluations as numerators. This realizes the pairing underlying [CB64.4](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a8adec04d058dcc97df31891845b288eeced5bef/research/grh-comparison/38-selmer-ranks-integral-defect.md) with the coefficients exchanged.

Consequently, in the cup convention of [Relations](Relations.md),

    η(g) − (R₃+R₅+R₇+R₁₇+R₄₃)(g) = 8 mod 16.

This includes the odd valuation signs. Reversing the full pairing negates the same order-two answer. It does not determine η(g) by itself. The discrepancy comes from the rational sum class. It is independent of the unknown A244 boundary of the mod-eight reference.
