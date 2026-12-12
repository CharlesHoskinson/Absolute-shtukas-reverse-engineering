# Review of the odd phases at seven and forty-three

I obtain the two zero bits of [Phases](Phases.md) with the indicated sixteenth-root choice and two ones with its ninth power. This is conditional on the marked Tate model, A210, the full CB77 image and the normalized A238 character pair. I found no inconsistent global sign.

## Frame and orientation

Write C for the actual marked columns in toric-first coordinates. Reduction modulo two is B₀. At seven the bottom right entry of B₀⁻¹C is C₂₂. At forty-three B₀⁻¹ has second row (1,0), so this entry is C₁₂. In either case the sign of the Tate isomorphism can make it 1 modulo four. Now C⁻¹B₀ belongs to the CB77 image. Precomposing the local embedding by an actual global lift puts the entire marked division system in frame B₀, including both halves in [RA198](../029/E27.md). The half points must move with this embedding.

Write the global Weil pairing of the marked columns as ζ₁₆^u and the local standard pairing as ω₁₆^δ with the same universal sign δ at all places. If ζ₁₆ maps to ω₁₆^(1/o), bilinearity gives u/o=δ det B₀. Thus o det B₀ is constant. At seven the A238 filter below makes it 1 modulo eight. The ninth power swaps the two extensions globally and leaves ζ₈ fixed. This explains the simultaneous bit change. In particular local choices of ninth powers cannot be made independently.

## Direct tangent signs

At seven set d=ω+ω⁻¹ and i=ω². From x=((1+u)/(1−u))² at the toric cusp and the tangent numerators x²−λ and (x−1)²−μ one gets

    f₀ ~ (8/D)(1+u²)/(1−u²),   f₁/f₀ ~ 2u/(1+u²).

The inverse quartic offset 3 fixes f₀(A₈)=i to leading order, hence D leads with 8. The three tangent functions at A₈ lead with i,id,id, so the RA198 sign is negative. Its numerator Sλ leads with ζ⁻¹ i(2+d)/d=ζ⁻¹ i(1+d). The denominator at A₁₆ leads with i(1+d). Therefore wλ leads with ζ⁻¹. At B₈ the parameter is t^(1/4) and f₁ leads with 2t^(1/4), consistent with the quartic μ offset 1.

At forty-three put i=ω⁻² and d=ω+ω⁻¹. A238 gives f₀(A₈) leading with (i/2)t^(−1/4) by inverse squaring its λ root. Since h leads with −1/(4t), this fixes D leading with t^(−3/2)/(8i). For u=ω_n t^(−r) with r=1/4 or 1/8 the Tate derivative leads with −ω_n⁻¹ t^r by inversion. The dominant f₁ numerator is ω_n⁻² t^(2r−2)/16. Thus

    f₁ ~ −(i/2)ω_n⁻¹ t^(r−1/2).

At B₈ both a=f₁ and b=f₀ lead with (ω/2)t^(−1/4). In the RA198 formula x−1=a(a+b)(1+εb), the positive sign gives ω³/4=−ω⁻¹/4 at order −3/4, as required. Hence Sμ leads with (ω/d)t^(−1/4). At B₁₆ the numerator above uses ω₁₆²=ω, giving wμ leading with (ω₁₆/d)t^(−1/8). Here ω₁₆ denotes the local Tate root fixed in the marked frame. Changing the global sixteenth root does not replace that parameter.

## Capped arithmetic replay

I independently enumerated the sixteen odd orientations modulo 32 per place in frame B₀. For each I used CP-A43 artin.Tame.leads, the unreduced negative logarithm for λ inverse and both μ quartic offsets over the signed square root. I filtered by the A210 step congruences and binary.allowed. The surviving triples (o modulo eight, A238 inverse eighth offset, μ quartic offset) were exactly (1,7,1) and (7,4,3) respectively. I checked the signed roots against these leads, then applied binary.relation with the tangent offsets above while ranging the unused offset through all multiples of eight in the Frobenius Kummer coordinate. At both primes the result was zero for o det B₀=1 modulo sixteen and one for o det B₀=9. This reuses the supplied finite cocycle and relation routines. It gives no independent check of the primitive or digit.
