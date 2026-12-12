# Review of the ordinary integrated moment order

**Verdict.** Moment.md proves exact order M for every positive-bottom component of each specified sign separately, assuming the ordinary generic realization and trace compatibilities in AP164–166, AP171 and AP177. The argument is valid on the stated splitting atlas. At the marked point the second branch of its difference argument, where the zeroth moment vanishes modulo fifth powers in L, actually applies. The four positive Kummer moments are independent after trivializing their additional Tate twists.

## Field audit

I used [AP171](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/d7b5a1c8e77d223c73793afb0aead2520bb31c1f/research/additive-period-geometry/105-five-finite-gauge-and-exterior-defect.md) at z=0. The three u_i are units in Q₅ by the inverse half-nome contraction. Here “rational 5-adic” only requires membership in Q₅. After choosing one geometric component of the coefficient atlas, r and T_i satisfy r^M=5 and T_i^M=u_i². Adjoining them to F=Q₅(ζ_M) is a finite abelian Galois extension because it contains all conjugates and the diagonal root ratios give an injection into a product of μ_M. This reasoning is over F. It does not require the radical extension over Q₅ to be abelian or the atlas to be a field before specialization.

Restriction on fifth-power classes from Q₅ to F is injective. If a non-fifth-power acquires a fifth root, its root field has degree five by the norm argument. As a subfield of the cyclotomic abelian extension it is normal and thus contains all roots of the irreducible binomial. Their ratios would give μ₅, impossible by the degree-four cyclotomic extension (shift Φ₅ by one for Eisenstein). Over Q₅ the valuation of a=ε5u and the nonzero first principal-unit digit of d=1−a prove independence. This proves independence over F, even when M=25.

With c^M=a the Galois group of F(c)/F embeds in μ_M. Any proper subgroup fixes c^(M/5), contradicting the non-fifth-power test. Thus a generator acting by ζ_M exists and extends to σ on L. If a fifth root of d lay in F(c), dividing by a suitable c^(kM/5) would make it σ-fixed and contradict independence. In contrast d can acquire a fifth root in L. The proof handles precisely that distinction: if H₁=y⁵ in L, every τ fixing F(c) sends y to a fifth-root multiple, so σy/y is τ-fixed by commutativity. The shift ratio is x₀^M/d, with exponent M−1 at x₀ and −1 elsewhere. Hence x₀^(M/5)/(σy/y) would be a fifth root of d in F(c). The sign and the wrap are both correct.

## A sharper check at this marked point

For t=5u the AP171 equation reads

    u=(43/(96·16)) f(t)^(−8),   f(t)≡(1+t²)/(1+t) mod 125.

All omitted factors start at degree three. Starting at t=0 and iterating gives u≡48 modulo 125, as one can also check by substituting t≡115 directly and using the contraction. Thus u⁴≡41, d₊≡11≡(u⁴)^4 and d₋≡116≡(u⁴)^6 modulo 125. Every element of 1+125 Z₅ is a 25th power in 1+5 Z₅. Indeed raising 1+5^m z to the fifth power gives 1+5^(m+1)z modulo 5^(m+2) for m≥1. Successive digit lifting proves surjectivity onto 1+5^(m+1) Z₅, and two steps give the claim. Since U=T_*^((M+1)/2)/u has U^M=u, this proves d is already an Mth power in L for either sign and either precision. This is compatible with its non-fifth-power status in F(c).

Modulo fifth powers the cyclic differences of the exponents are the ordinary backward shifts minus the identity because 5 divides M. With [d]=0, the operator (σ−1)^(j−1) sends [H_j] to (−1)^(j−1)j![H₁] and annihilates the lower positive moments. A highest-index argument therefore proves linear independence for j=1 through 4. Independence also holds over Z/M in the Mth-power quotient. For M=25 reduce a relation modulo fifth powers first. The coefficients must all be divisible by 5. If the remaining product U₀ satisfies U₀⁵=y²⁵, then U₀/y⁵ lies in μ₅⊂L^×5, and the same independence forces the remaining coefficients divisible by 5. This comparison of moments uses the chosen Tate bases and does not claim an intrinsic direct-sum splitting on the unsplit chart.

## Trace and scope

[AP164 and AP166](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/d7b5a1c8e77d223c73793afb0aead2520bb31c1f/research/additive-period-geometry/100-finite-power-row-gauge-transfer.md) supply the ordinary projected coefficient trace with the finite étale normalization on generic realization. The splitting U²=T_* gives η=S⁴ for both signs, since ε⁴=1. Under ζ_M the point η on sheet i has additive coordinate 4i. AP171's symmetric-four expansion gives precisely the multiplier binom(4,j)2^(4−j)4^j. Each is a unit at 5, and summing the sheet Kummer classes gives the stated product with exponents i^j. There is no division by the degree. No root trivializing the final Kummer factor is included by assumption. A single such generic image of order M forces order M in the corresponding finite syntomic group because it is killed by M. Generic injectivity is unnecessary.

[AP177 §§2–3](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/d7b5a1c8e77d223c73793afb0aead2520bb31c1f/research/additive-period-geometry/110-ambient-blowup-supported-row-transfer.md) identifies forgetting ordinary support and oriented total integration with that monic trace on the pulled-back coefficient. Thus the supported source class must also have order M. This does not give an order on the AP176 overlap class, the signed sum or the logarithmically supported lift. Changes of coefficient frame may mix the displayed components.

I checked the cyclic difference identities through j=4 at M=5,25, all four unit multipliers, and the marked unit and both sign congruences modulo 125 using capped integer arithmetic. These checks supplement the proof.
