# AT-1 at 5: the alternating class retains the full positive image

**Result.** Assume [AP42a (42.1–2)](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/d7b5a1c8e77d223c73793afb0aead2520bb31c1f/research/additive-period-geometry/23-higher-boundary-detector.md) in rational Galois cohomology with its stated normalization. On the subgroup J of [round 019](../019/Infinite.md) the actual alternating class for the globally selected channel a has image

    0 ⊕ Z₅⁴

in the compatible ordinary symmetric Tate coordinates. The same is true for the alternative channel c moving difference. These are different classes. At this place the selected a calculation requires the cyclotomic constant and the sum reference. The apparent fifth denominator in the reference cancels on J. The argument is generic and uses no filtered evaluation from AP38.

## Labels and orientation

For AT-1 use (a,b,c)=(96,119,215) and λ=96/215. [AP19a](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/d7b5a1c8e77d223c73793afb0aead2520bb31c1f/research/additive-period-geometry/09-eisenstein-arithmetic-lattice.md) assigns the global labels a,b,c to the points at abscissae 1,0,λ. The small parameter at 5 is x=1/λ=215/96, as in [AKS22](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a8adec04d058dcc97df31891845b288eeced5bef/research/grh-comparison/87-three-channel-kummer-compression.md). Rescaling abscissae by 1/λ sends the three points to x,0,1. The locally isolated point is c. The global selection s=min(a,b) in [AP29](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/d7b5a1c8e77d223c73793afb0aead2520bb31c1f/research/additive-period-geometry/14-collision-kummer-logarithm.md) is a.

More precisely, for AP171's t=x/16+O(x²), the local Tate positions of (a,b,c) are (−t,+t,−1). Indeed AP19's Tate abscissae satisfy X(±t)=±2t+O(t²) and X(−1)=−1/4+O(t²). Putting +t at zero and −1 at one gives the other abscissa 16t+O(t²). The reversed order would give −16t+O(t²), impossible at 5. The sign of the quadratic twist does not affect these points or the fourth symmetric power. Write E₀,E₊,E₋ for the local classes at −1,+t,−t. In particular E₀ is **not** the global class at abscissa zero. The local point labels also differ from the three deformation indices *,0,1.

Use the [cyclic convention CB36](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a8adec04d058dcc97df31891845b288eeced5bef/research/grh-comparison/21-all-channel-exterior-switching.md): ξₐ=γ_b−γ_c, ξ_c=γ_a−γ_b, η=γ_a+γ_b+γ_c. Here γ are the normalized AP19 residue coordinates. The local normalized valuation ρ at 5 reads the c coordinate, so ρ(η)=1, ρ(ξₐ)=−1 and ρ(ξ_c)=0. The [AP35](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/d7b5a1c8e77d223c73793afb0aead2520bb31c1f/research/additive-period-geometry/18-all-cusp-exterior.md) alternating output on η∧ξₐ is

    Zₐ = ξₐ−ρ(ξₐ)η = ξₐ+η.

AP42b's isolated-minus-moving orientation uses −Zₐ with moving sign +. Reversing the exterior orientation negates the output and preserves the image.

## Constants and two distinct references

By AP19b, B₆=1/42 gives

    b₄=−4/189,      r₄=−31/32,
    1/[b₄(1−r₄)]=−24,      1/[b₄(1+2r₄)]=252/5.

Thus the AP29 scalar u₄ is −16. For the local moving difference normalized in the + then − order, [AP34b](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/d7b5a1c8e77d223c73793afb0aead2520bb31c1f/research/additive-period-geometry/17-full-tate-moment-comparison.md) gives

    −24(E₊−E₋) = (G⁺−G⁻)/4 = −ξ_c.

So [Infinite.md](../019/Infinite.md) transfers immediately to ξ_c. For the actual selected a one has instead

    ξₐ = 24(E₀−E₊),       η = (252/5)(E₀+E₊+E₋).

Write R for AP42a's half augmentation connecting class. It vanishes on J because the Tate extension splits there with trivial action. Before restriction the R coefficients of ξₐ and η are −1 and +1 respectively. They cancel in Zₐ. The sum reference η does **not** reduce formally to R. With C=−c̃₅(−1)/96 the AP42 cyclotomic bottom term, its coefficient in Zₐ is 24+252/5=372/5, the negative of AP42b's ψ₀. No cyclotomic term occurs in ξ_c.

## Removing the denominator on J

Let P_l^ε denote the single positive-index pushed moment in AP42a (42.2), without the factor two of the raw g-moment. On J write P_l=P_l^+. These are integral character vectors by the finite Kummer definition. At M=5^n take c_M^M=t and ζ=ζ_M compatibly as in round 019. The jth coordinate is the Kummer character of the product of the factors 1−ε c_M^l ζ^i with exponents i^j, multiplied by

    A_j l^(4−j),     A_j=binom(4,j) 2^(4−j) 4^j.

Here i^0=1. This is the finite model of AP34b's top 2l and bottom 4, including even l. Multiplication of the two signed factors gives 1−c_M^(2l)ζ^(2i). Reindexing by 2i and using the top factor at 2l gives the exact identity on J

    P_l + P_l^− = P_(2l)/16.

This is valid modulo each M since 2 is a unit. The finite sums truncate by AP34b's bound l/M>n+1/4, so regrouping the infinite sums is valid. The three positive-order sums in AP42a, before their common scalar −1/48, add up to

    Σ_{l odd} P_(2l)/16 + Σ_{l even} (P_(2l)/16−P_l)
      = −(15/16) Σ_{l even} P_l.

The remaining c̃₅(−1) is also divisible by 5 **on J**. At M=5 the roots of −1 are −ζ^i, and the zero-order moment has fourth-power weights (4i)^4. Modulo 5 these are one for i≠0 and zero at zero. The Kummer unit is therefore ∏_{i=1}^4 (1+ζ^i)=Φ₅(−1)=1. This proves divisibility of the continuous Z₅-valued character in the chosen basis. It does not assert divisibility of the global cohomology class. On J its quotient by 5 is fixed by radical translations over F∞ since the higher zero-row units all belong to the cyclotomic field and the target is torsion-free.

Consequently the exact restriction formulas are

    η|J = (63/64) Σ_{l even} P_l − (21/40)c̃₅(−1),
    Zₐ|J = (1/2) Σ_{l odd} P_l − (1/2) Σ_{l even} P_l^−
             + (63/64) Σ_{l even} P_l − (31/40)c̃₅(−1).

The bottom term is placed only in j=4. Both vectors are integral on J. Every j=0 coordinate vanishes because the norm units 1−εt^l have all required roots in L∞ by [Rank.md](../019/Rank.md). In particular the pole in the sum normalization does not enlarge the image beyond the positive integral lattice.

## Independence after the subtraction

Use M=5, F∞ and L∞ from Infinite.md. The field K=F∞(c₅) is cyclic of degree five. Choose σ over F∞ acting by c₅↦ζ₅ c₅ and extend it to L∞. It acts on the Kummer coordinates by translating i by l and fixes the divided cyclotomic character. This last assertion can also be read as conjugation on J by a lift of σ: each finite undivided cyclotomic character is fixed, hence so is the divided continuous one.

For Zₐ the surviving positive rows have l=1,…,6. Denote the coefficients in the displayed sums by w_(l,ε), reduced modulo five and represented by integers. In particular w_(1,+)=1/2 modulo five and no other signed row has l=1. With H_(l,ε,j) as in [Signed.md](../019/Signed.md), put

    H = ∏ H_(l,ε,1)^(w_(l,ε) l³),
    d = ∏ (1−εt^l)^(w_(l,ε) l⁴).

Then σH/H=Q⁵/d for some Q in K. The only depth-one term is l=1, so d≡1−w_(1,+)t modulo 25, of exact principal-unit depth one. By the field argument of [the infinite review](../019/infinite-review.md), t and d are independent modulo fifth powers over F∞, and d has no fifth root in K. If H were a fifth power in L∞, the abelian action of Gal(L∞/F∞) would place σ(H^(1/5))/H^(1/5) in K, contradicting the shift identity. Thus the Kummer character of H on J is nonzero.

For each j=1,…,4 apply (σ−1)^(j−1) to the jth coordinate modulo five. The result is A_j (−1)^(j−1) j! times that same nonzero character. Constants from the finite differences vanish by the norm-unit observation. The extra cyclotomic term in j=4 is killed by the first difference. The next difference kills each resulting character. A relation with largest index j is therefore impossible. The simultaneous image modulo five is the full four-dimensional space. Choosing four lifts of basis vectors and using compactness of J gives the full positive Z₅ lattice as in Infinite.md.

These are restrictions of rational local classes with explicitly integral images. They do not identify a global integral lattice or the order of a logarithmically supported lift. The actual globally selected output uses Zₐ, and the signed moving result alone would only have certified ξ_c. No conclusion about cancellation between different Frobenius endpoints follows.

I checked the rational multipliers and the doubling congruence for every i modulo 5, 25 and 125, for l=1 through 19 and j=0 through 4, in a capped integer run. The proof uses AP42a as an input, independently of its filtered-coordinate formulas.
