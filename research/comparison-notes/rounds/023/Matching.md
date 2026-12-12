# Exact mixed enlargement and elementary nonvanishing at five

Use [Round 22](../022/Result.md) at weight four with all three channels active, and write d=ord₅(t)>0, a=ord₅(d). Assume matching powers, meaning t=u^(5^a) in ℚ₅. The deep case below has a≥1. Retain the actual AP42a decomposition, AP35 top formulas, AP70 and CB98. No AP63 period formula, diagonal lattice or absolute lifting theorem is used.

Let Λ be the integral image of pure local H¹ in rational cohomology, L its zero-valuation sublattice, H=X−rZ with r=2n_i/(n_j−n_l) of order d, and Lq the image of L modulo ℚ₅H. Write h=ord_L H, b=ord_Lq Z̄, allowing order infinity for zero. The coordinate f=1 differs from Z̄ by a unit. Then the [CB59](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a8adec04d058dcc97df31891845b288eeced5bef/research/grh-comparison/34-weighted-abundance-mixed-saturation.md) identities hold at this exceptional prime:

    Lmix = Lq + ℤ₅(Z̄/d),
    length(Lmix/Lq) = max(0,a−b),        t₅ = max(a,b),
    ord(η∧H) = h+min(a,b),              ord(η∧H∧Z) = h+a+b

in exterior powers of Λ. For a≥1 all orders are finite. In fact

    0 ≤ b ≤ d−1−h,             a ≤ t₅ ≤ d−1.

If d>5 and a≥1 one can replace the last upper bound by d−1−a. The case d=5 has t₅=1 by [Fifth](../022/Fifth.md). These estimates settle nonvanishing throughout the deep family of [Deep](../022/Deep.md). They leave b as a pure quotient invariant, so the exact enlargement formula alone is not a numerical determination of b.

## Primitive bottom and logarithm test

By Bottom and the AP42a decomposition in [Dual](../021/Dual.md) the class Z is the sum of −31 C/40 and integral even positive moments. Here C is the modified cyclotomic moment before the AP42a scalar. For a≥1 the positive terms vanish modulo 5^a by Deep. The remaining term is primitive in Λ by [Bottom](../022/Bottom.md) because q=t² is a fifth power. In particular the possible order-five torsion in pure H¹ has already been removed in this assertion. Hence Z is primitive in L as well.

Let λ be the top Kummer logarithm divided by five, integral on L. By AP35 the two adjusted logarithms before division have orders d and 2d on X and Z respectively. In the notation of [Round 21](../021/Result.md) their coefficients are ±16 on the odd leading term and −384 on the leading even term, both units. Thus λ(H) has order d−1 and λ(Z) has order 2d−1. In particular h≤d−1. Put H₀=H/5^h. The primitive vector Z cannot be proportional to H₀ because the proportionality would be a unit, whereas their logarithms have distinct orders. More quantitatively, extend H₀ to a lattice basis of L and write Z=cH₀+Z′ with Z′ in the complementary lattice. If b>0 then c is a unit, so λ(Z′) has order d−1−h. This gives b≤d−1−h, also true for b=0. This is the primitive case of the CB39 logarithm argument applied directly at five.

## Exact saturation

For a≥1 the augmentation representative R/d is integral with projected valuation one by Deep, including the binomial denominator at degree five. Take m₀=R/d. Deep also gives

    Z−(31/21)η = −(31/21)R + (3/64) Σ_{l odd positive} P_{2l},

with the sum in 5^a L. Thus η₀=η−dm₀ is congruent to (21/31)Z modulo 5^a L. All congruences here are in integral images, so choices of torsion lifts do not matter. For a=0 one can simply take m₀=η/d since η is integral by the difference and even-class formulas of Round 22. The same congruence modulo L is automatic. In particular no integral assertion about R at a=0 is needed.

Now Λ=ℤ₅m₀⊕L. By AP70 the mixed lattice is the image of Λ modulo η,H. The new generator relative to Lq is −η̄₀/d, equal to a unit times Z̄/d modulo Lq. Extending a primitive vector on the Z̄-line to a basis of Lq gives the two order formulas, with the zero case interpreted directly. In a basis starting with m₀,H₀ the plane minors have common order h+min(a,ord_Lq η̄₀)=h+min(a,b). In the triple minors the valuation component contributes d and the component η̄₀∧Z̄ is divisible by 5^(a+b) because η̄₀−(21/31)Z̄ belongs to 5^a Lq. The minors using m₀ attain order h+a+b. This proves the exterior statements too.

## Extra digit estimate for the odd direction

For d>5 and a≥1, X lies in 5^a L. To check this, repeat the split moment computation in Deep at n=5^a and ζ=ζ_n, now for each odd positive index l and either sign. Set D=ord₅(u)=d/n. The restricted grade j logarithm at summation index m has order at least

    a−1 + mlD − ord₅(m)

by the power-sum bound of Deep. This exceeds a+1/4 if mlD≥2, since m−ord₅(m)≥2 for m≥2. The only residual case m=l=D=1 forces a≥2. Here ζ has exact order n and the sharper derivative bound for j≤4 gives ord₅ S_j(ζ)≥a−4/φ(n)≥a−1/5, more than enough after the depth-one factor. All units being logged have order of deviation at least one. Division of the logarithm by n and exponentiation therefore give nth powers. The cyclotomic restriction injection of Deep applies to every grade including twist four. The odd difference coefficients are units, so X has the asserted divisibility. Since ord₅(r)=d, also h≥a. Finally d≥2a+1 gives max(a,d−1−a)=d−1−a.

For the CRT family of Deep with d=5^a and a≥2 the global exponent a₅ is zero. Its boundary index is therefore finite and between 5^a and 5^(5^a−1−a) inclusive. This elementary upper estimate still grows linearly in d on the logarithmic scale. It provides no sublinear global bound. For a=0 only the saturation identities are claimed here, without a uniform elementary nonvanishing assertion outside the deep fifth-power family.
