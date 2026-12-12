# A first reduction of the localization rank

Internally checked in [Rank](Rank.md) and [Dual](Dual.md). Assume the rational local descriptions of [CB51](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a8adec04d058dcc97df31891845b288eeced5bef/research/grh-comparison/30-dual-reciprocity-and-relaxed-selmer.md) and the two globally and locally independent marks at p in AP70. Use G,L,f of [Round 25](../025/Result.md) for the mixed coefficient. Write A for global pure integral H¹ modulo torsion, B for the analogous pure lattice at p, P for the local rational marked plane, and E for the global rational marked plane. Let λ:A→B be localization.

Then for fz₀=p^j w on the indexed line, the exact exponent m is the smallest b≥0 such that

    p^b ŵ ∈ λA + (P ∩ B),

where ŵ lifts the p component of w in B. No vanishing of the pure off-p valuation rows is imposed.

Indeed the local integral mixed sequence injects the quotient of B by the saturated marks into local mixed free H¹ with free cokernel, a subgroup of H¹ of two trivial tops. Thus w lifts since p^j w comes from pure cohomology. A global solution f y=p^b w has top characters vanishing locally at p. A continuous additive ℤ_p character of the rational Galois group trivial at p is zero. At every other finite prime its inertia image vanishes by local class field theory since the local units have only finite pro-p quotient there. At infinity the image vanishes by torsion freeness. There is no everywhere unramified nontrivial finite extension of ℚ by the discriminant bound, so all finite reductions vanish. The mixed long exact sequence now lifts y integrally to pure cohomology. Conversely every pure class has zero off-p **free mixed** image by CB51 since the local pure rational line there, when nonzero, is already spanned by η. This proves both directions.

Thus the kernel rank equals dim A[1/p] − rank λ − 2 + dim P, since P=λE and dim E=2. In particular it is simply the nullity of pure localization at p alone. The initial argument suggests a maximal minor saturation test on the correct lattice. Its identification with CB63's pure off-row kernel is unjustified. Also an integral functional killing an entire lattice kills its saturation. A detector of a nonzero class in a finite quotient requires torsion values, possibly beyond mod p. The unknown input is now the actual integral image of λ. This deduction gives no estimate of that image.
