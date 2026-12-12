# Rational rank of the mixed localization kernel

**Audit.** [Reduction](Reduction.md) is valid on the stated AP70 and CB98 lattices. The relevant pure dual condition is vanishing at every place **other than p**. The primal condition is vanishing at p alone. Reversing the two gives a different rank problem.

Use the notation of Reduction, with mixed free localization f and H=ker f. Write V for the pure rational coefficient, Vᴰ its Tate dual, k for the even weight, and N for the number of active finite places, including the active coefficient prime p. Use the common finite S and the local hypotheses and rational duality of [CB51–52](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a8adec04d058dcc97df31891845b288eeced5bef/research/grh-comparison/30-dual-reciprocity-and-relaxed-selmer.md) and [CB63](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a8adec04d058dcc97df31891845b288eeced5bef/research/grh-comparison/38-selmer-ranks-integral-defect.md). Let u,u_D be the dimensions of the pure all-local fine kernels for V,Vᴰ respectively. Define

    Y = ker[H¹(G_S,Vᴰ) → ⊕_{v≠p} H¹(ℚ_v,Vᴰ)],
    y = dim Y,       q = dim loc_p Y = y−u_D.

Then the exact equalities are

    rank λ = k+2−q,
    rank H = N−1−k/2+y
           = u+N−1−rank(loc_off on H¹(G_S,Vᴰ)).

In particular

    max(u, N−1−k/2+u_D) ≤ rank H ≤ u+N−1.

At weight four this forces rank at least N−3 even with both pure fine ranks zero. For N≥4, injectivity of rational mixed localization is therefore impossible at this weight. Equality with the lower bound N−1−k/2+u_D holds exactly when Y is the dual fine kernel, equivalently λ is surjective rationally. Vanishing of the dual all-local kernel alone does not imply that equality.

## Lattice reduction

For either the global or the p-local AP70 sequence the map from mixed H¹ to H¹ of the two trivial tops has torsion-free target. Its kernel on free images is precisely the image of integral pure H¹ by the long exact sequence. The kernel of the map from the pure free image is the intersection with the rational connecting plane, since mapping to torsion is equivalent to rational vanishing. This proves saturation in the mixed free group even if the cleared marks themselves fail to be primitive.

A global correcting class whose top characters vanish at p has identically zero top characters. Indeed outside p the inertia image in ℤ_p is zero by local class field theory and torsion freeness. The remaining everywhere unramified reductions over ℚ vanish by the discriminant bound. Thus every corrector lifts to pure global cohomology. Conversely every such lift has zero mixed free image away from p because η already spans every nonzero pure off-p local H¹. In particular the exponent test in Reduction uses λA+(B∩P), independent of the lift of w. One should not impose integral vanishing of the pure off-p valuations.

Rationally H identifies with λ⁻¹(P)/E. Since λ maps E isomorphically onto P, subtraction of the unique matching element of E identifies this quotient with ker λ. This last identification is rational. It does not supply an integral inverse to localization on the marked planes.

## Dual derivation and sharper bounds

Write B₀=B[1/p], O=⊕_{v≠p} H¹(ℚ_v,V). Their dimensions are k+2 and N−1. Denote the full pure localization images by J in B₀⊕O and Jᴰ in the dual local space. Rational Poitou–Tate gives Jᴰ=J^⊥. An element in B₀* annihilates λA[1/p] exactly when its extension by zero off p belongs to Jᴰ. This is exactly loc_p Y. Hence rank λ=k+2−q. Subtract from CB63.1's dimension N+k/2+1+u_D to get the first rank formula. Alternatively,

    0 → pure fine kernel → H[1/p] → (pr_off Jᴰ)^⊥ in O → 0

is exact by the same orthogonality. The rank bounds follow because loc_off on the dual has rank at most both N−1 and k/2+u−u_D. This derivation does not require surjectivity of either off-p row system.

For a sharper interval using the actual primal rows, let ρ=rank R_off=N−1−D_off, C=loc_p(ker R_off), and W the rank-three localized indexed span of CB63 under AP65. Put c=dim C and l=dim(C∩W). The exact interval from these dimension data is

    max(u, N−1−k/2+u_D) ≤ rank H ≤ u+ρ−(3−l).

Indeed J contains C⊕0, and for each point in pr_off J the p-coordinate is well-defined modulo C. This gives a map θ:pr_off J→B₀/C with image λA[1/p]/C and kernel identified with J∩(0⊕O). Its rank lies between 3−l and min(ρ,k+2−c), since its image contains (W+C)/C. Hence rank H=u+ρ−rank θ. Substitution of c=k/2+2+u_D−u+D_off recovers the stated lower bound. Without W one still has the upper bound u+ρ.

These bounds are sharp as dimension constraints. With the indexed row values fixed, the map θ is prescribed on the off-p image of the indexed span. Its prescribed image is precisely (W+C)/C. If that off-p image has dimension r₀, the maximum possible rank of θ tightens to min(k+2−c,3−l+ρ−r₀). Consequently the lower bound can also include u+r₀−(3−l). To see sharpness, extend the prescribed map on a complementary basis by zero for the minimum, or by as many independent new targets as possible for the maximum. The inverse image of its graph modulo C gives a subspace J with those data and its annihilator gives the dual subspace. This establishes sharpness at the level of linear algebra only. Here r₀ counts the channels with an off-p witness by AP19. If all three have such witnesses the extra lower bound is u+l.

No rational rank statement decides the integral elementary divisors of λA+(B∩P), or the position of the particular primitive w in the resulting finite quotient.
