# The monic trace on a nilpotent power equation

Local deduction on the ordinary base-change and coordinate naturality assumptions of [AP164](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/d7b5a1c8e77d223c73793afb0aead2520bb31c1f/research/additive-period-geometry/100-finite-power-row-gauge-transfer.md). For R=Z/25 and E=R[Z]/Z^m the ordinary trace in any fixed weight and finite coefficient precision is m times restriction along Z=0. We only need the equality on H¹. This statement concerns the unweighted transfer of the entire monic algebra.

## A parameter test

Let R₊=R[t^q : q in Z[1/5], q≥0] and R₊₋ the analogous ring with all exponents. These are ordinary monoid rings, so t has all compatible fifth-power roots. The map on absolute syntomic cohomology from R₊ to R₊₋ is injective, as verified below.

For a class x on E, pull back by Z ↦ tZ and take its monic trace over R₊. After inverting t this agrees with the constant extension of the original trace, since the coordinate change is an isomorphism preserving the normalized trace. By injectivity it already agrees before inversion. Evaluate at t=0. The pullback now factors through Z=0, so the projection formula and trace of 1 give m times the restriction. There is no appeal to homotopy invariance of integral syntomic cohomology.

## Why inversion is injective

Let V₊,V₊₋ be the five-adic completions of the same monoid rings over Z₅, with Frobenius multiplying exponents by five. These are five-torsion-free lifts of perfect rings and hence the corresponding Witt rings. They are flat over Z₅. Inclusion has a continuous Z₅-linear retraction retaining just the terms of nonnegative exponent. It commutes with Frobenius since multiplication by five preserves both signs. This retraction is only a module map.

Apply [AKN, relative prismatic cohomology, Theorem 1.2(3),(7)](https://arxiv.org/abs/2310.12770v2) to the bounded pair (Z₅,R) and these two flat δ-base changes. Derived extension of R gives exactly the two indicated rings. The Nygaard-complete twisted terms in the syntomic fiber are the completed scalar extensions of the corresponding terms over Z₅. For the completion use the filtration in the base-change theorem, level by level before taking limits. The inclusion and its linear retraction act on the coefficient factor in each finite quotient and preserve the filtration. They commute with can and with the divided Frobenius, which uses the Frobenius on that factor. Equivalently this is the scalar extension of the linear inclusion and the Frobenius-semilinear map in the oriented fiber, with the twist pulled from the original pair. One can first apply the projection on the uncompleted filtered terms and then complete. Both maps extend since they preserve every filtration step. This yields a retraction of the fiber as a complex of Z₅-modules and after derived coefficient reduction. The perfect-base comparison identifies these with the absolute complexes. This proves the required injection.

## Consequence for reduction

For m divisible by 25, a power equation Z^m=b over Z₅ with 25 dividing b reduces to the nilpotent equation. By monic base change its trace in weight two with coefficients modulo 25 reduces to zero. By [Reduction](Reduction.md) the trace was already zero over Z₅. The same argument works modulo five when five divides m. The second divisibility condition 25 dividing b is retained in both cases.
