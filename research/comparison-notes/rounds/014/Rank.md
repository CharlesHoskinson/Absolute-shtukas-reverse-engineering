# How much of the first-order defect survives mixing?

Work at a point with the hypotheses in [the pointwise review](point-review.md) and t<min(v,h), so the normalized first obstruction exists. Project to the square-zero quotient T₁. Modulo r, the unscaled residue operator after removing ν is D_j=ℓ V∂_V−jV on W-degree j, with ℓ equal to 0 or 1. Write f=V^M−ā and k for the residue field. The strict and square-zero spaces in each summand are

    A=k[V]/(f),       B=k[V]/(f²).

Here V is invertible. In B the kernel is fA. The commutator of any k-linear section is a map from M copies of A to M copies of fA. These are precisely the possible leading defects of the integral sections on this quotient. Indeed the monomial splitting plus arbitrary f times a residue matrix lifts to an integral base-linear section by lifting its entries. The derivative of the parameter contributes nothing at the normalized layer.

**Claim.** The minimum k-rank is M/p allowing arbitrary mixing. It is M−M/p when the section respects W-degree, as does the monomial section. Both minima can preserve the unit. This concerns the leading layer only, and no multiplicative or higher homotopy compatibility is imposed.

## Lower bound

Group indices j by residue modulo p. In a nonzero residue class c there are m=M/p copies. Restrict the input to this group and project the output to the same group. The result remains a section. Denote the operators on domain and codomain by D_A and D_B. The polynomial

    P(X)=(X^p−ℓ^(p−1)X)^(M/p)

satisfies P(D)=−cV^M. For ℓ=0 this is the immediate power identity. For ℓ=1 apply the successive factors D−(i+s) for s=0,...,p−1 to V^i. Each contributes multiplication by −cV, giving −cV^p. Thus P(D_A)=−cā and P(D_B)=−c(ā+f).

For a section s let E=D_B s−s D_A. Then P(D_B)s−sP(D_A)=−c f s has rank mM. By telescoping powers its image is contained in the sum of D_B^i im E for i from 0 to M−1. Thus rank E≥m. With separate W degrees each nonzero summand requires rank one. The monomial lift has exactly this rank on each, with only the last power of V producing −c f. It is horizontal on j divisible by p at this layer.

## Sharpness with mixing

In monomial coordinates identify fA with A. A correction to the section by an arbitrary kernel matrix X changes the defect block from source residue c to target residue d by

    D_d X − X D_c.

For d≠c this linear operator is invertible. Its kernel is zero by applying P on both sides, since the actions are now on A and −dā≠−cā. The source and target of the linear operator have equal finite dimensions.

Label the m copies in each nonzero class in the same order. For an input in group c with component polynomials y_{c,k}, form the m scalars −Σ_c c [V^(M−1)] y_{c,k}. Output these as constant coefficients in every nonzero group, with zero output in group zero. This has exactly rank m and agrees on each diagonal group with the monomial defect. The off-diagonal differences are attainable by the invertible operators just proved. No change uses the degree-zero input, so the splitting still preserves the unit. This proves sharpness on the square-zero quotient. The next argument lifts this rank conclusion to the full exceptional module.

## Extension to the full exceptional module

The same sharp rank m is attained in the full reduced E-coordinate, before passing to f². Here the target of a correction X is the Laurent polynomial ring in V with basis symbol W^j. The operator on the f factor adds nothing after normalization and reduction since M²/b vanishes modulo r. Put Y=V^M and let

    χ(Y)= ∏_{t∈F_p^×, t≠1} (Y−tā)/(ā−tā).

Thus χ(ā)=1 and χ(tā)=0 at the other indicated values. Multiply every output of the rank m witness above by this same polynomial. For a c to d block with c,d nonzero and matching copy label, the required change from the monomial defect is

    −c (χ(Y)−[c=d]) [V^(M−1)].

Its polynomial coefficient is divisible by cā−dY. For L(X)=D_d X−X D_c on maps from the strict space to the Laurent ring one has

    P(L)X=(cā−dY)X,

by the commuting left and right actions and the p-power identity. Multiplication by Y commutes with D_d. Divide the required change by the scalar polynomial cā−dY, then apply L^(M−1)−ℓ^(p−1)L^(M/p−1) to that map. This constructs an integral residue correction with the desired defect. All other blocks need zero change. Lifting its finitely many coefficients gives an allowed base-linear section. The lower bound persists by projection to the square-zero quotient. This construction is for the leading layer, not a claim of equality of elementary divisors over the unreduced DVR.
