# Review of the equivariant integral lengths

**Verdict.** The graded pointwise formula in round 014 and both jet formulas in round 015/Symmetry.md hold with the stated derivative and chart hypotheses. They measure root-DVR length for a linear section equivariant over the whole input jet. Equivariance of its value only at the central point would leave the higher coefficients unconstrained. Whether the upstream comparison supplies such an equivariant section is a separate question.

## Scheme action and moving coefficients

Use the AHE29 chart in snapshot 3185b14c, file 16. Denote the group variable by ξ to distinguish it from the valuation t. The coaction W ↦ W⊗ξ, V ↦ V⊗1 preserves W^M=1−bV, f, p^v f and f², and respects the inclusions in kernel coordinates. The Hopf algebra is free on 1,ξ,…,ξ^(M−1) by its monic relation. Comparing coefficients on each W^j input forces exactly the W^j summand in the output, including after truncation or reduction modulo r. Neither distinct geometric points nor division by M is used. In characteristic p the field-valued points alone impose no such restriction.

The derivation with ∂ξ=0 commutes with the coaction since W^(1−M)=W/(1−bV). Thus the commutator of an equivariant moving section preserves the grading. A section on the ring modulo z^(k+1) must have every coefficient through z^k in the same degree as its input. The commutator goes to the ring modulo z^k and is base-linear by Leibniz cancellation, hence itself factors through the input modulo z^k. Its image is the direct sum of the individual images. This directness would not follow from projecting the diagonal blocks of an arbitrary mixed map.

## Strict regime

Let 1≤j<M and e=v_p(j). In the notation of rounds 014 and 015, put N_j=M(v−t−e). Only N_j>0 needs a lower bound. For a correction fX in this degree, after normalization by jν the V derivative, W derivative coefficient, f weight and free parameter derivative have respective factors

    M/(jb),    −V/(1−bV),    M²/(jb),    p^h/(jν).

Here the second factor denotes the multiplication term after removing W^j. The first is integral since n−e−v/M≥0. The third has valuation 2n−e−v/M≥n>0 and the fourth has valuation h−t−e=−τ−e>0 by τ+n−1<0. Thus arbitrary integral motion disappears at the leading layer. This uses the fixed frame and scaling of AHE29, including ∂f=p^h c f. The coefficient c on the disk must be p^g times a power-series unit as in Disk.md.

The coordinate identification of jν times the kernel with the kernel coefficients modulo r^N_j is valid because the original precision is r^(Mv), and the Laurent exceptional and strict rectangular coefficient presentations are free at that precision. One does not divide in T. Project to T₁ and reduce at (r,z). The remaining operator in degree j is L=ℓV∂_V−V with ℓ either zero or the reciprocal of j/p^e in the prime field. For ℓ≠0, successive factors L−ℓ(i+s) for s=0,…,p−1 on V^i give L^p−ℓ^(p−1)L=−V^p. For ℓ=0 this is immediate. Raising that polynomial to the M/p power gives −V^M because p is odd. A commuting section would then respect multiplication by f, impossible since f kills the strict input and maps any lift of its degree-j basis vector W^j to a nonzero element modulo f².

Hence the normalized block has a unit entry at the closed point. This entry remains a unit over (O/(r^N_j))[z]/(z^k), forcing length at least kN_j. On the other hand (29.1) gives the common column W^j/(1−bV) times the row with entries −jν b^(M−1−i)/(1−b^M a(z)). The omitted geometric tail starts at b^M=p^v. The last row coefficient after removing jν is a unit and the column has a unit coordinate on both targets. Thus the monomial section attains kN_j, or zero when N_j≤0. It also kills the degree-zero defect. Summing proves k M Σ_{j=1}^{M−1} max(0,v−t−v_p(j)). Setting k=1 gives the pointwise claim with arbitrary allowed coefficient derivatives.

## Power endpoint at the boundary

Use the actual M=p, b=p, v=p, p≥5 unit-relative setup from round 014/Jet.md. For k<p the recursive corrections by z^(i+1) use only division by i+1 for 0≤i<k, and all terms preserve degree. The degree-zero correction may be kept zero. For h≥p the monomial defect vanishes. For k≥p and h<p let q=p(p−h). Normalization by p^h leaves precision r^q. In characteristic p the reduced derivation preserves z^p, so the reduction of the commutator through z^(p−1) includes the full section motion and is independent of higher coefficients.

For every 1≤j<p the operator on the reduced strict and thick spaces is D=θ+V∂_V−jV with θ=(1+z)∂_z. The shifted-factor identity on (1+z)^l V^i gives D^p−D=−jV^p. The curvature difference is −jf times the section, of residue-field rank p² since the strict part has p powers of z and p powers of V. Telescoping uses at most p images of the commutator, forcing rank at least p through z^(p−1). For k≥p diagonalization over the residue field's truncated z ring gives factors z^s. The inequality p(k−s)_+ ≥ k(p−s)_+ shows that the rank at length k is at least k. Expanding in powers of z gives a unit k-minor over O/(r^q), hence length ≥kq. This avoids assuming an individual unit entry at z=0 in the boundary problem. The monomial block achieves kq by the same geometric factorization, since j and the unscaled logarithmic unit are invertible. The p−1 independent blocks give (p−1)kq in both targets.

## Arithmetic checks

I recomputed the strict entries by capped integer arithmetic. The nonzero elementary lengths at k=1 are

| M | Root | Power | Other |
|---|---|---|---|
| 5 | 4×4 | boundary | 4×8 |
| 25 | 20×24 | 20×120 + 4×95 | 20×48 + 4×23 |

The totals are 16, 32, 480, 2780 and 1052. At p=5, h=0, k=6 the boundary gives 4·6·25=600, compared with the unrestricted minimum 150 of Boundary.md. I also checked the truncated-rank inequality for p=5,7,11 and p≤k<5p. These numerical checks do not replace the symbolic argument.
