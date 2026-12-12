# A coefficient filtration for thin images of arbitrary rank

Local argument pending review. Use the [folding lemma](Fold.md), allowing ordinary scalar extension to a number field E as in [IR64 §§6–8](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/2369d9ad0643d674fef32db5aa43149876b96317/research/independent/66-qwitt-rank.md). Let W be an E-subspace of D_N⊗E of dimension k>0 with the induced metrics. Its coefficient support is the union of the positions i in the power basis of q where some member is nonzero. Write s for this size. Then

    μ(W) ≤ μ_max(Γ*) + ½ log s ≤ δ_F+R−a_F + ½ log s.

There is no factorial term or dependence on the level. The support here counts coefficients, whereas IR64 counts primitive components with their dimensions. For lines IR64 (5) already gives the log s bound with its field term, since the primitive weight is at least N/s by the translate argument of round 88. The point here is the common coefficient support estimate at all ranks and its refinement below.

## Proof and refinement

Start with U=W. Choose a divisibility-minimal conductor m with nonzero projection of U. Sum coefficients in each residue class modulo m to get the linear map P_m on U. At finite places this maps the induced lattice to the orthogonal sum of m copies of Γ* after scalar extension. Indeed test any local integral vector against the integral vectors of Fold. The missing smaller components vanish identically on U, and the identity with the traces of coefficient sums is linear and valid over the completion. The target assertion follows by base change of the perfect trace pairing. No assertion on the unrestricted projection of the whole lattice is used.

Let c be the maximum number of coefficient positions in the support of U in any one residue class modulo m. The archimedean operator norm is at most √c, by the disjoint fibers and Cauchy–Schwarz. Take U' to be the kernel and l=dim U−dim U'>0. The induced map from the quotient has the same bound with quotient metrics at every place. The maximum slope of an orthogonal sum of copies of Γ* is at most the absolute maximum slope of Γ*, by filtering by summands. The determinant inequality thus gives

    deg U − deg U' ≤ l (μ_max(Γ*) + ½ log c).

Iterate on U' until zero, writing l_j,c_j for the recorded numbers. Additivity for induced and quotient metrics improves log s above to Σ l_j log(c_j)/k. This proof works without requiring independent projections to be simultaneously injective on the original plane.

For an injective map from a Hermitian k-plane T with image W, add the signed normalized determinant cost L/k of IR64. As in IR64 §8 the input must carry the unmodified degree to avoid charging the base twice. A moving geometric comparison remains open.

## Boundary checks

At N=1 the result is the field estimate. For F=Q, g divisible by every prime of N, a line at the trivial character forces c=N, with equality. More generally at N=p^j, take the rational plane supported spectrally on orders dividing k=p^i and g=p. Its coefficient arrays are periodic of period k. The simple common support bound uses s=N and loses ½ log k compared with the exact slope of IR62 §6. The estimate is complementary to the spectral bounds and does not replace the latter.
