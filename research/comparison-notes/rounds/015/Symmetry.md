# What changes under the second-root symmetry?

A comparison before adjoining W may require symmetry under its Kummer group. Here we impose that condition explicitly on the split coherent section, without claiming that the upstream higher comparison has to induce such a section.

The group scheme μ_M acts on the second root by W↦W t, fixing V and base coefficients, with t^M=1. This defines a coaction on T, T₁, S and the kernel. Taking the derivative to kill t makes the coaction compatible with the AHE29 formulas since the logarithmic derivative of W has W-degree zero. Over any of these bases 1,t,...,t^(M−1) are a free basis even in characteristic p. Coefficient comparison shows that a linear map respects the coaction exactly when it preserves the W-degree decomposition. Testing only residue-field points would lose this condition.

In the strict range of [Disk.md](Disk.md), with v/M≤1 and τ+n−1<0, the graded pointwise length from [Round 14](../014/Result.md) is multiplied by k at order k. Indeed in each active degree j normalize by jν. Every term is divisible by this scalar including the derivative coefficient p^h by the strict inequality. A unit minor at the closed point survives in the normalized jet ring, giving k times the same length. The monomial section attains it by the geometric series formula with a(z) in place of a. At the lowest unit-relative tangent scales, the resulting lengths per order are

| M | Root | Power endpoint | Other endpoint |
|---|---:|---:|---:|
| 5 | 16 | see below | 32 |
| 25 | 480 | 2780 | 1052 |

For example, the M=25 power entry has 20 summands of length 120 and four of length 95. The other endpoint has 20 summands of length 48 and four of length 23.

For [the boundary power endpoint](Boundary.md), every nonzero W-degree j contributes at least kq for k≥p and h<p, q=p(p−h). The same curvature argument works on that component with −jV in place of −V and curvature −jV^p, so the canonical injection is multiplied by a nonzero scalar. These images add by directness. The monomial defect in each component is one row times a unit column times ν, so it attains the sum. For k<p the short-jet recursion preserves each component, and for h≥p the monomial lift works. Thus under μ_p-equivariance the exact minimum is zero in the two vanishing regimes and (p−1)kq otherwise.

At p=5,h=0,k=6 this last length is 600, compared with 150 without the symmetry. The distinction enters already for linear maps, before asking about product compatibility. This note derives a consequence of the preceding results and was added after the three reviews.
