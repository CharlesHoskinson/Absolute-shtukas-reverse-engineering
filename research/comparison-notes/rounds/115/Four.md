# The fixed-rank maximum in unramified degree four

Local proof for [IR75 question one](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/c0777599c9e5f6b68bff51d41717416fa0e3adf7/checkpoints/CP-IR75-diagonal-closure.md), pending independent review. Use the [unramified lattice calculation](../114/Balance.md) and [IR70](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/c0777599c9e5f6b68bff51d41717416fa0e3adf7/research/independent/72-qwitt-filtered-planes.md) (2),(4). Write m for the smaller of rank and corank in dimension n. Assume m>0 and residue degree four.

## Formula

Use pairs (dimension, rank). For n=2m take m copies of (2,1). For n≥4m take m copies of (4,1) and leave extra coordinates unused. Otherwise put b=n−2m and write m=tb+s with 0≤s<b. Set

    A_t=(2t+1,t),     B_t=(4t+4,2t+1).

Use max(b−2s,0) copies of A_t, min(s,b−s) copies of B_t and max(2s−b,0) copies of A_(t+1). Ignore A₀, an unused coordinate. Call this list S. Define

    C(a) = Σ_{(d,r) in S} Σ_{h≥1} max(0,ar−hd).

Then the exact maximum at depth j is

    max Eⱼ/4 = Σ_{a=1}^j φ(p^(j−a)) [am−C(a+1)+C(a)].

One plane attains it at every depth. In particular the dimension-eight rank-three witness B₁ improves on a sum of the dimension-three and dimension-five witnesses. Its cost at step eight is smaller by one.

## A bound from relations

By duality take rank m. For positive integers a,h and a Frobenius-stable ambient space with plane W, let

    F(a,h) = max_V (a dim(V∩W) − h dim V)

over Frobenius-stable K-subspaces. The h-th tail of the step-a lattice in round 114 is at least F(a,h). Indeed its intersection with V grows by at least dim(V∩W) at each step and at most h dim V of this length fits in the first h layers. It suffices to show F(a,h)≥Σ_S max(0,ar−hd). Summing gives the cumulative cost bound and round 114 applies.

We use lower bounds of the form αm−βn with α≥2β≥0, valid for **every** ambient dimension and plane rank, even above half rank. Zero always works. For a≥2h the full space gives the pair (a,h). For the next operation form the kernel Z of the sum from the external direct sum of the four conjugates Wᵢ to the ambient space. Frobenius cyclically shifts the summands and acts on coefficients. The new ambient dimension N is at least 4m−n. The new planes Uᵢ are the kernels on Z of coordinate projection i, of common dimension M≥N−m. This is again a cyclic semilinear system of order dividing four.

For any stable subspace of Z of dimension d meeting U₀ in dimension t, take the sum of its four coordinate images in the original space. It is stable, has dimension at most 4(d−t)−d because the relations include that subspace, and meets W in dimension at least d−t. Therefore

    F(a,h) ≥ (4h−a)t − (3h−a)d.                                      (1)

For 3h≤a≤4h use all of Z. This gives the universal pair (4(a−3h),a−3h). For 2h<a<3h apply any universal pair (α,β) at (4h−a,3h−a) to the new system. By (1) we obtain

    αM−βN ≥ (α−β)(4m−n)−αm = (3α−4β)m−(α−β)n.

The new coefficients again satisfy the required inequalities. The second parameter strictly decreases.

To see that some such pair gives the desired sum, proceed by induction on h. For a≤2h all summands vanish. When n=2m or n≥4m the full or zero bound suffices except when n>4m and a>4h. In that case use the span of the four planes, giving (a−4h)m. This last pair is also universal. For 3m≤n≤4m the nonempty blocks are (3,1) and (4,1). The zero, relation and full bounds give precisely the sum in their respective ranges. For 2m<n<3m and a≥3h use the full space. Otherwise reflect the **numerical** pair (n,m) to (2m−b,m−b). This decreases every block subscript by one, leaving multiplicities unchanged and allowing unused coordinates. For each block the signed term ar−hd is preserved under this change and the parameter change in (1), by direct substitution. A₁ becomes A₀ with nonpositive term. Thus a universal pair attaining the numerical sum downstairs transfers to the required bound upstairs. This uses the actual kernel dimensions only through the two inequalities above.

## Building the planes

We work over the residue field first. A₁ consists of four lines in three dimensions with any three independent, cyclically permuted by semilinear Frobenius. Use the coordinate lines modulo the diagonal in four dimensions. B₀ consists of the four coordinate lines in four dimensions with the same cyclic action. In either case repeat the following construction to increase the subscript by one. From four pairwise disjoint planes Uᵢ in X form

    Y = (⊕ᵢ X/Uᵢ) / diagonal(X).

Take Wᵢ to be the images of the four summands. They embed and are pairwise disjoint since any two omitted planes have zero intersection. Dimensions transform as (d,r) ↦ (3d−4r,d−r). The semilinear cyclic action descends and still has fourth power one. By finite-field Galois descent there is a basis in which it is ordinary Frobenius. Lift W₀ in this basis to any saturated integral plane. The following check uses only the reductions.

For a balanced lattice with pole orders q and q+1 let H denote its high space modulo p after scaling by p^q. Expanding along W preserves balance if H and W have the smallest possible intersection. The next high space before Frobenius is H+W when their dimensions sum to less than n, and H∩W otherwise. Indeed the second pole after scaling comes from H∩W and the first from H+W, since the lattice contains the integral lattice. Thus we may unfold the recursion on four indices, starting with H₀(i)=0 and combining Wᵢ with Hₐ(i+1) to get Hₐ₊₁(i). All indices below are modulo four.

Define R₀(i)=Wᵢ and

    R_j(i)=Wᵢ ∩ (W_{i+1}+R_{j−1}(i+2)).

Also use the reverse version with indices decreasing. Under one construction step R_j(i), j≥1, is the image in X/Uᵢ of the **reverse** R_{j−1}(i−1) for the old planes. For j=1 a relation on three summands comes from a diagonal vector in U_{i−1}. Inductively the condition on its coordinate i+2 says that this vector lies in U_{i+2} plus the reverse R_{j−2}(i+1). The map on U_{i−1} is injective. Reversing all indices gives the other orientation.

For A_t this gives dim R_j=max(t−j,0), since the initial triple is independent. For B_t it gives max(2t+1−2j,0). A vector in R_j has a unique continuation through the j successive relations, since adjacent planes are disjoint. A nonzero vector continues to a nonzero vector at each step.

## Checking the return to a scalar lattice

For A_t the successive odd high spaces are R_j(i) at step 2j+1 through j=t. The even ones are Wᵢ+R_j(i+1) at step 2j+2 through j=t−1. These follow by alternating sum and intersection. The displayed dimensions give the minimum possible intersections at each step. Step 2t+1 returns to zero.

For B_t the same alternation holds through step 2t+2, with j≤t. Step 2t+3 is a sum again, giving

    H_{2t+3}(i)=Wᵢ+W_{i+1}+R_t(i+2).

This is a hyperplane because R_{t+1}(i)=0 and the adjacent summands are disjoint. The remaining steps alternate intersection and sum, beginning with intersection. At step 2t+4+2k, 0≤k≤t, the required space is the part of R_k(i) whose terminal vector at j=i+2k lies in H_{2t+3}(j+1). It must have codimension one in R_k(i). Intermediate sums are direct by adjacent disjointness.

To verify the codimension, keep the four original coordinate labels of B₀. Every quotient construction splits by label. R_t(i) is a line supported on label i for even t and i−1 for odd t, by the reversal rule. Its terminal vector in W_j for j=i+2t has the same label by uniqueness. It cannot belong to W_{j+1}+W_{j+2}, since that would extend the chain to R_{t+1}(i). The extra line R_t(j+3) has a different label since 2t+3 is odd. Hence the terminal vector misses the hyperplane. For shorter chains take the last k steps of a length-t chain starting at i−2(t−k). The same terminal exclusion gives codimension one, as required. Thus the dimensions at the intersection steps are 2t−2k and the intervening sums have dimensions 4t+1−2k. Step 4t+4 returns to zero.

Each block therefore stays balanced forever by periodicity up to scalar. The cumulative cost is exact block by block by round 114. Taking direct sums and dualizing if necessary proves the formula.

[Exact tests](check.py) check the two directions of the construction over small prime fields and the numerical reflection. [Lean](../../formal/FourOrbit.lean) checks arithmetic steps only. Ramified fields and higher residue degrees require separate arguments.
