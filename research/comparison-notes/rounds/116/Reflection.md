# An exact fixed-rank maximum in every residue degree in the range n² > f m(n−m)

Proposed local theorem awaiting independent review for [IR75 question one](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/c0777599c9e5f6b68bff51d41717416fa0e3adf7/checkpoints/CP-IR75-diagonal-closure.md). Assume an unramified field of degree f≥4. Let n be the ambient dimension and m>0 the smaller of rank and corank. Use the same plane on all ghosts. The cases f≤3 are in [round 114](../114/Balance.md).

## Computing the maximum

For n²>fm(n−m) form a list of pairs (dimension, rank).

* If n≥fm use m copies of (f,1) and n−fm copies of (1,0).
* If (f−1)m≤n<fm use fm−n copies of (f−1,1) and n−(f−1)m copies of (f,1).
* Otherwise compute the list for (fm−n,(f−1)m−n). Replace each pair (d,r) in that list by (f(d−r)−d,d−r).

Set C(a)=Σ_{(d,r)} Σ_{h≥1} max(0,ar−hd). At every depth j the exact maximum is

    max Eⱼ/f = Σ_{a=1}^j φ(p^(j−a)) (am−C(a+1)+C(a)).

One plane realizes all levels. This concerns the extra index alone. For f=5 and (n,m)=(11,3), the smaller pair is (4,1), and lifting this single block realizes the bound. For (5,2) the proposed descent increases the rank and gives no such conclusion.

The discriminant n²−fm(n−m) is invariant under the recursion. It equals (n−2m)(n−(f−2)m)+(4−f)m², so n>(f−2)m. Thus the recursive rank is positive and strictly smaller and the new dimension is at least twice the new rank. The [Lean proof](../../formal/OrbitDescent.lean) checks this arithmetic, the support inequality and the signed transfer identity.

## Lower bounds for the pole tails

Use [round 114](../114/Balance.md) for duality, the cumulative cost and summation by parts. For a given plane of rank m define F(a,h) as in [round 115](../115/Four.md), maximizing a dim(V∩W)−h dim V over Frobenius-stable subspaces. This is a lower bound for the h-th pole tail at step a. We prove that the proposed sum of positive parts at each h is a universal lower bound for F.

More precisely, for each numerical input choose a pair (x,y) with x≥2y≥0 such that xm−yn equals that sum. Its inequality F≥x rank−y dimension must hold on **all** cyclic systems with f planes, even when their dimensions differ from the numerical input. This distinction matters because the actual conjugates need not span.

Write Z for the kernel of the sum of the f conjugates in external direct sum. Give Z the cyclic semilinear action induced by Frobenius and use the kernels of coordinate projection as its planes. Its dimension N≥fm−n and its plane rank M≥N−m. For any stable subspace of Z of dimension d meeting the first new plane in dimension r, sum its coordinate images in the original space. This stable sum meets the first original plane in dimension at least d−r and has dimension at most f(d−r)−d, since the subspace itself supplies relations. Hence

    F(a,h) ≥ (fh−a)r − ((f−1)h−a)d.

Zero always works. For a≥2h the whole ambient space gives (a,h). For a≥fh the span of conjugates gives (a−fh,0). For (f−1)h≤a≤fh take all of Z above, obtaining (fu,u) with u=a−(f−1)h. These pairs give the required sum in the two initial cases by splitting at the indicated thresholds.

In the recursive case each output dimension lies between twice and f−1 times its rank, since d≥2r for each input block. For a≤2h use zero and for a≥(f−1)h use the whole space. Otherwise take the pair (x,y) supplied by induction for the smaller numerical dimensions with parameters (fh−a,(f−1)h−a). The displayed bound applied to the actual kernel system gives

    F(a,h) ≥ xM−yN ≥ ((f−1)x−fy)m − (x−y)n.

The pair on the right still satisfies the coefficient inequalities. Substitution shows its value is the required sum because each signed term is preserved by the two transformations. This finishes the induction. It decreases the numerical rank, so it needs no decrease in h.

## A quotient preserving balanced expansion

Here is a shorter construction than the four-plane chain calculation. Work over the residue field. Call a cyclic family Uᵢ of r-planes in dimension d balanced in an orientation if the following process always has the smallest possible intersection. Start S=0, visit the indices in that order and replace S by S+Uᵢ when dim S+r<d and by S∩Uᵢ otherwise. Require this for every starting index. This is the high-space calculation of round 115. It implies balanced pole orders at every step after any saturated lift, since the Frobenius recursion unfolds as operations on consecutive conjugates in reverse chronological order.

Take pairwise disjoint Uᵢ balanced in both orientations with d≥2r. Put m₀=d−r and Y=(⊕ᵢ X/Uᵢ)/diagonal(X), where X is the old space. The coordinate images Wᵢ in Y have dimension m₀ and are pairwise disjoint since f≥4 and any two omitted planes have zero intersection. The action descends. We claim the Wᵢ are again balanced in both orientations.

Visit the new indices in decreasing order. At a checkpoint just before visiting j−1 the current high space is the image of S in coordinate j, where S has dimension s<m₀ and S∩Uⱼ=0. Begin with S=0. The old process visits j in increasing order, giving R=S+Uⱼ of dimension s+r. Insert the next f−3 full coordinates. Each sum is direct since at least two coordinates are still absent. Their total with the partial coordinate has dimension s+(f−3)m₀, strictly less than dim Y. The difference is 3m₀−d−s, positive since s<m₀ and 2m₀≥d.

Now insert j+2, leaving j+1 absent. The relations are exactly diagonal vectors from R∩U_{j+1}. They have the expected dimension max(0,s+2r−d) by the old process.

* If s+2r≥d, the new high space is the image of R∩U_{j+1} in coordinate j+2. It is injective there by disjointness. This is the next checkpoint, with the old process having used two indices.
* If s+2r<d, the sum remains direct. Insert j+1. Relations now come from R, which misses U_{j+1}. Its dimension s+r is exactly the excess over dim Y. The high space is its image in coordinate j+1. This is the next checkpoint, with the old process having used only j.

In both cases the next partial dimension is strictly below m₀. The same proof with signs reversed handles the other order. This proves the claim.

For the initial blocks use zero planes in dimension one, coordinate lines in dimension f, or those lines modulo the diagonal in dimension f−1. In either nonzero case any consecutive sequence of as many lines as the dimension is a basis, so the high space returns to zero. Use cyclic permutation composed with coefficient Frobenius. The action has f-th power one throughout, so finite-field Galois descent provides a basis with ordinary Frobenius. Lift each constructed plane and sum the blocks. The cumulative cost is exact on each block by round 114, even when different blocks have different pole orders. This proves attainment.

[Checks](check.py) exercise the quotient directly in both orientations and compare the supporting pairs against the list formula. The method leaves the range n²≤fm(n−m) open except for previously established cases.
