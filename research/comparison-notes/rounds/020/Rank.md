# The joint image on the full frame kernel

Use the raw signed fourth moments and groups in [Endpoints.md](Endpoints.md). Put J equal to the subgroup fixing the cyclotomic and rational radical towers. Retain the three moment vectors separately at first, even their three bottom lines. All coordinates below are homomorphisms on J with the compatible Tate basis fixed. The depth-two, precision-five calculation in [Commutator.md](Commutator.md) suffices for the three-vector ranks and the integral pair. Rank seven for every pair also uses the depth-five calculation.

**Claim.** The simultaneous three-vector image has rational rank 11 in the twelve positive coordinates. A linear combination with three nonzero scalar coefficients in the full common-bottom pushout has rank nine. Its further image after the AKS23 relation quotient has rank eight. For either two distinct endpoints with nonzero coefficients the common-bottom rank is seven, also after compression. The root and depth-two pair with unit coefficients fill their seven positive directions integrally, already on J.

## First-bottom rank

Write z_(i,j) for the coordinate with j bottom factors and i an endpoint. On J the three top characters vanish. Set W_i=z_(i,1)|J. By the [commutator calculation](Commutator.md) the root and depth-two W's are independent even modulo five: both are primitive, while a commutator detects just the root modulo five. The depth-five W is nonzero by its commutator alone.

Here is the upper bound two. On the full local Galois group the translation u_i of the chosen top lift and the top moment a_i are cocycles into ℚ₅(1), and W_i comes from a cochain b_i satisfying

    b_i(gh) = b_i(g) + χ(g)² b_i(h) + 4u_i(g)χ(g)a_i(h),

where χ is cyclotomic. Use the same rational radicals of 5 and 6 for all these Kummer cocycles. Each u_i and a_i can be represented exactly in their two-dimensional span: a coboundary can be removed by changing the top lift or by replacing the moment cocycle by a cohomologous one. This preserves W_i on J. For any coefficients c_i with Σ c_i u_i∧a_i=0, the tensor Σ c_i u_i⊗a_i is symmetric. Expanding the product of the two cocycles then shows that

    g ↦ Σ c_i (b_i(g)−2u_i(g)a_i(g))

is a cocycle in ℚ₅(2). Its restriction is Σ c_i W_i. The wedge condition has codimension at most one. The local group H¹(ℚ₅,ℚ₅(2)) has dimension one by the local Euler characteristic and Tate duality used in [AP48](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/d7b5a1c8e77d223c73793afb0aead2520bb31c1f/research/additive-period-geometry/26-fixed-cyclotomic-constants.md). Coboundaries restrict to zero. This bounds the first-bottom span by two.

Every pair is independent rationally: the differences between commutator order and full order in [Commutator.md](Commutator.md) are 0, 2 and 1. Proportional characters have the same difference. This last pairwise assertion for the two pairs involving depth five uses its additional norm computation. The joint rank eleven and the primitive pair assertion do not.

## Higher coordinates

Conjugation by g in the cyclotomic kernel on an input from J acts on the vector of values by the shear X_i↦X_i+u_i(g)Y. Apply the corresponding difference j−1 times to z_(i,j) on J. This kills every coordinate with smaller bottom count and gives

    binom(3,j−1)(j−1)! u_i(g)^(j−1) W_i

at level j. Indeed the leading polynomial comes from the X_i³Y term, and z_(i,0) is zero on J. The numerical factors are units at five. The u_i are pairwise independent by AKS23. For j=2 the three tensors u_i⊗W_i are independent. In a basis of the first two translation directions coming from root and depth two, the third has both coefficients nonzero. Any relation with a nonzero third coefficient would make W_3 proportional to both independent W's. For j=3,4 the three powers u_i^(j−1) are independent already on their own by the mixed monomial in the third power vector, and every W_i is nonzero. These polynomial tests are valid because the translation image contains the full integral two-dimensional lattice. Descending from the largest j proves 2+3+3+3=11.

For a pair with independent W's, the same argument gives eight independent coordinates before identifying their bottoms. At the root and depth-two pair it works over the residue field as well: the translation vectors are independent modulo five and the polynomial degrees are less than five. Compactness and an invertible matrix of values give the full integral image.

## Remaining linear maps

These dimensions describe the simultaneous image as the direct product of its two-dimensional first-bottom image and all nine higher coordinates over ℚ₅. Adding the included vectors with nonzero weights therefore gives dimensions 2,3,3,1 by increasing bottom count, since the last bottom is shared. After compression the cubic directions remain independent, the three quadratic directions remain independent, the linear directions span two and the bottom spans one. A possible bottom correction to the top lifts makes this triangular. For the upper bound the image lies in the subspace with constrained cubic component and unrestricted smaller top degrees. This gives 2+3+2+1=8. For two endpoints the corresponding dimensions are 2,2,2,1, and their two tops remain an integral basis after compression. Thus the primitive pair assertion follows as well.

These results concern the full radical kernel. The rank six on the smaller commutator subgroup in Endpoints.md is compatible with rank seven here. The arguments do not compute a scalar map out of the dual marked fiber.
