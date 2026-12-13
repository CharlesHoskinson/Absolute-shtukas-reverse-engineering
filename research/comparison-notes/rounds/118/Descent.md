# The remaining rotation problem reduces to degree five

Local deduction pending independent review. Use the [fixed-rank maximum](../114/Balance.md) for an unramified field of degree f, ambient dimension n and smaller rank m. The case n²>fm(n−m) has a [separate formula](../116/Reflection.md). In the strict reverse range the balanced formula would follow in every dimension from one assertion.

**Remaining assertion.** Over every field of size p⁵, whenever 2m<n<5m/2 and gcd(n,m)=1 there is a complete flag in dimension n whose relative position to Frobenius is rotation by m.

We prove this reduction. In particular the existing [certificates](../117/paths.txt) give the exact maximum whenever m/gcd(n,m)≤26, with no restriction on n or f. The same holds whenever the descent below ends in the certificate table. The new assertion is sufficient, with no claim of necessity for the maximum.

## A flag and the successive high spaces

Work first with coprime n,m. Write F for residue Frobenius. For an m-plane W consider the sequence starting at zero and combining the current space H with W by sum if dim H+m<n and intersection otherwise, then applying F. Call a sequence balanced if the two spaces have minimum possible intersection at every step.

By [round 117](../117/Flags.md) a rotation flag gives balance. Conversely, balance gives a flag. The dimensions of the first n spaces are the residues of am modulo n for 0≤a<n. They form a chain when ordered by dimension. Indeed compare two spaces by induction on the larger time. If both came from sums or both from intersections, their predecessor dimensions have the same order. If the operations differ, the smaller lies in FW and the larger contains FW. A zero space starts the induction.

Write Aᵢ for the member of dimension i and include the ambient space. Then A_m=FW. For j+m≤n the sum of A_m and FAⱼ is A_{j+m} and is direct. For j+m≥n their intersection is A_{j+m−n} and their sum is full. The step returning to zero follows from balance. These identities give the rotation pivots: before wrapping, FAⱼ projects onto the initial j-dimensional segment of the quotient flag modulo A_m, and after wrapping its intersection with A_m gives the initial segment there. Thus the relative position is rotation by m.

Taking the dual complete flag reverses both row and column numbering of the relative position, conjugating the rotation to its inverse. Existence also implies existence in every larger residue degree at the same prime. The reduction rules of round 117 are exact equivalences, terminate and have positive coefficients. The terminal cycle condition is monotone in f, including when the two fields are not nested.

## Complementing the ambient dimension

We now prove that rotation by m in dimension d gives rotation by m in dimension fm−d whenever

    m < d < (f−1)m,    gcd(d,m)=1.

First dualize to get rotation by r=d−m in dimension d. We require an old cyclic family Uᵢ=FⁱU of r-planes whose consecutive operations, visiting increasing indices without applying F in between, are balanced from zero. Such a family exists. Unfolding the high-space recursion for F gives decreasing indices, up to an overall Frobenius shift. For increasing indices use F⁻¹ instead. A rotation by r for F⁻¹ is available by applying F⁻¹ to a rotation by d−r for F and interchanging the flags. The starting index is arbitrary by cyclic symmetry.

Put X equal to the old space. Form

    Y=(⊕ᵢ X/Uᵢ)/diagonal(X),     dim Y=fm−d.

Consecutive intersections of l old planes have dimension max(0,d−lm). Indeed starting at zero the first operation gives Uᵢ and intersections continue as long as the current dimension is at least m. Once it drops below m the next plane meets it trivially by balance. Thus the diagonal is injective and each summand embeds, since omitting one coordinate still leaves f−1 consecutive planes. Denote their images by Wᵢ. The cyclic semilinear action descends and finite-field Galois descent gives a basis with ordinary Frobenius.

Visit the Wᵢ in decreasing order. We show balance by grouping the operations. Just before visiting j−1, suppose the current space is the image in coordinate j of an old space S of dimension s<m with S∩Uⱼ=0. The old process is about to visit j. We start with S=0. The old sum R=S+Uⱼ has dimension s+d−m. Write

    s+d−m = km+b,   0≤b<m,   0≤k≤f−2.

The next k old operations are intersections with U_{j+1} through U_{j+k}. They leave a space B of dimension b, disjoint from U_{j+k+1}. This includes k=0 and b=0.

In Y append the full coordinates j−1,j−2,… in turn. After t additions, the kernel of the sum of the initial partial coordinate and those t full coordinates consists of diagonal vectors from

    R ∩ U_{j+1} ∩ … ∩ U_{j+f−1−t}.

This follows because the initial coordinate must come from S modulo Uⱼ and all unvisited coordinates must vanish. For t<f−1−k this kernel is zero by the disjointness just proved. At t=f−1−k it is B and the total input dimension exceeds dim Y by exactly b. The current operation is therefore an intersection of minimum dimension, including the equality case. The new high space is the projection of B in the last coordinate j+k+1, precisely the next starting condition. All earlier additions were direct sums below the threshold. This proves balance for all time. Unfolding in reverse gives the flag in Y. This argument removes the pairwise-disjointness assumption in the construction of round 116.

## Descent

Divide by the common divisor first. A balanced witness in reduced dimension can be repeated by direct sum. Normalize m≤n/2 by duality. In the range n²<fm(n−m) we have f≥5.

1. If 2n>fm, replace n by d=fm−n and m by min(m,d−m). Then m before normalization is strictly less than d, and d<n. The inequality is preserved because d²−fm(d−m)=n²−fm(n−m). The common divisor is unchanged. A witness downstairs gives one upstairs by the complement construction and duality.
2. If 2n≤fm and f≥6, lower f by one. On 2≤x=n/m≤f/2 the convex quadratic x²−(f−1)(x−1) is negative at both endpoints. Thus the strict inequality persists. Monotonicity carries a witness back.
3. Otherwise f=5 and 2m≤n≤5m/2. The endpoint pairs reduce to (2,1) and (5,2), both certified. This leaves exactly the stated interval.

The sum n+f decreases and the normalized rank never increases. For rank at most 26 the final dimension is at most 65. Equality 65 would require (65,26), which is not reduced. Hence [round 117](../117/Flags.md) applies. For example (f,n,m)=(10,101,13) reduces to (10,29,13) and then (5,29,13).

## A failed shortcut

The suggested Farey rule would glue the rotations (12,5) and (5,2) into (17,7) by reductions independent of the degree. The determinant is −1. Both parent positions occur in degree four, but the child does not, by the exact positive recurrence in [the checker](check.py). Any such path would also work in degree four, so the proposed path cannot exist. This does not rule out a degree-five construction using additional terminal cycles.
