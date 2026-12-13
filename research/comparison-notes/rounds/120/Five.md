# Rotation flags in degree five without a dimension cutoff

Local proof awaiting independent review. The only flag moves used below are the elementary adjacent reductions and cycle rule of [round 117](../117/Flags.md). We supply the remaining assertion of [round 118](../118/Descent.md). This concerns the fixed-plane extra index. It does not establish a moving arithmetic degree inequality.

**Theorem.** For every prime p and every coprime pair n,m with 0<m<n and n²<5m(n−m), a complete flag over the field of p⁵ elements has relative position to p-power Frobenius given by rotation by m in dimension n.

## Induction

Induct on n. Dualize to take m≤n/2. If 2n>5m use round 118 to descend to dimension 5m−n with the same strict inequality and coprime parameters. At equality or n=2m the reduced cases (5,2) and (2,1) follow from the flag rule for dimensions at most five.

Now 2m<n<5m/2. Write b=n−2m and s=m−2b, so b,s are positive, m=2b+s and n=5b+2s. If 2b<3s, [round 119](../119/Cut.md) removes b four-cycles and leaves rotation by s in dimension 2s+b. Its discriminant is b²−bs−s²<0.

For 3s≤2b put

    q = floor((2b−s)/(4s)),
    h = b if q=0, and b−(2q−1)s otherwise.

We prove that it suffices to realize rotation by s in dimension h. Indeed q≥0, 2qs<b and 3s≤2h<7s. Thus h²<5s(h−s) by (2h−3s)(7s−2h)≥0. In both branches the smaller dimension is congruent to b modulo s, so coprimality follows from gcd(b,s)=1. This closes the induction once we prove the reduction.

## Moving one vertex

Use zero-based vertex labels and retain the original order on all surviving vertices. To cut off a cycle start with the first vertex, repeatedly promoting its successor, then the successor of that vertex, to the position immediately after the ordered prefix. Until the cycle closes, each adjacent move of the promoted vertex to the left is an inverse descent: its predecessor in the permutation is the last prefix vertex, whereas the crossed vertex has predecessor outside the prefix. Conjugating by the adjacent swap thus gives an allowed move. The swap does not commute since it changes the image of the prefix endpoint.

When the crossed vertex points later in the current list than the moving vertex does, we may also **exchange their outgoing arrows** while crossing. This is the double-descent branch that swaps values without swapping positions in the permutation array. Indeed conjugation relabels the vertices, and a further swap of the two input positions exchanges their outgoing arrows. We use this option only where specified below. At a completed prefix cycle of length four or five we may delete it and continue on the complement by the direct sum and cycle rules. Existence for the final permutation implies existence for the initial one since the coefficients in the flag identities are positive.

## Labels and ordinary cuts

Label the vertices in the following order, increasing the subscript within each group.

    Xᵢ=i          Yⱼ=b+j         Uᵢ=m+i
    Vⱼ=m+b+j      Tᵢ=2m+i

Here 0≤i<b and 0≤j<b+s. The initial arrows are

    Xᵢ → Uᵢ → Tᵢ → Y_{s+i},
    Yⱼ → Vⱼ → Xⱼ      for j<b,
    Y_{b+l} → V_{b+l} → Y_l   for 0≤l<s.

Process Xᵢ in increasing order. The first two promotions always start the prefix Xᵢ,Uᵢ,Tᵢ. In an ordinary cut exchange the outgoing arrows of Tᵢ and Yᵢ as Tᵢ crosses Yᵢ. This is allowed since Vᵢ follows Y_{s+i}. Continue to Vᵢ and close at Xᵢ. This leaves Yᵢ pointing to Y_{s+i}.

## When q=0

For 0≤i<s exchange Tᵢ with Y_{b+i} during promotion, and then V_{b+i} with Yᵢ during the next promotion. Here and below an exchange always means the outgoing-arrow option. The comparisons are V_{b+i} later than Y_{s+i}, then Vᵢ later than Yᵢ. The cycle is

    Xᵢ,Uᵢ,Tᵢ,V_{b+i},Vᵢ.

Yᵢ becomes fixed, and Y_{b+i} points to Y_{s+i}. Use ordinary cuts for s≤i<b. The surviving Y vertices have the first s fixed, and the rest in order carry rotation by s on b letters.

## When q≥1

For 0≤i<(q−1)s use ordinary cuts. Next take (q−1)s≤i<(2q−1)s. Write i=js+l, 0≤l<s, and put

    u = (2q−2−j)s+l.

Exchange Tᵢ with Y_{i+s}. During promotion of V_{i+s} exchange it with Yᵤ. The first comparison is V_{i+s} later than Y_{i+s}. For the second comparison V_{i+s} initially points to X_{i+s}. The other target is as follows.

* At j=q−1 we have u=i. Yᵤ still points to Vᵢ. The cycle ends with V_{i+s},Vᵢ.
* At j>q−1 we have u<(q−1)s. The ordinary cut at u left Yᵤ pointing to Y_{u+s}. The preceding chain step i−s set Y_{u+s} to point to Xᵢ. Thus the cycle ends with V_{i+s},Y_{u+s}.

Both other targets follow X_{i+s}. In each case Y_{i+s} becomes fixed and Yᵤ now points to X_{i+s}. The subscripts u decrease by s along each fixed l, so no consumed Y vertex is needed again. In particular the last step of each chain leaves Y_l pointing to X_{(2q−1)s+l}.

For i=(2q−1)s+l, 0≤l<s, exchange Tᵢ with Y_{b+l} and use no further exchange. The final two vertices are V_{b+l},Y_l, closing at Xᵢ. The surviving Y_{b+l} now points to Y_{2qs+l}. Finally use ordinary cuts for 2qs≤i<b.

Throughout, an exchanged Y vertex lies before the moving T or V vertex and outside the prefix. In comparisons of two other targets their original order is unchanged because neither has been promoted into the prefix. When the moving vertex points to the crossed vertex itself, its position at the crossing is the left neighbor and the stated larger target still lies to the right. All indices i+s in the chain are below b by 2qs<b.

The surviving fixed vertices are Y_j for qs≤j<2qs. The remaining interval 2qs≤j<b+s has length h. On it the image of j is j+s for j<b and 2qs+j−b for j≥b. This is the claimed rotation, completing the proof.

## Checks and scope

The [direct replay](check.py) implements adjacent swaps on the permutation and on the original labels separately. It checks each inverse descent, both comparisons for the optional branch, every removed cycle and the entire residual permutation. [Lean](../../formal/FiveCut.lean) proves the scheduling bounds, the strict inequalities for both residual dimensions and the mirrored block index arithmetic. The permutation proof and its lattice application remain informal. The proof needs no finite search table.
