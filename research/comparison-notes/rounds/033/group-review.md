# Audit of the finite cocycle proof

The section and kernel generator checks in [full.py](full.py) suffice for the entire finite model. The perturbed products are diagnostic. This proof needs no surjectivity onto the model from the arithmetic group.

## Source and target

In the source let g be a marked elliptic matrix modulo 64. The six remaining coordinates have moduli 8,32,32,8,2,2 in the order t,l,m,n,u,w. The first three have prescribed reductions modulo 2,8,8 given by χ₂ and the two IR2 phases respectively. Those reductions are determinant-twisted characters by the Kummer law. The first four coordinates compose by determinant action. The last two compose by adding the indicated bilinear forms on binary characters of the two arguments. In particular (a,b,c,e) are additive because g is the identity modulo two, with c the quadratic character of 2. The reductions of T,M,N are additive since the determinant is odd. Bilinearity proves associativity, the phase conditions are closed, and inverses are obtained by solving successively for the elliptic, radical and binary entries.

For the target write Π for the first three rows of PROJECTIONS. Use the subgroup of pairs (V,P) modulo (32,64) satisfying ΠV=P modulo 32. The action is

    (V,P) ↦ (D_g V, P+Π(D_g−1)V),

where D is the inverse transpose fourth symmetric action. In the second coordinate the choice of lift of V is immaterial since D_g−1 is even. The action law follows by telescoping. The action factors through elliptic reduction modulo 32. Indeed the change in the fourth power of any integral vector under 1+32A vanishes modulo 64 by the binomial formula. The three projected vectors are pure fourth powers. Thus taking dual(g,64) on canonical representatives throughout the edge test is valid. For the middle coordinate, 6·11=66 and z is even, hence 6y₂=z modulo 64. This also verifies the target congruence and that the middle formula respects reduction modulo 32.

## Kernel additivity

Write a general kernel element as

    k=(1+32B,2X,8L,8M,N,U,W).

This is a direct product with independent orders 2 on the four matrix bits and 4,4,4,8,2,2 on the remaining entries. In kx the six coordinates add with no cross terms. The high matrix bits add B because x reduces to the identity modulo two. No table indexed modulo 32 changes. In the displayed order of full.py, the increments are

    ΔP = (0,32U,32(X+W)) mod 64,
    Δy₁ = 8L+8X+16(L+B₂₁),
    Δy₃ = 8M+8X+4N+16U,
    Δy₂ = 11(16(X+W−U)−2Δy₁−2Δy₃) mod 32.

Here B₂₁ means the lower-left entry. The outer coordinates of V have zero increment. All carries from the least representatives vanish at the indicated precisions, including the reduction by 64 before halving z. These increments are independent of x. The identity has value zero by the initialized tables and zero phase values, so E(kx)=E(k)+E(x). The expected mod-16 test also extends, since Δy₂ is 8N modulo 16.

## Sufficiency and scope

Every x has the form k·elem(g) for g reduced modulo 32. For any right generator y, write xy=k·(elem(g)y). Kernel additivity on both sides and trivial kernel action now extend the checked equation on elem(g),y to x,y. The ten kernel generators span the kernel just described and the five section generators project onto the marked group by the 32768-vertex enumeration. Hence positive words generate the finite model. Associativity and the target action extend the law by induction to every right argument.

The tree masks in [lift.py](lift.py) and [odd.py](odd.py) construct candidate section values. The direct test of the final formula is independent of any minimality claim about the masks. In particular a failed truncated linear ansatz alone would not prove non-descent to arbitrary smaller arithmetic fields. The canonical tables reduce modulo eight to R₈+4e₁χ₂, as seen on the five generators and the mod-eight action. The additional 4n in index three gives the A244 reference when n reduces to χ₁₅. Pullback to the signed arithmetic roots and arithmetic minimality require the separate root argument.

I replayed full.py from the project root under a 2 GiB scope with bytecode disabled. Its output matched full.txt exactly, including the 163840 section edges, 327680 kernel edges, 32768 perturbed products and two commutator differences.
