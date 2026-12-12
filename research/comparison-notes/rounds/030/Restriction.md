# Solving the binary equation over the four-division field

This is a conditional reconstruction with the same inputs as [Result](Result.md). Set F=Q(i,r,s), with r=x(A₄)=√λ and s=x(B₄)−1=√μ in the marked frame. This is the degree-eight four-division field by the marked action and independence of −1, λ, μ. Put H=Gal(Q_S/F). We construct one solution on H of dh=O. It may differ from a globally compatible restriction by a character of H.

## Finite identity

Here A,B,C,D are the four entries of (g−1)/4 modulo two for the elliptic matrix of g in H, in row order. The divisions differ from [Residual](Residual.md). Write P=A∪C+A∪D+B∪C. We construct a lift v of W+32χ₃m₃ with dv=64m₃P.

For g reduced modulo 32 take the unique section k₀ of [binary.py](binary.py). Write the actual six radical coordinates minus k₀ as (2x,8y,8z,t,a,b) modulo 32. Here the directions are 2, λ⁻¹, μ, 3, 5, 7. Add to lift(g,k₀) with index three represented in [0,64) the vector

    T = 16(x+y+z)m₂ + 8y m₄ + 32(x+y+z+t)m₃.

Indeed the translation calculation of Residual gives the first two terms and the fiber product fixes the third modulo 64, including the correction χ₃. T is additive on translations. The action of H fixes the columns in Q and the determinant is one modulo four, so T is equivariant.

Finally add 64m₃ times the binary sum of zbit(g mod 32) and the three high bits at entries 01,10,11 of g mod 64. This defines v. The function zbit is the tree table in [cup.py](cup.py) evaluated with mask 30464 and the constant bit 30 as in [check.py](check.py).

For verification, the four matrices 1+4Eij generate the 4096 vertices modulo 32 by enumeration. Each right edge compares section products after subtracting T of the radical carry and the high matrix correction. All 16384 differences agree with 64m₃P. The three noncentral translation columns are checked at every vertex. The fourth is central. Matrix increments by 32 add linearly in the high bits, act trivially in Q and leave the determinant action modulo 32 unchanged. Thus the identity holds on the entire kernel and every right generator. Associativity and dP=0 extend it to all pairs. This verification needs no claim that the arithmetic image fills the model.

## Two norms and a quartic root

Write χ for binary Kummer characters over F. The marked halving function f₁(A₈) squares to r−1 and changes sign under translation by A₂ only among the two basis translations (A210). Thus A=χ_(r−1). The signed quartic coordinates give B=χ_s and C=χ_r. The determinant gives A+D=χ₂ on ζ₈. Set

    u=r/(1+s), t=1−u², e=1+u², I=χ_i=χ₂.

Indeed 2=−i(1+i)² and −1 is square. Since r=2u/e, s=t/e, 1−r=(1−u)²/e, we get A=χ_e, B=χ_t+A, C=I+χ_u+A, D=A+I. Expansion in this order gives the cochain identity

    P = χ_t∪χ_u + χ_(t/2)∪χ_(e/2) + D∪D.

For N(a)=b in F(√c), fix √a and √b. Define j by g√a=(−1)^j(g) times √a if χ_c(g)=0 and √b/√a otherwise. Composition gives dj=χ_b∪χ_c. The two norms needed here are

    (1+iu+√t)/(1+i) over √t, with norm u,
    1+√(e/2) over √(e/2), with norm t/2.

For the first add the pointwise product χ_uχ_t to reverse order. For the second use j directly. For the third take the upper bit of κ₄(e/2), since i lies in F. Write J for the sum of these three primitives. All parameters are S-units by (1+s)(1−s)=λ, e=2/(1+s), t=se and the two norm identities with integral factors away from S. Thus w_H=v+64m₃J is a cocycle and h_H=(L−w_H)/(64m₃) solves the restricted equation.

## Descent still required

Seek h on H as h_H+χδ and assign three generator bits above Gal(F/Q). Test conjugation on H and the square and commutator relations of these lifts in the central extension defined by O. These relations suffice by collecting words into H and three ordered binary exponents. Local evaluations require compatible embeddings.

[basis.gp](basis.gp) gives 21 candidate squareclasses in the basis i^a √1290^b √25585^c indexed by a+2b+4c. It checks even valuations away from S. [rank.py](rank.py) proves independence by 21 Legendre rows at split primes. The reported S-class group of order ten was not certified. The [quadratic descent audit](descent-review.md) proves spanning separately by local Hilbert symbols.

The weighted products in the initial argument cannot alone supply γ of Residual. Modulo squares an odd reindexing preserves parity up to a uniform shift, whose product is μ or λ, already square in the tower. Changes to individual radical factors are roots of unity square there. The lower step-two unipotent instead requires the nonsquare R by Residual. This rejects the proposed span, leaving other choices open.

## Necessary equations for the correction

Let a be a lift of one of the three sign changes of F and g in H. In the central extension with product (a,x)(g,y)=(ag,x+y+O(a,g)), conjugation forces

    χδ(aga⁻¹)+χδ(g) = h_H(aga⁻¹)+h_H(g)+O(a,g)+O(aga⁻¹,a).

The right side is independent of the generator bit above a. At a split prime away from S we can take g to be Frobenius for one specified reduction of i, √1290, √25585. The left side is the difference of Legendre rows before and after the chosen sign change. [invariants.py](invariants.py) finds 14 independent differences among the conjugates of the 21 pivot rows. Thus for any consistent right sides there are at most 2⁷ possible corrections in the candidate span. Computing those right sides and proving the character equations on H remain separate tasks.

The restrictions of 2,5,17,43 have rank four already on the pivot rows. This is the whole rational ambiguity on H since −1, λ and μ are independent in the rational S-squareclasses of dimension seven and become squares. Equality of residue rows with a rational character is insufficient to prove equality of characters without a spanning argument. The audit supplies that argument.
