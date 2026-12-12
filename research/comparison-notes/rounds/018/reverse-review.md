# Internal audit of the one-sided reverses

**Verdict.** All six costs in [Reverse.md](Reverse.md) are sharp. The argument works on the affine AP181 comparison with the indicated linearity. In particular at q=1 the base admits a right inverse in the derived category at scalar one, while a simultaneous reverse still costs r^D. The upper bounds below give integral chain maps without using a projective replacement over the base.

## Blocks and conventions

Put d=r^D, c=r^L and x=(c,f)ᵗ. By the [triangular normalization](Cohomology.md), at first weight i≥1 the strict complex has columns x and the row y=(−f,c), truncated after form degree i. The total differentials are d times these maps. F acts in form degree h by d^(i−h). If i<q tensor both sides and the map with the same two-term complex of differential r^l. The weight-zero comparison is the identity. Shifting all complexes together does not affect the costs.

Since F is block diagonal, projecting an arbitrary proposed reverse to any diagonal block preserves either required identity on that block. This applies to derived morphisms too. No assumption that the reverse respects the splitting is needed.

## Integral formulas including the truncated block

For a functional P on pairs with P(xz)=αz, the weight-one reverse

    G⁰=0,       G¹=α I−xP

is a chain map because G¹x=0. On the strict side αI−FG is the homotopy differential of P, with components Px and xP. This proves a right reverse over A for α=c by the first projection, or α=f by the second. Over B take α=1 and

    P(u,v) = (v−σ(v mod f))/f,

where σ uses the rectangular representatives of S=A/(f) over B. This is B-linear and well-defined on the completed ring because the numerator is in fA and f is regular. It sends xz to z. The formula uses no degree-two term and makes no claim that the same P works for the left identity at scalar one. Tensoring this reverse and homotopy with the identity handles a complementary factor when present.

For q≥2 and α=d^(q−1), take the preceding B-linear P with Px=I. On the unpaired block of weight q set

    G⁰=0,       G¹=I−xP,       G²=d I.

Both chain equations follow from Px=I and yx=0. The difference αI−FG on the strict complex is the homotopy differential of αP from form degree one to zero. The difference αI−GF on the total complex uses (α/d)P there, which is integral exactly as needed for q≥2. For i<q, division of α by d^(i−h) in each form degree is integral and gives both identities strictly. This proves the base simultaneous upper bound (q−1)D without localizing a Hom complex.

Over A, exponent qD always works by diagonal division. For exponent D+L and q≥2 both unpaired complexes admit a nullhomotopy for dc by contraction against the first coordinate, multiplied by d on the strict side and unchanged on the total side. Every paired block has the complementary contraction for r^l, which divides dc. Thus even G=0 works at this exponent in the derived category. At q=1, d suffices by diagonal division. These constructions give the ambient simultaneous bound and also the remaining base bound. For the right identity alone, c suffices on the full strict Koszul block by contraction, and on the paired blocks since l≤L. The separate weight-one formula above handles the truncation.

## Lower bounds

* **Ambient left.** Reduce the unpaired total block over A modulo (f,r^E(q)). The degree-zero unit is a cycle since dc vanishes and maps to zero since d^q vanishes. It has no incoming boundaries. This forces membership in (f,r^E(q)), contracting to (r^E(q)) on B.
* **Base left.** For q≥2 reduce over B modulo r^E(q−1). The second basis vector in total form degree one is a cycle since dc vanishes, and its comparison vanishes since d^(q−1) does. Projection of its second coordinate modulo f detects the class of 1 in S/r^E(q−1), because incoming second coordinates are multiples of f. This forces the claimed base power. For q=1 the class of x in the total cokernel maps to zero and has annihilator (d), since x is an injective column. Base reduction here is derived reduction via the two-term resolution of the scalar quotient, using regularity of r on A. General projectivity of the completed A as a B-module is unnecessary.
* **Ambient right.** Both complexes are bounded free over A. On form degree zero of the strict block the composite factors through d^q, and the correction by a homotopy lies in (c,f). The scalar must belong to (d^q,c,f). Faithful freeness of S over B gives the contracted bound.
* **Base right.** For q≥2 the unpaired degree-two map is multiplication by d^(q−2) from A/(dc,df) to A/(c,f). The strict class of 1 is killed by c, so the reverse image represented by z satisfies cz in (dc,df). Modulo f, cancel c by regularity on S to get z in dS. The composite on 1 therefore belongs to d^(q−1)S modulo c. Contracting to B gives precisely the lower bound min((q−1)D,L). For q=1 the scalar-one construction is already optimal.

## Exact ambient scalar ideals

The same calculation determines the ideals if arbitrary scalars in A are allowed. The ambient right ideal is **(d^q,c,f)**. For the additional generator f use contraction against the second dual coordinate on all first-weight blocks i≥2, the weight-one formula with P the second projection, and multiplication by f on weight zero. These constructions tensor with the complementary complex. For the left ideal the class of x in total degree one exists at every q since yx=0. It is killed by F in cohomology and has annihilator (d). Intersect this with (f,r^E(q)) above to get **(r^E(q),df)**, using regularity of f modulo d. Both generators also admit simultaneous reverses. For df, on the full first-weight blocks both complexes admit the second-coordinate contractions with the appropriate scaling, and weight one admits diagonal division since d divides df. Thus the left and simultaneous ambient ideals coincide.

For M=25,q=2 the ambient pairs (50,50) and (220,95) at v=1,5 agree with the formulas. The corresponding base pairs are (25,25) and (125,95). None of the B-linear divisions by f establishes a sheaf-level map or compatibility with marked cups.
