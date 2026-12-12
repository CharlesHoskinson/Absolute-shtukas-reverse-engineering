# Audit of the cyclotomic norm and the joint first-bottom image

**Verdict.** The image table in [Commutator.md](Commutator.md) is correct after the numerical repair below. The cyclotomic obstruction survives restriction to J. Combining this with the global cocycle law gives a further result. Write y_d for the first-bottom character on J at depth d, in the common Tate frame. The simultaneous image in depth order 1,2,5 is exactly

    {(x,y,A x+B y) : x,y ∈ Z₅},     v₅(A)=4,   v₅(B)=3.

In particular every pair is independent over Q₅, while the triple has rank two. The proof uses more than the individual image ideals.

## Repair to the orbit bound

In the m=5,n=4 estimate, the inequality h+s(5−h−1−5/4)>4.25 as originally written fails for (h,s)=(2,2),(2,3), giving 3.5 and 4.25 respectively. For 2≤s≤4 the sum in one period is s·5^h<5^(h+1). Every positive index therefore has floor log₅ at most h. The bound improves to

    h+s(5−h−5/4) ≥ 5.5     for 0≤h≤2, 2≤s≤4.

For s=5 the original coarser bound suffices, with minimum 5.75. The other cases h≥3 or s≥6 already give at least 4.5. This proves the required strict bound without removing any extra terms.

## Norm and last digit

The recursion defining W gives the constant equation since w_(M−1)=(1−D)/w. Evaluation at cζ^i and multiplication with weights i yield D^(M(M−1)/2) W(c)^M/N with the sign of the norm exponent as stated. Only the product over all roots matters. This identity does not require the polynomial T^M−w to be irreducible. The estimates on δ_i follow from counting multiples of 5^a up to i. Each normalized term W(cζ^i) is a unit since m≥n+1. The cyclic orbit sum vanishes unless the total degree is a multiple of M. In degree M, a single nonzero index per least period contributes once per cyclic shift, with phase one by oddness. All other patterns have indices strictly below the period and gain at least one valuation layer.

At depth five modulo 125 the first-term valuation is at least 3.75 and the higher-degree bound is 3.5, strictly above 3.25. Thus the norm is a 125th power already in the cyclotomic field. At depth two modulo five the sole lowest term has order 3 in the cyclotomic uniformizer. The two signs give opposite leading digits, so subtraction does not kill the term. At depth five modulo 625, replacing D by one in the single-index terms loses no required digit, since the relative error has order at least 3/4 above the valuation 3.75. The log and exponential for the 125th root contribute no nonlinear terms at or below 1.25.

For the last-digit test I independently computed in F₅[P]/P²⁵⁰ using (1+P)^j=(1+P^d)^(j/d) for the largest 5-power d dividing j. Multiplying 4+2P¹²⁵ by the negative nonleading coefficients of Φ₆₂₅(1+P) divided by five gives 1. For each h=0,1,2,3 multiplying 4+4P¹²⁵ by B_h^(5^(4−h)) gives u^(h+2). Summing the four contributions gives 1+P¹²⁵. In the candidate fifth-root equation with normalized right side 1+P¹²⁵, matching all exponents divisible by five forces z indices 0,25,40,45,48,49 to have coefficient one, the rest through 49 zero. In particular index 49 is needed to match degree 245. The residual coefficients at degrees 248 and 249 are both 4, with no lower error. I checked all four nonzero scalar multiples. Thus the first obstruction has order 623 after restoring the factor π³⁷⁵. All omitted integer-binomial terms are beyond the cutoff. The prime-field scalar normalization is legitimate because the reduced fifth power is F₅-linear.

## Restriction to J and orders

Write F=Q₅(μ_M) and L∞ for the infinite field of [Round 19](../019/Infinite.md). Over F the Kummer characters killed by restriction factor through Gal(L∞/F). Restrict these characters to the radical translation subgroup over the cyclotomic union. Its tame conjugation is scalar a, and the target μ₅ has the same action, so the restricted Hom has trivial tame action. The kernel of this restriction factors through the cyclotomic quotient with trivial conjugation, so its Hom has character a. No splitting of the semidirect product is necessary. Every tame-stable subquotient therefore has only these two characters. In contrast the unit layer of exact order 3 or 623 has character a³, and the initial order below the fifth-power cutoff is not a multiple of five. The detected nonzero class cannot be killed on J. This argument concerns the degree-five Kummer class of the extracted unit, before raising back to the 125th power. Since L∞ contains all 5-power roots of unity, that power has order five modulo 625th powers. Together with vanishing modulo 125 this proves the image ideal 5³Z₅ at depth five. The finite test requires the AP34b tail and compatible uncompleted tower as specified in the source.

## Additional consequence for the simultaneous image

Use the left cocycle conventions of [Endpoints.md](Endpoints.md). For the signed raw moment let u_d be the Kummer shear of the squared period, v_d the top cocycle and w_d the first-bottom cocycle on G=Gal(Q̄₅/Q₅). Write χ for the cyclotomic character. The first two graded coordinates in Sym⁴ H_d(1) give

    w_d(gh)=w_d(g)+χ(g)² w_d(h)+4u_d(g)χ(g)v_d(h).

Here u_d and v_d are weight-one cocycles. We can arrange each as a literal linear combination of the same two global Kummer cocycles κ(5),κ(6) over Q₅. Indeed the completed rational multiplicative group is generated by valuation and a principal-unit generator. The necessary coboundary changes are a change of the top lift in H_d for u_d, and subtraction of a coboundary lifted from the top coordinate for v_d. Neither changes y_d=w_d|J because J acts trivially and v_d vanishes there.

A linear combination Σ c_d y_d vanishing on the cyclotomic commutators has Σ c_d u_d∧v_d=0 in the two-dimensional Kummer basis, by testing a dual pair as in Commutator.md. Thus Σ c_d u_d⊗v_d is symmetric. The displayed cocycle law now implies directly that

    Σ c_d (w_d − 2u_d v_d)

is a global Q₅(2)-valued 1-cocycle. Indeed the product contributes the two cross terms, equal after summing by symmetry. Its restriction to J is the original combination. By the local Euler characteristic and duality calculation used in [AKS23](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a8adec04d058dcc97df31891845b288eeced5bef/research/grh-comparison/87-three-channel-kummer-compression.md) for positive twists ≥2, H¹(Q₅,Q₅(2)) has dimension one. Coboundaries vanish on J. Hence the space of combinations vanishing on the commutators has image dimension at most one on J. The commutator image itself has rank one, proving the upper bound two.

For the exact lattice take a common commutator with coordinates a₁,a₂,a₅ of orders 0,1,5. The individual image ideals on J have exponents 0,0,3. In depth order 1,2 the image contains (a₁,a₂) and a vector with second component a unit. Their determinant is a unit. Compactness and additivity give the whole two-dimensional integral lattice. Rank two now forces the third character to be A y₁+B y₂ with A,B integral and min(v₅(A),v₅(B))=3. The identity a₅=Aa₁+Ba₂ forces v₅(B)=3 and v₅(A)=4 by comparing valuations. This proves the asserted graph, with pairwise indices 1,5³,5⁴ for depth pairs (1,2),(1,5),(2,5).

This result concerns the three scalar first-bottom characters in a common frame. Their rank-two relation does not collapse the three independent cubic label directions in the joint coefficient. A divided cyclotomic bottom contribution to the selected reference lies in a different degree. No assertion about the rank of unrestricted supported classes follows.
