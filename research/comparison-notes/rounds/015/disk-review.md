# Internal audit of the disk construction

**Verdict.** [Disk.md](Disk.md) proves the stated existence and sharp length in the strict range, assuming the Laurent chart and prescribed connection of [Result.md](Result.md). One disk section attains every jet minimum simultaneously. The image description is an existence statement. An arbitrary section may have larger image.

## Root layers and differentiation

Write c=p^g u(z), u a unit, and put e=Mt=M(h+g−2n)+v. Then ν=r^e u, the original exceptional slope modulus is p^v=r^(Mv), and multiplication by ν identifies the coefficient module modulo r^q with its image modulo p^v, where q=Mv−e. The strict assumptions give q>0 and

    κ=p^h/ν=r^(Mh−e) u(z)^(−1) ∈ r O[[z]].

This calculation uses the actual root uniformizer, even for fractional t. The same identification works after any finite truncation in z. In the full exceptional module, reduction modulo p^v leaves Laurent polynomials in V with a free W basis. Inverting 1−bV requires only M geometric terms since b^M=p^v. The square-zero kernel is the strict rectangle over the coefficient ring modulo p^v.

For a correction fX on basis inputs, the derivative of f divided by f contributes p^h c before normalization and M²/b afterwards. The derivatives of the V and W monomials give the other two terms of B_d. Differentiating the lifted coefficients contributes κ X′. Subtracting the lifted derivative of the input gives −X A_j. In particular there is no derivative of ν from the change of coordinates, since the section correction is fX and only its *output defect* is divided by ν. The formula for the diagonal defect y_d e_d holds through the full thickness. The extra terms in the product of the geometric series with b^(M−1−i) beyond the finite wrap sum have powers at least b^M.

The normalized defect depends only on X modulo r^q, as differentiation in z preserves every r power. An increment r^i X changes the derivative term by an element of r^(i+1). This remains true for projectors and corrections whose coefficients vary with z. The problem on each layer thus has linear coefficients over the entire residue disk, even though the original equation for X contains a differential operator. No summation or division by z-degree is needed.

## Residue equations

On a layer let P be the polynomial in [the rank argument](../014/Rank.md). Its values are −j ā on the strict j block and −d V^M on the exceptional d block. These identities hold over the residue disk with ā a power series unit, since the reduced operators have no z derivative. In the case of opposite divisibility by p the scalar difference j ā−d V^M is a unit on the Laurent target. For any desired map, divide its output by that unit and apply polynomial telescoping to obtain a preimage under X ↦ B_d X−X A_j. If d is divisible by p, the fixed solution X_d=0, Y=y_d solves the diagonal equation at every precision. Other indices in its group are units modulo p, so the preceding argument applies even if their residual errors are nonzero.

For a unit j, A_j^i applied to 1 has leading coefficient (−j)^i at V^i and degree i for i<M. This gives a triangular basis over the residue disk. The reduced row e_j extracts −j times the last coefficient, giving (−j)^M on the last basis element. Prescribing X_j(1)=0 and using the first M−1 equations recursively determines the remaining basis values. The last error is any Laurent vector and can be absorbed by the single row because its last entry is a unit. The sign of Y can be reversed when passing to the residual equation.

Distinct unit residues in the same group have projectors given explicitly by the product over other unit indices i of

    (P(X)+i ā)/((i−j) ā).

Only their evaluations on A_i must be projectors. For fixed d each difference P_j(B_d)(Y_j e_i)−(Y_j e_i)P_j(A_i) telescopes, so one common column component Y suffices. If a nonunit input is present its reduced e_j is zero and the opposite-divisibility argument solves its residual independently. This remains valid when the nonunit row contributes at higher precision, because its lower-layer contributions enter the known error. The unused W-degree-zero input is untouched, preserving 1.

There are only q layers. Each uses finitely many Laurent monomials and operations over the residue power series ring. Integral coefficient lifts thus give a section on the disk itself, with no inverse-limit compatibility assumption for separate jet optimizers.

## Exact image and length

Write m=M/p and R=(O/(r^q))[[z]]. The normalized map factors through R^m by one row and one column per group. Project to the square-zero kernel. Reduction at (r,z) has rank at least m by the pointwise rank proof, since the parameter derivative disappears there. Pick a size-m unit minor. In the factorization the corresponding m-by-m restrictions have invertible product over R, so each is invertible by determinants. The row map is split surjective and the column map is split injective even after projection. This proves that the images before and after projection are both free of rank m over R, with the original ν multiple identified by coefficient normalization.

For an arbitrary section defined modulo z^(k+1) the commutator takes values modulo z^k. Its base linearity follows from cancellation of the two scalar derivative terms. Thus it factors through the input modulo z^k, and the same residue minor gives at least m copies of R/(z^k) in the normalized projected image. Each has O-length kq. The disk construction attains this lower bound simultaneously for all k≥1. The proof requires t<h. At equality the derivative can act on the current layer, as in Round 14.

I checked the reduced operator identity and cyclic last-coordinate calculation on all prime-field units for M=3,9,5,25 and both values of ℓ. At the five strict tangent entries the factors multiplying k are 4 and 8 for M=5 (source and second endpoint), then 120, 600 and 240 for M=25 (source, power and second endpoint). This calculation does not assign a strict-range value to the M=5 power endpoint.
