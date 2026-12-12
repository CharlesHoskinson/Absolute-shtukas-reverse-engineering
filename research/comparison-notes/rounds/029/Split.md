# Splitting off a quartic symbol

This tests the proposed argument by calculating the actual off-diagonal action. The six entries are **step counts**. Reading them all as rational radical exponents would miss the factors 2,4,4 in A210. Use [Result](Result.md) with its cochain convention.

## Two independent extensions

For lower and upper determinant-one unipotents the rows on β′, then z, from [image.py](image.py) are

    lower β′   0 3 1 1 0 1
    upper β′   2 1 0 0 2 0
    lower z    2 1 3 0 0 0
    upper z    0 3 0 3 0 3

The same t of Result has even second and third step counts and odd sum of fourth and sixth. Thus the two commutators give a two by two matrix congruent to the identity modulo two. It is invertible modulo four. The joint image over K is therefore the full product of the two central cyclic groups. The two quartic extensions have compositum of degree sixteen over K. This calculation concerns cochains. Both methods still target the same single digit.

## Removing the independent bad-prime radicals for z

Take the actual Kummer cocycle k=κ₃₂(21) and put v=12 m₄ k modulo 32. This is a genuine global cocycle since 12 m₄ is invariant for the untwisted action modulo 32. For its natural cochain lift to 128 the scalar third-index obstruction is exactly

    (dṽ/32)₃ = 3 κ₄(μ) ∪ κ₄(21)   modulo 4.

Indeed the coefficient of m₃ in the untwisted defect of 12m₄ is 48 b d³, divided by 32 it gives 3b/2 modulo four. Here d=1 modulo four and b/2 is A210's signed quartic μ coordinate. The remaining determinant supplies the cyclotomic action on the second factor. The tensor square of the quartic twist is constant.

This scalar symbol vanishes in global cohomology. At 5 and 17 both places contain the fourth roots of unity and 21 is a fourth power locally (residues 1 and 4). At 3,7,43 reduction from constant Z/4 in degree two to binary coefficients is an isomorphism by local duality. The tame residues for μ and 21 are 1,4,21 respectively, all squares at those places. At infinity both parameters are positive. At two μ is a fourth power. The global localization kernel vanishes by the S-unit argument of CB108. These checks prove existence of a scalar primitive of this piece. They do not compute its local Artin values. For comparison the corresponding λ symbol fails at 3.

Project z−v to Q′. Choose compatible roots from A210's six parameters when expanding the rational Kummer terms of c, using 43=2⁵·3·λ⁻¹/5 and 17=2⁵·3·λ⁻¹·μ/7. The negative unit uses cyclotomic roots. For the last three translations the z columns in Q′ are precisely 12m₄,0,12m₄, by direct substitution. The subtraction removes all three. Thus z−v in Q′ factors through the elliptic tower with just the radicals of 2, λ inverse and μ. More precisely, the remaining step orders are 2,4,4, requiring at most the fourth root of 2 and sixteenth roots of the other two. This uses the actual cocycle, with compatible choices of roots. A change of finite Q′ section alters its scalar obstruction by an explicit coboundary.

A primitive of the residual scalar obstruction exists by subtracting the two global exact classes. For t in the elliptic kernel its residual translation in Q′ is killed by two because the second and third step counts are even. The displayed odd commutator for z has thus been isolated in an ordinary order-four cup. This alone does not construct a primitive for the remaining part. Any implementation must restore the cochain changes before applying the compact local formula.
