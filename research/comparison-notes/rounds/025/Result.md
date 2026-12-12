# Which global classes pay for the missing evaluations?

Use the mixed coefficient, hypotheses, notation and strict duality in [Prior](Prior.md), following [CB98](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a8adec04d058dcc97df31891845b288eeced5bef/research/grh-comparison/91-compact-support-and-jet-determinants.md). This is a conditional application of that reconstruction. All assertions about the fine group use the discrete coefficient W unless explicitly stated otherwise.

## Exact split for one indexed line

Work over R=ℤ_p. Write G and L for global and summed local degree-one lattices modulo torsion, f:G→L for localization, H=ker f, and U=(fG⊗ℚ_p)∩L. Suppose fz₀=p^j w with z₀ primitive and w primitive in L. Let p^m be the order of [w] in U/fG. Then 0≤m≤j. For the strict degree-two group K of Prior, the quotient

    K' = K/image(torsion of H²_c(Tᴰ)) = coker(f* : L* → G*)

has torsion subgroup whose image in the cyclic indexed quotient R/p^j is exactly p^(j−m)R/p^j. Thus the finite part of K' can supply exactly m digits, with j−m further digits requiring the free part. This refers to K' throughout. A torsion element of K' lifts to torsion in K since the kernel is finite.

Proof. CB98 identifies the free pairing with G* and the boundary with f*L*. Evaluation at z₀ gives the indicated surjection by primitivity on both sides. The kernel H is saturated. Restriction to H gives an exact sequence

    0 → (fG)*/U* → K' → H* → 0.

Indeed maps annihilating H factor through fG, and every functional on U extends to L by saturation. The left term is finite and identifies by rational extension and evaluation modulo R with Hom(U/fG,ℚ_p/R), directly by diagonalizing fG in U. On this term the indexed quotient, viewed inside ℚ_p/R by division by p^j, is evaluation on [w]. Every character of the cyclic subgroup extends (the target is divisible), proving the image formula.

Equivalently, in the fine group the indexed class z₀/p^j has order p^j. Its image modulo the maximal divisible subgroup has order exactly p^m. To see this, K' dualizes to the kernel of G⊗(ℚ_p/R)→L⊗(ℚ_p/R). It has finite index in the fine group by Prior, so both have the same maximal divisible subgroup H⊗(ℚ_p/R). The least b≥0 for which p^b z₀/p^j belongs to this subgroup is characterized by

    p^b z₀ ∈ H+p^j G   ⇔   p^b w ∈ fG.

This also proves the formula without choosing a splitting. Injective rational localization gives m=j. For f(x,y)=p^j x+y and z₀=(1,0) one gets m=0 even with arbitrarily large j. Replacing y by p^a y for 0≤a≤j realizes every m=a.

## A quantitative choice for a proposed repair

Apply this separately to the finite set of indexed defects in the [squarefree family](Family.md). Omit zero terms. The external product of indexed fine subgroups has log order J=Σ j log p ≥ h−O(h^(4/5)). Its intersection with the product of maximal divisible subgroups has log order J−M where M=Σ m log p. This is an external product over weights and coefficient primes. It does not identify these groups with one global motive.

Keep the real metric fixed. For any intermediate finite lattice between the direct boundary and full evaluation lattices let g be the log index over the boundary. Its degree is the boundary degree plus g. To reach degree ≥−δ on the total determinant one needs

    g ≥ 5h/6 − δ − O(h^(4/5)).

If the new evaluations come from torsion in K, then g≤M by the exact split, including for subgroups coupling the coordinates. More generally at least max(0,g−M) in log order must survive after quotienting by all such torsion evaluations. Thus either one exhibits sufficient finite defects or one needs enough classes of infinite order. No estimate of M from below follows from J alone. A global degree lower bound requires further real control in either case. Constants here may depend on the fixed band multiplier.

[Lean](../../formal/StrictBoundary.lean) verifies the boundary image, kernel equivalence and recovery arithmetic. The exact sequences and analytic estimates above are paper arguments.
