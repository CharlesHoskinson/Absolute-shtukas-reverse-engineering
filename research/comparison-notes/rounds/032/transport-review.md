# Audit of the second split embedding

The scalar transport and offset conventions in [artinsum.py](artinsum.py) and [second.py](second.py) are valid on the pinned inputs. One qualification matters. The reduced 119 shear in second.py is valid **inside the indicated contraction**. It need not give a complete transported trivializer. Both capped offline replays agreed byte for byte with the saved outputs. I also tested the full conjugation identities on both local generators at 7 and 17.

## Frame and transport

Use the determinant-one lower shear a with lower left entry 2. The second embedding precomposes the first with a, so an element h of the original decomposition group becomes g=a⁻¹ha. For any left cocycle X with X(h)=(ρ(h)−1)w, one has

    X(g)=ρ(a⁻¹)[X(h)+(ρ(h)−1)X(a)]
        =(ρ(g)−1)ρ(a⁻¹)(w+X(a)).

Thus the plus sign inside the transport is required. The companion Kummer vector on g is k(h)+(det h−1)k(a), in agreement with the translated roots. For the chosen shear use k(a)=(0,1,0,0,0,0) in the A210 order. Its first three residues at scales 2,8,8 follow from the determinant and [signed phases](Phases.md). The remaining choices can be realized simultaneously. Indeed on the full elliptic kernel the six Kummer coordinates divided by (2,8,8,1,1,1) are independent modulo two by [Residual](../030/Residual.md). The image is a closed additive subgroup in six 2-adic coordinates because the determinant there is one. Surjectivity modulo two implies the full product by successive approximation. This permits the specified shear lift without assuming that the ambient affine group is the arithmetic image.

For 714 the A210 case-three doubled translation at a is (8,0,0,0,2) modulo 32. There is a small carry to check in the second split root calculation. The chosen inverse λ offsets are 7 and 0, so transport using k_λ(a)=1 gives offset 8 before reducing, while primitive.py uses 0. This changes the inverse λ sixteenth root by a sign. By [Offsets](Offsets.md) it changes F by 16χ_μ. On the **second** split words the valuation and inertia exponents are (10,30) and (−10,−90). Both entries are even, so this correction vanishes. Equivalently using k_λ(a)=−7 shifts the doubled shear value by 16m₄, whose transported contraction is zero at both words. I checked these two zeros modulo 32. The μ eighth root is fixed and switching h₋ to h₊ has the indicated positive sign. Free higher z phases have no effect.

## The 119 shortcut

For the natural multiplicative choice of roots the shear has κ(−119)=1, κ(64715)=2, κ(540)=0 and χ_λ=1 at their required precisions. Indeed −119=−96 μ λ⁻¹, 64715=35·43², 43=96 λ⁻¹/5 and 540=2²·3³·5. Thus the full value is

    X119(a)=80m₀+64m₂ mod 128.

The omitted 80m₀ is harmless. In fact ρ(a⁻¹)80m₀=80m₀ modulo 128 by expanding (x−2y)⁴, and t′₀ on H is divisible by 32. More generally any multiple of 16m₀ can be dropped at this step. The full transported vector would differ on the Frobenius equation at 7 by 96m₀, as I found by direct substitution. Therefore one should retain the omitted term when checking the entire cocycle equation. The scalar in second.py stays unchanged.

## Offset and row checks

For 714 an A210 offset change by the allowed steps adds (ρ−1)V to β and changes the chosen w by 2V. The change of F equals t′ applied to the same shift by [Offsets](Offsets.md), and the rational changes equal t_i(2V). When transporting, use the shifted X(a) as well, so the total displacement after applying ρ(a⁻¹) is again 2V. No independent local character can be silently added.

For 119 the two m₀ offsets add multiples of 16m₀ to w. These are killed by t′ and by the rational rows t₃,t₄, whose m₀ entries are divisible by 16 and 8 respectively. The binary λ term needs no root adjustment. For the 540 root translate by j eighth-root steps. Its contribution to w is 32j m₄. The quadratic primitive changes by 32j χ(g)κ₈(μ)(g) modulo 128, since the first slot stays fixed. This equals t′(g)32j m₄ by IR2b modulo four. The code's shift measures the monomial root relative to the canonical root, so the subtraction restoring the canonical root has the correct sign. The shear fixes the chosen 540 root. In the rational rows the index-three change vanishes because 2χ b d³ is divisible by four, while the index-four change is 16j(χ d⁴−1), equal to 16j(χ−1) since d⁴=1 modulo eight. This cancels the corresponding change of the rational primitive. These conclusions do not require the canonical roots at independent places to be simultaneous images of one fixed radical.

Finally d(t′w)=−t′ cup X in the right-row convention, and likewise for t_i. Thus the local **characters** use F−t′w and the analogous rational subtraction, with the same overall reciprocity sign. The code adds the rational and quadratic rows when testing independence of w because both enter the total with the same minus sign. For the second split place the derivative with respect to w is t′ρ(a⁻¹). The row-span certificates therefore test the required joint invariance, without demanding invariance of each separate summand. This audit covers transport and offsets, conditional on the local Artin words and primitive constructions.
