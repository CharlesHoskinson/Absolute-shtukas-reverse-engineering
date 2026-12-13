# A relative determinant bound over ramified dyadic sources

Local proof pending independent review. Use the fixed plane, q-Witt order and degree of [IR71](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/c0777599c9e5f6b68bff51d41717416fa0e3adf7/research/independent/73-absolute-planes.md). Let L/K be any finite extension of dyadic local fields. Write E for the absolute ramification index upstairs and D for the relative different exponent in upstairs units. Let r be the rank of the fixed plane and m its codimension. For the decrease Δ of the normalized index Eⱼ/(ef 2ʲ) one has

    0 ≤ E Δ ≤ m j D / 4.                                          (1)

Consequently the different pays for the entire change whenever mj ≤ 2r. In particular this treats arbitrary wild extensions at depth two for binary lines, including weakly ramified cases over highly ramified sources. The [tame refinement](Pairs.md) reaches depth three for m≤r.

## A shifted power basis

Pass first to the maximal unramified intermediate field, then enlarge both residue fields by the same finite unramified extension if needed. The normalized indices are unchanged by IR71 (18) with zero different. A totally ramified Eisenstein presentation stays Eisenstein and its derivative valuation stays unchanged. We may thus assume total ramification of degree b with residue degree f on both sides, and take a residue field as large as desired. Write C and C′ for the integer rings.

Take a uniformizer z of L and its b conjugates zᵤ. For some unit c of C put y=z+c. Let λₛ denote the C-colength in C′ of the powers 1,y^(2^s),…,y^((b−1)2^s). We claim that one c works simultaneously through j, with

    λₛ ≤ (2^s−1)D/2.                                              (2)

Use the valuation v extending the normalized uniformizer valuation of K. For each pair u≠w write tₛ=v((c+zᵤ)^(2^s)−(c+z_w)^(2^s)). We can arrange

    tₛ₊₁ = tₛ + min(tₛ,v(2)).

Indeed, the sum of the powers is their difference plus twice the second power. Unequal valuations give the assertion immediately. At equality, all earlier t values were strictly below v(2). The leading term of the difference at that step is therefore the leading term of (zᵤ−z_w)^(2^s), since each preceding squaring simply squared the leading difference. Thus cancellation after division by 2 excludes at most one value of the residue of c, by injectivity of the residue Frobenius. After equality the valuation strictly exceeds v(2) and no further choice is needed. A finite unramified enlargement avoids these finitely many exceptions.

In particular tₛ≤2^s t₀ and all the indicated powers are bases over K. Vandermonde determinants give λₛ=Σ_(u<w)(tₛ−t₀). The initial sum Σ t₀ is D/2 since y generates C′ over C and the relative residue degree is one. This proves (2).

## Project the order before comparing volumes

Let P(K) be the additive lattice obtained by applying a split quotient Π with kernel the integral plane to every ghost of Mⱼ(C)ⁿ. Use its base extension for P(L). By the projected length identity in [round 104](../104/Degree.md), their colengths in the respective full quotient ghost products, in ℤ₂ units, are

    A(K)=mef(2^j−1)−Eⱼ(K),      A(L)=mEf(2^j−1)−Eⱼ(L),

where e=E/b. In particular A(L)−bA(K)=Ef 2^j Δ.

Map b copies of P(K) into P(L) by multiplying the l-th copy by τⱼ(y^l) and adding, for 0≤l<b. This is legitimate because the scalar action on each ghost commutes with Π and the order is a ring. The map on full quotient ghost products is injective. At distance s from the top it is precisely the basis map of (2), repeated m φ(2^(j−s)) times. Its full colength is therefore mf Σₛ φ(2^(j−s)) λₛ. The restricted image has the additional colength bA(K), even though the projected lattices need only be additive. Containment in P(L) now gives

    E 2^j Δ ≤ m Σₛ φ(2^(j−s)) λₛ ≤ m(D/2) j 2^(j−1).

The last sum uses Σₛ φ(2^(j−s))(2^s−1)=j 2^(j−1), including φ(1)=1. This proves (1), with nonnegativity from IR71.

[Checks](check.py) compute relative determinants for π²=2 and z²=π+Bz, B=0 or π, after adjoining a primitive cube root of unity as the shift. Without shifting, pure squaring loses rank. In the second example shifting by one gives excess valuation at the second squaring. The [Lean statements](../../formal/GhostVolume.lean) verify arithmetic inequalities only.
