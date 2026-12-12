# Noncancellation in the original common-bottom comparison

**Result.** At the marked 5-adic point, carry the three signed raw moments by the actual channel inclusions into the common-bottom coefficient. The three resulting classes remain linearly independent over Q₅ after restriction to the subgroup fixing the Tate frame in [Round 19](../019/Infinite.md). They remain independent after the AKS23 relation quotient. In fact, on the smaller closed commutator subgroup of the cyclotomic kernel, **each two-channel difference has image of rank six** over Q₅. No independent arithmetic Frobenius map between the equal-weight channel representations is used.

## The maps and the meaning of a difference

Use [FL4](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a8adec04d058dcc97df31891845b288eeced5bef/research/grh-comparison/69-relative-elliptic-and-entropy-tests.md) and [AKS28](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a8adec04d058dcc97df31891845b288eeced5bef/research/grh-comparison/90-relative-kummer-ks-and-finite-boundary.md). The selected 5-adic coordinate is x=215/96. The inputs are x, x⁵, 1−(1−x)⁵, with actual half-nomes t_*,t₀,t₁ of depths 1,5,2 and periods q_i=t_i². Neither lifted half-nome is defined by raising the original half-nome to its contact order.

Let H_i have bottom b and top lift X_i, and let T_i=Sym⁴ H_i(1). The maps of [FL10](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a8adec04d058dcc97df31891845b288eeced5bef/research/grh-comparison/70-relative-supported-coefficients.md) and [FL19](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a8adec04d058dcc97df31891845b288eeced5bef/research/grh-comparison/75-coherent-marked-limit-and-wild-coupling.md) are the inclusions ι_i into U, the pushout of the three T_i along the common bottom Z₅(5). In the full joint coefficient Sym⁴ H(1), H is the common-bottom pushout of the H_i. Thus U has the thirteen basis directions b⁴ and X_i^a b^(4−a), 1≤a≤4, with the final twist understood. The comparison of a pair of primal classes is the pushforward of their signed sum by these inclusions. On the dual side the compatibility map in [FL13](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a8adec04d058dcc97df31891845b288eeced5bef/research/grh-comparison/72-lagged-marked-transfer-and-relative-globalization.md) is the **difference of bottom restrictions**. The coupled FL19 dual is the fiber product, with arithmetic localization to the root. This does not impose equality of primal moments.

Write G_i for the finite-compatible raw signed g-moment of [AP34b](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/d7b5a1c8e77d223c73793afb0aead2520bb31c1f/research/additive-period-geometry/17-full-tate-moment-comparison.md) in channel i. In particular the result covers the two lifted-minus-root differences ι₀G₀−ι_*G_* and ι₁G₁−ι_*G_*, their difference, and arbitrary scalar combinations. These are tests in the stated pushout. FL19 does not prescribe a unique triple of scalar weights on the primal classes. [AKS33 §2](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a8adec04d058dcc97df31891845b288eeced5bef/research/grh-comparison/96-weighted-row-relative-correction-and-boundary.md) gives the row difference A₁(K₁−K₀)+(A₁−A₀)K₀ on a paired relative chart. Its two labels there refer to a fixed channel before and after a unit deformation. That identity does not identify the unequal-depth Frobenius endpoints by a unit.

Under the upstream rational identification, the nominal moving-label difference in each channel is −G_i/96. For the specific normalized moving difference (E_+−E_−)/(b₄(1−r₄)), the constants in [AKS31 §2](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a8adec04d058dcc97df31891845b288eeced5bef/research/grh-comparison/93-original-moment-relative-differential.md) give b₄(1−r₄)=−1/24, hence G_i/4. Reversing the orientation reverses the sign. These substitutions do not describe a general isolated-minus-moving mark, which has other terms in [AP42](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/d7b5a1c8e77d223c73793afb0aead2520bb31c1f/research/additive-period-geometry/23-higher-boundary-detector.md).

## A common commutator test

Let Γ be the absolute Galois group of Q₅(μ_(5^∞)), and C its closed commutator subgroup. The field L∞ of Round 19 is abelian over the cyclotomic tower, so C is contained in J=Gal(Q̄₅/L∞). The twists and all three H_i are trivial on J. The moment cocycles restrict there to well-defined continuous homomorphisms. On Γ the coefficient action is X_i ↦ X_i+u_i(g)b with u_i=κ(q_i), using a fixed compatible Tate generator.

The top component of G_i is the Kummer character of

    D_i^32,    D_i=∏_(ℓ positive odd) ((1−t_i^ℓ)/(1+t_i^ℓ))^(ℓ⁴).

This follows from AP34b's factor two and the label (2ℓ)⁴, by the norm over all roots. The products converge in Q₅. If d_i=v₅(t_i), the ℓ=1 term has first deviation −2t_i and all remaining factors are 1 modulo 5^(3d_i). Thus v₅(log D_i)=d_i. This top component vanishes on J since the marked root unit to the fourth power generates the principal units topologically and L∞ contains its compatible radical tower, as in [Rank.md](../019/Rank.md).

Put v_i=32κ(D_i) on Γ. With the left cocycle convention and [g,h]=ghg⁻¹h⁻¹, direct subtraction of the two cocycle expansions for gh and hg gives the X_i³b coefficient on [g,h]:

    4 (u_i(g)v_i(h) − u_i(h)v_i(g)).

Indeed the actions of gh and hg agree on the coefficients. Only the top term of the cocycle contributes to this coordinate under a shear minus the identity. No higher moment needs to be evaluated.

Choose the two Kummer characters on Γ of 5 and of a generator of 1+5Z₅. Their joint image is Z₅². To see this, valuation and the first principal-unit digit give independence modulo fifth powers over Q₅. A fifth root acquired in the cyclotomic union would lie in a finite abelian subextension, impossible for a nontrivial fifth-root field of degree five whose normal closure contains μ₅, as in Round 19. Thus the character image is onto modulo five and hence onto integrally by compactness. Choose g,h mapping to the standard ordered basis. Every rational 5-adic Kummer character in this computation is a linear combination of the two by valuation and principal logarithm, with the prime-to-five unit part contributing zero.

The coefficient above on this fixed commutator is therefore a scalar a_i with

    v₅(a_i)=v₅(d_i)+d_i−1 = 0, 5, 1 respectively.

Here u_i has valuation-coordinate 2d_i, while v_i has zero valuation-coordinate and principal exponent of order d_i−1. For any commutator the three first-bottom coefficients are the same triple (a_i) times the determinant of the two input character vectors. Consequently on C the first-bottom image of Σ c_i ι_i G_i is the single Z₅-line generated by Σ c_i a_i X_i³b for integral c_i. This is a statement about C. The entire J can have additional characters.

## Compression, exact rank and limits

[AKS23](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a8adec04d058dcc97df31891845b288eeced5bef/research/grh-comparison/87-three-channel-kummer-compression.md) gives the primitive top relation with residues (286,502,477) modulo 625 at 5. All three entries are units. In the quotient H′ by its invariant lift, two tops give a basis X,Y modulo b and the third is A X+B Y modulo b with A,B units. The further map is U→Sym⁴ H′(1). On the top-degree-three associated quotient the three cubic vectors X³,Y³,(AX+BY)³ are independent even modulo five, since the mixed coefficient 3A²B is a unit. A bottom correction to a top lift affects only lower top degrees. Thus for any integral coefficients the exact order of divisibility of this commutator image in the compressed first-bottom layer is

    min(v₅(c_*), v₅(c₀)+5, v₅(c₁)+1).

This is an exact test on that layer, not a divisibility assertion on the other layers. It proves independence over Q₅ in the compressed, full joint and FL19 coefficients. In particular the primitive Kummer relation itself does not annihilate the signed moments. Its coefficients relate the period columns in degree one. They do not relate the cubic powers that occur here.

For a combination with exactly two active, nonzero coefficients, the rational image on C has dimension at most six. The top vanishes, top degree three has dimension one by the determinant calculation, top degrees two and one have at most two directions each, and degree zero has just the common bottom. For the reverse inequality, C is normal in Γ and acts trivially on the coefficients. Thus conjugating an element of C shears its moment value by the coefficient action of Γ. The two active period characters are independent by the AKS23 minors. Choose a shear with one character nonzero and the other zero, and then reverse their roles. Applying shear minus identity once to the commutator value gives two independent leading quadratic directions. Applying it twice gives two independent linear directions, and three times gives a nonzero bottom. Indeed the leading multipliers from a cubic are 3,6,6 times the corresponding powers of the nonzero character. Along with the original vector these span six dimensions by the top-degree filtration. The two chosen top directions remain independent after compression, so the same proof applies there. In particular six is a lower bound on the rank on J, without asserting equality on J.

Finally FL4's unipotent obstruction excludes an ordinary nonzero equal-weight Galois intertwiner between the distinct channel modules. The diagonal rational Tate factor of [AP36](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/d7b5a1c8e77d223c73793afb0aead2520bb31c1f/research/additive-period-geometry/19-relative-frobenius-wild-markings.md) belongs to a relative horizontal correspondence with its source modification and extension correction. It is not such an intertwiner. The above calculation supplies no comparison of the two original supported cup homotopies, no unrestricted transport between their lattices and no conclusion about a scalar projection that kills the cubic directions.

## The selected alternating combination

The distinct normalized combination in [Reference.md](Reference.md) has the same commutator conclusion. Use the corresponding labels on each small-coordinate deformation, with isolated label 0 and moving labels +,−. Transport the same local combination

    Z_i = 24(E₀−E₊) + (252/5)(E₀+E₊+E₋)

to each of the three channels. At the root this is the selected a orientation in that note. This statement about the lifted channels prescribes the same label transport, without assuming a fresh global selection rule on each lifted curve.

Indeed the half-augmentation reference cancels and the isolated cyclotomic class is bottom-only. By AP42a the log of the rationalized top Kummer projection, writing t=t_i, is

    8(O₊−E) − (84/5)(E+O₊+O₋),
    O_± = Σ_(ℓ odd) ℓ⁴ log(1∓t^ℓ),    E = Σ_(ℓ positive even) ℓ⁴ log(1+t^ℓ).

Here E denotes a scalar series. The factor −1/3 on each row before combining is −16/(2·4!). The leading term from the first difference is −8t. The sum inside the apparent denominator starts with 15t², since the odd pair gives log(1−t²) and the first even term gives 16 log(1+t²). The rest has valuation at least 4d_i. Indeed the subsequent logarithm terms in t² have orders at least 2m d_i−v₅(m)≥4d_i for m≥2, and higher starting powers only improve this. Thus even after division by five the sum term has order at least 2d_i. The top character has zero valuation coordinate and principal exponent of order exactly d_i−1. The preceding commutator, compression and two-channel rank proof applies unchanged to these rationally normalized Z_i. This argument uses the full selected combination and does not discard the sum reference.
