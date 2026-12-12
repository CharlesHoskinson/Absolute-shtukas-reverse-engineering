# A single binary extension for the extra column

Use the AT-1 conventions of [Digits](../027/Digits.md), [Scalar](../027/Scalar.md) and [Projection](../027/Projection.md). In particular R₇ is the specified free coordinate, with its sign fixed. Let W be any integral primal local tuple whose evaluations sum to a functional F vanishing on U₃ modulo eight. Take W₂=Z′ and the negative of the basis dual to R₇ at seven, zero elsewhere, for F=Z′−R₇. This prescription uses the pairing itself to fix the sign. A simultaneous reversal of the cup order with the *same* Frobenius row can change the requested bit.

By [A175](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/ad742051d4e3005e7faf8f459f7cb9d446658b93/checkpoints/F0-5c-A33-exact-global-modulus-sixteen.md) the first norm is N=100−1290=−1190. By [A205](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/ad742051d4e3005e7faf8f459f7cb9d446658b93/checkpoints/F0-5c-A35-explicit-119-hyperplane.md) its residual e₃χ_N belongs to the synchronized image at sixteen. Subtract integral torsion to give g exactly this reduction. Then

    F(g) = 8 ε(W) mod 16.

The following finite test for ε requires no dual lift of the norm. It uses a global module of order 65536 with only one coordinate beyond eight. In particular it applies to W for each of Z′−R₇, H′−R₃, η−R₃, R₅, R₄₃ and R₁₇−R₇ by the tables of Round 27.

## Construction and proof

Put T=Sym⁴ T₂E(1), L=T*(1). In T/2 use the marked m_j=X^(4−j)Y^j. Form

    E = (T/16)/(8 ker(e₃:T/2→𝔽₂)),
    0 → 𝔽₂ → E → T/8 → 0,      1 ↦ 8m₃.

The residual action is trivial, so the quotient exists. Use the actual twisted action induced from T/16. A direct sum of five independent scalar actions would generally give a wrong result.

1. Find a global β in H¹(G_S,T/8) with localizations W_v+τ_v modulo eight for integral local torsion τ_v. Such a β exists by the finite primal argument of [Result](../027/Result.md). Indeed the tuple annihilates the intersection of the global dual image and the product of integral dual images. Its two annihilator summands are the primal global image and the reductions of local primal torsion. Include the modified real place.
2. Find **any** global lift b of β in H¹(G_S,E). It exists since its connecting obstruction in H²(G_S,𝔽₂) vanishes locally by the integral lifts W_v+τ_v. Localization here is injective by Kummer and Brauer reciprocity over the S-integers of ℚ, whose Picard group vanishes, with two inverted.
3. At v choose a squareclass a_v such that the image of χ_(a_v) under 1 ↦ 8m₃ equals the class of W_v+τ_v−loc_v b in H¹(G_v,E). Exactness supplies these classes. Compute

    ε(W) = Σ_v (a_v,N)_v    in 𝔽₂,

where Hilbert symbols are additive. All positive degree-one groups at the real place have their usual meaning.

Indeed g takes values in the Cartier dual of E since its residual as a cocycle is exactly e₃χ_N, with no residual coboundaries. Evaluation on 8m₃ gives the order-two character χ_N. The global pair b,g contributes zero in the sum by reciprocity. Torsion τ_v contributes zero by integral local liftability of g. The remaining pairings are exactly the displayed Hilbert symbols in the subgroup 8ℤ/16. This proves independence even of nonunique local preimages and of the choice of β. Independently, two choices of g with the same residual modulo torsion differ after torsion by inclusion from U₃, so F changes by twice a multiple of eight. Individual coordinates may change, for example adding twice y₁ changes R₃ by eight and preserves this residual.

## Single-place version

Write a_p=p^t u with u a unit at p and [u/p] the nonsquare bit. The terms at 3 and 43 vanish since N is a square there. The remaining entries are

| v | bit |
|---|---|
| ∞ | sign bit of a_∞ |
| 5 | [u/5]+t |
| 7 | [u/7] |
| 17 | [u/17] |
| 2 | t+(u²−1)/8 modulo two |

Indeed N/p has residues 2,5,15 at 5,7,17, respectively. At seven the nonsquare unit and the minus sign in the uniformizer self-pairing cancel. At two N has squareclass 10. As a check, the changes at (∞,5,7,17) from adding global 8m₃χ_a to b are

    a=−1    1010
    a= 2    0100
    a= 7    0101
    a=17    0110

by the same formulas. They form a basis. Thus one can require zero bits at these four places when solving for b, then use **only** the dyadic expression. For instance adding a=2 flips both the five and dyadic terms, so the dyadic answer without synchronization is ambiguous.

This is a finite cohomological test given the local integral reductions and normalized marks of Round 27. For a literal finite search, either global cocycle paired with its module action defines a homomorphism to the finite semidirect product of the module by the action image. Its kernel cuts out a Galois field unramified outside S of degree bounded by the order of that product. The finite list can in principle be enumerated by the local discriminant bounds and Hermite–Minkowski, then the localization and preimage equations are finite. No practical runtime bound or numerical value of ε is claimed. The next calculation is a small explicit representative β and its one-coordinate lift, or equivalent local restrictions.
