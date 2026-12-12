# What the A243 projections force for every integral lift

The universal statement holds for a **pointwise normalized** integral cocycle Y with Y mod 8 equal to the fixed representative y₈* of A244. I use the existence input of [Round 32](../032/Result.md) and assume the finite cocycle and signed-root identifications of [full.py](full.py). This argument does not prove V itself lifts integrally.

## Quantifiers and projection check

Equality of classes modulo eight is enough to arrange the normalization. Subtract the coboundary of an integral lift of the degree-zero coefficient witnessing the equality. Before doing so one cannot divide the cochain difference from V by eight. The fixed representative reduces pointwise to the marked y_low at four. [A242](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/ad742051d4e3005e7faf8f459f7cb9d446658b93/checkpoints/CP-A44-prescribed-single-column-digits.md) explicitly applies to every such normalized integral lift at four. [A243](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/ad742051d4e3005e7faf8f459f7cb9d446658b93/checkpoints/CP-A45-next-b-digit-and-reference-boundary.md) then gives its five projections modulo 32 in equation (243.2). The last two projected characters must be 2 and 15 by the literal mod-eight formula in A244. The bijection on the necessary patterns forces the entire list

    (α₀,α₄,α_Σ,δ₁,δ₃)=(1,25585,2,2,15).

Only necessity and uniqueness are used. There is no assertion that an arbitrary admissible assignment lifts.

I ran build() in a capped Python process and independently checked the five contractions of V modulo 32 and all five coordinates modulo eight against these formulas on all 32768 elliptic sections with both parities of the 15-coordinate. The pure rows of V are p,q,r modulo 32 as the middle-coordinate formula uses 3·11=1 modulo 32. The remaining tuple variations do not affect these checks. Changes by 2 in t or by 8 in l,m contribute multiples of eight to the odd coordinates. Changes in the central bits leave the pure rows modulo 32 unchanged. With fixed pure rows and fixed odds modulo eight, the middle component is determined modulo sixteen by solving for six times it. Thus these comparisons apply to the whole arithmetic pullback.

## The difference at 32

Define Z=(Y−V)/8 modulo four using the pointwise equality at eight. The cocycle law follows by dividing a congruence modulo 32. Equality of pure projections gives

    Z₀=Z₄=0 mod 4,       6Z₂=0 mod 4.

In particular Z modulo two is supported on indices 1 and 3, and consists there of two rational S-unit characters χ_a,χ_b. The marked action fixes the two lines modulo four with cyclotomic multiplier. More precisely D(g)e_j=det(g)e_j modulo four for j=1,3. This follows by expanding the monomials of the inverse matrix, using that both off-diagonal entries are even and odd units square to one modulo four. I checked the two columns on the same 32768 matrices.

Choose any compatible quartic Kummer exponents lifting these two characters. Subtracting e₁κ₄(a)+e₃κ₄(b) from Z leaves twice a binary cocycle. The residual action is trivial, so this is twice a vector of rational S-unit characters. Its coordinates 0 and 4 vanish already by the stronger congruence above. Equivalently, absorbing odd binary terms into the quartic parameters if desired,

    Y = V + 8e₁κ₄(a′) + 8e₃κ₄(b′) + 16e₂χ_c mod 32.

Here one uses κ₄(a d²)=κ₄(a)+2χ_d with compatible roots. In particular this correction factors through rational S-unit radicals, with no further algebraic radicals needed. It vanishes on the absolute kernel of the compositum of the elliptic tower and the rational radical tower. Hence every such Y has exactly the same restriction there as V, including any independently established two-bit commutator obstruction. Changes by integral coboundaries vanish on this kernel as well.

## Modulo sixteen

Modulo sixteen the correction is precisely 8(e₁χ_a+e₃χ_b). The forced five projections do not imply Y=V modulo sixteen, or even that one can attain this equality. Fix one integral solution Y₀. The set of normalized solutions is Y₀+8 Z¹(G_S,L) by pointwise division in the lattice. Thus their mod-sixteen differences relative to V form an affine translate of the residual integral image I_∞. This has dimension seven by A210 and CB93, with five torsion reductions and the two stable norm directions. Since residual coboundaries vanish, the count is exactly 128 as pointwise mod-sixteen cocycles. The offset of this coset from V is not determined by the projection calculation. Every normalized Y still factors modulo sixteen through the elliptic and rational radical compositum, since the u,w bits in full.py contribute only at precision 32 or higher to V.

One can likewise count the mod-32 possibilities without identifying the coset. The integral cocycle module has rank seven, since the coboundary module has rank five by vanishing of rational invariants and the free cohomology rank is two. It is finitely generated and torsion-free as a module of lattice-valued functions. A cocycle vanishing pointwise modulo four is four times another integral cocycle. Hence the normalized solutions have 4⁷ distinct pointwise reductions modulo 32. Neither count is a count of classes after taking coboundaries.
