# One field index after taking the channel product

Local conditional deduction for the comparison problem of [IR52 §6](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/438fe509fa66209c5f72adc9bbdc4a73ed1283e5/research/independent/54-field-interpolation.md). This addresses the assembly cost once field-valued transport matrices exist. We do not assume the desired degree inequality.

## Rational assembly

Let the input and output lists in each of n channels have length D. Their mask maps are common across labels. Suppose the transports R_ij are invertible over one field F of degree d. Form the field matrix T_i=⊗_j R_ij first. Use the multiplication matrices of [Basis](Basis.md) **once on each entry of T_i**. The rational matrix has size dD^n, with indices (y,b) and (x,a), b and a running over the same integral basis. Copy only the original masks of y and x. This is the placement of [the Vojta preprint, p. 29](https://raw.githubusercontent.com/openai/math/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Vojtas-conjecture-and-strong-Bombieri-Lang-December-11-2026/paper.pdf), with a single extra index shared between L and M. Mask alphabets are unchanged and equal fiber sizes are multiplied by d. The extra number of bits across the middle cut is log₂ d. Applying multiplication matrices independently before taking the tensor product would give d^n copies instead.

Multiplicativity and additivity of ρ prove invertibility, with inverse obtained by the same construction. Simultaneous congruences R_ij≡R_*j modulo ℓ^b in O_F⊗Z_ℓ on integral matrices imply the assembled congruences. This does not require splitting or excluding ramified simulation primes. A congruence at only one prime of F over ℓ does not suffice.

For a channel family define its cost as the log-plus maximum over all labels, entries and embeddings at infinity plus the sum of log-plus maximum entry norms over all places above each rational prime, normalized by |ℓ|=1/ℓ. Then the joint rational maximum-entry height of the assembled family is at most

    Σ_j cost_j + 2δ + O(log²(2d)).

Indeed each tensor entry is a single product. Apply Basis to the family of all those products. The same estimate applies separately to inverses if their input costs are supplied. In particular if a fixed simulation set is handled by choosing representatives in O_F and otherwise only rational denominators occur, this bound uses one change of basis, independent of the number of channels. Archimedean maximum bounds are still required.

## Rank and the common quotient

At a completely split good certificate prime p, O_F/p ≅ F_p^d. The two local changes of basis on L and M put every assembled matrix into d diagonal blocks indexed by the same embedding σ. Each block is exactly ⊗_j R_ij^σ. This is simultaneous over all labels, and mask copying commutes with the changes of basis. No mixed tuple of embeddings occurs.

More generally let Δ_i^σ be any resulting family of discrepancies with input dimension N in each sector. For Δ_i=⊕_σ Δ_i^σ we have

    rank Δ_i = Σ_σ rank Δ_i^σ,
    codim ∩_i ker Δ_i = Σ_σ codim ∩_i ker Δ_i^σ.

The second identity follows by interchanging finite intersections and direct sums. Both normalized costs at input dimension dN are averages. In particular the two bounds of [Proposition 4.1 (4.5)](https://raw.githubusercontent.com/openai/math/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Vojtas-conjecture-and-strong-Bombieri-Lang-December-11-2026/paper.pdf) survive for blockwise tests when available in every sector. A low relative rank bound for **one** sector alone gives no uniform saving. If sectors outside a fraction η are controlled to ε, the bound is ε+(1−ε)η, sharp for zero and identity blocks when ε=0.

## Exactly what can be used at the decoder

A test confined to A and T₀ cannot automatically read a field index at L and M. If the input packet maps and the decoder are common to all sectors, they distribute over the preceding direct sum. The blockwise calculation then applies without sending the extra index. If the decoder depends on σ, a sufficient remedy is to copy σ, with a possible log d charge in the auxiliary alphabet. This charge is real in general. Take scalar probes with identical nonzero packet input 1 in every sector and require the output to be a different scalar c_σ in each sector over a field of size at least d. With k distinct deterministic messages sent to the decoder, its output on this input has at most k values. Hence k≥d. The example concerns deterministic copying, without a claim about arbitrary tensor restrictions.

There is an exact common-decoder test. On sector σ let V_σ be the subspace of tested inputs in a common vector space V and let f_σ be the required linear map on it. Define S and T on ⊕V_σ by summing the inclusions and the outputs respectively. A common linear decoder exists exactly when ker S ⊆ ker T. It is then defined on im S by descent and extended by a basis. Equivalently the rank of the stacked (S,T) equals the rank of S. More generally the least possible rank of T−DS over linear D is

    rank(S,T) − rank S.

Every D retains T on ker S. Choosing a complement of ker S and matching there attains this dimension. Pairwise compatibility alone fails for three distinct lines in a plane with zero pairwise intersections and inconsistent prescribed values on their one relation.

The remaining task is to construct the field transports with their common congruences and to bound this decoder defect for the actual Witt probes. Nor does the calculation alone check the adelic comparison with the enlarged middle wire. The [earlier translation obstruction](../073/Masks.md) still applies to literal translation alphabets.
