# Which part of the discriminant can a comparison use?

Local argument pending review. Use the normalization and the two families of projections in [IR64 §§5–6](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/2369d9ad0643d674fef32db5aa43149876b96317/research/independent/66-qwitt-rank.md). Take a normal field K containing the coefficient field E, all embeddings of the point field F and the N-th roots of unity. Write d=[F:Q], R=log NΓ/d for an integral ideal, δ=log |disc F|/d and Γ*=𝔇_F⁻¹Γ⁻¹. For distinct embeddings i,j of F in K define

    I_ij = (i(a)−j(a) : a∈O_F) O_K,     λ_ij = log N(I_ij)/[K:Q].

These nonnegative numbers are unchanged under further extension. They satisfy Σ_{j≠i} λ_ij=δ. Write D_i(S)=Σ_{j∈S∖{i}} λ_ij. It vanishes on a singleton and equals δ on the full set. For a doubly transitive splitting group D_i(S)=(|S|−1)δ/(d−1).

## Local proof and minors

At a finite place w of K above p, localize the lattice O_F⊗O_K at w and complete. It decomposes by the places v of F above p. Within each v take an integral generator α of O_{F_v} over Z_p. For completeness choose an element lifting a residue generator and add a uniformizer to its unramified Teichmüller lift. Raising to successive powers of the residue cardinality recovers the lift in the closed generated ring by convergence of principal units to one under these powers (choose a nonzero residue generator). It therefore contains a uniformizer and the unramified ring, as required. Finite free Z_p-submodules are closed.

Embeddings in different factors have I_ij locally the unit ideal by the idempotents. Within one factor the difference of the two values of α generates I_ij by polynomial division. Computing the ideals after completion is legitimate by density of O_F in the product. The product over j≠i is the derivative of the local minimal polynomial up to a unit and hence generates the different in that embedding. This proves the row sum after taking normalized norms. Galois invariance gives the transitive case.

In coordinates via all embeddings the lattice Γ*⊗O_K is dual to Γ⊗O_K under the sum of coordinate products. Restrict the dual to vectors vanishing outside S. This intersection is exactly the dual of the projection of Γ⊗O_K to S. For any subset A of coordinates, the projected primal lattice has determinant ideal

    ∏_{i∈A} i(Γ) · ∏_{unordered pairs in A} I_ij.

Indeed in each local factor choose a generator of Γ_v, then use the first |A_v| powers of α multiplied by it. The omitted powers reduce integrally by the monic polynomial on the selected roots. The determinant is Vandermonde. This argument does not require a global power basis.

For J⊂S project the restricted dual onto J. Its determinant ideal is the inverse of the displayed ideal for S divided by that for S∖J, with the inversion applied to the **whole ratio**. Indeed its dual is the kernel of projection onto S∖J in the projected primal lattice. Thus compared with the product of the unrestricted target lines i(Γ*) for i∈J the normalized logarithmic index is exactly

    G(J,S) = Σ_{i∈J}(δ−D_i(S)) + Σ_{unordered pairs in J} λ_ij.

The first term charges missing embeddings. The second charges pairs used together. In particular a single active embedding has target i(Γ)⁻¹, of degree R even at wildly ramified primes.

## Consequence for IR64

Group the evaluation rows by root, or the coefficient-difference rows by a single tensor difference before applying field embeddings. Each group a maps integrally into Γ*⊗O_K by IR62a §3 and IR64 §6. Write S_a for the embeddings where its composite with the image W of the comparison is nonzero. For a nonzero exterior minor I let J_a be the rows used in that group. Then the finite correction of IR64 (11) satisfies

    C_I ≥ Σ_a G(J_a,S_a).

At a finite place take a basis of the saturated image W inside the extended trace dual. Its exterior product is primitive. Its group projections lie in the restricted dual above. In local bases for the projections to J_a the stacked matrix is integral, so its determinant is divisible by the product of their determinant ideals relative to the unrestricted targets. The determinant factor from the original map to W cancels between the two finite norms defining C_I. This proves the assertion, including for nonintegral maps. Substitution in (11) gives a bound computable from the field, active rows and nonzero minors. Further divisibility may improve it.

## Line version

For a nonzero comparison ψ from a Hermitian line T, put L equal to its signed normalized log cost. Let S_m be the active field embeddings in the entire primitive conductor m component. Then

    deg T ≤ R+L − ½ log( (1/N) Σ_{m|N} φ(m) Σ_{i∈S_m} exp(−2D_i(S_m)) ).

Indeed for a fixed active i at m the IR64 tensor differences that are nonzero have total weight at least φ(m), by the nonconstant-list argument in §7. Each uses a subset of S_m, so the singleton correction is at least δ−D_i(S_m). Substitute into (11). This refines the information in the coarser bound using only primitive weight. The discriminant cancels completely when every present conductor uses a single field embedding, even if that embedding changes with m.
