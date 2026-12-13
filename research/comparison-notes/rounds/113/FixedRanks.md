# Fixed rank and corank at squarefree levels

Local proof for the first question of [IR75](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/c0777599c9e5f6b68bff51d41717416fa0e3adf7/checkpoints/CP-IR75-diagonal-closure.md), pending independent review. We use the local graph in [IR70](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/c0777599c9e5f6b68bff51d41717416fa0e3adf7/research/independent/72-qwitt-filtered-planes.md) and the global normalization in [IR70a](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/c0777599c9e5f6b68bff51d41717416fa0e3adf7/research/independent/72a-qwitt-prime-slopes.md) (5).

Fix rank r and corank c. At a place above p write e,f for the ramification index and residue degree, s=1 if f=1 and s=0 otherwise. Divide e−s=pq+b with 0≤b<p. Put

    M = q min(r,pc) + min(r,bc).

**Claim.** The exact set of local extra indices E₁ is f times the integers from 0 through M. At squarefree level N over a number field of degree d the maximum extra loss is

    (1/d) Σ_{p|N} (log p)/p Σ_{v|p} fᵥ Mᵥ.

One plane realizes the maximum simultaneously at every divisor of N. More generally one may independently prescribe any allowed value at each place over N. No bound on the height of that plane is asserted.

## Proof

Permute coordinates to use an integral graph matrix Y with c rows and r columns. Write k for the residue field. In R=C/pC=k[π]/(πᵉ) let F be p-th power. By the depth-one ghost graph, the lower coordinate of each free input reduces to F(x), where x is its top residue in R. The graph constraint in the dependent coordinates is YF(x)=F(Yx). Thus E₁ is the prime-field dimension of the image of

    x ↦ (F(Y)−Y) F(x).

Indeed the free inputs before this constraint contribute exactly the reference index efr, and the top reduction is onto. Entrywise F is meant throughout. Since F(R)=k[πᵖ], the image U is the k-span of all iterated shifts of the discrepancy columns by T=multiplication by πᵖ. In particular E₁=f dim U.

All columns belong to V=(πˢR)ᶜ since constants are fixed when f=1. For any a≥0,

    dim U ≤ ar + dim TᵃV = ar + c max(e−s−pa,0).

The first a layers use at most r columns each and the rest lie in TᵃV. See the [Lean layer lemma](../../formal/FixedRanks.lean). Taking a=0,q,q+1 gives M by separating r≤pc and r≥pc.

For equality, split each copy of πˢR into chains with exponents s+i, s+i+p, … below e, for 0≤i<p. There are bc chains of length q+1 and (p−b)c of length q, counting empty chains. The longest r chains, or all if fewer, have total length M. A single column can generate any suffix of one chain. For positive initial exponent h of that suffix use the matrix entry

    y = − Σ_{a≥0, hpᵃ<e} π^(hpᵃ).

Then F(y)−y=πʰ. For exponent zero we have f>1, so take a constant outside the prime field. Its discrepancy is a nonzero constant, equally effective. Use a distinct column for each chosen suffix and zero elsewhere. These chains are independent and shortening them gives every integer between zero and M.

Finally lift these matrices in a common chart by the Chinese remainder theorem modulo the pairwise coprime local prime powers with exponents eᵥ. Apply IR70a (5). This proves the claim.

## Where room matters

For p=2,e=4,f=1,r=c=1 the maximum is 2, strictly below the unrestricted hyperplane bound 3 in [IR75b](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/c0777599c9e5f6b68bff51d41717416fa0e3adf7/research/independent/77b-maximal-plane.md). With r=2,c=1 both chains fit and the maximum is 3. The argument gives no formula for higher prime powers, where the input coordinates satisfy additional carry equations.

## Exact transport under tame base change at depth one

Let the relative ramification index be a with p∤a. Write f′ for the upstairs residue degree. For 1≤h≤e let dₕ be the dimension over k of the graded piece of U at valuation e−h, using the filtration induced from Rᶜ. Then

    a E₁(K)/f − E₁(L)/f′ = Σ_{h=1}^{min(p−1,e−s)} dₕ (a−⌈ah/p⌉).       (1)

Divide by aep for the decrease of the normalized index of IR71 (18). For fixed r,c the sharp maximum of the right side is the sum of the largest r entries of the list of weights a−⌈ah/p⌉, each repeated c times, padded by zeros.

Indeed after separating the unramified extension, which only extends residue scalars, choose a uniformizer z above with zᵃ=uπ for a Teichmüller unit u. This follows by removing the principal unit from the ratio by Hensel's lemma. The upstairs discrepancy space is the sum for 0≤i<a of z^(pi) times the residue scalar extension of U. This follows by expanding the Frobenius inputs in the basis 1,z,…,z^(a−1). These summands occupy distinct powers modulo a by tameness. In summand i the piece at e−h survives exactly for pi<ah. This gives (1).

Each dₕ≤c. All pieces counted in (1) together have total dimension at most dim ker(T|U), since the corresponding filtered subspace is killed by T. Rank-nullity identifies this dimension with dim U/TU≤r. The largest weights therefore bound the decrease. To attain them, choose the individual monomials at the indicated positions in distinct row and exponent pairs using the discrepancy lifts above. Each chosen chain has length one. This proves sharpness even when several weights coincide. The same choices can attain both the maximum loss and maximum decrease by extending selected suffixes back to full chains: the chains ending at h=1,…,b are the longer ones, and then the lengths are constant until h=p. Here only chains with h≤e−s exist.

For p=2 the numerator in (1) is simply (a−1)d₁/2 when e>s. The result refines the tame first-step estimate of [round 105](../105/Descent.md). No distinct-residue argument applies to wild extensions.
