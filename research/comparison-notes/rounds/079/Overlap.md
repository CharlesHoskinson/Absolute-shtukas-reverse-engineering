# Correcting Hermite transport inside an enlarged jet space

Local proof pending review. This changes the correction analysis in [the Vojta paper, §4](https://raw.githubusercontent.com/openai/math/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Vojtas-conjecture-and-strong-Bombieri-Lang-December-11-2026/paper.pdf). It uses spare Taylor orders instead of charging full ambient dimension for boundary rows. The ordinary packet overlap method is in [OpenAI HermiteLeakage](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/OAI/NumberTheory/ABC/Transport/HermiteLeakage.lean). No height theorem is used.

## Linear statement

Over a field k let F_x be sections of one projection π from V to k^b. Indices x are integer sample labels, with their images in k used for polynomial arguments. Let B_x contain the image of F_x with dimension ≤(1+η)b. Choose m distinct nodes 0,…,m−1 in k, multiplicity ν≥1 and N=mν. For each standard basis vector e_j assume a V-valued polynomial w_j of degree ≤D with w_j(0)=F_0 e_j. At the input nodes i and output nodes i+t assume that its Hasse coefficients of orders below ν and ν+c−1 respectively belong to the corresponding B_x. Here c≥1 is the correction length.

Write E for Hermite sampling of orders 0,…,ν−1 at the input nodes. On polynomials of degree <N it is invertible by the Chinese remainder theorem. For any a₀=1, a₁,…,a_{c−1} put

    C f(X) = Σ_{u<c} a_u [Z^u] f(X+t+Z),       R = E C E⁻¹.

C preserves the leading coefficient and degree of every nonzero polynomial. Thus R has determinant one. Write F and G for the slotwise input and output sections. Then

    rank((R⊗I_V)F − G(R⊗I_b)) ≤ (2ηN+D)b.                           (1)

**Proof.** Take U=(R⊗I_V)(⊕ B_i) and W=⊕ B_{i+t}, repeating each node ν times. Their dimensions are each ≤(1+η)Nb. If D<N, the (N−D)b polynomials X^h w_j for 0≤h<N−D are independent by taking the least nonzero coefficient and applying π. Their input samples lie in the input enlargement by the product rule. Their corrected samples lie in W because output order l uses only coefficients of orders l+u≤ν+c−2, multiplied by binomial(l+u,u) and a_u. The product rule again applies. Thus dim(U∩W)≥(N−D)b, also true for D≥N. This step needs no division by factorials.

The sections A=(R⊗I_V)F(R⁻¹⊗I_b) and G have images in U and W. Their difference lands in the kernel of the common slot projection restricted to U+W, a surjection onto dimension Nb. By [PacketOverlap.overlap](../../formal/PacketOverlap.lean), its rank is ≤dim U+dim W−dim(U∩W)−Nb. Precomposition by R⊗I_b preserves rank. This proves (1).

## Congruence and costs

For integers t≡t₀ mod ℓ, ℓ prime ≥m, choose a_u equal to the least nonnegative residue of (t₀−t)^u modulo ℓ^c. Then R is integral at ℓ and equals the ordinary shift matrix for t₀ modulo ℓ^c. Indeed E is invertible over the localization and the omitted powers vanish there modulo ℓ^c. This works simultaneously for integrality at all primes ≥m. In particular t₀=0 gives the identity residue.

For clarity an elementary height bound suffices. Put M=(m!)^(2ν). The Hermite cardinal polynomial at node j and order h is (X−j)^h times
the product over i≠j of ((X−i)/(j−i))^ν, times the truncation through degree ν−1−h in Z=X−j of the reciprocal of that product at j+Z. This has the specified samples. The product denominator divides (m!)^ν and the truncated reciprocal has denominators dividing (m!)^ν, since a term of order k uses k differences. The absolute coefficient sum of the product is ≤(m+1)^N. The reciprocal coefficient at order k has size ≤binomial(N+k,k) by expanding the negative powers, hence ≤2^(2N). Converting Z to X and multiplying by the first factor adds at most ν(m+1)^ν to the multiplicative bound. Substituting X=i+t+U+Z costs at most (m+|t|+2)^N. Taking the weighted sum of distinct coefficients costs at most ℓ^c. Thus including the row sum factor N and log M the joint log cost is

    O(N log(2+m+max |t|)) + max c log ℓ.

All maxima refer to blocks with common m,ν. In particular common denominators need only be paid once across any number of parallel blocks. The ordinary inverse uses shift −t. A separately corrected reverse need not invert the forward matrix.

## Specialization to horizontal packets

Use [Supports](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/OAI/NumberTheory/Vojta/Unbounded/LinearForms/HorizontalPacket/Transport.lean#L53-L71) for horizontal curves of degree h≥1 in mask dimension d, aperture a, parameter σ and q. Taking the lifts at zero gives D=4hd²q and η=4d³σ/a. Choose ν=floor(σq/2), c≤ν, σq≥max(4,d³), 0<σ≤a/(2d³), and m=ceil(4h/σ²). Then ν+c−1≤σq, N≥hq/σ and (1) gives relative leakage ≤8d³σ/a+4d²σ. For an integral shift the samples use its integer labels. For a shift in the Witt ring use an integer lift modulo p^s at the testing prime, and the base residue for the matrix. A common integral algebraic shift needs no correction.

The ambient dimension has disappeared from (1). Its other occurrences in packet size and decoding remain. The numerical choice replaces part of the interpolation multiplicity with correction depth. It requires c small compared with σq.

[Exact tests](check.py) take w=(1,X^p) over F_p with b=1 and η=0. Orders 1 through p−1 vanish at each node. The maximum discrepancy attains D=p in three examples. A failed depth condition gives rank 20 against a putative bound 5. This negative control prevents using (1) without the extra samples.
