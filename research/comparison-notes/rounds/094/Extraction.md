# Exact reduction of homogeneous comparison to level one

Local deduction pending review, on [IR65 §9](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/472f66f882c7c008995bcf94acb0e31ea934090a/research/independent/67-qwitt-planes.md) and [IR62a §3](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/1f87609289ef9ff28688eef81bda7c64fc592f34/research/independent/64a-qwitt-simultaneous.md). Let C be any Hermitian line over the integers of a number field F. Set I=Γ*, the ordinary trace dual. Define λ_k as the smallest maximum over embeddings of the local norms of a nonzero integral F-linear map C^k→I. Such a minimum exists by discreteness. Let L be the signed IR65 cost for a nonzero rational-order-linear map at level N and weight b≥1.

Choose **any divisor-minimal active conductor m**, and put k=bN/m. Then

    L ≥ log λ_k + log(m/φ(m)).                                   (1)

In particular if C has a nonzero integral section t of norm ≤1 at every embedding, the infimum of L over all levels and positive weights equals log λ₁. It is attained at level and weight one. This applies to every algebraic point of the three-marked projective line with no omitted places and the sup metric. The second coordinate section suffices away from infinity. There is no degree restriction and no support hypothesis. For a fixed weight the same argument gives the optimum log λ_b over levels. These are statements about existence without extra naturality constraints.

## Integral extraction

Scale the given map by a rational number until integral and primitive at every rational prime. This is possible by clearing denominators and dividing by the common content in integral bases. The product formula preserves L, which is now log of the real operator norm. Denote the m-component multiplier by z, an element of Hom_F(C_F^k,F) tensored over ℚ with ℚ(ζ_m). For 0≤i<m use the coefficient map

    u_i = (1/m) Tr_{ℚ(ζ_m)/ℚ}(ζ_m^(−i) z),

with trace on the cyclotomic factor alone. We claim each u_i sends C^k into I.

Fix p and decompose N=p^j L₀, m=p^r n with p not dividing L₀. Split the prime-to-p factor at conductor n over ℤ_p. In each field place above p choose a local integral frame x of C. Apply the map to the IR65 local generator, whose m coordinate is x^k. Its image belongs to the actual dual order. Truncate the p part from j to r by duality with Verschiebung. This forgets higher coordinates, with no scalar, as in IR62a (5). In this n factor every lower coordinate is zero since its conductor properly divides m. Thus the normalized trace pairing at level p^r can be tested against the **entire** primitive top projection of the marked ideal, which is Γ tensored with the primitive integer ring, by top surjectivity. For r=0 this is just the ordinary pairing. Consequently

    z(x^k) ∈ I_p ⊗ (p^r O_{p^r}^*) ⊗ O_n

locally, with O_d=ℤ[ζ_d] and star the ordinary cyclotomic trace dual. Here I_p means the corresponding local factor. The n-part is unramified, n is a unit and the cyclotomic integer lattice factors integrally for coprime conductors. This is the localization of I ⊗ m O_m^*. Taking any displayed trace divided by m is therefore integral into I. Local frames suffice and no splitting of F and the cyclotomic field as disjoint fields is required. Minimality is essential. The identity multiplier at an active prime layer of the unmarked rational group ring with lower component present has trace coefficient (p−1)/p.

## Infinite estimate and optimum

At each field embedding, append zeros at the nonprimitive roots of order dividing m. The inverse Fourier coefficients are the u_i. They cannot all vanish since z is nonzero. At every embedding their norms are at most φ(m)/m times exp L by the triangle inequality. The primitive multipliers have operator norm ≤exp L since the domain and range carry the same Parseval factor. Choosing any one nonzero coefficient proves (1). Precompose it with multiplication by t^(k−b) to reduce to exponent b at no cost. Conversely a minimizer at exponent b gives a level-one map with finite norms ≤1, proving equality.

## Consequences for the degree problem

Put B=δ+R. The minimum is h−B plus a nonnegative error in logarithmic units at weight one. IR65 bounds this error by δ/2. For a primitive integral map u let J be its image index ideal in I and let a_σ be the log operator norms. The exact excess over h−B is

    log NJ/[F:ℚ] + max a_σ − mean a_σ.

Thus searching for a comparison reduces to the arithmetic of one metrized ideal. This does not prove that the excess or the entire cost is small uniformly. The reduction need not hold for lines without small sections, for arbitrary non-order-linear maps or for comparisons recentered by a field extension.
