# A rational jet determinant in place of the surface inequality

Local proof for review. The following weaker two-row inequality suffices for the small-active-prime consequence of [round 177](../177/Adaptive.md). It uses the geometric generic fiber argument of [IR42 §4](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/63189622796cde44a685e1d8b15aa982fa5b3d93/research/independent/44-two-modifications.md), but no arithmetic Bogomolov–Gieseker theorem, arithmetic intersection formula or choice of smooth cutoff. It does not establish IR44.2 with its original constants.

Let z be rational other than 0,1, with logarithmic height H. Let d≥2, 0<α,β≤1 rational and δ=(α+β)/d. Take rational θ_i in [0,1] with circular separations at least δ, and nonzero rational λ_i. Use the finite minima m_p and real norm P of [IR44 (2)](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/1d7774d6b55f09e513425d81ee9520fd460ae668/research/independent/46-number-fields.md) over the rationals. Explicitly at p dividing the numerator or denominator of z take the minimum of v_p(λ_i)−θ_i v_p(z). Otherwise use the minimum of v_p(λ₁)+α v_p(1−z) and the valuations of λ_i−λ₁ for i>1. At infinity put v_i=λ_i|z|^{-θ_i}. Use its Euclidean norm except when |1−z|≤1/2, when the orthogonal projection onto the constant vector is multiplied by |1−z|^α before taking the norm.

We obtain, with an absolute implied constant,
$$
 \log P-\sum m_p\log p\ \ge -
 \frac{α}{2β}\log d-\left(\frac{α}{d}+3β\right)H
 -O\left(d+\frac{dα^2}{β}\log(4/α)\right). \tag{1}
$$

## A rational matrix of full column rank

Fix all inputs while k tends to infinity. In the rational frame X_i of IR42, take columns T^j X^I for all |I|=k and all integers j with
$$
                 0≤j+θ\cdot I<kδ.
$$
Here X^I denotes the symmetric monomial. At w=1,z choose rational matrices A_w with first rows respectively (1,…,1) and λ, completed to bases. For weight γ=α,β respectively take as rows the Taylor coefficients at w of the components indexed by I after applying Sym^k A_w, in orders
$$
                   0≤l<\lceil γ I_1\rceil .
$$
Taylor coefficients are divided derivatives in the variable T−w.

For clarity, over the complex numbers take a smooth projective Galois cover of the T-line containing t^N=T and the required roots of T−1,T−z. Choose N clearing all exponents. In a trivial bundle set X_i=t^{Nθ_i}e_i. Modify at both fibers by the indicated first rows in that frame to orders γ times the full fiber. The normalized slope is −δ. A maximal destabilizer would be invariant and its saturation in the trivial bundle descends in the X frame. If it contains an axis, intersection with the modified bundle costs the full normalized α+β since both rows are nonzero there. The saturated bundle has degree at most zero. Otherwise on the intermediate t-line the saturation has no section after twist by (Nδ−1)∞, taking N also divisible by the denominator of δ. Indeed an eigensection would involve only one axis by separation of the characters j−Nθ_i. Riemann–Roch bounds its slope by −Nδ. Its pullback is saturated since the quotient is locally free. Both cases exclude destabilization.

Symmetric powers are semistable by characteristic-zero tensor semistability ([Bost–Chen, Theorem 1.1, p. 2](https://arxiv.org/pdf/1203.0216v1#page=2)) and the symmetrizing direct summand of the same slope. A kernel vector gives a section of that symmetric power. At 1,z the divisibility conditions are exactly those for the number of factors along the modified direction. At zero the columns are regular, and at infinity the maximum normalized pole order is strictly below kδ. Twisting by the corresponding integral pole divisor still leaves negative slope. Thus the kernel is zero.

## Row changes and volume factors

Write r for the number of multiindices, N_c for the number of columns and L_γ(I)=ceil(γ I₁). Then N_c=rkδ+O(r), and the excess of rows over columns is O(r). Put
$$
 D_k=\sum_I(I_1^2-I_1 I_2)=rk(k+d)/(d(d+1)).
$$
The identities Σ I₁I₂=rk(k−1)/(d(d+1)) and Σ I₁²=2Σ I₁I₂+rk/d follow by differentiating the generating product ∏(1−x_i t)^{-1}.

At a place choose a constant scaling matrix S for the input frame at a center. Let ℓ be the prescribed first row. Choose U orthogonal at infinity or integral unimodular locally with first row proportional to ℓ S^{-1}, normalized to norm one in the Euclidean or maximum norm. Local scalars with fractional valuations may be taken in a finite extension, with the absolute value extending |p|=1/p. Replace A_w by U S. The first row is rescaled by a scalar of absolute value 1/||ℓ S^{-1}||. This induces a triangular change of the retained jets, since an output with index I only uses inputs with first index ≥I₁. At order l one retains the monomials with I₁>l/γ.

The log absolute determinant of this row change is
$$
 γ D_k\big(-\log\|ℓ S^{-1}\|+\log|\det S|-\log|\det A_w|\big)+o(D_k).
$$
Indeed the first scalar exponent is Σ L_γ(I)I₁ and the determinant exponent on the complementary block is Σ L_γ(I)I₂ by symmetry. Their difference is γ D_k+O(rk), and the latter exponent is γ D_k+O(rk). The rational determinants cancel by the product formula.

At infinity use unit symmetric tensors throughout. This multiplies each column by the square root of its multinomial coefficient and divides each row by the analogous factor. The total log adjustment is O_d(rk), since column counts are kδ+O(1) and the weighted sum of I₁ times the log multinomial equals k/d times the unweighted sum. Thus no factorial cost survives.

For a rectangular matrix use the maximum absolute maximal minor. A row change B costs at most −log|det B| plus the log size of its complementary minors and a combinatorial term, by the complementary-minor identity for B^{-1} and Cauchy–Binet. These extras are o(D_k): the complementary size is O(r), each entry is at most exp(O_input(k)) and log r=O_d(log k). This also holds for the triangular subtractions below, since binomial coefficients of orders and exponents O(k) have at most exponential size. Outside a fixed finite set all transformations and subtractions can be taken integral unimodular. The sum of the log maximal minors of the original rational matrix is nonnegative by any one nonzero minor.

## Local estimates

At the first point take S=Id. At finite places all transformed entries there are integral by the binomial formula, including negative powers. At infinity Cauchy's bound on |T−1|=α/4 costs O(kα log(4/α)) per row since |j|≤k. There are αrk/d+O(r) such rows. Orthogonal symmetric powers have operator norm one in unit symmetric coordinates.

At the second point outside the close places take S diagonal with entries |z|^{θ_i} in absolute value. Here close means |z−1|_p<1 at a finite place or |z−1|≤1/2 at infinity. At finite nonclose places the normalized Taylor coefficients are bounded by
$$
 |z|^{-l}\max(1,|z|^{kδ}).
$$
Indeed use binomial coefficients of T^j at z and the column scaling |z|^{θ·I}. At infinity allow an extra exp(O(k)) by the same formula. For finite places the normalized first-row norm has log −m_p log p. At nonclose infinity it is P.

At a close place use a unitary or integral unimodular matrix U₁ with first row proportional to the all-ones row. In its coordinates expand at 1, and from each component I subtract the Taylor polynomial of orders below L_α(I). This is a block row subtraction from the z rows using the retained 1 rows. For the second scaling use S=diag(s,1,…,1) U₁ with |s|=|z−1|^{-α}. Apply Sym^k S to the remainder in original coordinates, then the normalizing U. Equivalently one applies the diagonal stretch directly to the remainder in U₁ coordinates. At p take U₁ with remaining rows the coordinate covectors 2 through d. Then ℓ S^{-1} has entries λ₁/s and λ_i−λ₁, giving exactly the required m_p.

The remainder of a component has order at least L_α(I) at 1, so its l-th Taylor coefficient at z after stretching is at most |z−1|^{-l} at finite places, by expanding the convergent binomial series. At close infinity allow exp(O(k)) on top of this. Indeed on the circle of radius 3/4 about 1 the original monomials cost exp(O(k)). Sum the Taylor tail on the circle of radius |z−1|/4 about z, where |T−1|≤5|z−1|/4≤5/8. This gains |z−1|^{L_α(I)} up to exp(O(k)), and Cauchy gives the claimed bound. The normalized row norm is at most an absolute constant times P because λ differs from v by O(|z−1|)||v|| and P≥|z−1|^α||v||. The same comparison holds in dimension d with no dimension factor.

## Summation

Use the minor bound above and Hadamard at infinity (row lengths add only O(log N_c) per row). The sum of log|det S| at z is α A+O(d), with A the sum of −log|1−z| over close places. Indeed the omitted diagonal scalings at finite close places have |z|=1, and the omitted archimedean diagonal term is O(d). By the rational product formula A=H+O(1). The factors |z|^{-l} would cancel over all places. At close places their replacement costs at most A+O(1) per unit of l. Since Σ_I L_β(I)(L_β(I)−1)/2=β²D_k+O(rk), this costs β²H after division by D_k, up to O(β²).

The positive column-growth cost after division by D_k is at most β(d+1)δ H, since Σ log⁺|z|=H. The first Cauchy error contributes O(d α² log(4/α)), and the second archimedean error O(d β). Taking k to infinity gives
$$
 0≤α\log\sqrt d+β(\log P-\sum m_p\log p)
 +β((d+1)δ-α+β)H+O(dβ+dα²\log(4/α)).
$$
Now (d+1)δ−α+β=α/d+(2+1/d)β. This proves (1).

## A sharper coefficient by keeping distinct columns

In (1) one can replace 3β by β. Here is the separate refinement. At a nonclose place retain the exact factor |z|^{j+θ·I} in each second block entry instead of its maximum. In each term of a maximal minor the second rows use distinct columns and their number is n=βrk/d+O(r). For each I the available exponents are spaced by one inside [0,kδ). Thus the sum over n choices lies between
$$
 n^2/(2r)-O(n)\quad\text{and}\quad nkδ-n^2/(2r)+O(n),
$$
by summing the minimum costs for each I and applying Cauchy–Schwarz, also to the reflected exponents. Relative to the previous bound this saves (n²/(2r)−O(n)) times |log |z|| at every nonclose place. The entrywise determinant expansion instead of Hadamard adds at most log(N_c!)=o(D_k) at infinity. The nonclose sum of absolute logs is 2H+O(1). After division by D_k the saving is β²(d+1)H/d up to O(β²). Subtracting this from the earlier coefficient leaves αβ/d+β² before dividing by β. The improvement is still short of the IR44.2 coefficient (d−1)β/(2d).
