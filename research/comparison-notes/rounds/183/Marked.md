# Optimal linear comparison from the full grid to the transverse differential

Local proof for review. The source is the full grid of [IR44 (2)](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/1d7774d6b55f09e513425d81ee9520fd460ae668/research/independent/46-number-fields.md) at weight one, including vectors with some coordinates zero by the same norm formula. The target is [AD2–3](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a8adec04d058dcc97df31891845b288eeced5bef/manuscript/18-arithmetic-differential-lattice.md). This computation is independent of the determinant proof in [round 182](../182/Comparison.md).

Let a+b=c be positive primitive, excluding 1+1=2. Put z=−a/b, t=a/b, d≥2 and θ_i=i/d for 0≤i<d. On E=ℚ^d use the IR44 norms at α=1. At infinity the squared norm is Σ t^{−2i/d}|λ_i|². At p the norm is p^{−m}, where
$$
 m=\begin{cases}
 \min_i(v_p(λ_i)-i v_p(z)/d), & p\nmid c,\\
 \min(v_p(λ_0)+v_p(c),\min_{i>0}v_p(λ_i-λ_0)),&p\mid c .
 \end{cases}
$$
Retain the fractional weights when taking operator norms. For a rational metrized line T with generator u of its integral lattice let L=‖u‖_∞=exp(−deg T). Define the multiplicative cost of a map as the product of its operator norms at all places.

**Theorem.** Among all nonzero rational linear maps E→T the exact minimum cost is
$$
 L\sqrt{a^{2/d}+b^{2/d}}. \tag{1}
$$
The functional λ↦(λ₁−λ₀)u attains it. This is a comparison with positive degree on the source side. Indeed the minimum degree of a rational quotient line with its actual quotient norms is log of the square root in (1). We make no assertion about higher-rank quotients here.

## The finite norm splits exactly

Set
$$
 D_0=λ_0-z^{-1}λ_{d-1},\quad D_i=λ_i-λ_{i-1}\ (i>0),\qquad
 w_{ip}=\frac{(i-1)v_p(a)-i v_p(b)}d.
$$
Then
$$
 m=\min_i(v_p(D_i)-w_{ip}). \tag{2}
$$
For p dividing c, the D_i with i>0 generate the ordinary differences and their sum is λ_{d−1}−λ₀. The remaining generator is (1−z^{-1})λ₀ modulo those differences. This gives (2). Otherwise the forward bound follows from the ultrametric inequality. For the reverse bound use
$$
 λ_i=\frac{\sum_{j≤i}D_j+z^{-1}\sum_{j>i}D_j}{1-z^{-1}} .
$$
For e=v_p(z)>0 the denominator has valuation −e. The first group after division gains e, and every j>i has (j−1)e/d≥i e/d. For e≤0 the denominator is a unit and the first group has weights j e/d≥i e/d, while the second gains −e. These arguments include vanishing coordinates.

## The real norm and the minimum

Write a map as Σ r_i D_i times u. Put F=∏_p max_i |r_i|_p p^{−w_{ip}}, the exact product of the finite operator norms by (2), with equality tested on one D-axis at each place. Set x_i=t^{i/d}r_i, τ=t^{−1/d}. By the product formula, every nonzero coordinate satisfies
$$
 F|x_i|≥a^{1/d}.
$$
In the real orthonormal coordinates t^{−i/d}λ_i the coefficients of the map divided by u are x_i−τx_{i+1}, with x_d=−x_0. The minus sign follows from z<0. Hence
$$
 \sum_{i=0}^{d-1}(x_i-τx_{i+1})²
 =(1-τ)^2\sum_i x_i²+τ\sum_i(x_i-x_{i+1})² .
$$
If m_* is the smallest nonzero absolute coordinate, the second sum on the right without τ is at least 2m_*². With a zero there are two boundary edges of a nonzero run in the signed cycle, including both edges when d=2. Without zeros there must be a sign change, costing at least 4m_*². Thus the norm is at least L√(1+τ²)m_*. A single nonzero coefficient attains equality in both the finite and real estimates. This proves (1).

If each finite norm must be ≤1, the exact minimum **real** norm becomes
$$
 L\sqrt{a^{2/d}+b^{2/d}}\min_i\prod_p p^{w_{ip}-\lfloor w_{ip}\rfloor}.
$$
Indeed v_p(r_i)≥−floor(w_{ip}) independently. The least positive admissible r_i is their product of prime powers, and the same single-axis proof applies. The finite norm condition here is literal contractivity, which can be stricter than preserving the unit balls of fractional norms.

## Actual comparison at the marked relation

For the AD lattice let ℓ=(x_b−x_a)/c, R=rad(abc) and ℓ(u)=η/R as in AD2. Thus L=η/(R‖ℓ‖). Place an additive logarithmic triple in E by taking λ₀=x_a, λ₁=x_b and filling the other entries, for instance by x_c. This is a rational linear embedding since x_c is determined by x_a,x_b. The map
$$
 \Phi(λ)=\frac R{cη}(λ_1-λ_0)u
$$
sends each embedded triple to its actual class in T. It kills the ambient constant direction. When the AD domain omits a unit coordinate, insert zero there before embedding. The scalar does not change its total cost, so even among maps required to agree with the marked relation the minimum is exactly
$$
 \frac{η\sqrt{a^{2/d}+b^{2/d}}}{R\|ℓ\|}. \tag{3}
$$
The embedding is algebraic on rational vector spaces. No isometry or integral embedding of the original AD lattice into E is assumed. When d=2 the other coordinate D₀ is exactly cx_c/a. For the higher Taylor jets in [CJ3–4](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a8adec04d058dcc97df31891845b288eeced5bef/manuscript/20-prime-dependent-jets.md), the same scalar projection to the transverse value uses η=1 in the relaxed line with image R^{-1}ℤ and the same AD real normalization. This last metric is a stated choice for comparing transverse values, not a claim about a norm on the full jet module.

The quotient degree in (1) minus the log cost in (3) is exactly deg T. Since ‖ℓ‖ is comparable to 1/c, the minimum log cost is
$$
 (1+1/d)\log c-\log R+\log η+O(1)
$$
with an absolute error. Increasing d removes the extra (log c)/d but leaves the full AD3 deficit. A uniform sublinear upper estimate for these marked maps with d tending to infinity would already imply sharp abc, and conversely by AD2c. This is an obstruction to obtaining the missing estimate simply by selecting a better linear functional on this source. It gives no such upper estimate and does not rule out another object or a nonlinear construction.

## All quotient ranks for irreducible grids

For the same source E one has deg E=log c. In the D coordinates the sum of the finite log determinant norms is
$$
 \sum_{i,p} w_{ip}\log p=\tfrac{d-1}2\log t-\log a .
$$
The real log determinant norm in these coordinates is −(d−1)log t/2−log(c/a), since det(λ↦D)=1−z^{-1}. Negate the sum.

**Proposition.** If X^d−z is irreducible over ℚ, every rational quotient of rank k with quotient metrics has degree at least (k/d) log c.

Indeed the rational shift
$$
 Sλ=(z^{-1}λ_{d-1},λ_0,\ldots,λ_{d-2})
$$
scales every local norm by |z|_v^{−1/d}. At infinity this follows by direct substitution, as at p not dividing c. At the other primes the shift preserves the differences modulo the c-depth because z^{-1}−1 has exactly that depth. Equivalently D=(1−S)λ commutes with S, and (2) has equal weights there. Subspace degrees are preserved by the product formula. The minimal polynomial is X^d−z^{-1} by cyclicity, irreducible by reciprocation.

For clarity, the maximal rational slope exists. For each rank the Plücker norm differs from an ordinary projective height by a bounded log amount, since all but finitely many finite norms are standard. Primitive integral Plücker coordinates of bounded height have only finitely many possibilities. For rational subspaces U,V one has
$$
 \deg U+\deg V≤\deg(U+V)+\deg(U\cap V).
$$
Choose a common intersection basis and extend on both sides. After quotienting by the intersection this is the exterior product norm inequality. At infinity it follows from orthogonal projection, and at finite places it follows by expanding minors in weighted coordinates (equivalently clear the fractional weights over a local extension and use integral orthogonal bases). Thus the sum of two maximal-slope subspaces is again maximal by the dimension formula. The one of largest rank is unique and S-invariant, hence is all of E by irreducibility. Subtract the kernel degree from deg E to conclude.

This gives usable ranks without a genericity condition on the triple. Pick a prime p dividing ab and take any d≥2 coprime to v_p(ab), for example any prime d larger than log₂ c. A root of X^d−z has valuation v_p(z)/d in lowest terms, so its local ramification index is at least d. This proves irreducibility. The excluded triple is the only one with ab=1. No extension of the all-ranks statement to reducible grids is needed for this argument. The line optimum (1) holds without irreducibility.

This provides an independently computed positive quotient-slope source in the sense tested in [Chapter 34](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a8adec04d058dcc97df31891845b288eeced5bef/manuscript/34-trace-norm-obstruction.md), with an explicit optimal map to AD. Its exact cost explains why that positivity alone does not establish the target comparison.

## An explicit arithmetic consequence in every rank

Let B be any k by d rational matrix of rank k, D the difference matrix above, and I range over k-element column sets. Use the same irreducibility assumption. Then
$$
 \left(\sum_I \det((BD)_I)^2 t^{2\sum_{i\in I}i/d}\right)^{1/2}
 \prod_p\max_I\left(|\det(B_I)|_p\,p^{-\sum_{i\in I}w_{ip}}\right)\ \ge\ c^{k/d}. \tag{4}
$$
Indeed the left side is the exponential degree of the quotient defined by BD. At infinity this is the Gram determinant formula on the dual, and at p one uses (2) on exterior powers. At k=d there is equality. For k=1 the best right side is instead (1) with L=1. For intermediate ranks, (4) applies even when some selected minors vanish. This is a weighted inequality for arbitrary rational minors, with no polynomial bound for c in terms of its radical assumed or deduced.
