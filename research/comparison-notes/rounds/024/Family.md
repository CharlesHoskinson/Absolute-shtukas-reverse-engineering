# A simultaneous loss of 2h/D without squarefree bases

Fix a nonempty finite set K of even weights k≥4 and an integer D≥1+max K. Assume the common indexed hypotheses of [CB98](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a8adec04d058dcc97df31891845b288eeced5bef/research/grh-comparison/91-compact-support-and-jet-determinants.md) at these weights, including nonzero active matching images, the real estimates of [CB46](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a8adec04d058dcc97df31891845b288eeced5bef/research/grh-comparison/27-all-weight-real-rank.md), and the following [local implication](Result.md). Outside a fixed finite exceptional set for each k, every active coefficient prime p with half-nome depth d satisfying

    p>d≥k+1

has actual mixed order t_(p,k)≥1 on the unscaled f=1 coordinate.

Under these inputs there are infinitely many primitive positive triples, the same triples for every k in K, with h tending to infinity and

    deg D_k^bdy ≤ −(2/D) h + O_{K,D}(log(2+h)).

Here D_k^bdy is the one-layer scaled CB98 boundary evaluation line with its dual benchmark or [CB100 Deligne norm](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a8adec04d058dcc97df31891845b288eeced5bef/research/grh-comparison/95-real-deligne-compact-support-and-second-digit.md). The same bound holds for the mean degree of their orthogonal direct sum. One may take D=1+max K, giving a loss 2h/5 for weight four alone. This argument proves a lower bound on the size of the loss, with no optimality claim.

## A fixed auxiliary prime and three valuation witnesses

Put F(x)=x^D−(x−2)^D. Choose an odd prime ℓ>D at which F has a simple root distinct from 0 and 2. For an elementary construction take T=D! and any prime divisor ℓ of 1+T+⋯+T^(D−1). Then ℓ>D, T^D=1 modulo ℓ, and T≠1 modulo ℓ since otherwise ℓ divides D. Take x=2T/(T−1) modulo ℓ. The derivative D(x−2)^(D−1)(T^(D−1)−1) is nonzero.

For j tending to infinity write e=ℓ^j and q=ℓ^(e+1). Lift the root uniquely to modulus ℓ^e. Of its ℓ lifts modulo q, choose one of the ℓ−1 with exact F-valuation e. Impose this residue on n and also impose n≡5 modulo 450. The resulting progression has modulus M=450q. For every sufficiently large member set

    A=(n−2)^D,    B=F(n),    C=n^D,    h=log C=D log n.

Since n is odd, the two bases are coprime. Hence A+B=C is primitive. The fixed congruence gives ord₃(n−2)=ord₅(n)=1. Thus the witnesses 3,ℓ,5 for A,B,C have depths D,e,D. Their only possible depth prime factors divide Dℓ independently of j. All three channels are active. At infinity put B first for large n, since B/C is asymptotic to 2D/n.

## Short progression and repeated factors

Let r be the least positive residue modulo M just constructed. Take J=e² candidates

    n=r+Mi,     J≤i<2J.

All satisfy MJ<n≤2MJ=:U, with log U=O_D(e) for the fixed choice of ℓ. For p>D other than ℓ, discard candidates with p^ceil(p/D) dividing n or n−2. This deletes precisely the offending excessive depths at such primes. The exponent is at least two, and the progression step is invertible at p. The count discarded at p is at most

    2J/p^ceil(p/D) + 2.

Only p≤D log₂ U can occur, since p^ceil(p/D)≥2^(p/D). Thus the total discarded is at most

    2J Σ_{m>D} m^(−2) + O_D(e) ≤ 2J/D + O_D(e) < J

for large j. Choose a survivor. Neither squarefreeness nor distribution of primes in large progressions is required. In particular repeated factors are allowed whenever their multiplicity times D is less than p. The size comparison is

    log n = (e+1)log ℓ + 2 log e + O_D(1),
    (e−1)log ℓ = log n + O_D(log(2+h)).

## Cancellation in the index and degree

Let S contain all primes ≤D, the auxiliary prime ℓ, and the fixed scalar, smoothing and local exceptions for the finitely many weights. Write P=rad(n(n−2)). For every p dividing P outside S, the matching depth is d=D ord_p(n(n−2)) and satisfies k+1≤D≤d<p for every k. Thus the local premise applies.

For clarity the global exponent a_(p,k) is zero at each such p. [AP19–20](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/d7b5a1c8e77d223c73793afb0aead2520bb31c1f/research/additive-period-geometry/09-eisenstein-arithmetic-lattice.md) applied to the three witnesses give integral indexed coordinates, since D,e and the splitting ramification factors are p-units. The f-row has denominator at most three by [CB41](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a8adec04d058dcc97df31891845b288eeced5bef/research/grh-comparison/23-weight-four-real-quotient.md), so [AP70.3](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/d7b5a1c8e77d223c73793afb0aead2520bb31c1f/research/additive-period-geometry/43-mixed-coefficient-quotient.md) gives a_(p,k)≥0. Conversely a cyclic difference with nonisolated label is integral and has unit f-value outside S. This avoids excluding primes dividing a varying lcm of all channel depths.

Every other local index exponent is nonnegative by integral localization. Therefore for every k,

    log I_k ≥ log P − Σ_{p in S} log p,
    R_* ≤ 2 P rad(B) ≤ 2 P B/ℓ^(e−1).

The same P occurs on both sides. There is no need for a lower estimate on P, and this proof alone does not assert log I_k≥2h/D−O(log h). By the mean value theorem B≤2D n^(D−1). It follows that

    log R_*−log I_k ≤ (D−2)log n + O_{K,D}(log(2+h)).

By CB98 the benchmark degree is log covol(M_k)−log I_k. [CB43](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a8adec04d058dcc97df31891845b288eeced5bef/research/grh-comparison/24-growing-weight-real-rank.md) with CB46 gives log covol(M_k)=log R_*−h+O_K(log(2+h)) for these fixed weights. The Deligne correction −log ‖η_k‖ has the same error size by CB100. Substitution proves the stated coefficient. The finite-set argument does not give constants uniform in a growing set of weights, and it places no lower bound on the full compact-support dual degree.

## Checks

A integer calculation lifted roots and counted survivors by modular inversion. For (D,ℓ)=(5,11),(7,29),(9,19), respectively, at e=ℓ and ℓ² the counts were (115,14030), (818,686870), (348,125749) with J=e². At D=5,e=11 the first survivor was n=171146259327429455. It has n≡5 modulo 450 and ord₁₁ F(n)=11. The calculations check the combinatorial conditions only. The local mixed-order implication is proved separately in [Result](Result.md) on its stated inputs.
