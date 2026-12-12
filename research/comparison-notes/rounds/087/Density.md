# Projective height with a positive fraction of real embeddings

Local proof pending independent review. In [Projective](Projective.md) allow **any** L with real embedding fraction ρ=r₁(L)/[L:Q]. At the noncyclic step of degree r≥p found there, the projective tuple satisfies when pρ≥4,

    rη ≥ p ρ² log(2)/(32 N),

where N≥4 is any integer with log(N)/N ≤ ρ² log(2)/16. In particular for odd b=[L:F_p], each embedding of the totally real F_p has at least one real lift. Using ρ≥1/b gives a bound of order at least p/(b⁴ log(2b)) for p≥4b, by taking N=⌈1024 b² log(2b)⌉. No integrality assumption is needed.

Write E/K for the step. Its real fraction u is at least ρ because each real embedding of L restricts to a real one with at most [L:E] lifts. For each embedding σ of K into the complex numbers let a_σ count the real lifts to E. Thus the mean of a_σ is ru.

Order all r relative conjugates in a common finite normal closure. At any complex embedding of that closure above σ, at least a_σ(a_σ−2) ordered pairs have both entries real and ratio different from ±1. Indeed each real entry loses at most itself and its negative. The count may be bounded below by a negative number without harm. Each σ has the same number of extensions. Averaging first in embeddings and then in ordered distinct pairs gives a fixed pair with admissible fraction at least

    (r²u²−2ru)/(r(r−1))

by nonnegativity of variance. This is at least ρ²/2. Its ratio t has a real conjugate different from 0,±1 and cannot be a root of unity. The usual single-polynomial argument of IR61 §7 could lose a factor two at each complex embedding. Instead use the nonzero Vandermonde product

    V(t)=∏_{0≤i<j<N}(t^(2j)−t^(2i)).

Under inversion its absolute value changes by the factor |t|^(−D), where D=Σ 2(i+j)=N(N−1)². Thus the normalized absolute value |V(t)|/max(1,|t|)^D can be estimated with |t|≤1 at every place. It is at most one at finite places. At infinity it is at most N^(N/2) by Hadamard. At the admissible embeddings the N nodes lie in [0,1]. Partition that interval into halves. At least N(N−2)/4 pairs are in the same half by convexity, so the product is at most 2^(−N(N−2)/4).

Using the product formula with embeddings counted individually now gives

    D h(t) ≥ ρ² N(N−2) log(2)/8 − (N/2) log N ≥ ρ² N² log(2)/32.

Since η≥h(t) and D≤N³ this proves the claim. For the indicated N, log N≤log 1025+3 log(2b)≤14 log(2b), enough for the required inequality. The method gives no lower bound at zero real density. In particular it does not cover general CM towers for the projective cost.
