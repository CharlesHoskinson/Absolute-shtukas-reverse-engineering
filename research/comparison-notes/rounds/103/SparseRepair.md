# Two precisions in the quadratic calculation

This supplies the missing step of [Sparse](../093/Sparse.md) and clarifies the vector in [Amplify](../093/Amplify.md). The findings came from the Sign and Endpoint readings of the same review group, pending independent verification.

For odd ramified p write π²=p times a unit. In the rational part of (a+bπ)^(p^k), each positive even index i=2p^t m with p not dividing m has valuation at least k−t+i/2≥k+1 since p^t m≥t+1. Thus the rational part agrees with a^(p^k) modulo p^(k+1). Applying this at k and k−1 gives the required comparison modulo p^k. The scalar powers themselves agree there by Fermat followed by repeated powering. Precision p^k alone in the individual comparison would lose a digit.

At two put y^(2^k)=a_k+b_kπ, π²=D. Squaring gives 2^k dividing b_k. For k≥1 the induction is on 2^k dividing a_(k+1)−a_k, starting with k=1 by b₁ even. Use

    a_(k+2)−a_(k+1) = (a_(k+1)−a_k)(a_(k+1)+a_k) + D(b_(k+1)²−b_k²).

The sum is even and 2k≥k+1. The [Lean step](../../formal/DyadicFrobenius.lean) includes both squares. The k=0 difference becomes even after multiplying by two.

Finally the rational vector 1/r₀ in Amplify is integral in the stated trace dual. For a squarefree radicand D≡2 mod 4 the dyadic mark is (√D) locally, whose trace ideal is 4ℤ₂ since the traces of √D and D are 0 and 2D. Thus 1/(2r₀) generates the rational intersection in this case. For D≡3 mod 4 the mark (1+√D,2) has trace ideal 2ℤ₂, and the unramified marked case has the same trace ideal by surjectivity of unramified trace. At each odd marked prime the trace ideal is pℤ_p, using the rational element p and reduction in the ramified case. The original upper bound only needs membership.
