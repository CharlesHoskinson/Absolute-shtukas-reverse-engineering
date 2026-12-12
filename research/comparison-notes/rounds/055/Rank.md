# A limitation of the weighted rank argument

The question and suggestion concern the separate open interval threshold in [Round 54](../054/Result.md). The modular rank estimate works. The proposed deduction of a short polynomial-coefficient recurrence from weighted rank alone fails.

With shifts 0≤i<I and weights 0≤j<J the rows n^j F(n+i) are periodic modulo p with period p² on their common range in the sense of the interval congruences. A nonzero minor of order ρ has valuation at least max(0,ρ−p²). The [Round 54 determinant bound](../054/Result.md) applies with log height increased by (J−1)log L. This only bounds the rank from above.

To test the proposed converse take I=floor(L/10) and J=floor(√L/log L). Support F on a central block of floor(L/4) consecutive indices. All weighted rows vanish outside a common set of at most L/4+I columns, independent of J. Inside the block take isolated nonzero entries at spacing R+1, R=floor(L^(2/3)), leaving R zeros at either end. Take each nonzero entry equal to the product of all primes p≤√L. This satisfies every prime-square congruence.

If a polynomial recurrence of order at most R holds on the full interval, pad it to order R. At each spike b the argument n=b−i isolates the i-th coefficient for every 0≤i≤R. Thus each coefficient vanishes at ≫L^(1/3) distinct arguments. No nonzero recurrence with bounded coefficient degree can do this. This contradicts the proposed implication based on rank and dimensions alone since ρ/J=O(√L log L) and ρ/I=O(1).

The height of this control has log asymptotic to √L. It does not contradict a lemma using the subcritical height as an additional hypothesis. The suggested numerical coset test at 0.6 is not guaranteed by the existence argument of Round 54, which needs a constant above 2/3. The sparse power construction in this round uses SC4.1 directly and does not need this proposed lemma.
