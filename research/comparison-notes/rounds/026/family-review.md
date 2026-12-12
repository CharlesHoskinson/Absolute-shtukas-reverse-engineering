# Review of the simultaneous pure divisibility family

**Verdict.** [Family](Family.md) works under [Result](Result.md), [Rank](Rank.md) and the named normalization hypotheses. Both the stated error and the smaller weight-by-weight error are valid. One can also arrange that every prime of the two bases is retained for every weight, as explained below.

## Progression and rank

In the dyadic intervals (a,2a] ending at R, each prime divides the central binomial coefficient with upper index 2a. The sum of the exponents 2a is below 2R, so the claimed modulus bound holds. The three types of congruence make n and n−2 units at 2,3 and every prime up to R. For each remaining prime r≤√X the CRT gives at most X/(Mr²)+2 exclusions. The tail sum over all integers from three is at most 4/9. The survivor count is therefore at least X/(18M)−1−2√X, positive uniformly since M≤18X^(1/8).

For D=t² and t≡2 modulo six, D is even and 2D is a unit at three. The congruence n≡4 modulo nine gives exact valuation one for F(n) at three, by F(1)=0 and its unit derivative. Every other odd prime through R divides F(n) since the two bases are opposite units there. The two odd squarefree bases are coprime and each exceeds one. They supply depth-D witnesses at active primes outside this set. All three channels are therefore active.

Each prime r contributes at most r^⌊log_r R⌋≤R to the central binomial coefficient at R, by the factorial valuation formula. Its lower bound 2^R/(R+1) gives the stated lower bound for π(R). Since R>t³/32 and h=(log 2)t⁵+O(t²), the estimate N−1−k/2 from Rank is uniformly of size at least a positive constant times h^(3/5)/log h. The positive contribution from the strict-off dual is unnecessary.

## Error budget and a common retained set

For large t, the entire band has k=O_{C₀}(t), while R>D=t². Thus no base prime fails the depth or size test. The AP19 witnesses have depths D,1,D, all units at every base prime. For each k the normalization exclusions cost O(k log(2+k)) in log mass by CB47 and AP20. The squarefree product has log mass 2 log n+O(1/n). Multiplication by D−k gives a total at least

    2h − 2k log n − O(D k log(2+k)+D/n).

The two errors are O_{C₀}(t⁴) and O_{C₀}(t³ log t), respectively. This proves the sharper h^(4/5) error uniformly for weight-specific sets. If one simply takes the union of all exclusions instead, the total excluded log mass is O_{C₀}(t² log t), sufficient for the stated h^(4/5) log h error on a common retained set.

For a stronger common-set construction, before choosing n take all exceptions above R for even k through C₀(log 2)^(1/5)t. This upper cutoff follows from n≤X and contains the eventual band without circularity. Add n≡1 at each such prime. The new modulus is at most 18 X^(1/8) exp(O_{C₀}(t² log t))≤X^(1/4) eventually. Both bases are units at these primes, and the same uniform squarefree sieve still gives a survivor. Every base prime is now eligible simultaneously. The lower bound becomes (D−k) log(n(n−2)) with no excluded prime mass. This optional change preserves all original witnesses and the rank bound.

These are sums over separate coefficient primes. The convex-average statement uses the same lower bound at each weight. Neither the rank estimate nor the sum of the two pure exponents gives a separate lower bound for the finite part or a common kernel class.
