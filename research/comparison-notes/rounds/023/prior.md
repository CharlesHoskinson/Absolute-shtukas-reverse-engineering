# Prior results, audit and stronger family

## Scope of the local search

I searched the nine local branch mirrors identified in upstream.tsv, including checkpoints and mailboxes, for CB98, boundary indices, compact-support evaluation lines, critical depth, fifth powers and shifted squarefree families. I found the ingredients of [Obstruction](Obstruction.md) and other linear obstructions, but no earlier assembly of this particular family and boundary degree estimate. This is bounded evidence about the pinned mirrors. It establishes no external priority.

* [CB39](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a8adec04d058dcc97df31891845b288eeced5bef/research/grh-comparison/22-marked-rank-two-arithmetic-quotient.md) already gives the critical-depth failure of saturated joint rank and the quotient cost of at least one at d=k+1. [RA, marked-channel determinant](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/7e6ff83ca03c718f100e364259b7736fd7bf13e4/research/relative-addition-geometry/07-marked-channel-determinant.md) also discusses depth five. Its RA40 linear obstruction concerns the secondary unit-log/bottom determinant. [CB30](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a8adec04d058dcc97df31891845b288eeced5bef/research/grh-comparison/17-finite-moment-filtration.md) addresses full-class extraction. Those targets differ from the CB98 line.
* [RA177](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/7e6ff83ca03c718f100e364259b7736fd7bf13e4/research/relative-addition-geometry/66-common-compact-support-detector.md) and [CB98](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a8adec04d058dcc97df31891845b288eeced5bef/research/grh-comparison/91-compact-support-and-jet-determinants.md) identify the boundary index, including the need for nonzero local images. The [real Deligne calculation](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a8adec04d058dcc97df31891845b288eeced5bef/research/grh-comparison/95-real-deligne-compact-support-and-second-digit.md) gives the precise metric correction. Both degree implications are sufficient conditions. Neither asserts that their lower-bound premise holds.
* [AP69](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/d7b5a1c8e77d223c73793afb0aead2520bb31c1f/research/additive-period-geometry/42-all-active-inverse.md) controls individual inverse orders. A bounded cost at each prime permits a linear sum when many different primes have the same critical depth. The diagonal formula of [CB69](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a8adec04d058dcc97df31891845b288eeced5bef/research/grh-comparison/44-sharp-absolute-local-lattice.md) assumes p divides the valuation of q, which fails for p>5 at depth five. Variable-weight and full dual readouts remain separate. I found no contradictory estimate.

## Audit of the stated obstruction

The congruence for B is 99 modulo 121. The squarefree sieve excludes at most 8/9 of the progression asymptotically, with a vanishing error. For every good p dividing one base, the witness depths 5,1,5 are p-units even when a witness prime equals p. The AP19 coordinate bounds apply to integral lifts by AP70.3, and the CB41 denominator three causes no loss there. This yields a_p=0. CB39 gives a primitive X in the bottom reduction, while Z reduces to its span. Passing to H preserves the congruence, and the integral map into the mixed image preserves divisibility. Nonvanishing for a finite index uses the AP65 and AP70 inputs as stated. No lower bound on a cyclotomic constant is required. The fixed excluded primes cost O(1) because each appears in the squarefree product at most once.

The sign is correct. Under CB98 the metric degree is log covol(M)−log I, with a further −log ‖η‖ for the Deligne norm. CB41.4 and B≤10n⁴ now give the asserted upper bound. Thus the fixed-line uniform lower bound fails conditionally on these inputs. This does not reverse the one-way implication to the desired lower bound on M.

## Stronger alternative with the same local inputs

One can replace the loss h/5 by **h/3**, keeping log I≥(2/5)h−O(1). Put F(n)=n⁵−(n−2)⁵. For k=11^j tending to infinity, let q=11^(k+1). Since F(5)≡0 and F′(5)≡3 modulo 11, lift the root to modulus 11^k and choose any of its ten nonroot lifts modulo q. Impose this residue on n and require n odd. Then ord₁₁ B=k, with neither base divisible by 11. The witness depths are now 5,k,5, still units at every p outside the same fixed set. In particular the original index argument is unchanged.

Here is an elementary uniform sieve for this varying progression. Put N=⌈10⁶ q^(3/2)⌉, y=N^(1/3). In N/2<n≤N the number of candidates is N/(4q)+O(1). For p≤y other than 2,11 the total excluded by square divisors of either base is at most

    (8/9) N/(4q) + 2y.

For p>y write the affected base as m p², with m≤N/y² and m prime to 11. For each base and m, the progression prescribes at most two roots for p modulo q, since its square is a specified unit modulo an odd prime power. Counting all integers p≤√(N/m) over those roots and both bases excludes at most

    4N/y² + 8N/(qy).

The combined errors 6N^(1/3)+8N^(2/3)/q+O(1) are strictly below N/(36q) for large q by the chosen constant. Thus both bases can be squarefree. Now k log 11=(2/3)log n+O(1), and rad(B)≤B/11^(k−1). Hence

    log R_*−log I ≤ 4 log n − (k−1)log 11 + O(1),
    deg D ≤ −(5/3)log n + O(log(2+h)) = −h/3 + O(log(2+h)).

This variant is a deduction under the same assumptions, without an optimality claim. A integer check verified the initial residue, derivative and unique root lifts through modulus 11^130. The existence and degree bounds use the proof above.
