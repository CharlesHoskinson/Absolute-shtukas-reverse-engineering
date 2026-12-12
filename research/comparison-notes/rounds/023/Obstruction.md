# A linear loss for the fixed weight-four compact-support evaluation line

## Conditional implication of the published reconstruction inputs

Take the actual common indexed hypotheses of [CB98](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a8adec04d058dcc97df31891845b288eeced5bef/research/grh-comparison/91-compact-support-and-jet-determinants.md), the original three active channels at weight four, and its boundary evaluation line D with the prescribed one-layer conductor scaling. Use either the CB98 dual benchmark or the [Deligne evaluation norm](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a8adec04d058dcc97df31891845b288eeced5bef/research/grh-comparison/95-real-deligne-compact-support-and-second-digit.md) of the same indexed line. With the cited upstream local and real comparison statements, there are infinitely many primitive positive triples of unbounded height h for which

    log I ≥ (2/5)h − O(1),
    deg D ≤ −(1/5)h + O(log(2+h)).

Here deg denotes arithmetic degree and I the exact index in CB98 §3. In particular a uniform lower bound deg D ≥ −εh−C_ε for every ε>0 fails on this line. The same conclusion holds for changes whose total degree effect is o(h). This rules out one proposed sufficient route to the comparison. It leaves the desired inequality for M open. A smaller lattice of evaluations can have much worse degree than the full dual.

## Family

Take n large, n≡5 mod 242, with n and n−2 squarefree. Set

    A=(n−2)⁵,    C=n⁵,    B=C−A,    h=log C=5 log n.

The two bases are coprime since they are odd and differ by two. Thus A+B=C is primitive. Both A and C have odd prime factors, all of depth five. Also B≡5⁵−3⁵≡99 mod 121, so 11 occurs exactly once. The channels are active with explicit valuation witnesses. For the real comparison one may interchange the summands, putting the smaller B first. The index estimates use both of the fifth powers regardless of order.

There are infinitely many such n. Among the first N values 5+242j, 0≤j<N, the primes 2 and 11 divide neither base. Every other prime p excludes at most 2N/p²+2 choices by the two forbidden residues modulo p². Only p≤√(242N+5) occur. The excluded proportion is at most 2Σ_{r≥3}1/r²+O(N^(−1/2))≤8/9+O(N^(−1/2)), by bounding the sum after r=3 by its integral from 3. This elementary bound suffices.

## The index at a critical prime

Remove a fixed finite set S of primes, including 2,3,5,11 and the exceptional weight-four scalar and smoothing factors of CB27–28 and CB39. No depth-dependent exclusion is necessary. For each p outside S dividing n(n−2), the active matching depth is exactly d=5=k+1.

First a_p=0 for the unmodified global indexed lattice Q_p⁰=p^a_p ℤ_p z, f(z)=1. Indeed [AP19–20](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/d7b5a1c8e77d223c73793afb0aead2520bb31c1f/research/additive-period-geometry/09-eisenstein-arithmetic-lattice.md) give the valuation of each normalized coordinate times its witness depth. For the three witnesses use one odd prime dividing n−2, the prime 11, and one odd prime dividing n. The depths 5,1,5 and the split Tate ramification factors (at most two) are p-units. Thus integral indexed classes have all coordinates in ℤ_p. By [CB41](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a8adec04d058dcc97df31891845b288eeced5bef/research/grh-comparison/23-weight-four-real-quotient.md) the f-row has denominator at most three, giving a_p≥0 via [AP70.3](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/d7b5a1c8e77d223c73793afb0aead2520bb31c1f/research/additive-period-geometry/43-mixed-coefficient-quotient.md). The reverse inclusion follows from the integral normalized classes outside the fixed denominators and a cyclic difference with unit f-value.

Next t_p≥1 for the actual mixed order of z. To see exactly why, use [CB39](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a8adec04d058dcc97df31891845b288eeced5bef/research/grh-comparison/22-marked-rank-two-arithmetic-quotient.md) and [CB28](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a8adec04d058dcc97df31891845b288eeced5bef/research/grh-comparison/17-finite-moment-filtration.md). In the pure valuation-zero lattice the isolated moving difference X reduces to a nonzero bottom class at depth k+1. The even direction Z reduces to a bottom class or zero, since its first positive index has depth 2d≥k+2. The bottom reduction lies in a single line at these good primes. Thus Z−uX belongs to p times the pure lattice for some u∈ℤ_p. The actual zero-valuation marked relation is H=X−rZ with ord_p(r)=d. Replacing X by H preserves that congruence. The AP70 mixed image kills H rationally and carries the integral pure lattice into its integral image, so the image of Z is divisible by p. Its f-coordinate is a unit, as the nonisolated signed integer is a unit and the isolated one is divisible by p. This proves the claim without assuming any primitive cyclotomic constant or equality of pure and mixed lattices.

We assume nonvanishing at every active matching place via the upstream [AP65](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/d7b5a1c8e77d223c73793afb0aead2520bb31c1f/research/additive-period-geometry/39-faithful-marked-quotient.md) actual nonbottom minor and AP70c. In particular at each counted prime the minor in AP65.3 is nonzero, so Z cannot lie in the rational H-line. The other mark η has nonzero valuation and cannot kill this valuation-zero direction. This is what makes the local boundary evaluation ideal nonzero. The congruence alone gives no such guarantee.

## Global calculation

Every other local exponent a_p+t_p is nonnegative by integral localization. Squarefreeness and coprimality now give

    log I ≥ Σ_{p|n(n−2), p outside S} log p
          ≥ log(n(n−2))−Σ_{p in S} log p.

The active radical R_* is at most 2 n(n−2)B, with the harmless factor two allowing the dyadic convention. The difference of fifth powers is at most 10n⁴ by the mean value theorem. Consequently

    log R_* − log I ≤ log B + O(1) ≤ 4 log n + O(1).

Insert this into CB98 §3 and CB41.4. The exact additional term for the Deligne norm is −log ‖η‖, of size O(log(2+h)) at this weight by the cited real comparison. This proves the claimed inequalities. The argument uses no abc, Szpiro, radical lower bound, or conjecture on irregular primes.

## Scope

This is a derived obstruction using José Brox's reconstruction, subject to verification of the cited inputs. It concerns the boundary evaluation lattice. The full compact-support evaluation lattice, a different target, or a varying-weight construction can behave differently. A proof comparing the same D with a better target must pay a degree correction of at least h/5−o(h) on this family if that target has a sublinear lower bound. This statement does not identify any unpublished theory and does not pass the P0 exit test.
