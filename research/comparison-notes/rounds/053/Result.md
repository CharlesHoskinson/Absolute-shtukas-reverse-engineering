# Counting multiplicities on the three gap polynomials

**Local deduction pending review.** Use the high-dyadic grid and physical size S of [Round 51](../051/Result.md). On any fixed proper algebraic subset of the (t,z) plane over the algebraic numbers, for any fixed K₀>0 and height bound T≥3,

    #{specified admissible lifts with H≤T and S≤K₀ H^(−23/52)} = O(1+log log T).

This strengthens [Round 52](../052/Result.md). It counts minima only when a minimizing lift is on the set. The implied constant may depend on the set and K₀. Sparse infinite exceptions are allowed.

## The algebraic statement

Take the [IR32 §4](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/bf461c2862c62f6dc6a759f29eac7e67b190a13c/research/independent/34-sharp-algebraic-approach.md) chart on the normalization with one exceptional point, using t,z below for the **transformed** coordinates. Write

    A+B=C,   deg A=deg B=d>c=deg C,   t=A/C,   z=U/C,
    X=U=PRI,   Y=C−U=QRJ,   Z=U−A=PQK,

where P,Q,R are the respective monic squarefree parts of A,B,C of degrees p,q,r. All are polynomials over the algebraic numbers. Work with d≥3 as justified by the denominator argument in Round 51. The leading ratio U/A at infinity is d/(d−c), so X,Y,Z all have degree d. Denote by s the degree of IJK. Then

    s=3d−2(p+q+r).

At a finite interior point α let e be the order of t−t₀ and ℓ the minimum of e and the order of z−z₀. The coordinates t₀,z₀ are finite, with t₀ outside {0,1}. We claim

    52ℓ + 5 ≤ 23d.

The [logarithmic identities](../051/Result.md) give A,B,C constant modulo (x−α)^e, because their logarithmic derivatives are regular multiples of t′/(t(1−t)). Hence X,Y,Z are constant modulo (x−α)^ℓ. If one of X,Y,Z vanishes there, the corresponding squarefree divisibility gives d≥2e+ℓ since p,q,r≥e, proving the claim. Assume all three are units at α.

The Wronskian W=A′B−AB′ has degree d+c−1 by replacing B with C. It vanishes to order e−1 at α. At the roots of A,B,C it vanishes to their multiplicity minus one by pairwise coprimality. These disjoint contributions give

    p+q+r ≥ d+e,      s ≤ d−2ℓ.

## Three tests per gap

For a gap polynomial F choose the corresponding radical D and rational function V in the table.

| F | D | V |
|---|---|---|
| A | P | XZ/Y = P² IK/J |
| B | Q | YZ/X = Q² JK/I |
| C | R | XY/Z = R² IJ/K |

For n=1,2,3 form the rational function

    M = 2F′/F − n V′/V.

It has a zero of order at least ℓ−1 at α in the sense of divisibility. Write a=deg D and let Nₙ count distinct roots of F of exact multiplicity n. Multiplying M by D IJK clears denominators. At each of those Nₙ roots outside IJK the residue 2n−2n cancels. At a root also on IJK the clearing factor has order at least two and M has at most a simple pole. Thus every one of these roots contributes at least one zero to the polynomial, independently of coincidences among I,J,K.

At infinity M=(2 deg F−nd)/x+O(x^(−2)). Provided M is nonzero, its cleared numerator has degree at most a+s−1, reduced by one more for n=2 and F=A or B. Consequently

    Nₙ + ℓ + ε [n=2] ≤ a+s,

where ε=1 for A,B and 0 for C. Here [n=2] is the indicator. This count is over the algebraic closure and requires no rationality of α.

## The possible zero identities

If M vanishes identically then F² is a nonzero constant times V^n, by characteristic zero. The degrees at infinity leave only these possibilities.

* For A and n=2, A is a constant multiple of XZ/Y. This gives t(1−z)=a₀ z(z−t) for some nonzero constant a₀. Thus t is rational of degree at most two in z. The coefficient 1−z+a₀z cannot vanish identically by the equation and z≠0. Since t,z generate the normalization field, z is a degree-one parameter, contradicting d≥3. For B reflect the chart by (1−t,1−z), absorbing the sign of Z.
* For C and n=1, necessarily 2c=d. Write Z=b z(1−z) for a nonzero constant b. Thus t=z−b z(1−z)/C. Substitute into C′/C=(t−z)t′/(t(1−t)). Clearing factors gives

      C (C−b+2bz) (C′+b z′)=0.

  Hence C=b−2bz or C+bz is constant. Either way C is affine in z, giving t of degree at most two in z, again impossible. These substitutions are in the function field with t,1−t,z,1−z,C all nonzero.

This proves nonvanishing for all nine tests. The factorization and the conic rearrangement are among the [Lean checks](../../formal/RootBudget.lean).

## Summation and transfer

Counting every remaining root at multiplicity at least four gives

    4a ≤ deg F + 3N₁ + 2N₂ + N₃,
    6ℓ + 2ε ≤ deg F + 2a + 6s.

Summing the second inequality gives

    18ℓ+4 ≤ 2d+c+2(p+q+r)+18s ≤ 6d−1+17s ≤ 23d−1−34ℓ.

This proves the claim. At an algebraic zero of the physical discrepancy the contact order equals ℓ by [the period argument](../051/Comparison.md) in the original coordinates. Simultaneous boundary permutations are local isomorphisms there and preserve ℓ. At a transcendental zero the order is at most two by [differential uniqueness](../051/Spacing.md). For d≥5 this gives 52 times the order strictly less than 23d as well. Degree four is excluded by the dyadic test, and [cubic transversality](../052/Result.md) gives order one for d=3.

Thus in every one-exception case the denominator exponent (23/52)d divided by the contact order is strictly greater than one. Apply the [denominator boxes and two-exception spacing](../051/Spacing.md). At algebraic interior targets the strict margin also gives S bounded below by a positive constant times H^(−23/52) locally at sufficiently large height, using the same Subspace Theorem input as Round 51. The midpoint and irrational algebraic target estimates from that round remain stronger on their respective domains.

The logarithmic derivative argument is written mathematics. Lean checks conditional identities and integer implications. Neither the reduction nor the global degree inequality is formalized here.
