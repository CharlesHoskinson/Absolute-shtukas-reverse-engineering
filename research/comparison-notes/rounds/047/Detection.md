# A finite character test on the eight-division field

**Local conditional deduction.** Use the marked field E8, groups N ⊲ H and G=H/N from [Round 46](../046/Result.md). The allowed set includes the places above 89 throughout. Here K=ℚ(√1290). For every prime in [data.json](data.json), take all 128 embeddings of E8 into the split local field. The resulting 4096 Frobenius evaluations detect **every** continuous character on N into ℤ/2 or ℤ/4 with the allowed ramification.

## Upper bound on invariants

Write V=Hom(N,𝔽₂). The dimension of V fixed by G is at most 16. First bound the characters on H. For ℚ with these places the binary Kummer basis is −1,2,3,5,7,17,43,89. The quadratic permutation module sequence and Shapiro as in [Round 30](../030/descent-review.md) give dimension 2·8−1 minus the rank of cup with 1290. The Hilbert tests at 3,5,43 have rank three by [verify.txt source](verify.py). At p one tests each unit modulo p, replacing p itself by −1290/p. Thus H has at most twelve independent binary characters. Exactly five dimensions vanish on restriction to N since G has elementary abelianization of rank five.

For an invariant character on N push out H by the character as in [Round 46](../046/Result.md), now using central kernel 𝔽₂. The 15 binary coordinates are the five generator squares, nine commuting pair commutators and the fourth power of ST, taken directly in the kernel. Vanishing of all coordinates gives a splitting by the presentation. Hence the kernel of this coordinate map has dimension at most seven. Factor sets representing the coordinates are the five products x(g)x(h), the nine products x(g)y(h) and the rotation carry, all modulo two. Each produces exactly its named relation, and their differences with any other extension having those coordinates split.

[detect.py](detect.py) uses the two real and seven odd local generator pairs of [Round 46](../046/inflate.txt). A real lift squares to one and tame lifts satisfy FI=I^p F. Since p is odd, the central choices cancel. The resulting binary rows have rank six. This leaves at most nine dimensions of relation vectors, giving the stated upper bound.

## Matching lower bound

Use the marked [Round 31](../031/Descent.md) functions a,b,c,d with squares r,r−1,1+s,s where r²=96/215, s²=119/215. Put t=√2, h=215r/4, F=ℚ(i,r,s). Write F[m] for the product indexed by the set bits of m in the zero-based [Round 30 columns](../030/basis.txt), using hexadecimal masks. The following list in order gives sixteen invariant squareclasses.

    t, a, b, c, d, ζ₈,
    F[1], F[4], F[8], F[f0], F[1000], F[2300], F[4000],
    1+ib, 89, 20+h.

The first six change by squares. Indeed signs and i are squares in E8, the c quotient on negating s is ±r/c² and the ζ₈ quotient is an even power. The two conjugate choices for 1+ib have product r. For the seven F classes [units.py](units.py) extracts and verifies exact square roots of the conjugate ratios for each of the flips of i and s. The last two are in K.

All classes have even valuations away from the allowed places. For the small expressions this follows from the displayed squares, (1+s)(1−s)=r², and the norm −890 of 20+h. For the F classes the script checks denominators, removes the allowed factors from the absolute norm and divides out every remaining prime factor with a final remainder check. At each outside prime p with norm exponent e, embed i,√1290,√25585 in the unramified quadratic ring modulo p^(e+1), using a nonsquare unit and Newton lifting. The eight sign choices cover all embeddings. The script checks each valuation is even and their sum is e. [Output source](units.py) also covers the extra mask used in Result.

[verify.py](verify.py) computes the binary residue logs of these sixteen classes and obtains rank sixteen. Thus all invariant characters are detected. The kernel of evaluation on V is stable under G because the primes include every conjugate. A nonzero kernel would have a nonzero fixed vector by orbit counting for a finite binary vector space with a 2-group action. Finiteness follows also from the S-unit and class group sequence. This proves binary detection. A quartic character vanishing on the tests has zero double by binary detection, so is itself binary and zero by the same argument. This last assertion concerns the additive character group, with i fixed by N.

The proof requires all conjugates in the test and an upper bound on the invariant subspace. Independence of a sampled list alone would not certify detection.
