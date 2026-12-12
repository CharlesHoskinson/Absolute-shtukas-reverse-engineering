# Explicit global inputs for the two short tests

**Local conditional deduction with finite certificates.** Use [Result](Result.md) and the marked frames, root signs and orientation of [Round 34](../034/frame-review.md). The output records checks on matrices, sections and local generators. The passage to actual Galois groups uses the cited inputs and the arguments below.

For a five by seven matrix C let c(C) be the Kummer column modulo eight on −1,2,3,5,7,17,43 multiplied by C and then by the diagonal weights 1,4,2,4,1. The weighted monomials are invariant modulo eight before twisting by the binomial expansion at a matrix congruent to the identity modulo two. Thus c(C) is a cocycle. We use [the A36 implementation](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/ad742051d4e3005e7faf8f459f7cb9d446658b93/computations/A36/check_strict_714_64.py) for the twisted action, Kummer generators and linear equations. All global fields here are unramified outside S by the elliptic input and the displayed S-unit radicals.

## First row

Set P=8c(C) with C in [lift.py](lift.py). At two the swap from marked to toric-first coordinates sends P to 8w₀ up to the coboundary on (28,4,16,24,16). An odd change of cyclotomic generator scales this comparison by a unit. Kummer root changes modulo eight give coboundaries. On the four generators of the script the three squareclasses −1,2,5 give independent characters, enough by the pro-2 generator criterion since all actions and cocycles here factor through pro-2 groups.

To lift to the odd coordinates take the same formula using Kummer modulo sixteen. Write A,B,S for the quadratic characters of λ,μ,−1, given by c/2,b/2,(det−1)/2 modulo two on the elliptic matrix (a,b;c,d). The two defects divided by 64 have the following ordered cups.

    A cup χ₂ + (S+B) cup χ₃₀
    B cup χ₂ + (S+A) cup χ₃₀.

Indeed divide the odd rows of (Sym⁴(g)−1) diag(weights) C by eight and reduce modulo two. The residual Kummer twist is trivial. The script checks the coefficients on all 4096 matrices modulo sixteen over the identity mod two.

For x²−ay²=b put R²=x+y√a and Y=√b. Define H(a,b) by the sign of gR relative to R if g fixes √a and gY/R otherwise. In composing g,h the extra sign occurs when g negates √a and h negates Y. Hence the binary coboundary is χ_a cup χ_b. Use these norms in order.

| a | b | x | y |
|---|---|---|---|
| 1290 | 15 | 45/7 | 1/7 |
| −714 | 30 | 6/5 | 1/5 |
| 714 | 15 | 27 | 1 |

Add 64 times the first two signs summed in coordinate one, and 64 times all three summed in coordinate three. Since 1290 represents λ and 714 represents λμ, expanding χ₃₀ gives exactly the defects above.

At odd primes take √1290=215√λ/4, √714=215√λ√μ/4 and √(−714)=i√714. Use [the marked offsets](../034/Local.md) and the [IR3 tame arithmetic](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/417f46b5f4ffa246029ddca24f0b5f259001ab9e/computations/CP-IR03/tame.py). When the leading terms cancel, divide the norm by the conjugate. Take √2 from the eighth roots and vary √15 with the 3-root, using their product for √30. Both choices give the same bits. Other radical shifts change the naive lift by a coboundary and the derivative error just computed evaluated on the shifts. This error vanishes if the signs of √2 and √15 are fixed. At infinity choose an embedding with √2 positive and positive real rational radicals. The positive norm inputs have both conjugates positive and the complex one has product with its conjugate equal to 30. All signs and Kummer entries used there vanish.

## Second row

Use [zlift.py](zlift.py) and [zread.py](zread.py). Set P=2(β+4c(Cz)) with β the case-three A210 column of modulus 32 (zero-based index 9). In radical coordinates k for 2,λ⁻¹,μ,3,5,7, choose the 17 and 43 radicals by the identities

    17 = 2⁵·3·λ⁻¹·μ/7,     43 = 2⁵·3·λ⁻¹/5.

This is matrix R. For −1 use (det−1)/2. Write g for the elliptic matrix modulo 32. For the first three coordinates select s(g) modulo d=(2,8,8), with zeros appended in the other slots. The first is χ₂, and the next two are checked against the full marked [IR2 phase table](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/37858588decf6b442356d11251ab4ca09700bf19/computations/CP-IR02/check_quadratic.py). The auxiliary alpha-beta filter selects a unique candidate on every g. The phase check itself identifies the section.

The projection of P/2 to coordinate moduli (8,32,16,32,8) is independent of the radical translations. The matrix D checked in the script is the change on steps (2,8,8,1,1,1). Increase the odd moduli to 64 and put j=(0,32,0,32,0). The higher quotient is stable by the binomial action, also checked at each g. Its subset with even odd slots has action factoring through g modulo 32. Indeed a change by 32 on an even slot feeds an odd slot with an extra even factor, and a change on an odd slot acts on an even value. The determinant change also disappears. The vector j is invariant.

Assign the projected values on the five A36 generators using least residues, adding j only at diag(5,1). Start J(1)=0 and propagate by

    J(g)+ρ(g)J(h)−J(gh) = j sum_i (s_i(g)+det(g)s_i(h)−s_i(gh))/d_i.

All 163840 right generator edges agree, and J reduces to the required projection everywhere. Thus on the radical extension use

    J(g) + j sum_i (k_i−s_i(g))/d_i.

The right-edge identity gives the cocycle law on the chosen generator lifts. It holds for translations directly since the determinant is odd. These elements generate the extension with the given congruences by projection and translation, so the formula works also on the actual subgroup. Doubling gives the required odd coordinates modulo 128. Keep P itself for the other slots modulo 64. The projection loses no term in the two odd equations by stability.

Use the same marked odd frames and offsets as above. Changing a local root offset by a step changes P by the coboundary on twice the corresponding column of D modulo 64, by A210 translation equivariance and weighted invariance. The odd entries of this coboundary also vanish modulo 128 by stability. The extra carry is even since each change in logarithm is det−1 times the offset. At two and infinity [the frame argument](../034/frame-review.md) permits the first frame by a common sign and a change of decomposition embedding. A36 enumerates orientations and offsets. Higher offsets in the second and third radicals in increments of four, beyond the A36 enumeration, deserve a separate check since they can change the odd carry. See the local refinement below.

The script runs all four extra offset pairs in {0,4}² per surviving A36 choice. The phase filter is unchanged since det−1 is even. It subtracts the oriented 8Z₀ at two, checking a coboundary modulo 64. At infinity it uses the actual conjugation matrix diag(−1,1) for the high subtraction. All surviving choices give zero contribution at infinity. The dyadic adjustment at modulus 128 never enters because z is residually zero there.
