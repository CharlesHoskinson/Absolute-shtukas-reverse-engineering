# The remaining bit is a single odd free evaluation

**Local conditional deduction.** Use the normalized integral Y of [Round 34](../034/Projection.md), its signed global reference and the local formula for Z′ in [IR17](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/8f6f5dc5fd1bfc4e36bb7bc3c8bb051b17fef6cd/research/independent/18-dyadic-next-digit.md). Set δ=Z′(Y)/32 mod 2 and e=R₇(Y)/32 mod 2. Then

    δ + e = 1 mod 2,     ε = e = R₁₇(Y)/32 mod 2.

The first equality does not require the short primal calculations. The second uses [both short bits](Result.md) and δ=τ modulo two from [Round 42](../042/Tests.md). Thus the unrestricted normalized two-zero image at every level n≥9 has order sixteen exactly when the integral free value at 7 has valuation five, or equivalently when the free value at 17 does. This is a test on the free localization of Y. The local obstruction at 17 in Round 42 instead tests torsion of finite classes.

## Evaluation

Use the same marked swap at two as in [Cocycles](Cocycles.md). In [the reference of Round 33](../033/Certificate.md), the fourth pure projection is the matrix table entry plus 32u, with u the ordered norm sign on 160+215√μ. The table entry is zero on every triangular matrix (a,0,c,d) modulo 32 with a=±1, c even and d=1 mod 4. These include the actual local image by the signed Tate formula in IR17. The table entry uses the zero sign section, so no independence of the sign and matrix is required.

Now μ=119/215 is square at two. Therefore u restricts to the quadratic character of 160+215√μ. Since 215²μ=25585 is 1 modulo 16, either choice of 215√μ is ±1 modulo eight. The Hilbert symbol of 160+215√μ with 2 is zero in additive notation. By IR17, δ is the Hilbert symbol of the character Y₄/32 with 2. Consequently only the global correction character χ₄ from Round 34 contributes.

[bottom.py](bottom.py) rebuilds the reference and the necessary equations at the five odd primes and infinity. The [output source](bottom.py) gives the entire joint distribution, including the two characters absent from the five illustrative examples of Round 34.

| χ₄ squareclass | (χ₄,2)₂ | R₇(Y)/32 and R₁₇(Y)/32 modulo two | Assignments |
|---|---|---|---|
| 6 | 1 | 0 | 128 |
| 15 | 0 | 1 | 128 |
| 15351 | 0 | 1 | 128 |
| 153510 | 1 | 0 | 128 |

For an odd unit the middle symbol equals one exactly at residues 3 and 5 modulo eight. Removing powers of two preserves it. Existence of one integral assignment is the input from Round 34. The enumeration proves the relation on every candidate. It gives no distribution of actual lifts.

## Consequence for the synchronized rows

In the binary reduction of the evaluation module of [Round 40](../040/Result.md), Z′+R₇ equals H′−η and also equals R₅. The same holds with 17 in place of 7 or 43 in place of 5. Indeed the first and third coordinates cancel and the middle coordinate is δ+e. Thus η,Z′,R₇ already generate that entire module over the 2-adic integers by the unit determinant test. So do η,Z′,R₁₇. This conclusion is independent of ε.
