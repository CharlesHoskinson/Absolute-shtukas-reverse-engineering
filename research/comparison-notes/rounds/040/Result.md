# Three marked rows recover all odd evaluations

**Local conditional deduction on AT-1.** Assume [IR17](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/8f6f5dc5fd1bfc4e36bb7bc3c8bb051b17fef6cd/checkpoints/CP-IR17-exact-ideal.md), [Round 27](../027/Result.md) and [Round 34](../034/Result.md) with the same normalized rows on the weight-four 96+119=215 fiber at two. The normalized marks η,H′,Z′ and the five odd rows generate the same module of evaluations across all synchronized levels. This module is isomorphic to ℤ₂² ⊕ ℤ/4. The third mark is necessary here even though IR17 makes it redundant on integral global classes.

## A faithful test

A row means the family of linear evaluations on U_n with values modulo 2ⁿ, with a single set of integral coefficients for all n. For a combination F of the eight rows use the coordinates

    ( F(y₁)/4, F(Y)/32, F(g)/4 mod 4 ).

The first two entries use integral evaluations. Choose the prescribed lift Y and complementary y₁ as in Round 34. The third uses the fixed level-four g from Round 27, evaluated modulo 16. All divisions are justified by [the mod-eight and mod-32 interpolation](../027/Result.md) and [the odd table](../034/Projection.md). Here the mod-32 identity on Y suffices because every odd row there vanishes through 32.

The map is injective. A zero triple kills y₁,Y and g at their available precisions. Through level three each row is a combination of R₃ and R₇ by Round 27 and [its odd interpolation table](../027/Scalar.md). The two columns y₁,g divided by four give an invertible binary matrix for those rows. Hence a zero triple forces both interpolation coefficients even, giving zero through eight since the rows are divisible by four there. The residual induction of Round 27 now kills the family at every level. Conversely a zero family has zero coordinates by evaluation at all levels and at g.

## Generators and minimum support

Reducing the coordinates modulo two gives the following rows. Letters denote unspecified bits, with repeated letters equal within each display.

    η       1 a 0          R₃    1 c 0
    H′−η    0 1 0          R₅    0 1 0
    Z′      0 d 1          R₇    0 e 1
                           R₁₇   0 e 1
                           R₄₃   0 1 0

The central 1 in H′−η is precisely [IR17.1](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/8f6f5dc5fd1bfc4e36bb7bc3c8bb051b17fef6cd/research/independent/18-dyadic-next-digit.md) with [the global orientation constraint](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/8f6f5dc5fd1bfc4e36bb7bc3c8bb051b17fef6cd/research/independent/19-odd-next-digit.md). The two odd middle pivots use [Round 34](../034/Projection.md). Both triples η,H′−η,Z′ and R₃,R₅,R₇ have odd determinant after arbitrarily lifting their last coordinates. Invert over ℤ₂ and reduce the last coordinate modulo four. Each triple therefore generates the entire displayed module. In particular the binary test really is reduction of the row module modulo two.

A fixed subset of odd places compensates all marks at all levels exactly when it contains 3, one of 5 or 43, and one of 7 or 17. Sufficiency follows by the same determinant. Omitting any group leaves at most two distinct nonzero binary rows. This proves necessity and gives four minimal supports. The simultaneous test allows different coefficients for each mark.

On integral classes η,H′ already span both free coordinates by the first two columns. Subtract from Z′ the unique combination of η,H′ matching those columns. The remaining coordinate at g is odd after division by four, since the last entries of η,H′ are even. The residual family has exact order four and is detected modulo sixteen. This explains how the two-zero ideal can vanish while a third test survives on finite classes. This order concerns evaluations, not the finite contribution m of Round 34.
