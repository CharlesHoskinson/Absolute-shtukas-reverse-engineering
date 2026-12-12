# A quartic character for the corrected AT-1 word

**Local conditional deduction pending independent review.** Retain the marked image, local embeddings and cohomological assumptions of [Round 44](../044/Result.md), the conjugation law in [Round 45](../045/Result.md), the [corrected word](../046/Result.md) and [finite detection](../047/Detection.md). A product of seven explicit algebraic numbers defines a quartic character ψ satisfying all five conjugation equations. This supplies the character required by Round 46. Evaluating it on the actual corrected word ξ is a separate calculation.

## Definition

Use h=√1290=215r/4, k=√25585=215s and F=ℚ(i,h,k). In E8 the ordered list t,a,c,d consists of the marked roots of 2,r,1+s,s. For an integer m between 1 and 15 multiply those entries whose bits are set in m, numbering from zero. Call the product vₘ. It generates a quadratic extension of F. In the [certificate](certificate.gp) a row has the form

    check(m, defining polynomial, [16 rational coefficients]).

Take the dot product with the following ordered basis of F(vₘ).

    1, i, h, ih, k, ik, hk, ihk,
    vₘ, ivₘ, hvₘ, ihvₘ, kvₘ, ikvₘ, hkvₘ, ihkvₘ.

Let α be the product of the seven resulting elements for m=1,5,6,9,11,12,13. Define ψ(n) by n(α^(1/4))=i^ψ(n) α^(1/4) on N. This is independent of the fourth-root choice. The polynomial only serves the ideal verification. The marked basis fixes the signs in the definition.

## Verification

[verify.gp](verify.gp) checks irreducibility, realizes the four generators in each degree-16 field and checks the basis determinant. It factors the principal ideal, checks primality of the underlying rational primes and remultiplies the prime ideals with multiplicity. Every valuation outside 2,3,5,7,17,43,89 is divisible by four. The ideal record gives rational prime and valuation for each prime ideal appearing. Any embedding used in this test is legitimate since the outside divisibility condition is invariant under transport. Extending to E8 preserves divisibility. This proves that the character has the required support by tame Kummer theory.

[check.py](check.py) evaluates the displayed basis directly in the prime field at each of the 4096 marked embeddings in the [Round 47 data](../047/data.json). At 14369 one factor has valuation four at some embeddings. The script lifts the coordinates by Newton iteration modulo 14369⁵, verifies the valuation and uses the leading unit after removing the fourth power of the uniformizer. At a split prime p the fourth power residue exponent is the discrete logarithm to base i of α^((p−1)/4). The script checks the product against the sum of the individual exponents. On the five edges from each vertex it tests the target difference using the orientation of [Round 47](../047/Result.md). The [output source](check.py) includes a separate negative control omitting each factor. Odd evaluations show that ψ has order four.

For each generator the discrepancy is a character of N with the allowed support. Detection makes the finite checks sufficient for its vanishing. The full conjugation law follows by composition. Consequently **ψ(ξ)=Θ(γ)**. This does not assert that ψ itself extends to the global scalar equation.

## Relation to the binary calculation

The [binary comparison source](reduction.py) gives the squareclass of α as

    B (36+h) (12+5r) ζ₈

with B as in [Round 47](../047/Result.md). This comparison also uses detection. The last factor illustrates the distinction between a solution of conjugation and a global restriction. Its quartic character is (det−1)/8 modulo four on N, invariant under conjugation. Its value on ξ is zero since the [corrected determinant](../046/inflate.txt) is one modulo 32. Dividing α by ζ₈ therefore matches one of the earlier binary possibilities without changing this readout.

[The Miller calculation](Miller.md) addresses the comparison of different local fourth roots. The projected matrix and radical logs of ξ alone cannot replace the full Galois word.
