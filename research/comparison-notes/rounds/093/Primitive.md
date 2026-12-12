# IR68 and the residual comparison on the endpoint family

[IR68b §7](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/616e8beedcb7fe51a0a13467aaf0202594c77d87/research/independent/70b-qwitt-boundary.md) introduces a field-stable modification. Here is a test of one possible use, local and pending review. For the [endpoint family](Amplify.md), take all finite places on the three-marked line. Write Γ for reduced contacts, H for the new primitive ideal and J for the remaining ideal. With the same infinite norms, IR68 gives

    Cpr=C⁺ H,   J=different · Γ · H⁻¹,   J⁻¹=I H,   I=Γ*.

A natural ordinary comparison would map Cpr after scalar extension into the rational lattice J⁻¹ after scalar extension, with the sum metric on both embeddings. This is a proposed test, not a claim of IR68. In this test the optimal signed cost still exceeds h/3−O(1).

Indeed, at an odd prime p dividing G the contact order at each place is v(4G³)/2=3e v_p(G)/2 by the identity for x−1 in [round 91](../091/Reciprocal.md). At two it is e+3e v₂(G)/2. All these orders are at least e, and no other prime is marked. The primitive exponent min(e,order) is therefore e everywhere marked. Hence H=(rad(2G)) is exactly extended from the rationals.

Put r₀=rad(2G). The degree of Cpr is h−log r₀, and the shortest length of J⁻¹ is r₀λ₁(I). The two changes cancel exactly. More directly multiplication by r₀ identifies the original and modified source lattices and identifies the corresponding targets. Both norms scale by the same factor, so **every** ordinary comparison transfers in both directions at unchanged local operator norms, also after finite scalar extension. The level-one obstruction follows from [Amplify](Amplify.md). The argument also works for any common rational rescaling of a cyclotomic target. No assertion is made that building a fresh q-Witt order from J implements that rescaling.

In contrast the genuine field-module multiplication problem already cancels H algebraically by invertibility, irrespective of rationality. Distinguishing those two operations matters for other families. This test leaves the primitive geometry itself intact and isolates the comparison that still needs to change.
