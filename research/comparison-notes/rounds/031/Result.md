# AT-1. A conditional zero for the A244 bit

**Claim on pinned inputs.** For the marked fiber 96+119=215 at weight four and coefficient prime two, the scalar d of [A244](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/ad742051d4e3005e7faf8f459f7cb9d446658b93/checkpoints/CP-A45-next-b-digit-and-reference-boundary.md) belongs to 4ℤ₂. Equivalently the prescribed fine boundary pairs trivially with x₇₁₄. This is a local reconstruction using the cohomological, compact-support, signed-root and marked Tate assumptions of [Round 30](../030/Result.md). It needs independent arithmetic review. It does not establish the full vanishing of the boundary.

## Trace calculation

Take the [compatible correction](Descent.md) D with mask 0x731f. The [split words](SplitBad.md) give h(g₅)=0 and h(g₁₇)=1. For g=g₇ and f=g₄₃ the [product comparison](Pair.md) reduces their sum to one plus the sign bit of ε₇ε₄₃. The common square root constructed below gives ε₇=+1 and ε₄₃=−1. Hence h(g)+h(f)=0. The offset of Round 30 gives

    d/2 = 1 + 0 + 1 + 0 = 0 modulo two.

The [combined replay source](digit.py) checks all sixteen compatible restrictions, including the corresponding changes to the signs. They give the same trace.

## An explicit common square root

Use the notation of [Pair](Pair.md) and [Descent](Descent.md). In the rest of this calculation d denotes f₁(B₈). Write R₀=√1290, X=αβ/c and U=DX. On the four-division field f negates i and s and fixes r. On c,d,√2 it acts by r/c,−id,−√2, as checked by the leading terms at 43 in the [sign audit](pair-review.md). Write X'=fX and D'=fD. The following identities are checked by exact arithmetic in [bridge.py](bridge.py) and [trace.py](trace.py).

    Z₀² = DD'/(215r(1+r)),       Z₀ in F,
    l = (1+s+r)/(√2 c),          l² = 1+r,
    z₀ = Z₀ a l R₀/(3√2),       z₀² = DD'/3,
    Y = (1+1/c+c²/r+c/r+d(2+c)/r+d/c)/2,
    Y² = X X' x(B₈)/c.

The first equality is a square extraction from the rational coefficient list in [basis.txt](../030/basis.txt). [tower.py](tower.py) takes the norm down each quadratic step, tries both signs of its lower square root, reconstructs the two coefficients and squares the result exactly. The code uses the same Z₀ at both places. For Y the check uses r²+s²=1, c²=1+s, d²=s and x(B₈)=1+s+cd(1+c+d).

Take A'=f₁(B₁₆), B'=f₀(B₁₆), C'=fλ(B₁₆), K and Q' of Pair. Since (K/Q')²=3c, the required common expression is

    Z = z₀ Y K/(B' Q' U),         Z² = fU/U.

This verifies the bridge directly, independently of the proposed squareclass search in Pair. It suffices to choose arbitrary local square roots of U, since changing that sign cancels in the local ratio. The three extra radicals of K use the same offsets as the Kummer words. The tangent functions themselves require the actual markings.

### Second identity checking the signs

Set z=A'², W=x(B₁₆)−1, S=(d+c+1)/√2, T=2(y(B₈)+A'(z+s)) and L=4(y(B₈)+z(1−s)). Then

    P=A'(W+s)/(T+2z(1−s)),      A'W=P²L.

Indeed W=(B'+A')(C'+A'), and (W+s)²/W=2(B'C'+z+s), giving T after multiplication by A'. Also T times its conjugate under A'↦−A' with y(B₈) fixed is 4z²(1−s)². Thus (T+2z(1−s))²=TL. The exact second expression

    Y₂ = √2 (1+r+s+c(1+r−s)+d(r−1−s))/(8r²)
    Y₂² = X X' S z/(√2 L)

gives another common square root z₀ Y₂ K/(A' P U), since K²=3√2 A'W/S. At seven P leads with 1/2 and Y₂ with −√2 d/4. At 43 the cancellation of z s in T+2z(1−s) leaves the leading term 2A'z, so P leads with W/(2z), or ω₁₆ τ^(−1/8)/2. The lead of Y₂ is √2 c(1−i)/(4r). Both expressions for the common square root give identical leading terms at both places.

## Local check and scope

The [audit table](pair-review.md) gives the full leading coefficient logarithms in the chosen residue generators. At seven the common and local comparison logs are both 3 modulo 48. At 43 they are 1533 and 609 modulo 1848, differing by half the order. In the second computation the two terms X and n' in the numerator of Q' in Pair have the same leading term. Dropping one would invalidate the square identity. The [replay](digit.py) also tests all 4096 combinations of six elementary root-offset changes at the two primes. Changes in the K sign are cancelled by bit(L−v). This extends by additivity of translations. The proposed argument suggested fixing algebraic conjugates. It did not itself specify a sign for the corrected radical. The two common-root identities above supply that missing step.

By the A244 trichotomy, y₈* admits a lift through F₉. Its remaining possible terminal levels are F₉ and infinity. An integral lift requires the other pairing, with the 119 direction. No explicit F₉ cocycle is claimed. By [Round 28](../028/Result.md), the four evaluations Z′,R₇,H′,R₅ on the primitive η-kernel are now all divisible by 32. The first nonzero joint digit can still give either source for the evaluation. The b and d scalars need not vanish just because they are divisible by four. This calculation supplies no independent global degree bound.
