# Three additional invariant characters

Use [Result](Result.md). Let h=√1290=215r/4, r²=96/215, z=1−r, μ=1−r², w=36+h. Write the generator names also for their binary dual characters. Then

    χ₋₁=S+T, χ_μ=T, χ₂=A+D, χ_z=A, χ_(−r)=C.

The first three follow from determinant and the signed μ coordinate. For the fourth use √z=i f₁(A₈) in [the marked frame](../032/Phases.md). S fixes this real root, T acts on A₈ as S, and among the last three generators only A adds the two-torsion changing the sign of f₁, by [the halving rule](../030/Restriction.md). For the last use √(−r)=−iΛ₈⁻² and the signed inverse λ logs on the generators. Here χ denotes a binary Kummer character.

## Ordered primitives

For x²−a y²=b use the [Round 33 convention](../033/root-review.md) for J(a,b). With U²=x+y√a compare gU to U if χ_a(g)=0 and to g√b/U otherwise. The sign bit has additive defect χ_a(g)χ_b(g′) by composition. Twice J has defect twice this cup modulo four. The untwisted additive defect of κ₄(v) is 2χ₋₁ cup χ_v by the cyclotomic multiplication law. Use the following ordered list.

| j | a | b | x | y |
|---|---|---|---|---|
| 0 | z | r | 1 | 1 |
| 1 | 25585 | 15 | 160 | 1 |
| 2 | −714 | 30 | 6/5 | 1/5 |
| 3 | −1 | 2 | 1 | 1 |
| 4 | 2 | wrz | (−24+22r)/2 | (−12+23r)/2 |
| 5 | −2 | w | (106+3h)/34 | (65+2h)/34 |

The last norms use wrz=1704/215+12r and h²=1290. All radicands are units outside the allowed places by their norms, w having norm six. Products of units and these square roots therefore introduce no forbidden ramification.

The following functions on H restrict to invariant characters on N, since their defects factor through G and vanish whenever one input lies in N. Their pushed-out extension coordinates are those of their defects up to sign, which gives the same binary coordinates.

| Function | Defect divided by two |
|---|---|
| 2J₀ | A cup (S+T+C) |
| 2(J₁+J₂+J₃)+κ₄(15) | T cup (A+D) |
| 2(J₄+J₅)+κ₄(w) | (A+D) cup (S+T+C+A) |

Indeed −714 has class −μ over K. The second row cancels all terms involving 15 and the third cancels all terms involving w. For a doubled cup the commutator bits are its alternating coefficients on the nine commuting pairs. The square parity and rotation bit vanish, since four copies of a lift above ST have zero doubled bilinear carry.

## Local computation

Use [the six Artin words](../044/Trace.md) and the [signed leading terms](../032/Phases.md). In [norms.py](norms.py) the eighth roots for u=−r and z give √r=i(u^(1/8))⁴ and √z=(z^(1/8))⁴. Recover s=√μ by undoing the definition of the 17 root in [Place.basis](../032/primitive.py), so it is the fourth power of the marked μ eighth root. Use 215s and ihs for √25585 and √(−714). The 3 and 5 roots have zero extra offset, and √30=√2√15.

To evaluate J, only the leading monomial of x+y√a is needed. When the leading terms cancel, divide the norm by the complementary sum. Apply the tame action to a square root of this monomial and compare with the specified target. Its sign choice cancels. Either sign of √w is allowed locally with the matching fourth root. Reversing it changes the doubled J₄+J₅ contribution by 2χ₋₁ and the log by the same amount, checked on every word. For 15 use κ₄(15)(γ)=56+58 modulo four from the marked log sum. For w combine the local logs as part of the third function.

The [table](norms.txt) records the five bits for −1,μ,z,−r,2, then six J values and the w log. Accumulate each function by adding twice its listed cup on the preceding prefix and the next word. The three resulting values on γ are **0,2,0** modulo four. These evaluations inherit the arithmetic embedding assumptions of Round 44.
