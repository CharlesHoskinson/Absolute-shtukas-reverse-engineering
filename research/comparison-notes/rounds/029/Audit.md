# Audit of the modulus-16 globalization and a binary variant

Both tests work on the [Round 27 inputs](../027/Result.md), [Socle](../028/Socle.md) and [CB108](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a8adec04d058dcc97df31891845b288eeced5bef/research/grh-comparison/108-prescribed-digit-compact-support.md) conventions. They require actual primal cochains. Neither existence statement evaluates the A244 digit.

Use the cup convention of [Relations](../028/Relations.md). Identify local primal tuples with their evaluation rows on locally integral dual classes, up to integral primal torsion. Write D=η−Σ R_i, W=D+2R₇. Let Y be the prescribed integral lift of y_low=e₃κ₄(μ), μ=119/215. Take y₁ as the stable c₄ column with η(y₁)=4. The table in Round 27 implies

    8 | R₇(y₁),    16 | η(Y),    16 | R₇(Y),
    R₇(Y)/16 ≡ Z′(Y)/16 ≡ d/2 mod 2.

Here d is the A244 scalar. D vanishes exactly on both integral columns.

## Two globalizations

W kills U₃ modulo eight by the odd table. On the extra g the values D(g)=8 modulo sixteen and R₇(g)=4 modulo eight cancel in W. It also vanishes modulo sixteen on y₁,Y. The residual induction gives vanishing on U₄. By [finite duality](../027/scalar-review.md), there exist integral local torsion corrections τ and a global class at modulus sixteen localizing to W+τ. The step from U₄ to all finite dual classes uses these corrections and does not allow prescribing τ=0.

For a in {0,1} put W_a=W+4aη, with η here supported only at two. Both choices still kill U₄ since η is divisible by four there. At level five only y₁,Y remain after inclusion from U₄ and subtraction of torsion. The Y equation is automatic modulo 32. The y₁ equation is

    W_a(y₁) = 2R₇(y₁)+16a ≡ 0 mod 32.

Thus **exactly one** choice globalizes modulo 32 up to local torsion, namely a=R₇(y₁)/8 modulo two. This bit does not need to be known in advance. Search both local matching problems, accepting either actual solution. There is no requirement that the chosen modulus-16 solution lift. The two tests give

    W(Y) ≡ W_a(Y) ≡ 32(d/2 mod 2) mod 64.

In particular a cannot affect the readout.

## Precision and compact trace

Use (M,k,V)=(16,4,W) or (32,2,W_a), with Mk=64. Let t be the reduction modulo 64 of V+τ with the **same integral torsion** as in the selected matching solution. Lift a global cocycle matching t modulo M to a cochain b modulo 64 and choose local zero-cochains ℓ with dℓ=t−loc b modulo M. Then

    X=(db/M, (loc b+dℓ−t)/M) in H²_c(G_S,T/k).

This is CB108's cone representative with modified real cochains. Its inclusion by M is cohomologous to −(0,t). Pair with the reduction of Y modulo k. Compatibility with the integral lift Y and vanishing of its pairings with integral torsion give

    M Tr_c((Y mod k) cup X) = ±V(Y) mod 64.

Thus the trace modulo four is even and its half is the bit, or the trace modulo two directly is the bit. This proves independence of all choices. A freely chosen finite lift of y_low without local integrality could pair nontrivially with τ. The argument uses the actual integral lift for the proof, and only y_low or its reduction for the computation.

## Normalization to just the place 43

Contract X by the invariant e₃ to a compact class (E,U) with constant coefficients ℤ/k. As in CB108 the global E has a primitive f since the strict Kummer group for μ_k is zero. Indeed a rational S-unit locally a kth power has all valuations in kℤ and positive sign. Write q_v=U_v−loc_v f. The trace is up to sign the sum of q_v(rec_v μ) at 5,7,17,43. At 2 the unit μ is 1 modulo 32, at 3 it is 1 modulo 3 and at infinity positive, sufficient for both precisions.

One can normalize the first three terms to zero without changing X. Use three global additive cyclotomic characters modulo four, given by logarithms in (ℤ/16)* modulo sign to base 5, in (ℤ/5)* to base 2, and in (ℤ/17)* to base 3 reduced modulo four. With uniformizers mapping to arithmetic Frobenius their contributions are

| conductor | 5 | 7 | 17 | 43 |
|---|---|---|---|---|
| 16 | 3 | 2 | 0 | 3 |
| 5  | 1 | 1 | 1 | 1 |
| 17 | 3 | 3 | 0 | 2 |

For unramified entries these are the discrete logs of the prime times its valuation in μ. Global reciprocity supplies the entry at the ramified odd prime. I checked the logs by modular exponentiation. The first three columns have determinant −3, a unit at both precisions. Adding a unique combination among these three characters to f kills the first three terms, with the same procedure after reduction modulo two. Equivalently require those three constraints when solving for f. The remaining q₄₃(rec₄₃ μ) is then twice the bit modulo four or the bit modulo two. This normalization does not remove the need for global compatibility of the primitive.
