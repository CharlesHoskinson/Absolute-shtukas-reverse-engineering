# The binary reduction of the remaining quartic character

**Local conditional deduction pending review.** Use [Round 46](../046/Result.md) and [Detection](Detection.md), including the marked roots, global existence and allowed ramification of Round 44. The following describes exactly the possible reductions on N of solutions to the **binary** global equation. Lifting those solutions to the quartic equation is a further constraint.

With the notation of Detection define

    X = (1+i r/(1+s)+t d/c)(1+1/c) / ((1+i)c),
    B = X F[860] t a c.

Then the reduction of the actual Θ is a quadratic Kummer character with radicand

    B · 3^e₁ 5^e₂ 7^e₃ (36+h)^e₄ (12+5r)^e₅ 89^e₆ (20+h)^e₇

for binary exponents. In particular only 128 squareclasses need consideration for the parity of a global solution. This result does not determine the sign ε. The two possible values at the corrected word are both odd.

## Solving the conjugation equations modulo two

The norm identities of [Round 30](../030/Restriction.md) give the allowed support of X. [The support check source](units.py) proves even outside valuations for F[860]. The first candidate without the factor t a c, namely X F[860], satisfies all five binary conjugation equations of Round 45. This is checked on 20480 edges by [verify.py](verify.py). For each generator the discrepancy is a binary character on N, so [Detection](Detection.md) promotes the check to every element. The conjugation law then extends it to all of H. Every other binary solution of conjugation differs by exactly one combination of the sixteen invariant characters.

For details of the arithmetic see [points.py](points.py) and [system47.py](system47.py). At each split prime start with the fourth points (r,−ir(r−1)) and (1+s,s(1+s)) and halve by [curve.py](../031/curve.py). Pairing fixes ζ₃₂. For the matrix through 64, halve the 32-points once more and recover the remaining column bits by subtracting the known 32-level linear combination from Frobenius. Compute the logs of 2, λ⁻¹, μ, 3, 5, 7 by taking the Frobenius quotients of the roots. For λ⁻¹ and μ the needed quotients are the marked eighth roots of [Round 31](../031/good-review.md) raised to (p−1)/4, expressed in ζ₃₂. For 2 use twice the quartic log of t. The ten additive coordinates are those of [Round 45](../045/Result.md).

Changing the marking by M conjugates Frobenius by M⁻¹. The six marking changes are S, upper step two, A,C,D and lower step two. The last moves between the two embeddings of K. The first five generate G. Their action on the eight field entries is given in move. Each sign is fixed by a single good reduction because the possible ratios are roots of unity of order dividing eight. The changes on the ten coordinates and the first five affine shifts are evaluated on their dual generators by [actions.py](actions.py). A different lift changes these by inner conjugation in N, invisible to characters. The search visits 128 distinct embeddings for each of 32 primes and checks every transition. [Direct point checks source](direct.py) separately recover all matrices and logs for the 128 frames at three primes. Reducing the matrix only through 32 gave an incorrect quartic carry at 2857. Dividing by eight in the two corrected radical coordinates requires matrix precision 64.

## Enforcing the binary global equation

Take a Frobenius g in H whose image in G has order m=2 or 4. For a global scalar solution f the defining equation gives

    Θ(g^m) = Σ_{j=0}^{m−1} Ω(g^j,g) − ref(g^m)   modulo two,

because m f(g) is even. The reference is the function r of Round 45. [powers.py](powers.py) chooses rational primes splitting K, computes the matrix through 64 on actual division points, and evaluates the candidate and sixteen invariant characters over the residue field of degree m. It excludes primes with zero reductions of any tested factor. In particular a zero finite-field element must be tested explicitly against zero. A preliminary truth-value check admitted vanishing columns and produced a spurious tenth constraint.

[parity.py](parity.py) checks the powers using logs through 4,16,16,2,2,2 respectively. Here is why these precisions suffice. At fixed matrix the translation of z is additive and L is unchanged by these steps. In the sum of carries only the action on the translated b(g) can change, linearly modulo 128 since the other slots are used with coefficients divisible by eight. In W(g^m) the changes to the logs are multiplied by an even geometric sum and hence vanish modulo 128. Matrix increments of 64 leave b and L unchanged, change the action by a multiple of 128 on these even columns, and leave W modulo 128 unchanged. The script tests each increment on every input. The resulting [40 tests source](parity.py) leave precisely 128 masks, including 0xb, corresponding to t a c.

Finally the seven indicated K elements give independent restrictions by [baseclasses.txt](baseclasses.txt). Their supports follow from the rational primes and norms 6, 5712/43 and −890. They are global binary characters on H, so adding any of them preserves the binary equation. The script checks that their entire translate by mask 0xb equals the surviving set. Existence of a global solution from Round 44 ensures at least one survivor is realized. Translation therefore proves the description is exact for the binary equation.

## What remains

For a quartic lift, the radicand is one of these products times a square in E8. It must have outside valuations divisible by four. A prime-by-prime test of conjugation on the same 4096 Frobenius elements then suffices by Detection. The [140-column experiment source](expand.py) fails even the finite quartic equations for the tested multiplicative span. It does not rule out square corrections outside that span. In particular, a class with even outside valuations may require correcting those valuations before using its fourth root.
