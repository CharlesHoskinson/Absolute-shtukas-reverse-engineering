# Phase audit and the necessary sign check at 43

The mask **4** follows on the pinned inputs with the additional check below. The original five-only argument in [Phase](Phase.md) skips a real ambiguity. [A238](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/ad742051d4e3005e7faf8f459f7cb9d446658b93/checkpoints/CP-A43-exact-prescribed-boundary-zero.md) explicitly allows replacing the quartic μ root f₁(B₈) by its negative to normalize the second character to 42. While the exponent sign in A210 is positive, this independent multiplicative sign still needs proof. At five the character of −1 is trivial. Indeed both choices pass the character filter there, with opposite obstruction bits.

## Fixing the global sign

Write the A238 quartic root as ε f₁(B₈), ε=±1. This single rational sign must work at **both** 5 and 43. Both places have the same marked Tate matrix and the same leading Laurent formulas in the corresponding half-nome. Inverting the parameter of B₈ negates the logarithmic derivative and gives the leading abscissa ω^(−s)t^(s/4). For s=1 the ratio of doubling numerators is ω^(−2), and the ratio of derivatives for A₈ over B₈ is −ω. For s=3 these ratios are t^(1/2) and −ω³t^(−1/2). Hence the ratios in Phase are correct at both primes. The twist cancels. Crucially ω is the local generator, while Λ₈ uses the global eighth root represented by ω^(orientation⁻¹). The use of the inverse λ monomial before reduction agrees with A238.

I reran [refine.py](refine.py) in a separate process, extending its last loop in memory. For each p=5,43 and both ε, use the corresponding Tame(p), matgen and local_data. Replace the offset multiplier [4,0] by [p−1,0], impose the odd μ and even λ offset restrictions only at five and negate ratio for ε=−1 after the frame sign. Keep the square check, STEP congruences and both normalized characters. The surviving tuples below use orientation modulo eight, λ inverse offset modulo eight and μ offset modulo four. Each listed tuple (s,orientation,λ offset,μ offset) occurs four times.

| p | ε | tuples | obstruction bit |
|---|---|---|---|
| 5 | + | (1,7,2,1), (3,5,4,3) | 1 |
| 5 | − | (1,7,2,3), (3,5,4,1) | 0 |
| 43 | + | (1,7,4,3), (3,5,2,1) | 0 |
| 43 | − | none | excluded |

The 43 obstruction is the inertia bit alone. Since the actual normalized embedding at 43 must occur, ε=+ follows without requiring any converse realization of the enumerated tuples. Thus the five-only last loop is justified **after** the exclusion at 43. The other places give zero as in Phase, with 17 and the remaining dyadic class handled by AP189. This confirms the claimed squareclass for the normalized witness.

## Dropped offsets

A translation by a STEP multiple is a local coboundary change in β by A210. Hence its projected connecting class is unchanged. More explicitly one can translate the local primitive by twice the corresponding translation vector, so the residual difference Q stays fixed for compatible lifts. Other primitive choices preserve the class in AP189 (1). For the separate character filter I checked the six doubled STEP vectors 2 AV[j,:,9] projected by A43 in order. Their images are

    (0,0), (4,1), (0,1), (0,1), (0,0), (0,1).

Every image has order dividing two. The translation conjugation identity gives the action by cyclotomic scalar on each vector, so the coboundary has zero projection. Direct checks on the five A210 generators also give zero in all thirty cases. In contrast, changing the μ offset by two is a half-step and cannot be dropped. That is the ambiguity resolved at 43 above. This audit does not produce the global scalar primitive or the A244 digit.
