# Six signed local phases for IR02

Use [IR2a–b](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/37858588decf6b442356d11251ab4ca09700bf19/research/independent/02-quadratic-transfer.md) and the marked B₀ frames of [Round 30](../030/local.py). Write τ for the local half-nome, ω for the local Tate eighth root and ω₁₆ for its compatible lift. Put ζ=image of the global ζ₈, i=ζ² and D=ζ+ζ⁻¹. Thus ζ=ω at 7,17 and ζ=ω⁻¹ at 5,43. D is the signed √2 in both cases. Use r=x(A₄) and s=x(B₄)−1.

The entries below are leading monomials. The second split place is obtained by precomposing with the determinant-one lower shear of step two. Its action on the actual roots is computed below.

| place | r | h₋=i f₁(A₈) | Λ₈ | M₈ |
|---|---|---|---|---|
| 5 | −τ^(−1/2)/4 | −τ^(−1/4)/2 | D ζ⁻¹ τ^(1/8) | ω₁₆ τ^(−1/8)/D |
| 7 first | −1 | −D | ζ⁻¹ | D τ^(1/8) |
| 7 second | 1 | −2D τ^(1/2) | 1 | D τ^(1/8) |
| 17 first | −1 | −D | ζ⁻¹ | D τ^(1/8) |
| 17 second | 1 | −2D τ^(1/2) | 1 | D τ^(1/8) |
| 43 | −τ^(−1/2)/4 | −τ^(−1/4)/2 | D ζ⁻¹ τ^(1/8) | ω₁₆ τ^(−1/8)/D |

At the second split place z=1−r leads with 8τ by z=μ/(1+r), in agreement with h₋². The conjugate root h₊=s/h₋ is obtained by exchanging the two split rows for h₋. At 5,43 it leads with −ω² τ^(−1/4)/2. For the A210 unreduced inverse-λ residue logarithm convention, the first-place offsets (Λ₈,M₈) in order 5,7,17,43 are (2,5),(7,5),(7,3),(4,3) by [local.txt source](../030/local.py). Only the first offset changes on the second split row, from 7 to 0.

## Alignment at 2857

I used [check_quadratic.py](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/37858588decf6b442356d11251ab4ca09700bf19/computations/CP-IR02/check_quadratic.py) in a capped offline uv replay. Its residue pairs denote x+y√5. I evaluated the [RA198](../029/E27.md) tangent construction independently on the same points using fλ=f₀+y/x−y/(x−λ). The signed inputs are i=896, ζ₈=1133, √2=200. The A₁₆ points agree. There is a difference in B₁₆. The RA198 point ((1269,1931),(928,720)) is exactly nine times IR02's ((2112,735),(533,2118)). Adding B₂ to the latter leaves f₁(B₁₆) fixed by A210, and leaves B₈ fixed. Hence the RA198 μ root is unchanged. The check gives

    IR Λ₈ = RA wλ = (0,1322),
    IR M₈ = RA wμ = (0,2349).

These equalities between corresponding roots hold globally because their ratios are eighth roots of unity and reduction is injective there. No choice of sixteenth-root orientation follows merely from the match of eighth roots. The table uses the specified marked Tate frame. Replacing B₁₆ by B₁₆+B₂ must use the same change in its Tate parameter.

For the second split embedding take A₁₆ ↦ A₁₆+2B₁₆, B₁₆ fixed. This matrix is in the full marked image and fixes ζ₈. The reductions are

    frame       r      s       h₋     h₊     Λ₈
    B₀          25     1419    2443   2336   (0,1322)
    sheared     2832   1419    2336   2443   (0,758).

In particular 758=1133·1322 modulo 2857. The ratio of the Λ₈ values is ζ₈. The shear negates r, fixes s and interchanges h₋ and h₊ with positive relative sign. These assertions are certified by reduction of the corresponding root-of-unity ratios. M₈ is fixed since its defining point and ζ₈ are fixed. This produces the other place of Q(r) at 7 and 17 without choosing independent local signs.

## Leading terms in the first frames

I use the Tate scalings of [A238](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/ad742051d4e3005e7faf8f459f7cb9d446658b93/checkpoints/CP-A43-exact-prescribed-boundary-zero.md) and the signs verified in [Phases](../030/Phases.md) and [odd-review](../030/odd-review.md). At 7,17 the toric A₈ gives f₀(A₈) leading with i and f₁/f₀ with 2ω/(1+ω²)=D, hence h₋ leads with −D. On A₁₆ the f₀ lead is i(1+D), so the RA198 numerator ζ⁻¹ i(2+D)/D gives Λ₈ leading with ζ⁻¹. At B₈ the f₀,f₁ leads are 1 and 2τ^(1/4), with the positive μ sign. The RA198 denominator (f₁+f₀+1)/D leads with D and f₁(B₁₆) with 2τ^(1/8). Thus M₈ leads with D τ^(1/8). Here s leads with 4τ^(1/2), giving the second-row h₋.

At 5,43 the A₈ tangent functions f₀,f₁ both lead with (i/2)τ^(−1/4). Hence h₋ leads with −τ^(−1/4)/2. The RA198 λ sign is negative, so the numerator leads with ζ⁻¹ i τ^(−1/4)/D. Dividing by the f₀(A₁₆) lead (i/2)τ^(−3/8) gives the stated Λ₈. This corrects the intermediate exponent −1/8 in [Round 30 Result](../030/Result.md). Indeed f₀(A₁₆)²=x(A₈) has order −3/4. The final Λ₈ used by local.py is correct. On B₈ both functions lead with (ω/2)τ^(−1/4) and the μ sign is positive. Inverting the B₁₆ parameter gives f₁(B₁₆) leading with −i τ^(−3/8)/(2ω₁₆), so division by the RA198 denominator gives the stated M₈ using −i=ω². Here s leads with ω² τ^(−1/2)/4. The pinned marked Tate inputs remain assumptions of this calculation.
