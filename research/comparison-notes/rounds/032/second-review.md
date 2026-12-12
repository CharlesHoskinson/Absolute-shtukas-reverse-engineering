# Review of the 119 pairing

I confirm the zero in [second.txt source](second.py) on the A205, A239, A244, IR2 and marked local inputs. Combined with a zero **714** pairing this proves that the specified mod-eight reference lifts integrally. No explicit integral cocycle is produced.

## Coefficients and contractions

Use [A239 §4](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/ad742051d4e3005e7faf8f459f7cb9d446658b93/checkpoints/CP-A43-exact-prescribed-boundary-zero.md)'s strict X=16γ′ modulo 128. In absolute coordinates the nonzero entries are

    X₀=16κ₈(−119)+32κ₄(64715),  X₂=64χ_λ,  X₄=32κ₄(540).

Here the inclusion of T/8 into T/128 multiplies by 16, whereas the dual reference is taken by its integral coefficient boundary. The local scalar output is in 128ths. Dividing the trace by 16 as in the separate modulus-32 calculation would be incorrect. Also A239's original row denominator four is replaced by eight on H and two on the rational terms.

Write g=(a,b;c,d), C=det(g), D=ρ(g)−1. For the rational terms e₃D X/2 vanishes modulo 128, and e₄D X/2 reduces to 16(C−1)κ₈(540) evaluated on the second argument. Indeed c,b are even and d≡1 modulo four, so d⁴≡1 modulo 16. Thus scalar primitives with the required negative differential are 0 and 16κ₈(540). Subtracting the local divided rows gives binary characters with values 0,64. This is why the code uses an eighth root in F4 even though X₄ itself uses only a fourth root.

On H, c is divisible by four. The m₀ coefficient of e₃D/8 is Ca c³/2, a multiple of 32. The m₂ contribution vanishes because χ_λ restricted to H is zero, **not** because this row coefficient must be even. In particular the 64m₂ transport term at the conjugate split place must be retained. The m₄ coefficient is C b d³/2, giving the contraction

    (e₃D(g)/8) X(h) = 32 C(g) κ₄(μ)(g) κ₄(540)(h) mod 128.

The marked quartic μ character is b/2 modulo four. The recipe identity modulo eight is for twice the ordered tensor. The weighted Steinberg sum with the added pointwise product has negative ordered differential. The symmetric products also contribute negative tensors, counting the diagonal twice. The internal factor four and the outer four therefore give −32 times the required cup.

## Local binding and precision

At a split place the second matrix is A⁻¹gA. Transporting w to ρ(A⁻¹)(w+X(A)) follows by the cocycle law. The local canonical choices of rational roots can indeed be used in place of a literal global value of X(A). Changing offsets for −119,64715,540 by x,y,z alters the local primitive by

    U=(16x+32y)m₀ + 32z m₄

up to an invariant. These columns are fixed on this scale by the untwisted action. The two embeddings' offsets differ by the Kummer values at A since det A=1. Thus after converting both to canonical roots the m₀,m₄ transport changes cancel and X(A) contributes just 64m₂. On the rational rows the change in 16κ₈(540) cancels the change of the divided contraction. On H the m₀ contribution vanishes and the m₄ correction is 32 C z κ₄(μ). This agrees with the scalar root law in [Offsets](Offsets.md) for the doubled tensor. Since shift in second.py measures product root relative to canonical, conversion back uses **minus** shift. Keep the μ root fixed. In particular a change of the 3-root in the eliminated-43 formal coordinates must be accompanied by the same change of the 17-root for this test.

The large-place matrices modulo 1024 suffice for division by eight modulo 128. At two and three the lifts supplied only modulo 256 suffice for division by two. The small-place solve modulo eight gives w divisible by 16. The transferred scalar primitive is itself divisible by 16, so the local transferred characters have exponent dividing eight and vanish on the IR2.4 argument there. At infinity both rational arguments and the transferred arguments are positive. The combined row-span checks modulo 128 prove independence of the local primitive for the subtotal at each prime, using the same w on the rational and transferred terms.

I replayed second.py in the requested capped offline uv environment with bytecode disabled. Its output matched second.txt. I separately checked the contraction congruences on the 2048 marked mod-16 matrices and all eight matched 3,17 root changes at each of the six larger places. The subtotals at 2,3,5,7,17,43 are 64,64,32,96,64,64. They sum to 384, zero modulo 128.

## Integral implication

By [A244 §2](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/ad742051d4e3005e7faf8f459f7cb9d446658b93/checkpoints/CP-A45-next-b-digit-and-reference-boundary.md) the boundary Δ₈ is in 4A[8], with A dual to D of type (16,8,2,2). Thus Δ₈ annihilates D[4] by adjointness of multiplication. The specified order-16 and order-eight elements generate modulo D[4]. Indeed their nonzero socles are independent by A205/A210. In diagonal coordinates the first therefore has odd first coordinate, the second has even first and odd second coordinates. Their two-column determinant is odd on the long coordinates. If both pairings vanish, perfect duality now forces Δ₈=0. Exactness for multiplication by eight on L supplies an integral global lift of y₈*. This conclusion uses the subgroup input. An arbitrary order-two boundary could still detect a short factor.
