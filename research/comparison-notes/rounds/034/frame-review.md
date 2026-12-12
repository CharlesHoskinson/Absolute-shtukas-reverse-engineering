# Simultaneous marked frames and orientation

I find the B₀ and orientation choices in [places.py](places.py) legitimate on the stated marked inputs. They require a common choice of global cyclotomic generator. I also replayed the four compatible refinements of that generator. They give the same four residual representatives.

## Why one frame suffices here

In [A210 §3](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/ad742051d4e3005e7faf8f459f7cb9d446658b93/checkpoints/CP-A36-strict-714-stable-rank.md) the two frame cosets cover all choices of an oriented isomorphism with the Tate model. For the present computation that isomorphism can first be composed with inversion. Indeed write B for the matrix sending marked coordinates to the local toric-first coordinates, so B≡B₀ modulo two. The matrix U=B₀⁻¹B lies over the identity and has odd bottom right entry. Change the **whole** sign of the Tate identification if necessary so this entry is 1 modulo four. By [CB77](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a8adec04d058dcc97df31891845b288eeced5bef/research/grh-comparison/56-division-field-and-primal-lifting.md) U then belongs to the full elliptic image. Precomposing the embedding with a global lift of U⁻¹ makes its marked frame exactly B₀ to all needed precisions. The same lift works for both local generators. The sign change has determinant one and leaves the toric coordinate generator and the half-nome in the target Tate model fixed. It acts on the matrix of images of the marked points.

This procedure chooses decomposition embeddings independently at the different primes. It leaves a **single** global cocycle and its correction parameters fixed. Conjugation transports the local restriction by coefficient action and a coboundary, preserving integral liftability. In particular it would be invalid to transport the elliptic matrix and keep previously chosen local images of nonrational roots unchanged. The calculation uses the marked phases in the new frame. The scalar signs used to return the generator matrices to bottom right entry 1 modulo four implement the splitting twist and disappear in the fourth symmetric representation.

## A common orientation

Let ω₃₂=ζ₃₂^o in the local embedding, as in [IR3](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/417f46b5f4ffa246029ddca24f0b5f259001ab9e/research/independent/04-local-artin-evaluation.md). Write the toric-first pairing as ω₃₂^ε and the fixed marked pairing as ζ₃₂^c. The Tate basis has the same exponent ε everywhere by base change from the universal Tate curve. Thus o det B₀=c/ε is common to all five places. This relation survives inversion of the entire frame.

The signed eighth-root test already determines this common unit modulo eight. Inertia has determinant one, so no offsets enter. I checked the following entries against the IR2 good-reduction phase table using the matrices of check_artin.marked_generators(p,1). The first pair consists of signed valuations and the second is the actual marked phase modulo eight, in order λ⁻¹, μ.

| p | valuations | marked inertia | o mod 8 |
|---|---|---|---|
| 3 | (−1,0) | (1,0) | 7 |
| 5,43 | (1,−1) | (7,1) | 7 |
| 7,17 | (0,1) | (0,1) | 1 |

The determinant is −1 at 3,5,43 and +1 at 7,17. Hence c/ε≡1 modulo eight. Take the compatible global ζ₃₂ making c/ε=1 modulo 32, leaving the signed ζ₈ unchanged. This yields precisely 31,31,1,1,31 in increasing prime order. The notation o is the exponent from the global generator to the local generator. When expressing the global root in local monomials the inverse exponent is required, as used by TameField.zeta.

## Checks at 5 and 17

The mod-four derivative alone may leave the sign of the half-nome open at these primes. The marked top resolves it. With T the half-nome, the Tate abscissae at −1,T,−T lead with −1/4,2T,−2T. At five the top T maps to the root 0, −T to 1 and the toric point to λ. Hence the affine scale leads with −4λ and the difference −1 leads with −16λT. At seventeen T maps to 1, −T to λ and the toric point to 0. The scale leads with 4 and μ leads with 16T. These give the positive inverse-λ and μ cusps divided by sixteen. Replacing T by −T would exchange the two top labels and invalidate the fixed B₀ calculation.

Use the signed leading formulas of [Round 30](../030/Phases.md) and [Round 32](../032/Phases.md). The inverse-λ offset relative to the unreduced negative logarithm is the negative of the offset for the inverse root relative to λ. This gives the printed triples (1,2,5) at 5 and (0,7,3) at 17. In particular five has the required even λ and odd μ offsets. At seventeen Frobenius offset multiples of sixteen are invisible in the eighth-root test, so the latter alone cannot justify a choice of the full orientation. The pairing argument supplies that choice.

In a capped replay I replaced the common numerator 1 in o=(det B₀)⁻¹ by 1,9,17,25 in turn, keeping the signed eighth roots and recomputing the systems. The full solution masks selected by elimination were 2340,4614,2340,4614 respectively. All four computations gave the same residual direction space I₅ and representatives (6,14), (10,14), (6,210), (10,210). This is consistent with full.py. Multiplying the exponents by 1+8j changes the odd coordinates of V modulo sixteen by 8j times the λ and μ bits, a stable torsion direction. The change can affect the absolute equations. Choosing the high orientation independently at the primes has no such justification. These checks do not establish sufficiency of the local conditions for a global integral solution.
