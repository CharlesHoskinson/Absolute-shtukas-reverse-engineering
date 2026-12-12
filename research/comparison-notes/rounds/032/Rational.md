# Rational subtotal at two, three and infinity

For [IR2.9](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/37858588decf6b442356d11251ab4ca09700bf19/research/independent/02-quadratic-transfer.md) with the A210 case 3 witness and A238 normalization, I obtain the following contributions. The two middle columns are binary, with a one denoting 16 modulo 32.

| place | q₃ on 30 | q₄ on μ | contribution modulo 32 |
|---|---:|---:|---:|
| 2 | 1 | 0 | 16 |
| 3 | 1 | 0 | 16 |
| real | 0 | 0 | 0 |

Their sum is zero modulo 32. IR2.4 removes the quadratic-field contributions over these three places independently. Thus only the primes 5,7,17,43 remain for the whole formula. This calculation does not evaluate those four terms.

## Local calculation

Use the **undoubled**, uncorrected column 9 of the zero-based [A210 arrays](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/ad742051d4e3005e7faf8f459f7cb9d446658b93/computations/A36/check_strict_714_64.py) for β. Stack D=ρ(g)−1 on the actual generators in marked coordinates, taking each matrix modulo 256 before dividing. The dyadic upper shear uses 2(a+85b), since the normalized unit of the half-nome is 501 modulo 512 and 5^85 has that residue. Choose v by solve_many(D,2β mod 32,32) and verify the equation. The five-column binary list

    Q = (β − (D/2)v mod 32)/16

equals A210's local difference list. Its coordinates 3 and 4 are the two characters of IR2.9 divided by 16. The equation Dv=2β modulo 32 ensures these are binary. The labels and all displayed primitive values in [rational.txt source](rational.py) use A210 generator order.

At two the first, second and fourth generators are dual to the quadratic Kummer coordinates of −1,2,5. The third has trivial binary image. Thus 30, of squareclass −2, gives the Hilbert row (1,0,0,1). At three its valuation is one and 30 divided by the half-nome reduces to 1, since 30·3440/96=1075. The tame pairing adds the valuation to the second coefficient because −1 is nonsquare. The row is (1,1) on Frobenius and inertia. The parameter μ is square at both places and the two arguments are positive at infinity. In particular no sign choice for the common reciprocity convention affects these contributions.

## Binding the local and global choices

The [checker](rational.py) retains both frame representatives, all allowed odd orientations and reduced offsets for the signed parameters (2,λ inverse,μ,3,5,7), with the actual case 3 offset constraints at five. It requires both A238 characters (−51170,42) on the same generators as the witness. This uses the positive quartic μ root f₁(B₈) of IR2 and the [sign comparison](../029/phase-review.md). No fixed phase higher than the signed quartic choices is required here.

Each configuration carries its full A210 27-bit mask, including both auxiliary witnesses. For each triple of nine-bit rows retain the XOR across places. The first witness must annihilate five integral torsion residuals. Each of the other two is 16 times a global binary cocycle and must annihilate all nine residuals by reciprocity. Therefore only aggregate masks below 16 survive. The allowed aggregate is exactly 3 both before and after the A238 test. After that test the masks in place order 2,3,5,7,17,43,real are 0x105,0x16e,0x58,0,0,0x30,0. The checker retains an individual case only if the other six places can complete it to 3. All 16,16,2 surviving configurations at two, three and infinity respectively give the same displayed answers. The enumeration can include configurations that do not occur together arithmetically. Constancy on this larger set suffices.

At each of these places the combined Artin row on D/2 belongs to the row span of D modulo 32, verified by a second solve and substitution. Thus changing v by any invariant modulo 32 leaves the value unchanged. A root offset change by one A210 step adds (det−1) times the corresponding translation column to β. This equals D applied to that column by untwisted invariance. Adding twice the column to v preserves Q. The checker verifies this for every step and then the primitive-independence argument applies to any new solve. At 5,7,17,43 the same local primitive must still be used in the rational and transferred terms of IR2.9.

## Replay

From the project root with dependencies installed, I ran the following command and retained the output linked above.

```bash
uv run --offline --no-project --with numpy --with sympy python -B rounds/032/rational.py
```
