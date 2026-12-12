# CP-IR60 — Fourier transport in an arbitrary tower

Independent all-lines experiment on `research/independent-all-bottlenecks` under [issue #20](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/issues/20), [main pin a26553bc](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/commit/a26553bc902baaeecc984869e18ca43cecc0be38). Direct inputs [IR52](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/438fe509fa66209c5f72adc9bbdc4a73ed1283e5/research/independent/54-field-interpolation.md), [IR53](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/8eafcc4e3d5ad75ef9f1d581daef5d4396bb5ce4/research/independent/55-uniform-obstruction.md), [IR54](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/6f2e1535782ffedb626be25ac1f018493b3d4adf/research/independent/56-polynomial-masks.md) and [IR58](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/3b5ce7ab0eca3781d19004a0b92bdab876ee5054/research/independent/60-residue-tensors.md). [Proof](../research/independent/62-fourier-towers.md) · [Checks](../computations/CP-IR60/check_fourier.py)

**BN-01, BN-02, BN-09, conditional, pending independent review.** For a point field $F$, allow an auxiliary $L\supseteq F$ with $l$ strict steps of degrees $r_i$ and integral generators $\theta_i$. Put $R=\max(2,\max r_i)$. The field cost in the scalar determinant and in IR58 can be taken to be

$$
\big(1+\delta_L+\log(2[L:\mathbf Q])+\max_i r_i h_\square(\theta_i)\big)
                                      (1+l+\log R)^2.
$$

There is one exceptional set over all fields and all presentations. The tower need not be Galois, monogenic over the previous integer ring or of bounded length. In particular this gives the polylogarithmic dependence when the relative degrees are bounded by a fixed power of the logarithm of the degree. It also admits arbitrarily large degrees at sufficiently small log house. The general primitive case remains open.

**Inputs.** All qualifications on the December preprints from [CP-IR53](CP-IR53-uniform-obstruction.md) and [CP-IR54](CP-IR54-polynomial-masks.md) remain. The conclusion uses the obstruction, its adelic comparison and the geometric section inputs. It does not assume the main Vojta or abc theorem. The calculations in §§2–5 change the transport within the original Witt packet space. Section 6 verifies the variable-field estimates, including simultaneous integrality even if the trace multiplier has bad reduction at a simulation prime. Section 7 explains the marked line and residue modifications. No supported two-mark positivity or effective exceptional equations are inferred.

**Checks.** Run `python3 -B computations/CP-IR60/check_fourier.py` at the repository root. Python 3.12.14 with the standard library printed

```text
rational inverse entries 23052 denominator checks 23052
horizontal identities 6720
trace jets 175 off-diagonal vanishings 840
split Fourier matrix pairs 100
```

The checker tests all multiplicities 1 through 8 for $M=1,2,3,4,5,6,8,12,16,24,32$ on the Fourier blocks, including the inverse shift and common denominator. It verifies the first row of (7) for $w=2,\ldots,8$, four polynomial degrees per width and the specified integer scales, centers and increments. The trace check uses split algebras of ranks 2 through 8 with nonmonic annihilators of degree below twice the rank and lengths 2 through 6. The last check uses full Hermite matrices at roots of unity of orders $2,4,8,16$ over $\mathbf F_{257}$ with multiplicities 1 through 5, including intersecting input and output lists. No finite computation tests the asymptotic comparison or proves the Diophantine conclusion.
