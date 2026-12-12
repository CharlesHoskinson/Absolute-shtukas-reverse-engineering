# CP-IR63 — Shortest vectors and the norm of every direct trace comparison

Independent all-lines experiment on `research/independent-all-bottlenecks` under [issue #20](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/issues/20), [main pin a26553bc](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/commit/a26553bc902baaeecc984869e18ca43cecc0be38). Direct inputs [IR55](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/f3bcdeb37160cb094d38f19b143c85f8e8c29f02/research/independent/57-qwitt-euler.md), [IR56](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/894e4a131297e90bf900c44c476149ab7bbdfe2f/research/independent/58-qwitt-trace.md) and [IR62](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/1f87609289ef9ff28688eef81bda7c64fc592f34/research/independent/64-qwitt-slopes.md), including [the incidence argument](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/1f87609289ef9ff28688eef81bda7c64fc592f34/research/independent/64a-qwitt-simultaneous.md). [Proof](../research/independent/65-qwitt-minimum.md) · [Unmarked enumeration](../computations/CP-IR63/check_minimum.py) · [Both rational lattices](../computations/CP-IR63/check_rational.py)

**F0.7, F0.7a, BN-01, BN-02. Proved on the indicated local inputs, pending review.** For any number field of degree $d$ at any composite level $N$, the shortest nonzero vector of the global q-Witt order has length exactly $\sqrt d$ in the Parseval metric. Theorem 2 classifies the minimizers, including zero components and exceptional factors at two and three. The full-support ones are the torsion units. For arbitrary nonzero integral marking ideals Theorem 1 proves a lower bound with at most doubly logarithmic loss in the log length relative to $\sqrt d \exp R$. The estimate for lines after ordinary scalar extension uses the smallest factor degree of the scalar algebra. Theorem 3 computes every successive minimum of both lattices for the rational field, with arbitrary multiplicities in the ideal.

The exact minimum log norm of an integral comparison from the marked trace dual to a fixed Hermitian line over $\mathbf Z$ is the log first minimum on the marked ideal minus the line degree. This includes the signed sum of finite and infinite local terms for arbitrary rational comparisons. The normalizations differ from TN2. Raising the level supplies no unbounded saving for the unmarked direct map. This does not exclude other maps involving the moving relation.

**Verification.** Run the following from the root using Python 3.12.14 with the standard library.

```sh
python3 -B computations/CP-IR63/check_minimum.py
python3 -B computations/CP-IR63/check_rational.py
```

The first program enumerates the global lattice in the Teichmüller and Verschiebung basis, using exact rational triangular decomposition and integer square roots. The second enumerates the Gram and inverse Gram lattices for each primitive conductor from 1 to 24, checks that their shortest vectors span, and tests the displayed integral decomposition against the original basis by Fourier inversion and a unimodular determinant. It uses levels 1 to 36 and $g=1,2,3,4,6,9,10,12,210,900$.

```text
Q {1: 2, 2: 4, 3: 6, 4: 8, 5: 10, 6: 12, 8: 16, 9: 18, 10: 20, 12: 24, 15: 30, 16: 32, 18: 36, 20: 40, 24: 48}
-1 {1: 4, 2: 12, 3: 12, 4: 24, 5: 20, 6: 36, 8: 48, 9: 36, 10: 60, 12: 72, 15: 60, 16: 96, 18: 108, 20: 120, 24: 144}
-2 {1: 2, 2: 6, 3: 6, 4: 8, 5: 10, 6: 18, 8: 16, 9: 18, 10: 30, 12: 24, 15: 30, 16: 32, 18: 54, 20: 40, 24: 48}
-3 {1: 6, 2: 12, 3: 30, 4: 24, 5: 30, 6: 60, 8: 48, 9: 90, 10: 60, 12: 120, 15: 150, 16: 96, 18: 180, 20: 120, 24: 240}
-7 {1: 2, 2: 4, 3: 6, 4: 8, 5: 10, 6: 12, 8: 16, 9: 18, 10: 20, 12: 24, 15: 30, 16: 32, 18: 36, 20: 40, 24: 48}
2 {1: 2, 2: 6, 3: 6, 4: 8, 5: 10, 6: 18, 8: 16, 9: 18, 10: 30, 12: 24, 15: 30, 16: 32, 18: 54, 20: 40, 24: 48}
3 {1: 2, 2: 4, 3: 6, 4: 8, 5: 10, 6: 12, 8: 16, 9: 18, 10: 20, 12: 24, 15: 30, 16: 32, 18: 36, 20: 40, 24: 48}
5 {1: 2, 2: 4, 3: 6, 4: 8, 5: 10, 6: 12, 8: 16, 9: 18, 10: 20, 12: 24, 15: 30, 16: 32, 18: 36, 20: 40, 24: 48}
13 {1: 2, 2: 4, 3: 6, 4: 8, 5: 10, 6: 12, 8: 16, 9: 18, 10: 20, 12: 24, 15: 30, 16: 32, 18: 36, 20: 40, 24: 48}
Z8 {1: 8, 2: 24, 3: 24, 4: 48, 5: 40, 6: 72, 8: 96, 9: 72, 10: 120, 12: 144}
Z12 {1: 12, 2: 36, 3: 60, 4: 72, 5: 60, 6: 180, 8: 144, 9: 180, 10: 180, 12: 360}
155 field-level pairs and 6264 vectors
primitive pairs 24 shortest vectors on both sides 2406
integral basis changes 360
```

Quadratic fields are labeled by radicand. The two cyclotomic labels give the conductors. The ranges are finite. The uniform results use the incidence and archimedean arguments in the note.
