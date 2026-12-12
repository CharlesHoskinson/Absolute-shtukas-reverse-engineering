# CP-IR68 — Primitive boundary, different and Artin conductor on q-Witt stages

Independent all-lines experiment on `research/independent-all-bottlenecks` under [issue #20](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/issues/20), [main pin a26553bc](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/commit/a26553bc902baaeecc984869e18ca43cecc0be38). Direct inputs [IR47](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/d9acfe0d67e2711ce7b89da2e9d44a4420f169bf/research/independent/49-logarithmic-lines.md), [IR55](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/f3bcdeb37160cb094d38f19b143c85f8e8c29f02/research/independent/57-qwitt-euler.md), [IR56](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/894e4a131297e90bf900c44c476149ab7bbdfe2f/research/independent/58-qwitt-trace.md), [IR58](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/3b5ce7ab0eca3781d19004a0b92bdab876ee5054/research/independent/60-residue-tensors.md), [IR65](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/c46a58929b3d37f29e7c954043a7795d39e271dd/research/independent/67-qwitt-planes.md) and HQ1, QL1, CF3, WI4–5 at the main pin.

**F0.7, F0.7a, BN-01, BN-02, BN-09, BN-10. Proved on these inputs, pending review.** Three linked calculations concern the object in the height problem and the conductor in the separate spectral problem.

* [Logarithmic conormal](../research/independent/70-qwitt-conormal.md). Taking the conormal after closure under Verschiebung gives the split logarithmic differential with the actual normalized derivative. Exact derivatives plus logarithms with unramified trace coefficients generate it at every stage precisely for $p^{D+1}>e-\epsilon$, with $D=f\sum_{n\mid t\ \text{for some }t\in T}\varphi(n)$, counting each $n$ once. With degrees through $M$ the total missed normalized length is $O(2^{-\sum_{n\le M}\varphi(n)})$ independently of the field and the plane. The transition to the associated graded of the unsplit trace tower has a separate cost.
* [Graph intersections](../research/independent/70a-qwitt-graphs.md). The closed graph intersection lengths give every lower ramification number, the Artin and Swan pairings and their quotient law. We compute the error from ordinary intersections for small tame ramification and every torsion factor of the ordinary conormal on the free disc. The shifted action on the positive filtration recovers the first residue along a wild graph.
* [Absolute boundary](../research/independent/70b-qwitt-boundary.md). Divide the contact vector by its gcd $h$ and impose this primitive functional modulo $\mathfrak m^{\min(e,h)}$. This is the maximal quotient in that direction killed by $p$, annihilating ordinary differentials and commuting with smooth toroidal subdivision. It commutes with all extensions of the trait. One finite flat multiplicative graph and the mixed products recover every plane modification on tensor power $m$ at precision $p^{\lceil m\min(e,h)/e\rceil}$, sharp in general. Equation (13) factors the actual determinant lattice through this absolute modification, with the full remaining different and its extension law (14).

**Gaps.** These calculations do not supply a small global link to the moving line or a global signed spectral trace. The conditional subspace estimates use the scalar input of IR58. The primitive quotient and the full differential kernel need not be comparable. Neither calculation identifies the supported cups of BN-04.

**Checks.** With CP-IR55, CP-IR62 and CP-IR65 present, run the three scripts in order from the repository root with Python 3.12.14 and the standard library. The final sections of the first two proofs and §6 of the boundary proof specify the ranges, algorithms and limitations.

```sh
python3 -B computations/CP-IR68/check_conormal.py
python3 -B computations/CP-IR68/check_graphs.py
python3 -B computations/CP-IR68/check_boundary.py
```

```text
672 mod-p Fourier matrices, 97 with obstruction
636 integral exact-derivative image calculations
800 integral trace-log comparisons
Counter({(True, True): 716, (False, True): 68, (True, False): 9, (False, False): 7})
(2, 8, 0, 1, 0) [((1,), 2, 5, 6), ((2,), 1, 2, 2), ((3,), 0, 0, 0), ((2, 3), 0, 0, 0)]
(2, 16, 0, 0, 0) [((1,), 4, 7, 7), ((2,), 2, 2, 3), ((3,), 1, 1, 1), ((2, 3), 0, 0, 0)]
(2, 16, 1, 0, 1) [((1,), 3, 3, 3), ((2,), 1, 1, 1), ((3,), 0, 0, 0), ((2, 3), 0, 0, 0)]
(3, 9, 0, 1, 0) [((1,), 2, 3, 3), ((2,), 0, 0, 0), ((3,), 0, 0, 0), ((2, 3), 0, 0, 0)]
47 tame graph matrix pairs
cyclotomic 2 2 3 2 raw 11 closed 8
cyclotomic 2 3 3 2 raw 11 closed 8
cyclotomic 2 3 5 2 raw 22 closed 16
cyclotomic 2 3 7 2 raw 11 closed 8
47 cyclotomic graph matrix pairs
423 ordinary conormal product matrices
48000 contact, subdivision, and ramified extension cases
4212 exact augmentation product checks, 1764 at degree >= group order
840 joint tensor image vs Plucker charge tests, 636 strictly between 0 and k*m*t
```

The two booleans indicate equality with the lower and upper bounds in (5) of the conormal proof. Seven of the 800 integral tests have strict inequalities on both sides. The joint tensor test uses every contraction of each **common** input and a separate calculation by exterior minors.
