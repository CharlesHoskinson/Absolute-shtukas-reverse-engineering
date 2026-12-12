# CP-IR64 — Sharp rank loss and integral exterior comparisons

Independent all-lines experiment on `research/independent-all-bottlenecks` under [issue #20](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/issues/20), [main pin a26553bc](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/commit/a26553bc902baaeecc984869e18ca43cecc0be38). Direct inputs [IR62](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/1f87609289ef9ff28688eef81bda7c64fc592f34/research/independent/64-qwitt-slopes.md) with its [second filtration](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/1f87609289ef9ff28688eef81bda7c64fc592f34/research/independent/64a-qwitt-simultaneous.md), and [IR63](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/34f5e722b6c82dae2af2536eb219a84c7c35b239/research/independent/65-qwitt-minimum.md). [Proof](../research/independent/66-qwitt-rank.md) · [Verifier](../computations/CP-IR64/check_exterior.py)

**F0.7, F0.7a, BN-01, BN-02, BN-09. Proved on the indicated local inputs, pending review.** Write $B_F=\delta_F+R$, $u=\log(dN/k)$. For every rank-$k$ subspace of the marked q-Witt trace dual, including over ordinary finite scalar extensions, the slope is at most $(1+\varepsilon)B_F+(\frac12+\varepsilon)u+O_\varepsilon(1)$. For $B\ge\log2$, the maximum possible excess in the sense of supremum above $B_F$ with $B_F\le B$ and log inverse rank fraction at most $u$ is

$$
(1+o(1))\frac u2\max\left(1,\frac{\log(2+B)}{\log u}\right)
$$

as $u\to\infty$, uniformly in $B$. Both lower regimes occur over the rational field.

**Thin images.** A nonzero line with full primitive support admits extraction to the ordinary field ideal at no greater signed cost. For general rank, two integral families of projections give (11) in terms of actual nonzero exterior minors, with finite divisibility and the exact slack (12). Injectivity at every geometric root removes the rank loss. The proof uses the actual trace-dual lattice at finite places and the Parseval metric. The final section identifies the required domain of a moving-line comparison. The map with the required smallness and nonvanishing is open.

**Checks.** Run `python3 -B computations/CP-IR64/check_exterior.py` at the root with CP-IR63 present. Python 3.12.14 with the standard library printed

```text
planes 132 nonzero minors 83939
```

Use $F=E=\mathbf Q$, $N=1,\ldots,12$, $\Gamma=(\operatorname{rad}N)$, $k=1,\ldots,\min(3,N)$. The four planes per case are the first $k$ coordinates and three shuffled graph matrices over the integral basis, with seed 20261212. The columns have extra integer factors, and the lattice index is recovered from the gcd of their maximal minors. The difference weights reproduce each primitive Gram matrix. Summing all weighted squared minor indices reproduces the determinant with the expected saturation factor. The support bound is checked by computing the exact dimension of the kernel of every complementary conductor projection. This tests the finite formula in the split rational case, not the asymptotic or its uniformity.
