# CP-IR69 — Tensor slopes of one absolute modified lattice

Independent all-lines experiment on `research/independent-all-bottlenecks` under [issue #20](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/issues/20), [main pin a26553bc](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/commit/a26553bc902baaeecc984869e18ca43cecc0be38). The lattice applications use [IR58](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/3b5ce7ab0eca3781d19004a0b92bdab876ee5054/research/independent/60-residue-tensors.md) and [IR68b](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/616e8beedcb7fe51a0a13467aaf0202594c77d87/research/independent/70b-qwitt-boundary.md). [Proof](../research/independent/71-tensor-polygon.md) · [Verifier](../computations/CP-IR69/check_polygon.py)

**BN-01, BN-02, BN-09. Unconditional arithmetic transfer, pending review.** On a Hermitian rank-$a$ lattice let $B$ be the maximum degree of an original-field subspace, including zero. For every $t$-plane in a stable subrepresentation $V$ of tensor power $m$, the degree on the modified lattice is at most

$$
             c_t(V)B+mt\,\xi(a),
             \qquad \xi(a)=\tfrac12\left(\log a+\log(a!)/a\right).
$$

It suffices to use the largest rank of a semistable piece in $\xi$. The stronger polygon formula uses the individual slopes. When they are all distinct, the full tensor polygon is given exactly by sorting all word sums. The bound involves no degree of definition of the plane. The proof uses an optimal flag for the weight hull and a single nonvanishing integral contraction. It uses no adelic tensor comparison theorem.

**Marked application.** Apply this to the first-residue or primitive modification and add the actual plane charge. On the primitive object the source polygon and every charge can be recomputed after arbitrary scalar extension. If one uses the conditional scalar input of IR58, its full subspace estimate bounds $B$. The separate term $a\delta_F/2$ from the field basis in IR58 then disappears from the tensor bound. We still need an independent geometric upper bound for $B$, including the rank-one case. The cost in the scalar estimate and the IR58 short basis estimate over the point field are unchanged.

**Checks.** With Python 3.12.14 and the standard library, `python3 -B computations/CP-IR69/check_polygon.py` gives

```text
640 lists, 128520 partial sums, 64424 long sides
210 rank-two ambient checks, 195 strict
```

Use ranks one through six, tensor orders one through five, eight integral slope lists for each pair with seed 6901, the full, symmetric and exterior powers when nonzero. The script compares the sorted sums with an independent multinomial count for full powers and checks every partial sum, dual complement and first-coordinate weight bound. The last line uses primitive graph lattices in powers through seven of a split binary lattice with slopes $2\log p,-\log p$ for $p=2,3,5$. It computes the squared norms of all rank-one and rank-two exterior vectors in the sample by integral minors relative to the predicted minimum, with seed 6902. These checks cover combinatorial and split examples. The existence of the contraction and the estimate for general lattices rely on the proof.
