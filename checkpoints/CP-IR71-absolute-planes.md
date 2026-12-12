# CP-IR71 — The absolute q-Witt plane index and the cost of ramification

Independent all-lines experiment on `research/independent-all-bottlenecks` under [issue #20](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/issues/20), [main pin a26553bc](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/commit/a26553bc902baaeecc984869e18ca43cecc0be38). Direct inputs include [IR70](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/2ab6dc6eb5b0e9c689363c0e5d5f3459f2826db5/research/independent/72-qwitt-filtered-planes.md), [IR70a](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/2ab6dc6eb5b0e9c689363c0e5d5f3459f2826db5/research/independent/72a-qwitt-prime-slopes.md) and [IR52 §2](../research/independent/54-field-interpolation.md). [Absolute minimum](../research/independent/73-absolute-planes.md) · [Sharp different](../research/independent/73a-qwitt-different.md) · [Tests](../computations/CP-IR71/)

**BN-01, BN-02, BN-09. Unconditional lattice and field calculations, pending review.** For a fixed $r$-plane in an $n$-frame on every q-Witt ghost, the least normalized local extra index over all finite scalar extensions at $p^j$ is
$\sum_{a=1}^j d_a/p^{2a}$, with $0\le d_a\le n-r$ computed over the original DVR by square matrices. The two powers of $p$ come from multiplicity and a Frobenius twist on the top coefficients. Lifts through a tower of uniformizer roots attain the answer. A single global radical extension of degree $N$ suffices for all levels dividing $N$. The optimum is bounded by $(n-r)\sum_p\log p/(p^2-1)$, independently of $F,W,N$. The degree $N$ can be necessary.

**Full degree and exact price.** A trace argument shows that optimizing the entire Parseval degree, including the field discriminant, cannot increase it for $4\nmid N$, and can gain at most $(r/2)\log 2$ in general. In particular the conjugate-distance coefficient of IR70a survives arbitrary changes of field. For a hyperplane whose $l$ Frobenius conjugate equations are a unit frame, the least relative different valuation among the minimizers of the extra index at $p^j$ is $j-\lfloor j/l\rfloor$. The companion proof gives a necessary and sufficient test in terms of every Eisenstein coefficient. Ramification index alone is insufficient even for a line over the unramified quadratic field. This distinguishes two optimizations of a fixed ghost construction and leaves open the geometric comparison for moving planes.

**Reproduction.** Python 3.12.14 and standard library only. Run `python3 -B computations/CP-IR71/check_absolute.py` and `python3 -B computations/CP-IR71/check_different.py` from the repository root.

```text
288 ramified square recursions, 78 binary formulas, 192 direct upper-field matrices
78 unramified digit tests, 78 tame trace bounds
absolute and nonoptimal at e=8: 17/64 5/16
712 last-layer tests, 353 minimizers, 359 strict
128 direct cyclotomic projection checks
```

The first script compares the original-field square recursion to the finite lattices of IR70 after adjoining a $p^j$-th root of a uniformizer, including direct ghost projections for the smaller matrices. The cases include $p=2,3,5$, rank one and two, pure ramified bases of indices two through four, and unramified bases of degrees two and four. It also checks (15), (17), (18) and the two degree-eight extensions. The second script tests the last scalar length in the companion proof with $p=2,3$, depths through five and indices through 32. It eliminates actual additive streams modulo $p^j$ in descending order and checks a subset by direct projection matrices with all cyclotomic polynomial coordinates. Reduction modulo $p^j$ suffices since the order contains $p^j$ times the ghost product by QL1. The tests sample Eisenstein polynomials over the prime base. The arbitrary-coefficient criterion and the global statements rely on the proofs.
