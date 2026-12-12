# CP-IR56 — A trace-dual tower with the exact logarithmic different

Independent all-lines experiment on `research/independent-all-bottlenecks` under [issue #20](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/issues/20), [main pin a26553bc](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/commit/a26553bc902baaeecc984869e18ca43cecc0be38). Direct inputs [IR47](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/d9acfe0d67e2711ce7b89da2e9d44a4420f169bf/research/independent/49-logarithmic-lines.md), [IR55](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/f3bcdeb37160cb094d38f19b143c85f8e8c29f02/research/independent/57-qwitt-euler.md) and [HQ1](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a26553bc902baaeecc984869e18ca43cecc0be38/manuscript/47-higher-ramified-qwitt.md), [QL1–5](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a26553bc902baaeecc984869e18ca43cecc0be38/manuscript/54-qwitt-refinement-and-limit.md), [CF1–3](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a26553bc902baaeecc984869e18ca43cecc0be38/manuscript/56-frobenius-cofiber-realization.md). [Proof](../research/independent/58-qwitt-trace.md) · [Checker](../computations/CP-IR56/check_trace.py)

**BN-02, F0.7 and F0.7a. Proved on the indicated q-Witt inputs, pending independent review.** On the absolute orders the trace dual of the reduced marked ideal has index length $fp^j(d_C+\epsilon)$ over the order. The full different, including wild ramification, and one mark are recovered at every stage. Projection is onto on these duals by the strict Verschiebung sequence for the marked ideals. The inverse limit sees all the duals, even though the inverse limit of the original orders sees only the unramified part. Formula (5) gives the precise obstruction to finite generation.

**Comparison.** The trace-dual quotient on the omitted cyclotomic interval maps by the lower cyclotomic equation to the kernel of projection on the full quotients. The kernel and cokernel of this comparison are exactly the two periodic defect groups in QL3. Both errors have normalized global size $O(H2^{-H})$ for minimum gap $H\ge2$, uniformly in the field and the levels. At gap one this gives the single-layer map on the image of the geometric differential evaluation from IR47, with loss $\le\log(2+\delta_F)+O(1)$. The cofiber and periodic Tor transition maps must be distinguished. The comparison treats each error separately.

**Checks.** Run `python3 -B computations/CP-IR56/check_trace.py` from the repository root with Python 3.12.14 and the standard library. The test uses both marks on the Eisenstein examples of §8. It extracts Gram determinants from Ramanujan sums and computes the minimum generator numbers independently by modular elimination. Output is a comparison count followed by $(p,e,u,j,\epsilon)$ and $(d_C,\text{index length},\text{generator count})$.

```text
366 direct Gram determinant and generator comparisons
(2, 8, 1, 2, 0) (8, 32, 16)
(2, 8, 1, 2, 1) (8, 36, 16)
(3, 4, 0, 2, 0) (3, 27, 8)
(3, 4, 0, 2, 1) (3, 36, 10)
```

These finite checks do not certify the transition maps or replace the proofs. No December theorem is assumed. The finite trace comparison supplies the base contribution, leaving the global geometric degree bound, original marked cups and spectral trace as separate problems.
