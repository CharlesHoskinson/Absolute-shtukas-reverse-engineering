# CP-IR66 — Recovering Frobenius by Gaussian divided powers

Independent all-lines experiment on `research/independent-all-bottlenecks` under [issue #20](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/issues/20), [main pin a26553bc](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/commit/a26553bc902baaeecc984869e18ca43cecc0be38). Direct inputs [IR65](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/c46a58929b3d37f29e7c954043a7795d39e271dd/research/independent/67-qwitt-planes.md) and [IR65a](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/c46a58929b3d37f29e7c954043a7795d39e271dd/research/independent/67a-qwitt-divided.md). [Proof](../research/independent/68-qwitt-gaussian.md) · [Verifier](../computations/CP-IR66/check_gaussian.py)

**F0.7, F0.7a, BN-01, BN-02, BN-09. Proved on the indicated inputs, pending review.** Weight by one Gaussian binomial at fixed level and by its square for divided powers across the separate native levels. The original q-Witt congruences survive integrally. The minimal diagonal normalizations are respectively $k!$ and $(k!)^2$ in polynomial degree $k$. The metrics and both costs are specified in §4.

**The new image formula.** In the fixed-level algebra the base-$p$ digits of each local weight prescribe the divided powers and their product giving precisely the Frobenius subgroup, including its ramified coefficients. The necessary unit arity is the digit sum. Equations (9), (11) and (12) realize all indices over arbitrary number fields. This is a calculation of the image in the actual lattice. A relation with a small global norm is still needed.

**Checks.** With CP-IR55, CP-IR62 and CP-IR65 present, `python3 -B computations/CP-IR66/check_gaussian.py` in Python 3.12.14 with the standard library printed

```text
Rotation, divided-power (two exponents), valuation, digit tests: (1296, 289, 326, 5096)
2502 exact subgroup comparisons, including 838 wild
```

§7 of the proof specifies the exact ranges and algorithms, including the comparison of the two independently generated subgroups and their sum. The tests concern finite local examples. The uniform and composite-level results use the proof.
