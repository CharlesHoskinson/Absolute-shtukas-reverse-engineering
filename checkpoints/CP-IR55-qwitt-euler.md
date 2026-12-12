# CP-IR55 — Uniform q-Witt Frobenius defects and wild residue tests

Independent all-lines experiment on `research/independent-all-bottlenecks` under [issue #20](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/issues/20), [main pin a26553bc](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/commit/a26553bc902baaeecc984869e18ca43cecc0be38). Direct inputs [HQ1](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a26553bc902baaeecc984869e18ca43cecc0be38/manuscript/47-higher-ramified-qwitt.md), [QL1–5](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a26553bc902baaeecc984869e18ca43cecc0be38/manuscript/54-qwitt-refinement-and-limit.md), [CF1–3](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a26553bc902baaeecc984869e18ca43cecc0be38/manuscript/56-frobenius-cofiber-realization.md) and [IR47](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/d9acfe0d67e2711ce7b89da2e9d44a4420f169bf/research/independent/49-logarithmic-lines.md). [Proof](../research/independent/57-qwitt-euler.md) · [Smith factors and wild example](../research/independent/57a-qwitt-smith.md) · [Checker](../computations/CP-IR55/check_qwitt.py)

**BN-02, F0.7 and F0.7a. Proved on the stated finite q-Witt inputs, pending independent review.** On the polynomial presentation of a trait the logarithmic derivative detects the full iterated image. Specialization uses the actual additive derivative image of the kernel. A primitive calculation gives a uniform gap bound independent of the receiving stage. At every place, the excess over the smallest possible normalized image vanishes for all stages exactly if $e\le p$. Its exponent and every adjacent rank can be calculated using only the ring modulo $p^2$. The recurrence for adjacent ranks stabilizes in dimension at most $e$. In the tame case IR55a calculates all elementary divisors for every gap. At fixed $(e,f,d_C)=(8,1,14)$ and $p=2$ the third graph can have ranks $11$ and $12$.

**Degree and comparison.** The cofiber length divided by the gap and cyclotomic multiplicity recovers the tame part of the normalized discriminant up to a nonnegative loss bounded by $(\log\min(d,2+\delta_F)+O(1))/\min_v h_v$. The leading coefficient before division by the gap is sharp. The local Euler direction of [[V] §10.1](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Vojtas-conjecture-and-strong-Bombieri-Lang-December-11-2026/build/main.tex#L5215-L5289) at the good primes has the q-Witt incidence formula of IR55 §6. The same calculation works above the degree cutoff in the tame case. At wild places the full logarithmic differential has an additional kernel under reduction. Only definitions from that preprint enter the comparison. The proofs use no December height theorem.

**Verification.** Run `python3 -B computations/CP-IR55/check_qwitt.py` from the repository root with Python 3.12.14 and the standard library. See IR55a §5 for equations, input ranges and precision. Exact output follows.

```text
948 tame direct matrix and recurrence comparisons
488 wild direct matrix checks of bounds and threshold
(2, 7, 0, 3, 4): loss 51, positive exponents {1: 6, 2: 9, 3: 15, 4: 18}
(3, 8, 1, 2, 4): loss 23, positive exponents {2: 2, 3: 19, 4: 42}
(5, 5, 1, 2, 3): loss 0, positive exponents {3: 100}
(3, 9, 0, 2, 3): loss 12, positive exponents {2: 12, 3: 60}
(3, 9, 1, 2, 3): loss 23, positive exponents {1: 2, 2: 19, 3: 51}
equal different, alpha 0: graph rank 11
equal different, alpha 1: graph rank 12
(2, 7, 60, 4) {1: 905866896476808338, 2: 1235273040650193189, 3: 2089670227099910144, 4: 2686718863414170185}
(3, 19, 40, 4) {1: 900567811781994726, 2: 23714952376925861118, 3: 64040377726719624960, 4: 130182080347597237614}
```

The direct finite matrices check the residue algorithm and exponent in the indicated ranges, and the tame recurrence in those same ranges at tame places. The last two examples use the recurrence alone. None of the numerical checks replaces the all-level argument.

**Open.** These results identify a function-level obstruction and price a contribution from the absolute base. They leave the wild different beyond reduction, the degree of arbitrary moving subspaces, and the two marked higher cups with the original endpoints as separate comparison problems.
