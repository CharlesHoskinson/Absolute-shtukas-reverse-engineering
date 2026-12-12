# CP-IR59 — Effective zeros and signs, and the 41-statement comparison

Independent all-lines experiment on `research/independent-all-bottlenecks` under [issue #20](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/issues/20), [main pin a26553bc](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/commit/a26553bc902baaeecc984869e18ca43cecc0be38). Inputs [IR47](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/d9acfe0d67e2711ce7b89da2e9d44a4420f169bf/research/independent/49-logarithmic-lines.md) for the interpretation of the marked line and [IR51](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/1c52b0995273689db8e970bd763a5becdc761f72/research/independent/53-december-audit.md) for the earlier source comparison. [Proof](../research/independent/61-recurrences.md) · [File-by-file comparison](CP-IR59/statement-map.md) · [Checks](../computations/CP-IR59/check_recurrences.py)

**BN-01, BN-09, conditional deduction, pending review.** Under [Theorem A](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Vojtas-conjecture-and-strong-Bombieri-Lang-December-11-2026/build/main.tex#L245-L295) of the December Vojta preprint including its uniform algorithm for presented inputs, we obtain an effective zero-set theorem for integer linear recurrences, the strict dominant sign comparison, the two computable thresholds for the promised classes, and the list algorithms of *SkolemPositivity.lean*. The proof works with relative point degree one. The field of coefficients can vary as an algorithm input. A zero-set algorithm is weaker than the requested bounds *skolemExplicit* and *signsExplicit*. The proof also gives an effective odd-exponent threshold for injectivity of $x^n+3y^n$ on rational pairs by a small-support inequality. No main paper is certified here. No Lean compilation or kernel check was performed.

**Why the implication works.** The log volume form on a torus gives an effective divisor on a resolution that contains every component of the Laurent zero divisor in its support. One full finite unit of degree remains at each good marked prime. At the selected infinite place the same line measures near cancellation. To control the effective exceptional equations themselves, the other application of Vojta uses logarithmic Gauss determinants after quotient by the connected stabilizer. The character coordinates and the integer index give an effective escape by dimension descent. The one-sided convergent estimate at count six uses $2\pi<7$. The precise hypotheses are in the proof.

**Comparison.** The companion table covers all files in [Alpöge’s archive](https://alpo.ge/statements_only.tar.gz). It separates main results, deductions and unresolved specifications. The [December pin](CP-IR51-december-audit.md) supplies the four source hashes. The table also checks the scope of [Mumford–Tate](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/The-Mumford-Tate-conjecture-for-abelian-varieties-December-11-2026/build/main.tex#L101-L134) against the uniform image questions. The remaining analytic comparisons there address BN-10 without an assertion of Artin holomorphy.

**Reproduction.** Run `python3 -B computations/CP-IR59/check_recurrences.py /path/to/statements_only.tar.gz`. Omitting the argument skips only the archive check. Python 3.12.14 with the standard library printed

```text
SkolemPositivity f161819761171e2896a388ac30e9165dc46c8e72fcbc70c5ffc856c143c32fe7
SkolemProblem 5f819c7d08826e7ef3391ecaaf0547d56b1f05c4b093e170213f497bba86a19b
41 distinct statement files and matching rows
79584 one-sided grid inclusions
352 valuation tuples for the tame inequality
```

The checker verifies the pinned archive digest, names and theorem stubs, the one-sided selection on all reduced fractions with denominator 2 through 52 for the indicated rational target offsets and signed perturbations, and inequality (S) on all valuation triples in $[0,31]^3$ satisfying the minimum and short-model conditions. It does not evaluate the algorithm assumed in Theorem A or the sizes of its outputs.
