# IR79a §4 needs a stronger jet cutoff

**Proposed correction.** In [IR79a §4, line 139](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/594e268202430c2cf673c9da4b69f985ac1b03cf/research/independent/81a-transfer-models.md#L139) strengthen the first numerical test as follows.

```diff
- Require $4\omega A\ge2ms+2$
+ Require $2\omega A\ge2ms+2$
```

Keep the other tests and the bidegrees unchanged. Here m is the parameter count in [IR78 §1](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/594e268202430c2cf673c9da4b69f985ac1b03cf/research/independent/80-single-point.md#L20-L40). This repairs the numerical implication used in the proof. It leaves the other geometric and transfer hypotheses to be checked separately.

## Where the factor enters

[IR79a](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/594e268202430c2cf673c9da4b69f985ac1b03cf/research/independent/81a-transfer-models.md#L102-L163) sets D=AP with P=p^(s−1) at line 102, asks for agreement through weight (2ms+2)P at line 143 and truncates at 2ωD at line 163. In the [cited retraction proof](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Vojtas-conjecture-and-strong-Bombieri-Lang-December-11-2026/build/main.tex#L8521-L8533) the cutoff and the guaranteed weight of agreement are the same. Substitution cannot lower weight, but it need not double it.

Writing t=Aω, a positive integer, gives

    (2ms+2)P ≤ 2ωD    if and only if    ms+1 ≤ t.

For m=1, s=2 and t=2 the printed test reads 8≥6 but the cutoff is 4P instead of 6P. More generally t=ceil((ms+1)/2) passes the printed test and misses the required threshold for every ms≥1. [Lean](../../formal/JetCutoff.lean) checks these integer inequalities.

This issue persists for large A. Fix the earlier data with the constant term of (A2) strictly below its bound and take this small t and ω=t/A along sufficiently divisible A. The excesses tend to zero, the two bidegrees grow linearly, and the terms involving h_* in (A2) tend to zero. Thus these numerical side conditions do not supply the missing factor.

## A sharp truncation example

In the two base coordinates x,y retract to the diagonal by (x,y) ↦ (x,x). Let K=2ωD and take the two polynomials 0 and (y−x)^(K+1). Full substitution makes both zero. Expand the second as (y−x+u)^(K+1) and keep powers of u through K before setting u=x−y. Only u^(K+1) was discarded, so the truncated expression is −(x−y)^(K+1). At a diagonal point it has a nonzero jet of weight K+1 in the base increment, in every characteristic. The same calculation uses slot zero of Witt addition. This illustrates sharpness of the substitution argument alone. It is not a counterexample to existence of the geometric witnesses.

## Why the correction is available

Use [the choice order at line 173](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/594e268202430c2cf673c9da4b69f985ac1b03cf/research/independent/81a-transfer-models.md#L173). After fixing the geometric data, s, ℓ₀ and a sufficiently small positive rational ω, choose A a sufficiently large common multiple, imposing also A≥(ms+1)/ω. In fact doubling a previously admissible A at fixed ω suffices for this change. It preserves integrality, halves h_*, doubles b_Y and b_Z, leaves the excesses unchanged and cannot increase the left side of (A2). This uses (A2) to obtain (A3) anew at the larger A. It does not assume the averaging sets are unchanged.

The retained factor exponent (ℓ₀+4ω)D now exceeds (ℓ₀A+2ms+1)P. The [denominator clearing](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Vojtas-conjecture-and-strong-Bombieri-Lang-December-11-2026/build/main.tex#L8570-L8594) still costs 2sωD because the cutoff itself was not enlarged relative to D. The choice precedes the prime threshold as required.

[Exact checks](check.py) cover rounding, the first discarded coefficient and the doubling rule. The correction is proposed for review.
