# What survives reduction, and what still costs degree?

Suppose f(z₀) = pw and multiplication by p is injective on the target. Reducing the equation gives f̄(z̄₀) = 0 automatically. That test cannot decide whether w comes from f. Instead ask if z̄₀ lifts to an element of the **integral kernel**.

Indeed, if w = f(y), then z₀ − py is such a lift. Conversely, writing a kernel lift as z₀ − py gives p(w − f(y)) = 0, so cancellation gives w = f(y). For f given by multiplication by 3 on the integers, take p = 3 and z₀ = w = 1. The reduced map vanishes, but the integral kernel is zero.

[KernelDigit](../../formal/Examples/KernelDigit.lean) formalizes the criterion and the strict inclusion. Search for `defectExp1_eq_zero_iff_mem_kerReduction` and `counterexample_modPKer_strictly_larger`. [Smith](../../studies/Smith/Smith.py) tests the integral calculation against matrix examples.

## What can go wrong in the next step?

* **Precision.** [Delay](../../formal/Examples/Delay.lean) computes the first strict cyclic lift. At threshold j a truncated valuation v below j adds e − v, and otherwise adds zero. In a sum of components first quotient by the image of source torsion. [Torsion](../../studies/Torsion/Torsion.py) includes cancellation examples. [Saturation](../../studies/Saturation/Saturation.md) explains the separate free part and the exception at two.
* **Degree.** [Recovery](../../formal/Examples/Recovery.lean) bounds the squarefree boundary degree by −5h/6 plus errors under the band and weight hypotheses. Check the rank-zero examples before dividing by rank. [Rank](../../studies/Rank/Rank.md) lists the inputs to the mixed rank formula. [Real](../../studies/Real/Real.md) fixes the normalization. An arithmetic lower bound is still needed.
* **Uniformity.** [Sieve](../../studies/Sieve/Sieve.py) tests simultaneous squarefreeness of n and n−2 on finite intervals. [Resonance](../../studies/Resonance/Resonance.py) gives a gap of three at k = 6 and p = 11. Neither computation proves a uniform estimate.
* **Transport.** [Support](../../studies/Support/Support.md) distinguishes the pure and ordinary integral structures from the two higher supported marked cup homotopies. The former do not supply transport of the latter.

## P0 review

The audit through round 29 compared local evidence with the [pinned criteria](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a8adec04d058dcc97df31891845b288eeced5bef/MASTER_PLAN.md#L11-L24). It found no unconditional local proof of [P0 exit](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a8adec04d058dcc97df31891845b288eeced5bef/MASTER_PLAN.md#L97). The same comparison can be relevant to F0.5c, F0.7a and its Hodge extension. Citing it under each heading does not prove all three. This internal review leaves the upstream results and their stated scope unchanged.
