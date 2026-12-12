# CP-IR62 — Positivity for every quotient of the marked q-Witt trace dual

Independent all-lines experiment on `research/independent-all-bottlenecks` under [issue #20](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/issues/20), [main pin a26553bc](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/commit/a26553bc902baaeecc984869e18ca43cecc0be38). Direct inputs [IR55](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/f3bcdeb37160cb094d38f19b143c85f8e8c29f02/research/independent/57-qwitt-euler.md) and [IR56](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/894e4a131297e90bf900c44c476149ab7bbdfe2f/research/independent/58-qwitt-trace.md), with HQ1 and QL1 at the main pin. [Primitive filtration](../research/independent/64-qwitt-slopes.md) · [Simultaneous primes](../research/independent/64a-qwitt-simultaneous.md) · [Verifier](../computations/CP-IR62/check_slopes.py)

**F0.7, F0.7a, BN-01, BN-02. Proved on the indicated local inputs, pending review.** For any number field $F$, level $N\ge1$ and nonzero integral ideal $\Gamma$, glue the local marked ideals with arbitrary multiplicities, retaining the actual $V_p$ filtrations. Use the coefficient trace dual and the fixed Parseval metric of IR62 §2. Put $d=[F:\mathbf Q]$, $R=d^{-1}\log N_{F/\mathbf Q}\Gamma$. The dual has slope $\delta_F/2+R$ and **every nonzero quotient** has slope at least

$$
R-\frac1d\sum_{p\mid N}\sum_{v\mid p} f_v
          \min\left(\operatorname{ord}_v\Gamma,\frac{e_v}{2(p-1)}\right)\log p
     \ \ge\ 0 .
$$

This holds after ordinary scalar extension. At a prime-power level the upper bound for a subspace of rank fraction $\rho$ is $\delta_F+R+\frac12\log(1/\rho)$, with sharp examples. With simultaneous primes the upper error is at most $(\log(2+\delta_F+R)+O(1))/(2\rho)$. The exact integral splitting criterion is $(p-1)\operatorname{ord}_v\Gamma\ge e_v$ at every $v\mid p\mid N$. In general there is no such splitting. Two opposite filtrations detect the missing congruences, and an embedding minor absorbs their contribution to the lower bound. No external tensor or Diophantine comparison is used.

**Checks.** Run `python3 -B computations/CP-IR62/check_slopes.py` from the root with CP-IR55 present. Python 3.12.14 with the standard library printed

```text
834 local marked products and levels
15012 pairs of dual and ideal index comparisons
9667 cases requiring a correction to at least one reverse index
7877 cases with at least one strict combined bound
```

The formulas, bounds on degrees and levels, mark orders, product cases, lattice flags and seed are specified in [IR62a §7](../research/independent/64a-qwitt-simultaneous.md#7-exact-checks). The checks concern the local indices. The global inequalities use the indicated archimedean norm and separate proofs.

**Limit.** These are absolute slopes for a specified base object. A nonzero comparison carrying the moving determinant on controlled directions, with an independent budget for the finite maps and the real norm, is still needed. The fixed-mark line of slope $\log p+(j/2)\log p$ at $N=p^j$ excludes a uniform upper bound for an arbitrary line.
