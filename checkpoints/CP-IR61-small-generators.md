# CP-IR61 — Projective generators and relative normal closures

Independent all-lines experiment on `research/independent-all-bottlenecks` under [issue #20](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/issues/20), [main pin a26553bc](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/commit/a26553bc902baaeecc984869e18ca43cecc0be38). Direct inputs [IR58](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/3b5ce7ab0eca3781d19004a0b92bdab876ee5054/research/independent/60-residue-tensors.md) and [IR60](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/d9cd78fcaefcd2ed0652d168cb38aa45c50b454f/research/independent/62-fourier-towers.md). [Proof](../research/independent/63-small-generators.md) · [Checks](../computations/CP-IR61/check_generators.py)

**BN-01, BN-02, BN-09, pending independent review.** For $W=1+\log(2[F:\mathbf Q])$ and $\delta_F$ the log root discriminant, the following are sufficient field costs in IR60 and IR58.

* Arbitrary tower with relative degrees $r_i$ and projective heights $\eta_i$ of relative conjugate tuples gives $W^3(W+\delta_F+\max r_i\eta_i)$. Cyclic steps can be charged zero in the maximum. All towers of cyclic or single-radical steps therefore give $W^3(W+\delta_F)$.
* Every solvable normal closure gives $W^6(W^2+\delta_F)$. The same bound with a group-dependent constant works when every nonabelian simple composition factor has bounded order. Theorem 2 gives an explicit polynomial dependence for simple factors of bounded permutation degree, allowing that degree to grow polylogarithmically.

The field enlargements are unconditional. They combine weighted Minkowski, the ceiling in the radicand construction, the codimension formula for relative discriminants and a tower of relative normal closures. For the marked degree and tensor-plane conclusions all hypotheses at [CP-IR60](CP-IR60-fourier-towers.md) remain. The exceptional set is uniform and qualitative. Section 7 proves a constant lower bound for projective height in the direct totally real primitive presentation. The optimum over auxiliary fields is open.

**Checks.** Run `python3 -B computations/CP-IR61/check_generators.py` at the repository root. Python 3.12.14 with the standard library printed

```text
local support systems 51855
valuation reconstructions 101760
nonidentity affine permutations 1863
```

The tests cover all ramification partitions of degrees 2 through 9 with local valuation numerators in $\{-1,0,1\}$, reconstruction of signed valuations through exponent 129 with additional ideal factors, and all nonidentity affine maps in the seven spaces specified in the checker. The permutation tests include orbit counts and the normalized cyclic inertia comparison. The tests do not certify the geometric or comparison arguments.
