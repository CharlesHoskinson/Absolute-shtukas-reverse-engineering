# CP-IR72 — A sharp field coefficient in each exact degree on one marked surface

Independent all-lines experiment on `research/independent-all-bottlenecks` under [issue #20](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/issues/20), [main pin a26553bc](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/commit/a26553bc902baaeecc984869e18ca43cecc0be38). Direct inputs include [AHE1–2](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/06ff19cec5bd25fc9e55172a0f392acf7c7003a1/research/arithmetic-hodge-extension/01-integral-weierstrass-lift-and-certified-size.md) and [IR30](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/628bd329fae52d59274ebb1dc54757d0c7f721d0/research/independent/32-cubic-hodge-obstruction.md). [Surface and joint inequality](../research/independent/74-marked-surface.md) · [All degrees](../research/independent/74a-hodge-all-sharp.md) · [Two isogenies](../research/independent/74b-hodge-quadratic.md) · [Checks](../computations/CP-IR72/)

**BN-01, BN-02, BN-07. Unconditional lower examples, pending review.** On one fixed smooth rational surface and reduced normal crossings boundary the coefficient of $\delta_F=[F:\mathbf Q]^{-1}\log|\operatorname{disc} F|$ in a truncated Vojta inequality must be at least one, in each exact degree $d\ge2$ separately. This holds even with exceptional sets depending on the tolerance. The sequences have $F=\mathbf Q(j)$ with solvable normal closure. The *actual* integral Hodge splittings satisfy all local node conditions and their physical sizes tend to zero at every embedding. One construction uses polynomial covers and a radical parameter in every degree. A second gives the sharper quadratic scale $Q_1-W\ge H/6-O(1)$.

**Joint transfer.** In the weighted coordinates $(C,D,T)=(c_4,c_6,12m-b_2)$ the three forms $C-T^2$, $D-TC$ and $2D-3TC+T^3$ have contact orders $1,1,2$ with the discriminant at the marked point. Two blowups there suffice for the fixed pair. All bad primes away from the finite model set already occur in the product of the three forms. The unconditional bound (9) pays simultaneously for excess first contact, the residual losses of the three radical estimates and excess overlap. No blowup length tending to infinity is used.

**Conditional upper direction.** [[V] Theorem A](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Vojtas-conjecture-and-strong-Bombieri-Lang-December-11-2026/build/main.tex#L252-L265) supplies coefficient one for bounded degree. Accepting it gives simultaneous asymptotic saturation on these sequences. The generic unbounded-degree bounds, including [IR61](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/f9579a495db340679c2b220e9ff7869ce4b3e4c5/research/independent/63-small-generators.md) and [IR67](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/1466e8e37618bf9b817e03c47460681a7c5e824e/research/independent/69-mean-height.md), give separate weaker estimates with their own dependencies. None is needed for the sharpness examples. This does not resolve a lower bound for the minimum Hodge size on general curves or the uniform all-degree comparison.

**Checks.** With Python 3.12.14 and the standard library, run `python3 -B computations/CP-IR72/check_hodge_all_sharp.py` and `python3 -B computations/CP-IR72/check_hodge_quadratic.py`.

```text
d=2 h=54 e=10   exact Belyi polynomial certificate passed
d=3 h=768 e=111   exact Belyi polynomial certificate passed
16682 finite-field checks of critical values and invariants
36 progression and Eisenstein checks passed
240 quadratic curves, 480 minimal dyadic frames
80 different G, 9 with nontrivial square factor
All discriminant, lift, contact and field checks passed.
```

The first script checks the exact polynomial divisions for degrees two and three, finite-field evaluations through degree 25 at the specified five primes, and the fixed progression construction. The second uses integral quadratic arithmetic and both dyadic lifts. The scripts do not prove the archimedean asymptotics, the avoidance of arbitrary exceptional loci, or the external theorem.
