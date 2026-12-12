# What one integral analytic splitting forces at the original point

**Result.** In a fixed framed Legendre chart, even exact interpolation costs zero endpoint layers. It forces a unit slope. If the section must also recover a prescribed splitting at the original point, the attainable values are exactly \(R(x)+p^{2d}\mathbb Z_p\). Relative to the reduced residue lattice this has index \(p^{2d-1}\). This conditional index grows linearly in depth on the logarithmic scale.

## Inputs and scope

Use RA194 §§1–2 (Brox 7e6ff83c, relative-addition-geometry/82) for the chart, its splitting coordinate \(T=12m-b_2\), reduced residue and discriminant-depth question. Fix a prime \(p\ge5\), \(0\ne x\in p\mathbb Z_p\), \(d=v_p(x)\), and put
\[
 y=x^p,\quad z=1-(1-x)^p,\quad A=pd,\quad B=d+1,\qquad
 R(X)=\frac{2(1+X)(2X-1)(X-2)}{1-X+X^2}.
\]
The binomial linear term dominates in z, giving orders \(A,B,B\) for \(y,z,z-y\), with \(A>B+1\). The discriminant multiple \(27648X^2(1-X)^2\) gives depths \(2A,2B\). Work in \(O=\mathbb Z_p[[X]]\) in the **unscaled** coordinate. All evaluations converge on the open unit disc. Allowing arbitrary functions integral only on its points would change the question. Here \(R=4-2X+X^2O\), so its divided differences on this disc reduce to \(-2\) modulo p by factoring differences of powers.

## Exact interpolation versus congruences

For prescribed values \(a,b\in\mathbb Z_p\) there exists a section iff \(b-a\in(z-y)\mathbb Z_p\). Necessity follows by factoring differences, and the affine interpolant
\[
 a+(X-y)(b-a)/(z-y)
\]
suffices. It is unique modulo \((X-y)(X-z)O\). Indeed factoring at y leaves a quotient vanishing at z by cancellation in the domain. Factoring a series at any point in the disc works because the coefficient sums converge p-adically.

For \(a\in R(y)+p^{2A}\mathbb Z_p\) and \(b\in R(z)+p^{2B}\mathbb Z_p\), the possible divided differences are exactly
\[
 \frac{R(z)-R(y)}{z-y}+p^B\mathbb Z_p=-2+p^B\mathbb Z_p .
\]
Varying b alone fills this coset. Thus every solution has unit linear coefficient, and the differences of its endpoint values have exact order B. Constants fail, as in RA194. Even among all integral series the supremum of the absolute values of the positive-degree coefficients must be 1. The affine interpolant attains this with no higher terms.

The full congruence class is \(R+I\), where
\[
 I=(X-y,p^{2A})\cap(X-z,p^{2B})
   =(X^2,\ p^B(X-y),\ p^{2A}).
\]
Indeed write \(T-R=c+bX+X^2h\). The quadratic term vanishes to both required depths. Subtracting gives \(b\in p^B\mathbb Z_p\), and then \(c=-by\bmod p^{2A}\). Conversely these conditions suffice. The additive index of I in O is \(p^{2A+B}\) from the independent coordinates \((c+by,b)\). Congruence data determine one class modulo I, whereas exact data determine one class modulo the smaller product ideal.

## Original point and first jets

Evaluation of I at x gives exactly \(p^{2d}\mathbb Z_p\) since \(x^2\) generates it and the other two generators have orders \(B+d,2A\). Even the exact product ideal has this image since both differences from x have order d. Explicitly every admissible original value C is achieved with exact endpoint values by
\[
 T(X)=R(X)+\frac{C-R(x)}{(x-y)(x-z)}(X-y)(X-z).
\]
Thus the obstruction is sharp. Every solution moves from its value at zero by exactly d layers in valuation at x, since its slope is a unit. Subtracting R as a common moving origin makes the centres zero, but recovering T restores that motion. A constant in the translated frame is a varying section in the specified frame. Independent endpoint translations would impose no such compatibility.

For the first relative jets \(x(1+s)\), \(s^2=0\), impose the same full congruences coefficientwise. The linear terms of the error are \((T-R)'(y)py\) and \((T-R)'(z)px(1-x)^{p-1}\). Their multipliers have orders \(A+1,B\). Since the quadratic remainder contributes derivatives divisible by y and z respectively, the extra condition is exactly \(b\in p^{A-1}\mathbb Z_p\). The error \(p^B(X-y)\) passes both value tests but fails the first jet at y. The jet ideal still contains \(X^2\), hence gives the same original value constraint. Exact interpolation alone does not prescribe derivatives. No horizontal connection condition has been assumed.

## Conditional comparison with the grid

Use Brox 3185b14c arithmetic-hodge-extension/07 §1 (AHE14) with ordered raw roots \(e_3,e_3+L,e_3+H\), \(p\mid L\), \(x=L/H\), \(u=-m-e_3\), \(u/H=j/D\), \(D=H/d_H\). Here H is a p-unit. The raw coordinate \(U=e_3+HX\) gives \((U+m)/H=X-u/H\). Normalizing the cubic to Legendre uses a square root of H if needed, available after unramified extension since H is a unit and p is odd. Both the shifted coefficient and the following relation descend as scalars. Since \(b_2=-4(1+x)\) in Legendre form, the normalized candidate is
\[
 C=4(1+x)-12j/D.
\]
Therefore membership is equivalent to \(2j/D\equiv x\pmod{p^{2d}}\). AHE14's reduced grid locally requires only \(j\equiv0\pmod p\) since D is a unit and the other gap is prime to p. The strengthened condition singles out one of \(p^{2d-1}\) subclasses, costing \((2d-1)\log p\) in log index **if** this base value is required. This is neither a real metric bound nor a claim that the grid must satisfy interpolation.

| Input at 5 | d | Endpoint depths | Order of endpoint difference | Base depth | Index over reduced |
|---|---:|---:|---:|---:|---:|
| RA194, 215/96 | 1 | 10, 4 | 2 | 2 | 5 |
| Grid.md, 80000/533871 | 4 | 40, 10 | 5 | 8 | 78125 |

For the Grid.md minimum \(j/D=3800/13689\), the order of \(2j/D-x\) is exactly 2, so this reduced lift cannot be the base value of such a section. This does not challenge the reported minimum. The first input is a local example only. The accompanying check.py verifies both rows and this failure with rational arithmetic.

Brox 3185b14c arithmetic-hodge-extension/12 §1 distinguishes evaluated log lines from reduced chart morphisms. The local interpolation above supplies no morphism on the full reduced chart, transport law for the splitting torsor, or comparison of marked objects. **Next lemma to seek.** Determine whether geometric transport in a specified Frobenius frame actually forces a section integral in the unscaled X coordinate with the normalized raw base value. Without this implication the extra index is conditional.
