# A second trace vector on two factors

Local conditional deduction pending independent review. Use the comparison, orientation and regular sequence hypotheses of [Round 68](../068/Descent.md). At weight two, M=25, take two distinct nonzero parameters 5u,5v with u,v in Z₅. Put B=u+v, V=uv and

    J=(W²⁵−5u)(W²⁵−5v),     d=5−T²⁵.

On the raw quotient by d,J consider

    h=d T⁶ W² + (d−T⁵) W¹⁰ + B d T⁵ W⁵.

Its two block traces are both 5uv modulo 25 in the oriented test cokernel. The [free construction](../072/Hit.md) gave (5u,5v). In particular, when u and v are distinct nonzero residues these two classes span **both** fivefold constant coordinates.

## Descent

Use Δ for right minus left with differences f,g in T,W. The reductions modulo five are regular, and J′=J through level three modulo 25 by the binomial coefficients. Use the divided rule of [Descent](../068/Descent.md) with W⁵⁰=J+5B W²⁵ modulo 25 and with the divided replacement for J given by

    5V − B W¹²⁵ + 5B W²²⁵.

This is δ(J) from the integral lift through precision 125. In particular the constant term cannot be discarded. Write

    z₁ = Δ(d T⁶ W²),
    z₂ = Δ((d−T⁵) W¹⁰+B d T⁵ W⁵) + φ₂(z₁),
    z₃ = d(2W⁴⁹g+24W⁴⁸g²−5B W²⁴g−10B W²³g²)
          + J(−6T²⁴f+3T²³f²),
    z₄ = −5B J² W²⁴g.

Then z₂ is in level two, φ₂(z₂)=z₃, φ₂(z₃)=z₄ and φ₂(z₄)=0. The z₄ term comes from −5B W¹²⁴g after reducing W powers. The correction B d T⁵ W⁵ belongs in the second step. Omitting it leaves a linear term −30B T²⁴W²⁵f in the divided image when B is a unit. The sum z of the four terms satisfies Δh=z−φ₂(z). Each term has zero triple difference by polynomial substitution. The [exact calculation](test.py) expands all monomials through level three and checks all 25 choices of B modulo 25 and all five choices of V modulo five independently. These exhaust the parameters in the rules. Thus the cochains descend under the stated hypotheses.

## Evaluation

At a contact-one parameter 5u write y²⁵=(5−d)U with θ(U)=u. On the first two terms use [Round 68](../068/Trace.md) with y replaced by y² and ξ by ξ². The parameter is now 25u² and the trace is −5u². This only evaluates a polynomial in the test prism. It does not require a single-block map on the entire joint order.

For the last term use S₅=φ(d)dφ(E₁), C=φ²(E₁). Its trace is equivalent by division to

    B φ²(d) T²⁵ y²⁵ C ~ 5B d² U C ~ 5Bu.

Here T²⁵=5−d and θ(C)≡1 modulo five. The sum is 5u(B−u)=5uv. For u divisible by five the first two terms vanish by the same calculation with y⁵⁰ of weight at least four and the last term has divided weight at least 1+1+2. Symmetry gives the second block. For v=−u this agrees with the quadratic pullback in Round 68. The [upper bound](Bound.md) treats arbitrary input classes.
