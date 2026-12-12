# A degree barrier for the Legendre direction

**Local conditional deduction on the IR12 frame.** In [IR12](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/da1f4f3df31e7138889420a9275254068ce4ea9e/research/independent/13-vector-extension-density.md), fix an odd prime p at which the indicated Legendre frame is valid. Vary the parameter t over the smooth locus. A rational slope of degree d, defined and nonvertical on the p−2 smooth parameters in the prime field, fails the restricted Lie test at **at least (p−3)/2 − d** of them. As a rational function on the generic fiber the unique successful slope has degree exactly (p−1)/2. At every supersingular parameter even over the algebraic closure all finite slopes fail.

These statements vary the parameter at fixed p. They do not give a prime density at 96/215. IR12's fixed-direction density claim requires its separate global argument.

## Derivation

Write n=(p−1)/2, F=x(x−1)(x−t), q=t(t−1). Define A and C as the coefficients of x^(p−1) and x^(p−2) in F^n. IR12.3 says that the test is mA=C. Expansion gives

    A = (−1)^n Σ_{i=0}^n binom(n,i)^2 t^i,
    C = t A + 2 q A′.

For the second equality take the coefficient of x^(p−1) in the x derivative of x(x−1)F^n. It vanishes in characteristic p and equals

    (1+n)(2C−A) + n(C+(t−1)A+q Q),

where Q is the coefficient of x^(p−1) in F^n/(x−t). Use A′=−nQ and n=−1/2 in the field.

The coefficient ratio (n−i)^2/(i+1)^2 gives (qA′)′ + A/4 = 0, including the terminal coefficient since 2n+1=0. Also A(0)=(−1)^n and A(1)=(−1)^n binom(2n,n)=1 in the field. A multiple root elsewhere of multiplicity r between 2 and n would give a nonzero leading term q r(r−1) times the initial coefficient at order r−2 in the differential equation. Thus all roots are simple. At any root, C=2qA′ is nonzero. Here A is the Hasse invariant in the given frame, so the supersingular assertion follows.

The coefficient of t^(n+1) in C vanishes. Hence C/A is reduced and has degree n. For m=P/Q₀ of degree d<n the polynomial PA−Q₀C is nonzero of degree at most n+d. At most that many smooth parameters pass, proving the bound. In the specific direction m=0 one root of C is t=0, so at least n−1 smooth parameters fail. Even allowing a different bounded-degree formula at every prime cannot produce a universal solution.

## Differential equation for the direction

The same identities show that w=C/A satisfies

    2q w′ = q − (w−t)^2.

Over characteristic zero this equation has no rational solution. Otherwise f=(w−t)/(2q) would solve f′+f²+(q′/q)f+1/(4q)=0. Every finite pole is simple by comparison of highest pole orders. At 0 and 1 its residue would have square zero, impossible for a simple pole. At other poles its residue must be one. There is no polynomial part because its square would dominate at infinity. Writing f=r/t+O(t^−2) gives (r+1/2)^2=0, whereas r is the nonnegative number of finite poles. This rules out a rational solution of this specific equation. No assertion about arbitrary connections follows.
