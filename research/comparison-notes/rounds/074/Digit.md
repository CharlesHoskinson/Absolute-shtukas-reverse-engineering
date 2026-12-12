# The second coefficient digit at arbitrary root depth

Local conditional deduction from the linear overlap model of [Joint](../069/Joint.md) and [Two](../070/Two.md). Let M=5^n, n≥2. All coefficients here are modulo 25 even when M is larger. Put

    d=5−T^M,    X=H−1,    F=H^M−6,    I=(d,F),
    J=∏(W^M−a_i),     a_i∈5Z₅ nonzero and distinct.

Use the compatible rational-unit specialization of IR35, now with the M-th roots of five and six. We assume m≥3 factors, or m≥2 when all contacts are at least two. We prove R_{kM} belongs to 5I+I² for k=1, and also k=2 when m≥3.

## Equations

In Joint replace 25 in the exponents by M. The regular reductions, truncation through level three and orientation calculation of [Descent](../068/Descent.md) still apply. In particular binom(M,i) is divisible by 25 for 1≤i≤3. Write U,V for the T,H differences and R for the W difference. At l=k·5^a the equations modulo (25,I³) are

    R_l=l h_l+P(R_{l/5}),
    U_l=∂T h_l+T⁴P(U_{l/5}),     V_l=∂X h_l+H⁴P(V_{l/5}),

omitting predecessor terms at a=0. All three overlap coefficients are in I. For m≥3 the ordinary J terms begin at degree (m−1)M modulo 25 and mM modulo five. The divided J terms begin at least at 5(m−2)M modulo 25 by the argument of [Criterion](../072/Criterion.md). At l=2M,m=3 use the W equation at exponent 2M−1 and the other equations only modulo five. With all contacts at least two the respective lower bounds modulo 25 are mM and 5(m−1)M. Absorb k by multiplying h,U,V by k and index the resulting equations by j=5^a. Write R_j for the original R_{kj} below.

Modulo (5,I²), P(T^M a+X^M b)=−a⁵+(−1+X^M)b⁵. This follows from the same divided formulas for d,F, using φ(H)=H⁵. The exponents of R_j in each variable are multiples of j modulo (5,I²), by induction from the first equation since j divides M. Thus R_M=rT^M+sX^M in this quotient. Membership in I excludes a constant.

## Two projections for T

Let Y_j=T U_j. The equations give Y_j=T∂T h_j+P(Y_{j/5}). Use projection to T exponents in a residue class modulo a divisor of M. It preserves the ideals and quotients here because d is homogeneous of degree zero for this grading and F has no T. The output component of P at 5b modulo 5q uses precisely the input at b modulo q when 5q divides M. This follows by expanding in d,F with coefficients and applying φ. In particular it remains true through precision 25.

For j≤M/25, on T exponents congruent to 5j modulo 25j,

    Y_j = 5 R_j   modulo (25,I³).

At j=1 this is T differentiation of h₁=R₁. At the next step T∂T multiplies the selected coefficients by 5j modulo 25 and P preserves the projected equality by additivity. At j=M/25 the residue is M/5 modulo M. Modulo five the same proof on exponents j modulo 5j gives Y_j=R_j for j≤M/5.

To read the last step in either argument, write the selected T component of R_j as T^(M/5) Q with Q in I involving only powers of T^M and X. Then the corresponding component of U_j at M/5−1 is b T^(M/5−1) Q, with b=5 or 1 respectively. Cancellation here is the identification of two free coefficient slots in the basis 1,T,…,T^(M−1) over series in T^M,X. It does not divide by T in the quotient. In U_{5j} the coefficient slot M−1 gets b T^(M−1) P(Q) from the divided term. The ordinary derivative has zero in that slot since its contributing exponents are multiples of M. As U_{5j} is in I, bP(Q)=0 modulo I at the respective precision. For b=5 cancel five into the reduction using flatness of the monic quotient. In both cases P(Q)=0 modulo (5,I).

The coefficient [M,0] of R_{5j} modulo five is the constant of P(Q), by the same projection. We have proved

    [M,0] R_{M/5}=0,       r=[M,0] R_M=0.

The first equality needs the second digit. The constant of P(R_{M/5}) now gives [0,M] R_{M/5}=0.

## Projection for X

Work modulo five. On X exponents j modulo 5j one has X V_j=R_j for j≤M/5. The derivative supplies the initial equality. In X H⁴ P(V_{j/5}) only X⁵ in X H⁴ contributes to exponents divisible by five. This gives P(X V_{j/5}) since φ(X)=X⁵ modulo five. The same projected induction works with the homogeneous ideal (T^M,X^M).

Write the X component of R_{M/5} at M/5 modulo M as X^(M/5) Q′. The X^(M−1) slot of V_M is forced by the X⁴ part of H⁴, so P(Q′)=0 modulo (5,I), exactly as for T. There is one extra contribution to [0,M]P(R_{M/5}) from X exponents zero modulo M. In the divided formula it is precisely [0,M]R_{M/5} from the X^M b⁵ term. It is zero by the preceding paragraph. Thus s=0. The asserted lifting to 5I+I² follows from the five-flat quotient by I.
