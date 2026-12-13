# Strict contact at algebraic points of a fixed Frey lift family

[CP-H07, AHE37 §3](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/64cf0ca844a184b471d5ada12ae038b2b882880a/research/arithmetic-hodge-extension/22-algebraic-menu-boundary-obstruction.md) gives an exponent below two for one incompatible point provided the contact order is less than the degree. Here is an argument that the strict inequality follows whenever actual lifts accumulate at the point.

Let $T,P$ be rational functions over $\mathbf Q$, with $d=\deg T>0$. Keep the actual high-dyadic grid of [AHE14](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/3185b14c88e6aaf33e7a283df496f46a78d64ef6/research/arithmetic-hodge-extension/07-frey-shadow-grid-and-certified-density.md). In particular $T=L/H$ is reduced, $P=u/H$, $0<u<H$, and $d_H\mid u$ where $d_H>1$ divides $H$ for $H>1$. Let $B$ be the incompatible boundary set of AHE37.

**Claim.** Suppose $|B|=1$ and distinct admissible rational parameters accumulate at a real algebraic point $a\notin B$ with $0<T(a)<1$ and $P(a)=f(T(a))$. Then
$$
 r=\operatorname{ord}_a(f\circ T-P)
 =\min\{\operatorname{ord}_a(T-T(a)),\operatorname{ord}_a(P-P(a))\}\le d-1 .
$$
The order formula itself needs neither accumulation nor a boundary count. Use infinite order for a constant difference of zero.

## Why the first terms cannot cancel

Write $t=T(a)$ and $w=\pi/(4K(t)K(1-t))$. In the parameter convention of AHE14,
$$
 g=1-E(t)/K(t),\qquad f=g+w,\qquad
 2t(1-t)f'(t)=t(1-t)+(f-t)^2+w^2.
$$
Here $g$ is transcendental. Indeed on $y^2=x(x-t)(x-1)$ the ratio of the periods of $x\,dx/(2y)$ and $dx/(2y)$ on the lower oval is $g$, by $x=t\sin^2\phi$. Writing $x=\wp(z)+(1+t)/3$ identifies the ratio with $(1+t)/3-\eta(\omega)/\omega$ for a nonzero period $\omega$. The invariants are algebraic. Use the **refinement immediately after Theorem 29** in [Waldschmidt, p. 166](https://webusers.imj-prg.fr/~michel.waldschmidt/articles/pdf/SurveyTrdceEllipt2006.pdf#page=24), which gives algebraic independence of $\omega/\pi$ and $\eta(\omega)/\omega$ in this case.

Since $f(t)=P(a)$ is algebraic, $w$ and hence $w^2$ are transcendental. The derivative identity forces $f'(t)$ to be transcendental. Thus the leading coefficient of $f\circ T-f(t)$ is transcendental in an algebraic local coordinate, whereas every coefficient of $P-P(a)$ is algebraic. This proves the minimum formula even at ramification. It assumes no general answer to the question of algebraicity of $f(t)$.

## Why full contact is impossible

Choose a rational chart with $a$ finite. Write $T=A/D$ with coprime integral homogeneous forms of degree $d$. **The grid forces $DP$ to be a form of degree $d$** along this accumulating family, in the sense of a rational function identity. To see this, reduce $DP=C/E$ to coprime integral forms with degree difference $d$. For primitive pairs $(m,n)$ representing the parameters, $H$ divides $D(m,n)$, so $C(m,n)/E(m,n)$ is integral. The gcd of the two values divides a fixed nonzero integer. Indeed homogeneous Bézout identities put fixed nonzero multiples of powers of both coordinates in $(C,E)$, and the coordinates are coprime. Hence $|E(m,n)|$ is bounded. But $E(a,1)\ne0$ since $D$ and $P$ are regular there and the fraction is reduced. As $m/n\to a$ with $|n|\to\infty$, positive degree would force $|E(m,n)|\to\infty$. Absorb the constant denominator into $C$ and write $P=C/D$.

If $r\ge d$, the two polynomials $A-T(a)D$ and $C-P(a)D$ in this chart have degree at most $d$ and vanish to order at least $d$ at $a$. Both are multiples of $(X-a)^d$, and the first is nonzero. Thus $P=\lambda T+\mu$.

* A constant $P$ lies strictly between zero and one, making both the zero and one fibers incompatible.
* If $\lambda\ne0$, every pole of $T$ is incompatible since $P/T\to\lambda$. The single incompatible point leaves the zero and one fibers compatible, giving $\mu=0$ and $\lambda=1$. Then $u=L$ contradicts $d_H\mid u$ and $\gcd(L,H)=1$.

This proves strictness. The argument about the denominator uses accumulation at a regular point. Infinitely many integral values alone would not suffice.

## Consequence and limit

For $d\ge2$, AHE37's rational separation and Ridout estimates now give, for every $\epsilon>0$ and nearby admissible parameters other than $a$,
$$
 S_{\rm lift}\gg_\epsilon H^{-(d-1)/d-\epsilon}.
$$
At a rational target one can omit $\epsilon$. At degree one there is no such accumulation. Taking $\epsilon<1/d$ gives the strict exponent in AHE37. The bound concerns a specified lift near a fixed algebraic zero. Transcendental zeros, varying families and the unrestricted minimum remain open.

[Lean](../../formal/MenuContact.lean) and [Natural Lean](../../natural/Reading/MenuContact.lean) check the subfield implication and the polynomial proportionality step. The period, accumulation and separation arguments are written proofs for review.
