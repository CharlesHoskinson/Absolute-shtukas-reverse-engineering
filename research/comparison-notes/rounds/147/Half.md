# Twice the contact order fits in the degree

Consider [AHE37](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/64cf0ca844a184b471d5ada12ae038b2b882880a/research/arithmetic-hodge-extension/22-algebraic-menu-boundary-obstruction.md) with exactly one incompatible point. Let $T,P$ be the fixed rational shape and lift, $d=\deg T>0$, and $a$ a real algebraic interior zero of $f\circ T-P$ approached by distinct admissible high-dyadic parameters. Then the contact order $r$ satisfies
$$
 2r\le d.
$$
For $d\ge4$ this gives the [small-lift count](../146/Real.md) for every $\beta>1/2$, including transcendental targets. For algebraic targets alone the [pointwise estimate](../145/Contact.md) improves to $S_{\rm lift}\gg_\epsilon H^{-1/2-\epsilon}$ locally away from the target itself. The loss $\epsilon$ can be omitted at rational targets.

## The connection in the affine chart

Send the incompatible point to infinity. By [the common denominator argument](../145/Contact.md#why-full-contact-is-impossible), write $T=A/D$, $1-T=R/D$, $P=C/D$ with $A+R=D$ and polynomials of degrees at most $d$. The three gap forms have disjoint zero sets on the projective line. In particular at least two have affine degree $d$. At finite zeros of $A,R,D$ we have respectively $C=0,C=D,C=0$. Set
$$
 W=A'R-AR',\qquad q=\frac W{AR}=\frac{T'}{T(1-T)}.
$$
The key identity is
$$
 \frac{D'}D=(T-P)q .
$$
Indeed the difference has no finite poles. At zeros of $A$ or $R$ the factor $T-P$ vanishes and $q$ has at most a simple pole. At a zero of $D$ of order $e$, use $(T-P)q=(1-P)q-T' / T$. Here $q$ vanishes to order $e-1$, $P$ has pole order at most $e-1$, and $-T'/T$ has residue $e$. This cancels the pole of $D'/D$. At infinity, if $D$ has degree $d$, both $P$ and $T$ are bounded and $q=O(1/z)$. Otherwise $T$ has a pole, $P/T=C/A$ is bounded and $Tq=T'/(1-T)=O(1/z)$. Thus the difference is a polynomial tending to zero. Adding the logarithmic derivatives of $T$ and $1-T$ gives
$$
 A' / A=(1-P)q,\qquad R' / R=-Pq.
$$

## A polynomial with double vanishing

Put $p=P(a)\in(0,1)$, $U=A/A(a)$ and $V=R/R(a)$. By the [period argument](../145/Contact.md#why-the-first-terms-cannot-cancel), both $T-T(a)$ and $P-p$ vanish to order at least $r$. Hence $q$ vanishes to order at least $r-1$ and the identities above give $U-1,V-1=O((z-a)^r)$. Consider
$$
 G=pU+(1-p)V-1 .
$$
It vanishes at $a$, and
$$
 DAR\,G'=W\,[p(U-1)(D-C)-(1-p)(V-1)C+(pD-C)] .
$$
The bracket vanishes to order at least $r$ and $W$ to order at least $r-1$. The multiplier on the left is a unit locally. Thus $G$ vanishes to order at least $2r$.

In fact $1,A,R$ are linearly independent. Neither gap is constant, since the logarithmic identities would give $P=0$ or $P=1$. A dependence would give $R=kA+b$ with $k,b\ne0$, since $T$ varies. Both gaps would then have degree $d$. The identity $P=-AR'/W$ gives $P=-kA/b$, and $C=PD$ has degree at most $d$. This forces $D$ constant, so $k=-1$, $D=b$ and $P=T$. But $u=L$ violates $d_H\mid u$ and $\gcd(L,H)=1$. In particular $G$ is nonzero, proving the degree bound.

There is also a simultaneous constraint. The polynomial $J=A'R''-R'A''$ is nonzero by the same independence in characteristic zero. Its degree is at most $2d-4$ by cancellation of the top terms when both gaps have degree $d$. Replacing $R$ by $G$ scales $J$ by a nonzero constant. Since $A-A(a)$ and $G$ have orders at least $r$ and $2r$, the order of $J$ is at least $3r-3$. Consequently
$$
 \sum_a 3(r_a-1)\le 2d-4
$$
over distinct algebraic accumulation zeros of this family.

## Scope

The count follows because a transcendental zero has order at most two by [differential elimination](../146/Real.md#a-transcendental-zero-has-order-at-most-two), and $2\le d/2$ for $d\ge4$. The denominator argument there needs only $d\beta/r>1$. In degree three the algebraic zeros are simple, but the transcendental argument still allows order two. No claim is made about the unrestricted minimum or uniform constants over families.

[Lean](../../formal/DoubleContact.lean) and [Natural Lean](../../natural/Reading/DoubleContact.lean) verify the bracket and the degree deduction in the translated coordinate. [Exact controls](check.py) test ramified substitutions in the cubic example. The connection identity and its application await independent review.
