# Cancellation of the four root offsets

With the [chosen Tate frames](../169/Reduction.md) we obtain
$$
 (l_2,m_2,m_5,m_{43})=(3,0,5,5)\pmod8.
$$
Thus the four bits in the proposed formula add to zero. Conditional on the preceding identifications, what remains is
$$
 \eta(F_5)+\eta(F_{43})+\eta(F_{7_-}I_{7_-})+\eta(F_{17_-})\pmod2.
$$
Each value uses the same global solution and the marked embeddings. This calculation does not evaluate the sum.

## Two chains

Use the [A43 chain](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/ad742051d4e3005e7faf8f459f7cb9d446658b93/checkpoints/CP-A43-exact-prescribed-boundary-zero.md) on $A$ and the [IR2 chain](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/37858588decf6b442356d11251ab4ca09700bf19/research/independent/02-quadratic-transfer.md) on $B$. In each column let $Y=X_1(P_8)$ and $Z=X_1(P_{16})$.

| | $A$ | $B$ |
|---|---|---|
| $X$ | $-x$ | $x-1$ |
| $c$ | $-r$ | $s$ |
| $X_1$ | $(X-c)^2/X$ | $(X-c)^2/X$ |
| $w$ | $Y/(2(1-r))$ | $Y/(2(1+s))$ |

Then $w^2=c$ and the second quotient gives
$$
 V=\frac{(Z-Y)^2}{2Z(1+w)^2}.
$$
Indeed the translated coordinate is $Z+a_1+Y^2/Z-(2Y+a_1)$. With $h=i_g f_1(A_8)$ and $P=f_0(B_8)f_1(B_8)$ the selected roots are
$$
 \Lambda_8=\zeta_8^3\sqrt2_g\,h/V_A,\qquad M_8=V_B w_B/(\sqrt2_g P).
$$
The second identity uses $w_B=f_1(B_8)$. Use the [row product](../168/Norms.md) for $P$.

## At 5 and 43

Write $j=1,3$ respectively and $\omega$ for the local sixteenth root. Inverting the parameter $\omega^j t^{-j/8}$ gives $Z\sim-\omega^{-j}t^{j/8-1}/4$ since this term dominates $s$. Here $Y$ has valuation $-3/4$ and $Y^2\sim4s^3$. Hence the leading numerator after dividing by $Z$ is $Z$ at 5 and $4s^3/Z$ at 43. Both have valuation $-7/8$. Divide by $2s\sqrt2_g w_B$ since $P\sim s$.

[The tame replay](odd.py) takes $w_B$ from [IR3.3](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/417f46b5f4ffa246029ddca24f0b5f259001ab9e/research/independent/04-local-artin-evaluation.md). For each common orientation it measures the resulting eighth root against the standard monomial for $\mu^{1/8}$. Both offsets are 5. Negating either root changes its offset to 1.

## At two

Normalize $v(2)=1$. Choose compatible standard radicals of $2,5$ as in [A210](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/ad742051d4e3005e7faf8f459f7cb9d446658b93/checkpoints/CP-A36-strict-714-stable-rank.md), with standard square root of 2 equal to $\omega_8+\omega_8^{-1}$. Write $a=t^{1/8}$ using these radicals. Then $A_{16},B_{16}$ have parameters $a,\omega_{16}$. Since $o_2=7\bmod8$, $i_g=-i_t$ and $\sqrt2_g$ is the standard root. The nome congruence $t=1002\bmod1024$ gives
$$
 \lambda/(16t),\ \mu\in1+32\mathbf Z_2.
$$
Their standard eighth roots belong to $1+4\mathbf Z_2$ by the logarithm. Thus the standard root of $\lambda^{-1}$ is $1/(\sqrt2_g a)$ times a principal unit congruent to one modulo four. To obtain the offsets it suffices to show that $R=2ah/V_A$ and $M_8$ both differ from one by valuation greater than one. Two different eighth roots of the same element cannot have quotient this close to one.

For the normalized Tate abscissa $X_T$ take
$$
 x(z)=\frac{X_T(z)-X_T(t)}{X_T(-1)-X_T(t)},\qquad D(z)=z\,dX_T/dz.
$$
The invariant differential gives $y(A_8)/y(B_4)=D(a^2)/D(i_t)$. Use $y(B_4)=x(B_4)(x(B_4)-1)$, which fixes the twist sign. In particular the factor $i_g D(i_t)=D(i_t)/i_t$ is rational over the dyadic base. This permits separate computations in two totally ramified fields of degree eight.

### Precision certificate

[The exact calculation](dyadic.gp) uses $t_0=1002$, $a_0^8=t_0$ and the sixteenth cyclotomic field, truncating the bilateral Tate series after five terms on each side. The two defining polynomials are Eisenstein at two after translating the cyclotomic variable by one. Thus the valuation of a nonzero center is the valuation of its norm divided by eight.

The true $a$ can be matched with a root $a_0$ with relative error of valuation at least six, since $t/t_0\in1+2^9\mathbf Z_2$. All choices of $a_0$ are conjugate. For $0\le v(z)\le1$ omitted terms have valuation at least eleven, also for $D$. The retained terms away from the central term have positive-valuation arguments $q^k z,q^k/z$ with $q=t^2$, so their relative input errors propagate without loss. At the toric points the central arguments are exact. At $t$ the absolute error is at least ten. Consequently the affine multiplier has relative precision at least twelve, the toric $x$ values have absolute precision at least twelve, and the $x$ values on the $A$ chain have relative precision at least six.

On $A$ the valuations of $r,x(A_8),x(A_{16})$ are $5/2,9/4,17/8$. The terms $X$ dominate $c$ in both first quotients. The numerator $x(A_8)^2-2x(A_8)+\lambda$ is dominated by its middle term. Thus $h,Y,Z,V_A$ retain at least six relative bits, with $v(Y)=9/4$ and $v(Z)=17/8$.

On $B$ the valuations of $x(B_4),x(B_8),x(B_{16})$ are $1,3/2,7/4$. The two first quotients have valuation two since $v(X-s)=1$. Each retains at least ten relative bits. The center has $v(Z-Y)=3$ and $v(1+w)=1$, so each subtraction or addition loses at most one relative bit. The row product has valuation $1/2$ and retains at least nine relative bits by substitution in its factored formula. This leaves more than enough precision to distinguish the signs.

The center valuations of $R-1,R+1$ are $3,1$ and those of $M_8-1,M_8+1$ are $2,1$. This gives $l_2=3$ from the prefactor $\zeta_8^3$ and $m_2=0$.

Run PARI/GP with the dyadic script and a 64 MB stack. Run the Python script with the pinned CP-IR03 directory as its argument. [Lean](../../formal/RootOffsets.lean) checks the algebraic simplification and bit cancellation. The analytic precision argument, normalization and compatibility of the embeddings require independent review.
