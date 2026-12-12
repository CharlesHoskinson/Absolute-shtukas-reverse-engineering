# Local Tate duals and the original compact-support boundary at five

**Result.** The three commutator rows have integral local Tate dual representatives with compatible bottom restrictions. Their primitive combination kills the two **diagonal** marks, but its root restriction cannot lift to the original mixed dual. There is a separate integral representative on the original root giving a unit evaluation on the $f=1$ line. In [CB98 §2](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a8adec04d058dcc97df31891845b288eeced5bef/research/grh-comparison/91-compact-support-and-jet-determinants.md) notation this proves $t_5=0$ at AT-1, assuming the actual local rational class decompositions of [AP42a](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/d7b5a1c8e77d223c73793afb0aead2520bb31c1f/research/additive-period-geometry/23-higher-boundary-detector.md) and the indexed normalization in [Reference.md](../020/Reference.md). Consequently the three-endpoint evaluation of valuation nine can be matched on the indexed quotient by a multiple of an actual compact-support boundary class. This is equality of functionals on the line only.

## Integral representatives and the failure of the root restriction

Put $T_i=\mathrm{Sym}^4 H_i(1)$ with the integral ordinary symmetric lattice and $T_i^D=\operatorname{Hom}(T_i,\mathbf Z_5(1))$. Write $d_i$ for the depths and $t_i$ for the half-nomes. The quotient $T_i\to\mathbf Z_5(1)$ has a dual inclusion of the trivial lattice. On a Kummer input $y$ the commutator row of [Round 20](../020/Result.md) is
$$
\lambda_i(y)=8\big(d_i\log y-\operatorname{ord}_5(y)\log t_i\big)/\log 6.
$$
This is integral on the full pro-5 completion of $\mathbf Q_5^\times$ since $\log5=0$ and both logarithms lie in $5\mathbf Z_5$. By the local duality input of CB98, choose a class in $H^1(\mathbf Q_5,\mathbf Z_5)$ giving this functional on the Kummer lattice, with the trace sign chosen accordingly. Push along the dual inclusion. Each restriction to the dual of the common bottom is zero already on coefficients. Thus all three duals assemble on the [FL19 pushout](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a8adec04d058dcc97df31891845b288eeced5bef/research/grh-comparison/75-coherent-marked-limit-and-wild-coupling.md) by using the direct sum of the three top projections. The same construction works on the AKS23 compressed coefficient: on its top symmetric fourth power the three pure fourth powers are primitive independent columns. With top vectors $X,Y,AX+BY$, the coefficient $4A^3 B$ is a unit. Extend the three coordinate functionals by this integral minor and compose with the top projection.

In depth order $1,2,5$ the primitive row annihilating the two evaluated columns $(\eta,v)$ has coefficients of orders $(6,4,0)$ by the minors of orders $(8,6,2)$ in [Joint.md](../020/Joint.md). On a simultaneous local extension with the two connecting classes equal to the sums of the corresponding three marked classes, this row lifts to the mixed dual, clearing the marks first if necessary. Indeed the two obstructions in the long exact sequence are their local cup evaluations in $H^2(\mathbf Q_5,\mathbf Z_5(1))=\mathbf Z_5$. Zero rational evaluations give zero integral evaluations. The construction is conditional on using that particular simultaneous extension.

In the original [AP70](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/d7b5a1c8e77d223c73793afb0aead2520bb31c1f/research/additive-period-geometry/43-mixed-coefficient-quotient.md) extension only the root marks occur. The root component has nonzero evaluation of order $6$ on $v$ and $7$ on $\eta$ before multiplying by the common marking denominator. No nonzero scaling can remove these two obstructions. More strongly, the root top Kummer quotient alone has no nonzero functional killing both marks: the valuation row is $(1,-215)$ and the commutator row has entries of orders $(1,0)$. Their determinant is a unit. One must use information outside the original top quotient or a genuinely different diagram.

## A third integral functional on the original root

Write $\xi=\xi_c=g_a-g_b$, $\xi_a=g_b-g_c$, $Z_a=\xi_a+\eta$ and
$$
Q=Z_a+\xi/2,\qquad v=215\xi_a+96\xi.
$$
Here $Q$ denotes a local test vector only. Let $N$ be the top Kummer valuation and $D$ the root commutator. A third functional $J_s$ evaluates the first-bottom coefficient of a cocycle on $s\in J$ of [Infinite.md](../019/Infinite.md). This is integral on local integral cohomology and vanishes on coboundaries since $J$ acts trivially. The bottom-only cyclotomic term has zero evaluation. The augmentation reference has zero restriction on $J$.

Use the positive and negative moment classes $P_l^\pm$ of [Reference.md](../020/Reference.md), writing $P_l=P_l^+$. The exact equality
$$
P_l^+ + P_l^- = P_{2l}/16
$$
holds already on local Galois cohomology for the positive-index moments. Indeed at every odd precision the two signed row schemes identify by negation, the sections agree under fourth powering of the root, and the two Kummer factors multiply to $1-Z^2$. Squaring is an isomorphism of the positive row onto the doubled-index row with inverse $Z'\mapsto (Z')^{(M+1)/2}/t^l$. The Tate section doubles, so its fourth symmetric power multiplies by 16. These maps are defined over $\mathbf Q_5$ and commute with finite trace. Pass to the compatible limit as in AP34a. This argument does not require restriction to $J$ first.

The reference formulas now give
$$
\begin{aligned}
\xi&=-\tfrac12\sum_{l\ \rm odd}(P_l-P_l^-),\\
Z_a&=\tfrac12\sum_{l\ \rm odd}P_l-\tfrac12\sum_{l\ \rm even}P_l^-
 +\tfrac{63}{64}\sum_{l\ \rm even}P_l-\tfrac{31}{40}\widetilde c_5(-1).
\end{aligned}
$$
All indices are positive. The reference cancels in $Z_a$. In the sum normalization the factor $-15/16$ from doubling cancels its fifth denominator on the positive rows. In $Q$ the odd part is $\sum_{l\ \rm odd}P_{2l}/64$. Replacing $P_l^-$ on even rows by $P_{2l}/16-P_l$, the total coefficient at $P_2$ is $1/64+1/2+63/64=3/2$. All remaining positive rows have even index at least four.

For clarity the needed mod-five detector of $P_2$ can be proved directly. Its first-bottom multiplier $128\cdot 2^3$ is a unit. For $w=t^2$, $M=5$, let $c^5=w$, $\zeta=\zeta_5$, $d=(1-w)^{1/5}\in1+5\mathbf Z_5$, and
$$
W(T)=\sum_{i=0}^4 T^i\prod_{j=1}^i(1-d\zeta^j)^{-1}.
$$
Then $d W(\zeta T)=(1-T)W(T)$ modulo $T^5-w$, by multiplying coefficients and using $1-d^5=w$. Telescoping shows the first Kummer product $\prod_i(1-c\zeta^i)^i$ agrees modulo fifth powers over the field fixing $J$ with $1/\prod_i W(c\zeta^i)$. In this norm, a term of total index $k$ has valuation $k(2/5-1/4)$. Only multiples of five remain by rotation. At index five the sole constant tuple is all ones and contributes $w/(1-d\zeta)^5$ of valuation $3/4$. All other tuples at this index gain a factor five by rotation. Thus the norm's first nonconstant digit in the uniformizer $\zeta-1$ has order 3. A fifth power congruent to 1 cannot have this order by binomial expansion.

This digit survives passage to the field fixing $J$. As in the [norm audit](../020/commutator-review.md), the tame character on digit 3 is $a\mapsto a^3$. The kernel of restriction of fifth-power classes to that field has only types $1,a$: the Galois group over $\mathbf Q_5(\zeta)$ is an extension of the cyclotomic pro-5 group by the subgroup of radical translations, with tame actions trivial and $a$, respectively. Restrict characters with values in $\mu_5$ first to translations and then consider those factoring through the cyclotomic quotient. This gives exactly the two possible types, and tame order four permits projection to each type. Hence there exists $s\in J$ with $J_s(P_2)$ a unit. At all even $l\ge4$ the same norm estimate gives nonconstant terms of valuation at least $l-5/4>5/4$, so the norm has a fifth root by logarithm and exponential. The AP34 tail permits reduction of the sum. We obtain $J_s(Q)$ a unit. The value $J_s(\eta)$ is integral since its nonconstant positive rows on $J$ have coefficients $63/64$ on the even sum, and its other terms give zero in this coordinate.

On $(\eta,\xi,Q)$ the three integral-on-lattices functionals $(N,D,J_s)$ therefore have evaluation matrix modulo 5 of the form
$$
\begin{pmatrix}
1&0&0\\
0&*&0\\
*&*&*
\end{pmatrix}
$$
with unit diagonal. Indeed $N(\xi)=N(Q)=0$, $D(\xi)$ is a unit and every positive row in $Q$ has top unit logarithm of order at least two. The change from these columns to $(\eta,v,\xi_a)$ has determinant a unit since $v=215\xi_a+96\xi$. Inverting the evaluation matrix over $\mathbf Z_5$ gives an integral functional killing $\eta,v$ and taking $\xi_a$ to 96. Thus it gives value 1 on the actual unit-coordinate line $\bar z=\xi_a/96\bmod(\eta,v)$. The rational indexed columns need not all have been chosen as integral cocycles for this argument. The three functionals themselves are integral on the entire pure local lattice.

## The upper bound in the mixed lattice

The element $Z_a$ has an integral local representative. The positive terms above are integral local moments by AP34, with the signed doubling identity proved over the local field. For the remaining factor, $\widetilde c_5(-1)$ is divisible by five in local integral cohomology. Its reduction over $\mathbf Q_5(\zeta_5)$ is the Kummer unit $\prod_{i=1}^4(1+\zeta_5^i)=1$ since the weights $(4i)^4$ are one modulo five for $i\ne0$, and zero at zero. Restriction is injective on mod-five degree-one classes here by corestriction of index four. The integral coefficient exact sequence gives divisibility. This argument is local and does not divide a global class or a support cochain. Since 96 is a unit, $Z_a/96$ maps to an integral representative of $\bar z$ in the mixed image.

By CB98 local duality the integral functional constructed above is represented by an integral pure dual class. Its cups with the two cleared AP70 marks vanish, so the local dual exact sequence lifts it to the actual mixed dual. Its evaluation is a unit and the mixed vector is integral, proving $t_5=0$. By the compact-support triangle its local boundary gives an actual degree-two compact-support class evaluating to one on $\bar z$, up to the chosen boundary sign. Thus the primitive three-row evaluation of valuation nine is reproducible on this line with index $5^9$ relative to the full original boundary ideal. The extra two endpoint components were not used as localizations of three global lifts.

## Exact limit of the comparison

The three-row tuple and the root-only detector are different local duals. Equality after restriction to the indexed quotient does not make the tuple a cocycle of the original AP70 dual, let alone a global degree-one lift. A direct comparison would have to transport the two extra endpoint terms to the original support diagram and cancel the two nonzero root cup classes with specified homotopies. FL19 bottom matching supplies no such cancellation. CB98 gives the compact-support boundary via local Tate duality without providing a supported FW–Nygaard comparison or an independent real norm. No global degree estimate follows here.

A rational and modular check verified the scalars $3/2,-31/40$ and the doubling weights for $M=5,25,125$ through $2M$ row indices. The rest is the algebraic argument above.
