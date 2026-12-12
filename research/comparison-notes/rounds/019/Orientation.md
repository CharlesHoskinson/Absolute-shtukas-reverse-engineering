# The first relative residue of the ambient graph transfer

**Result.** In the ordinary relative Hodge calculation the graph has a simple-pole image. Its numerator is the derivative of the **strict** equation multiplied by the coefficient-extraction adjoint of the coordinate change. Lifting this image through the raw logarithmic residue costs the full conductor for the entire strict row integrally. At precision $p^n=M$ the relative principal-part map is zero. A different, absolute two-form test detects the mixed AP176 class on a specialized strict row, but its ordinary Hodge Gysin there is zero as well.

## Scope and conventions

Use the positive point normalization of [AP125–126](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/d7b5a1c8e77d223c73793afb0aead2520bb31c1f/research/additive-period-geometry/69-absolute-cartier-residue-and-base-transfer.md), the monic graph normalization of [AP164–166](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/d7b5a1c8e77d223c73793afb0aead2520bb31c1f/research/additive-period-geometry/100-finite-power-row-gauge-transfer.md) and the ordinary open-support construction of [AP177 §§1–3](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/d7b5a1c8e77d223c73793afb0aead2520bb31c1f/research/additive-period-geometry/110-ambient-blowup-supported-row-transfer.md). These results supply the orientation and raw endpoint comparisons on their stated tests. The calculation below is on the scalar first **relative cotangent grade**, suppressing the common twist and Thom shift. It uses the relative one-form projection from the absolute or fixed-perfectoid calculation, so terms from the base differentials do not enter. We compute ordinary coherent principal parts. We do not assume an equivalence of the log and open fibers, or a filtered realization for arbitrary supported gauge coefficients.

Work before adjoining the second unit root, over the root DVR $B$, $r^M=p$, $M=p^n$, $b=r^v$, $v>0$, with $a$ a unit. Write
$$
g=Z^M-b^M a,\quad f=V^M-a,\quad
C=B[Z]/g,\quad D=B[V]/f,\quad Z=bV.
$$
The raw coordinate line is smooth over $B$. The first ordinary open-support group on this chart is
$$
H^1_{(g)}(\Omega^1)=B[Z,1/g]dZ\,/\, B[Z]dZ.
$$
In the localized cochain model the supported class has zero restriction to the open, with a specified principal part recording its trivialization there. Use the sign for which the point $Z=0$ has class $dZ/Z$ and integral one. Write $[N]$ for $N(Z)dZ/g$ in this group. Simple poles are exactly the $g$-annihilated classes and are identified with $C$ by the numerator. The same statements hold at each finite coefficient precision by monic division. For completion, expand uniquely in $Z^i g^j$ with $0\le i<M$, using Laurent powers of $g$ on the open. Modulo regular terms only negative powers remain. The completed module allows tails tending to zero, and its $g$-kernel is still the simple-pole module.

## Graph and orientation

For a principal Cartier equation $u$ the ordinary-to-log relation on forms is $du=u\,d\log u$. The log quotient records the coefficient of $d\log u$ modulo $u$. Its restriction to the open sends this generator to $du/u$. This is the degree-one calculation in AP125 in the positive orientation. Equivalently the positive divisor line, trivialized off its divisor, has this logarithmic transition derivative, with the point fixing the sign. On the raw line the resulting map into the open-support group is
$$
J:C\longrightarrow H^1_{(g)}(\Omega^1),\qquad x\longmapsto[g'x]=[MZ^{M-1}x].
$$
Using $[x]$ instead would substitute the dualizing residue frame for the logarithmic generator.

In the graph chart with coordinates $Z,V$ the incidence equation is $H=Z-bV$. The strict divisor is in this chart in its entirety. In the relative two-form grade, putting the graph factor first gives
$$
\frac{dH}{H}\wedge\frac{df}{f}
=\frac{M V^{M-1}\,dZ\wedge dV}{(Z-bV)(V^M-a)}.
$$
The order of the factors is fixed by integrating the positive graph section with value one. In the Čech calculation over $g\ne0$, $H$ is a unit along $f=0$ because
$$
H\sum_{j=0}^{M-1} Z^{M-1-j} b^j V^j = g-b^M f .
$$
Thus the vertical residue at $f=0$ of the displayed expression weighted by $y(V)$ is computed by replacing $1/H$ modulo $f$ by the sum divided by $g$. This is the transgression to the open: use the two opens $f\ne0,H\ne0$ there, which cover since $g$ is invertible. In the double fraction the identity $1/(Hf)=\sum_j Z^{M-1-j} b^j V^j/(g f)+b^M/(g H)$ separates the pole at $f$ from the pole at $H$. The first term gives the vertical residue at the strict divisor. For a monic degree-$M$ equation, integration of $P(V)dV/f$ around that divisor is the coefficient of $V^{M-1}$ in the remainder of $P$ modulo $f$. Indeed polynomial division discards regular terms and the $V^{-1}$ coefficient at infinity of the remaining fraction gives exactly that coefficient. The strict locus avoids vertical infinity.

Consequently the graph image $\Phi:D\to H^1_{(g)}(\Omega^1)$ has formulas
$$
\Phi(1)=[MZ^{M-1}],\qquad
\Phi(V^i)=[M a b^{M-i} Z^{i-1}]\quad(1\le i<M).
$$
Equivalently its numerator is $h(f' y)$, where $h(V^i)=b^{M-1-i}Z^i$ is [AKS36's adjoint](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a8adec04d058dcc97df31891845b288eeced5bef/research/grh-comparison/100-conductor-marked-descent-and-weighted-transfer.md). In particular $h$ alone is not the numerator of the Gysin on functions.

There is a second uniqueness check that avoids any ambiguity of local Čech signs. The ordinary relative grade is linear over $B[Z]$, so $g$ kills its image. Integration of the simple pole after multiplying by $Z^j$ must give the monic trace of $b^j V^j y$ by AP177's total normalization and the projection formula. On functions this trace is $M$ times the constant coefficient. Indeed the graph trace on 1 is $M$ by the projective hyperplane calculation. Unit changes by $M$th roots of unity leave it invariant. After a finite free extension adjoining a primitive root, every power $V^i$ for $0<i<M$ has nontrivial character, so its trace vanishes by torsion-freeness. Descend and then reduce. The simple-pole pairing extracts $[Z^{M-1}]$ from the remainder modulo $g$. Its matrix on the powers is antidiagonal with entries one. These $M$ moments therefore determine the numerator, and the displayed formulas give exactly those moments. This also explains why comparing only the scalar value of the integral, without projection against all raw powers, loses information.

## What a logarithmic lift must pay

Integrally $J$ is injective since $M$ and $Z$ are regular in $C$. Inverting $b$ identifies the unique candidate for lifting $\Phi(\sum y_i V^i)$ with $\sum y_i b^{-i} Z^i$. Thus a lift exists precisely when $y_i\in b^i B$ for every $i$. The full scalar requirement is $b^{M-1}$. The element 1 lifts unscaled. This tests the ordinary relative graded image of the graph itself, beyond a demand for an abstract inverse.

At finite precision $p^N$ put $T=MN$. For $1\le i<M$ the exact coefficient equation in $B/(r^T)$ is
$$
M a b^M x_i=M a b^{M-i} y_i.
$$
The constant component always lifts. Solvability amounts to
$$
\operatorname{ord}_r(y_i)\ge
\max(0,\min(vi,\ T-Mn-v(M-i))).
$$
The maximum required for all inputs occurs at $i=M-1$ and is $\max(0,\min(v(M-1),M(N-n)-v))$. In particular $N\le n$ kills the entire graph numerator already, while $N\ge n+v$ recovers the full conductor. This concerns the existence of lifts after reduction. It does not permit division by $M$ in a torsion module or imply that such lifts are compatible along a tower.

## The mixed class and a specialization that loses its detector

[AP176 §§1–2](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/d7b5a1c8e77d223c73793afb0aead2520bb31c1f/research/additive-period-geometry/109-ordinary-weighted-cup-overlap-obstruction.md) uses the **absolute** filtered Hodge image of an integral Bockstein, on the ordinary overlap before the second root is adjoined. Its $dX\wedge dY$ survives precisely because the base root varies in the absolute differential. It is not a scalar coefficient $y_i$ of the relative test above.

One can see the loss of this detector directly. At the positive root channel in AP176, specialize the marked point, pass to characteristic five and choose the indicated coefficient splitting roots $T_i=4$. Keep the whole first-root test row
$$
B_0=\mathbf F_5[r]/r^M,\qquad
D_0=B_0[V]/(V^M-3),\qquad M=5,25.
$$
The split bottom unit of the row is $V^4/T_i^2$ by AP166, with top 2. The first-bottom monomial of the fourth symmetric power therefore supplies $(V^4/T_i^2)^{32}$, up to inversion. Its ratio on the two projections is $g_{12}^{128}$ as in AP176. The ordinary absolute two-form of its Bockstein cup with the unchanged unit is, up to sign,
$$
128\,d\log V\wedge d\log(1-rV)
=\frac{128}{1-rV}\,dr\wedge dV.
$$
This is nonzero on $D_0$: both defining relations have zero differential, so $dr,dV$ freely generate the ordinary differentials over $D_0$. Taking the overlap difference and using $V_1=3$, $V_2=3(1+X)$, $r=Y$ gives the AP176 coefficient $-384$ on $dX\wedge dY$.

On the strict ambient chart that two-form extends near the divisor by the very same expression. Its ordinary differential-form Cartier Gysin is the product with $df/f$, where $f=V^M-3$. Here $df=0$ in characteristic five, so this ordinary principal-part detector is zero before the graph integration. Equivalently the projection formula for the ordinary form sends this extendible class to the product with the zero first ordinary divisor form. This calculation only concerns ordinary differential forms after specialization. It proves neither that the integral Bockstein is killed by pushforward nor that the syntomic weighted class descends. A filtered derived class can retain information lost in this projection. AP176's obstruction to raw ordinary row descent and AP177's construction of an ambient supported transfer are consistent.

**Check.** A exact integer calculation verified the moment identities for all $0\le i,j<M$, $M=5,25$, $v=1,2,5$, $a=3,-3$, using $b=2^v$ as a polynomial evaluation. All 3900 equalities held. This checks the monic remainders, not the geometric comparison hypotheses.
