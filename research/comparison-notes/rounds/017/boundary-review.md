# Audit of the two power endpoints

**Verdict.** [Boundary.md](Boundary.md) holds for the prescribed root derivatives, all adjacent transitions from level zero, second-root equivariant actions on the normal variable and arbitrary algebra sections over the disk. The five tests can be applied directly to the coefficients of $G$ at both depths. There is an extension to every prime $p\ge5$ under the analogous power-endpoint hypotheses.

## Setup and transport

Write $w$ for coefficient order with $w(5)=1$, and use the rectangular basis throughout. By [Tower.md](Tower.md), $Dt=5^4G$ with positive normal degree, and equivariance puts $G$ in $W$-degree zero even when the section has no symmetry. The action determines $G$ only modulo 5. Both test moduli are therefore independent of representatives. From $\theta a/a=5l$ with $l\equiv1\pmod5$, the orders of $\lambda,\nu$ are $h+1-n,h+1-2n+5/M$. This gives the listed minimum scales $0,3$ and the stated values of $\lambda$. The [algebra threshold](../016/Result.md) gives $1,2$ on the two sides of order 5 for $M=5$, and $4,5$ on the two sides of order 25 for $M=25$.

A section produces the inverse map to the constant family fixing $t$ as in [Result.md](Result.md). The derivative on its strict generators is the given strict derivative by horizontality. Its value on $t$ must be $5^4 G(VR,z,t)$. Conversely one can specify the derivative by these data for a proposed inverse. It respects the truncated relations since $G$ has zero constant term in $t$. Checking the root equations and the derivative on the two root images then suffices. Arbitrary integral lifts of the displayed coefficients give derivations on the torsion-free truncation for the calculation. Changing a lift of $G$ adds order at least 5 to $Dt$. In the more sensitive $M=25$ calculation it contributes order at least 7 to $DR$ since $\partial_t R$ has order at least 2.

For any lifted section, put $R=R_0(1+X)$ and let $E$ be the normalized root of $Y^M(1-bV)/(1-bVR)$ as in (2) of Result.md. Round 16 correction gives $w(X),w(E-1)\ge 5-n$. Conversely for $X=5^{5-n}F$ of positive normal degree one has $(1+X)^M\equiv1\pmod{5^5}$, since each raising to the fifth power increases positive integer precision by at least one. The ratio of the new second power to the canonical one is
$$
1-\frac{bVR_0 X}{1-bVR_0}.
$$
Its change has order at least $5$ or $3+1/5$ respectively. In each case the order exceeds $n+1$ or equals it, so the binomial estimate gives an integral normalized exact root, hence $E=1$ is available. All root powers asserted in the torsion presentation follow.

## Projection with arbitrary section corrections

At $M=5,j=1$, use $R'_0/R_0=(1+5t)^{-1}$, where prime denotes $t$ differentiation. Divide $DR$ by $5^4 R_0$ and reduce modulo 5. The term $Dt\,\partial_t X$ drops out. Substituting $VR_0$ for $VR$ in $G$ costs order at least 4 before multiplying by $5^4$. The strict derivative preserves $W$-degree because $DW$ is $W$ times a degree-zero factor. Thus the projection gives exactly $(\theta+V\partial_V)F_0=-G(VR_0,z,t)$, where subscript zero denotes the $W$ projection. A solution in that degree alone gives $w(DR)\ge5$, enough for the second derivative equation since $b/M=1$.

At $M=25,j=4$ the delicate step is projection **after** clearing the denominator in (2). The transported action may contain other $W$ degrees. Nevertheless $w(Dt)\ge4$, $w(DE)\ge3$, and $w((DE)_0)\ge5$. For the last estimate the terms from base, variable in degree zero, and normal derivatives have orders at least $6,5,7$ respectively. The strict derivative on nonzero $W$ degrees cannot enter this projection. Multiplying by $E^{-1}-1$ costs an additional 3, and replacing $R$ by $R_0$ in the multiplier $V^{-1}-bR$ also costs at least 3. Consequently
$$
w\left(\big((V^{-1}-bR)DE/E\big)_0\right)\ge5.
$$
The other term after clearing is exactly $(b/M)DR$. By horizontality the cleared left side has order at least 5. Thus $w((DR)_0)\ge 5+2-1/5=34/5$. No projection of a product was treated as a product of projections.

Here $R_0\equiv1\pmod{25}$ by the coefficient bound. Divide $DR$ by $5^5R_0$. The term from $Dt\,\partial_t X$ now has order at least 2. In the term from $R'_0/R_0=25/(1+5^4t)$, replacing $G(VR,z,t)$ by $G(V,z,t)$ costs at least 2 before its remaining factor 5. This proves the stated equation
$$
(5\theta+lV\partial_V)F_0=-5G\pmod {r^{45}}.
$$
For a correction entirely in degree zero the same bound holds for all of $DR$, so (2) with $E=1$ proves sufficiency. At $M=5,j=2$ the two canonical derivative defects have orders at least $4+2-1=5$ and $4+2-2+1=5$. At $M=25,j=5$ no change of roots is needed. The tower transitions establish the claimed first horizontal level upon failure.

## Five tests and non-scalar examples

For $5\nmid i$ the operator $5\theta+i l$ is invertible modulo $r^{45}$ by factoring out the unit $i l$ on the left. The remaining perturbation has square of order at least 2 even if $l$ varies with $z$. For $i=5q$, division by 5 leaves modulus $r^{20}$ and $l$ reduces to 1. At $M=5$ the modulus is $5=r^5$. In either characteristic-five quotient,
$$
(1+z)^{q-1}(\theta+q)F=\partial_z((1+z)^q F).
$$
All coefficient equations except those of degree $5s+4$ divide by units, and those remaining have zero left coefficient. This argument works over rings with nilpotents.

At $M=5$ the coefficient of $V^i$ in $G(VR_0,z,t)$ is simply $R_0^i G_i$ since the chosen degree is below $M$. The multiplier is an invertible truncated series independent of $z$. Thus simultaneous vanishing in all normal degrees is equivalent to testing $G_i$ itself. This simplification would not justify replacing the transported action by $G(V,z,t)$ in the differential equation.

For every tested index $i$ corresponding to $q$, take $G=V^i(1+z)^{5-q}t$. The weighted coefficient is $(1+z)^4t$, so that test alone fails. In contrast $G=V^i(1+z)^{1-q}t$ passes because the weighted coefficient is constant in $z$. For $M=25$ any $G$ supported on indices prime to 5 passes. These examples separate all five tests.

## Scope beyond five and finite checks

The same argument works with $5$ replaced by a prime $p\ge5$ when $v=p$, $M=p,p^2$, $\theta a/a=pl$, $l\equiv1\pmod p$, and the same root and tower rules hold. The critical orders become $p,p^2$. The nonautomatic levels remain $1,4$. At the second depth $X,E-1$ have order at least $p-2$, and mixed errors have order at least $2(p-2)\ge p$. The required order of $(DR)_0$ is $p+2-1/p$. Dividing by $p^p R_0$ leaves modulus of order $2-1/p$, with the discarded normal derivative having order at least $p-3$. The $p$ resonant tests use modulus $r^{p^2-p}$ after division by $p$. At level 5 for $p>5$ the presentation need not be constant, but canonical derivative defects have orders at least $p-1+5-2$ and $p-1+5-4+1/p$, both sufficient. This extension uses the stated local assumptions only.

A in-memory calculation at $p=5,7,11$ checked the ranks of $\theta+q$ on truncations of lengths $p,2p,3p$ for every $0\le q<p$ and verified 2730 weighted vanishing conditions on its columns. It also checked the first binomial root coefficients and their derivatives up to the critical orders and the scalar power precision at both depths. The projection and order estimates above are algebraic.
