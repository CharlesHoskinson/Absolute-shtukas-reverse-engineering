# Audit of the second-root ratio

**Verdict.** [Ratio.md](Ratio.md) has the correct normalization and exact order under its stated assumptions. The order is unchanged for any other first-root lift with constant term one in the same ring. There is also a direct test for the two individual classes in the main example.

## Normalization and integrality

Write $C=O[V]/(V^M-a)$, allowing the indicated base parameter, and $D=C[t]/(p^v t,t^{k+1})$. Use scalar divisibility in the free module $C$ with $v_p(p)=1$. Since $V$ is a unit and $1-bV$ has unit norm $1-b^M a$, the element $B=bV/(1-bV)$ is $r^v$ times a unit. In particular
$$
U=(1-bVR_0)/(1-bV)=1-B(R_0-1).
$$
This orientation is the unit required to multiply the constant second root by a correction. Inverting it would preserve the order. The ratio is defined before adjoining that root.

The assumptions give $v>j\ge n$. For $0\le e<n$, suppose $Z^M=U^{p^e}$ in $D$. Its constant term is a unit of $C$ with $M$th power one, hence can be removed even when $C$ is not a domain. Lift the normalized positive coefficients to $C[t]/t^{k+1}$, writing the lift as $Z'$. Use the canonical torsion-free lift of $U$. The correction input $U^{p^e}/(Z')^M$ belongs to $1+p^v t C[t]/t^{k+1}$. The $i$th binomial term of its $M$th root has order at least $i(v-n)-v_p(i!)\ge v-n$. Thus an integral exact solution exists, though it need not reduce to the original $Z$. After inverting $p$, successive coefficient equations have linear coefficient $M$, proving uniqueness with constant one. Conversely any integral exact solution reduces to a solution. This proves the claimed equivalence with integrality of $U^{1/p^{n-e}}$.

## First failure and exact order

Put $\Delta_e=\beta+j-2n+e$. The inner coefficient of degree $i$ has order $i(j-n)-v_p(i!)$. For $k<p$ this is at least $j-n$. For $k\ge p$ the hypothesis forces $j-n\ge1$, giving the same bound since $v_p(i!)\le i-1$. The coefficient at degree one realizes equality. For $e<n$ the $l$th outer binomial multiplier has order $-(n-e)l-v_p(l!)$. Thus its contributions have order at least $l\Delta_e-v_p(l!)$. At the first violating index $i$, the lower outer indices have integral coefficients and the index $i$ contributes exactly a scalar times a unit of negative order. Higher indices cannot enter. This excludes cancellation without assigning a multiplicative valuation to all of $C$.

The maximum of $v_p(i!)/i$ through $k$ is $\rho$ by the digit-sum proof of [Result.md](Result.md). The working exponents below $n$ are precisely those with $\Delta_e\ge\rho$. At $e=n$ the equation is automatic and $\Delta_n\ge\rho$ by the inner hypothesis. The quotient group is killed by $p^n$, so its element has exact order $p^{\max(0,\lceil2n-\beta+\rho-j\rceil)}$. The outer binomial denominator formula must only be used for $e<n$, as in the note.

## Robustness under normalized first-root choices

Suppose $R(0)=1$ and $R^M=1+p^jt$ in $D$. The same correction argument on this first equation gives $R-R_0\in p^{v-n}tD$ since the correction factor is one modulo $p^{v-n}t$. Put $U_R=1-B(R-1)$. If $\Delta_e<0$, its linear coefficient after taking the rational $p^{n-e}$th root still has order $\Delta_e$, since $j<v$ keeps the leading coefficient of $R-1$ unchanged in order. Use a lift of $R$ respecting this congruence. The correction equivalence proved above applies to any such unit. If $\Delta_e\ge0$, the quotient $U_R/U$ differs from one in order at least
$$
\beta+v-n=(n-e)+\Delta_e+(v-j)\ge (n-e)+1.
$$
It therefore has an integral $p^{n-e}$th root by the binomial estimate. In either case the membership test at $e<n$ is identical for the two ratios. This proves order invariance, without claiming equality of their classes.

## Relation to AKS40

[AKS40](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a8adec04d058dcc97df31891845b288eeced5bef/research/grh-comparison/109-ordinary-conductor-and-thick-exceptional-kummer.md) tests $1-bV$ on the ambient exceptional chart with $p^v=0$ and a free Laurent variable. Here $V^M=a$ and only the positive normal coefficients are killed by $p^v$. The imperfect-residue-field test in that result does not carry over verbatim. The two original units specialize at $t=0$ to $1-bV$, whereas the ratio specializes to one.

For $\beta<1$ the individual units each have exact order $M$ in the present quotient as well. On $C$ the relative derivation $\partial_V:C\to C/MC$ is well-defined since the derivative of the relation is zero modulo $M$. It kills $M$th powers. Yet
$$
\partial_V(1-bV)^{p^{n-1}}=-p^{n-1}b(1-bV)^{p^{n-1}-1}
$$
is nonzero modulo $M$ since $n-1+\beta<n$. Specializing $t=0$ proves the assertion for both units. In particular at $p=5,n=2,v=5,j=4$ they each have order 25 while the ratio changes from order 1 through degree 24 to order 5 at degree 25. This derivative argument makes no claim at $\beta=1$.

## Independent finite check

I used exact rational polynomials in a formal variable $B$, computing $Y$ from $U Y'=p^{e-n} U'Y$ with $Y(0)=1$. I weighted a term of $B$-degree $m$ by $m\beta$ and checked uniqueness of the least term at every first failure. The following lists the first failing degrees by $e=0,\ldots,n$, with a dash meaning no failure through the cutoff.

| $(p,n,v,j)$ | cutoff | first failures |
|---|---:|---|
| $(5,2,5,4)$ | 26 | 25, –, – |
| $(5,2,5,3)$ | 26 | 1, 25, – |
| $(5,3,6,4)$ | 26 | 1, 1, 5, – |
| $(3,3,9,5)$ | 10 | 1, 9, –, – |
| $(3,3,9,4)$ | 10 | 1, 1, 9, – |
| $(3,2,12,3)$ | 10 | 9, –, – |
| $(7,1,3,1)$ | 6 | 1, – |

All 114 prefix orders agreed. The capped calculation ran in memory. The existing replay checks the two power identities and the first failure at $e=0$. The independent test also covers intermediate exponents.
