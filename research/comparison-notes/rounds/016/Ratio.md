# Order of the change in the second root

Work in the notation of [the normal order theorem](Result.md). Assume j<v and j−n≥ρ, so R₀ exists integrally. Before adjoining W, put

    D=(O[V]/(V^M−a))[t]/(p^v t,t^(k+1)),   U=(1−bVR₀)/(1−bV).

In D×/(D×)^M the order of U is p^s with

    s=max(0,ceil(2n−β+ρ−j)).

Indeed s≤n by the hypothesis. For 0≤e<n suppose Z^M=U^(p^e). Its constant coefficient is an Mth root of unity, so divide by that coefficient. Lift the positive coefficients to the torsion-free truncation. The multiplicative error lies in 1+p^v t, hence has an integral Mth root by v>n and the correction argument in Result.md. Over the rational truncation the unique solution with constant term one is U^(1/p^(n−e)). Conversely an integral such series reduces to a solution. The outer binomial test of Result.md now replaces δ by β+j−2n+e, since the binomial denominator contributes (n−e)l+v_p(l!) at index l. If δ+e is negative, degree one already fails. For k<p and δ+e≥0 all terms are integral. For k≥p the same first failing index argument applies. Thus e works exactly when δ+e≥ρ. Taking e=n always works.

In particular for p=5, n=2, v=5, j=4, the ratio is a 25th power through k=24. At k=25 its class has order five. Here ρ rises from 1/5 to 6/25 and the decisive coefficient has valuation 25/5−6=−1. For n=1, v=5, j=1 the first root itself fails at k=5. See exact calculations and [replay](check.py). The script compares rational coefficients, checks the two power identities after substituting B=2, and uses the specified weight β on the symbolic terms separately.

This concerns the ratio for the chosen R₀. [AKS40](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a8adec04d058dcc97df31891845b288eeced5bef/research/grh-comparison/109-ordinary-conductor-and-thick-exceptional-kummer.md) studies the original unweighted unit. Triviality of a ratio compares two classes and does not trivialize either one.
