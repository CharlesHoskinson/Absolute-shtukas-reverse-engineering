# What the December papers cover in Alpöge’s 41 statement files

**Scope at 12 December 2026.** This is a comparison of mathematical statements and consequences, conditional on the cited posted results. It is not a certification of the papers or a machine proof of the Lean files. The [archive](https://alpo.ge/statements_only.tar.gz) contains statements ending in *sorry*. SHA-256 is `8320c39d8c43ba74d4ba5d3b2e3bb87a6340764d1c2e5d923d3f99f848636796`. The source pin is the [12 December release](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/history.md#december-12-2026). See the [earlier audit by section](../CP-IR51-december-audit.md) for proof dependencies and qualifications.

**Bottom line.** Dedekind ERH matches after the standard completion at $s=1$. There is also a full **derived** mathematical implication for the recurrence sign file in [IR59](../../research/independent/61-recurrences.md). Several celebrated named conjectures occur in longer conjunctions with significantly stronger specifications. A computable function does not by itself satisfy a given tower or Ackermann bound. An exceptional set for each degree does not give one for unbounded degree.

## What is actually supplied

* **V** is [Vojta, Theorems A–C and the three-mark corollary](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Vojtas-conjecture-and-strong-Bombieri-Lang-December-11-2026/build/main.tex#L245-L460). A computes a proper locus and constant after a degree bound and finite data have been specified. B bounds heights on the geometric open. C gives finiteness there over finitely generated fields and rings. The latter two do not provide an algorithm for the geometric exceptional locus. The **bounded-degree** part of the qualitative Lean target allows one to fix standard heights and omissions first, add the supports, then change representatives and omissions by a bounded cost. Extending the point field can only increase the sum of count and different by [IR47](../../research/independent/49-logarithmic-lines.md).
* **W** is [abc, Theorems A–D](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/The-abc-conjecture-December-11-2026/build/main.tex#L116-L289). A uses six exponentials. Its effective part depends on V. B and C give uniform bounds for moving binary forms and marked smooth curves under bounds on the degree of the field and the indicated geometric complexities. D counts exceptional ranges, with no bound on their largest index from that count alone.
* **Z** is [Zilber–Pink, Theorems 1.1 and 1.2](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Effective-Zilber-Pink-for-mixed-Shimura-varieties-December-11-2026/build/main.tex#L230-L248). It bounds the sum of degrees recursively for fixed ambient variety and embedding, and lists optima at congruence level for the specified algebraic inputs.
* **R** is [Dedekind ERH and its corollary](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/The-extended-Riemann-hypothesis-for-Dedekind-zeta-functions-December-11-2026/build/main.tex#L85-L123). It locates possible poles of Artin functions in the strip, explicitly leaving critical-line poles possible.
* **M** is [the Mumford–Tate theorem for abelian varieties](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/The-Mumford-Tate-conjecture-for-abelian-varieties-December-11-2026/paper.pdf). Its connected algebraic monodromy conclusion is over $\mathbf Q_\ell$ for each variety and prime. The mod-$p$ index and uniform thresholds in the arithmetic targets require further arguments. The Schanuel, $p$-adic Schanuel, regulator and period papers provide no such numerical thresholds in their main statements.

“Partial” includes an identified weaker conclusion. “Gap” means that no deduction of the substantive requested bound has been established here. It is **not** a logical independence claim. “Derived” indicates an additional argument in this experiment. File names omit the common extension *.lean*. The numbers locate the main definitions or conjunctions.

## Degrees, diophantine approximation and recurrence sequences

| File | Relation | Scope and remaining difference |
|---|---|---|
| AbcInequalityRationals | Partial | W gives a computable least multiplier and an explicit upper bound of height six in the tower convention. Line 40 requires height three with top $12n+90$. |
| AbcInequalityFields | Partial | V gives the shape of lines 45–48 with a computable $C(d,\epsilon)$. Lines 57, 68 and 76 require specific numerical constants and an additional all-degree formula. |
| AbcInequalityRelative | Gap | A fixed relative degree over a base of unbounded degree in lines 25–36 is different from fixing absolute degree. Lines 54–57 also separate the coefficient of $\delta_F$ from the polylogarithmic remainder. See [the numerical comparisons](../CP-IR51/abc/lean.md). |
| VojtaConjecture | Partial | V supplies lines 350–354 in the usual height interpretation. Lines 355–359 require a common locus and $C(1+\delta_F)\log^B(2d)$ over **all** fields. Lines 334–345 prescribe equations, moduli and numerical functions too. |
| EffectiveRoth | Partial | The exponent with a computable threshold for each polynomial follows from V on a marked line. W gives uniform linear dependence on the log coefficient size for fixed degree and tolerance, as below. The threshold in lines 12–20 is stronger. |
| EffectiveRidout | Partial | The moving binary form deduction below allows the prime set to vary at cost $\sum_{p\in S}\log p$. It does not evaluate the function in line 44. |
| EffectiveSubspace | Partial | V on the resolved hyperplane arrangement gives a computable exceptional **algebraic set** for fixed frames and places, as below. Line 61 demands a short linear equation with specified height, and line 50 an explicit threshold uniform in the frames and places. |
| SkolemProblem | Derived, partial | [IR59 §§3–7](../../research/independent/61-recurrences.md) gives computable zero sets, decidability and simple positivity, including the stated period with some computable onset. The functions displayed in the file are computable. The asserted numerical bounds on existence, onset and signs remain. |
| SkolemPositivity | Derived | [IR59 §§4–7](../../research/independent/61-recurrences.md) covers the strict sign threshold, stable, oscillating and tame classes, simple dominant part, order at most five and simple recurrences. It includes the count-six cutoff $7$. The proof uses the algorithm of V, not just its qualitative inequality. |

## Varieties, curves and heights

| File | Relation | Scope and remaining difference |
|---|---|---|
| BombieriLangConjecture | Partial | V gives ordinary nondensity and strong finiteness for the geometric open, including its integral-point version. The additional equation bounds, arbitrary valuation formulation and analytic hyperbolicity clause in lines 174–224 are not all supplied. In particular analytic hyperbolicity requires a bridge to the hypotheses of V. |
| BombieriLangHeights | Partial | V gives a height bound for fixed log general type data and fixed degree on the geometric open. The input-size functions, divisorial identifications and the general algorithm under the analytic hyperbolicity promise in lines 402–424 are extra. |
| BombieriLangHypersurface | Partial | For fixed geometry and degree and discriminant bounds one can obtain one hypersurface by the argument below. Lines 124–190 include specified coefficient and degree bounds and additional uniform presentations. |
| UniformBombieriLang | Gap | Lines 86–99 ask for bounded complexity covers and counts uniform in the data, including fields over purely transcendental bases. V states finiteness for each finitely generated extension separately. |
| EffectiveFaltings | Partial | For a fixed subvariety of an abelian variety the classical stabilizer criterion identifies its non-general-type locus with the union of positive-dimensional cosets. V gives finiteness off it. The required heights in terms of **varying** equations and addition laws and the bound in lines 95–120 are extra. |
| EffectiveFaltingsCosets | Partial | The same fixed-data implication holds. Lines 397–429 add explicit bounds for lists, equations cutting out the subgroup and translate, and iterated numerical functions. |
| EffectiveMordell | Partial | V gives computable bounds for each fixed curve, by resolving and bounding the finite exceptional points. W gives a linear height bound for smooth bounded presentations. A uniform reduction of singular models with the numerical constants in this file requires more. |
| MordellPlaneCurves | Partial | The same fixed-curve argument applies, including the finite singular locus. The two displayed coefficients in lines 57–65 are not estimates supplied by W. |
| EffectiveMordellSharp | Partial | Smooth plane and superelliptic cases have uniform estimates of the indicated shape for fixed geometric and field degree bounds by W, see below. Lines 100–121 also require Mordell and Siegel over all fields with a very specific additive field term. |
| SharpMordellConjecture | Gap | W controls points in a projective embedding and V controls a fixed log pair. Lines 742–783 use heights on varying pointed curves, the $\psi$-class, a sharp conductor coefficient, explicit comparisons of several metrics and additional identities. |
| UniformMordellCount | Partial | Qualitative uniformity in genus and field degree follows from weak Lang with the classical fibered-power theorem and its degree-uniform extension by Pacelli. This uses a further theorem. The iterated function in line 19 is extra. |
| UniformMordellCountSharp | Partial | The same qualitative count applies. Lines 101–114 add a small-model assertion for curves with many points and prescribe an Ackermann bound. |
| EffectiveShafarevich | Gap | A bound on points of a given curve does not directly bound a plane presentation of the curve from its good reduction set. Lines 93–100 specify degree $8g-8$ and a conductor-dependent height. |
| ShafarevichVarieties | Gap | The given conductor bounds for hypersurfaces and the effective classification of higher-dimensional good-reduction families up to birational equivalence or isomorphism require a moduli argument absent from the quoted theorems. |
| BogomolovMiyaokaYau | Gap | Lines 280–329 require several precise bounds on determinant and node degrees with local coefficients, a computable function and model identities. The letter “determinant” in V refers to a different construction. |
| SzpiroConjecture | Partial | Bounded-degree abc with computable constants implies the slope $6+\epsilon$ with computable constants as below. The prescribed field and rational constants remain. |
| SzpiroConjectureSharp | Partial | The same argument controls the minimal discriminant, $j$ and the displayed naive height. The specific constants and the joint area and Tamagawa estimates in lines 237–250 need further comparison. |
| HeightConjecture | Gap | The stable and relative Faltings height estimates with their slopes, sharpness, comparison to semiabelian models and families do not follow just by applying the height bound of W to points. |
| LangSilvermanConjecture | Gap | The uniform lower bound for generating points, regulator comparisons and gap estimate in lines 352–377 are distinct from upper bounds off special subvarieties. |
| TorsionConjecture | Gap | Lines 70–86 require polynomial dependence on field degree and include geometric torsion fixed over the specified CM field. M alone supplies no such orbit-size estimate. |
| SerreUniformityQuestion | Gap | Lines 47–109 require simultaneous mod-$p$ image bounds, including an absolute constant times the fourth power of the degree. M does not bound the first exceptional reduction across all curves. |

## L-functions, counting, special subvarieties and polynomials

| File | Relation | Scope and remaining difference |
|---|---|---|
| ExtendedRiemannHypothesis | Match | Use $Z(s)=(s-1)\zeta_F(s)$ with removable value the nonzero residue at 1. R treats the open strip. Classical nonvanishing on $\Re s=1$ and the Euler product on $\Re s>1$ give the rest of lines 8–12. |
| ArtinHolomorphy | Gap | Holomorphy for every nontrivial irreducible representation in lines 42–55 needs exclusion of poles on the line. R expressly leaves this open. |
| DedekindConjecture | Gap | Lines 10–22 require entireness of both a quotient and a compositum ratio. Locating the zeros gives no comparison of their multiplicities on the line. Both would follow from Artin holomorphy, as below. |
| ClassGroupsAndFields | Gap | The supplied ERH does not give the asserted subpower bounds for prescribed ramification, discriminant multiplicity and class group torsion or the full Malle-type counts with the specified towers. |
| ZilberPinkConjecture | Partial | Z gives qualitative finiteness of optima in the usual pure and mixed setting. To identify the Lean predicates one must still compare the domains, forms, levels and closures. A recursive degree bound for fixed ambient data does not fix the displayed Ackermann bounds on weights and components. |
| ZilberPinkHeights | Partial | Listing over algebraic inputs at a fixed congruence level gives effective output there. Lines 376–393 and the pure clauses ask also for specified models, height and equation bounds uniform in presentation and level. |
| FourTermEquation | Partial | [IR59 §8](../../research/independent/61-recurrences.md) gives a bound for sufficiently large exponents over each fixed field. Line 26 starts at 7 except for 8, and requires specific coefficient and discriminant dependence. |
| FueterPolyaConjecture | Partial | The rational injection for all sufficiently large odd exponents follows by IR59. The specified threshold, nonexistence of rational bijections and the integer classification are separate requirements. |
| FueterPolyaExplicit | Partial | IR59 gives a computable threshold. It does not show that the sixfold iterate at 421 in lines 11–17 suffices. |
| PolynomialValues | Gap | The image-density and sector-packing assertions in lines 19–54 are distinct from point finiteness on a fixed fiber. |
| ErdosSzemeredi | Gap | The near-maximal three-set and many-fold estimates in lines 43–61 concern arbitrary finite subsets of fields with an explicit size threshold. None of the cited main estimates gives this combinatorial bound. |

## Short deductions behind the table

### Roth and Ridout

Let $f$ be an irreducible degree $d\ge2$ integer polynomial over the rationals, with real root $\alpha$, and $M$ the sum of absolute coefficients. Use W, Theorem B on the squarefree form $XY f^{\rm hom}(X,Y)$ of degree $d+2$ over $\mathbf Q$. For coprime $x,y$, $x\ne0,\ y>0$, set $H=\max(|x|,y)$, $P_S=\prod_{p\in S}|xy|_p$. Reduction using primitive coefficients can only decrease the radical bound. Therefore

$$
\begin{aligned}
 (d-\eta)\log H
 &\le \log|xy f^{\rm hom}(x,y)|+\log P_S
                         +\sum_{p\in S}\log p+O_{d,\eta}(1+\log M)\\
 &\le d\log H+2\log y+\log(|x/y-\alpha|P_S)
                         +O_{d,\eta}(1+\log M+\sum_{p\in S}\log p).
\end{aligned}
$$

Indeed $|\alpha|\le M$ and factoring the specified root bounds the other factors by $H(1+M)$ each. If $|x|>2My$, the left side of the desired approximation test $|x/y-\alpha|P_S$ exceeds $1/(2y^2)$. Otherwise $\log H\le\log y+\log(2M)$. Taking $\eta=\epsilon/2$ gives the requested shape of threshold for $\log y$. For Roth, reduction of a nonprimitive approximant requires care because its unreduced denominator is being bounded. The displayed lower bound on the error at the reduced fraction is at least $e^{-C(1+\log M)}q^{-2-\eta}$ for reduced denominator $q$, hence at least $e^{-C(1+\log M)}y^{-2-\eta}$. The zero numerator is handled by the reciprocal root bound.

The O-constant in W, Theorem B is not specified numerically. A computable fixed-polynomial version follows from V with the same marked divisor and a height bound on its finite exceptional set. To let $S$ vary use the count at **all** primes in V and the displayed upper bound, which already allows the arbitrary set $S$.

### Fixed systems of linear forms

Let the projective space have dimension $r-1$. Take a log resolution $\pi$ of the union of the hyperplanes with reduced total transform $D$. Put $R=K_{X/\mathbf P^{r-1}}+D$. For every basis of $r$ forms the sum of its pulled-back hyperplanes is bounded above by $R$ as divisors. This follows by the same wedge calculation as [IR59 §4](../../research/independent/61-recurrences.md), since the basis gives a coordinate boundary. The divisor $R$ is effective and contains every component of $D$ with coefficient at least one. At the places of the fixed test set use the basis for that place. Away from the set a contact with $D$ consumes at most the local degree of $R$ up to fixed model errors. At the test places the basis proximities are at most the local degree of $R$ up to constants. Thus V for the big pullback of a hyperplane gives

$$
\sum_{v\in S} n_v\sum_i\log\frac{\|x\|_v}{|L_{v,i}(x)|_v}
                        \le (r+\eta)h(x)+O(1)
$$

outside an effective proper closed set, absorbing the places of bad model in the constant. This argument alone gives neither the stipulated linear exceptions nor their heights.

### Curves and a single hypersurface

For a fixed smooth curve of genus at least two take $D=0$ in V and choose the tolerance smaller than the ratio of the canonical degree to an ample degree. The difference is ample. Comparing it to an embedding height is effective, for instance by finding generators after subtracting one hyperplane from a sufficiently high multiple. Isolated exceptional points can be bounded by elimination. For a fixed singular plane model, lift nonsingular points and bound the singular locus directly. For a smooth plane curve of degree $N\ge4$, W, Theorem C gives the uniform coefficient $(2g-2)/N=N-3$ before the loss of $\eta$. For $s^N=f(t)$ with $m=\deg f$ as in *EffectiveMordellSharp*, use W, Theorem B on $f^{\rm hom}$, adding the point at infinity if $N\nmid m$. In the case $N\mid m$, outside coefficient primes a finite root contact has order divisible by $N$. Otherwise $m\equiv-1\bmod N$, so a pole of $t$ also has order divisible by $N$ outside these primes. With $r=m$ or $m+1$ respectively the count is at most $(r/N)h(t)+O_m(1+h_U(f))$. This follows by bounding the full contact with the form by $rh(t)+O_m(1+h_U(f))$. The discarded primes where coefficients fail integrality or the leading coefficient is not a unit have the same cost by the product formula. Since $r-r/N-2\ge1$ in the file, the desired positive height coefficient remains.

For a fixed positive-dimensional projective variety of general type, resolve it and use V off the exceptional locus, with a small tolerance compared with the big canonical divisor. Subtract an ample class from a multiple of that divisor and use its effective section off its zeros. If both degree and discriminant are bounded the surviving heights are bounded, so the remaining algebraic points are finite by Northcott. A hypersurface vanishing on them and the discarded closed subset, nonzero at the generic point, exists by taking homogeneous equations and products. Descent to rational coefficients for an integral variety over a number field can be performed by taking the finite union over conjugate varieties and their discarded subsets. Only proper closed subsets of each conjugate occur, so their dimensions stay below the dimension of the given variety. This does not give the degree and coefficient budgets in *BombieriLangHypersurface*.

### The slope in Szpiro

At a minimal integral model at $v$ put $a=v(c_4),\,b=v(c_6),\,t=v(1728\Delta)$, $g=\min(3a,2b,t)$. First suppose $c_4c_6\ne0$. Set $x=j/1728$. The relation $c_4^3-c_6^2=1728\Delta$ implies at most one of $u=3a-g,\ v'=2b-g,\ w=t-g$ is positive. Write $f_v=0,1,2$ for good, multiplicative and additive reduction. At primes above $p\ge5$,

$$
\mathbf 1_{u+v'+w>0}\le u/3+v'/2+f_v-g/6.                         \tag{S}
$$

For $g=0$ use the positive valuation or multiplicative reduction. For $g>0$ reduction is additive and $g\le11$ by minimality of the short model. The only cases needing a check have $g>6$ and a positive residual valuation. If $u>0$, then $g=8,10$ and $u\ge1,2$ respectively. If $v'>0$, then $g=9$ and $v'\ge1$. The case $w>0$ would require $6\mid g$. These give (S). Above 2 and 3 allow an absolute normalized error. Indeed $g<12+\max(3v(48),2v(864))$, since otherwise the short equation with coefficients $-c_4/48,-c_6/864$ could be rescaled to a smaller integral discriminant.

Let $G$ be the normalized sum of $g\log Nv$, $H=h(x)$ and $C$ the normalized tame conductor log. The normalized sums for $u,v'$ are bounded by $H,h(1-x)\le H+\log2$, respectively. Thus (S) gives

$$
N^{(1)}(x)\le 5H/6+C-G/6+O(1).
$$

The naive height in *SzpiroConjectureSharp* is $H+G+O(1)$, by the pole term $w$ and the bounded comparison at infinity. V's three-mark corollary at tolerance $\eta<1/5$ gives

$$
(1-5\eta)H+(1+\eta)G\le6(1+\eta)(C+\delta_F)+O_{d,\eta}(1).
$$

This gives slope $6+\epsilon$ for sufficiently small $\eta$, with a computable constant. If $j=0$ or $1728$, then $t=g$ is bounded as above and at bad primes away from 2 and 3 the reduction is additive, which gives the same conclusion directly.

### Why the two zeta quotients have a common missing input

In a common finite Galois closure write $V_H$ for the permutation representation on cosets of the subgroup $H$ fixing a field. For an inclusion of fields the smaller representation embeds in the larger. For two fields with fixing subgroups $H,J$, work in the functions on the group. Then $V_H+V_J\subset V_{H\cap J}$ and $V_H\cap V_J=V_{\langle H,J\rangle}$. Therefore

$$
[V_{H\cap J}]+[V_{\langle H,J\rangle}]-[V_H]-[V_J]
$$

is an honest representation with no invariants. Artin formalism identifies its $L$-function with the compositum ratio. The analogous quotient of nested permutation spaces gives the first ratio. This proves both implications from Artin holomorphy. R places their possible strip poles on the critical line but does not determine the signs of the orders there.

## What this says about absolute shtukas

Our proposed arithmetic object retains the marked lattice and its Frobenius maps, including the wild contribution to the different [IR56](../../research/independent/58-qwitt-trace.md). The [tensor-plane estimate](../../research/independent/60-residue-tensors.md) measures the lattice loss actually seen by a moving subspace. The posted obstruction uses ordinary Witt jets and adelic tensor comparison to pay the global cost. These are complementary operations. Using that obstruction for the global step gives a **conditional hybrid**. It does not construct an independent positive arithmetic comparison for the original supported two-mark fiber or the signed L-function trace.
