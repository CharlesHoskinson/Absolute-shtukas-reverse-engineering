# Three coefficients for the trace modulo 25

Local deduction conditional on [Overlap](Overlap.md) and its comparison inputs. For n≥2, the unweighted scalar sum of **arbitrary weight-two syntomic classes** with coefficients modulo 25 on the contact-v monic chart of that note is zero over the test field for v≥3. At v=2 only the three coefficients h₁,h₅,h₆ of the last degree-five representative can contribute. This latter assertion is a formula, with no assertion that all choices of coefficients occur.

## Evaluating in a common prism

Use the perfectoid field L′ in IR40. It is the completion of an algebraic extension of the completed cyclotomic tower. Put V=O_{L′}^♭ and B=W(V). Evaluate the relative bases by T ↦ [π^♭] and Y ↦ y ξ^k for k=0,…,4, using Teichmüller lifts of compatible root sequences for a fifth root of 5^v u and for ζ₅ respectively. These sequences exist by the chosen tower. In particular ξ⁵ need not be one in B. The maps are δ-maps, commuting with the maps to O_{L′}. The image of d generates ker θ since it is distinguished, lies in that kernel and has reduction of valuation one. The perfect prism gives the relative twisted term B with N²=d²B and divided map d²b ↦ φ(b) in the pulled-back orientation. This is the empty-extra-equation case of the relative prism comparison in [AKN](https://arxiv.org/abs/2310.12770v2) and [the oriented description](https://arxiv.org/abs/2405.04329v1). The perfect base comparison identifies the resulting relative calculation with the absolute one on the test integers. Only the target uses this identification.

In B/25 write z=[z₀]+5[z₁] and put w(z)=min(ord z₀,1+ord z₁), ord(5)=1 on the untilt. The bound on a sum is the minimum and that on a product is the sum of lower bounds. Indeed the carry of two Teichmüller terms has valuation at least the smaller valuation by homogeneity of the Witt polynomial after taking a fifth root. Use w(d)≥1 and ord d₀=1. For w(z)≥3 the division z=d²b exists uniquely modulo 25, with w(b)≥w(z)−2. Explicitly

    b₀=z₀/d₀²,        b₁=(z₁−2d₀d₁b₀)/d₀².

The product has just one zeroth Teichmüller term, so there is no extra carry in this formula. Both quotients are integral under the stated bound. In the cokernel z is equivalent to φ(b), of weight at least min(5(w−2),1+5(w−3)). When w>7/2 this strictly increases and iterates to infinity. The resulting geometric series converges coordinatewise in the complete valuation ring V and solves the coboundary equation. The strict inequality is essential.

## The surviving expression

Set S_l=Σ_{k=0}^4 ξ^(kl). If 5 does not divide l then θ(S_l)=0, so S_l=d ρ_l. Moreover S₅−5 has weight at least two. Indeed ξ⁵−1 is in (d) and expansion of the geometric sum gives coefficients 10,10,5,1 in positive degrees.

Evaluate h_l at [π^♭] and write h_l=dG_l for l from one to four. By [Overlap](Overlap.md) the constant term dies. The l-th term for 1≤l≤4 is d²G_l y^l ρ_l, equivalent to φ(G_l y^l ρ_l). Its weight is at least vl since y is Teichmüller of valuation v/5. For l=1 there is an extra one because G₁ modulo five has valuation at least 1/5, so φ(G₁) has weight at least one. The term l=5 is equivalent to 5h₅ y⁵ by the estimate on S₅. Its weight is at least 1+v. For l≥6 prime to five use weight at least 1+vl/5. For multiples of five from ten onward even vl/5 suffices.

All these bounds exceed 7/2 for v≥3. For v=2 the surviving sum is represented by

    z = φ(G₁ y ρ₁) + 5h₅ y⁵ + h₆ y⁶ S₆.                         (1)

It has weight at least three. Divide by d² as above. The term [b₀⁵] of φ(b) dies since its weight is at least five. The resulting trace is the coefficient inclusion of the mod-five class represented by b₁⁵ in

    V / { d₀² t − t⁵ : t in V }.

Only b₁ through valuation 1/2 is needed since higher terms give weight strictly above 7/2 after fifth powering and multiplication by five. The quotient is additive. The expression depends on choices before taking its class. In particular use the Witt sum in (1), including carries. No assignment of independent arbitrary h_l to absolute classes follows.

## Scope

The contact bound descends to inputs from the smaller order by base change. For the pair Z^(2M)=a², a=5u, first use the quadratic map Y₀=Z² of [Contact](../061/Contact.md). Conversely pulling back a class on Y₀^M=a² doubles its generic sum, invertibly at 25. Thus the pair on its own has exactly the contact-two trace image. On a larger product restriction gives a necessary condition only. Every additional contact ≥3 contributes zero in this weight. Separate contact-two factors must still be included. The bottom tests at weights four and five are outside this argument.
