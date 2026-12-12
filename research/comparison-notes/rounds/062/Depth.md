# Transporting a unit depth through a fifth root

Local deduction pending review. We use the fields and compatible radicals of [IR40 §2](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a25cb8e38f22be3390e948625abf2640f8cf6a3b/research/independent/42-strict-traces.md). Write F for a totally ramified finite extension of Q₅ containing ζ₅. Normalize v on F to integer values, e=v(5), B=5e/4. Let U_m denote the units 1+x with v(x)≥m. For a representative with v(x)=m strictly between zero and B and 5∤m, call c=B−m its gap. This depth is optimal in its class modulo fifth powers. A fifth power with residue one has a fifth root with residue one. The binomial expansion of (1+t)⁵ gives depth divisible by five whenever that depth is below B. Products at distinct optimal depths take the smallest depth, also after nonzero powers modulo five.

## Elementary transition

Adjoin a fifth root of a unit of optimal depth s with gap b=B−s. In the new field E put t equal to the root minus one. Its valuation on the F scale is s/5 by the binomial expansion, proving total ramification of degree five. Write v_E=5v. For a uniformizer π of F and a unit D of F,

    t⁵ = π^s D (1+δ),       v_E(δ)=5e+s−5s=4b.

Indeed π^s D is the radicand minus one, and the error before division leads with −5t. For another unit 1+x of optimal depth m and gap c different from b, its new gap is

    c                    if c<b,
    5c−4b                if c>b.                                      (1)

To prove this, for every j≥m choose 0≤a<5 and an integer h with as+5h=j. The element t^a π^h has E-depth j. Its fifth power is π^j D^a (1+δ)^a. Choose digits u_j in {0,1,2,3,4} successively so that x is the convergent sum of u_j⁵ π^j D^a using the corresponding a at each j. This works because the residue field is F₅. Put y equal to the sum of the corresponding u_j t^a π^h. Its depth is m. In y⁵−x the individual power errors start at 5m+4b, attained uniquely by j=m since a there is nonzero. Mixed terms have depth at least 5e+5m, strictly above 5e+m. In (1+y)⁵−1−x the binomial term 5y has depth 5e+m and the higher mixed terms are deeper. Thus the quotient (1+x)/(1+y)⁵ has exact depth min(5m+4b,5e+m), prime to five and below 5B. This proves (1). No equality case is used.

If the adjoining radicand has valuation prime to five, use its root for t and the same construction with δ=0. Every unit gap is preserved. Conversely a radicand of valuation prime to five becomes a unit class of depth 4b after a unit extension of gap b. Apply the same digit expansion directly to that radicand starting at its valuation m, and divide by y⁵. The leading relative error 4b is below 5e and prime to five. Signed valuations work by the same Laurent expansion.

## Starting values

Use r_j=5^(1/5^j), H_j=6^(1/5^j), ζ_j a primitive 5^j root, and L_j=Q₅(ζ_j,r_j,H_j). Over F=Q₅(ζ₁), B=5, the radicands 6 and ζ₁ have gaps 1 and 4. The radicand 5 has valuation four. Over F(r₁) the gaps 1 and 4 persist. Over L₁ the ζ₁ gap becomes 16 and r₁, previously of valuation four in F(r₁), has depth 4 and gap 121.

To compute the H₁ gap, first work over F(H₁), with s=H₁−1 of depth four. Here 5/s⁵ has depth as a principal unit equal to four, since

    s⁵/5=1−s−2s²−2s³−s⁴.

The product H₁ s⁵/5 starts with 1−3s², so has depth eight and gap 17. Adjoining r₁ is the unit extension for 5/s⁵ of gap 21. It preserves gap 17, and H₁ s⁵/5 then represents H₁ modulo fifth powers. Thus the three kernel generators r₁,H₁,ζ₁ in [IR40](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a25cb8e38f22be3390e948625abf2640f8cf6a3b/research/independent/42-strict-traces.md) have distinct gaps 121,17,16 in L₁.

For d=1 or 2 let x⁵=5^d u with u a rational unit. Over F(x) the strict j=1 Kummer product A₁(x) has depth 4d+15 by [the coefficient calculation](../061/Rank.md). Its gap is 6 or 2. The extension to L₁ adjoins H₁, since 5^d u and 6 span the two rational radical directions and d is prime to five. The gap of 6 over F(x) is still one. Formula (1) gives **26 for d=1 and 6 for d=2** over L₁. Thus the two strict directions remain independent there. They remain independent even in the completed tower of IR40 (1) based at n=1, since no product with gap 26 or 6 belongs to the span of the three kernel generators, and IR40 excludes further losses for surviving units.
