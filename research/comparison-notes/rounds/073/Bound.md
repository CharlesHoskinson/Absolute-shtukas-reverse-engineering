# Two-factor trace bound and exact test

Local conditional deduction pending independent review. Use [Pair](Pair.md) and the [specialized joint chart](../069/Joint.md) with the 25th roots of five and six. For every common input class the two block traces are killed by five, vanish at higher contact and agree when u≡v modulo five. Consequently scalar weights c,e can attain the fivefold first marked line exactly when at least one of

    cu+ev,       (c+e)uv

is nonzero modulo five. Sufficiency follows from the two explicit classes. For necessity, if both vanish, the total weight at each nonzero residue vanishes by elementary linear algebra. The upper bound then gives zero. This addresses within-block unweighted sums at weight two only.

## Grouping the overlap by residue

Write x=W²⁵ and I=(d,F), F=H²⁵−6. Work modulo 25 with K=(I,J). Group the cochain as Σ W^s h_s(x) for 0≤s<25. Write the coefficient of the W difference g in the overlap as Σ W^(s−1) q_s(x) for 1≤s≤25. Then q_s belongs to K modulo K³. Indeed W is free in degrees 0 through 24 over the x ring and the equations depend only on x. Let P denote the divided map on K, acting also on x by x↦x⁵ in coefficients. Put P_s=P(q_s). The linear g equation through level two, as in [Joint](../069/Joint.md), gives modulo K³

    s h_s=q_s                                          (5 does not divide s),
    5k h_{5k}=q_{5k}−Σ_{j=0}^4 x^j P_{k+5j}           (1≤k≤4),
    0=q₂₅−Σ_{k=1}^5 x^(k−1) P_{5k}.

The last row uses W²⁴ as basis element. Ordinary x derivatives have factor 25. Choose lifts for P_s by writing q_s=d a+F b+J c and applying the three generator rules. All positive powers of x in those lifts have exponent at least five, including in P(J) from Pair. The equations are independent of this choice modulo K³, since P(K³) vanishes there. In particular

    P₅(0) ∈ 5I+I²,        P₁₀(0) ∈ (5,I),       P₆(0),P₇(0) ∈ (5,I).      (1)

Here and below membership is modulo 25. For P₁₀ use the coefficient of x in the last row modulo (5,I), where J=x². For P₆,P₇ use that same coefficient in the middle row with k=1,2.

For P₅ the constant of the last row is q₂₅(0) modulo I³ since J(0)=0 modulo 25. Apply [Two](../070/Two.md) to the constant coefficients at indices 1,5,25. Modulo five the low equations are unchanged since P(J) starts at W¹²⁵ there. In the precision-25 T calculation at W⁵, a J c term of q₁ can add 5V φ(∂T c(0)) to the divided derivative. Indeed the T overlap coefficient at W equals ∂T q₁ modulo K³ by the first row and differentiation preserves the truncation. After multiplication by T⁴ the T²⁴ coefficient in the quotient by I is zero modulo 25, since the only contributing exponents of c are positive multiples of five. Thus the lost-digit constraint is unchanged. This proves (1) using the T and H equations of Two. At index 25 the T and H equations here are needed only modulo five.

## Evaluating a whole residue

Use the weight of [Window](../067/Window.md), strict cutoff 7/2, x=y²⁵ of weight at least one and S_s=Σ ξ^(is) over 0≤i<25. In the trace one may replace S_{s+25l} by S_s for each term W^s x^l. For s=0 both sums die by geometric expansion as in [Signs](../070/Signs.md). For the others use the exact ratio for increasing a positive exponent s to s+25l,

    S_{s+25l}/S_s =
      ([s+25l]_{ξ²⁵}/[s]_{ξ²⁵}) ([s]_ξ/[s+25l]_ξ),

where [a]_z=1+…+z^(a−1). When s is prime to five the denominators are units. The change in the first bracket has weight at least one by ξ²⁵≡1 modulo d and 25 dividing the increment. The change in the second has weight at least 6/5 since [25]_ξ=S₁. With S_s of weight at least 6/5 this gives a difference of weight at least 11/5. For l=1 the coefficient of x in h_s lies in (5,I) by the first row. Thus even the first shifted term has weight above 7/2. For l≥2 no coefficient bound is needed.

For s=5k apply the same ratio with ξ⁵,k,5l instead. The first change has weight at least one, the second at least 3/4 by [5]_{ξ⁵}. Indeed its four non-leading terms in powers of ξ⁵−1 have coefficients divisible by five, and the residue of ξ⁵−1 has valuation 1/4. This even gives weight at least one. The weaker 3/4 suffices since S_{5k} has weight at least two. The same ratio gives weight at least 3/4 for φ(E_{k+5j})−φ(E_k) using S_{5s}=d φ(d) φ(E_s) and the integral geometric ratios before reduction.

## The surviving expression

Evaluate q_s(x)=d A_s in the prism. Thus φ(A_s)=P_s(x) up to (25,d³), by the divided comparison. For k=1,…,4 combine the terms k+5j and 5k. Multiply their sum by k, a unit. For s=k+5j the first row and the first division of [Sum](../069/Sum.md) give

    (k/s) d y^(5s) φ(E_s) P_s(x).

For j>0 replace k/s by one and φ(E_s) by φ(E_k). The error has weight at least 1+s/5+3/4. This suffices for s≥9. For s=6,7 use the additional one from (1). The j=0 term is unchanged. Combining with index 5k and replacing φ(d) by five gives

    d y^(5k) φ(E_k) q_{5k}(x) ~ x^k φ²(E_k) P_{5k}(x).

Errors in K³ evaluated into d³ die with the outside d. Since each positive power in P_{5k} has exponent at least five, replace it by P_{5k}(0). The entire trace therefore has a representative

    Σ_{k=1}^3 x^k φ²(E_k) P_{5k}(0)/k.

Every term has weight at least three by (1), so five kills it. For higher contact all terms have weight at least four. For two contact-one parameters congruent after dividing by five, x=(5−d)U and x′=(5−d)U′ have difference of weight at least two. Indeed θ(U−U′) is divisible by five, so U−U′ is in (5,d). The displayed representatives differ by weight at least four. This finishes the upper bound.
