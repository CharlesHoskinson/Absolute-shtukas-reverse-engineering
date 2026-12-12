# Exact scalar criterion for at least three factors

Local conditional deduction on the specialized [joint chart](../069/Joint.md) at M=25. Take m≥3 distinct nonzero parameters a_i in 5Z₅. Use one weight-two class on the whole product and the same compatible roots, orientation and unweighted within-block sums as [Signs](../070/Signs.md). For fixed scalar block weights c_i in Z/25, define

    λ = Σ c_i (a_i/5)   in F₅.

The fivefold first marked line is attainable in this scalar projection exactly when λ is nonzero. If λ vanishes every such weighted trace vanishes. No assertion is made that the actual supported coefficient diagram supplies any chosen weights.

## Low equations for arbitrary parameters

Keep I=(d,F), notation as in [Joint](../069/Joint.md). Write J=W^(25m)−5b W^(25(m−1)) modulo 25. In δ(J) before reducing modulo 25, the terms of φ(J) other than its leading term have W-degree at least 125(m−2) modulo 125, since products of three parameters vanish. The terms of J⁵ other than its leading term are zero modulo 125 except possibly the single first correction at degree 125m−25. After subtraction and division by five the lower bound 125(m−2) holds. The denominator δ(d) introduces no W. Thus terms with a J factor in the divided image cannot feed the low equations. For the ordinary image the corresponding lower bound is 25(m−1) modulo 25, and 25m modulo five. These assertions can be read directly in the polynomial presentation modulo the fourth power of the ideal of equations and differences. The lower bounds concern W exponents before substituting for high powers. Coefficient extraction below the bounds respects the relations since discarded monomials either have those bounds or carry the requisite I power.

Consequently for j≤49 both equations in Joint (1) and the H equation of [Two](../070/Two.md) hold modulo (25,I³). At j=50 the g equation still holds since its exponent is 49. The T and H equations at 50 hold at least modulo five. This suffices for Two applied to k=1,2, since precision 25 in its lost-digit argument uses only k and 5k. Thus R₂₅,R₅₀ belong to 5I+I² modulo 25. We can use actual lifts in 5I+I² by five-flatness of the quotient by I.

## The boundary m=3

For m≥4 all equations through j=62 hold at precision 25. For m=3 and 51≤j≤62 the g equation holds modulo five, with R_j in I modulo five. Lift that coefficient to I. In the equation for j h_j this costs an additional error in 5 times the coefficient ring. Multiplication by y^j S_j kills that error by weight 2+j/25>7/2. For j prime to five this is the only use of the equation before the first division. For j=55,60 the error occurs in the second summand of the paired calculation **before** the second division and has the same bound. In particular no error of weight one is divided in isolation. The ordinary I³ errors are killed as in [Sum](../069/Sum.md).

## A common class controls every block

For higher contacts Sum now applies directly through index 31. For each contact-one parameter the argument of Signs leaves y_i²⁵ C R₂₅. In the test prism write R₂₅=d²V+5dL with the same V,L for all blocks. The d² part dies by division since φ(y_i²⁵) has weight five. With y_i²⁵=(5−d)U_i, the other part is

    −5d² U_i C L ~ −5 φ(U_i C L) ~ −5 (a_i/5) φ(L).

The last equality uses θ(U_i C)≡a_i/5 modulo five and the strict cutoff. Therefore the weighted sum is zero when λ=0. When λ≠0, [the explicit class](Hit.md) gives 5λ, spanning the required line after scaling by units. No generation assumption on the source is needed. For the opposite pair plus any additional higher contacts the test reduces to inequality of the two weights modulo five. The result does not classify products of two arbitrary factors, other weights, higher precision or either homotopy.

## Which weights pass?

On the two original Frobenius endpoints every contact is at least two by [IR41 §2](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/31134a40579252a4a70c6bebb61b771dc4203038/research/independent/43-marked-trace.md). Thus λ is zero regardless of weights. The new possibility requires additional source support.

Suppose precisely the two contact-one parameters ±5u are added to a nonempty set of higher contacts. Any scalar weights arising as blockwise constant restrictions of a single integral regular function on the joint order coincide modulo five. Indeed all factor maps have the same composite to the closed point with T=W=H−1=5=0. The same argument applies entrywise to a matrix in a common integral trivialization. Hence such weights cannot supply the missing line.

If the weights are imposed externally, [Round 61](../061/Marks.md) gives two distinct tests. The transported normalized coefficients 119 and 96 have difference 23, a unit at five, so λ=3u modulo five up to ordering. They can supply the scalar line if applied to these added signs. The actual cleared v coefficients −120 times those integers have difference divisible by five. They give zero, as do the equal cleared η coefficients 252. Dividing the cleared coefficients by five before using the criterion would change the integral question. These comparisons assume the named coefficients are used as block multipliers on a common input. They do not establish that this is the allowed correction map.
