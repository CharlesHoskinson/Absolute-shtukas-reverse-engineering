# What an unrestricted auxiliary field would have to supply

Local deduction pending review. Keep [Barrier](Barrier.md)'s F,L,b,E/K,k,r and θ_i. Allow arbitrary signature. Write c=log(3√3/2)/4. If

    η < min(c/b², log(2)/(9b⁴)),

then **every** ratio θ_i/θ_j is an algebraic unit of log house ≤b²η. At least one is nontorsion. For a bounded-degree enlargement this replaces the search over arbitrary denominators by a search among units. It does not prove that the required units exist.

Take a finite Galois closure Ω of L over Q, M the Galois closure of F and H=Gal(Ω/M). Since M is totally real, for t=θ_i/θ_j its norm from M(t) to M has height ≤b²η and equals ±1 by the real estimate of IR61 §7. Indeed each θ_i lies in an image of L with compositum degree over M at most b, so [M(t):M]≤b². In particular the product of h(t) over h in H has absolute value one at every place.

For a fixed rational place, work in its completed algebraic closure, with the usual absolute value there. Average over all embeddings σ of Ω into that closure. Write

    D_i(σ)=log max_j |σθ_j|−log |σθ_i|,    D(σ)=mean_i D_i(σ).

The mean over σ of D(σ) is the nonnegative contribution of this rational place to η after subtracting the mean of the individual product formulas. In particular it is ≤η. D depends only on the restriction to K, with at most k equally frequent restrictions, so D(σ)≤kη.

For fixed σ the mean over h in H of D_i(σh) is independent of i by the norm just proved. It is therefore the mean of D(σh), at most kη. The individual values D_i(σh) depend only on the restriction of h to one suitable conjugate of L. More precisely choose an automorphism g over K sending θ to θ_i. Then gL contains θ_i and K. The maximum in D_i is determined by the restriction to K alone, even if other roots are outside gL. Thus there are at most b restrictions with equal multiplicities, since [M·gL:M]≤b. Nonnegativity gives D_i(σ)≤bkη≤b²η.

Every absolute log ratio at every embedding is consequently at most b²η. A nonzero finite difference would cost at least log(2)/(9b²) by the denominator argument in Barrier. This proves both assertions. The CM conclusion of Barrier uses the additional fact that all archimedean moduli coincide. Without it a nontorsion unit may remain.
