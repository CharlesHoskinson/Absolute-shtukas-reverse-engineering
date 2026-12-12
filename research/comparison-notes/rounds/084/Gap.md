# A pointwise diagnostic on the three-mark line

Local argument pending review. Let h=h(a/c) for a+b=c over F of degree d and let R be the normalized contact radical of the three marks. The forms X,Y,Y−X have unit pairwise determinant, so we take no omitted primes in [Moment](Moment.md). Then

    0 ≤ R−B ≤ (4 log 2)Y + 2(3h+log 2)/Y    for Y≥2.

Indeed Σ_v a_v log Nv/d ≤ h(a/c)+h(b/c)+h(a/c) ≤3h+log 2, by counting zeros of the two ratios and poles of the first. Above p≤Y the total possible loss is at most Σ_{p≤Y} log p ≤ 4Y log 2 by summing the dyadic binomial bounds. Above p>Y a missing contact has a_v≥p, while a discounted one loses 1/(p−1)≤2/Y of its unit weight. This proves a uniform O(√(1+h)) additive error at Y=max(2,√(1+h)).

Let Z be the minimum finite trace degree of [round 83](../083/Global.md) at arbitrary positive layers on the full pulled-back log differential. At every active contact the image fills the marked target, hence x≥1 and G(x)≥c_p by [Bridge](../083/Bridge.md). Thus B≤Z≤R+δ. These statements use the finite q-Witt comparison inputs. At a rational point computed over Q, δ=0 and the full target vanishes off the contacts. The exact local contribution to Z for p dividing abc is G_{p,k}(1) log p when p does not divide its multiplicity and zero otherwise, in primitive integral coordinates. In particular

    R−O(√(1+h)) ≤ Z ≤ R    over Q.

Therefore the family of pointwise inequalities h≤Z+εh+C_ε for all ε>0 is equivalent to rational abc in the same quantifier convention. In one direction use Z≤R. In the other use half the tolerance for abc, then absorb the square root into the remaining half. Passing between h and the maximum triple height costs at most log 2. The trace minimum gives no automatic pointwise saving.

## The square root cannot be discarded

Let A be the product of p^p for all primes p≤Y and take the primitive triple (A,1,A+1). Every such p vanishes from the differential image. Thus R−Z≥θ(Y)=Σ_{p≤Y} log p whereas h=log(A+1)≤Yθ(Y)+log 2. For completeness, θ(Y) is bounded below by a positive multiple of Y for large Y. Take N=floor(Y/2). The central binomial coefficient is at least 4^N/(2N+1), and its valuation at p is at most the number of powers p^a≤2N by the factorial valuation formula. Hence log of the coefficient is at most θ(Y)+Σ_{a=2}^{floor(log₂ Y)} θ(Y^(1/a)). The latter sum is O(√Y log Y) by the upper bound above. This proves the required lower bound and gives R−Z≫√h on this sequence. It is a counterexample to a uniform o(√h) replacement error, not an abc counterexample.
