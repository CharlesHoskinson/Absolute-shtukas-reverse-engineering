# A uniform exponential moment on marked projective lines

Local counting theorem pending review. Its arithmetic input is the product formula and arithmetic of ideals. It does not assume abc, Vojta, a determinant estimate, a bound on the discriminant, or a lower bound on the regulator.

Fix n≥3 distinct rational marks on P¹. Choose primitive integral linear forms L_i cutting them out. Let S contain the rational primes dividing any pair determinant, plus any fixed omissions. For every number field F of degree d take all points of absolute logarithmic height ≤H outside the marks. For a place v over p outside S the contact order a_v is the valuation of L_i at primitive local coordinates if positive, zero otherwise. At most one form has positive valuation. Define

    c_p = (p−2)/(p−1),
    B_i(P) = (1/d) Σ_{v contacting i, p∤a_v} c_p log Nv,
    B(P) = Σ_i B_i(P),    E(H) = 1 + √((H+1)/log(H+2)).

There is a constant C depending only on the marks and S such that, uniformly for H≥0,

    Σ_{P∈P¹(F) outside marks, h(P)≤H} exp(−2d B(P)/n) ≤ exp(C d E(H)).     (1)

In particular the count with B(P)≤L is at most exp(2d L/n + C d E(H)). This includes field degrees allowed to grow with H. The same bounds hold replacing B by any pointwise larger charge.

## Two marks encode a point

Pick i,j with combined cost at most 2B/n, using the two smallest entries. [Lean](../../formal/ChargeMoment.lean) proves this finite step and the tail estimate. The rational function y=L_i/L_j is a projective automorphism. Its height is ≤H+C₀ by the fixed matrix and the product formula, uniformly over F. At v outside S the valuation of y is the signed contact order with i or j, or zero. Thus d(B_i+B_j) is exactly a cost on the signed divisor of y. Split into at most n(n−1) choices of the pair. Each point contributes at most the exponential of minus this cost.

## Unit fibers

Fix the signed finite divisor and write T=H+C₀ with C₀≥1. Distinct y of that divisor differ by units. Relative to a fixed y₀ in the fiber the ratios have height ≤2T. Partition those units by their residue modulo 3, with at most 3^d classes. For distinct units in one class their quotient u satisfies u−1∈3 O_F and is not 1. Taking norms and using |σ(u−1)|≤2 max(1,|σu|) gives h(u)≥log(3/2).

Use the vector of archimedean logarithms, one coordinate per embedding including both complex conjugates, with the sum norm divided by 2d. Its norm on a unit is exactly the height. Thus within each class the vectors are separated by log(3/2), including exclusion of torsion collisions. Disjoint balls of half that radius inside a ball of radius 2T plus that half-radius give at most

    3^d (1+4T/log(3/2))^d

possibilities. Ambient d-dimensional volume suffices even if the centers lie in a proper subspace.

## Signed ideal sum

Put q=Nv and introduce t∈(0,1/4]. The sum of |ord_v y| log q over finite places is at most 2dT by applying the height bound to y and its reciprocal. Pay exp(2dTt) and insert q^(−t|ord|) at every v. Dropping principality and summing all integer valuations independently now gives an upper bound. The local factor outside S is at most

    1 + 2/(q^(tp)−1) + 2 q^(−c_p)/(q^t−1).

The first term after 1 pays for all nonzero multiples of p, the second permits every positive absolute order at the discounted price. Since q≥p, p^(1/(p−1))≤2 and exp(z)−1≥z, this is at most 1+6/(t p log p). At an omitted prime use 1+2/(t log 2). There are at most d places above each prime.

For clarity, Σ_p log(1+6/(t p log p)) is O(1/(t log(1/t))) with an absolute constant. Up to t^(−1/2) bound it by O(t^(−1/2) log(1/t)). Beyond that use log(1+u)≤u. The primes in (2^j,2^(j+1)] for j≥1 divide the central binomial coefficient of order 2^(j+1), so their number is at most 2^(j+1)/j. The tail of Σ 1/(p log p) above Y≥2 is therefore O(1/log Y) by summing j^(−2). This also justifies the infinite product.

Take t=min(1/4,1/√(T log(T+2))). The volume factor, omitted primes, pair count, damping and prime sum together give (1). All constants are uniform over the number field.

## Sharpness of the exponential coefficient

Over Q, B≤Σ log |L_i|≤nH+O(1) in primitive coordinates. There are ≫exp(2H) such points by counting coprime positive pairs up to floor(exp H). The noncoprime fraction is at most Σ_{m≥2}1/m²<1. Replacing 2/n in (1) by any smaller fixed nonnegative exponent would give exponential growth. The same sharpness applies to rational charges between B and the full contact radical.
