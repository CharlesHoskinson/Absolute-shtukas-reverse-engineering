# Paired Pell cusps after the field charge

Local deduction for H-004, pending review. Use the [fixed stable field and full size band AHE34–35](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/64cf0ca844a184b471d5ada12ae038b2b882880a/research/arithmetic-hodge-extension/20-ten-stable-fields-and-dyadic-cost.md), the [normalizations of AHE36](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/64cf0ca844a184b471d5ada12ae038b2b882880a/research/arithmetic-hodge-extension/21-pell-deficit-separation.md) and the [two-exponent family](../200/Square.md). The fixed-field input is inherited.

There are infinitely many paired primitive triples of dyadic valuations three and five. Write X=log H for the first height parameter and subscripts 1,2 for the two curves. For one fixed stable field K on the first curve, normalized reduced-conductor degree n̄ and root discriminant rd(K), the pairs satisfy

    exp(n̄) rd(K) / exp(2h_F,1) ≤ X^(−1+o(1)),
    N₂ / exp(2h_F,2) ≤ X^(−1+o(1)).

Here $h_{F,i}$ denotes the stable Faltings height. The first estimate includes the field charge. Both full physical minima are at most X^(−1+o(1)). At the same time, for the first full log minimum,

    s₁ ≥ −2h_F,1 + exp(c log X/(log log X)²)

for an absolute c>0. This last gain exceeds any fixed power of log X eventually but is o(X), so it does not yield a fixed exponent below two. The distinction from [AHE39](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/4ec0a090953c76ad3f5e1b2ccc6c543ccd936b1c/research/arithmetic-hodge-extension/24-pell-primitive-order-radical-gain.md) is the combination of a growing divisor set, a charge-inclusive deficit and a paired comparison in the two-exponent family.

## A parity condition in a nested lattice

Write α=3+2√2, β=3+√2, and use conjugation denoted by a prime. For j≥1 use the kernel Λ_j of

    (x,y) ↦ α^(2x) (β/β′)^(16y)  modulo 5^j.

The condition says the √2 coefficient of α^x β^(16y) vanishes modulo 5^j. All denominators here are units at five. The index is D=3·5^(j−1). Indeed the norm-one group has size at most 6·5^(j−1) by reduction and lifting as in round 200. Both generators are squares in that group, and the squaring kernel contains ±1. The first generator has order three modulo five and α³=99+70√2. Each fifth power increases the coefficient valuation by one, since for real part a prime to five and coefficient 5d the new coefficient is

    25d (a⁴ + 100 a²d² + 500 d⁴).

This gives order exactly D and exhibits (D,0) in Λ_j.

As in [round 11](../011/Result.md), choose a shortest nonzero vector v_j of length ≤√(2D), by pigeonholing a square of side floor(√D). Infinitely often v_j and v_(j+1) are independent. Otherwise all sufficiently late vectors are multiples of one primitive integer direction. The group element in that direction is not a root of unity, by valuations at the two primes over seven and then the infinite order of α. Some fixed power is one modulo five but not exactly one. The fifth-power calculation then gives order ≫5^j along that direction, contradicting the length bound.

At a change of direction, round the coefficients of the displacement from (D,0) to (6√D,6√D) in the basis 2v_j,2v_(j+1) of the real plane. The rounding error per coordinate is at most √(2D)+√(10D)<5√D. The point obtained belongs to Λ_j, has x odd and satisfies √D≤x,y≤11√D. No assertion that these two vectors generate the full lattice is required.

## The curves and the comparison

Let g be the product of the first floor(j/(log j)²) odd primes other than five and seven for sufficiently large j. Then log g=o(j) by the elementary prime bound in round 11. Put

    m=gx,    n=16gy,    h+r√2=α^m β^n,
    H=h²,    R=2r²,    L=7^n,    Z=hr/rad(hr).

Here h,r are coprime since a common prime could only be seven and the element is a unit at one prime over seven. Neither is divisible by seven. We have h odd and r≡2 mod 4 by reducing α and β^16 modulo four and using m odd. Thus v₂(R)=3. The signed data (−L,−R) reduce to (15,8) modulo 16. AHE34 gives the same field K with rd(K)<2^80 for every first curve.

Set q=5^(j−1). Since 5q divides r, Z≥q. As m,n are comparable to g√D, X is comparable to g√D and q=X^(2−o(1)). Also t=L/H is exponentially small in X by the ratio of the two real embeddings, as in round 200. Both the short and the long gaps grow.

Double m,n, so

    h₂=H+R,     r₂=2hr,     H₂=h₂²,     R₂=2r₂²,     L₂=L².

This is a new Frey triple. We use no identification of splitting lattices between the two curves. Now v₂(r₂)=2 and v₂(R₂)=5. Since h₂ is odd and coprime to hr, the exact relations are

    Z₂ = 2 Z · h₂/rad(h₂),     N₂ = 7 rad(hr) rad(h₂),
    R_odd,1 = 7 rad(hr)/2,      log H₂ = 2X+O(1).

Write A_i=4K(t_i)K(1−t_i)/π, comparable to X for both curves. The raw area is π A_i/H_i, where H₁=H. The square of the differential scaling factor is 2^(5/3) on the first curve and 4 on the second. Thus AHE5 and AHE34–35 give

    exp(2h_F,1)=H/(π A₁ 2^(5/3)),     exp(2h_F,2)=H₂/(4π A₂),
    exp(n̄) ≤ R_odd,1,                 s₁=log(X/Z)+O_K(1).

Thus both claimed conductor ratios are O_K(X/q). For the second minimum the nearest point in the AHE14 progression gives S₂≤2A₂ N₂/H₂. In particular

    S₂ ≪_K exp(s₁) · rad(h₂)/h₂.

The [square denominator estimate](../200/Square.md) applies on the second curve. Indeed d_R₂ d_H₂=4 rad(h₂r₂) and all its square denominators are ≤2(Z₂/4)². Its logarithm approximation uses the fixed bases 4, α, β/β′ with doubled exponents. Hence S₂≥H₂^(−o(1)) if and only if log Z₂=o(X), the converse following by spacing. Equivalently both log Z and log(h₂/rad(h₂)) must be o(X). We have no unconditional upper bound of this strength on either term.

## Lower bound on the first minimum

For completeness the support gain can be checked directly. Put U=α^x β^(16y), V=U′. For each divisor d>1 of the squarefree odd g, the homogeneous cyclotomic value C_d=Φ_d(U,V) is a positive integer by symmetry. It divides the coefficient r of √2 in U^g by factoring (U^g−V^g)/(U−V). It is odd since its reduction at the prime above two equals Φ_d(1), odd for odd d. Seven does not divide it because one argument is a unit and the other vanishes at either prime over seven. Every factor |U−ζV|≥U−V, so C_d>d for large j uniformly in d≤g, since log g=o(j) and log(U−V)≫√D.

At an odd p≠7 use any prime above p. Both arguments are units and the extension is unramified. If p divides C_d and p does not divide d, the residue of U/V has exact order d by separability. If p divides d, put e=d/p. Reduction of Φ_d modulo p gives Φ_e to power p−1, so the order is e. In that case the valuation of C_d is exactly one. Indeed in (U^d−V^d)/(U^e−V^e) it is the only cyclotomic factor divisible by p, by the same order test on divisors of e. The quotient has valuation one by binomial expansion. Therefore the part of C_d supported on primes of d divides d. Since C_d>d, some prime outside d has order d. Such primes for different d are distinct since conjugation inverts the ratio. Thus log R_odd,1≥(2^ω(g)−1)log 3. Applying AHE35 proves the stated lower bound.

## Finite controls and scope

The [checker](check.py) implements integer lattice reduction, tests a wrong displacement, verifies a small pair by direct exponentiation and checks a large pair solely by modular arithmetic. In the latter case m+n>100 and t_i<1/2. For the displayed exponents this follows from α>3, β/β′>2 and t≤4α^(−2m)(β′/β)^n. The series bound A_i≤4(log H_i+4), log H_i<8(m+n), rad(hr)≤hr/q, and rd(K)<2^80 bound each ratio by 2^90(8(m+n)+4)/q. The [test](check.py) verifies this is below 2^(−13). The sample g values only need to be odd, and the asymptotic choice above serves the support estimate.

Run python3 -B rounds/202/check.py and bash rounds/202/verify.sh. [Lean](../../formal/PellIndex.lean) checks the local fifth-power identity with its unit condition, norm and parity formulas and the rounding inequality. [Natural Lean](../../natural/Reading/PellIndex.lean) checks the same statements. The lattice existence proof, conductor and metric estimates and cyclotomic argument are written deductions.
