# The AT-1 precision bit on the fixed weight-four fiber

**Local conditional deduction pending independent review.** For the curve at λ=96/215 and coefficient prime two, I obtain ψ(ξ)=3 modulo four and ε=1. Assume the signed local frames of [Round 34](../034/frame-review.md), the global image, local and duality hypotheses of [Round 44](../044/Result.md), the reference and correction results of [Rounds 45](../045/Result.md) and [46](../046/Result.md), and the detection and quartic construction of [Rounds 47](../047/Detection.md) and [48](../048/Result.md). All of these require review. The result concerns one lattice and one fiber.

## A common comparison

Write R⁴=α for the seven-factor product and take W₁,…,W₁₀ as in [Miller](../048/Miller.md), with W₅ an eighth root of 2 whose fourth power is the marked √2. Let e(g) be ±1 according to the action on i. For each letter g form

    Z(g)=B(g) ∏ Wⱼ^pⱼ,    pⱼ=e(g) C_(g⁻¹)(nⱼ) mod 4,
    B(g)⁴=g(α)/[α^e(g) ∏ (Wⱼ⁴)^pⱼ].

The nⱼ are the ten projected generators in [Round 45](../045/Result.md). Representatives of the powers are −1,0,1,2. The first formula specifies a fourth root of g(α)/α^e(g). [factors.py](factors.py) computes B by exact arithmetic in E8 and compares all coefficients with the stored [roots](factors.json). Use U=ST. In trace order the six classes are U²D, SU, U², U², U², SUD. The comparison factors for S,T,A,C also enter the correction.

Define j(g) by gR=i^j(g) Z(g) R^e(g). Changing R by any power of i has no effect. For a word, retain an accumulated coefficient V and an exponent J. Appending h on the right of the prefix g gives

    V_new = g(Z(h)) V^e(h),    J_new = e(g) j(h) + e(h) J.

For h inverse use h⁻¹(Z(h)) raised to −e(h) and exponent −j(h). At the end the element fixes E8, hence V⁴=1 and the desired character is J+logᵢ V. In particular no fourth root of α has to be transported numerically between completions.

## Exact finite reduction

[product49.py](product49.py) evaluates g(Z(h)) by moving the marked pair of order 64 by the prefix matrix and the radicals by the prefix Kummer logs. The order-32 pairing supplies the cyclotomic generator. The independence of the radical lifts above their marked lower powers uses the translation lattice in Round 45. Every transformed W is checked against its fourth power. Every prefix satisfies V⁴=g(α)/α^e(g). Reduction of fourth roots of unity is injective at these odd good primes, so one compatible reduction suffices for the final exponent. [Five primes and two radical choices](product.txt) agree.

The [word](words.py) appends the inverses of [S,C], [T,A], [T,C], [A,C], (ST)⁴ in that order, using exactly the projected lifts of Round 46. Each correction letter has total coefficient zero modulo four in J. Before correction logᵢ V is 1. After correction it is 3. The six local coefficients are +1,−1,+1,+1,+1,−1.

[Local computation](Local.md) gives phases 0,1,2,0,0,1. Their signed sum is zero. Thus ψ(γ)=1 but ψ(ξ)=3. Omitting the correction would reverse the answer. By Round 46 and the trace formula of Round 44,

    4δ = 2 + 2·3 = 0 mod 8,    δ=0,    ε=1.

## Consequences conditional on IR18

Substitution into [IR18](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/9aa2d71736ddc84353f0d055f62663e39c1365e1/research/independent/20-precision-boundary.md) gives R(F₇)=8(ℤ/128) in its row notation. The precision boundary has free rank two and cyclic torsion of order four. For n≥9 the triangular image has generators 4,32,2^(n−4) in the three coordinates. The normalized and original finite two-zero images have orders 16 and 8. The predicted tuples at modulus 512 are (0,0,32) and (0,0,64) respectively. This calculation does not construct a separate F₉ witness. The valuations still tend to infinity, consistent with the integral zero ideal.
