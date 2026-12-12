# Internal audit of Round 11

**Verdict.** The stated upper bounds and the comparison ratio follow for the full primitive high-dyadic grid. I found no defect in the metric, the dyadic saving or the choice of good lattice levels. The box gives an obstruction to strong uniform lower bounds. It does not prove a subexponential lower bound or disprove one with an arbitrarily small fixed positive linear loss in height.

## Physical spacing and dyadic collision

[AHE14, equation 14.1](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/3185b14c88e6aaf33e7a283df496f46a78d64ef6/research/arithmetic-hodge-extension/07-frey-shadow-grid-and-certified-density.md) gives the physical distance from u to Hf divided by H w₀. The two congruences on u are consistent since d_H divides H. Their least common multiple is M = d_L d_R d_H. Rounding over this entire progression therefore costs at most M/(2H w₀). There is no need to assume an interior lift or that the minimum is positive. Reflection exchanges L and R without changing the minimum. The signed Frey normalization may require this reflection, as changing both parameter signs reflects all three roots.

For x the smaller normalized gap, the complementary integral is at most 1 + (π/√2) log(π/(2√x)) by splitting at √x and using sin s ≥ 2s/π. Multiplication by 4K(x)/π ≤ 2√2 gives at most 2√2 + 2π log(π/2) + πh, safely below 16(1+h). This uses the full metric factor.

After the collision, dividing by the odd gcd preserves divisibility of the difference by Q. The two surviving odd numbers are coprime, so the product of their radicals divides P. The odd radical of R divides R/Q, and the effective dyadic factor is at most 8. Consequently

    S ≤ 64(1+h) P R/(H Q) ≤ 128(1+h) 4^(−r).

This uses Q > N^r/2 and P ≤ p^r. The binomial argument for p = O(r log r) is valid since each summand in the prime-power valuation is either zero or one. In particular h ≤ C r² log² r and h ≥ r eventually, so √h/log h ≤ √C r. The logarithm of the polynomial prefactor is O(log r). These bounds give the stated exponential loss. For fixed r, Q > N^r/2 and N ≥ h/log P give the claimed O_r(h^(1−r)). The fixed support only covers LH in the displayed orientation. The unrestricted prime support of R remains essential to this argument.

## Deep cusp lattice

[Round 9](../009/Result.md) gives the index D_k by the order of 2 modulo 5^k. The square pigeonhole bound holds since (floor √D_k + 1)² > D_k. If directions eventually stabilize, every shortest vector is an integer multiple s of a fixed primitive pair (a,b). The rational number z=3^a/2^b is positive and unequal to one. Applying the lifting formula to z⁴ gives the necessary bound k ≤ v₅(z⁴−1)+v₅(s), incompatible with |s|=O(√D_k). This works for every choice among tied shortest directions.

At a change of direction the two consecutive vectors lie in the preceding lattice. Their nonzero determinant has magnitude at least D_k/5. Nesting gives D_k/5 ≤ λ_k² ≤ 2D_k. In fact the reduced second basis vector has squared length at most λ_k²/4 + D_k²/λ_k² ≤ 11D_k/2, already stronger than needed. Thus a covering radius 5√D_k is safe. The rounded exponents satisfy n ≤ 15√D_k and m ≥ 45√D_k, both comparable to √D_k. The bound 3n ≤ m implies 3^n ≤ 4^n ≤ H^(2/3). Since R is odd, d_H=8, d_L=3 and rad(R) ≤ R/5^(k−1), the physical rounding bound is O(h/D_k)=O(1/h).

## Comparison with the modified lift

Use the modified target of [Round 10](../010/Result.md). For even j within one of 3k/4 the ratio A/q^(1/3) is bounded above and below by fixed positive constants, D_k = 4qA and 5^k=5qA. Rounding introduces O(q^(2/3)) absolute logarithmic error. Hence h/q tends to log(3)/7+1/9 and log(1/t)/h tends to (1/9)/(log(3)/7+1/9)>1/4. The normalized error 9 log(16/t)/q−1 is A^(−1/2)+O(q^(−1/3)). Its leading term dominates.

The proposed u is admissible since q divides R/rad(R), 3 divides 9 and 8 divides q−9. Round 9's metric expansion has exponentially small additive error O(t log(16/t)), giving S(u) asymptotic to A^(−1/2), thus eventually positive. The full minimum satisfies S = O(h/D_k)=O(1/A). Division by the specified size gives O(h^(−1/6)) even if S vanishes. This concerns the modified targets along good levels, with no assertion about every level or the original untuned targets.

## Checks

I reran check.py and box.py under a memory cap. The direction changes numbered 69 in 99 transitions. I also tested all 41 changes at levels 40 through 100 with the modified target, choosing the nearest even j with ties upwards. Exact modular arithmetic confirmed the exponent congruences. With 105-digit decimal arithmetic the normalized logarithmic error times √A was within 0.1 of one throughout. These decimals are diagnostics only. I did not rebuild Lean or independently certify individual elliptic periods.
