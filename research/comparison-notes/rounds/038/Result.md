# Separation at the two remaining quadratic shapes of AHE33

**Local deduction on the AHE14 and AHE33 inputs.** Both exceptional equalities at each of the last two shapes in [AHE33 §4](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/fe71dd9a85feb4555cd7dfcdb8b4047f8706126f/research/arithmetic-hodge-extension/19-compact-cm-all-conductor-detector.md) are impossible on the indicated compact Frey grids. This gives a conductor-sensitive lower bound on the full norm and a saving for a growing range of shadow denominators. These are restricted results for BN-07. Uniform Milestone 2 remains open.

## Actual grid and estimates

Use the [AHE14](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/3185b14c88e6aaf33e7a283df496f46a78d64ef6/research/arithmetic-hodge-extension/07-frey-shadow-grid-and-certified-density.md) high-dyadic semistable rational Frey family. The positive primitive gaps are L+R=H and the even one is divisible by 16. Write t=L/H. The effective divisor d of a gap is its odd radical times 1 for odd gaps, 4 at valuation four and 8 at higher valuation. Put M=d_L d_R d_H=4N. Every admissible integer u satisfies

    d_L d_H | u,    d_R d_H | H−u.

For a particular lift let x=gcd(L,u), y=gcd(R,H−u), z=gcd(H,u). The following table applies either to these three gcds or, simultaneously for every lift, to (x,y,z)=(d_L,d_R,d_H).

| i | interval for t | K | J | A | hypothesis |
|---|---|---|---|---|---|
| 4 | (1/35,1/33] | L²−34LH+H² | 6u−L−H | max(12xz,3y/2) | 8 abs(K) ≤ A |
| 7 | (1/256,1/250] | 256L²−256LH+H² | 42u−32L−5H | max(84xy,21z) | 64 abs(K) ≤ A |

Write c₄=6, c₇=42. The physical size satisfies

    S_lift ≥ π √A / (2 cᵢ H).

With the simultaneous choice the estimate holds for the minimum S. Since A≥√(18M) or A≥42√M respectively, it yields S ≫ M^(1/4)/H. With u/H=P/Q reduced the individual choice has z=H/Q, hence S_lift ≫ 1/√(HQ) in both cases. For a minimizing lift meeting its proximity condition and Q≤H^θ with θ<1 this gives

    log S ≥ −(1+θ) h_F − O(1),

using h_F=(log H)/2+O(1) on the fixed compact intervals. No extra conductor-growth hypothesis enters this implication. For the simultaneous estimate, M≥H^β with 0<β<2 gives δ=2−β/2. Under [AHE30](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/fe71dd9a85feb4555cd7dfcdb8b4047f8706126f/research/arithmetic-hodge-extension/17-base-change-discriminant-and-counterexample.md) subtract 2 log rd(F) on the right for base change to F, or log rd(F) for Galois F. In particular a fixed field preserves the saving.

## The four obstructions

All divisibilities below use the pairwise coprimality of x,y,z. For shape 4 expand

    J²−K = 12(3u²−u(L+H)+3LH) ∈ 12xz ℤ,
    2J²+K = 3(24u²−8u(L+H)+L²−10LH+H²) ∈ 3y ℤ.

If the second expression vanished, reducing its parenthesis modulo d_H gives L²=0 there. This is impossible since d_H>1 is coprime to L. If the first vanished, modulo d_R its parenthesis gives 4H², so d_R divides four. Thus R has no odd prime factor. Since R>1, it is divisible by 16, with L and H odd. Then K=R²−32LH is 32 modulo 64, impossible for a square.

For shape 7 expand

    J²−25K = 84(21u²−32Lu−5Hu−64L²+80LH) ∈ 84xy ℤ,
    J²−4K = 21(84u²−128Lu−20Hu+64LH+H²) ∈ 21z ℤ.

If the second vanished, reducing its parenthesis modulo d_R gives H²=0, impossible. If the first vanished, reducing its parenthesis modulo d_H shows d_H divides 64. Thus H is a power of two. Since H≥250 it is divisible by 256 and L is odd. The proposed equality gives

    (J−80L)(J+80L) = 25H(H−256L) ∈ 256H ℤ.

The two factors differ by 160L, of valuation five. At least one has valuation at most five. Hence the other is divisible by 8H. But H<256L makes |J|<80L and both factors have absolute value strictly between zero and 160L≤8H. This contradiction closes the last case.

The divisibilities follow by substituting (L,u)=(0,0) modulo x, (L,u)=(H,H) modulo y and (H,u)=(0,0) modulo z as applicable. The fixed multipliers were extracted before reduction, including at primes dividing them. Nonvanishing gives J²≥A−|K| or J²≥A−25|K| respectively. In either proximity region |J|≥3√A/4.

## Transfer to the real norm

Write f for the Hodge projection function of AHE14 and w=π/(4K_ell(t)K_ell(1−t)) for its metric factor. Then S_lift=|f(t)−u/H|/w and 1/w≥π. AHE33 gives the exact affine targets at the smaller roots tᵢ of K(t,1),

    6 f(t₄)=1+t₄,     42 f(t₇)=5+32t₇.

Both roots lie strictly within the stated intervals by substitution. From 0<f−t<1/2, w≤1/π and the derivative formula in AHE14,

    f′ ≤ 1/2 + (1/4+1/9)/(2t(1−t)).

In the first interval this gives |6f′−1|≤66. The other root 34−t₄ is more than 33 away from the interval. In the second interval |42f′−32|≤2250 and 256(1−t₇−t)>250. Factoring K and applying the mean value theorem therefore gives

    |6f(t)−1−t| ≤ 2|K|/H²,    |42f(t)−5−32t| ≤ 9|K|/H²

in the respective cases. Since x≤L, y≤R and z≤H, both A are at most H² on their intervals. Thus the applicable affine error multiplied by H is at most √A/4. Subtract from |J| and use the metric factor. This proof works for every integral lift, including exterior ones.

## Infinite families

For shape 4 take X+Y√2=(3+2√2)^n, L=Y/12, H=X+17L. For shape 7 take X+Y√7=(8+3√7)^n, L=Y/48, H=X+128L. In each case take positive multiples of 32. Direct squaring to exponent 32 gives respectively 192|Y and 768|Y, preserved by multiplication of powers. Hence 16|L, and K=X²−2Y² or X²−7Y² equals one. This ensures primitivity and H odd. The ratios tend to the smaller roots from below because X/Y decreases to √2 or √7. Thus the simultaneous proximity conditions hold for all sufficiently large members, since A≥12 or A≥84. This supplies infinitely many norm bounds. It does not prove polynomial conductor growth or a denominator saving for every member.

## Verification boundary

[Lean](../../formal/CMExtra.lean) checks the four identities, the consequences of local divisors with Bezout witnesses, the two power-of-two arguments, the alternatives for the first equality at each shape and the last absolute-value estimate. The Frey inputs, analytic estimates and their application above are written arguments. [Exact arithmetic](check.py) includes high-dyadic primitive controls (L,H,u)=(7,240,45) and (65,16576,2040). They satisfy the first equality of their respective shape when the actual grid requirement is removed.
