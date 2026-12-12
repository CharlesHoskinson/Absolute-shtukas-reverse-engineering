# Signed norm coordinates and the degree over the radical tower

I obtain the two ordered binary defects of [full.py](full.py) and degree exactly four for the field of its evaluated mod-32 cochain over the full 2-adic elliptic tower with rational radicals. This uses the pinned full CB77 elliptic image and the marked root identification. The universal claim for other integral lifts is separate.

## Actual global cochains

Write A,B,C,E,N for the quadratic characters of λ, −1, 2, μ, 15 respectively. Then chars(g) in [lift.py](lift.py) gives A,B,C,E by A210 and the determinant, since the lower-right entry is 1 modulo four. Use t=κ₈(2), l=κ₃₂(λ⁻¹), m=κ₃₂(μ), n=κ₈(15) with the signed [IR02 roots](../032/Phases.md) for l,m modulo eight and √2=ζ₈+ζ₈⁻¹. In particular l mod 2 is A, m mod 2 is E, and t,n reduce to C,N. Choose compatible higher roots once.

For α in Q(√c) of norm b take R²=α and S²=b. Define the ordered bit j by

    gR = (−1)^j(g) R             if χ_c(g)=0,
    gR = (−1)^j(g) gS/R          if χ_c(g)=1.

Then dj=χ_c∪χ_b. In fact replacing gS by S gives differential χ_b∪χ_c by composing two actions. The pointwise difference is χ_c χ_b, whose differential is the sum of both orders. This gS convention removes the risk of silently reversing the ordered symbols.

Take r=x(A₄), s=x(B₄)−1 with their marked signs and set

    √25585 = 215s,     √(−714) = 215 i r s / 4,
    √15 = (15^(1/8))⁴,     √30 = √2 √15.

Use the ordered j above for the three rows.

| bit | α | c | b |
|---|---|---|---|
| j₁ | 160+215s | 25585 | 15 |
| j₂ | (6+215 i r s/4)/5 | −714 | 30 |
| j₃ | 1+i | −1 | 2 |

The norms follow from 160²−25585=15, (36+714)/25=30, and 1²+1²=2. All inputs are units away from S by the norm and denominator checks. Their square roots introduce no ramification away from S. Choose

    u=j₁,     w=j₂+j₃+E C

with the last product pointwise. Since χ_(−714)=A+B+E,

    du = E∪N,
    dw = (A+B+E)∪(C+N) + B∪C + E∪C + C∪E
       = A∪C + C∪E + (A+B+E)∪N.

These are precisely e*N and a*T+c*M+(a+b+e)*N in the multiplication code. The unmarked signs of R have no effect. Alternative global primitives differ by binary characters, which for the original ramification set are rational S-unit characters. I checked the two ordered formulas on all 1024 pairs of binary inputs in a capped exact calculation.

## Two independent actual commutators

Let E∞ be the full 2-power division field and K its compositum with all 2-power radicals of rational S-units. There is τ fixing E∞ with N(τ)=1. Indeed every binary elliptic character factors modulo eight, since squares of matrices congruent to identity modulo four generate the level-eight kernel by successive approximation. In the kernel from level eight to four the two unipotent squares and their commutator span the traceless matrices. Thus at most one character beyond the three mod-four characters survives. The four independent characters A,B,C,E exhaust the possibilities. The valuations at 7 and 43 rule out 15 in their span, since 7 first excludes μ and 43 then excludes λ, leaving −1 and 2. This proves existence without assuming the formal pure n-step in full.py lies in the actual image.

Lift each determinant-one unipotent with off-diagonal entry 2, lower then upper, to an actual g. The restrictions of g and τ commute on K. They commute on E∞ and both fix 2-power roots of unity, so act by commuting translations on all rational radicals. Their commutator [g,τ] fixes K. The central pair (u,w) there is the difference of the ordered defects at (g,τ) and (τ,g). Since A,B,C,E vanish on τ and B,C vanish on g, it is

    ( E(g), A(g)+E(g) ).

The two values are (0,1) and (1,1). All other unspecified Kummer coordinates cancel. Even if K is enlarged by arbitrary rational 2-power radicals the same argument applies. If roots of every positive degree are included, take the lifts in the absolute Galois group and raise each commutator to a profinite exponent equal to 1 in ℤ₂ and 0 at odd primes. A commutator fixes all roots of unity, so this kills its odd-order radical translations while retaining both bits.

On the kernel over K the only remaining inputs to evaluate are u,w. From the code the changes are

    ΔV=(0,0,16(u+w),16u,0) mod 32,
    ΔP=(0,32u,32w) mod 64.

In particular both independent commutators are detected already by V. The field over K is K(√α₁,√(α₂α₃)) of degree four, with α indexed by the table above. The two norm roots on the second line of the construction enter only through their product on this kernel. I independently reproduced the two displayed commutator rows in [full.txt source](full.py). This check does not require treating the randomized product tests as proof of the full finite cocycle identity.
