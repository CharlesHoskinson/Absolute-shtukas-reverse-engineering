# Audit of the cross-prime sign

I recover **h(g₇g₄₃)=0 and h(g₇)+h(g₄₃)=0** for δ mask 0x731f. This assumes the compatible restriction and marked local frames of [Pair](Pair.md). I checked [bridge.py](bridge.py), [trace.py](trace.py) and their input conventions. This review does not establish the descent of the correction independently.

## Common square root

Write τ for the half-nome, R₀=√1290 for tower.R, D=δ, D'=fδ and f=g₄₃. At 43, f acts on c,d by r/c,−id. In fact both c,d lead with (ω/2)τ^(−1/4). The I^(−60) part preserves that coefficient and inverse Frobenius takes ω to ω³. This is the leading coefficient of both r/c and −id after the factor 1/2. Their exact squares are 1−s and −s respectively. The determinant 3 modulo eight negates √2. This confirms X1=fX0, including the signs.

In trace.py the variable Z is only the first square extraction, with Z²=DD'/(215r(1+r)). Put l=(1+s+r)/(√2 c). Direct squaring gives l²=1+r and z₀=Z a l R₀/(3√2) satisfies z₀²=DD'/3. The explicit y satisfies y²=X0 X1 x(B₈)/c. Therefore with B'=f₀(B₁₆), the quantity

    common = z₀ y (K/Q') / (B' U)

squares to fU/U by (K/Q')²=3c. It is the common quantity called Z in Pair. The capped exact tower replay checked these squares. It uses one choice of Z at both primes. The exploratory loop of bridge.py is unnecessary for the proof since the displayed y is directly certified.

## Local signs

At seven c tends to 1, d leads with 2τ^(1/4), r tends to −1 and s leads with 4τ^(1/2). In y the constant cancels and the linear term is −d, since c−1 and r+1 have higher order. In l the numerator leads with s. Thus X0 leads with −2i. At forty-three c,d have equal leads, s/r tends to i, and d/c tends to 1. In y the surviving terms give (1+i+i+1)/2=1+i. In l the numerator leads with (1+i)r. In X0 the lead is (2+√2)/((1+i)c).

For the less immediate sign of Q', write z=x(B₈)−1, Y=y(B₈)=zc(1+d), A'=f₁(B₁₆). At seven B' tends to 1 and A' leads with 2τ^(1/8). In Pair's formula P' tends to 1/2, X leads with 8z/√2 from A'C'=Y/B', and n' has higher order. This gives Q' leading with √2 A'. At forty-three A' and B' both lead with −i τ^(−3/8)/(2ω₁₆), P' tends to 1, X and n' both lead with 2zc²/S, and S leads with √2 c. Again Q' leads with √2 A'. For f₁(B₃₂) the same derivative gives 2τ^(1/16) at seven and −i τ^(−7/16)/(2ω₃₂) at forty-three. In the latter formula the derivative sign comes from inversion of the large Tate parameter.

The Hensel reduction in trace.py uses √1290 reducing to −215/4 at seven, √25585 leading with 860τ^(1/2). At forty-three √25585/√1290=iB with B²=−595/30 reducing via B=4, and √1290 leads with −96τ^(1/2). The latter follows by rewriting r as λ/r. Since i is unramified quadratic at both primes and the other basis direction is ramified, the two valuation parities and the two residue components cannot conceal a cancellation. The precision bounds in the script suffice for the reported nonzero terms.

## Independent exponent calculation

Take discrete logs in the A43 residue generator H, allowing dyadic fractions. The orders are 48 and 1848. The log of a rational unit is multiplied by p+1 before taking any fractional power. The reference offsets (√2, wμ) are (1,5) at seven and (0,3) at forty-three. For μ^(1/16) the offset multiplier at forty-three is the inverse of 31 modulo sixteen, namely 15. For √3 the offset is zero. Recombining the preceding leading terms gives these coefficient logs.

| p | z₀ | y | 2^(1/4) | μ^(1/16) | √3 | f₁(B₃₂) | K | B' | Q' | U | common |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 7 | 44 | 40 | 16 | 16 | 4 | 16 | 4 | 0 | 0 | 37 | 3 |
| 43 | 550 | 363 | 297 | 6435/4 | 22 | 4257/4 | 1144 | 2013/2 | 3201/2 | 1613 | 1533 |

For √U the pairs (valuation,log) are (57/4,37/2) and (3/8,1613/2). I evaluated inverse Frobenius on a pair (a,b) by multiplying b+kNa by the inverse of p modulo 8N with N the residue order. The inverse of FI is F⁻¹I^(−7), so k=−7 at seven. Add the transformed log of N from Pair, whose pair there is (1/4,12). At forty-three k=−60 and no extra factor occurs. The resulting coefficient logs are 3 and 609. The valuation matches common at each prime. The differences are zero and half the residue order, giving bits 0 and 1.

The capped offline uv replay checked all eight sign changes of the three K radicals at each place. Each result toggles by the parity of the changed signs. Recomputing the six single-step Kummer shifts in each word gives the same toggles at 2,μ,3 only for bit(ell−vee), with O unchanged. Matrix multiplication gives (1,0,40,21) modulo 64 and the two reference bits are 1 and 0. Hence the product sign contributes 1, cancelling the first bit exactly.
