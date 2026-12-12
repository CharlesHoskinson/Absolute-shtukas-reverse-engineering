# Odd rank, marked membership and a sharper bound on the dyadic index

Assume [projected.txt source](projected.py) includes the actual normalized integral lift Y of [Round 32](../032/Result.md), with the local and projection verifications in this round. I use [Projection](../027/Projection.md), [Digits](../027/Digits.md), [Scalar](../027/Scalar.md) and their pinned duality inputs. The conclusion is stronger than finite second exponent alone. **Each of η,H′,Z′ belongs to λA individually**, as a free dyadic localization. The index of λA in the rank-six dyadic lattice B is between 32 and 128.

## Rank and common pivot

In the order 3,5,7,17,43 the projected table gives

    R(Y) ≡ 32(a,1,b,b,1) mod 64,   a,b in {0,1}.

These are the top fourth-power Frobenius coordinates. In B₀ the preimage of the top is x at 3,5,43 and y at 7,17. A unit scaling of the top cannot change a 32-divisible value modulo 64. The global integral basis is y₁,Y, with R(y₁)≡4(1,0,0,0,0) modulo eight. The first divisor is four. All two-row minors are divisible by 128. The 3,5 minor has valuation exactly seven, since its diagonal product has valuation seven and the cross term has valuation at least eight. Hence **e=5**, and 3,5 already generate the odd row lattice on K.

For the saturated dual basis y₁,Y/4 in Projection the odd divisors become 4,8. Consequently pr₂ J has index 32 in B. Here J is the intersection of the rational primal localization image with B⊕O. The dyadic localization has rank six and its rational kernel has dimension three. Projection directly yields the weaker upper bound 512 for the full index. The last section improves this by a factor of four.

## An exact integral realization criterion

With Round 27 interpolation pivots 3 and 7, the two coefficients c₅ are even. Indeed R₅ vanishes on U₃ modulo eight, and the two pivot columns divided by four are invertible modulo two. Thus

    Q₅=R₅(Y)−c₅R*(Y) ≡ 32 mod 64.

In particular the odd compensation ideal (4r,Q₅,Q₁₇,Q₄₃) already equals (32), before adding any marked corrections. The full I is also (32). For any marked row X the earlier compensation through modulus 32 gives Q_X divisible by 32. Set β₅=Q_X/Q₅ and compensate the remaining X−β₅R₅ using c_X−β₅c₅ at 3,7. This is exact on y₁,Y and correct modulo sixteen on g. The U₃ equations hold by construction, so residual induction gives all U_n. The compactness argument of Scalar now gives the asserted integral free localization, allowing local torsion. Only 3,5,7 are needed as odd compensators.

Consequently m=0. With j=1 the missing mixed digit requires a class of infinite order in the strict quotient of [Round 25](../025/Result.md). No height estimate follows. The exact valuation of R₅ is important here. The bare value e=5 need not give a generator of valuation five after imposing the additional g equation. As a cross-check, in the η-kernel of [Round 28](../028/Result.md) one has η(Y)=ΣR_i(Y) divisible by 32. Subtracting (η(Y)/η(y₁))y₁ changes R₅ by a multiple of 64. Hence f has valuation five while z and t have valuation at least five, which excludes the finite branch directly.

## Kernel lost upon projection

Let J₀=J∩(0⊕O). This is the lattice of odd tuples whose corresponding row vanishes on integral K. The kernel of

    J/loc A → pr₂ J/λA

is J₀/(J₀∩loc A). I claim it has order exactly four. Evaluate a tuple in J₀ on g modulo sixteen. Its value lies in 4ℤ/16. If this value is zero, the row kills U₃ modulo eight since it also kills y₁ and all odd rows on U₃ are combinations of R₃,R₇ there, detected by y₁,g. It kills U₂,U₁ and the integral columns. Residual induction and finite duality followed by compactness, applied to the whole tuple with zero dyadic entry, show that it belongs to loc A. The converse is reciprocity. Thus this evaluation embeds the kernel into 4ℤ/16.

For surjectivity write R₇=αR₃+βR₅ on K, possible integrally by the minimal minor above. Reduction on y₁ gives α even. The relation R₇−αR₃−βR₅ defines an element of J₀ whose value on g is four modulo eight by Digits and the vanishing of R₅ on U₃. It generates 4ℤ/16. This proves the claim independently of the choice of the g lift.

Therefore [pr₂ J:λA]=[J:loc A]/4≤4 by the CB64 and AP130 bound in Projection. In particular 4 pr₂ J⊂λA and

    [B:λA] = 8 [J:loc A] ∈ {32,64,128}.

This does not decide the exact remaining index or identify the dyadic lattice with its rationally saturated counterpart.
