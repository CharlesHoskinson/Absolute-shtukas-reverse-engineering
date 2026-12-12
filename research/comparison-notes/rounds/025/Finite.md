# First strict level of an indexed fine class

Use the integral mixed coefficient T of [AP70](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/d7b5a1c8e77d223c73793afb0aead2520bb31c1f/research/additive-period-geometry/43-mixed-coefficient-quotient.md) at coefficient prime p, with V=T[1/p], W=V/T and the actual finite ramification set S of [CB98](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a8adec04d058dcc97df31891845b288eeced5bef/research/grh-comparison/91-compact-support-and-jet-determinants.md). Use ordinary positive-degree local cohomology, including the real place at two as in modified cohomology. Put

    A=H¹(G_S,T),    B=⊕_{v in S} H¹(ℚ_v,T),    f=localization,
    A₀=A_tors,     B₀=B_tors,                   Q=B₀/f(A₀).

All integral groups here are finitely generated over ℤ_p. Let z₀ generate the saturated indexed line in A/A₀, so z₀=p^(a_p) z up to a unit in the f=1 convention of CB98. Suppose f(z₀) in B/B₀ is divisible by p^j with j≥1. In the active case this is precisely j≤a_p+t_p, by the off-coefficient rational vanishing on this line. The class x=z₀/p^j in H¹(G_S,W) has exact order p^j and is locally zero. The notation denotes the image of a rational lift modulo the integral image.

Write S_n for the kernel of localization from H¹(G_S,T/p^n) to the direct sum of its local analogues. Use the coefficient inclusion T/p^n→W given by division by p^n. We ask when x first belongs to the **image** of S_n. We do not assume the strict groups inject into the discrete fine group.

## Exact answer including global lift ambiguity

Take a lift α∈A of z₀ and y∈B lifting f(z₀)/p^j in the free quotient. Then τ=f(α)−p^j y lies in B₀. Its class θ in Q/p^jQ is independent of both choices. Choose elementary divisors Q=⊕ ℤ/p^(e_i), and write v_i for the truncated order of the component of a representative of θ, assigning order e_i to zero. Then

    n_min = j + max( {0} ∪ {e_i−v_i : v_i<j} ).

Only v_i<min(j,e_i) contribute positive terms, and those values are independent of the lift of θ. In particular n_min=j exactly when θ=0. In all cases n_min≤j+expord(Q), where expord denotes the logarithm to base p of the group exponent. Equivalently the delay is the smallest exponent of an element of Q lifting θ, measured by the logarithm of its order.

**Proof.** The exact sequence T→V→W identifies the kernel of H¹(G_S,V)→H¹(G_S,W) with the integral image. Primitivity gives the exact order and excludes n<j. At n=j+r a representative is the reduction of p^r α. Any other preimage differs by a boundary from H⁰(G_S,W) in the sequence W[p^n]→W→W with last map multiplication by p^n. These boundaries are precisely reductions of A₀. Indeed lift an invariant w to v∈V. Its integral connecting cocycle g↦gv−v represents torsion, and dividing v by p^n exhibits its reduction as that finite boundary. Conversely every torsion class comes from such an invariant by exactness. This accounts for all finite preimages, including when H² has torsion.

By the coefficient exact sequence an integral local class reduces to zero precisely when it belongs to p^n B. Hence a strict preimage exists exactly when

    p^r τ ∈ f(A₀)+p^(j+r) B₀,

since p^n B∩B₀=p^n B₀. In Q this says p^r times any representative of θ belongs to p^(j+r) Q. In a cyclic component of order p^e, an input of order of divisibility v≥j always works. For v<j it works exactly when v+r≥e. This proves the formula and persistence at every larger level. The proof also constructs a strict representative by solving the displayed torsion congruence for one global correction. Independent local corrections would give an incorrect test.

For instance take Q=ℤ/p⁴, j=2 and θ=p modulo p². The first level is n=5, although the free localization has the required divisibility at n=2. If B₀=(ℤ/p⁴)² and global torsion maps onto the diagonal, equal local errors cancel already at n=2. Looking only at the exponents of the two local groups misses both effects. These are module examples, without an assertion of arithmetic realization. A enumeration over p=2,3 tested 1305 small two-component input tuples for the congruence, including diagonal and zero global images.

## Specialization to the good primes in the preceding families

Assume the good normalization and depth hypotheses of [Round 24](../024/Result.md), with k<d<p, p>k+2 and p∤3D_k, where D_k is the integral marking denominator of AP70. Assume the three AP19 coordinate witnesses have depths prime to p, as in [Family](../024/Family.md) outside its exclusions. Use the actual AP70 two marks D_kη,D_k x_K. Then A₀=0 and a_p=0. In fact pure residual invariants vanish already at p by the Tate filtration with characters 1 through k+1. Hence pure global and matching H¹ are torsion-free. In global pure cohomology the span of η and x_K with coordinate columns (1,1,1) and (a,b,−c) is saturated. The witnesses test integral coordinates and a two-row minor is a unit since the isolated entry is zero modulo p and a different entry is a unit. The mixed long exact sequence adds only a subgroup of H¹(G_S,ℤ_p²), which is free. This proves the assertion on A₀. The indexed exponent follows from the unit cyclic difference and CB41. Consequently the overall delay is the **maximum** of the local delays below, without a global correction.

### Matching place

Let s=d−k−1 and let ν be the order in its own Tate lattice of the normalized bottom constant of Z, allowing infinity. In the notation of Round 24 write H=p^s h₀, h₀ primitive in L, and Z=c₀ h₀+Z′ in an integral splitting of L along h₀. The marked integral span locally is exactly ℤ_pη+ℤ_p H because the orientation change has unit pivot (n_j−n_l)/2 and p∤D_k. The unit valuation on η splits it off. Thus the matching mixed torsion is cyclic of order p^s from the h₀ direction, again using that the added trivial-top H¹ is torsion-free. The integral pure quotient injects with free cokernel into mixed H¹. The localization of z₀ is the class of a unit multiple of Z in this integral quotient: the cyclic basis identity uses only integral coefficients and unit denominators here. Equivalently lift z₀ globally by Z divided by its unit f-value. This observation is necessary to identify its torsion digit.

For any 1≤j≤t_p the matching contribution to the delay is

    r_p = s−ν   if ν<min(s,j),
          0     otherwise.

Indeed the analytic part of Z has L-order at least 2d−k−1>s. The primitive normalized bottom reduces to a unit multiple of h₀ by Round 24, so c₀ has order ν if ν<s and is zero modulo p^s otherwise. Z′ is divisible by p^j in the complement by the free quotient condition. The formula follows from the cyclic test. In particular for the largest j=t_p the delay is max(0,s−ν), since t_p≥1+min(ν,2d−k−1) by [Prior](../024/Prior.md). A primitive bottom at d>k+1 therefore forces delay s even if j=1. At d=k+1 there is no matching delay.

### Other places

For v≠p the mixed localization of α on this indexed line is torsion by [CB51](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a8adec04d058dcc97df31891845b288eeced5bef/research/grh-comparison/30-dual-reciprocity-and-relaxed-selmer.md) and CB98. Use τ_v=f_v(α) in the full integral mixed H¹ torsion and apply the same elementary divisor test. Its free part being zero does not allow it to be dropped. The group can be computed from H⁰(ℚ_v,W) modulo the image of H⁰(ℚ_v,V) by the connecting map. Equivalently for a purely cohomological calculation use the torsion of the local integral pure H¹ modulo the two integral marks, **taking torsion after forming that quotient**, since the remaining trivial-top term is torsion-free. At infinity and odd p the local H¹ is zero.

For an explicit upper check at an off-coefficient Tate prime v, the rational pure local line is generated by η. If α comes from an integral indexed combination β as above, subtract its isolated coordinate times η from β. This kills the rational localization by AP19 and CB51 and changes nothing in mixed cohomology. Thus the relevant torsion element is the image of a pure torsion class. After passing to a split Tate field of residue size q_v and degree ≤2, its order divides the p-part of

    ∏_{i=1}^{k+1}(q_v^i−1).

Indeed rational invariants vanish, and Frobenius minus one on the pure lattice has this determinant up to a unit by the Tate filtration. The adjugate kills the discrete invariants by that determinant. Transfer back costs no p for odd p. This bounds the delay by the corresponding valuation and gives zero if the product is a unit. It does not replace the exact element test when the product is divisible by p or at potentially good places. No uniform vanishing of these other local errors is assumed.

The general formula applies without good normalization, including p=2 with the actual real local term. It separates the free boundary index in CB98 from the precision required for a strict finite representative, as in the distinct explicit example of [CB86](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a8adec04d058dcc97df31891845b288eeced5bef/research/grh-comparison/71-strict-precision-prime-range-and-entropy.md).
