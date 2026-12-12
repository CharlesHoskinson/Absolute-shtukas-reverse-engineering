# The different of the division fiber

**Written argument pending review.** We use the standard elliptic scheme facts that [N] is finite flat of degree N², pulls an invariant differential back to N times itself, and that a rational point extends over a good discrete valuation ring by properness. Here [N] denotes multiplication and all fields have characteristic zero. We keep the normalization of [SC3](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/210d3f6b29e9a9ea9c405e9a4d971d7fd49bd43b/research/independent/second-construction/central.md).

## Local bound

At a place v of F put n=ord_v N and c_v=0 except for c_v=2/3 above two and 3/4 above three. For **every** field factor of the division fiber with ramification index e and different exponent d,

    d/e ≤ n + c_v,      d ≤ e n + e − 1.

At good reduction use the finite flat fiber of [N] over the section P. Its order has trace dual N^(−1) times the order. To see this one may pass to the completed strict henselization, which preserves the ramification data. At each special preimage choose local parameters on source and target centered at lifts with target center P. The pullback of the target parameter is a power series of finite positive order modulo the uniformizer, by finiteness. Weierstrass preparation gives a monic distinguished polynomial times a unit. In the fiber the derivative of the polynomial generates (N), since parameters give unit multiples of invariant differentials and the derivative of the unit factor contributes zero there. The trace dual of a separable monic order is generated over the order by the reciprocal derivative. Indeed the trace of x^i divided by the derivative is zero for i below degree minus one and one at degree minus one, by interpolation, giving a unimodular paired power basis. The trace dual of the normalization is contained in this order dual, hence in N^(−1) times the normalization. This gives d/e≤n.

For the model y²=x³+1 at two adjoin u³=2 and set x=u²X, y=1+2Y. The equation becomes Y²+Y=X³. At three adjoin u⁴=3 and set x=u²X−1, y=u³Y. The equation becomes Y²=X³−u²X²+X. Both are smooth modulo the corresponding prime by the linear derivative on the affine chart and smoothness at infinity. The local extension has tame index t≤3 or t≤4 respectively. For any factor of the compositum with a division field, compute the different over the original base through the two towers. Dividing by total ramification index gives at least d/e through the division field, and at most (t−1)/t+n through the good field. This proves the first bound. The second follows by integrality since c_v<1. Thus

    Δ(B/F) ≤ log N + (2/3)log 2 + (3/4)log 3.

The first bound also applies at good primes dividing N where étaleness of [N] fails.

## Unit calculation at good reduction, even above N

At v away from six the divisors in SC3 (1) extend on the smooth elliptic model even when v divides N. Here is a check of the vertical coefficient. For each l≥1 let ψ_l be normalized by leading term l at the origin in the convention of SC3. Up to a sign the rational functions satisfy for l≥2

    x − x∘[l] = ψ_{l−1} ψ_{l+1}/ψ_l².

Indeed x(P)−x(Q) has diagonal and antidiagonal zeros and double poles at the two origin divisors, by the degree-two quotient map. Pull back along (1,[l]) and compare leading terms at O to fix the constant up to sign. At the generic point of the special fiber the left side is a unit. The morphism [l] there has degree l² and cannot preserve the degree-two function x. Hence the vertical orders of ψ_l form an arithmetic progression. The first two vanish by ψ_1=1 and ψ_2=±2y. Since the special fiber is irreducible, there is no vertical correction. This argument concerns the divisor on the total space, even if special torsion sections collide.

Consequently at a good v with P away from D on reduction, f_N(Q) is a unit on every division factor. The horizontal divisor formula follows by flat pullback of the origin divisor and the equation for x. In particular s is zero in the [character calculation](Block.md) off D. This last fact saves a possible extra log radical of N in the upper estimate.
