# The AP189 correction is the squareclass of 5

> **Sign condition.** Use the [joint check at 5 and 43](phase-review.md) for the global sign.

Assume the actual case 3 and signed roots of [A210](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/ad742051d4e3005e7faf8f459f7cb9d446658b93/checkpoints/CP-A36-strict-714-stable-rank.md), [A238](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/ad742051d4e3005e7faf8f459f7cb9d446658b93/checkpoints/CP-A43-exact-prescribed-boundary-zero.md) and the [AP189](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/d7b5a1c8e77d223c73793afb0aead2520bb31c1f/research/additive-period-geometry/122-order-four-scalar-reference-boundary.md) obstruction calculation. Use precisely A238's normalized β and its α,β characters (−51170,42). In AP189's ordered correction basis (−1,3,5,7,43), the required mask is 4. Thus

    β′ = β + 16 m₃ χ₅ mod 32

has globally exact projected obstruction modulo four. This determines the correction, not a scalar primitive or the A244 digit. The AP189 ambient affine image bound for this mask is 65536.

## Finding the last local sign

The [initial enumeration](mask.py) allows sixteen masks using only the A210 case 3 pairing constraints. In [refine.py](refine.py) impose the actual A238 character pair on the two local generators at each odd prime and on conjugation at infinity. Adding multiples of STEP to the local radical offsets changes β by a coboundary as in A210, hence does not change the obstruction class. The two characters are unchanged as the translation term in the doubled witness is a multiple of χ_cyc−1 acting on a translation vector, whose projections have order dividing two on steps except for the λ inverse step of order two in the projected Y coordinate (4 modulo eight). Equivalently use the global character identity on the actual generators with actual offsets.

For Q as in [Beta](Beta.md), the AP189 obstruction at 3,7,43 and infinity is just the inertia (respectively sign) value of Q₃. The coefficient inclusion from binary H² to constant Z/4 H² is zero there by local duality. All retained cases give zero. At 17 AP189 proves vanishing. At 5 the order-two bit is

    Q₃(I) + F(λ)(Q₁+Q₂)(I) + I(λ)(Q₁+Q₂)(F),

where F and I are normalized unramified and valuation bits, using the tame half-nome. The first term is B4 and the other two are the Hilbert symbol of AP189 (5 is 1 modulo 4). Both answers survive the character test here.

Keep A238's toric frame B₀ diag(1,s), s=1 or 3. Write t for the half-nome, ω for the local primitive eighth root used in the Tate frame. The actual parameters of A₈ and B₈ are t^(1/4) and ω^s t^(−s/4). Use the same twist in both y coordinates. As the [audit](phase-review.md) points out, A238 permits a single extra global sign ε on the quartic μ root. First compute the unsigned ratio at both 5 and 43. The missing quartic sign is

    f₁(B₈)/f₀(A₈) ~ −ω^(−1) if s=1,   +ω^(−1) if s=3.

Indeed the Tate abscissa and logarithmic derivative at A₈ both lead with t^(1/4). At B₈ inversion gives leading terms ω^(−s)t^(s/4) and its negative. The Legendre scaling leads with −1/(4t), with bounded translation as in A238. Thus the f₀ numerator at A₈ leads with t^(−3/2)/16. For s=1 the f₁ numerator leads with ω^(−2)t^(−3/2)/16. For s=3 the −μ term dominates and gives t^(−1)/16. Dividing by the derivative ratio gives −ω^(−1) and −ω^3 respectively, as claimed. No leading terms cancel.

Now f₀(A₈)=Λ₈^(−2) by A238. This fixes the μ quartic phase in the same monomial arithmetic. Its square agrees with the earlier leading phase of f₁(B₈)². At 43 both possible frames exclude ε=−1 by the normalized character pair. Eight configurations survive with ε=+1. This agrees with the independently chosen roots of [RA198](E27.md). At five alone the other sign would flip the bit. With the positive sign at five the eight surviving cases have (s,orientation modulo 8,μ offset modulo 4) equal to (1,7,1) or (3,5,3). The two summands B4 and Hilbert always differ, forcing the bit one. This is the sole nonzero entry. The remaining dyadic obstruction after correction vanishes by AP189 reciprocity. The diagnostic at two in [refine.txt source](refine.py) is a generator value only and is not used as an obstruction bit.
