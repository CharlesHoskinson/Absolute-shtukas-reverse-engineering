# Full order of the marked positive moments after ordinary total integration

## Statement on the actual row

Take the positive AT-1 root channel at the marked point x=215/96 of [AP171](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/d7b5a1c8e77d223c73793afb0aead2520bb31c1f/research/additive-period-geometry/105-five-finite-gauge-and-exterior-defect.md), ℓ=1, M=5 or 25. Write u for the marked rational 5-adic unit of the half-nome, so u≡3 modulo 5 and t=5u. On the stated simultaneous splitting atlas, fix the coefficient frame T_i. Use the finite fourth symmetric power, with the actual Kummer factor 1−Z and final twist. We consider one signed row, before reference subtraction, row sums or summing endpoints.

**Theorem.** For each j=1,2,3,4 the jth bottom component of the ordinary total monic trace has order M. This is true already on generic realization after adjoining the coefficient roots and μ_M, with no root of 1−Z adjoined. Hence the ordinary syntomic class also has order M by the trace comparison in [AP164–166](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/d7b5a1c8e77d223c73793afb0aead2520bb31c1f/research/additive-period-geometry/100-finite-power-row-gauge-transfer.md). The same conclusion holds for the negative row separately. By [AP177 §3](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/d7b5a1c8e77d223c73793afb0aead2520bb31c1f/research/additive-period-geometry/110-ambient-blowup-supported-row-transfer.md) it implies order M for each such component in the ordinary supported transfer before forgetting support and total integration.

## The field and the first moment

Take F=Q₅(ζ) with ζ a primitive Mth root of unity. Let L be generated over F by r and the three T_i at the marked point. These are Mth radicals of elements of Q₅, so L/F is Galois abelian of exponent dividing M by the diagonal action on each radical. Choose c=ε r U with U=T_*^((M+1)/2)/u, as in [the split incidence formula](Result.md). Put a=c^M=ε5u, d=1−a and K=F(c).

The classes of a and d are independent modulo fifth powers in F. Indeed rational 5-adic elements which acquire fifth roots in F already have fifth roots in Q₅. Otherwise a root generates a degree five extension (if the degree is smaller, taking norms and using coprimality already gives a fifth power in Q₅). Every intermediate field of the abelian extension F/Q₅ is Galois. A degree five splitting field of this irreducible binomial would contain a primitive fifth root of unity, of degree four, impossible. In Q₅ the valuation of a is one. The unit d differs from 1 in order exactly one, whereas a fifth root would reduce to 1 and its fifth power would be 1 modulo 25. These two tests give independence.

Since K/F is Galois with group in μ_M, it has degree M. Otherwise c^(M/5) would be fixed, making a a fifth power in F. Pick σ∈Gal(L/F) with σ c=ζ c. No fifth root of d belongs to K. Indeed a root y there would have σ y/y a fifth root of unity, hence equal to ζ^(kM/5). Then y/c^(kM/5) lies in F, contrary to independence.

Write x_i=1−cζ^i and H_j=∏_(i=0)^(M−1) x_i^(i^j), setting H₀=∏ x_i=d. The exact shift is

    σ H₁ / H₁ = x₀^M / d.

If H₁=y⁵ in L, then σy/y belongs to K. Indeed each τ fixing K acts on y by a fifth root of unity, and σ commutes with τ and fixes those roots. Thus x₀^(M/5)/(σy/y) would be a fifth root of d in K. This proves H₁ is not a fifth power in L even if d itself becomes a fifth power there.

## Every positive moment and the original frame

Use additive notation for L×/(L×)⁵. The shift on H_j is given by the polynomial (i−1)^j, including i=0 since M is divisible by five. If [d]≠0, applying (σ−1)^j gives (−1)^j j! [d], nonzero for j≤4. If [d]=0, applying (σ−1)^(j−1) gives (−1)^(j−1) j! [H₁]. This too is nonzero. Thus every H_j for 1≤j≤4 is a non-fifth-power. In L×/(L×)^M each has order exactly M. Indeed if H_j^(M/5)=y^M then H_j/y⁵ lies in μ_(M/5), contained in the fifth powers since ζ belongs to L.

Over L the finite étale row splits as the M points S=ζ^i with Z=cζ^i. The actual bottom point η=S⁴ is ζ^(4i), giving the scalar 4i in the Tate basis ζ. By AP171 the jth component of the trace is therefore the Kummer class of H_j times

    binom(4,j) 2^(4−j) 4^j

in that basis for the extra Tate lines. This scalar is a unit modulo five. Generic trace here adds the points, with no division by M, by the monic normalization. This proves the theorem. The proof takes the generic realization of the **integrated** class. It does not separate individual generic point supports inside the complement of a formal tube.

## Consequence for the obstruction program

The AP176 mixed **overlap** and the total trace are different classes. The trace proof uses the actual symmetric fourth coefficient and does not infer any order on the overlap from the order of the total. Even if a Hodge projection vanishes, the ordinary supported class must retain these generic moments. Any candidate logarithmic lift with the specified total trace must reproduce them. This test alone cannot exclude a correction supported on the special fiber or prove that the actual logarithmic lift exists.
