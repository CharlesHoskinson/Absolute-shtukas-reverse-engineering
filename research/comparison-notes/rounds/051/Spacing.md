# Transcendental contact and a count of exceptional heights

Use [the reduction](Result.md). Unlike the algebraic-limit discussion of [IR32](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/bf461c2862c62f6dc6a759f29eac7e67b190a13c/research/independent/34-sharp-algebraic-approach.md), this argument allows the real accumulation point to be transcendental.

## No contact of order three at a transcendental parameter

Put D=t(1−t). Use the original coordinates. The two functions g=1−E(t)/K(t) and h=1−g(1−t) satisfy the same Riccati equation y′=1/2+(y−t)²/(2D) by [IR30](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/628bd329fae52d59274ebb1dc54757d0c7f721d0/research/independent/32-cubic-hodge-obstruction.md). Their mean is f and half their difference is w. Thus

    2D f′=D+(f−t)²+w²,       D (w²)′=2(f−t) w².

The analytic f is not algebraic over the function field of t. Near zero it is asymptotic to a positive constant divided by log(1/t), by [AHE19](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/3185b14c88e6aaf33e7a283df496f46a78d64ef6/research/arithmetic-hodge-extension/09-exceptional-shadow-separation.md). In a polynomial relation, after removing the smallest common power of t, the lowest power of f with nonzero coefficient at t=0 dominates all other terms. Analytic continuation on (0,1) excludes an algebraic germ anywhere inside. In particular f(t(x))−z(x) cannot vanish identically. There are finitely many zeros on any compact set with t in the interior and z finite. The cusp argument of IR32 excludes small lifts escaping such compact sets.

At a transcendental parameter α the nonconstant rational t(x) is unramified. Use the derivation ∂=(dt/dx)⁻¹ d/dx on the rational function field. Define

    V=2D ∂z−D−(z−t)²,       B=D ∂V−2(z−t)V.

Contact of order at least three makes V agree with w² through the first derivative there. Thus B(α)=0. But B is rational over the algebraic numbers, hence identically zero. Now z,V and f,w² solve the same regular first-order system with the same initial values. Uniqueness forces identical germs, a contradiction. This proves contact at most two. This step uses the second derivative, since a single equality of values and first derivatives would not imply B(α)=0.

## One exceptional branch

Near a fixed zero of order r in the finite x=a/b chart, physical size is comparable to |x−α|^r. For S≤H^(−κ) we therefore have

    |a/b−α| ≤ C b^(−λ),       λ=dκ/r.

At transcendental zeros r≤2. At algebraic zeros r=ℓ<d/2 by [the strict bound](Result.md). Hence λ>1 whenever κ>max(1/2,2/d). The finite set of possible denominator primes comes from IR32. It is essential here.

In each block T≤log b<2T partition the vectors (v_p(b) log p) into boxes of side ηT for fixed η>0 with η times the number of primes less than λ−1. There are boundedly many boxes, independently of T. For b₁≤b₂ in a common box the least common multiple satisfies

    log lcm(b₁,b₂) ≤ log b₁ + ∑_p max(0,v_p(b₂)−v_p(b₁)) log p
                      ≤ log b₁ + |S₀|ηT,

where S₀ is the denominator support. Distinct fractions are separated by at least the reciprocal of this lcm. For large T this exceeds 2C b₁^(−λ). Thus there is at most one per box. Summing over dyadic T gives O(1+log log X) up to height X, with a separate bounded initial range.

## Two exceptional branches

Take a fractional linear parameter v carrying the two exceptional points to zero and infinity over their splitting field. By IR32 it takes values in a fixed group of S-units, and h(v)=log H/d+O(1). By the S-unit theorem on finite generation and the logarithmic lattice description, these units have expressions in fixed generators with exponents O(1+log H). Indeed the finite valuations and archimedean logs are bounded by a constant times the height, and the inverse of the linear map on a lattice basis is bounded on its span. Roots of unity take finitely many values.

At an algebraic zero the target v₀ is algebraic, finite and nonzero. Apply [Matveev in Bugeaud, Mignotte and Siksek, Theorem 9.4](https://arxiv.org/abs/math/0403046) to v/v₀ with the fixed additional generator v₀. The general complex version gives |v/v₀−1|≥c(1+log H)^(−C) unless v=v₀. Equality corresponds to one fixed parameter and can be discarded at large height. The finite contact order gives a bound of the same type for S.

Even when the target is transcendental, apply the same theorem to the ratio of two distinct approximants v₁,v₂ with H₁≤H₂ near that zero of order r. A local coordinate comparison gives

    c(1+log H₂)^(−C) ≤ |v₁/v₂−1| ≤ C′ H₁^(−κ/r).

This holds for any κ>0. Thus log log H₂ ≥ c′ log H₁−O(1), so at sufficiently large heights even a single block T≤log H<2T contains at most one such parameter per zero. This extends the fixed-shadow spacing argument in AHE19 to all two-exception relations, including a conjugate pair of missing points. It still permits an infinite sparse sequence.
