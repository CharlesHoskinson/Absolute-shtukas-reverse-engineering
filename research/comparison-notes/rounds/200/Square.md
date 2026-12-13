# A third denominator at the cusp

Local argument for H-004, pending review. Use the [AHE14 grid and physical norm](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/3185b14c88e6aaf33e7a283df496f46a78d64ef6/research/arithmetic-hodge-extension/07-frey-shadow-grid-and-certified-density.md) for primitive L+R=H with the even gap divisible by 16. Write X=log H, t=L/H≤H^(−κ) for fixed κ>0, ℓ=log(16/t). For L<u<H reduce

    a/b = (H−u)²/(RH).

This is the product of the complements of the two [earlier fractions](../009/Result.md). Its denominator can be much smaller than either of theirs. Explicitly

    b = ∏_{p^e ∥ RH} p^max(e−2v_p(H−u),0).

## Separation

Suppose ℓ differs by O(H^(−κ)) from an integer linear combination of logarithms of fixed positive algebraic numbers with coefficients O(X). Then for some fixed C>0 the physical size of each such lift satisfies

    S + O(tℓ + H^(−κ)) ≥ (bX)^(−C).

In particular b≤exp(o(X)) gives log S≥−o(X), uniformly for a specified subpower cutoff. If b≤H^θ with Cθ<min(κ,1), the bound gives log S≥−δ h_F−O(1) for any 2Cθ<δ<2. This applies to the full minimum when the cutoff holds for all competing lifts. Lifts outside (L,H) have size bounded away from zero by [the cusp estimates](../197/Cusp.md).

Indeed 0<a<b since H−u<R. Put y=u/H and λ=1/(1−√(a/b)). By the [period expansions](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/3185b14c88e6aaf33e7a283df496f46a78d64ef6/research/arithmetic-hodge-extension/09-exceptional-shadow-separation.md), |1−ℓy|≪S+tℓ. Also 1−√(a/b)=y+O(t), so

    |1−ℓ/λ| ≪ S+tℓ.

When the right side is small, λ≍ℓ. This positive algebraic number satisfies (b−a)λ²−2bλ+b=0, so it has degree at most two and height at most polynomial in b, also when the quadratic splits. Subtract λ from the proposed linear combination. The result cannot vanish since exp(λ) is transcendental and the product of powers is algebraic. Apply the inhomogeneous [Baker–Stewart bound, printed p.154](https://www.numdam.org/article/AST_1977__41-42__153_0.pdf#page=3). The logarithm bases are fixed, the compositum degree bounded independently of the lift and coefficient heights polynomial in bX. This gives the stated estimate after dividing by λ≍X and increasing C. The height conversion uses 2h_F=X+O(log X).

## An infinite separation of the denominators

In the ring of integers of Q(√2) put α=3+2√2, β=3+√2, and let a prime denote conjugation. Write

    h+r√2=α^m β^n,    H=h²,   R=2r²,   L=7^n.

There are positive m,n divisible by 16 tending to infinity with conductor N/H≪1/X and an admissible lift satisfying

    X^(−O(1)) ≤ S ≪ 1/log X,      b ≍ X²,

while the reduced denominators of u/H and (u−L)/R are both H^(1/2+o(1)). These comparisons concern the stated coordinates on the same curve. The full minimum tends to zero. A lower estimate for it still needs control of competitors.

Take q=5^j. Choose p≡3q modulo 7, prime to 5, with 1≤Δ=√2 q−p≤40. This is possible since every five consecutive terms in the progression contain just one multiple of five. Target

    ℓ₀=√2 q/Δ,   m₀=(ℓ₀−log 4)/(4 log α),
    n₀=(ℓ₀−log 4)/(2 log(β/β′)).

Choose m,n both multiples of 16, with 5q dividing r and within O(q/log q) of these targets. To see this, map (m,n) to α^(2m)(β/β′)^n modulo 5q. Both factors are units of norm one. Since 2 is nonsquare modulo 5, there are at most 6·5^j such units. The norm-one group has order six modulo 5, and each solution of x²−2y²=1 has five lifts per step since its gradient is nonzero. Membership in the kernel is equivalent to 5q | r, since the conjugate is a unit. Intersecting with 16ℤ² gives index O(q).

A nonzero kernel vector has length ≫log q. Clearing negative powers and denominators gives a nonzero algebraic integer divisible by 5q, with both absolute conjugate values at most exponential in the vector length up to a constant. It is nonzero because β and β′ generate distinct primes above seven while α is a unit of infinite order. Taking the norm gives the claim. A shortest vector has length O(√q) by pigeonhole. Extend it to a lattice basis and subtract a multiple of it from the second vector to bound the parallel component by half the shortest length. The perpendicular component is the index divided by that length. Rounding gives the asserted error.

Now m,n≍q and

    ℓ=log 4+2m log α+n log(β/β′)+O(t)=ℓ₀+O(q/log q).

Indeed (h−r√2)/(h+r√2)=α^(−2m)(β′/β)^n and t=4z/(1+z)² for this ratio z. Thus X≍q and t≤H^(−κ) for some fixed κ>0.

We have h odd and 8|r by reducing the sixteenth powers modulo 8. No rational prime divides both h,r since only seven could and the element is a unit at the conjugate prime over seven. Also h≡3r modulo seven by reduction at β. Put

    u = H−h(r/q)p.

Here r/q is divisible by d_R=8 rad_odd(r) because 5q|r. Thus d_R d_H divides H−u, with d_H=rad(h). Since qh≡pr modulo seven, 7d_H divides u. This is the actual grid. Moreover 4N=7d_R d_H≤7hr/q. As r/h=√(1−t)/√2, we have y=Δ/(√2 q)+O(t), hence L<u<H eventually and S≪1/log q by the full period formula.

We have a/b=p²/(2q²), hence b=q² or 2q². The lower bound now follows from separation. Meanwhile u/H has denominator h/gcd(h,p) and (u−L)/R has denominator 2rq/gcd(hp,2rq), at least r/p. Both have log asymptotic to X/2. For *any* competitor, writing H−u as a multiple of d_R d_H shows

    b ≤ 2 (hr/(d_R d_H))².

Consequently hr/(d_R d_H)≤H^η for sufficiently small fixed η>0 suffices for the full H-004 exponent on this family. No such uniform factorization estimate is assumed or proved. The change of coordinate removes one copy of the forced square factors before measuring the residual multiplicity.

[Exact sample and interval replay](pell.py) takes m=6816, n=8688, q=78125 and p=110482. It checks the specified lift only. The [test](pell.py) gives 0.02352<S<0.02353. The two old denominator bit lengths are 35944 and 35960. The new denominator is 6103515625.
