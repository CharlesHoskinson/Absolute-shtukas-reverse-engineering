# Finite order calculation beyond the separated residues

Use the [Result](Result.md) notation and the [A164 finite basis](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/ad742051d4e3005e7faf8f459f7cb9d446658b93/research/kummer-frobenius/A32/odd-primes.md). A164 already computes the order for d and 2d outside its excluded residues. We give a finite leading-term test **including both kinds of collisions**, then a closed form for the bottom-dominated case. Work at a good p>k+2, M=k+1, d≥M, p∤d. Write v for ord_p with v(0)=∞. Here the symbols X,Z mean the AP65 orientations. Changing signs consistently leaves the orders invariant.

## Only the leading positive terms are needed

Remove row factors R_j=(−1)^(j+1)(k)_j (2d)^j, all units. Write E(x)=(1,x,…,x^k), E(∞) the last unit vector, x=1/d and y=1/(2d). In these coordinates the exact integral basis is S diag(p¹,…,p^M), with columns

    S_i=E(1/i) for 2≤i≤M,
    S₁=E(1)+p^(p−2) η₀^(p−1) E(1/p),

where η₀ is the depth-one unit v_aux/p in A164, unrelated to the sum mark. The correction has minimum order λ=p−k−2≥1. Let C be the bottom parameter of Z **after** the row division, ν=v(C)−M its actual integral bottom order (possibly infinite). Put U=2^k α/k!, T=2d−M and

    X*=−U t E(x),      Z*=3·2^(k−1) U t² E(y)+C E(∞).

By [AP65.1](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/d7b5a1c8e77d223c73793afb0aead2520bb31c1f/research/additive-period-geometry/39-faithful-marked-quotient.md), X−X* has coordinate orders ≥3d, Z−Z* has orders ≥4d. Indeed for the odd series the first omitted index is three. If n is divisible by p then (n−3)d≥(k+1)v(n), since p≥7, d≥k+1. For the even series the input depth is 2d and the same estimate holds with n−2. Set B=diag(p^(−1),…,p^(−M)) S⁻¹. Then

    s = min_i v((BX*)_i),
    b = min_{i<j} v((BX*)_i (BZ*)_j−(BX*)_j (BZ*)_i) − s,
    t_p=b.

To prove exactness, S is unimodular, so X* has order between d−M and d−1 in L. Replacing it by X changes the vector by order ≥3d−M, and replacing X by H=X−rZ changes it by order ≥d. Thus s is exactly the order of H. For the wedge work **before** the denominator matrix. Put w=min(2d,M+ν). After division by p^d and p^w respectively the two leading columns remain independent modulo p, since E(x), E(y), E(∞) are independent (x≠y and k≥2). At least one minor has order d+w. Thus after restoring denominators the least minor has order at most d+w−3. Any error minor has order at least d+w+2d−(2M−1)>d+w−3. This uses H∧Z=X∧Z. Removing the saturated H direction subtracts s and the unit valuation of the reference mark identifies the mixed and pure orders.

In particular the calculation only needs the scaled raw vectors modulo p^(2M−3) after dividing by their respective orders, with S to that precision. A bottom input with v(C)≥2d+2M−3 may be set to zero here. It does not require a decision that an infinite p-adic series vanishes. It does require period precision on C or a lower bound at the stated threshold.

## Closed resonance test when the bottom dominates

Write s' for the order of X in the quotient lattice by the saturated bottom. Assume either p>2k+1 or d is not 1 modulo p. The following formula includes collisions with the other nodes.

* If d avoids 1,…,k modulo p, set A=A'=0.
* If d≡i mod p with 1≤i≤k, put r=v(d−i), A=min(M−i,r), A'=min(M−1−i,r).

Then

    s=d−M+A,    s'=d−M+1+A',    g=s'−s ∈ {0,1}.
    If ν<T then b=ν+g.

In particular for a primitive bottom, the mixed inverse cost disappears exactly at d≡i mod p^(M−i) for some 1≤i≤k in this range. This concerns the order of a unit f-coordinate representative, without any correction to its global indexed lattice.

Here is the computation. For s divide by p^d before applying S⁻¹. With uncorrected columns the coefficients are the Lagrange polynomials at x for nodes 1/j, 1≤j≤M. If d collides with i, the coefficient at i is a unit and all others have order r, giving A. If p>2k+1 the correction has order λ≥k and cannot change the weighted minimum. More explicitly for r≥M−i the entry at i remains a unit and no entry of index j can have weighted order below M−i. For r<M−i the entry at M retains order r. When i≠1, even for smaller p the uncorrected first coefficient already has order r, so the matrix correction changes the answer vector by order ≥r+1. In the no-collision case the last coefficient is already a unit.

For s' project away the last Hodge coordinate. The first M−1 columns of the basis after projection form a basis of the image. Their normalized matrix is invertible modulo p, and the omitted column, multiplied by p^M, is an integral combination of these columns. Repeat the preceding argument with M−1 nodes and correction of order λ+1. The errors from X−X* remain negligible. This proves both order formulas, including i=M−1. By the exterior identity the order of X∧C E(∞) is s'+ν. The analytic part of Z has order at least T. If g=0 this suffices for strict dominance when ν<T. If g=1 then X/p^s reduces on the bottom line, and the analytic part divided by p^T also reduces there or to zero by the last-column denominator. Their wedge gains one digit, again giving strict dominance. This proves the assertion.

## Separated analytic case and doubled collisions

When d and 2d both avoid 1,…,k, the last pair of rows of the unweighted S⁻¹ images has nonzero determinant modulo p for each of the pairs E(x),E(y) and E(x),E(∞). Append those columns to the first M−2 nodes and use Vandermonde. If ν≠T this gives b=1+min(ν,T). At equality the only possible cancellation at the best denominator is on that last pair. If it cancels, the triple E(x),E(y),E(∞) appended to the first M−3 nodes is independent, so the next pair M−2,M must survive since the last entry of S⁻¹E(x) is a unit. Then b=T+2. This recovers the cited A164 result on the stated subrange. For doubled collisions with k<d<p see [Prior](Prior.md) for the confluent formula. The finite test above applies without either residue exclusion.
