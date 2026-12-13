# From one weighted denominator to the full grid

Local deduction for H-004, pending independent review. Use the [AHE14 integral grid](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/3185b14c88e6aaf33e7a283df496f46a78d64ef6/research/arithmetic-hodge-extension/07-frey-shadow-grid-and-certified-density.md) for primitive L+R=H with even gap divisible by 16. Write A=d_L, D=d_R d_H and M=AD=4N. Assume t=L/H≤H^(−κ) for fixed 0<κ≤1. Put X=log H and Δ=max(0,log(H/M)). Suppose there is at least one lift with L<u<H.

## Statement

For nonnegative integers a,b with k=a+b positive and w=H−u, consider the reduced denominator of

    w^k / (H^a R^b).

A weight θ=a/k costs the logarithm of this denominator divided by k. Denote the cost by E(u,θ). Define E_* to be the infimum over all such weights and all admissible L<u<H. There is no bound on k. Put

    U(a,b) = H^a R^b / gcd(H^a R^b, D^k),
    B = min(U(1,0), U(0,1), U(1,1)).

The three choices correspond to the [two ordinary denominators](../009/Result.md) and the [square denominator](../200/Square.md). For sufficiently large H,

    E_* + Δ ≪ 1 + log B,       log B ≪_κ 1 + E_* + Δ.       (1)

Consequently even weights of arbitrarily large degree give no extra subpower range on the entire grid when Δ=o(X). A single lift of subpower normalized cost suffices in this regime.

For the physical conclusion assume also that ℓ=log(16/t) is an integer linear combination of logarithms of fixed positive algebraic numbers, with coefficients O(X), up to error O(H^(−κ)). Write S_min for the actual minimum. Then

    Δ − O(log X) ≤ log⁺(1/S_min),
    min(X,log⁺(1/S_min)) ≪ 1 + log X + E_* + Δ.             (2)

The second estimate is truncated, with the value X used if S_min=0. Its constant also depends on the logarithm data. In particular along any such sequence with E_*=o(X),

    log⁺(1/S_min)=o(X)    if and only if    Δ=o(X).

This is a conditional equivalence of asymptotic estimates. No conductor inequality is assumed in (1) or (2).

## The exact denominator on the progression

The integer v=w/D ranges through the class Dv≡H modulo A. The denominator divides U(a,b) for every lift. The full unbounded progression attains U for all weights at once by taking v≡1 modulo rad(HR), compatible since A is coprime to HR. Attainment in the interior need not hold. For L=49,R=576 the only admissible 0<w<R has v=2 and the complementary denominator is 12 rather than 24.

For an interior witness write w^k/(H^a R^b)=P/Q in lowest terms. Then

    U(a,b)= Q v^k / gcd(P,v^k),    A | Q−P.

The first identity follows by dividing by v^k. The second follows since w,H,R are all congruent to H modulo A, a unit there. As 0<P<Q, we obtain A≤Q. Since v<H/D=HA/M,

    log U(a,b)/k ≤ E(u,θ)+log(H/D) ≤ (1+k)E(u,θ)+Δ.       (3)

Also Δ≤log B+O(1) because U(1,0)=H/d_H, U(0,1)=R/d_R and U(1,1)≥HR/D², with R≥H/2. Since E_*≤log B, the first part of (1) follows.

## Why three grid denominators suffice

For a≥b consider the same formulas with d_G replaced by rad(G), denoting the resulting denominators by V. Then

    V(1,0)^(a−b) V(1,1)^max(2b−a,0) divides V(a,b).

At a prime of H with multiplicity e, the required inequality is

    (a−b)(e−1)+max(2b−a,0) max(e−2,0) ≤ max(ae−k,0).

At a prime of R omit the first term and replace ae by be. Both follow by splitting at e=2 and a=2b. The sum of the two weights on the left is at least k/3. Interchange H and R if b>a. Because U≤V≤4^k U, including the effective dyadic modulus, this proves

    log B ≤ 3 log U(a,b)/k + 3 log 4.                       (4)

The [Lean file](../../formal/GridWeights.lean) checks the local inequalities, the sum of weights and a cross multiplication used in rational transfer. Its [Natural Lean statements](../../natural/Reading/GridWeights.lean) have the same types.

## Removing the dependence on k

Fix an interior lift. For p|HR put e=v_p(HR), s=v_p(w), and let λ_p=θ on H and 1−θ on R. The cost extends continuously to real weights by

    E(u,θ)=Σ max(λ_p e−s,0) log p.

Its Lipschitz constant is at most 2X. Furthermore

    Σ |λ_p e−s| log p ≤ 2 E(u,θ),

because w<R≤H, so the signed sum is nonnegative even after omitting primes outside HR. If Δ≥κX/4 the second part of (1) follows from B≤H. Otherwise

    log rad(HR) ≥ log M−log A−log 4 ≥ 3κX/4−log 4,

since A≤L. Primes with e>K=ceil(8/κ) have total log mass at most 2X/K. Thus the primes with e≤K have total log mass at least κX/4 eventually. Some such prime satisfies

    |λ_p e−s| ≤ 8 E(u,θ)/(κX).

Replace θ by s/e on the H side or 1−s/e on the R side, projecting to [0,1] if necessary. This gives a rational θ₀ with denominator ≤K and E(u,θ₀)≤(1+16/κ)E(u,θ). Apply (3) and (4) to θ₀ and take the infimum. This proves (1) without invoking a transcendence estimate of growing algebraic degree.

## The physical norm

The nearest point gives S_min≤(4KKc/π)M/(2H)≪XM/H by the cusp expansion, proving the first inequality in (2). Here K and Kc denote the complete elliptic integrals. Choose the weight giving B, with degree one or two. For each interior lift the corresponding positive root z of P/Q satisfies z=1−u/H+O(t). The [inhomogeneous logarithm argument](../200/Square.md) with λ=1/(1−z) therefore gives

    S_lift + O(X H^(−κ)) ≥ (BX)^(−C)

uniformly, since Q≤B. Lifts outside (L,H) have norm bounded away from zero. If C log(BX)≤κX/2 the error is absorbed. Otherwise X≪log(BX), which is precisely where the truncation in (2) is needed. Apply (1).

For the [Pell sequence](../200/Square.md), E_*=O(log X) by the explicit witness, so each fixed exponential failure S_min<H^(−ε) forces M≤H^(1−c(ε)) eventually. Thus it would also give a fixed power violation of the abc prediction on the same triples. This does not exclude such failures. The theorem leaves open the size of Δ there, the general case of large E_*, and low dyadic reduction.

Run python3 -B rounds/201/check.py for the [integer controls](check.py) and bash rounds/201/verify.sh for the [formal checks](Print.lean). The analytic proof and the passage to bounded degree are written deductions.
