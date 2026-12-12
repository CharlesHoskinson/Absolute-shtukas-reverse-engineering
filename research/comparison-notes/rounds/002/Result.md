# Round 2 — Trading endpoint precision for denominator allowance

The [first round](../001/Result.md) treated two separate repairs. This round optimizes over a mixture of partial endpoint precision, bounded denominators and a restriction on the original Hodge value. The price is a specified accounting convention. We have not deduced this convention from a geometric norm. Use the same frames and notation as [the local interpolation proof](../../phase2/frobenius/result.md).

## An exact local calculation

Fix p≥5, d=v_p(x)≥1, y=x^p, z=1−(1−x)^p, a=pd, b=d+1. The two distances from x have order d and the endpoint separation has order b. Let 0≤e≤2a and 0≤f≤2b be retained exponents. Choose T with p^t T integral in Z_p[[X]], t≥0. Require T−R at y and z to have valuations at least e and f, respectively. Keep the original reduced requirement T(x)≡R(x) modulo p.

**Claim.** The set of possible T(x) is precisely R(x)+p^g Z_p, with

    M=max(e,f),  m=min(e,f),
    g=max(1,min(2d−t, M, d+max(−t,m−b))).

Proof. Subtract R and multiply by p^t. Divide the resulting series by (X−y)(X−z), leaving an integral affine remainder C+D(X−w) with w the endpoint of larger requested exponent. To see division directly, subtract the value at w, factor X−w, and do the same at the other endpoint with the quotient. These evaluations converge because both points are in pZ_p. The coefficients C,D are independent subject to C∈p^(M+t) and D∈p^max(0,m+t−b), since the second comparison has the weaker precision. At x the unrestricted remaining multiple contributes exactly p^(2d), and the slope term adds d to its order. Any one of these ideals can be realized by its own generator times an arbitrary integer. Divide by p^t and intersect with pZ_p to obtain the claim.

## Sharp minimum under explicit charges

Measure dropped endpoint layers by λ=2a−e+2b−f, the denominator allowance by t, and the remaining index relative to the reduced lattice by g−1. Then

    λ+t+g−1 ≥ 2d−1.

Indeed M≥2a−λ, m≥2b−λ, so the third term of the inner minimum is at least d+b−λ = 2d+1−λ. The inequality follows, including the truncation at 1. Full endpoint precision with t=0 attains the minimum. Keeping both endpoints exact and allowing t=2d−1 gives g=1, attaining the same cost entirely as a denominator allowance. For a specified original C with h=v_p(C−R(x))≥1 the least t at full precision is max(0,2d−h). One attains it by adding (C−R(x))(X−y)(X−z)/((x−y)(x−z)) to R.

The charge t is a denominator **bound on a series**, not the determinant index of a chosen finite-rank lattice. This round assigns the same weight to each lost endpoint layer, denominator layer and layer of base restriction. It therefore applies whenever a proposed proof needs to pay at least these amounts, separately. It makes no claim about a construction that can cancel charges across these three categories or that controls a single arithmetic point without charging for the entire restriction of its lattice.

## Single-point and all-coefficient versions

For a single reduced lift ignore the base index and demand feasibility for that particular value. The same calculation gives the exact minimum of λ+t as max(0,2d−h). The normalized Legendre comparison is C=4(1+x)−12w, with w the translated splitting point in that gap frame. Since R(x)≡4−2x mod p^(2d), h truncated at 2d equals the valuation of 2w−x truncated at 2d. This truncated valuation equals that of F′(u) for F(U)=U(U−L)(U−H). In the proof of the [derivative criterion](../../phase2/Report.md), if the translated value v has order below d the first term has that same order and the other term has larger order. Otherwise the second term vanishes modulo p^(2d). This proves the valuation assertion, including all partial depths.

Consequently the exact multiplicative single-point price is

    J = B² / gcd(B², F′(u)),

where B strips 2,3 from LRH. The audit's residual_modulus column therefore measures an optimized price, not just pass/fail. Because 0<|F′(u)|<H² one has J>B²/H². In particular on families with B≥H^(1+η) for fixed η>0 this forces log J > 2η log H. The fixed-place theorem alone does not imply this stronger hypothesis. For the entire base lattice, the sharp product over all p≥5 equals B²/rad(B), recovering the Phase 2 price even with arbitrary mixing. All statements are local products of indices or allowances. A single globally defined series with those bounds has not been constructed.

## Checks

[Exact checker](check.py) cross-compares the local formula with determinant indices in 219,030 precision settings. In the integral scaled coordinates the projection to the endpoint pair has lattice index exponent min(b,e+t,f+t). With the base evaluation added, the Vandermonde determinant and the endpoint error columns give exponent min(b+2d,e+t+d,f+t+d,e+f+2t). The difference is the base fiber exponent before removing t and imposing the reduced condition. This independently computes the same finite-index formula.

For each of the 2,442 interior lifts through H=2^22 the checker recovered J from the local midpoint conditions. Of these, 2,394 have J≥H. The smallest J is 5 at (L,R,H,j,D)=(1,80,81,7,27). The minimum real-size lift from the previous grid needs J=3504671181956140625. These tests do not establish uniform single-point growth.
