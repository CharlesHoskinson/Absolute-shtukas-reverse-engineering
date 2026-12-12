# Full divisibility at two compact shapes and infinitely many further targets

**Local deduction on [AHE14](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/3185b14c88e6aaf33e7a283df496f46a78d64ef6/research/arithmetic-hodge-extension/07-frey-shadow-grid-and-certified-density.md) and [AHE33](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/fe71dd9a85feb4555cd7dfcdb8b4047f8706126f/research/arithmetic-hodge-extension/19-compact-cm-all-conductor-detector.md).** Use the primitive positive gaps L+R=H with the even gap divisible by 16. Set t=L/H. Each effective divisor d is the odd radical times 1 for an odd gap, 4 at valuation four or 8 at higher valuation. Put M=d_L d_R d_H. For every admissible interior integer u, so d_L d_H divides u and d_R d_H divides H−u, set

    G=gcd(L,u) gcd(R,H−u) gcd(H,u).

Then M divides G. The following integers are nonzero multiples of G.

    D=u²−LH,
    B_a=(a+1)u²−2aLu−Hu+aLH     for every prime power a≥2 and also a=6.

Indeed write X=L−u, Y=H−u, Z=u. Each of XY,XZ,YZ is divisible by G by the three pairwise coprime pair gcds. Now D=−XY−XZ−YZ and B_a=aXY−aXZ+(a−1)YZ. For a=2 this recovers the AHE33 polynomial. The proof below gives a common exclusion, including the new a=6 case at the discriminant −28 target.

## Excluding D=0

Coprimality gives L=r², H=s², u=rs with coprime 0<r<s. Every odd prime dividing s+r divides R and thus H−u=s(s−r), which is impossible. So s+r is a power of two at least four, forcing r,s odd. Since R is even the grid requires 4 dividing s(s−r). But s−r is two modulo four. This also excludes the reflected equality. In the [three-edge reconstruction](../039/Result.md) both eliminants are therefore nonzero for interior u. Indeed multiplying P by M gives (u−v₃)²−(v₁−v₃)(v₂−v₃), and multiplying T by M gives the same expression centered at v₂. A middle center has negative gap product. Exterior lifts still need the fallback branch.

## Excluding B_a=0

Write u=dp, L=dq with p,q positive coprime. The equality gives

    (p−aq)H = dp((a+1)p−2aq).

As d is coprime to H it divides p−aq. Every prime dividing q divides L and hence u, so divides d and then p. Thus q=1. The case p=1 gives u=L, impossible since d_H>1 divides u and is coprime to L. For p≥2 the right side is positive, so p>a.

Put m=(a+1)p−2a, n=m+a, and e=(p−a)/L, a positive integer. Direct substitution gives

    eH=pm,   eR=(p−1)n,   e(H−u)=ap(p−1),   eu=p(p−a).

Every prime dividing n divides a. In fact a prime dividing both n and e divides a² by reducing n modulo p−a. Any other prime dividing n divides R and hence H−u. Since n=(a+1)(p−1)+1 and gcd(n,p) divides a, the assertion follows.

The part of m supported away from a divides a−1. To see this, take a prime ℓ dividing m but not a. It cannot divide p since m=(a+1)p−2a, except possibly ℓ=2 with a odd. For ℓ odd or p odd, ℓ does not divide p. If its exponent in m exceeds that in e, then ℓ divides H, so divides u=pL, contradicting coprimality. Thus its full power divides e, hence p−a, and divides a(a−1)=m−(a+1)(p−a).

When a is odd and p even the preceding argument at 2 would fail. In this case n=(a+1)p−a is odd and m=(a+1)p−2a has valuation one, so its 2-part still divides a−1. This settles the exception.

For a prime power a=ℓ^r, n is a power of ℓ greater than a² since p≥a+1. Thus m=n−a has ℓ-part exactly a and m/a divides a−1. This contradicts n>a².

For a=6 write n=2^i 3^j. Since n=7p−6 is one modulo seven, j is even by the squares modulo seven. Thus 3² cannot divide m=n−6. Also 8 cannot divide m, as i=1 gives n=2 modulo eight and other i cannot give n=6 modulo eight. Hence m divides 60. But p≥7 gives m≥37 and m is two modulo seven, excluding the sole possible divisor 60.

A separate short check for a=6 on 250L≤H<256L uses only p=31 surviving the quadratic inequalities. Then 5H=1271L and 41 divides H, hence u=31L, a contradiction. [Lean](../../formal/FullGrid.lean) checks the two identities with their divisibilities, the last square contradiction and this shorter arithmetic route with explicit support and coprimality inputs. The all-shape and prime-power arguments above are written proofs.

## Real size at the two compact targets

Use f,w₀ of AHE14. Write F₄(t,s)=s²−t and F₇(t,s)=7s²−12ts−s+6t. With K₄=L²−34LH+H² and K₇=256L²−256LH+H² the following hold on the indicated intervals.

| i | t | proximity | lower bound for S_lift |
|---|---|---|---|
| 4 | (1/35,1/33] | abs(K₄) ≤ 16G | πG/(4H²) |
| 7 | (1/256,1/250] | abs(K₇) ≤ 4G | πG/(26H²) |

Indeed Fᵢ(tᵢ,f(tᵢ))=0 at the smaller root of Kᵢ(t,1) by AHE33. Substituting its affine formula into Fᵢ gives K₄(t,1)/36 or −5K₇(t,1)/252 identically. Use the derivative formula

    f′=1/2+((f−t)²+w₀²)/(2t(1−t)).

Starting with t<f<1/2 and w₀<1/3, bound f by the upper endpoint affine value plus the interval width times the derivative bound. This gives f<1/5 and f<3/20 respectively. Reinsert to get f′<4 and f′<18. The derivative of F₄(t,f) has absolute value at most one. For F₇ it is bounded by 6+(11/10)18<250/8. The other root factors in Kᵢ(t,1) have absolute value greater than 33 and 250 respectively including leading coefficients. Thus |Fᵢ(t,f)|≤|Kᵢ|/(33H²) or |Kᵢ|/(8H²). Under the stated hypotheses these are at most G/(2H²). At s=u/H the absolute value is at least G/H². On 0≤s≤1 the s derivatives are bounded by 2 and 13 respectively. Apply the mean value theorem and 1/w₀≥π.

Replacing G by M gives simultaneous criteria and S≥min(1,πM/(4H²)) or min(1,πM/(26H²)) since exterior lifts have size greater than one. Thus on M≥H^(1+ε) in these regions, 0<ε<1, log S≥−(2−2ε)h_F−O(1). The proximity regions can be wider than [Round 38](../038/Result.md), whose square-root estimates can be stronger where applicable. The [examples source](check.py) distinguishing the simultaneous hypotheses have no interior lift, so they do not establish a gain for a small-norm sequence.

## Infinitely many exact real targets

For each prime power a define b_a(t)=(a+1)f²−2atf−f+at. Near zero, f tends to zero and t/f tends to zero by AHE14 and the [integral estimate](../011/Result.md) with x=t giving 1/w₀≤6+4 log(1/t). Hence b_a/f tends to −1. At t=1/2 the value is (a−1)/4. There is a zero τ_a strictly between. Distinct a give disjoint zero sets because the slope in a is (f−t)²+t(1−t)>0. Every choice of zeros tends to zero as a grows by compactness. No algebraicity of these targets is assumed.

On any compact neighborhood in (0,1/2) of such a zero, let C_a>0 bound |b_a′|. For |t−τ_a|≤G/(2C_a H²), the same argument gives S_lift≥πG/(2(2a+1)H²), since the derivative in s of the normalized B_a has absolute value at most 2a+1. This supplies countably many conditional neighborhoods. The constants depend on a. Neither coverage of the critical family nor a uniform degree inequality follows.
