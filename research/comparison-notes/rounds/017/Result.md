# Round 17. Can a different section absorb a change in the derivative?

## Setup and result

Use [Round 16](../016/Result.md), over O[[z]], with 0<j<v and k≥1. Assume the multiplicative threshold there holds. Write β=v/M, M=p^n, and L=max(n,2n−β). Keep the prescribed root derivatives of [AHE29](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/3185b14c88e6aaf33e7a283df496f46a78d64ef6/research/arithmetic-hodge-extension/16-horizontal-cartier-residue-correction.md), with base derivative H=p^h θ for θ a unit multiple of ∂_z. Thus λ=H(a)/(Ma), ν=bλ/M are integral. Allow a scalar rule

    D t=d(z,t) ∈ p^(v−j)t O[[z]][t]/(p^v t,t^(k+1)).

This describes every choice in the base coefficient ideal (t) compatible with the prescribed root formulas. Indeed differentiating the first equation requires exactly p^j d=0. Positive coefficients have annihilator p^v. We impose no grading on the section. We use p-orders in the free rectangular basis with ord(p)=1, so fractional bounds mean r-ideal membership.

**Scalar reduction theorem.** Assume h≥n and ord(λ)≥n when β<n. For β≥n neither bound is needed. There is a horizontal algebra section exactly when some scalar polynomial u=t+p^(v−j)F, F∈t O[[z]][t]/t^(k+1), satisfies in the torsion-free base truncation

    ord(Du) ≥ v−j+L.                                                    (1)

Use any lift of d in p^(v−j)t. Here order means the least coefficient order, infinity for zero. The threshold is at most v. The same answer holds with second-root equivariance imposed. The freedom to vary the section is essential.

## Proof

Work in the constant family C=S[t]/(p^v t,t^(k+1)) with the same rule on t. As in Round 16 a section gives an isomorphism C→T fixing t, and horizontality makes its inverse differential too, since d is scalar. Write the inverse images of the moving generators as VR,WY. Then

    R^M=1+p^j t,   Y^M=(1−bVR)/(1−bV),
    DR=0,           DY=G(R)Y,
    G(R)=ν V (1/(1−bV)−R/(1−bVR)).

The canonical binomial roots R₀,Y₀ from Round 16 can be evaluated at u. The first power equation holds since p^j u=p^j t in C. Compute their derivative defects before reduction, using formal rational series and then truncating. Multiplication by Du preserves the t filtration in the chain rule. The defects are

    p^(j−n) R₀(u) Du/(1+p^j u),
    −p^(j−2n) bV R₀(u)Y₀(u) Du/((1+p^j u)(1−bVR₀(u))).

All remaining factors after the indicated scalar and Du are units. This proves sufficiency with equivariance.

For necessity use arbitrary lifts with constant terms one in S[t]/t^(k+1), extending D with the chosen lift of d. The first root correction in Round 16 gives X=R−R₀(t) in p^(v−n)t. Let A be the scalar coefficient of R in the rectangular basis. Projection onto that coefficient commutes with D, because the W-degree is preserved and the V-powers at W-degree zero are diagonal. Thus DA has order at least v. Put

    u=(A^M−1)/p^j.

This has the required shape since A−R₀(t) lies in p^(v−n)t and raising their ratio to M increases the order by at least n. Indeed for odd p, taking the pth power of a unit in 1+p^s(t), s≥1, increases that precision by at least one. Since Du=p^(n−j) A^(M−1) DA, this already proves (1) for β≥n.

Suppose β<n. Here h and ord(λ) are at least n. The scalar equality DA=H A+d∂_t A and H A=H(A−R₀(t)) of order ≥v imply ord(d)≥v−j+n, since ∂_t A has constant coefficient p^(j−n) times a unit and all its coefficients are divisible by p^(j−n). In this argument we use the representative of degree ≤k for A. In particular d is divisible by p^n.

To preserve the precision lost by dividing by M, work before reduction. Let E be the unique normalized rational Mth root of

    Y^M (1−bV)/(1−bVR).

Its input differs from one by p^v t, so E−1 belongs to p^(v−n)t by the same binomial bound. Logarithmic differentiation gives the exact identity

    DY/Y − G(R) = DE/E − bV DR/(M(1−bVR)).                            (2)

Project after multiplying by (1−bVR)/V. The scalar projection of (V^(-1)−bR)DE/E vanishes modulo p^v. Indeed DE is divisible by p^(v−n), and its W-degree zero part by p^v, since H, d and λ have order at least n there. Replace E^(-1) by one and R by R₀(t) in that product modulo p^v. The errors have order ≥2(v−n)≥v, because v≥2n. To see this last bound, if v<2n then β<1 as M>2n, contradicting j≥2n−β and j<v. The remaining multiplier has W-degree zero. The left side of (2) is zero modulo p^v by horizontality. Hence b DA/M has order ≥v, exactly the extra precision needed for (1). This projection allowed arbitrary root-dependent corrections.

## A coefficient test

Write d=p^(v−j)g and m=v−j. The criterion becomes

    g + p^h θF + p^m g ∂_t F ≡ 0 modulo order L.                        (3)

For h≥L the factor 1+p^m ∂_t F is a unit. Thus ord(d)≥m+L is necessary and sufficient. For any h>0 the choice g=t is impossible by reduction modulo r whenever the theorem applies. Even without bounds on λ, the scalar projection from the first equation alone gives (3) modulo order n, so this last exclusion holds for every h>0. At h=0 see [the disk test](Boundary.md).

This is a statement about the specified normal family. No assertion about a mandatory scaling on the higher supported objects is involved.
