# Derivatives on the scaling tower

**Conclusion.** With the prescribed AHE29 derivative on the roots, compatibility with every adjacent map starting at level zero is equivalent to

    ∂₀t₀ = 0,    ∂ⱼtⱼ ∈ p^(v−1) (tⱼ)      for every j≥1.

The choices at positive levels are independent. Requiring the square-zero pushout to carry the *given* differential kernel via its specified identification forces zero action on t at normal order one. Transition compatibility alone can delay horizontal splitting by one level, and never by more.

## Fixed data and individual choices

Use [round 016](../016/Result.md) with odd p, M=p^n, r^M=p, b=r^v and k≥1. Write Tⱼ=T(j,k), Iⱼ=(tⱼ) and S=Tⱼ/Iⱼ. Work on the root DVR O or the parameter disk O[[z]]. Keep the same base derivative and the same integral AHE29 formulas on V,W at every level. In particular ∂a=p^h c a, ∂V=λV with Mλ=p^h c, and ∂W=−νVW/(1−bV) with Mν=bλ. This fixes the ambient lifts even though the torsion equations alone need not fix them. The statements on the disk specialize to evaluated derivatives with the same jet convention.

The two monic equations give the rectangular basis V^i W^d over the truncated t ring. Consequently the p^v-torsion in Tⱼ is precisely Iⱼ, with each positive t power carrying a free rectangle over the base modulo p^v. For Qⱼ=∂ⱼtⱼ the relations require

    p^v Qⱼ=0,    p^j Qⱼ=0.

The second follows by differentiating V^M=a(1+p^j tⱼ). They suffice since Qⱼ∈Iⱼ also ensures tⱼ^k Qⱼ=0. Thus Qⱼ belongs to p^max(v−j,0) Iⱼ. In particular Q₀=0, consistent with t₀=f/a and ∂f=p^h c f. This uses the full moving parameter a, not a frozen f.

## The adjacent transitions

Let φⱼ:Tⱼ→Tⱼ₊₁ fix V,W and the base and send tⱼ to p tⱼ₊₁. This is a ring map and induces the identity on S. It is differential precisely when

    p Qⱼ₊₁ = φⱼ(Qⱼ).

The first step gives p Q₁=0. If p Qⱼ=0 then the rectangular basis gives Qⱼ∈p^(v−1)Iⱼ, and φⱼ(Iⱼ)⊆p Iⱼ₊₁. Thus φⱼ(Qⱼ)=0 and p Qⱼ₊₁=0. Conversely these conditions suffice on every generator. This proof includes v=1, when all of Iⱼ is killed by p. It works for every normal order k and also for compatible normal truncations by taking the Qⱼ as formal series with zero constant term. Equivariance for W↦Wξ with ∂ξ=0 further requires W-degree zero in Qⱼ. It permits every scalar example here.

The proposed action p^(v−j)tⱼ for 0<j<v can therefore appear in this tower only at j=1. Direct compatibility with the level-zero map t₀↦p^j tⱼ tests only p^j Qⱼ=0 and is weaker than adjacent compatibility. If one starts at a later level the induction must start from its chosen Q, so the same conclusion need not hold.

## What a differential square-zero pushout specifies

At k=1, [AKS38 §2](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a8adec04d058dcc97df31891845b288eeced5bef/research/grh-comparison/105-total-cartier-base-linear-and-multiplicative-correction.md) identifies the kernel J with S/(p^v) in the f frame. [AHE29 §§1–2](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/3185b14c88e6aaf33e7a283df496f46a78d64ef6/research/arithmetic-hodge-extension/16-horizontal-cartier-residue-correction.md) gives the additional connection term p^h c on f. In the t₀=f/a frame the two logarithmic derivatives cancel. Thus J has the induced strict derivative in the t₀ frame.

For a pushout fixing this differential module J, multiplication by p^j is horizontal. One explicit construction is the ring of pairs (x,m)∈T₀⊕J with product (xy, x̄ n + ȳ m) for pairs (x,m),(y,n), modulo the ideal of (i(u),−p^j u) for u∈J, where i(u)=t₀u. The componentwise derivative descends since i and multiplication by p^j commute with the derivatives. The map (x,m)↦φ₀ⱼ(x)+tⱼm identifies the quotient with T(j,1), by the induced identities on S and on the new kernel. Here φ₀ⱼ is the composite from level zero. The image of (0,1) is tⱼ, hence ∂ⱼtⱼ=0. This is forced by requiring the new kernel inclusion to be differential with that given frame and connection.

For Qⱼ=tⱼqⱼ at order one the new kernel instead has derivative ∂_S+qⱼ in its tⱼ frame. A map from the original kernel by p^j can still be horizontal since p^j qⱼ=0. One has changed the target differential module. The underlying algebra pushout in AKS38 does not by itself prescribe this additional datum. At higher order even fixing the order-one kernel connection only forces Qⱼ≡0 modulo tⱼ². For example p^(v−1)tⱼ² survives at k≥2. Choosing the horizontal normal parameter under differential base change at all orders is sufficient to recover the round 016 action. No necessity of that choice for the upstream supported comparison is inferred.

## A sharp bound on the change in the splitting threshold

Let j₀ be the round 016 algebra threshold at normal order k. Below it no horizontal algebra section exists. At j₀ the horizontal-coordinate construction provides a section for Q=0. Its composite with φⱼ₀ gives a horizontal section at j₀+1 for any compatible tower: this single map is differential even if the source action is reset to zero, since pQⱼ₀₊₁=0. The composite remains a section over S and preserves the second-root symmetry. If j₀=v the trivial section at v already works independently of Q. Thus the threshold lies between j₀ and min(v,j₀+1). This reasoning requires no compatibility of a chosen family of sections below its first splitting level.

**Example attaining the extra level.** Take M=p, n=1, v=p, b=p, k=1, a(z)=1+z, h=1 with base derivative p∂_z. Then λ=ν=1/(1+z) are integral, and j₀=1 by round 016. Choose Q₁=p^(v−1)t₁ and Qⱼ=0 for all other levels. This is an equivariant differential tower. For any algebra section at j=1 write the image of the strict V as V+t₁X with X in S/(p^v). Its Mth power must equal a, so

    p(a+V^(p−1)X)=0 in S/(p^v),    X=−V+p^(v−1)Y.

The same identity holds on a moving first jet because the algebra section equations are imposed throughout the input jet. Horizontality on V would give

    (∂_S−λ)X+p^(v−1)X=0 in S/(p^v).

The first term is p^(v−1)(∂_S−λ)Y. In its W-degree-zero part the coefficient of V vanishes modulo p after removing this factor: the coefficient derivative is p∂_z, the variable derivative on V is λV and all other monomials in that component stay in their own V degrees. Other W degrees cannot enter. But the second term contributes −p^(v−1)V, nonzero modulo p^v. This contradicts horizontality even at the evaluated first jet with a moving algebra section. The argument needs no equivariance of that section. Level two works by the transition, proving sharpness. The example is an explicit unit deformation in the coherent model, without an identification with a geometric endpoint.

## Checks

A integer test enumerated the scalar transition recurrence for p=3,5 and v=1,2,3 through level v+2. For v>1 it checked that every scalar X with p(1+X)=0 modulo p^v retains the nonzero p^(v−1)X obstruction after adding any p·p^(v−1) derivative term. These checks supplement the rectangular-basis proof and the coefficient argument.
