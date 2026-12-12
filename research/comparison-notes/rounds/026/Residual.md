# A finite sufficient test for saturation after removing the marks

Use [Reduction](Reduction.md) and [Rank](Rank.md) with an active odd p>k+2, even k≥4, the actual pure lattice T=Sym^k T_p E(1), V=T[1/p], Tate dual Tᴰ and residual pair F=T/p, Fᴰ=Tᴰ/p. Assume the local Tate description at p and the local dimensions and duality inputs of [CB51](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a8adec04d058dcc97df31891845b288eeced5bef/research/grh-comparison/30-dual-reciprocity-and-relaxed-selmer.md) and [CB63](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a8adec04d058dcc97df31891845b288eeced5bef/research/grh-comparison/38-selmer-ranks-integral-defect.md) on the stated S. Write N for the number of active finite places including p. All sums over off-p places below are over finite v in S other than p. Modified real terms vanish at odd p.

The target is saturation of J=λA+B_P in B, where B_P=B∩P is the **saturated** local marked plane. Since P lies in the rational image of λ, saturation implies m=0 in Reduction for every admissible w. We give sufficient conditions. Failure to certify saturation does not determine m for any particular w.

## Test using residual groups only

Compute over the residual field

    g = dim H⁰(G_S,Fᴰ),
    E = Σ_{v≠p} (dim H⁰(ℚ_v,Fᴰ) − δ_v),
    Y₀ = ker[H¹(G_S,Fᴰ) → ⊕_{v≠p} H¹(ℚ_v,Fᴰ)],

where δ_v=1 at an active Tate place and zero otherwise. Thus Σ δ_v=N−1. Compute h₀ as the rank of the pairing of loc_p Y₀ against the image of B_P/p in H¹(ℚ_p,F). A lower bound suffices, including zero or the rank using just the reductions of known integral marked vectors. Set

    y_min = max(0,k/2−(N−1)).

Then the following entirely finite inequality suffices for saturation:

    dim Y₀ + E − g − h₀ ≤ y_min.                            (1)

In particular if g=E=0 and Y₀=0 the conclusion holds. Simply discarding E would overlook possible excess invariant dimensions away from p. The bound y_min may be replaced by any proved lower bound on y=dim Y of Rank. This uses no assumed vanishing of the rational fine groups.

## Sharpening with local torsion data

For each off-p place put

    D_v = image[H¹(ℚ_v,Tᴰ)_tors → H¹(ℚ_v,Fᴰ)],
    Y₁ = {c in H¹(G_S,Fᴰ) : loc_v c belongs to D_v for every v≠p}.

Let h₁ be the corresponding rank against B_P/p at p. Define the saturation defect count

    t(J)=rank J − dim image(J→B/pB).

This counts the positive elementary divisor exponents, without their multiplicities in length. Then

    0 ≤ t(J) ≤ dim Y₁ − g − y − h₁
             ≤ dim Y₀ + E − g − y_min − h₀.                 (2)

Consequently dim Y₁−g−h₁≤y_min is a sharper sufficient certificate. For the good-depth cases of [Round 24](../024/Result.md), one may use η and the divided H/p^(d−k−1) when they form the primitive basis described there. The undivided marks alone can miss a rank. In general compute B_P by saturation or use a lower bound on h₁.

The spaces D_v require only finite additional local data. The invariants of Vᴰ/Tᴰ modulo the image of (Vᴰ)^{G_v} map isomorphically onto the finite torsion of H¹(ℚ_v,Tᴰ). Their dimension after reduction is exactly dim H⁰(ℚ_v,Fᴰ)−δ_v by the invariant coefficient sequence. Concretely stack g_i−1 on Tᴰ for local Galois elements until the common rational kernel has dimension δ_v. Such a finite stack exists by finite dimension. A largest nonzero Smith exponent bounds the denominator of every discrete invariant modulo rational invariants, since the stacked equations require integral values. Use exponent zero for an empty nonzero block. Compute the full invariants at this bounded level, form their integral connecting cocycles and reduce modulo p. This obtains D_v, including when a residual invariant only contributes through a higher-order lift. The coarse test (1) needs no such lift computation.

## Proof

At p the graded characters of F have exponents 1 through k+1. They have no invariants, so neither do global F nor local F at p. The dual has the invariant line from the top quotient, with all other graded characters nontrivial modulo p. Thus the local residual dual invariant dimension is one, equal to its rational value. The integral primal H¹ groups globally and at p are torsion-free. At p the reduction B/p→H¹(ℚ_p,F) is an isomorphism since local H²(T) has no p-torsion by duality and the dual invariant calculation. Its dimension is k+2.

Write f_D for the dimension of the residual dual kernel at **all** places. Finite Poitou–Tate and the global Euler characteristic give

    dim H²(G_S,F)=f_D+N+E−g,
    dim H¹(G_S,F)=k/2+1+f_D+N+E−g.

Indeed the map from the sum of local H² groups onto the dual of the global dual invariants is surjective. The local dimensions sum to N+E by local duality. The negative real eigenspace of F has dimension k/2+1.

Let C_v be the image of integral primal H¹ in H¹(ℚ_v,F). Then C_v^⊥=D_v. Integral primal classes pair trivially with integral dual torsion since the local integral Tate trace is torsion-free. The codimension of C_v is dim H²(ℚ_v,T)[p], equal to dim D_v by local duality and the invariant sequence. In detail the discrete dual invariants have divisible part of corank δ_v and finite quotient H¹(ℚ_v,Tᴰ)_tors, so their Pontryagin dual has precisely that finite part dualized as torsion. This argument retains the torsion on both sides of the local pairing.

Define X as the kernel of the residual primal map to

    H¹(ℚ_p,F) ⊕ ⊕_{v≠p} H¹(ℚ_v,F)/C_v.

This target has dimension k+2+E. Its dual is the local dual group at p together with the D_v away from p. By finite Poitou–Tate the annihilator of the image is the localization of Y₁, of dimension dim Y₁−f_D. Subtraction gives

    dim X=N−1−k/2+dim Y₁−g.

Residual integral global classes in the kernel of λ modulo p inject into X. At p the local reduction is exact as above, and off p every such class satisfies the defining integral-image condition automatically. No assertion that every element of X lifts globally is needed. By Rank the rational nullity of λ is N−1−k/2+y. Hence

    t(λA)=dim ker(λ mod p)−dim ker(λ over ℚ_p)
          ≤ dim Y₁−g−y.

The reduction of λA pairs trivially with loc_p Y₁ by global reciprocity and C_v^⊥=D_v. Adding B_P therefore increases residual rank by at least h₁ while leaving rational rank unchanged. This proves the first upper bound of (2). Finally Y₁/Y₀ embeds into ⊕ D_v, h₁≥h₀, and y≥y_min since the global rational dual dimension is k/2+u and its off-p localization has rank at most N−1. This proves (1) and (2).

## Checks and limits

At weight four with at least three active places, y_min=0. If E=g=0 and the one-dimensional Y₀ pairs nontrivially with a primitive divided mark, (1) still succeeds. An extra residual invariant at a single off-p place would remove this certificate unless further data improve the bound. These are dimension examples, not computations of actual global Selmer groups. A integer check verified the cancellation of f_D and E in the displayed dimension subtraction on 181440 parameter tuples. The arithmetic claims depend on the cited duality and local hypotheses. No residual rank has been assumed for the growing family.
