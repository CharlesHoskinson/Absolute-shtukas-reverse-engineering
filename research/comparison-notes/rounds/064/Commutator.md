# Exact precision loss for corrections transferred from the contact DVR

Local deduction pending review. Work on the generic integrated j=1, depth-two projection S of the primitive homogeneous mark. At full precision we assume the fixed split theta formulas of [Round 61](../061/Theta.md) and [Marks](../061/Marks.md), including the unit eigenvalue on the zero-sum mark. This is a reconstruction input. [IR41](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/31134a40579252a4a70c6bebb61b771dc4203038/research/independent/43-marked-trace.md) itself asserts the reduced test.

For M=5^n, among corrections pulled from the regular contact DVR of [Transfer](Transfer.md), the **least loss is n−1**. That is, 5^s S for 0≤s<n is in the projected image precisely at s=n−1. The same necessity holds for any sum of restrictions of rational weight-two classes. Proof of sufficiency is the explicit transfer. Here we establish necessity.

## A test on the radical tower

Use K, L_n and L′ of [Kernel](../063/Kernel.md). Identify the first twist by ζ_n. A class from H¹(Q₅,Z/M(2)) becomes a multiplicative Kummer class from F_n=Q₅(ζ_n) upon restriction. Its valuation in L_n is divisible by M because the index over F_n is M². Thus it admits a unit representative in L_n. The strict theta products also admit unit representatives there after discarding monomials, which have M-th roots in K. An equality of these classes in L′ implies equality in K by the kernel lemma. This avoids any assumption about extending automorphisms to the uniformizer tower.

Let σ,τ be the two commuting translations of K multiplying the compatible roots of 5 and 6 respectively by compatible roots of unity, fixing the other radical and all roots of unity. These exist by [IR40 §2](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a25cb8e38f22be3390e948625abf2640f8cf6a3b/research/independent/42-strict-traces.md). For a in K× invariant modulo M-th powers under both translations write g(a)/a=w_g^M. Define

    C(a)=σ(w_τ) w_σ / (τ(w_σ) w_τ).

This belongs to μ_M since the translations commute. Changing w_g by roots of unity does nothing. Multiplying a by an M-th power changes w_g by g(v)/v, whose contribution cancels. The test is multiplicative and is one on classes restricted from F_n.

## The weighted product

For X^M=z=ε t^l with t=25u₂, ε=±1, l≥1, set

    A(X)=∏_{b=0}^{M−1}(1−Xζ_n^b)^b,    W^M=1−z.

Take W in K using rational unit radicals. If gX=ζ_n^h X, with 0≤h<M, rotation gives

    g(A)/A = (P_h(X)/W^h)^M,    P_h(X)=∏_{b=0}^{h−1}(1−Xζ_n^b).

The two products P_h(X)P_k(ζ_n^h X) and P_k(X)P_h(ζ_n^k X) agree as ordinary products, even when h+k≥M. Thus only W contributes to C. Since W is a rational principal-unit radical, σW=W and τW=ζ_n^β W where β=log(1−z)/log(6) in Z₅. The σ-shift of X is 2l modulo M. Therefore

    C(A(X)) = ζ_n^(2l β).

This does not depend on choosing X up to a root of unity. One may truncate the theta tail at any sufficiently large index since the unit factors then have M-th roots by the logarithm estimate. The formula also vanishes in the exponent modulo M for sufficiently large l.

## The surviving coefficient

For n≥2 compute the resulting exponent modulo 25. The valuation of β is 2l−1, so only l=1 contributes. Its two signs give β₊ ≡ −5u₂ and β₋ ≡ 5u₂ modulo 25. Indeed log(6)/5 is one modulo five. Every isolated positive index is even, and the zero row has zero j=1 weight. The two moving coefficients in the full signed projection at l=1 are a common five-adic unit times n₊ and n₋. This follows from the weight 128 b, two tails, the smoothing unit and the individual normalization on the zero-sum plane. The common unit may include the primitive eigenvalue −24. In particular we have suppressed no factor of five. Hence the exponent is a unit times

    −10 u₂ (n₊−n₋)  modulo 25.

Since u₂ is a unit and n₊−n₋=±23, the exponent has valuation exactly one. It follows that C(S) has order 5^(n−1). This proves necessity. For n=1 the transfer alone suffices.

## Exactly what is excluded

At 25, even a sum of rational transfers and the original-order raw unit cups of [Round 63](../063/Order.md) cannot match the primitive class. Apply the operator (γ−1)(γ−2) with γ squaring roots of unity and fixing radicals. It kills the unit part and multiplies S by a unit. The rational part still restricts from F_n. The commutator would then vanish, a contradiction. At higher levels reduction to 25 also excludes an unscaled match in this sum of subgroups. For rational transfers alone the commonly cleared projection, five times a unit multiple of S, is attainable at 25 and fails at 125 and above. No assertion is made that the sum of these subgroups exhausts the raw syntomic group. A full equality at all levels cannot be inferred from the successful last digits.
