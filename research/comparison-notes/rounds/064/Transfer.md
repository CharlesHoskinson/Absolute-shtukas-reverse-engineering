# A raw syntomic correction outside the unit cups

**Local deduction pending independent review.** This answers the reduced first cross-correction question of [IR41](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/31134a40579252a4a70c6bebb61b771dc4203038/research/independent/43-marked-trace.md) when one separate positive factor of contact one can enter the same scalar coordinate with unit coefficient. Adopt the ordinary scalar comparison and unweighted sum, after specializing the split coefficient. The constructed input is a class on the original raw factor. Neither normalization of its base nor separate choices on its generic branches are required.

Put p=5, M=5^n, a=5u_* with either sign absorbed in u_*, and let B be [IR35's algebra](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/0045463cb6c0e5f84f68f6917c0ce4f5c1e6c260/research/independent/37-branch-periods.md). Set

    C=B[Z]/(Z^M−a),   P=Q₅(y),   y^M=a,   O_P=Z₅[y].

The last equality follows from Eisenstein and the distinct valuations modulo integers of the power basis. There is a map O_P → C sending y to Z. We will pull back a degree-one weight-two syntomic class along this map. In particular a whole factor is used. Extending it to a class on a single product of intersecting Cartier factors is a different problem.

## The prescribed line at five

Let F=Q₅(ζ), ζ=ζ₅, λ=ζ−1 and t=25u₂ the rational depth-two half-nome. Take x⁵=t as in IR40, and write

    A(x)=∏_{b=0}^4 (1−xζ^b)^b.

We claim that the class of A(x) over the testing field comes from the one-dimensional character space where ζ ↦ ζ² acts as 3 on F×/F×⁵. Indeed x generates a cyclic degree-five extension of F by valuation. With σx=ζx,

    σA/A=(1−x)⁵/(1−t).

The unit 1−t has a fifth root ρ in Q₅ by logarithm and exponential. The element (1−x)/ρ has norm one. By cyclic Hilbert 90 write it σv/v. Thus A/v⁵ belongs to F. The automorphism τ sending ζ to ζ² and fixing x acts on [A] by 3, by permuting b. Project the antecedent in F×/F×⁵ to that character with the idempotent (1/4)Σ_{i=0}^3 3^(−i)τ^i. Its image is still [A].

This character space has dimension one. In the integer valuation of F the positive unit filtration U_j has graded line of character 2^j modulo five. U₆ consists of fifth powers by log and exp. The valuation quotient has trivial character, and the residue units have order prime to five. Only j=3 can contribute the character 3. The depth-three term cannot be a fifth power by binomial expansion. Thus the upper bound is attained. The line survives restriction to the testing field by [IR40](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a25cb8e38f22be3390e948625abf2640f8cf6a3b/research/independent/42-strict-traces.md) on A(x), or the depth calculation in [Round 62](../062/Depth.md) and the tower kernel. The IR41 first coordinate is a nonzero scalar multiple of this image after fixing the twist by ζ.

## A class giving that line

Work first over P'=P F. Its degrees over P and F are 4 and M, respectively, by coprimality. Let k=3(M−1)/4 and

    w=1+λ³/y^k.

The second term has order 3/(4M)>0 and k is prime to five. Taking the product over the M roots gives

    N_{P'/F}(w)=1+λ^(3M)/a^k.

The integer depth of the term after 1 in F is 3M−4k=3. Define an étale class on P by

    β=(1/4) cor_{P'/P}( [ζ] cup K₅(w) ) in H¹(P,F₅(2)).

Here K₅ is the Kummer map. By transitivity and the projection formula, restricting cor_{P/Q₅} β to F gives, after identifying the first twist by ζ,

    (1/4) Σ_{i=0}^3 2^i τ^i [N_{P'/F}(w)].

This is exactly the projector above, since 3^(-1)=2 modulo five. Its depth-three term survives, so it spans the prescribed line. Multiplying β by a scalar in F₅ gives the required value or its negative. This cyclic norm argument does not require a surjectivity assumption on mixed Selmer groups.

## Back to the raw ring

[Bhatt and Mathew, Theorem 1.8](https://arxiv.org/abs/2202.04818v2) applies on Spec O_P, a regular five-torsion-free DVR. At weight two the generic comparison is an isomorphism on H¹. In detail the cofiber has no cohomology sheaves below degree two by the stated comparison and injectivity in top degree. Derived sections preserve that lower bound. The comparison therefore supplies a unique syntomic class lifting β on this DVR. See also [AP60 §1](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/d7b5a1c8e77d223c73793afb0aead2520bb31c1f/research/additive-period-geometry/34-normalized-root-cech-comparison.md) and [Sato's residue triangle](https://arxiv.org/abs/math/0610426v1). Only functorial pullback is used on C. No regularity assertion on C enters.

After base change to L_n, the M evaluations of this pullback are the restrictions via all embeddings of P. Their sum equals restriction of cor_{P/Q₅} β by finite étale base change. Indeed P⊗L_n is the product of M copies of L_n. This proves matching modulo five with F₅ coefficients at every geometric level. At n=1 this is the actual coefficient level. At general n apply the coefficient inclusion F₅(2) → Z/M(2), multiplication by 5^(n−1) in a compatible twist basis, to obtain an actual Z/M class giving the last digit of the prescribed projection. Equivalently make the coefficient change on the field class first and use the same DVR theorem at M. In particular this matches the fivefold projection at 25. The matched digit is nonzero by IR41 and divisibility of roots of unity in the testing field.

[Round 63](../063/Order.md) excludes every sum of ordinary raw unit cups with root-of-unity sections on the original order for these nonzero tests at 5 and 25. The present β uses a generic transfer followed by comparison on a regular DVR. It therefore supplies an explicit failure of generation by those raw cup classes even at the level of the trace. The separate-factor permission matters. This does not refute IR41 on its two specified Frobenius endpoints.
