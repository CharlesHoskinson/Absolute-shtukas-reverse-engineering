# The power endpoint at the boundary of the first-order obstruction

Use [AHE29](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/3185b14c88e6aaf33e7a283df496f46a78d64ef6/research/arithmetic-hodge-extension/16-horizontal-cartier-residue-correction.md) and [AKS28](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a8adec04d058dcc97df31891845b288eeced5bef/research/grh-comparison/90-relative-kummer-ks-and-finite-boundary.md). Fix odd p≥5 at the AT-1 depth-one cusp, row one, x₀=x^p, M=p, b=p, v=p. Let a(z)=a(0)t₀(x(1+z))/t₀(x), where t₀ denotes the actual half-nome of the power endpoint. A constant sign in a(0) is immaterial. Write θ=(1+z)∂_z. Then θ(a)/a=p l(z), with l integral and l≡1 mod r. Indeed t(X)=X/16 times an integral unit in X/16 with constant one, and θ(X)=pX at X=x^p(1+z)^p. This uses the actual relative deformation.

Work over the root DVR with r^p=p and its power series disk. Write f=V^p−a(z), W^p=1−pV. On the total ring T with p^p f=0 and on its quotient T₁ by f², the unscaled connection is the derivation

    ∇ = θ on coefficients,   ∇V=lV,   ∇W=−l V W/(1−pV).

It descends to S=T/(f) and ∇f=p l f. A section of order m is a linear right inverse over the base modulo z^(m+1) whose commutator with p^h∇ vanishes modulo z^m. This uses the map from m-jets to (m−1)-jets, not a derivation of the truncated ring. Multiplication by 1+z changes none of these conditions.

**Claim.** For every 1≤m<p the minimum h≥0 is zero. For m≥p the minimum is p. Both statements hold for T and T₁, allowing arbitrary integral parameter-dependent base-linear sections. There is no algebra-section assumption.

## Short jets

The monomial section σ splits the module. On maps from S to the kernel, factoring out f, the induced connection is θ on coefficients plus an integral linear operator, including the p l term from f. Here the kernel in T is f times E and in T₁ it is f times S/(p^p). Both have coefficientwise power series expansions in the base parameter, using the V,W presentation of E independent of a and the rectangular basis for the strict ring. For the full exceptional ring take finite jets, where a polynomial in V and V inverse with the W basis suffices on the p-completed Laurent chart.

Seek σ+fQ(z). Start Q(0)=0. Once the defect is zero through degree k−1, adding f z^(k+1)Q_(k+1) changes its coefficient at degree k by f(k+1)Q_(k+1), with no lower change. For k=0 through m−1 these scalars are units if m<p. This gives the required unscaled sections.

## The first noninvertible jet

Suppose h<p and m≥p. Pass to T₁. Its kernel is f times S/(p^p), free over the base modulo p^p. The unscaled commutator lands there. Its vanishing after scaling implies that every unscaled defect coefficient through degree p−1 is divisible by p^(p−h) in kernel coordinates. Reduce modulo r and z^p. This gives a genuinely commuting section in characteristic p, because θ preserves (z^p) there. The square-zero ring becomes the quotient by f², retaining f. Indeed both the reduction of the split module and the reduction of its defining presentation give this same ring.

The W powers form a direct sum by residue class of exponent, and the connection preserves each summand. Restrict the input to W-degree one and project the output onto the same summand. After removing the basis symbol W the operator is

    D=θ+V∂_V−V.

Here the last term is multiplication. On z truncated at p, the powers of 1+z from exponent 0 to p−1 form a basis of θ eigenvectors. For a monomial (1+z)^j V^i write δ=θ+V∂_V. The operators δ and V satisfy [δ,V]=V. In particular

    D^p−D=−V^p.

Indeed on an input of δ-weight k in F_p, each D−(k+i) applied to the previous output gives the next multiple by −V. The product for 0≤i<p is D^p−D. This works on both rings since they are spanned by weight vectors, with θ(a)=0 after reduction. Therefore a commuting section intertwines multiplication by V^p, and by base linearity also multiplication by f. But f kills the strict input whereas f times any lift of the strict element 1 equals f≠0 modulo f². Contradiction.

The monomial section at h=p works on the full disk by (29.1), so the bound is sharp. This is a coherent module result at one endpoint. It does not identify the higher supported maps or their simultaneous product homotopies.
