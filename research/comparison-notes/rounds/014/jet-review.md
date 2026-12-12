# Audit of the power endpoint at jet order p

**Verdict.** [Jet.md](Jet.md) is correct for the stated base-linear sections, the fixed unit-relative connection and integer scaling exponents. The least exponent jumps from zero for orders 1 through p−1 to p starting at order p, for both T and T₁. In fact the first unavoidable reduced defect on the W-degree-one component is precisely multiplication by f in the kernel coordinates, independently of the starting section.

## Parameter and connection

[AKS28](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a8adec04d058dcc97df31891845b288eeced5bef/research/grh-comparison/90-relative-kummer-ks-and-finite-boundary.md) varies the input by x(1+z) before applying the unmodified power map. Write X=x^p(1+z)^p and t(X)=(X/16)U(X/16) with U integral of constant coefficient one. Row one of [AHE29 §1](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/3185b14c88e6aaf33e7a283df496f46a78d64ef6/research/arithmetic-hodge-extension/16-horizontal-cartier-residue-correction.md) uses a(z)=a(0)t(X)/t(x^p), with r and b fixed. Hence

    θ(a)/a = p [1+(X/16) U′(X/16)/U(X/16)] = p l.

The bracket reduces to one modulo r coefficientwise since v_p(x)=1. Replacing the half-nome ratio by the squared period or varying x₀ directly by 1+z would change the calculation. The constant sign has no effect. With M=b=p the unscaled AHE29 coefficients λ and ν both equal l. Differentiating W^p=1−pV gives pW^(p−1)∇W=−plV, satisfied by the stated integral choice. This derives the connection in the ambient algebra before taking torsion quotients and avoids any cancellation of p in T. The identities ∇f=plf and ∇(f²)=2plf² ensure descent.

## Lifting and reduction

By [AKS38 §§1–2](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a8adec04d058dcc97df31891845b288eeced5bef/research/grh-comparison/105-total-cartier-base-linear-and-multiplicative-correction.md) the monomial lift splits the underlying module, with kernels fE and f(S/p^p S) respectively. These are fully thick modules, since b^M=p^p. The splitting persists modulo any base ideal. For finite z-jets each basis image in the strict source can be lifted independently. In E the Laurent V presentation with monic W relation is sufficient because p is nilpotent, so 1−pV is invertible and p-completion adds no new elements modulo p^p. In the square-zero kernel the strict rectangle is a basis over the base modulo p^p. Coefficients from either kernel at one z-degree therefore lift to the requested jet. There is no need for a global description of an infinite Laurent series expansion.

On maps of m-jets the commutator takes values in the (m−1)-jet kernel and is base-linear by the Leibniz rule. Adding f z^(k+1)Q changes its degree-k coefficient by f(k+1)Q(0). Differentiating f or a basis element contributes only in higher degrees. Thus the recursion works integrally through k=p−2. A section constructed this way may even be lifted as a module section on the disk by lifting finitely many representatives, without preserving horizontality at the next order. For h=p the whole kernel is annihilated by p^p, so any unscaled module section has zero scaled defect.

For the lower bound, compose a section into T with the quotient to T₁. In its split kernel coordinates a defect killed by p^h belongs to p^(p−h) modulo p^p. For h<p this dies modulo r because p=r^p. This deduction precedes reduction and would be invalid if one reduced only the scaled operator. For m≥p the unscaled vanishing through degree p−1 gives a commuting section modulo (r,z^p), because differentiating a multiple of z^p preserves this ideal in characteristic p.

## Curvature and the first failed coefficient

Let k be the residue field, A=k[z]/(z^p), and a₀ the image of a there. Since θ(a)=0 and 1+z is a unit, a₀ is constant. After reduction the W relation is W^p=1. Its monic presentation supplies a direct module decomposition by W powers, even though the ring is nonreduced. On W-degree one the strict and thick modules after removing W are

    A[V]/(f),    A[V]/(f²),    f=V^p−a₀.

In particular f survives in the second as a nonzero monic polynomial of degree p below the defining degree 2p. Both V and W are units. Restricting and projecting a section to this component preserves its right inverse property and commutation since the connection preserves W degrees.

On both modules put δ=θ+V∂_V and D=δ−V. The spanning monomials (1+z)^j V^i have δ-weights j+i modulo p. For a vector of weight t the successive factors D−(t+i), i from 0 to p−1, multiply the current vector by −V and raise the weight by one. Their product is D^p−D=−V^p. Thus a commuting A-linear section would intertwine f, impossible because the strict input is killed by f and the image of 1 multiplies by f to f.

More precisely let s be a reduced section whose lower defect coefficients vanish, and write C=D_T s−s D_S=z^(p−1)J on the above components. The telescope

    (D_T^p−D_T)s−s(D_S^p−D_S)
      = Σ_{i=0}^{p−1} D_T^(p−1−i) C D_S^i − C

evaluated at z=0 gives −f s(0) on the left by base linearity. On the right only i=0 with all p−1 derivatives on z^(p−1) contributes, giving (p−1)! J(0)=−J(0). Consequently J(0)=f s(0), the canonical injection from the strict fiber into the square-zero kernel. In particular J(0)(1)=f. This strengthens the contradiction without assuming that s is multiplicative.

I checked this last coefficient independently using matrices on the reduced V bases of lengths p and 2p. For p=5,7,11,13, every nonzero a₀ in the prime field and two starting sections per a₀, the recurrence gave the indicated injection in all 64 cases. The proof is independent of these finite checks. The threshold concerns this relative module problem only. It gives no multiplicative lift, higher supported comparison or compatibility of two endpoints.
