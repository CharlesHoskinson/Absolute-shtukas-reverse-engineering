# When a moving differential first survives the trace comparison

Local deduction conditional on IR56 §6.1, [HQ1](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a8adec04d058dcc97df31891845b288eeced5bef/manuscript/47-higher-ramified-qwitt.md) and the identities in [IR55 §4.2](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/f3bcdeb37160cb094d38f19b143c85f8e8c29f02/research/independent/57-qwitt-euler.md). Pending review. Work with the full image J before the truncation in [Comparison](Comparison.md). In the local field write e,f for ramification index and residue degree, π for a uniformizer, C for the integers and ℓ for the C-length of J. Write t_k for the image length after the single-layer map divided by f φ(p^k), k≥1. Then

* At odd p one has t_k ≥ ℓ − min(e,ℓ)/(p−1).
* At 2 one has **t_k=0 exactly when 2^k ℓ≤e**. This holds also for wildly ramified traits. In particular positive images survive for all sufficiently high k.

The image on layer k can be very small even when nonzero. This assertion concerns the actual image of the scalar extension, without assuming the comparison kernel is a C-module.

## Exact restricted rank

Put j=k−1, n=p^j, m=min(e,ℓ), O=Z_p[ζ_{p^k}], D=C⊗O, θ=q^n−1. Let R_j(m) be the F_p-rank of the HQ1 graph map restricted to polynomials in q of degree <n with coefficients in Y=π^(e−m) C/pC. Then

    t_k = ℓ − (f n m − R_j(m))/(f n (p−1)).                     (A)

In the fractional trace frame J is π^(−ℓ)C/C since the ambient quotient is cyclic. By IR56 (11) the comparison kernel consists of classes x/θ modulo D for x modulo θD in ker γ_k. This follows by testing that the tuple supported at the top with value x belongs to the original order, precisely the HQ1 graph condition. Such a class belongs to J⊗O exactly if π^ℓ x lies in θD. Reducing modulo θ identifies D/θD with (C/pC)[q]/(q^n−1). The condition on every coefficient is therefore membership in Y. Counting the restricted kernel gives (A), including the odd prime estimate. Subtract (A) at ℓ and at length(P) to obtain the measurement of the quotient in Comparison.

Start Y₀=Y, iterate Y_{i+1}=F(Y_i)+ρ(Y_i∩ker F) with F(y)=y^p and ρ(y)=lift(y)^p/p mod p. Set A_i=dim over the residue field of F(Y_i). Then

    R_j(m)/f = Σ_{i=0}^j φ(p^(j−i)) A_i.

Indeed the graph image is G_j(Y) in IR55. Its top projection has independent coefficients in F(Y) for the first φ(p^j) powers of q−1. The remaining kernel is V G_{j−1}(Y₁) by the two identities preceding the induction there. V is injective mod p. At j=0 only F(Y) occurs. This induction uses arbitrary subspaces. The stabilization argument for the whole residue ring does not apply automatically to this initial Y.

## Dyadic threshold and a quantitative estimate

Now p=2. For ℓ>e the term ℓ−m already gives positivity. Otherwise t_k=R_j(m)/(fn). If 2^k m≤e, all elements of Y_i for i≤j have valuation at least e−2^i m, by induction. Squaring vanishes modulo 2 and dividing the square by 2 changes valuation v to 2v−e when the resulting class is nonzero. Hence all A_i vanish.

Conversely take each integer a from 1 through m with 2^k a>e. Let i be the first nonnegative integer with 2^(i+1)a>e. It is at most j. Starting with π^(e−a), the successive divided squares until step i have exact valuation e−2^i a at that step. In particular all preceding divisions were allowed and the final ordinary square is nonzero. For fixed i these final squares have distinct valuations, so they are linearly independent over the residue field. Thus each such a contributes at least 2^(−i−1) to the normalized rank, by the weights in (A). This proves the threshold including equality. Since 2^i a≤e the contribution is at least a/(2e). With b=floor(e/2^k),

    t_k ≥ ℓ−m + max(0,m(m+1)−b(b+1))/(4e).                       (B)

In particular at e=8, ℓ=1 the first three layers vanish. Layer four gives exactly 1/8 by the recurrence.

## Global consequence at 2

For a number field of degree d let X=Σ f_v ℓ_v/d and Z=Σ f_v t_{k_v}/d over v above 2. These are in units of log 2. If all k_v≥K≥1, then

    4Z ≥ min(X,1)^2 + 4 max(X−1,0) − 4^(−K).

Indeed with weights f_v e_v/d summing to one, (B) bounds the local normalized output below by g(x)−4^(−K)/4 for x=ℓ/e and g(x)=max(x−1,0)+min(x,1)^2/4. This function is convex on the nonnegative reals by its one-sided derivatives. Apply Jensen. If K≥1+floor(log₂ d) the error can be removed since every b vanishes. Thus a fixed positive normalized dyadic input cannot disappear at increasing levels, uniformly in field degree. We still need a lower estimate for the input from geometry and an archimedean comparison.

[Lean](../../formal/TraceVisibility.lean) checks only arithmetic steps for the valuation recursion, the weight bound and a quadratic tangent inequality. [Direct tests](check.py) compare restricted graph ranks with the recurrence by selecting columns in IR55's exact ghost matrices. They do not verify the trace-dual identification.

## The quadratic scale is necessary

For dyadic ℓ=m≤e and m>0 let i₀ be the least nonnegative i with 2^(i+1)m>e. All A_i before i₀ vanish by the same valuation bound. The dimensions of Y_i never increase since rank plus nullity equals the previous dimension and ρ is semilinear on the kernel. Hence A_i≤m. The total normalized weight starting at i₀ is at most 2^(−i₀), which gives

    t_k ≤ m 2^(−i₀) < 2 m²/e.

For the sharp obstruction to a linear estimate take e=2^s and m=1. The successive divided squares of π^(e−1) reach a unit at i=s. Every subsequent Y_i is a line with a unit generator by ordinary squaring, so t_k=1/e for all k>s. This occurs for the submodule generated by π^(D−1) dlog π of the marked trait of X^e−2, D=d_C+1. It also comes from the single ordinary coordinate z=π^(D−1) when s≥1 since D−1=e(s+1)−1 is odd. No uniform positive linear lower factor works even for such local coordinate images. This does not assert the same example arises in a specified global height problem.
