# Exact minimum after finite extension at a fixed layer

Local theorem conditional on [HQ1](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a8adec04d058dcc97df31891845b288eeced5bef/manuscript/47-higher-ramified-qwitt.md), [IR55 §4.2](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/f3bcdeb37160cb094d38f19b143c85f8e8c29f02/research/independent/57-qwitt-euler.md), [IR56 §6.1](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/894e4a131297e90bf900c44c476149ab7bbdfe2f/research/independent/58-qwitt-trace.md) and the [restricted rank calculation](../082/Visibility.md). Pending review. This concerns a fixed full coordinate image pulled up a tower, with the same log structure at the marked places. It does not apply directly to truncation before evaluation.

Fix layer k≥1 and rational prime p. Let C have absolute index e and residue degree f, and let ℓ be the C-length of the actual image in the full ordinary or marked differential module. Set x=ℓ/e, m=min(e,ℓ), j=k−1. Normalize the length of the image on layer k by dividing its Z_p-length by ef φ(p^k), and call the result z_C. For d=1,…,k write

    s_d = 1−Σ_{a=1}^d p^(−a),    H_d(x) = min(p^(−d), max(0,x−s_d)).
    w_d = p^(−d)  for d<k,       w_k = 1/φ(p^k).
    G_{p,k}(x) = x−min(x,1)/(p−1) + Σ_{d=1}^k w_d H_d(x).

For every finite local extension B/C, with the same pulled-back coordinates,

    G_{p,k}(x) ≤ z_B ≤ z_C ≤ x.

The minimum is attained over C by adjoining a p^k-th root of any uniformizer. Every further extension of that field stays at the minimum.

## Monotonicity

For relative index r the full image length becomes rℓ by [IR47](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/d9acfe0d67e2711ce7b89da2e9d44a4420f169bf/research/independent/49-logarithmic-lines.md) and [Tower](../081/Tower.md). In the unmarked case the identical argument uses the ordinary exact sequence there. Thus x is invariant. In the notation of (A) of Visibility,

    z_C = x−min(x,1)/(p−1) + R_j(m)/(ef φ(p^k)).

Here R_j(m) is the F_p-rank of γ_k restricted to the ideal with coefficients π_C^(e−m) C/p in the truncated q-polynomial ring E_k. This ideal extends to exactly the corresponding ideal upstairs, since the exponent becomes r(e−m). By HQ1 the graph map is multiplicative and natural on these extensions. Naturality follows also by applying the coefficient inclusion to a lifting pair in the graph.

Choose a C-basis b_i of B, of cardinality N=[Frac B:Frac C]. Each input upstairs is Σ b_i y_i with old inputs y_i, including for the polynomial coefficients. Its image is Σ γ_B(b_i) ι(γ_C(y_i)) where ι is the induced map on lower orders modulo p. No injectivity of ι is needed. Thus the new rank is at most N times the old one, precisely the factor by which ef increases. This proves monotonicity. [Lean](../../formal/TraceExtension.lean) checks this rank step given the decomposition.

## Computing the minimum

Take B=C[β] with β^(p^k)=π_C. The polynomial is Eisenstein. Its intermediate rings C_i=C[β^(p^i)] have uniformizers π_i=β^(p^i) and indices E_i=p^(k−i)e for 0≤i≤k. Their reductions modulo p embed in B/p by valuation. Use IR55's subspace recursion starting with Y₀=π₀^b₀ B/p where b₀=E₀(1−min(x,1)). Inductively

    Y_i = π_i^b_i C_i/pC_i,    b_{i+1}=min(E_{i+1},max(0,b_i−E_{i+1})),
    A_i = dim_κ F(Y_i) = max(0,E_{i+1}−b_i).

Indeed F maps the powers with exponents a<E_{i+1} to π_{i+1}^a, with residue Frobenius on coefficients. The kernel is spanned by the remaining powers. For a≥E_{i+1}, the divided power ρ gives π_{i+1}^(a−E_{i+1}) times the fixed unit π_C^e/p. All powers up to exponent E_{i+1}−1 in the resulting ideal occur since E_i≥2E_{i+1}. Multiplication by the unit preserves that ideal. If b_i<E_{i+1}, the divided powers already fill C_{i+1}/p. Otherwise the ordinary image is zero. This proves the formulas for all primes, including wildly ramified base fields.

Unrolling gives b_i=min(E_i,max(0,b₀−Σ_{a=1}^i E_a)). The previous cap does not affect the next result since E_i≥2E_{i+1}. Therefore A_{d−1}/E₀=H_d(x). Substituting the rank weights φ(p^(k−d))/φ(p^k) gives exactly G. Applying the same construction over an arbitrary B and using monotonicity proves the lower bound everywhere. In particular no assumption on compatible choices of roots in different towers is needed.
