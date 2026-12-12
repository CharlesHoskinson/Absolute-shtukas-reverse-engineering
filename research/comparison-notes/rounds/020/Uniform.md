# Three-depth determinant for general odd matching primes

Fix an odd prime p and an even weight k≥2. Use three active local Tate parameters of strictly increasing positive integer depths e₁<e₂<e₃ over ℚ_p with the same isolated label and a fixed indexing of the other two labels. Assume the [AP19](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/d7b5a1c8e77d223c73793afb0aead2520bb31c1f/research/additive-period-geometry/09-eisenstein-arithmetic-lattice.md) normalized classes and [AP35 (35.1)](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/d7b5a1c8e77d223c73793afb0aead2520bb31c1f/research/additive-period-geometry/18-all-cusp-exterior.md) evaluations at these three points. This includes the small cusp family of x,x^p,1−(1−x)^p of [AKS22](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a8adec04d058dcc97df31891845b288eeced5bef/research/grh-comparison/87-three-channel-kummer-compression.md) for positive depth d of x. Their increasing depths are d,d+1,pd. Indeed the linear term of the third parameter has depth d+1, and all later terms have greater depth by the prime binomial coefficients, including the last since pd>d+1. The inverse half-nome has leading unit 1/16 and preserves these depths.

Choose the common commutator using p,1+p in [Result.md](Result.md). These give a translation basis at odd p by AP161 §3. Define A=2^(k−1)/k!, α=1/[b_k(1−r_k)]. For the first-bottom evaluations on the three Bernoulli-normalized labels, the determinant has exact p-order

    4e₁+2e₂+e₃ + Σ_i ord_p(e_i) − 3
      + 3 ord_p(2k A) + 2 ord_p(α) − ord_p(b_k).                       (1)

Indeed the commutator gives the row factor 2k e_i/log_p(1+p) since the first binomial coefficient of the coefficient action is k, and the squared Tate period supplies 2. In the ξ,η,κ basis of Result.md the adjusted logarithms are

    ±2Aα F_k(t),
    A 2^k H_k(t²)/b_k,
    A α (−(2^(k+1)+1) H_k(t²)+3·2^k H_k(t⁴)).

The determinant of the coefficient factors is up to sign 6·2^(2k) A³ α²/b_k. The change from the indexed normalized basis has determinant ±6. Dividing these factors in ℚ_p also handles p=3, where this change need not be unimodular. The power series orders are exactly e_i,2e_i,4e_i for any odd p because me−ord_p(m)>e for m≥2 and e≥1. The unique least order product in the determinant has order 4e₁+2e₂+e₃. This remains true when the moving signs differ by row. Finally ord_p(log_p(1+p))=1, giving (1).

For the two Frobenius inputs and the original point the depth-dependent part including the denominator is

    (p+6)d + 2 ord_p(d) + ord_p(d+1).

This is nondegeneracy at every such matching place, with exact dependence on the depths. It applies to the direct three-row test. Applying it after compression requires a separate test on the powers of the three top directions. For example the projected first-bottom columns at k=2 lie in a two-dimensional top quotient and cannot be independent there. Also the factor growing as pd can be costly in an all-place comparison. The calculation is local and supplies no upper bound for an independent Archimedean norm.
