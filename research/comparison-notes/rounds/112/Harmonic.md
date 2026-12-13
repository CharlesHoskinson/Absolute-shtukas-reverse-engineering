# One nested matrix for the signed Artin test

Local deduction pending independent review. We use the explicit formula, normalization and localization of [IR74b](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/c0777599c9e5f6b68bff51d41717416fa0e3adf7/research/independent/76b-algebraic-sign.md). The signed positivity assertion in F0.8 remains open.

## Claim

Use the same nonzero finite-image representation, dimension D, conductor f, corrected multiplicities m_z, half-width σ, transform W and algebraic kernel B as in IR74b (1)–(7). Set C=128D+3⌈log₂ f⌉. For positive integers i,j put

    T(i,j) = B(i/j) + (C+1) i 1_{i=j}.

Let Tₙ be the first n rows and columns. Let λₙ be its least generalized eigenvalue with respect to diag(1,2,…,n), and Hₙ=Σ_{k≤n}1/k. Then the following conditions are equivalent.

1. The signed Weil form is nonnegative on all smooth compact tests.
2. det Tₙ > 0 for each n≥1.
3. On some unbounded subsequence λₙ ≥ −o(Hₙ).

In fact

    lim log(1+max(0,−λₙ))/(2 log n) = σ.

When σ=0 the limit of λₙ/Hₙ is the minimum of zero and all the weights m_{iγ}W(iγ) at points of the corrected divisor. More generally each fixed k-th most negative eigenvalue divided by Hₙ, padded by zeros, tends to the k-th most negative weight, also padded by zeros.

The arithmetic test uses only leading determinants of one Hermitian matrix in the original character field. There is no selected maximizer. The first n rows and columns require prime powers through 2n². The logarithmic window here has length 2 log n. At equal window length this is a larger matrix than the sparse test in IR74b. There is no polynomial bound in the window length.

## The error on this grid

Set tₖ=2 log k and μₖ=1/k. For a kernel F write [F] for the matrix with entries √(μᵢμⱼ) F(tᵢ−tⱼ). Define b(t)=B(exp(t/2)) at the sampled differences. By diagonal congruence the matrix for λₙ is (C+1)I+[b].

An interval of length L on this grid has mass at most 1+L/2 by integral comparison. In particular an interval of length 4 log 2 has mass less than three. Thus the absolute row sums with weights μⱼ of the kernel difference S−b in IR74b (8) satisfy the same bound C as in IR74b (9). Here are the details.

* Each translate of w has absolute weighted sum at most three. The replacement of the prime logarithms costs at most 6D Σ_{p,k≥1} 1/(p√(pᵏ)) ≤ 48D, counting both orientations. The conductor costs at most 3 log f.
* Per real gamma factor the constant term of IR74b (10) costs at most 21. For 0<v≤1 the bracket is at most v in absolute value and the union of supports fits in length 2 log 2+v < 4 log 2, so integration costs at most six. For v≥1 the three weighted translates cost at most six in total and the density is at most 2 exp(−v/4), giving at most 48.

Symmetry and the weighted Schur estimate give ‖[S]−[b]‖≤C. Explicitly apply 2xy≤x²+y² with x=|uᵢ|/√μᵢ and y=|uⱼ|/√μⱼ. The [Lean proof](../../formal/HarmonicArtin.lean) covers this finite inequality and a numerical step below.

If the signed form is positive, RS4 gives a nonnegative divisor on the line and [S] is positive semidefinite. Hence λₙ≥1. Conversely positivity of all leading determinants implies positive definiteness of every Tₙ by Sylvester's criterion, which gives condition 3. The extra one in the diagonal permits strict determinant tests.

## On the line

When σ=0 the normalized matrix [S]/Hₙ is an absolutely convergent sum of rank-one projections with signed coefficients m_{iγ}W(iγ). The unit vectors have entries √(μⱼ/Hₙ) exp(iγtⱼ). Distinct fixed ordinates become orthogonal since for nonzero real α

    Σ_{k≤n} k^(−1+2iα) = O_α(1).

Indeed the corresponding integral is bounded and the sum minus the integral is bounded by the integral of the absolute derivative plus an endpoint term. For a finite set of ordinates the Gram matrix therefore tends to the identity. The omitted tail in operator norm is bounded by the sum of the absolute omitted weights. Truncate, apply the min-max principle and then let the truncation grow. The bounded diagonal and kernel errors disappear on division by Hₙ. This proves the claimed eigenvalue limits on the line, including the zero rate.

## Off the line

A large value at one integer loses weight on this grid. To avoid that loss use the localization kernel before taking a maximum in IR74b §5.

Fix a support point z₀ with β=Re z₀>0. Put L=2 log n. For every sufficiently small fixed ε>0 the kernel K from IR74b §5 is supported in [−εL,εL] and has uniformly bounded L² norm. Indeed put the fixed polynomial differential operator on one factor of the convolution power and use Young's inequality. All remaining factors have L¹ norm one. As in that proof the selected term at (1−2ε)L has modulus at least a positive constant times exp(β(1−2ε)L), and the other terms total o(1). Cauchy–Schwarz thus gives, for I=[(1−3ε)L,(1−ε)L],

    ‖S‖_{L²(I)} ≫ exp(β(1−2ε)L).

For t in I use k=⌊exp(t/2)⌋. Uniformly on each cell, |S(t)−B(k)|=O_ρ(1+L). Indeed |t−tₖ|=O(exp(−t/2)), the translated prime sum involves at most O(exp t) integers of coefficient size O_ρ((1+t) exp(−t/2)), and w is Lipschitz. The pole contribution changes by O_ρ(1) and both the gamma and dyadic errors are bounded as above. Cell lengths are at most 2/k. If J is the set of cells meeting I, the first column of [b] restricted to J consequently has norm

    M = (Σ_{k∈J} |B(k)|²/k)^(1/2) ≫ exp(β(1−2ε)L).

For large n the set J excludes 1. Its diameter in the log coordinate is at most 2εL+o(1). By the spectral growth estimate for S and the bounded error, the diagonal block on J has operator norm O_ρ(1+Hₙ exp(2σεL)). Take ε small enough that 2σε<β(1−2ε). This norm and the first diagonal entry are then o(M). On the two-dimensional span of the first basis vector and the normalized restricted column, the difference of those unit vectors has Rayleigh quotient at most −M/2 for large n. This proves the required lower exponential rate on letting ε decrease to zero and β increase to σ. The upper rate follows from ‖[S]‖=O_ρ(Hₙ exp(σL)).

Thus condition 3 excludes support off the line and every negative multiplicity on it. RS4 finishes the converse. This argument uses net multiplicities separately for each representation. Cancellation in the regular representation remains possible.

## Exact evaluation

The [checker](check.py) uses prefix sums of n lₚ c(n) and lₚ c(n)/n² over prime powers. Splitting the interval of IR74b (3) at the square of the ratio gives four differences of prefix sums. A lower endpoint included or omitted makes no difference since its weight is zero. The checker compares every entry to direct summation for the trivial and order-four examples, checks nesting and complex elimination, and forces both a zero and a negative final pivot. Finite checks do not establish the all-size assertion. The outstanding task is to prove the determinant signs or the subsequence estimate from independent arithmetic.
