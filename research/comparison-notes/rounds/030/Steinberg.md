# Pointwise quartic Steinberg primitive and the symbol at 21

Here is a radical primitive over ℚ, including complex conjugation. It also gives an explicit primitive for the entire term 3κ₄(μ) ∪ κ₄(21) of [Split](../029/Split.md) using only S-unit Steinberg relations. It leaves the other projected obstruction and the compact trace unevaluated.

## Ordered cup

Fix a primitive fourth root ζ. Write ε_g=±1 for its action under g. Write κ₄(r)(g) for the exponent of ζ in g(r^(1/4))/r^(1/4), using specified roots. For a∈ℚ outside 0,1 put b=1−a and let A=κ₄(a), B=κ₄(b). Identify the tensor square of μ₄ with constant ℤ/4 using ζ⊗ζ. Thus

    (A ∪ B)(g,h)=A(g) ε_g B(h),
    dF(g,h)=F(g)+F(h)−F(gh).

Take s⁴=b, r⁴=a with these prescribed choices, and choose radicals

    x_i=1−ζ^i s,    u_i⁴=x_i,    ∏ u_i=r,    i=0,1,2,3.

The product condition is possible since ∏ x_i=1−s⁴=a. Define π_g(i)=[B(g)+ε_g i]₄, with brackets denoting the representative in 0,…,3. Compute n_g(i) modulo four from

    g(u_i)=ζ^n_g(i) u_{π_g(i)}.

Then a normalized primitive for **A first** is

    F_a(g)=ε_g Σ_i i n_g(i).

Indeed Σ n_g(i)=A(g), and n_gh(i)=ε_g n_h(i)+n_g(π_h(i)). Substitution j=π_h(i) gives i=ε_h(j−B(h)) modulo four. Hence

    F_a(gh)=F_a(h)+F_a(g)−ε_g B(h) A(g).

This is a cochain identity. In particular complex conjugation negates the weighted sum and reverses the indices about B(g). If ε_g=−1 the differential is −A(g)B(h) for either sign of ε_h. For the reversed cup use −F_a−AB, where AB denotes pointwise multiplication, since d(AB)=−A∪B−B∪A. No interchange of cup factors without that coboundary is used.

Only one additional fourth root is needed over ℚ(ζ,s,r). Put W=∏ u_i^i, so W⁴=∏ x_i^i. For B=B(g) represented in 0,…,3 set

    k_j=([ε_g(j−B)]₄−ε_g(j−B))/4.
    ζ^(ε_g F_a(g)) = g(W) / (W^ε_g r^(−ε_g B) ∏ x_j^k_j).

This follows by permuting the four factors. It proves stability of the smaller radical field and accounts for the carry signs even on the reversing coset. Any fourth root W of that product works since multiplying W by ζ^l cancels from the ratio. For S containing 2 and the support of a,b, the x_i are S-units by integrality away from S and their product. These radicals therefore give cochains on the original G_S.

## Explicit decomposition for the AT-1 symbol

Order the primes as 2,3,5,7,17,43 and write K_i for their quartic Kummer cochains. Choose their fourth roots so that products give the prescribed roots of μ=119/215 and 21. This is always possible by adjusting 17 for μ and 3 for 21 independently. Use multiplicative roots for every rational monomial below, also for both arguments of F. This ensures literal additivity of the Kummer cochains in the exponents.

Use the following triples (numerator, denominator, coefficient) for F at their ratio.

    (1,5,3)    (2,5,1)
    (1,7,2)    (2,7,3)    (3,7,2)
    (1,17,3)   (2,17,1)   (3,17,3)   (5,17,1)
    (1,43,2)   (3,43,1)   (8,43,3)

Put
    M = 0 2 0 2 1 1
        2 0 3 3 3 1
        0 3 0 3 1 0
        2 3 3 2 0 0
        1 3 1 0 0 0
        1 1 0 0 0 2

Then a scalar primitive for **3κ₄(μ) ∪ κ₄(21)** is

    3 ( Σ_(a,b,k) k F_(a/b) − Σ_(i<j) M_ij K_i K_j − K_7² − K_43² ),

where the final two subscripts denote primes and all products outside F are pointwise. To verify, write v for the six-component valuation column. Direct integer arithmetic gives modulo four

    v(μ)v(21)ᵗ − Σ k v(a/b)v((b−a)/b)ᵗ = M.

The off-diagonal terms are symmetric and the two nonzero diagonal entries are 2. Thus the pointwise product identity supplies exactly the residual matrix, including its diagonal. Each numerator, denominator and difference is supported on the six primes. No enlargement of S is required. A integer replay checked all 36 matrix entries and the weighted permutation identity on basis phase vectors for both cyclotomic signs and all translations. This construction uses algebraic radicals beyond the rational Kummer tower, consistent with the commutator obstruction.
