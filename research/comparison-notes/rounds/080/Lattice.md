# A field-lattice reduction of the transport problem

Local conditional deduction. This isolates the part of [IR54](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/6f2e1535782ffedb626be25ac1f018493b3d4adf/research/independent/56-polynomial-masks.md) that can use evaluated field elements throughout. It removes the free-polynomial word-length cost from the large-scale part of that construction. It does not supply the initial comparison.

## Basis and scale

Use the integral basis of [Round 78](../078/Basis.md) starting with 1. Indeed the first shortest vector may be 1, and upper unitriangular column operations preserve it. Write d=[F:ℚ], δ for its log root discriminant and C=1+δ+log²(2d). For integral x write |x|_c for the maximum absolute integer coordinate. There is an absolute c with

    |x|_house ≤ exp(cC)|x|_c,    |x|_c ≤ exp(cC)|x|_house,
    |xy|_c ≤ exp(3cC)|x|_c |y|_c.

The operator bounds in Basis follow individually from the upper bound for g_i and lower bound for g_i there. Alternatively the condition number bounds each norm up to factors √d and 1/√d by applying the embedding matrix to the coordinate vector of 1. Passing between Euclidean and maximum norms costs at most √d. The last estimate follows by composing the two comparisons. Fixed-length products and sums thus lose at most exp(O_s(C)).

For fixed Witt length s let μ_L be the uniform box of integral upper unitriangular masks of size s+1, where each step-w entry ranges independently over |x|_c≤exp(wL). Its log cardinality is O_s(d(1+L)).

## Dimension-independent word

For x in a step-w box put b=ceil(exp L). Expand the absolute values of the d coordinates in base b, restoring signs, and combine corresponding digits into elements u_j of the integral basis lattice. Allow a final digit b at exact equality b^w. Then

    x = Σ_{j=0}^{w−1} b^j u_j,    |u_j|_c ≤ b.

Each summand uses exactly w factors after padding with 1. Thus each mask is a product of at most Σ_{w=1}^s (s+1−w) w (3·2^(w−1)−2) first-superdiagonal moves, independent of d. Use nested commutators and insert the entries in decreasing row order. Only integer scalar multiplication of the last factor is needed. In particular the free-polynomial capacity bound of the initial argument does not apply.

If an entry x is in ℓ^s O_F, one product suffices for repair, namely w−1 copies of ℓ and x/ℓ^(w−1). Every factor is in ℓ O_F. Division here is exact on the coordinates of the integral basis. Reducing coefficients to [0,ℓ^s) gives representatives of ring congruences because we are using the full integral basis. This also applies to the Taylor correction coefficients modulo ℓ^b_sim. No local splitting at the simulation primes is needed.

## Uniform expansion step

Let r=1+1/(8s). For L'=rL take independent g,u of laws μ_L,μ_L'. Use the word above for u. At any prefix P the reindexing for an offset j is right translation of g by P(I+jE)P⁻¹. The step-w entries added by the conjugate of jE have coordinate norm at most

    |j| exp((w−1)L' + O_s(C)),

by expanding the bounded word and its inverse. Each term has at most w−1 first-step factors besides j. After multiplying by g, step-w changes are bounded by |j| exp((w−1)L'+O_s(C)). A coefficient strip of width R at either end costs at most 2R/floor(exp(wL)) for integer R. A union bound over O_s(d) coordinates absorbs d into exp(O_s(C)). The final matching of gu to the larger box uses the displacement gu−u, whose step-w entries are bounded by exp(wL'−(L'−L)+O_s(C)), since each term contains a positive step from g. Conditional on g this multiplication is injective. Thus the estimates of IR54 (1) become, for m Hermite nodes,

    leakage ≤ O_s(σ + exp(O_s(C))(m exp(−7L/8) + exp(−L/(8s)))),
    row height ≤ O_s((q/σ)(L'+log(2+m)+C)).

As in IR54 the constants also depend on the fixed packet parameters. Offsets are integers. The interpolation and packet results for a first-step line over O_F are external assumptions as in IR54 §3. They cost no degree-dependent number of directions. Parallel choices must share the same m and order so only one common denominator is paid per layer.

## Precise remaining input

Fix parameters in the order of IR53. Assume H/C→∞ and T≥Hd. Choose L_A=A_{s,B} C, with a sufficiently large constant fixed before F. Suppose there are two exterior lists, uniform on their respective symbols with log cardinalities ≤B and ≤C_mask B, and common nonsingular comparisons from each to μ_{L_A} with uniform repetitions and log length o(TH). Require integrality at simulation places, good reduction at sufficiently large certificate places, and row heights O_B(qC) per channel. Require leakage at most e^(−λB)/2 on the input and e^(−κB)/10 on the output. On the output use the direction from the box to the symbols, or explicitly assume the inverse has the stated arithmetic bounds. The input comparison and its packet sections must be common across labels. Output comparisons will be centrally translated. Assume symbols are masks for the same packet decoder as IR54 §3.

Under this hypothesis the remaining expansion, skeleton and repair of IR54 §§7–8 go through in these boxes with multiplier 1. Here are the budget checks.

* Take the same geometric grid and thresholds for L_sk, L_b, L_end. For fixed B,k,n these eventually exceed L_A. In the interpolation parameter take exp(−ε_s L)+exp(−ε_s L_+)√(L/L_end') for a path ending at L_end', with L_+ a sufficiently large fixed multiple of B. Add exp(−X₀) on the skeleton only. Since m=O_s(σ⁻²), choose ε_s<1/(100s). The geometric sums of the strip terms are O_s(exp(−c_s L_A)) for A_{s,B} large. The square-root sum is O_s(exp(−ε_s L_+)). The skeleton has O_s(X₀) steps. Thus the total after the common input comparison fits e^(−κB), by enlarging constants and then n. As in IR54 the input discrepancy has a common kernel before postcomposition.
* The target central shift has coordinate log size ≤3H/k eventually, by norm comparison. Its boundary loss is O_s(d exp(3H/k−sL_end)). The buffer matching uses O_s(d exp(O_s(C)−L_b/2)) after increasing the starting scale, since L_sk/L_b is sufficiently small. The helper representatives have log coordinate size ≤s log ℓ. Fixed-length products and inverses add O_s(C), absorbed since C=o(H) and X₀ is fixed. Repair shifts thus meet the same e^(−370X₀)H bounds for sufficiently large n and H. Use the Taylor correction at all places above the assigned prime. Its coefficients cost at most b_sim log ℓ+O(C) at infinity and no extra finite denominators.
* Summing L/σ on each path by the square-root term costs O_B(L_end'). The channel sums are therefore O_B(T(C+L_b+H/k)) for targets and O_B(T(C+L_b))+O_s(T X₀ exp(−369X₀)H) for helpers, as in IR54. These satisfy the budgets in the stated order. The discrete word length is crucial here. A factor growing with d in the H/k term would invalidate the argument.
* The additional log length is O_{s,B,n}(dH+(1+log H)(1+log T+log H))=o(TH). Equal repetitions can be shared, since only finitely many channels occur at fixed n. All scales and sizes are common across labels.

This reduces the all-degree comparison to two small-alphabet comparisons at the single scale L_A. Merely setting the exterior lists to μ_{L_A} fails by their cardinality. [Contact](Contact.md) also excludes an introduction of freely independent variables by small-error formal paths. No proof of the two hypothesized comparisons or of the final height inequality is claimed.
