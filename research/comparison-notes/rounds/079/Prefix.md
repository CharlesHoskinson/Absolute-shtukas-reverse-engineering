# Repair before entering the number field

Local deduction pending review. Combine [IR52.1](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/438fe509fa66209c5f72adc9bbdc4a73ed1283e5/research/independent/54-field-interpolation.md) with the [OpenAI construction](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/OAI/NumberTheory/Vojta/Unbounded/LinearForms/Central/LargeBox.lean) and the integer buffer of [§4](https://raw.githubusercontent.com/openai/math/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Vojtas-conjecture-and-strong-Bombieri-Lang-December-11-2026/paper.pdf). This gives a simultaneous construction for the scaled shifts at fixed shape. Its constants are not uniform in the field degree.

## The interface

Use upper unitriangular matrices of size d+1 and a nondecreasing surjective weight from indices to 0,…,s. In this note d is mask dimension. A move I+tE_ab is horizontal when the weight jump is zero or one. Left translations preserve horizontality, including by algebraic masks. Assume sections and horizontal polynomial samples as in [Overlap](Overlap.md). The error of a layer is its discrepancy rank divided by list length times packet input dimension. Errors add under composition by telescoping and average on diagonal batches. A permutation missing a fraction ε costs at most ε since each bad input has just one output block.

Fix common integer polynomials f_i of bounded degree in r variables (one polynomial per label, common degree bound), one tuple ξ of algebraic integers and constant jets f_i(ξ+U)=Y_i mod (U)^s. Suppose f_i≡f_* coefficientwise modulo ℓ^s at each helper's assigned prime. IR52 gives this with Y_i=τ^(2s−1)y_i. No division by τ is used in this construction.

Use the finite grid of [Grid.lean](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/OAI/NumberTheory/Vojta/Unbounded/LinearForms/Central/Grid.lean). For multiplicities c_k in 0,…,M define

    P_i,c(X) = Σ_k c_k f_i(X−k),     U_i(c,j) = A(P_i,c,j),
    V_i(c,j) = A(P_i,c,ξ+j).

A is the Taylor matrix whose top row consists of the truncated Taylor coefficients and other polynomial rows are the fixed monomials of degree <s. In particular U_i is integral over ℤ and U_i≡U_* mod ℓ^s by integral Hasse differentiation. V_i lies over the number field. Increasing c_j by one multiplies V_i on the left by the central element z(Y_i), except at wraparound. The permutation itself is common to all labels.

## An explicit finite comparison

Take an integer box X large enough that right multiplication by each U_* loses at most ε of its uniform law. Such a box exists for this finite family by taking the entry of gap w in [−R^w,R^w] and increasing R. For each c,j choose a permutation matching x' to xU_* whenever possible. At the helper the same permutation must carry x' to xU_i. On good edges these two integer masks agree modulo ℓ^s. On bad edges keep the old mismatch. Repeat with a common integer buffer H on the left, a grid of Hermite orders for the coordinate moves, and an independent repair repetition. All repetitions are uniform. A large buffer can be chosen by the same box argument, with precise costs below.

1. Repair each good helper edge h x' → h xU_i by the identity-residue construction below. For the target use the matching permutation alone. This gives insertion with the same matrix modulo ℓ^c₀ at every assigned prime, where c₀ denotes required precision.
2. Move h xU_i → h xV_i along the r coordinate lines with shifts ξ_k. These curves are horizontal by the Taylor vanishing argument in [CoordinateRestriction](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/OAI/NumberTheory/Vojta/Unbounded/LinearForms/Central/CoordinateRestriction.lean#L63-L77). Each line uses the same Hermite matrix across labels because it depends only on nodes, orders and shift. Use cardinal Hermite sampling with denominators supported below m, and assume all simulation primes exceed every node count. Take distinct order indices per coordinate, tensoring untouched slots with identities. This harmless enlargement is charged below.
3. Match h xV_i to z(Y_i) h xV_i by the common cyclic color permutation in the appropriate direction. Its mismatch is at most 1/(M+1).
4. Undo the coordinate moves and the insertion with z(Y_i) on the left. For the reverse insertion, reverse the repair word and use separately corrected matrices for negative shifts in reverse order. The target permutation is reversed as well. The added central multiplier commutes with all masks. The integer buffer permutations therefore still work.

This gives identical input and output symbol maps after removing the central factor. The symbol is the product hx with its list multiplicity. The constituent matrices are nonsingular and congruent label by label to the target modulo the prescribed power. With rational cardinal interpolation they are even units locally at those primes, by determinant one up to signs. Here the matrices are over the number field with rational denominators. The argument works at every sufficiently large split test prime, simultaneously at all reductions, since all field shifts come from the same ξ. Apply [one-index descent](../078/Wire.md) for rational matrices if needed.

## Repair of an integer edge

For u≡v mod ℓ^s the entries of u⁻¹v above the diagonal are divisible by ℓ^s. Factor in decreasing row order, avoiding cross terms. For weight difference w≥2 split the root through an index of weight one higher than the starting weight. Use the commutator of the first root with shift ℓ and the second with shift t/ℓ. Recursing expresses each step by horizontal shifts divisible by ℓ. For jumps zero and one use t directly. Surjectivity and monotonicity supply all intermediate indices even with repeated weights. At most
K=binomial(d+1,2)·(3·2^(s−1)−2) moves suffice from the recurrence l₁=1, l_w=2+2l_{w−1}.

For a current integer prefix u₀ and move e(t), use the corrected interpolation of [Overlap](Overlap.md) with target shift zero. To attach node j, pair h with h u₀ e(j) u₀⁻¹. The same pairing works on output since e(t) commutes with e(j). Complete arbitrarily to a permutation and conjugate by it. Thus even the completed part has identity residue. Take H large enough that all these finitely many translations lose at most ε_H each. This is precisely where using integer prefixes matters. For algebraic u₀ the conjugate need not be integral over ℤ and there need be no such pairing. Parallel repairs reuse a single node and order index. Pad short words by identities.

## Costs and remaining obstruction

Let λ(h) denote the bound in (1) of Overlap divided by Nb, using the chosen degree h parameters. Let h₀ bound the coordinate curve degrees and use h=1 for the repairs. Total relative leakage is at most

    2ε + 2K(λ(1)+2ε_H) + 2r λ(h₀) + 1/(M+1).

Choose parameters meeting the depth condition in Overlap. For fixed data and desired leakage one can take σ small, then q large with c₀≤floor(σq/2), and simulation primes above the node counts. With m nodes and ν orders per coordinate and N' repair slots, the list length is

    |H| |X| (M+1)^(m^r) (mν)^r N'.

If T bounds absolute repair shifts and J bounds the house of ξ, joint absolute row height including rational denominators is bounded by

    O(K[N' log(2+m'+T)+ max c₀ log ℓ] + r mν log(2+m+J)),

where m' is the repair node count. This follows by submultiplicativity and the common denominators in Overlap, since each parallel layer takes a maximum. For an empty helper set omit repair costs. Large target shifts can enter T through u⁻¹v. The list also contains two large boxes. This estimate alone does **not** give the tiny helper budget or the small endpoint alphabets of Proposition 4.1.

A possible refinement is to compress only the integer prefix by the paper's expansion and reduce its internal masks at helpers before repair. The required boundary data at the coordinate layers are then reduced integer x_i multiplying U_i and V_i on the left. Common coordinate matrices and common color turns survive such a replacement provided x_i is independent of color and node. Deriving the full bounds as d and r grow, controlling the extra house of the scaled inputs and producing the uniform decoder remain open. No independent global inequality is claimed.
