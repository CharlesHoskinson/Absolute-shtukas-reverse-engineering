# High-degree excursions in forward transport

Can higher-degree intermediate masks or elementary factors save the power of the number of variables in the first [IR77 expansion](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/63679bc25af7ac9bec56a34cf0945f17eefb551d/research/independent/79a-uniform-transport.md)? For forward paths with scalar offsets the answer is negative under the hypotheses below. The method replaces the first two homogeneous parts of [the affine argument](../129/Stages.md) by the quotient obtained by deleting constants from a word.

## Statement

Let G be the upper unitriangular group of size s+1 over ℚ[X₁,…,Xᵤ], s,u≥1. Give entry (i,j) step w=j−i. Write N for matrices with entry degrees strictly below w and K for matrices whose step-w entries have no terms below degree w. Both are subgroups by the path expansion of products and inverses.

Take a nonempty chain of forward transitions between finite uniform lists in G. Repetitions are allowed. Only the initial list of length M must lie in N. For a transition A to B sample g and U independently from A and B. For each U choose a word for U in simple moves I+aE with E a simple upper matrix unit. For each move with a(0) nonzero, let F be its preceding prefix. Require a partial permutation of A matching

    g ↦ g R(j),      R(t) = F (I+tE) F⁻¹,

for some nonzero rational j fixed for this word and occurrence. Let η bound the expected sum over these occurrences of the fractions missed. Assume η≤1/(4s) at each transition and write ε>0 for the first transition's bound.

At the terminal list assume that conditional on the coefficients of degrees ≥w in every step w, all coefficients of degrees <w are independent uniform on sets of size at least 2s. This holds for a full coefficient box with sufficiently long sides. It is stronger than the terminal assumption in the affine argument. Intermediate lists and words have **no degree cap**. All matches here are formal.

Then with D the dimension of the layer of degree w−1,

    D = ∑_{w=1}^s (s+1−w) binom(u+w−2,w−1),
    log M ≥ D log(1/(2ε)).

Thus the cost remains at least of order u^(s−1) log(1/ε) for fixed s. This concerns the list construction. It supplies no lower bound on actual packet leakage or on the costs of every arithmetic comparison.

## The quotient and the tests

Every g has a unique factorization n k in N K. In increasing order of step, subtract the known products nᵢₗ kₗⱼ for i<l<j from gᵢⱼ and split the result into degrees below w and the rest. Denote n by π(g). It is unchanged by right multiplication by K. Each coefficient at step w of π(g) is polynomial of weighted degree at most w in the input coefficients, assigning weight j−i to each coefficient of entry (i,j). Only coefficients of degrees below s matter, so all computations may be performed modulo the ideal of terms of degree ≥s.

Take as tests the nonzero polynomials f of weighted degree at most s in the coordinates of N, with those same weights. Left substitution n ↦ π(g n) preserves the class. Indeed each new coordinate has weight at most its step and the substitution has inverse n ↦ π(g⁻¹ n) by right K-invariance. Let p(A) be the maximum probability that f(π(g)) vanishes, over all tests.

At the terminal list p≤1/2. Conditional on the high coefficients, the map from the low coefficients to π(g) is triangular with identity diagonal blocks, hence has polynomial inverse. Substitution gives a nonzero polynomial of ordinary total degree at most s. Its zero fraction is at most s divided by the minimum side length. To see this, expand in the last variable of degree d, apply induction with degree s−d to the leading coefficient, then count at most d roots on each remaining line.

## Deleting constants

Number the relevant occurrences in order. Write cᵢ for their constant terms. Replacing every a by a−a(0) gives a word V in K, since each path of length w then has at least degree w. Inserting corrections just after the original moves and commuting them to the left gives

    V = R₁(−c₁) ⋯ Rₘ(−cₘ) U,
    U = Rₘ(cₘ) ⋯ R₁(c₁) V.

The original prefixes occur because each correction commutes with its own move. The reversal in the second formula is essential.

Fix U and a test f. List the factors in the second formula as S₁,…,Sₘ in their new order. Starting with the zero set of f∘π, impose successively that

    f(π(g Sᵢ(tᵢ) ⋯ Sₘ(tₘ))) = 0    for all rational parameters,

adding factors from right to left, i=m down to 1. These sets decrease since Sᵢ(0)=I. At a given step the old condition holds precisely when all coefficients in the suffix parameters vanish. On a line g Sᵢ(t) those coefficients are polynomials in t of degree at most s. Indeed the input matrix is affine in t before applying the weighted test.

The matching for Sᵢ decomposes the indices of A into chains, including singletons. There are no cycles since each step translates t by a fixed nonzero scalar on a free rational line. Each chain has one unmatched end. If the new condition fails anywhere on this chain, some suffix coefficient is a nonzero polynomial along the line. At most s positions on the chain can satisfy the old condition. Otherwise nothing is lost. [Lean](../../formal/OffsetChain.lean) verifies the root count summed over chains given these polynomials and distinct hit parameters.

Summing the losses bounds the fraction with f(π(g))=0 but f(π(gU))≠0 by s times the sum of missed fractions. Here we specialize the suffix parameters to the cᵢ and drop V by right K-invariance. For each fixed g, the probability over U of f(π(gU))=0 is at most p(B) by left substitution. Independence therefore gives

    p(A)(1−p(B)) ≤ sη.

Consequently p≤1/2 propagates backwards through any number of forward transitions.

## Recovering the starting directions

Choose 2ε<δ<1. More than half the destination indices in the first transition have every missed fraction at most δ. For each such index every required shift occurs at least once. Since both endpoints lie in N, the shift R(j) lies in N and hence so does R(t) for every t by linearity. Thus π(U) is the product of the reversed corrections alone.

The map from N to the degree w−1 layer taking those coefficients is additive. Cross terms have degree at most w−2. The images of the good π(U) span the full layer, since otherwise a nonzero linear test would vanish with probability greater than 1/2. Thus the available offset images contain D independent translations with loss at most δ each. The [line entropy argument](../128/Offsets.md#why-the-dimension-costs-entropy) gives log M≥D log(1/δ). Let δ decrease to 2ε.

## Limits

[Finite differences](../133/Mixed.md) extend the result to direction changes under a smaller loss budget.

For a reverse step one would need control after right substitution as well. Already with s=2 take k=I+X E₁₂ in K and x=I+E₂₃. Then π(k)=I but π(kx) differs from π(x) by X E₁₃. The quotient loses precisely information that can return under right multiplication. This is a failure of the proof technique. [The mixed-path result](../130/Reverse.md) still applies within its degree bounds.

The [checker](check.py) exercises both orders of corrections, the quotient action and the chain bound. No conclusion about equality after field evaluation of arbitrary high-degree entries follows from the [small-degree injectivity test](../131/Evaluation.md).
