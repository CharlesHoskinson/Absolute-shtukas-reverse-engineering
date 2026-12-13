# Reverse steps in the first IR77 expansion

The [forward-stage bound](../129/Stages.md) extends to paths with changes of direction. The additional input is the **final left matching** of [IR77-U §§3–4](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/63679bc25af7ac9bec56a34cf0945f17eefb551d/research/independent/79a-uniform-transport.md). The key is to measure concentration at every starting point of an affine action. Measuring only at the origin loses the information needed for a reverse step.

This local deduction concerns formal list matchings. It gives no lower bound on the actual packet leakage just from a count of unmatched indices. It does not certify the external hypotheses of IR77 or IR79.

## Statement

Retain the polynomial step bounds and the terminal independence condition of [the forward argument](../129/Stages.md). Write D for the number of coefficients one degree below the maximum. Every step of a nonempty path is of one of these types.

* **Forward, A to B.** Use the scalar offset matchings of the forward argument. The expected sum of missed fractions for moves with nonzero constant term is at most 3/16. Moves with zero constant term need no matching for this proof.
* **Reverse, B to A.** Sample g from A independently of U from B. For fixed g, left multiplication U ↦ gU matches B to itself by a partial permutation. Write ρ for an upper bound on the expected missed fraction over g. On each consecutive run of reverse steps require the sum of these bounds to be at most 1/8.

For the first step let ε>0 denote its own bound on the expected loss, in the indicated sense. If the first step is reverse, assume the top homogeneous matrix of the initial list is fixed, as for an outside list of degrees at most w−1 on step w. No such condition is needed for a forward start.

Then the initial list length M satisfies

    log M ≥ D log(3/(8ε)).                                      (1)

There is no restriction on the number of direction changes. The numerical constants leave room for the reverse losses. They are not claimed optimal.

## The affine action

For a matrix g write g₀+z g₁ for its first two homogeneous parts, obtained by replacing each step-w entry f by zʷ f(X/z) modulo z². Write V for the D-dimensional rational space homogeneous of degree w−1 on step w. With Z(g)=g₁ g₀⁻¹ set

    g · x = Z(g) + g₀ x g₀⁻¹,      x in V.

This is an action because the substitution respects multiplication and Z(gU)=Z(g)+g₀ Z(U) g₀⁻¹. Define p(A) as the largest probability that g · x lies in a proper affine subspace, ranging over fixed x and subspaces, with g uniform on A. The terminal p is at most 1/2. Conditional on g₀ and for each fixed x, the map from g₁ to g · x is invertible affine. Any proper affine subspace therefore fixes at least one of the independent coefficients when the others are specified, or the event is empty.

**Reverse inequality.** For a reverse step B to A,

    p(B) ≤ p(A)+ρ.

Indeed for fixed x and affine subspace S the matching changes the probability of U · x in S by at most ρ after averaging over g. Conditional on U, the probability of g · (U · x) in S is at most p(A) by independence. This is why all starting points enter the definition.

A small example shows why the origin alone misses concentration. In size three with one variable X write coordinates in V as (a,b,c) for entries (a,b,cX) at (12,23,13). Choose a,b,c independently uniform on {0,1}, put g₀=I−cX E₁₂ and g₁=Z g₀ with Z=(a,b,c). At zero no proper affine subspace contains more than half the outputs. At x=(0,1,0) the outputs are (a,b+1,0), all in one plane.

**Forward inequality.** For a forward step A to B of loss at most η,

    p(A) (1−p(B)) ≤ η.

Fix x and a proper affine subspace S with parallel linear space W. In each starting fibre g₀, the event g₀ Z(U) g₀⁻¹ outside W has probability at least 1−p(B) by taking starting point zero for B. On this event one scalar offset translates g · x out of S whenever it starts in S. Indeed, by the prefix formula (2) in the forward argument, g₀ Z(U) g₀⁻¹ is a linear combination of the available shifts. The matching leaves g₀ fixed, hence also the term g₀ x g₀⁻¹. The line count from that argument charges at least all indices in S in this fibre to this move's missed count. Summing over fibres and averaging gives the inequality.

Read the path backwards. Starting from 1/2, a consecutive reverse run raises the upper bound by at most 1/8. Each forward step then restores the bound 1/2 since (3/16)/(1−5/8)=1/2. Every list therefore has p≤5/8.

## Initial entropy

Fix 8ε/3<δ<1. In the first step a fraction greater than 5/8 of the independently sampled words or left multipliers have missed fraction at most δ for every required matching, by Markov's inequality.

For a forward start, the corresponding Z(U) span V by the bound on p(B). Each is a linear combination of projected offset shifts in the coordinates Y(g)=g₀⁻¹ g₁. These shifts thus contain D independent translations.

For a reverse start the initial list B has fixed top part U₀. Each good g has a nonempty match, so g₀ U₀=U₀ and g₀=I. On Z coordinates its left action is translation by Z(g). The good multipliers supply D independent translations by the bound on p(A).

In both cases the [line entropy inequality](../128/Offsets.md#why-the-dimension-costs-entropy) gives log M≥D log(1/δ). Taking the limit proves (1).

## Applicability

[The degree test](../131/Evaluation.md) transfers the bound to matching over the field when evaluation is injective on the comparison polynomials.

The [S04 presentation](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/63679bc25af7ac9bec56a34cf0945f17eefb551d/checkpoints/CP-S04-IR77-uniform-transport.md) distinguishes the formal list matching from inverse packet matrices. Here a reverse step uses only the partial left permutation of the original forward expansion. No assertion about integral inverses is needed. A scaled monomial offset on a pure variable move is harmless because its constant term is zero. A nonscalar offset on a move with nonzero constant term, an evaluation-only matching, or an excursion into higher polynomial degrees is outside this result. The later rectangular and ring stages are not covered.

[Lean](../../formal/ReverseMask.lean) proves the finite double-count and the numerical reset. The [checker](check.py) tests the action, the need to vary the starting point, and alternating paths. The rest is a written proof pending review.
