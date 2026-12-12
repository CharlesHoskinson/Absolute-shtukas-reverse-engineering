# Cost of translating algebraic masks

Local deduction in response to [IR51's balancing lemma, item 5](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/1c52b0995273689db8e970bd763a5becdc761f72/checkpoints/CP-IR51/abc/PRIORITY.md). The [Vojta preprint, pp. 19–24](https://raw.githubusercontent.com/openai/math/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Vojtas-conjecture-and-strong-Bombieri-Lang-December-11-2026/paper.pdf) uses integer unitriangular masks, a bounded alphabet at a chosen scale and approximate permutation matching for intermediate boxes. The following limitation concerns a proposed replacement by literal algebraic masks.

## A common alphabet

Let a torsion-free abelian group act freely on a set of masks. Fix an input law μ and an output alphabet A. For each of N distinct translations t, suppose tX lands in A with probability at least 1−ε for X of law μ. Then

    |A| ≥ (1−ε) N.

For each fixed X the N translated masks are distinct. Average their membership indicators. The bound also applies to matching to an output law supported on A with total variation error at most ε, and to arbitrary repetitions of symbols. Different input laws for each translation are outside this test. With M separate common-law channels covering the translations by assignment to one channel each, the sum of their alphabet sizes must be at least (1−ε)N.

Central translations in the upper unitriangular mask group act freely by adding to the upper right entry. In particular, allowing every residue in the additive quotient O_F/b O_F, with one chosen lift per residue, requires at least (1−ε)b^d output symbols for absolute degree d and integer b≥2. This uses only freeness of the rank-d integer lattice. The same counting applies to distinct elements acting in the quotient itself. [IR51](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/1c52b0995273689db8e970bd763a5becdc761f72/research/independent/53-december-audit.md) discusses the unbounded-degree difficulty. Even granting its small representatives, reducing their sizes does not reduce the number of residues. For an alphabet with log size bounded by B this forces B≥d log b + log(1−ε).

## Even individual basis shifts cost dimension

Suppose now the same finite law μ on masks is within total variation ε_i of its translate by each of r independent lattice basis shifts separately. For positive ε_i,

    log |supp μ| ≥ Σ_i log(1/ε_i).

Choose an origin in each orbit of the generated free lattice action and write the random mask as (orbit, X₁,…,X_r). Given the orbit and all other coordinates, the conditional law on coordinate i is a finite probability mass function p on the integers. Its total variation distance from its unit translate is at least max p, since the sum of absolute differences includes the rise from zero to the peak and the fall to zero. Its Shannon entropy is at least −log max p. Averaging conditional distances gives exactly the unconditional distance for this shift, because it preserves the conditioning variables. Jensen therefore bounds each fully conditioned coordinate entropy below by −log ε_i. Sum by the chain rule, using that conditioning on fewer coordinates increases entropy. The total entropy is at most the logarithm of the support size. Uniform independent intervals attain equality when ε_i are reciprocal integers. The independence assumption is necessary, as repeating the same direction leaves the support unchanged.

Thus changing the basis, skewing a box or reweighting a finite list does not remove this cost for simultaneous approximate invariance. The statement addresses direct translations and common distributions. It does not bound general low-rank discrepancies, encoding shifts by products across channels, or all possible routes to an unbounded-degree inequality. It does not contradict the rational preprint. [Finite checks](masks.py) include nonuniform weights and a dependent-direction control.
