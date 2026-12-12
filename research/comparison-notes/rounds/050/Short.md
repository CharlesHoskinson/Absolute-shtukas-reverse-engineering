# Unique cubic minima on shorter intervals

**Local deduction pending review.** Assume the semistable metric and grid comparison in [IR30](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/628bd329fae52d59274ebb1dc54757d0c7f721d0/research/independent/32-cubic-hodge-obstruction.md). We can shorten the first interval of [IR31](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/6da15034177f61b86dcd07f8b8845a8471bee03e/research/independent/33-exact-hodge-minima.md) from exponent 3/13 to 1/5, and slightly below. This strengthens the coefficient 20/39 for an exact minimum to 8/15, and gives an asymptotic count with the stated filters. This argument uses a stronger external squarefree theorem. It does not impose squarefreeness on the quadratic factor.

Let D=3ⁿ with n even tending to infinity, X=D^θ, and fix 1/5−η≤θ≤3/13, where η>0 is a sufficiently small constant from [Pandey, Theorem 1.1](https://arxiv.org/abs/2401.13981v3) ([arXiv v3](https://arxiv.org/abs/2401.13981v3)). For g in [X,2X] use

    A=(D−g)/2, B=(D+g)/2, C=(D²+3g²)/4, L=B³, R=A³, H=DC.

The number of g satisfying all the following requirements is asymptotic to

    (X/48) ∏_{p≥5 prime} (1−2/p²).

Require g≡D−16 modulo 32, 3∤g, both A/8 and B squarefree, at least (log log D)/2 distinct prime factors on each gap, and the unique minimizing lift to have raw coefficient gAB. Its log size is −2(1−θ)h_F/3+O(1). These give distinct j-invariants within each interval.

## Simultaneous linear sieve

At primes two and three the congruences give density 1/48 and both tested integers are units there. At each prime p≥5 exactly two distinct residues of g modulo p² are forbidden by the two linear factors. Thus sieving up to fixed P gives the truncated product with error O_P(1).

To bound the remaining loss **without assuming any progression version** of Pandey's theorem, first ignore the congruence restrictions. The possible integer values of A/8 lie in an interval of length X/16 at scale D/16. For B the length is X/2 at scale D/2. Each has multiplicity at most one as g varies. Over either full interval of length Y, the number passing the squarefree test through P but failing squarefreeness equals

    Y (∏_{p≤P}(1−1/p²) − 6/π²) + o_P(Y).

This is subtraction of the ordinary squarefree asymptotic from the elementary finite sieve, since every squarefree number passes the latter. Pandey's length hypothesis holds with fixed constants, decreasing η if necessary. The candidates lost after our congruences are a subset of these two tails. Taking D to infinity and then P to infinity proves the count for the first four filters.

## Why the other filters cost o(X)

Here are details of the extension of IR31 §§4–5. The count of integers below D³ with a given radical is D^o(1) uniformly. There are O(log D/log log D) possible prime positions by the factorial bound. The positive exponent vectors with sum at most 3 log₂ D are bounded by the corresponding binomial coefficient, giving the assertion. Thus rad(C)<D^(θ/2) costs o(X) since C increases with g.

Write C=∏ aⱼʲ with the aⱼ squarefree and pairwise coprime. Take J>12/θ and β=θ/(4J). The radical contribution for j>J is below D^(3/J). Unless in the preceding small set, some aⱼ for j≤J is at least D^β. If rad(C)≤X D^(β/2), the rest C/aⱼʲ has at most X D^(−β/2+o(1)) possible values. For a fixed rest and j, the range of aⱼ has length O(X² D^(−2) X D^(β/2))=o(1) on the indicated interval, by differentiating the j-th root. Thus rad(C)>X D^(β/2) for all but o(X) candidates.

For each of D−g, D+g and D²+3g² count prime divisors from 5 to X^(1/4). The respective numbers of roots are 1,1,1+χ_{−3}(p). The harmonic prime sums of IR31 §5 give means log log X+O(1), and the CRT gives variance O(log log X), since the summed errors over pairs are O(X^(1/2)/X). Chebyshev gives the support assertion because log log X=log log D+O(1). These exceptional sets were estimated before imposing any filters.

Finally 4N/H=AB rad(C)/(DC) is bounded below by a positive constant times rad(C)/D on the selected squarefree pairs. It dominates g/D by a growing factor. Thus the spacing between admissible shadows exceeds twice the distance from the specified one to the Hodge projection. The IR30 expansion at z=g/D gives physical size κg/D+O((g/D)³) with κ>0 and height (3/2) log D+O(1). Strict monotonicity of t and j on this half of the interval gives distinctness as in IR31. [Sample checks source](short.py) use the actual shorter intervals at θ=1/5. Each row records n, X, congruence count, linear squarefree count and number certified unique among those pairs. These checks do not test the asymptotic.

The varying parameter g is outside the single polynomial hypothesis in [the contact bound](Result.md). This is an exact minimum for many curves in specified intervals. It leaves open uniform separation with exponent at least 2/3.
