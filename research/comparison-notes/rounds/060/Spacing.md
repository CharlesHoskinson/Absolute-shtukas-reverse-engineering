# Counting exceptional Gaussian lifts as the angle multiplier varies

**Local deduction on the period identities in [IR38 §4](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/3c9706c257c0b31f23d964a564bc3168442a7615/research/independent/40-gaussian-lifts.md), pending review.** Fix a compact interior shape interval I and ε>0. Write T=log X₀ for a large height cutoff X₀. Use [these parameters](Denominator.md), and count tuples giving

    H≤X₀,     t=L/H in I,     S=|f(t)−u/H|/w(t) ≤ H^(−ε).

This includes any fixed positive linear loss in h_F at large height on I after decreasing ε, since h_F=(log H)/2+O_I(1). Count only k≥k₀(I,ε). The excluded bounded k cannot support a dispersed sequence.

* For arbitrary A,B the count is O((T/log T)²).
* In the IR38 power family A=a^r, B=b^r, k=2r, the count is O(T/log T). No progression restriction on b, prescribed prime for a or totient bound is needed.
* In that power family with |t−t_*|≤C/k for a prescribed t_* the count is O(√(T/log T)). More generally for a window |t−t_*|≤η the bound is O(η T/log T+√(T/log T)), uniformly for 0≤η≤1.

Counts are for the displayed lift u only, and allow exact zero. No Diophantine approximation assumption about transcendental zeros is made.

## Uniform branch estimate

Put θ=arctan x, t=sin²(kθ), σ=sign(sin(kθ)cos(kθ)), and

    b₀(t)=(f(t)−t)/√(t(1−t)),     F(x)=b₀(t(x))+σx.

Then S=√(t(1−t)) |F|/w(t). Thus x≤C_I at all candidates. Also kθ is at least a positive constant depending only on I, so x≥c_I/k. There are O(k) monotone branches cut by kθ in consecutive intervals of length π/2. Within each branch the constraints t in I and x≤C_I cut out an interval. On it

    t′=2k σ√(t(1−t))/(1+x²),
    σ F′=1+2k b₀′(t)√(t(1−t))/(1+x²) ≤ −c k

for k sufficiently large, since IR38 (8) gives continuous strictly negative b₀′ on I. For two candidates on one branch ordered by H₁≤H₂,

    |x₁−x₂| ≤ C H₁^(−ε)/k.                                      (1)

On a window of radius η around t_*, for each sign the possible x are in an interval of length O(η+5^(−kε)) by the bounded derivative of b₀ and H≥5^k. Here D≥5 because odd coprime A,B with D=1 have XY=0. The range of k arctan x therefore meets only O(1+kη) branches.

## Height gaps

For fixed k distinct tuples have distinct reduced x. The lower spacing is 1/(A₁A₂)≥1/(2√(D₁D₂)). Combining with (1), taking logs and increasing k₀ gives

    log H₂ ≥ c ε k log H₁.                                       (2)

Indeed log D₂ ≥ (2εk−1)log D₁ + 2 log(k/(2C)). In the power family use y=x^(1/r)=b/a. Along the entire segment between the two x values, |dy/dx|=y/(rx) is uniformly bounded by the lower bound c_I/k and k=2r. Since a≤(2D)^(1/k), (1) and 1/(a₁a₂) spacing give

    log D₂ ≥ (ε k²−1) log D₁ + k log(k/C′) − 2 log 2,
    log H₂ ≥ c′ ε k² log H₁.                                    (3)

For the narrower IR38 choice a=P^n with fixed P for that k, the reduced denominators are nested. For any two distinct candidates on one branch, 1/max(a₁,a₂) is a lower bound, giving max(n₁,n₂) log P ≥ ε log H₁ + log(k/C′). In particular fixing n cannot furnish repeated exceptional choices on the same branch at large k.

## Summation

By (2) each branch contributes O(1+log T/log k) tuples. For k≤2T/log T the sum over O(k) branches is O((T/log T)²), by splitting at the square root of the cutoff. Above it D≤√T, so only O(√T) pairs of positive A,B occur for each of O(T) choices of k. This tail is smaller than the asserted bound.

For the power family, |log y|≤C log k/k and y≠1. Thus 1/a≤|y−1|≤C′ log k/k, so log a≥(log k)/2 eventually and log H≥c k² log k. Hence k≤K=C″√(T/log T). Summing the per-branch bound over O(1+kη) branches gives O(K+ηK²). Explicitly, k≤√K contributes O((√K+ηK) log T), and log T/log k is bounded in the remaining range. This proves all three assertions.

## What a fixed-rate example would need

In a dyadic interval of **log height** there is at most one candidate per branch at each large k by (3). A repeated strategy within the same branch requires rapidly growing log heights. The argument permits one exceptional rational approximation for every new k, and it gives no unconditional exclusion of an infinite sparse sequence. The [translation calculation](Translation.md) treats other grid points separately.
