# One copy of each prime cannot pay for moving depth

The [moving-prime count](../219/Moving.md) charges a factor equal to the product of the selected primes in a bound for the **number** of exceptional pairs. Can the same factor buy a pointwise inequality? Even if one selects only bad primes and replaces the product of consecutive real distances by the larger product of all three gaps, the answer is negative.

This is a local deduction for H-004 awaiting independent review. The example has conductor surplus. It does not contradict the coefficient-one comparison or resolve strict deficit.

## Statement

For a primitive high-dyadic triple L+R=H and an interior minimizing lift u, write

    E=lcm(u,|L−u|,H−u),    W=LRH E,    S={p : p divides LRH},
    P=rad(LRH),             [W]ₛ=the part of W supported on S.

Fix 0<θ<1/3 and θ+2/3<α<1. There are infinitely many triples with a unique minimizing lift, physical minimum comparable to H^((α−1)/3), and

    [W]ₛ / (P LRH)  ≍  H^(θ/3).                                    (1)

The prime responsible for this excess can tend to infinity. Consequently a bound [W]ₛ ≤ Cε P H^ε LRH fails for every ε<1/9 by choice of θ. The same holds with the smaller successive distance product Δ in place of LRH. Indeed Δ≤LRH by splitting one gap at u. This excludes a proposed extension of the [fixed-set theorem](../218/Depth.md), not the theorem itself.

## A sieve at the cubic crossing

Use the [moving midpoint family](../159/Shifts.md) with D=3^(4m), k=3. Fix a prime p≥5 and put a=floor(θ log D/log p), J=D^α. A choice with p growing is given at the end of the sieve. We will find j in [J,2J] with

    j ≡ D+16 mod 32,    j ≡ 1 mod 3,    v_p(D−j)=a,
    A=(D−j)/2,    B=(D+j)/2,    C=(D²+3j²)/4=A²−AB+B²,

such that ABC has no square divisor from primes other than 2,p. The factors are pairwise coprime. Here v₂(A)=3, B and C are odd, v₃(C)=1, and p divides neither B nor C.

First impose j≡D modulo p^a and the two small congruences. The progression contains T=J/(96p^a)+O(1) candidates. Exact valuation discards at most T/p+O(1). For each other prime r≥5 the condition r²|ABC excludes at most four residue classes modulo r². The linear factors each give one, and the quadratic has at most two simple roots modulo r since r does not divide 6D. Up to Y=D^(2/3) the number discarded is at most

    4T Σ_{odd n≥5} n^(−2) + O(Y) ≤ 0.56 T + O(Y).

Use 1/25 plus the integral of (5+2x)^(−2) from zero to infinity. Together with 1/p≤1/5 this leaves a positive proportion since T≫D^(α−θ).

For r>Y only C can be divisible by r². Write C=3n r², so n≪D^(2/3) and

    j² − 4n r² = −D²/3.

For each n there are at most two possible pairs (j,r). Indeed j/r modulo D²/3 is a unit square root of 4n. There are at most two roots since the modulus is a power of 3 and the difference and sum of two unit roots cannot both be divisible by 3. For two pairs (j,r),(j',r') giving the same root the cross difference jr'−j'r is divisible by D²/3 but smaller in absolute value, since j,j'<D/3 and r,r'<D. Thus the ratios agree. The fixed nonzero right side and positivity force identical pairs. This costs O(Y) more candidates. The sieve proves existence.

For fixed p, p^(a−1)≍D^θ. For a growing prime use any sequence p→∞, set a=p and take m nearest to (a−1)log p/(4θ log 3). Then p^(a−1)≍D^θ and T=D^(α−θ+o(1)) still dominates Y. This choice replaces the floor prescription and its constant-factor lower bound for T.

## Why the lift minimizes

Take L=B³, R=A³, H=DC, u=BC. The [grid calculation](../159/Shifts.md) gives an admissible lift and

    H−u=AC,    L−u=ABj,    E=ABCj.

Here j is coprime to ABC by reduction at primes dividing j. Since rad(D) divides C, we have S equal to the support of ABC. Thus

    [W]ₛ/(P LRH) = ABC/rad(ABC) = 4p^(a−1).

Also P≍D^(4−θ) and H≍D³. The step 4P exceeds H for large D. The physical size is comparable to j/D by the midpoint expansion with 3f′(1/2)>1. It tends to zero. Every other lift is exterior and has size greater than one by [AHE14](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/3185b14c88e6aaf33e7a283df496f46a78d64ef6/research/arithmetic-hodge-extension/07-frey-shadow-grid-and-certified-density.md). This proves (1) for the actual minimum.

The distinction from the target is quantitative. The corrected log size in [round 159](../159/Shifts.md) is (α−θ)log D+O(1), positive with room to spare. The extra depth can be much larger than a subpower while still smaller than the allowance j in that comparison.

## Checks

[Lean](../../formal/DepthCharge.lean) checks the cubic identities and the strict cross difference bound. The [integer replay](check.py) checks the sieve conditions, the true grid congruences, the lcm, the depth quotient and the large-square injection in finite ranges. The sieve estimates and analytic argument are paper proofs.
