# The two comparison problems can have different optimal costs

Local argument pending review. Use [IR62 §4](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/1f87609289ef9ff28688eef81bda7c64fc592f34/research/independent/64-qwitt-slopes.md), [IR64 §5](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/2369d9ad0643d674fef32db5aa43149876b96317/research/independent/66-qwitt-rank.md) and [Reciprocal](Reciprocal.md). For an arbitrary quadratic point field F and reduced contact Γ let λ be the shortest Euclidean length of Γ* in the sum metric over both embeddings. At level one the infimum L of ordinary signed costs from a line of degree h satisfies

    h + log λ − ½ log(2/√3) ≤ L ≤ h + log λ.                  (1)

The same lower bound holds at every level with full primitive support. With primitive weight fraction ρ>0 subtract ½ log(1/ρ) on the left. These statements allow ordinary finite scalar extension.

Indeed the cost equals h minus the degree of the saturated image line. A shortest vector defines a rational line of degree −log λ and realizes the upper bound after extension. By descent of maximum slope in IR62, every image line has degree at most max(−log λ, −½ log covol(Γ*)). For any planar lattice, extend a primitive shortest vector to a basis and subtract an integral multiple of the first from the second to bound its parallel component by λ/2. The perpendicular component has length at least √3 λ/2. This proves (1). IR64 (9) gives the assertion at every level.

## A family with a growing gap

Let n≥3 be odd with n and n+2 squarefree. Set a=−n, b=(n+1)/2 and c=n+2. Then Δ=−n(n+2) is squarefree and 1 modulo 4. The point is imaginary quadratic. The zero ideal P of f in Reciprocal has P²=(n), and Γ=P·(rad b) because all primes of b are unramified. Hence

    Γ* = P/(n rad(b) √Δ),    R=½ log n + log rad b.

An element of O_F is (s+t√Δ)/2 with s,t rational integers of the same parity. Membership in P is equivalent to n dividing s by reduction at each ramified prime over n. Its squared length is (s²+n(n+2)t²)/2. For even t the minimum among nonzero vectors in P is 2n², and for odd t it is n(n+1). Thus

    λ²=(n+1)/(n (rad b)² |Δ|),
    log λ = −R−δ+½ log(n+1).

In IR65 the comparison at level and weight one costs exactly h−R−δ, since J=(rad b)⁻¹ and there is no rounding. Therefore even optimizing IR64 over all levels with full primitive support costs an additional ½ log(n+1)+O(1). As h=½ log n+O(1), the gap is of height scale. The signed costs themselves can be negative. This is not a counterexample to an upper height bound.

There are infinitely many such n. Among odd n≤X, each odd prime square p² eliminates at most X/p²+2 candidates by the two excluded residue classes modulo 2p². Summing to √(X+2) and bounding Σ_{odd j≥3} j⁻² by 1/9+1/6 leaves at least (2/9)X−O(√X) choices. This uses coprimality of n and n+2 for odd n.

In the opposite direction the homogeneous construction does not by itself estimate h−R−δ. Its value here is that, across all reciprocal quadratics, it incurs bounded overhead beyond that arithmetic difference.
