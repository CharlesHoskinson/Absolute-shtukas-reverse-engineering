# A sparse exceptional set for Brox's comparison norm

Independent counting consequence of [Moment](Moment.md) applied to [NF1–NF3](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a8adec04d058dcc97df31891845b288eeced5bef/manuscript/24-number-field-quotients.md) and [TN2–TN3](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a8adec04d058dcc97df31891845b288eeced5bef/manuscript/34-trace-norm-obstruction.md). Local deduction pending review.

For nonzero projective triples a+b=c over F take P=a/c and the three marks 0,1,∞. Denote absolute degree by d, normalized log discriminant by δ and normalized radical by R. Put h₂ equal to the Euclidean triple height. For each P one may choose any nonzero finite étale algebra over F of rank N with minimum factor degree d₀. For the relaxed target line with inverse different define

    U(P) = inf_{φ≠0} ℒ(φ) − ½ log(Nd₀)
         = h₂ − R − δ − ½ log 3.

The last equality is TN3. Primitive coordinate ideals record exactly the contacts with the three marks, including for nonprincipal common ideal. Thus R≥B. Since h(P)≤h₂, for any H≥0 we obtain

    Σ_{h₂≤H} exp((2d/3)(U−h₂+δ+½ log 3)) ≤ exp(Cd E(H)).

In particular, for any real u,

    #{h₂≤H : U≥u} ≤ exp((2d/3)(H−δ−½ log 3−u)+Cd E(H)).

There is also the proportional version. With 0≤ε≤1 replace H−u by (1−ε)H for the condition U≥εh₂. This gives an estimate uniform in the chosen source algebra, its splitting and F. It is a count over one field at a time. The moment bound uses the radical directly and is independent of any comparison conjecture.

For rational points of height ≤H the number failing the ε test is at most exp((2/3)(1−ε)H+O(√(H/log H))) as H grows, compared with order exp(2H) points in the ball. More generally, any family of distinct points in the ball of size M satisfies

    average(U) ≤ H−δ−½ log 3 − (3/(2d)) log M + O(E(H))

by convexity. This compares actual norms on average. TN3 alone yields no saving in log M.

The bound still permits exponentially many exceptions. It gives neither a pointwise estimate for U nor a construction of a geometric comparison of independently controlled norm. In particular it cannot certify the P0 exit.
