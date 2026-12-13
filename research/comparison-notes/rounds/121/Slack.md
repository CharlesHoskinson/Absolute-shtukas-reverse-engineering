# The error needed at coefficient one on the cubic family

Local deduction pending review, using [IR30](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/628bd329fae52d59274ebb1dc54757d0c7f721d0/research/independent/32-cubic-hodge-obstruction.md) and the normalization of [S03 §3](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/8967e6f0b6a98127edb47d05a755b91979e27466/checkpoints/CP-S03-independent-IR76-audit-and-strengthening.md). Write h for Faltings height, s for the log size of the ordinary extension and B(E)=max(0,log N_E−2h) for positive conductor slack.

**Claim.** Along a sequence of semistable rational Frey curves with h tending to infinity,

    s + B(E) ≤ −log h − log log h + O(1).

In particular the coefficient-one estimate s≥−B(E)−log h−O(1) fails. This leaves open the proposed estimate with error εh for every fixed ε>0, and makes no assertion about the conductor-deficient subfamily alone.

## Two simultaneous prime powers

Use IR30 with n=4·5ᵏ, D=3ⁿ, A=(D−1)/2, B₀=(D+1)/2 and C=(D²+3)/4. Then n≡4 modulo 8 as required. The minimal equation, truncated lift and metric calculation of IR30 give

    N_E=rad(A B₀ C),    2h=3 log D+O(1),    s≤−log D+O(1).

By lifting the exponent at 5, v₅(A)=1+k since 3⁴−1=80. We choose k to force a second, independent saving in C.

For every a≥1 choose k=kₐ in [3,3+36·37^(a−1)) congruent to 3 modulo 36 such that 37ᵃ divides 8·5ᵏ−1. Start with k₁=3 since 8·5³−1=999. Given kₐ, add j·36·37^(a−1), 0≤j<37. Indeed 5³⁶≡1000=1+27·37 modulo 37². Raising successively to the 37th power gives

    5^(36·37^(a−1)) ≡ 1+27·37ᵃ   modulo 37^(a+1).

Thus the next quotient digit changes by 27j modulo 37, so exactly one j works. The sequence is nondecreasing and unbounded since no fixed positive 8·5ᵏ−1 is divisible by all powers of 37.

Now 2n−1=8·5ᵏ−1 is divisible by 9 because 5⁶≡1 modulo 9 and k≡3 modulo 6. Its quotient by 9 is odd. Since 3⁹≡−1 modulo 37 and 37² does not divide 3⁹+1, lifting the exponent in C=3(3^(2n−1)+1)/4 gives

    v₃₇(C)=1+v₃₇(2n−1)≥1+a.

## Size comparison

Both prime powers occur in the product defining the conductor. Hence

    N_E ≤ A B₀ C / (5ᵏ 37ᵃ),
    log N_E − 2h ≤ log D − k log 5 − a log 37 + O(1).

The positive part needs care when a digit lift leaves k unchanged. Since k≤37ᵃ+3, replace a log 37 by the weaker log k−O(1) before taking the positive part. The resulting upper bound log D−k log 5−log k+O(1) tends to positive infinity. Adding s leaves −k log 5−log k+O(1). Finally h=6·5ᵏ log 3+O(1), which gives the claim.

The [modular check](slack.py) verifies the lifting digits and tests divisibility directly modulo the predicted prime powers without building the full curves.
