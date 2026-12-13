# A fixed set of odd primes gives a necessary radical estimate

Local argument pending independent review. Use the normalization of [IR30 §§1–4](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/628bd329fae52d59274ebb1dc54757d0c7f721d0/research/independent/32-cubic-hodge-obstruction.md) and the coefficient-one question of [S03 §3](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/8967e6f0b6a98127edb47d05a755b91979e27466/checkpoints/CP-S03-independent-IR76-audit-and-strengthening.md). This extends the [base-three test](../122/Radical.md) to varying products of powers. The comparison being tested on the full semistable rational Frey family is

    s + max(0, log N − 2h) ≥ −εh − Oε(1)                    (1)

for every ε>0. Here h is the Faltings height, N the conductor and s the log size of the truncated ordinary extension.

**Necessary consequence.** Fix a nonempty finite set S of odd primes. For x tending to infinity through positive integers supported on S, (1) implies

    log rad(x²−1) = (2+o(1)) log x.                         (2)

The error is uniform in the exponents for this fixed S. In particular for **every fixed odd base** a>1 we would have log rad(aᵐ−1) ∼ m log a. This is a consequence of the proposed repair, not an unconditional radical bound.

## The lift and its support

Take k equal to the product of the primes in S and put

    D=x⁴,    A=(D−1)/2,    B=(D+1)/2,
    L=Bᵏ,    R=Aᵏ,    H=L+R=DC.

As k is odd, C is an integer. We have gcd(A,B)=gcd(AB,C)=1. For every prime p of D, the alternating expansion of C reduces modulo p to k times B^(k−1), since A≡−B. In fact vₚ(C)=vₚ(k) by lifting the exponent. Thus rad(D) divides C. This is the reason for including even those primes of S whose exponents in x may vary independently.

The model and coefficient of IR30 work verbatim with this composite exponent. Indeed D≡1 modulo 16 gives 8∣A and B≡1 modulo 8. In the minimal model the coefficients (L−R−1)/4 and −LR/16 are even. The reduced node is (0,0) at two. The fourth invariant L²+LR+R² is prime to the discriminant (LRH)²/256 by coprimality, so reduction is semistable and N=rad(ABC).

Set m₀=L−BC. Reduction modulo A and B gives AB∣m₀, so m₀/4 is even. At odd primes of LR this meets the zero node, and at odd primes of H the condition is met because L−m₀=BC and rad(D)∣C. Thus the chosen lift is admissible. Its fraction is BC/H=B/D. [Lean](../../formal/OddSupport.lean) proves the factorization, the supporting divisibility and the two divisibilities of the node coefficient.

## Conductor accounting

With t=L/H, expansion at D=∞ gives t=1/2+k/(2D)+Oₖ(D⁻³). The IR30 period formula and f(1/2)=1/2, w(1/2)>0 therefore give

    s≤−log D+Oₖ(1),    2h=k log D+Oₖ(1).

Only the upper bound from one lift is needed. Write Q(y)=y/rad(y) and T=log Q(ABC). As ABC is comparable to D^(k+1) for fixed k,

    s + max(0,log N−2h) ≤ −min(T,log D)+Oₖ(1).

Applying (1) first with ε<1/k and then letting ε tend to zero forces T=o(log D). As x²−1 divides AB=(x⁸−1)/4 for odd x (the complementary factor is (x²+1)(x⁴+1)/4), divisibility of Q gives (2). Also aᵐ−1 divides x²−1 at x=aᵐ. The order argument of [round 122](../122/Radical.md) now gives primes of order m occurring simply in aᵐ−1 for a density-one set of exponents for each such base. The fixed-support hypothesis matters because h/log D grows with k.

**Exact criterion on these curves.** The converse holds with the additional cofactor estimate. On this family (1) is equivalent to (2) together with log Q(C)=o(log x). Indeed (2) at x⁴ controls Q(AB), and the coprime decomposition gives T=o(log D). Then N=D^(k+1−o(1)), so the fraction spacing 4N/H tends to infinity. The specified lift uniquely minimizes eventually. Its size is asymptotic to a positive constant times 1/D because k f′(1/2)>1 by IR30. Thus s+max(0,log N−2h)=−T+Oₖ(1). Conversely (1) implies the cofactor estimate by divisibility.

## Two failure checks

Omitting a prime of D from k breaks the shadow congruence at that prime. For instance D=5⁴ and k=3 give 5∤BC. The same substitution with an even denominator needs a new dyadic argument. For D=2ʲ, j≥5, use A=D/2−1, B=D/2+1 and orient L=Aᵏ, R=Bᵏ. Translation to the even gap gives the model with roots 0,L,H before minimization. Its quadratic coefficient −(L+H) is 1 modulo 4, and the raw coefficient at the translated node must be divisible by eight. But the prescribed shadow A(H/D) is odd because H/D is odd. The [checker](check.py) tests both failed substitutions. This excludes this particular lift, not all families for base two.
