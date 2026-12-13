# A radical lower bound for every exponent in the base-three test

Local deduction for H-004 and the [cubic comparison](../122/Radical.md), pending independent review. The analytic input is the real form of Matveev's theorem in [Bugeaud, Mignotte and Siksek, Theorem 9.4, page 16](https://arxiv.org/pdf/math/0403046#page=16). The proof uses rational approximations to individual cyclotomic factors, extending [round 209](../209/Mass.md) beyond the moving family.

For either sign, as n tends to infinity through all integers,

    log rad(3^n ± 1) ≥ (3/4 − o(1)) (log n)² / log log n.             (1)

Here rad counts each distinct prime once, regardless of parity of its multiplicity. This is not a lower bound for the squarefree part modulo squares. The coefficient 3/4 belongs to this argument. We make no claim of optimality or priority.

## One multiplicative order

Let d≥3, r=rad(d), u=d/r, s=ω(d), and write the primes of r as q₁<⋯<q_s. Put P_i=∏_{j<i} q_j and

    b_d=max(log u, max_i log(q_i/P_i)),
    S_d=Σ_{ord_p(3)=d} log p.

We claim, with absolute constants,

    S_d ≥ (log d / log(30 log d)) (b_d − O(s+log log(3d))).          (2)

Write N=Φ_d(3), f=φ(d). The product identity is

    N / 3^f = ∏_{e|r} (1−3^(−ue))^μ(r/e).

Choose one of the following cuts. Either take F=1, U=1 and T=u, or retain in F just the terms e|P_i, with U=uP_i and T=u q_i. Choose a cut maximizing log(T/U)=b_d. Every omitted exponent is at least T and the exponent T occurs once. The rational F has logarithmic height at most 2^s U log 3 by multiplying numerators and denominators.

The remaining product is different from one. The absolute logarithm of the first factor is at least 3^(−T), whereas the sum of the absolute logarithms for the later exponents is at most (9/8) Σ_{j>T} 3^(−j) = (9/16)3^(−T). The same series estimate including the first term gives

    0 < |N/(3^f F) − 1| ≤ 4·3^(−T).

Indeed the first absolute logarithm is at most (3/2)3^(−T), and one can use the sharper bound 3 log(3/2)·3^(−T) by monotonicity of −log(1−x)/x.

By the [primitive factor calculation](../207/Orders.md), N=E∏ p^v_p(N) over the primes of order d, with E dividing d. If their number k exceeds (log d)² then (2) follows at once from p≥d+1. Otherwise apply Theorem 9.4 to the bases 3, E/F and these k primes, omitting a unit base. Their exponents have absolute value O(d) since log N=O(d). A modified height for E/F is at most O(2^s U+log d). The real estimate thus gives

    T log 3 − log 4 ≤ const · (k+2)^4.5 log(2d) (2^s U+log d)
                            · ∏_{ord_p(3)=d} (30 log p).

Taking logarithms after absorbing the additive constant yields
b_d ≤ Σ log(30 log p) + O(s+log log(3d)).
Since log(30x)/x decreases for x≥log 3 and p≥d+1, (2) follows. The factor F is important for squarefree d, where using only T=u gives no gain.

## A uniform estimate when there are many divisors

The definition implies log d≤2^s b_d. Indeed each new log q_i is at most b_d plus the previous sum and log u≤b_d. We deduce for all sufficiently large d

    S_d ≫ (log d)² / (2^s log log d).                                (3)

If log d / 2^s exceeds a sufficiently large multiple of log log d, then s=O(log log d) and (2) suffices. Otherwise one primitive prime suffices. To see it exists for large d, the product above gives log N=φ(d) log 3+O(1) by the convergent series over all positive exponents. Also d/φ(d)≤1+log₂ d by bounding the i-th prime below by i+1. Hence N>d≥E eventually.

For the minus sign put m=n and take d=e for e|m. For the plus sign write n=2^a m with m odd and take d=2^(a+1)e for e|m. These are precisely the cyclotomic indices. Their primitive primes are disjoint. With weights 2^(−ω(e)) the total weight is

    Z=∏_{p^v∥m}(1+v/2).

After normalization the mean exponent of p is v(v+1)/(2(v+2))≥v/3. Thus the mean log d is at least (log n)/3. By the second moment inequality, summing (3) gives

    log rad(3^n ± 1) ≫ Z (log n)² / log log n.                        (4)

For the plus sign the extra factor two halves the weight. Bounded d cost only a bounded amount in the numerator. This proves (1) along every sequence with Z tending to infinity.

## The coefficient when Z is bounded

It suffices to treat sequences on which Z is bounded, since a violating sequence would have bounded Z by (4). The number of divisors of m and all their prime exponents are then bounded. Put t=0 for the minus sign and t=a log 2 for the plus sign. We have log n=t+log m. Formula (2) gives (1) if we show

    Σ_d (log d) b_d ≥ (3/4)(log n)² − O_Z(log n).                   (5)

Indeed the total loss in the numerator from (2) is O_Z(log n log log n), and one may use log(30 log(2n)) as common denominator after discarding negative bounds. The finitely many indices d<3 may be ignored at bounded cost, defining b₁=0 and b₂=log 2.

For e|m write w=log e. Replace log d by t+w and use the gap score

    B_e = max(t+log(e/rad(e)), max_{p|e} log(p/∏_{q|e,q<p}q)).

For e=1 use B₁=t. For the minus sign this gives b_d exactly. For the plus sign, b_d≥B_e−log 2 because the prime two precedes every odd prime. The total replacement loss is O_Z(log n).

Retain just e with at most two distinct prime factors. The term e=1 gives t². For p^v∥m set x=log p. The terms e=p^i contribute at least

    Σ_{i=1}^v (t+i x) max(t+(i−1)x,x).

For v≥2 this is at least (3/4)v² x²+(3/2)vtx. The coefficient of x² is at least 1+v(v²−1)/3≥3v²/4, using x at i=1 and t+(i−1)x thereafter. The coefficient of tx is at least 1+Σ_{i=2}^v(2i−1)=v². For v=1 the term is at least (3/4)x²+(5/4)tx, or at least (3/4)x²+(3/2)tx−t²/4.

For p<q and y=log q each e=p^i q^j with i,j≥1 contributes at least

    (t+x+y) max(x,y−x) ≥ (3/2)xy + t(x+y)/4.

If m has at least two prime factors, the last terms cover the missing tx/4 at each singleton. If m has exactly one, use the second singleton estimate and t²/4 from e=1. The case m=1 is immediate. Expanding (3/4)(t+Σ v log p)² proves (5). For the minus sign and n=p² this score is exactly 3(log p)².

## Hodge consequences and limits

For the low dyadic triples with absolute terms 1, 3^n, 3^n±1, the plus sign always qualifies and the minus sign qualifies for 4 not dividing n. By [AHE35](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/64cf0ca844a184b471d5ada12ae038b2b882880a/research/arithmetic-hodge-extension/20-ten-stable-fields-and-dyadic-cost.md), (1) also bounds 2h_F+s_K below up to an additive constant in the bounded reference fields.

On the cubic family of round 122 with 4|n, the conductor is N=rad(ABC). Its odd primes include those of

    3^(n/4)−1,  3^(n/4)+1,  3^(n/2)+1,  3^n+1,  3^(2n−1)+1.

The first four multiply to 3^(2n)−1=4AB and are pairwise coprime away from two by successive squaring. The last equals 4C/3 and is coprime to AB away from two. Consequently

    log N ≥ (15/4 − o(1)) (log n)² / log log n.

The cubic comparison requires control on a linear scale in n. The conductor estimate alone gives no lower bound for the high dyadic splitting minimum.

[Lean](../../formal/OrderGap.lean) checks the logarithmic cost inequality and the estimates for the single and paired terms. The [replay](check.py) tests the cuts with exact rational arithmetic, the signed sums numerically and the cubic factorization. The global deduction remains a paper proof.
