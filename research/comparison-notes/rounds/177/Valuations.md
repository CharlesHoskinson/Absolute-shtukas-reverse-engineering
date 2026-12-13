# The parity choice in the product-of-valuations input

This concerns [Pasten, arXiv:1705.09251v4](https://arxiv.org/abs/1705.09251v4), specifically the [cited edition](https://arxiv.org/pdf/1705.09251v4#page=69). No claim about later editions. The conclusion of Theorem 16.7 survives the following issue in its proof.

On pp. 67–68, Theorem 16.4 requires an admissible factorization N=DM and either semistability with M nonprime, or a Frey curve with M divisible by at least two odd primes. On p. 69 the even case takes M equal to the entire dyadic part. This choice does not justify the invocation for a non-semistable Frey curve. Also, the number of odd primes is ω(abc)−1 even when 2 is absent from the conductor, since precisely one entry is even.

Here is a repair using the stated hypotheses. For coprime positive a+b=c, write R=rad(abc), and for the Frey conductor use N=2^r times the product of the m odd primes p_i dividing abc. Use the reduction facts on p. 69, in particular r≤8 and v_{p_i}(Δ)=2v_{p_i}(abc). Fix a tolerance ε>0 and choose a smaller η>0. For bounded m use Proposition 15.1 on p. 62. For m large, set k=2 for even m and k=3 for odd m.

For each cyclic string of k consecutive primes take M equal to their product times 2^r, and D=N/M. Then D is squarefree with a positive even number of primes and coprime to M, as required on p. 14. M contains at least two odd primes. Theorem 16.4(ii) applies for N sufficiently large. Multiply over all m starting indices. Each prime occurs k times in the omitted part and m−k times in D. Therefore
$$
 \left(\prod_{i=1}^m 2v_{p_i}(abc)\right)^{m-k}
 \le N^{(8/3+η)m+k}2^{r(m-k)}.
$$
After taking roots the dyadic constant is at most 256. The remaining dyadic divisor count is O_η(R^η) by Lemma 15.2, p. 63. Since 1+v≤2v at positive v and N is comparable to R, taking η<ε/3 and then the bounded-m cutoff sufficiently large gives
$$
 d(abc)\ll_ε R^{8/3+ε}.
$$
Here d is the number of positive divisors. Small N is covered by the bounded-m case. This verifies the deduction from the cited inputs, without independently proving their modular or transcendence arguments.
