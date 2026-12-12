# Goldbach as a question about two divisors

Fix even N ≥ 4. Keep the entire polynomial [n] = 1 + q + … + q^(n−1). For each split 2 ≤ a ≤ N/2 let b = N−a. No coprimality restriction applies here. In particular 4 = 2+2 and 6 = 3+3 are included.

The identity [N] = [a] + q^a[b] imposes addition on the two sections. Over the rational numbers, the zero divisor of [n] on the multiplicative group has one component for each divisor d > 1 of n, consisting of the primitive d-th roots of unity. Indeed q^n−1 has simple roots, division by q−1 removes 1, and the classical cyclotomic irreducibility theorem makes each orbit a single rational component. Equivalently one can count distinct orders of roots directly, without irreducibility. The poles of dlog[n] in the torus have precisely these orders, each with residue one.

Thus Goldbach asks whether every such N admits two sections each with just one order of zeros. This counts orders separately even if the sections coincide. A prime power p^k gives k orders, so the test excludes prime powers of higher exponent. A single reduced prime at q=1 would miss this distinction. A single complex root is also the wrong test.

## What disappears in the first derivative

At q=1 the logarithmic derivative of [a]/(q^a[b]) is −N/2 for every split. Any statistic depending only on N and this derivative is constant across the family. At N=48 both 7+41 and 13+35 give −24. Their order counts are (1,1) and (1,3). Both splits have squarefree summands. Even perfect control of the multiplicity lost inside each summand would leave this example unresolved.

Under q ↦ q^p, an order d pulls back to the orders e satisfying e/gcd(e,p)=d. These are pd and, if p does not divide d, d itself. Consequently a single order need not stay single. Any use of this transformation to count primes has to distinguish the extra components.

## A concrete next test

Let I(n) indicate exactly one order. Seek a lower bound for the coefficient of z^N in (sum over n≥2 of I(n) z^n)^2. This coefficient counts ordered Goldbach representations. Positivity for all even N≥4 is equivalent to the conjecture. As an intermediate experiment compare the profiles obtained by retaining only orders d≤B for increasing B, treating missing orders as unknown. The goal is to see how much information can be discarded while still ruling out composites. The exact criterion itself gives no lower bound or algorithmic speedup.

Run goldbach.py for an exact order-count sieve and an independent comparison to trial division for every even N from 4 through 1000.
