# Counting the unrestricted interior grid by prime multiplicity

**Proposed local deduction, pending independent review.** For the primitive ordered triples of [the grid count](../039/Result.md), the number with $H\le X$ admitting any interior lift is at most

$$X^{6/7-1/100000}\exp(O(\log X/\log\log X)).$$

This needs no equation for the lift. It applies to the high-dyadic $S\le1$ locus by the same interior implication as before. Even one exceptional sequence could still violate the desired uniform inequality.

## Where a saving is needed

Work at $N/2 < H\le N$. Use base-$N$ logarithms and suppress $O(1/\log N)$ in exponents from dyadic boxes. All box counts cost at most the exponential factor above, denoted by $E$. Put $r=3/7$ and $d=10^{-5}$. For sorted effective edge divisors with logarithms $a\le b\le c$, the two counts in round 039 give exponents

$$a+b,\qquad 3-a-2b-2c.$$

If both exceed $2r-d$, then $b\ge r-d/2$, $3b\le3r+2d$, $a\ge r-5d/3$ and $c\le r+5d/4$. The effective divisors differ from radicals by bounded factors. Thus each gap has radical exponent $r_i$ between $r-2d$ and $r+2d$. We may now forget the lift. It suffices to save $8d$ from the cost $r_i+r_j$ of specifying two gaps.

## A modulus from the third gap

For each gap write $B_k$ for the product of primes of exact multiplicity $k$, for $1\le k\le16$. Keep all higher powers together as a tail. Box each $B_k$, the tail and its radical dyadically. A block costs its radical exponent $t$ to specify, with weight $w=kt$ in the gap. For the tail $w\ge17t$ and the same cost holds up to $E$ by the support lemma of round 039.

Free the same index $k\le16$ in two gaps, allowing empty blocks. Write $s$ for the sum of their costs. Specify everything else in those two gaps. In the third specify just one repeated block or the tail, of cost $t$ and weight $w$, giving a modulus $q$ equal to that entire prime-power factor. The third gap is determined once the first two are known. **The saving relative to those two gaps is**

$$\min(s,w)-t.$$

Indeed the unknown block products $x,y$ are coprime, and the signed gap equation gives $(x/y)^k$ equal to a fixed unit modulo $q$. There are at most $E$ possible residues of $x/y$. For each odd prime power the unit group is cyclic and gives at most $k$ roots. At powers of two the bound is $2k$ by the two cyclic factors. Combine by CRT and use the support bound on the number of distinct primes. The case $q=1$ has one class.

Within one class distinct reduced fractions have cross determinant a nonzero multiple of $q$. With dyadic scales $A,B$ their spacing is at least $q/(4B^2)$ in an interval of length at most $2A/B$. This costs $O(1+AB/q)$ per class, giving the saving. Only the cross determinant and its separation are formalized in [Lean](../../formal/EdgeBlock.lean).

## Why some choice works

Suppose every saving is below $e=8d$. On each gap the largest ordinary block costs more than $0.079$, since $4r_i-1\le3t_1+2t_2+t_3$. Thus any tail, with cost at most $1/17$, has $w-t<e$ by freeing a largest block on another gap. Its weight is at most $17e/16$.

Let $m$ be the largest ordinary block cost across all gaps. On either of the two largest gaps the weight is $1+o(1)$ since each is at least $N/4$. Each must have a repeated ordinary block costing more than $e$, since the repeated blocks costing at most $e$ and the tail together weigh less than $0.011$. On any gap away from a maximizer, every repeated block of cost $t>e$ has $t>m-e$ by the saving formula with the maximizer free. Consequently both large gaps have such a block of cost above $m-2e$, and **every** repeated block costing more than $e$ on either large gap exceeds $m-2e$, by using the other large gap.

On either large gap let $n$ count these blocks. Then $r-2d\le(n+1)m+0.011$, including the singles. Subtracting the radical exponent from the weight gives

$$0.56 < m\sum_{k}(k-1) < 0.591,$$

where the sum runs over those blocks. Indeed the omitted contribution is below $0.011$, and replacing each cost by $m$ changes the sum by at most $240e$. For $n\ge3$ the lower bound $n(n+1)((r-2d-0.011)/(n+1))/2$ on the middle expression exceeds $0.591$.

If $n=2$, then $0.139<m<0.201$ by the radical bound and the minimum weight $5(m-2e)$. Hence the integer sum is either three or four, forcing a square block. If $n=1$, then $0.208<m<0.43$, forcing a cubic block and $0.28<m<0.296$. The intervals are disjoint. The two largest gaps therefore share an index in either case.

Free that shared pair. Then $s>2(m-2e)$. The third gap has radical exponent above $0.428$ and singles cost at most $0.296$. Some repeated block must cost more than $e$ there too. Its cost is at most $m$ and its weight at least twice its cost, giving a saving above $e$. This contradiction proves the claim after summing boxes and height scales.

[Exact checks](check.py) test the numerical margins and the spacing argument on small examples. The asymptotic argument requires review separately.
