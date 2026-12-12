# Verifying the finite criterion at logarithmic sample size

Use the [finite criterion](Result.md). Write Y=log X and T=Y/log Y. Choose Q=ceil(256Y), M=2Q² and D=floor(2T). By the prime number theorem take any two distinct primes d,e in [T/4,T/3] for all sufficiently large X.

We have log M=(2+o(1)) log Y. Thus M^max(d,e)≤X, D<9 min(d,e), and the sample has O(Y²) elements. The SC4 prime sum is (256√(2/20)+o(1))Y after omitting primes ≤7 and d,e, whereas eight times its logarithmic size parameter is (16+o(1))Y. The degree inequality first gives r=O(Y) since r<M/10. Then log(floor(M/r)/2)≥log Y eventually. Hence r≤2T and the integer degree cap holds.

The log of W is at most (4+o(1))Y using D!≤D^D. Before the gcd restriction the primes from Q/2 to Q have log sum (128+o(1))Y. At most O(Q/T)=O(log Y) integers in this range are 1 modulo d or e. Thus the gcd restriction costs o(Y). The first product requirement follows since log(X(D! H+W X⁸))≤(13+o(1))Y.

Fix (a,b) and an i with a∤i. A discarded prime satisfies

    bi−aj=k(p−1),     0≤j≤D.

Here k cannot be zero by coprimality, and |k|≤2T²/Q for all large X since |bi−aj|≤2T²/3 and p−1≥Q/3. This is less than a, so for each k the prime p lies in one residue class modulo a. Even counting composite integers, the total number of removals for this i is bounded by

    (4T²/Q)(1+4Q/T) ≤ 20T.

The lost log weight is at most (20+o(1))Y. The remaining product exceeds W as required. The count is per coefficient. Removing the union of the bad primes over all i would not give this bound.

The five [Lean implications](../../formal/PowerSamples.lean) check the first-order power shift, the two-lift choice, nonzero collisions, the single residue class and frequency factoring. The prime number estimates, interval theorem, polynomial comparison and sample size argument remain written proofs.
