# Removing four-cycles from a rotation flag problem

Local proof awaiting independent review. Use the [adjacent flag moves](../117/Flags.md) and the [degree-five reduction](../118/Descent.md). This concerns the maximum extra index in a fixed frame over unramified fields.

Write n=2m+b with 0<b<m/2. Put s=m−2b. **If rotation by s in dimension 2s+b occurs in degree five, then rotation by m in dimension 2m+b occurs there.** The proof works over every prime. Each implication removes b cycles of length four, using only one double-descent branch of type v per cycle.

Consequently it suffices to treat reduced pairs satisfying

    2 < m/b < (3+√5)/2,     b=n−2m.

Indeed the smaller discriminant is (2s+b)²−5s(s+b)=b²−bs−s². When m/b>(3+√5)/2 this is negative, so round 118 reduces the smaller problem back to degree five with no increase in dimension. The equality case is irrational. Coprimality survives, since gcd(s,b)=gcd(m,b). Each successful removal strictly decreases dimension. For example (n,m)=(401,200) reduces repeatedly to (5,2). The smaller discriminant condition matters: (27,11) would leave (7,1), a cycle too long for degree five, even though (27,11) has a certificate.

## The interval permutation

Use zero-based positions. At stage t put a=b−t, c=s+a, d=a+t+c, N=2c+3a+t. Concatenate these half-open intervals of values in increasing order within each interval:

    [d,d+a), [c,c+t), [d+a,N), [0,c), [c+t,d).

Call the resulting permutation P(a,t,c). At t=0 it is the starting rotation. At t=b it is rotation by s in dimension 2s+b. For a>0 we show how to remove a four-cycle leaving P(a−1,t+1,c−1).

Keep the original labels on the vertices. Promote the successor of the first vertex to the second position, then the successor of that vertex to the third, and so on. Each promotion is done by swapping the moving vertex with its left neighbor one place at a time. In the current numbering the label being promoted has earlier inverse position than its neighbor, because it is the image of the last vertex of the already ordered prefix. Earlier vertices of the prefix map to the next ones and cannot map to that neighbor. Thus these are inverse descents. The conjugation branch t of round 117 always permits this renumbering. The swap cannot commute with the permutation since it changes the image of the fixed prefix endpoint.

Here 0 maps to d and d maps to N−a. During promotion of N−a, as it passes the original vertex b, exchange their outgoing arrows as well as renumbering. This is precisely the v branch: conjugation by the adjacent transposition followed by swapping those two input positions. It is legal because b maps to d+a and N−a maps to c+t. The former lies later in the current order. Indeed b<d<d+a<N−a and c+t<d, and neither target has yet been promoted to the prefix. If c+t equals b it is the left neighbor and still occurs earlier. The moved pair is not a commuting pair. After the exchange the successor of N−a is d+a, whose successor is 0. Finish promoting N−a and then d+a. The first four vertices in order now form the standard cycle

    0 → d → N−a → d+a → 0.

All other vertices have kept their order. Delete these four labels from the domain and range. The first run loses its first position, the second gains position b with its new target c+t, and the remaining high run loses positions b and d. The low run loses its first position d+a and the final run loses N−a. Compressing the surviving labels gives exactly the five intervals for (a−1,t+1,c−1). This proves the reduction by the cycle and positivity rules of round 117.

The [checker](check.py) replays the adjacent moves directly. [Lean](../../formal/FourCut.lean) checks the index inequalities and discriminant arithmetic. The suggestion to target b five-cycles and s two-cycles is separate. A block with rotation (5,2) can already occur in degree four, so a uniform path to those rotations would incorrectly imply degree-four existence for (17,7). The suggestion of terminal standard five-cycles avoids this objection and remains unproved.
