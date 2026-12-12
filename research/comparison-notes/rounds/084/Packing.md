# An obstruction to amplification by fixed congruences

Local argument pending review. Consider positive primitive triples a+b=c≤X with fixed divisors A|a, B|b, C|c. Unless the divisors are pairwise coprime the packet is empty. Write M=ABC. For two distinct triples the nonzero determinant ac′−a′c is divisible by A and C, and also by B since a=c−b. Consequently the fractions a/c in (0,1) are spaced by at least M/X². In particular

    number of points ≤ 1+X²/M,

with at most one if M≥X² since the endpoints are excluded. This is deterministic and independent of abc.

Suppose one seeks to contradict the critical moment bound by preserving fixed high powers from one point. Let S=log M and H=log X. The elementary radical upper bound from these powers alone is L=3H−S+log rad(M), since rad(abc)≤rad(M) abc/M. For nonempty packets L≥0. Over Q the trace charge is at most the radical. The certified contribution obtained by assigning the common lower weight exp(−2L/3) to each point therefore satisfies

    count · exp(−2L/3) ≤ 2 exp(−S/3)    if S≤2H,
    count · exp(−2L/3) ≤ 1             if S≥2H.

Thus even exp(o(H)) packets with this particular certificate cannot force a positive exponential growth rate. This bounds the certified lower contribution only. Smaller actual radicals could give larger weights.

In the opposite direction, suppose a point of log height H=log c satisfies log rad(abc)≤(1−ε)H with ε>0. Take A=a/rad(a), B=b/rad(b), C=c/rad(c). Then M≥ab c^ε. When min(a,b)>2 c^(1−ε), we have ab>c^(2−ε) since max(a,b)≥c/2. The point is isolated in its packet up to its own height. This isolation does not exclude other packets with different divisors.
