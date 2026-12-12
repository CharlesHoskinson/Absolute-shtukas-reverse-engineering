# A projective count for repeated powers

Local proof pending review. This replaces the choice of two small auxiliary ideals in [round 85](../085/Energy.md). Retain its uniform ideal, divisor and unit estimates. For F of degree d set |I|=log NI/d for ideals. Fix a nonempty bin of projective triples a+b=c of height h≤H. Use normalized log counts divided by d, with additive O_k(E) errors where E=1+H/log(H+2). Bin ideal sizes to within one unit. Signs can be changed to put the powered coordinate first. Primitive ideals are I_a,I_b,I_c and r_i=|rad I_i|. Put R=Σ r_i and M=max r_i.

Take an integer k≥2. Suppose I_a=X^k Y with X,Y coprime integral ideals, using a specified assignment of whole prime powers. Write x=|rad X| and τ_k=log #Cl(F)[k]/d. If q is the normalized log count of the bin, then

    2q ≤ R−r_c−x+τ_k+max(q,2r_c)+O_k(E),
    2q ≤ R+M−x+τ_k+O_k(E).                                  (1)

## Rows

Normalize the point to t+1=s with t=a/b and s=c/b. Both have height ≤H. Put two points in the same row if they have the same Y, I_b and class of t in F*/F*^k. For fixed Y,I_b, all quotients of t by one reference t₀ have ideals which are kth powers. For a class of such elements the unique kth root of its principal fractional ideal defines a class in Cl(F)[k]. This map is well defined on classes modulo kth powers. Its kernel consists of units modulo kth powers, of size at most k^d by the unit theorem and cyclicity of roots of unity. Thus the normalized log number of rows is at most

    r_a−x+r_b+τ_k+O_k(E).

Neither a generator of X nor one of the common coordinate ideal was chosen.

## Off-diagonal reconstruction

Consider two distinct points in one row, and use primes to denote data of the second. Choose u∈F with u^k=t/t′. Then (u)=X/X′. The two c-ideals and w=s/s′ determine

    D=(w−1) I_c′ = (u^k−1) (X′)^k Y,

where parentheses around an element mean its principal fractional ideal. Indeed (s′)=I_c′/I_b and (t′)=(X′)^kY/I_b. Both w≠1 and u^k≠1 follow from distinctness. The ideal D is integral since it is (s−s′)I_b. Its normalized log norm is ≤3H+log 2 because h(w)≤2H and |I_c′|≤H.

Set T=(u−1)X′. This is integral since both uX′ and X′ are integral. Moreover

    D=Y T ((1+u+⋯+u^(k−1)) (X′)^(k−1)),

and the bracketed ideal is integral since each summand after clearing X′ has nonnegative valuations. Thus both T and Y divide D, giving at most exp(O(dE)) choices together. The key is to count an element generating a fractional ideal, without assuming either divisor principal. With z=1/(u−1),

    D/(Y T^k) = (P_k(z)),        P_k(Z)=(Z+1)^k−Z^k.

The element P_k(z) has height O_k(H+1), since k h(u)=h(t/t′)≤2H. For fixed D,Y,T the unit bound therefore gives at most exp(O_k(dE)) possible values of this generator. The nonconstant polynomial has degree k−1 in characteristic zero. Each value gives at most k−1 choices for z and determines u once z is fixed. Recover the ordered pair using

    t′=(w−1)/(u^k−w),        t=u^k t′.

The denominator is nonzero because (u^k−w)t′=w−1. This counts pairs across **all** rows at once. No extra class factor enters the second moment.

## Conclusion

Each c-ideal costs at most exp(d(r_c+O(E))) choices. Given both, w has prescribed principal ideal I_c/I_c′ and bounded height, so the unit bound applies again. Hence the normalized log of the number of ordered off-diagonal coincidences is at most 2r_c+O_k(E) when nonempty. Including the diagonal and applying Cauchy–Schwarz to the row sizes proves the first inequality. For the second, use q≤r_a+r_c+O(E) by the two-coordinate bound, and max(r_a,r_c)≤M. The proof needs no bound on δ for (1).
