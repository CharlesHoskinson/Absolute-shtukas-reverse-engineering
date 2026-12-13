"""Exact divided derivatives in the original rational coordinates."""
from fractions import Fraction as Q
from math import comb

def B(n, l):
    if l < 0:
        return 0
    return comb(n,l) if n >= 0 else (-1)**l*comb(l-n-1,l)

def case(p,e,alpha,beta,m,sign,power):
    x = Q(p)**e
    z = 1+x
    c = Q(p)**power
    J = range(m+1)
    h = [j if sign == 1 else m-j for j in J]
    A = [int(-(-alpha*u//1)) for u in h]
    rows = [(i,l) for i in J for l in range(int(-(-beta*i//1)))]
    C = {(i,j): B(m-j,i-j)*c**(i-j) for i in J for j in range(i+1)}
    K = {(i,l): {(j,t):C[i,j]*B(A[j]-A[i],l-t)*x**(A[j]-A[i]-l+t)
                  for j in range(i+1) for t in range(l+1)} for i,l in rows}
    bad = False
    for u in J:
        # Original column X1^u X2^(m-u). First frame [[1,1],[0,1]].
        F = [B(m-u,h[j]-u) for j in J]
        # Second frame in original coordinates after pivot normalization.
        raw = [B(m-u,i-u)*(1+c)**(i-u) if sign == 1 else
               sum(B(u,q)*B(m-u,i-q)*c**q*(1+c)**(i-q)
                   for q in range(i+1)) for i in J]
        for n in range(-m,m+1):
            def rem(j,s):
                return F[j]*sum(B(n,r)*B(r,s)*x**(r-s) for r in range(s,A[j]))
            def divide(a,l,f):
                return sum(B(-a,l-s)*x**(-a-l+s)*f(s) for s in range(l+1))
            Z = [B(n,s)*z**(n-s) for s in J]
            g = {(j,t): divide(A[j],t,lambda s:F[j]*Z[s]-rem(j,s))
                 for j in J for t in range(max(l for _,l in rows)+1)}
            assert all(v.denominator%p for v in g.values())
            solved = {}
            for i,l in rows:
                y = divide(A[i],l,lambda s:raw[i]*Z[s]-
                           sum(C[i,j]*rem(j,s) for j in range(i+1)))
                block = K[i,l]
                assert y == sum(v*g[key] for key,v in block.items())
                assert block[i,l] == 1
                solved[i,l] = y-sum(v*solved.get(key,0) for key,v in block.items())
                bad |= (x*solved[i,l]).denominator%p == 0
    return bad

if __name__ == '__main__':
    for sign,power in [(1,3),(-1,-2)]:
        assert not case(3,5,Q(1,2),Q(1,10),11,sign,power)
    for sign,power in [(1,1),(-1,0)]:
        assert not case(5,1,Q(1,2),Q(1,2),6,sign,power)
    assert case(7,2,Q(1,2),Q(1,2),10,1,1)
    print("Both pivots integral at separation equality. Resonant control loses integrality.")
