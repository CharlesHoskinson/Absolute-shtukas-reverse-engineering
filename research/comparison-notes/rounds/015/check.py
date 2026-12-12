"""Pointwise selector calculation over the actual ramified coefficient rings."""
from fractions import Fraction as Q
from math import ceil
import numpy as np

def test(n,v,g,a):
    p=5
    M=p**n
    tau=Q(v,M)-2*n+g
    h=max(0,ceil(-tau))
    t=h+tau
    assert t<min(h,v)
    q=int(M*(v-t))
    # Element sum_i r^i A_i with r^M=5 and r^q=0. A_i is an M-by-M matrix.
    mods=np.array([5**max(0,ceil(Q(q-i,M))) for i in range(M)],dtype=np.int64)[:,None,None]
    # All five cases have q<=5M. At most M^2 products with carry 5.
    assert q<=5*M and 5*M*M*3125**2<2**62
    def reduce(x):return x%mods
    def mul(x,y):
        z=np.zeros_like(x)
        for i in range(M):
            if not x[i].any():continue
            products=x[i]@y
            z[i:]+=products[:M-i]
            if i:z[:i]+=5*products[M-i:]
        return reduce(z)
    def power(x,k):
        ans=I
        while k:
            if k%2:ans=mul(ans,x)
            k//=2
            if k:x=mul(x,x)
        return ans
    def term(exponent,mat):
        x=np.zeros((M,M,M),dtype=np.int64)
        if exponent<q:x[exponent%M]=mat*5**(exponent//M)
        return reduce(x)
    I=term(0,np.eye(M,dtype=np.int64))
    V=term(0,np.eye(M,k=-1,dtype=np.int64))
    V[0,0,-1]=a
    assert np.array_equal(power(V,M),reduce(a*I))
    geom=I.copy()
    bV=mul(term(v,I[0]),V)
    for i in range(1,M):geom=reduce(geom+power(bV,i))
    assert np.array_equal(mul(reduce(I-bV),geom),I)
    shift=mul(geom,V)
    diagonal=term(M*n-v,np.diag(np.arange(M,dtype=np.int64)))
    count=0
    for j in range(1,M):
        A=reduce(diagonal-j*shift)
        mat=power(A,M)
        if M*n==v:mat=reduce(mat-power(A,M//p))
        assert not ((mat[0]+j*a*I[0])%p).any()
        for d in range((j//p)*p,(j//p+1)*p):
            if not d:continue
            x=reduce(I-power(reduce(pow(a,-1,3125)*mat+d*I),p-1))
            expected=I if j==d else 0*I
            precision=1
            while precision<q and not np.array_equal(x,expected):
                x=mul(mul(x,x),reduce(3*I-2*x))
                precision*=2
            assert np.array_equal(x,expected)
            count+=1
    print('M',M,'v',v,'g',g,'a',a,'h',h,'q',q,'selectors',count,'length per order',q*(M//p))
for n,v,g in [(1,1,0),(1,2,0),(2,1,0),(2,5,1),(2,2,0)]:
    for a in [1,2]: test(n,v,g,a)
