"""Exact local norms, Wronskians, and rational full-grid tests."""
from fractions import Fraction as Q
from itertools import product
from math import gcd,prod
from functools import cache
from random import Random

@cache
def factors(n):
    assert n>0
    f={}
    p=2
    while p*p<=n:
        while n%p==0:
            f[p]=f.get(p,0)+1
            n//=p
        p+=1
    if n>1:
        f[n]=1
    return f

def vp(n,p):
    if not n:
        return float('inf')
    return factors(abs(n.numerator)).get(p,0)-factors(n.denominator).get(p,0)

def difference(x,z):
    return [x[0]-x[-1]/z]+[u-v for u,v in zip(x[1:],x)]

def local(a,b,d,x):
    z=Q(-a,b)
    D=difference(x,z)
    assert [(sum(D[:i+1])+sum(D[i+1:])/z)/(1-1/z) for i in range(d)]==x
    shifted=[x[-1]/z]+x[:-1]
    assert difference(shifted,z)==[D[-1]/z]+D[:-1]
    for p in set(factors(a*b*(a+b)))|{2,3,5,7}:
        e=vp(z,p)
        def original(y):
            if (a+b)%p:
                return min(d*vp(u,p)-i*e for i,u in enumerate(y))
            return d*min(vp(y[0],p)+vp(a+b,p),*(vp(u-y[0],p) for u in y[1:]))
        W=[(i-1)*vp(a,p)-i*vp(b,p) for i in range(d)]
        assert original(x)==min(d*vp(u,p)-w for u,w in zip(D,W))
        assert original(shifted)==original(x)-e
        assert sum(W)==d*(d-1)//2*e-d*vp(a,p)

def maps(d,A,B):
    # t=(A/B)^d makes the archimedean norm squared rational.
    a,b=A**d,B**d
    q=Q(A,B)
    for r in product(range(-2,3),repeat=d):
        if not any(r):
            continue
        F=Q(1)
        for p in set(factors(A*B))|{2}:
            exponent=min(vp(v,p)+(i-1)*vp(A,p)-i*vp(B,p) for i,v in enumerate(r))
            F*=Q(p)**(-exponent)
        # Form the functional directly on the lambda basis.
        y=[r[i]-r[i+1] for i in range(d-1)]+[r[-1]+Q(b,a)*r[0]]
        cost=F**2*sum(v*v*q**(2*i) for i,v in enumerate(y))
        assert cost>=A*A+B*B
        if sum(bool(x) for x in r)==1:
            assert cost==A*A+B*B

def marked(a,b):
    c=a+b
    def step(n):
        return gcd(*(e*(n//p) for p,e in factors(n).items()))
    A,B,C=map(step,(a,b,c))
    G=gcd(A,B,C)
    J=gcd(c*A*B,b*A*C,a*B*C)
    R=prod(factors(a*b*c))
    assert J*R%(G*a*b*c)==0
    eta=J*R//(G*a*b*c)
    assert eta>=1
    for da,db in [(A*C,-B*C),(A*B*C,B*C),(A*C,A*B*C)]:
        x,y,w=Q(da,a),Q(db,b),Q(da+db,c)
        D=difference([x,y],Q(-a,b))
        assert D[0]==Q(c,a)*w
        assert D[1]*Q(R,c*eta)==Q(G*(a*db-b*da),J)
        assert (D[1]*Q(R,c*eta)).denominator==1

if __name__=='__main__':
    rng=Random(183)
    for a in range(1,24):
        for b in range(1,24):
            if gcd(a,b)!=1 or a*b==1:
                continue
            marked(a,b)
            for d in range(2,8):
                local(a,b,d,[Q(1)]*d)
                local(a,b,d,[Q(rng.randrange(-5,6),rng.randrange(1,8)) for _ in range(d)])
    for d in range(2,6):
        for A,B in [(1,2),(3,1),(2,3)]:
            maps(d,A,B)
    print('Weighted valuations, cyclic shift, determinant, AD map and optimal line cost checked.')
