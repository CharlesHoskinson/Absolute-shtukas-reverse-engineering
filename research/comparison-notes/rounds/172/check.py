from math import gcd,lcm
from fractions import Fraction as Q
from functools import cache

@cache
def gap(n):
    m=n
    d=1
    es={}
    for p in range(2,n+1):
        if m==1:break
        if m%p:continue
        e=0
        while m%p==0:
            e+=1
            m//=p
        es[p]=e
        d*=p if p!=2 or e<4 else (4 if e==4 else 8)
    return d,es,gcd(*(e*d//p for p,e in es.items())) or 1

def bez(a,b):
    if b==0:return a,1,0
    g,x,y=bez(b,a%b)
    return g,y,x-(a//b)*y

def realize(n,y):
    d,es,g=gap(n)
    if not es:
        assert y==0
        return {}
    z=0
    w={}
    for p,e in es.items():
        z,r,s=bez(z,e*d//p)
        w={q:r*v for q,v in w.items()}
        w[p]=s
    assert g==z and (y*d)%z==0
    w={p:int(y*d/z)*v%p for p,v in w.items()}
    N=y-sum(Q(es[p]*v,p) for p,v in w.items())
    assert N.denominator==1
    p0=next(iter(es))
    e0=es[p0]
    paths={0:[]}
    for _ in range(e0):
        for i,seq in list(paths.items()):
            for p,e in es.items():
                paths.setdefault((i+e)%e0,seq+[p])
    for p in paths[N%e0]:
        N-=es[p]
        w[p]+=p
    assert N%e0==0
    w[p0]+=int(N/e0)*p0
    assert sum(Q(es[p]*v,p) for p,v in w.items())==y
    return w

def test(L,R):
    H=L+R
    ns=L,R,H
    A,B,C=(gap(n)[0] for n in ns)
    M=A*B*C
    G=lcm(*(gap(n)[2] for n in ns))
    u=A*C*(pow(A,-1,B)*(H//C)%B)
    assert u%(A*C)==(H-u)%(B*C)==(L-u)%(A*B)==0
    a,b,c=(Q(z,M) for z in (H-u,-u,L-u))
    assert M*(a-b)==H and L*a+R*b==H*c
    off=a if L==1 else b if R==1 else 0
    assert int(off)==off
    rates=[G*(x-off) for x in (a,b,c)]
    w={}
    for n,y in zip(ns,rates):
        w.update(realize(n,y))
    def D(n):
        return sum((n//p)*e*w[p] for p,e in gap(n)[1].items())
    assert D(L)+D(R)==D(H) and D(L)*R!=D(R)*L
    W=max(Q(abs(v),p) for p,v in w.items())
    assert Q(H,2*M*H.bit_length())<=W<=G*(1+Q(H,M))+3*H.bit_length()
    for f in (Q(1,3),Q(4,7)):
        assert M*((f*Q(D(L),L)+(1-f)*Q(D(R),R))/G+off)==H*f-u
    return u,G
assert test(1,80)[0]==21
assert test(9,16)[1]>1
assert not gap(1)[1]  # both rates forced zero at 1+1=2
for H in range(3,301):
    for L in range(1,H):
        if gcd(L,H)==1:test(L,H-L)
print('Exact CRT, integral realization, transverse bound and symbolic real coefficients checked through H=300. No period inequality tested.')
