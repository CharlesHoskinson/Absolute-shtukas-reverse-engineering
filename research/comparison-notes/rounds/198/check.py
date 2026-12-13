"""Exact checks for the progression and prime deletion. Run with Python 3."""
from math import gcd, prod
from fractions import Fraction as F

def v(n,p):
    assert n
    e=0
    while n%p==0:
        n//=p
        e+=1
    return e

def log2_5(a,j):
    d=next(i for i in range(4) if pow(2,i,5)==a%5)
    for i in range(1,j+1):
        d,=[d+4*5**(i-1)*k for k in range(5)
            if pow(2,d+4*5**(i-1)*k,5**(i+1))==a%5**(i+1)]
    return d

def run(j,b,T,primes):
    q=5**j
    assert (q-9)%(8*b)==0 and gcd(b,30)==1
    c,d=log2_5(3,j),log2_5(b,j)
    def center(x):
        return (x+2*q)%(4*q)-2*q
    a,s=min(((a,center(a*c)) for a in range(1,2*5**(j//2)+1)),
            key=lambda t:t[0]**2+t[1]**2)
    assert pow(3,a,5*q)==pow(2,s,5*q)
    assert pow(3,a,5*q)!=pow(2,s+1,5*q)
    # Rounded target for finite tests only.
    n0,m0=q//7,round(F(3867*q,10000))-b.bit_length()
    n,m=min(((n0+k,m0+center(c*(n0+k)-d-m0)) for k in range(-2000,2001)),
            key=lambda t:(t[0]-n0)**2+(t[1]-m0)**2)
    vals=[]
    for i in range(-(T//2),T-T//2):
        x,y=n+i*a,m+i*s
        assert x>0 and y>4
        L,H=3**x,b<<y
        R=H-L
        assert L**4<H**3 and R%(5*q)==0
        u=L+9*(R//q)
        assert u%(3*8*b)==0 and (H-u)%(8*b)==0 and (H-u)%(R//q)==0
        vals.append([v(R,p) for p in primes])
    gone=set()
    for p,es in zip(primes,zip(*vals)):
        k=max(range(T),key=es.__getitem__)
        gone.add(k)
        if not sum(es)-es[k]:continue
        A,B=2**max(s,0),3**a*2**max(-s,0)
        h=next(t for t in range(1,T) if pow(A,t,p)==pow(B,t,p))
        w=v(A**h-B**h,p)
        for i,e in enumerate(es):
            if i!=k and e:
                assert (i-k)%h==0 and e<=w+v(abs(i-k)//h,p)
        assert p**(sum(es)-es[k])<=2**((abs(s)+2*a+2)*T)
    assert len(primes)<=T//2
    weights=[prod(p**e for p,e in zip(primes,row)) for row in vals]
    win=min(set(range(T))-gone,key=weights.__getitem__)
    assert weights[win]<=2**(2*(abs(s)+2*a+2)*len(primes))
    i=win-T//2
    print('j, b, step, chosen n,m, smooth part:',j,b,(a,s),n+i*a,m+i*s,weights[win])

run(8,157,32,[5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61])
