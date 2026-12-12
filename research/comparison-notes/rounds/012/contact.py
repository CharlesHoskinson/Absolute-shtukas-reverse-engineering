"""Eisenstein coefficients and finite-depth comparison at all three charts."""
from pathlib import Path
import runpy
from contextlib import redirect_stdout
from io import StringIO
with redirect_stdout(StringIO()):
    eisen=runpy.run_path(str(Path(__file__).parents[1]/'004/check.py'))['eisen']
def mul(a,b):
    return [sum(a[i]*b[n-i] for i in range(n+1)) for n in range(5)]
def series(k,v):
    return [1]+[v*sum(d**k for d in range(1,n+1) if n%d==0) for n in range(1,5)]
e,f,g=(series(k,v) for k,v in [(1,-24),(3,240),(5,-504)])
ee=mul(e,e)
P=[5*a-3*b-2*c for a,b,c in zip(mul(ee,e),mul(e,f),g)]
Q=[5*a+14*b-35*c+16*d for a,b,c,d in zip(mul(f,f),mul(ee,f),mul(ee,ee),mul(e,g))]
print('P',P,'Q',Q)
assert P[:3]==[0,0,51840] and Q[:4]==[0,0,0,11612160]
def cov(l,h,u):
    z=h+l-3*u
    c=h*h-h*l+l*l
    d=(h+l)*(2*h-l)*(h-2*l)//2
    return 5*z**3-3*z*c-2*d,5*c*c+14*z*z*c-35*z**4+16*z*d
def valuation(a,p):
    assert a
    i=0
    while a%p==0:a//=p;i+=1
    return i
count=0
for p in [5,7,11,13,17,19,23,29,31]:
    for d in range(1,7):
        N=6*d+3
        mod=p**N
        for a in range(1,p):
            x=a*p**d
            c=16*(1-x+x*x)
            h=32*(1+x)*(2*x-1)*(x-2)
            r=16*x*x*(1-x)**2*pow(c**3,-1,mod)%mod
            q=0
            for _ in range(N):
                e,f,g,prod=eisen(q,mod,N)
                nq=r*f**3*pow(prod,-1,mod)%mod
                if nq==q:break
                q=nq
            else:raise AssertionError
            T=h*f*e*pow(c*g,-1,mod)%mod
            u=(4*(1+x)-T)*pow(12,-1,mod)%mod
            A,B=cov(x,1,u)
            assert cov(1,x,u)==(A,B) and cov(1-x,1,1-u)==(-A,B)
            assert valuation(A,p)==4*d+(p==5)
            assert valuation(B,p)==6*d+(p in (5,7))
            assert cov(x,1,u+p**(4*d))[0]%p**(4*d)==0
            count+=1
print(count,'local comparisons, all orientations')
