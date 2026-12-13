"""Exact raw coefficients. Run with python3 -B rounds/175/check.py."""
from math import gcd,prod
from functools import cache

@cache
def factors(n):
    fs={}
    for p in range(2,n+1):
        if n==1:break
        while n%p==0:
            fs[p]=fs.get(p,0)+1
            n//=p
    return fs

def d(n):
    return prod(p if p!=2 else 4 if e==4 else 8 for p,e in factors(n).items())

def test(l,h,selected=None):
    r=h-l
    a,b,c=map(d,(l,r,h))
    m=a*b*c
    u0=a*c*(h//c*pow(a,-1,b)%b) if selected is None else selected
    assert u0%(a*c)==(h-u0)%(b*c)==0
    s=l+h
    C=s*s-3*l*h
    c4=16*C
    c6=64*s**3-288*s*l*h
    def Z(u):return c6-(4*s-12*u)*c4
    def J(u):return l*h+3*u**2-2*s*u
    for j in range(-2,3):
        u=u0+j*m
        B=3*u-s
        q,rem=divmod(J(u),2*m)
        assert q and not rem and gcd(B,m)==1
        assert 6*m*q-B*B==-C
        P=u*(u-l)*(u-h)
        assert P%(m*m)==0 and Z(u)==96*(B*J(u)-9*P)
        assert (J(u+5*m)-J(u+2*m)-J(u+3*m)+J(u))==6*m*m*2*3
        assert J(u+m)//(2*m)==q+B+3*m//2
        loss=1
        for n in (l,r,h):
            for p,e in factors(n).items():
                if p<5:continue
                z=Z(u)
                assert gcd(z,p**(2*e))==gcd(J(u),p**(2*e))
                loss*=gcd(z//p,p**(2*e-1))
                # Constant and X^p coefficients after Frobenius.
                k=-192*(m//p)*B
                assert -z//p%p==k*q%p
                assert (z-Z(u+m))//p%p==k*B%p!=0
        assert q%loss==0
        if 0<u<h:assert loss*2*m<=abs(J(u))<h*h
        if selected is not None and j==0:print(l,h,u,'q, B, loss',q,B,loss)

for h in range(16,501):
    for l in range(1,h):
        if gcd(l,h)==1 and l*(h-l)*h%16==0:test(l,h)
test(21632,21875,18200)
test(73,15625,1825)
test(3109,3125)
