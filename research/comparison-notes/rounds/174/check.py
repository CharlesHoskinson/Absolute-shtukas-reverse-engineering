"""Run from the project root with python3 -B rounds/174/check.py."""
from pathlib import Path
from math import gcd
from functools import cache
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]))
from hodge_grid import norm,P

@cache
def factors(n):
    fs={}
    for p in range(2,n+1):
        if n==1:break
        while n%p==0:
            fs[p]=fs.get(p,0)+1
            n//=p
    return fs

def modulus(n):
    d=1
    for p,e in factors(n).items():
        if p==2:assert e>=4
        d*=p if p!=2 else 4 if e==4 else 8
    return d

def check(l,h,u0=None):
    r=h-l
    a,b,c=map(modulus,(l,r,h))
    m=a*b*c
    if u0 is None:u0=a*c*((h//c)*pow(a,-1,b)%b)
    assert u0%(a*c)==(h-u0)%(b*c)==(l-u0)%(a*b)==0
    s=l+h
    c4=16*(s*s-3*l*h)
    c6=64*s**3-288*s*l*h
    assert c4**3-c6**2==1728*16*(l*r*h)**2
    def Z(u):
        return c6-(4*s-12*u)*c4
    digits={}
    for gap,num in zip((l,r,h),(h-u0,-u0,l-u0)):
        for p,e in factors(gap).items():
            if p<5:continue
            inv=pow(m//p,-1,p)
            w=num*inv%p
            assert w and Z(u0)%p==0
            for u in (u0,u0+1,u0-1,u0+m):
                thick=-Z(u)*pow(3*c6,-1,p)%p
                assert (u0-u)*inv%p==w*thick%p
                if e%p==0:assert e*thick%p==0
            z=Z(u0)//p%p
            zz=Z(u0+m)//p%p
            assert (zz-z)%p==12*c4*(m//p)%p!=0
            digits[p]=(z,zz)
    return m,digits

for h in range(16,501):
    for l in range(1,h):
        if gcd(l,h)==1 and l*(h-l)*h%16==0:check(l,h)
check(3109,3125)
for l,h,u,expected in [(21632,21875,18200,[3835,187,3460]),(73,15625,1825,[4638,66,4505])]:
    m,digits=check(l,h,u)
    assert digits[5][0]==0 and all(y for x,y in digits.values())
    if l==21632:assert digits=={5:(0,2),7:(4,6),13:(10,3)} and m==10920
    print(l,h-l,h,'step',m,'digit pairs',digits)
    for j,b in zip((-1,0,1),expected):
        lo,hi=norm(l,h,u+j*m,h)
        assert b*P<1000*lo<=1000*hi<(b+1)*P
        print(j,b,'< 1000 size <',b+1)
