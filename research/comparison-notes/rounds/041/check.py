"""Integer support tests and exact rational interval arithmetic."""
from math import gcd
from fractions import Fraction as F
from collections import Counter

def eff(n):
    a=1
    if n%2==0:
        assert n%16==0
        a=4 if n%32 else 8
        while n%2==0:
            n//=2
    p=3
    while p*p<=n:
        if not n%p:
            a*=p
            while n%p==0:
                n//=p
        p+=2
    return a*n

def forms(l,h,u):
    return u*u-l*h,7*u*u-12*l*u-h*u+6*l*h

def k(i,l,h):
    return l*l-34*l*h+h*h if i==4 else 256*l*l-256*l*h+h*h

for i,lo,hi in [(4,F(1,35),F(1,33)),(7,F(1,256),F(1,250))]:
    assert k(i,lo,1)>0>k(i,hi,1)
    def deriv(v):
        return F(1,2)+(v*v+F(1,9))/(2*lo*(1-hi))
    coarse=deriv(F(1,2))
    top=((1+hi)/6 if i==4 else (5+32*hi)/42)+coarse*(hi-lo)
    if i==4:
        assert top<F(1,5) and deriv(F(1,5))<4
        assert 34-2*hi>33
    else:
        assert top<F(3,20) and deriv(F(3,20))<18
        assert 256*(1-2*hi)>250 and 6+18*F(11,10)<F(250,8)
    for t in [lo,hi,F(1,2)]:
        if i==4:
            assert 36*forms(t,1,(1+t)/6)[0]==k(i,t,1)
        else:
            assert 252*forms(t,1,(5+32*t)/42)[1]==-5*k(i,t,1)
    print(i,'upper f',top)
assert {pow(2,a,7)*pow(3,b,7)%7 for a in range(3) for b in (1,3,5)}=={3,5,6}
assert all((2*pow(3,b,8)-6)%8==4 for b in (0,2,4))
assert not any(60%m==0 and m%7==2 for m in range(37,61))
assert forms(9,25,15)[0]==0 and (25-15)%4!=0
assert forms(5,1271,155)[1]==0 and 1271%41==0 and 155%41!=0
print('support residues and two off-grid controls checked')

def search(bound):
    ds=[0]+[eff(n) if n%2 or n%16==0 else 0 for n in range(1,bound+1)]
    counts=Counter()
    examples={}
    for h in range(16,bound+1):
        z=ds[h]
        if not z: continue
        for l in range(1,h,2) if not h%2 else (*range(16,h,16),*range(h%16,h,16)):
            if gcd(l,h)!=1: continue
            x,y=ds[l],ds[h-l]
            if not x*y: continue
            M=x*y*z
            for i,low,high,den,A in [(4,33,35,16,max(24*x*z,3*y)),(7,250,256,4,2*max(84*x*y,21*z))]:
                if low*l<=h<high*l and abs(k(i,l,h))<=den*M and (16 if i==4 else 128)*abs(k(i,l,h))>A:
                    examples.setdefault(i,(l,h,M,k(i,l,h)))
            if x*z>=h or y*z>=h: continue
            v=x*z*((h//z)*pow(x,-1,y)%y)
            for u in range(v or M,h,M):
                g=gcd(l,u)*gcd(h,u)*gcd(h-l,h-u)
                assert g%M==0 and all(q and q%g==0 for q in forms(l,h,u))
                counts['interior']+=1
                counts['below L']+=u<l
                counts['extra gcd']+=g>M
    assert len(examples)==2 and all(counts.values())
    print('through',bound,dict(counts),'new simultaneous ranges (L,H,M,K)',examples)
search(4096)
powers={p**k for p in range(2,65) if all(p%d for d in range(2,p)) for k in range(1,7) if p**k<=64}
tests=0
for a in sorted(powers|{6}):
    for p in range(a+1,10001):
        n=(a+1)*p-a
        m=n-a
        while gcd(n,a)>1:
            n//=gcd(n,a)
        while gcd(m,a)>1:
            m//=gcd(m,a)
        assert n!=1 or (a-1)%m
        tests+=1
print(tests,'necessary support conditions excluded for a in',sorted(powers|{6}))
