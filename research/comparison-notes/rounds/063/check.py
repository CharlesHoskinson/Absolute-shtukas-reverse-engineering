"""Finite arithmetic replay. No cohomology comparison is inferred."""
from fractions import Fraction as Q
from math import comb,gcd
from itertools import product

def val(x):
    assert x>0
    i=0
    while x%5==0:
        i+=1
        x//=5
    return i

def cross(c,b):
    assert b!=c and c%5 and b%5
    return max(c,5*c-4*b)

def cyc(n):
    if n==1:return 16
    return cross(cross(5**n-1,1),41)

R,D,r,H=26,6,121,17
for n in range(1,26):
    m=5**n
    e=20*m
    q=Q(5,4)-Q(1,4*m)
    assert e*q==5*e//4-5
    b=cyc(n)
    assert b==(16 if n==1 else 25*m-209)
    assert Q(4*b,5*e)>Q(1,20*m//5)
    assert len({r,H,b})==3 and min(r,H,b)>D==6
    assert R==(26 if n==1 else 66)
    assert r==[121,541,1041][min(2,n-1)]
    if n>=2:
        lines={(1,k) for k in range(5)}|{(0,1)}
        for i,j in lines:
            t=r if i else H
            assert cross(D,t)==6
            assert 5*e*(Q(5,4)-q)-cross(D,t)==19
    R,D,r,H=[cross(x,b) for x in (R,D,r,H)]
print('25 cyclotomic levels; 144 degree-five subfields; required coefficient depth 19')
count=critical=0
for n in range(1,7):
    m=5**n
    # Exact binomial expansion lower bound, including interior powers.
    for s in range(n+1):
        g=5**s
        N=m//g
        t=Q(5,4*m)
        B=min(val(comb(N,i))+i*t for i in ([5**j for j in range(n-s+1)] if N>625 else range(1,N+1)))
        assert B==Q(5,4*g)
        for k in range(g,3*m+1,g):
            if gcd(k,m)!=g:continue
            for d in range(1,7):
                v=d*k//g+B+s
                assert v>=Q(9,4)
                assert (v==Q(9,4))==(d==1 and k==g and s<2)
                critical+=v==Q(9,4)
                if k>=2:assert d*k//g+s>=d+1
                count+=1
    for k in range(1,100):
        for d in (2,3,4,5):
            if k>=2:assert d*k-val(k)-(d-1)>Q(5,4)
    # A weaker coefficient estimate at the normalization would miss the bound.
    assert 1+m*Q(1,m)<Q(9,4)
print('norm bounds',count,'boundary cases',critical,'smaller distance control detected')
# Cyclotomic group ring test at M=5. At each nonconstant frequency
# a rational coefficient vanishes exactly when all five counts agree.
valid=[]
for f in product(range(5),repeat=5):
    if all(len({sum((f[i]-i*k)%5==j for i in range(5)) for j in range(5)})==1 for k in range(1,5)):
        valid.append(f)
assert len(valid)==5 and all(len(set(f))==1 for f in valid)
print('Fourier constraint at five:',len(valid),'constant assignments of',5**5)
for m in (5,25,125,625):
    for j in (1,3,4):
        inv=pow(2,-j,m)
        assert all((pow((b*pow(2,-1,m))%m,j,m)-inv*b**j)%m==0 for b in range(m))
        P=(inv-1)*(inv-2)
        assert (gcd(P,m)==1)==(j==1)
    for k in range(1,m):
        assert (k*(pow(2,-1,m)-1)*(pow(2,-1,m)-2))%m
print('separator detects j=1 through 625; j=3,4 controls noninvertible')
