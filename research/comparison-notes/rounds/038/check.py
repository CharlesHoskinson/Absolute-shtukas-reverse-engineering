"""Exact checks for both compact CM targets. No period approximations."""
from fractions import Fraction as F
from math import gcd, isqrt
from collections import Counter

def effective(n):
    m=1
    if n%2==0:
        assert n%16==0
        m=4 if n%32 else 8
        while n%2==0:
            n//=2
    d=3
    while d*d<=n:
        if not n%d:
            m*=d
            while not n%d:
                n//=d
        d+=2
    return m*n

def forms(i,l,h,u):
    if i==4:
        k=l*l-34*l*h+h*h
        j=6*u-l-h
        return k,j,j*j-k,2*j*j+k
    k=h*h-256*l*(h-l)
    j=42*u-32*l-5*h
    return k,j,j*j-25*k,j*j-4*k

def scale(i,a,b,c):
    return max(12*a*c,F(3*b,2)) if i==4 else max(84*a*b,21*c)

for i in (4,7):
    low,high=(F(1,35),F(1,33)) if i==4 else (F(1,256),F(1,250))
    D=low*(1-low)
    slope=F(1,2)+(F(1,4)+F(1,9))/(2*D)
    assert forms(i,low,1,0)[0]>0>forms(i,high,1,0)[0]
    assert (6*slope+1<2*33 if i==4 else 42*slope+32<9*250)
    counts=Counter()
    for h in range(2,24001):
        for l in range(int(low*h)+1,int(high*h)+1):
            r=h-l
            if gcd(l,h)!=1 or l*r*h%16:
                continue
            counts['triples']+=1
            a,b,c=map(effective,(l,r,h))
            M=a*b*c
            u0=(a*c*pow(a*c,-1,b)*h)%M
            k,j,_,_=forms(i,l,h,u0)
            B=scale(i,a,b,c)
            den=8 if i==4 else 64
            if den*abs(k)<=B:
                counts['proximate']+=1
            for u in {u0,u0-M,u0+M,*range(u0,h,M)}:
                assert u%(a*c)==(h-u)%(b*c)==0
                counts['lifts']+=1
                x,y,z=gcd(l,u),gcd(r,h-u),gcd(h,u)
                A=scale(i,x,y,z)
                k,j,p,q=forms(i,l,h,u)
                assert p and q and A<=h*h and A>=B
                assert p%(12*x*z if i==4 else 84*x*y)==0
                assert q%(3*y if i==4 else 21*z)==0
                assert j*j >= A-(1 if i==4 else 25)*abs(k)
                if den*abs(k)<=A:
                    assert 16*j*j>=9*A
                    counts['individual']+=1
    print('Anchor',i,dict(counts))

# The two Pell sequences and exact limiting intervals.
for i,d,x,y,m,b in [(4,2,3,2,12,17),(7,7,8,3,48,128)]:
    X,Y=1,0
    for n in range(1,32*24+1):
        X,Y=x*X+d*y*Y,x*Y+y*X
        if n%32:
            continue
        assert X*X-d*Y*Y==1 and Y%(16*m)==0
        l=Y//m
        h=X+b*l
        assert gcd(l,h)==1 and h%2 and forms(i,l,h,0)[0]==1
        assert (33*l<=h<35*l if i==4 else 250*l<=h<256*l)
        if n==32:
            print('Anchor',i,'first Pell pair',l,h)
    print('Checked 24 Pell powers at anchor',i)

# Without the local restrictions the polynomial identities alone allow equality.
for i in [4,7]:
    witness=None
    for l in range(1,1500):
        for h in (range(33*l,35*l) if i==4 else range(250*l,256*l)):
            k=forms(i,l,h,0)[0]
            if k<0 or isqrt(k)**2!=k:
                continue
            for sign in (-1,1):
                top,den=(l+h+sign*isqrt(k),6) if i==4 else (32*l+5*h+sign*5*isqrt(k),42)
                if top%den==0 and gcd(l,h)==1 and l*h*(h-l)%16==0:
                    u=top//den
                    assert forms(i,l,h,u)[2]==0
                    a,b,c=map(effective,(l,h-l,h))
                    assert u%(a*c) or (h-u)%(b*c)
                    witness=(l,h,u)
                    break
            if witness:
                break
        if witness:
            break
    assert witness
    print('Without grid, equality at',i,witness)
