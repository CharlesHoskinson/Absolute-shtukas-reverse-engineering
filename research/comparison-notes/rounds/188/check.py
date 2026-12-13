from math import prod,gcd
from sympy import factorint
from fractions import Fraction as F

def rad(n):
    return int(prod(factorint(n)))

def test(D,j,k):
    assert D%16==j%16==1 and D>j and gcd(D,j)==1
    a,b=(D-j)//2,(D+j)//2
    c=(b**k+a**k)//D
    t=b**k-a**k
    n=rad(a*b*c)
    r=rad(a*b*(b**(2*k)-a**(2*k)))
    assert gcd(a*b*c,t)==1
    if k%rad(D):
        assert r!=n*rad(t)
        return
    assert r==n*rad(t)
    q=a*b*c//n
    loss=t//rad(t)
    ratio=F(b**(2*k),r)
    assert ratio==F(q*loss,j)*F(j*b**(2*k),a*b*c*t)
    if j<=D//2:
        assert F(1,k)<=F(j*b**(2*k),a*b*c*t)<=4
    return q,loss,ratio

for D,k in [(81,3),(625,5),(6561,3)]:
    for j in range(1,min(300,D),16):
        if gcd(D,j)==1:
            q,loss,ratio=test(D,j,k)
            if loss>1:
                print(D,j,k,q,loss,ratio)
test(625,1,3)
for m in range(1,20):
    D,j=81**(2*m),49**m
    t=((D+j)//2)**3-((D-j)//2)**3
    assert j*j<D and t%j==0 and D%16==j%16==1
assert test(625,49,5)[:2]==(48,7)
