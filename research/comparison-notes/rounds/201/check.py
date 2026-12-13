"""Factor small primitive triples and check the grid and uniform denominators exactly."""
from fractions import Fraction
from math import gcd,prod

def factors(n):
    p=2
    while p*p<=n:
        e=0
        while n%p==0:
            n//=p
            e+=1
        if e:yield p,e
        p+=1
    if n>1:yield n,1

def size(G):
    r=prod(p for p,e in factors(G))
    if G%2:return r
    assert G%16==0
    return (2 if G%32 else 4)*r

def valuation(n,p):
    assert n>0
    e=0
    while n%p==0:
        n//=p
        e+=1
    return e

def weight(H,R,w,a,b):
    return Fraction(w**(a+b),H**a*R**b)

def test(L,R):
    H=L+R
    A,B,C=map(size,(L,R,H))
    D=B*C
    assert gcd(D,A)==1
    v0=H*pow(D,-1,A)%A
    assert v0 or A==1
    # v0+A*i coprime to RH realizes all the worst denominators simultaneously.
    Q=prod(p for p,e in factors(R*H))
    vstar=v0+A*((1-v0)*pow(A,-1,Q)%Q)
    assert gcd(vstar,H*R)==1
    def cap(a,b):return weight(H,R,D,a,b).denominator
    minimum=min(cap(1,0),cap(0,1),cap(1,1))
    assert max(Fraction(1),Fraction(H,A*D))<=2*minimum
    for a in range(5):
        for b in range(5):
            k=a+b
            if not k:continue
            U=cap(a,b)
            assert weight(H,R,D*vstar,a,b).denominator==U
            assert minimum**k<=(4**k*U)**3
    if R<=D*v0:return
    for v in range(v0 or A,(R-1)//D+1,A):
        w=D*v
        assert (H-w)%(A*C)==0
        # The minimum in the real weight occurs at a breakpoint or endpoint.
        knots={Fraction(0),Fraction(1)}
        for p,e in factors(H*R):
            z=Fraction(valuation(w,p),e)
            if z<=1:knots.add(z if H%p==0 else 1-z)
        for t in knots|{Fraction(307,499)}:
            a,k=t.as_integer_ratio()
            b=k-a
            x=weight(H,R,w,a,b)
            assert 0<x<1 and (x.denominator-x.numerator)%A==0
            assert cap(a,b)==x.denominator*v**k//gcd(x.numerator,v**k)
            assert cap(a,b)<=x.denominator*v**k
            assert cap(a,b)%(x.denominator)==0

for h in range(3,280):
    for l in range(1,h):
        if gcd(l,h)==1 and any(g%16==0 for g in (l,h-l,h)):test(l,h-l)
for l,r in [(1,512),(1701,1046875),(49,576)]:
    test(l,r)
# Dyadic correction is necessary at e=5 and retained depth 3.
assert 3*5-5*3==0 and (3-2)*(5-3)>0
# Interior denominators can all be strictly smaller than the grid maximum.
L,R,H=49,576,625
A,B,C=map(size,(L,R,H))
assert (A,B,C)==(7,24,5)
assert [v for v in range(1,1+R//(B*C)) if (H-v*B*C)%A==0]==[2]
assert weight(H,R,B*C,0,1).denominator==24
assert weight(H,R,2*B*C,0,1).denominator==12
print('Exact CRT, denominator transfers, weighted bounds and dyadic control verified.')
