from fractions import Fraction as F
from math import gcd, isqrt
from itertools import product

def gain(N,k,e,w):
    if not k:
        return F(w+e-1)
    g,G=gcd(3,k),gcd(3,e*k)
    A,a=3//G,3//g
    b=e*g//G
    assert b*a==e*A
    r=(k//g-1)%N+1
    return w+F((b*r-1)//N,A)

def direct(N,k,e,w):
    # Absolute different tower plus the two lattice exponents, in upstairs units.
    a,A=3//gcd(3,k),3//gcd(3,e*k)
    b=e*A//a
    D=A*(w+e-1)+A-1-b*(a-1)
    def ceil(x): return (x+3*N-1)//(3*N)
    return F(D+ceil(A*e*k)-b*ceil(a*k),A)

cases=towers=0
for N,k,e,w in product(range(2,22),range(101),range(1,14),(0,1,4)):
    x=gain(N,k,e,w)
    assert direct(N,k,e,w)==x and w<=x<=w+e-1
    if k and e==2 and w==0:
        r=(k//gcd(3,k)-1)%N+1
        assert x==F(int(2*r>N)*gcd(3,k),3)
    cases+=1
    for E,W in [(2,0),(3,0),(5,2),(6,4)]:
        assert E*x+gain(N,e*k,E,W)==gain(N,k,E*e,E*w+W)
        towers+=1
print(cases,'local arithmetic cases and',towers,'tower identities including formal wild inputs')
assert gain(8,8,2,0)==F(1,3) # positive residue 8, not 0
assert gain(8,4,2,0)==0 and gain(8,5,2,0)==F(1,3)
assert gain(8,4,3,0)==0 # cubic ramification absorbed
assert gain(8,1,5,1)==1 # wild excess survives
print('Residue wrap, threshold, cubic absorption and wild controls verified')
count=0
for p in range(5,10001,4):
    if any(p%d==0 for d in range(2,1+isqrt(p))): continue
    for z,expected in [(p,0),(p-1,F(1,2))]:
        k=0
        n=z*(z-1)
        while n%p==0:
            k+=1
            n//=p
        assert direct(32,k,2,0)/2==expected
    count+=1
print(count,'prime pairs with predicted gains 0 and (log p)/2 at N=32')
