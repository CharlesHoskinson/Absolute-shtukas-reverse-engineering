"""Finite checks for the transfer, the rotation ratio and its precision.
These arithmetic checks do not implement syntomic cohomology.
"""
from math import gcd
from itertools import product

def val(x):
    if x==0:return 1000
    n=0
    while x%5==0:
        n+=1
        x//=5
    return n

def log1(x,n):
    # denominator 5-parts are cancelled before modular inversion
    assert x%5==0
    m=5**n
    return sum((-1)**(i+1)*(x**i//5**val(i))*pow(i//5**val(i),-1,m)
               for i in range(1,2*n+3))%m

for n in range(1,25):
    M=5**n
    k=3*(M-1)//4
    assert 3*M-4*k==3 and gcd(k,M)==1
    assert [sum(pow(2**(j+1),i,5) for i in range(4))*4%5 for j in range(1,6)]==[0,0,1,0,0]
print('24 norm depths and order-four projector in grades 1 through 5')
# Direct norm product at primes containing the required roots
for M,q in [(5,11),(25,101),(125,251),(625,11251)]:
    assert all(q%p for p in range(2,int(q**0.5)+1))
    root=next(r for r in range(2,q) if pow(r,M,q)==1 and pow(r,M//5,q)!=1)
    k=3*(M-1)//4
    lam=pow(root,M//5,q)-1
    for y in range(1,min(q,33)):
        a=pow(y,M,q)
        z=1
        for b in range(M):
            z=z*(1+lam**3*pow(y*pow(root,b,q),-k,q))%q
        assert z==(1+pow(lam,3*M,q)*pow(a,-k,q))%q
print('direct finite-field products through M=625')
for M in [5,25,125]:
    for h in range(M):
        assert all((b-h)%M-b==M*(b<h)-h for b in range(M))
        for k in range(M):
            assert sorted([i%M for i in range(h)]+[(h+i)%M for i in range(k)])==sorted([i%M for i in range(k)]+[(k+i)%M for i in range(h)])
print('rotation exponents and both orders of wrapped segments agree')
count=0
for n in range(2,9):
    M=5**n
    for u in range(1,26):
        if u%5==0:continue
        for a,b in [(96,119),(119,96),(96,96)]:
            total=0
            for l in range(1,n+1):
                for sign,weight in ([(1,a),(-1,b)] if l%2 else [(-1,-215)]):
                    beta=log1(-sign*(25*u)**l,n+1)//5*pow(log1(5,n+1)//5,-1,M)%M
                    total+=weight*l**3*(2*l)*beta
            assert (total+10*u*(a-b))%25==0
            if a!=b:
                assert gcd(total,M)==5
                assert [s for s in range(n) if total*5**s%M==0]==[n-1]
                count+=1
            else:assert total%25==0
print(count,'signed commutators, equal marks control vanishes modulo 25')
assert all(pow(u,4,25)!=1 for u in [23,-23,48,-48,73,-73])
assert pow(18,4,25)==1
print('primitive units and Teichmuller control verified')
# Integral polynomial identities using the basis 1,s,...,s^4 in
# Z[s]/((1+s)^5-b), b=1 or 6. Use weighted order 1/4 or 1/5 for s.
from fractions import Fraction as Q
from math import comb
def reduce_poly(v,b):
    w=v[:]+[0]*max(0,5-len(v))
    for j in range(len(w)-1,4,-1):
        q=w[j]
        w[j-5]+=q*(b-1)
        for i in range(1,5):w[j-5+i]-=q*comb(5,i)
    return w[:5]
def poly_order(v,d):
    return min(val(x)+Q(i,d) for i,x in enumerate(v))
for b,d in ((1,4),(6,5)):
    x5=reduce_poly([0]*5+[1],b)
    lead=[b-1,-5,0,0,0]
    assert poly_order([x-y for x,y in zip(x5,lead)],d)>Q(5,4)
    for u in range(1,26):
        if u%5==0:continue
        C=1+(b-1)*u
        z=reduce_poly([comb(5,i)*C**(5-i)*(-5*u)**i for i in range(6)],b)
        err=[x-(i==0)-5*u*x5[i] for i,x in enumerate(z)]
        assert poly_order(err,d)>Q(9,4)
        assert poly_order([x-(i==0) for i,x in enumerate(z)],d)<=Q(9,4)
print('40 weighted norm congruences and omitted-term controls verified')
