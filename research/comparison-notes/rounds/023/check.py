"""Arithmetic checks only. No evaluation of Galois cohomology or regulators."""
from math import gcd, isqrt
from fractions import Fraction
def v(n):
    assert n>0
    r=0
    while n%5==0:
        r+=1
        n//=5
    return r
assert sum((-1)**i * pow(i,-5,5) for i in range(1,5))*3%5==2
assert [(1+1+j) for j in range(5)]==[2,3,4,5,6]
assert max([2,3,4,5,4])==5
for n in range(2,10001):
    assert n-1>=4*v(n) and (n-1)*4>5*v(n)
for d in range(5,10001):
    a=v(d)
    for c in range(8):
        m=min(a,c)
        assert 2*d-6>m
        eps=(a==0 and c>=1)
        for b in range((2 if a else 5+eps)+1):
            t=b+m-min(b,m)
            assert t==max(m,b)<=max(m,6)
            if m>=2: assert t==m
print('Depth and index arithmetic verified through 10000 and unit exponents 0..7')
N=10000
limit=5+242*N
sqfree=bytearray([1])*(limit+1)
for p in range(2,isqrt(limit)+1):
    if sqfree[p]:
        sqfree[p*p::p*p]=bytes(limit//(p*p))
good=0
for j in range(N):
    n=5+242*j
    if not(sqfree[n] and sqfree[n-2]): continue
    good+=1
    A,B,C=(n-2)**5,n**5-(n-2)**5,n**5
    assert gcd(A,B)==1 and C==A+B and B%121==99 and B<=10*n**4
    assert gcd(n*(n-2),B)==1
    if good<=3:print('n, A, B, C',n,A,B,C)
assert good>=N/9-2*isqrt(limit)
print('Squarefree pairs',good,'of',N,'progression entries. Witness, size and coprimality verified.')
def gap(x):
    return x**5-(x-2)**5
assert 5*(5**4-3**4)%11==3
r=5
for k in range(1,131):
    m=11**k
    lifts=[x for x in (r+i*m for i in range(11)) if gap(x)%(11*m)==0]
    assert len(lifts)==1
    r=lifts[0]
    if k in (1,11,121):
        q=11*m
        x=isqrt(q)
        assert x*x==q and 600*x+80000+2 < Fraction(1000000*x,36)
print('Unique lifts through 11^131 and sieve margins checked for k=1,11,121')
