"""Independent bivariate binomial coefficients and exact polynomial gcd."""
from math import comb, isqrt
from collections import Counter

def trim(x):
    while x and not x[-1]:
        x.pop()
    return x

def remainder(x,y,p):
    x=x[:]
    inv=pow(y[-1],-1,p)
    while len(x)>=len(y):
        m=len(x)-len(y)
        c=x[-1]*inv
        for i,b in enumerate(y):
            x[m+i]=(x[m+i]-b*c)%p
        trim(x)
    return x

def value(x,t,p):
    a=0
    for b in reversed(x):
        a=(a*t+b)%p
    return a

examples={11:(4,4),13:(11,3),23:(0,22),29:(6,0)}
count=points=0
for p in range(3,510,2):
    if any(p%i==0 for i in range(2,isqrt(p)+1)):
        continue
    n=(p-1)//2
    # x^n times the other two binomials. i is the exponent of t.
    A,C=([(-1)**(n-j)*comb(n,i)*comb(n,n+j-i)%p
          if 0<=n+j-i<=n else 0 for i in range(n+1)] for j in (0,1))
    assert A[-1] and C[0]==0 and value(A,1,p)==1
    assert all((C[i]+2*i*A[i]-(2*i-1)*A[i-1])%p==0 for i in range(1,n+1))
    assert all(((2*i+1)**2*A[i]-4*(i+1)**2*(A[i+1] if i<n else 0))%p==0 for i in range(n+1))
    x,y=A,trim(C[:])
    while y:
        x,y=y,remainder(x,y,p)
    assert len(x)==1
    freq=Counter()
    for t in range(2,p):
        a,c=value(A,t,p),value(C,t,p)
        assert a or c
        if a:
            freq[c*pow(a,-1,p)%p]+=1
        points+=1
    assert max(freq.values(),default=0)<=n and freq[0]<=n-1
    if p in examples:
        t=96*pow(215,-1,p)%p
        pair=value(A,t,p),-value(C,t,p)%p
        assert pair==examples[p]
        print(p,pair)
    count+=1
print(count,'odd primes through 509,',points,'smooth parameters, all constant slopes checked')
