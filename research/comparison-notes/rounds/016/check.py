from fractions import Fraction as Q
from math import ceil, factorial

def val(x,p):
    assert x
    if isinstance(x,Q):
        return val(x.numerator,p)-val(x.denominator,p)
    d=0
    while x%p==0:
        x//=p
        d+=1
    return d

def peak(p,k):
    P=1
    while P*p<=k:
        P*=p
    return Q(P-1,P*(p-1))

def cost(p,n,v,rho):
    return min(v,ceil(max(n,2*n-Q(v,p**n))+rho))

for p in (3,5,7,11,13):
    r=0
    for k in range(1,501):
        r=max(r,Q(val(factorial(k),p),k))
        assert r==peak(p,k)
print('2500 factorial maxima checked')

K=25
def mul(x,y):
    return [sum(x[j]*y[i-j] for j in range(i+1)) for i in range(K+1)]
one=[1]+[0]*K
def power(x,m):
    y=one
    for _ in range(m):
        y=mul(y,x)
    return y

def check(p,n,v,j):
    M=p**n
    C=[1]
    for i in range(1,K+1):
        C.append(C[-1]*(Q(1,M)-i+1)/i)
    R=[c*p**(i*j) for i,c in enumerate(C)]
    A=[x-y for x,y in zip(one,R)]
    X=Y=one
    beta=Q(v,M)
    terms=[[] for _ in one]
    for l in range(1,K+1):
        X=mul(X,A)
        Y=[y+2**l*C[l]*x for x,y in zip(X,Y)]
        for i,x in enumerate(X):
            if x:
                terms[i].append(val(C[l]*x,p)+l*beta)
    assert power(R,M)==[1,p**j]+[0]*(K-1)
    assert power(Y,M)==[x+2*y for x,y in zip(one,A)]
    for i in range(1,K+1):
        a,b=val(R[i],p),min(terms[i])
        if min(a,b)<0:
            assert j<cost(p,n,v,peak(p,i))
            if a>=0:
                assert terms[i].count(b)==1
            return i,'R' if a<0 else 'Y',a if a<0 else b
        assert j>=cost(p,n,v,peak(p,i))
    return None

for n in (1,2):
    for v in (1,5,2):
        costs=[cost(5,n,v,r) for r in (0,peak(5,5),peak(5,24),peak(5,25),Q(1,4))]
        print('p=5 n=',n,'v=',v,'cost at k=1,5,24,25,infinity',costs)
        for j in range(v):
            failure=check(5,n,v,j)
            if j==costs[0]:
                print('first failure at j=',j, failure)
                assert failure==((5,'R',-1) if n==1 else (25,'Y',-1))
