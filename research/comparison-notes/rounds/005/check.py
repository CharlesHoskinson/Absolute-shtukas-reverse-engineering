"""Exact horizontal transport tests. Coefficients are rational, with no float logs."""
from fractions import Fraction as F
from math import comb

def v(z,p):
    if not z: return 10**6
    n,d=z.numerator,z.denominator
    a=0
    while n%p==0:n//=p;a+=1
    while d%p==0:d//=p;a-=1
    return a

def mul(a,b,N):
    z=[0]*(N+1)
    for i,u in enumerate(a):
        if u:
            for j,w in enumerate(b[:N+1-i]):
                if w:z[i+j]+=u*w
    return z

def compose(a,b,N):
    z=[0]*(N+1)
    for u in reversed(a):
        z=mul(z,b,N)
        z[0]+=u
    return z

def dlog(a,N):
    # coefficients of X f'/f obtained by triangular division
    z=[0]*(N+1)
    for n in range(1,N+1):
        z[n]=(n*a[n]-sum(a[i]*z[n-i] for i in range(1,n) if a[i]))/F(a[0])
    return z

def check(p,N,U):
    base=dlog(U,N)
    for k,phi in [(1,[0]+[(-1)**(j+1)*comb(p,j) for j in range(1,p+1)]),
                  (p,[0]*p+[1])]:
        A=phi[k:]+[0]*(N+1-len(phi[k:]))
        target=mul(mul(A,A,N),compose(U,phi,N),N)
        pulled=dlog(target,N)
        worst=bound=0
        for n in range(1,N+1):
            coef=(pulled[n]-k*base[n])/F(n)
            worst=max(worst,-v(coef,p))
            if k==p:assert v(coef,p)>=1
            elif n%(p-1)==0:
                m=n//(p-1)
                bound=max(bound,m+v(m,p))
            assert worst==bound,(p,n,k,worst,bound)
            assert n+v(coef,p)>=1
    return 2*N

count=0
for p in (5,7,11,13):
    N=(p-1)*(2*p+3)
    for seed in ([],[1],[3,-5,7],[0,0,-1,2,4],[(-1)**i*(i*i+1) for i in range(1,15)]):
        count+=check(p,N,[1]+seed+[0]*(N-len(seed)))
    print('prime',p,'through degree',N)
print(count,'prefix comparisons across both maps and five integral test units')

trials=0
for p in (5,7,11,13):
    for e in range(1,33):
        for a in range(0,2*e+1):
            # At the only possible target scaling, evaluate all coefficient orders.
            orders=[v(comb(p,j),p)*e+a*j-a*p for j in range(1,p+1)]
            assert orders[-1]==0
            assert (min(orders[:-1])>0)==((p-1)*a<e)
            trials+=1
print(trials,'ramified source scaling tests at target valuation p times the source')
