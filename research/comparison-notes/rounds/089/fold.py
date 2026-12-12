from fractions import Fraction as Q
from math import gcd
from functools import cache
@cache
def div(n):return [i for i in range(1,n+1) if n%i==0]
@cache
def phi(n):return sum(gcd(n,i)==1 for i in range(n))
@cache
def ram(n,i):return (n if i%n==0 else 0)-sum(ram(m,i) for m in div(n) if m<n)
def test(m,a,y,n):
    return [Q(sum(y**(m//l)*ram(l,i-a) for l in div(m)),m) for i in range(n)]
def inverse(A):
    n=len(A)
    a=[r+[Q(i==j) for j in range(n)] for i,r in enumerate(A)]
    for i in range(n):
        j=next(j for j in range(i,n) if a[j][i])
        a[j],a[i]=a[i],a[j]
        a[i]=[x/a[i][i] for x in a[i]]
        for j in range(n):
            if i!=j and a[j][i]:a[j]=[x-a[j][i]*y for x,y in zip(a[j],a[i])]
    return list(zip(*(r[n:] for r in a)))
def dot(a,b):return sum(x*y for x,y in zip(a,b))
checks=hits=sharp=0
for n in range(1,21):
 for g in (1,2,3,6,30):
    A=[test(m,a,g,n) for m in div(n) for a in range(phi(m))]
    # pairing coefficient of q^0 uses reversal
    dual=inverse([[r[-i] for i in range(n)] for r in A])
    for i,v in enumerate(dual):
        assert all(dot(v,[r[-j] for j in range(n)])==(i==k) for k,r in enumerate(A))
    vectors=dual+[tuple(dot(col,[1 if i==j or i==0 else 0 for i in range(n)]) for col in zip(*dual)) for j in range(1,n)]
    if all(g%p==0 for p in div(n) if len(div(p))==2):
        w=[Q(1,g*n)]*n
        assert all(dot(w,r).denominator==1 for r in A)
        vectors.append(w)
        sharp+=1
    for v in vectors:
        folds={m:[sum(v[a::m]) for a in range(m)] for m in div(n)}
        for m,u in folds.items():
            if not any(u):continue
            if any(any(folds[l]) for l in div(m) if l<m):
                if any((g*z).denominator>1 for z in u):hits+=1
                continue
            for a,z in enumerate(u):
                assert (g*z).denominator==1
                r=test(m,-a,g,n)
                assert dot(v,[r[-j] for j in range(n)])==g*z
            size=2**sum(len(div(p))==2 for p in div(m))
            assert sum(bool(x) for x in u)>=size
            assert g*sum(map(abs,v))>=size
            assert sum(map(bool,v))*dot(v,v)*g*g>=size*size
            checks+=1
assert hits>0 and sharp>0
print(checks,'minimal folds,',hits,'nonminimal integrality failures,',sharp,'constant equality examples')
