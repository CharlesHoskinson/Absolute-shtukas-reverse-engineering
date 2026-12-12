from itertools import product
from functools import cache
from random import Random
rng=Random(880)
def divisors(n):return [i for i in range(1,n+1) if n%i==0]
def divide(a,b):
    out=[0]*max(0,(len(a)-len(b)+1))
    a=list(a)
    for i in reversed(range(len(out))):
        out[i]=a[i+len(b)-1]
        for j,c in enumerate(b):a[i+j]-=out[i]*c
    return out,a[:len(b)-1]
@cache
def phi(m):
    a=[-1]+[0]*(m-1)+[1]
    for l in divisors(m)[:-1]:
        a,r=divide(a,phi(l))
        assert not any(r)
    return a
def val(n,p):
    a=0
    while n%p==0:a+=1;n//=p
    return a
cnt=skips=sharp=0
for n in [*range(1,10),12,15,18,20,24,27,30,35,42,60,72,105]:
    div=divisors(n)
    pp=[p for p in div if len(divisors(p))==2]
    tests=product([-1,0,1],repeat=n) if n<=9 else [[1]*n]+[[rng.choice([-1,1]) if i in supp else 0 for i in range(n)] for supp in [set(rng.sample(range(n),rng.randrange(1,n+1))) for _ in range(80)]]
    for v in tests:
        s=sum(bool(x) for x in v)
        if not s:continue
        S=[m for m in div if any(divide(v,phi(m))[1])]
        k=sum(len(phi(m))-1 for m in S)
        assert k*s>=n
        for p in pp:
            j=val(n,p)
            B=sum((len(phi(m))-1)*((p-1)*(j-val(m,p))-int(m%p==0)) for m in S)
            if p>s:
                assert all(m*p in S for m in S if n%(m*p)==0)
                assert B<=0
                skips+=1
            if len(pp)==1:
                assert p**max(0,B)<=s**(k*(p-1))
                if s==n and S==[1]:
                    assert p**B==s**(k*(p-1))
                    sharp+=1
        cnt+=1
assert sharp>0 and skips>0
assert not any(divide([1]*5,phi(5))[1]) and any(divide([1]*5,phi(1))[1])
print(cnt,'nonzero vectors,',skips,'large-prime checks,',sharp,'sharp cases')
print('p=s control at 5 loses upper-interval property')
