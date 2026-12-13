"""Exact combinatorial checks and numerical illustrations, not a test of IR44.2."""
from fractions import Fraction as F
from math import log, sqrt, ceil, exp, floor, prod
from collections import Counter, defaultdict

for m in range(5,101):
    k=2+m%2
    omit=Counter()
    for start in range(m):
        aux={(start+i)%m for i in range(k)}
        assert len(aux)>=2 and m-len(aux)>0 and (m-len(aux))%2==0
        omit.update(aux)
    assert set(omit.values())=={k} and len(omit)==m
    # Raising the cyclic average to m-k costs precisely k copies of each odd factor.
    assert m*F(8,3)/(m-k)+F(k,m-k)==F(8,3)+F(11*k,3*(m-k))

def integral_check(data,U):
    # Entries (log multiplicity, log number of bins) modeled by nonnegative rationals.
    steps=sorted({U}|{a for a,b in data if a>U})
    B=lambda t:sum(b for a,b in data if a>t)
    opt=min(u+B(u) for u in steps)
    E=sum(b*max(0,a-U) for a,b in data)
    assert E==sum((v-u)*B(u) for u,v in zip(steps,steps[1:]))
    assert (opt-U)**2<=2*E
for i in range(101):
    integral_check([(F((j*i)%79,3),F((i+2*j)%7,4)) for j in range(i)],F(7,2))

# Every sign and both close and nonclose configurations. Check that rounding,
# intervals and integer corrections agree with fractional-ideal arithmetic.
for a,b in [(1,80),(73,15552),(243,21632),(5,8),(8,9)]:
    c=a+b
    for x,y,n in [(c,b,a),(c,a,b),(-a,b,c)]:
        fs={}
        for v,sign in [(abs(x),1),(y,-1),(n,0)]:
            for p in range(2,v+1):
                if v==1:break
                while v%p==0:
                    fs[p]=fs.get(p,0)+sign
                    v//=p
        W=sum(map(log,fs))
        active={p:e for p,e in fs.items() if e}
        for u in (0,log(2),sqrt(W)):
            grid=defaultdict(list)
            for j in range(101):
                theta=F(j,ceil(200*W*exp(u)))
                err={}
                w=F(1)
                bins=[]
                for p,e in active.items():
                    f=floor(theta*e+F(1,2))
                    w*=F(p)**f
                    err[p]=f-theta*e
                    if abs(e)<=exp(u):
                        assert f==0
                    else:
                        k=min(ceil(sqrt(W)),ceil(log(p)))
                        bins.append(min(k-1,floor((err[p]+F(1,2))*k)))
                assert abs(log(float(w))-float(theta)*log(abs(x)/y)-sum(float(t)*log(p) for p,t in err.items()))<1e-10
                grid[tuple(bins)].append(err)
            for rows in grid.values():
                cost=sum(float(max(r[p] for r in rows)-min(r[p] for r in rows))*log(p) for p in active)
                big=sum(abs(e)>exp(u) for e in active.values())
                assert cost<=.5+big+W/ceil(sqrt(W))+1e-10
assert F(4,3)*F(8,3)==F(32,9)
print('Cyclic omission, weighted tail integration, unequal bins and constants checked.')
