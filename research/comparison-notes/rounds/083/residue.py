from fractions import Fraction as Q
from itertools import combinations,product
from check import floor_trace

def valuation(n,p):
    assert n
    d=0
    while n%p==0:d,n=d+1,n//p
    return d

def power(n,p):
    d=valuation(n,p)
    assert p**d==n
    return d

def direct(rows,weights,a,p):
    # Saturated two-plane. Its index is the size of the image modulo the coordinate ideals.
    d=p**(a*max(weights))
    if a==0:return 0
    mods=[p**(a*b) for b in weights]
    return power(len({tuple((x*v+y*w)%m for (v,w),m in zip(rows,mods))
        for x,y in product(range(d),repeat=2)}),p)

def minors(rows,weights,p):
    out=[]
    for i,j in combinations(range(len(rows)),2):
        (a,b),(c,d)=rows[i],rows[j]
        if a*d!=b*c:out.append((weights[i]+weights[j],valuation(a*d-b*c,p)))
    return out

n=eq=zero=0
for p,r in [(2,2),(2,3),(3,2),(3,3)]:
 for weights in ([1,0,0],[2,1,1,0]):
    for seed in range(7):
        rows=[(1,0),(0,1),(p**seed,seed+1),(1,seed)][:len(weights)]
        rows=rows[seed%len(rows):]+rows[:seed%len(rows)]
        if seed==6 and len(weights)==3:rows=[(0,0),(1,0),(0,1)]
        data=minors(rows,weights,p)
        assert min(v for b,v in data)==0
        b=int(r%p!=0)
        def length(a):return max(a*w-v for w,v in data)
        assert length(b)==direct(rows,weights,b,p)
        assert length(r)==direct(rows,weights,r,p)
        delta=length(r)-length(b)
        cap=(r-b)*max(w for w,v in data)
        assert 0<=delta<=cap
        eq+=int(delta==cap and cap>0)
        zero+=int(delta==0)
        n+=1
assert eq>0 and zero>0
print(n,'two-planes,',eq,'sharp positive caps,',zero,'unchanged')
n=0
for p,k,e in product((2,3,5,7),range(1,7),range(1,15)):
    for d in (e-1,e,3*e-1):
        for v in range(d+2):
            b=int(v==0)
            l=d+1-v
            z=e*floor_trace(p,k,Q(l,e))
            assert b<=l<=d+b
            assert b*(1-Q(1,p-1))<=z<=l
            n+=1
print(n,'formal marked length tests')
