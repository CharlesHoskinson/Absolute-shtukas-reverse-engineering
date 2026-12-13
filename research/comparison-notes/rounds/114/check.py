"""Exact p-local elimination in a basis cyclically permuted by Frobenius."""
from fractions import Fraction as F
from math import gcd
from random import Random

def val(a,p):
    if not a: return 10**6
    x,y=a.numerator,a.denominator
    z=0
    while x%p==0: x//=p; z+=1
    while y%p==0: y//=p; z-=1
    return z

def split(B,rows,p):
    # Column operations over Z_(p). Pivot on a minimum in the whole active rectangle.
    B=B[:]
    rows=list(rows)
    cost=[]
    while rows:
        v,i,j=min((val(x[i],p),i,j) for j,x in enumerate(B) for i in rows)
        assert v<10**6
        x=B.pop(j)
        cost.append(-v)
        for h,y in enumerate(B):
            a=y[i]/x[i]
            B[h]=[t-a*u for t,u in zip(y,x)]
        rows.remove(i)
    return cost,B

def minimum(t,d):
    q,b=divmod(t,d)
    return d*q*(q-1)//2+q*b

def run(n,r,p,Y,steps):
    # Chart shear takes the given graph to the first r axes.
    def shear(x,sign):
        return x[:r]+[z+sign*sum(u*v for u,v in zip(row,x)) for row,z in zip(Y,x[r:])]
    def shift(x):
        z=shear(x,1)
        return shear(z[-1:]+z[:-1],-1)
    B=[[F(i==j) for i in range(n)] for j in range(n)]
    m=min(r,n-r)
    cost=pen=bound=actual=0
    out=[]
    for a in range(steps+1):
        lam,_=split(B,range(n),p)
        projected,A=split(B,range(r,n),p)
        d=sum(projected)
        assert sum(lam)==a*r and min(lam)>=0
        old=cost
        cost=sum(v*(v-1)//2 for v in lam)
        assert minimum(a*r,n)<=cost<=pen
        if a: assert cost-old<=prev
        prev=a*r-d
        pen+=prev
        # IR70 convolution via cumulative sums of first differences.
        u=a*m-minimum((a+1)*m,n)+minimum(a*m,n)
        if a:
            actual=p*actual+d-last
            bound=p*bound+u-prior
            assert actual<=bound
            out.append((d,u,actual,bound))
        last,prior=d,u
        B=[shift([v/p for v in x]) for x in A]+[shift(x) for x in B]
        # Keep a basis by eliminating the dependent columns.
        B=basis(B,n,p)
    return out

def basis(B,n,p):
    rows=list(range(n))
    ans=[]
    while rows:
        v,i,j=min((val(x[i],p),i,j) for j,x in enumerate(B) for i in rows)
        x=B.pop(j)
        ans.append(x)
        B=[[s-y[i]/x[i]*t for s,t in zip(y,x)] for y in B]
        rows.remove(i)
    return ans

rng=Random(114)
counter=False
for p in (2,3):
    for n in range(2,7):
        for r in range(1,n):
            Y=[[rng.randrange(p*p) for _ in range(r)] for _ in range(n-r)]
            ans=run(n,r,p,Y,6)
            dual=run(n,n-r,p,[[-z for z in row] for row in zip(*Y)],6)
            assert ans==dual # cyclic shift of coordinates brings the annihilator to this chart
            counter |= any(d>u for d,u,_,_ in ans)
assert counter
print('Exact cyclic Frobenius lattices satisfy duality and the weighted bound.')
print('A termwise bound on projected lengths fails as expected.')

def blocks(n,r,f,cyclic):
    m=min(r,n-r)
    d=min(n,f*m)
    k,b=divmod(d,m)
    if cyclic:
        g=gcd(n,m)
        l=n//g
        h=m//g
        masks=[[(i+1)*h//l-i*h//l for i in range(l)]]*g
    else:
        masks=[[1]+[0]*(w-1) for w in [k+1]*b+[k]*(m-b)]
    counts=[[0]*len(row) for row in masks]
    for a in range(1,4*n+1):
        for row,mask in zip(counts,masks):
            for i in range(len(row)): row[i]+=mask[(i+a)%len(row)]
        cost=sum(x*(x-1)//2 for row in counts for x in row)
        assert (cost==minimum(a*m,d)) or (not cyclic and b and a>2*k)
        if b and not cyclic and a==2*k+1: assert cost>minimum(a*m,d)
for n in range(2,15):
    for r in range(1,n):
        for f in range(1,n+2):
            blocks(n,r,f,False)
            if f*r%n==0: blocks(n,r,f,True)
print('Both constructions balance through the claimed ranges. Mixed blocks fail at step 2k+1.')

# Independent residual enumeration over F8 with x^3=x+1.
from itertools import product
def mul(x,y):
    z=0
    while y:
        if y&1: z^=x
        y>>=1
        x<<=1
        if x&8: x^=11
    return z
def frob(v): return [mul(x,x) for x in v]
def red(B):
    piv={}
    for row in B:
        v=row[:]
        for i in range(len(v)):
            x=v[i]
            if not x: continue
            if i not in piv:
                inv=next(t for t in range(1,8) if mul(x,t)==1)
                piv[i]=[mul(inv,u) for u in v]
                break
            v=[u^mul(x,w) for u,w in zip(v,piv[i])]
    return list(piv.values())
def inter(A,B):
    # Only called when the first space has dimension two.
    return red([[mul(x,u)^mul(y,v) for u,v in zip(*A)] for x,y in product(range(8),repeat=2)
        if len(red(B+[[mul(x,u)^mul(y,v) for u,v in zip(*A)]]))==len(B)])
hits=0
for _ in range(100):
    W=[[1,0]+[rng.randrange(8) for _ in range(3)],[0,1]+[rng.randrange(8) for _ in range(3)]]
    V=list(map(frob,W))
    H=red(V+list(map(frob,V)))
    if len(H)!=4 or len(red(H+W))!=5: continue
    H3=list(map(frob,inter(W,H)))
    assert len(H3)==1 and len(red(H3+W))==3
    H4=red(V+list(map(frob,H3)))
    assert len(H4)==3 and len(inter(W,H4))==1
    hits+=1
assert hits
print('Cubic residue examples force a third pole at step five.')

# Verify both dimension regimes in the supporting-line comparison.
for f in range(3,11):
    for m in range(1,10):
        for l in range(1,m+1):
            n=f*m-l
            for t in range(m+1):
                d=min((f-1)*t,f*t-l)
                if d<0: continue
                for a in range(1,50):
                    u,v=a//(f-1),a//f
                    low=v*a*m+(u-v)*a*t-d*u*(u+1)//2-(n-d)*v*(v+1)//2
                    assert low>=l*minimum(a,f-1)+(m-l)*minimum(a,f)
print('Both relation-space dimension bounds give the mixed-block cost.')
