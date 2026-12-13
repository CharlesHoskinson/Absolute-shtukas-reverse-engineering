"""Exact row reduction in the prime field for f cyclic subspaces."""
from math import gcd

def basis(rows):
    piv={}
    for v in rows:
        x=list(v)
        for i in range(len(x)):
            if not x[i]: continue
            if i not in piv:
                u=pow(x[i],-1,p)
                piv[i]=[a*u%p for a in x]
                break
            x=[(a-x[i]*b)%p for a,b in zip(x,piv[i])]
    return piv

def eye(n):
    return [[int(i==j) for i in range(n)] for j in range(n)]

def perp(A,n):
    B=basis(A)
    out=[]
    for i,x in enumerate(eye(n)):
        if i in B: continue
        for j in sorted(B,reverse=True):
            x[j]=-sum(a*b for a,b in zip(B[j],x))%p
        out.append(x)
    return out

def meet(A,B,n):
    return perp(perp(A,n)+perp(B,n),n)

def lift(n,U):
    # Matrix for the diagonal map to f quotients in annihilator coordinates.
    ann=[perp(u,n) for u in U]
    rel=list(map(list,zip(*(row for block in ann for row in block))))
    qmap=perp(rel,len(rel[0]))
    cols=list(map(list,zip(*qmap)))
    m=n-len(U[0])
    assert len(qmap)==f*m-n
    return len(qmap),[cols[i*m:(i+1)*m] for i in range(f)]

def verify(n,W):
    m=len(W[0])
    for direction in (1,-1):
        H=[[] for _ in range(f)]
        for step in range(1,n//gcd(n,m)+1):
            new=[]
            for i in range(f):
                A=H[(i+direction)%f]
                S=list(basis(A+W[i]).values())
                assert len(S)==min(n,len(A)+m),(p,n,m,i,step)
                B=S if len(A)+m<n else meet(A,W[i],n)
                assert len(B)==step*m%n
                new.append(B)
            H=new
        assert not any(H)

for f in range(4,9):
    for p in (2,3):
        for n,W in [(1,[[] for _ in range(f)]),(f,[[x] for x in eye(f)])]:
            while n<=39:
                verify(n,W)
                n,W=lift(n,W)
print('Cyclic quotient blocks balance in both orientations over the tested prime fields.')

def blocks(n,m):
    assert n>=2*m and n*n>f*m*(n-m)
    if n>=f*m: return [(f,1)]*m+[(1,0)]*(n-f*m)
    if n>=(f-1)*m:
        return [(f-1,1)]*(f*m-n)+[(f,1)]*(n-(f-1)*m)
    return [(f*(d-r)-d,d-r) for d,r in blocks(f*m-n,(f-1)*m-n)]

def pair(n,m,a,h):
    if a<=2*h: return (0,0)
    if n>=f*m: return (max(a-f*h,0),0)
    if a>=(f-1)*h:
        if n<=(f-1)*m or a>=f*h: return (a,h)
        u=a-(f-1)*h
        return (f*u,u)
    if n>=(f-1)*m: return (0,0)
    x,y=pair(f*m-n,(f-1)*m-n,f*h-a,(f-1)*h-a)
    return ((f-1)*x-f*y,x-y)

for f in range(4,12):
    for m in range(1,22):
        for n in range(2*m,f*m+3):
            if n*n<=f*m*(n-m): continue
            S=blocks(n,m)
            assert sum(d for d,r in S)==n and sum(r for d,r in S)==m
            for h in range(1,10):
                for a in range(1,f*h+3):
                    x,y=pair(n,m,a,h)
                    assert x>=2*y>=0
                    assert x*m-y*n==sum(max(a*r-h*d,0) for d,r in S)
print('Universal supporting pairs agree with block tails throughout the tested outer range.')
# The small root criterion cannot be dropped. This reflection increases rank.
f,n,m=5,5,2
assert (f-1)*m-n>m and n*n<f*m*(n-m)
print('Detected failure of rank descent at degree five, dimension five, rank two.')
