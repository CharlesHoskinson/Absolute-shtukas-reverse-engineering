"""Exact row reduction in the prime field for four cyclic subspaces."""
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
    # Matrix for the diagonal map to four quotients in annihilator coordinates.
    ann=[perp(u,n) for u in U]
    rel=list(map(list,zip(*(row for block in ann for row in block))))
    qmap=perp(rel,len(rel[0]))
    cols=list(map(list,zip(*qmap)))
    m=n-len(U[0])
    assert len(qmap)==4*m-n
    return len(qmap),[cols[i*m:(i+1)*m] for i in range(4)]

def verify(n,W):
    m=len(W[0])
    for direction in (1,-1):
        H=[[] for _ in range(4)]
        for step in range(1,n//gcd(n,m)+1):
            new=[]
            for i in range(4):
                A=H[(i+direction)%4]
                S=list(basis(A+W[i]).values())
                assert len(S)==min(n,len(A)+m),(p,n,m,i,step)
                B=S if len(A)+m<n else meet(A,W[i],n)
                assert len(B)==step*m%n
                new.append(B)
            H=new
        assert not any(H)

for p in (2,3,5):
    for n,W in [(3,[[x] for x in eye(3)+[[1,1,1]]]),(4,[[x] for x in eye(4)])]:
        for t in range(6):
            verify(n,W)
            n,W=lift(n,W)
print('Both cyclic orders return to the scalar lattice in each tested A and B block.')

def blocks(n,m):
    if not m: return []
    if n==2*m: return [(2,1)]*m
    if n>=4*m: return [(4,1)]*m
    b=n-2*m
    t,s=divmod(m,b)
    A=(2*t+1,t)
    B=(4*t+4,2*t+1)
    return [A]*max(b-2*s,0)+[B]*min(s,b-s)+[(2*t+3,t+1)]*max(2*s-b,0)

def tail(n,m,a,h):
    return sum(max(0,a*r-h*d) for d,r in blocks(n,m))
for m in range(1,17):
    for n in range(2*m+1,3*m):
        b=n-2*m
        assert sum(r for d,r in blocks(n,m))==m
        assert sum(d for d,r in blocks(n,m))==n
        for h in range(1,22):
            for a in range(2*h+1,3*h):
                assert tail(n,m,a,h)==tail(2*m-b,m-b,4*h-a,3*h-a)
assert tail(8,3,8,3)==0
assert tail(3,1,8,3)+tail(5,2,8,3)==1
print('Tail reflection agrees with the direct block sum. Replacing B1 by A1+A2 loses sharpness.')

# Generate universal supporting pairs independently of n and m.
def supports(a,h):
    S={(0,0)}
    if a>=2*h: S.add((a,h))
    if a>=4*h: S.add((a-4*h,0))
    if 3*h<=a<=4*h: S.add((4*(a-3*h),a-3*h))
    if 2*h<a<3*h:
        S.update((3*u-4*v,u-v) for u,v in supports(4*h-a,3*h-a))
    assert all(u>=2*v>=0 for u,v in S)
    return S
for h in range(1,20):
    for a in range(1,5*h+1):
        S=supports(a,h)
        for m in range(1,15):
            for n in range(2*m,4*m+3):
                assert max(u*m-v*n for u,v in S)==tail(n,m,a,h)
print('Universal supports attain the prescribed tails across all tested rank regimes.')
