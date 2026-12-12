"""Check finite Laurent bounds by exact triangular division over Q."""
from fractions import Fraction as F
from itertools import product
from math import comb

def val(x,p):
    if not x:return 10**6
    x=F(x)
    a,b=x.numerator,x.denominator
    v=0
    while a%p==0:a//=p;v+=1
    while b%p==0:b//=p;v-=1
    return v

def logder(A,N):
    out=[F(0)]
    for i in range(1,N+1):
        z=i*A[i] if i<len(A) else 0
        out.append((z-sum(A[j]*out[i-j] for j in range(1,min(i+1,len(A)))))/F(A[0]))
    return out

def test(p,A,B,s,t,N):
    a,b=[next(i for i,v in enumerate(z) if v%p) for z in [A,B]]
    r=a+b
    delta=s*b-t*a
    assert delta and r
    loss=0
    tight=0
    for n,(x,y) in enumerate(zip(logder(A,N),logder(B,N))):
        D=s*y-t*x
        loss=max(loss,-val(D,p))
        floor=n//r-val(delta,p)
        assert loss>=floor,(p,A,B,s,t,n,loss,floor)
        tight+=int(floor>0 and loss==floor)
    return tight
tests=tight=0
N=100
for p in [5,7,11,13]:
    for a,b,s,t in product(range(6),range(6),[1,2,p],[1,3,p]):
        if s*b==t*a:continue
        A=[p*p]*a+[1,1,-1]
        B=[p]*b+[1,-2,3]
        tight+=test(p,A,B,s,t,N)
        tests+=1
    B=[(-1)**(j+1)*comb(p,j) for j in range(1,p+1)]
    assert test(p,[1],B,1,1,N)==N-p+2
    tight+=N-p+2
    tests+=1
print(tests,'disk fixtures,',tests*(N+1),'prefixes,',tight,'positive bounds attained')
