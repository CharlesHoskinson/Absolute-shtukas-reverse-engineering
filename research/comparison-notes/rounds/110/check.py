"""Exact relative determinants and ghost indices. π²=2, ω²+ω+1=0."""
from check_absolute import cost,extend
from fractions import Fraction as Q
from random import Random

def add(x,y): return tuple(a+b for a,b in zip(x,y))
def mul(x,y):
    v=[0]*4
    for i,u in enumerate(x):
        for j,w in enumerate(y):
            a,b=i//2+j//2,i%2+j%2
            h=2*(a%2)
            t=u*w*(1 if a<2 else 2)
            if b==2:
                v[h]-=t
                v[h+1]-=t
            else:v[h+b]+=t
    return tuple(v)

def val(x):
    return min((2*((v&-v).bit_length()-1)+i//2 for i,v in enumerate(x) if v),default=10**6)

zero=(0,0,0,0)
one=(1,0,0,0)
pi=(0,0,1,0)
omega=(0,1,0,0)

def indices(B,c):
    # z²=pi+Bz.  Relative determinant of (1,(c+z)^(2^s)) is its z coefficient.
    a,b=c,one
    out=[]
    for _ in range(5):
        out.append(val(b))
        y=mul(b,b)
        t=mul(a,b)
        a,b=add(mul(a,a),mul(pi,y)),add(add(t,t),mul(B,y))
    return out

assert indices(zero,zero)[1]==10**6
assert indices(pi,one)[2]>3
for B,D in [(zero,5),(pi,2)]:
    x=indices(B,omega)
    t=Q(D,2)
    for s,v in enumerate(x):
        assert v==t-Q(D,2) and 2*v<=(2**s-1)*D
        t+=min(t,2)
    print('D',D,'shift omega, determinant valuations',x)
print('Bad shifts: pure square collapses, weak quadratic unit shift cancels at the second square.')

def P(i,x):return sum(int(2**a*x)*2**max(0,i-a-1) for a in range(1,i+1))
def bound(i,x,r,m):
    if i==0:return 0
    return min(m*P(i,x),r*2**(i-1)+bound(i-1,(2*x)%1,r,m))

for j in range(1,11):
    assert sum((2**s-1)*2**max(0,j-s-1) for s in range(1,j+1))==j*2**(j-1)
for b in range(3,100,2):
    for k in range(1,(b+1)//2):
        x=Q(k,b)
        assert bound(3,x,1,1)+bound(3,1-x,1,1)<=8
assert bound(4,Q(1,3),1,1)+bound(4,Q(2,3),1,1)==20
print('The depth-four majorant alone costs 20 at b=3 against a budget of 16.')
rng=Random(110)
for b in (2,3,4,5,7):
    for e in (2,3):
        for m,r in [(1,1),(1,2),(2,1)]:
            C=[[tuple(rng.randrange(4) for _ in range(e)) for _ in range(r)] for _ in range(m)]
            D=b-1+e*b*((b&-b).bit_length()-1)
            for j in (1,2,3):
                direct=e*b*m*4**j<=100
                x=cost(2,3,0,e,0,C,j,direct)[1]
                y=cost(2,3,0,e*b,0,extend(C,b),j,direct)[1]
                gain=(x-y)*e*b*2**j
                assert 0<=gain<=Q(m*j*2**j*D,4)
                if b%2:
                    assert gain<=sum(bound(j,Q(k,b),r,m) for k in range(1,b))
                    if m<=r:assert gain<=r*2**(j-1)*D
    print('Tower comparison passed for relative index',b,flush=True)
