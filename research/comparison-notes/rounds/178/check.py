"""Small exact tests, independent of the curve semistability and limiting arguments."""
from math import ceil, prod
from functools import cache
from sympy import Matrix, Rational as Q, binomial, eye

def indices(k,d):
    if d==1:yield (k,);return
    for i in range(k+1):
        for rest in indices(k-i,d-1):yield (i,)+rest

@cache
def power(A,k):
    d=len(A)
    ims=list(indices(k,d))
    def column(I):
        out={(0,)*d:1}
        for j,count in enumerate(I):
            for _ in range(count):
                nxt={}
                for v,c in out.items():
                    for i in range(d):
                        a=v[:i]+(v[i]+1,)+v[i+1:]
                        nxt[a]=nxt.get(a,0)+c*A[i][j]
                out=nxt
        return [out.get(a,0) for a in ims]
    return Matrix([column(i) for i in ims]).T

def test(k,d,alpha,beta,z,la):
    ims=list(indices(k,d));r=len(ims)
    delta=(alpha+beta)/d
    assert sum(i[0]*(i[0]-i[1]) for i in ims)==Q(r*k*(k+d),d*(d+1))
    cols=[]
    for col,i in enumerate(ims):
        theta=sum(j*n*delta for j,n in enumerate(i))
        cols.extend((col,j) for j in range(ceil(-theta),ceil(k*delta-theta)))
    rows=[]
    for point,gamma,first in [(1,alpha,[1]*d),(z,beta,la)]:
        A=eye(d);A[0,:]=Matrix([first])
        B=power(tuple(map(tuple,A.tolist())),k)
        for a,I in enumerate(ims):
            for l in range(ceil(gamma*I[0])):
                rows.append([B[a,b]*binomial(j,l)*Q(point)**(j-l) for b,j in cols])
        C=eye(d)
        for i in range(d):C[i,i]=2+i
        C[1,0]=5
        Ck=power(tuple(map(tuple,C.tolist())),k)
        for l in range(ceil(gamma*k)):
            keep=[a for a,I in enumerate(ims) if gamma*I[0]>l]
            omit=[a for a in range(r) if a not in keep]
            assert not any(Ck.extract(keep,omit))
            assert Ck.extract(keep,keep).det()==prod(prod((j+2)**ims[a][j] for j in range(d)) for a in keep)
    assert Matrix(rows).to_DM().rank()==len(cols)
for k in range(2,8):
    for d in (2,3):
        test(k,d,Q(1,3),Q(1,4),Q(9,8),[1,4,7][:d])
        test(k,d,Q(1,2),Q(1,2),Q(-2,3),[1,1,1][:d])

def vp(x,p):
    if x==0:return 1000
    n,m=map(int,x.as_numer_denom());v=0
    while n%p==0:v+=1;n//=p
    while m%p==0:v-=1;m//=p
    return v
for p in (2,3,5):
    z=Q(1+p**3)
    for j in range(-8,9):
        for n in range(9):
            for l in range(6):
                rem=binomial(j,l)*z**(j-l)-sum(binomial(j,h)*binomial(h,l)*(z-1)**(h-l) for h in range(l,n))
                assert vp(rem,p)>=3*(n-l)
print('Exact rank, jet filtration, symmetric moments and close-place Taylor bounds checked.')

# Distinct-column cost on shifted unit grids, with repeated fractional parts.
for k in range(1,21):
    d=3
    delta=Q(7,36)
    im=list(indices(k,d))
    r=len(im)
    grid=[]
    for I in im:
        shift=delta*(I[1]+2*I[2])
        grid.extend(shift+j for j in range(ceil(-shift),ceil(k*delta-shift)))
    for terms in [grid,[k*delta-g for g in grid]]:
        cost=0
        for n,x in enumerate(sorted(terms),start=1):
            cost+=x
            assert cost>=Q(n*n,2*r)-Q(n,2)
print('Distinct-column cost checked on both endpoints of shifted grids.')
