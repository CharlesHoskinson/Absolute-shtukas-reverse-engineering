"""Exact nested IR74b comparison in Q(i), including complex pivots."""
from fractions import Fraction as Q
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'brox/abf74834/computations/CP-IR74'))
from check_algebraic_sign import prime_powers,dyadic,coeff,character,positive_definite

zero=(Q(0),Q(0))
def add(x,y):return x[0]+y[0],x[1]+y[1]
def mul(x,y):return x[0]*y[0]-x[1]*y[1],x[1]*y[0]+x[0]*y[1]
def scale(a,x):return a*x[0],a*x[1]
def adj(x):return x[0],-x[1]
def sub(x,y):return add(x,scale(-1,y))

def table(N,order):
    nmax=2*N*N
    rows={n:scale(dyadic(p),coeff(n,p,order)) for n,p in prime_powers(nmax)}
    U,V=[zero],[zero]
    for n in range(1,nmax+1):
        w=rows.get(n,zero)
        U.append(add(U[-1],scale(n,w)))
        V.append(add(V[-1],scale(Q(1,n*n),w)))
    def B(r):
        if r<1:return adj(B(1/r))
        l=int(r*r/2)
        a=int(r*r)
        h=int(2*r*r)
        z=(Q(9,16)*(r+1/r)*int(order==1),Q(0))
        z=sub(z,scale(1/r**3,sub(U[a],U[l])))
        z=add(z,scale(r**3/8,sub(V[a],V[l])))
        z=sub(z,scale(r**3,sub(V[h],V[a])))
        return add(z,scale(1/(8*r**3),sub(U[h],U[a])))
    def direct(r):
        if r<1:return adj(direct(1/r))
        z=(Q(9,16)*(r+1/r)*int(order==1),Q(0))
        for n,p in prime_powers(nmax):
            if r*r/2<=n<=2*r*r:
                w=n/r**3-r**3/(8*n*n) if n<=r*r else r**3/(n*n)-n/(8*r**3)
                z=sub(z,scale(w*dyadic(p),character(n,order)))
        return z
    C=129+3*(0 if order==1 else 3)
    mat=[]
    for i in range(1,N+1):
        row=[]
        for j in range(1,N+1):
            z=B(Q(i,j))
            assert z==direct(Q(i,j))
            row.append(add(z,(Q(C*i),Q(0))) if i==j else z)
        mat.append(row)
    return mat

def pivots(mat):
    a=[r[:] for r in mat]
    n=len(a)
    assert all(a[i][j]==adj(a[j][i]) for i in range(n) for j in range(n))
    for k in range(n):
        d,t=a[k][k]
        assert not t
        yield d
        if d<=0:return
        for i in range(k+1,n):
            for j in range(k+1,n):
                a[i][j]=sub(a[i][j],scale(1/d,mul(a[i][k],a[k][j])))

for order in [1,4]:
    A=table(12,order)
    assert [row[:6] for row in A[:6]]==table(6,order)
    p=list(pivots(A))
    assert len(p)==12 and all(d>0 for d in p)
    if order==4:assert any(z[1] for z in A[0])
    positive_definite([[A[i%12][j%12][0] if i//12==j//12 else
                       (1 if i>=12 else -1)*A[i%12][j%12][1]
                       for j in range(24)] for i in range(24)])
    print('character order',order,'first pivots',*p[:3])
# Keep all previous minors unchanged. Force the final Schur complement
# to zero or below zero without using a floating eigenvalue.
for shift in [0,1]:
    M=[r[:] for r in A]
    M[-1][-1]=sub(M[-1][-1],(p[-1]+shift,Q(0)))
    assert list(pivots(M))==p[:-1]+[-shift]
print('Both singular and negative final pivots detected.')
