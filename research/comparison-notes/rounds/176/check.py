"""Exact rational tests of finite, real and normal terms. Requires SymPy."""
from itertools import product,combinations
from math import gcd,prod
from random import Random
from sympy import Matrix, Rational as Q, eye

rng=Random(176)
pairs=list(combinations(range(4),2))
def minors(r):
    return [abs(Matrix([r[i],r[j]]).det()) for i,j in pairs]

def tensor(v,U):
    return [Matrix.hstack(x*W,y*W) for (x,y),W in zip(v,U)]

def control(l,h,u,A,B,C):
    m=A*B*C
    assert u%(A*C)==(l-u)%(A*B)==(h-u)%(B*C)==0
    v=[(B,-u//(A*C)),(C,(l-u)//(A*B)),(A,(h-u)//(B*C)),(0,1)]
    assert minors(v)==[l//A,h//C,B,(h-l)//B,C,A]
    rows=[Matrix([[y,-x]]) for x,y in v]
    assert Matrix.vstack(*tensor(v,rows)).det()==0
    rows[3]=Matrix([[0,1]])
    D=abs(Matrix.vstack(*tensor(v,rows)).det())
    assert D==l*(h-l)*h//m
    assert prod(gcd(x,y) for x,y in zip(minors(v),minors(v[:3]+[(1,0)])))==D
    return v

def basis(d,r):
    U=eye(d)
    for _ in range(3*d):
        i,j=rng.sample(range(d),2)
        U[i,:]+=rng.choice((-2,-1,1,2))*U[j,:]
    return U[:r,:]

def index(X):
    # index of the image in the row target, by maximal minors
    g=0
    for J in combinations(range(X.cols),X.rows):
        g=gcd(g,X[:,J].det())
        if g==1:break
    return g

def trial(d,r,l,h,u,A,B,C,v):
    m=A*B*C
    U=[basis(d,k) for k in r]
    X=tensor(v,U)
    I=abs(Matrix.vstack(*X).det())
    if I==0:return False
    G=1
    for (i,j),n in zip(pairs,minors(v)):
        if n!=1:G*=index(Matrix.vstack(X[i],X[j]))
    assert G and I%G==0
    t=Q(l,h)
    b=[(1,0),(1,t),(1,1),(0,1)]
    K=prod((W*W.T).det() for W in U)
    V2=Matrix.vstack(*tensor(b,U)).det()**2/K
    x=[r[i]+r[1]-d for i in (0,2)]
    assert V2<=t**(2*max(x[0],0))*(1-t)**(2*max(x[1],0))
    s=[B,C,A,Q(m,h)]
    assert I**2==V2*K*Q(h,m)**(2*d)*prod(y**(2*k) for y,k in zip(s,r))
    R=[t/2,min(t,1-t)/2,(1-t)/2,Q(1,2)]
    normal=[y*z*z*Q(h,m) for y,z in zip(R,s)]
    exp=[k*(d-k) for k in r]
    # Exponentiate both discriminant formulas by 2d to keep everything rational.
    real=prod(n**(2*r[i]*r[j]) for (i,j),n in zip(pairs,minors(b)))/prod(y**k for y,k in zip(R,exp))
    assert real>=V2**d
    lhs=K**d*prod(n**(2*r[i]*r[j]) for (i,j),n in zip(pairs,minors(v)))/prod(y**k for y,k in zip(normal,exp))
    assert lhs==I**(2*d)*real/V2**d
    return True

cases=[(21632,21875,18200,104,3,35),(73,15625,1825,73,24,5),(1,81,21,1,20,3)]
vs=[control(*case) for case in cases]
for d in (2,3,4):
    for r in product(range(d+1),repeat=4):
        if sum(r)!=2*d:continue
        i=rng.randrange(len(cases))
        assert any(trial(d,r,*cases[i],vs[i]) for _ in range(10)),r
print('All rank patterns through dimension four checked with exact rational determinants.')
for d in range(1,16):
    for i,j,k in product(range(d+1),repeat=3):
        n=2*d-i-j-k
        if not 0<=n<=d:continue
        x,y=i+j-d,j+k-d
        m=[max(x,0),min(i,d-j,d-n,k),max(-y,0),max(y,0),min(j,d-i,d-k,n),max(-x,0)]
        assert [sum(v for pair,v in zip(pairs,m) if u in pair) for u in range(4)]==[i,j,k,n]
print('Sharpness construction checked through dimension fifteen.')
