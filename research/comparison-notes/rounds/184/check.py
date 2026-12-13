"""Small exact instances of the shifted basis, flag and evaluation tests."""
from fractions import Fraction as Q
from math import gcd
from sympy import Matrix, eye, zeros, kronecker_product as kron, symbols

def vp(x,p):
    if not x:
        return float('inf')
    a,b=x.numerator,x.denominator
    n=0
    while a%p==0:
        n+=1
        a//=p
    while b%p==0:
        n-=1
        b//=p
    return n

def shift_test(a,b,d):
    z=Q(-a,b)
    c=a+b
    def norm(x,p):
        if c%p==0:
            return d*min(vp(x[0],p)+vp(c,p),*(vp(y-x[0],p) for y in x[1:]))
        return min(d*vp(y,p)-i*vp(z,p) for i,y in enumerate(x))
    x=[Q(1)]*d
    V=[]
    for i in range(d):
        V.append(x)
        y=[x[-1]/z]+x[:-1]
        for p in (2,3,5,7,11,13):
            assert norm(y,p)==norm(x,p)-vp(z,p)
        x=y
    assert x==[1/z]*d
    assert Matrix(V).det()!=0
    if a*b>1 and min(a,b)>1:
        r=V[1]
        assert a*r[0]+b*r[1]==0 and (r[1]-r[0])/c==Q(1,a)
    if d==2:
        D=Matrix([[1,-1/z],[-1,1]])
        G=D*Matrix.diag(1,Q(a,b))*D.T
        assert G==Matrix.diag(Q(c,a),Q(c,b))

def flag_test(d):
    # S^d=-2. W is the graph of S in E tensor Q^2.
    S=zeros(d)
    S[0,-1]=-2
    for i in range(d-1):
        S[i+1,i]=1
    assert S**d==-2*eye(d)
    I=eye(d)
    W=Matrix.vstack(I,S)
    A=Matrix.diag(S,S)
    assert A*W==W*S
    # Each conjugate graph has rank one over each eigenline.
    X=symbols('X')
    v=Matrix([X**(d-1-i) for i in range(d)])
    assert all(y.expand()==0 for y in (S*v-X*v)[1:])
    assert (S*v-X*v)[0]==-X**d-2
    for r in range(1,d+1):
        # In E tensor E the diagonal shift coincidence subspace is proper.
        # A second commuting power imposes no new constraint.
        M=kron(I,S)-kron(S,I)
        assert M.col_join(kron(I,S**r)-kron(S**r,I)).rank()==d*d-d

def evaluation():
    # A rational local supremum can be strictly below the Gauss norm.
    # X^p Y - X Y^p vanishes on every pair mod p despite unit coefficients.
    for p in (2,3,5,7):
        assert all((x**p*y-x*y**p)%p==0 for x in range(p) for y in range(p))
    # Rank two, a=2,b=1. Real energy fraction u on the first axis.
    for n in (2,4,6,8):
        best=max((Q(i,40)*(1-Q(i,40)))**(n//2) for i in range(41))
        assert 3**n*best==Q(3,2)**n<3**n

for d in range(2,7):
    flag_test(d)
    for a in range(1,11):
        for b in range(1,11):
            if gcd(a,b)==1 and a*b!=1:
                shift_test(a,b,d)
evaluation()
print('Shift, cyclic graph, tensor coincidence, marked input and evaluation controls checked.')

def tensor_cost(d,n):
    # Directly evaluate mixed-coefficient forms on E^tensor n for z=-2.
    # Nonzero coefficients are +/-1, so only the finite factor at 2 remains.
    from itertools import product
    from random import Random
    rng=Random(184)
    D=eye(d)
    D[0,-1]=Q(1,2)
    for i in range(1,d):
        D[i,i-1]=-1
    K=D
    for _ in range(n-1):
        K=kron(K,D)
    sums=[sum(j) for j in product(range(d),repeat=n)]
    for _ in range(12):
        r=[rng.choice((-1,0,1)) for s in sums]
        r[0]=1
        finite_d=Q(2)**max(n-s for v,s in zip(r,sums) if v)
        row=Matrix([r])*K
        # Squared total norm >= 3^(2n/d), checked by integer root enclosures.
        terms=[Q(int(y.p),int(y.q))**(2*d)*2**(2*s)*finite_d**2/3**(2*n)
               for y,s in zip(row,sums)]
        if d==2:
            assert sum(Q(int(y.p),int(y.q))**2*2**s for y,s in zip(row,sums))*finite_d>=3**n
            continue
        scale=2**64
        def root(x):
            m=x.numerator*scale**d//x.denominator
            a,b=0,1<<((m.bit_length()+d-1)//d)
            while b-a>1:
                c=(a+b)//2
                if c**d<=m:a=c
                else:b=c
            return a
        assert sum(map(root,terms))>=scale

for d,n in ((2,3),(3,2),(3,3),(4,2)):
    tensor_cost(d,n)
print('Mixed tensor operator costs checked over rational inputs with exact lower enclosures.')
