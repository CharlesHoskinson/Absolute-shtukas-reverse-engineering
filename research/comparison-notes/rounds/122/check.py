"""Finite controls on the cubic excess identity and prime-order decomposition."""
from functools import cache
from math import gcd, prod
from sympy import factorint

@cache
def factors(n):
    assert n>0
    return {int(p):int(v) for p,v in factorint(n).items()}

def Q(n):
    return n//prod(factors(n))

def order(p,m):
    d=m
    for q in factors(m):
        while d%q==0 and pow(3,d//q,p)==1:
            d//=q
    return d

for n in range(4,29,4):
    D=3**n
    A,B,C=(D-1)//2,(D+1)//2,(D**2+3)//4
    assert A%8==0 and B%8==1 and C%2 and C%9==3
    L,R,H=B**3,A**3,D*C
    assert L+R==H and L-B*C==A*B and H-B*C==A*C
    assert (L-R-1)%4==0 and (L*R)%16==0
    assert gcd(L*L+L*R+R*R,(L*R*H)**2//256)==1
    assert gcd(A,B)==gcd(A*B,C)==1
    loss=Q(A)*Q(B)*Q(C)
    assert Q(3**(2*n)-1)*Q(3**(2*n-1)+1)==8*loss
    assert (8*loss)%Q(3**(n//4)-1)==0
    print(n,loss)

for m in range(1,61):
    value=3**m-1
    wild=ordinary=1
    for p,v in factors(value).items():
        if p==2:
            ordinary*=2**(v-1)
            continue
        d=order(p,m)
        assert (p-1)%d==0
        depth=1
        while pow(3,p-1,p**(depth+1))==1:depth+=1
        assert v==depth+factors(m).get(p,0)
        wild*=p**(depth-1)
        ordinary*=p**factors(m).get(p,0)
    assert Q(value)==wild*ordinary and 2*m%ordinary==0
    if m==5:assert wild==11 and ordinary==1
print('The base-three Wieferich factor at order five survives division by the exponent contribution.')
