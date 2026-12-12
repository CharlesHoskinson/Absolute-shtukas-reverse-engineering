"""Exact lattice tests for 5-adic levels and the paired denominators."""
from math import isqrt,gcd

def dot(a,b):return sum(x*y for x,y in zip(a,b))
def norm(a):return dot(a,a)
def det(a,b):return a[0]*b[1]-a[1]*b[0]
def rounddiv(a,b):return (2*a+b)//(2*b)
def reduce_basis(a,b):
    while True:
        if norm(b)<norm(a):a,b=b,a
        if 2*abs(dot(a,b))<=norm(a):return a,b
        z=rounddiv(dot(a,b),norm(a))
        b=tuple(y-z*x for x,y in zip(a,b))
def nearest_cell(a,b,t):
    i=rounddiv(det(t,b),det(a,b))
    j=rounddiv(det(a,t),det(a,b))
    return tuple(i*x+j*y for x,y in zip(a,b))

c=3
prev=None
good=[]
for k in range(1,101):
    M=5**k
    D=4*(M//5)
    if k>1:
        c,=[x for x in range(c,c+D,D//5) if pow(2,x,M)==3]
    a,b=reduce_basis((1,c),(0,D))
    assert abs(det(a,b))==D and norm(a)<=2*D and norm(a)<=norm(b)
    assert all(pow(3,x,M)==pow(2,y,M) for x,y in (a,b))
    if prev and det(prev,a):
        assert det(prev,a)%(D//5)==0 and 50*norm(a)>=D
        assert norm(b)<=51*D
        r=isqrt(D)
        n,m=nearest_cell(a,b,(10*r,50*r))
        assert m>=5 and n>0 and 3*n<m and pow(3,n,M)==pow(2,m,M)
        assert m*m<=4000*D
        good.append(k)
        if k<=12 or k>97: print('k',k,'n',n,'m',m,'D',D)
    prev=a
print('direction changes',len(good),'of 99')
assert good
for j in range(2,1001,2):
    A=1
    while (5*A)**4<=j:A*=5
    q=5**j
    B=A+24
    Q=(q//A)*B
    N=5*q*B*B
    assert (A==1 or gcd(B,30)==1) and q%8==Q%8==1 and gcd(q*Q,9)==1
    assert N==5*B*B*q==5*A*B*Q
print('paired denominators',500)
