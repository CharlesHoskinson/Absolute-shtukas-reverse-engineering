"""Rational leading terms and finite norm replay. No Galois or geometric input inferred."""
from math import comb
from fractions import Fraction as Q
from itertools import product,combinations

def order(a):
    if isinstance(a,Q):return order(a.numerator)-order(a.denominator)
    if not a:return 999
    return 1+order(a//5) if a%5==0 else 0

def cross(x,y):
    return [x[i-2]*y[i-1]-x[i-1]*y[i-2] for i in range(3)]

def dot(x,y):
    return sum(a*b for a,b in zip(x,y))
for signs in product([1,-1],repeat=3):
    cols=[]
    for d,sign in zip((1,2,5),signs):
        t=3*5**d
        x=sign*16*t
        h=-252*t**2
        k=264*t**2-384*t**4
        v=Q(-23*x-215*k,2)
        a=Q(-x-k,2)
        cols.append([Q(8*d,5)*i for i in (h,v,x,a)])
    h,v,x,a=zip(*cols)
    w=cross(h,v)
    assert list(map(order,w))==[8,6,2]
    assert order(dot(w,x))==12 and order(dot(w,a))==11
    assert dot(w,a)*215==-96*dot(w,x)
    if signs==(1,1,1):
        assert int(dot(w,a)/5**11)%5==3
print('8 label choices, marked minors and determinants checked')
for s in range(2,625):
    for h in range(5):
        bound=h+s*Q(3,4)
        if h<=2 and s<=5:
            bound=h+s*(5-h-int(s==5)-Q(5,4))
        assert bound>Q(17,4)
print('3115 nonsingle orbit bounds checked')
N=250
def mul(a,b):
    out=[0]*N
    for i,x in enumerate(a):
        if x:
            for j,y in enumerate(b[:N-i]):
                out[i+j]+=x*y
    return [x%5 for x in out]
def inv(a):
    c=pow(a[0],-1,5)
    y=[c]
    for j in range(1,N):
        y.append(-c*sum(a[i]*y[j-i] for i in range(1,j+1))%5)
    return y
def power(a,k):
    z=[1]+[0]*(N-1)
    while k:
        if k%2:z=mul(z,a)
        a=mul(a,a)
        k//=2
    return z
def sparse(a):return {i:c for i,c in enumerate(a) if c}
u=inv([-sum(comb(i*125,j) for i in range(5))//5%5 for j in range(N)])
assert sparse(u)=={0:4,125:2}
for h in range(4):
    b=[1]+[0]*(N-1)
    for j in range(1,5**h+1):
        k=5**order(j)
        b=mul(b,[-comb(j,i+k)%5 for i in range(N)])
    assert sparse(mul(power(u,h+2),inv(power(b,5**(4-h)))))=={0:4,125:4}
z=[0]*N
for i in range(N):
    need=(int(i in (0,125))-(mul(u,z)[i-200] if i>=200 else 0))%5
    if i%5==0:z[i//5]=need
    elif need:
        assert i==248
        print('first non-fifth-power digit',375+i,'root terms',sparse(z))
        break
else:raise AssertionError
