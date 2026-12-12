from flint import fmpq as Q
from math import isqrt
# Recursive quadratic tower. Scalars at level zero.
rad=[]
def split(x,n):
    if isinstance(x,tuple) and len(x)==3 and x[2]==n:return x[:2]
    return x,Q(0)
def level(x):return x[2] if isinstance(x,tuple) else 0
def pack(a,b,n):return (a,b,n) if b else a
def neg(x):
    if not level(x):return -x
    a,b,n=x
    return neg(a),neg(b),n
def add(x,y):
    if not x:return y
    if not y:return x
    n=max(level(x),level(y))
    if not n:return x+y
    a,b=split(x,n);c,d=split(y,n)
    return pack(add(a,c),add(b,d),n)
def mul(x,y):
    if not x or not y:return Q(0)
    n=max(level(x),level(y))
    if not n:return x*y
    a,b=split(x,n);c,d=split(y,n)
    return pack(add(mul(a,c),mul(rad[n-1],mul(b,d))),add(mul(a,d),mul(b,c)),n)
def inv(x):
    if not level(x):return 1/Q(x)
    a,b,n=x
    norm=add(mul(a,a),neg(mul(rad[n-1],mul(b,b))))
    t=inv(norm)
    return pack(mul(a,t),neg(mul(b,t)),n)
def root(x,n):
    if not x:return Q(0)
    if not n:
        if x<0:return None
        a,b=isqrt(x.p),isqrt(x.q)
        if a*a==x.p and b*b==x.q:return Q(a,b)
        return None
    a,b=split(x,n);d=rad[n-1]
    if not b:
        y=root(a,n-1)
        if y is not None:return y
        z=root(mul(a,inv(d)),n-1)
        if z is not None:return pack(Q(0),z,n)
        return None
    norm=add(mul(a,a),neg(mul(d,mul(b,b))))
    h=root(norm,n-1)
    if h is None:return None
    for t in (h,neg(h)):
        y=root(mul(Q(1,2),add(a,t)),n-1)
        if y is not None:return pack(y,mul(b,inv(add(y,y))),n)
    return None
class K:
    def __init__(self,x):self.x=x.x if isinstance(x,K) else x if isinstance(x,tuple) else Q(x)
    def __add__(self,y):return K(add(self.x,K(y).x))
    __radd__=__add__
    def __neg__(self):return K(neg(self.x))
    def __sub__(self,y):return self+-K(y)
    def __rsub__(self,y):return K(y)+-self
    def __mul__(self,y):return K(mul(self.x,K(y).x))
    __rmul__=__mul__
    def __truediv__(self,y):return self*K(inv(K(y).x))
    def __rtruediv__(self,y):return K(y)/self
    def __pow__(self,n):
        if n<0:return (1/self)**(-n)
        if n==0:return K(1)
        if n==1:return self
        t=self**(n//2)
        return t*t*(self if n%2 else 1)
    def __eq__(self,y):return self.x==K(y).x
    def __repr__(self):return str(self.x)
    def sqrt(self,n=None):
        y=root(self.x,len(rad) if n is None else n)
        if y is None:return None
        z=K(y);assert z*z==self
        return z
    def eval(self,vals,scalar):
        def rec(x):
            if not level(x):return scalar(x)
            a,b,n=x
            return rec(a)+rec(b)*vals[n-1]
        return rec(self.x)
def adjoin(x):
    rad.append(K(x).x)
    return K((Q(0),Q(1),len(rad)))
i=adjoin(-1);R=adjoin(1290);S=adjoin(25585)
r=4*R/215;s=S/215;two=adjoin(2);a=adjoin(r);c=adjoin(1+s);d=adjoin(s)
