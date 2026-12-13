"""Check the field and finite-group calculations for small exponents."""
from math import isqrt
from sympy import factorint

def least_trace(d,stop):
    # An algebraic integer of norm one has trace t and t^2-4=d*b^2.
    for t in range(3,stop+1):
        b,r=divmod(t*t-4,d)
        if not r and isqrt(b)**2==b:
            return t,isqrt(b)
    raise AssertionError(d)

def order(t,b,d,level):
    mod=3**level
    s=pow(2,-1,mod)
    a,c=t*s%mod,b*s%mod
    x,y=1,0
    for r in range(1,4*3**(level-1)+1):
        x,y=(a*x+d*c*y)%mod,(c*x+a*y)%mod
        if (x,y)==(1,0):
            return r
    raise AssertionError((t,d,level))

for m in range(1,13):
    x=3**m
    n=x*x-1
    d=y=rad=1
    for p,e in factorint(n).items():
        d*=p**(e%2)
        y*=p**(e//2)
        rad*=p
    assert n==d*y*y and d%3==2 and y<=n//rad<=y*y
    t,b=least_trace(d,2*x)
    if m==2:
        assert (d,t,b)==(5,3,1)
        assert t**3-3*t==2*x
    else:
        assert (t,b)==(2*x,2*y)
    for level in range(1,m+3):
        size=4*3**(level-1)
        if level<=4:
            mod=3**level
            assert sum((i*i-d*j*j-1)%mod==0 for i in range(mod)
                       for j in range(mod))==size
        actual=size//order(t,b,d,level)
        naive=size//order(2*x,2*y,d,level)
        assert naive==3**(min(level,m)-1)
        assert actual==(1 if m==2 else naive)
        if m==2 and level>=2:
            assert naive!=actual
    print(m,d,t,actual,naive)
