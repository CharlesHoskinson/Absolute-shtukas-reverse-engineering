"""A second interval replay on two real half-lines, with exact polynomial transforms."""
from fractions import Fraction as Q
from math import comb,isqrt
from sympy import Poly,cancel,diff
from classify import x,classify

def coefficients(expr):
    a,b=cancel(expr).as_numer_denom()
    p,q=Poly(a,x),Poly(b,x)
    n=max(p.degree(),q.degree())
    assert all(v.is_Integer for t in (p,q) for v in t.all_coeffs())
    return tuple(tuple(int(t.nth(i)) for i in range(n+1)) for t in (p,q))

def mobius(c,s,L,D):
    # x=s*(L+(L+1)*v)/(D-L+(D-L-1)*v) for v>0.
    a,b=s*L,s*(L+1)
    u,w=D-L,D-L-1
    z=[c[-1]]
    for j in range(1,len(c)):
        z=[a*i+b*k+c[-1-j]*comb(j,r)*u**(j-r)*w**r
           for r,(i,k) in enumerate(zip(z+[0],[0]+z))]
    return z

def enclosure(pair,s,L,D):
    a,b=(mobius(c,s,L,D) for c in pair)
    if max(b)<=0:
        a,b=[-i for i in a],[-i for i in b]
    if min(b)<0 or max(b)==0:return None
    if any(i and not j for i,j in zip(a,b)):return None
    v=[Q(i,j) for i,j in zip(a,b) if j]
    return min(v),max(v)

def possible(pair,s,L,D):
    a,b=(mobius(c,s,L,D) for c in pair)
    return (max(a)>0 and max(b)>0) or (min(a)<0 and min(b)<0)

def sqrt(v,upper):
    M=10**28
    return Q(isqrt(v.numerator*M*M//v.denominator)+int(upper),M)

def legendre(t,upper):
    # Direct AGM series for g=1-E/K and both means, with directed rounding.
    a,b=Q(1),sqrt(1-t,upper)
    for _ in range(7):
        a,b=(a+b)/2,sqrt(a*b,upper)
    return max(a,b) if upper else min(a,b)

def g(t,upper):
    a=A=Q(1)
    b,B=sqrt(1-t,False),sqrt(1-t,True)
    total=t/2
    for i in range(7):
        gap=(A-b if upper else max(0,a-B))
        total+=(1<<i)*gap**2/4
        a,A,b,B=(a+b)/2,(A+B)/2,sqrt(a*b,False),sqrt(A*B,True)
    return total+(64*(A-b)**2 if upper else 0)

def exclude(values,tests,s,L,D):
    if any(not possible(f,s,L,D) for f in tests):return True
    t,p,y=[enclosure(f,s,L,D) for f in values]
    if t is None or p is None or y is None or not 0<t[0]<=t[1]<1:return False
    a,b=t
    lo=legendre(a,False)*legendre(1-b,False)/Q('3.141593')
    hi=legendre(b,True)*legendre(1-a,True)/Q('3.141592')
    return y[1]<lo**2 or y[0]>hi**2 or p[1]<g(a,False)+lo or p[0]>g(b,True)+hi

def certify(t,p):
    t,p=cancel(t),cancel(p)
    y=cancel(2*t*(1-t)*diff(p,x)/diff(t,x)-t*(1-t)-(p-t)**2)
    assert p!=t
    values=[coefficients(f) for f in (t,p,y)]
    tests=[coefficients(f) for f in (t,1-t,p,1-p,y,p**2/y-1,(1-p)**2/y-1,y/(p-t)**2-1)]
    for v in (t,p):
        a,b=v.as_numer_denom()
        tests.insert(0,coefficients(a*(b-a)))
    todo=[(s,0,1) for s in (-1,1)]
    while todo:
        s,L,D=todo.pop()
        if not exclude(values,tests,s,L,D):
            if D>2**50:raise ValueError(t,p,s,L,D)
            todo.extend([(s,2*L,2*D),(s,2*L+1,2*D)])

if __name__=='__main__':
    for i,(A,B,U) in enumerate(classify(),1):
        print('case',i,flush=True)
        for t,p in ((A/(A+B),U/(A+B)),((A+B)/A,U/A),(-A/B,(U-A)/B)):
            certify(t,p)
    print('Half-line replay excluded every transcendental tangency.')
