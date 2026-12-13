"""Run with SymPy from the project root. Reuse the rational AHE14 test."""
from pathlib import Path
from classify import classify
"""Run with Python 3 and SymPy. All enclosures use rational endpoints."""
from fractions import Fraction as Q
from math import comb, isqrt
from sympy import Rational, Poly, cancel, diff, symbols

x = symbols("x")

def coefficients(poly):
    return tuple(Q(v) for v in reversed(Poly(poly, x).all_coeffs()))

def ratio(expr):
    a, b = cancel(expr).as_numer_denom()
    return coefficients(a), coefficients(b)

def bounds(c, l, h):
    # Coefficients after x=l+(h-l)u, 0<=u<=1.
    shifted = [sum(c[i]*comb(i,j)*l**(i-j) for i in range(j,len(c)))*(h-l)**j
               for j in range(len(c))]
    return shifted[0]+sum(min(t,0) for t in shifted[1:]), shifted[0]+sum(max(t,0) for t in shifted[1:])

def positive_possible(c,l,h):
    # Substitute x=(l+h*u)/(1+u) for u>0. Clear the positive denominator.
    n=len(c)-1
    return any(sum(c[i]*comb(i,j)*l**(i-j)*h**j*comb(n-i,k-j)
                   for i in range(n+1) for j in range(min(i,k)+1))>0 for k in range(n+1))

def interval(pair,l,h):
    (a,b),(c,d)=(bounds(p,l,h) for p in pair)
    if c<=0<=d:
        return None
    v=(a/c,b/c,a/d,b/d)
    return min(v),max(v)

def sqrt_bound(t,upper):
    m=10**16
    return Q(isqrt(int(t*m*m))+int(upper),m)

def agm_bound(t,upper):
    a,b=Q(1),sqrt_bound(t,upper)
    for _ in range(4):
        a,b=(a+b)/2,sqrt_bound(a*b,upper)
    return max(a,b) if upper else min(a,b)

def w_bounds(a,b):
    return (agm_bound(a,False)*agm_bound(1-b,False)/Q('3.141593'),
            agm_bound(b,True)*agm_bound(1-a,True)/Q('3.141592'))

def g_bound(t,upper):
    # g=1-E/K, with both series normalized by pi/2.
    n=24
    s=[Q(comb(2*i,i)**2,16**i)*t**i for i in range(1,n)]
    tail=t**n/(1-t) if upper else 0
    return 1-(1-sum(v/(2*i+1) for i,v in enumerate(s))-tail)/(1+sum(s)+tail)

def excludes(box,values,tests):
    l,h=box
    if any(not positive_possible(c,l,h) for c in tests):
        return True
    t,p,y=[interval(v,l,h) for v in values]
    if None in (t,p,y) or not 0<t[0]<=t[1]<1:
        return False
    a,b=t
    if a+b>1:
        a,b=1-b,1-a
        p=1-p[1],1-p[0]
    w,v=w_bounds(a,b)
    return (y[1]<w*w or v*v<y[0] or
            p[1]<w+g_bound(a,False) or p[0]>v+g_bound(b,True))

def certify(t,p):
    y=cancel(2*t*(1-t)*diff(p,x)/diff(t,x)-t*(1-t)-(p-t)**2)
    values=list(map(ratio,(t,p,y)))
    tests=[]
    for e in [t,1-t,t*(1-t),p,1-p,p*(1-p),y,y*(1-y/p**2),y*(1-y/(1-p)**2),y/(p-t)**2-1]:
        a,b=cancel(e).as_numer_denom()
        tests.append(coefficients(a*b))
    for e in [t,p]:
        a,b=cancel(e).as_numer_denom()
        tests.insert(0,coefficients(a*(b-a)))
    # Chart endpoints and subdivisions are rational, so no target is lost.
    cuts=[Q(0),Q(1,4),Q(1,3),Q(1,2),Q(2,3),Q(1)]
    todo=list(zip(cuts,cuts[1:]))
    while todo:
        l,h=todo.pop()
        if not excludes((l,h),values,tests):
            if h-l<Q(1,2**42):
                raise ValueError(t,p,l,h)
            m=(l+h)/2
            todo.extend([(l,m),(m,h)])

# At t=p=1/2 the value identity holds by symmetry, and the interval
# 0 <= Y <= 1/4 contains w^2. A valid enclosure must keep this box.
half = ratio(Rational(1,2))
if excludes((Q(0),Q(1)), [half,half,ratio(x/4)], [coefficients(x*(1-x))]):
    raise ValueError("lost the symmetric control")

for number,(A,B,U) in enumerate(classify(),1):
    D=A+B
    print('case',number,flush=True)
    for t,p in [(A/D,U/D),(D/A,U/A),(-A/B,(U-A)/B)]:
        for u in [x,-x,1/x,-1/x]:
            certify(cancel(t.subs(x,u)),cancel(p.subs(x,u)))
print('Every real chart excludes transcendental double contact.')
