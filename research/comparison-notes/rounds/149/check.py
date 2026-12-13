"""Exact deformations with and without the finite collision equations."""
from sympy import symbols, diff, cancel, expand, rem, Poly

x,s = symbols('x s')

def bracket(a,r,c):
    d = a+r
    u,v = diff(a,s),diff(r,s)
    j = diff(a,x)*v-diff(r,x)*u
    w = diff(a,x)*r-a*diff(r,x)
    n = (d-c)*a*v+c*r*u
    return j,w,n

def compatible(a,r,c):
    d = a+r
    return all(rem(z*diff(g,x),g,x)==0
               for z,g in [(c,a),(d-c,r),(c,d)])

# Reparametrize the cubic by a moving monic polynomial.
for k in [2,3,4]:
    y=x**k+s
    a,r=y**3,(1-y)**3
    d=expand(a+r)
    c=d*y
    assert compatible(a,r,c)
    j,w,n=bracket(a,r,c)
    assert diff(a,s)!=0 and expand(j)==expand(n)==0
    t,z=a/d,c/d
    assert cancel(diff(t,x)*diff(z,s)-diff(t,s)*diff(z,x))==0
    assert cancel(t-z**3/(z**3+(1-z)**3))==0
    assert not compatible(a,r,c+1)

# A changing scale at the exceptional point can give nonzero constant J/W.
a,r=s*x**3,s*(1-x)**3
c=(a+r)*x
j,w,n=bracket(a,r,c)
assert compatible(a,r,c)
assert cancel(j/w-1/s)==0
assert cancel(n/(a*r*(a+r))-1/s)==0

# A moving quadratic term with fixed leading coefficients. Matching at
# zeros of A and D alone does not imply the equation for the other gap.
a=x**3
d=3*x**2+s*x+1
r=d-a
c=d*x
assert rem(c*diff(a,x),a,x)==rem(c*diff(d,x),d,x)==0
assert not compatible(a,r,c)
j,w,n=bracket(a,r,c)
assert expand(j)!=0 and expand(a*r*d*j-w*n)!=0
print("Reparametrizations, scale dependence and missing collision equation checked.")
