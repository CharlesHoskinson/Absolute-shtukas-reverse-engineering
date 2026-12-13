"""Degree two quotient action, ordered differences and a degree one boundary case."""
from itertools import product
from sympy import Poly, expand, symbols

A, B, C, D, X = symbols('A B C D X')
y = A, B, C, D
o = (0,)*4
def mul(g, h):
    a,b,c = g
    u,v,w = h
    return a+u, b+v, expand(c+w+a*v)

def pair(p):
    q = Poly(p, X)
    return q.nth(0), q.nth(1)

def project(g):
    (a,_),(_,b),(c,d) = map(pair,g)
    return a,pair(g[1])[0],c,expand(d-a*b)

def act(g,z):
    u,v,w,t = z
    return project(mul(g,(u,v,w+t*X)))

def weight(p):
    return max(i+j+2*k+2*l for i,j,k,l in Poly(p,*y).monoms())

def pull(p,z):
    return expand(p.xreplace(dict(zip(y,z))))

def update(p,g):
    d = expand(pull(p,act(g,y))-p)
    if d != 0:
        assert weight(d) < weight(p)
    return d if pull(d,o) != 0 else p

for i,j in product(range(-1,2),repeat=2):
    g = (i+X*j+X**8,j+2*X,i*j+X+X**5)
    h = (1-X,2+X**6,-X**3)
    assert act(mul(g,h),y) == act(g,act(h,y))
    for p in (A,B,A*B,A**2,B**2,C,D):
        update(p,g)

# The two ordered differences of C are 1+B and then 1.
g,h = (1,0,1),(0,1,0)
x = (0,-1,0,0)
assert update(C,g) == 1+B and update(update(C,g),h) == 1
assert all(pull(C,act(t,x)) == 0 for t in (g,h,mul(h,g)))
assert pull(C,act(mul(g,h),x)) == 1
assert pull(C,act(mul(mul(g,h),(0,0,-1)),x)) == 0

# Nonconstant offset b=1+X^2 removes the constant from a=2+X.
a, b = 2+X, 1+X**2
assert pair(a-2*b)[0] == 0
assert all(pair(a-c*X)[0] == 2 for c in range(-5,6))

# In step one the action is addition. List entries are (constant, linear).
def missed(L,t):
    a,b = t
    return sum((c+a,d+b) not in L for c,d in L)
for m in (25,32,48):
    start = {(0,0)}
    middle = {(0,j) for j in range(m)}
    end = set(product(range(2),range(24*m)))
    assert all(c == 0 for c,_ in middle)
    assert missed(middle,(0,1)) == 1
    assert missed(middle,(1,0)) == m
    assert all(missed(end,t)*24 <= len(end) for t in middle)
    assert len(start)*8 < 3*m
print('Verified action, weight drop, ordered differences, skipped factors and pure-variable offset counterexample.')
