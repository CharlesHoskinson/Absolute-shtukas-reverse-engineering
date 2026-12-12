from math import gcd
from fractions import Fraction
from itertools import combinations
def mul(x,y):
    a,b=x
    c,d=y
    return a*c-5*b*d,a*d+b*c
def norm(x):
    return x[0]**2+5*x[1]**2
def ideal(*gens):
    return list(gens)+[mul(x,(0,1)) for x in gens]
def idx(gens):
    return gcd(*(a*d-b*c for (a,b),(c,d) in combinations(gens,2)))
def prod(A,B):
    return sorted({mul(x,y) for x in A for y in B})
b=(1,1)
G=ideal((2,0),b)
assert idx(G)==2 and idx(prod(G,G))==4
assert all(a%2==0 and b0%2==0 for a,b0 in prod(G,G))
assert all(norm((x,y))!=2 for x in range(-2,3) for y in range(-2,3))
ns=[n for n in range(1,301) if gcd(n,30)==1 and all(n%(j*j) for j in range(2,18))]
for n in ns:
    a=(4*n**3,0)
    assert idx(ideal(a,b))==2
    X=[(n*a0,n*b0) for a0,b0 in G]
    A=prod(G,prod(X,prod(X,X)))
    assert idx(A)==norm(a)==idx(A+ideal(a))
    assert Fraction(a[0],(2*n)**3)==Fraction(1,2)
    assert norm((2*n,0))==2*idx(X)
for n,m in combinations(ns,2):
    D=4*(n**3-m**3)
    assert 2*D%(2*n-2*m)==0
    det=mul((D,0),b)
    assert norm(det)%4==0
print(len(ns),'nonprincipal triples,',len(ns)*(len(ns)-1)//2,'fractional-coefficient collisions')
