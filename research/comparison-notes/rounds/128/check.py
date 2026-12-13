"""Check the last-column argument in formal polynomial coordinates."""
from itertools import combinations_with_replacement, product
from math import comb, prod
from sympy import eye, zeros, symbols, expand, Poly, Matrix

def word(i, xs):
    if len(xs)==1:
        return [(i,xs[0])]
    a,b=[(i,xs[0])],word(i+1,xs[1:])
    return a+b+[(i,-xs[0])]+[(j,-x) for j,x in reversed(b)]

for u,s in [(2,2),(3,3),(2,4)]:
    X=symbols('x:'+str(u))
    cols=[]
    for target in combinations_with_replacement(X,s):
        F=eye(s+1)
        tot=0
        for i,a in word(0,target):
            E=zeros(s+1)
            E[i,i+1]=1
            if i==s-1:
                C=F*E*F.inv()
                assert C==F[:,s-1]*eye(s+1)[s,:]
                tot+=a*C[0,s]
                cols.append(Poly(C[0,s],*X))
            F=F*(eye(s+1)+a*E)
        assert expand(tot)==prod(target)==expand(F[0,s])
    rows=[prod(m) for m in combinations_with_replacement(X,s-1)]
    b=Matrix([[p.coeff_monomial(m) for m in rows] for p in cols]).rank()
    assert u*b>=comb(u+s-1,s)
    print("u,s,visible rank",u,s,b)
for counts in product(range(4),repeat=6):
    missed=sum(counts)-sum(map(min,counts,counts[1:]))
    assert missed>=max(counts)
    if len(set(counts))==1:
        assert missed==counts[0]
# The strict probability threshold matters for a binary coefficient.
assert sum(a==b for a,b in product(range(2),repeat=2))==2
print("Repeated list entries and binary hyperplane checked")
