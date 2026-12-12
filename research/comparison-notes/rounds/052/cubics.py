"""Eliminate the normalization parameter and permute all three vertices."""
from sympy import symbols, diff, cancel, resultant, Poly, together
from itertools import permutations
from json import dumps
x,t,z=symbols('x t z')
A=x**3
forms=set()
for C in (3*x**2-3*x+1,27*(x-1)/4,27*(x-1)**2/4):
 B=C-A
 Z=cancel(-A*diff(B,x)/(diff(A,x)*B-A*diff(B,x)))
 F=Poly(resultant(A-t*C,together(Z-z).as_numer_denom()[0],x),t,z).primitive()[1]
 assert F.total_degree()==3 and F.is_irreducible
 assert cancel(F.as_expr().subs({t:A/C,z:Z}))==0
 for a,b,c in permutations((0,t,1)):
  G=Poly(sum(k*(b-a)**i*(z-a)**j*(c-a)**(3-i-j) for (i,j),k in F.terms()),t,z)
  s=1 if G.LC()>0 else -1
  forms.add(tuple((i,j,int(s*k)) for (i,j),k in G.terms()))
for g in sorted(forms):
 r=min(j for i,j,k in g if not i)
 assert sum(abs(k) for i,j,k in g)<128
 assert sum(abs(k) for i,j,k in g if not i and j>r)<=16
print(dumps(sorted(forms)))
