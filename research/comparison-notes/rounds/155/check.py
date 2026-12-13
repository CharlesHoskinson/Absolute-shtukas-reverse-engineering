"""Differentiate the two period slopes and check all vertex permutations."""
import sympy as s
from itertools import permutations

t,f,W,z = s.symbols('t f W z')
D,B,u,a = t*(1-t),f*(1-f),f-t,1-2*f
M = D+u**2+W

def dot(expr):
    return D*s.diff(expr,t)+M*s.diff(expr,f)/2+2*u*W*s.diff(expr,W)

J,P = M/(2*B),M/(2*f*(1-t))
odds = 2*B*u*(M+2*W)+a*(2*B*D-M**2)
power = 2*f*(D*a+u*(M+2*W)+t*M)-M**2
assert s.cancel(4*B**2*dot(J)-odds)==0
assert s.cancel(4*f**2*(1-t)*dot(P)-power)==0

# Decompose transformed odds into the signed ratio of two vertex differences.
models = [t/(1-t),-t,-(1-t)]
for x,y,w in permutations([0,t,1]):
    F = (y-x)/(w-y)
    assert sum(s.cancel(F-g)==0 for m in models for g in [m,1/m])==1
    for d in range(2,10):
        def lift(q):
            return s.cancel(q.subs(t,z))
        test = s.cancel(F-(-1)**(d+1)*lift(F)**d)
        target = next(m for m in models if s.cancel(F-m)==0 or s.cancel(F-1/m)==0)
        simple = s.cancel(target-(-1)**(d+1)*lift(target)**d)
        ratio = s.factor(test/simple)
        assert ratio==1 or s.cancel(ratio*target*(-1)**d*lift(target)**d)==1
print('Both derivative identities and all six signed vertex ratios checked.')
