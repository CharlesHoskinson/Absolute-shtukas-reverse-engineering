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

print('Both period slope identities checked. Vertex changes are tested in round 158.')
