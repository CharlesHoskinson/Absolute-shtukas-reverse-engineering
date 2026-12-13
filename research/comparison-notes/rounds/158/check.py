"""Correct vertex changes and enclose the inequalities with Arb."""
from flint import arb, acb, ctx
from functools import cache
from itertools import permutations
import sympy as s

t,z=s.symbols("t z")
def pair(a,b,c):
    return ((b-a)/(c-a),(z-a)/(c-a))

models = [(t,z),(t/(t-1),(z-t)/(1-t)),(1/t,z/t)]
assert all(any(s.cancel(T-P)==s.cancel(Z-Q)==0
               for A,B in models for P,Q in [(A,B),(1-A,1-B)])
           for T,Z in [pair(*order) for order in permutations((s.Integer(0),t,s.Integer(1)))])
assert s.cancel(z/t-1/z)!=0
print("All vertex changes verified with a common affine frame.")

ctx.prec=160
@cache
def endpoint(n,k):
    x=arb(n)/2**k
    K=acb(x).elliptic_k().real
    Kc=acb(1-x).elliptic_k().real
    f=1-acb(x).elliptic_e().real/K+arb.pi()/(4*K*Kc)
    return x,f,K,Kc

def cover(n,k):
    assert k<40, (n,k)
    x,f,K,Kc=(a.union(b) for a,b in zip(endpoint(n,k),endpoint(n+1,k)))
    D=x*(1-x)
    u=f-x
    W=(arb.pi()/(4*K*Kc))**2
    B=f*(1-f)
    if D>0 and B>W and ((n+1)*32<=2**k or f<x.sqrt()):
        U=(D+u*u)/(B-W)
        if U<arb(7)/5:
            r2=u*u/D
            Q=(1+3*r2/4).sqrt()
            if Q>arb(1)/2:
                degree=2*U*Q/(Q-arb(1)/2)
                if not (degree-3).contains(0):
                    return
                y=(r2/2+Q)/(1+r2)
                shape=(1+4*y*y*y-3*y)/2
                if not (shape-x).contains(0) and not (shape+x-1).contains(0):
                    return
    cover(2*n,k+1)
    cover(2*n+1,k+1)

assert endpoint(1,7)[1]<arb(18)/100
for n in range(1,64):
    cover(n,7)
print("Slope bound, cyclic comparison and cubic tangency exclusion certified.")
