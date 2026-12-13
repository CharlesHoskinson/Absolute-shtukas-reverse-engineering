"""Arb cover for the Chebyshev exterior crossing. Run with python-flint."""
from flint import arb, acb, ctx
from functools import cache
ctx.prec = 160

@cache
def endpoint(n,level):
    x = arb(n)/(10*2**level)
    h = x.tanh()
    q = h*h
    k = acb(q).elliptic_k().real
    kc = acb(1-q).elliptic_k().real
    p = 1-acb(q).elliptic_e().real/k+arb.pi()/(4*k*kc)
    return h,q,k,kc,p

def cover(i,j,level):
    assert level < 30
    a,b = (arb(n)/(10*2**level) for n in (i,j))
    # h, q, K(q) and f(q) increase. The complementary integral decreases.
    h,q,k,kc,p = (l.union(r) for l,r in zip(endpoint(i,level),endpoint(j,level)))
    x = a.union(b)
    W = (arb.pi()/(4*k*kc))**2
    C = h/p
    slope = ((p-q)*(1-p)-W)/(p*p)
    if C > h and (slope > 0 or C+x*slope > 1):
        return
    cover(2*i,i+j,level+1)
    cover(i+j,2*j,level+1)

cover(1,50,0)
print('Certified C > tanh(x) and either positive derivative or C + x C′ > 1 on [1/10,5].')
