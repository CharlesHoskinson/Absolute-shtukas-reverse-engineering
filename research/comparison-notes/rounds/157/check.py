"""Exclude Chebyshev tangencies by enclosing the stationary degree and phase."""
from flint import arb, acb, ctx
from functools import lru_cache

ctx.prec = 320
LIMIT = 2**64
GRID = 2**230

def floors(n, m, a, b):
    """Sum floor((a*i+b)/m) for 0 <= i < n, m positive."""
    total = 0
    while True:
        q,a = divmod(a,m)
        r,b = divmod(b,m)
        total += q*(n*(n-1)//2) + r*n
        n,b = divmod(a*n+b,m)
        if not n:
            return total
        m,a = a,m

def down(x):
    assert x.is_finite(), x
    return int(x.lower().floor().unique_fmpz())

def up(x):
    return -down(-x)

def strip(l,r,theta,tau):
    # Outward rounding. The lower boundary is closed, hence subtract one.
    a,b = down(theta*GRID),up(theta*GRID)
    c,d = down(tau*GRID),up(tau*GRID)
    n = r-l+1
    return floors(n,GRID,b,b*l-c)-floors(n,GRID,a,a*l-d-1)

@lru_cache(maxsize=4096)
def endpoint(n,k):
    t = arb(n)/2**k
    K = acb(t).elliptic_k().real
    w = arb.pi()/(4*K*acb(1-t).elliptic_k().real)
    f = 1-acb(t).elliptic_e().real/K+w
    g = (t*(1-t)+(f-t)*(f-t)+w*w)/(f*(1-f))-1
    H = ((1-t)/t).sqrt()*f/(1-f)
    return t,f,g,H,2*t.sqrt().asin()/arb.pi()

def cover(i,k,b):
    assert k<145, (i,k,b)
    left,right = endpoint(i,k),endpoint(i+1,k)
    t,f,g,_,tau = (a.union(c) for a,c in zip(left,right))
    if g < 0:
        return
    D = t*(1-t)
    H = ((1-t)/t).sqrt()*f/(1-f)
    Q = (1+H*H-b*b).sqrt()
    recip = (1+b*H/Q)/(1+H*H)
    if recip>0 and H>0 and D>0:
        inv = H*g*recip/(2*D.sqrt())
        if inv < arb(1)/LIMIT or inv > arb(1)/3:
            return
        l = max(3,up((1/inv.upper()).lower())) if inv.upper()>0 else 3
        r = min(LIMIT,down((1/inv.lower()).upper())) if inv.lower()>0 else LIMIT
        if l>r:
            return
        h = left[3]
        angle = 2*((h+(1+h*h-b*b).sqrt())/(1+b)).atan()/arb.pi()
        deriv = inv/(D.sqrt()*arb.pi())
        theta = angle + deriv*arb(0).union(arb(1)/2**k)
        assert theta.is_finite(),(i,k,b,angle,deriv,D,inv,recip,H,g)
        count = strip(l,r,theta,tau)
        assert count >= 0
        if not count:
            return
    cover(2*i,k+1,b)
    cover(2*i+1,k+1,b)

if __name__ == '__main__':
    for m in range(1,10):
        for a in range(-5,12):
            for b in range(-3,4):
                assert floors(23,m,a,b)==sum((a*i+b)//m for i in range(23))
    assert strip(3,5,arb(1)/2,arb(1)/2)==2
    assert strip(3,5,arb(1)/2,arb(1)/4)==0
    assert endpoint(1,4)[2]<0
    marks = [arb(0),arb(1)] + [s*arb(k).sqrt()/2 for k in (1,2,3) for s in (-1,1)]
    for b in marks:
        for i in range(1,15):
            cover(i,4,b)
    print('No interior stationary crossing for marks with rational square and degrees 3 through 2^64.')
