"""Exact Pell arithmetic. The numerical search uses logs only to choose a sample."""
from math import gcd,isqrt,log,sqrt
from fractions import Fraction as F

def power(a,n,mod=None):
    h,r=1,0
    for i in bin(n)[2:]:
        h,r=h*h+2*r*r,2*h*r
        if i=='1':
            x,y=a
            h,r=h*x+2*r*y,h*y+r*x
        if mod:h,r=h%mod,r%mod
    return h,r

def coordinates(m,n,mod=None):
    x,y=power((3,2),m,mod)
    h,r=power((3,1),n,mod)
    return x*h+2*y*r,x*r+y*h

def choose(j):
    q=5**j
    p=next(x for x in range(isqrt(2*q*q)-1,0,-1) if (x-3*q)%7==0 and x%5)
    target=sqrt(2)*q/(sqrt(2)*q-p)
    a=2*log(3+2*sqrt(2))
    b=log((3+sqrt(2))/(3-sqrt(2)))
    mod=5*q
    right={}
    for n in range(16,int(2*target/b),16):
        h,r=power((3,1),n,mod)
        if h%5:right.setdefault((-r*pow(h,-1,mod))%mod,[]).append(n)
    fits=[]
    for m in range(16,int(2*target/a),16):
        h,r=power((3,2),m,mod)
        if not h%5:continue
        for n in right.get((r*pow(h,-1,mod))%mod,[]):
            fits.append((abs((log(4)+m*a+n*b)/target-1),m,n))
    if fits:print(j,q,p,min(fits))

def certify():
    from flint import arb,ctx
    ctx.prec=160
    q,p,m,n=78125,110482,6816,8688
    h,r=coordinates(m,n)
    H,R,L=h*h,2*r*r,7**n
    assert H-R==L and gcd(h,r)==1 and h%2 and r%(8*5*q)==0
    assert (h-3*r)%7==0 and (p-3*q)%7==0 and gcd(p,q)==1
    assert (p+1)**2<2*q*q<(p+40)**2
    u=H-h*(r//q)*p
    assert L<u<H and u%(7*h)==0 and (H-u)%(h*(r//q))==0
    assert (r//q)%8==0 and (r//q)%5==0
    assert F((H-u)**2,R*H)==F(p*p,2*q*q)
    assert F(u,H).denominator>=h//p and F(u-L,R).denominator>=r//p
    t=arb(L)/H
    ell=(16/t).log()
    y=arb(u)/H
    assert 1-y*ell/(1-t)**2>arb('0.02352') and 1-(y-t)*ell<arb('0.02353') or (y-t)*ell-1>arb('0.02352') and y*ell/(1-t)**2-1<arb('0.02353')
    print('Pell lift 0.02352 < S < 0.02353, square denominator',F(p*p,2*q*q).denominator)
    print('Original and complementary denominator bit lengths',F(u,H).denominator.bit_length(),F(u-L,R).denominator.bit_length())
if __name__=='__main__':certify()
