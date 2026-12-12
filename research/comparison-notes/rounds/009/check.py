"""Exhaustive integer checks, then a factored-free family check."""
from math import gcd
from fractions import Fraction

def modulus(n):
    k=(n&-n).bit_length()-1
    if 0<k<4:
        return 0
    n >>= k
    d=1 if k==0 else 4 if k==4 else 8
    a=3
    while a*a<=n:
        if n%a==0:
            d*=a
            while n%a==0:
                n//=a
        a+=2
    return d*n

limit=4096
d=[0]+[modulus(n) for n in range(1,limit+1)]
cases=interior=right=0
for h in range(2,limit+1):
    if not d[h]: continue
    for l in range(1,h):
        r=h-l
        if not d[l]*d[r] or gcd(l,h)>1: continue
        cases+=1
        step=d[l]*d[h]
        u0=step*((h*pow(step,-1,d[r]))%d[r])
        for u in range(u0 or step*d[r],h,step*d[r]):
            interior+=1
            assert u%step==(h-u)%(d[r]*d[h])==0
            if u<=l: continue
            right+=1
            i,j=Fraction(u,h).as_integer_ratio()
            p,q=Fraction(u-l,r).as_integer_ratio()
            assert (r//d[r])%q==p%d[l]==(q-p)%d[h]==0
            assert gcd(h,u)==gcd(h,q-p)
            assert gcd(r,h-u)==gcd(r,j-i)
            assert j*(q-p)%h==0 and j*q>h
print('H <=',limit,'eligible',cases,'interior',interior,'L < u < H',right)
assert right>0
for a in range(2,14,2):
    q=3**a
    m=2*q
    h=1<<m
    r=h-1
    assert r%(3*q)==0 and r%(9*q)!=0
    u=1+r//q
    assert u%8==0 and (h-u)%(r//q)==0
    j=h//gcd(u,h)
    assert j*j>h and gcd(h,u)==gcd(h,q-1)
    print('a',a,'m',m,'q',q,'J exponent',j.bit_length()-1)
