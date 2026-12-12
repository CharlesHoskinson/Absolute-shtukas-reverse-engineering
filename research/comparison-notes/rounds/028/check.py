"""Synthetic arithmetic only. No global cohomology representatives."""
from itertools import product
from math import gcd
def v(x):
    return (x & -x).bit_length()-1 if x else 100
for a in range(1,16,2):
    assert a*8%16==8
print("8 order-sixteen character coefficients detect 8")
for z,t,w,f in product(range(16),repeat=4):
    s=min(map(v,(z,t,w,f)))
    fail=v(z)!=v(t) and min(v(z),v(t))<min(v(w),v(f))
    for n in range(1,6):
        assert bool((z-t)%gcd(w,f,2*t,2*z,2**n))==(fail and n>s)
    # h=8,q=2. Clear only odd denominators.
    B=311*2*z+501*4*w
    C=23*2*z-501*4*w
    e=min(map(v,(t,f,B,C)))
    assert s<=e<=s+3
    assert (e==s)==(min(v(t),v(f))==s)
print("65536 scaled quadruples, five cutoffs each, odd exponent bounds")
seen=set()
for delta,j,p,r,h,z,t,a,b in product(range(2),repeat=9):
    # eta(g)=8h, eta(u)=4p, Z'(u)=R7(u)=4r
    k=(-8*j*h-8*p)%16
    for y,g in ((z,a),(t,b)):
        val=16*delta+k*8*y+4*j*(4+8*g)+32*r
        assert val%16==0 and (val//16+j)%2==delta
        if not j: seen.add((delta,val%64))
assert seen=={(0,0),(0,32),(1,16),(1,48)}
print("512 synthetic normalized systems, both top digits possible for each bit")
